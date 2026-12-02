#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
arg_value <- function(name, default) {
  i <- match(name, args)
  if (is.na(i) || i == length(args)) default else args[[i + 1L]]
}

N_REP <- as.integer(arg_value("--reps", "1000"))
N_DESIGN_REP <- as.integer(arg_value("--design-reps", "1000"))
N_STAGE2_REP <- as.integer(arg_value("--stage2-reps", "30"))
N_CORES <- as.integer(arg_value(
  "--cores",
  as.character(min(6L, max(1L, parallel::detectCores(logical = FALSE) - 1L)))
))
OUT_DIR <- arg_value("--out", "output/simulation_agreement")
SEED <- 20261201L

if (anyNA(c(N_REP, N_DESIGN_REP, N_STAGE2_REP, N_CORES)) ||
    any(c(N_REP, N_DESIGN_REP, N_STAGE2_REP, N_CORES) < 1L)) {
  stop("--reps, --design-reps, --stage2-reps, and --cores must be positive integers.")
}
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

N_PSU <- 400L
PSU_SIZE <- 250L
N_STRATA <- 20L
PSUS_PER_STRATUM <- 3L
SRS_N <- 3000L
CLUSTER_N_PER_PSU <- 50L
N_PSU_STRATUM <- N_PSU / N_STRATA
FIRST_STAGE_FRACTION <- PSUS_PER_STRATUM / N_PSU_STRATUM
DESIGN_DF <- N_STRATA * (PSUS_PER_STRATUM - 1L)
CI_CRIT <- qt(0.975, df = DESIGN_DF)

scenarios <- list(
  S1 = list(beta = 0, gamma = 1, delta = 1, ps_nonlinear = 0,
            y_nonlinear = 0, unmeasured = 0, prior_liability = 0),
  S2 = list(beta = 0.5, gamma = 0.5, delta = 0.5, ps_nonlinear = 0,
            y_nonlinear = 0, unmeasured = 0, prior_liability = 0),
  S3a_mild = list(beta = 0.5, gamma = 0.5, delta = 0.5, ps_nonlinear = 0,
                  y_nonlinear = 0.5, unmeasured = 0, prior_liability = 0),
  S3a_moderate = list(beta = 0.5, gamma = 0.5, delta = 0.5, ps_nonlinear = 0,
                      y_nonlinear = 1, unmeasured = 0, prior_liability = 0),
  S3a_strong = list(beta = 0.5, gamma = 0.5, delta = 0.5, ps_nonlinear = 0,
                    y_nonlinear = 1.5, unmeasured = 0, prior_liability = 0),
  S3b = list(beta = 0.5, gamma = 0.5, delta = 0.5, ps_nonlinear = 0.1,
             y_nonlinear = 1, unmeasured = 0, prior_liability = 0),
  S3c = list(beta = 0.5, gamma = 0.5, delta = 0.5, ps_nonlinear = 0.1,
             y_nonlinear = 0, unmeasured = 0, prior_liability = 0),
  S4 = list(beta = 0.5, gamma = 2.5, delta = 1, ps_nonlinear = 0,
            y_nonlinear = 0, unmeasured = 0, prior_liability = 0),
  S5 = list(beta = 0.5, gamma = 0.5, delta = 0.5, ps_nonlinear = 0,
            y_nonlinear = 0, unmeasured = 1, prior_liability = 0),
  S6 = list(beta = 0.5, gamma = 0.5, delta = 0.5, ps_nonlinear = 0,
            y_nonlinear = 0, unmeasured = 0, prior_liability = 1)
)

calibrate_selection_probabilities <- function(x, target = 0.2, cap = 0.9) {
  f <- function(scale) mean(pmin(cap, scale * x)) - target
  upper <- 1
  while (f(upper) < 0 && upper < 1e8) upper <- upper * 2
  if (f(upper) < 0) stop("Could not calibrate individual inclusion probabilities.")
  pmin(cap, uniroot(f, interval = c(0, upper))$root * x)
}

make_population <- function(id, p, seed) {
  set.seed(seed)
  n <- N_PSU * PSU_SIZE
  psu <- rep(seq_len(N_PSU), each = PSU_SIZE)
  strata <- rep(seq_len(N_STRATA), each = N_PSU_STRATUM * PSU_SIZE)
  u_psu <- rnorm(N_PSU, mean = 0, sd = 0.3)[psu]
  x1 <- rnorm(n) + u_psu
  x2 <- rnorm(n)
  x3 <- rbinom(n, 1, 0.5)
  u <- rnorm(n)
  prior_liability <- 0.6 * x1 + rnorm(n)
  linear_x <- 0.5 * x1 + 0.5 * x2 + 0.3 * x3
  nonlinear_x <- 0.8 * (x1^2 - 1) + 0.5 * x2 * x3
  eta_a <- -0.5 + p$gamma * linear_x +
    p$ps_nonlinear * nonlinear_x +
    p$unmeasured * u + p$prior_liability * 1.5 * prior_liability
  eta_y0 <- -1 + p$delta * linear_x +
    p$y_nonlinear * nonlinear_x +
    p$unmeasured * u + p$prior_liability * 1.5 * prior_liability
  ps_true <- plogis(eta_a)
  p_y0 <- plogis(eta_y0)
  p_y1 <- plogis(eta_y0 + p$beta)
  a <- rbinom(n, 1, ps_true)
  y <- rbinom(n, 1, ifelse(a == 1, p_y1, p_y0))
  pi_i <- calibrate_selection_probabilities(exp(0.4 * x1))
  population <- data.frame(
    psu, strata, X1 = x1, X2 = x2, X3 = x3, A = a, Y = y,
    pi_i = pi_i
  )
  list(
    id = id,
    population = population,
    truth = mean(p_y1 - p_y0),
    prevalence_a = mean(a),
    prevalence_y = mean(y),
    ps_true = ps_true,
    inclusion_probability = (PSUS_PER_STRATUM / N_PSU_STRATUM) * pi_i,
    parameters = p
  )
}

draw_sample <- function(population, design) {
  psu_tab <- unique(population[, c("psu", "strata")])
  selected <- unlist(lapply(
    split(psu_tab$psu, psu_tab$strata),
    function(z) sample(z, PSUS_PER_STRATUM)
  ), use.names = FALSE)
  cluster_population <- population[population$psu %in% selected, , drop = FALSE]

  if (design == "srs") {
    s <- population[sample.int(nrow(population), SRS_N), , drop = FALSE]
    s$w <- 1
  } else if (design == "stratified_cluster") {
    idx <- unlist(lapply(
      split(seq_len(nrow(cluster_population)), cluster_population$psu),
      function(z) sample(z, CLUSTER_N_PER_PSU)
    ), use.names = FALSE)
    s <- cluster_population[idx, , drop = FALSE]
    s$w <- 1 / (
      (PSUS_PER_STRATUM / N_PSU_STRATUM) *
        (CLUSTER_N_PER_PSU / PSU_SIZE)
    )
  } else if (design == "informative_complex") {
    s <- cluster_population[
      runif(nrow(cluster_population)) < cluster_population$pi_i,
      , drop = FALSE
    ]
    pi_psu <- PSUS_PER_STRATUM / N_PSU_STRATUM
    s$pi_within <- s$pi_i
    s$pi_total <- pi_psu * s$pi_i
    s$w <- 1 / (pi_psu * s$pi_i)
  } else {
    stop("Unknown sampling design: ", design)
  }
  s
}

wmean <- function(x, w) {
  if (!length(x) || !all(is.finite(x)) || !all(is.finite(w)) ||
      sum(w) <= 0) {
    stop("Weighted mean received empty or non-finite inputs.")
  }
  sum(w * x) / sum(w)
}

fit_glm <- function(formula, data, weights = NULL) {
  warning_messages <- character()
  fit <- withCallingHandlers(
    if (is.null(weights)) {
      glm(formula, family = quasibinomial(), data = data,
          control = glm.control(maxit = 100L))
    } else {
      data$.model_weight <- weights
      glm(formula, family = quasibinomial(), data = data, weights = .model_weight,
          control = glm.control(maxit = 100L))
    },
    warning = function(wrn) {
      warning_messages <<- c(warning_messages, conditionMessage(wrn))
      invokeRestart("muffleWarning")
    }
  )
  if (!isTRUE(fit$converged) || any(!is.finite(coef(fit)))) {
    stop("Nuisance-model fit failed to converge or returned non-finite coefficients.")
  }
  list(fit = fit, warning_count = length(warning_messages))
}

estimate_all <- function(d) {
  if (nrow(d) < 2L || length(unique(d$A)) < 2L ||
      any(!is.finite(d$w)) || any(d$w <= 0)) {
    stop("Sample is too small, lacks exposure variation, or has invalid weights.")
  }
  w <- d$w / mean(d$w)
  d$w <- w
  crude <- wmean(d$Y[d$A == 1], w[d$A == 1]) -
    wmean(d$Y[d$A == 0], w[d$A == 0])
  ps_weighted <- fit_glm(A ~ X1 + X2 + X3, d, w)
  ps_unweighted <- fit_glm(A ~ X1 + X2 + X3, d)
  outcome <- fit_glm(Y ~ A + X1 + X2 + X3, d, w)
  e_weighted <- predict(ps_weighted$fit, type = "response")
  e_unweighted <- predict(ps_unweighted$fit, type = "response")
  if (any(!is.finite(c(e_weighted, e_unweighted))) ||
      any(c(e_weighted, e_unweighted) <= 0) ||
      any(c(e_weighted, e_unweighted) >= 1)) {
    stop("Propensity-score model returned a probability outside (0, 1).")
  }
  d1 <- transform(d, A = 1)
  d0 <- transform(d, A = 0)
  m1 <- predict(outcome$fit, d1, type = "response")
  m0 <- predict(outcome$fit, d0, type = "response")
  standardization <- wmean(m1 - m0, w)

  ipw <- function(e) {
    wmean(d$Y[d$A == 1], (w / e)[d$A == 1]) -
      wmean(d$Y[d$A == 0], (w / (1 - e))[d$A == 0])
  }
  aipw <- function(e) {
    psi <- (d$A * (d$Y - m1) / e + m1) -
      ((1 - d$A) * (d$Y - m0) / (1 - e) + m0)
    wmean(psi, w)
  }
  estimates <- c(
    crude = crude,
    standardization = standardization,
    ipw_survey_ps = ipw(e_weighted),
    aipw_survey_ps = aipw(e_weighted),
    ipw_unweighted_ps = ipw(e_unweighted),
    aipw_unweighted_ps = aipw(e_unweighted)
  )
  if (any(!is.finite(estimates))) stop("An estimator returned a non-finite value.")
  ipw_weights_w <- ifelse(d$A == 1, 1 / e_weighted, 1 / (1 - e_weighted))
  combined_w <- w * ipw_weights_w
  diagnostics <- c(
    min_ps_survey = min(e_weighted),
    p01_ps_survey = unname(quantile(e_weighted, 0.01)),
    p99_ps_survey = unname(quantile(e_weighted, 0.99)),
    max_ps_survey = max(e_weighted),
    max_combined_weight = max(combined_w),
    ess_combined_weight = sum(combined_w)^2 / sum(combined_w^2),
    weighted_ps_warning_count = ps_weighted$warning_count,
    unweighted_ps_warning_count = ps_unweighted$warning_count,
    outcome_warning_count = outcome$warning_count
  )
  list(
    estimates = estimates,
    diagnostics = diagnostics,
    warning_count = sum(diagnostics[grepl("_warning_count$", names(diagnostics))])
  )
}

jkn_estimate <- function(s, finite_population_correction = TRUE) {
  full <- estimate_all(s)
  psus <- unique(s[, c("psu", "strata")])
  variance_psu <- setNames(numeric(length(full$estimates)), names(full$estimates))
  variance_psu_fpc <- variance_psu
  warning_count <- full$warning_count
  for (h in sort(unique(psus$strata))) {
    sampled_psus <- psus$psu[psus$strata == h]
    nh <- length(sampled_psus)
    if (nh < 2L) stop("Fewer than two sampled PSUs remain in a stratum.")
    fpc <- if (finite_population_correction) {
      1 - nh / N_PSU_STRATUM
    } else {
      1
    }
    for (j in sampled_psus) {
      replicate <- s[s$psu != j, , drop = FALSE]
      idx <- replicate$strata == h
      replicate$w[idx] <- replicate$w[idx] * nh / (nh - 1)
      estimate <- estimate_all(replicate)
      delta <- estimate$estimates - full$estimates
      component <- (nh - 1) / nh * delta^2
      variance_psu <- variance_psu + component
      variance_psu_fpc <- variance_psu_fpc + fpc * component
      warning_count <- warning_count + estimate$warning_count
    }
  }
  if (is.null(s$pi_within) ||
      any(!is.finite(s$pi_within)) || any(s$pi_within <= 0) ||
      any(s$pi_within >= 1)) {
    stop("Valid within-PSU Poisson inclusion probabilities are required.")
  }
  stage2_estimates <- matrix(
    NA_real_, nrow = N_STAGE2_REP, ncol = length(full$estimates),
    dimnames = list(NULL, names(full$estimates))
  )
  for (b in seq_len(N_STAGE2_REP)) {
    multiplier <- rgamma(
      nrow(s),
      shape = 1 / (1 - s$pi_within),
      scale = 1 - s$pi_within
    )
    replicate <- s
    replicate$w <- replicate$w * multiplier
    estimate <- estimate_all(replicate)
    stage2_estimates[b, ] <- estimate$estimates
    warning_count <- warning_count + estimate$warning_count
  }
  if (any(!is.finite(stage2_estimates))) {
    stop("A second-stage Poisson multiplier replicate was non-finite.")
  }
  variance_stage2 <- apply(stage2_estimates, 2, stats::var)
  se_psu_no_fpc <- sqrt(variance_psu)
  se_psu_fpc <- sqrt(variance_psu_fpc)
  # PSU jackknife variation already contains within-PSU sampling noise.
  list(
    estimates = full$estimates,
    se_psu_no_fpc = se_psu_no_fpc,
    se_psu_fpc = se_psu_fpc,
    se_stage2 = sqrt(variance_stage2),
    se_no_fpc = se_psu_no_fpc,
    se_fpc = sqrt(variance_psu_fpc + FIRST_STAGE_FRACTION * variance_stage2),
    diagnostics = full$diagnostics,
    warning_count = warning_count
  )
}

empty_record <- function(scenario, replicate, design, truth) {
  methods <- c(
    "crude", "standardization", "ipw_survey_ps", "aipw_survey_ps",
    "ipw_unweighted_ps", "aipw_unweighted_ps"
  )
  record <- data.frame(
    scenario = scenario, replicate = as.integer(replicate), design = design,
    status = "failed", error = NA_character_, n = NA_integer_,
    truth_pp = truth * 100, stringsAsFactors = FALSE
  )
  for (method in methods) {
    record[[paste0("est_", method, "_pp")]] <- NA_real_
    record[[paste0("se_psu_fpc_only_", method, "_pp")]] <- NA_real_
    record[[paste0("se_stage2_", method, "_pp")]] <- NA_real_
    record[[paste0("se_no_fpc_", method, "_pp")]] <- NA_real_
    record[[paste0("se_fpc_", method, "_pp")]] <- NA_real_
  }
  record$D_primary_pp <- NA_real_
  record$E_primary_pp <- NA_real_
  record$D_unweighted_ps_pp <- NA_real_
  record$E_unweighted_ps_pp <- NA_real_
  record$all_primary_cis_miss_fpc <- NA
  record$n_model_warnings <- NA_integer_
  record$min_ps_survey <- NA_real_
  record$p01_ps_survey <- NA_real_
  record$p99_ps_survey <- NA_real_
  record$max_ps_survey <- NA_real_
  record$max_combined_weight <- NA_real_
  record$ess_combined_weight <- NA_real_
  record$weighted_ps_warning_count <- NA_real_
  record$unweighted_ps_warning_count <- NA_real_
  record$outcome_warning_count <- NA_real_
  record
}

run_main_replicate <- function(i, scenario, population, truth, scenario_index) {
  set.seed(SEED + scenario_index * 100000L + i)
  s <- draw_sample(population, "informative_complex")
  record <- empty_record(scenario, i, "informative_complex", truth)
  record$n <- nrow(s)
  tryCatch({
    result <- jkn_estimate(s, finite_population_correction = TRUE)
    for (method in names(result$estimates)) {
      record[[paste0("est_", method, "_pp")]] <-
        unname(result$estimates[[method]] * 100)
      record[[paste0("se_psu_fpc_only_", method, "_pp")]] <-
        unname(result$se_psu_fpc[[method]] * 100)
      record[[paste0("se_stage2_", method, "_pp")]] <-
        unname(result$se_stage2[[method]] * 100)
      record[[paste0("se_no_fpc_", method, "_pp")]] <-
        unname(result$se_no_fpc[[method]] * 100)
      record[[paste0("se_fpc_", method, "_pp")]] <-
        unname(result$se_fpc[[method]] * 100)
    }
    primary <- c("standardization", "ipw_survey_ps", "aipw_survey_ps")
    primary_est <- vapply(primary, function(m) record[[paste0("est_", m, "_pp")]],
                          numeric(1))
    record$D_primary_pp <- diff(range(primary_est))
    record$E_primary_pp <- max(abs(primary_est - truth * 100))
    unweighted <- c("standardization", "ipw_unweighted_ps", "aipw_unweighted_ps")
    unweighted_est <- vapply(
      unweighted, function(m) record[[paste0("est_", m, "_pp")]], numeric(1)
    )
    record$D_unweighted_ps_pp <- diff(range(unweighted_est))
    record$E_unweighted_ps_pp <- max(abs(unweighted_est - truth * 100))
    ci_misses <- vapply(primary, function(m) {
      estimate <- record[[paste0("est_", m, "_pp")]]
      se <- record[[paste0("se_fpc_", m, "_pp")]]
      estimate - CI_CRIT * se > truth * 100 ||
        estimate + CI_CRIT * se < truth * 100
    }, logical(1))
    record$all_primary_cis_miss_fpc <- all(ci_misses)
    record$n_model_warnings <- result$warning_count
    for (name in names(result$diagnostics)) {
      record[[name]] <- unname(result$diagnostics[[name]])
    }
    record$status <- "ok"
    record$error <- NA_character_
    record
  }, error = function(e) {
    record$error <- substr(conditionMessage(e), 1L, 500L)
    record
  })
}

population_summary <- function(pop) {
  q <- quantile(pop$ps_true, c(0, 0.01, 0.05, 0.5, 0.95, 0.99, 1))
  inclusion <- pop$inclusion_probability
  data.frame(
    scenario = pop$id,
    truth_pp = pop$truth * 100,
    exposure_prevalence = pop$prevalence_a,
    outcome_prevalence = pop$prevalence_y,
    individual_pi_mean = mean(pop$population$pi_i),
    individual_pi_min = min(pop$population$pi_i),
    individual_pi_max = max(pop$population$pi_i),
    product_pi_mean = mean(inclusion),
    product_pi_min = min(inclusion),
    product_pi_max = max(inclusion),
    ps_min = q[[1L]], ps_p01 = q[[2L]], ps_p05 = q[[3L]],
    ps_median = q[[4L]], ps_p95 = q[[5L]], ps_p99 = q[[6L]],
    ps_max = q[[7L]],
    beta_A = pop$parameters$beta,
    gamma = pop$parameters$gamma,
    delta = pop$parameters$delta,
    ps_nonlinear_scale = pop$parameters$ps_nonlinear,
    outcome_nonlinear_scale = pop$parameters$y_nonlinear,
    unmeasured_confounder_coefficient = pop$parameters$unmeasured,
    prior_liability_coefficient = pop$parameters$prior_liability * 1.5,
    stringsAsFactors = FALSE
  )
}

summarize_main <- function(records) {
  methods <- c(
    "crude", "standardization", "ipw_survey_ps", "aipw_survey_ps",
    "ipw_unweighted_ps", "aipw_unweighted_ps"
  )
  do.call(rbind, lapply(split(records, records$scenario), function(group) {
    valid <- group[group$status == "ok", , drop = FALSE]
    do.call(rbind, lapply(methods, function(method) {
      est <- valid[[paste0("est_", method, "_pp")]]
      se_fpc <- valid[[paste0("se_fpc_", method, "_pp")]]
      se_no_fpc <- valid[[paste0("se_no_fpc_", method, "_pp")]]
      se_psu <- valid[[paste0("se_psu_fpc_only_", method, "_pp")]]
      se_stage2 <- valid[[paste0("se_stage2_", method, "_pp")]]
      truth <- unique(valid$truth_pp)
      bias <- est - truth
      covered_fpc <- abs(bias) <= CI_CRIT * se_fpc
      covered_no_fpc <- abs(bias) <= CI_CRIT * se_no_fpc
      data.frame(
        scenario = group$scenario[[1L]], estimator = method,
        attempted_replicates = nrow(group), successful_replicates = nrow(valid),
        failed_replicates = sum(group$status != "ok"),
        truth_pp = if (length(truth)) truth else unique(group$truth_pp)[1L],
        mean_estimate_pp = if (length(est)) mean(est) else NA_real_,
        bias_pp = if (length(bias)) mean(bias) else NA_real_,
        empirical_se_pp = if (length(est) > 1L) sd(est) else NA_real_,
        mean_psu_stage_se_fpc_pp = if (length(se_psu)) mean(se_psu) else NA_real_,
        mean_second_stage_se_pp = if (length(se_stage2)) mean(se_stage2) else NA_real_,
        mean_jkn_se_fpc_pp = if (length(se_fpc)) mean(se_fpc) else NA_real_,
        mean_jkn_se_no_fpc_pp = if (length(se_no_fpc)) mean(se_no_fpc) else NA_real_,
        rmse_pp = if (length(bias)) sqrt(mean(bias^2)) else NA_real_,
        coverage_fpc = if (length(covered_fpc)) mean(covered_fpc) else NA_real_,
        coverage_no_fpc = if (length(covered_no_fpc)) mean(covered_no_fpc) else NA_real_,
        mcse_coverage_fpc = if (length(covered_fpc)) {
          sqrt(mean(covered_fpc) * (1 - mean(covered_fpc)) / length(covered_fpc))
        } else {
          NA_real_
        },
        stringsAsFactors = FALSE
      )
    }))
  }))
}

summarize_agreement <- function(records, group_name = "scenario") {
  groups <- split(records, records[[group_name]])
  do.call(rbind, lapply(groups, function(group) {
    valid <- group[group$status == "ok", , drop = FALSE]
    d <- valid$D_primary_pp
    e <- valid$E_primary_pp
    data.frame(
      scenario = group[[group_name]][[1L]],
      attempted_replicates = nrow(group),
      successful_replicates = nrow(valid),
      median_disagreement_pp = if (length(d)) median(d) else NA_real_,
      q90_disagreement_pp = if (length(d)) unname(quantile(d, 0.9)) else NA_real_,
      spearman_disagreement_error = if (
        length(d) > 1L && sd(d) > 0 && sd(e) > 0
      ) {
        cor(d, e, method = "spearman", use = "complete.obs")
      } else {
        NA_real_
      },
      prop_all_primary_cis_miss_fpc = if (nrow(valid)) {
        mean(valid$all_primary_cis_miss_fpc)
      } else {
        NA_real_
      },
      stringsAsFactors = FALSE
    )
  }))
}

summarize_thresholds <- function(records, group_name = "scenario") {
  thresholds <- expand.grid(
    disagreement_limit_pp = c(0.5, 1, 2),
    high_error_threshold_pp = c(2.5, 5, 10)
  )
  groups <- split(records, records[[group_name]])
  do.call(rbind, lapply(groups, function(group) {
    valid <- group[group$status == "ok", , drop = FALSE]
    do.call(rbind, lapply(seq_len(nrow(thresholds)), function(i) {
      d_limit <- thresholds$disagreement_limit_pp[[i]]
      e_limit <- thresholds$high_error_threshold_pp[[i]]
      data.frame(
        scenario = group[[group_name]][[1L]],
        disagreement_limit_pp = d_limit,
        high_error_threshold_pp = e_limit,
        n_valid = nrow(valid),
        prop_low_disagreement = if (nrow(valid)) {
          mean(valid$D_primary_pp < d_limit)
        } else {
          NA_real_
        },
        prop_high_error = if (nrow(valid)) {
          mean(valid$E_primary_pp >= e_limit)
        } else {
          NA_real_
        },
        prop_low_disagreement_high_error = if (nrow(valid)) {
          mean(valid$D_primary_pp < d_limit & valid$E_primary_pp >= e_limit)
        } else {
          NA_real_
        },
        stringsAsFactors = FALSE
      )
    }))
  }))
}

run_design_replicate <- function(i, scenario, pop, design, scenario_index) {
  design_index <- match(design, c("srs", "stratified_cluster", "informative_complex"))
  set.seed(SEED + 9000000L + scenario_index * 100000L + design_index * 10000L + i)
  s <- draw_sample(pop$population, design)
  record <- empty_record(scenario, i, design, pop$truth)
  record$n <- nrow(s)
  tryCatch({
    fit <- estimate_all(s)
    for (method in names(fit$estimates)) {
      record[[paste0("est_", method, "_pp")]] <-
        unname(fit$estimates[[method]] * 100)
    }
    primary <- c("standardization", "ipw_survey_ps", "aipw_survey_ps")
    primary_est <- vapply(primary, function(m) record[[paste0("est_", m, "_pp")]],
                          numeric(1))
    record$D_primary_pp <- diff(range(primary_est))
    record$E_primary_pp <- max(abs(primary_est - pop$truth * 100))
    unweighted <- c("standardization", "ipw_unweighted_ps", "aipw_unweighted_ps")
    unweighted_est <- vapply(
      unweighted, function(m) record[[paste0("est_", m, "_pp")]], numeric(1)
    )
    record$D_unweighted_ps_pp <- diff(range(unweighted_est))
    record$E_unweighted_ps_pp <- max(abs(unweighted_est - pop$truth * 100))
    record$n_model_warnings <- fit$warning_count
    for (name in names(fit$diagnostics)) {
      record[[name]] <- unname(fit$diagnostics[[name]])
    }
    record$status <- "ok"
    record$error <- NA_character_
    record
  }, error = function(e) {
    record$error <- substr(conditionMessage(e), 1L, 500L)
    record
  })
}

summarize_designs <- function(records) {
  methods <- c(
    "standardization", "ipw_survey_ps", "aipw_survey_ps",
    "ipw_unweighted_ps", "aipw_unweighted_ps"
  )
  groups <- split(records, interaction(records$scenario, records$design, drop = TRUE))
  do.call(rbind, lapply(groups, function(group) {
    valid <- group[group$status == "ok", , drop = FALSE]
    do.call(rbind, lapply(methods, function(method) {
      est <- valid[[paste0("est_", method, "_pp")]]
      truth <- unique(valid$truth_pp)
      bias <- est - if (length(truth)) truth else unique(group$truth_pp)[1L]
      data.frame(
        scenario = group$scenario[[1L]], design = group$design[[1L]],
        estimator = method, attempted_replicates = nrow(group),
        successful_replicates = nrow(valid),
        failed_replicates = sum(group$status != "ok"),
        truth_pp = if (length(truth)) truth else unique(group$truth_pp)[1L],
        bias_pp = if (length(bias)) mean(bias) else NA_real_,
        empirical_se_pp = if (length(est) > 1L) sd(est) else NA_real_,
        rmse_pp = if (length(bias)) sqrt(mean(bias^2)) else NA_real_,
        stringsAsFactors = FALSE
      )
    }))
  }))
}

cat("Generating finite populations...\n")
populations <- lapply(seq_along(scenarios), function(i) {
  id <- names(scenarios)[[i]]
  make_population(id, scenarios[[i]], SEED + i * 1000L)
})
write.csv(do.call(rbind, lapply(populations, population_summary)),
          file.path(OUT_DIR, "population_diagnostics.csv"), row.names = FALSE)
write.csv(data.frame(
  seed = SEED, primary_replicates = N_REP,
  design_comparison_replicates = N_DESIGN_REP,
  within_psu_poisson_multiplier_replicates = N_STAGE2_REP,
  parallel_cores = N_CORES,
  design_degrees_freedom = DESIGN_DF,
  confidence_interval_critical_value = CI_CRIT,
  first_stage_sampling_fraction = FIRST_STAGE_FRACTION,
  variance_combination = paste(
    "PSU JKn; FPC variance adds first-stage fraction times Gamma multiplier variance;",
    "no-FPC variance uses PSU JKn alone"
  ),
  stringsAsFactors = FALSE
), file.path(OUT_DIR, "simulation_run_info.csv"), row.names = FALSE)

cat("Running primary informative-complex-design simulations...\n")
main_records <- list()
for (i in seq_along(populations)) {
  pop <- populations[[i]]
  cat(pop$id, "truth =", round(pop$truth * 100, 3), "percentage points\n")
  result <- parallel::mclapply(
    seq_len(N_REP), run_main_replicate,
    scenario = pop$id, population = pop$population, truth = pop$truth,
    scenario_index = i, mc.cores = N_CORES, mc.set.seed = FALSE
  )
  main_records[[i]] <- do.call(rbind, result)
  cat("  successful:", sum(main_records[[i]]$status == "ok"),
      "/", N_REP, "\n")
  flush.console()
}
main_records <- do.call(rbind, main_records)
write.csv(main_records, file.path(OUT_DIR, "primary_replicates.csv"),
          row.names = FALSE)
write.csv(summarize_main(main_records),
          file.path(OUT_DIR, "primary_estimator_summary.csv"), row.names = FALSE)
write.csv(summarize_agreement(main_records),
          file.path(OUT_DIR, "primary_agreement_summary.csv"), row.names = FALSE)
write.csv(summarize_thresholds(main_records),
          file.path(OUT_DIR, "primary_agreement_thresholds.csv"), row.names = FALSE)

cat("Running sampling-design comparisons for S2 and S4...\n")
design_records <- list()
for (scenario_index in match(c("S2", "S4"), names(scenarios))) {
  pop <- populations[[scenario_index]]
  for (design in c("srs", "stratified_cluster", "informative_complex")) {
    cat("  ", pop$id, design, "\n")
    result <- parallel::mclapply(
      seq_len(N_DESIGN_REP), run_design_replicate,
      scenario = pop$id, pop = pop, design = design,
      scenario_index = scenario_index, mc.cores = N_CORES,
      mc.set.seed = FALSE
    )
    design_records[[paste(pop$id, design, sep = "_")]] <- do.call(rbind, result)
    flush.console()
  }
}
design_records <- do.call(rbind, design_records)
design_records$scenario_design <- paste(
  design_records$scenario, design_records$design, sep = "_"
)
write.csv(design_records, file.path(OUT_DIR, "design_comparison_replicates.csv"),
          row.names = FALSE)
write.csv(summarize_designs(design_records),
          file.path(OUT_DIR, "design_comparison_summary.csv"), row.names = FALSE)
write.csv(summarize_agreement(design_records, "scenario_design"),
          file.path(OUT_DIR, "design_agreement_summary.csv"), row.names = FALSE)
write.csv(summarize_thresholds(design_records, "scenario_design"),
          file.path(OUT_DIR, "design_agreement_thresholds.csv"), row.names = FALSE)

failure_summary_main <- aggregate(
  status != "ok" ~ scenario + design, data = main_records, FUN = sum
)
failure_summary_design <- aggregate(
  status != "ok" ~ scenario + design, data = design_records, FUN = sum
)
failure_summary_main$analysis <- "primary_simulation"
failure_summary_design$analysis <- "sampling_design_comparison"
failure_summary <- rbind(failure_summary_main, failure_summary_design)
names(failure_summary)[[3L]] <- "failed_replicates"
write.csv(failure_summary, file.path(OUT_DIR, "failure_summary.csv"),
          row.names = FALSE)
cat("Completed. Outputs written to ", normalizePath(OUT_DIR), "\n", sep = "")
