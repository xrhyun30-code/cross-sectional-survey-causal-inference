#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: Rscript R/diagnose_s2_population.R <simulation output dir> <diagnostic output CSV>")
}

source_lines <- readLines("R/simulation_agreement.R", warn = FALSE)
main_start <- grep('^cat\\("Generating finite populations', source_lines)
if (length(main_start) != 1L) stop("Cannot locate simulation entry point.")
eval(parse(text = source_lines[seq_len(main_start - 1L)]), envir = environment())

population <- make_population("S2", scenarios$S2, SEED + 2L * 1000L)
data <- population$population
data$w <- 1
full <- estimate_all(data)
primary <- read.csv(file.path(args[[1L]], "primary_estimator_summary.csv"))
design <- read.csv(file.path(args[[1L]], "design_comparison_summary.csv"))
methods <- c("standardization", "ipw_survey_ps", "aipw_survey_ps")
primary <- primary[primary$scenario == "S2" & primary$estimator %in% methods, ]
design <- design[design$scenario == "S2" & design$estimator %in% methods, ]
if (nrow(primary) != 3L || nrow(design) != 9L) {
  stop("S2 summary files do not contain the expected estimators and designs.")
}
rows <- do.call(rbind, lapply(methods, function(method) {
  truth_pp <- 100 * population$truth
  full_pp <- 100 * unname(full$estimates[[method]])
  result <- data.frame(
    estimator = method,
    truth_pp = truth_pp,
    full_population_estimate_pp = full_pp,
    full_population_deviation_pp = full_pp - truth_pp
  )
  for (design_name in c("srs", "stratified_cluster", "informative_complex")) {
    item <- design[design$estimator == method & design$design == design_name, ]
    result[[paste0(design_name, "_mean_bias_pp")]] <- item$bias_pp
    result[[paste0(design_name, "_minus_full_pp")]] <-
      truth_pp + item$bias_pp - full_pp
  }
  item <- primary[primary$estimator == method, ]
  result$primary_mean_bias_pp <- item$bias_pp
  result$primary_mcse_bias_pp <- item$empirical_se_pp / sqrt(item$successful_replicates)
  result$primary_coverage <- item$coverage_fpc
  result
}))
write.csv(rows, args[[2L]], row.names = FALSE)
print(rows, row.names = FALSE, digits = 5)
