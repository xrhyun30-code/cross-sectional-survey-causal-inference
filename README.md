# Estimator agreement in cross-sectional surveys

R code for “Agreement among causal inference estimators does not ensure
validity in complex cross-sectional surveys: a simulation study.”

## Contents

- `R/simulation_agreement.R`: current primary simulations (S1–S6, including
  graded outcome-model misspecification and propensity-score-only
  misspecification), replicate-level estimator disagreement/error metrics,
  FPC sensitivity, and SRS/stratified-cluster/informative-design comparisons.
- `R/empirical_knhanes2020.R`: primary KNHANES analysis and weight diagnostics.
- `R/sensitivity_knhanes2020.R`: alternative exposure/outcome definitions and
  age-model sensitivity analyses.
- `R/run_additional_analyses.R`: KNHANES propensity-score and multiple-
  imputation analyses. Use `--skip-simulations`; its earlier simulation
  scenarios are retained only for historical reproducibility.
- `R/plot_revised_figures.R`: regenerates Figures 2–3 from aggregate simulation
  and KNHANES result files.
- `R/plot_dag.R`: generates Figure 1.
- `R/diagnose_s2_population.R`: reconstructs the fixed S2 population and
  compares full-population estimates against the probability-based truth and
  the saved sampling-replicate summaries.
- `R/simulation_baseline.R`: superseded historical simulation; not used for
  the revised manuscript.

## Data and privacy

No KNHANES data or analysis outputs are included. Obtain the KNHANES 2020
public-use file from the Korea Disease Control and Prevention Agency and follow
its registration and use conditions. Do not commit the SAS data file or
participant-level data to this project.

By default, the scripts look for `data/hn20_all.sas7bdat`. Set
`KNHANES2020_SAS` to another local path if needed. The data directory and
generated output directories are excluded by `.gitignore`.

## Requirements

The analyses were run with R 4.2.2. Install the packages used by the relevant
script:

- `haven` and `survey` for the KNHANES analyses;
- `mice` for multiple imputation in `run_additional_analyses.R`;
- base R's `parallel` package for the simulation.

## Running the analyses

Run commands from the project directory.

```sh
Rscript R/simulation_agreement.R --reps 1000 --design-reps 1000 \
  --stage2-reps 50 --cores 6 \
  --out output/simulation_agreement
Rscript R/diagnose_s2_population.R output/simulation_agreement \
  output/simulation_agreement/s2_full_population_diagnostic.csv
KNHANES2020_SAS=data/hn20_all.sas7bdat \
  KNHANES_ANALYSIS_OUT=output/knhanes_primary \
  Rscript R/empirical_knhanes2020.R
KNHANES2020_SAS=data/hn20_all.sas7bdat \
  KNHANES_ANALYSIS_OUT=output/knhanes_primary \
  Rscript R/sensitivity_knhanes2020.R
KNHANES2020_SAS=data/hn20_all.sas7bdat \
  Rscript R/run_additional_analyses.R --skip-simulations \
  --out output/knhanes_additional
SIMULATION_OUTPUT_DIR=output/simulation_agreement \
  KNHANES_PRIMARY_OUT=output/knhanes_primary \
  KNHANES_EXTRA_OUT=output/knhanes_additional \
  FIGURE_OUTPUT_DIR=figures \
  Rscript R/plot_revised_figures.R
Rscript R/plot_dag.R figures/Figure1.png
```

The full simulation is computationally intensive because the primary analysis
refits nuisance models in every delete-one-PSU and second-stage Poisson
multiplier replicate. The PSU jackknife variance already reflects within-PSU
sampling variability through the sampled PSU totals. For the FPC-adjusted
variance, the second-stage Gamma-multiplier component is therefore added only
in proportion to the first-stage sampling fraction; adding it in full would
double-count variation. The no-FPC sensitivity uses the PSU jackknife variance
alone. Confidence intervals use a t critical value with 40 design degrees of
freedom. Reduce `--reps`, `--design-reps`, and `--stage2-reps` for a smoke test.
Simulation output contains only aggregate replicate-level estimates and
diagnostics; it does not contain KNHANES records. The additional-analysis
runner and figure script use aggregate outputs only and do not export
participant-level data.

## License

No license has been selected. All rights are reserved by the authors; public
availability alone does not grant permission to reuse or redistribute the code.
