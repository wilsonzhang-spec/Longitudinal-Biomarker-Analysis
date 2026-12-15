# Longitudinal Biomarker Analysis

An R methods demonstration for irregular longitudinal biomarker measurements using a fully synthetic dataset. No clinical conclusions should be drawn from these data.

## Data

The supplied Excel workbook contains 600 simulated participants, 2,998 visits and 43 fields (five metadata fields and 38 markers). Read the `Synthetic_Data` sheet; the workbook also includes a dictionary and summary. The workbook is the fixed demonstration input. The original generator for this exact workbook is not included; reproducibility here refers to the analysis of the supplied workbook.

## Run

From the repository root in R or Posit Cloud:

```r
source("install_packages.R")
Sys.setenv(SMOKE_TEST = "1")
source("run.R")
```

The smoke test uses two imputations per chain and short chains; do not interpret its estimates. For the full analysis, start a fresh R session and run:

```r
Sys.setenv(SMOKE_TEST = "0")
source("run.R")
```

Full analysis uses two chains of 25 imputations, 5,000 burn-in iterations and 200 iterations between imputations. It may take substantial time. Outputs are written locally to `outputs/`. Inspect convergence, singular fits and imputation diagnostics before interpretation. This release has been statically reviewed but has not been executed in R.

## Workflow

1. `01_exploration.R`: audit records, summarize all 38 markers, missingness, baseline correlations and observed trajectories; fit exploratory longitudinal models with group-by-time interactions and FDR adjustment. Nineteen markers are held out of association modeling under the inherited illustrative quality-review rules, not because synthetic values have been shown invalid.
2. `02_longitudinal_models.R`: separate PLT/ALB cleaning; log transformation and joint multilevel imputation using `mitml::panImpute`; verify row alignment and preservation of observed values; fit random-intercept and random-slope mixed models and independence-working-correlation GEE with robust covariance. Natural cubic splines use interior knots at days 4 and 8, boundaries 1 and 14. Pool fixed effects and contrasts using Rubin's rules; attempt D1 global interaction tests and report failures. The primary contrast compares the day 6 versus day 1 change between groups. ALB is an auxiliary imputation variable, not a second primary outcome. Observed-data and continuous-time AR(1) models and delta shifts of missing PLT in group 1 assess sensitivity.
3. `03_export.R`: aggregate tables, selected plots and session information.

The exploratory and focused stages use distinct cleaning rules inherited from the source workflow. PLT is a fixed demonstration target, not an independently validated discovery. Missing-at-random and noninformative observation assumptions are not established by diagnostics. The workflow excludes failed or singular model sets rather than pooling only successful fits. D1 support may differ by model class.

## Confidentiality

Only the supplied synthetic workbook is intended for sharing. Do not add clinical records, internal paths, fitted patient-level objects or private outputs. Confirm permission to distribute the code before making the repository public. No redistribution license is asserted.
