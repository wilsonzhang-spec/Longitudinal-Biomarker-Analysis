# Longitudinal Biomarker Analysis

An R methods demonstration for irregular longitudinal biomarker measurements using fully synthetic data. No clinical conclusions should be drawn.

## Research questions

How can nonlinear group-specific trajectories be estimated from irregular repeated measurements with missing biomarkers? How sensitive are estimated differences in change to imputation and model assumptions?

## Data and workflow

The fixed demonstration workbook contains 600 simulated participants, 2,998 visits and 43 fields (five metadata fields and 38 biomarkers). The focused PLT/ALB analysis retains 2,954 visits. PLT is the prespecified demonstration outcome; ALB is an auxiliary imputation variable.

```mermaid
flowchart TD
    A["Synthetic dataset: 600 participants, 2998 visits"]
    A --> B["Data audit and quality assessment"]

    B --> C["Exploratory analysis: 38 biomarkers"]
    C --> C1["Descriptive statistics and missingness"]
    C --> C2["Baseline correlations and observed trajectories"]
    C --> C3["Longitudinal screening of 19 biomarkers"]
    C3 --> C4["Group-by-time interaction and FDR correction"]

    B --> D["Focused PLT and ALB analysis"]
    D --> E["Log transformation and natural cubic splines"]
    E --> F["Joint multilevel multiple imputation"]
    F --> G["Two chains and 50 completed datasets"]
    G --> H["Imputation integrity checks"]

    H --> I1["M1: Random-intercept LMM"]
    H --> I2["M2: Random-slope LMM - Primary"]
    H --> I3["M3: GEE with robust covariance"]

    I1 --> J["Model diagnostics and Rubin pooling"]
    I2 --> J
    I3 --> J

    J --> K["Day 6 vs Day 1 contrast"]
    J --> L["Global interaction tests"]

    D --> M["Observed-data LMM and CAR1"]
    H --> N["Delta sensitivity analysis"]

    K --> O["Results and robustness assessment"]
    L --> O
    M --> O
    N --> O
    C4 --> O

    O --> P["Statistical tables and visualization"]

    style A fill:#DCEAF7,stroke:#4575A5,color:#172B4D
    style C fill:#E2F0E5,stroke:#50865B,color:#172B4D
    style F fill:#DCEAF7,stroke:#4575A5,color:#172B4D
    style I2 fill:#DCD5F5,stroke:#7561A8,color:#172B4D
    style O fill:#FCE8CE,stroke:#BA8944,color:#172B4D
    style P fill:#E2F0E5,stroke:#50865B,color:#172B4D
```

## Exploratory analysis

All 38 markers are described; 19 enter association modeling, with the remaining 19 held out under inherited illustrative quality-review rules. Eight group-by-time tests have FDR-adjusted P < 0.05. This is not an independent validation of PLT selection.

![Missingness](figures/missing.png)
![Time coverage](figures/coverage.png)
![Baseline correlations](figures/baseline_correlation.png)

## Focused longitudinal analysis

Joint multilevel imputation of standardized log PLT and log ALB uses `mitml::panImpute` with two chains of 25 imputations, 5,000 burn-in iterations and 200 iterations between imputations. Natural cubic splines use interior knots at days 4 and 8 and boundaries at days 1 and 14. Models include random-intercept and random-slope LMMs and independence-working-correlation GEE with robust covariance for scalar contrasts. Fixed effects and contrasts are pooled using Rubin's rules.

PLT and ALB have 4.74% and 21.87% missingness, respectively. All 50 completed datasets pass the implemented integrity checks. All three model sets meet the implemented pooling criteria.

![Primary model trajectory](figures/trajectory_M2_RS_PRIMARY.png)

### Example results

The primary estimand is the ratio of day 6/day 1 geometric mean changes between groups, not an absolute between-group difference.

| Model | Ratio | 95% CI |
|---|---:|---|
| Random-intercept LMM | 0.911 | 0.879–0.944 |
| Random-slope LMM (primary) | 0.912 | 0.881–0.944 |
| GEE | 0.912 | 0.867–0.959 |
| Observed-data LMM | 0.911 | 0.880–0.943 |
| Observed-data CAR(1) | 0.911 | 0.880–0.943 |

The primary contrast has P = 1.69e-7. Delta sensitivity scenarios multiplying missing group 1 PLT values by 0.8 or 1.2 produce ratios of 0.9124 and 0.9117. These are illustrative synthetic-data results only.

## Reproducibility

From the repository root in R or Posit Cloud:

```r
source("install_packages.R")
Sys.setenv(SMOKE_TEST = "1")
source("run.R")
```

For the full analysis, start a fresh R session:

```r
Sys.setenv(SMOKE_TEST = "0")
source("run.R")
```

The full analysis was executed in Posit Cloud using R 4.5.3 and produced 57 output files. Selected aggregate outputs and figures are included here. The original generator for the exact workbook is not included; reproducibility refers to analysis of the supplied fixed input. The smoke test is not intended for inference.

## Methodological limitations

Integrity checks and agreement between chain-specific contrasts do not establish MCMC convergence or missing-at-random assumptions. The exploratory and focused stages use distinct cleaning rules. Delta scenarios address only specified departures from MAR. D1 global tests use large-sample inference; the covariance extraction for the GEE D1 test requires further verification. The workflow excludes failed or singular model sets rather than pooling only successful fits. Observation-process assumptions are not established by diagnostics.

## Confidentiality

Only synthetic data and selected aggregate outputs are intended for sharing. Confirm permission to distribute the code before making the repository public. Do not add clinical records, internal paths or private outputs. No redistribution license is asserted.
