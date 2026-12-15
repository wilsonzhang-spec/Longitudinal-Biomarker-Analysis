# Configuration
# ============================================================================
# ============================================================================

SEED <- 20261104L

M_PER_CHAIN <- 25L
N_BURN <- 5000L
N_BETWEEN <- 200L

SMOKE_TEST <- identical(Sys.getenv("SMOKE_TEST"), "1")

RUN_OBSERVED_MODELS <- TRUE
RUN_DELTA_SENSITIVITY <- TRUE

SHOW_PLOTS <- FALSE

BOUNDARY_DAY <- c(1, 14)
KNOTS_DAY <- c(4, 8)
CONTRAST_DAYS <- c(1, 6)

if (SMOKE_TEST) {
  M_PER_CHAIN <- 2L
  N_BURN <- 100L
  N_BETWEEN <- 20L
}

required_packages <- c(
  "mitml", "pan", "lme4", "nlme", "geepack"
)

missing_packages <- required_packages[
  !vapply(
    required_packages,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]

if (length(missing_packages) > 0L) {
  stop(
    "Workflow check at 02_longitudinal_models.R:43.",
    "install.packages(c(",
    paste(shQuote(missing_packages), collapse = ", "),
    "))"
  )
}

if (!exists("data", inherits = FALSE) || !is.data.frame(data)) {
  stop("Load data first.")
}

show_title <- function(text) {
  cat(
    "\n", strrep("=", 72), "\n",
    text, "\n", strrep("=", 72), "\n",
    sep = ""
  )
}

show_title("Workflow check at 02_longitudinal_models.R:62.")

cat(
  "Workflow check at 02_longitudinal_models.R:65.", nrow(data), "\n",
  "Workflow check at 02_longitudinal_models.R:66.", ncol(data), "\n",
  "Workflow check at 02_longitudinal_models.R:67.", 2L * M_PER_CHAIN, "\n",
  "Workflow check at 02_longitudinal_models.R:68.", SMOKE_TEST, "\n",
  "Workflow check at 02_longitudinal_models.R:69.",
  sep = ""
)





# Input validation
# ============================================================================
# ============================================================================

if (!exists("data", inherits = FALSE) || !is.data.frame(data)) {
  stop("Load data first.")
}

if (!exists("BOUNDARY_DAY") || !exists("show_title")) {
  stop("Workflow check at 02_longitudinal_models.R:86.")
}

raw <- as.data.frame(data)
names(raw) <- trimws(names(raw))

required_columns <- c(
  "ID", "Age", "Day", "Group", "PLT", "ALB"
)

if (anyDuplicated(names(raw))) {
  stop("Duplicate column names.")
}

if (!all(required_columns %in% names(raw))) {
  stop(
    "Missing columns: ",
    paste(
      setdiff(required_columns, names(raw)),
      collapse = ", "
    ),
    "Workflow check at 02_longitudinal_models.R:107."
  )
}

if (nrow(raw) == 0L) {
  stop("Empty input.")
}

exact_duplicate <- duplicated(raw)

raw_row <- seq_len(nrow(raw))

strict_numeric <- function(
    x, variable, allow_aggregation = FALSE) {

  text <- trimws(as.character(x))
  text[is.na(x) | text == ""] <- NA_character_

  if (allow_aggregation) {
    is_aggregation <- !is.na(text) & text == "aggregation"
    text[is_aggregation] <- NA_character_
  }

  value <- suppressWarnings(as.numeric(text))

  bad <- !is.na(text) &
    (is.na(value) | !is.finite(value))

  if (any(bad)) {
stop(
      variable,
      "Workflow check at 02_longitudinal_models.R:138.",
      "Workflow check at 02_longitudinal_models.R:139."
    )
  }

  value
}

d <- data.frame(
  data_row = raw_row,

  ID = trimws(as.character(raw[["ID"]])),

  Day = strict_numeric(
    raw[["Day"]], "Day"
  ),

  Age = strict_numeric(
    raw[["Age"]], "Age"
  ),

  Group = strict_numeric(
    raw[["Group"]], "Group"
  ),

  PLT = strict_numeric(
    raw[["PLT"]], "PLT",
    allow_aggregation = TRUE
  ),

  ALB = strict_numeric(
    raw[["ALB"]], "ALB"
  ),

  stringsAsFactors = FALSE
)

d$aggregation <- !is.na(raw[["PLT"]]) &
  trimws(as.character(raw[["PLT"]])) == "aggregation"

if (anyNA(d$ID) || any(d$ID == "")) {
  stop("Workflow check at 02_longitudinal_models.R:179.")
}

if (
  anyNA(d$Day) ||
  any(d$Day != floor(d$Day)) ||
  any(
    d$Day < BOUNDARY_DAY[1] |
      d$Day > BOUNDARY_DAY[2]
  )
) {
  stop(
    "Workflow check at 02_longitudinal_models.R:191.",
    paste(BOUNDARY_DAY, collapse = "～"),
    "Workflow check at 02_longitudinal_models.R:193."
  )
}

if (any(!is.na(d$Group) & !(d$Group %in% c(0, 1)))) {
  stop("Workflow check at 02_longitudinal_models.R:198.")
}

if (any(d$Age < 0 | d$Age > 120, na.rm = TRUE)) {
  stop("Workflow check at 02_longitudinal_models.R:202.")
}

if (
  any(d$PLT <= 0, na.rm = TRUE) ||
  any(d$ALB <= 0, na.rm = TRUE)
) {
  stop("Workflow check at 02_longitudinal_models.R:209.")
}

cat("Workflow check at 02_longitudinal_models.R:212.")



# Record eligibility
# ============================================================================
# ============================================================================

d$action <- ifelse(
  exact_duplicate,
  "remove_exact_duplicate",
  "keep"
)

patient_ids <- unique(d$ID)

patient_ledger <- do.call(
  rbind,
  lapply(patient_ids, function(id) {

    z <- d[d$ID == id & !exact_duplicate, ]

    ages <- unique(na.omit(z$Age))
    groups <- unique(na.omit(z$Group))

    reason <- if (length(ages) != 1L) {
      "age_missing_or_conflicting"
    } else if (
      length(groups) != 1L || anyNA(z$Group)
    ) {
      "group_missing_or_conflicting"
    } else {
      "eligible_metadata"
    }

    data.frame(
      ID = id,
      metadata_status = reason,
      Age = if (length(ages) == 1L) ages else NA_real_,
      Group = if (length(groups) == 1L) groups else NA_real_,
      stringsAsFactors = FALSE
    )
  })
)

bad_ids <- patient_ledger$ID[
  patient_ledger$metadata_status != "eligible_metadata"
]

d$action[
  d$action == "keep" & d$ID %in% bad_ids
] <- "exclude_patient_metadata"

ix <- which(d$action == "keep")

ambiguous <- duplicated(
  d[ix, c("ID", "Day")]
) | duplicated(
  d[ix, c("ID", "Day")],
  fromLast = TRUE
)

d$action[ix[ambiguous]] <- "exclude_ambiguous_ID_Day"

d$action[
  d$action == "keep" & d$aggregation
] <- "exclude_aggregation_visit"

d$action[
  d$action == "keep" &
    is.na(d$PLT) & is.na(d$ALB)
] <- "no_PLT_or_ALB_measurement"

pre <- d[d$action == "keep", ]

if (nrow(pre) == 0L) {
  stop("Workflow check at 02_longitudinal_models.R:288.")
}

has_observed_PLT <- tapply(
  !is.na(pre$PLT),
  pre$ID,
  any
)

no_PLT_ids <- names(has_observed_PLT)[!has_observed_PLT]

d$action[
  d$action == "keep" & d$ID %in% no_PLT_ids
] <- "no_observed_PLT_for_patient"

show_title("Workflow check at 02_longitudinal_models.R:303.")
print(
  as.data.frame(table(d$action)),
  row.names = FALSE
)



cat("Workflow check at 02_longitudinal_models.R:311.")






# Analysis cohort
# ============================================================================
# ============================================================================

ana <- d[d$action == "keep", ]

if (nrow(ana) == 0L) {
  stop("Workflow check at 02_longitudinal_models.R:325.")
}

ana$Age <- patient_ledger$Age[
  match(ana$ID, patient_ledger$ID)
]

ana <- ana[order(ana$ID, ana$Day), ]
rownames(ana) <- NULL

ana$IDn <- match(
  ana$ID,
  unique(ana$ID)
)

ana$row_key <- seq_len(nrow(ana))

patient_ledger$included <- patient_ledger$ID %in% ana$ID

patient_ledger$analysis_rows <- as.integer(
  table(
    factor(
      ana$ID,
      levels = patient_ledger$ID
    )
  )
)

N_PAT <- length(unique(ana$ID))
N_ROWS <- nrow(ana)

if (N_PAT < 30L || length(unique(ana$Group)) != 2L) {
  stop("Workflow check at 02_longitudinal_models.R:357.")
}

show_title("Workflow check at 02_longitudinal_models.R:360.")
print(
  data.frame(
    stage = c("Original", "Analysis"),
    patients = c(
      length(unique(d$ID)),
      N_PAT
    ),
    rows = c(
      nrow(d),
      N_ROWS
    )
  ),
  row.names = FALSE
)



cat("Workflow check at 02_longitudinal_models.R:378.")




# Descriptive summaries
# ============================================================================
# ============================================================================

baseline_summary <- do.call(
  rbind,
  lapply(0:1, function(g) {

    z <- patient_ledger[
      patient_ledger$included &
        patient_ledger$Group == g,
    ]

    data.frame(
      Group = g,
      Patients = nrow(z),
      Age_mean = mean(z$Age),
      Age_SD = sd(z$Age),
      Median_visits = median(z$analysis_rows),
      One_visit_patients = sum(z$analysis_rows == 1L)
    )
  })
)

show_title("Workflow check at 02_longitudinal_models.R:407.")
print(
  baseline_summary,
  row.names = FALSE
)

coverage <- do.call(
  rbind,
  lapply(sort(unique(d$Day)), function(day) {

    do.call(
      rbind,
      lapply(0:1, function(g) {

        z <- ana[
          ana$Day == day & ana$Group == g,
        ]

        data.frame(
          Day = day,
          Group = g,
          Visits = nrow(z),
          PLT_observed = sum(!is.na(z$PLT)),
          PLT_missing = sum(is.na(z$PLT)),
          ALB_missing = sum(is.na(z$ALB))
        )
      })
    )
  })
)

show_title("Workflow check at 02_longitudinal_models.R:438.")
print(
  coverage,
  row.names = FALSE
)

cat(
  "Workflow check at 02_longitudinal_models.R:445.",
  "Workflow check at 02_longitudinal_models.R:446.",
  "Workflow check at 02_longitudinal_models.R:447.",
  "Workflow check at 02_longitudinal_models.R:448.",
  "Workflow check at 02_longitudinal_models.R:449.",
  "Workflow check at 02_longitudinal_models.R:450.",
  "Workflow check at 02_longitudinal_models.R:451.",
  "Workflow check at 02_longitudinal_models.R:452.",
  "Workflow check at 02_longitudinal_models.R:453.",
  sep = ""
)





# Multilevel multiple imputation
# ============================================================================
# ============================================================================

make_design <- function(z) {

  z$Age10 <- (z$Age - 60) / 10
  z$T <- (z$Day - 1) / 7

  spline_basis <- splines::ns(
    z$Day,
    knots = KNOTS_DAY,
    Boundary.knots = BOUNDARY_DAY,
    intercept = FALSE
  )

  stopifnot(ncol(spline_basis) == 3L)

  z$S1 <- spline_basis[, 1]
  z$S2 <- spline_basis[, 2]
  z$S3 <- spline_basis[, 3]

  z
}

ana <- make_design(ana)

ana$logPLT <- log(ana$PLT)
ana$logALB <- log(ana$ALB)

FIXED <- logPLT ~
  Group * (S1 + S2 + S3) +
  Age10 * (S1 + S2 + S3)

NULL_FIXED <- logPLT ~
  Group + S1 + S2 + S3 +
  Age10 * (S1 + S2 + S3)

X <- model.matrix(
  delete.response(terms(FIXED)),
  data = ana
)

if (qr(X)$rank < ncol(X)) {
  stop("Workflow check at 02_longitudinal_models.R:505.")
}

show_title("Common fixed effects")
print(FIXED)

log_mean <- c(
  logPLT = mean(ana$logPLT, na.rm = TRUE),
  logALB = mean(ana$logALB, na.rm = TRUE)
)

log_sd <- c(
  logPLT = sd(ana$logPLT, na.rm = TRUE),
  logALB = sd(ana$logALB, na.rm = TRUE)
)

if (any(!is.finite(log_sd)) || any(log_sd <= 0)) {
  stop("Workflow check at 02_longitudinal_models.R:522.")
}

mi <- ana[
  c(
    "row_key", "IDn", "Day", "Group",
    "Age10", "T", "S1", "S2", "S3"
  )
]

mi$zPLT <- (
  ana$logPLT - log_mean["logPLT"]
) / log_sd["logPLT"]

mi$zALB <- (
  ana$logALB - log_mean["logALB"]
) / log_sd["logALB"]

IMP_FORMULA <- zPLT + zALB ~
  Group * (S1 + S2 + S3) +
  Age10 * (S1 + S2 + S3) +
  (1 + T | IDn)

if (!anyNA(mi[c("zPLT", "zALB")])) {
  stop("Workflow check at 02_longitudinal_models.R:546.")
}

show_title("Longitudinal imputation model")
print(IMP_FORMULA)

chains <- vector("list", 2L)
completed <- list()

for (ch in 1:2) {

  cat("Workflow check at 02_longitudinal_models.R:557.", ch, "……\n")

  chains[[ch]] <- mitml::panImpute(
    mi,
    formula = IMP_FORMULA,
    n.burn = N_BURN,
    n.iter = N_BETWEEN,
    m = M_PER_CHAIN,
    seed = SEED + ch,
    keep.chains = "full",
    silent = FALSE
  )

  show_title(paste("Workflow check at 02_longitudinal_models.R:570.", ch, "Workflow check at 02_longitudinal_models.R:570."))
  print(summary(chains[[ch]]))

  if (SHOW_PLOTS) {
    plot(
      chains[[ch]],
      print = "sigma",
      export = "none"
    )
  }

  completed <- c(
    completed,
    as.list(
      mitml::mitmlComplete(
        chains[[ch]],
        print = "all"
      )
    )
  )
}

M <- length(completed)

observed_PLT <- !is.na(mi$zPLT)
observed_ALB <- !is.na(mi$zALB)

for (i in seq_len(M)) {

  z <- as.data.frame(completed[[i]])

  if (!"row_key" %in% names(z)) {
    stop("Missing imputation row key.")
  }

  if (
    nrow(z) != nrow(ana) ||
    anyDuplicated(z$row_key) ||
    !setequal(z$row_key, ana$row_key)
  ) {
    stop("Imputation row mismatch.")
  }

  z <- z[match(ana$row_key, z$row_key), ]

  stopifnot(
    isTRUE(
      all.equal(
        z$zPLT[observed_PLT],
        mi$zPLT[observed_PLT],
        tolerance = 1e-10
      )
    ),
    isTRUE(
      all.equal(
        z$zALB[observed_ALB],
        mi$zALB[observed_ALB],
        tolerance = 1e-10
      )
    )
  )

  out <- ana

  out$logPLT <- z$zPLT * log_sd["logPLT"] +
    log_mean["logPLT"]

  out$logALB <- z$zALB * log_sd["logALB"] +
    log_mean["logALB"]

  out$logPLT[observed_PLT] <- ana$logPLT[observed_PLT]
  out$logALB[observed_ALB] <- ana$logALB[observed_ALB]

  out$PLT <- exp(out$logPLT)
  out$ALB <- exp(out$logALB)

  out$PLT[observed_PLT] <- ana$PLT[observed_PLT]
  out$ALB[observed_ALB] <- ana$ALB[observed_ALB]

  out$PLT_imputed <- !observed_PLT
  out$ALB_imputed <- !observed_ALB

  out$imputation <- i
  out$chain <- if (i <= M_PER_CHAIN) 1L else 2L

  stopifnot(
    all(is.finite(out$PLT)),
    all(is.finite(out$ALB)),
    all(out$PLT > 0),
    all(out$ALB > 0)
  )

  completed[[i]] <- out
}

range_review <- do.call(
  rbind,
  lapply(c("PLT", "ALB"), function(v) {

    observed <- ana[[v]]

    imputed <- unlist(
      lapply(completed, function(z) {
        z[[v]][z[[paste0(v, "_imputed")]]]
      }),
      use.names = FALSE
    )

    data.frame(
      Variable = v,
      Observed_min = min(observed, na.rm = TRUE),
      Observed_max = max(observed, na.rm = TRUE),
      Imputed_min = if (length(imputed)) min(imputed) else NA,
      Imputed_median = if (length(imputed)) median(imputed) else NA,
      Imputed_max = if (length(imputed)) max(imputed) else NA
    )
  })
)

show_title("Observed and imputed ranges")
print(range_review, row.names = FALSE)



if (SHOW_PLOTS) {

  old_par <- par(mfrow = c(1, 2))

  for (v in c("logPLT", "logALB")) {

    observed <- ana[[v]]

    imputed <- unlist(
      lapply(completed, function(z) {
        z[[v]][is.na(observed)]
      }),
      use.names = FALSE
    )

    density_observed <- density(na.omit(observed))

    density_imputed <- if (
      length(imputed) > 1L && sd(imputed) > 0
    ) {
      density(imputed)
    } else {
      NULL
    }

    plot(
      density_observed,
      main = v,
      xlab = "Log scale",
      lwd = 2,
      xlim = range(
        c(density_observed$x, density_imputed$x)
      ),
      ylim = range(
        c(0, density_observed$y, density_imputed$y)
      )
    )

    if (!is.null(density_imputed)) {
      lines(density_imputed, col = 2, lwd = 2)
    }

    legend(
      "topright",
      legend = c("Observed", "Imputed"),
      col = 1:2,
      lty = 1,
      bty = "n"
    )
  }

  par(old_par)
}

show_title("Workflow check at 02_longitudinal_models.R:748.")
cat("Workflow check at 02_longitudinal_models.R:749.", M, "Workflow check at 02_longitudinal_models.R:749.")
cat("Workflow check at 02_longitudinal_models.R:750.")



# Imputation validation
validation_summary <- do.call(
  rbind,
  lapply(seq_len(M), function(i) {

    z <- completed[[i]]

    row_ok <- identical(
      as.character(z$row_key),
      as.character(ana$row_key)
    )

    plt_ok <- isTRUE(all.equal(
      as.numeric(z$PLT[observed_PLT]),
      as.numeric(ana$PLT[observed_PLT]),
      tolerance = 0
    ))

    alb_ok <- isTRUE(all.equal(
      as.numeric(z$ALB[observed_ALB]),
      as.numeric(ana$ALB[observed_ALB]),
      tolerance = 0
    ))

    flag_ok <- (
      identical(z$PLT_imputed, !observed_PLT) &&
      identical(z$ALB_imputed, !observed_ALB)
    )

    value_ok <- (
      all(is.finite(z$PLT)) &&
      all(is.finite(z$ALB)) &&
      all(z$PLT > 0) &&
      all(z$ALB > 0)
    )

    log_ok <- (
      isTRUE(all.equal(
        as.numeric(z$logPLT),
        log(as.numeric(z$PLT)),
        tolerance = 1e-10
      )) &&
      isTRUE(all.equal(
        as.numeric(z$logALB),
        log(as.numeric(z$ALB)),
        tolerance = 1e-10
      ))
    )

    data.frame(
      Imputation = i,
      N_rows = nrow(z),
      PLT_imputed_n = sum(z$PLT_imputed),
      ALB_imputed_n = sum(z$ALB_imputed),
      Row_order_OK = row_ok,
      Observed_PLT_unchanged = plt_ok,
      Observed_ALB_unchanged = alb_ok,
      Imputation_flags_OK = flag_ok,
      Values_OK = value_ok,
      Log_values_OK = log_ok,
      All_checks_passed = (
        row_ok && plt_ok && alb_ok &&
        flag_ok && value_ok && log_ok
      )
    )
  })
)

if (!all(validation_summary$All_checks_passed)) {
  print(
    validation_summary[!validation_summary$All_checks_passed, ],
    row.names = FALSE
  )
  stop("Imputation validation failed.")
}

cat("Workflow check at 02_longitudinal_models.R:830.", M, "Workflow check at 02_longitudinal_models.R:830.")

# ----------------------------------------------------------------------------
# ----------------------------------------------------------------------------

missing_summary <- data.frame(
  Variable = c("PLT", "ALB"),
  Total_rows = nrow(ana),
  Observed_n = c(sum(observed_PLT), sum(observed_ALB)),
  Imputed_n_per_dataset = c(
    sum(!observed_PLT),
    sum(!observed_ALB)
  ),
  Missing_percent = round(
    100 * c(mean(!observed_PLT), mean(!observed_ALB)),
    2
  )
)

cat("Workflow check at 02_longitudinal_models.R:849.")
print(missing_summary, row.names = FALSE)

# ----------------------------------------------------------------------------
# ----------------------------------------------------------------------------

range_review <- do.call(
  rbind,
  lapply(c("PLT", "ALB"), function(v) {

    observed <- ana[[v]][!is.na(ana[[v]])]

    imputed <- unlist(
      lapply(completed, function(z) {
        z[[v]][z[[paste0(v, "_imputed")]]]
      }),
      use.names = FALSE
    )

    q_value <- function(x, p) {
      if (!length(x)) return(NA_real_)
      as.numeric(quantile(x, probs = p, names = FALSE))
    }

    data.frame(
      Variable = v,
      Observed_min = min(observed),
      Observed_P2.5 = q_value(observed, 0.025),
      Observed_median = median(observed),
      Observed_P97.5 = q_value(observed, 0.975),
      Observed_max = max(observed),
      Imputed_min = if (length(imputed)) min(imputed) else NA_real_,
      Imputed_P2.5 = q_value(imputed, 0.025),
      Imputed_median = if (length(imputed)) {
        median(imputed)
      } else {
        NA_real_
      },
      Imputed_P97.5 = q_value(imputed, 0.975),
      Imputed_max = if (length(imputed)) max(imputed) else NA_real_
    )
  })
)

cat("Workflow check at 02_longitudinal_models.R:893.")
print(range_review, row.names = FALSE, digits = 6)

# ----------------------------------------------------------------------------


# Model input checks
stopifnot(
  length(completed) == 2L * M_PER_CHAIN,
  exists("FIXED"),
  exists("NULL_FIXED"),
  exists("show_title"),
  requireNamespace("lme4", quietly = TRUE),
  requireNamespace("geepack", quietly = TRUE)
)

M <- length(completed)

completed <- lapply(completed, function(z) {
  z[order(z$IDn, z$Day), , drop = FALSE]
})



# Model fitting
# ============================================================================
# ============================================================================

MODEL_NAMES <- c(
  "M1_RI",
  "M2_RS_PRIMARY",
  "M3_GEE"
)

fit_one <- function(z, model, reduced = FALSE) {

  fixed_formula <- if (reduced) NULL_FIXED else FIXED

  if (model %in% c("M1_RI", "M2_RS_PRIMARY")) {

    model_formula <- if (model == "M1_RI") {
      update(fixed_formula, . ~ . + (1 | IDn))
    } else {
      update(fixed_formula, . ~ . + (1 + T | IDn))
    }

    return(
      lme4::lmer(
        model_formula,
        data = z,
        REML = TRUE,
        na.action = na.fail,
        control = lme4::lmerControl(
          optimizer = "bobyqa",
          optCtrl = list(maxfun = 200000)
        )
      )
    )
  }

  if (model == "M3_GEE") {
    return(
      geepack::geeglm(
        fixed_formula,
        data = z,
        id = IDn,
        waves = Day,
        family = gaussian(),
        corstr = "independence",
        std.err = "san.se"
      )
    )
  }

  stop("Unknown model.")
}

get_bv <- function(fit) {

  if (inherits(fit, "merMod")) {
    return(
      list(
        b = lme4::fixef(fit),
        V = as.matrix(vcov(fit))
      )
    )
  }

  if (inherits(fit, "geeglm")) {

    b <- coef(fit)
    V <- fit$geese$vbeta
    dimnames(V) <- list(names(b), names(b))

    return(list(b = b, V = V))
  }

  if (inherits(fit, "lme")) {
    return(
      list(
        b = nlme::fixed.effects(fit),
        V = as.matrix(vcov(fit))
      )
    )
  }

  stop("Unsupported model object.")
}

safe_fit <- function(z, model, reduced = FALSE) {

  warning_text <- character()

  fit <- tryCatch(
    withCallingHandlers(
      fit_one(z, model, reduced),
      warning = function(w) {
        warning_text <<- c(
          warning_text,
          conditionMessage(w)
        )
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) e
  )

  if (inherits(fit, "error")) {
    return(
      list(
        fit = NULL,
        ok = FALSE,
        singular = NA,
        note = conditionMessage(fit)
      )
    )
  }

  singular <- FALSE

  if (inherits(fit, "merMod")) {

    singular <- lme4::isSingular(fit, tol = 1e-4)
    convergence_messages <- fit@optinfo$conv$lme4$messages

    converged <- is.null(convergence_messages) &&
      all(fit@optinfo$conv$opt == 0)

    warning_text <- c(
      warning_text,
      convergence_messages
    )

  } else {

    converged <- isTRUE(fit$geese$error == 0)

  }

  bv <- get_bv(fit)

  valid <- all(is.finite(bv$b)) &&
    all(is.finite(bv$V)) &&
    all(diag(bv$V) > 0)

  list(
    fit = fit,
    ok = converged && valid,
    singular = singular,
    note = paste(warning_text, collapse = " | ")
  )
}

fits <- list()
nullfits <- list()
status_list <- list()

for (model in MODEL_NAMES) {

  full_list <- vector("list", M)
  reduced_list <- vector("list", M)

  for (i in seq_len(M)) {

    full_result <- safe_fit(
      completed[[i]], model, reduced = FALSE
    )

    reduced_result <- safe_fit(
      completed[[i]], model, reduced = TRUE
    )

    full_list[i] <- list(full_result$fit)
    reduced_list[i] <- list(reduced_result$fit)

    status_list[[length(status_list) + 1L]] <- data.frame(
      Model = model,
      Imputation = i,
      Full_ok = full_result$ok,
      Reduced_ok = reduced_result$ok,
      Full_singular = full_result$singular,
      Reduced_singular = reduced_result$singular,
      Note = paste(
        full_result$note,
        reduced_result$note,
        sep = " || "
      ),
      stringsAsFactors = FALSE
    )
  }

  fits[[model]] <- full_list
  nullfits[[model]] <- reduced_list

  cat("Completed model: ", model, "\n")
}

fit_status <- do.call(rbind, status_list)

usable <- setNames(
  vapply(MODEL_NAMES, function(model) {

    s <- fit_status[fit_status$Model == model, ]

    all(s$Full_ok & s$Reduced_ok) &&
      !any(
        s$Full_singular | s$Reduced_singular,
        na.rm = TRUE
      )

  }, logical(1)),
  MODEL_NAMES
)

fit_summary <- do.call(
  rbind,
  lapply(MODEL_NAMES, function(model) {

    s <- fit_status[fit_status$Model == model, ]

    data.frame(
      Model = model,
      Total_imputations = nrow(s),
      Failed_full = sum(!s$Full_ok),
      Failed_reduced = sum(!s$Reduced_ok),
      Singular_full = sum(s$Full_singular, na.rm = TRUE),
      Singular_reduced = sum(s$Reduced_singular, na.rm = TRUE),
      Eligible_for_pooling = usable[[model]]
    )
  })
)

show_title("Model fit status")
print(fit_summary, row.names = FALSE)

problem_rows <- with(
  fit_status,
  !Full_ok | !Reduced_ok |
    Full_singular %in% TRUE |
    Reduced_singular %in% TRUE |
    Note != " || "
)

if (any(problem_rows)) {
  show_title("Workflow check at 02_longitudinal_models.R:1157.")
  print(
    fit_status[problem_rows, ],
    row.names = FALSE
  )
}

if (!all(usable)) {
  warning(
    "Failed or singular fits: no partial pooling."
  )
}

cat("Workflow check at 02_longitudinal_models.R:1170.")




# Rubin pooling and contrasts
# ============================================================================
# ============================================================================

pool_scalar <- function(q, u) {

  m <- length(q)

  stopifnot(
    m > 1L,
    length(u) == m,
    all(is.finite(q)),
    all(is.finite(u)),
    all(u >= 0)
  )

  estimate <- mean(q)
  W <- mean(u)
  B <- var(q)

  total_variance <- W + (1 + 1/m) * B

  if (total_variance <= 0) {
    stop("Nonpositive pooled variance.")
  }

  SE <- sqrt(total_variance)
  lambda <- (1 + 1/m) * B / total_variance

  df <- if (lambda > 0) {
    (m - 1) / lambda^2
  } else {
    Inf
  }

  critical_value <- qt(0.975, df = df)

  data.frame(
    Beta = estimate,
    SE = SE,
    df = df,
    P = 2 * pt(
      abs(estimate / SE),
      df = df,
      lower.tail = FALSE
    ),
    Log_lower = estimate - critical_value * SE,
    Log_upper = estimate + critical_value * SE,
    Within_variance = W,
    Between_variance = B,
    Lambda = lambda,
    MCSE_approx = sqrt(B/m),
    MCSE_over_SE = sqrt(B/m) / SE
  )
}

pool_fixed <- function(model_list) {

  extracted <- lapply(model_list, get_bv)
  coefficient_names <- names(extracted[[1]]$b)

  do.call(
    rbind,
    lapply(coefficient_names, function(term) {

      q <- vapply(
        extracted,
        function(x) unname(x$b[term]),
        numeric(1)
      )

      u <- vapply(
        extracted,
        function(x) unname(x$V[term, term]),
        numeric(1)
      )

      data.frame(
        Term = term,
        pool_scalar(q, u),
        row.names = NULL
      )
    })
  )
}

newX <- function(days, group, age = 60) {

  newdata <- make_design(
    data.frame(
      Day = days,
      Group = group,
      Age = age
    )
  )

  model.matrix(
    delete.response(terms(FIXED)),
    data = newdata
  )
}

pool_contrast <- function(model_list, L) {

  extracted <- lapply(model_list, get_bv)

  q <- vapply(extracted, function(x) {
    weights <- L[names(x$b)]
    sum(weights * x$b)
  }, numeric(1))

  u <- vapply(extracted, function(x) {
    weights <- L[names(x$b)]
    drop(t(weights) %*% x$V %*% weights)
  }, numeric(1))

  result <- pool_scalar(q, u)

  result$Ratio_or_GM <- exp(result$Beta)
  result$Lower <- exp(result$Log_lower)
  result$Upper <- exp(result$Log_upper)

  result
}

day_start <- CONTRAST_DAYS[1]
day_end <- CONTRAST_DAYS[2]

L_change <- drop(
  (newX(day_end, 1) - newX(day_start, 1)) -
    (newX(day_end, 0) - newX(day_start, 0))
)

names(L_change) <- colnames(newX(day_start, 0))

pooled_coefficients <- list()
global_tests <- list()
change_results <- list()
trajectory_results <- list()

for (model in MODEL_NAMES[usable]) {

  model_list <- fits[[model]]

  show_title(paste("Pooled fixed effects: ", model))

  pooled_coefficients[[model]] <- pool_fixed(model_list)

  print(
    pooled_coefficients[[model]],
    row.names = FALSE,
    digits = 5
  )

  show_title(
    paste("Global group-by-time D1 test: ", model)
  )

  global_tests[[model]] <- tryCatch(
    mitml::testModels(
      model_list,
      nullfits[[model]],
      method = "D1"
    ),
    error = function(e) e
  )

  print(global_tests[[model]])

  if (inherits(global_tests[[model]], "error")) {
    warning(
      model,
      "D1 failed; individual spline p-values are not substitutes."
    )
  }

  contrast_result <- pool_contrast(
    model_list, L_change
  )

  contrast_result$Model <- model
  change_results[[model]] <- contrast_result

  if (contrast_result$MCSE_over_SE > 0.10) {
    warning(
      model,
      "Workflow check at 02_longitudinal_models.R:1361.",
      "Workflow check at 02_longitudinal_models.R:1362."
    )
  }

  trajectory <- do.call(
    rbind,
    lapply(0:1, function(g) {

      do.call(
        rbind,
        lapply(sort(unique(ana$Day)), function(day) {

          L <- drop(newX(day, g))
          names(L) <- colnames(newX(day, g))

          result <- pool_contrast(model_list, L)

          result$P <- NA_real_
          result$Day <- day
          result$Group <- g

          result
        })
      )
    })
  )

  trajectory_results[[model]] <- trajectory

  if (SHOW_PLOTS) {

    plot(
      NA,
      xlim = range(ana$Day),
      ylim = range(
        c(trajectory$Lower, trajectory$Upper)
      ),
      xlab = "Day",
      ylab = "Platelet geometric mean at age 60",
      main = model
    )

    for (g in 0:1) {

      z <- trajectory[trajectory$Group == g, ]
      colour <- c("#176B87", "#C45B32")[g + 1L]

      lines(
        z$Day, z$Ratio_or_GM,
        type = "b",
        pch = 19,
        col = colour,
        lwd = 2
      )

      arrows(
        z$Day, z$Lower,
        z$Day, z$Upper,
        angle = 90,
        code = 3,
        length = 0.03,
        col = colour
      )
    }

    legend(
      "topleft",
      c("Group 0", "Group 1"),
      col = c("#176B87", "#C45B32"),
      lty = 1,
      pch = 19,
      bty = "n"
    )
  }
}

change_table <- if (length(change_results)) {
  do.call(rbind, change_results)
} else {
  data.frame()
}

show_title("Ratio of changes between groups")

if (nrow(change_table)) {

  print(
    change_table[
      c(
        "Model", "Beta", "SE",
        "Ratio_or_GM", "Lower", "Upper", "P",
        "MCSE_over_SE"
      )
    ],
    row.names = FALSE,
    digits = 5
  )

} else {

  cat("Workflow check at 02_longitudinal_models.R:1462.")

}

cat("Workflow check at 02_longitudinal_models.R:1466.")






# Primary model diagnostics
# ============================================================================
# ============================================================================

if (isTRUE(usable[["M2_RS_PRIMARY"]])) {

  main_fits <- fits[["M2_RS_PRIMARY"]]

  individual_contrasts <- vapply(
    main_fits,
    function(fit) {
      bv <- get_bv(fit)
      sum(L_change[names(bv$b)] * bv$b)
    },
    numeric(1)
  )

  chain_contrasts <- data.frame(
    Imputation = seq_len(M),
    Chain = rep(1:2, each = M_PER_CHAIN),
    Beta = individual_contrasts
  )

  show_title("Workflow check at 02_longitudinal_models.R:1496.")

  print(
    aggregate(
      Beta ~ Chain,
      data = chain_contrasts,
      FUN = function(x) {
        c(Mean = mean(x), SD = sd(x))
      }
    ),
    row.names = FALSE
  )

  if (SHOW_PLOTS) {

    plot(
      chain_contrasts$Imputation,
      chain_contrasts$Beta,
      col = chain_contrasts$Chain,
      pch = 19,
      xlab = "Imputation",
      ylab = "Log change-ratio estimate",
      main = "Main contrast across imputations"
    )

    legend(
      "topright",
      c("Chain 1", "Chain 2"),
      col = 1:2,
      pch = 19,
      bty = "n"
    )

    old_par <- par(mfrow = c(1, 2))

    for (i in seq_len(min(3L, M))) {

      fit <- main_fits[[i]]
      scaled_residuals <- residuals(fit) / sigma(fit)

      plot(
        fitted(fit),
        scaled_residuals,
        xlab = "Fitted",
        ylab = "Scaled residual",
        main = paste("Imputation", i)
      )

      abline(h = 0, lty = 2)

      qqnorm(
        scaled_residuals,
        main = paste("Residual QQ: imputation", i)
      )

      qqline(scaled_residuals)
    }

    par(old_par)
  }

  random_effects <- do.call(
    rbind,
    lapply(seq_len(M), function(i) {

      z <- as.data.frame(
        lme4::VarCorr(main_fits[[i]])
      )

      z$Imputation <- i
      z
    })
  )

  show_title("Workflow check at 02_longitudinal_models.R:1570.")

  print(
    random_effects[
      random_effects$Imputation <= 3L,
    ],
    row.names = FALSE,
    digits = 5
  )

} else {

  cat("Workflow check at 02_longitudinal_models.R:1582.")

}

cat("Workflow check at 02_longitudinal_models.R:1586.")



# Observed-data sensitivity
# ============================================================================
# ============================================================================

observed_results <- list()

if (RUN_OBSERVED_MODELS) {

  obs <- ana[!is.na(ana$logPLT), ]

  show_title("Observed-data analysis")

  cat(
    "Workflow check at 02_longitudinal_models.R:1603.", length(unique(obs$IDn)),
    "Workflow check at 02_longitudinal_models.R:1604.", nrow(obs), "\n"
  )

  observed_m2 <- safe_fit(
    obs,
    "M2_RS_PRIMARY",
    reduced = FALSE
  )

  if (
    observed_m2$ok &&
    !isTRUE(observed_m2$singular)
  ) {

    observed_results[["M2_observed"]] <- observed_m2$fit

    show_title("Workflow check at 02_longitudinal_models.R:1620.")
    print(summary(observed_m2$fit))

  } else {

    cat(
      "Workflow check at 02_longitudinal_models.R:1626.",
      observed_m2$note,
      "Workflow check at 02_longitudinal_models.R:1628.",
      observed_m2$singular,
      "\n"
    )

  }

  m4_warnings <- character()

  observed_m4 <- tryCatch(
    withCallingHandlers(
      nlme::lme(
        fixed = FIXED,
        random = ~ 1 + T | IDn,
        correlation = nlme::corCAR1(
          value = 0.3,
          form = ~ Day | IDn
        ),
        data = obs,
        method = "REML",
        na.action = na.fail,
        control = nlme::lmeControl(
          maxIter = 200,
          msMaxIter = 300,
          niterEM = 50,
          returnObject = FALSE
        )
      ),
      warning = function(w) {
        m4_warnings <<- c(
          m4_warnings,
          conditionMessage(w)
        )
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) e
  )

  if (inherits(observed_m4, "error")) {

    cat(
      "Workflow check at 02_longitudinal_models.R:1670.",
      conditionMessage(observed_m4),
      "\n"
    )

  } else {

    show_title("Workflow check at 02_longitudinal_models.R:1677.")
    print(summary(observed_m4))

    bv4 <- get_bv(observed_m4)

    covariance_ok <- all(is.finite(bv4$b)) &&
      all(is.finite(bv4$V)) &&
      all(diag(bv4$V) > 0)

    variance_parameter_ok <-
      is.matrix(observed_m4$apVar) &&
      all(is.finite(observed_m4$apVar))

    if (length(m4_warnings)) {
      cat("Workflow check at 02_longitudinal_models.R:1691.")
      print(m4_warnings)
    }

    if (
      covariance_ok &&
      variance_parameter_ok &&
      length(m4_warnings) == 0L
    ) {

      observed_results[["M4_CAR1_observed"]] <- observed_m4

    } else {

      cat(
        "Workflow check at 02_longitudinal_models.R:1706.",
        "Workflow check at 02_longitudinal_models.R:1707.",
        sep = ""
      )

    }
  }

  if (length(observed_results)) {

    observed_contrasts <- do.call(
      rbind,
      lapply(names(observed_results), function(model) {

        bv <- get_bv(observed_results[[model]])
        L <- L_change[names(bv$b)]

        estimate <- sum(L * bv$b)
        SE <- sqrt(drop(t(L) %*% bv$V %*% L))

        data.frame(
          Model = model,
          Beta = estimate,
          SE = SE,
          Ratio = exp(estimate),
          Lower = exp(estimate - 1.96 * SE),
          Upper = exp(estimate + 1.96 * SE),
          P_asymptotic = 2 * pnorm(
            abs(estimate / SE),
            lower.tail = FALSE
          )
        )
      })
    )

    show_title("Workflow check at 02_longitudinal_models.R:1741.")

    print(
      observed_contrasts,
      row.names = FALSE,
      digits = 5
    )
  }

} else {

  cat("Workflow check at 02_longitudinal_models.R:1752.")

}

cat("Workflow check at 02_longitudinal_models.R:1756.")







# Delta sensitivity
# ============================================================================
# ============================================================================

delta_results <- list()

if (
  RUN_DELTA_SENSITIVITY &&
  isTRUE(usable[["M2_RS_PRIMARY"]])
) {

  target <- ana$Group == 1 & is.na(ana$logPLT)

  show_title("MNAR delta sensitivity")

  cat(
    "Workflow check at 02_longitudinal_models.R:1780.",
    sum(target), "\n"
  )

  if (sum(target) == 0L) {

    cat("Workflow check at 02_longitudinal_models.R:1786.")

  } else {

    for (multiplier in c(0.8, 1, 1.2)) {

      if (multiplier == 1) {

        result <- pool_contrast(
          fits[["M2_RS_PRIMARY"]],
          L_change
        )

      } else {

        sensitivity_fits <- vector("list", M)
        all_ok <- TRUE

        for (i in seq_len(M)) {

          z <- completed[[i]]

          z$logPLT[target] <-
            z$logPLT[target] + log(multiplier)

          z$PLT[target] <- exp(z$logPLT[target])

          fitted <- safe_fit(
            z,
            "M2_RS_PRIMARY",
            reduced = FALSE
          )

          sensitivity_fits[i] <- list(fitted$fit)

          if (!fitted$ok || isTRUE(fitted$singular)) {
            all_ok <- FALSE
          }
        }

        if (!all_ok) {
          warning(
            "Workflow check at 02_longitudinal_models.R:1828.", multiplier,
            "Workflow check at 02_longitudinal_models.R:1829."
          )
          next
        }

        result <- pool_contrast(
          sensitivity_fits,
          L_change
        )
      }

      result$Multiplier <- multiplier
      result$Affected_visits <- sum(target)

      delta_results[[as.character(multiplier)]] <- result
    }

    if (length(delta_results)) {

      delta_table <- do.call(rbind, delta_results)

      print(
        delta_table[
          c(
            "Multiplier", "Affected_visits",
            "Beta", "SE", "Ratio_or_GM",
            "Lower", "Upper", "P"
          )
        ],
        row.names = FALSE,
        digits = 5
      )
    }
  }

} else {

  cat(
    "Workflow check at 02_longitudinal_models.R:1867.",
    "Workflow check at 02_longitudinal_models.R:1868.",
    sep = ""
  )

}

show_title("Workflow check at 02_longitudinal_models.R:1874.")

cat(
  "Workflow check at 02_longitudinal_models.R:1877.",
  "Workflow check at 02_longitudinal_models.R:1878.",
  "Workflow check at 02_longitudinal_models.R:1879.",
  "Workflow check at 02_longitudinal_models.R:1880.",
  "Workflow check at 02_longitudinal_models.R:1881.",
  "Workflow check at 02_longitudinal_models.R:1882.",
  "Workflow check at 02_longitudinal_models.R:1883.",
  "Workflow check at 02_longitudinal_models.R:1884.",
  "Workflow check at 02_longitudinal_models.R:1885.",
  "Workflow check at 02_longitudinal_models.R:1886.",
  "Workflow check at 02_longitudinal_models.R:1887.",
  "Workflow check at 02_longitudinal_models.R:1888.",
  "Workflow check at 02_longitudinal_models.R:1889.",
  "Workflow check at 02_longitudinal_models.R:1890.",
  sep = ""
)

if (!isTRUE(usable[["M2_RS_PRIMARY"]])) {
  warning(
    "Primary model failed fit checks; no primary MI inference."
  )
}

if (SMOKE_TEST) {
  warning(
    "Smoke test only; do not interpret estimates."
  )
}


