# Exploratory analysis (synthetic input only)
# Stage 1
# ============================================================================
# ============================================================================

required_packages <- c("dplyr", "tidyr", "ggplot2", "lme4")

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages)) {
  stop(
    "Workflow check at 01_exploration.R:14.",
    paste(shQuote(missing_packages), collapse = ", "),
    "))"
  )
}

library(dplyr)
library(tidyr)
library(ggplot2)

if (!exists("data6") || !is.data.frame(data6)) {
  stop("Load data6 first.")
}

EDA6 <- list(
  tables = list(),
  plots = list(),
  models = list()
)

CFG6 <- list(
  seed = 20261111L,
  boundary = c(1, 14),
  knots = c(4, 8),

  show_plots = FALSE,

  run_mi = FALSE,
  mi_targets = c("PLT", "ALB"),
  mi_m_per_chain = 25L,
  mi_burn = 5000L,
  mi_between = 200L,

  min_patients = 80L,
  min_per_group = 25L,
  min_repeated_patients = 30L,

  save_results = FALSE,
  output_base = getwd()
)

set.seed(CFG6$seed)

META6 <- c("ID", "Age", "Baseline_flag", "Day", "Group")

MARKERS6 <- c(
  "log10_Marker_X", "cTnI", "hsCRP", "Ferritin",
  "PCT", "TNF_alpha", "IL_1beta", "IL_2R",
  "IL_8", "IL_10", "IL_6", "PLT",
  "Lymphocytes_count", "Lymphocytes_pct",
  "Neutrophils_count", "Neutrophils_pct",
  "RBC", "Hemoglobin", "WBC", "Lipase",
  "Amylopsin", "PT", "APTT", "Fibrinogen", "TT",
  "ALP", "LDH", "ALT", "AST", "Triglyceride",
  "Total_protein", "Globulin", "ALB",
  "eGFR", "Creatinine", "Uric_acid", "Urea", "CK_MB"
)

REVIEW6 <- c(
  "Lymphocytes_count", "Triglyceride",
  "Amylopsin", "IL_8",
  "log10_Marker_X", "PCT", "Ferritin",
  "TNF_alpha", "IL_1beta", "IL_2R", "IL_10", "IL_6",
  "LDH", "ALT", "Lipase", "PT", "APTT", "TT", "CK_MB"
)

RELEASED6 <- character(0)

BLOCKED6 <- setdiff(REVIEW6, RELEASED6)

RAW_SCALE6 <- c(
  "log10_Marker_X", "Lymphocytes_pct", "Neutrophils_pct",
  "RBC", "Hemoglobin", "Total_protein",
  "Globulin", "ALB", "eGFR"
)

EDA6$tables$dictionary <- tibble(
  Variable = MARKERS6,
  Scale = ifelse(MARKERS6 %in% RAW_SCALE6, "raw", "log"),
  Review_pending = MARKERS6 %in% BLOCKED6
)

title6 <- function(x) {
  cat("\n", strrep("=", 72), "\n", x, "\n", sep = "")
}

q6 <- function(x, p) {
  x <- x[is.finite(x)]
  if (!length(x)) return(NA_real_)
  as.numeric(quantile(x, probs = p, names = FALSE))
}

one_value6 <- function(x) {
  z <- unique(x[!is.na(x)])
  if (length(z) == 1L) z else NA_real_
}

show6 <- function(x, n = 30L) invisible(NULL)

put_plot6 <- function(name, p) {
  EDA6$plots[[name]] <<- p
  if (isTRUE(CFG6$show_plots)) print(p)
}

show6(EDA6$tables$dictionary, n = Inf)





# Stage 2
# ============================================================================
# ============================================================================

raw6 <- as.data.frame(data6)
names(raw6) <- trimws(names(raw6))

if (anyDuplicated(names(raw6))) stop("Duplicate column names.")

needed6 <- c(META6, MARKERS6)

if (!all(needed6 %in% names(raw6))) {
  stop(
    "Missing columns: ",
    paste(setdiff(needed6, names(raw6)), collapse = ", ")
  )
}

if (!nrow(raw6)) stop("Empty input.")


source6 <- seq_len(nrow(raw6))
duplicate6 <- duplicated(raw6)

d6 <- raw6[needed6]
d6$ID <- trimws(as.character(d6$ID))
d6$ID[d6$ID == ""] <- NA_character_
d6$Source_row <- source6

cell_list6 <- list()

for (v in setdiff(needed6, "ID")) {

  txt <- trimws(as.character(raw6[[v]]))
  blank <- is.na(raw6[[v]]) | txt == ""

  missing_token <- !blank &
    toupper(txt) %in% c("NA", "N/A", "NULL", "----", "--")

  val <- suppressWarnings(as.numeric(txt))

  unresolved <- !blank & !missing_token &
    (is.na(val) | !is.finite(val))

  reason <- rep(NA_character_, length(txt))
  reason[missing_token] <- "explicit_missing_token"
  reason[unresolved] <- "unresolved_text"
  reason[unresolved & grepl("\\+\\+\\+", txt)] <- "multiple_values"
  reason[unresolved & grepl("^[<>≤≥]", txt)] <- "censored_text"
  reason[unresolved & txt == "aggregation"] <- "aggregation"

  val[blank | missing_token | unresolved] <- NA_real_

  invalid <- rep(FALSE, length(val))

  if (v == "Age") {
    invalid <- !is.na(val) & (val < 0 | val > 120)
  }

  if (v %in% c("Group", "Baseline_flag")) {
    invalid <- !is.na(val) & !(val %in% c(0, 1))
  }

  if (v == "Day") {
    invalid <- !is.na(val) & (val < 1 | val != floor(val))
  }

  if (v %in% setdiff(MARKERS6, "log10_Marker_X")) {
    invalid <- !is.na(val) & val < 0
  }

  if (v %in% c("Lymphocytes_pct", "Neutrophils_pct")) {
    invalid <- !is.na(val) & (val < 0 | val > 100)
  }

  reason[invalid] <- "outside_field_domain"
  val[invalid] <- NA_real_

  d6[[v]] <- val
  flag <- !is.na(reason)

  if (any(flag)) {
    cell_list6[[v]] <- tibble(
      Source_row = source6[flag],
      ID = d6$ID[flag],
      Variable = v,
      Original = txt[flag],
      Reason = reason[flag]
    )
  }
}

cell6 <- bind_rows(
  tibble(
    Source_row = integer(), ID = character(),
    Variable = character(), Original = character(),
    Reason = character()
  ),
  bind_rows(cell_list6)
)

EDA6$tables$cell_audit <- cell6

EDA6$tables$exact_duplicates <- tibble(
  Source_row = source6[duplicate6]
)

nd6 <- d6[!duplicate6, ]

EDA6$tables$invalid_keys <- nd6 %>%
  filter(is.na(ID) | is.na(Day))

meta_source6 <- nd6 %>% filter(!is.na(ID))

EDA6$tables$metadata_audit <- meta_source6 %>%
  select(ID, Age, Group, Baseline_flag) %>%
  pivot_longer(-ID, names_to = "Variable", values_to = "Value") %>%
  group_by(ID, Variable) %>%
  summarise(
    Distinct_values = n_distinct(Value, na.rm = TRUE),
    Values = paste(
      sort(unique(Value[!is.na(Value)])),
      collapse = ";"
    ),
    .groups = "drop"
  )

meta6 <- meta_source6 %>%
  group_by(ID) %>%
  summarise(
    across(c(Age, Group, Baseline_flag), one_value6),
    .groups = "drop"
  )

key6 <- nd6 %>% filter(!is.na(ID), !is.na(Day))

conflict6 <- key6 %>%
  select(ID, Day, all_of(MARKERS6)) %>%
  pivot_longer(
    all_of(MARKERS6),
    names_to = "Variable", values_to = "Value"
  ) %>%
  group_by(ID, Day, Variable) %>%
  summarise(
    Source_records = n(),
    Distinct_values = n_distinct(Value, na.rm = TRUE),
    Values = paste(
      sort(unique(Value[!is.na(Value)])),
      collapse = ";"
    ),
    .groups = "drop"
  ) %>%
  filter(Source_records > 1, Distinct_values > 1)

EDA6$tables$duplicate_cell_conflicts <- conflict6

clean6 <- key6 %>%
  group_by(ID, Day) %>%
  summarise(
    Source_rows = paste(Source_row, collapse = ";"),
    N_source_records = n(),
    across(all_of(MARKERS6), one_value6),
    .groups = "drop"
  ) %>%
  left_join(meta6, by = "ID") %>%
  arrange(ID, Day) %>%
  mutate(
    Row_key = row_number(),
    IDn = match(ID, unique(ID)),
    Group_label = ifelse(
      is.na(Group), "Unknown", paste0("Group ", Group)
    )
  )

clean6$Any_marker <- rowSums(
  !is.na(clean6[MARKERS6])
) > 0

unresolved_cells6 <- cell6 %>%
  filter(Reason != "explicit_missing_token") %>%
  left_join(d6 %>% select(Source_row, Day), by = "Source_row") %>%
  select(ID, Day, Variable, Reason)

unresolved_cells6 <- bind_rows(
  unresolved_cells6,
  conflict6 %>%
    transmute(ID, Day, Variable, Reason = "same_day_conflict")
) %>%
  distinct()

EDA6$tables$unresolved_cells <- unresolved_cells6

EDA6$tables$sample_flow <- tibble(
  Item = c(
    "Original rows",
    "Original valid IDs",
    "Exact duplicate rows",
    "Invalid key rows after deduplication",
    "Reconciled patient-day rows",
    "Patients with valid patient-day records",
    "Patient-day rows without any numeric marker"
  ),
  N = c(
    nrow(raw6),
    n_distinct(d6$ID, na.rm = TRUE),
    sum(duplicate6),
    nrow(EDA6$tables$invalid_keys),
    nrow(clean6),
    n_distinct(clean6$ID),
    sum(!clean6$Any_marker)
  )
)

EDA6$clean <- clean6

long6 <- clean6 %>%
  select(
    ID, IDn, Row_key, Day, Age, Group,
    Group_label, Baseline_flag,
    all_of(MARKERS6)
  ) %>%
  pivot_longer(
    all_of(MARKERS6),
    names_to = "Variable", values_to = "Value"
  )

EDA6$long <- long6

title6("Sample flow")
show6(EDA6$tables$sample_flow)

title6("Invalid cells")
show6(cell6, n = Inf)

title6("Missing or conflicting metadata")
show6(
  filter(EDA6$tables$metadata_audit, Distinct_values != 1),
  n = Inf
)

title6("Conflicting same-day values")
show6(conflict6, n = Inf)






# Stage 3
# ============================================================================
# ============================================================================

repeats6 <- long6 %>%
  group_by(ID, Variable) %>%
  summarise(
    N_observed = sum(!is.na(Value)),
    .groups = "drop"
  )

repeat_summary6 <- repeats6 %>%
  group_by(Variable) %>%
  summarise(
    Patients_none = sum(N_observed == 0),
    Patients_once = sum(N_observed == 1),
    Patients_2plus = sum(N_observed >= 2),
    Patients_3plus = sum(N_observed >= 3),
    .groups = "drop"
  )

summary6 <- long6 %>%
  group_by(Variable) %>%
  summarise(
    Existing_records = n(),
    Observed = sum(!is.na(Value)),
    Missing = sum(is.na(Value)),
    Missing_pct = 100 * mean(is.na(Value)),
    Patients_observed = n_distinct(ID[!is.na(Value)]),
    Min = q6(Value, 0),
    P2.5 = q6(Value, 0.025),
    Q1 = q6(Value, 0.25),
    Median = q6(Value, 0.5),
    Q3 = q6(Value, 0.75),
    P97.5 = q6(Value, 0.975),
    Max = q6(Value, 1),
    .groups = "drop"
  ) %>%
  left_join(repeat_summary6, by = "Variable") %>%
  left_join(EDA6$tables$dictionary, by = "Variable")

coverage6 <- long6 %>%
  group_by(Variable, Group_label, Day) %>%
  summarise(
    Existing_records = n(),
    Observed = sum(!is.na(Value)),
    Missing = sum(is.na(Value)),
    Missing_pct = 100 * mean(is.na(Value)),
    .groups = "drop"
  )

observation6 <- clean6 %>%
  group_by(ID) %>%
  summarise(
    First_record_day = min(Day),
    Last_record_day = max(Day),
    N_record_days = n(),
    N_days_any_marker = sum(Any_marker),
    .groups = "drop"
  ) %>%
  left_join(meta6, by = "ID")

heaping6 <- long6 %>%
  filter(!is.na(Value)) %>%
  count(Variable, Value, name = "Frequency") %>%
  group_by(Variable) %>%
  mutate(Observed_total = sum(Frequency)) %>%
  slice_max(Frequency, n = 5, with_ties = FALSE) %>%
  mutate(Percent = 100 * Frequency / Observed_total) %>%
  ungroup()

equality6 <- bind_rows(lapply(
  combn(MARKERS6, 2, simplify = FALSE),
  function(v) {
    x <- clean6[[v[1]]]
    y <- clean6[[v[2]]]
    ok <- is.finite(x) & is.finite(y)

    tibble(
      Variable1 = v[1], Variable2 = v[2],
      Paired_records = sum(ok),
      Equal_records = sum(x[ok] == y[ok]),
      Equal_pct = if (any(ok)) {
        100 * mean(x[ok] == y[ok])
      } else NA_real_
    )
  }
)) %>%
  arrange(desc(Equal_pct))

consistency6 <- clean6 %>%
  transmute(
    ID, Day,
    Lymph_count_above_WBC = Lymphocytes_count > WBC,
    Neut_count_above_WBC = Neutrophils_count > WBC,
    Lymph_count_mismatch =
      abs(Lymphocytes_count - WBC * Lymphocytes_pct / 100) >
      pmax(0.2, 0.2 * abs(WBC * Lymphocytes_pct / 100)),
    Protein_sum_mismatch =
      abs(Total_protein - ALB - Globulin) > 2
  ) %>%
  pivot_longer(
    -c(ID, Day),
    names_to = "Check", values_to = "Flag"
  ) %>%
  filter(Flag %in% TRUE)

pattern_string6 <- apply(
  !is.na(clean6[MARKERS6]),
  1,
  function(x) paste(as.integer(x), collapse = "")
)

patterns6 <- tibble(Pattern = pattern_string6) %>%
  count(Pattern, sort = TRUE, name = "Records")

EDA6$tables$marker_summary <- summary6
EDA6$tables$day_coverage <- coverage6
EDA6$tables$patient_observation <- observation6
EDA6$tables$value_heaping <- heaping6
EDA6$tables$pair_equality <- equality6
EDA6$tables$consistency_flags <- consistency6
EDA6$tables$missing_patterns <- patterns6
EDA6$tables$pattern_key <- tibble(
  Position = seq_along(MARKERS6),
  Variable = MARKERS6
)

put_plot6(
  "missing",
  ggplot(summary6, aes(
    reorder(Variable, Missing_pct),
    Missing_pct, fill = Review_pending
  )) +
    geom_col() +
    coord_flip() +
    labs(
      x = NULL, y = "Missing among existing records (%)",
      fill = "Review pending"
    ) +
    theme_bw()
)

put_plot6(
  "coverage",
  ggplot(coverage6, aes(Day, Variable, fill = Observed)) +
    geom_tile() +
    facet_wrap(~ Group_label) +
    scale_fill_viridis_c() +
    labs(x = "Day", y = NULL, fill = "Observed N") +
    theme_bw()
)

put_plot6(
  "last_record",
  ggplot(
    observation6,
    aes(Last_record_day, fill = factor(Group))
  ) +
    geom_histogram(binwidth = 1, position = "dodge") +
    labs(
      x = "Last recorded day: NOT death/discharge time",
      y = "Patients", fill = "Group"
    ) +
    theme_bw()
)

title6("Marker coverage and distributions")
show6(summary6, n = Inf)

title6("Potential duplicate markers: review only")
show6(
  filter(equality6, Paired_records >= 100, Equal_pct >= 20),
  n = Inf
)

title6("Consistency flags")
show6(count(consistency6, Check), n = Inf)

# print(EDA6$plots$missing)
# print(EDA6$plots$coverage)
# print(EDA6$plots$last_record)








# Stage 4
# ============================================================================
# ============================================================================

patients6 <- clean6 %>%
  distinct(ID, Age, Group, Baseline_flag) %>%
  mutate(
    Group_label = ifelse(
      is.na(Group), "Unknown", paste0("Group ", Group)
    )
  )

patient_desc6 <- patients6 %>%
  group_by(Group_label) %>%
  summarise(
    Patients = n(),
    Age_missing = sum(is.na(Age)),
    Age_Q1 = q6(Age, 0.25),
    Age_median = q6(Age, 0.5),
    Age_Q3 = q6(Age, 0.75),
    Baseline_flag_observed = sum(!is.na(Baseline_flag)),
    Baseline_flag_1 = sum(Baseline_flag == 1, na.rm = TRUE),
    .groups = "drop"
  )

baseline6 <- clean6 %>% filter(Day == 1)

baseline_desc6 <- long6 %>%
  filter(Day == 1) %>%
  group_by(Variable, Group_label) %>%
  summarise(
    Existing_patients = n(),
    Observed = sum(!is.na(Value)),
    Missing_pct = 100 * mean(is.na(Value)),
    Q1 = q6(Value, 0.25),
    Median = q6(Value, 0.5),
    Q3 = q6(Value, 0.75),
    .groups = "drop"
  )

EDA6$tables$patient_description <- patient_desc6
EDA6$tables$baseline_description <- baseline_desc6
EDA6$tables$baseline_availability <- tibble(
  Total_patients = nrow(patients6),
  Patients_with_Day1_record = nrow(baseline6)
)

corr_vars6 <- setdiff(MARKERS6, BLOCKED6)

corr_vars6 <- corr_vars6[vapply(
  corr_vars6,
  function(v) {
    x <- baseline6[[v]]
    sum(is.finite(x)) >= 50 &&
      length(unique(x[is.finite(x)])) >= 5
  },
  logical(1)
)]

cor_table6 <- tibble(
  Variable1 = character(), Variable2 = character(),
  Paired_patients = integer(), Rho = double()
)

if (length(corr_vars6) >= 2) {

  cor_table6 <- bind_rows(lapply(
    combn(corr_vars6, 2, simplify = FALSE),
    function(v) {

      x <- baseline6[[v[1]]]
      y <- baseline6[[v[2]]]
      ok <- is.finite(x) & is.finite(y)

      rho <- if (
        sum(ok) >= 30 &&
        sd(x[ok]) > 0 && sd(y[ok]) > 0
      ) {
        cor(x[ok], y[ok], method = "spearman")
      } else NA_real_

      tibble(
        Variable1 = v[1], Variable2 = v[2],
        Paired_patients = sum(ok), Rho = rho
      )
    }
  ))

  mirrored6 <- cor_table6 %>%
    transmute(
      Variable1 = Variable2,
      Variable2 = Variable1,
      Paired_patients, Rho
    )

  put_plot6(
    "baseline_correlation",
    ggplot(
      bind_rows(cor_table6, mirrored6),
      aes(Variable1, Variable2, fill = Rho)
    ) +
      geom_tile() +
      scale_fill_gradient2(
        low = "#2166AC", mid = "white", high = "#B2182B",
        limits = c(-1, 1), na.value = "grey85"
      ) +
      coord_equal() +
      labs(x = NULL, y = NULL, fill = "Spearman") +
      theme_bw() +
      theme(axis.text.x = element_text(angle = 60, hjust = 1))
  )
}

EDA6$tables$baseline_correlations <- cor_table6

title6("Participant description")
show6(patient_desc6)

title6("Day 1 marker summary")
show6(baseline_desc6, n = Inf)

title6("Day 1 correlations and pair counts")
show6(cor_table6, n = 40)

# print(EDA6$plots$baseline_correlation)








# Stage 5
# ============================================================================
# ============================================================================

daily6 <- long6 %>%
  filter(!is.na(Value)) %>%
  group_by(Variable, Group_label, Day) %>%
  summarise(
    N = n(),
    Q1 = q6(Value, 0.25),
    Median = q6(Value, 0.5),
    Q3 = q6(Value, 0.75),
    .groups = "drop"
  )

changes6 <- long6 %>%
  filter(!is.na(Value)) %>%
  arrange(Variable, ID, Day) %>%
  group_by(Variable, ID) %>%
  mutate(
    Previous_day = lag(Day),
    Previous_value = lag(Value),
    Interval_days = Day - Previous_day,
    Change = Value - Previous_value,
    Change_per_day = Change / Interval_days
  ) %>%
  ungroup() %>%
  filter(!is.na(Previous_day), Interval_days > 0)

change_summary6 <- changes6 %>%
  group_by(Variable, Group_label) %>%
  summarise(
    Patients = n_distinct(ID),
    Intervals = n(),
    Median_interval = median(Interval_days),
    Median_change_per_day = median(Change_per_day),
    Q1_change_per_day = q6(Change_per_day, 0.25),
    Q3_change_per_day = q6(Change_per_day, 0.75),
    .groups = "drop"
  )

EDA6$tables$daily_description <- daily6
EDA6$tables$adjacent_changes <- changes6
EDA6$tables$change_description <- change_summary6

pages6 <- split(
  MARKERS6,
  ceiling(seq_along(MARKERS6) / 6)
)

for (i in seq_along(pages6)) {

  zz <- filter(daily6, Variable %in% pages6[[i]])

  put_plot6(
    paste0("observed_trajectory_", i),
    ggplot(
      zz,
      aes(
        Day, Median,
        color = Group_label,
        fill = Group_label,
        group = Group_label
      )
    ) +
      geom_ribbon(
        aes(ymin = Q1, ymax = Q3),
        alpha = 0.12, color = NA
      ) +
      geom_line() +
      geom_point(aes(size = N)) +
      facet_wrap(~ Variable, scales = "free_y", ncol = 2) +
      labs(
        y = "Observed median and IQR",
        color = "Group", fill = "Group",
        size = "Observed N"
      ) +
      theme_bw()
  )
}

set.seed(CFG6$seed)
sample_ids6 <- sample(
  unique(clean6$ID),
  min(50L, n_distinct(clean6$ID))
)

put_plot6(
  "individual_trajectories",
  long6 %>%
    filter(
      ID %in% sample_ids6,
      Variable %in% c("PLT", "ALB", "hsCRP", "AST"),
      !is.na(Value)
    ) %>%
    ggplot(aes(Day, Value, group = ID, color = Group_label)) +
    geom_line(alpha = 0.35) +
    geom_point(size = 0.7, alpha = 0.4) +
    facet_wrap(~ Variable, scales = "free_y") +
    theme_bw()
)

show6(change_summary6, n = Inf)

# print(EDA6$plots$observed_trajectory_1)
# print(EDA6$plots$individual_trajectories)






# Stage 6
# ============================================================================
# ============================================================================

design6 <- function(z) {

  z$Age10 <- (z$Age - 60) / 10
  z$T <- (z$Day - 1) / 7

  ss <- splines::ns(
    z$Day,
    knots = CFG6$knots,
    Boundary.knots = CFG6$boundary,
    intercept = FALSE
  )

  z$S1 <- ss[, 1]
  z$S2 <- ss[, 2]
  z$S3 <- ss[, 3]
  z
}

fixed6 <- Y ~
  Group * (S1 + S2 + S3) +
  Age10 * (S1 + S2 + S3)

full6 <- update(fixed6, . ~ . + (1 + T | IDn))

no_interaction6 <- Y ~
  Group + S1 + S2 + S3 +
  Age10 * (S1 + S2 + S3) +
  (1 + T | IDn)

no_group6 <- Y ~
  Age10 * (S1 + S2 + S3) +
  (1 + T | IDn)

fit6 <- function(formula, z) {

  warning_text <- character()

  obj <- tryCatch(
    withCallingHandlers(
      lme4::lmer(
        formula,
        data = z,
        REML = FALSE,
        na.action = na.fail,
        control = lme4::lmerControl(
          optimizer = "bobyqa",
          optCtrl = list(maxfun = 200000)
        )
      ),
      warning = function(w) {
        warning_text <<- c(warning_text, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) e
  )

  if (inherits(obj, "error")) {
    return(list(
      fit = NULL, ok = FALSE,
      note = conditionMessage(obj)
    ))
  }

  conv <- obj@optinfo$conv$lme4$messages
  singular <- lme4::isSingular(obj, tol = 1e-4)
  dropped <- attr(lme4::getME(obj, "X"), "col.dropped")
  V <- as.matrix(vcov(obj))

  ok <- is.null(conv) &&
    all(obj@optinfo$conv$opt == 0) &&
    !singular &&
    is.null(dropped) &&
    all(is.finite(lme4::fixef(obj))) &&
    all(is.finite(V)) &&
    all(diag(V) > 0)

  list(
    fit = obj, ok = ok,
    note = paste(
      c(
        warning_text, conv,
        if (singular) "singular_fit",
        if (!is.null(dropped)) "dropped_fixed_effects"
      ),
      collapse = " | "
    )
  )
}

support6 <- function(z) {

  per_person <- z %>% count(ID)
  per_group <- z %>% distinct(ID, Group) %>% count(Group)

  n_distinct(z$ID) >= CFG6$min_patients &&
    nrow(per_group) == 2 &&
    all(per_group$n >= CFG6$min_per_group) &&
    sum(per_person$n >= 2) >= CFG6$min_repeated_patients &&
    n_distinct(z$Day) >= 6 &&
    sum(per_person$n) > 2 * nrow(per_person)
}

status_list6 <- list()
result_list6 <- list()
coefficient_list6 <- list()
prediction_list6 <- list()

for (v in MARKERS6) {

  if (v %in% BLOCKED6) {
    status_list6[[v]] <- tibble(
      Variable = v, Status = "quality_review_pending"
    )
    next
  }

  scale_v <- EDA6$tables$dictionary$Scale[
    match(v, EDA6$tables$dictionary$Variable)
  ]

  z <- clean6 %>%
    filter(
      !is.na(.data[[v]]),
      !is.na(Age), !is.na(Group),
      Day >= CFG6$boundary[1],
      Day <= CFG6$boundary[2]
    )

  if (scale_v == "log" && any(z[[v]] <= 0)) {
    status_list6[[v]] <- tibble(
      Variable = v, Status = "nonpositive_value_review"
    )
    next
  }

  if (!support6(z)) {
    status_list6[[v]] <- tibble(
      Variable = v, Status = "insufficient_model_support"
    )
    next
  }

  z$Y <- if (scale_v == "log") log(z[[v]]) else z[[v]]
  z <- design6(z)

  if (!is.finite(sd(z$Y)) || sd(z$Y) == 0) {
    status_list6[[v]] <- tibble(
      Variable = v, Status = "no_variation"
    )
    next
  }

  X <- model.matrix(delete.response(terms(fixed6)), z)

  if (qr(X)$rank < ncol(X)) {
    status_list6[[v]] <- tibble(
      Variable = v, Status = "rank_deficient"
    )
    next
  }

  f <- fit6(full6, z)
  r <- fit6(no_interaction6, z)
  g <- fit6(no_group6, z)

  if (!all(c(f$ok, r$ok, g$ok))) {
    status_list6[[v]] <- tibble(
      Variable = v,
      Status = paste(
        "model_failure_or_singularity",
        f$note, r$note, g$note,
        sep = " | "
      )
    )
    next
  }

  tests <- tryCatch(
    list(
      interaction = anova(r$fit, f$fit, refit = FALSE),
      group = anova(g$fit, f$fit, refit = FALSE)
    ),
    error = function(e) e
  )

  if (inherits(tests, "error")) {
    status_list6[[v]] <- tibble(
      Variable = v, Status = conditionMessage(tests)
    )
    next
  }

  EDA6$models[[v]] <- f$fit

  result_list6[[v]] <- tibble(
    Variable = v, Scale = scale_v,
    Patients = n_distinct(z$ID),
    Records = nrow(z),
    P_any_group = tests$group$`Pr(>Chisq)`[2],
    P_group_time = tests$interaction$`Pr(>Chisq)`[2]
  )

  status_list6[[v]] <- tibble(
    Variable = v,
    Status = paste("ok", f$note)
  )

  b <- lme4::fixef(f$fit)
  V <- as.matrix(vcov(f$fit))
  se <- sqrt(diag(V))

  coefficient_list6[[v]] <- tibble(
    Variable = v,
    Scale = scale_v,
    Term = names(b),
    Beta = unname(b),
    SE = unname(se),
    Lower_analysis_scale = unname(b - 1.96 * se),
    Upper_analysis_scale = unname(b + 1.96 * se)
  )

  nd <- z %>%
    distinct(Group, Day) %>%
    arrange(Group, Day) %>%
    mutate(Age = 60)

  nd <- design6(nd)
  XX <- model.matrix(delete.response(terms(fixed6)), nd)
  XX <- XX[, names(b), drop = FALSE]

  est <- drop(XX %*% b)
  ps <- sqrt(pmax(0, rowSums((XX %*% V) * XX)))

  inverse <- if (scale_v == "log") exp else identity

  prediction_list6[[v]] <- tibble(
    Variable = v, Group = nd$Group, Day = nd$Day,
    Scale = scale_v,
    Estimate = inverse(est),
    Lower = inverse(est - 1.96 * ps),
    Upper = inverse(est + 1.96 * ps)
  )

  cat("Completed model: ", v, "\n")
}

results6 <- bind_rows(result_list6)

if (nrow(results6)) {
  k <- nrow(results6)
  adjusted <- p.adjust(
    c(results6$P_any_group, results6$P_group_time),
    method = "BH"
  )

  results6$Q_any_group <- adjusted[seq_len(k)]
  results6$Q_group_time <- adjusted[k + seq_len(k)]
}

EDA6$tables$model_status <- bind_rows(status_list6)
EDA6$tables$model_screening <- results6
EDA6$tables$model_coefficients <- bind_rows(coefficient_list6)
EDA6$tables$model_predictions <- bind_rows(prediction_list6)

title6("Model status")
show6(EDA6$tables$model_status, n = Inf)

title6("Exploratory tests and FDR")
show6(results6, n = Inf)







# Stage 7
# ============================================================================
# ============================================================================

pred6 <- EDA6$tables$model_predictions

if (nrow(pred6)) {

  vars <- unique(pred6$Variable)
  pages <- split(vars, ceiling(seq_along(vars) / 6))

  for (i in seq_along(pages)) {

    z <- filter(pred6, Variable %in% pages[[i]])

    put_plot6(
      paste0("model_trajectory_", i),
      ggplot(
        z,
        aes(
          Day, Estimate,
          color = factor(Group),
          fill = factor(Group),
          group = Group
        )
      ) +
        geom_ribbon(
          aes(ymin = Lower, ymax = Upper),
          alpha = 0.15, color = NA
        ) +
        geom_line() +
        facet_wrap(~ Variable, scales = "free_y") +
        labs(
          x = "Day",
          y = "Adjusted mean / geometric mean at age 60",
          color = "Group", fill = "Group"
        ) +
        theme_bw()
    )
  }
}

for (v in names(EDA6$models)) {

  fit <- EDA6$models[[v]]

  diagnostics <- tibble(
    Fitted = fitted(fit),
    Residual = residuals(fit) / sigma(fit)
  )

  put_plot6(
    paste0("residual_", v),
    ggplot(diagnostics, aes(Fitted, Residual)) +
      geom_point(alpha = 0.25, size = 0.7) +
      geom_hline(yintercept = 0, linetype = 2) +
      labs(title = v, y = "Scaled residual") +
      theme_bw()
  )

  put_plot6(
    paste0("qq_", v),
    ggplot(diagnostics, aes(sample = Residual)) +
      stat_qq(alpha = 0.4, size = 0.7) +
      stat_qq_line(color = "red") +
      labs(title = paste(v, "residual QQ")) +
      theme_bw()
  )
}

names(EDA6$plots)

# print(EDA6$plots$model_trajectory_1)
# print(EDA6$plots$residual_PLT)
# print(EDA6$plots$qq_PLT)







