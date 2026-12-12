options(stringsAsFactors = FALSE)

suppressWarnings(suppressPackageStartupMessages({
  library(data.table)
  library(survival)
}))

source(file.path(Sys.getenv("BALANCE_CODE_ROOT", "."), "scripts/00_setup.R"))
v3_assert_context()
analysis_version <- "ANALYSIS_V3"
project_dir <- PACKAGE_WORK_ROOT
group_file <- file.path(
  project_dir, "05_Results/analysis_v3/objects/ukb_phenotype_metrics.rds"
)
outcome_file <- file.path(
  project_dir, "05_Results/analysis_v3/objects/ukb_outcomes.rds"
)
transition_file <- file.path(
  project_dir, "05_Results/analysis_v3/objects/ukb_multimorbidity_transitions.rds"
)
model_dir <- file.path(project_dir, "05_Results/analysis_v3/models")
table_dir <- file.path(project_dir, "05_Results/analysis_v3/tables")
qc_dir <- file.path(project_dir, "05_Results/analysis_v3/qc")
manifest_dir <- file.path(project_dir, "05_Results/analysis_v3/manifests")
dir.create(model_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(qc_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(manifest_dir, recursive = TRUE, showWarnings = FALSE)

atomic_save_rds <- function(x, path) {
  tmp <- paste0(path, ".tmp")
  saveRDS(x, tmp, compress = "xz")
  if (file.exists(path)) file.remove(path)
  if (!file.rename(tmp, path)) stop("Failed to promote output: ", path)
}

atomic_fwrite <- function(x, path) {
  tmp <- paste0(path, ".tmp")
  fwrite(x, tmp)
  if (file.exists(path)) file.remove(path)
  if (!file.rename(tmp, path)) stop("Failed to promote output: ", path)
}

required_files <- c(group_file, outcome_file, transition_file)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files)) {
  stop("Missing P5a input: ", paste(missing_files, collapse = "; "))
}
group_object <- readRDS(group_file)
outcome_object <- readRDS(outcome_file)
transition_object <- readRDS(transition_file)
if (!all(vapply(
  list(group_object, outcome_object, transition_object),
  function(x) identical(x$RunID,V3_RUN_ID) && identical(x$AnalysisVersion, analysis_version), logical(1)
))) stop("One or more P5a inputs are not ANALYSIS_V3.")

metrics <- copy(as.data.table(group_object$Metrics))
outcomes <- copy(as.data.table(outcome_object$UKBOutcomes))
transitions <- copy(as.data.table(transition_object$RiskSets))
if (nrow(metrics) != nrow(outcome_object$UKBOutcomes) || uniqueN(metrics$f.eid) != nrow(metrics)) {
  stop("Unexpected fixed UKB metric population.")
}
if (!setequal(metrics$f.eid, outcomes$f.eid)) {
  stop("UKB metric and outcome populations do not match.")
}

endpoint_dictionary <- data.table(
  Outcome = c(
    "Death", "CVD", "MetabolicDiseases", "LiverDiseases",
    "KidneyDiseases", "PulmonaryDiseases", "ImmuneDiseases",
    "incidence_baseline_to_1st", "multimorbidity_baseline_to_2nd",
    "progression_1st_to_2nd"
  ),
  OutcomeLabel = c(
    "All-cause mortality", "Cardiovascular disease", "Metabolic disease",
    "Liver disease", "Kidney disease", "Pulmonary disease", "Immune disease",
    "No disease to first disease", "No disease to multimorbidity",
    "One disease to multimorbidity"
  ),
  OutcomeFamily = c(
    "Mortality", rep("Incident organ disease", 6L), rep("Multimorbidity transition", 3L)
  ),
  Order = seq_len(10L),
  MatchedOrganTerm = c(
    NA_character_, "Cardiovascular_AgeDevZ", "Metabolic_AgeDevZ",
    "Hepatic_AgeDevZ", "Renal_AgeDevZ", "Pulmonary_AgeDevZ",
    "Immune_AgeDevZ", NA_character_, NA_character_, NA_character_
  )
)

metric_columns <- c(
  "f.eid", "age", "Sex", "MultiOrganImbalanceZ", "OverallAgeDevZ",
  "MeanOrganAgeDevZ", "Cardiovascular_AgeDevZ", "Metabolic_AgeDevZ",
  "Hepatic_AgeDevZ", "Renal_AgeDevZ", "Pulmonary_AgeDevZ", "Immune_AgeDevZ"
)
analysis_base <- metrics[, ..metric_columns]
analysis_base[, sex_factor := factor(Sex)]
if (nlevels(analysis_base$sex_factor) != 2L || anyNA(analysis_base[, ..metric_columns])) {
  stop("UKB fixed metric covariates are incomplete or sex does not have two levels.")
}
setkey(analysis_base, f.eid)
setkey(outcomes, f.eid)

build_endpoint_data <- function(outcome_name) {
  if (outcome_name %in% c(
    "incidence_baseline_to_1st", "multimorbidity_baseline_to_2nd",
    "progression_1st_to_2nd"
  )) {
    outcome_data <- transitions[Transition == outcome_name, .(
      f.eid, follow_up, status
    )]
  } else {
    status_column <- paste0(outcome_name, "_status")
    time_column <- paste0(outcome_name, "_follow_up")
    if (outcome_name == "Death") {
      status_column <- "Death_status"
      time_column <- "Death_follow_up"
    }
    outcome_data <- outcomes[!is.na(get(status_column)), .(
      f.eid,
      follow_up = as.numeric(get(time_column)),
      status = as.integer(get(status_column))
    )]
  }
  result <- analysis_base[outcome_data, on = "f.eid", nomatch = 0L]
  if (nrow(result) != nrow(outcome_data) || uniqueN(result$f.eid) != nrow(result)) {
    stop("Metric join changed the risk set for ", outcome_name)
  }
  if (any(!is.finite(result$follow_up) | result$follow_up <= 0) ||
      any(!result$status %in% c(0L, 1L))) {
    stop("Invalid time/status in ", outcome_name)
  }
  result
}

fit_one_model <- function(data, outcome_row, model_name, rhs_terms) {
  formula_text <- paste0(
    "survival::Surv(follow_up, status) ~ ", paste(rhs_terms, collapse = " + ")
  )
  model_formula <- as.formula(formula_text)
  warnings_seen <- character()
  fit <- tryCatch(
    withCallingHandlers(
      survival::coxph(
        model_formula, data = data, ties = "efron",
        x = TRUE, y = TRUE, model = FALSE
      ),
      warning = function(w) {
        warnings_seen <<- c(warnings_seen, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) e
  )
  base_fields <- list(
    AnalysisVersion = analysis_version,
    Outcome = outcome_row$Outcome,
    OutcomeLabel = outcome_row$OutcomeLabel,
    OutcomeFamily = outcome_row$OutcomeFamily,
    Order = outcome_row$Order,
    Model = model_name,
    Formula = formula_text,
    N = nrow(data),
    Events = sum(data$status),
    MedianFollowUpYears = median(data$follow_up)
  )
  if (inherits(fit, "error")) {
    return(list(
      terms = data.table(),
      summary = as.data.table(c(base_fields, list(
        CIndex = NA_real_, CIndexSE = NA_real_, AIC = NA_real_,
        LikelihoodRatioP = NA_real_, Warning = paste(unique(warnings_seen), collapse = " | "),
        Error = conditionMessage(fit), Status = "FAIL"
      ))),
      ph = data.table(),
      compact = list(error = conditionMessage(fit), formula = formula_text)
    ))
  }

  fit_summary <- summary(fit)
  coefficient_matrix <- fit_summary$coefficients
  ci_matrix <- fit_summary$conf.int
  term_table <- data.table(
    Term = rownames(coefficient_matrix),
    Beta = coefficient_matrix[, "coef"],
    SE = coefficient_matrix[, "se(coef)"],
    HR = ci_matrix[, "exp(coef)"],
    CI_low = ci_matrix[, "lower .95"],
    CI_high = ci_matrix[, "upper .95"],
    Z = coefficient_matrix[, "z"],
    P_value = coefficient_matrix[, "Pr(>|z|)"]
  )
  for (field in rev(names(base_fields))) {
    set(term_table, j = field, value = base_fields[[field]])
  }
  setcolorder(term_table, c(names(base_fields), setdiff(names(term_table), names(base_fields))))

  ph_result <- tryCatch(
    survival::cox.zph(fit, transform = "km", terms = TRUE, singledf = FALSE),
    error = function(e) e
  )
  if (inherits(ph_result, "error")) {
    ph_table <- as.data.table(c(base_fields, list(
      PHTerm = NA_character_, PHChiSquare = NA_real_, PHDF = NA_real_,
      PHPValue = NA_real_, PHError = conditionMessage(ph_result)
    )))
  } else {
    ph_matrix <- ph_result$table
    ph_table <- data.table(
      PHTerm = rownames(ph_matrix),
      PHChiSquare = ph_matrix[, "chisq"],
      PHDF = ph_matrix[, "df"],
      PHPValue = ph_matrix[, "p"],
      PHError = NA_character_
    )
    for (field in rev(names(base_fields))) {
      set(ph_table, j = field, value = base_fields[[field]])
    }
    setcolorder(ph_table, c(names(base_fields), setdiff(names(ph_table), names(base_fields))))
  }

  concordance_values <- fit_summary$concordance
  model_summary <- as.data.table(c(base_fields, list(
    CIndex = unname(concordance_values[[1L]]),
    CIndexSE = unname(concordance_values[[2L]]),
    AIC = AIC(fit),
    LikelihoodRatioP = unname(fit_summary$logtest[["pvalue"]]),
    Warning = paste(unique(warnings_seen), collapse = " | "),
    Error = NA_character_,
    Status = ifelse(all(is.finite(coef(fit))), "PASS", "FAIL")
  )))

  compact <- list(
    Outcome = outcome_row$Outcome,
    Model = model_name,
    Formula = formula_text,
    N = nrow(data),
    Events = sum(data$status),
    Coefficients = coef(fit),
    VarianceCovariance = vcov(fit),
    LogLikelihood = fit$loglik,
    Concordance = concordance_values,
    Warnings = unique(warnings_seen)
  )
  list(terms = term_table, summary = model_summary, ph = ph_table, compact = compact)
}

model_results <- list()
compact_models <- list()
result_index <- 0L
for (row_index in seq_len(nrow(endpoint_dictionary))) {
  endpoint_row <- endpoint_dictionary[row_index]
  endpoint_data <- build_endpoint_data(endpoint_row$Outcome)
  model_definitions <- list(
    AgeSex = c("MultiOrganImbalanceZ", "age", "sex_factor"),
    OverallAgeDev = c("MultiOrganImbalanceZ", "OverallAgeDevZ", "age", "sex_factor"),
    MeanOrganAgeDev = c("MultiOrganImbalanceZ", "MeanOrganAgeDevZ", "age", "sex_factor")
  )
  if (!is.na(endpoint_row$MatchedOrganTerm)) {
    model_definitions$OutcomeMatchedOrgan <- c(
      "MultiOrganImbalanceZ", "OverallAgeDevZ", endpoint_row$MatchedOrganTerm,
      "age", "sex_factor"
    )
  }
  for (model_name in names(model_definitions)) {
    result_index <- result_index + 1L
    message(
      "Fitting ", endpoint_row$Outcome, " / ", model_name,
      " (N=", nrow(endpoint_data), ", events=", sum(endpoint_data$status), ")"
    )
    result <- fit_one_model(
      endpoint_data, endpoint_row, model_name, model_definitions[[model_name]]
    )
    model_results[[result_index]] <- result
    compact_models[[paste(endpoint_row$Outcome, model_name, sep = "__")]] <- result$compact
    rm(result)
    invisible(gc(FALSE))
  }
}

term_results <- rbindlist(lapply(model_results, `[[`, "terms"), fill = TRUE)
model_summary <- rbindlist(lapply(model_results, `[[`, "summary"), fill = TRUE)
ph_results <- rbindlist(lapply(model_results, `[[`, "ph"), fill = TRUE)
setorder(term_results, Order, Model, Term)
setorder(model_summary, Order, Model)
setorder(ph_results, Order, Model, PHTerm)

key_results <- term_results[Term == "MultiOrganImbalanceZ"]
key_results[, FDR_BH_within_model := p.adjust(P_value, method = "BH"), by = Model]
key_results[, Direction := fifelse(Beta > 0, "higher", fifelse(Beta < 0, "lower", "null"))]
ph_results[, PHFlagNominal := !is.na(PHPValue) & PHPValue < 0.05]

expected_summary <- rbindlist(list(
  as.data.table(outcome_object$RiskSetSummary)[, .(
    Outcome = c(
      "Death", "CVD", "MetabolicDiseases", "LiverDiseases", "KidneyDiseases",
      "PulmonaryDiseases", "ImmuneDiseases"
    )[match(Endpoint, c(
      "All-cause mortality", "Cardiovascular", "Metabolic", "Liver", "Kidney",
      "Pulmonary", "Immune"
    ))],
    ExpectedN = RiskSetN,
    ExpectedEvents = EventN
  )],
  as.data.table(transition_object$Summary)[, .(
    Outcome = Transition, ExpectedN = N, ExpectedEvents = Events
  )]
), fill = TRUE)
model_summary <- expected_summary[model_summary, on = "Outcome"]
model_summary[, `:=`(
  NMatchesFixedRiskSet = N == ExpectedN,
  EventsMatchFixedRiskSet = Events == ExpectedEvents
)]

legacy_comparison <- data.table()


model_failure_n <- sum(model_summary$Status != "PASS")
fixed_risk_set_failure_n <- sum(
  !model_summary$NMatchesFixedRiskSet | !model_summary$EventsMatchFixedRiskSet
)
key_missing_n <- sum(!is.finite(key_results$HR) | !is.finite(key_results$CI_low) |
                       !is.finite(key_results$CI_high) | is.na(key_results$P_value))
qc <- data.table(
  AnalysisVersion = analysis_version,
  Check = c(
    "ExpectedEndpointN", "ExpectedModelN", "ModelFitsPass",
    "ModelRiskSetsMatchFixedObjects", "KeyImbalanceRowsComplete",
    "PrimaryModelEndpointN", "MatchedOrganModelEndpointN",
    "LegacyDirectionAgreement"
  ),
  Value = c(
    uniqueN(key_results$Outcome), nrow(model_summary), model_failure_n,
    fixed_risk_set_failure_n, key_missing_n,
    key_results[Model == "OverallAgeDev", .N],
    key_results[Model == "OutcomeMatchedOrgan", .N],
    if (nrow(legacy_comparison)) sum(legacy_comparison$DirectionConsistent) else NA_integer_
  ),
  Expected = c(10L, 36L, 0L, 0L, 0L, 10L, 6L, if (nrow(legacy_comparison)) 10L else NA_integer_),
  Status = c(
    ifelse(uniqueN(key_results$Outcome) == 10L, "PASS", "FAIL"),
    ifelse(nrow(model_summary) == 36L, "PASS", "FAIL"),
    ifelse(model_failure_n == 0L, "PASS", "FAIL"),
    ifelse(fixed_risk_set_failure_n == 0L, "PASS", "FAIL"),
    ifelse(key_missing_n == 0L, "PASS", "FAIL"),
    ifelse(key_results[Model == "OverallAgeDev", .N] == 10L, "PASS", "FAIL"),
    ifelse(key_results[Model == "OutcomeMatchedOrgan", .N] == 6L, "PASS", "FAIL"),
    ifelse(!nrow(legacy_comparison) || all(legacy_comparison$DirectionConsistent), "PASS", "FAIL")
  )
)

if (any(qc$Status != "PASS")) {
  print(qc)
  print(model_summary[Status != "PASS" | !NMatchesFixedRiskSet | !EventsMatchFixedRiskSet])
  stop("P5a continuous outcome-model QC gate failed.")
}

model_object <- list(
  RunID = V3_RUN_ID,
  AnalysisVersion = analysis_version,
  ObjectType = "UKB continuous multi-organ imbalance Cox model package",
  SourceObjects = c(
    "05_Results/analysis_v3/objects/ukb_phenotype_metrics.rds",
    "05_Results/analysis_v3/objects/ukb_outcomes.rds",
    "05_Results/analysis_v3/objects/ukb_multimorbidity_transitions.rds"
  ),
  EndpointDictionary = endpoint_dictionary,
  ModelDefinitions = list(
    AgeSex = "imbalance + age + sex",
    OverallAgeDev = "imbalance + fixed Overall AgeDev + age + sex; primary",
    MeanOrganAgeDev = "imbalance + fixed mean organ AgeDev + age + sex; external bridge",
    OutcomeMatchedOrgan = "primary model + outcome-matched organ AgeDev; six organ diseases"
  ),
  Ties = "Efron",
  Models = compact_models,
  Terms = term_results,
  KeyImbalanceAssociations = key_results,
  ModelSummary = model_summary,
  ProportionalHazards = ph_results,
  QC = qc
)

model_path <- file.path(model_dir, "ukb_continuous_outcome_models.rds")
term_path <- file.path(table_dir, "ukb_continuous_outcome_models.csv")
key_path <- file.path(table_dir, "ukb_continuous_imbalance_associations.csv")
summary_path <- file.path(table_dir, "ukb_continuous_outcome_model_summary.csv")
ph_path <- file.path(qc_dir, "ukb_continuous_outcome_ph.csv")
qc_path <- file.path(qc_dir, "ukb_continuous_outcome_model_qc.csv")
legacy_path <- file.path(qc_dir, "ukb_continuous_outcome_legacy_comparison.csv")
manifest_path <- file.path(manifest_dir, "p5a_ukb_continuous_outcome_manifest.csv")

atomic_save_rds(model_object, model_path)
atomic_fwrite(term_results, term_path)
atomic_fwrite(key_results, key_path)
atomic_fwrite(model_summary, summary_path)
atomic_fwrite(ph_results, ph_path)
atomic_fwrite(qc, qc_path)
if (nrow(legacy_comparison)) atomic_fwrite(legacy_comparison, legacy_path)
atomic_fwrite(data.table(
  AnalysisVersion = analysis_version,
  Stage = "P5a-continuous-outcome-models",
  Status = "completed; UKB continuous imbalance outcome models promoted",
  EndpointN = 10L,
  ModelN = nrow(model_summary),
  PrimaryModel = "OverallAgeDev",
  PrimaryEndpointN = key_results[Model == "OverallAgeDev", .N],
  ModelObject = "05_Results/analysis_v3/models/ukb_continuous_outcome_models.rds",
  KeyTable = "05_Results/analysis_v3/tables/ukb_continuous_imbalance_associations.csv",
  PHTable = "05_Results/analysis_v3/qc/ukb_continuous_outcome_ph.csv",
  QCPath = "05_Results/analysis_v3/qc/ukb_continuous_outcome_model_qc.csv"
), manifest_path)

message("P5a UKB continuous outcome models completed.")
print(key_results[Model == "OverallAgeDev", .(
  Outcome, OutcomeLabel, N, Events, HR, CI_low, CI_high, P_value,
  FDR_BH_within_model
)])
print(qc)
