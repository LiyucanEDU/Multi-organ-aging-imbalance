options(stringsAsFactors = FALSE)

suppressWarnings(suppressPackageStartupMessages({
  library(data.table)
  library(sandwich)
}))

source(file.path(Sys.getenv("BALANCE_CODE_ROOT", "."), "scripts/00_setup.R"))
v3_assert_context()
analysis_version <- "ANALYSIS_V3"
project_dir <- PACKAGE_WORK_ROOT
root <- file.path(project_dir, "05_Results/analysis_v3")
metric_file <- file.path(root, "objects/phenotype_measures.rds")
baseline_file <- file.path(PACKAGE_ROOT, "inputs/external/ukb_lifestyle_variables_baseline.rds")
lifestyle_cache_file <- file.path(root,"objects/ukb_covariate_source.rds")
alcohol_cache_file <- file.path(root,"objects/ukb_alcohol_source.rds")
required_inputs <- c(metric_file, baseline_file, lifestyle_cache_file, alcohol_cache_file)
if (any(!file.exists(required_inputs))) {
  stop("Missing P7a input: ", paste(required_inputs[!file.exists(required_inputs)], collapse = ", "))
}

model_dir <- file.path(root, "models")
table_dir <- file.path(root, "tables")
qc_dir <- file.path(root, "qc")
manifest_dir <- file.path(root, "manifests")
for (d in c(model_dir, table_dir, qc_dir, manifest_dir)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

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

z_with_parameters <- function(x) {
  mean_value <- mean(x, na.rm = TRUE)
  sd_value <- sd(x, na.rm = TRUE)
  if (!is.finite(mean_value) || !is.finite(sd_value) || sd_value <= 0) {
    stop("Cannot standardize exposure with invalid mean or s.d.")
  }
  list(value = (x - mean_value) / sd_value, mean = mean_value, sd = sd_value)
}

diet_frequency_to_weekly <- function(x) {
  lookup <- c("0" = 0, "1" = 0.5, "2" = 1, "3" = 3, "4" = 5.5, "5" = 7)
  unname(as.numeric(lookup[as.character(as.numeric(x))]))
}

binary_if_observed <- function(x, true_values, false_values) {
  output <- rep(NA_real_, length(x))
  output[x %in% true_values] <- 1
  output[x %in% false_values] <- 0
  output
}

metrics_object <- readRDS(metric_file)
if (!identical(metrics_object$RunID,V3_RUN_ID) || !identical(metrics_object$AnalysisVersion, analysis_version)) {
  stop("P7a phenotype metric input is not ANALYSIS_V3.")
}
expected_n <- nrow(metrics_object$Members)
metrics <- as.data.table(metrics_object$Members)[, .(
  f.eid = as.character(f.eid),
  age = as.numeric(age), Sex = as.integer(Sex),
  MultiOrganImbalanceZ = as.numeric(MultiOrganImbalanceZ),
  OverallAgeDevZ = as.numeric(OverallAgeDevZ)
)]
if (nrow(metrics) != expected_n || uniqueN(metrics$f.eid) != nrow(metrics) || anyNA(metrics)) {
  stop("Invalid fixed phenotype metric sample for P7a.")
}

baseline <- as.data.table(readRDS(baseline_file))
baseline[, f.eid := as.character(f.eid)]
lifestyle_object <- readRDS(lifestyle_cache_file)
alcohol_object <- readRDS(alcohol_cache_file)
stopifnot(identical(lifestyle_object$RunID,V3_RUN_ID),identical(alcohol_object$RunID,V3_RUN_ID),
          identical(lifestyle_object$AnalysisVersion,analysis_version),identical(alcohol_object$AnalysisVersion,analysis_version))
lifestyle_cache <- as.data.table(lifestyle_object$analysis_data)
lifestyle_cache[, f.eid := as.character(f.eid)]
alcohol_cache <- as.data.table(alcohol_object$candidate_data)
alcohol_cache[, f.eid := as.character(f.eid)]

baseline_columns <- c(
  "f.eid", "met_moderate_minutes_week", "met_vigorous_minutes_week",
  "tv_hours", "computer_hours", "driving_hours",
  "sleep_duration_hours", "chronotype_code", "insomnia_code", "snoring_code",
  "daytime_dozing_code", "cooked_vegetable_tbsp_day", "raw_vegetable_tbsp_day",
  "fresh_fruit_pieces_day", "dried_fruit_pieces_day", "oily_fish_frequency_code",
  "non_oily_fish_frequency_code", "processed_meat_frequency_code", "beef_frequency_code",
  "lamb_mutton_frequency_code", "pork_frequency_code", "bread_type_code", "cereal_type_code",
  "depressed_mood_code", "unenthusiasm_code", "tenseness_code", "tiredness_code",
  "neuroticism_score", "townsend_index", "household_income_code"
)
missing_baseline <- setdiff(baseline_columns, names(baseline))
if (length(missing_baseline)) stop("Missing baseline exposure fields: ", paste(missing_baseline, collapse = ", "))

base <- baseline[, ..baseline_columns][metrics, on = "f.eid", nomatch = 0L]
base <- lifestyle_cache[, .(
  f.eid,
  hm_non_current_smoking = as.numeric(hm_non_current_smoking),
  hm_not_lonely = as.numeric(hm_not_lonely),
  hm_university_degree = as.numeric(hm_university_degree),
  permissive_activity_z = as.numeric(hm_physical_activity_z),
  permissive_sedentary_z = as.numeric(hm_less_sedentary_z),
  permissive_distress_z = as.numeric(hm_low_psychological_distress_z)
)][base, on = "f.eid", nomatch = 0L]
base <- alcohol_cache[, .(
  f.eid,
  candidate_non_high_amount = as.numeric(candidate_non_high_amount),
  current_drinker = as.logical(current_drinker)
)][base, on = "f.eid", nomatch = 0L]
if (nrow(base) != expected_n || uniqueN(base$f.eid) != nrow(base)) {
  stop("P7a exposure-source join did not preserve the fixed UKB sample.")
}

activity_complete <- complete.cases(base[, .(
  met_moderate_minutes_week, met_vigorous_minutes_week
)])
base[, activity_raw := NA_real_]
base[activity_complete, activity_raw := log1p(
  met_moderate_minutes_week + met_vigorous_minutes_week
)]

sedentary_complete <- complete.cases(base[, .(tv_hours, computer_hours, driving_hours)])
base[, sedentary_total := NA_real_]
base[sedentary_complete, sedentary_total := tv_hours + computer_hours + driving_hours]
base[sedentary_total > 24, sedentary_total := NA_real_]
base[, less_sedentary_raw := -sedentary_total]

distress_complete <- complete.cases(base[, .(
  depressed_mood_code, unenthusiasm_code, tenseness_code, tiredness_code
)])
base[, low_distress_raw := NA_real_]
base[distress_complete, low_distress_raw := -(
  depressed_mood_code + unenthusiasm_code + tenseness_code + tiredness_code
)]
base[, low_neuroticism_raw := -neuroticism_score]
base[, low_townsend_raw := -townsend_index]
base[, higher_income_raw := household_income_code]

base[, fruit_total := fresh_fruit_pieces_day + 0.5 * dried_fruit_pieces_day]
base[, vegetable_total := cooked_vegetable_tbsp_day + raw_vegetable_tbsp_day]
base[, fish_total := diet_frequency_to_weekly(oily_fish_frequency_code) +
       diet_frequency_to_weekly(non_oily_fish_frequency_code)]
base[, red_meat_total := diet_frequency_to_weekly(beef_frequency_code) +
       diet_frequency_to_weekly(lamb_mutton_frequency_code) +
       diet_frequency_to_weekly(pork_frequency_code)]
base[, processed_meat_week := diet_frequency_to_weekly(processed_meat_frequency_code)]

base[, adequate_fruit := fifelse(is.finite(fruit_total), as.numeric(fruit_total >= 3), NA_real_)]
base[, adequate_vegetables := fifelse(is.finite(vegetable_total), as.numeric(vegetable_total >= 4), NA_real_)]
base[, adequate_fish := fifelse(is.finite(fish_total), as.numeric(fish_total >= 2), NA_real_)]
base[, low_red_meat := fifelse(is.finite(red_meat_total), as.numeric(red_meat_total < 2), NA_real_)]
base[, low_processed_meat := fifelse(
  is.finite(processed_meat_week), as.numeric(processed_meat_week < 2), NA_real_
)]
wholegrain_observed <- !is.na(base$bread_type_code) | !is.na(base$cereal_type_code)
wholegrain_favourable <- (!is.na(base$bread_type_code) & base$bread_type_code == 3) |
  (!is.na(base$cereal_type_code) & base$cereal_type_code %in% c(1, 3, 4))
base[, wholegrain := fifelse(wholegrain_observed, as.numeric(wholegrain_favourable), NA_real_)]

base[, recommended_sleep := fifelse(
  is.finite(sleep_duration_hours), as.numeric(sleep_duration_hours %in% c(7, 8)), NA_real_
)]
base[, early_chronotype := binary_if_observed(chronotype_code, c(1, 2), c(3, 4))]
base[, no_insomnia := binary_if_observed(insomnia_code, 1, c(2, 3))]
base[, no_snoring := binary_if_observed(snoring_code, 2, 1)]
base[, no_daytime_sleepiness := binary_if_observed(daytime_dozing_code, c(0, 1), c(2, 3))]

manifest <- data.table(
  ExposureOrder = seq_len(21),
  ExposureDomain = c(
    rep("Lifestyle: behaviours", 4), rep("Lifestyle: diet", 6),
    rep("Lifestyle: sleep", 5), rep("Psychosocial", 3), rep("Socioeconomic", 3)
  ),
  ExposureLabel = c(
    "Non-current smoking", "Non-high alcohol amount", "Physical activity",
    "Less sedentary behaviour", "Wholegrain choice", "Adequate vegetable intake",
    "Adequate fish intake", "Adequate fruit intake", "Low red-meat intake",
    "Low processed-meat intake", "No snoring", "Early chronotype",
    "No frequent insomnia", "Recommended sleep duration",
    "No frequent daytime sleepiness", "Low neuroticism", "Not lonely",
    "Low psychological distress", "University degree",
    "Low Townsend deprivation", "Higher household income"
  ),
  ExposureVar = c(
    "hm_non_current_smoking", "candidate_non_high_amount", "activity_raw",
    "less_sedentary_raw", "wholegrain", "adequate_vegetables", "adequate_fish",
    "adequate_fruit", "low_red_meat", "low_processed_meat", "no_snoring",
    "early_chronotype", "no_insomnia", "recommended_sleep", "no_daytime_sleepiness",
    "low_neuroticism_raw", "hm_not_lonely", "low_distress_raw", "hm_university_degree",
    "low_townsend_raw", "higher_income_raw"
  ),
  ExposureType = c(
    "binary", "binary_current_drinkers", "continuous", "continuous",
    rep("binary", 11), "continuous", "binary", "continuous", "binary",
    "continuous", "continuous"
  )
)
if (nrow(manifest) != 21L || anyDuplicated(manifest$ExposureVar)) stop("Invalid exposure manifest.")

scaling_rows <- list()
for (i in seq_len(nrow(manifest))) {
  variable <- manifest$ExposureVar[i]
  type <- manifest$ExposureType[i]
  if (type == "continuous") {
    scaled <- z_with_parameters(base[[variable]])
    set(base, j = paste0(variable, "__analysis"), value = scaled$value)
    scaling_rows[[i]] <- data.table(
      ExposureOrder = manifest$ExposureOrder[i], ExposureLabel = manifest$ExposureLabel[i],
      ExposureVar = variable, ExposureType = type, ReferenceN = sum(is.finite(base[[variable]])),
      Mean = scaled$mean, SD = scaled$sd
    )
  } else {
    observed <- sort(unique(na.omit(base[[variable]])))
    if (!all(observed %in% c(0, 1))) stop("Non-binary exposure coding for ", variable)
    set(base, j = paste0(variable, "__analysis"), value = base[[variable]])
    scaling_rows[[i]] <- data.table(
      ExposureOrder = manifest$ExposureOrder[i], ExposureLabel = manifest$ExposureLabel[i],
      ExposureVar = variable, ExposureType = type, ReferenceN = sum(!is.na(base[[variable]])),
      Mean = NA_real_, SD = NA_real_
    )
  }
}
scaling_parameters <- rbindlist(scaling_rows)
scaling_parameters[, AnalysisVersion := analysis_version]

extract_hc3 <- function(fit, term = "Exposure") {
  covariance <- sandwich::vcovHC(fit, type = "HC3")
  beta <- unname(coef(fit)[term])
  se <- sqrt(unname(covariance[term, term]))
  data.table(
    Beta = beta, RobustSE = se, Statistic = beta / se,
    P_value = 2 * pt(abs(beta / se), df = df.residual(fit), lower.tail = FALSE),
    CI_low = beta - qt(0.975, df.residual(fit)) * se,
    CI_high = beta + qt(0.975, df.residual(fit)) * se
  )
}

model_definitions <- list(
  AgeSex = list(
    formula = MultiOrganImbalanceZ ~ Exposure + age + SexFactor,
    adjustment = "age and sex"
  ),
  OverallAgeDev = list(
    formula = MultiOrganImbalanceZ ~ Exposure + OverallAgeDevZ + age + SexFactor,
    adjustment = "fixed V3 Overall AgeDev, age and sex"
  )
)
result_rows <- list()
compact_models <- list()
result_index <- 0L
for (i in seq_len(nrow(manifest))) {
  exposure_column <- paste0(manifest$ExposureVar[i], "__analysis")
  model_base <- base[, .(
    MultiOrganImbalanceZ, OverallAgeDevZ, age,
    SexFactor = factor(Sex), Exposure = as.numeric(get(exposure_column))
  )]
  for (model_name in names(model_definitions)) {
    definition <- model_definitions[[model_name]]
    variables <- all.vars(definition$formula)
    model_data <- model_base[complete.cases(model_base[, ..variables])]
    fit <- lm(definition$formula, data = model_data)
    term <- extract_hc3(fit)
    result_index <- result_index + 1L
    result_rows[[result_index]] <- cbind(
      data.table(
        AnalysisVersion = analysis_version,
        ExposureOrder = manifest$ExposureOrder[i],
        ExposureDomain = manifest$ExposureDomain[i],
        ExposureLabel = manifest$ExposureLabel[i],
        ExposureVar = manifest$ExposureVar[i],
        ExposureType = manifest$ExposureType[i],
        Model = model_name, Adjustment = definition$adjustment,
        N = nrow(model_data), Formula = paste(deparse(definition$formula), collapse = " "),
        SEType = "HC3"
      ),
      term
    )
    compact_models[[paste(manifest$ExposureVar[i], model_name, sep = "__")]] <- list(
      coefficients = coef(fit), robust_vcov = sandwich::vcovHC(fit, type = "HC3"),
      n = nrow(model_data), df_residual = df.residual(fit)
    )
  }
}
associations <- rbindlist(result_rows)
associations[, FDR_BH_within_model := p.adjust(P_value, method = "BH"), by = Model]
associations[, `:=`(
  FDRSignificant = FDR_BH_within_model < 0.05,
  Direction = fifelse(Beta > 0, "positive", fifelse(Beta < 0, "negative", "null"))
)]
setorder(associations, ExposureOrder, Model)

income_data <- base[complete.cases(
  MultiOrganImbalanceZ, OverallAgeDevZ, age, Sex, household_income_code
), .(
  MultiOrganImbalanceZ, OverallAgeDevZ, age, SexFactor = factor(Sex),
  IncomeFactor = relevel(factor(household_income_code), ref = "1")
)]
income_fit <- lm(
  MultiOrganImbalanceZ ~ IncomeFactor + OverallAgeDevZ + age + SexFactor,
  data = income_data
)
income_vcov <- sandwich::vcovHC(income_fit, type = "HC3")
income_terms <- grep("^IncomeFactor", names(coef(income_fit)), value = TRUE)
income_beta <- coef(income_fit)[income_terms]
income_covariance <- income_vcov[income_terms, income_terms, drop = FALSE]
income_wald <- as.numeric(t(income_beta) %*% solve(income_covariance, income_beta))
income_categorical_qc <- data.table(
  AnalysisVersion = analysis_version,
  Model = "Income category + fixed Overall AgeDev + age + sex",
  N = nrow(income_data), Categories = nlevels(income_data$IncomeFactor),
  WaldChiSquare = income_wald, DF = length(income_terms),
  P_value = pchisq(income_wald, df = length(income_terms), lower.tail = FALSE),
  Purpose = "categorical non-linearity/ordering QC; primary exposure remains per 1-s.d. higher category"
)

component_qc <- data.table(
  AnalysisVersion = analysis_version,
  Exposure = c("Physical activity", "Less sedentary behaviour", "Low psychological distress"),
  FrozenCompleteComponentN = c(
    sum(is.finite(base$activity_raw)), sum(is.finite(base$less_sedentary_raw)),
    sum(is.finite(base$low_distress_raw))
  ),
  LegacyPermissiveN = c(
    sum(is.finite(base$permissive_activity_z)), sum(is.finite(base$permissive_sedentary_z)),
    sum(is.finite(base$permissive_distress_z))
  )
)
component_qc[, DeltaN := FrozenCompleteComponentN - LegacyPermissiveN]

continuous_columns <- paste0(
  manifest[ExposureType == "continuous", ExposureVar], "__analysis"
)
continuous_scale_failure <- sum(vapply(continuous_columns, function(column) {
  x <- base[[column]]
  abs(mean(x, na.rm = TRUE)) > 1e-10 || abs(sd(x, na.rm = TRUE) - 1) > 1e-10
}, logical(1)))
alcohol_denominator_failure <- base[
  !is.na(candidate_non_high_amount) & current_drinker != TRUE, .N
]
qc <- data.table(
  AnalysisVersion = analysis_version,
  Check = c(
    "FixedPhenotypeSampleN", "ExposureCount", "ModelFamilyCount", "AssociationRowCount",
    "HC3ForEveryModel", "AssociationRowsComplete", "ContinuousExposureFixedScaling",
    "SeparateModelBHFamilies", "CurrentDrinkerAlcoholDenominator",
    "CompleteComponentRulesApplied", "ModelSampleBounds", "IncomeCategoricalQC"
  ),
  Value = c(
    nrow(base), nrow(manifest), uniqueN(associations$Model), nrow(associations),
    sum(associations$SEType != "HC3"),
    sum(!is.finite(associations$Beta) | !is.finite(associations$RobustSE) |
          !is.finite(associations$P_value) | !is.finite(associations$FDR_BH_within_model)),
    continuous_scale_failure, uniqueN(associations$Model), alcohol_denominator_failure,
    sum(component_qc$FrozenCompleteComponentN > component_qc$LegacyPermissiveN),
    sum(associations$N <= 0 | associations$N > expected_n),
    sum(!is.finite(income_categorical_qc$WaldChiSquare) | !is.finite(income_categorical_qc$P_value))
  ),
  Expected = c(expected_n, 21L, 2L, 42L, 0L, 0L, 0L, 2L, 0L, 0L, 0L, 0L)
)
qc[, Status := ifelse(Value == Expected, "PASS", "FAIL")]
if (any(qc$Status != "PASS")) {
  print(component_qc)
  print(qc)
  stop("P7a UKB exposure-model QC gate failed.")
}

model_object <- list(
  RunID = V3_RUN_ID,
  AnalysisVersion = analysis_version,
  ObjectType = "UKB 21-indicator exposure association package",
  SourceMeasurementObject = "05_Results/analysis_v3/objects/phenotype_measures.rds",
  ExposureManifest = manifest,
  ScalingParameters = scaling_parameters,
  ModelDefinitions = lapply(model_definitions, function(x) list(
    Formula = paste(deparse(x$formula), collapse = " "), Adjustment = x$adjustment
  )),
  CompleteComponentRule = c(
    Activity = "both moderate and vigorous MET-min/week required",
    Sedentary = "TV, non-work computer and driving hours all required; total >24 h/day excluded",
    Distress = "all four distress items required"
  ),
  Models = compact_models,
  Associations = associations,
  IncomeCategoricalQC = income_categorical_qc,
  ComponentCompletenessQC = component_qc,
  QC = qc
)

model_path <- file.path(model_dir, "ukb_exposure_models.rds")
association_path <- file.path(table_dir, "exposure_associations.csv")
scaling_path <- file.path(table_dir, "exposure_scaling_parameters.csv")
component_path <- file.path(qc_dir, "exposure_component_completeness_qc.csv")
income_path <- file.path(qc_dir, "income_categorical_qc.csv")
qc_path <- file.path(qc_dir, "ukb_exposure_model_qc.csv")
manifest_path <- file.path(manifest_dir, "p7a_ukb_exposure_manifest.csv")

atomic_save_rds(model_object, model_path)
atomic_fwrite(associations, association_path)
atomic_fwrite(scaling_parameters, scaling_path)
atomic_fwrite(component_qc, component_path)
atomic_fwrite(income_categorical_qc, income_path)
atomic_fwrite(qc, qc_path)
atomic_fwrite(data.table(
  AnalysisVersion = analysis_version,
  Stage = "P7a-ukb-exposure-models",
  Status = "completed; 21-indicator HC3 exposure models promoted",
  ExposureN = nrow(manifest), ModelN = nrow(associations),
  ModelObject = "05_Results/analysis_v3/models/ukb_exposure_models.rds",
  AssociationTable = "05_Results/analysis_v3/tables/exposure_associations.csv",
  QCPath = "05_Results/analysis_v3/qc/ukb_exposure_model_qc.csv"
), manifest_path)

message("P7a UKB exposure models completed.")
print(associations[, .(
  Tests = .N, FDRSignificant = sum(FDRSignificant),
  Negative = sum(FDRSignificant & Beta < 0), Positive = sum(FDRSignificant & Beta > 0),
  MinN = min(N), MaxN = max(N)
), by = Model])
print(component_qc)
print(qc)
