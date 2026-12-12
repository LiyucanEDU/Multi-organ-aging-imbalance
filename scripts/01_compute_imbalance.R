options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(data.table)
})

source(file.path(Sys.getenv("BALANCE_CODE_ROOT", "."), "scripts/00_setup.R"))
v3_assert_context()
analysis_version <- "ANALYSIS_V3"
project_dir <- PACKAGE_WORK_ROOT
age_measure_file <- file.path(
  project_dir, "05_Results/analysis_v3/objects/ukb_age_measures.rds"
)
object_dir <- file.path(project_dir, "05_Results/analysis_v3/objects")
table_dir <- file.path(project_dir, "05_Results/analysis_v3/tables")
qc_dir <- file.path(project_dir, "05_Results/analysis_v3/qc")
manifest_dir <- file.path(project_dir, "05_Results/analysis_v3/manifests")
dir.create(object_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(qc_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(manifest_dir, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(age_measure_file)) stop("Missing V2 UKB age-measure object.")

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

standardize_fixed <- function(x, center, spread) {
  if (!is.finite(center) || !is.finite(spread) || spread <= 0) {
    stop("Invalid fixed standardization parameters.")
  }
  (x - center) / spread
}

summarize_metric <- function(x, name) {
  data.table(
    AnalysisVersion = analysis_version,
    CheckType = "metric_distribution",
    Metric = name,
    N = sum(is.finite(x)),
    Value1 = mean(x),
    Value2 = sd(x),
    Value3 = min(x),
    Value4 = max(x),
    Label1 = "Mean",
    Label2 = "SD",
    Label3 = "Min",
    Label4 = "Max",
    Status = if (all(is.finite(x))) "PASS" else "FAIL"
  )
}

age_object <- readRDS(age_measure_file)
if (!identical(age_object$RunID,V3_RUN_ID) || !identical(age_object$AnalysisVersion, analysis_version)) {
  stop("UKB age-measure input is not ANALYSIS_V3.")
}
if (!identical(age_object$ObjectType, "UKB unified age-measure object")) {
  stop("Unexpected UKB age-measure object type.")
}

expected_n <- age_object$Split$TrainingN + age_object$Split$TestN
d <- copy(as.data.table(age_object$Measures))
if (nrow(d) != expected_n || uniqueN(d$f.eid) != expected_n) {
  stop("Unexpected UKB phenotype base sample.")
}
if (d[, sum(Split == "train")] != age_object$Split$TrainingN || d[, sum(Split == "test")] != age_object$Split$TestN) {
  stop("Unexpected fixed train/test split in age-measure object.")
}

organs <- c("Cardiovascular", "Pulmonary", "Immune", "Renal", "Hepatic", "Metabolic")
age_dev_columns <- paste0(organs, "_AgeDev")
required <- c("f.eid", "Sex", "age", "Split", age_dev_columns, "Overall_AgeDev")
missing <- setdiff(required, names(d))
if (length(missing)) stop("Missing required UKB age measures: ", paste(missing, collapse = ", "))
if (!all(complete.cases(d[, ..required]))) {
  stop("The fixed V3 fixed-cohort UKB metric reference must have complete primary measures.")
}

metrics <- d[, ..required]
parameter_rows <- list()
organ_z_columns <- character(length(organs))

for (j in seq_along(organs)) {
  organ <- organs[[j]]
  source_column <- paste0(organ, "_AgeDev")
  z_column <- paste0(organ, "_AgeDevZ")
  organ_z_columns[[j]] <- z_column
  center <- mean(metrics[[source_column]])
  spread <- sd(metrics[[source_column]])
  metrics[, (z_column) := standardize_fixed(get(source_column), center, spread)]
  parameter_rows[[length(parameter_rows) + 1L]] <- data.table(
    AnalysisVersion = analysis_version,
    Cohort = "UKB",
    Parameter = "organ_AgeDev",
    Organ = organ,
    ReferenceN = nrow(metrics),
    Mean = center,
    SD = spread,
    ReferenceDefinition = "fixed V3 fixed-cohort phenotype base sample"
  )
}

organ_z_matrix <- as.matrix(metrics[, ..organ_z_columns])
metrics[, MeanRaw := rowMeans(organ_z_matrix)]
metrics[, ImbalanceRaw := apply(organ_z_matrix, 1L, stats::sd)]

mean_center <- mean(metrics$MeanRaw)
mean_spread <- sd(metrics$MeanRaw)
imbalance_center <- mean(metrics$ImbalanceRaw)
imbalance_spread <- sd(metrics$ImbalanceRaw)
overall_center <- mean(metrics$Overall_AgeDev)
overall_spread <- sd(metrics$Overall_AgeDev)

metrics[, MeanOrganAgeDevZ := standardize_fixed(MeanRaw, mean_center, mean_spread)]
metrics[, MultiOrganImbalanceZ := standardize_fixed(
  ImbalanceRaw, imbalance_center, imbalance_spread
)]
metrics[, OverallAgeDevZ := standardize_fixed(
  Overall_AgeDev, overall_center, overall_spread
)]

parameter_rows[[length(parameter_rows) + 1L]] <- data.table(
  AnalysisVersion = analysis_version,
  Cohort = "UKB",
  Parameter = c("MeanRaw", "ImbalanceRaw", "OverallAgeDev"),
  Organ = NA_character_,
  ReferenceN = nrow(metrics),
  Mean = c(mean_center, imbalance_center, overall_center),
  SD = c(mean_spread, imbalance_spread, overall_spread),
  ReferenceDefinition = "fixed V3 fixed-cohort phenotype base sample"
)
parameter_table <- rbindlist(parameter_rows, fill = TRUE)

cutoff_variables <- c("MeanOrganAgeDevZ", "MultiOrganImbalanceZ", "OverallAgeDevZ")
cutoff_table <- rbindlist(lapply(cutoff_variables, function(variable) {
  values <- metrics[[variable]]
  data.table(
    AnalysisVersion = analysis_version,
    Cohort = "UKB",
    Variable = variable,
    ReferenceN = length(values),
    Median = median(values),
    P10 = unname(quantile(values, 0.10, type = 7)),
    P90 = unname(quantile(values, 0.90, type = 7)),
    ReferenceDefinition = "fixed V3 fixed-cohort phenotype base sample"
  )
}))

imbalance_cutoffs <- cutoff_table[Variable == "MultiOrganImbalanceZ"]
overall_cutoffs <- cutoff_table[Variable == "OverallAgeDevZ"]
tail_membership <- fifelse(
  metrics$MultiOrganImbalanceZ <= imbalance_cutoffs$P10, "bottom_decile",
  fifelse(metrics$MultiOrganImbalanceZ >= imbalance_cutoffs$P90, "top_decile", "middle_80")
)
joint_stratum <- paste0(
  fifelse(metrics$OverallAgeDevZ >= overall_cutoffs$Median, "High", "Low"),
  "/",
  fifelse(metrics$MultiOrganImbalanceZ >= imbalance_cutoffs$Median, "High", "Low")
)

qc_rows <- list(
  summarize_metric(metrics$Cardiovascular_AgeDevZ, "Cardiovascular_AgeDevZ"),
  summarize_metric(metrics$Pulmonary_AgeDevZ, "Pulmonary_AgeDevZ"),
  summarize_metric(metrics$Immune_AgeDevZ, "Immune_AgeDevZ"),
  summarize_metric(metrics$Renal_AgeDevZ, "Renal_AgeDevZ"),
  summarize_metric(metrics$Hepatic_AgeDevZ, "Hepatic_AgeDevZ"),
  summarize_metric(metrics$Metabolic_AgeDevZ, "Metabolic_AgeDevZ"),
  summarize_metric(metrics$MeanOrganAgeDevZ, "MeanOrganAgeDevZ"),
  summarize_metric(metrics$MultiOrganImbalanceZ, "MultiOrganImbalanceZ"),
  summarize_metric(metrics$OverallAgeDevZ, "OverallAgeDevZ"),
  data.table(
    AnalysisVersion = analysis_version,
    CheckType = "reference_counts",
    Metric = c("BaseN", "BottomDecileN", "Middle80N", "TopDecileN"),
    N = c(
      nrow(metrics),
      sum(tail_membership == "bottom_decile"),
      sum(tail_membership == "middle_80"),
      sum(tail_membership == "top_decile")
    ),
    Value1 = NA_real_, Value2 = NA_real_, Value3 = NA_real_, Value4 = NA_real_,
    Label1 = NA_character_, Label2 = NA_character_, Label3 = NA_character_, Label4 = NA_character_,
    Status = "PASS"
  ),
  data.table(
    AnalysisVersion = analysis_version,
    CheckType = "joint_stratum_counts",
    Metric = names(table(joint_stratum)),
    N = as.integer(table(joint_stratum)),
    Value1 = NA_real_, Value2 = NA_real_, Value3 = NA_real_, Value4 = NA_real_,
    Label1 = NA_character_, Label2 = NA_character_, Label3 = NA_character_, Label4 = NA_character_,
    Status = "PASS"
  ),
  data.table(
    AnalysisVersion = analysis_version,
    CheckType = "metric_correlations",
    Metric = c(
      "MeanOrganAgeDevZ_vs_MultiOrganImbalanceZ",
      "MeanOrganAgeDevZ_vs_OverallAgeDevZ",
      "MultiOrganImbalanceZ_vs_OverallAgeDevZ"
    ),
    N = nrow(metrics),
    Value1 = c(
      cor(metrics$MeanOrganAgeDevZ, metrics$MultiOrganImbalanceZ),
      cor(metrics$MeanOrganAgeDevZ, metrics$OverallAgeDevZ),
      cor(metrics$MultiOrganImbalanceZ, metrics$OverallAgeDevZ)
    ),
    Value2 = NA_real_, Value3 = NA_real_, Value4 = NA_real_,
    Label1 = "PearsonR", Label2 = NA_character_, Label3 = NA_character_, Label4 = NA_character_,
    Status = "PASS"
  )
)
qc_table <- rbindlist(qc_rows, fill = TRUE)

standardized_metrics <- c(organ_z_columns, "MeanOrganAgeDevZ", "MultiOrganImbalanceZ", "OverallAgeDevZ")
distribution_qc <- qc_table[
  CheckType == "metric_distribution" & Metric %chin% standardized_metrics
]
if (
  nrow(parameter_table) != 9L || nrow(cutoff_table) != 3L ||
  any(qc_table$Status != "PASS") || any(metrics$ImbalanceRaw < 0) ||
  any(abs(distribution_qc$Value1) > 1e-10) ||
  any(abs(distribution_qc$Value2 - 1) > 1e-10) ||
  sum(tail_membership == "bottom_decile") < floor(0.099 * expected_n) ||
  sum(tail_membership == "top_decile") < floor(0.099 * expected_n)
) stop("UKB phenotype metric QC gate failed.")

legacy_comparison <- data.table(Note="Historical comparison not included in shared code.")
object_path <- file.path(object_dir, "ukb_phenotype_metrics.rds")
parameter_path <- file.path(table_dir, "ukb_phenotype_metric_parameters.csv")
cutoff_path <- file.path(table_dir, "ukb_phenotype_metric_cutoffs.csv")
qc_path <- file.path(qc_dir, "ukb_phenotype_metric_qc.csv")
legacy_qc_path <- file.path(qc_dir, "ukb_phenotype_metric_legacy_comparison.csv")
manifest_path <- file.path(manifest_dir, "p3_ukb_phenotype_metric_manifest.csv")

metric_object <- list(
  RunID = V3_RUN_ID,
  AnalysisVersion = analysis_version,
  ObjectType = "UKB fixed phenotype multi-organ metric object",
  Description = paste(
    "Primary organ AgeDev values retain fixed sex-specific training calibration.",
    "Organ z-scores, mean organ AgeDev, multi-organ imbalance, Overall AgeDev z-score",
    "and cut-offs use the fixed V3 fixed-cohort UKB phenotype base sample."
  ),
  SourceObject = "05_Results/analysis_v3/objects/ukb_age_measures.rds",
  Organs = organs,
  Reference = list(
    Definition = "fixed V3 fixed-cohort phenotype base sample",
    N = expected_n,
    ParameterTable = parameter_table,
    CutoffTable = cutoff_table
  ),
  Metrics = metrics,
  QC = qc_table,
  LegacyComparison = legacy_comparison
)

atomic_save_rds(metric_object, object_path)
atomic_fwrite(parameter_table, parameter_path)
atomic_fwrite(cutoff_table, cutoff_path)
atomic_fwrite(qc_table, qc_path)
atomic_fwrite(legacy_comparison, legacy_qc_path)

manifest_files <- c(object_path, parameter_path, cutoff_path, qc_path, legacy_qc_path)
manifest <- data.table(
  AnalysisVersion = analysis_version,
  Stage = "P3_UKB",
  Artifact = c(
    "Participant-level UKB phenotype metrics",
    "UKB fixed metric parameters",
    "UKB fixed metric cutoffs",
    "UKB metric QC",
    "UKB V2-versus-legacy metric comparison"
  ),
  Path = normalizePath(manifest_files, winslash = "/"),
  MD5 = unname(tools::md5sum(manifest_files)),
  Status = "PASS"
)
atomic_fwrite(manifest, manifest_path)

cat("ANALYSIS_V3 UKB fixed phenotype metric object completed.\n")
print(parameter_table)
print(cutoff_table)
print(qc_table[CheckType %chin% c("reference_counts", "joint_stratum_counts", "metric_correlations")])
print(legacy_comparison)
