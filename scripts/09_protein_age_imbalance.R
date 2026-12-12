options(stringsAsFactors = FALSE)

suppressWarnings(suppressPackageStartupMessages(library(data.table)))

source(file.path(Sys.getenv("BALANCE_CODE_ROOT", "."), "scripts/00_setup.R"))
v3_assert_context()
analysis_version <- "ANALYSIS_V3"
project_dir <- PACKAGE_WORK_ROOT
root <- file.path(project_dir, "05_Results/analysis_v3")
proage_file <- file.path(project_dir, "05_Results/proage_corrected/ProAge0907_knn_corrected.csv")
reference_file <- file.path(root, "objects/protein_reference_ids.rds")
required_inputs <- c(proage_file, reference_file)
if (any(!file.exists(required_inputs))) {
  stop("Missing P8a input: ", paste(required_inputs[!file.exists(required_inputs)], collapse = ", "))
}

object_dir <- file.path(root, "objects")
table_dir <- file.path(root, "tables")
qc_dir <- file.path(root, "qc")
manifest_dir <- file.path(root, "manifests")
for (d in c(object_dir, table_dir, qc_dir, manifest_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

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
row_sample_sd <- function(matrix_value) {
  row_mean <- rowMeans(matrix_value)
  sqrt(rowSums((matrix_value - row_mean)^2) / (ncol(matrix_value) - 1L))
}
standardize_fixed <- function(x) {
  mean_value <- mean(x)
  sd_value <- sd(x)
  if (!is.finite(mean_value) || !is.finite(sd_value) || sd_value <= 0) stop("Invalid fixed ProAge scale.")
  list(Value = (x - mean_value) / sd_value, Mean = mean_value, SD = sd_value)
}

all_measures <- c(
  "Conventional", "Organismal", "Brain", "Artery", "Liver", "Immune",
  "Intestine", "Lung", "Heart", "Pancreas", "Muscle", "Adipose", "Kidney"
)
organ_measures <- setdiff(all_measures, c("Conventional", "Organismal"))

reference_object <- readRDS(reference_file)
expected_reference_n <- as.integer(reference_object$ReferenceN)
expected_tail_n <- as.integer(ceiling(expected_reference_n*0.1))
expected_middle_n <- expected_reference_n-2L*expected_tail_n
if (!identical(reference_object$RunID,V3_RUN_ID) || !identical(reference_object$AnalysisVersion, analysis_version) || reference_object$ReferenceN != expected_reference_n) {
  stop("P8a protein-reference object is not the fixed ANALYSIS_V3 current V3 reference-person sample.")
}
reference <- as.data.table(reference_object$ReferenceMembers)[, .(
  f.eid = as.character(f.eid), age = as.numeric(age), Sex = as.integer(Sex)
)]
setorder(reference, f.eid)

proage_long <- fread(proage_file,colClasses=c("f.eid"="character"))
proage_long[, `:=`(f.eid = as.character(f.eid), organ = as.character(organ), pred_Age = as.numeric(pred_Age))]
if (nrow(proage_long) != 44831L * 13L || !setequal(unique(proage_long$organ), all_measures) ||
    anyNA(proage_long) || anyDuplicated(proage_long[, .(f.eid, organ)])) {
  stop("Corrected ProAge input has unexpected rows, measures, missing values or duplicate keys.")
}
proage_wide <- dcast(proage_long, f.eid ~ organ, value.var = "pred_Age")
members <- proage_wide[reference, on = "f.eid", nomatch = 0L]
setorder(members, f.eid)
if (nrow(members) != expected_reference_n || anyNA(members)) stop("P8a fixed ProAge sample is incomplete.")

calibration_rows <- list()
scale_rows <- list()
for (measure in all_measures) {
  deviation <- rep(NA_real_, nrow(members))
  for (sex_value in c(1L, 2L)) {
    idx <- which(members$Sex == sex_value)
    if (length(idx) == 0L) stop("Missing sex stratum for ProAge calibration: ", sex_value)
    fit <- lm(members[[measure]][idx] ~ members$age[idx])
    deviation[idx] <- residuals(fit)
    calibration_rows[[paste(measure, sex_value, sep = "_")]] <- data.table(
      AnalysisVersion = analysis_version, Measure = measure, Sex = sex_value,
      ReferenceN = length(idx),
      Formula = "predicted ProAge ~ chronological age, fitted separately by sex",
      Intercept = unname(coef(fit)[1]), AgeSlope = unname(coef(fit)[2]),
      R2 = summary(fit)$r.squared,
      ResidualAgePearson = cor(deviation[idx], members$age[idx]),
      ResidualMean = mean(deviation[idx]), ResidualSD = sd(deviation[idx])
    )
  }
  if (any(!is.finite(deviation))) stop("Incomplete sex-specific ProAge deviations for ", measure)
  dev_name <- paste0(measure, "ProAgeDev")
  z_name <- paste0(dev_name, "Z")
  fixed <- standardize_fixed(deviation)
  members[, (paste0(measure, "ProAgePred")) := as.numeric(get(measure))]
  members[, (dev_name) := deviation]
  members[, (z_name) := fixed$Value]
  scale_rows[[measure]] <- data.table(
    AnalysisVersion = analysis_version, Measure = paste0(measure, "ProAgeDev"),
    ReferenceN = nrow(members), Mean = fixed$Mean, SD = fixed$SD,
    ScaleRole = ifelse(measure %in% organ_measures, "11-organ profile input", "single ProAge comparator")
  )
}
members[, (all_measures) := NULL]
calibration <- rbindlist(calibration_rows)
scaling <- rbindlist(scale_rows)

organ_z_columns <- paste0(organ_measures, "ProAgeDevZ")
organ_matrix <- as.matrix(members[, ..organ_z_columns])
mean_raw <- rowMeans(organ_matrix)
imbalance_raw <- row_sample_sd(organ_matrix)
mean_fixed <- standardize_fixed(mean_raw)
imbalance_fixed <- standardize_fixed(imbalance_raw)
members[, `:=`(
  MeanOrganProAgeDevRaw = mean_raw,
  MeanOrganProAgeDevZ = mean_fixed$Value,
  ProAgeImbalanceRaw = imbalance_raw,
  ProAgeImbalanceZ = imbalance_fixed$Value
)]
scaling <- rbind(
  scaling,
  data.table(
    AnalysisVersion = analysis_version,
    Measure = c("MeanOrganProAgeDevRaw", "ProAgeImbalanceRaw"),
    ReferenceN = nrow(members),
    Mean = c(mean_fixed$Mean, imbalance_fixed$Mean),
    SD = c(mean_fixed$SD, imbalance_fixed$SD),
    ScaleRole = c("mean of 11 fixed organ z-scores", "sample s.d. of 11 fixed organ z-scores")
  )
)

cutpoints <- data.table(
  AnalysisVersion = analysis_version,
  Cutpoint = c(
    "ProAgeImbalanceZ_P10", "ProAgeImbalanceZ_P90",
    "ProAgeImbalanceZ_Median", "ConventionalProAgeDevZ_Median"
  ),
  Value = c(
    quantile(members$ProAgeImbalanceZ, 0.10, names = FALSE),
    quantile(members$ProAgeImbalanceZ, 0.90, names = FALSE),
    median(members$ProAgeImbalanceZ),
    median(members$ConventionalProAgeDevZ)
  ),
  ReferenceN = nrow(members)
)
cut_value <- setNames(cutpoints$Value, cutpoints$Cutpoint)
members[, TailClass := fifelse(
  ProAgeImbalanceZ <= cut_value[["ProAgeImbalanceZ_P10"]], "BottomDecile",
  fifelse(ProAgeImbalanceZ >= cut_value[["ProAgeImbalanceZ_P90"]], "TopDecile", "Middle80")
)]
members[, JointStratum := paste0(
  fifelse(ConventionalProAgeDevZ >= cut_value[["ConventionalProAgeDevZ_Median"]], "High", "Low"),
  "/",
  fifelse(ProAgeImbalanceZ >= cut_value[["ProAgeImbalanceZ_Median"]], "High", "Low")
)]
members[, JointStratum := factor(JointStratum, levels = c("Low/Low", "Low/High", "High/Low", "High/High"))]

metric_columns <- c(
  organ_z_columns, "ConventionalProAgeDevZ", "OrganismalProAgeDevZ",
  "MeanOrganProAgeDevZ", "ProAgeImbalanceZ"
)
metric_means <- vapply(members[, ..metric_columns], mean, numeric(1))
metric_sds <- vapply(members[, ..metric_columns], sd, numeric(1))
tail_counts <- members[, .N, by = TailClass]
joint_counts <- members[, .N, by = JointStratum]
qc <- data.table(
  AnalysisVersion = analysis_version,
  Check = c(
    "FixedProAgeReferenceN", "PredictedMeasureN", "OrganMeasureN", "MembersComplete",
    "CalibrationRowN", "CalibrationSexN", "SexSpecificCalibrationFormulaMismatch",
    "ResidualAgeCorrelationWithinSexTolerance",
    "FixedMetricMeanTolerance", "FixedMetricSDTolerance",
    "BottomDecileN", "TopDecileN", "Middle80N", "JointStrataTotalN"
  ),
  Value = c(
    nrow(members), length(all_measures), length(organ_measures), sum(!complete.cases(members)),
    nrow(calibration), uniqueN(calibration$Sex),
    sum(calibration$Formula != "predicted ProAge ~ chronological age, fitted separately by sex"),
    max(abs(calibration$ResidualAgePearson)),
    max(abs(metric_means)), max(abs(metric_sds - 1)),
    tail_counts[TailClass == "BottomDecile", N],
    tail_counts[TailClass == "TopDecile", N],
    tail_counts[TailClass == "Middle80", N], sum(joint_counts$N)
  ),
  Expected = c(expected_reference_n, 13, 11, 0, 26, 2, 0, 0, 0, 0, expected_tail_n, expected_tail_n, expected_middle_n, expected_reference_n),
  Tolerance = c(0, 0, 0, 0, 0, 0, 0, 1e-10, 1e-10, 1e-10, 0, 0, 0, 0)
)
qc[, Status := ifelse(abs(Value - Expected) <= Tolerance, "PASS", "FAIL")]
if (any(qc$Status != "PASS")) {
  print(tail_counts)
  print(joint_counts)
  print(qc)
  stop("P8a ProAge measurement QC gate failed.")
}

proage_object <- list(
  RunID = V3_RUN_ID,
  AnalysisVersion = analysis_version,
  ObjectType = "fixed UKB ProAge measurement object",
  SourceFile = "05_Results/proage_corrected/ProAge0907_knn_corrected.csv",
  ReferenceObject = "05_Results/analysis_v3/objects/protein_reference_ids.rds",
  ReferenceN = nrow(members),
  CalibrationRule = paste(
    "each predicted ProAge residualized on chronological age separately in men and women;",
    "all deviations and derived metrics standardized once in the full current V3 reference-person reference"
  ),
  OrganMeasures = organ_measures,
  OrganZColumns = organ_z_columns,
  Members = members,
  Calibration = calibration,
  ScalingParameters = scaling,
  Cutpoints = cutpoints,
  TailCounts = tail_counts,
  JointStrataCounts = joint_counts,
  QC = qc
)

object_path <- file.path(object_dir, "proage_metrics.rds")
calibration_path <- file.path(table_dir, "proage_calibration_parameters.csv")
scaling_path <- file.path(table_dir, "proage_scaling_parameters.csv")
cutpoint_path <- file.path(table_dir, "proage_fixed_cutpoints.csv")
count_path <- file.path(table_dir, "proage_fixed_group_counts.csv")
qc_path <- file.path(qc_dir, "proage_metric_qc.csv")
manifest_path <- file.path(manifest_dir, "p8a_proage_metric_manifest.csv")

atomic_save_rds(proage_object, object_path)
atomic_fwrite(calibration, calibration_path)
atomic_fwrite(scaling, scaling_path)
atomic_fwrite(cutpoints, cutpoint_path)
atomic_fwrite(rbind(
  tail_counts[, .(Grouping = "TailClass", Group = TailClass, N)],
  joint_counts[, .(Grouping = "JointStratum", Group = as.character(JointStratum), N)]
), count_path)
atomic_fwrite(qc, qc_path)
atomic_fwrite(data.table(
  AnalysisVersion = analysis_version,
  Stage = "P8a-proage-measurement",
  Status = "completed; fixed sex-specific ProAge measurement object promoted",
  ReferenceN = nrow(members), PredictedMeasureN = length(all_measures), OrganMeasureN = length(organ_measures),
  CalibrationRule = "predicted ProAge ~ chronological age fitted separately in men and women; full-reference standardization",
  MetricObject = "05_Results/analysis_v3/objects/proage_metrics.rds",
  CalibrationTable = "05_Results/analysis_v3/tables/proage_calibration_parameters.csv",
  CutpointTable = "05_Results/analysis_v3/tables/proage_fixed_cutpoints.csv",
  QCPath = "05_Results/analysis_v3/qc/proage_metric_qc.csv"
), manifest_path)

message("P8a fixed ProAge measurement object completed.")
print(tail_counts)
print(joint_counts)
print(qc)
