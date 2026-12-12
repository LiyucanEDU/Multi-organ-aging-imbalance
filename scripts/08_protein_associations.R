options(stringsAsFactors = FALSE)

suppressWarnings(suppressPackageStartupMessages({
  library(data.table)
}))

source(file.path(Sys.getenv("BALANCE_CODE_ROOT", "."), "scripts/00_setup.R"))
v3_assert_context()
analysis_version <- "ANALYSIS_V3"
project_dir <- PACKAGE_WORK_ROOT
root <- file.path(project_dir, "05_Results/analysis_v3")
protein_object_file <- file.path(root, "objects/protein_matrix.rds")
phenotype_group_file <- file.path(root, "objects/phenotype_measures.rds")
baseline_file <- file.path(PACKAGE_ROOT, "inputs/external/ukb_lifestyle_variables_baseline.rds")
required_inputs <- c(protein_object_file, phenotype_group_file, baseline_file)
if (any(!file.exists(required_inputs))) {
  stop("Missing P7c input: ", paste(required_inputs[!file.exists(required_inputs)], collapse = ", "))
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

message("Loading fixed protein and phenotype measurement objects...")
protein_object <- readRDS(protein_object_file)
phenotype_object <- readRDS(phenotype_group_file)
if (!identical(protein_object$RunID,V3_RUN_ID) || !identical(phenotype_object$RunID,V3_RUN_ID) ||
    !identical(protein_object$AnalysisVersion, analysis_version) ||
    !identical(phenotype_object$AnalysisVersion, analysis_version)) {
  stop("P7c measurement object version mismatch.")
}
expected_reference_n <- nrow(protein_object$ReferenceMembers)
expected_common_n <- length(protein_object$PhenotypeCommonIDs)
expected_phenotype_n <- nrow(phenotype_object$Members)
protein_names <- protein_object$ProteinNames
common_ids <- as.character(protein_object$PhenotypeCommonIDs)
protein_data <- protein_object$Matrix
if (length(protein_names) != 2916L || nrow(protein_data) != expected_reference_n || length(common_ids) != expected_common_n) {
  stop("P7c fixed protein object has unexpected dimensions.")
}
rm(protein_object)
invisible(gc())

phenotype <- as.data.table(phenotype_object$Members)[, .(
  f.eid = as.character(f.eid),
  MultiOrganImbalanceZ = as.numeric(MultiOrganImbalanceZ),
  OverallAgeDevZ = as.numeric(OverallAgeDevZ),
  age = as.numeric(age), Sex = as.integer(Sex)
)]
rm(phenotype_object)
baseline <- as.data.table(readRDS(baseline_file))[, .(
  f.eid = as.character(f.eid), BMI = as.numeric(bmi)
)]
covariates <- baseline[phenotype, on = "f.eid", nomatch = 0L]
covariates <- covariates[f.eid %chin% common_ids]
setorder(covariates, f.eid)
if (nrow(covariates) != expected_common_n || uniqueN(covariates$f.eid) != expected_common_n || anyNA(covariates)) {
  stop("P7c common-sample covariates do not contain exactly V3-common complete participants.")
}

row_index <- match(covariates$f.eid, protein_data$f.eid)
if (anyNA(row_index) || anyDuplicated(row_index)) stop("P7c protein/common-sample ID match failed.")
message("Extracting the fixed-scale V3-common-person protein analysis matrix...")
protein_matrix <- as.matrix(protein_data[row_index, ..protein_names])
storage.mode(protein_matrix) <- "double"
rm(protein_data, baseline, phenotype, row_index)
invisible(gc())
if (!identical(dim(protein_matrix), c(expected_common_n, 2916L)) || anyNA(protein_matrix)) {
  stop("P7c protein analysis matrix is incomplete.")
}

covariates[, SexFactor := factor(Sex)]
design <- model.matrix(
  ~ MultiOrganImbalanceZ + OverallAgeDevZ + age + SexFactor + BMI,
  data = covariates
)
term_name <- "MultiOrganImbalanceZ"
if (!term_name %in% colnames(design) || qr(design)$rank != ncol(design)) {
  stop("P7c protein-model design matrix is rank deficient or lacks the imbalance term.")
}

message("Fitting 2,916 protein models by a shared full-rank OLS design...")
cross_design <- crossprod(design)
cross_outcome <- crossprod(design, protein_matrix)
inverse_design <- chol2inv(chol(cross_design))
coefficient_matrix <- inverse_design %*% cross_outcome
residual_ss <- colSums(protein_matrix^2) - colSums(coefficient_matrix * cross_outcome)
residual_ss <- pmax(residual_ss, 0)
degrees_freedom <- nrow(design) - ncol(design)
term_index <- match(term_name, colnames(design))
if (is.na(term_index)) stop("Could not locate the imbalance coefficient in the shared design.")
beta <- as.numeric(coefficient_matrix[term_index, ])
standard_error <- sqrt((residual_ss / degrees_freedom) * inverse_design[term_index, term_index])
t_statistic <- beta / standard_error
p_value <- 2 * pt(abs(t_statistic), df = degrees_freedom, lower.tail = FALSE)
partial_r <- t_statistic / sqrt(t_statistic^2 + degrees_freedom)

associations <- data.table(
  AnalysisVersion = analysis_version,
  Protein = protein_names,
  AssayLabel = protein_names,
  GeneSymbol = protein_names,
  N = nrow(design),
  Events = NA_integer_,
  Formula = "protein_z ~ phenotype ImbalanceZ + fixed V3 Overall AgeDev z + age + sex + BMI",
  ProteinScaleReferenceN = expected_reference_n,
  PhenotypeScaleReferenceN = expected_phenotype_n,
  SEType = "ordinary OLS",
  Beta = beta,
  SE = standard_error,
  T_statistic = t_statistic,
  DF = degrees_freedom,
  PartialR = partial_r,
  P_value = p_value,
  CI_low = beta - qt(0.975, df = degrees_freedom) * standard_error,
  CI_high = beta + qt(0.975, df = degrees_freedom) * standard_error
)
associations[, FDR_BH_2916 := p.adjust(P_value, method = "BH")]
associations[, `:=`(
  FDRSignificant = FDR_BH_2916 < 0.05,
  Direction = fifelse(Beta > 0, "positive", fifelse(Beta < 0, "negative", "null"))
)]
setorder(associations, P_value, Protein)

# Historical effect comparisons run separately against the frozen V2 archive.
legacy_comparison <- data.table()
legacy_summary <- data.table()

qc <- data.table(
  AnalysisVersion = analysis_version,
  Check = c(
    "FixedProteinReferenceN", "PhenotypeCommonN", "ProteinTestN", "BHFDRFamilyN",
    "DesignFullRank", "ModelRowsComplete", "ProteinLabelsUnique",
    "ProteinAssociationRowsComplete"
  ),
  Value = c(
    expected_reference_n, nrow(design), nrow(associations), length(associations$P_value),
    qr(design)$rank, sum(!complete.cases(covariates)), uniqueN(associations$Protein),
    sum(!is.finite(associations$Beta) | !is.finite(associations$SE) |
          !is.finite(associations$P_value) | !is.finite(associations$FDR_BH_2916))
  ),
  Expected = c(expected_reference_n, expected_common_n, 2916, 2916, ncol(design), 0, 2916, 0)
)
qc[, Status := ifelse(Value == Expected, "PASS", "FAIL")]
qc <- rbind(qc, legacy_summary, fill = TRUE)
if (any(qc$Status == "FAIL")) {
  print(qc)
  stop("P7c protein association QC gate failed.")
}

model_object <- list(
  RunID = V3_RUN_ID,
  AnalysisVersion = analysis_version,
  ObjectType = "UKB phenotype-imbalance protein association package",
  ProteinMeasurementObject = "05_Results/analysis_v3/objects/protein_matrix.rds",
  PhenotypeMeasurementObject = "05_Results/analysis_v3/objects/phenotype_measures.rds",
  CommonSampleIDs = covariates$f.eid,
  ModelFormula = associations$Formula[1],
  DesignColumns = colnames(design),
  DesignRank = qr(design)$rank,
  DegreesFreedom = degrees_freedom,
  Associations = associations,
  QC = qc
)

model_path <- file.path(model_dir, "protein_association_models.rds")
association_path <- file.path(table_dir, "protein_associations.csv")
legacy_path <- file.path(qc_dir, "protein_association_legacy_comparison.csv")
qc_path <- file.path(qc_dir, "protein_association_qc.csv")
manifest_path <- file.path(manifest_dir, "p7c_protein_association_manifest.csv")

atomic_save_rds(model_object, model_path)
atomic_fwrite(associations, association_path)
if (nrow(legacy_comparison)) atomic_fwrite(legacy_comparison, legacy_path)
atomic_fwrite(qc, qc_path)
atomic_fwrite(data.table(
  AnalysisVersion = analysis_version,
  Stage = "P7c-protein-associations",
  Status = "completed; 2,916-protein BH family promoted",
  CommonSampleN = nrow(design),
  ProteinN = nrow(associations),
  FDRSignificantN = sum(associations$FDRSignificant),
  FDRPositiveN = sum(associations$FDRSignificant & associations$Beta > 0),
  FDRNegativeN = sum(associations$FDRSignificant & associations$Beta < 0),
  AssociationTable = "05_Results/analysis_v3/tables/protein_associations.csv",
  QCPath = "05_Results/analysis_v3/qc/protein_association_qc.csv"
), manifest_path)

message("P7c protein association models completed.")
print(associations[, .(
  Tests = .N,
  FDRSignificant = sum(FDRSignificant),
  Positive = sum(FDRSignificant & Beta > 0),
  Negative = sum(FDRSignificant & Beta < 0),
  MinFDR = min(FDR_BH_2916)
)])
print(qc)
