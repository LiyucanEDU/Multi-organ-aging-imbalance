# Portable workspace configuration for multi-organ aging imbalance analyses.
PACKAGE_ROOT <- normalizePath(Sys.getenv("BALANCE_CODE_ROOT", "."), winslash="/", mustWork=TRUE)
PACKAGE_WORK_ROOT <- file.path(PACKAGE_ROOT, "work")
V3_RUN_ID <- "RUN_ANALYSIS_V3_NO_EARLY_DEATH_EXTERNAL_UNIFIED_20261030"
PARENT_V3_RUN_ID <- V3_RUN_ID
V4_RUN_ID <- "RUN_ANALYSIS_V4_CHARLS_WAVE5_LINKAGE_20261106"
V3_ANALYSIS_VERSION <- "ANALYSIS_V3"
V3_PROJECT_ROOT <- PACKAGE_WORK_ROOT
V3_RESULTS_ROOT <- file.path(PACKAGE_WORK_ROOT,"05_Results/analysis_v3")
V3_FIGURES_ROOT <- file.path(PACKAGE_WORK_ROOT,"06_Figures/analysis_v3")
V3_RUN_ROOT <- file.path(PACKAGE_WORK_ROOT,"run_metadata")
for (v in c("analysis_v3","analysis_v4")) for (sub in c("objects","models","tables","qc","manifests"))
  dir.create(file.path(PACKAGE_WORK_ROOT,"05_Results",v,sub), recursive=TRUE, showWarnings=FALSE)
dir.create(file.path(PACKAGE_ROOT,"figures"), showWarnings=FALSE)
v3_assert_context <- function() {
  if (!file.exists(file.path(PACKAGE_ROOT,"README.md"))) stop("Set BALANCE_CODE_ROOT to the unpacked package root.")
  invisible(TRUE)
}
v4_assert_context <- v3_assert_context
