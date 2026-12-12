options(stringsAsFactors = FALSE)

suppressWarnings(suppressPackageStartupMessages({
  library(data.table)
  library(survival)
}))

source(file.path(Sys.getenv("BALANCE_CODE_ROOT", "."), "scripts/00_setup.R"))
v3_assert_context()
analysis_version <- "ANALYSIS_V3"
project_dir <- PACKAGE_WORK_ROOT
root <- file.path(project_dir, "05_Results/analysis_v3")
outcome_file <- file.path(root, "objects/external_disease_outcomes.rds")
object_dir <- file.path(root, "objects")
table_dir <- file.path(root, "tables")
qc_dir <- file.path(root, "qc")
manifest_dir <- file.path(root, "manifests")
for (d in c(object_dir, table_dir, qc_dir, manifest_dir)) {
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

outcomes <- readRDS(outcome_file)
stopifnot(identical(outcomes$RunID,V3_RUN_ID))
if (!identical(outcomes$AnalysisVersion, analysis_version)) {
  stop("External disease outcome object is not ANALYSIS_V3.")
}

group_levels <- c("Low/Low", "Low/High", "High/Low", "High/High")

extract_term <- function(fit, term, d, model, group = NA_character_) {
  coefficients <- summary(fit)$coefficients
  confidence <- summary(fit)$conf.int
  if (!term %in% rownames(coefficients)) {
    stop("Missing term ", term, " for ", unique(d$Cohort), " / ", unique(d$Outcome))
  }
  data.table(
    AnalysisVersion = analysis_version,
    Cohort = unique(d$Cohort),
    Outcome = unique(d$Outcome),
    EndpointType = unique(d$EndpointType),
    Model = model,
    Term = term,
    Group = group,
    Reference = ifelse(model == "JointStrata", group_levels[1L], NA_character_),
    N = nrow(d), Events = sum(d$Event == 1L),
    MedianFollowupYears = median(d$FollowupYears),
    HR = confidence[term, "exp(coef)"],
    CI_low = confidence[term, "lower .95"],
    CI_high = confidence[term, "upper .95"],
    beta = coefficients[term, "coef"],
    SE = coefficients[term, "se(coef)"],
    Statistic = coefficients[term, "z"],
    P_value = coefficients[term, "Pr(>|z|)"],
    C_index = unname(summary(fit)$concordance[1L]),
    ModelFormula = paste(deparse(formula(fit)), collapse = " ")
  )
}

continuous_rows <- list()
joint_rows <- list()
descriptive_rows <- list()
ph_rows <- list()
model_objects <- list()

keys <- unique(outcomes$Data[, .(Cohort, Outcome)])
for (i in seq_len(nrow(keys))) {
  cohort_i <- keys$Cohort[i]
  outcome_i <- keys$Outcome[i]
  key <- paste(cohort_i, outcome_i, sep = "__")
  d <- copy(outcomes$Data[Cohort == cohort_i & Outcome == outcome_i])
  d[, `:=`(
    ParticipantID = as.character(ParticipantID),
    age = as.numeric(age),
    SexFactor = factor(Sex),
    JointStratum = factor(JointStratum, levels = group_levels),
    Event = as.integer(Event),
    FollowupYears = as.numeric(FollowupYears),
    MeanOrganAgeDevZ = as.numeric(MeanOrganAgeDevZ),
    MultiOrganImbalanceZ = as.numeric(MultiOrganImbalanceZ)
  )]
  d <- d[
    complete.cases(
      FollowupYears, Event, age, SexFactor,
      MeanOrganAgeDevZ, MultiOrganImbalanceZ, JointStratum
    ) & FollowupYears > 0 & Event %in% c(0L, 1L)
  ]
  if (nrow(d) < 50L || sum(d$Event == 1L) < 10L ||
      uniqueN(d$ParticipantID) != nrow(d) || uniqueN(d$JointStratum) != 4L) {
    stop("Invalid disease model sample for ", key)
  }

  continuous_fit <- coxph(
    Surv(FollowupYears, Event) ~ MultiOrganImbalanceZ + MeanOrganAgeDevZ + age + SexFactor,
    data = d, ties = "efron", x = TRUE
  )
  joint_fit <- coxph(
    Surv(FollowupYears, Event) ~ JointStratum + age + SexFactor,
    data = d, ties = "efron", x = TRUE
  )

  continuous_rows[[key]] <- rbindlist(list(
    extract_term(continuous_fit, "MultiOrganImbalanceZ", d, "ContinuousMeanAdjusted"),
    extract_term(continuous_fit, "MeanOrganAgeDevZ", d, "ContinuousMeanAdjusted")
  ))
  joint_rows[[key]] <- rbindlist(lapply(group_levels[-1L], function(group) {
    extract_term(joint_fit, paste0("JointStratum", group), d, "JointStrata", group)
  }))

  descriptive_rows[[key]] <- d[, .(
    N = .N, Events = sum(Event == 1L), EventPercent = 100 * mean(Event == 1L),
    MedianFollowupYears = median(FollowupYears), MeanAge = mean(age),
    FemalePercent = 100 * mean(as.character(SexFactor) == "2")
  ), by = JointStratum][, `:=`(
    AnalysisVersion = analysis_version, Cohort = cohort_i, Outcome = outcome_i
  )]

  ph_continuous <- cox.zph(continuous_fit)
  ph_joint <- cox.zph(joint_fit)
  ph_rows[[key]] <- rbindlist(list(
    data.table(
      AnalysisVersion = analysis_version, Cohort = cohort_i, Outcome = outcome_i,
      Model = "ContinuousMeanAdjusted", Term = rownames(ph_continuous$table),
      ChiSquare = ph_continuous$table[, "chisq"], DF = ph_continuous$table[, "df"],
      P_value = ph_continuous$table[, "p"]
    ),
    data.table(
      AnalysisVersion = analysis_version, Cohort = cohort_i, Outcome = outcome_i,
      Model = "JointStrata", Term = rownames(ph_joint$table),
      ChiSquare = ph_joint$table[, "chisq"], DF = ph_joint$table[, "df"],
      P_value = ph_joint$table[, "p"]
    )
  ))
  model_objects[[key]] <- list(
    Continuous = continuous_fit,
    JointStrata = joint_fit,
    ModelData = d[, .(
      ParticipantID, Cohort, Outcome, FollowupYears, Event, age, Sex,
      MeanOrganAgeDevZ, MultiOrganImbalanceZ, JointStratum
    )]
  )
}

continuous <- rbindlist(continuous_rows, fill = TRUE)
joint <- rbindlist(joint_rows, fill = TRUE)
descriptive <- rbindlist(descriptive_rows, fill = TRUE)
ph <- rbindlist(ph_rows, fill = TRUE)

# Figure-wide multiplicity families: one for the 16 continuous imbalance estimates
# and one for the 48 joint-stratum contrasts.
continuous[, FDR := p.adjust(P_value, method = "BH"), by = Term]
continuous[, FDRScope := fifelse(
  Term == "MultiOrganImbalanceZ",
  "BH across 16 cohort-endpoint imbalance estimates",
  "BH across 16 cohort-endpoint mean-organ-AgeDev estimates"
)]
joint[, FDR := p.adjust(P_value, method = "BH")]
joint[, FDRScope := "BH across all available cohort-endpoint joint-stratum contrasts"]

imbalance <- continuous[Term == "MultiOrganImbalanceZ"]
qc <- imbalance[, .(
  AnalysisVersion, Cohort, Outcome, N, Events, HR, CI_low, CI_high, P_value, FDR,
  Status = fifelse(
    N >= 50L & Events >= 10L & is.finite(HR) & is.finite(CI_low) &
      is.finite(CI_high) & CI_low > 0 & CI_high > CI_low,
    "PASS", "FAIL"
  )
)]
if (nrow(qc) != 16L || any(qc$Status != "PASS")) {
  print(qc)
  stop("External disease model QC failed.")
}

result_object <- list(
  RunID = V3_RUN_ID,
  AnalysisVersion = analysis_version,
  ExposureScale = "Fixed cohort/reference-wave measurement object; no risk-set restandardization",
  ContinuousResults = continuous,
  JointStrataResults = joint,
  Descriptive = descriptive,
  PH = ph,
  Models = model_objects
)

object_path <- file.path(object_dir, "external_disease_models.rds")
continuous_path <- file.path(table_dir, "external_disease_continuous.csv")
joint_path <- file.path(table_dir, "external_disease_joint_strata.csv")
descriptive_path <- file.path(table_dir, "external_disease_joint_strata_descriptive.csv")
ph_path <- file.path(qc_dir, "external_disease_ph.csv")
qc_path <- file.path(qc_dir, "external_disease_model_qc.csv")
manifest_path <- file.path(manifest_dir, "external_disease_model_manifest.csv")

atomic_save_rds(result_object, object_path)
atomic_fwrite(continuous, continuous_path)
atomic_fwrite(joint, joint_path)
atomic_fwrite(descriptive, descriptive_path)
atomic_fwrite(ph, ph_path)
atomic_fwrite(qc, qc_path)
atomic_fwrite(data.table(
  AnalysisVersion = analysis_version,
  OutcomeObject = "05_Results/analysis_v3/objects/external_disease_outcomes.rds",
  ContinuousResults = "05_Results/analysis_v3/tables/external_disease_continuous.csv",
  JointResults = "05_Results/analysis_v3/tables/external_disease_joint_strata.csv",
  RiskSetRestandardization = FALSE
), manifest_path)

print(imbalance[, .(Cohort, Outcome, N, Events, HR, CI_low, CI_high, P_value, FDR)])
message("Wrote external disease models: ", object_path)
