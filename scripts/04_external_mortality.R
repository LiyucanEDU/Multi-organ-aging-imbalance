options(stringsAsFactors = FALSE)

suppressWarnings(suppressPackageStartupMessages({
  library(data.table)
  library(survival)
  library(metafor)
}))

source(file.path(Sys.getenv("BALANCE_CODE_ROOT", "."), "scripts/00_setup.R"))
v3_assert_context()
analysis_version <- "ANALYSIS_V3"
project_dir <- PACKAGE_WORK_ROOT
root <- file.path(project_dir, "05_Results/analysis_v3")
outcome_file <- file.path(root, "objects/external_mortality_outcomes.rds")
group_file <- file.path(root, "objects/external_groups.rds")

object_dir <- file.path(root, "objects")
model_dir <- file.path(root, "models")
table_dir <- file.path(root, "tables")
qc_dir <- file.path(root, "qc")
manifest_dir <- file.path(root, "manifests")
for (d in c(object_dir, model_dir, table_dir, qc_dir, manifest_dir)) {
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
groups <- readRDS(group_file)
stopifnot(identical(groups$RunID,V3_RUN_ID))
if (!identical(outcomes$AnalysisVersion, analysis_version) ||
    !identical(groups$AnalysisVersion, analysis_version)) {
  stop("External mortality inputs are not consistently ANALYSIS_V3.")
}

group_levels <- c(
  "Low/Low", "Low/High", "High/Low", "High/High"
)

extract_term <- function(fit, term, d, cohort, model, group = NA_character_) {
  coefficients <- summary(fit)$coefficients
  confidence <- summary(fit)$conf.int
  if (!term %in% rownames(coefficients)) stop("Missing term ", term, " for ", cohort, " / ", model)
  data.table(
    AnalysisVersion = analysis_version,
    Cohort = cohort,
    Endpoint = "All-cause mortality",
    Model = model,
    Term = term,
    Group = group,
    Reference = ifelse(model == "JointStrata", group_levels[1L], NA_character_),
    N = nrow(d), Persons = uniqueN(d$ParticipantID), Events = sum(d$Event == 1L),
    MedianFollowupYears = median(d$FollowupYears, na.rm = TRUE),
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

for (cohort in names(outcomes$Cohorts)) {
  outcome <- copy(as.data.table(outcomes$Cohorts[[cohort]]))
  metric <- copy(as.data.table(groups$Cohorts[[cohort]]))
  outcome[, `:=`(ParticipantID = as.character(ParticipantID), Timepoint = as.character(Timepoint))]
  metric[, `:=`(ParticipantID = as.character(ParticipantID), Timepoint = as.character(Timepoint))]
  d <- metric[outcome, on = c("ParticipantID", "Timepoint"), nomatch = 0L]
  d[, `:=`(
    age = as.numeric(age), SexFactor = factor(Sex),
    JointStratum = factor(JointStratum, levels = group_levels),
    Event = as.integer(Event), FollowupYears = as.numeric(FollowupYears),
    MeanOrganAgeDevZ = as.numeric(MeanOrganAgeDevZ),
    MultiOrganImbalanceZ = as.numeric(MultiOrganImbalanceZ)
  )]
  d <- d[
    complete.cases(
      FollowupYears, Event, age, SexFactor,
      MeanOrganAgeDevZ, MultiOrganImbalanceZ, JointStratum
    ) & FollowupYears > 0 & Event %in% c(0L, 1L)
  ]
  if (nrow(d) < 100L || sum(d$Event == 1L) < 10L || uniqueN(d$ParticipantID) != nrow(d)) {
    stop("Invalid mortality model sample for ", cohort)
  }

  continuous_fit <- coxph(
    Surv(FollowupYears, Event) ~ MultiOrganImbalanceZ + MeanOrganAgeDevZ + age + SexFactor,
    data = d, ties = "efron", x = TRUE
  )
  joint_fit <- coxph(
    Surv(FollowupYears, Event) ~ JointStratum + age + SexFactor,
    data = d, ties = "efron", x = TRUE
  )

  continuous_rows[[cohort]] <- rbindlist(list(
    extract_term(continuous_fit, "MultiOrganImbalanceZ", d, cohort, "ContinuousMeanAdjusted"),
    extract_term(continuous_fit, "MeanOrganAgeDevZ", d, cohort, "ContinuousMeanAdjusted")
  ))
  joint_rows[[cohort]] <- rbindlist(lapply(group_levels[-1L], function(group) {
    extract_term(
      joint_fit, paste0("JointStratum", group), d, cohort, "JointStrata", group
    )
  }))

  descriptive_rows[[cohort]] <- d[, .(
    N = .N, Persons = uniqueN(ParticipantID), Events = sum(Event == 1L),
    EventPercent = 100 * mean(Event == 1L),
    MedianFollowupYears = median(FollowupYears),
    MeanAge = mean(age), FemalePercent = 100 * mean(as.character(SexFactor) == "2")
  ), by = JointStratum][, `:=`(
    AnalysisVersion = analysis_version, Cohort = cohort
  )]

  ph_continuous <- cox.zph(continuous_fit)
  ph_joint <- cox.zph(joint_fit)
  ph_rows[[cohort]] <- rbindlist(list(
    data.table(
      AnalysisVersion = analysis_version, Cohort = cohort,
      Model = "ContinuousMeanAdjusted", Term = rownames(ph_continuous$table),
      ChiSquare = ph_continuous$table[, "chisq"], DF = ph_continuous$table[, "df"],
      P_value = ph_continuous$table[, "p"]
    ),
    data.table(
      AnalysisVersion = analysis_version, Cohort = cohort,
      Model = "JointStrata", Term = rownames(ph_joint$table),
      ChiSquare = ph_joint$table[, "chisq"], DF = ph_joint$table[, "df"],
      P_value = ph_joint$table[, "p"]
    )
  ))
  model_objects[[cohort]] <- list(
    Continuous = continuous_fit, JointStrata = joint_fit,
    ModelData = d[, .(
      ParticipantID, Timepoint, FollowupYears, Event, age, Sex,
      MeanOrganAgeDevZ, MultiOrganImbalanceZ, JointStratum,
      TimeSource, EventIntervalDays
    )]
  )
}

continuous <- rbindlist(continuous_rows, fill = TRUE)
joint <- rbindlist(joint_rows, fill = TRUE)
descriptive <- rbindlist(descriptive_rows, fill = TRUE)
ph <- rbindlist(ph_rows, fill = TRUE)
continuous[, FDR_BH_across_cohorts := p.adjust(P_value, method = "BH"), by = Term]
joint[, FDR_BH_within_cohort := p.adjust(P_value, method = "BH"), by = Cohort]

imbalance_terms <- continuous[Term == "MultiOrganImbalanceZ"]
meta_fit <- metafor::rma.uni(
  yi = imbalance_terms$beta,
  sei = imbalance_terms$SE,
  method = "REML",
  test = "knha"
)
meta <- data.table(
  AnalysisVersion = analysis_version,
  Endpoint = "All-cause mortality",
  Term = "MultiOrganImbalanceZ",
  K = meta_fit$k,
  Cohorts = paste(imbalance_terms$Cohort, collapse = ";"),
  PooledHR = exp(as.numeric(meta_fit$b)),
  CI_low = exp(meta_fit$ci.lb),
  CI_high = exp(meta_fit$ci.ub),
  P_value = meta_fit$pval,
  Tau2 = meta_fit$tau2,
  I2 = meta_fit$I2,
  Method = "REML random effects with Hartung-Knapp CI"
)

qc <- imbalance_terms[, .(
  AnalysisVersion, Cohort, N, Events, HR, CI_low, CI_high, P_value,
  Status = fifelse(
    N >= 100L & Events >= 10L & is.finite(HR) & is.finite(CI_low) &
      is.finite(CI_high) & CI_low > 0 & CI_high > CI_low,
    "PASS", "FAIL"
  )
)]
if (nrow(qc) != 5L || any(qc$Status != "PASS") || meta$K != 5L) {
  stop("External mortality model QC failed.")
}

result_object <- list(
  RunID = V3_RUN_ID,
  AnalysisVersion = analysis_version,
  ExposureScale = "Fixed cohort/reference-wave measurement object; no risk-set restandardization",
  TimingDefinition = outcomes$Definition,
  ContinuousResults = continuous,
  JointStrataResults = joint,
  Descriptive = descriptive,
  MetaAnalysis = meta,
  PH = ph,
  Models = model_objects
)

object_path <- file.path(object_dir, "external_mortality_models.rds")
continuous_path <- file.path(table_dir, "external_mortality_continuous.csv")
joint_path <- file.path(table_dir, "external_mortality_joint_strata.csv")
descriptive_path <- file.path(table_dir, "external_mortality_joint_strata_descriptive.csv")
meta_path <- file.path(table_dir, "external_mortality_meta.csv")
ph_path <- file.path(qc_dir, "external_mortality_ph.csv")
qc_path <- file.path(qc_dir, "external_mortality_model_qc.csv")
manifest_path <- file.path(manifest_dir, "p7_external_mortality_model_manifest.csv")

atomic_save_rds(result_object, object_path)
atomic_fwrite(continuous, continuous_path)
atomic_fwrite(joint, joint_path)
atomic_fwrite(descriptive, descriptive_path)
atomic_fwrite(meta, meta_path)
atomic_fwrite(ph, ph_path)
atomic_fwrite(qc, qc_path)
atomic_fwrite(data.table(
  AnalysisVersion = analysis_version,
  OutcomeObject = "05_Results/analysis_v3/objects/external_mortality_outcomes.rds",
  MeasurementObject = "05_Results/analysis_v3/objects/external_groups.rds",
  ContinuousResults = "05_Results/analysis_v3/tables/external_mortality_continuous.csv",
  JointResults = "05_Results/analysis_v3/tables/external_mortality_joint_strata.csv",
  MetaAnalysis = "05_Results/analysis_v3/tables/external_mortality_meta.csv",
  RiskSetRestandardization = FALSE
), manifest_path)

print(imbalance_terms)
print(meta)
message("Wrote external mortality models: ", object_path)
