options(stringsAsFactors = FALSE)

suppressWarnings(suppressPackageStartupMessages({
  library(data.table)
}))

source(file.path(Sys.getenv("BALANCE_CODE_ROOT", "."), "scripts/00_setup.R"))
v3_assert_context()
analysis_version <- "ANALYSIS_V3"
project_dir <- PACKAGE_WORK_ROOT
args <- commandArgs(trailingOnly = TRUE)
scope <- if (length(args) >= 1L) tolower(args[[1]]) else "phenotype"
if(scope != "phenotype") stop("ProAge transition scope is not yet adapted.")
if (!scope %in% c("phenotype", "proage")) stop("Scope must be phenotype or proage.")
outcome_file <- file.path(
  project_dir, "05_Results/analysis_v3/objects",
  if (scope == "proage") "ukb_proage_outcomes.rds" else "ukb_outcomes.rds"
)
object_dir <- file.path(project_dir, "05_Results/analysis_v3/objects")
table_dir <- file.path(project_dir, "05_Results/analysis_v3/tables")
qc_dir <- file.path(project_dir, "05_Results/analysis_v3/qc")
manifest_dir <- file.path(project_dir, "05_Results/analysis_v3/manifests")
dir.create(object_dir, recursive = TRUE, showWarnings = FALSE)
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

if (!file.exists(outcome_file)) stop("Missing P1 outcome object: ", outcome_file)
outcome_object <- readRDS(outcome_file)
if (!identical(outcome_object$RunID,V3_RUN_ID) || !identical(outcome_object$AnalysisVersion, analysis_version)) {
  stop("P1 outcome object is not ANALYSIS_V3.")
}
outcomes <- copy(as.data.table(outcome_object$UKBOutcomes))
domains <- c(
  "CVD", "MetabolicDiseases", "LiverDiseases", "KidneyDiseases",
  "PulmonaryDiseases", "ImmuneDiseases"
)
status_columns <- paste0(domains, "_status")
time_columns <- paste0(domains, "_follow_up")
required_columns <- c("f.eid", status_columns, time_columns)
missing_columns <- setdiff(required_columns, names(outcomes))
if (length(missing_columns)) {
  stop("Missing transition inputs: ", paste(missing_columns, collapse = "; "))
}

status_matrix <- as.matrix(outcomes[, ..status_columns])
time_matrix <- as.matrix(outcomes[, ..time_columns])
storage.mode(status_matrix) <- "numeric"
storage.mode(time_matrix) <- "numeric"

valid_status <- is.na(status_matrix) | status_matrix %in% c(0, 1)
valid_time <- is.na(status_matrix) | (is.finite(time_matrix) & time_matrix > 0)
row_valid <- rowSums(!valid_status | !valid_time) == 0L
baseline_count <- rowSums(is.na(status_matrix))

derive_transition <- function(eligible, target_event_number, transition_name) {
  eligible_index <- which(eligible & row_valid)
  transition_status <- status_matrix[eligible_index, , drop = FALSE]
  transition_time <- time_matrix[eligible_index, , drop = FALSE]

  event_time <- transition_time
  event_time[transition_status != 1 | is.na(transition_status)] <- Inf
  event_time <- t(apply(event_time, 1L, sort, na.last = TRUE))
  kth_event_time <- event_time[, target_event_number]

  censor_time <- transition_time
  censor_time[transition_status != 0 | is.na(transition_status)] <- Inf
  earliest_censor <- apply(censor_time, 1L, min, na.rm = TRUE)

  event <- is.finite(kth_event_time) & kth_event_time <= earliest_censor
  follow_up <- ifelse(event, kth_event_time, earliest_censor)
  if (any(!is.finite(follow_up) | follow_up <= 0)) {
    stop("Unable to define positive finite follow-up for ", transition_name)
  }

  data.table(
    AnalysisVersion = analysis_version,
    f.eid = outcomes$f.eid[eligible_index],
    Transition = transition_name,
    BaselineDiseaseCount = baseline_count[eligible_index],
    follow_up = as.numeric(follow_up),
    status = as.integer(event)
  )
}

transition_list <- list(
  derive_transition(
    baseline_count == 0L, 1L, "incidence_baseline_to_1st"
  ),
  derive_transition(
    baseline_count == 0L, 2L, "multimorbidity_baseline_to_2nd"
  ),
  derive_transition(
    baseline_count == 1L, 1L, "progression_1st_to_2nd"
  )
)
transitions <- rbindlist(transition_list, use.names = TRUE)
transition_order <- c(
  "incidence_baseline_to_1st",
  "multimorbidity_baseline_to_2nd",
  "progression_1st_to_2nd"
)
transitions[, Transition := factor(Transition, levels = transition_order)]
setorder(transitions, Transition, f.eid)
transitions[, Transition := as.character(Transition)]

risk_sets <- transitions[, .(
  N = .N,
  Events = sum(status),
  MedianFollowUpYears = median(follow_up),
  MinFollowUpYears = min(follow_up),
  MaxFollowUpYears = max(follow_up)
), by = Transition]
risk_sets[, AnalysisVersion := analysis_version]
setcolorder(risk_sets, c("AnalysisVersion", "Transition", setdiff(
  names(risk_sets), c("AnalysisVersion", "Transition")
)))

expected_n <- data.table(
  Transition = transition_order,
  ExpectedN = c(sum(baseline_count == 0L & row_valid),
                sum(baseline_count == 0L & row_valid),
                sum(baseline_count == 1L & row_valid))
)
risk_sets <- expected_n[risk_sets, on = "Transition"]
risk_sets[, NMatchesEligiblePopulation := N == ExpectedN]

qc <- rbindlist(list(
  data.table(
    AnalysisVersion = analysis_version,
    Check = c(
      "P1OutcomeObjectVersion", "ParticipantIDsUnique", "StatusValuesValid",
      "NonPrevalentFollowUpValid", "TransitionDefinitionsComplete",
      "TransitionParticipantIDsUnique", "TransitionFollowUpPositive",
      "TransitionStatusBinary", "RiskSetNMatchesEligibility"
    ),
    Value = c(
      outcome_object$AnalysisVersion,
      uniqueN(outcomes$f.eid),
      sum(!valid_status),
      sum(!valid_time),
      uniqueN(transitions$Transition),
      transitions[, all(uniqueN(f.eid) == .N), by = Transition]$V1 |> all(),
      all(is.finite(transitions$follow_up) & transitions$follow_up > 0),
      all(transitions$status %in% c(0L, 1L)),
      all(risk_sets$NMatchesEligiblePopulation)
    ),
    Status = c(
      ifelse(identical(outcome_object$AnalysisVersion, analysis_version), "PASS", "FAIL"),
      ifelse(uniqueN(outcomes$f.eid) == nrow(outcomes), "PASS", "FAIL"),
      ifelse(sum(!valid_status) == 0L, "PASS", "FAIL"),
      ifelse(sum(!valid_time) == 0L, "PASS", "FAIL"),
      ifelse(uniqueN(transitions$Transition) == 3L, "PASS", "FAIL"),
      ifelse(transitions[, all(uniqueN(f.eid) == .N), by = Transition]$V1 |> all(), "PASS", "FAIL"),
      ifelse(all(is.finite(transitions$follow_up) & transitions$follow_up > 0), "PASS", "FAIL"),
      ifelse(all(transitions$status %in% c(0L, 1L)), "PASS", "FAIL"),
      ifelse(all(risk_sets$NMatchesEligiblePopulation), "PASS", "FAIL")
    )
  ),
  risk_sets[, .(
    AnalysisVersion,
    Check = paste0("RiskSet_", Transition),
    Value = paste0("N=", N, "; events=", Events),
    Status = ifelse(NMatchesEligiblePopulation & Events > 0 & Events < N, "PASS", "FAIL")
  )]
), fill = TRUE)

if (any(qc$Status != "PASS")) {
  print(qc)
  stop("UKB multimorbidity transition QC gate failed.")
}

transition_object <- list(
  RunID = V3_RUN_ID,
  AnalysisVersion = analysis_version,
  Scope = scope,
  ObjectType = "UKB fixed multimorbidity transition risk sets",
  SourceOutcomeObject = if (scope == "proage") {
    "05_Results/analysis_v3/objects/ukb_proage_outcomes.rds"
  } else {
    "05_Results/analysis_v3/objects/ukb_outcomes.rds"
  },
  Domains = domains,
  Rules = list(
    BaselineDiseaseCount = "number of six organ-disease domains prevalent at baseline",
    FirstDisease = "among participants with zero baseline diseases, first dated incident organ disease",
    SecondDiseaseFromHealthy = "among participants with zero baseline diseases, second dated incident organ disease",
    SecondDiseaseFromOne = "among participants with exactly one baseline disease, first additional dated incident organ disease",
    Censoring = "earliest available disease-free censoring time among domains needed before the target transition"
  ),
  RiskSets = transitions,
  Summary = risk_sets,
  QC = qc
)

object_path <- file.path(object_dir, if (scope == "proage") {
  "ukb_proage_multimorbidity_transitions.rds"
} else "ukb_multimorbidity_transitions.rds")
summary_path <- file.path(table_dir, if (scope == "proage") {
  "ukb_proage_multimorbidity_transition_risk_sets.csv"
} else "ukb_multimorbidity_transition_risk_sets.csv")
qc_path <- file.path(qc_dir, if (scope == "proage") {
  "ukb_proage_multimorbidity_transition_qc.csv"
} else "ukb_multimorbidity_transition_qc.csv")
manifest_path <- file.path(manifest_dir, if (scope == "proage") {
  "p5a_ukb_proage_transition_manifest.csv"
} else "p5a_ukb_transition_manifest.csv")

atomic_save_rds(transition_object, object_path)
atomic_fwrite(risk_sets, summary_path)
atomic_fwrite(qc, qc_path)
atomic_fwrite(data.table(
  AnalysisVersion = analysis_version,
  Stage = if (scope == "proage") "P5a-proage-transition-risk-sets" else "P5a-transition-risk-sets",
  Status = "completed; fixed UKB multimorbidity transition risk sets promoted",
  TransitionN = uniqueN(transitions$Transition),
  ParticipantTransitionRows = nrow(transitions),
  ObjectPath = normalizePath(object_path, winslash = "/"),
  SummaryPath = normalizePath(summary_path, winslash = "/"),
  QCPath = normalizePath(qc_path, winslash = "/")
), manifest_path)

message("P5a multimorbidity transition risk sets completed.")
print(risk_sets)
print(qc)
