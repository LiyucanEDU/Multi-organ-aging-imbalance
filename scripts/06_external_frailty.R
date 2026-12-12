options(stringsAsFactors = FALSE)

suppressWarnings(suppressPackageStartupMessages({
  library(data.table)
  library(survival)
}))

source(file.path(Sys.getenv("BALANCE_CODE_ROOT", "."), "scripts/00_setup.R"))
v4_assert_context()
analysis_version <- "ANALYSIS_V4"
project_dir <- PACKAGE_WORK_ROOT
root <- file.path(project_dir, "05_Results/analysis_v4")
gee_library <- file.path(root, "../install_cache/p6_r_library")
if (!requireNamespace("geepack", quietly = TRUE)) {
  stop("Install geepack in your R library before running this script.")
}
external_file <- file.path(V3_RESULTS_ROOT, "objects/external_age_measure_objects.rds")
group_file <- file.path(V3_RESULTS_ROOT, "objects/external_groups.rds")
elsa_fi_file <- file.path(PACKAGE_ROOT, "inputs/external/20260609-ELSA-ClassicFI60-W1Fixed-wave1to9-main-cache.rds")
charls_fi14_file <- file.path(PACKAGE_ROOT, "inputs/external/20260611-CHARLS-FI39-wave1to4-cache.rds")
charls_fi5_file <- file.path(PACKAGE_ROOT, "inputs/external/20260612-CHARLS-FI39-wave5-raw-cache.rds")
required_inputs <- c(
  external_file, group_file, elsa_fi_file, charls_fi14_file, charls_fi5_file
)
if (any(!file.exists(required_inputs))) {
  stop("Missing P6b input: ", paste(required_inputs[!file.exists(required_inputs)], collapse = ", "))
}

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

external <- readRDS(external_file)
groups <- readRDS(group_file)
if (!identical(external$RunID,PARENT_V3_RUN_ID) || !identical(groups$RunID,PARENT_V3_RUN_ID) ||
    !identical(external$AnalysisVersion, "ANALYSIS_V3") ||
    !identical(groups$AnalysisVersion, "ANALYSIS_V3")) {
  stop("P6b inputs are not consistently ANALYSIS_V4.")
}

elsa_cache <- readRDS(elsa_fi_file)
elsa_fi <- as.data.table(elsa_cache$fi_long)[, .(
  ParticipantID = as.character(ID), Wave = as.integer(wave),
  VisitTime = as.numeric(interview_year),
  FrailtyIndex = as.numeric(ClassicFI60),
  FrailtyPercent = as.numeric(ClassicFI60_percent)
)]
elsa_fi <- elsa_fi[
  nzchar(trimws(ParticipantID)) & is.finite(FrailtyIndex) &
    is.finite(FrailtyPercent)
]
if (uniqueN(elsa_fi, by = c("ParticipantID", "Wave")) != nrow(elsa_fi)) {
  stop("Duplicate ELSA FI rows by participant and wave.")
}

charls_cache14 <- readRDS(charls_fi14_file)
charls_cache5 <- readRDS(charls_fi5_file)
charls_fi14 <- as.data.table(charls_cache14$fi39_long)[, .(
  ParticipantID = as.character(ID), Wave = as.integer(wave),
  VisitDate = as.IDate(interview_date), VisitYear = as.numeric(interview_year),
  VisitMonth = as.numeric(interview_month),
  FrailtyIndex = as.numeric(CHARLS_FI39),
  FrailtyPercent = as.numeric(CHARLS_FI39_percent)
)]
# Align official identifiers before joining survey waves.
crosswalk_path <- file.path(PACKAGE_ROOT,"inputs/external/H_CHARLS_D_Data.dta")
id_map <- as.data.table(haven::read_dta(crosswalk_path,col_select=c(ID,ID_w1)))
id_map[,`:=`(ID=as.character(ID),ID_w1=as.character(ID_w1))]
id_map <- id_map[!is.na(ID)&nzchar(ID)&!is.na(ID_w1)&nzchar(ID_w1)]
stopifnot(!anyDuplicated(id_map$ID),!anyDuplicated(id_map$ID_w1))
exposure_ids <- unique(as.character(groups$Cohorts$CHARLS$ParticipantID))
stopifnot(all(exposure_ids%in%id_map$ID_w1))
fi5_raw <- as.data.table(charls_cache5$fi39_long)
fi5_raw[,ID:=as.character(ID)]
direct_matches <- sum(is.finite(fi5_raw$CHARLS_FI39)&fi5_raw$ID%in%exposure_ids)
fi5_mapped <- merge(fi5_raw,id_map,by="ID",all.x=TRUE)
id_qc <- data.table(OfficialCrosswalkPairs=nrow(id_map),ExposureIDs=length(exposure_ids),
 ExposureIDsMapped=sum(exposure_ids%in%id_map$ID_w1),Wave5SourceRows=nrow(fi5_raw),
 DirectValidMatches=direct_matches,Wave5MappedRows=sum(!is.na(fi5_mapped$ID_w1)),
 MappedValidMatches=sum(is.finite(fi5_mapped$CHARLS_FI39)&fi5_mapped$ID_w1%in%exposure_ids))
stopifnot(id_qc$MappedValidMatches==8882L,id_qc$Wave5MappedRows==13083L)
fi5_mapped <- fi5_mapped[!is.na(ID_w1)&nzchar(ID_w1)]
fi5_mapped[,ID:=ID_w1];fi5_mapped[,ID_w1:=NULL]
charls_cache5$fi39_long <- fi5_mapped
atomic_fwrite(id_qc,file.path(qc_dir,"charls_official_identifier_crosswalk_qc.csv"))

charls_fi5 <- as.data.table(charls_cache5$fi39_long)[, .(
  ParticipantID = as.character(ID), Wave = as.integer(wave),
  VisitDate = as.IDate(NA), VisitYear = as.numeric(interview_year),
  VisitMonth = as.numeric(interview_month),
  FrailtyIndex = as.numeric(CHARLS_FI39),
  FrailtyPercent = as.numeric(CHARLS_FI39_percent)
)]
charls_fi <- rbindlist(list(charls_fi14, charls_fi5), use.names = TRUE)
charls_fi[, VisitTime := fifelse(
  !is.na(VisitDate), as.numeric(VisitDate) / 365.2425 + 1970,
  fifelse(
    is.finite(VisitYear) & is.finite(VisitMonth),
    VisitYear + (VisitMonth - 0.5) / 12,
    VisitYear
  )
)]
charls_fi <- charls_fi[
  nzchar(trimws(ParticipantID)) & is.finite(FrailtyIndex) &
    is.finite(FrailtyPercent) & is.finite(VisitTime),
  .(ParticipantID, Wave, VisitTime, FrailtyIndex, FrailtyPercent)
]
if (uniqueN(charls_fi, by = c("ParticipantID", "Wave")) != nrow(charls_fi)) {
  stop("Duplicate CHARLS FI rows by participant and wave.")
}

fi_data <- list(ELSA = elsa_fi, CHARLS = charls_fi)
landmark_definitions <- list(
  ELSA = list(landmarks = c(2L, 4L, 6L), maximum_wave = 9L),
  CHARLS = list(landmarks = c(1L, 3L), maximum_wave = 5L)
)

make_same_wave_data <- function(cohort, waves) {
  metrics <- copy(as.data.table(external$Cohorts[[cohort]]))
  metrics[, `:=`(
    ParticipantID = as.character(ParticipantID), Wave = as.integer(Timepoint)
  )]
  metrics <- metrics[
    Wave %in% waves & is.finite(MultiOrganImbalanceZ) & is.finite(MeanOrganAgeDevZ),
    .(
      ParticipantID, Wave, age = as.numeric(age), Sex = as.integer(Sex),
      MeanOrganAgeDevZ = as.numeric(MeanOrganAgeDevZ),
      MultiOrganImbalanceZ = as.numeric(MultiOrganImbalanceZ)
    )
  ]
  joined <- fi_data[[cohort]][metrics, on = c("ParticipantID", "Wave"), nomatch = 0L]
  complete_columns <- c(
    "ParticipantID", "Wave", "FrailtyIndex", "FrailtyPercent", "age", "Sex",
    "MeanOrganAgeDevZ", "MultiOrganImbalanceZ"
  )
  joined <- joined[complete.cases(joined[, ..complete_columns])]
  joined[, `:=`(Cohort = cohort, SexFactor = factor(Sex), WaveFactor = factor(Wave))]
  setorder(joined, ParticipantID, Wave)
  joined[]
}

same_wave_data <- list(
  ELSA = make_same_wave_data("ELSA", c(2L, 4L, 6L)),
  CHARLS = make_same_wave_data("CHARLS", c(1L, 3L))
)

fit_gaussian_exchangeable_gee <- function(formula, id, data, tolerance = 1e-10, max_iterations = 100L) {
  model_frame <- model.frame(formula, data = data, na.action = na.fail)
  y <- model.response(model_frame)
  x <- model.matrix(attr(model_frame, "terms"), data = model_frame)
  id <- as.character(id)
  if (length(id) != nrow(x) || anyNA(id)) stop("Invalid GEE participant identifiers.")
  cluster_indices <- split(seq_len(nrow(x)), id)
  cluster_stats <- lapply(cluster_indices, function(index) {
    xi <- x[index, , drop = FALSE]
    yi <- y[index]
    list(
      index = index, m = length(index), XtX = crossprod(xi), Xty = crossprod(xi, yi),
      Sx = colSums(xi), Sy = sum(yi)
    )
  })
  beta <- as.numeric(qr.solve(crossprod(x), crossprod(x, y)))
  names(beta) <- colnames(x)
  alpha <- 0
  converged <- FALSE
  for (iteration in seq_len(max_iterations)) {
    residual <- as.numeric(y - x %*% beta)
    phi <- sum(residual^2) / (nrow(x) - ncol(x))
    pair_n <- sum(vapply(cluster_stats, function(z) z$m * (z$m - 1) / 2, numeric(1)))
    pair_product <- sum(vapply(cluster_stats, function(z) {
      ri <- residual[z$index]
      ((sum(ri)^2 - sum(ri^2)) / 2)
    }, numeric(1)))
    proposed_alpha <- if (pair_n > 0 && phi > 0) pair_product / (phi * pair_n) else 0
    maximum_cluster_size <- max(vapply(cluster_stats, `[[`, integer(1), "m"))
    lower_bound <- if (maximum_cluster_size > 1L) -0.95 / (maximum_cluster_size - 1) else -0.95
    proposed_alpha <- min(0.95, max(lower_bound, proposed_alpha))
    bread <- matrix(0, ncol(x), ncol(x))
    rhs <- numeric(ncol(x))
    for (z in cluster_stats) {
      diagonal_weight <- 1 / (1 - proposed_alpha)
      common_weight <- -proposed_alpha /
        ((1 - proposed_alpha) * (1 - proposed_alpha + z$m * proposed_alpha))
      bread <- bread + diagonal_weight * z$XtX + common_weight * tcrossprod(z$Sx)
      rhs <- rhs + as.numeric(diagonal_weight * z$Xty + common_weight * z$Sx * z$Sy)
    }
    updated_beta <- as.numeric(qr.solve(bread, rhs))
    if (max(abs(updated_beta - beta)) < tolerance && abs(proposed_alpha - alpha) < tolerance) {
      beta <- updated_beta
      alpha <- proposed_alpha
      converged <- TRUE
      break
    }
    beta <- updated_beta
    alpha <- proposed_alpha
  }
  names(beta) <- colnames(x)
  residual <- as.numeric(y - x %*% beta)
  phi <- sum(residual^2) / (nrow(x) - ncol(x))
  bread <- matrix(0, ncol(x), ncol(x))
  meat <- matrix(0, ncol(x), ncol(x))
  for (z in cluster_stats) {
    diagonal_weight <- 1 / (1 - alpha)
    common_weight <- -alpha / ((1 - alpha) * (1 - alpha + z$m * alpha))
    bread <- bread + diagonal_weight * z$XtX + common_weight * tcrossprod(z$Sx)
    xi <- x[z$index, , drop = FALSE]
    ri <- residual[z$index]
    score <- as.numeric(diagonal_weight * crossprod(xi, ri) +
                          common_weight * z$Sx * sum(ri))
    meat <- meat + tcrossprod(score)
  }
  bread_inverse <- solve(bread)
  cluster_n <- length(cluster_stats)
  finite_sample_correction <- cluster_n / (cluster_n - 1) *
    (nrow(x) - 1) / (nrow(x) - ncol(x))
  robust_vcov <- bread_inverse %*% meat %*% bread_inverse * finite_sample_correction
  dimnames(robust_vcov) <- list(colnames(x), colnames(x))
  list(
    coefficients = beta, robust_vcov = robust_vcov, alpha = alpha, phi = phi,
    iterations = iteration, converged = converged, rows = nrow(x), clusters = cluster_n
  )
}

fit_gee <- function(d) {
  message(
    "GEE / ", d$Cohort[1], " rows=", nrow(d), " participants=", uniqueN(d$ParticipantID),
    " sex_levels=", paste(levels(droplevels(d$SexFactor)), collapse = "|")
  )
  if (nlevels(droplevels(d$SexFactor)) != 2L) {
    stop("GEE data do not contain both sex levels for ", d$Cohort[1])
  }
  fit <- fit_gaussian_exchangeable_gee(
    FrailtyPercent ~ MultiOrganImbalanceZ + MeanOrganAgeDevZ + age + SexFactor,
    id = d$ParticipantID,
    data = d
  )
  se_all <- sqrt(diag(fit$robust_vcov))
  z_all <- fit$coefficients / se_all
  co <- data.table(
    Term = names(fit$coefficients), Estimate = as.numeric(fit$coefficients),
    Std.err = as.numeric(se_all), Wald = as.numeric(z_all^2),
    `Pr(>|W|)` = 2 * pnorm(abs(z_all), lower.tail = FALSE)
  )
  term <- co[Term == "MultiOrganImbalanceZ"]
  if (nrow(term) != 1L) stop("Could not extract GEE imbalance coefficient for ", d$Cohort[1])
  beta <- as.numeric(term$Estimate)
  se <- as.numeric(term$Std.err)
  list(
    result = data.table(
      AnalysisVersion = analysis_version,
      Cohort = d$Cohort[1], Outcome = "Same-wave frailty-index burden",
      Scale = "FI percentage points per 1-s.d. higher imbalance",
      Rows = nrow(d), Participants = uniqueN(d$ParticipantID),
      Waves = paste(sort(unique(d$Wave)), collapse = ","),
      Beta = beta, RobustSE = se, CI_low = beta - 1.96 * se,
      CI_high = beta + 1.96 * se, P_value = as.numeric(term[["Pr(>|W|)"]]),
      WorkingCorrelation = "exchangeable",
      Adjustment = "fixed mean organ AgeDev, age and sex"
    ),
    compact = list(
      coefficients = co,
      robust_vcov = fit$robust_vcov,
      working_correlation = fit$alpha, scale = fit$phi,
      iterations = fit$iterations, converged = fit$converged,
      rows = nrow(d), participants = uniqueN(d$ParticipantID)
    )
  )
}

gee_fits <- lapply(same_wave_data, fit_gee)
gee_results <- rbindlist(lapply(gee_fits, `[[`, "result"))
fit_geepack_reference <- function(d) {
  fit <- geepack::geeglm(
    FrailtyPercent ~ MultiOrganImbalanceZ + MeanOrganAgeDevZ + age + SexFactor,
    id = ParticipantID,
    data = d,
    family = gaussian(link = "identity"),
    corstr = "exchangeable",
    std.err = "san.se"
  )
  coefficients <- summary(fit)$coefficients
  term <- "MultiOrganImbalanceZ"
  if (!term %in% rownames(coefficients)) {
    stop("Could not extract geepack reference coefficient for ", d$Cohort[1])
  }
  se_column <- intersect(c("Std.err", "Robust S.E.", "Robust S.E"), colnames(coefficients))[1L]
  if (is.na(se_column)) {
    stop("Could not identify geepack robust SE column for ", d$Cohort[1])
  }
  data.table(
    Cohort = d$Cohort[1],
    GeepackVersion = as.character(utils::packageVersion("geepack")),
    ReferenceBeta = as.numeric(coefficients[term, "Estimate"]),
    ReferenceRobustSE = as.numeric(coefficients[term, se_column])
  )
}
# Input-compatibility adapter: geepack coerces IDs to numeric internally.
# Relabel reference-check clusters only; preserve memberships and fitted models.
reference_data <- lapply(same_wave_data, function(x) {
  d <- copy(x)
  d[, ParticipantID := match(ParticipantID, unique(ParticipantID))]
  d
})
gee_reference <- rbindlist(lapply(reference_data, fit_geepack_reference))
gee_validation <- gee_reference[gee_results[, .(Cohort, CurrentBeta = Beta, CurrentRobustSE = RobustSE)],
                                on = "Cohort"]
gee_validation[, `:=`(
  AnalysisVersion = analysis_version,
  AbsoluteBetaDelta = abs(CurrentBeta - ReferenceBeta),
  AbsoluteRobustSEDelta = abs(CurrentRobustSE - ReferenceRobustSE),
  BetaTolerance = 2e-4,
  RobustSETolerance = 5e-5
)]
gee_validation[, Status := ifelse(
  AbsoluteBetaDelta <= BetaTolerance & AbsoluteRobustSEDelta <= RobustSETolerance,
  "PASS", "FAIL"
)]

make_landmark_interval <- function(cohort, landmark_wave, maximum_wave, threshold) {
  metric <- copy(as.data.table(groups$Cohorts[[cohort]]))
  metric[, `:=`(
    ParticipantID = as.character(ParticipantID), Wave = as.integer(Timepoint)
  )]
  metric <- metric[
    Wave == landmark_wave & is.finite(MultiOrganImbalanceZ) &
      is.finite(MeanOrganAgeDevZ) & !is.na(JointStratum),
    .(
      ParticipantID, age = as.numeric(age), Sex = as.integer(Sex),
      MeanOrganAgeDevZ = as.numeric(MeanOrganAgeDevZ),
      MultiOrganImbalanceZ = as.numeric(MultiOrganImbalanceZ),
      JointStratum = as.character(JointStratum)
    )
  ]
  landmark_fi <- fi_data[[cohort]][Wave == landmark_wave, .(
    ParticipantID, LandmarkVisitTime = VisitTime, LandmarkFI = FrailtyIndex
  )]
  baseline <- landmark_fi[metric, on = "ParticipantID", nomatch = 0L]
  baseline <- baseline[is.finite(LandmarkFI) & LandmarkFI < threshold]
  followup <- fi_data[[cohort]][
    Wave > landmark_wave & Wave <= maximum_wave,
    .(ParticipantID, FollowupWave = Wave, FollowupVisitTime = VisitTime, FollowupFI = FrailtyIndex)
  ]
  candidates <- followup[baseline, on = "ParticipantID", allow.cartesian = TRUE, nomatch = 0L]
  candidates[, FollowupYears := FollowupVisitTime - LandmarkVisitTime]
  candidates[, TimeSource := fifelse(
    is.finite(FollowupYears) & FollowupYears > 0,
    "observed interview time", "two-year wave-interval approximation"
  )]
  candidates[
    !is.finite(FollowupYears) | FollowupYears <= 0,
    FollowupYears := 2 * (FollowupWave - landmark_wave)
  ]
  candidates <- candidates[is.finite(FollowupYears) & FollowupYears > 0]
  interval <- candidates[, {
    event_rows <- which(FollowupFI >= threshold)
    if (length(event_rows)) {
      first_event <- event_rows[which.min(FollowupYears[event_rows])]
      list(
        FollowupYears = FollowupYears[first_event], Event = 1L,
        EventOrCensorWave = FollowupWave[first_event], EventOrCensorFI = FollowupFI[first_event],
        TimeSource = TimeSource[first_event]
      )
    } else {
      last_visit <- which.max(FollowupYears)
      list(
        FollowupYears = FollowupYears[last_visit], Event = 0L,
        EventOrCensorWave = FollowupWave[last_visit], EventOrCensorFI = FollowupFI[last_visit],
        TimeSource = TimeSource[last_visit]
      )
    }
  }, by = .(
    ParticipantID, age, Sex, MeanOrganAgeDevZ, MultiOrganImbalanceZ,
    JointStratum, LandmarkVisitTime, LandmarkFI
  )]
  interval[, `:=`(
    Cohort = cohort, LandmarkWave = landmark_wave, Threshold = threshold,
    SexFactor = factor(Sex),
    JointStratum = factor(JointStratum, levels = c("Low/Low", "Low/High", "High/Low", "High/High"))
  )]
  interval[]
}

build_threshold_data <- function(threshold) {
  pieces <- list()
  index <- 0L
  for (cohort in names(landmark_definitions)) {
    definition <- landmark_definitions[[cohort]]
    for (landmark in definition$landmarks) {
      index <- index + 1L
      pieces[[index]] <- make_landmark_interval(
        cohort, landmark, definition$maximum_wave, threshold
      )
    }
  }
  rbindlist(pieces, use.names = TRUE)
}

fit_cox_models <- function(d, threshold_label) {
  d <- copy(d)
  d[, LandmarkFactor := factor(LandmarkWave)]
  setorder(d, ParticipantID, LandmarkWave)
  message(
    "Landmark Cox / ", d$Cohort[1], " / ", threshold_label,
    " rows=", nrow(d), " persons=", uniqueN(d$ParticipantID),
    " events=", sum(d$Event), " sex_levels=",
    paste(levels(droplevels(d$SexFactor)), collapse = "|"),
    " landmark_levels=", paste(levels(droplevels(d$LandmarkFactor)), collapse = "|")
  )
  continuous_fit <- survival::coxph(
    Surv(FollowupYears, Event) ~ MultiOrganImbalanceZ + MeanOrganAgeDevZ +
      age + SexFactor + strata(LandmarkFactor) + cluster(ParticipantID),
    data = d, ties = "efron", x = TRUE, y = TRUE
  )
  group_fit <- survival::coxph(
    Surv(FollowupYears, Event) ~ JointStratum + age + SexFactor +
      strata(LandmarkFactor) + cluster(ParticipantID),
    data = d, ties = "efron", x = TRUE, y = TRUE
  )
  extract_cox <- function(fit, terms) {
    fit_summary <- summary(fit)
    co <- as.data.table(fit_summary$coefficients, keep.rownames = "Term")[, .(
      Term, Beta = coef, RobustSE = `robust se`, P_value = `Pr(>|z|)`
    )]
    ci <- as.data.table(fit_summary$conf.int, keep.rownames = "Term")[, .(
      Term, HR = `exp(coef)`, CI_low = `lower .95`, CI_high = `upper .95`
    )]
    out <- merge(co, ci, by = "Term", all = FALSE)
    out[Term %in% terms]
  }
  continuous_term <- extract_cox(continuous_fit, "MultiOrganImbalanceZ")
  if (nrow(continuous_term) != 1L) stop("Missing incident-frailty imbalance term.")
  continuous_result <- data.table(
    AnalysisVersion = analysis_version,
    Cohort = d$Cohort[1], Threshold = threshold_label,
    Rows = nrow(d), Participants = uniqueN(d$ParticipantID), Events = sum(d$Event),
    HR = continuous_term$HR, CI_low = continuous_term$CI_low,
    CI_high = continuous_term$CI_high, P_value = continuous_term$P_value,
    Adjustment = "fixed mean organ AgeDev, age, sex; landmark-stratified; participant-clustered"
  )
  group_terms <- paste0("JointStratum", c("Low/High", "High/Low", "High/High"))
  group_result <- extract_cox(group_fit, group_terms)
  group_result[, Group := sub("^JointStratum", "", Term)]
  group_result <- group_result[, .(
    AnalysisVersion = analysis_version,
    Cohort = d$Cohort[1], Threshold = threshold_label, Reference = "Low/Low",
    Group, Rows = nrow(d), Participants = uniqueN(d$ParticipantID), Events = sum(d$Event),
    HR, CI_low, CI_high, P_value
  )]
  safe_ph <- function(fit, model_name) {
    z <- tryCatch(cox.zph(fit, transform = "km"), error = function(e) NULL)
    if (is.null(z)) {
      return(data.table(Model = model_name, Term = NA_character_, ChiSquare = NA_real_,
                        DF = NA_real_, P_value = NA_real_, Status = "ERROR"))
    }
    tab <- as.data.table(z$table, keep.rownames = "Term")
    setnames(tab, c("Term", "chisq", "df", "p"), c("Term", "ChiSquare", "DF", "P_value"))
    tab[, `:=`(Model = model_name, Status = "PASS")]
    tab[]
  }
  ph <- rbindlist(list(
    safe_ph(continuous_fit, "Continuous"), safe_ph(group_fit, "JointStrata")
  ), fill = TRUE)
  ph[, `:=`(
    AnalysisVersion = analysis_version, Cohort = d$Cohort[1], Threshold = threshold_label
  )]
  risk <- d[, .(
    N = .N, Participants = uniqueN(ParticipantID), Events = sum(Event),
    MedianFollowupYears = median(FollowupYears),
    MinimumFollowupYears = min(FollowupYears), MaximumFollowupYears = max(FollowupYears),
    ApproximateTimeN = sum(TimeSource == "two-year wave-interval approximation")
  ), by = .(Cohort, LandmarkWave)]
  risk[, `:=`(AnalysisVersion = analysis_version, Threshold = threshold_label)]
  list(
    continuous = continuous_result, groups = group_result, ph = ph, risk = risk,
    compact = list(
      continuous_coefficients = coef(continuous_fit),
      continuous_vcov = vcov(continuous_fit),
      group_coefficients = coef(group_fit), group_vcov = vcov(group_fit),
      rows = nrow(d), participants = uniqueN(d$ParticipantID), events = sum(d$Event)
    )
  )
}

thresholds <- c(Primary025 = 0.25, Sensitivity021 = 0.21)
landmark_data <- lapply(thresholds, build_threshold_data)
wave5_coverage <- rbindlist(lapply(names(landmark_data),function(key) {
 landmark_data[[key]][Cohort=="CHARLS",.(Rows=.N,Events=sum(Event),
  Wave5EventOrCensor=sum(EventOrCensorWave==5L),Wave5Events=sum(EventOrCensorWave==5L&Event==1L),
  MaxOutcomeWave=max(EventOrCensorWave)),by=.(Cohort,LandmarkWave)][,Threshold:=key]
}))
stopifnot(nrow(wave5_coverage)==4L,all(wave5_coverage$Wave5EventOrCensor>0L),all(wave5_coverage$MaxOutcomeWave==5L))
atomic_fwrite(wave5_coverage,file.path(qc_dir,"charls_wave5_risk_set_coverage.csv"))
atomic_save_rds(list(RunID=V4_RUN_ID,AnalysisVersion=analysis_version,LandmarkData=landmark_data),file.path(object_dir,"external_frailty_landmark_data.rds"))

cox_results <- list()
for (threshold_name in names(landmark_data)) {
  for (cohort in names(landmark_definitions)) {
    key <- paste(threshold_name, cohort, sep = "__")
    d <- landmark_data[[threshold_name]][Cohort == cohort]
    if (!nrow(d) || sum(d$Event) == 0L || any(d$FollowupYears <= 0)) {
      stop("Invalid landmark risk set for ", key)
    }
    cox_results[[key]] <- fit_cox_models(d, threshold_name)
  }
}

incident_results <- rbindlist(lapply(cox_results, `[[`, "continuous"), fill = TRUE)
joint_results <- rbindlist(lapply(cox_results, `[[`, "groups"), fill = TRUE)
ph_results <- rbindlist(lapply(cox_results, `[[`, "ph"), fill = TRUE)
risk_summary <- rbindlist(lapply(cox_results, `[[`, "risk"), fill = TRUE)
setorder(incident_results, Threshold, Cohort)
setorder(joint_results, Threshold, Cohort, Group)
setorder(risk_summary, Threshold, Cohort, LandmarkWave)

landmark_metric_delta <- 0
for (cohort in names(landmark_definitions)) {
  measurement <- as.data.table(external$Cohorts[[cohort]])[, .(
    ParticipantID = as.character(ParticipantID), Timepoint = as.character(Timepoint),
    MeasurementMean = as.numeric(MeanOrganAgeDevZ),
    MeasurementImbalance = as.numeric(MultiOrganImbalanceZ)
  )]
  grouped <- as.data.table(groups$Cohorts[[cohort]])[, .(
    ParticipantID = as.character(ParticipantID), Timepoint = as.character(Timepoint),
    GroupMean = as.numeric(MeanOrganAgeDevZ), GroupImbalance = as.numeric(MultiOrganImbalanceZ)
  )]
  comparison <- measurement[grouped, on = c("ParticipantID", "Timepoint"), nomatch = 0L]
  landmark_metric_delta <- max(
    landmark_metric_delta,
    abs(comparison$MeasurementMean - comparison$GroupMean),
    abs(comparison$MeasurementImbalance - comparison$GroupImbalance),
    na.rm = TRUE
  )
}

expected_landmark_rows <- sum(vapply(landmark_definitions, function(x) length(x$landmarks), integer(1))) *
  length(thresholds)
gee_missing <- sum(!is.finite(gee_results$Beta) | !is.finite(gee_results$RobustSE) |
                     !is.finite(gee_results$P_value))
gee_nonconverged <- sum(!vapply(gee_fits, function(x) x$compact$converged, logical(1)))
incident_missing <- sum(!is.finite(incident_results$HR) | !is.finite(incident_results$CI_low) |
                          !is.finite(incident_results$CI_high) | !is.finite(incident_results$P_value))
joint_missing <- sum(!is.finite(joint_results$HR) | !is.finite(joint_results$CI_low) |
                       !is.finite(joint_results$CI_high) | !is.finite(joint_results$P_value))
qc <- data.table(
  AnalysisVersion = analysis_version,
  Check = c(
    "GEEImplementation", "FrailtyBurdenCohortN", "FrailtyBurdenModelsComplete",
    "FrailtyBurdenGEEConvergence", "GEEReferenceImplementationAgreement",
    "LandmarkThresholdN", "LandmarkRiskSetRows", "PositiveLandmarkFollowup",
    "LandmarkEventsPresent", "IncidentContinuousModelsComplete",
    "JointStrataContrastsComplete", "FixedMetricIdentity", "PHDiagnosticsProduced"
  ),
  Value = c(
    "GaussianExchangeableSandwich", uniqueN(gee_results$Cohort), gee_missing,
    gee_nonconverged, sum(gee_validation$Status != "PASS"),
    uniqueN(incident_results$Threshold), nrow(risk_summary),
    sum(risk_summary$MinimumFollowupYears <= 0), sum(risk_summary$Events <= 0),
    incident_missing, joint_missing, format(landmark_metric_delta, scientific = TRUE),
    sum(ph_results$Status == "PASS")
  ),
  Expected = c(
    "GaussianExchangeableSandwich", "2", "0", "0", "0", "2",
    as.character(expected_landmark_rows), "0", "0",
    "0", "0", "0e+00", as.character(nrow(ph_results))
  )
)
qc[, Status := ifelse(as.character(Value) == Expected, "PASS", "FAIL")]
if (any(qc$Status != "PASS")) {
  print(gee_results)
  print(incident_results)
  print(joint_results)
  print(risk_summary)
  print(qc)
  stop("P6b external frailty QC gate failed.")
}

model_object <- list(
  RunID = V4_RUN_ID,
  AnalysisVersion = analysis_version,
  ObjectType = "External fixed-scale frailty model package",
  ParentAnalysisVersion = "ANALYSIS_V3", ParentRunID = PARENT_V3_RUN_ID,
  Correction = "Official CHARLS wave-5 ID to ID_w1 crosswalk",
  SourceMeasurementObject = "05_Results/analysis_v3/objects/external_age_measure_objects.rds",
  SourceGroupingObject = "05_Results/analysis_v3/objects/external_groups.rds",
  FrailtyDefinitions = list(
    ELSA = "60-item deficit-accumulation FI; >=30 observed items in source reconstruction",
    CHARLS = "39-item FI; >=80% observed items in source reconstruction",
    PrimaryThreshold = 0.25,
    SensitivityThreshold = 0.21
  ),
  LandmarkDefinitions = landmark_definitions,
  BurdenModel = "Gaussian identity-link GEE; exchangeable correlation; robust participant-clustered SE; fixed mean organ AgeDev, age and sex",
  IncidentModel = "Landmark-stratified Cox; participant-clustered robust SE; fixed mean organ AgeDev, age and sex",
  BurdenResults = gee_results,
  GEEImplementationValidation = gee_validation,
  IncidentContinuousResults = incident_results,
  IncidentJointStrataResults = joint_results,
  LandmarkRiskSets = risk_summary,
  ProportionalHazards = ph_results,
  CompactModels = c(
    lapply(gee_fits, `[[`, "compact"),
    lapply(cox_results, `[[`, "compact")
  ),
  QC = qc
)

model_path <- file.path(model_dir, "external_frailty_models.rds")
burden_path <- file.path(table_dir, "frailty_burden_associations.csv")
incident_path <- file.path(table_dir, "incident_frailty_landmark_associations.csv")
joint_path <- file.path(table_dir, "incident_frailty_joint_strata.csv")
risk_path <- file.path(table_dir, "incident_frailty_landmark_risk_sets.csv")
ph_path <- file.path(qc_dir, "incident_frailty_ph.csv")
gee_validation_path <- file.path(qc_dir, "frailty_gee_implementation_validation.csv")
qc_path <- file.path(qc_dir, "external_frailty_qc.csv")
manifest_path <- file.path(manifest_dir, "p6b_external_frailty_manifest.csv")

atomic_save_rds(model_object, model_path)
atomic_fwrite(gee_results, burden_path)
atomic_fwrite(incident_results, incident_path)
atomic_fwrite(joint_results, joint_path)
atomic_fwrite(risk_summary, risk_path)
atomic_fwrite(ph_results, ph_path)
atomic_fwrite(gee_validation, gee_validation_path)
atomic_fwrite(qc, qc_path)
atomic_fwrite(data.table(
  AnalysisVersion = analysis_version,
  Stage = "P6b-external-frailty",
  Status = "completed; fixed-scale frailty burden and repeated-landmark models promoted",
  PrimaryThreshold = 0.25,
  SensitivityThreshold = 0.21,
  BurdenCohortN = uniqueN(gee_results$Cohort),
  IncidentModelN = nrow(incident_results),
  JointContrastN = nrow(joint_results),
  ModelObject = "05_Results/analysis_v4/models/external_frailty_models.rds",
  QCPath = "05_Results/analysis_v4/qc/external_frailty_qc.csv"
), manifest_path)

message("P6b external frailty analyses completed.")
print(gee_results)
print(incident_results)
print(joint_results[Threshold == "Primary025"])
print(risk_summary)
print(qc)
