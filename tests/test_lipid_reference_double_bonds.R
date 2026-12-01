library(OptiLCMS)

test_env <- new.env(parent = asNamespace("OptiLCMS"))
if (file.exists("R/Lipidomics_processing.R")) {
  sys.source("R/LipidIsomerGeneration.R", envir = test_env)
  sys.source("R/Lipidomics_processing.R", envir = test_env)
} else {
  test_env$PerformLipidsAnalysis <- get("PerformLipidsAnalysis", asNamespace("OptiLCMS"))
  environment(test_env$PerformLipidsAnalysis) <- test_env
}
test_env$lipidomics_db_search_precursor_cpp <- function(...) stop("Unexpected database search")
test_env$can_generate_eid_lipid_spectrum <- function(...) TRUE
test_env$can_generate_oad_lipid_spectrum <- function(...) TRUE
test_env$generate_eid_lipid_spectrum <- function(lipid, adduct) {
  list(Name = lipid$Name, Spectrum = data.frame(Mass = 100, Intensity = 10),
       PrecursorMz = 800, CompoundClass = "PC", AdductIonName = adduct)
}
test_env$generate_oad_lipid_spectrum <- test_env$generate_eid_lipid_spectrum
test_env$calculate_score <- function(property, scan, scan_isotopes, reference,
                                     reference_isotopes, parameter, annotator_id,
                                     source_type, priority, use_ms2) {
  list(LibraryID = reference$ScanID, Name = reference$Name, InChIKey = reference$InChIKey,
       TotalScore = reference$ScanID, WeightedDotProduct = 0,
       ReverseDotProduct = 0, MatchedPeaksPercentage = 0)
}

database_path <- tempfile(fileext = ".sqlite")
stopifnot(file.create(database_path))
candidates <- data.frame(
  Table = "test", ID = 1:4, PrecursorMZ = 800,
  Name = c("PC 18:2(9,12)/18:2(9,12)", "PC 36:4", "PC 34:1",
           "PC 18:1(9Z)/16:0"),
  AbbreName = c("PC 18:2(9,12)/18:2(9,12)", "PC 36:4",
                "PC 18:1(9)/16:0", ""),
  InChIKey = "key", CompoundClass = "PC", Comment = "",
  RetentionTime = 1, CollisionCrossSection = NA_real_, Adduct = "[M+H]+",
  ExactMass = 799, MolecularWeight = 799, stringsAsFactors = FALSE
)
candidates$MS2Peaks <- I(replicate(4, matrix(c(100, 10), ncol = 2), simplify = FALSE))
mset <- new("mSet")
mset@MSnData <- list(acquisitionMode = "DIA", ion_mode = 1L,
                     peak_mtx = list(c(800, 0, 0, 1)))
mset@MSnResults <- list(
  Concensus_spec = list(0L, list(list(matrix(c(100, 10), ncol = 2)))),
  LipidDBMatchRes = list(candidates)
)
local({
  target <- "TG 18:3(9,12,15)/18:4(6,9,12,15)/18:4(6,9,12,15)"
  decoy <- "TG 8:0/8:0/38:11(5,8,11,14,17,20,23,26,29,32,35)"
  original <- test_env$.lipid_candidate_hypotheses
  on.exit({ test_env$.lipid_candidate_hypotheses <- original }, add = TRUE)
  test_env$.lipid_candidate_hypotheses <- function(name, ...) {
    if (name == "TG 54:11") c(decoy, target) else NA_character_
  }
  tg_mset <- mset
  tg_candidates <- candidates[1:2, , drop = FALSE]
  tg_candidates$Name[1L] <- tg_candidates$AbbreName[1L] <- "TG 54:11"
  tg_candidates$CompoundClass[1L] <- "TG"
  generator <- get("generate_eid_lipid_spectrum", envir = asNamespace("OptiLCMS"))
  spectrum <- generator(list(Name = target, Mass = 799), "[M+H]+")$Spectrum
  measured <- as.matrix(spectrum[, c("Mass", "Intensity")])
  precursor <- which.min(abs(measured[, 1L] - 800))
  tg_candidates$MS2Peaks <- I(list(measured[precursor, , drop = FALSE], measured[1:2, , drop = FALSE]))
  tg_mset@MSnResults$LipidDBMatchRes <- list(tg_candidates)
  tg_mset@MSnResults$Concensus_spec[[2L]][[1L]][[1L]] <- measured
  parameter <- list(CollisionType = "EID", database_fragment_prefilter = TRUE,
                    eid_candidate_limit_per_class = 1L)
  result <- suppressWarnings(test_env$PerformLipidsAnalysis(
    tg_mset, database_path, top_n = 10L, parameter = parameter, source_type = "GeneratedLipid"))
  hits <- result@MSnResults$LipidTopHits$GeneratedDoubleBondHypothesis
  feature <- result@MSnResults$LipidMatchRes[[1L]]
  stats <- feature$EidTgShortlist
  stopifnot(identical(hits[!is.na(hits)], target), sum(is.na(hits)) == 1L,
            stats$CandidatesBefore == 2L, stats$CandidatesFiltered == 1L,
            stats$RetainedWithEvidence == 1L,
            feature$DatabaseFragmentPrefilter$GeneratedEidTgBypassed == 2L)
  result <- suppressWarnings(test_env$PerformLipidsAnalysis(
    tg_mset, database_path, top_n = 1L, parameter = parameter, source_type = "GeneratedLipid"))
  best_tg <- result@MSnResults$LipidMatchRes[[1L]]$EidTgBestHit
  stopifnot(is.na(result@MSnResults$LipidTopHits$GeneratedDoubleBondHypothesis),
            identical(best_tg$GeneratedDoubleBondHypothesis, target), best_tg$Rank == 2L)
  parameter$eid_candidate_limit_per_class <- Inf
  result <- test_env$PerformLipidsAnalysis(
    tg_mset, database_path, top_n = 10L, parameter = parameter, source_type = "GeneratedLipid")
  hits <- result@MSnResults$LipidTopHits$GeneratedDoubleBondHypothesis
  stopifnot(setequal(hits[!is.na(hits)], c(decoy, target)),
            is.null(result@MSnResults$LipidMatchRes[[1L]]$EidTgShortlist))
})
local({
  classes <- c("PC", "PE")
  targets <- paste(classes, "16:0/20:2(11,14)")
  decoys <- paste(classes, "10:0/26:2(17,20)")
  original <- test_env$.lipid_candidate_hypotheses
  on.exit({ test_env$.lipid_candidate_hypotheses <- original }, add = TRUE)
  test_env$.lipid_candidate_hypotheses <- function(name, ...) {
    j <- match(name, paste(classes, "36:2"))
    if (is.na(j)) NA_character_ else c(decoys[j], targets[j])
  }
  class_mset <- mset
  class_candidates <- candidates[1:3, , drop = FALSE]
  class_candidates$Name[1:2] <- class_candidates$AbbreName[1:2] <- paste(classes, "36:2")
  class_candidates$CompoundClass[1:2] <- classes
  generator <- get("generate_eid_lipid_spectrum", envir = asNamespace("OptiLCMS"))
  measured <- do.call(rbind, lapply(targets, function(name) {
    spectrum <- generator(list(Name = name, Mass = 799), "[M+H]+")$Spectrum
    as.matrix(spectrum[, c("Mass", "Intensity")])
  }))
  precursor <- which.min(abs(measured[, 1L] - 800))
  class_candidates$MS2Peaks <- I(list(measured[precursor, , drop = FALSE],
                                     measured[precursor, , drop = FALSE],
                                     measured[1:2, , drop = FALSE]))
  class_mset@MSnResults$LipidDBMatchRes <- list(class_candidates)
  class_mset@MSnResults$Concensus_spec[[2L]][[1L]][[1L]] <- measured
  parameter <- list(CollisionType = "EID", database_fragment_prefilter = TRUE,
                    eid_candidate_limit_per_class = 1L)
  run <- function() suppressWarnings(test_env$PerformLipidsAnalysis(
    class_mset, database_path, top_n = 10L, parameter = parameter, source_type = "GeneratedLipid"))
  result <- run()
  hits <- result@MSnResults$LipidTopHits$GeneratedDoubleBondHypothesis
  detail <- result@MSnResults$LipidMatchRes[[1L]]
  stopifnot(setequal(hits[!is.na(hits)], targets), sum(is.na(hits)) == 1L,
            setequal(names(detail$EidClassShortlist), classes),
            all(vapply(detail$EidClassShortlist, function(x) x$CandidatesRetained == 1L, logical(1L))),
            detail$DatabaseFragmentPrefilter$GeneratedEidClassBypassed == 4L)
  parameter$database_fragment_prefilter <- FALSE
  parameter$eid_candidate_limit_per_class <- Inf
  result <- run()
  stopifnot(all(c(targets, decoys) %in% result@MSnResults$LipidTopHits$GeneratedDoubleBondHypothesis),
            is.null(result@MSnResults$LipidMatchRes[[1L]]$EidClassShortlist))
  parameter$CollisionType <- "OAD"
  parameter$eid_candidate_limit_per_class <- 1L
  result <- run()
  stopifnot(all(c(targets, decoys) %in% result@MSnResults$LipidTopHits$GeneratedDoubleBondHypothesis),
            is.null(result@MSnResults$LipidMatchRes[[1L]]$EidClassShortlist))
})
local({
  new_parameter <- get("new_ms_ref_search_parameter", asNamespace("OptiLCMS"))
  stopifnot(identical(new_parameter()$lipid_bond_rules, "mammalian"),
            identical(new_parameter(lipid_bond_rules = "plant")$lipid_bond_rules, "plant"))

  plant_mset <- mset
  plant_candidate <- candidates[1L, , drop = FALSE]
  plant_candidate$Name <- plant_candidate$AbbreName <- "PG 18:0/16:1"
  plant_candidate$CompoundClass <- "PG"
  plant_mset@MSnResults$LipidDBMatchRes <- list(plant_candidate)
  original <- test_env$.lipid_candidate_hypotheses
  previous_options <- options(OptiLCMS.lipid_bond_rules = "sentinel")
  on.exit({
    test_env$.lipid_candidate_hypotheses <- original
    options(previous_options)
  }, add = TRUE)
  generated <- NULL
  test_env$.lipid_candidate_hypotheses <- function(...) {
    generated <<- original(...)
    generated
  }
  for (collision in c("EID", "OAD")) {
    for (rules in c("mammalian", "plant")) {
      parameter <- list(CollisionType = collision, lipid_bond_rules = rules,
                        database_fragment_prefilter = FALSE)
      suppressWarnings(test_env$PerformLipidsAnalysis(
        plant_mset, database_path, parameter = parameter, source_type = "GeneratedLipid"))
      stopifnot(identical(any(grepl("16:1(3E)", generated, fixed = TRUE)),
                          identical(rules, "plant")),
                identical(getOption("OptiLCMS.lipid_bond_rules"), "sentinel"))
    }
  }
  parameter <- list(CollisionType = "EID", database_fragment_prefilter = FALSE)
  suppressWarnings(test_env$PerformLipidsAnalysis(
    plant_mset, database_path, parameter = parameter, source_type = "GeneratedLipid"))
  stopifnot(!any(grepl("16:1(3E)", generated, fixed = TRUE)),
            identical(getOption("OptiLCMS.lipid_bond_rules"), "sentinel"))
  invalid <- tryCatch(test_env$PerformLipidsAnalysis(
    plant_mset, database_path, parameter = list(lipid_bond_rules = "invalid")),
    error = conditionMessage)
  stopifnot(grepl('parameter$lipid_bond_rules must be', invalid, fixed = TRUE),
            identical(getOption("OptiLCMS.lipid_bond_rules"), "sentinel"))
})
fragment_analysis <- test_env$PerformLipidsAnalysis
fragment_mset <- mset
fragment_candidates <- candidates[rep(1L, 5L), , drop = FALSE]
fragment_candidates$ID <- seq_len(5L)
fragment_candidates$Name <- fragment_candidates$AbbreName <- "PC 16:0/18:1(9)"
fragment_candidates$MS2Peaks <- I(list(
  cbind(c(100.0099, 200), c(5, 5)),
  cbind(c(100.01, 200), c(5, 5)),
  matrix(c(100, 5), ncol = 2),
  matrix(numeric(), ncol = 2),
  "100 5\n200 5"
))
fragment_mset@MSnResults$LipidDBMatchRes <- list(fragment_candidates)
fragment_mset@MSnResults$Concensus_spec[[2]][[1]][[1]] <-
  cbind(c(100, 200, 300), c(10, 10, 10))
for (collision in c("EID", "OAD")) {
  warnings <- character()
  filtered <- withCallingHandlers(
    fragment_analysis(fragment_mset, database_path, top_n = 10L,
                      parameter = list(CollisionType = collision), source_type = "GeneratedLipid"),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  parallel <- suppressWarnings(fragment_analysis(
    fragment_mset, database_path, top_n = 10L, parameter = list(CollisionType = collision),
    source_type = "GeneratedLipid", ncore = 2L))
  stats <- filtered@MSnResults$LipidMatchRes[[1]]$DatabaseFragmentPrefilter
  stopifnot(identical(filtered@MSnResults, parallel@MSnResults),
            setequal(filtered@MSnResults$LipidTopHits$LibraryID, c(1L, 5L)),
            filtered@MSnResults$LipidMatchRes[[1]]$CandidateCount == 5L,
            stats$CandidatesBefore == 5L, stats$CandidatesFiltered == 3L,
            any(grepl("Database fragment prefilter removed", warnings, fixed = TRUE)))
  disabled <- fragment_analysis(
    fragment_mset, database_path, top_n = 10L,
    parameter = list(CollisionType = collision, database_fragment_prefilter = FALSE),
    source_type = "GeneratedLipid")
  stopifnot(all(c(1L, 2L, 3L, 5L) %in% disabled@MSnResults$LipidTopHits$LibraryID),
            is.null(disabled@MSnResults$LipidMatchRes[[1]]$DatabaseFragmentPrefilter))
}
database_only <- fragment_analysis(fragment_mset, database_path, top_n = 10L,
                                  parameter = list(CollisionType = "EID"), source_type = "MspDB")
stopifnot(nrow(database_only@MSnResults$LipidTopHits) == 4L,
          is.null(database_only@MSnResults$LipidMatchRes[[1]]$DatabaseFragmentPrefilter))
for (bad in list(NA, 1, "yes", logical(), c(TRUE, FALSE))) {
  error <- tryCatch(fragment_analysis(fragment_mset, database_path,
    parameter = list(database_fragment_prefilter = bad)), error = identity)
  stopifnot(inherits(error, "error"), grepl("database_fragment_prefilter", conditionMessage(error)))
}
original_collision_inputs <- get(".lipid_collision_reference_inputs", envir = test_env, inherits = TRUE)
test_env$.lipid_collision_reference_inputs <- function(...) list(mass = NA_real_, adduct = "[M+H]+")
eieio_default <- fragment_analysis(fragment_mset, database_path, top_n = 10L,
                                  parameter = list(CollisionType = "EIEIO"), source_type = "GeneratedLipid")
eieio_disabled <- fragment_analysis(
  fragment_mset, database_path, top_n = 10L,
  parameter = list(CollisionType = "EIEIO", database_fragment_prefilter = FALSE),
  source_type = "GeneratedLipid")
stopifnot(identical(eieio_default@MSnResults, eieio_disabled@MSnResults))
test_env$.lipid_collision_reference_inputs <- original_collision_inputs

reuse_mset <- fragment_mset
reuse_mset@MSnResults$LipidDBMatchRes[[1]] <- fragment_candidates[3L, , drop = FALSE]
reuse_mset@MSnResults$Concensus_spec[[2]][[1]][[1]] <- cbind(c(100, 100.005), c(5, 5))
reused <- fragment_analysis(reuse_mset, database_path, parameter = list(CollisionType = "EID"),
                            source_type = "GeneratedLipid")
stopifnot(nrow(reused@MSnResults$LipidTopHits) == 1L)

for (bad in list(matrix(c(Inf, 1), ncol = 2), "NaN 1\n200 1", "broken 1\n200 1")) {
  invalid <- reuse_mset
  invalid@MSnResults$LipidDBMatchRes[[1]]$MS2Peaks <- I(list(bad))
  error <- tryCatch(fragment_analysis(invalid, database_path, parameter = list(CollisionType = "EID"),
                                      source_type = "GeneratedLipid"), error = identity)
  stopifnot(inherits(error, "error"), grepl("database", conditionMessage(error), ignore.case = TRUE))
}
invalid <- reuse_mset
invalid@MSnResults$Concensus_spec[[2]][[1]][[1]][1L, 1L] <- NA_real_
error <- tryCatch(fragment_analysis(invalid, database_path, parameter = list(CollisionType = "EID"),
                                    source_type = "GeneratedLipid"), error = identity)
stopifnot(inherits(error, "error"), grepl("experimental peak masses", conditionMessage(error)))

original_hypotheses <- test_env$.lipid_candidate_hypotheses
test_env$.lipid_candidate_hypotheses <- function(...) c("PC 16:0/18:1(9)", "PC 16:0/18:1(11)")
expanded <- fragment_analysis(reuse_mset, database_path, top_n = 10L,
                              parameter = list(CollisionType = "EID"), source_type = "GeneratedLipid")
stopifnot(nrow(expanded@MSnResults$LipidTopHits) == 2L,
          expanded@MSnResults$LipidMatchRes[[1]]$DatabaseFragmentPrefilter$CandidatesBefore == 2L)
text_mset <- reuse_mset
text_mset@MSnResults$LipidDBMatchRes[[1]]$MS2Peaks <- I(list("100 5"))
parse_count <- 0L
original_parser <- get("parse_ms2peaks", envir = test_env, inherits = TRUE)
test_env$parse_ms2peaks <- function(x) {
  parse_count <<- parse_count + 1L
  original_parser(x)
}
text_expanded <- fragment_analysis(text_mset, database_path, top_n = 10L,
                                   parameter = list(CollisionType = "EID"), source_type = "GeneratedLipid")
stopifnot(nrow(text_expanded@MSnResults$LipidTopHits) == 2L, parse_count == 3L)
rm("parse_ms2peaks", envir = test_env)

original_generator <- test_env$generate_eid_lipid_spectrum
original_score <- test_env$calculate_score
test_env$calculate_score <- function(...) {
  result <- original_score(...)
  result$IsReferenceMatched <- TRUE
  result
}
test_env$generate_eid_lipid_spectrum <- function(...) NULL
seed_fallback <- suppressWarnings(fragment_analysis(
  reuse_mset, database_path, parameter = list(CollisionType = "EID", candidate_selection = "top_match"),
  source_type = "GeneratedLipid"))
stopifnot(nrow(seed_fallback@MSnResults$LipidTopHits) == 1L)
test_env$generate_eid_lipid_spectrum <- original_generator
test_env$calculate_score <- original_score
reuse_mset@MSnResults$Concensus_spec[[2]][[1]][[1]] <- matrix(c(100, 5), ncol = 2)
removed <- suppressWarnings(fragment_analysis(reuse_mset, database_path, top_n = 10L,
                                              parameter = list(CollisionType = "EID"),
                                              source_type = "GeneratedLipid"))
stopifnot(nrow(removed@MSnResults$LipidTopHits) == 0L,
          removed@MSnResults$LipidMatchRes[[1]]$DatabaseFragmentPrefilter$CandidatesFiltered == 2L)
test_env$calculate_score <- function(...) {
  result <- original_score(...)
  result$IsReferenceMatched <- TRUE
  result
}
seed_removed <- suppressWarnings(fragment_analysis(
  reuse_mset, database_path, parameter = list(CollisionType = "EID", candidate_selection = "top_match"),
  source_type = "GeneratedLipid"))
stopifnot(nrow(seed_removed@MSnResults$LipidTopHits) == 0L,
          seed_removed@MSnResults$LipidMatchRes[[1]]$SeedStatus == "reference_match")
test_env$calculate_score <- function(...) {
  result <- original_score(...)
  result$IsAnnotationSuggested <- TRUE
  result
}
suggested_removed <- suppressWarnings(fragment_analysis(
  reuse_mset, database_path, parameter = list(CollisionType = "EID", candidate_selection = "top_match"),
  source_type = "GeneratedLipid"))
stopifnot(nrow(suggested_removed@MSnResults$LipidTopHits) == 0L,
          suggested_removed@MSnResults$LipidMatchRes[[1]]$SeedStatus == "no_reference_match")
test_env$calculate_score <- original_score
test_env$.lipid_candidate_hypotheses <- original_hypotheses

curated_mset <- mset
curated_mset@MSnResults$LipidDBMatchRes[[1]] <- candidates[1L, , drop = FALSE]
curated_mset@MSnResults$LipidDBMatchRes[[1]]$Name <-
  curated_mset@MSnResults$LipidDBMatchRes[[1]]$AbbreName <- "PS 24:0/20:3(8,11,14);O4"
curated_warnings <- character()
curated_result <- withCallingHandlers(fragment_analysis(
  curated_mset, database_path, top_n = 10L,
  parameter = list(CollisionType = "EID", database_fragment_prefilter = FALSE),
  source_type = "GeneratedLipid"), warning = function(w) {
    curated_warnings <<- c(curated_warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
stopifnot(nrow(curated_result@MSnResults$LipidTopHits) == 1L,
          is.na(curated_result@MSnResults$LipidTopHits$GeneratedDoubleBondHypothesis),
          any(grepl("dictionary left positions unresolved", curated_warnings, fixed = TRUE)))
curated_mset@MSnResults$LipidDBMatchRes[[1]]$Name <-
  curated_mset@MSnResults$LipidDBMatchRes[[1]]$AbbreName <- "PS 24:0/20:4(5,8,11,14);O"
curated_result <- fragment_analysis(
  curated_mset, database_path, top_n = 100L,
  parameter = list(CollisionType = "EID", database_fragment_prefilter = FALSE),
  source_type = "GeneratedLipid")
curated_parallel <- fragment_analysis(
  curated_mset, database_path, top_n = 100L, ncore = 2L,
  parameter = list(CollisionType = "EID", database_fragment_prefilter = FALSE),
  source_type = "GeneratedLipid")
stopifnot(identical(curated_result@MSnResults, curated_parallel@MSnResults),
          nrow(curated_result@MSnResults$LipidTopHits) == 2L,
          "PS 24:0/20:4(5,8,11,14)(20OH)" %in%
            curated_result@MSnResults$LipidTopHits$GeneratedDoubleBondHypothesis)
exhaustive_result <- fragment_analysis(
  curated_mset, database_path, top_n = 100L,
  parameter = list(CollisionType = "EID", database_fragment_prefilter = FALSE,
                   hydroxyl_position_mode = "all"), source_type = "GeneratedLipid")
stopifnot(nrow(exhaustive_result@MSnResults$LipidTopHits) == 20L)
bad_mode <- tryCatch(fragment_analysis(mset, database_path,
  parameter = list(hydroxyl_position_mode = "bad")), error = identity)
stopifnot(inherits(bad_mode, "error"), grepl("hydroxyl_position_mode", conditionMessage(bad_mode)))

# The remaining tests exercise existing behaviors independently of this opt-out filter.
legacy_analysis <- test_env$PerformLipidsAnalysis
test_env$PerformLipidsAnalysis <- function(..., parameter = NULL) {
  if (is.null(parameter)) parameter <- get("new_ms_ref_search_parameter", asNamespace("OptiLCMS"))()
  parameter$database_fragment_prefilter <- FALSE
  parameter$hydroxyl_position_mode <- "all"
  legacy_analysis(..., parameter = parameter)
}
parameter <- list(CollisionType = "EID")
seed_parameter <- list(CollisionType = "EID", candidate_selection = "top_match")

hydroxyl_names <- paste0("PS 24:0/20:3(8,11,14)(",
                         c("3OH,10OH", "4OH,10OH", "5OH,10OH",
                           "6OH,12OH", "15OH,18OH"), ")")
hydroxyl_candidates <- candidates[1, , drop = FALSE]
hydroxyl_candidates$Name <- hydroxyl_candidates$AbbreName <- "PS 24:0/20:3;O2"
hydroxyl_candidates$ExactMass <- 961.62
hydroxyl_candidates$PrecursorMZ <- 961.62 + 1.007276466621
hydroxyl_mset <- mset
hydroxyl_mset@MSnData$peak_mtx <- list(c(hydroxyl_candidates$PrecursorMZ, 0, 0, 1))
hydroxyl_mset@MSnResults$LipidDBMatchRes <- list(hydroxyl_candidates)
parse_chains <- get(".eid_sg_parse_chains", envir = test_env, inherits = TRUE)
ladder <- get(".eid_sg_acyl_ladder", envir = test_env, inherits = TRUE)
ps_loss <- get(".eid_sg_header", envir = test_env, inherits = TRUE)$PS
chain <- parse_chains(list(Name = hydroxyl_names[1L]))[2L, , drop = FALSE]
ladder_peaks <- ladder(961.62, chain, "[M+H]+", ps_loss, 30)
ladder_peaks <- ladder_peaks[grepl(" C(4|8|9|16)_", ladder_peaks$Comment), , drop = FALSE]
stopifnot(nrow(ladder_peaks) == 4L)
hydroxyl_mset@MSnResults$Concensus_spec[[2]][[1]][[1]] <-
  cbind(ladder_peaks$Mass, ladder_peaks$Intensity)
saved_hypotheses <- test_env$.lipid_candidate_hypotheses
test_env$.lipid_candidate_hypotheses <- function(...) hydroxyl_names
hydroxyl_parameter <- list(CollisionType = "EID", Ms2Tolerance = 0.02,
                           MassRangeBegin = 0, MassRangeEnd = 2000,
                           hydroxyl_prefilter = TRUE, hydroxyl_prefilter_top_k = 1L)
default_hydroxyl <- test_env$PerformLipidsAnalysis(
  hydroxyl_mset, database_path, top_n = 100L,
  parameter = hydroxyl_parameter[names(hydroxyl_parameter) != "hydroxyl_prefilter"],
  source_type = "GeneratedLipid")
filter_warnings <- character()
filtered_hydroxyl <- withCallingHandlers(
  test_env$PerformLipidsAnalysis(hydroxyl_mset, database_path, top_n = 100L,
                                parameter = hydroxyl_parameter, source_type = "GeneratedLipid"),
  warning = function(w) {
    filter_warnings <<- c(filter_warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
filter_stats <- filtered_hydroxyl@MSnResults$LipidMatchRes[[1]]$HydroxylPrefilter
parallel_hydroxyl <- suppressWarnings(test_env$PerformLipidsAnalysis(
  hydroxyl_mset, database_path, top_n = 100L, parameter = hydroxyl_parameter,
  source_type = "GeneratedLipid", ncore = 2L))
stopifnot(nrow(default_hydroxyl@MSnResults$LipidTopHits) == 5L,
          is.null(default_hydroxyl@MSnResults$LipidMatchRes[[1]]$HydroxylPrefilter),
          identical(filtered_hydroxyl@MSnResults, parallel_hydroxyl@MSnResults),
          identical(filtered_hydroxyl@MSnResults$LipidTopHits$GeneratedDoubleBondHypothesis,
                    hydroxyl_names[1L]),
          filter_stats$CandidatesBefore == 5L, filter_stats$CandidatesFiltered == 4L,
          filter_stats$GroupsWithEvidence == 1L,
          filter_stats$GroupsWithTiesCapped == 1L,
          any(grepl("may discard correct structures", filter_warnings)),
          any(grepl("Ties are resolved by input order", filter_warnings, fixed = TRUE)))
no_evidence <- hydroxyl_mset
no_evidence@MSnResults$Concensus_spec[[2]][[1]][[1]] <- matrix(c(100, 10), ncol = 2)
capped_hydroxyl <- suppressWarnings(test_env$PerformLipidsAnalysis(
  no_evidence, database_path, top_n = 100L, parameter = hydroxyl_parameter,
  source_type = "GeneratedLipid"))
stopifnot(nrow(capped_hydroxyl@MSnResults$LipidTopHits) == 1L,
          capped_hydroxyl@MSnResults$LipidTopHits$GeneratedDoubleBondHypothesis == hydroxyl_names[1L],
          capped_hydroxyl@MSnResults$LipidMatchRes[[1]]$HydroxylPrefilter$CandidatesFiltered == 4L,
          capped_hydroxyl@MSnResults$LipidMatchRes[[1]]$HydroxylPrefilter$GroupsWithoutEvidenceCapped == 1L)
one_peak <- hydroxyl_mset
one_peak@MSnResults$Concensus_spec[[2]][[1]][[1]] <-
  matrix(c(ladder_peaks$Mass[1L], ladder_peaks$Intensity[1L]), ncol = 2)
one_peak_result <- suppressWarnings(test_env$PerformLipidsAnalysis(
  one_peak, database_path, top_n = 100L, parameter = hydroxyl_parameter,
  source_type = "GeneratedLipid"))
stopifnot(nrow(one_peak_result@MSnResults$LipidTopHits) == 1L,
          one_peak_result@MSnResults$LipidMatchRes[[1]]$HydroxylPrefilter$GroupsWithEvidence == 0L)
other_adduct <- hydroxyl_mset
other_adduct@MSnResults$LipidDBMatchRes[[1]]$Adduct <- "[M+Na]+"
other_adduct_result <- test_env$PerformLipidsAnalysis(
  other_adduct, database_path, top_n = 100L, parameter = hydroxyl_parameter,
  source_type = "GeneratedLipid")
stopifnot(nrow(other_adduct_result@MSnResults$LipidTopHits) == 5L,
          other_adduct_result@MSnResults$LipidMatchRes[[1]]$HydroxylPrefilter$GroupsEvaluated == 0L)

filter_hydroxyls <- get(".lipid_filter_eid_hydroxyls", envir = test_env)
reordered <- hydroxyl_candidates[rep(1L, length(hydroxyl_names)), , drop = FALSE]
reordered$GeneratedDoubleBondHypothesis <- hydroxyl_names[c(3L, 1L, 2L, 4L, 5L)]
observed_ladder <- list(Spectrum = lapply(seq_len(nrow(ladder_peaks)), function(i) {
  list(Mass = ladder_peaks$Mass[i], Intensity = ladder_peaks$Intensity[i])
}))
ranked_result <- filter_hydroxyls(reordered, observed_ladder, hydroxyl_parameter,
                                  1L, hydroxyl_candidates$PrecursorMZ, "Positive")
stopifnot(identical(which(ranked_result$keep), 2L),
          ranked_result$stats$GroupsWithEvidence == 1L,
          ranked_result$stats$GroupsWithTiesCapped == 1L)
many_names <- sprintf("PS 24:0/20:3(8,11,14)(%dOH,19OH)", 3:17)
many_candidates <- hydroxyl_candidates[rep(1L, 31L), , drop = FALSE]
many_candidates$GeneratedDoubleBondHypothesis <- c(rep(many_names, 2L),
                                                   "SM 18:1(4);O2/20:3(8,11,14)(4OH,19OH)")
many_candidates$ID <- c(rep(1L, 15L), rep(2L, 15L), 3L)
many_result <- filter_hydroxyls(many_candidates, list(Spectrum = list()), hydroxyl_parameter,
                                10L, hydroxyl_candidates$PrecursorMZ, "Positive")
stopifnot(identical(which(many_result$keep), c(1:10, 16:25, 31L)),
          many_result$stats$GroupsEvaluated == 2L,
          many_result$stats$GroupsWithoutEvidenceCapped == 2L,
          many_result$stats$GroupsWithTiesCapped == 2L)
not_capped <- filter_hydroxyls(many_candidates, list(Spectrum = list()), hydroxyl_parameter,
                               15L, hydroxyl_candidates$PrecursorMZ, "Positive")
stopifnot(all(not_capped$keep), not_capped$stats$GroupsEvaluated == 0L)
generate_eid <- get("generate_eid_lipid_spectrum", asNamespace("OptiLCMS"))
eid_header <- get(".eid_sg_header", envir = test_env, inherits = TRUE)
eid_h2o <- get(".eid_sg_h2o", envir = test_env, inherits = TRUE)
eid_proton <- get(".eid_sg_proton", envir = test_env, inherits = TRUE)
eid_oxygen <- get(".eid_sg_o", envir = test_env, inherits = TRUE)
ion_mz <- get(".eid_sg_ion_mz", envir = test_env, inherits = TRUE)
chain_mass <- get(".eid_sg_typed_chain_mass", envir = test_env, inherits = TRUE)
ammonium_shift <- ion_mz(0, "[M+NH4]+") - eid_proton
hydroxyl_labels <- c("3OH,10OH", "4OH,10OH", "5OH,10OH", "6OH,12OH", "15OH,18OH")
fixture_cases <- list(
  list("PC 24:0/20:3(8,11,14)(%s)", "[M+H]+", 0),
  list("PE 24:0/20:3(8,11,14)(%s)", "[M+H]+", c(0, eid_header$PE)),
  list("PG 24:0/20:3(8,11,14)(%s)", "[M+H]+", eid_header$PG),
  list("PG 24:0/20:3(8,11,14)(%s)", "[M+NH4]+", eid_header$PG + ammonium_shift),
  list("PI 24:0/20:3(8,11,14)(%s)", "[M+H]+", eid_header$PI),
  list("PI 24:0/20:3(8,11,14)(%s)", "[M+NH4]+", eid_header$PI + ammonium_shift),
  list("PA 24:0/20:3(8,11,14)(%s)", "[M+H]+", eid_header$PA_H3PO4),
  list("PA 24:0/20:3(8,11,14)(%s)", "[M+NH4]+", eid_header$PA_H3PO4 + ammonium_shift),
  list("EtherPC O-24:0/20:3(8,11,14)(%s)", "[M+H]+", 0),
  list("PE O-20:3(8,11,14)(%s)/24:0", "[M+H]+", 0),
  list("PC P-20:3(8,11,14)(%s)/24:0", "[M+H]+", 0),
  list("LPC 0:0/20:3(8,11,14)(%s)", "[M+H]+", 0),
  list("LPE 20:3(8,11,14)(%s)/0:0", "[M+H]+", 0),
  list("LPS 0:0/20:3(8,11,14)(%s)", "[M+H]+", 0),
  list("LPG 0:0/20:3(8,11,14)(%s)", "[M+H]+", eid_h2o),
  list("LPG 0:0/20:3(8,11,14)(%s)", "[M+NH4]+", ion_mz(0, "[M+NH4]+") + eid_h2o),
  list("LPI 20:3(8,11,14)(%s)/0:0", "[M+H]+", eid_h2o),
  list("LPI 20:3(8,11,14)(%s)/0:0", "[M+NH4]+", ammonium_shift + eid_h2o),
  list("DG 24:0/20:3(8,11,14)(%s)", "[M+H]+", eid_h2o),
  list("DG 24:0/20:3(8,11,14)(%s)", "[M+NH4]+", ammonium_shift + eid_h2o)
)
tg_template <- "TG 16:0/24:0/20:3(8,11,14)(%s)"
tg_chains <- parse_chains(list(Name = sprintf(tg_template, hydroxyl_labels[1L])))
tg_losses <- vapply(1:2, function(i) {
  chain_mass(tg_chains[i, , drop = FALSE]) + eid_oxygen + ammonium_shift
}, numeric(1L))
fixture_cases[[length(fixture_cases) + 1L]] <- list(tg_template, "[M+NH4]+", tg_losses)
fixture_cases[[length(fixture_cases) + 1L]] <- list(
  tg_template, "[M+H]+", tg_losses - ammonium_shift)

for (fixture in fixture_cases) {
  fixture_names <- sprintf(fixture[[1L]], hydroxyl_labels)
  fixture_chains <- parse_chains(list(Name = fixture_names[1L]))
  fixture_chain <- fixture_chains[which(fixture_chains$oxidation > 0L), , drop = FALSE]
  fixture_candidates <- hydroxyl_candidates[rep(1L, length(fixture_names)), , drop = FALSE]
  fixture_candidates$GeneratedDoubleBondHypothesis <- fixture_names
  fixture_candidates$Adduct <- fixture[[2L]]
  full_reference <- generate_eid(list(Name = fixture_names[1L], Mass = 961.62), fixture[[2L]])
  for (loss in fixture[[3L]]) {
    fixture_peaks <- ladder(961.62, fixture_chain, fixture[[2L]], loss, 30)
    fixture_peaks <- fixture_peaks[grepl(" C(4|8|9|16)_", fixture_peaks$Comment), , drop = FALSE]
    stopifnot(nrow(fixture_peaks) == 4L,
              all(vapply(fixture_peaks$Mass, function(mz) {
                any(abs(full_reference$Spectrum$Mass - mz) < 1e-7)
              }, logical(1L))))
    fixture_scan <- list(Spectrum = lapply(seq_len(nrow(fixture_peaks)), function(i) {
      list(Mass = fixture_peaks$Mass[i], Intensity = fixture_peaks$Intensity[i])
    }))
    selected <- filter_hydroxyls(fixture_candidates, fixture_scan, hydroxyl_parameter, 1L,
                                 hydroxyl_candidates$PrecursorMZ, "Positive")
    stopifnot(identical(selected$keep, c(TRUE, FALSE, FALSE, FALSE, FALSE)),
              selected$stats$CandidatesFiltered == 4L)
  }
}

position_labels <- c(4, 6, 8, 12, 16, 20)
eid_mass <- get(".eid_sg_mass", envir = test_env, inherits = TRUE)
eid_can_generate <- get("can_generate_eid_lipid_spectrum", asNamespace("OptiLCMS"))
shex_name <- "SHexCer 18:1(4);O2/20:1(11)(12OH)"
stopifnot(!eid_can_generate(list(Name = shex_name), "[M-H]-"))
for (adduct in c("[M+H]+", "[M+Na]+")) {
  reference <- generate_eid(list(Name = shex_name, Mass = 900), adduct)
  sulfate <- eid_mass(sulfur = 1, oxygen = 3)
  hexose <- eid_mass(carbon = 6, hydrogen = 10, oxygen = 5)
  expected <- ion_mz(c(900 - sulfate, 900 - sulfate - hexose - eid_h2o,
                       eid_mass(carbon = 8, hydrogen = 15, nitrogen = 1, oxygen = 6)),
                     adduct)
  stopifnot(isTRUE(reference$ExperimentalEID),
            all(vapply(expected, function(mz) any(abs(reference$Spectrum$Mass - mz) < 1e-8), logical(1L))))
}
for (class in c("Cer_NP", "SHexCer")) {
  adducts <- if (class == "Cer_NP") c("[M+H]+", "[M+H-H2O]+") else c("[M+H]+", "[M+Na]+")
  for (adduct in adducts) {
    names <- if (class == "Cer_NP") {
      sprintf("Cer_NP 20:0(1OH,3OH,%dOH)/24:1(15)", position_labels)
    } else {
      sprintf("SHexCer 18:1(4);O2/20:1(9)(%dOH)", position_labels)
    }
    examples <- hydroxyl_candidates[rep(1L, length(names)), , drop = FALSE]
    examples$ExactMass <- examples$MolecularWeight <- 900
    examples$Adduct <- adduct
    examples$GeneratedDoubleBondHypothesis <- names
    parsed <- parse_chains(list(Name = names[4L]))
    chain_index <- if (class == "Cer_NP") 1L else 2L
    chain <- parsed[chain_index, , drop = FALSE]
    loss <- if (class == "Cer_NP") 0 else {
      get(".eid_sg_mass", envir = test_env, inherits = TRUE)(sulfur = 1, oxygen = 3) +
        if (adduct == "[M+H]+") eid_h2o else 0
    }
    fragment_generator <- get(if (class == "Cer_NP") ".eid_sg_sphingo_ladder" else
                                ".eid_sg_acyl_ladder", envir = test_env, inherits = TRUE)
    fragments <- fragment_generator(900, chain, adduct, loss, 20)
    fragments <- fragments[grepl(" C(5|9|13|17)$", fragments$Comment), , drop = FALSE]
    reference <- generate_eid(list(Name = names[4L], Mass = 900), adduct)
    stopifnot(nrow(fragments) == 4L,
              all(vapply(fragments$Mass, function(mz) any(abs(reference$Spectrum$Mass - mz) < 1e-8), logical(1L))))
    if (class == "SHexCer") stopifnot(isTRUE(reference$ExperimentalEID))
    scan <- list(Spectrum = lapply(seq_len(nrow(fragments)), function(i) {
      list(Mass = fragments$Mass[i], Intensity = fragments$Intensity[i])
    }))
    selected <- filter_hydroxyls(examples, scan, hydroxyl_parameter, 1L, 901, "Positive")
    stopifnot(selected$keep[4L], sum(!selected$keep) > 0L,
              selected$stats$GroupsWithEvidence == 1L)
    empty <- filter_hydroxyls(examples, list(Spectrum = list()), hydroxyl_parameter, 1L, 901, "Positive")
    stopifnot(identical(which(empty$keep), 1L),
              empty$stats$GroupsWithoutEvidenceCapped == 1L)
  }
}

pa_names <- sprintf("PA 24:0/20:3(8,11,14)(%s)", hydroxyl_labels)
pa_candidates <- hydroxyl_candidates[rep(1L, 10L), , drop = FALSE]
pa_candidates$GeneratedDoubleBondHypothesis <- rep(pa_names, 2L)
pa_candidates$Adduct <- rep(c("[M+H]+", "[M+NH4]+"), each = 5L)
pa_chain <- parse_chains(list(Name = pa_names[1L]))[2L, , drop = FALSE]
pa_peaks <- ladder(961.62, pa_chain, "[M+H]+", eid_header$PA_H3PO4, 30)
pa_peaks <- pa_peaks[grepl(" C(4|8|9|16)_", pa_peaks$Comment), , drop = FALSE]
pa_scan <- list(Spectrum = lapply(seq_len(nrow(pa_peaks)), function(i) {
  list(Mass = pa_peaks$Mass[i], Intensity = pa_peaks$Intensity[i])
}))
pa_result <- filter_hydroxyls(pa_candidates, pa_scan, hydroxyl_parameter, 1L,
                              hydroxyl_candidates$PrecursorMZ, "Positive")
stopifnot(pa_result$stats$GroupsEvaluated == 2L,
          identical(pa_result$keep, rep(c(TRUE, FALSE, FALSE, FALSE, FALSE), 2L)))

pe_names <- sprintf("PE 24:0/20:3(8,11,14)(%s)", hydroxyl_labels)
pe_candidates <- hydroxyl_candidates[rep(1L, length(pe_names)), , drop = FALSE]
pe_candidates$GeneratedDoubleBondHypothesis <- pe_names
pe_chain <- parse_chains(list(Name = pe_names[1L]))[2L, , drop = FALSE]
pe_single_cut <- unlist(lapply(c(0, eid_header$PE), function(loss) {
  peaks <- ladder(961.62, pe_chain, "[M+H]+", loss, 30)
  peaks$Mass[grepl(" C8_", peaks$Comment, fixed = TRUE)]
}))
stopifnot(length(pe_single_cut) == 2L)
pe_scan <- list(Spectrum = lapply(pe_single_cut, function(mz) list(Mass = mz, Intensity = 10)))
pe_result <- filter_hydroxyls(pe_candidates, pe_scan, hydroxyl_parameter, 1L,
                              hydroxyl_candidates$PrecursorMZ, "Positive")
stopifnot(sum(pe_result$keep) == 1L, pe_result$stats$GroupsWithEvidence == 0L,
          pe_result$stats$GroupsWithoutEvidenceCapped == 1L)
pe_mset <- hydroxyl_mset
pe_mset@MSnResults$LipidDBMatchRes[[1]]$Name <-
  pe_mset@MSnResults$LipidDBMatchRes[[1]]$AbbreName <- "PE 24:0/20:3;O2"
pe_peaks <- ladder(961.62, pe_chain, "[M+H]+", eid_header$PE, 30)
pe_peaks <- pe_peaks[grepl(" C(4|8|9|16)_", pe_peaks$Comment), , drop = FALSE]
pe_mset@MSnResults$Concensus_spec[[2]][[1]][[1]] <- cbind(pe_peaks$Mass, pe_peaks$Intensity)
test_env$.lipid_candidate_hypotheses <- function(...) pe_names
pe_workflow <- suppressWarnings(test_env$PerformLipidsAnalysis(
  pe_mset, database_path, top_n = 100L, parameter = hydroxyl_parameter,
  source_type = "GeneratedLipid", ncore = 2L))
stopifnot(identical(pe_workflow@MSnResults$LipidTopHits$GeneratedDoubleBondHypothesis,
                    pe_names[1L]),
          pe_workflow@MSnResults$LipidMatchRes[[1]]$HydroxylPrefilter$CandidatesFiltered == 4L)
test_env$.lipid_candidate_hypotheses <- function(...) hydroxyl_names

unsupported_names <- sprintf("SM 18:1(4);O2/20:3(8,11,14)(%s)", hydroxyl_labels)
unsupported <- hydroxyl_candidates[rep(1L, length(unsupported_names)), , drop = FALSE]
unsupported$GeneratedDoubleBondHypothesis <- unsupported_names
unsupported_scan <- list(Spectrum = list(list(Mass = ladder_peaks$Mass[1L], Intensity = 10)))
unsupported_result <- filter_hydroxyls(unsupported, unsupported_scan, hydroxyl_parameter, 1L,
                                       hydroxyl_candidates$PrecursorMZ, "Positive")
stopifnot(all(unsupported_result$keep), unsupported_result$stats$GroupsEvaluated == 0L)
multi_oxidized <- hydroxyl_candidates[rep(1L, length(hydroxyl_labels)), , drop = FALSE]
multi_oxidized$GeneratedDoubleBondHypothesis <-
  sprintf("PC 24:0(2OH)/20:3(8,11,14)(%s)", hydroxyl_labels)
multi_result <- filter_hydroxyls(multi_oxidized, pa_scan, hydroxyl_parameter, 1L,
                                hydroxyl_candidates$PrecursorMZ, "Positive")
stopifnot(all(multi_result$keep), multi_result$stats$GroupsEvaluated == 0L)

hydroxyl_parameter$CollisionType <- "OAD"
oad_hydroxyl <- test_env$PerformLipidsAnalysis(
  hydroxyl_mset, database_path, top_n = 100L, parameter = hydroxyl_parameter,
  source_type = "GeneratedLipid")
stopifnot(nrow(oad_hydroxyl@MSnResults$LipidTopHits) == 5L,
          is.null(oad_hydroxyl@MSnResults$LipidMatchRes[[1]]$HydroxylPrefilter))
for (bad_k in list(0, -1, 1.5, NA_real_)) {
  bad_parameter <- hydroxyl_parameter
  bad_parameter$hydroxyl_prefilter_top_k <- bad_k
  error <- tryCatch(test_env$PerformLipidsAnalysis(
    hydroxyl_mset, database_path, parameter = bad_parameter,
    source_type = "GeneratedLipid"), error = identity)
  stopifnot(inherits(error, "error"), grepl("hydroxyl_prefilter_top_k", conditionMessage(error)))
}
test_env$.lipid_candidate_hypotheses <- saved_hypotheses

seed_analysis <- test_env$PerformLipidsAnalysis
stopifnot(!"candidate_selection" %in% names(formals(seed_analysis)))
seed_candidates <- candidates
seed_candidates$Name <- seed_candidates$AbbreName <-
  c("LPC 16:1", "LPC 18:2", "LPC 20:2", "LPC 22:1")
seed_candidates$Adduct[3] <- "[M+Na]+"
seed_candidates$ExactMass[3] <- 801
seed_mset <- mset
seed_mset@MSnResults$LipidDBMatchRes <- list(seed_candidates)
seed_scorer <- test_env$calculate_score
test_env$calculate_score <- function(property, scan, scan_isotopes, reference,
                                     reference_isotopes, parameter, annotator_id,
                                     source_type, priority, use_ms2) {
  result <- seed_scorer(property, scan, scan_isotopes, reference, reference_isotopes,
                        parameter, annotator_id, source_type, priority, use_ms2)
  if (source_type == "MspDB") {
    result$TotalScore <- c(0.5, 0.8, 0.8, 0.99)[reference$ScanID]
    result$IsReferenceMatched <- reference$ScanID %in% c(1L, 2L, 3L)
    result$IsAnnotationSuggested <- reference$ScanID == 4L
  }
  result
}
for (collision in c("EID", "OAD")) {
  serial <- seed_analysis(seed_mset, database_path, top_n = 3L,
                          parameter = list(CollisionType = collision, candidate_selection = "top_match"),
                          source_type = "GeneratedLipid", ncore = 1L)
  parallel <- seed_analysis(seed_mset, database_path, top_n = 3L,
                            parameter = list(CollisionType = collision, candidate_selection = "top_match"),
                            source_type = "GeneratedLipid", ncore = 2L)
  result <- serial@MSnResults$LipidMatchRes[[1]]
  stopifnot(identical(serial@MSnResults, parallel@MSnResults),
            result$CandidateCount == 4L,
            result$SeedStatus == "reference_match",
            result$SeedScore$LibraryID == 2L,
            result$SeedCandidate$ID == 2L,
            nrow(serial@MSnResults$LipidTopHits) > 0L,
            all(serial@MSnResults$LipidTopHits$LibraryID == 2L),
            all(!is.na(serial@MSnResults$LipidTopHits$GeneratedDoubleBondHypothesis)))
}
saved_can_generate <- test_env$can_generate_eid_lipid_spectrum
test_env$can_generate_eid_lipid_spectrum <- function(...) FALSE
fallback <- suppressWarnings(seed_analysis(seed_mset, database_path, parameter = seed_parameter,
                                          source_type = "GeneratedLipid"))
stopifnot(fallback@MSnResults$LipidMatchRes[[1]]$SeedCandidate$ID == 2L,
          fallback@MSnResults$LipidTopHits$LibraryID == 2L,
          is.na(fallback@MSnResults$LipidTopHits$GeneratedDoubleBondHypothesis))
test_env$can_generate_eid_lipid_spectrum <- saved_can_generate
for (bad_selection in list("other", NA_character_, character(), c("all", "top_match"))) {
  error <- tryCatch(seed_analysis(mset, database_path,
                                 parameter = list(candidate_selection = bad_selection)),
                    error = identity)
  stopifnot(inherits(error, "error"), grepl("parameter$candidate_selection", conditionMessage(error), fixed = TRUE))
}
for (collision in c("EID", "OAD")) {
  default_all <- seed_analysis(seed_mset, database_path, top_n = 100L,
                               parameter = list(CollisionType = collision),
                               source_type = "GeneratedLipid")
  explicit_all <- seed_analysis(seed_mset, database_path, top_n = 100L,
                                parameter = list(CollisionType = collision, candidate_selection = "all"),
                                source_type = "GeneratedLipid")
  stopifnot(identical(default_all@MSnResults, explicit_all@MSnResults),
            length(unique(default_all@MSnResults$LipidTopHits$LibraryID)) > 1L,
            is.null(default_all@MSnResults$LipidMatchRes[[1]]$SeedStatus))
}
test_env$calculate_score <- function(property, scan, scan_isotopes, reference,
                                     reference_isotopes, parameter, annotator_id,
                                     source_type, priority, use_ms2) {
  stopifnot(source_type == "MspDB")
  result <- seed_scorer(property, scan, scan_isotopes, reference, reference_isotopes,
                        parameter, annotator_id, source_type, priority, use_ms2)
  result$IsReferenceMatched <- FALSE
  result$IsAnnotationSuggested <- reference$ScanID == 4L
  result
}
seed_warnings <- character()
no_seed <- withCallingHandlers(
  seed_analysis(seed_mset, database_path, parameter = seed_parameter, source_type = "GeneratedLipid"),
  warning = function(w) {
    seed_warnings <<- c(seed_warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
stopifnot(no_seed@MSnResults$LipidMatchRes[[1]]$SeedStatus == "no_reference_match",
          any(grepl("No non-generated reference match", seed_warnings)),
          no_seed@MSnResults$LipidTopHits$LibraryID == 4L,
          is.na(no_seed@MSnResults$LipidTopHits$GeneratedDoubleBondHypothesis))
seed_mset@MSnResults$LipidDBMatchRes[[1]]$MS2Peaks[[4]] <- matrix(numeric(), ncol = 2)
no_results <- suppressWarnings(seed_analysis(seed_mset, database_path, parameter = seed_parameter,
                                            source_type = "GeneratedLipid"))
stopifnot(nrow(no_results@MSnResults$LipidTopHits) == 0L,
          length(no_results@MSnResults$LipidMatchRes[[1]]$Scores) == 0L)

test_env$calculate_score <- get("calculate_score", asNamespace("OptiLCMS"))
real_score_mset <- mset
real_candidates <- seed_candidates[1:2, , drop = FALSE]
real_candidates$CompoundClass <- "Others"
real_candidates$MS2Peaks[[1]] <- matrix(c(150, 10), ncol = 2)
real_score_mset@MSnResults$LipidDBMatchRes <- list(real_candidates)
real_parameter <- get("new_ms_ref_search_parameter", asNamespace("OptiLCMS"))(collision_type = "OAD")
stopifnot(identical(real_parameter$candidate_selection, "all"))
real_parameter$candidate_selection <- "top_match"
real_result <- seed_analysis(real_score_mset, database_path, parameter = real_parameter,
                             source_type = "GeneratedLipid")
stopifnot(real_result@MSnResults$LipidMatchRes[[1]]$SeedScore$IsReferenceMatched,
          real_result@MSnResults$LipidMatchRes[[1]]$SeedCandidate$ID == 2L)
test_env$calculate_score <- seed_scorer

for (collision in c("EID", "OAD")) {
  parameter$CollisionType <- collision
  for (source in "MspDB") {
    result <- test_env$PerformLipidsAnalysis(mset, database_path, top_n = 3L,
                                            parameter = parameter, source_type = source)
    hits <- result@MSnResults$LipidTopHits
    stopifnot(
      identical(hits$LibraryID, 4:2),
      identical(hits$ReferenceDoubleBondAnnotation,
                c("PC 18:1(9Z)/16:0", "PC 18:1(9)/16:0", NA_character_))
    )
    all_hits <- test_env$PerformLipidsAnalysis(mset, database_path, top_n = 4L,
                                              parameter = parameter, source_type = source)
    stopifnot(identical(tail(all_hits@MSnResults$LipidTopHits$ReferenceDoubleBondAnnotation, 1L),
                        "PC 18:2(9,12)/18:2(9,12)"))
  }
}

for (bad_ncore in list(0, -1, 1.5, 1+1i, Inf, NA_real_, numeric(), c(1, 2), "2", TRUE)) {
  err <- tryCatch(test_env$PerformLipidsAnalysis(mset, database_path, ncore = bad_ncore),
                  error = identity)
  stopifnot(inherits(err, "error"), grepl("ncore", conditionMessage(err)))
}

parallel_candidates <- candidates[1:3, , drop = FALSE]
parallel_candidates$Name <- parallel_candidates$AbbreName <-
  c("LPC 18:2", "LPC 18:2", "SM 18:1/16:0")
parallel_candidates$ExactMass[2] <- 800
parallel_candidates$Adduct[2] <- "[M+Na]+"
parallel_mset <- mset
parallel_mset@MSnResults$LipidDBMatchRes <- list(parallel_candidates)
saved_generator <- test_env$generate_eid_lipid_spectrum
saved_oad_generator <- test_env$generate_oad_lipid_spectrum
saved_eid_can_generate <- test_env$can_generate_eid_lipid_spectrum
saved_oad_can_generate <- test_env$can_generate_oad_lipid_spectrum
saved_score <- test_env$calculate_score
test_env$calculate_score <- function(...) {
  score <- saved_score(...)
  score$TotalScore <- 1
  score
}
test_env$can_generate_eid_lipid_spectrum <- test_env$can_generate_oad_lipid_spectrum <-
  function(lipid, adduct) !grepl("(2,4)", lipid$Name, fixed = TRUE)
test_env$generate_eid_lipid_spectrum <- test_env$generate_oad_lipid_spectrum <-
  function(lipid, adduct) {
    result <- saved_generator(lipid, adduct)
    if (grepl("(9,12)", lipid$Name, fixed = TRUE)) warning("generator test warning")
    result$CompoundClass <- if (adduct == "[M+Na]+") "ClassB" else "ClassA"
    result$ExperimentalOAD <- TRUE
    result$ExperimentalEID <- TRUE
    result
  }
capture_parallel_test <- function(collision, ncore) {
  warnings <- character()
  value <- withCallingHandlers(
    test_env$PerformLipidsAnalysis(parallel_mset, database_path, top_n = 1L,
      parameter = list(CollisionType = collision), source_type = "GeneratedLipid",
      ncore = ncore),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  list(results = value@MSnResults[c("LipidMatchRes", "LipidTopHits")], warnings = warnings)
}
for (collision in c("EID", "OAD")) {
  serial <- capture_parallel_test(collision, 1L)
  parallel <- capture_parallel_test(collision, 2L)
  stopifnot(identical(serial$results, parallel$results),
            identical(serial$warnings, parallel$warnings),
            any(grepl("generator test warning", serial$warnings)),
            any(grepl("hypothesis was not scored", serial$warnings)),
            any(grepl("Isomer expansion was unavailable", serial$warnings)),
            any(grepl("ClassA, ClassB", serial$warnings, fixed = TRUE)),
            nrow(serial$results$LipidTopHits) > 1L)
}
test_env$calculate_score <- function(...) stop("parallel scoring test failure")
failure <- tryCatch(test_env$PerformLipidsAnalysis(
  parallel_mset, database_path, parameter = list(CollisionType = "EID"),
  source_type = "GeneratedLipid", ncore = 2L), error = identity)
stopifnot(inherits(failure, "error"),
          grepl("parallel scoring test failure", conditionMessage(failure)))
test_env$lipidomics_get_isotope_pattern_cpp <- function(database_path, id) {
  matrix(c(id, 1), ncol = 2)
}
test_env$calculate_score <- function(property, scan, scan_isotopes, reference,
                                     reference_isotopes, parameter, annotator_id,
                                     source_type, priority, use_ms2) {
  stopifnot(length(reference_isotopes) == 1L,
            reference_isotopes[[1]][1, 1] == reference$ScanID)
  saved_score(property, scan, scan_isotopes, reference, reference_isotopes,
              parameter, annotator_id, source_type, priority, use_ms2)
}
multi_mset <- mset
multi_mset@MSnData$peak_mtx <- list(c(800, 0, 0, 1), c(800, 0, 0, 1))
multi_mset@MSnResults$Concensus_spec <- list(c(0L, 1L),
  rep(mset@MSnResults$Concensus_spec[[2]], 2L))
multi_mset@MSnResults$LipidDBMatchRes <- list(candidates[1:2, , drop = FALSE], candidates)
serial_isotopes <- test_env$PerformLipidsAnalysis(
  multi_mset, database_path, parameter = list(CollisionType = "EID"),
  use_isotopes = TRUE, ncore = 1L)
parallel_isotopes <- test_env$PerformLipidsAnalysis(
  multi_mset, database_path, parameter = list(CollisionType = "EID"),
  use_isotopes = TRUE, ncore = 3L)
stopifnot(identical(serial_isotopes@MSnResults, parallel_isotopes@MSnResults))
rm("lipidomics_get_isotope_pattern_cpp", envir = test_env)
test_env$generate_eid_lipid_spectrum <- saved_generator
test_env$generate_oad_lipid_spectrum <- saved_oad_generator
test_env$can_generate_eid_lipid_spectrum <- saved_eid_can_generate
test_env$can_generate_oad_lipid_spectrum <- saved_oad_can_generate
test_env$calculate_score <- saved_score

original_score <- test_env$calculate_score
observed <- character()
generation_count <- 0L
original_generator <- test_env$generate_eid_lipid_spectrum
test_env$generate_eid_lipid_spectrum <- function(lipid, adduct) {
  generation_count <<- generation_count + 1L
  original_generator(lipid, adduct)
}
test_env$calculate_score <- function(property, scan, scan_isotopes, reference,
                                     reference_isotopes, parameter, annotator_id,
                                     source_type, priority, use_ms2) {
  observed <<- c(observed, reference$Name)
  list(LibraryID = reference$ScanID, Name = reference$Name, InChIKey = reference$InChIKey,
       TotalScore = if (grepl("(9,12)", reference$Name, fixed = TRUE)) 1 else 0,
       WeightedDotProduct = 0, ReverseDotProduct = 0, MatchedPeaksPercentage = 0)
}
lyso_candidates <- candidates[1:2, , drop = FALSE]
lyso_candidates$Name <- lyso_candidates$AbbreName <- "LPC 18:2"
lyso_mset <- mset
lyso_mset@MSnResults$LipidDBMatchRes <- list(lyso_candidates)
for (collision in c("EID", "OAD")) {
  observed <- character()
  parameter$CollisionType <- collision
  result <- test_env$PerformLipidsAnalysis(lyso_mset, database_path, top_n = 1L,
                                          parameter = parameter, source_type = "GeneratedLipid")
  hits <- result@MSnResults$LipidTopHits
  expected_names <- if (collision == "EID") {
    c("LPC 18:2(9,12)/0:0", "LPC 0:0/18:2(9,12)")
  } else "LPC 18:2(9,12)"
  stopifnot(length(observed) == if (collision == "EID") 10L else 5L,
            result@MSnResults$LipidMatchRes[[1]]$CandidateCount == 2L,
            all(hits$LibraryID == 1L),
            setequal(hits$GeneratedDoubleBondHypothesis, expected_names),
            nrow(hits) == length(expected_names),
            all(is.na(hits$ReferenceDoubleBondAnnotation)))
}
stopifnot(generation_count == 10L)
parameter$CollisionType <- "EID"
different_inputs <- lyso_candidates
different_inputs$ExactMass[2] <- different_inputs$ExactMass[2] + 1e-13
lyso_mset@MSnResults$LipidDBMatchRes <- list(different_inputs)
generation_count <- 0L
invisible(test_env$PerformLipidsAnalysis(lyso_mset, database_path, top_n = 1L,
                                          parameter = parameter, source_type = "GeneratedLipid"))
stopifnot(generation_count == 20L)
different_inputs$ExactMass[2] <- different_inputs$ExactMass[1]
different_inputs$InChIKey[2] <- "other"
lyso_mset@MSnResults$LipidDBMatchRes <- list(different_inputs)
generation_count <- 0L
different_key_result <- test_env$PerformLipidsAnalysis(
  lyso_mset, database_path, top_n = 1L, parameter = parameter, source_type = "GeneratedLipid")
stopifnot(generation_count == 10L,
          all(different_key_result@MSnResults$LipidTopHits$InChIKey == "key"),
          all(different_key_result@MSnResults$LipidTopHits$LibraryID == 1L))
fallback_inputs <- different_inputs
fallback_inputs$ExactMass[2] <- NA_real_
fallback_inputs$Adduct[2] <- NA_character_
lyso_mset@MSnResults$LipidDBMatchRes <- list(fallback_inputs)
generation_count <- 0L
observed <- character()
invisible(test_env$PerformLipidsAnalysis(lyso_mset, database_path, top_n = 1L,
                                          parameter = parameter, source_type = "GeneratedLipid"))
stopifnot(generation_count == 10L, length(observed) == 10L)
fallback_inputs$ExactMass <- c(800 - 1.007276466621, NA_real_)
fallback_inputs$MolecularWeight[2] <- NA_real_
lyso_mset@MSnResults$LipidDBMatchRes <- list(fallback_inputs)
generation_count <- 0L
invisible(test_env$PerformLipidsAnalysis(lyso_mset, database_path, top_n = 1L,
                                          parameter = parameter, source_type = "GeneratedLipid"))
stopifnot(generation_count == 10L)
different_inputs$Adduct[2] <- "[M+Na]+"
lyso_mset@MSnResults$LipidDBMatchRes <- list(different_inputs)
generation_count <- 0L
invisible(test_env$PerformLipidsAnalysis(lyso_mset, database_path, top_n = 1L,
                                          parameter = parameter, source_type = "GeneratedLipid"))
stopifnot(generation_count == 20L)

real_isomer_generator <- get(".lipid_generate_acyl_isomers", envir = test_env, inherits = TRUE)
unresolved_candidates <- lyso_candidates
unresolved_candidates$Name <- unresolved_candidates$AbbreName <- "PC 16:0/18:2(9,12);O"
lyso_mset@MSnResults$LipidDBMatchRes <- list(unresolved_candidates)
unresolved_result <- test_env$PerformLipidsAnalysis(
  lyso_mset, database_path, top_n = 100L, parameter = parameter, source_type = "GeneratedLipid")
unresolved_hits <- unresolved_result@MSnResults$LipidTopHits
stopifnot(sum(is.na(unresolved_hits$GeneratedDoubleBondHypothesis)) == 2L,
          nrow(unresolved_hits) == 2L + length(real_isomer_generator("PC 16:0/18:2(9,12);O", "EID")),
          setequal(unresolved_hits$LibraryID[is.na(unresolved_hits$GeneratedDoubleBondHypothesis)], 1:2))
many_hypotheses <- head(real_isomer_generator("PS 24:0_20:3;O4", "EID"), 2100L)
test_env$.lipid_generate_acyl_isomers <- function(name, collision_type, ...) many_hypotheses
many_candidates <- lyso_candidates[c(1L, 2L, 1L), , drop = FALSE]
many_candidates$ID <- 1:3
many_candidates$Name <- many_candidates$AbbreName <- "PS 24:0_20:3;O4"
many_candidates$InChIKey <- c("key", "other", "third")
many_candidates$RetentionTime <- c(1, 2, 3)
lyso_mset@MSnResults$LipidDBMatchRes <- list(many_candidates)
previous_score <- test_env$calculate_score
score_count <- 0L
test_env$calculate_score <- function(property, scan, scan_isotopes, reference,
                                     reference_isotopes, parameter, annotator_id,
                                     source_type, priority, use_ms2) {
  score_count <<- score_count + 1L
  list(LibraryID = reference$ScanID, Name = reference$Name, InChIKey = reference$InChIKey,
       TotalScore = if (reference$Name == tail(many_hypotheses, 1L)) reference$ChromXs_RT else 0,
       WeightedDotProduct = 0, ReverseDotProduct = 0, MatchedPeaksPercentage = 0)
}
generation_count <- 0L
many_result <- test_env$PerformLipidsAnalysis(lyso_mset, database_path, top_n = 1L,
                                              parameter = parameter, source_type = "GeneratedLipid")
many_hits <- many_result@MSnResults$LipidTopHits
stopifnot(generation_count == length(many_hypotheses),
          score_count == length(many_hypotheses),
          identical(many_hits$LibraryID, 1L),
          identical(many_hits$InChIKey, "key"),
          identical(many_hits$TotalScore, 1),
          all(many_hits$GeneratedDoubleBondHypothesis == tail(many_hypotheses, 1L)))
test_env$.lipid_generate_acyl_isomers <- real_isomer_generator
test_env$calculate_score <- previous_score
test_env$generate_eid_lipid_spectrum <- function(lipid, adduct) {
  generation_count <<- generation_count + 1L
  warning("test generator warning")
  original_generator(lipid, adduct)
}
lyso_mset@MSnResults$LipidDBMatchRes <- list(lyso_candidates)
generation_count <- 0L
generation_warnings <- 0L
invisible(withCallingHandlers(
  test_env$PerformLipidsAnalysis(lyso_mset, database_path, top_n = 1L,
                                 parameter = parameter, source_type = "GeneratedLipid"),
  warning = function(w) {
    generation_warnings <<- generation_warnings + 1L
    invokeRestart("muffleWarning")
  }
))
stopifnot(generation_count == 10L, generation_warnings == 10L)
test_env$generate_eid_lipid_spectrum <- original_generator
target_score <- test_env$calculate_score
test_env$calculate_score <- function(...) {
  result <- target_score(...)
  result$TotalScore <- 1
  result
}
lyso_mset@MSnResults$LipidDBMatchRes <- list(lyso_candidates[1, , drop = FALSE])
parameter$CollisionType <- "OAD"
tied <- test_env$PerformLipidsAnalysis(lyso_mset, database_path, top_n = 1L,
                                       parameter = parameter, source_type = "GeneratedLipid")
stopifnot(length(unique(tied@MSnResults$LipidTopHits$GeneratedDoubleBondHypothesis)) == 5L)
test_env$calculate_score <- target_score
test_env$can_generate_eid_lipid_spectrum <- function(lipid, adduct) {
  !grepl("(2,4)", lipid$Name, fixed = TRUE)
}
lyso_mset@MSnResults$LipidDBMatchRes <- list(lyso_candidates[1, , drop = FALSE])
observed <- character()
warnings <- character()
parameter$CollisionType <- "EID"
skipped_result <- withCallingHandlers(
  test_env$PerformLipidsAnalysis(lyso_mset, database_path, top_n = 1L,
                                 parameter = parameter, source_type = "GeneratedLipid"),
  warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
stopifnot(length(observed) == 8L, any(grepl("hypothesis was not scored", warnings)))
test_env$can_generate_eid_lipid_spectrum <- function(...) TRUE
unsupported <- lyso_candidates
unsupported$Name <- unsupported$AbbreName <- "SM 18:1/16:0"
lyso_mset@MSnResults$LipidDBMatchRes <- list(unsupported)
generation_count <- 0L
test_env$generate_eid_lipid_spectrum <- function(lipid, adduct) {
  generation_count <<- generation_count + 1L
  original_generator(lipid, adduct)
}
warnings <- character()
unsupported_result <- withCallingHandlers(
  test_env$PerformLipidsAnalysis(lyso_mset, database_path, parameter = parameter,
                                 source_type = "GeneratedLipid"),
  warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
stopifnot(any(grepl("Isomer expansion was unavailable", warnings)),
          all(is.na(unsupported_result@MSnResults$LipidTopHits$GeneratedDoubleBondHypothesis)),
          setequal(unsupported_result@MSnResults$LipidTopHits$LibraryID, 1:2),
          generation_count == 0L)
missing_name <- unsupported
missing_name$Name <- missing_name$AbbreName <- NA_character_
lyso_mset@MSnResults$LipidDBMatchRes <- list(missing_name)
missing_warnings <- character()
missing_name_result <- withCallingHandlers(
  test_env$PerformLipidsAnalysis(lyso_mset, database_path, parameter = parameter,
                                 source_type = "GeneratedLipid"),
  warning = function(w) {
    missing_warnings <<- c(missing_warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
stopifnot(generation_count == 0L,
          any(grepl("<missing name>", missing_warnings, fixed = TRUE)),
          all(is.na(missing_name_result@MSnResults$LipidTopHits$GeneratedDoubleBondHypothesis)),
          setequal(missing_name_result@MSnResults$LipidTopHits$LibraryID, 1:2))
missing_fields <- candidates[1, , drop = FALSE]
missing_fields$Name <- "PC 18:1(9)/16:0"
missing_fields$AbbreName <- NA_character_
missing_fields$Adduct <- NA_character_
lyso_mset@MSnResults$LipidDBMatchRes <- list(missing_fields)
seen_adduct <- NULL
test_env$generate_eid_lipid_spectrum <- function(lipid, adduct) {
  seen_adduct <<- adduct
  original_generator(lipid, adduct)
}
missing_result <- test_env$PerformLipidsAnalysis(
  lyso_mset, database_path, parameter = parameter, source_type = "GeneratedLipid")
stopifnot(identical(seen_adduct, "[M+H]+"),
          identical(missing_result@MSnResults$LipidTopHits$ReferenceDoubleBondAnnotation,
                    "PC 18:1(9)/16:0"))
test_env$generate_eid_lipid_spectrum <- original_generator
test_env$calculate_score <- original_score

without_spectrum <- mset
without_spectrum@MSnResults$LipidDBMatchRes[[1]]$MS2Peaks[[3]] <-
  matrix(numeric(), ncol = 2)
parameter$CollisionType <- "EID"
hits <- test_env$PerformLipidsAnalysis(without_spectrum, database_path, top_n = 4L,
                                      parameter = parameter)@MSnResults$LipidTopHits
stopifnot(identical(hits$LibraryID, c(4L, 2L, 1L)),
          identical(hits$ReferenceDoubleBondAnnotation,
                    c("PC 18:1(9Z)/16:0", NA_character_,
                      "PC 18:2(9,12)/18:2(9,12)")))

parameter$CollisionType <- "CID"
hits <- test_env$PerformLipidsAnalysis(mset, database_path, parameter = parameter)@MSnResults$LipidTopHits
stopifnot(all(is.na(hits$ReferenceDoubleBondAnnotation)))
mset@MSnResults$LipidDBMatchRes <- list(candidates[0, , drop = FALSE])
empty <- test_env$PerformLipidsAnalysis(mset, database_path, parameter = parameter)@MSnResults$LipidTopHits
stopifnot(nrow(empty) == 0L, identical(empty$ReferenceDoubleBondAnnotation, character()))

rm("calculate_score", "can_generate_eid_lipid_spectrum", "can_generate_oad_lipid_spectrum",
   "generate_eid_lipid_spectrum", "generate_oad_lipid_spectrum", envir = test_env)
if (file.exists("R/LipidsScoring.R")) {
  for (file in c("LipidsScoring.R", "GetEidBasedLipidomicsMatchedPeaksScores.R",
                 "GetOadBasedLipidomicsMatchedPeaksScores.R", "EIDSpectrumGenerator.R",
                 "OADSpectrumGenerator.R")) {
    sys.source(file.path("R", file), envir = test_env)
  }
}
peak_rows <- get(".eid_peak_rows", envir = test_env, inherits = TRUE)
peaks <- list(
  list(Mass = NA_real_, mz = 100, intensity = 4, original_intensity = 7,
       comment = "test", spectrum_comment = "doublebond",
       IsAbsolutelyRequiredFragmentForAnnotation = TRUE),
  list(mass = 101, Intensity = NA_real_, Resolution = 2,
       AbsolutelyRequired = TRUE),
  list(),
  list(Mz = 102, Charge = 3)
)
names(peaks) <- c("dup", "dup", "", NA)
rows <- peak_rows(peaks)
stopifnot(
  identical(rownames(rows), c("dup", "dup1", "1", "NA")),
  identical(rows$Mass, c(100, 101, NA_real_, 102)),
  identical(rows$Intensity, c(4, 0, 0, 0)),
  identical(rows$Resolution, c(4, 2, 0, 0)),
  identical(rows$Charge, c(7, 0, 0, 3)),
  identical(rows$Comment, c("test", "", "", "")),
  identical(rows$SpectrumComment, c("doublebond", "", "", "")),
  identical(rows$AbsolutelyRequired, c(TRUE, TRUE, FALSE, FALSE)),
  identical(rownames(peak_rows(unname(peaks))), as.character(1:4)),
  nrow(peak_rows(list(3, NULL))) == 0L
)
oad_chains <- get(".oad_sg_parse_chains", envir = test_env, inherits = TRUE)
oad_peaks <- get(".oad_sg_double_bond_peaks", envir = test_env, inherits = TRUE)
acyl <- oad_chains("PC 18:1(9)/24:1(15)")[1, , drop = FALSE]
peaks <- do.call(rbind, oad_peaks(869.6873, acyl, "[M+H]+", 0, 100,
                                 c("OAD01", "OAD02", "OAD15")))
stopifnot(identical(peaks$OadId, c("OAD01", "OAD02", "OAD15")),
          all(abs(peaks$Mass - c(775.5721, 774.5643, 732.5537)) < 0.001),
          identical(peaks$Intensity, c(30, 100, 80)))
alkyl <- oad_chains("PC P-18:0/18:1(9)")[1, , drop = FALSE]
peaks <- do.call(rbind, oad_peaks(771.6142, alkyl, "[M+H]+", 0, 100,
                                 c("OAD01", "OAD02")))
stopifnot(all(abs(peaks$Mass - c(565.3738, 564.3660)) < 0.001),
          identical(peaks$Intensity, c(20, 50)))
alkyl <- oad_chains("PC O-18:1(9)/18:1(9)")[1, , drop = FALSE]
peaks <- do.call(rbind, oad_peaks(771.6142, alkyl, "[M+H]+", 0, 100,
                                 c("OAD01", "OAD02", "OAD15")))
stopifnot(all(abs(peaks$Mass - c(677.4990, 676.4912, 634.4806)) < 0.001))
can_oad <- get("can_generate_oad_lipid_spectrum", envir = test_env, inherits = TRUE)
stopifnot(!can_oad(list(Name = "PE P-18:0/18:1(9)"), "[M-H]-"),
          can_oad(list(Name = "PE O-18:1(9)/18:1(9)"), "[M-H]-"))
ether_reference <- test_env$generate_oad_lipid_spectrum(
  list(Name = "PC O-18:1(9)/18:1(9)", Mass = 771.6142), "[M+H]+")
stopifnot(identical(ether_reference$CompoundClass, "EtherPC"),
          any(ether_reference$Spectrum$Comment == "Header"))
eid_generator <- get("generate_eid_lipid_spectrum", envir = test_env, inherits = TRUE)
eid_can_generate <- get("can_generate_eid_lipid_spectrum", envir = test_env, inherits = TRUE)
h <- 1.00782503223
o <- 15.99491461957
proton <- 1.007276466621
electron <- 0.00054858026
ch2 <- 12 + 2 * h
oad_generator <- get("generate_oad_lipid_spectrum", envir = test_env, inherits = TRUE)
for (generator in list(eid_generator, oad_generator)) {
  lipid <- list(Name = "PC 16:0/18:2(9,12)", Mass = 799, InChIKey = "key")
  first <- generator(lipid, "[M+H]+")
  lipid$InChIKey <- "other"
  second <- generator(lipid, "[M+H]+")
  stopifnot(identical(first$Spectrum, second$Spectrum),
            identical(first$PrecursorMz, second$PrecursorMz),
            identical(first$CompoundClass, second$CompoundClass))
}
pc_ox_name <- "PC 16:0/18:2(9,12)(9OH)"
pc_ox <- eid_generator(list(Name = pc_ox_name, Mass = 799), "[M+H]+")
pc_ox_chain <- 18 * 12 + 31 * h + 2 * o
pc_sn1 <- 16 * 12 + 31 * h + o
stopifnot(any(abs(pc_ox$Spectrum$Mass - (799 - pc_ox_chain + h + proton)) < 1e-8 &
                grepl("-18:2", pc_ox$Spectrum$Comment, fixed = TRUE)),
          any(abs(pc_ox$Spectrum$Mass - (799 - pc_sn1 - o - ch2 + proton)) < 1e-8 &
                grepl("-CH2(Sn1)", pc_ox$Spectrum$Comment, fixed = TRUE)),
          any(grepl("18:2 C11", pc_ox$Spectrum$Comment, fixed = TRUE)),
          !any(grepl("18:2 db", pc_ox$Spectrum$Comment, fixed = TRUE)),
          !eid_can_generate(list(Name = pc_ox_name), "[M+Na]+"))
pc_unpositioned <- eid_generator(list(Name = "PC 16:0_18:2(9,12)(9OH)", Mass = 799), "[M+H]+")
stopifnot(!any(grepl("-CH2(Sn1)", pc_unpositioned$Spectrum$Comment, fixed = TRUE)))
pc_oad <- oad_generator(list(Name = "PC 16:0_18:2(9,12);O", Mass = 799), "[M+H]+")
pc_oad_neg <- oad_generator(list(Name = "PC 16:0_18:2(9,12);O", Mass = 799), "[M+CH3COO]-")
stopifnot(any(abs(pc_oad$Spectrum$Mass - (799 - pc_ox_chain + h + proton)) < 1e-8 &
                grepl("-18:2", pc_oad$Spectrum$Comment, fixed = TRUE)),
          any(abs(pc_oad_neg$Spectrum$Mass - (pc_ox_chain + o + electron)) < 1e-8 &
                grepl("18:2 FA", pc_oad_neg$Spectrum$Comment, fixed = TRUE)),
          any(pc_oad$Spectrum$OadId == "OAD02" & pc_oad$Spectrum$Intensity == 40, na.rm = TRUE),
          any(pc_oad_neg$Spectrum$OadId == "OAD02" & pc_oad_neg$Spectrum$Intensity == 20, na.rm = TRUE))
pe_header <- 2 * 12 + 8 * h + 14.00307400443 + 4 * o + 30.97376199842
pg_header <- 3 * 12 + 9 * h + 6 * o + 30.97376199842
pi_header <- 6 * 12 + 13 * h + 9 * o + 30.97376199842
ps_header <- 3 * 12 + 8 * h + 14.00307400443 + 6 * o + 30.97376199842
nh3 <- 14.00307400443 + 3 * h
oxidized_chain <- 18 * 12 + 33 * h + 2 * o
lyso_oxidized_chain <- 18 * 12 + 31 * h + 2 * o
for (case in list(list(class = "LPG", adduct = "[M+NH4]+", nl = nh3 + proton + 2 * h + o),
                  list(class = "LPI", adduct = "[M+NH4]+", nl = nh3 + 2 * h + o),
                  list(class = "LPS", adduct = "[M+H]+", nl = 0))) {
  lipid <- paste0(case$class, " 18:2(9,12)(9OH)/0:0")
  spec <- eid_generator(list(Name = lipid, Mass = 799), case$adduct)
  shift <- if (case$adduct == "[M+NH4]+") nh3 + proton else proton
  c11 <- 799 - (18 * 12 + 33 * h + o) - case$nl + 11 * ch2 - 2 * h + o + shift
  stopifnot(any(abs(spec$Spectrum$Mass - (lyso_oxidized_chain - h + proton)) < 1e-8 &
                  grepl("18:2 acyl", spec$Spectrum$Comment, fixed = TRUE)),
            any(abs(spec$Spectrum$Mass - c11) < 1e-8 &
                  grepl("18:2 C11", spec$Spectrum$Comment, fixed = TRUE)))
  oad <- oad_generator(list(Name = paste0(case$class, " 18:2(9,12);O"), Mass = 799), "[M-H]-")
  stopifnot(any(oad$Spectrum$OadId == "OAD02", na.rm = TRUE),
            !any(!is.na(oad_generator(list(Name = paste0(case$class, " 18:2(9,12);O/0:0"),
                                           Mass = 799), "[M-H]-")$Spectrum$OadId)))
}
lpg_oad <- oad_generator(list(Name = "LPG 18:2(9,12);O", Mass = 799), "[M-H]-")
lpi_oad <- oad_generator(list(Name = "LPI 18:2(9,12);O", Mass = 799), "[M-H]-")
lps_oad <- oad_generator(list(Name = "LPS 18:2(9,12);O", Mass = 799), "[M+H]+")
lpg_nh4_positioned <- oad_generator(list(Name = "LPG 18:2(9,12);O/0:0", Mass = 799), "[M+NH4]+")
lpi_oad02 <- 799 - (18 * 12 + 33 * h + o) + 10 * ch2 - 2 * h + h + o - proton
stopifnot(any(abs(lpg_oad$Spectrum$Mass - (lyso_oxidized_chain + o + electron)) < 1e-8 &
                grepl(" FA", lpg_oad$Spectrum$Comment, fixed = TRUE)),
          any(abs(lpi_oad$Spectrum$Mass -
                    (799 - lyso_oxidized_chain + h - (2 * h + o) - proton)) < 1e-8 &
                grepl("-18:2-H2O", lpi_oad$Spectrum$Comment, fixed = TRUE)),
          any(abs(lps_oad$Spectrum$Mass - (799 - lyso_oxidized_chain + h + proton)) < 1e-8 &
                grepl("-18:2", lps_oad$Spectrum$Comment, fixed = TRUE)),
          any(abs(lpi_oad$Spectrum$Mass - lpi_oad02) < 1e-8 &
                grepl("(^|,)OAD02($|,)", lpi_oad$Spectrum$OadId), na.rm = TRUE),
          any(grepl("(^|,)OAD02\\+O($|,)", lpi_oad$Spectrum$OadId), na.rm = TRUE),
          any(grepl("(^|,)OAD12\\+O\\+H($|,)", lpi_oad$Spectrum$OadId), na.rm = TRUE),
          any(abs(lpg_nh4_positioned$Spectrum$Mass - (799 + 18.033823)) < 1e-8 &
                lpg_nh4_positioned$Spectrum$Intensity == 150),
          any(oad_generator(list(Name = "LPI 18:2(9,12);O", Mass = 799), "[M+H]+")$Spectrum$Intensity == 1049),
          any(oad_generator(list(Name = "LPI 18:2(9,12);O", Mass = 799), "[M+NH4]+")$Spectrum$Mass ==
                799 - pi_header + h),
          can_oad(list(Name = "LPG 18:2;O"), "[M+H]+"),
          can_oad(list(Name = "LPG 18:2;O"), "[M+Na]+"),
          can_oad(list(Name = "LPI 18:2;O"), "[M+H]+"),
          !eid_can_generate(list(Name = "LPS 18:2;O"), "[M+NH4]+"))
lpg_eid <- eid_generator(list(Name = "LPG 18:2(9,12)(9OH)/0:0", Mass = 799), "[M+H]+")
lpi_eid <- eid_generator(list(Name = "LPI 18:2(9,12)(9OH)/0:0", Mass = 799), "[M+H]+")
stopifnot(any(abs(lpg_eid$Spectrum$Mass - (6 * 12 + 13 * h + 6 * o + 30.97376199842 + proton)) < 1e-8 &
                grepl("Gly-C", lpg_eid$Spectrum$Comment, fixed = TRUE)),
          any(abs(lpi_eid$Spectrum$Mass - (9 * 12 + 17 * h + 9 * o + 30.97376199842 + proton)) < 1e-8 &
                grepl("Gly-C", lpi_eid$Spectrum$Comment, fixed = TRUE)))
pa_oad <- oad_generator(list(Name = "PA 16:0_18:2(9,12);O", Mass = 799), "[M-H]-")
lpa_oad <- oad_generator(list(Name = "LPA 18:2(9,12);O", Mass = 799), "[M-H]-")
pa_eid <- eid_generator(list(Name = "PA 18:2(9,12)(9OH)/16:0", Mass = 799), "[M+NH4]+")
pa_header <- 3 * h + 4 * o + 30.97376199842
pa_oxidized_loss <- 799 - (lyso_oxidized_chain - h)
pa_c11 <- 799 - (18 * 12 + 33 * h + o) - nh3 - pa_header +
  11 * ch2 - 2 * h + o + nh3 + proton
stopifnot(any(abs(pa_oad$Spectrum$Mass - (lyso_oxidized_chain + o)) < 1e-8 &
                grepl("18:2", pa_oad$Spectrum$Comment, fixed = TRUE)),
          any(abs(pa_oad$Spectrum$Mass - (799 - lyso_oxidized_chain + h - proton)) < 1e-8 &
                grepl("-18:2", pa_oad$Spectrum$Comment, fixed = TRUE)),
          any(pa_oad$Spectrum$OadId == "OAD02" & pa_oad$Spectrum$Intensity == 20, na.rm = TRUE),
          any(lpa_oad$Spectrum$OadId == "OAD02" & lpa_oad$Spectrum$Intensity == 40, na.rm = TRUE),
          any(grepl("(^|,)OAD02\\+O($|,)", lpa_oad$Spectrum$OadId), na.rm = TRUE),
          !any(!is.na(oad_generator(list(Name = "PA 16:0/18:2(9,12);O", Mass = 799),
                                     "[M-H]-")$Spectrum$OadId)),
          !any(!is.na(oad_generator(list(Name = "LPA 18:2(9,12);O/0:0", Mass = 799),
                                     "[M-H]-")$Spectrum$OadId)),
          any(abs(pa_eid$Spectrum$Mass - (lyso_oxidized_chain - h + proton)) < 1e-8 &
                grepl("18:2 acyl", pa_eid$Spectrum$Comment, fixed = TRUE)),
          any(abs(pa_eid$Spectrum$Mass - (pa_oxidized_loss - 2 * h - o - ch2 + proton)) < 1e-8 &
                grepl("-CH2(Sn1)", pa_eid$Spectrum$Comment, fixed = TRUE)),
          any(abs(pa_eid$Spectrum$Mass - pa_c11) < 1e-8 &
                grepl("18:2 C11", pa_eid$Spectrum$Comment, fixed = TRUE)),
          !any(grepl("-CH2(Sn1)", eid_generator(list(Name = "PA 18:2(9,12)(9OH)_16:0", Mass = 799),
                                                  "[M+H]+")$Spectrum$Comment, fixed = TRUE)),
          can_oad(list(Name = "PA 34:1;O"), "[M-H]-"),
          !can_oad(list(Name = "PA 34:1;O"), "[M+NH4]+"),
          eid_can_generate(list(Name = "PA 34:1;O"), "[M+NH4]+"),
          !eid_can_generate(list(Name = "PA 34:1;O"), "[M+Na]+"))
dg_oad <- oad_generator(list(Name = "DG 16:0_18:2(9,12);O", Mass = 799), "[M+NH4]+")
dg_eid <- eid_generator(list(Name = "DG 16:0/18:1(9)(9OH)", Mass = 799), "[M+H]+")
dg_oad02 <- 799 - (18 * 12 + 33 * h + o) - (16 * 12 + 31 * h + o) +
  10 * ch2 - 2 * h + h + o + 18.033823
dg_eid_chain <- 18 * 12 + 33 * h + 2 * o
stopifnot(any(abs(dg_oad$Spectrum$Mass - (799 - lyso_oxidized_chain - o - electron)) < 1e-8 &
                grepl("-18:2", dg_oad$Spectrum$Comment, fixed = TRUE)),
          any(abs(dg_oad$Spectrum$Mass - dg_oad02) < 1e-8 &
                grepl("(^|,)OAD02($|,)", dg_oad$Spectrum$OadId) &
                dg_oad$Spectrum$Intensity == 30, na.rm = TRUE),
          !any(grepl("(^|,)OAD02\\+O($|,)", dg_oad$Spectrum$OadId), na.rm = TRUE),
          !any(!is.na(oad_generator(list(Name = "DG 16:0/18:2(9,12);O", Mass = 799),
                                     "[M+NH4]+")$Spectrum$OadId)),
          any(abs(dg_eid$Spectrum$Mass - (dg_eid_chain - h + proton)) < 1e-8 &
                grepl("18:1 acyl", dg_eid$Spectrum$Comment, fixed = TRUE)),
          any(grepl("18:1 C11", dg_eid$Spectrum$Comment, fixed = TRUE)))
tg_oad <- oad_generator(list(Name = "TG 16:0_18:0_18:1(9);O", Mass = 799), "[M+NH4]+")
tg_eid <- eid_generator(list(Name = "TG 16:0/18:1(9)(9OH)/18:1(9)", Mass = 799), "[M+H]+")
tg_acyl <- 18 * 12 + 33 * h + 2 * o
tg_oad02 <- 799 - (18 * 12 + 35 * h + o) +
  10 * ch2 - 2 * h + h + o + 18.033823
tg_eid_c11 <- 799 - (18 * 12 + 35 * h + o) - (18 * 12 + 33 * h + 2 * o) +
  11 * ch2 - 2 * h + o + proton
stopifnot(any(abs(tg_oad$Spectrum$Mass - (799 - tg_acyl - o)) < 1e-8 &
                grepl("-18:1-H2O", tg_oad$Spectrum$Comment, fixed = TRUE)),
          any(abs(tg_oad$Spectrum$Mass - tg_acyl) < 1e-8 &
                grepl("18:1", tg_oad$Spectrum$Comment, fixed = TRUE)),
          any(abs(tg_oad$Spectrum$Mass - tg_oad02) < 1e-8 &
                grepl("(^|,)OAD02($|,)", tg_oad$Spectrum$OadId) &
                tg_oad$Spectrum$Intensity == 20, na.rm = TRUE),
          !any(grepl("(^|,)OAD08($|,)", tg_oad$Spectrum$OadId), na.rm = TRUE),
          !any(!is.na(oad_generator(list(Name = "TG 16:0/18:0/18:1(9);O", Mass = 799),
                                     "[M+NH4]+")$Spectrum$OadId)),
          any(abs(tg_eid$Spectrum$Mass - (tg_acyl + electron)) < 1e-8 &
                grepl("18:1+ Sn2", tg_eid$Spectrum$Comment, fixed = TRUE)),
          any(abs(tg_eid$Spectrum$Mass - tg_eid_c11) < 1e-8 &
                grepl("18:1 C11", tg_eid$Spectrum$Comment, fixed = TRUE)))
ether_lpc <- oad_generator(list(Name = "LPC O-18:1(9)/0:0", Mass = 799), "[M+H]+")
ether_lpe <- oad_generator(list(Name = "LPE O-18:1(9)/0:0", Mass = 799), "[M+H]+")
ether_oad02 <- 799 - (18 * 12 + 35 * h) + 10 * ch2 - 2 * h + h + o + proton
stopifnot(identical(ether_lpc$CompoundClass, "EtherLPC"),
          identical(ether_lpe$CompoundClass, "EtherLPE"),
          any(abs(ether_lpc$Spectrum$Mass - ether_oad02) < 1e-8 &
                grepl("(^|,)OAD02($|,)", ether_lpc$Spectrum$OadId), na.rm = TRUE),
          any(abs(ether_lpe$Spectrum$Mass - (ether_oad02 - pe_header)) < 1e-8 &
                grepl("(^|,)OAD02($|,)", ether_lpe$Spectrum$OadId), na.rm = TRUE),
          any(abs(ether_lpc$Spectrum$Mass -
                    (5 * 12 + 14 * h + 14.00307400443 + 4 * o + 30.97376199842 + proton)) < 1e-8 &
                grepl("Header", ether_lpc$Spectrum$Comment, fixed = TRUE)),
          !any(!is.na(oad_generator(list(Name = "LPC O-18:1(9)", Mass = 799),
                                     "[M+H]+")$Spectrum$OadId)),
          can_oad(list(Name = "LPC O-18:1/0:0"), "[M+NH4]+"))
smd9 <- oad_generator(list(Name = "SM_d9 18:1(4);O2/18:1(9)", Mass = 799), "[M+H]+")
cerd7 <- oad_generator(list(Name = "Cer_NS_d7 18:1(4);O2/18:1(9)", Mass = 799), "[M+H]+")
d7_balance <- 7 * (2.01410177812 - h)
isotope_acyl_oad02 <- 799 - (18 * 12 + 35 * h) +
  10 * ch2 - 2 * h + h + o + proton
stopifnot(any(abs(smd9$Spectrum$Mass - isotope_acyl_oad02) < 1e-8 &
                grepl("(^|,)OAD02($|,)", smd9$Spectrum$OadId) &
                smd9$Spectrum$Intensity == 40, na.rm = TRUE),
          any(abs(cerd7$Spectrum$Mass - (isotope_acyl_oad02 + d7_balance - 2 * h - o)) < 1e-8 &
                grepl("(^|,)OAD02($|,)", cerd7$Spectrum$OadId) &
                cerd7$Spectrum$Intensity == 30, na.rm = TRUE),
          !any(grepl("18:1 C4", smd9$Spectrum$Comment, fixed = TRUE)),
          !any(grepl("18:1 C4", cerd7$Spectrum$Comment, fixed = TRUE)),
          any(grepl("(^|,)OAD02\\+O($|,)", smd9$Spectrum$OadId), na.rm = TRUE),
          any(grepl("(^|,)OAD08($|,)", cerd7$Spectrum$OadId), na.rm = TRUE))
for (case in list(list(class = "PG", header = pg_header),
                  list(class = "PI", header = pi_header),
                  list(class = "PS", header = ps_header))) {
  lipid <- paste0(case$class, " 18:1(9)(9OH)/16:0")
  spec <- eid_generator(list(Name = lipid, Mass = 799), "[M+H]+")
  chain_loss <- 799 - (18 * 12 + 35 * h + o) - case$header
  c11 <- chain_loss + 11 * ch2 - 2 * h + o + proton
  sn1 <- if (case$class == "PS") 799 - oxidized_chain - o - ch2 + proton else
    799 - oxidized_chain + h - (2 * h + o) - ch2 + proton
  stopifnot(any(abs(spec$Spectrum$Mass - c11) < 1e-8 &
                  grepl("18:1 C11", spec$Spectrum$Comment, fixed = TRUE)),
            any(abs(spec$Spectrum$Mass - sn1) < 1e-8 &
                  grepl("-CH2(Sn1)", spec$Spectrum$Comment, fixed = TRUE)),
            any(abs(spec$Spectrum$Mass - (oxidized_chain - h + proton)) < 1e-8 &
                  grepl("18:1 acyl", spec$Spectrum$Comment, fixed = TRUE) |
                  (case$class == "PI" &
                     abs(spec$Spectrum$Mass - (799 - oxidized_chain + h + proton)) < 1e-8 &
                     grepl("-18:1", spec$Spectrum$Comment, fixed = TRUE))),
            !any(grepl("-CH2(Sn1)", eid_generator(
              list(Name = sub("/", "_", lipid), Mass = 799), "[M+H]+")$Spectrum$Comment, fixed = TRUE)))
  negative <- oad_generator(list(Name = paste0(case$class, " 16:0_18:1(9);O"), Mass = 799), "[M-H]-")
  stopifnot(any(abs(negative$Spectrum$Mass - (oxidized_chain + o + electron)) < 1e-8 &
                  grepl("FA", negative$Spectrum$Comment, fixed = TRUE)),
            any(negative$Spectrum$OadId == "OAD02", na.rm = TRUE),
            !any(!is.na(oad_generator(list(Name = paste0(case$class, " 16:0/18:1(9);O"),
                                           Mass = 799), "[M-H]-")$Spectrum$OadId)))
}
pi_nh4 <- eid_generator(list(Name = "PI 16:0/18:1(9)(9OH)", Mass = 799), "[M+NH4]+")
stopifnot(any(abs(pi_nh4$Spectrum$Mass - (799 - oxidized_chain + h + proton)) < 1e-8 &
                grepl("-18:1", pi_nh4$Spectrum$Comment, fixed = TRUE)),
          !eid_can_generate(list(Name = "PG 16:0/18:1(9)"), "[M+Na]+"),
          !eid_can_generate(list(Name = "PI 16:0/18:1(9)"), "[M+Na]+"),
          !eid_can_generate(list(Name = "PS 16:0/18:1(9)"), "[M+NH4]+"))
for (case in list(list(class = "PG", header = pg_header, extra = nh3, adduct = "[M+NH4]+"),
                  list(class = "PI", header = pi_header, extra = nh3, adduct = "[M+NH4]+"),
                  list(class = "PS", header = ps_header, extra = 0, adduct = "[M+H]+"))) {
  spec <- oad_generator(list(Name = paste0(case$class, " 16:0_18:1(9);O"), Mass = 799), case$adduct)
  shift <- if (case$adduct == "[M+NH4]+") 18.033823 else proton
  oad02 <- 799 - (18 * 12 + 35 * h + o) - case$header - case$extra +
    10 * ch2 - 2 * h + h + o + shift
  stopifnot(any(abs(spec$Spectrum$Mass - oad02) < 1e-8 &
                  spec$Spectrum$OadId == "OAD02", na.rm = TRUE))
}
ether_ox_name <- "PC O-18:1(9)(9OH)/16:1(9)(2OH)"
ether_ox_eid <- eid_generator(list(Name = ether_ox_name, Mass = 799), "[M+H]+")
ether_ox_oad <- oad_generator(list(Name = "PC O-18:1(9);O/16:1(9);O", Mass = 799), "[M+H]+")
ether_plasmalogen <- oad_generator(list(Name = "PC P-18:0;O/16:1(9)", Mass = 799), "[M+H]+")
ether_pe_oad <- oad_generator(list(Name = "PE P-18:0;O/16:1(9);O", Mass = 799), "[M+H]+")
ether_alkyl_mass <- 18 * 12 + 35 * h + o
ether_acyl_mass <- 16 * 12 + 29 * h + 2 * o
ether_c11 <- 799 - ether_alkyl_mass + 11 * ch2 - 2 * h + o + proton
stopifnot(any(abs(ether_ox_eid$Spectrum$Mass - (799 - ether_acyl_mass + h + proton)) < 1e-8 &
                grepl("-16:1", ether_ox_eid$Spectrum$Comment, fixed = TRUE)),
          any(abs(ether_ox_eid$Spectrum$Mass - ether_c11) < 1e-8 &
                grepl("O-18:1 C11", ether_ox_eid$Spectrum$Comment, fixed = TRUE)),
          any(abs(ether_ox_oad$Spectrum$Mass - (799 - ether_acyl_mass + h + proton)) < 1e-8 &
                grepl("-Acyl", ether_ox_oad$Spectrum$Comment, fixed = TRUE)),
          any(abs(ether_plasmalogen$Spectrum$Mass - (799 - ether_alkyl_mass - o - h + proton)) < 1e-8 &
                grepl("-Alkyl-O", ether_plasmalogen$Spectrum$Comment, fixed = TRUE)),
          any(abs(ether_pe_oad$Spectrum$Mass -
                    (ether_acyl_mass + 3 * 12 + 6 * h + 2 * o - h + proton)) < 1e-8 &
                grepl("Acyl DMAG", ether_pe_oad$Spectrum$Comment, fixed = TRUE)))
pe_oad <- oad_generator(list(Name = "PE 16:0_18:2(9,12);O", Mass = 799), "[M+H]+")
pe_oad_neg <- oad_generator(list(Name = "PE 16:0_18:2(9,12);O", Mass = 799), "[M-H]-")
pe_oad_positioned <- oad_generator(list(Name = "PE 16:0/18:2(9,12);O", Mass = 799), "[M+H]+")
pe_oad02 <- 799 - (18 * 12 + 33 * h + o) - pe_header +
  10 * ch2 - 2 * h + h + o + proton
stopifnot(any(abs(pe_oad$Spectrum$Mass - pc_ox_chain) < 1e-8 &
                pe_oad$Spectrum$Comment == "18:2"),
          any(abs(pe_oad$Spectrum$Mass - pe_oad02) < 1e-8 & pe_oad$Spectrum$OadId == "OAD02", na.rm = TRUE),
          any(abs(pe_oad_neg$Spectrum$Mass - (pc_ox_chain + o + electron)) < 1e-8 &
                grepl("18:2 FA", pe_oad_neg$Spectrum$Comment, fixed = TRUE)),
          any(pe_oad_neg$Spectrum$OadId == "OAD15+O", na.rm = TRUE),
          !any(!is.na(pe_oad_positioned$Spectrum$OadId)))
pe_eid <- eid_generator(list(Name = "PE 16:0/18:1(9)(9OH)", Mass = 799), "[M+H]+")
pe_ox_chain <- 18 * 12 + 33 * h + 2 * o
stopifnot(any(abs(pe_eid$Spectrum$Mass - (pe_ox_chain - h + proton)) < 1e-8 &
                grepl("18:1 acyl+", pe_eid$Spectrum$Comment, fixed = TRUE)),
          !any(grepl("18:1 db9 EID specific", pe_eid$Spectrum$Comment, fixed = TRUE)),
          !eid_can_generate(list(Name = "PE 16:0/18:1(9)"), "[M+NH4]+"))
pe_triene <- eid_generator(list(Name = "PE 16:0/18:3(9,12,15)", Mass = 799), "[M+H]+")
pe_specific <- 799 - (18 * 12 + 31 * h) + 9 * ch2 - h + proton
stopifnot(any(abs(pe_triene$Spectrum$Mass - pe_specific) < 1e-8 &
                grepl("18:3 db9 EID specific(c9)", pe_triene$Spectrum$Comment, fixed = TRUE)),
          any(abs(pe_triene$Spectrum$Mass - (pe_specific - pe_header)) < 1e-8 &
                grepl("18:3 db9 EID specific(c9)", pe_triene$Spectrum$Comment, fixed = TRUE)))
lpe_oad <- oad_generator(list(Name = "LPE 18:2(9,12)(9OH)", Mass = 799), "[M+H]+")
lpe_oad_negative <- oad_generator(list(Name = "LPE 18:2(9,12);O", Mass = 799), "[M-H]-")
lpe_eid <- eid_generator(list(Name = "LPE 18:2(9,12)(9OH)/0:0", Mass = 799), "[M+H]+")
stopifnot(any(abs(lpe_oad$Spectrum$Mass - (799 + proton)) < 1e-8 &
                lpe_oad$Spectrum$Intensity == 1998),
          any(abs(lpe_oad$Spectrum$Mass - (799 - pc_ox_chain + h + proton)) < 1e-8 &
                grepl("-18:2", lpe_oad$Spectrum$Comment, fixed = TRUE)),
          any(abs(lpe_oad_negative$Spectrum$Mass - (799 - pc_ox_chain + h - proton)) < 1e-8 &
                grepl("-18:2", lpe_oad_negative$Spectrum$Comment, fixed = TRUE)),
          any(abs(lpe_eid$Spectrum$Mass - (pc_ox_chain - h + proton)) < 1e-8 &
                grepl("18:2 acyl", lpe_eid$Spectrum$Comment, fixed = TRUE)),
          any(grepl("18:2 C11", lpe_eid$Spectrum$Comment, fixed = TRUE)))
sm <- oad_generator(list(Name = "SM 18:1(4);O2/16:1(9)", Mass = 799), "[M+H]+")
sm_sphingo <- 18 * 12 + 36 * h + 14.00307400443 + 2 * o -
  2 * (2 * h + o) + 2 * h
sm_oad02 <- 799 - (16 * 12 + 31 * h) + 10 * ch2 - 2 * h + h + o + proton
stopifnot(any(abs(sm$Spectrum$Mass - sm_sphingo) < 1e-8 &
                grepl("18:1-CH4O2", sm$Spectrum$Comment, fixed = TRUE)),
          any(abs(sm$Spectrum$Mass - sm_oad02) < 1e-8 & sm$Spectrum$OadId == "OAD02", na.rm = TRUE),
          !any(grepl("18:1 C", sm$Spectrum$Comment, fixed = TRUE)))
sm_acetate <- oad_generator(list(Name = "SM 18:1(4);O2/16:1(9)", Mass = 799), "[M+CH3COO]-")
acetate_shift <- 2 * 12 + 3 * h + 2 * o + electron
acetate_loss <- 2 * 12 + 3 * h + 2 * o
sm_acyl <- 16 * 12 + 29 * h + o
sm_loss <- 799 - acetate_loss - (12 + 3 * h) - sm_acyl + h + acetate_shift
stopifnot(abs(sm_acetate$PrecursorMz - (799 + acetate_shift)) < 1e-8,
          any(abs(sm_acetate$Spectrum$Mass - sm_loss) < 1e-8 &
                grepl("NL of CH3 and 16:1", sm_acetate$Spectrum$Comment, fixed = TRUE)),
          can_oad(list(Name = "SM 18:1(4);O2/16:1(9)"), "[M+HCO3]-"))
ion_mz <- get(".oad_sg_ion_mz", envir = test_env, inherits = TRUE)
stopifnot(abs(ion_mz(799, "[M+HCOO]-") - (799 + 12 + h + 2 * o + electron)) < 1e-8,
          abs(ion_mz(799, "[M+HCO3]-") - (799 + 12 + h + 3 * o + electron)) < 1e-8)
oxidized <- oad_generator(list(Name = "LPC 18:2(9,12);O", Mass = 799), "[M+H]+")
oxidized_loss <- 799 - (18 * 12 + 31 * h + 2 * o) + h + proton
oxidized_oad02 <- 799 - (18 * 12 + 33 * h + o) + 10 * ch2 - 2 * h + h + o + proton
stopifnot(any(abs(oxidized$Spectrum$Mass - oxidized_loss) < 1e-8 &
                oxidized$Spectrum$Comment == "-18:2"),
          any(abs(oxidized$Spectrum$Mass - oxidized_oad02) < 1e-8 &
                oxidized$Spectrum$OadId == "OAD02", na.rm = TRUE))
oxidized_acetate <- oad_generator(list(Name = "LPC 18:2(9,12);O", Mass = 799),
                                  "[M+CH3COO]-")
stopifnot(any(abs(oxidized_acetate$Spectrum$Mass -
                    (oxidized_oad02 - proton - acetate_loss - (12 + 3 * h) + acetate_shift)) < 1e-8 &
                oxidized_acetate$Spectrum$OadId == "OAD02", na.rm = TRUE))
parse_eid <- get(".eid_sg_parse_chains", envir = test_env, inherits = TRUE)
sphingo_ladder <- get(".eid_sg_sphingo_ladder", envir = test_env, inherits = TRUE)
acyl_ladder <- get(".eid_sg_acyl_ladder", envir = test_env, inherits = TRUE)
sph_chain <- parse_eid(list(Name = "SM 18:1(4);O2/16:1(9)"))[1, , drop = FALSE]
sph_peaks <- sphingo_ladder(799, sph_chain, "[M+H]+", 0, 30)
sph_mass <- 18 * 12 + 36 * h + 14.00307400443 + 2 * o
sph_c3 <- 799 - sph_mass + 14.00307400443 + 24 + o + 5 * h + ch2 + o + proton
stopifnot(any(abs(sph_peaks$Mass - sph_c3) < 1e-8 &
                sph_peaks$Comment == "18:1 sphingo C3" & sph_peaks$Intensity == 30))
sm_eid <- eid_generator(list(Name = "SM 18:1(4);O2/16:1(9)", Mass = 799), "[M+H]+")
sm_eid_sph <- sph_mass + h + proton - 2 * (2 * h + o)
sm_eid_acyl <- sm_acyl + h + proton + 2 * 12 + 2 * h + 14.00307400443
stopifnot(any(abs(sm_eid$Spectrum$Mass - sm_eid_sph) < 1e-8 &
                grepl("[sph+H]+", sm_eid$Spectrum$Comment, fixed = TRUE)),
          any(abs(sm_eid$Spectrum$Mass - sm_eid_acyl) < 1e-8 &
                grepl("[FAA+C2H+adduct]+", sm_eid$Spectrum$Comment, fixed = TRUE)),
          any(grepl("18:1 sphingo C", sm_eid$Spectrum$Comment, fixed = TRUE)),
          any(grepl("16:1 C", sm_eid$Spectrum$Comment, fixed = TRUE)),
         !any(grepl("EID specific", sm_eid$Spectrum$Comment, fixed = TRUE)),
          !eid_can_generate(list(Name = "SM 18:1;O3/16:0"), "[M+H]+"),
          !eid_can_generate(list(Name = "SM 18:1;O2/16:0"), "[M+NH4]+"),
          eid_can_generate(list(Name = "SM 18:1;O2/16:0"), "[M+Na]+"))
stopifnot(any(grepl("Header+C2H3N", sm_eid$Spectrum$Comment, fixed = TRUE) &
                sm_eid$Spectrum$Intensity == 400),
          any(grepl("Header+sph -NH4", sm_eid$Spectrum$Comment, fixed = TRUE)))
sm_eid_na <- eid_generator(list(Name = "SM 18:1(4);O2/16:1(9)", Mass = 799), "[M+Na]+")
stopifnot(abs(sm_eid_na$PrecursorMz - 799 - 22.989218) < 1e-8,
          any(grepl("Precursor-C5H11N", sm_eid_na$Spectrum$Comment, fixed = TRUE)))
cer_name <- "Cer 18:1(4);O2/16:1(9)"
cer_oad <- oad_generator(list(Name = cer_name, Mass = 799), "[M+H]+")
stopifnot(any(abs(cer_oad$Spectrum$Mass - (sph_mass - (12 + 4 * h + 2 * o) + 2 * h)) < 1e-8 &
                cer_oad$Spectrum$Comment == "Sphingo-CH4O2"),
          any(cer_oad$Spectrum$OadId == "OAD08", na.rm = TRUE),
          !any(grepl("18:1 C", cer_oad$Spectrum$Comment, fixed = TRUE)))
cer_negative <- oad_generator(list(Name = cer_name, Mass = 799), "[M+CH3COO]-")
stopifnot(any(abs(cer_negative$Spectrum$Mass - (799 + acetate_shift - acetate_loss - h)) < 1e-8 &
                cer_negative$Spectrum$Comment == "Precursor-CH3COO"),
          any(abs(cer_negative$Spectrum$Mass - (sm_acyl - 2 * h)) < 1e-8 &
                cer_negative$Spectrum$Comment == "Acyl-2H"))
cer_eid <- eid_generator(list(Name = cer_name, Mass = 799), "[M+H]+")
cer_sph_c3 <- sph_c3 - (2 * h + o)
stopifnot(any(abs(cer_eid$Spectrum$Mass - (sph_mass + h + proton - 2 * (2 * h + o))) < 1e-8 &
                grepl("[sph+H]+ -2H2O", cer_eid$Spectrum$Comment, fixed = TRUE)),
          any(abs(cer_eid$Spectrum$Mass - (sm_acyl + h + proton + h + 14.00307400443)) < 1e-8 &
                grepl("[FAA+H]+", cer_eid$Spectrum$Comment, fixed = TRUE)),
          any(grepl("18:1 sphingo C", cer_eid$Spectrum$Comment, fixed = TRUE)),
          any(grepl("16:1 C", cer_eid$Spectrum$Comment, fixed = TRUE)),
          any(abs(cer_eid$Spectrum$Mass - cer_sph_c3) < 1e-8 &
                grepl("18:1 sphingo C3", cer_eid$Spectrum$Comment, fixed = TRUE)),
          eid_can_generate(list(Name = cer_name), "[M+Na]+"),
          !eid_can_generate(list(Name = cer_name), "[M-H]-"),
          !can_oad(list(Name = cer_name), "[M+HCOO]-"))
 cer_na <- eid_generator(list(Name = cer_name, Mass = 799), "[M+Na]+")
 stopifnot(any(abs(cer_na$Spectrum$Mass - (799 + 22.989218 - (12 + 3 * h + o))) < 1e-8 &
                grepl("Precursor-CH3O", cer_na$Spectrum$Comment, fixed = TRUE)),
          !any(grepl("[sph+H]+", cer_na$Spectrum$Comment, fixed = TRUE)))
cer_as_name <- "Cer_AS 18:1(4);O2/16:1(9)(2OH)"
cer_bs_name <- "Cer_BS 18:1(4);O2/16:1(9)(3OH)"
cer_as <- eid_generator(list(Name = cer_as_name, Mass = 799), "[M+H]+")
cer_bs <- eid_generator(list(Name = cer_bs_name, Mass = 799), "[M+H]+")
cer_as_ladder <- acyl_ladder(799, parse_eid(list(Name = cer_as_name))[2, , drop = FALSE],
                             "[M+H]+", 2 * h + o, 30)
cer_bs_ladder <- acyl_ladder(799, parse_eid(list(Name = cer_bs_name))[2, , drop = FALSE],
                             "[M+H]+", 2 * h + o, 30)
cer_as_c2 <- cer_as_ladder$Mass[cer_as_ladder$Comment == "16:1 C2"]
cer_bs_c2 <- cer_bs_ladder$Mass[cer_bs_ladder$Comment == "16:1 C2"]
stopifnot(any(abs(cer_as$Spectrum$Mass - (sm_acyl + o + h + proton + h + 14.00307400443)) < 1e-8 &
                grepl("[FAA+H]+", cer_as$Spectrum$Comment, fixed = TRUE)),
          length(cer_as_c2) == 1L, length(cer_bs_c2) == 1L,
          abs(cer_as_c2 - cer_bs_c2 - o) < 1e-8,
          eid_can_generate(list(Name = cer_as_name), "[M+H]+"),
          !eid_can_generate(list(Name = cer_as_name), "[M+Na]+"),
          !eid_can_generate(list(Name = "Cer 18:1(4);O2/16:1(9)(2OH)"), "[M+Na]+"))
phyto_np_name <- "Cer_NP 18:0(1OH,3OH,4OH)/16:1(9)"
phyto_ap_name <- "Cer_AP 18:0(1OH,3OH,4OH)/16:1(9)(2OH)"
phyto_np <- eid_generator(list(Name = phyto_np_name, Mass = 799), "[M+H]+")
phyto_ap <- eid_generator(list(Name = phyto_ap_name, Mass = 799), "[M+H]+")
phyto_sph <- 18 * 12 + 38 * h + 14.00307400443 + 3 * o + h + proton
phyto_acyl <- 16 * 12 + 29 * h + o + h + proton
stopifnot(
  any(abs(phyto_np$Spectrum$Mass - phyto_sph) < 1e-8 &
        grepl("[sph+H]+", phyto_np$Spectrum$Comment, fixed = TRUE)),
  any(abs(phyto_np$Spectrum$Mass - (phyto_sph - 12 - 6 * h - 2 * o)) < 1e-8 &
        grepl("[sph+H]+ -CH6O2", phyto_np$Spectrum$Comment, fixed = TRUE)),
  any(abs(phyto_ap$Spectrum$Mass - (phyto_acyl + o + 3 * 12 + 4 * h +
                                       14.00307400443 + o)) < 1e-8 &
        grepl("[FAA+C3H3O+H]+", phyto_ap$Spectrum$Comment, fixed = TRUE)),
  any(grepl("18:0 sphingo C", phyto_np$Spectrum$Comment, fixed = TRUE)),
  any(grepl("16:1 C", phyto_ap$Spectrum$Comment, fixed = TRUE)),
  eid_can_generate(list(Name = phyto_np_name), "[M+H-H2O]+"),
  !eid_can_generate(list(Name = phyto_ap_name), "[M+Na]+")
)
phyto_abp_name <- "Cer_ABP 18:0(1OH,3OH,4OH)/16:1(9)(2OH,3OH)"
phyto_abp <- eid_generator(list(Name = phyto_abp_name, Mass = 799), "[M+H]+")
phyto_abp_dehydrated <- eid_generator(list(Name = phyto_abp_name, Mass = 799), "[M+H-H2O]+")
stopifnot(
  !any(grepl("[M+H]+ -CH6O2", phyto_abp$Spectrum$Comment, fixed = TRUE)),
  any(grepl("[sph+H]+ -CH6O2", phyto_abp$Spectrum$Comment, fixed = TRUE)),
  any(abs(phyto_abp$Spectrum$Mass - (phyto_acyl + 2 * o + h + 14.00307400443)) < 1e-8 &
        grepl("[FAA+H]+", phyto_abp$Spectrum$Comment, fixed = TRUE)),
  any(grepl("16:1 C", phyto_abp$Spectrum$Comment, fixed = TRUE)),
  !any(grepl("[FAA+C2H2O+H]+", phyto_abp_dehydrated$Spectrum$Comment, fixed = TRUE)),
  eid_can_generate(list(Name = phyto_abp_name), "[M+H-H2O]+"),
  !eid_can_generate(list(Name = phyto_abp_name), "[M+Na]+")
)
for (case in list(
  list(name = "Cer_NP 18:0;O3/16:1(9)", ox = 0),
  list(name = "Cer_AP 18:0;O3/16:1(9)(2OH)", ox = 1),
  list(name = "Cer_ABP 18:0;O3/16:1(9)(2OH,3OH)", ox = 2),
  list(name = "Cer_AS 18:1(4);O2/16:1(9)(2OH)", ox = 1),
  list(name = "Cer_ADS 18:0;O2/16:1(9)(2OH)", ox = 1),
  list(name = "Cer_BS 18:1(4);O2/16:1(9)(3OH)", ox = 1),
  list(name = "Cer_BDS 18:0;O2/16:1(9)(3OH)", ox = 1)
)) {
  spectrum <- oad_generator(list(Name = case$name, Mass = 799), "[M+H]+")
  oad02 <- 799 - (16 * 12 + 31 * h + case$ox * o) +
    10 * ch2 - 2 * h + h + o + proton
  stopifnot(isTRUE(spectrum$ExperimentalOAD),
            any(abs(spectrum$Spectrum$Mass - oad02) < 1e-8 &
                  grepl("(^|,)OAD02($|,)", spectrum$Spectrum$OadId), na.rm = TRUE),
            any(grepl("Sphingo-H2O", spectrum$Spectrum$Comment, fixed = TRUE)),
            !any(grepl("18:0 C", spectrum$Spectrum$Comment, fixed = TRUE)),
            can_oad(list(Name = case$name), "[M-H]-"),
            !can_oad(list(Name = case$name), "[M+NH4]+"))
}
phyto_abp_neg <- oad_generator(list(Name = "Cer_ABP 18:0;O3/16:1(9)(2OH,3OH)",
                                    Mass = 799), "[M-H]-")
stopifnot(any(abs(phyto_abp_neg$Spectrum$Mass - (16 * 12 + 27 * h + 3 * o)) < 1e-8 &
                grepl("Acyl-2H", phyto_abp_neg$Spectrum$Comment, fixed = TRUE)))
generic_oad <- oad_generator(list(Name = "Cer 18:1(4);O2/16:1(9)(2OH)", Mass = 799), "[M+H]+")
stopifnot(isTRUE(generic_oad$ExperimentalOAD), identical(generic_oad$CompoundClass, "Cer_AS"),
          !can_oad(list(Name = "Cer 18:1;O2/16:1;O"), "[M+H]+"),
          inherits(try(oad_generator(list(Name = "Cer 34:1;O3", Mass = 799), "[M+H]+"),
                       silent = TRUE), "try-error"))
hexcer_name <- "HexCer_NS 18:1(4);O2/16:1(9)"
hexcer_h <- eid_generator(list(Name = hexcer_name, Mass = 799), "[M+H]+")
hexcer_na <- eid_generator(list(Name = hexcer_name, Mass = 799), "[M+Na]+")
hex_mass <- 6 * 12 + 10 * h + 5 * o
hex_acyl_h <- sm_acyl + h + proton + 2 * 12 + 3 * h + 14.00307400443 + o - h - o
stopifnot(
  any(abs(hexcer_h$Spectrum$Mass - (799 + proton - hex_mass - 2 * h - o)) < 1e-8 &
        grepl("Precursor-Hex-H2O", hexcer_h$Spectrum$Comment, fixed = TRUE)),
  any(abs(hexcer_h$Spectrum$Mass - hex_acyl_h) < 1e-8 &
        hexcer_h$Spectrum$Intensity == 400 &
        grepl("[FAA+C2H+H]+", hexcer_h$Spectrum$Comment, fixed = TRUE)),
  !any(grepl("sphingo C", hexcer_h$Spectrum$Comment, fixed = TRUE)),
  any(grepl("18:1 sphingo C", hexcer_na$Spectrum$Comment, fixed = TRUE)),
  any(grepl("16:1 C", hexcer_na$Spectrum$Comment, fixed = TRUE)),
  any(abs(hexcer_na$Spectrum$Mass - (799 + 22.989218 - hex_mass - 2 * h - o)) < 1e-8 &
        grepl("Precursor-Hex-H2O", hexcer_na$Spectrum$Comment, fixed = TRUE)),
  !eid_can_generate(list(Name = hexcer_name), "[M+NH4]+")
)
hexcer_h_isomer <- eid_generator(list(Name = "HexCer_NS 18:1(4);O2/16:1(12)",
                                       Mass = 799), "[M+H]+")
stopifnot(identical(hexcer_h$Spectrum, hexcer_h_isomer$Spectrum))
hexcer_nds <- eid_generator(list(Name = "HexCer_NDS 18:0;O2/16:1(9)", Mass = 799), "[M+Na]+")
hexcer_same <- eid_generator(list(Name = "HexCer_NS 18:0;O2/16:1(9)", Mass = 799), "[M+Na]+")
stopifnot(isTRUE(hexcer_nds$ExperimentalEID),
          identical(hexcer_nds$CompoundClass, "HexCer_NDS"),
          identical(hexcer_nds$Spectrum, hexcer_same$Spectrum),
          any(grepl("16:1 C", hexcer_nds$Spectrum$Comment, fixed = TRUE)),
          !eid_can_generate(list(Name = "HexCer_NDS 18:0;O2/16:1"), "[M-H]-"))
ox9 <- parse_eid(list(Name = "LPC 18:2(9,12)(9OH)/0:0"))[1, , drop = FALSE]
ox15 <- parse_eid(list(Name = "LPC 18:2(9,12)(15OH)/0:0"))[1, , drop = FALSE]
ox9_peaks <- acyl_ladder(799, ox9, "[M+H]+", 0, 20)
ox15_peaks <- acyl_ladder(799, ox15, "[M+H]+", 0, 20)
c11_ox9 <- ox9_peaks$Mass[ox9_peaks$Comment == "18:2 C11"]
c11_ox15 <- ox15_peaks$Mass[ox15_peaks$Comment == "18:2 C11"]
stopifnot(length(c11_ox9) == 1L, length(c11_ox15) == 1L,
          abs(c11_ox9 - c11_ox15 - o) < 1e-8,
          abs(c11_ox9 - (799 - (18 * 12 + 33 * h + o) +
                           11 * ch2 - 2 * h + o + proton)) < 1e-8,
          nrow(acyl_ladder(799, parse_eid(list(Name = "LPC 18:2(9,12);O")), "[M+H]+", 0, 20)) == 0L)
eid_specific <- get(".eid_sg_specific", envir = test_env, inherits = TRUE)
stopifnot(identical(eid_specific(799, ox9, "[M+H]+", 0, 250),
                    eid_specific(799, ox15, "[M+H]+", 0, 250)))
sm_oh <- oad_generator(list(Name = "SM 18:1(4)(1OH,3OH)/16:1(9)", Mass = 799), "[M+H]+")
stopifnot(identical(sm_oh$Spectrum, sm$Spectrum))
alkyl_mass <- 18 * 12 + 35 * h
acyl_mass <- 16 * 12 + 31 * h + o
eid_ether <- eid_generator(list(Name = "PC O-18:1(9)/16:0", Mass = 771.6142), "[M+H]+")
stopifnot(identical(eid_ether$CompoundClass, "EtherPC"),
          eid_can_generate(list(Name = "PC O-18:1(9)/16:0"), "[M+H]+"),
          !eid_can_generate(list(Name = "PC O-18:1(9)/16:0"), "[M+Na]+"))
expected_peaks <- c(
  771.6142 - alkyl_mass - o + proton,
  771.6142 - alkyl_mass + 11 * (12 + 2 * h) - 2 * h + proton,
  771.6142 - alkyl_mass + 7 * (12 + 2 * h) - h + proton
)
stopifnot(all(vapply(expected_peaks, function(mz) any(abs(eid_ether$Spectrum$Mass - mz) < 1e-8),
                     logical(1L))),
          any(grepl("O-18:1 C11", eid_ether$Spectrum$Comment, fixed = TRUE)),
          any(grepl("O-18:1 db9 EID specific", eid_ether$Spectrum$Comment, fixed = TRUE)))
partial_ether <- eid_generator(list(Name = "PC O-18:2(9)/16:0", Mass = 771.6142), "[M+H]+")
stopifnot(!any(grepl("O-18:2 C", partial_ether$Spectrum$Comment, fixed = TRUE)),
          !any(grepl("O-18:2 db", partial_ether$Spectrum$Comment, fixed = TRUE)))
reversed <- eid_generator(list(Name = "PC 16:0/O-18:1(9)", Mass = 771.6142), "[M+H]+")
sn1_mz <- 771.6142 - acyl_mass - o - (12 + 2 * h) + proton
stopifnot(any(abs(reversed$Spectrum$Mass - sn1_mz) < 1e-8 &
                grepl("snposition", reversed$Spectrum$SpectrumComment, fixed = TRUE)))
plasmalogen <- eid_generator(list(Name = "PE P-18:1(9)/16:0", Mass = 771.6142), "[M+H]+")
pe_header <- 2 * 12 + 8 * h + 14.00307400443 + 4 * o + 30.97376199842
phosphoric_acid <- 3 * h + 4 * o + 30.97376199842
plasmalogen_mass <- 18 * 12 + 33 * h
pe_mz <- plasmalogen_mass + pe_header - phosphoric_acid - h + proton
stopifnot(identical(plasmalogen$CompoundClass, "EtherPE"),
          any(abs(plasmalogen$Spectrum$Mass - pe_mz) < 1e-8 &
                grepl("Sn1Ether+C2H8NO3P-H3PO4", plasmalogen$Spectrum$Comment, fixed = TRUE)),
          any(grepl("P-18:1 C11", plasmalogen$Spectrum$Comment, fixed = TRUE)))

ether_candidate <- candidates[1, , drop = FALSE]
ether_candidate$Name <- ether_candidate$AbbreName <- "PC O-18:1_16:0"
ether_mset <- mset
ether_mset@MSnResults$LipidDBMatchRes <- list(ether_candidate)
known_ether <- eid_generator(list(Name = "PC O-18:1(9)/16:0", Mass = 799), "[M+H]+")
ether_mset@MSnResults$Concensus_spec[[2]][[1]][[1]] <-
  as.matrix(known_ether$Spectrum[, c("Mass", "Intensity")])
ether_result <- test_env$PerformLipidsAnalysis(
  ether_mset, database_path, top_n = 100L,
  parameter = get("new_ms_ref_search_parameter", envir = test_env)(collision_type = "EID"),
  source_type = "GeneratedLipid")
stopifnot(any(ether_result@MSnResults$LipidMatchRes[[1]]$CandidateMeta$GeneratedDoubleBondHypothesis ==
                "PC O-18:1(9)/16:0"),
          nrow(ether_result@MSnResults$LipidTopHits) > 0L,
          all(is.finite(ether_result@MSnResults$LipidTopHits$TotalScore)))

water <- 2 * h + o
ch2 <- 12 + 2 * h
dg <- eid_generator(list(Name = "DG 16:0/18:1(9)", Mass = 620.5), "[M+H]+")
dg_ladder <- 620.5 - (18 * 12 + 35 * h) - water + 11 * ch2 - 2 * h + proton
dg_acyl <- acyl_mass - h + proton
stopifnot(any(abs(dg$Spectrum$Mass - dg_ladder) < 1e-8 &
                grepl("18:1 C11", dg$Spectrum$Comment, fixed = TRUE)),
          any(abs(dg$Spectrum$Mass - dg_acyl) < 1e-8 &
                grepl("acylchain", dg$Spectrum$SpectrumComment, fixed = TRUE)),
          any(grepl("18:1 db9 EID specific", dg$Spectrum$Comment, fixed = TRUE)),
          !eid_can_generate(list(Name = "DG 16:0/18:1(9)"), "[M+Na]+"))
dg_ammonium <- eid_generator(list(Name = "DG 16:0/18:1(9)", Mass = 620.5), "[M+NH4]+")
stopifnot(eid_can_generate(list(Name = "DG 16:0/18:1(9)"), "[M+NH4]+"),
          any(abs(dg_ammonium$Spectrum$Mass - dg_ladder) < 1e-8 &
                grepl("18:1 C11", dg_ammonium$Spectrum$Comment, fixed = TRUE)))
dg_unresolved <- eid_generator(list(Name = "DG 16:0/18:2(9)", Mass = 620.5), "[M+H]+")
stopifnot(!any(grepl("18:2 C", dg_unresolved$Spectrum$Comment, fixed = TRUE)),
          !any(grepl("18:2 db", dg_unresolved$Spectrum$Comment, fixed = TRUE)))

tg <- eid_generator(list(Name = "TG 16:0/18:1(9)/18:2(9,12)", Mass = 850), "[M+H]+")
tg_ladder <- 850 - (18 * 12 + 35 * h) - acyl_mass - o +
  11 * ch2 - 2 * h + proton
sn2_mass <- 18 * 12 + 33 * h + o
sn2_diagnostic <- sn2_mass + proton + 2 * 12 + 3 * h + o
stopifnot(any(abs(tg$Spectrum$Mass - tg_ladder) < 1e-8 &
                grepl("18:1 C11", tg$Spectrum$Comment, fixed = TRUE)),
          any(abs(tg$Spectrum$Mass - sn2_diagnostic) < 1e-8 &
                grepl("snposition", tg$Spectrum$SpectrumComment, fixed = TRUE)),
          !eid_can_generate(list(Name = "TG 16:0/18:1(9)/18:2(9,12)"), "[M+Na]+"))
tg_ammonium <- eid_generator(list(Name = "TG 16:0/18:1(9)/18:2(9,12)", Mass = 850),
                             "[M+NH4]+")
stopifnot(any(abs(tg_ammonium$Spectrum$Mass - tg_ladder) < 1e-8 &
                grepl("18:1 C11", tg_ammonium$Spectrum$Comment, fixed = TRUE)))
tg_identical <- eid_generator(list(Name = "TG 18:1(9)/18:1(9)/18:1(9)", Mass = 850),
                              "[M+H]+")
stopifnot(!any(grepl("doublebond", tg_identical$Spectrum$SpectrumComment, fixed = TRUE)))
tg_unpositioned <- eid_generator(list(Name = "TG 16:0_18:1(9)_18:2(9,12)", Mass = 850),
                                  "[M+H]+")
stopifnot(!any(grepl("snposition", tg_unpositioned$Spectrum$SpectrumComment, fixed = TRUE)))

dg_candidate <- candidates[1, , drop = FALSE]
dg_candidate$Name <- dg_candidate$AbbreName <- "DG 16:0/18:1"
dg_mset <- mset
dg_mset@MSnResults$LipidDBMatchRes <- list(dg_candidate)
known_dg <- eid_generator(list(Name = "DG 16:0/18:1(9)", Mass = 799), "[M+H]+")
dg_mset@MSnResults$Concensus_spec[[2]][[1]][[1]] <-
  as.matrix(known_dg$Spectrum[, c("Mass", "Intensity")])
dg_result <- test_env$PerformLipidsAnalysis(
  dg_mset, database_path, top_n = 100L,
  parameter = get("new_ms_ref_search_parameter", envir = test_env)(collision_type = "EID"),
  source_type = "GeneratedLipid")
stopifnot(any(dg_result@MSnResults$LipidMatchRes[[1]]$CandidateMeta$GeneratedDoubleBondHypothesis ==
                "DG 16:0/18:1(9)"),
          all(is.finite(dg_result@MSnResults$LipidTopHits$TotalScore)))
tg_candidate <- candidates[1, , drop = FALSE]
tg_candidate$Name <- tg_candidate$AbbreName <- "TG 16:0/16:0/18:1"
tg_mset <- mset
tg_mset@MSnResults$LipidDBMatchRes <- list(tg_candidate)
known_tg <- eid_generator(list(Name = "TG 16:0/16:0/18:1(9)", Mass = 799), "[M+H]+")
tg_mset@MSnResults$Concensus_spec[[2]][[1]][[1]] <-
  as.matrix(known_tg$Spectrum[, c("Mass", "Intensity")])
tg_result <- test_env$PerformLipidsAnalysis(
  tg_mset, database_path, top_n = 100L,
  parameter = get("new_ms_ref_search_parameter", envir = test_env)(collision_type = "EID"),
  source_type = "GeneratedLipid")
stopifnot(any(tg_result@MSnResults$LipidMatchRes[[1]]$CandidateMeta$GeneratedDoubleBondHypothesis ==
                "TG 16:0/16:0/18:1(9)"),
          all(is.finite(tg_result@MSnResults$LipidTopHits$TotalScore)))

lyso_acyl_mass <- 18 * 12 + 31 * h + o
lyso_loss_mz <- 799 - (lyso_acyl_mass - h) + proton
lyso_acyl_mz <- lyso_acyl_mass - h + proton
for (class in c("LPC", "LPE", "LPG", "LPI", "LPS")) {
  lipid <- eid_generator(list(Name = paste(class, "18:2(9,12)/0:0"), Mass = 799), "[M+H]+")
  neutral_loss <- if (class %in% c("LPG", "LPI")) water else 0
  ladder_mz <- 799 - (18 * 12 + 33 * h) - neutral_loss + 11 * ch2 - 2 * h + proton
  stopifnot(any(abs(lipid$Spectrum$Mass - lyso_loss_mz) < 1e-8 &
                  grepl("acylchain", lipid$Spectrum$SpectrumComment, fixed = TRUE)),
            any(abs(lipid$Spectrum$Mass - lyso_acyl_mz) < 1e-8 &
                  grepl("acylchain", lipid$Spectrum$SpectrumComment, fixed = TRUE)),
            any(abs(lipid$Spectrum$Mass - ladder_mz) < 1e-8 &
                  grepl("18:2 C11", lipid$Spectrum$Comment, fixed = TRUE)))
  positioned <- class %in% c("LPC", "LPE", "LPS")
  stopifnot(identical(any(grepl("snposition", lipid$Spectrum$SpectrumComment, fixed = TRUE)),
                      positioned))
  if (positioned) {
    sn1_mz <- 799 - lyso_acyl_mass - o - ch2 - h + proton
    reverse_mz <- 799 - water - ch2 + proton
    reversed <- eid_generator(list(Name = paste(class, "0:0/18:2(9,12)"), Mass = 799), "[M+H]+")
    stopifnot(any(abs(lipid$Spectrum$Mass - sn1_mz) < 1e-8 &
                    grepl("snposition", lipid$Spectrum$SpectrumComment, fixed = TRUE)),
              any(abs(reversed$Spectrum$Mass - reverse_mz) < 1e-8 &
                    grepl("snposition", reversed$Spectrum$SpectrumComment, fixed = TRUE)))
  }
  partial <- eid_generator(list(Name = paste(class, "18:2(9)/0:0"), Mass = 799), "[M+H]+")
  stopifnot(!any(grepl("18:2 C", partial$Spectrum$Comment, fixed = TRUE)))
}
for (class in c("LPG", "LPI")) {
  ammonium <- eid_generator(list(Name = paste(class, "18:2(9,12)/0:0"), Mass = 799),
                            "[M+NH4]+")
  ladder_mz <- 799 - (18 * 12 + 33 * h) - water + 11 * ch2 - 2 * h +
    if (class == "LPI") proton else 0
  stopifnot(any(abs(ammonium$Spectrum$Mass - ladder_mz) < 1e-8 &
                  grepl("18:2 C11", ammonium$Spectrum$Comment, fixed = TRUE)),
            any(abs(ammonium$Spectrum$Mass - lyso_loss_mz) < 1e-8 &
                  grepl("acylchain", ammonium$Spectrum$SpectrumComment, fixed = TRUE)))
}
stopifnot(!eid_can_generate(list(Name = "LPC 18:2(9,12)/0:0"), "[M+NH4]+"),
          eid_can_generate(list(Name = "LPG 18:2(9,12)/0:0"), "[M+NH4]+"))
mset@MSnResults$LipidDBMatchRes <- list(candidates[1, , drop = FALSE])
for (collision in c("EID", "OAD")) {
  generator <- get(paste0("generate_", tolower(collision), "_lipid_spectrum"),
                   envir = test_env, inherits = TRUE)
  reference <- generator(list(Name = candidates$AbbreName[1], Mass = 799),
                         "[M+H]+")
  mset@MSnResults$Concensus_spec[[2]][[1]][[1]] <-
    as.matrix(reference$Spectrum[, c("Mass", "Intensity")])
  new_parameter <- get("new_ms_ref_search_parameter", envir = test_env, inherits = TRUE)
  parameter <- new_parameter(collision_type = collision)
  result <- test_env$PerformLipidsAnalysis(mset, database_path, parameter = parameter,
                                          source_type = "GeneratedLipid")
  hits <- result@MSnResults$LipidTopHits
  stopifnot(nrow(hits) == 1L, is.finite(hits$TotalScore),
            identical(hits$ReferenceDoubleBondAnnotation, candidates$AbbreName[1]))
  if (collision == "EID") {
    stopifnot(result@MSnResults$LipidMatchRes[[1]]$Scores[[1]]$MatchedPeaksCount > 0)
    peaks <- reference$Spectrum
    stopifnot(!any(grepl("db9 EID specific", peaks$Comment, fixed = TRUE)))
    mono <- generator(list(Name = "PC 16:0/18:1(9)", Mass = 799), "[M+H]+")
    c7 <- mono$Spectrum[grepl("db9 EID specific\\(c7\\)", mono$Spectrum$Comment), , drop = FALSE]
    h <- 1.00782503223
    expected_mz <- 799 - (18 * 12 + 35 * h) + 7 * (12 + 2 * h) - h + 1.007276466621
    stopifnot(nrow(c7) == 1L, abs(c7$Mass - expected_mz / 2) < 1e-8,
              c7$Intensity == 20)
    plain <- generator(list(Name = "LPC 18:2(9,12)", Mass = 799), "[M+H]+")
    parse_chains <- get(".eid_sg_parse_chains", envir = test_env, inherits = TRUE)
    ladder <- get(".eid_sg_acyl_ladder", envir = test_env, inherits = TRUE)(
      799, parse_chains(list(Name = "LPC 18:2(9,12)")), "[M+H]+", 0, 20)
    ladder_c11 <- ladder[ladder$Comment == "18:2 C11", , drop = FALSE]
    ladder_mz <- 799 - (18 * 12 + 33 * h) +
      11 * (12 + 2 * h) - 2 * h + 1.007276466621
    stopifnot(nrow(ladder_c11) == 1L, abs(ladder_c11$Mass - ladder_mz) < 1e-8,
              ladder_c11$Intensity == 80,
              grepl("doublebond_high", ladder_c11$SpectrumComment),
              any(grepl("18:2 C11", plain$Spectrum$Comment, fixed = TRUE)),
              !anyDuplicated(round(plain$Spectrum$Mass, 8)))
    for (class in c("PC", "PE")) {
      diacyl <- generator(list(Name = paste(class, "16:0/18:2(9,12)"), Mass = 799),
                          "[M+H]+")
      expected <- ladder_mz - if (class == "PE") c(0, 2 * 12 + 8 * h +
        14.00307400443 + 4 * 15.99491461957 + 30.97376199842) else 0
      for (mz in expected) {
        stopifnot(any(abs(diacyl$Spectrum$Mass - mz) < 1e-8 &
                        grepl("18:2 C11", diacyl$Spectrum$Comment, fixed = TRUE) &
                        grepl("doublebond_high", diacyl$Spectrum$SpectrumComment, fixed = TRUE)))
      }
      unresolved <- generator(list(Name = paste(class, "16:0/18:2(9)"), Mass = 799),
                              "[M+H]+")
      stopifnot(!any(grepl("18:2 C", unresolved$Spectrum$Comment, fixed = TRUE)))
    }
    geometry <- generator(list(Name = "LPC 18:2(9Z,12Z)", Mass = 799), "[M+H]+")
    stopifnot(identical(geometry$Spectrum, plain$Spectrum))
    partial <- generator(list(Name = "LPC 18:2(9)", Mass = 799), "[M+H]+")
    stopifnot(!any(grepl("EID specific", partial$Spectrum$Comment, fixed = TRUE)),
              !any(grepl("doublebond", partial$Spectrum$SpectrumComment)))
  } else {
    peaks <- reference$Spectrum
    diagnostic <- grepl("(^|,)OAD02($|,)", peaks$OadId)
    stopifnot(any(diagnostic, na.rm = TRUE),
              all(grepl("doublebond_high", peaks$SpectrumComment[which(diagnostic)])))
    partial <- generator(list(Name = "LPC 18:2(9)", Mass = 799), "[M+H]+")
    stopifnot(!any(grepl("doublebond", partial$Spectrum$SpectrumComment)))
    peak <- get(".oad_sg_peak", envir = test_env, inherits = TRUE)
    merge_peaks <- get(".oad_sg_merge", envir = test_env, inherits = TRUE)
    merged <- merge_peaks(list(peak(100, 1, "class", type = "metaboliteclass"),
                               peak(100, 1, "bond", "OAD02",
                                    "doublebond,doublebond_high")))
    stopifnot(nrow(merged) == 1L, grepl("metaboliteclass", merged$SpectrumComment),
              grepl("doublebond_high", merged$SpectrumComment))
  }

  known_name <- if (collision == "EID") "LPC 18:2(9,12)/0:0" else "LPC 18:2(9,12)"
  known <- generator(list(Name = known_name, Mass = 799), "[M+H]+")
  lyso_mset@MSnResults$LipidDBMatchRes <- list(lyso_candidates[1, , drop = FALSE])
  lyso_mset@MSnResults$Concensus_spec[[2]][[1]][[1]] <-
    as.matrix(known$Spectrum[, c("Mass", "Intensity")])
  result <- test_env$PerformLipidsAnalysis(lyso_mset, database_path, top_n = 1L,
                                          parameter = parameter, source_type = "GeneratedLipid")
  hits <- result@MSnResults$LipidTopHits
  stopifnot(known_name %in% hits$GeneratedDoubleBondHypothesis,
            all(is.na(hits$ReferenceDoubleBondAnnotation)))
}

for (case in list(
  list(collision = "EID", input = "SM 16:1;O2",
       hypothesis = "SM 8:1(4);O2/8:0", adduct = "[M+H]+"),
  list(collision = "EID", input = "SM 18:1;O2/16:1",
       hypothesis = "SM 18:1(4);O2/16:1(9)", adduct = "[M+H]+"),
  list(collision = "EID", input = "SM 18:1(1OH,3OH)/16:1(9)",
       hypothesis = "SM 18:1(4)(1OH,3OH)/16:1(9)", adduct = "[M+Na]+"),
  list(collision = "EID", input = "Cer 18:1;O2/16:1",
       hypothesis = "Cer 18:1(4);O2/16:1(9)", adduct = "[M+H]+"),
  list(collision = "EID", input = "Cer 16:1;O2",
       hypothesis = "Cer 8:1(4);O2/8:0", adduct = "[M+H]+"),
  list(collision = "EID", input = "Cer_NDS 18:0(1OH,3OH)/16:1",
       hypothesis = "Cer_NDS 18:0(1OH,3OH)/16:1(9)", adduct = "[M+Na]+"),
  list(collision = "EID", input = "Cer_AS 18:1;O2/16:1(2OH)",
       hypothesis = "Cer_AS 18:1(4);O2/16:1(9)(2OH)", adduct = "[M+H]+"),
  list(collision = "EID", input = "Cer_NP 18:0;O3/16:1",
       hypothesis = "Cer_NP 18:0(1OH,3OH,4OH)/16:1(9)", adduct = "[M+H]+"),
  list(collision = "EID", input = "Cer_NP 18:0;O3/16:1(9)",
       hypothesis = "Cer_NP 18:0(1OH,3OH,4OH)/16:1(9)", adduct = "[M+H]+"),
  list(collision = "EID", input = "Cer_AP 16:1;O4",
       hypothesis = "Cer_AP 8:0(1OH,3OH,4OH)/8:1(5)(2OH)", adduct = "[M+H]+"),
  list(collision = "EID", input = "Cer_ABP 16:1;O5",
       hypothesis = "Cer_ABP 8:0(1OH,3OH,4OH)/8:1(5)(2OH,3OH)", adduct = "[M+H]+"),
  list(collision = "OAD", input = "Cer_NP 18:0;O3/16:1",
       hypothesis = "Cer_NP 18:0;O3/16:1(9)", adduct = "[M+H]+"),
  list(collision = "OAD", input = "Cer_AP 24:1;O4",
       hypothesis = "Cer_AP 12:0;O3/12:1(9)(2OH)", adduct = "[M-H]-"),
  list(collision = "OAD", input = "Cer_ABP 18:0;O3/16:1(2OH,3OH)",
       hypothesis = "Cer_ABP 18:0;O3/16:1(9)(2OH,3OH)", adduct = "[M+H]+"),
  list(collision = "EID", input = "HexCer_NS 18:1;O2/16:1",
       hypothesis = "HexCer_NS 18:1(4);O2/16:1(9)", adduct = "[M+Na]+"),
  list(collision = "EID", input = "HexCer_NDS 16:1;O2",
       hypothesis = "HexCer_NDS 8:0;O2/8:1(5)", adduct = "[M+Na]+"),
  list(collision = "OAD", input = "Cer_AS 18:1;O2/16:1(2OH)",
       hypothesis = "Cer_AS 18:1(4);O2/16:1(9)(2OH)", adduct = "[M+H]+"),
  list(collision = "OAD", input = "Cer_ADS 24:1;O3",
       hypothesis = "Cer_ADS 12:0;O2/12:1(9)(2OH)", adduct = "[M-H]-"),
  list(collision = "OAD", input = "Cer_BS 18:1;O2/16:1(3OH)",
       hypothesis = "Cer_BS 18:1(4);O2/16:1(9)(3OH)", adduct = "[M+Na]+"),
  list(collision = "OAD", input = "Cer_BDS 24:1;O3",
       hypothesis = "Cer_BDS 12:0;O2/12:1(9)(3OH)", adduct = "[M+CH3COO]-"),
  list(collision = "EID", input = "Cer 18:0;O2/16:1(3OH)",
       hypothesis = "Cer 18:0;O2/16:1(9)(3OH)", adduct = "[M+H]+"),
  list(collision = "EID", input = "LPC 18:2(9,12);O",
       hypothesis = "LPC 18:2(9,12)(9OH)/0:0", adduct = "[M+H]+"),
  list(collision = "EID", input = "LPE 18:2(9,12);O",
       hypothesis = "LPE 18:2(9,12)(9OH)/0:0", adduct = "[M+H]+"),
  list(collision = "EID", input = "LPG 18:2(9,12);O",
       hypothesis = "LPG 18:2(9,12)(9OH)/0:0", adduct = "[M+NH4]+"),
  list(collision = "EID", input = "LPI 18:2(9,12);O",
       hypothesis = "LPI 18:2(9,12)(9OH)/0:0", adduct = "[M+NH4]+"),
  list(collision = "EID", input = "LPS 18:2(9,12);O",
       hypothesis = "LPS 18:2(9,12)(9OH)/0:0", adduct = "[M+H]+"),
  list(collision = "EID", input = "PC 16:0/18:2(9,12);O",
       hypothesis = "PC 16:0/18:2(9,12)(9OH)", adduct = "[M+H]+"),
  list(collision = "EID", input = "PC 16:0_18:2(9Z)",
       hypothesis = "PC 16:0/18:2(9Z,12)", adduct = "[M+H]+"),
  list(collision = "EID", input = "PE 16:0/18:1(9);O",
       hypothesis = "PE 16:0/18:1(9)(9OH)", adduct = "[M+H]+"),
  list(collision = "EID", input = "PC O-18:1(9)/16:0;O",
       hypothesis = "PC O-18:1(9)/16:0(9OH)", adduct = "[M+H]+"),
  list(collision = "EID", input = "PC 16:1;O",
       hypothesis = "PC 8:0/8:1(5)(2OH)", adduct = "[M+H]+"),
  list(collision = "EID", input = "PG 16:0/18:1(9);O",
       hypothesis = "PG 16:0/18:1(9)(9OH)", adduct = "[M+H]+"),
  list(collision = "EID", input = "PI 16:0/18:1(9);O",
       hypothesis = "PI 16:0/18:1(9)(9OH)", adduct = "[M+NH4]+"),
  list(collision = "EID", input = "PS 16:0/18:1(9);O",
       hypothesis = "PS 16:0/18:1(9)(9OH)", adduct = "[M+H]+"),
  list(collision = "EID", input = "PA 16:0/18:1(9);O",
       hypothesis = "PA 16:0/18:1(9)(9OH)", adduct = "[M+NH4]+"),
  list(collision = "EID", input = "DG 16:0/18:1(9);O",
       hypothesis = "DG 16:0/18:1(9)(9OH)", adduct = "[M+H]+"),
  list(collision = "EID", input = "TG 16:0/18:0/18:1(9);O",
       hypothesis = "TG 16:0/18:0/18:1(9)(9OH)", adduct = "[M+H]+"),
  list(collision = "OAD", input = "SM 18:1;O2/16:1",
       hypothesis = "SM 18:1(4);O2/16:1(9)", adduct = "[M+H]+"),
  list(collision = "OAD", input = "SM_d9 18:1;O2/16:1",
       hypothesis = "SM_d9 18:1(4);O2/16:1(9)", adduct = "[M+H]+"),
  list(collision = "OAD", input = "Cer_NS_d7 18:1;O2/16:1",
       hypothesis = "Cer_NS_d7 18:1(4);O2/16:1(9)", adduct = "[M+H]+"),
  list(collision = "OAD", input = "SM 24:1;O2",
       hypothesis = "SM 12:0;O2/12:1(9)", adduct = "[M+H]+"),
  list(collision = "OAD", input = "Cer_NDS 18:0;O2/16:1",
       hypothesis = "Cer_NDS 18:0;O2/16:1(9)", adduct = "[M-H]-"),
  list(collision = "OAD", input = "Cer 24:1;O2",
       hypothesis = "Cer 12:0;O2/12:1(9)", adduct = "[M-H]-"),
  list(collision = "OAD", input = "LPC 18:2;O",
       hypothesis = "LPC 18:2(9,12);O", adduct = "[M+H]+"),
  list(collision = "OAD", input = "LPE 18:2;O",
       hypothesis = "LPE 18:2(9,12);O", adduct = "[M-H]-"),
  list(collision = "OAD", input = "LPG 18:2;O",
       hypothesis = "LPG 18:2(9,12);O", adduct = "[M-H]-"),
  list(collision = "OAD", input = "LPI 18:2;O",
       hypothesis = "LPI 18:2(9,12);O", adduct = "[M-H]-"),
  list(collision = "OAD", input = "LPS 18:2;O",
       hypothesis = "LPS 18:2(9,12);O", adduct = "[M+H]+"),
  list(collision = "OAD", input = "LPA 18:2;O",
       hypothesis = "LPA 18:2(9,12);O", adduct = "[M-H]-"),
  list(collision = "OAD", input = "PC 16:0_18:2;O",
       hypothesis = "PC 16:0_18:2(9,12);O", adduct = "[M+CH3COO]-"),
  list(collision = "OAD", input = "PC 16:0_18:2(9Z)",
       hypothesis = "PC 16:0_18:2(9Z,12)", adduct = "[M+H]+"),
  list(collision = "OAD", input = "PE 16:0_18:2;O",
       hypothesis = "PE 16:0_18:2(9,12);O", adduct = "[M-H]-"),
  list(collision = "OAD", input = "PC_d5 16:0_18:2",
       hypothesis = "PC_d5 16:0_18:2(9,12)", adduct = "[M+H]+"),
  list(collision = "OAD", input = "PC 16:1_18:0",
       hypothesis = "PC 18:0_16:1(9)", adduct = "[M+H]+"),
  list(collision = "OAD", input = "CE_d7 18:2",
       hypothesis = "CE_d7 18:2(9,12)", adduct = "[M+NH4]+"),
  list(collision = "OAD", input = "PC O-18:1_16:0",
       hypothesis = "PC O-18:1(9)_16:0", adduct = "[M+H]+"),
  list(collision = "OAD", input = "PE P-18:1/16:0",
       hypothesis = "PE P-18:1(9)/16:0", adduct = "[M+H]+"),
  list(collision = "OAD", input = "PC O-16:0/18:2;O",
       hypothesis = "PC O-16:0/18:2(9,12);O", adduct = "[M+H]+"),
  list(collision = "OAD", input = "PC 24:1;O",
       hypothesis = "PC 12:0_12:1(9);O", adduct = "[M+H]+"),
  list(collision = "OAD", input = "PG 24:1;O",
       hypothesis = "PG 12:0_12:1(9);O", adduct = "[M-H]-"),
  list(collision = "OAD", input = "PI 24:1;O",
       hypothesis = "PI 12:0_12:1(9);O", adduct = "[M+NH4]+"),
  list(collision = "OAD", input = "PS 24:1;O",
       hypothesis = "PS 12:0_12:1(9);O", adduct = "[M-H]-"),
  list(collision = "OAD", input = "PA 24:1;O",
       hypothesis = "PA 12:0_12:1(9);O", adduct = "[M-H]-"),
  list(collision = "OAD", input = "DG 24:1;O",
       hypothesis = "DG 12:0_12:1(9);O", adduct = "[M+NH4]+"),
  list(collision = "OAD", input = "TG 36:1;O",
       hypothesis = "TG 12:0_12:0_12:1(9);O", adduct = "[M+NH4]+"),
  list(collision = "OAD", input = "LPC O-18:1/0:0",
       hypothesis = "LPC O-18:1(9)/0:0", adduct = "[M+H]+"),
  list(collision = "OAD", input = "LPE O-18:1/0:0",
       hypothesis = "LPE O-18:1(9)/0:0", adduct = "[M+H]+"),
  list(collision = "OAD", input = "PE O-24:1;O",
       hypothesis = "PE O-12:0_12:1(9);O", adduct = "[M-H]-"),
  list(collision = "OAD", input = "PC O-24:1",
       hypothesis = "PC O-12:0_12:1(9)", adduct = "[M+H]+"),
  list(collision = "EID", input = "SHexCer 18:1;O2/20:1",
       hypothesis = "SHexCer 18:1(4);O2/20:1(11)", adduct = "[M+H]+"),
  list(collision = "EID", input = "CL 16:0/16:0/16:0/18:1",
       hypothesis = "CL 16:0/16:0/16:0/18:1(9)", adduct = "[M+H]+")
)) {
  candidate <- candidates[1, , drop = FALSE]
  candidate$Name <- candidate$AbbreName <- case$input
  candidate$CompoundClass <- sub(" .*", "", case$input)
  candidate$Adduct <- case$adduct
  lyso_mset@MSnResults$LipidDBMatchRes <- list(candidate)
  generator <- get(paste0("generate_", tolower(case$collision), "_lipid_spectrum"),
                   envir = test_env, inherits = TRUE)
  reference <- generator(list(Name = case$hypothesis, Mass = 799), case$adduct)
  lyso_mset@MSnResults$Concensus_spec[[2]][[1]][[1]] <-
    as.matrix(reference$Spectrum[, c("Mass", "Intensity")])
  parameter <- new_parameter(collision_type = case$collision)
  workflow_warnings <- character()
  result <- withCallingHandlers(
    test_env$PerformLipidsAnalysis(lyso_mset, database_path, top_n = 100L,
                                   parameter = parameter, source_type = "GeneratedLipid"),
    warning = function(w) {
      if (grepl("Experimental (OAD ceramide|EID) spectra", conditionMessage(w))) {
        workflow_warnings <<- c(workflow_warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    })
  hits <- result@MSnResults$LipidTopHits
  stopifnot(case$hypothesis %in% hits$GeneratedDoubleBondHypothesis,
            all(is.finite(hits$TotalScore)))
  if (case$input %in% c("PC 16:0/18:2(9,12);O", "Cer_NP 18:0;O3/16:1(9)")) {
    stopifnot(any(is.na(hits$GeneratedDoubleBondHypothesis)),
              case$input %in% hits$ReferenceDoubleBondAnnotation)
  }
  if (case$collision == "OAD" && grepl("^Cer_(NP|AP|ABP|AS|ADS|BS|BDS) ", case$input)) {
    stopifnot(sum(grepl("Experimental OAD ceramide spectra", workflow_warnings, fixed = TRUE)) == 1L)
  }
  if (case$collision == "EID" && grepl("^(Cer_ABP|HexCer_NDS|SHexCer) ", case$input)) {
    stopifnot(sum(grepl("Experimental EID spectra", workflow_warnings, fixed = TRUE)) == 1L)
  }
}
candidate <- candidates[1, , drop = FALSE]
candidate$Name <- candidate$AbbreName <- "Cer_NP 18:0;O3/16:1(9)"
candidate$CompoundClass <- "Cer_NP"
candidate$Adduct <- "[M+H]+"
lyso_mset@MSnResults$LipidDBMatchRes <- list(candidate)
reference <- oad_generator(list(Name = candidate$Name, Mass = 799), candidate$Adduct)
lyso_mset@MSnResults$Concensus_spec[[2]][[1]][[1]] <-
  as.matrix(reference$Spectrum[, c("Mass", "Intensity")])
workflow_warnings <- character()
result <- withCallingHandlers(
  test_env$PerformLipidsAnalysis(lyso_mset, database_path, top_n = 1L,
                                 parameter = new_parameter(collision_type = "OAD"),
                                 source_type = "GeneratedLipid"),
  warning = function(w) {
    if (grepl("Experimental OAD ceramide spectra", conditionMessage(w), fixed = TRUE)) {
      workflow_warnings <<- c(workflow_warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  })
stopifnot(length(workflow_warnings) == 1L,
          is.na(result@MSnResults$LipidTopHits$GeneratedDoubleBondHypothesis))
candidate <- candidates[1, , drop = FALSE]
candidate$Name <- candidate$AbbreName <- "SM 18:2;O2/16:0"
candidate$CompoundClass <- "SM"
lyso_mset@MSnResults$LipidDBMatchRes <- list(candidate)
reference <- oad_generator(list(Name = "SM 18:2(4,14);O2/16:0", Mass = 799), "[M+H]+")
lyso_mset@MSnResults$Concensus_spec[[2]][[1]][[1]] <-
  as.matrix(reference$Spectrum[, c("Mass", "Intensity")])
parameter <- new_parameter(collision_type = "OAD")
result <- test_env$PerformLipidsAnalysis(lyso_mset, database_path, top_n = 1L,
                                        parameter = parameter, source_type = "GeneratedLipid")
stopifnot(identical(result@MSnResults$LipidTopHits$GeneratedDoubleBondHypothesis,
                    "SM 18:2(4,14);O2/16:0"))
candidate$Name <- candidate$AbbreName <- "Cer 18:2;O2/16:0"
candidate$CompoundClass <- "Cer_NS"
lyso_mset@MSnResults$LipidDBMatchRes <- list(candidate)
reference <- oad_generator(list(Name = "Cer 18:2(4,14);O2/16:0", Mass = 799), "[M+H]+")
lyso_mset@MSnResults$Concensus_spec[[2]][[1]][[1]] <-
  as.matrix(reference$Spectrum[, c("Mass", "Intensity")])
result <- test_env$PerformLipidsAnalysis(lyso_mset, database_path, top_n = 1L,
                                        parameter = parameter, source_type = "GeneratedLipid")
stopifnot(identical(result@MSnResults$LipidTopHits$GeneratedDoubleBondHypothesis,
                    "Cer 18:2(4,14);O2/16:0"))
candidate$Name <- candidate$AbbreName <- "PE 16:0/18:2;O"
candidate$CompoundClass <- "PE"
lyso_mset@MSnResults$LipidDBMatchRes <- list(candidate)
reference <- oad_generator(list(Name = "PE 16:0/18:2(9,12);O", Mass = 799), "[M+H]+")
lyso_mset@MSnResults$Concensus_spec[[2]][[1]][[1]] <-
  as.matrix(reference$Spectrum[, c("Mass", "Intensity")])
result <- test_env$PerformLipidsAnalysis(lyso_mset, database_path, top_n = 1L,
                                        parameter = parameter, source_type = "GeneratedLipid")
stopifnot(setequal(result@MSnResults$LipidTopHits$GeneratedDoubleBondHypothesis,
                   get(".lipid_generate_acyl_isomers", envir = test_env)("PE 16:0/18:2;O", "OAD")))
candidate$Name <- candidate$AbbreName <- "SM 18:1;O2/16:1"
candidate$Adduct <- "[M+CH3COO]-"
candidate$ExactMass <- candidate$MolecularWeight <- NA_real_
candidate$PrecursorMZ <- 799 + acetate_shift
lyso_mset@MSnResults$LipidDBMatchRes <- list(candidate)
recorded_mass <- numeric()
test_env$generate_oad_lipid_spectrum <- function(lipid, adduct) {
  recorded_mass <<- c(recorded_mass, lipid$Mass)
  oad_generator(lipid, adduct)
}
invisible(test_env$PerformLipidsAnalysis(lyso_mset, database_path, top_n = 1L,
                                        parameter = parameter, source_type = "GeneratedLipid"))
stopifnot(length(recorded_mass) > 0L, all(abs(recorded_mass - 799) < 1e-8))
candidate$Name <- candidate$AbbreName <- "SM 18:1;O2/16:1"
candidate$Adduct <- "[M+Na]+"
candidate$PrecursorMZ <- 799 + 22.989218
lyso_mset@MSnResults$LipidDBMatchRes <- list(candidate)
recorded_mass <- numeric()
test_env$generate_eid_lipid_spectrum <- function(lipid, adduct) {
  recorded_mass <<- c(recorded_mass, lipid$Mass)
  eid_generator(lipid, adduct)
}
parameter <- new_parameter(collision_type = "EID")
invisible(test_env$PerformLipidsAnalysis(lyso_mset, database_path, top_n = 1L,
                                        parameter = parameter, source_type = "GeneratedLipid"))
stopifnot(length(recorded_mass) > 0L, all(abs(recorded_mass - 799) < 1e-8))
unlink(database_path)
cat("Lipid reference double-bond annotation checks passed\n")
