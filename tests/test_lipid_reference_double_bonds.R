library(OptiLCMS)

test_env <- new.env(parent = asNamespace("OptiLCMS"))
if (file.exists("R/Lipidomics_processing.R")) {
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
parameter <- list(CollisionType = "EID")

for (collision in c("EID", "OAD")) {
  parameter$CollisionType <- collision
  for (source in c("MspDB", "GeneratedLipid")) {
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
  hits <- test_env$PerformLipidsAnalysis(mset, database_path, parameter = parameter,
                                        source_type = "GeneratedLipid")@MSnResults$LipidTopHits
  stopifnot(nrow(hits) == 1L, is.finite(hits$TotalScore),
            identical(hits$ReferenceDoubleBondAnnotation, candidates$AbbreName[1]))
}
unlink(database_path)
cat("Lipid reference double-bond annotation checks passed\n")
