library(OptiLCMS)

sqlite_cli <- Sys.which("sqlite3")
if (!nzchar(sqlite_cli)) {
  message("Skipping lipid reference database tests: sqlite3 command not found.")
} else {
  source_db <- tempfile(fileext = ".sqlite")
  eid_db <- tempfile(fileext = ".sqlite")
  oad_db <- tempfile(fileext = ".sqlite")
  invalid_db <- tempfile(fileext = ".sqlite")
  setup <- system2(sqlite_cli, shQuote(source_db), input = c(
    "CREATE TABLE lipids (lipids_index INTEGER, AbbreName TEXT, IUPACName TEXT, ExactMass REAL, MolecularWeight REAL);",
    "CREATE TABLE spectra_pos (lipids_index INTEGER, adduct TEXT, precursor_mz REAL);",
    "CREATE TABLE spectra_neg (lipids_index INTEGER, adduct TEXT, precursor_mz REAL);",
    "INSERT INTO lipids VALUES",
    "(1,'LPC 18:2','A',500,500), (2,'LPC 18:2','B',500,500),",
    "(3,'LPC 18:2','C',500.0000000000001,500),",
    "(4,'PC 16:0/18:2(9,12)','D',760,760),",
    "(5,'SM 18:1/16:0','E',700,700),",
    "(6,'PC 16:0/18:2(9,12);O','F',776,776),",
    "(7,'PC 16:0/18:1','G',NULL,NULL),",
    "(8,'Cer_NP 18:0;O3/16:1(9)','H',800,800);",
    "INSERT INTO spectra_pos VALUES",
    "(1,'[M+H]+',501), (1,'[M+H]+',501), (1,'[M+Na]+',523),",
    "(2,'[M+H]+',501), (3,'[M+H]+',501), (4,'[M+H]+',761),",
    "(5,'[M+H]+',701), (6,'[M+H]+',777), (7,'[M+H]+',NULL),",
    "(8,'[M+H]+',801);"
  ))
  stopifnot(setup == 0L)

  ns <- asNamespace("OptiLCMS")
  internal <- function(name) get(name, envir = ns)
  first_name <- internal(".lipid_candidate_hypotheses")("LPC 18:2", "EID")[[1L]]
  first_spectrum <- internal("generate_eid_lipid_spectrum")(
    list(Name = first_name, Mass = 500), "[M+H]+")
  cache <- internal("lipid_cache_open_cpp")(
    eid_db, "EID", internal(".lipid_spectra_generator_fingerprint")(), TRUE)
  internal("lipid_cache_write_cpp")(cache, "LPC 18:2", 500, "[M+H]+",
    first_name, list(serialize(first_spectrum, NULL, version = 2L)))
  internal("lipid_cache_close_cpp")(cache)

  warnings <- character()
  eid <- withCallingHandlers(
    BuildLipidSpectraDatabase(list("LPC 18:2", "SM 18:1/16:0", "not present"),
      source_db, eid_db, "EID", batch_size = 3L),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  stopifnot(identical(eid$unmatched_names, "not present"),
            eid$counts[["reused_spectra"]] == 1,
            eid$counts[["generated_spectra"]] == 19,
            eid$counts[["reused_inputs"]] == 1,
            any(grepl("not found", warnings)),
            any(grepl("unsupported_names", warnings)),
            any(grepl("unsupported_adducts", warnings)))

  all_eid <- ReadPrecomputedLipidSpectra(eid_db, "LPC 18:2", limit = 100L)
  stopifnot(identical(all_eid$collision_type, "EID"),
            is.null(all_eid$next_offset), nrow(all_eid$spectra) == 20L,
            length(unique(all_eid$spectra$NeutralMass)) == 2L)
  for (i in seq_len(nrow(all_eid$spectra))) {
    row <- all_eid$spectra[i, ]
    expected <- internal("generate_eid_lipid_spectrum")(
      list(Name = row$Name, Mass = row$NeutralMass), row$Adduct)
    stopifnot(identical(row$Spectrum[[1]], expected))
  }
  page1 <- ReadPrecomputedLipidSpectra(eid_db, "LPC 18:2", limit = 3L)
  page2 <- ReadPrecomputedLipidSpectra(eid_db, "LPC 18:2", limit = 3L,
                                       offset = page1$next_offset)
  stopifnot(identical(page1$spectra, all_eid$spectra[1:3, ]),
            identical(page2$spectra$Name, all_eid$spectra$Name[4:6]))
  selected <- ReadPrecomputedLipidSpectra(eid_db, "LPC 18:2",
    hypothesis = first_name, neutral_mass = 500, adduct = "[M+H]+")
  stopifnot(nrow(selected$spectra) == 1L,
            identical(selected$spectra$Spectrum[[1]], first_spectrum))
  resumed <- suppressWarnings(BuildLipidSpectraDatabase(
    "LPC 18:2", source_db, eid_db, "EID"))
  stopifnot(resumed$counts[["generated_spectra"]] == 0,
            resumed$counts[["unsupported_adducts"]] > 0,
            identical(all_eid, ReadPrecomputedLipidSpectra(eid_db, "LPC 18:2", limit = 100L)))

  oad <- suppressWarnings(BuildLipidSpectraDatabase(
    c("LPC 18:2", "PC 16:0/18:2(9,12)"), source_db, oad_db, "OAD"))
  positioned <- ReadPrecomputedLipidSpectra(oad_db, "PC 16:0/18:2(9,12)")
  stopifnot(oad$counts[["generated_spectra"]] == 11,
            identical(positioned$collision_type, "OAD"),
            identical(positioned$spectra$Name, "PC 16:0/18:2(9,12)"),
            identical(positioned$spectra$Spectrum[[1]],
              internal("generate_oad_lipid_spectrum")(
                list(Name = "PC 16:0/18:2(9,12)", Mass = 760), "[M+H]+")))
  suppressWarnings(BuildLipidSpectraDatabase("Cer_NP 18:0;O3/16:1(9)",
                                             source_db, oad_db, "OAD"))
  experimental <- ReadPrecomputedLipidSpectra(oad_db, "Cer_NP 18:0;O3/16:1(9)")
  stopifnot(nrow(experimental$spectra) == 1L,
            isTRUE(experimental$spectra$Spectrum[[1]]$ExperimentalOAD))
  oxidation <- suppressWarnings(BuildLipidSpectraDatabase(
    "PC 16:0/18:2(9,12);O", source_db, eid_db, "EID"))
  oxidized_spectra <- ReadPrecomputedLipidSpectra(eid_db, "PC 16:0/18:2(9,12);O")
  stopifnot("PC 16:0/18:2(9,12);O" %in% oxidized_spectra$spectra$Name,
            nrow(oxidized_spectra$spectra) > 1L)
  all_source <- suppressWarnings(BuildLipidSpectraDatabase(NULL, source_db, eid_db, "EID"))
  stopifnot(all_source$counts[["source_records"]] == 8,
            all_source$counts[["missing_mass"]] == 1)

  stopifnot(inherits(try(BuildLipidSpectraDatabase("LPC 18:2", source_db, eid_db, "OAD"),
                         silent = TRUE), "try-error"))
  stopifnot(inherits(try(BuildLipidSpectraDatabase("LPC 18:2", source_db, source_db, "EID"),
                         silent = TRUE), "try-error"))
  stopifnot(inherits(try(BuildLipidSpectraDatabase(list(), source_db, eid_db, "EID"),
                         silent = TRUE), "try-error"),
            inherits(try(BuildLipidSpectraDatabase(list("LPC 18:2", 7), source_db, eid_db, "EID"),
                         silent = TRUE), "try-error"))
  stopifnot(inherits(try(ReadPrecomputedLipidSpectra(eid_db, "LPC 18:2", limit = 0),
                         silent = TRUE), "try-error"))
  stopifnot(system2(sqlite_cli, shQuote(invalid_db),
                    input = "CREATE TABLE unrelated (value TEXT);") == 0L)
  stopifnot(inherits(try(BuildLipidSpectraDatabase("LPC 18:2", source_db, invalid_db, "EID"),
                         silent = TRUE), "try-error"))
  stopifnot(system2(sqlite_cli, shQuote(eid_db),
                    input = "UPDATE lipid_cache_meta SET value='stale' WHERE key='fingerprint';") == 0L,
            inherits(try(BuildLipidSpectraDatabase("LPC 18:2", source_db, eid_db, "EID"),
                         silent = TRUE), "try-error"))
  unlink(c(source_db, eid_db, oad_db, invalid_db))
  message("Precomputed lipid reference database checks passed")
}
