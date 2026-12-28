library(OptiLCMS)

# Big-endian float pairs. MS1 has m/z 90, 100, 101.003 and 120.
# Scans 3 and 4 select 100. Scan 4 has the higher fragment TIC.
make_dda <- function(polarity = "+", precursor = 100, ms2 = TRUE, survey = TRUE,
                     intensity = NULL) {
    path <- tempfile(fileext = ".mzXML")
    scan <- function(i, level, values) {
        paste0('<scan num="', i, '" msLevel="', level, '" peaksCount="',
               if (level == 1) 4 else 2, '" polarity="', polarity,
               '" centroided="1" retentionTime="PT', i, 'S">',
               if (level == 2) paste0('<precursorMz', if (survey) ' precursorScanNum="2"',
                                       if (!is.null(intensity)) paste0(' precursorIntensity="', intensity, '"'), '>',
                                       precursor, '</precursorMz>'),
               '<peaks precision="32" byteOrder="network" pairOrder="m/z-int">',
               values, '</peaks></scan>')
    }
    ms1 <- "QrQAAEhDUABCyAAASXQkAELKAYlGHEAAQvAAAEhDUAA="
    writeLines(c('<?xml version="1.0" encoding="UTF-8"?>',
                 '<mzXML xmlns="http://sashimi.sourceforge.net/schema_revision/mzXML_3.2">',
                 paste0('<msRun scanCount="', 2 * (survey + ms2), '">'),
                 if (survey) c(scan(1, 1, ms1), scan(2, 1, ms1)),
                 if (ms2) scan(3, 2, "QkgAAEHwAABCjAAAQSAAAA=="),
                 if (ms2) scan(4, 2, "QkgAAELIAABClgAAQkgAAA=="),
                 '</msRun></mzXML>'), path)
    path
}
files <- c(make_dda(), make_dda())
ms1 <- PerformInfusionImport(files)
profile <- PerformDIMSPeakProfiling(ms1, method = "KDE", noise = 100)
stopifnot(!length(ms1@MSnData), !length(profile@MSnData),
          identical(ms1@rawfiles, normalizePath(files)),
          all(MSnbase::msLevel(ms1@rawOnDisk) == 1L),
          identical(profile@peakfilling$FeatureGroupTable$mzmed,
                    profile@peakfilling$peak_matrix$mzmed))
asari <- PerformAsariDIMSPeakProfiling(files, Params = list(min_timepoints = 1))

# Independent MS1 targets have no DDA sample columns. Preserve the target
# row IDs and use mzmed even when the observed min/max are asymmetric.
targets <- data.frame(mzmed = c(150, 100, 80), mzmin = c(150, 99, 80),
                      mzmax = c(150, 100, 80), unrelated = NA_real_,
                      row.names = c("z", "a", "b"))
unpaired <- PerformDIMSnImport(filesPath = files, targetFeatures = targets)
stopifnot(unpaired@MSnData$dims_dda$independent,
          identical(rownames(unpaired@MSnData$peak_mtx), rownames(targets)),
          identical(unpaired@MSnData$dims_dda$selections$feature, c(2L, 2L)),
          identical(lengths(unpaired@MSnData$dims_dda$scans), c(2L, 2L)))
one_file <- PerformDIMSnImport(ms2_files = files[1], targetFeatures = asari@peakfilling$FeatureGroupTable)
stopifnot(identical(one_file@MSnData$dims_dda$selections$feature, 2L))
single <- PerformDIMSnImport(filesPath = make_dda(survey = FALSE),
                             targetFeatures = matrix(c(99.999, 100.001, 0, 0), nrow = 1L))
stopifnot(identical(lengths(single@MSnData$dims_dda$scans), 0L),
          single@MSnData$peak_mtx[1, 1] == 100)
for (invalid_target in list(numeric(), c(100, NA_real_), c(0, 100), "100",
                            data.frame(mzmin = 101, mzmax = 100),
                            data.frame(a = 100, b = 200)))
    stopifnot(inherits(try(PerformDIMSnImport(filesPath = files, targetFeatures = invalid_target),
                           silent = TRUE), "try-error"))
stopifnot(inherits(try(PerformDIMSnImport(filesPath = files), silent = TRUE), "try-error"),
          inherits(try(PerformDIMSnImport(targetFeatures = targets), silent = TRUE), "try-error"),
          inherits(try(PerformDIMSnImport(ms2_files = files, filesPath = files,
                                         targetFeatures = targets), silent = TRUE), "try-error"))

# Do not give an absent feature, or a feature in another sample, an MS2 scan.
match_dda <- OptiLCMS:::.dims_dda_match
stopifnot(identical(match_dda(c(100, 100.00028, 130, NA), c(100, 100.0003),
                             c(1, 1), 5), c(1L, 2L, NA_integer_, NA_integer_)),
          is.na(match_dda(100, c(100, 120), c(NA, 3), 5)))
prepare <- function(x, paths = NULL) {
    imported <- PerformDIMSnImport(x, ms2_files = paths)
    corrected <- PerformDIMSnBlankSubtraction(imported)
    PerformSpectrumConsenus(corrected, ppm2 = 15)
}
partial <- profile
partial@peakfilling$peak_matrix[2, 4] <- NA_real_
one <- prepare(partial)@MSnResults
stopifnot(identical(one$dims_dda$selections$sample, 2L),
          identical(one$dims_dda$selections$scan, 4L))
legacy <- new("mSet")
legacy@MSnData <- list(fileNames = basename(files),
                       scan_ms1 = PerformDIMSnImport(profile)@MSnData$dims_dda$scans,
                       peak_matrix = profile@peakfilling$peak_matrix)
stopifnot(identical(prepare(legacy, files)@MSnResults$Concensus_spec,
                    prepare(profile)@MSnResults$Concensus_spec))
shifted <- asari
shifted@peakfilling$asari$mass_shift_ppm[] <- 10
explicit <- PerformDIMSnImport(shifted, filesPath = files, targetFeatures = c(100, 120))
stopifnot(identical(explicit@MSnData$dims_dda$selections$feature, c(1L, 1L)),
          identical(explicit@peakfilling, shifted@peakfilling))
paired <- c(make_dda(precursor = 100.001), make_dda(precursor = 100.001))
stopifnot(identical(prepare(shifted, paired)@MSnResults$Concensus_spec[[1]], 1L))
invalid <- list(c(make_dda("-"), files[2]), c(make_dda(ms2 = FALSE), make_dda(ms2 = FALSE)),
                c(make_dda(precursor = 101), make_dda(precursor = 101)), files[1])
for (paths in invalid)
    stopifnot(inherits(try(PerformDIMSnImport(profile, paths), silent = TRUE), "try-error"))

# Only the same precursor and fragment contribute. With no blank MS2
# coverage of the precursor, keep the sample unchanged.
imported <- PerformDIMSnImport(profile, blank_files = make_dda(precursor = 120))
no_match <- PerformDIMSnBlankSubtraction(imported)
stopifnot(length(no_match@MSnResults$dims_dda$spectra) == 2L,
          identical(no_match@MSnResults$dims_dda$spectra[[1]],
                    imported@MSnData$dims_dda$spectra[[1]]))
grouped <- profile
grouped@peakfilling$infusion_groups <- c("sample", "BLANK")
imported <- PerformDIMSnImport(grouped)
stopifnot(identical(imported@MSnData$dims_dda$blanks, 2L))
imported@MSnData$dims_dda$spectra[[2]] <- cbind(c(50.0005, 75, 80), c(30, 60, 20))
corrected <- PerformDIMSnBlankSubtraction(imported)
one_peak <- corrected@MSnResults$dims_dda$spectra[[1]]
stopifnot(nrow(one_peak) == 1, one_peak[1,1] == 50, one_peak[1,2] == 70,
          identical(PerformDIMSnBlankSubtraction(corrected), corrected),
          identical(PerformDIMSnBlankSubtraction(imported, basename(files[2])), corrected),
          length(PerformDIMSnBlankSubtraction(imported, integer(0))@MSnResults$dims_dda$spectra) == 2L,
          inherits(try(PerformSpectrumConsenus(imported), silent = TRUE), "try-error"))
reprofiled <- PerformDIMSPeakProfiling(PerformSpectrumConsenus(corrected), "KDE", noise = 100)
stopifnot(!length(reprofiled@MSnData), is.null(reprofiled@MSnResults$Concensus_spec))
multiple <- OptiLCMS:::.dims_subtract_fragments(cbind(50, 100),
    list(cbind(50, 10), cbind(50, 30), cbind(50, 1000)), 15, 1)
stopifnot(multiple[1,2] == 70)

# Frequency uses every blank file in the denominator. Only the shared
# precursor is removed, including exactly at the configured threshold.
batch <- PerformDIMSnImport(ms2_files = c(make_dda(intensity = 300),
                                          make_dda(intensity = 250),
                                          make_dda(precursor = 120)),
                           blank_files = c(make_dda(intensity = 90), make_dda(intensity = 110),
                                           make_dda(precursor = 95), make_dda(precursor = 95)),
                           targetFeatures = c(120, 100))
batch@MSnData$dims_dda$spectra[[4]] <- batch@MSnData$dims_dda$spectra[[5]] <-
    cbind(c(50, 75), c(30, 60))
filter_batch <- function(method, ...) {
    PerformDIMSnBlankSubtraction(batch, method = method, ...)@MSnResults$dims_dda
}
passed <- filter_batch("none")
removed <- filter_batch("precursor")
hybrid <- filter_batch("hybrid", blank_fraction = 0.75)
ratio <- filter_batch("ratio")
stopifnot(identical(passed$spectra, batch@MSnData$dims_dda$spectra[1:3]),
          identical(passed$blanks, 4:7),
          identical(removed$summary$blank_fraction, c(0.5, 0.5, 0)),
          identical(removed$selections$sample, 3L),
          identical(removed$spectra, filter_batch("hybrid")$spectra),
          identical(removed$spectra, filter_batch("precursor", blank_fraction = 0)$spectra),
          identical(passed$spectra, filter_batch("precursor", blank_fraction = 1)$spectra),
          identical(hybrid$spectra, filter_batch("fragment")$spectra),
          identical(hybrid$summary$fragments_after, c(1L, 1L, 2L)),
          hybrid$spectra[[1]][1,2] == 70,
          identical(ratio$summary$ratio, c(3, 2.5, NA_real_)),
          identical(ratio$selections$sample, c(1L, 3L)),
          identical(ratio$spectra, passed$spectra[c(1, 3)]),
          identical(ratio$intensity_source, "DDA precursor"),
          identical(passed$spectra, filter_batch("ratio", sample_blank_ratio = 2)$spectra))

# Paired ratios use profiled precursor abundances even if the blank DDA
# scan selected another feature. Changing methods always starts from raw.
paired_ms1 <- grouped
paired_ms1@peakfilling$peak_matrix[2, 4:5] <- c(30, 10)
paired_imp <- PerformDIMSnImport(paired_ms1, c(files[1], make_dda(precursor = 120)))
paired_ratio <- PerformDIMSnBlankSubtraction(paired_imp, method = "ratio")
stopifnot(paired_ratio@MSnResults$dims_dda$summary$ratio == 3,
          paired_ratio@MSnResults$dims_dda$summary$blank_count == 0,
          identical(paired_ratio@peakfilling, paired_ms1@peakfilling),
          identical(PerformDIMSnBlankSubtraction(imported, method = "fragment"), corrected))
empty <- suppressWarnings(PerformDIMSnBlankSubtraction(corrected, method = "precursor"))
stopifnot(!length(empty@MSnResults$dims_dda$spectra),
          empty@MSnResults$dims_dda$summary$decision == "precursor",
          inherits(try(PerformSpectrumConsenus(empty), silent = TRUE), "try-error"),
          identical(PerformDIMSnBlankSubtraction(empty), corrected),
          identical(empty@MSnData, imported@MSnData),
          inherits(try(PerformDIMSnBlankSubtraction(unpaired, blanks = 2, method = "ratio"),
                       silent = TRUE), "try-error"))
for (method in c("none", "fragment", "precursor", "hybrid", "ratio"))
    stopifnot(identical(PerformDIMSnBlankSubtraction(unpaired, method = method)@MSnResults$dims_dda$spectra,
                        unpaired@MSnData$dims_dda$spectra))
for (args in list(list(method = "unknown"), list(blank_fraction = -1), list(blank_fraction = 1.1),
                  list(sample_blank_ratio = 0), list(sample_blank_ratio = NA_real_)))
    stopifnot(inherits(try(do.call(PerformDIMSnBlankSubtraction, c(list(batch), args)),
                           silent = TRUE), "try-error"))

for (stage in list(profile, imported, corrected))
    stopifnot(grepl("PerformSpectrumConsenus", try(PerformDBSearchingBatch(stage), silent = TRUE)))

if (nzchar(Sys.which("sqlite3"))) {
    db <- tempfile(fileext = ".sqlite")
    sql <- c("CREATE TABLE GNPS_PosDB (ID INTEGER, PrecursorMZ REAL, Formula TEXT, RetentionTime REAL, MS2Peaks TEXT);",
             "INSERT INTO GNPS_PosDB VALUES (41,100,'C4H4O3',60,'50'||char(9)||'100'||char(10)||'75'||char(9)||'50'||char(10));",
             "INSERT INTO GNPS_PosDB SELECT 42,100.0008,Formula,RetentionTime,MS2Peaks FROM GNPS_PosDB;",
             "CREATE TABLE GNPS_NegDB AS SELECT 43 AS ID,PrecursorMZ,Formula,RetentionTime,MS2Peaks FROM GNPS_PosDB WHERE ID=41;")
    stopifnot(system2("sqlite3", shQuote(db), input = sql) == 0L)
    search <- function(x, ...) PerformDBSearchingBatch(x, database_path = db,
                                                       databaseOptions = "gnps", ...)
    ms2_only <- search(PerformSpectrumConsenus(PerformDIMSnBlankSubtraction(single)))
    stopifnot(identical(ms2_only@MSnResults$DBMatchRes[[1]]$IDs, 41L),
              is.finite(ms2_only@MSnResults$DBMatchRes[[1]]$Scores[[1]]))
    neg <- PerformDIMSPeakProfiling(PerformInfusionImport(make_dda("-")), "KDE")
    stopifnot(identical(search(prepare(neg))@MSnResults$DBMatchRes[[1]]$IDs, 43L))

    # R expands "~" in file.exists(), but SQLite needs the resolved path.
    # Use a temporary home so the fixture never writes to the user's home.
    local({
        home <- Sys.getenv("HOME", unset = NA_character_)
        on.exit(if (is.na(home)) Sys.unsetenv("HOME") else Sys.setenv(HOME = home))
        Sys.setenv(HOME = dirname(db))
        short <- file.path("~", basename(db))
        if (file.exists(short)) {
            z <- PerformDBSearchingBatch(prepare(profile), database_path = short,
                                         databaseOptions = "gnps", enableNL = TRUE,
                                         NLdatabase_path = short)
            stopifnot(identical(z@MSnData$database_path, normalizePath(db)),
                      identical(z@MSnResults$DBMatchRes[[1]]$IDs, 41L))
        }
    })

    # A database can disappear between validation and a worker opening it.
    # The native search must stop without creating a replacement.
    ready <- prepare(profile)
    missing_db <- tempfile(fileext = ".sqlite")
    failure <- tryCatch(OptiLCMS:::SpectraSearching(
        ready@MSnResults$Concensus_spec, 0L, ready@MSnData$peak_mtx,
        5, 15, 0, list(), list(), 1L, database_path = missing_db),
        error = conditionMessage)
    stopifnot(is.character(failure), grepl("Cannot open SQLite database", failure),
              !file.exists(missing_db))

    # A failed query must not be reported as a successful zero-hit search.
    invalid_db <- tempfile(fileext = ".sqlite")
    writeLines("not a SQLite database", invalid_db)
    output <- capture.output(failure <- tryCatch(
        PerformDBSearchingBatch(ready, database_path = invalid_db),
        error = conditionMessage))
    stopifnot(is.character(failure), grepl("SQLite query failed", failure),
              !any(grepl("finished successfully", output)))
    no_hits <- ready
    no_hits@MSnData$peak_mtx[, 1:2] <- 300
    stopifnot(!length(search(no_hits)@MSnResults$DBMatchRes[[1]]$IDs))

    # No stage after import needs the raw files, including repeat searches.
    objects <- c(lapply(list(profile, asari), PerformDIMSnImport), list(unpaired))
    stopifnot(all(file.rename(files, paste0(files, ".offline"))))
    for (x in objects) {
        x <- PerformSpectrumConsenus(PerformDIMSnBlankSubtraction(x))
        z <- search(x)
        y <- z@MSnResults
        stopifnot(identical(y$Concensus_spec[[1]], 1L),
                  identical(y$DBMatchRes[[1]]$IDs, 41L),
                  is.finite(y$DBMatchRes[[1]]$Scores[[1]]),
                  identical(y$dims_dda$selections$scan, c(4L, 4L)),
                  is.null(z@MSnData$peak_matrix),
                  identical(z@peakfilling, x@peakfilling),
                  identical(search(z, ppm1 = 10)@MSnResults$DBMatchRes[[1]]$IDs, c(41L, 42L)),
                  is.null(PerformDIMSnBlankSubtraction(z)@MSnResults$Concensus_spec),
                  is.null(PerformSpectrumConsenus(z)@MSnResults$DBMatchRes))
    }

    # Exercise the original consensus route for LC-DDA and LC-DIA using
    # nonzero feature indices and a DIA window wider than the search tolerance.
    for (mode in c("DDA", "DIA")) {
        x <- new("mSet")
        peaks <- if (mode == "DDA") cbind(c(90,100), c(90,100), 0, 10) else
            lapply(c(90,100), function(m) c(m, m-.1, m+.1, 5, 0, 10, 1))
        x@MSnData <- list(peak_mtx = peaks, acquisitionMode = mode, ion_mode = 1L,
                          scan_ms1 = legacy@MSnData$scan_ms1,
                          scanrts_ms1 = list(c(1, 2), c(1, 2)))
        x@MSnResults$DecRes <- list(list(one$Concensus_spec[[2]], list(0L), 1L))
        x <- PerformSpectrumConsenus(x, ppm2 = 15, user_dbCorrection = FALSE)
        result <- search(x)@MSnResults
        stopifnot(identical(x@MSnResults$Concensus_spec, result$Concensus_spec),
                  is.null(result$dims_dda), identical(result$DBMatchRes[[1]]$IDs, 41L))
    }
}
