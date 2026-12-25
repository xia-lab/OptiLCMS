library(OptiLCMS)
db <- tempfile(fileext = ".msp")
writeLines(c("Name: Test", "RI: 1100", "Num Peaks: 3", "70 30", "85 60", "110 90"), db)
m <- new("mSet")
m@params$asari <- list(workflow = "GC")
m@peakfilling$asari <- list(features = data.frame(id_number = paste0("F",1:3),
    mz = c(70,85,110), rt = 60, peak_area = c(120,240,360), RI = 1100,
    cSelectivity = 1, goodness_fitting = 1, snr = 10, detection_counts = 3),
    area = outer(1:3,1:3, "*"))
rownames(m@peakfilling$asari$area) <- as.character(1:3)
colnames(m@peakfilling$asari$area) <- LETTERS[1:3]
a <- PerformAsariGCPeakAnnotation(m, db, list(quant_ion = "base"))@peakAnnotation$asari
sql <- ConvertAsariGCMSPToSQLite(db, tempfile(fileext = ".sqlite"))
copy <- PerformAsariGCPeakAnnotation(m, sql, list(quant_ion = "base"))@peakAnnotation$asari
stopifnot(identical(a$matches, copy$matches), identical(a$spectra, copy$spectra),
          inherits(try(ConvertAsariGCMSPToSQLite(db, sql), silent = TRUE), "try-error"))
stopifnot(nrow(a$matches) == 3, a$empCpds$quant_ion == "F3",
          a$empCpds$score_cosine == 1, a$empCpds$score_entropy == 1,
          a$spectra[[1]]$sample == "C")
m@peakfilling$asari$features$RI <- 1130
empty <- PerformAsariGCPeakAnnotation(m, db)@peakAnnotation$asari
stopifnot(!nrow(empty$matches), !nrow(empty$empCpds))
m@peakfilling$asari$features$RI <- NULL
stopifnot(inherits(try(PerformAsariGCPeakAnnotation(m, db), silent = TRUE), "try-error"))
folder <- Sys.getenv("ASARI_GC_DIR")
ref <- Sys.getenv("ASARI_GC_ANNOTATION")
if (nzchar(folder) && nzchar(ref)) {
    db <- file.path(folder, "CUIMC_GCHRMS_Database_251217.msp")
    k <- file.path(folder, "KovatsIndex_alkanestandards_cuimc.tsv")
    profile <- PerformAsariGCPeakProfiling(folder)
    a <- PerformAsariGCPeakAnnotation(profile, db, kovats = k,
        output_prefix = tempfile())@peakAnnotation$asari
    sql <- ConvertAsariGCMSPToSQLite(db, tempfile(fileext = ".sqlite"))
    z <- PerformAsariGCPeakAnnotation(profile, sql, kovats = k)@peakAnnotation$asari
    stopifnot(identical(a$matches, z$matches), identical(a$empCpds, z$empCpds),
              identical(a$spectra, z$spectra))
    stopifnot(all(file.exists(a$files)), a$entries == 1869L, a$candidates == 172L)
    for (i in 1:2) {
        expected <- read.delim(file.path(ref, c("Features_gc1.tsv","empCpds_gc1.tsv")[i]),
                               check.names = FALSE, quote = "")
        if (i == 2) for (key in c("has_basepeak","has_molecular_ion"))
            expected[[key]] <- as.logical(expected[[key]])
        stopifnot(isTRUE(all.equal(a[[i]], expected)))
    }
}
if (nzchar(folder) && nzchar(ref)) {
    expected <- jsonlite::read_json(file.path(ref, "Annotated_pseudospectra_gc1.json"))
    actual <- jsonlite::read_json(a$files[3])
    stopifnot(isTRUE(all.equal(actual$list_of_empCpds, expected$list_of_empCpds, tolerance = 1e-6)),
              identical(trimws(paste(readLines(a$files[4]), collapse = "\n")),
                        trimws(paste(readLines(file.path(ref, "Annotated_pseudospectra_gc1.msp"),
                                              warn = FALSE), collapse = "\n"))))
}
