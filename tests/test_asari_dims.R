library(OptiLCMS)

# Repeated scans with a narrow spike. DIMS retains its maximum without
# integrating the trace or requiring a Gaussian elution profile.
signal <- c(2000, 3000, 250000, 3000, 3000, 4000, 2000, 5000)
scans <- lapply(signal, function(y) cbind(c(100, 150), c(y, 10)))
tracks <- OptiLCMS:::asariTracks(scans, 5, 1000, 100000, 6L)
stopifnot(identical(as.numeric(tracks$height), max(signal)),
          inherits(try(PerformAsariDIMSPeakProfiling(NULL, list(rt_align_on = TRUE)),
                       silent = TRUE), "try-error"))

folder <- Sys.getenv("ASARI_DIMS_DIR")
table_path <- Sys.getenv("ASARI_DIMS_REFERENCE")
if (nzchar(folder) && nzchar(table_path)) {
    ref <- read.delim(table_path, check.names = FALSE)
    m <- PerformAsariDIMSPeakProfiling(folder)
    b <- m@peakfilling$asari
    f <- b$features
    ids <- tools::file_path_sans_ext(colnames(b$area))
    stopifnot(validObject(m), identical(m@params$asari$workflow, "DIMS"),
              !length(m@peakRTcorrection), !length(m@peakAnnotation),
              identical(f$id_number, ref$id_number),
              all(round(f$mz, 4) == ref$mz), all(f$detection_counts == ref$detection_counts),
              all(f$parent_masstrack_id == ref$parent_masstrack_id),
              all(f$rt == 0), all(f$peak_area == 0),
              all(b$area == as.matrix(ref[ids])),
              identical(PerformAsariDIMSPeakProfiling(m)@peakfilling, m@peakfilling))
}
