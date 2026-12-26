library(OptiLCMS)

# Repeated scans with a narrow spike. DIMS retains its maximum without
# integrating the trace or requiring a Gaussian elution profile.
signal <- c(2000, 3000, 250000, 3000, 3000, 4000, 2000, 5000)
scans <- lapply(signal, function(y) cbind(c(100, 150), c(y, 10)))
tracks <- OptiLCMS:::asariTracks(scans, 5, 1000, 100000, 6L)
stopifnot(identical(as.numeric(tracks$height), max(signal)),
          inherits(try(PerformAsariDIMSPeakProfiling(NULL, list(rt_align_on = TRUE)),
                       silent = TRUE), "try-error"))

# Missing scans are absent from the sparse trace. Check both median parities,
# trimming boundaries, repeated values and fractional means.
values <- list(signal, c(signal, 3001), c(signal, 3001, 900000), 1:21, 12.5)
traces <- lapply(values, function(y) cbind(seq_along(y)*2, y))
methods <- list(mean = mean, median = stats::median, sum = sum,
                trimmed_mean = function(x) mean(x, trim = 0.1))
for (method in names(methods)) {
    expected <- vapply(values, methods[[method]], numeric(1))
    stopifnot(isTRUE(all.equal(OptiLCMS:::asariDimsIntensity(traces, method), expected)))
}
stopifnot(inherits(try(PerformAsariDIMSPeakProfiling(NULL, intensity_method = "unknown"),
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
    for (method in names(methods)) {
        result <- PerformAsariDIMSPeakProfiling(m, intensity_method = method)
        x <- result@peakfilling$asari$area
        stopifnot(identical(result@params$asari$intensity_method, method),
                  identical(dimnames(x), dimnames(b$area)), all(is.finite(x)),
                  all((x == 0) == (b$area == 0)))
        if (method == "sum") stopifnot(all(x >= b$area - 0.5))
        else stopifnot(all(x <= b$area + 0.5))
    }
}
