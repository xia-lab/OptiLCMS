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

# A single pass and a cycling segmented DIMS acquisition. Both overlap ions
# should have twice as many observations as the other ions.
windows <- rbind(c(50, 200), c(190, 300), c(285, 600))
metadata <- data.frame(scanWindowLowerLimit = windows[,1], scanWindowUpperLimit = windows[,2])
stopifnot(all(OptiLCMS:::.asari_dims_windows("auto", metadata, 1:3) == windows),
          is.null(OptiLCMS:::.asari_dims_windows("full", metadata, 1:3)))
for (cycles in c(1L, 6L)) {
    scans <- lapply(seq_len(3L * cycles), function(i) {
        mz <- list(c(100, 195), c(195, 250, 290), c(290, 450))[[1+(i-1)%%3]]
        cbind(mz, 200000 + (i-1)*10000)
    })
    w <- OptiLCMS:::.asari_dims_windows(windows, NULL, seq_along(scans))
    t1 <- OptiLCMS:::asariTracks(scans, 5, 1000, 100000, 6L, w, TRUE)
    stopifnot(identical(t1$mz, c(100, 195, 250, 290, 450)),
              all(vapply(t1$trace, nrow, integer(1)) == cycles*c(1,2,1,2,1)),
              all(OptiLCMS:::asariDimsIntensity(t1$trace, "mean") ==
                  c(200000,205000,210000,215000,220000) + (cycles-1)*15000))
    strict <- OptiLCMS:::asariTracks(scans, 5, 1000, 100000, 2L, w, FALSE)
    if (cycles == 1L) stopifnot(identical(strict$mz, c(195,290)))
}

# mzXML conversions may expose observed extrema as both sets of limits.
extrema <- function(lo, hi) data.frame(lowMZ = lo, highMZ = hi,
    scanWindowLowerLimit = lo, scanWindowUpperLimit = hi)
segmented <- extrema(c(70.06, 292, 417, 560, 631, 757, 1007, 1386),
                     c(295, 421, 564, 635, 761, 1011, 1390, 2499))
inferred <- OptiLCMS:::.asari_dims_windows("auto", segmented, 1:8)
full <- extrema(c(50.01, 50.05, 51.22), c(218, 499, 282))
stopifnot(is.matrix(inferred), nrow(inferred) == 8L,
          all(inferred[,1] <= segmented$lowMZ), all(inferred[,2] >= segmented$highMZ),
          is.null(OptiLCMS:::.asari_dims_windows("auto", full, 1:3)))

# Broad, repeating bands can overlap most of the lower window. The same
# upper-edge variation alone is insufficient to infer two acquisitions.
wide <- extrema(c(71, 167, 70, 168), c(1000, 2400, 990, 2450))
drifting <- extrema(c(71, 70, 70, 72), wide$highMZ)
auto <- OptiLCMS:::.asari_dims_windows("auto", wide, 1:4, 0.5)
stopifnot(is.matrix(auto), all(auto[c(2, 4), 1] == 583.5),
          all(auto[c(1, 3), 2] < 583.5),
          is.null(OptiLCMS:::.asari_dims_windows("auto", drifting, 1:4, 0.5)))

# Distinct windows own disjoint parts of the overlap, even in reverse scan
# order. At 202.5 the higher-mass window wins regardless of intensity.
bands <- rbind(c(100,205), c(200,300))
masses <- c(200, 201, 202.5, 204, 205)
scans <- list(cbind(masses, c(200000,300000,900000,900000,900000)),
              cbind(masses, c(800000,800000,400000,500000,600000)))
split_tracks <- function(fraction, idx = 1:2) {
    w <- OptiLCMS:::.asari_dims_windows(bands[idx,,drop=FALSE], NULL, idx, fraction)
    OptiLCMS:::asariTracks(scans[idx], 5, 1000, 100000, 6L, w, TRUE)
}
mid <- split_tracks(0.5)
stopifnot(identical(mid$mz, masses),
          identical(mid$height, c(200000,300000,400000,500000,600000)),
          identical(split_tracks(0.5, 2:1)$height, mid$height),
          identical(split_tracks(1)$height, scans[[1]][,2]),
          identical(split_tracks(0)$height, scans[[2]][,2]),
          identical(split_tracks(0.1)$height, c(200000,800000,400000,500000,600000)),
          all(vapply(mid$trace, nrow, integer(1)) == 1L),
          all(vapply(split_tracks(0.5, c(1,2,1,2))$trace, nrow, integer(1)) == 2L),
          all(vapply(split_tracks(NULL)$trace, nrow, integer(1)) == 2L))
for (invalid in list(-1, 1.1, NA_real_, "unknown", c(0, 1)))
    stopifnot(inherits(try(PerformAsariDIMSPeakProfiling(NULL, overlap_method = invalid),
                           silent = TRUE), "try-error"))
# Inferred limits retain the exact midpoint even with outer-edge padding.
bounds <- OptiLCMS:::.asari_dims_windows("auto", extrema(bands[,1],bands[,2]), 1:2, 0.5)
stopifnot(bounds[1,2] < 202.5, bounds[2,1] == 202.5)
