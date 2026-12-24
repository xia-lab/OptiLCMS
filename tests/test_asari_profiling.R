library(OptiLCMS)

p <- OptiLCMS:::.asari_params(list(ppm = 5))
custom <- OptiLCMS:::.asari_params(list(min_peak_height = 20000))
stopifnot(p$mz_tolerance_ppm == 5, p$cal_min_peak_height == 1e6,
          custom$cal_min_peak_height == 200000, custom$min_prominence_threshold == 6600,
          inherits(try(OptiLCMS:::.asari_params(list(wlen = -1)), silent = TRUE), "try-error"))

scan <- 1:41
y <- round(2e5 * exp(-0.5 * ((scan - 21)/3)^2))
y[y <= 1000] <- 0
extract <- function(mass, signal) {
    spectra <- lapply(signal, function(v)
        new("Spectrum1", mz = c(mass, mass + 1e-5), intensity = c(v/2, v),
            peaksCount = 2L))
    OptiLCMS:::asariTracks(spectra, 5, 1000, 1e5, 6L)
}
samples <- list(extract(200, y), extract(200.0004, 2*y), extract(300, y))
matrices <- lapply(y, function(v) cbind(c(200, 200.00001), c(v/2, v)))
stopifnot(identical(samples[[1]], OptiLCMS:::asariTracks(matrices, 5, 1000, 1e5, 6L)),
          inherits(try(PerformAsariPeakProfiling(character()), silent = TRUE), "try-error"))
grid <- OptiLCMS:::asariGrid(samples, p)
stopifnot(identical(dim(grid$index), c(3L, 2L)), grid$index[3, 2] == 0)
maps <- rep(list(list(source = scan-1L, reverse = scan-1L)), 3)
out <- OptiLCMS:::asariQuantify(samples, grid$index, maps, 41L, p)
# Reference output from Asari 2.1.22 stats_detect_elution_peaks on float32 y
# and 3*y, with scan numbers converted to one-based indexing.
stopifnot(ncol(out$features) == 2, all(out$features[2, ] == 21),
          all(out$features[3, ] == c(12, 11)), all(out$features[4, ] == c(30, 31)),
          all(out$features[5, ] == c(179, 539)),
          max(abs(out$features[6, ] - c(0.999883770567, 0.999943524818))) < 1e-8,
          all(out$features[7, ] == c(1478707, 4481644)),
          all(out$features[8, ] == 1), all(out$features[9, ] == c(179735, 539206)),
          ncol(out$peaks) == 3, all(out$peaks[7, ] == c(2e5, 2e5, 4e5)))
bounds <- out$features[3:4, 2]
stopifnot(out$peaks[6, 2] == sum(y[bounds[1]:bounds[2]]),
          out$peaks[6, 3] == 2*out$peaks[6, 2],
          length(extract(200, y/10)$mz) == 0)
merged <- OptiLCMS:::.asari_merge(out, c(200, 200.0005), 5)
stopifnot(ncol(merged$features) == 1, all(merged$peaks[1, ] == 1),
          merged$features[7, 1] == sum(out$features[7, ]))

# A systematic 3 ppm error should be corrected relative to the last sample
# (the reference when the numbers of anchor pairs are tied).
mass <- sort(c(100:124 * 2, 100:124 * 2 + 1.003355))
a <- list(mz = mass, height = rep(2e5, 50))
b <- a
b$mz <- mass * 1.000003
grid <- OptiLCMS:::asariGrid(list(b, a), p)
stopifnot(abs(grid$mass_shift_ppm[1] - 3) < 1e-4,
          max(abs(grid$mz - mass)) < 1e-8, grid$reference == 2)
large <- OptiLCMS:::asariGrid(rep(list(a), 11), p)
stopifnot(ncol(large$index) == 50, all(large$index > 0))
fit <- OptiLCMS:::asariLowess(as.numeric(scan), scan+2, 41L, 0.6, 0L)
stopifnot(max(abs(fit - (scan+1))) < 1e-8)

# Optional end-to-end comparison. Point ASARI_REFERENCE_TABLE at the Python
# Feature_table.tsv and ASARI_MZML_DIR at the corresponding raw files.
table_path <- Sys.getenv("ASARI_REFERENCE_TABLE")
raw_dir <- Sys.getenv("ASARI_MZML_DIR")
if (nzchar(table_path) && nzchar(raw_dir)) {
    reference <- read.delim(table_path, check.names = FALSE)
    ids <- names(reference)[seq.int(match("detection_counts", names(reference))+1L, ncol(reference))]
    files <- file.path(raw_dir, paste0(ids, ".mzML"))
    m <- new("mSet")
    m@rawOnDisk <- MSnbase::readMSData(files, mode = "onDisk", msLevel. = 1L)
    profiled <- PerformAsariPeakProfiling(m)
    direct <- PerformAsariPeakProfiling(files)
    stopifnot(validObject(direct), identical(direct@peakfilling, profiled@peakfilling))
    b <- profiled@peakfilling$asari
    u <- b$features
    key <- function(mz, rt, row) paste(round(mz, 4), round(rt, 2), row)
    idx <- match(key(u$mz, u$rt, u$parent_masstrack_id),
                 key(reference$mz, reference$rtime, reference$parent_masstrack_id))
    stopifnot(validObject(profiled), !anyNA(idx), !anyDuplicated(idx),
              length(idx) == nrow(reference), all(u$snr == reference$snr[idx]),
              all(round(u$rtmin, 2) == reference$rtime_left_base[idx]),
              all(round(u$rtmax, 2) == reference$rtime_right_base[idx]),
              all(round(u$goodness_fitting, 2) == reference$goodness_fitting[idx]),
              all(b$area == as.matrix(reference[idx, ids, drop = FALSE])))
}

# Directory input and explicit file lists have distinct ordering semantics.
folder <- tempfile()
dir.create(folder)
paths <- file.path(folder, c("c.mzML", "a.mzML", "b.mzML"))
stopifnot(all(file.create(paths)))
entries <- OptiLCMS:::asariDirectoryEntries(folder)
sorted <- sort(paths)
stopifnot(identical(OptiLCMS:::.asari_sample_order(sorted, "auto"),
                    order(match(basename(sorted), entries))),
          identical(OptiLCMS:::.asari_sample_order(paths, "auto"), 1:3),
          identical(OptiLCMS:::.asari_sample_order(sorted, "input"), 1:3),
          identical(OptiLCMS:::.asari_sample_order(sorted, c(3, 1, 2)), c(3L, 1L, 2L)),
          inherits(try(OptiLCMS:::.asari_sample_order(sorted, c(1, 1, 3)), silent = TRUE), "try-error"))

# Reproduce the reference with alphabetic imports. Quantification and metadata
# must stay in import order even when the reference and matching order change.
if (nzchar(table_path) && nzchar(raw_dir)) {
    sorted <- sort(files)
    m@rawOnDisk <- MSnbase::readMSData(sorted, mode = "onDisk", msLevel. = 1L)
    ordered <- PerformAsariPeakProfiling(m, sample_order = match(files, sorted))
    out <- ordered@peakfilling$asari
    stopifnot(identical(out$features, b$features),
              all(out$area == b$area[, match(sorted, files), drop = FALSE]))
    khipu <- Sys.getenv("ASARI_KHIPU_TABLE")
    if (nzchar(khipu)) {
        actual <- PerformAsariPeakAnnotation(PerformAsariPeakProfiling(m))@peakAnnotation$asari$table
        expected <- read.delim(khipu, quote = "", comment.char = "")
        stopifnot(identical(actual[names(expected)], expected))
    }
}
