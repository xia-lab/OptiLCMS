library(OptiLCMS)

infusion_fixture <- function(scans) {
    x <- methods::new("mSet")
    x@peakfilling$infusion_ms1 <- list(scan_ms1 = scans, fileNames = paste0(seq_along(scans), ".mzML"))
    x
}

blank <- matrix(numeric(), 0L, 2L)
single <- cbind(100, 1000)
doublet <- cbind(c(100.0003, 100.0002, NA), c(500, 700, 300))
x <- infusion_fixture(list(list(single, blank), list(blank), list(doublet)))
groups <- data.frame(file = rev(x@peakfilling$infusion_ms1$fileNames), group = c("B", "A", "A"))
out <- PerformDIMSPeakProfiling(x, "KDE", groups = groups, minScans = 1)
tab <- out@peakfilling$peak_matrix
filtered <- FormatInfusionFeatureTable(out, 1, 2)
stopifnot(!length(out@MSnData), !length(filtered@MSnData),
          identical(filtered@peakfilling$FeatureGroupTable, filtered@peakgrouping[[1]]),
          identical(filtered@peakfilling$FeatureGroupTable$mzmed, filtered@peakfilling$peak_matrix$mzmed),
          identical(rownames(filtered@peakfilling$FeatureGroupTable), rownames(filtered@peakfilling$peak_matrix)),
          filtered@peakfilling$FeatureGroupTable$npeaks == 2L)
# The closest centroid matches the first file. Its same-scan neighbor
# stays in a separate row even though both fall inside the alignment ppm.
stopifnot(identical(dim(tab), c(2L, 6L)), tab[1, 4] == 1000,
          all(is.na(tab[[5L]])), is.na(tab[2, 4]),
          identical(tab[[6L]], c(700, 500)),
          nrow(FormatInfusionFeatureTable(out, 1, 2)@peakfilling$peak_matrix) == 1L,
          nrow(FormatInfusionFeatureTable(out, 1, 3)@peakfilling$peak_matrix) == 0L)

empty <- PerformDIMSPeakProfiling(x, "kde", noise = 2000)
stopifnot(identical(dim(FormatInfusionFeatureTable(empty)@peakfilling$peak_matrix), c(0L, 6L)),
          inherits(try(PerformDIMSPeakProfiling(x, "invalid"), silent = TRUE), "try-error"),
          inherits(try(FormatInfusionFeatureTable(out, 2), silent = TRUE), "try-error"))

# Separate equal-height ions must not act as one another's background.
one <- infusion_fixture(list(list(cbind(c(100, 200, 300), rep(10000, 3)))))
stopifnot(nrow(PerformDIMSPeakProfiling(one, "kde")@peakfilling$peak_matrix) == 3L)

# A replicated doublet inside a single alignment window must remain resolved.
pair <- function(shift) lapply(c(-0.01, 0, 0.01), function(jitter)
    cbind(100 * (1 + (c(0, 6) + shift + jitter) * 1e-6), c(1000, 2000)))
two <- infusion_fixture(list(pair(0), pair(0.2)))
detect <- function(obj, ...) PerformDIMSPeakProfiling(obj, "KDE", ...)@peakfilling
resolved <- detect(two, bandwidth = 1)
protected <- detect(two, bandwidth = 1, valleyRatio = 0)
stopifnot(nrow(resolved$peak_matrix) == 2L,
          identical(resolved$peak_matrix, protected$peak_matrix),
          all(resolved$peak_matrix[[4]] == c(1000, 2000)),
          all(resolved$peak_matrix[[5]] == c(1000, 2000)),
          resolved$infusion_qc[[1]]$centroid_splits == 1L)

# Two replicated modes in disjoint scans require density evidence. Varying
# the bandwidth affects the modes but cannot change the preliminary gap.
trace_fixture <- function(offsets, y = rep(1000, length(offsets))) {
    infusion_fixture(list(Map(function(d, h) cbind(100 * exp(d * 1e-6), h), offsets, y)))
}
modes <- trace_fixture(c(0, 6, 0.01, 6.01, -0.01, 5.99))
split_result <- detect(modes, bandwidth = 1)
wide <- detect(modes, bandwidth = 5)
stopifnot(split_result$infusion_qc[[1]]$splits == 1L,
          nrow(split_result$peak_matrix) == 2L,
          nrow(detect(modes, bandwidth = 1, valleyRatio = 0)$peak_matrix) == 1L,
          nrow(wide$peak_matrix) == 1L,
          wide$infusion_qc[[1]]$gap == split_result$infusion_qc[[1]]$gap)

# With no co-occurrence constraint, intensity weighting should change the
# depth of the density valley even when all centroid positions are fixed.
offsets <- rep(c(0, 3.5), 6)
equal <- detect(trace_fixture(offsets), noise = 100, bandwidth = 1)
unequal <- detect(trace_fixture(offsets, rep(c(1000, 10000), 6)),
                  noise = 100, bandwidth = 1)
stopifnot(equal$infusion_qc[[1]]$splits == 1L,
          unequal$infusion_qc[[1]]$proposed == 0L)

# Unsupported daughters, poorly separated modes and weak daughter scans
# must not destroy a valid parent. Require evidence after S/N filtering.
for (obj in list(trace_fixture(c(0, 4)), trace_fixture(c(0, 0, 3.5, 3.5)),
                 trace_fixture(c(0, 0, 6, 6), c(1000, 1000, 800, 200)))) {
    parent <- detect(obj, noise = 100, bandwidth = 1)
    stopifnot(parent$infusion_qc[[1]]$rejected == 1L,
              nrow(parent$peak_matrix) == 1L,
              identical(parent$peak_matrix,
                        detect(obj, noise = 100, bandwidth = 1, valleyRatio = 0)$peak_matrix))
}

# No summing subthreshold ions, even at identical m/z. Exact duplicate
# records use the strongest measurement and count just once per scan.
weak <- infusion_fixture(list(list(cbind(c(100, 100.0001, 200, 200), 180))))
dup <- infusion_fixture(list(list(cbind(c(100, 100), c(600, 800)))))
stopifnot(!nrow(detect(weak, noise = 100)$peak_matrix),
          identical(detect(dup)$peak_matrix[[4]], 800))
for (n in c(19L, 20L, 21L, 101L)) {
    flat <- infusion_fixture(list(list(cbind(100 + seq_len(n), 1000))))
    stopifnot(nrow(detect(flat)$peak_matrix) == n)
}

# A chain of individually short spacings cannot create an arbitrarily
# wide unsplit feature.
chain <- detect(trace_fixture(c(0, 2, 4, 11, 13)), valleyRatio = 0)
stopifnot(chain$infusion_qc[[1]]$span_splits == 1L,
          nrow(chain$peak_matrix) == 2L,
          all(with(chain$infusion_peaks[[1]], log(mzmax/mzmin)*1e6 <= 10)))

# Single-scan artifacts are rejected and an intensity spike cannot dictate
# the DIMS median. Empty scans count toward the prevalence denominator.
replicates <- infusion_fixture(list(list(rbind(single, c(200, 5000)), blank,
                                        cbind(100, 1200), cbind(100, 50000))))
stopifnot(identical(detect(replicates)$peak_matrix[[4]], 1200),
          nrow(detect(replicates, minScanFraction = 1)$peak_matrix) == 0L)
seg <- infusion_fixture(list(list(single, cbind(300, 600))))
seg@peakfilling$infusion_ms1$scan_windows <- list(rbind(c(50, 150), c(250, 350)))
stopifnot(nrow(detect(seg)$peak_matrix) == 2L,
          nrow(detect(seg, minScans = 2)$peak_matrix) == 0L)

# Combine preserves the previous rule: both scans cover boundary masses.
overlap <- infusion_fixture(list(list(
    cbind(c(100, 200, 210, 225), c(500, 600, 700, 800)),
    cbind(c(200, 225, 300), c(900, 1000, 1100)))))
overlap@peakfilling$infusion_ms1$scan_windows <- list(rbind(c(50, 225), c(200, 500)))
z <- detect(overlap, overlap_method = "combine")$infusion_peaks[[1L]]
stopifnot(identical(z$mz, c(100, 200, 225, 300)),
          identical(z$available, c(1, 2, 2, 1)),
          identical(z$nscans, z$available),
          identical(z$into, c(500, 750, 900, 1100)),
          identical(detect(overlap, minScans = 2, overlap_method = "combine")$peak_matrix$mzmed,
                    c(200, 225)))

# Ownership applies before quantification and uses only the assigned
# scans in the denominator. Explicit minimum support is never relaxed.
z <- detect(overlap)$infusion_peaks[[1L]]
stopifnot(identical(z$mz, c(100, 200, 210, 225, 300)),
          identical(z$into, c(500, 600, 700, 1000, 1100)),
          all(z$available == 1), !nrow(detect(overlap, minScans = 2)$peak_matrix))

bands <- rbind(c(100, 205), c(200, 300))
masses <- c(200, 201, 202.5, 204, 205)
lower <- cbind(masses, c(600, 700, 9000, 9000, 9000))
upper <- cbind(masses, c(8000, 8000, 1000, 1100, 1200))
band_scans <- list(lower, upper)
profile <- function(method = "midpoint", idx = 1:2, cycles = 1L) {
    x <- infusion_fixture(list(rep(band_scans[idx], cycles)))
    PerformDIMSPeakProfiling(x, "KDE", noise = 100, scan_windows = bands[idx,,drop=FALSE],
                             overlap_method = method)
}
mid <- profile()
limits <- mid@params$infusion$effective_windows[[1]]
stopifnot(identical(mid@params$infusion$overlap_method, "midpoint"),
          limits[1,2] < 202.5, limits[2,1] == 202.5,
          identical(mid@peakfilling$peak_matrix[[4]], c(600, 700, 1000, 1100, 1200)),
          identical(profile(idx=2:1)@peakfilling$peak_matrix, mid@peakfilling$peak_matrix),
          identical(profile(0.5)@peakfilling$peak_matrix, mid@peakfilling$peak_matrix),
          identical(profile("lower")@peakfilling$peak_matrix[[4]], lower[,2]),
          identical(profile("upper")@peakfilling$peak_matrix[[4]], upper[,2]),
          identical(profile(1)@peakfilling$peak_matrix, profile("lower")@peakfilling$peak_matrix),
          identical(profile(0)@peakfilling$peak_matrix, profile("upper")@peakfilling$peak_matrix),
          identical(profile(0.1)@peakfilling$peak_matrix[[4]], c(600, 8000, 1000, 1100, 1200)),
          identical(profile("combine")@peakfilling$peak_matrix[[4]], (lower[,2]+upper[,2])/2),
          all(profile(cycles=3L)@peakfilling$infusion_peaks[[1]]$available == 3),
          all(profile(cycles=3L)@peakfilling$infusion_peaks[[1]]$nscans == 3),
          identical(detect(overlap, scan_windows = "full")$peak_matrix$mzmed, c(200, 225)))

# No fallback to the brighter, unassigned scan when the owner is weak.
weak_owner <- infusion_fixture(list(list(cbind(201, 150), cbind(201, 800))))
stopifnot(nrow(detect(weak_owner, scan_windows = bands, noise = 100)$peak_matrix) == 0L)
for (invalid in list(-1, 1.1, NA_real_, "unknown", c(0, 1), NULL))
    stopifnot(inherits(try(detect(one, overlap_method = invalid), silent = TRUE), "try-error"))
for (invalid in list("invalid", c(0, 10), matrix(c(2, 1), 1L), matrix(c(1, Inf), 1L)))
    stopifnot(inherits(try(detect(one, scan_windows = invalid), silent = TRUE), "try-error"))

# Older imports may contain observed extrema without an explicit marker.
# Distinguish repeating broad windows from drift in a full acquisition.
broad <- rbind(c(71, 1000), c(167, 2400), c(70, 990), c(168, 2450))
observations <- lapply(1:4, function(i) cbind(c(broad[i,1], 500, 700, broad[i,2]), i * 1000))
repeated <- infusion_fixture(list(observations))
repeated@peakfilling$infusion_ms1$scan_windows <- list(broad)
auto <- detect(repeated, noise = 100)
stopifnot(identical(auto$peak_matrix[[4]][match(c(500, 700), auto$peak_matrix$mzmed)],
                    c(2000, 3000)))
repeated@peakfilling$infusion_ms1$window_extrema <- TRUE
stopifnot(identical(detect(repeated, noise = 100)$peak_matrix, auto$peak_matrix))
repeated@peakfilling$infusion_ms1$scan_windows <- list(rbind(c(70, 1000), c(71, 2500), c(72, 980), c(70, 2400)))
stopifnot(is.null(detect(repeated)$infusion_qc[[1]]$effective_windows))

# Nested windows share the middle of the spectrum, not the whole scan.
overlap@peakfilling$infusion_ms1$scan_windows <- list(rbind(c(50, 500), c(200, 300)))
warned <- FALSE
z <- withCallingHandlers(detect(overlap, minScans = 1, minScanFraction = 1),
    warning = function(w) {
        if (grepl("Nested DIMS windows", conditionMessage(w))) {
            warned <<- TRUE
            invokeRestart("muffleWarning")
        }
    })$infusion_peaks[[1L]]
stopifnot(warned, identical(z$mz, c(100, 200, 225)), identical(z$available, c(1, 2, 2)))

if (requireNamespace("MassSpecWavelet", quietly = TRUE)) {
    # The apex at 256 belongs to the lower band under midpoint splitting.
    y <- 1e5 * dnorm(1:512, 256, 4)
    wave <- infusion_fixture(list(list(cbind(1:512, y), cbind(1:512, 5*y))))
    wave_peak <- function(method) {
        tab <- PerformDIMSPeakProfiling(wave, "cwt", scan_windows = rbind(c(1,280), c(240,512)),
                                        overlap_method = method)@peakfilling$peak_matrix
        tab[[4]][which.min(abs(tab$mzmed - 256))]
    }
    stopifnot(isTRUE(all.equal(wave_peak("upper") / wave_peak("midpoint"), 5)))
}

# The FIA integration clock must follow only scans assigned to this mass.
trace <- c(200, 200, 1200, 2200, 1200, 2200, 200, 200, 200, 200)
alternating <- infusion_fixture(list(lapply(trace, function(h) cbind(201, h))))
alternating@peakfilling$infusion_ms1$scanrts_ms1 <- list(0:9)
area <- function(method) detect(alternating, mode = "FIA", noise = 100, scan_windows = bands,
                                overlap_method = method)$infusion_peaks[[1]]
stopifnot(area("midpoint")$into == 4000, area("upper")$into == 8000,
          area("upper")$available == 5, area("upper")$rtmin == 3)

# Nonuniform time intervals and a non-Gaussian plateau over a baseline.
fia <- infusion_fixture(list(lapply(c(200, 1200, 1200, 200, 200),
                                   function(y) cbind(100, y))))
stopifnot(inherits(try(detect(fia, mode = "FIA"), silent = TRUE), "try-error"))
fia@peakfilling$infusion_ms1$scanrts_ms1 <- list(c(0, 1, 3, 4, 6))
fia_result <- detect(fia, mode = "FIA", noise = 100)
event <- fia_result$infusion_peaks[[1]]
stopifnot(fia_result$FeatureGroupTable$rtmed == event$rt,
          fia_result$FeatureGroupTable$rtmin == event$rtmin,
          fia_result$FeatureGroupTable$rtmax == event$rtmax)
stopifnot(event$into == 3000, event$rtmin == 1, event$rtmax == 3,
          event$nscans == 2, event$maxo == 1000, nrow(event) == 1L)

# A proposed mass split cannot break a valid FIA event into two
# single-scan fragments. Quantify the unsplit area on the original times.
drift <- trace_fixture(c(0, 0, 4, 0, 0), c(0, 1200, 1200, 0, 0))
drift@peakfilling$infusion_ms1$scanrts_ms1 <- list(c(0, 1, 3, 4, 6))
event <- detect(drift, mode = "FIA", bandwidth = 1, noise = 100)
stopifnot(event$infusion_qc[[1]]$rejected == 1L, identical(event$peak_matrix[[4]], 3600))

# Reusing the scan accumulator must not carry support or intensity between
# masses. The wider second event wins for m/z 100, the first for m/z 200.
traces <- cbind(c(0, 900, 900, 0, 0, 700, 700, 700, 0),
                c(0, 800, 800, 0, 0, 400, 400, 0, 0))
events <- infusion_fixture(list(lapply(seq_len(nrow(traces)), function(i)
    cbind(c(100, 200), traces[i, ]))))
events@peakfilling$infusion_ms1$scanrts_ms1 <- list(0:8)
peaks <- detect(events, mode = "FIA", noise = 100)$infusion_peaks[[1]]
stopifnot(identical(peaks$into, c(2100, 1600)), identical(peaks$rt, c(5, 1)),
          identical(peaks$nscans, c(3, 2)))

# File indices may exceed the number of peaks after filtering empty files.
sparse <- infusion_fixture(list(list(blank), list(blank), list(single), list(single)))
mat <- detect(sparse)$peak_matrix
stopifnot(nrow(mat) == 1L, all(is.na(mat[1, 4:5])), all(mat[1, 6:7] == 1000))

# Enough replicate evidence should yield a data-driven spacing estimate.
many <- infusion_fixture(list(lapply(c(0, 0.1, 0.2), function(shift)
    cbind((100:160) * (1 + shift * 1e-6), 1000))))
fit <- detect(many, noise = 100)$infusion_qc[[1]]
stopifnot(fit$adaptive, fit$cutoff < 10, fit$retained == 61L)

# Adding a dense, disjoint window must not change the cross-scan
# background, estimated tolerance or smoothing bandwidth.
augmented <- many
augmented@peakfilling$infusion_ms1$scan_ms1[[1]][[4]] <- cbind(400 * exp((1:4000) * 20e-6), 1000)
augmented@peakfilling$infusion_ms1$scan_windows <- list(rbind(matrix(rep(c(90, 170), 3), ncol = 2,
                                                  byrow = TRUE), c(399, 450)))
aug <- detect(augmented, noise = 100)$infusion_qc[[1]]
for (field in c("adaptive", "cutoff", "rate", "bandwidth", "near_pairs", "background_pairs"))
    stopifnot(identical(aug[[field]], fit[[field]]))

local({
    old <- setwd(tempdir())
    on.exit(setwd(old))
    path <- PerformIndividualDIMSPeakProfiling(one, "kde", snthresh = 2)
    saved <- OptiLCMS:::ov_qs_read(path)
    stopifnot(length(saved) == 1L, identical(saved[[1]]$into, rep(10000, 3)))
    path <- PerformIndividualDIMSPeakProfiling(infusion_fixture(list(band_scans)),
        "KDE", scan_windows = bands, overlap_method = "upper")
    stopifnot(identical(OptiLCMS:::ov_qs_read(path)[[1]]$into, upper[,2]))
})

if (requireNamespace("MassSpecWavelet", quietly = TRUE)) {
    profile <- cbind(seq_len(512), 1000 * dnorm(seq_len(512), 256, 2))
    x <- infusion_fixture(list(list(profile, blank)))
    tab <- PerformDIMSPeakProfiling(x)@peakfilling$peak_matrix
    stopifnot(any(abs(tab$mzmed - 256) <= 1), all(is.finite(tab[[4L]])))
}

# Plotting must work in a shared layout without changing detection results.
local({
    grDevices::pdf(NULL, width = 10, height = 8)
    on.exit(grDevices::dev.off())
    graphics::par(mfrow = c(2, 1))
    # A rounded header would miss the first centroid of the second scan.
    obj <- infusion_fixture(list(list(cbind(c(100, 200, 225), c(500, 600, 800)),
                                       cbind(c(200, 225, 300), c(3000, 1000, 1100))),
                                   list(blank, single, single)))
    obj@peakfilling$infusion_ms1$scan_windows <- list(rbind(c(50, 225), c(200 + 1e-12, 500)), NULL)
    w <- PlotInfusionScanWindows(obj)
    stopifnot(nrow(w) == 5L, abs(w$overlap_previous[2] - 25) < 1e-9,
              is.na(w$overlap_previous[3]), w$source[3] == "missing",
              w$source[4] == "observed", w$width[4] == 0,
              inherits(try(PlotInfusionOverlap(obj), silent = TRUE), "try-error"))
    detected <- PerformDIMSPeakProfiling(obj, "KDE")
    report <- PlotInfusionOverlap(detected)
    stopifnot(identical(report$pairs$ratio, c(5, 1.25, 1)),
              identical(report$pairs$scans, c("1+2", "1+2", "2+3")),
              report$summary$flagged == 1, report$summary$median_ratio == 1.25,
              identical(report$by_file$pairs, c(2L, 1L)),
              sum(report$by_window$pairs) == 3L,
              identical(graphics::par("mfrow"), c(2L, 1L)))
    zoom <- PlotInfusionOverlap(detected, "1.mzML", xlim = c(220, 230),
                                threshold = 1.2, logRatio = TRUE)
    stopifnot(zoom$summary$pairs == 1L, zoom$summary$flagged == 1L)
    none <- PlotInfusionOverlap(detected, files = 2, xlim = c(400, 500))
    stopifnot(nrow(none$pairs) == 0L, nrow(none$by_window) == 0L,
              is.na(none$summary$median_ratio))
    many <- PerformDIMSPeakProfiling(replicates, "KDE")
    stopifnot(PlotInfusionOverlap(many)$by_file$multiple == 1L,
              inherits(try(PlotInfusionScanWindows(obj, files = 0), silent = TRUE), "try-error"),
              inherits(try(PlotInfusionOverlap(detected, threshold = 0), silent = TRUE), "try-error"))
})
