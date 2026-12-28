.asari_params <- function(Params, dims = FALSE) {
    p <- list(mz_tolerance_ppm = 5, correction_tolerance_ppm = 1, min_timepoints = 6, min_intensity_threshold = 1000,
              min_peak_height = 1e5, signal_noise_ratio = 2, gaussian_shape = 0.5,
              min_peak_ratio = 0.001, wlen = 25, rt_align_on = TRUE,
              min_prominence_threshold = 33000, cal_min_peak_height = 1e6, peak_number_rt_calibration = 20,
              project_sample_number_small = 10, merge_complementary_rows = TRUE,
              merge_split_features = TRUE, num_lowess_iterations = 3, max_retention_shift = .Machine$integer.max)
    if (is.null(Params) || (is.list(Params) && !length(Params))) return(p)
    if (!is.list(Params) || is.null(names(Params)))
        stop("Params must be a named list of Asari settings")
    if (anyNA(names(Params))) stop("Missing parameter name")
    names(Params)[names(Params) == "ppm"] <- "mz_tolerance_ppm"
    if (anyDuplicated(names(Params)) || !all(names(Params) %in% names(p)))
        stop("Unknown or duplicate Asari settings. See ?PerformAsariPeakProfiling")
    p[names(Params)] <- Params
    flags <- c("rt_align_on", "merge_split_features", "merge_complementary_rows")
    for (key in names(p)) {
        x <- p[[key]]
        if (length(x) != 1L || is.na(x) ||
            (if (key %in% flags) !is.logical(x) else
                !is.numeric(x) || !is.finite(x) || x < 0))
            stop("Invalid Asari setting ", key)
    }
    for (key in c("min_timepoints", "wlen", "peak_number_rt_calibration")) {
        x <- p[[key]]
        if (x < (if (dims && key == "min_timepoints") 1 else 3) || x > 1e7 || x != floor(x)) stop("Invalid scan or landmark count ", key)
    }
    if (p$project_sample_number_small != floor(p$project_sample_number_small) ||
        p$project_sample_number_small > .Machine$integer.max) stop("Invalid project_sample_number_small")
    if (p$num_lowess_iterations != floor(p$num_lowess_iterations) || p$num_lowess_iterations > 1e4)
        stop("Invalid num_lowess_iterations")
    if (p$mz_tolerance_ppm <= 0 || p$gaussian_shape > 1 || p$min_peak_ratio > 1)
        stop("Use positive ppm and shape and ratio thresholds between zero and one")
    if (is.null(Params$min_prominence_threshold))
        p$min_prominence_threshold <- floor(0.33 * p$min_peak_height)
    if (is.null(Params$cal_min_peak_height))
        p$cal_min_peak_height <- 10 * p$min_peak_height
    p
}

.asari_import <- function(files) {
    pattern <- "\\.(mzML|mzXML)$"
    if (!length(files) || anyNA(files) || any(!nzchar(files)))
        stop("Supply a directory or one or more mzML or mzXML files")
    if (length(files) == 1L && dir.exists(files))
        files <- list.files(files, pattern, full.names = TRUE, ignore.case = TRUE)
    if (!length(files) || any(!grepl(pattern, files, ignore.case = TRUE)) ||
        any(dir.exists(files)) || any(!file.exists(files)))
        stop("Expected existing mzML or mzXML files")
    files <- normalizePath(files, mustWork = TRUE)
    if (anyDuplicated(files)) stop("Duplicate raw file paths")
    m <- methods::new("mSet")
    m@rawOnDisk <- MSnbase::readMSData(files, mode = "onDisk", msLevel. = 1L)
    m
}

.asari_extract_file <- function(job, p) {
    handle <- mzR::openMSfile(job$file)
    on.exit(mzR::close(handle))
    spectra <- mzR::peaks(handle, job$scans)
    if (is.matrix(spectra)) spectra <- list(spectra)
    asariTracks(spectra, p$mz_tolerance_ppm, p$min_intensity_threshold,
                p$min_peak_height, p$min_timepoints, job$windows, isTRUE(p$adaptive_timepoints))
}

.asari_extract <- function(job, raw, p) {
    spectra <- MSnbase::spectra(raw[job$indices], BPPARAM = BiocParallel::SerialParam())
    asariTracks(spectra, p$mz_tolerance_ppm, p$min_intensity_threshold,
                p$min_peak_height, p$min_timepoints, job$windows, isTRUE(p$adaptive_timepoints))
}

# Interpolate scan numbers with linear extrapolation at either boundary.
.asari_interp <- function(x, y, at) {
    i <- pmax(1L, pmin(length(x)-1L, findInterval(at, x)))
    y[i] + (at-x[i]) * (y[i+1L]-y[i]) / (x[i+1L]-x[i])
}

.asari_align <- function(samples, grid, times, p) {
    ref <- grid$reference
    n <- lengths(times)
    scans <- seq_len(max(n)) - 1L
    rt <- .asari_interp(seq_len(n[ref])-1L, times[[ref]], scans)
    maps <- lapply(n, function(k) list(source = seq_len(k)-1L, reverse = scans))
    adjusted <- times
    counts <- integer(length(n))
    ids <- grid$landmarks
    if (p$rt_align_on && length(ids)) {
        # Selectivity is the product of contributions from two neighbours on each side.
        mass <- grid$mz[ids]
        delta <- c(Inf, Inf, diff(mass)/mass[-length(mass)]*1e6, Inf, Inf)
        sel <- function(x) ifelse(x > 100, 1, ifelse(x < 0.1, 0, 1-exp(-x/p$mz_tolerance_ppm)))
        j <- seq_along(ids)+1L
        score <- sel(delta[j]) * sel(delta[j+1L]) * sel(delta[j]+delta[j-1L]) *
            sel(delta[j+1L]+delta[j+2L])
        ids <- ids[score > 0.99 & grid$index[ref, ids] > 1L]
        reference <- asariLandmarks(samples[[ref]]$trace, grid$index[ref, ids], n[ref],
                                    p$cal_min_peak_height)
        ids <- ids[reference > 0L]
        reference <- reference[reference > 0L]
        counts[ref] <- length(reference)
        for (s in setdiff(seq_along(n), ref)) {
            apex <- asariLandmarks(samples[[s]]$trace, grid$index[s, ids], n[s],
                                   p$cal_min_peak_height)
            ok <- apex > 0L & abs(apex-reference) < p$max_retention_shift
            x <- apex[ok]
            y <- reference[ok]
            if (!length(x)) next
            shift <- times[[ref]][y]-times[[s]][x]
            keep <- abs(shift-stats::median(shift)) <= max(5, 5*stats::mad(shift))
            counts[s] <- sum(keep)
            if (counts[s] <= p$peak_number_rt_calibration) next
            pairs <- unique(cbind(x[keep], y[keep]))-1L
            d <- pairs[, 1]-pairs[, 2]
            pairs <- pairs[abs(d-mean(d)) <= 3*sqrt(mean((d-mean(d))^2)), , drop = FALSE]
            pairs <- pairs[order(pairs[, 1], pairs[, 2]), , drop = FALSE]
            frac <- max(0.2, min(0.6, 0.6-0.004*(nrow(pairs)-50)))
            pad <- function(v, k) c(rep(-0.1*(k-1), 3), v, rep(1.1*(k-1), 3))
            fit <- function(it) asariLowess(pad(pairs[, 1], n[s]), pad(pairs[, 2], n[ref]),
                                            n[s], frac, it)
            pred <- fit(p$num_lowess_iterations)
            if (anyNA(pred)) pred <- fit(0L)
            if (anyNA(pred)) next
            pred <- cummax(pred)
            distinct <- !duplicated(pred)
            if (sum(distinct) < 2L) next
            src <- seq_len(n[s])-1L
            adjusted[[s]] <- .asari_interp(scans, rt, pred)
            inverse <- round(.asari_interp(pred[distinct], src[distinct], scans))
            use <- inverse >= 0 & inverse < n[s] & scans < n[ref]
            maps[[s]]$reverse[use] <- as.integer(inverse[use])
            # Asari copies the original track then overwrites shifted destinations.
            dest <- as.integer(round(pred))
            use <- dest != src & dest >= 0 & dest < n[ref]
            index <- c(src, rep.int(-1L, max(n)-n[s]))
            index[dest[use]+1L] <- src[use]
            maps[[s]]$source <- index
        }
    }
    list(reference = ref, adjusted = adjusted, landmarks = counts, maps = maps, rt = rt)
}

# Merge coeluting rows only when no sample contributes to both features.
.asari_merge <- function(result, mass, ppm) {
    f <- result$features
    z <- result$peaks
    mz <- mass[f[1, ]]
    idx <- order(mz)
    sorted <- mz[idx]
    lo <- findInterval(mz*(1-ppm*1e-6), sorted)
    hi <- findInterval(mz*(1+ppm*1e-6), sorted)
    candidates <- which(hi-lo > 1L)
    if (!length(candidates)) return(result)
    members <- split(seq_len(ncol(z)), z[1, ])
    parent <- seq_len(ncol(f))
    for (i in candidates[order(-f[7, candidates])]) {
        if (parent[i] != i) next
        j <- idx[seq.int(lo[i]+1L, hi[i])]
        j <- j[parent[j] == j & f[1, j] != f[1, i] & mz[j] < mz[i]*(1+ppm*1e-6) &
               f[3, j] <= f[2, i] & f[4, j] >= f[2, i] &
               f[3, i] <= f[2, j] & f[4, i] >= f[2, j]]
        for (k in j[order(-f[7, j])]) {
            if (any(z[2, members[[k]]] %in% z[2, members[[i]]])) next
            parent[k] <- i
            members[[i]] <- c(members[[i]], members[[k]])
            f[7, i] <- f[7, i]+f[7, k]
        }
    }
    keep <- which(parent == seq_along(parent))
    z[1, ] <- match(parent[z[1, ]], keep)
    list(numbers = result$numbers[keep], features = f[, keep, drop = FALSE],
         peaks = z[, order(z[1, ], z[2, ]), drop = FALSE])
}

# Asari uses os.listdir for a directory and preserves an explicit file list.
# Keep the imported order for output regardless of mass-matching order.
.asari_sample_order <- function(files, sample_order) {
    original <- seq_along(files)
    if (is.numeric(sample_order)) {
        if (length(sample_order) != length(files) || !setequal(sample_order, original))
            stop("sample_order must contain each input file index exactly once")
        return(as.integer(sample_order))
    }
    if (!is.character(sample_order) || length(sample_order) != 1L ||
        !sample_order %in% c("auto", "input", "directory"))
        stop("sample_order must be 'auto', 'input', 'directory' or a permutation of file indices")
    if (sample_order == "input" || length(files) < 2L) return(original)
    dirs <- unique(dirname(files))
    if (sample_order == "auto" && (length(dirs) != 1L || is.unsorted(files))) return(original)
    if (length(dirs) != 1L) stop("Directory order requires files from a single directory")
    entries <- asariDirectoryEntries(enc2native(dirs))
    position <- match(basename(files), entries)
    if (anyNA(position) || anyDuplicated(position)) {
        if (sample_order == "directory") stop("Cannot resolve directory order for the imported files")
        warning("Cannot resolve Asari directory order. Using input order.")
        return(original)
    }
    order(position)
}

#' Profile centroided LC-MS data using an Asari-style composite mass map
#'
#' @param mSet An onDisk mSet, a directory of centroided mzML or mzXML files,
#' or a character vector of file paths. Directory searches are nonrecursive.
#' Path input retains onDisk metadata and reads MS1 peaks directly with mzR.
#' @param Params Named list of Asari settings. See Details for defaults.
#' @param ncore Number of workers for independent sample extraction.
#' @param sample_order Mass matching order. The default "auto" uses Asari's
#' directory order for sorted files in one directory and otherwise keeps the
#' input order. Use "input", "directory" or a permutation of file indices
#' to override this. Output columns always follow the imported sample order.
#' @details
#' This is a native port of the default LC-MS1 process workflow in Asari 2.1.22
#' (commit 70e849b). It uses grid Gaussian fitting and sum quantification.
#' Supply named overrides in Params. The defaults are mz_tolerance_ppm (5,
#' alias ppm), correction_tolerance_ppm (1), min_timepoints (6),
#' min_intensity_threshold (1000), min_peak_height (100000), signal_noise_ratio
#' (2), gaussian_shape (0.5), min_peak_ratio (0.001), and wlen (25 scans).
#' Unless overridden, min_prominence_threshold is the integer part of 0.33
#' times min_peak_height and cal_min_peak_height is ten times min_peak_height.
#'
#' Studies with at most project_sample_number_small (10) samples use sequential
#' mass matching. Larger studies use centroiding. Both merge_complementary_rows
#' and merge_split_features default to TRUE. The order of input files can affect
#' sequential matching. For comparisons, use the same non-reference file order
#' as the Python run.
#'
#' With rt_align_on (TRUE), alignment requires more than peak_number_rt_calibration
#' (20) landmarks. max_retention_shift limits the absolute scan difference
#' (default effectively unlimited). num_lowess_iterations defaults to 3.
#' Samples with insufficient landmarks retain the identity scan mapping.
#' Retention times are reported in seconds. The area matrix follows input file
#' order. Composite peak_area is measured on the cleaned signal and can differ
#' from the sum of raw sample areas. This function replaces prior profiling
#' and annotation results and sets BlankSub to FALSE.
#' @return Updated mSet with peak picking, alignment, grouping and filling results.
#' The peakfilling list includes an asari entry with summed scan intensities
#' (area, zero for missing signals), composite features and alignment metadata.
#' @export
PerformAsariPeakProfiling <- function(mSet, Params = NULL, ncore = 1L, sample_order = "auto") {
    .asari_profile(mSet, Params, ncore, sample_order, dims = FALSE)
}

#' Profile direct infusion MS data with Asari
#'
#' @inheritParams PerformAsariPeakProfiling
#' @param Params Named list of mass-track and grid settings. See Details.
#' @param intensity_method One of "max" (Asari default), "mean", "median",
#' "trimmed_mean" or "sum". The trimmed mean drops 10 percent from each
#' tail, rounded down. Only scans with retained signal contribute.
#' @param scan_windows MS1 acquisition windows. "auto" uses varying scan window
#' limits from file metadata. When limits equal observed m/z extrema, only
#' clearly separated ranges or repeated bands with distinct lower and
#' upper edges trigger automatic splitting.
#' "full" disables window handling. Alternatively supply a two-column numeric
#' matrix of inclusive lower and upper m/z limits in MS1 acquisition order.
#' The rows repeat from the start of each file.
#' @param overlap_method How to assign overlapping m/z ranges. "midpoint" (default)
#' splits the overlap equally. "lower" or "upper" assigns the entire overlap
#' to the lower or higher m/z window. A number from 0 to 1 specifies the
#' fraction assigned to the lower window. "combine" keeps both observations
#' for intensity_method, preserving the previous behavior.
#' @details Uses the Rcpp mass-track extraction and mass-grid construction of
#' PerformAsariPeakProfiling. Settings are ppm (5, alias mz_tolerance_ppm),
#' correction_tolerance_ppm (1), min_timepoints (6), min_intensity_threshold
#' (1000), min_peak_height (100000), project_sample_number_small (10) and
#' merge_complementary_rows (TRUE). Use repeated centroided MS1 scans.
#' For segmented acquisitions, detections need not be consecutive. The default
#' minimum is six or the number of MS1 scans covering that mass, whichever is
#' smaller. An explicit min_timepoints (at least one) is enforced as supplied.
#' Windows are ordered by m/z within each file before filtering. For windows
#' 100-205 and 200-300, the default keeps m/z below 202.5 from the first
#' window and m/z at or above 202.5 from the second. Only the assigned side
#' contributes to scan coverage. There is no fallback to the other side if
#' the assigned signal is absent or below threshold. Repeated scans of a
#' window remain eligible. When only observed extrema are available, ranges
#' sharing at least 80 percent of the wider range are treated as repeats.
#' For nested ranges the function warns and combines windows for that file.
#' Use explicit scan_windows for consistent boundaries across files.
#' Inspect mSet@params$asari$effective_windows for the limits used per scan.
#' Only detections passing the intensity filters enter the summary.
#' No chromatographic peak detection or retention time alignment is performed.
#' @return An mSet with peakfilling$asari$features and peakfilling$asari$area.
#' Each area value summarizes detected scans after adding satellite
#' intensities within each scan. Absent tracks have zero intensity. Feature
#' retention times, peak_area and chromatographic quality fields are zero.
#' @seealso \code{\link{PerformAsariPeakProfiling}}
#' @export
PerformAsariDIMSPeakProfiling <- function(mSet, Params = NULL, ncore = 1L, sample_order = "auto",
                                         intensity_method = "max", scan_windows = "auto",
                                         overlap_method = "midpoint") {
    fraction <- .dims_overlap_fraction(overlap_method)
    choices <- c("max", "mean", "median", "trimmed_mean", "sum")
    if (!is.character(intensity_method) || length(intensity_method) != 1L ||
        !intensity_method %in% choices)
        stop("intensity_method must be one of ", paste(choices, collapse = ", "))
    allowed <- c("ppm", "mz_tolerance_ppm", "correction_tolerance_ppm", "min_timepoints",
                 "min_intensity_threshold", "min_peak_height", "project_sample_number_small",
                 "merge_complementary_rows")
    if (length(Params) && !all(names(Params) %in% allowed))
        stop("Unsupported DIMS setting. See ?PerformAsariDIMSPeakProfiling")
    result <- .asari_profile(mSet, Params, ncore, sample_order, dims = TRUE,
                             intensity_method = intensity_method, scan_windows = scan_windows,
                             overlap_fraction = fraction)
    result@params$asari$overlap_method <- overlap_method
    result
}

.asari_dims_store <- function(mSet, p, samples, grid, processing) {
    pd <- Biobase::pData(mSet@rawOnDisk)
    labels <- if (length(pd$sample_name)) as.character(pd$sample_name) else rownames(pd)
    area <- matrix(0, length(grid$mz), length(samples), dimnames = list(NULL, labels))
    for (s in seq_along(samples)) {
        if (p$intensity_method == "max") {
            # Reuse the extraction maxima except where satellites were added.
            heights <- samples[[s]]$height
            extra <- grid$satellites[[s]]
            if (length(extra)) {
                ids <- unique(extra[1L, ])
                heights[ids] <- vapply(samples[[s]]$trace[ids], function(x) max(x[, 2L]), numeric(1))
            }
        } else {
            heights <- asariDimsIntensity(samples[[s]]$trace, p$intensity_method)
        }
        area[, s] <- c(0, heights)[grid$index[s, ] + 1L]
    }
    counts <- rowSums(area > 1)
    keep <- which(counts > 0)
    if (!length(keep)) stop("No DIMS tracks detected above intensity 1")
    area <- area[keep, , drop = FALSE]
    if (p$intensity_method == "max") area <- round(area)
    rownames(area) <- paste0("FT", seq_along(keep))
    mz <- grid$mz[keep]
    tol <- mz * p$mz_tolerance_ppm * 1e-6
    f <- data.frame(id_number = paste0("F", keep-1L), mz = mz, rt = 0, rtmin = 0,
                    rtmax = 0, parent_masstrack_id = keep-1L, peak_area = 0,
                    cSelectivity = 0, goodness_fitting = 0, snr = 0,
                    detection_counts = as.integer(counts[keep]), row.names = rownames(area))
    ft <- S4Vectors::DataFrame(mzmed = mz, mzmin = mz-tol, mzmax = mz+tol,
        rtmed = f$rt, rtmin = f$rtmin, rtmax = f$rtmax, npeaks = f$detection_counts,
        row.names = rownames(area))
    p$workflow <- "DIMS"
    p$rt_align_on <- FALSE
    mSet@params$infusion <- NULL
    mSet@params$BlankSub <- FALSE
    mSet@params$asari <- p
    mSet@peakpicking <- list()
    mSet@peakRTcorrection <- list()
    mSet@peakgrouping <- list(ft)
    mSet@peakfilling <- list(FeatureGroupTable = ft,
        asari = list(features = f, area = area, reference = grid$reference,
                     sample_order = processing, mass_shift_ppm = grid$mass_shift_ppm))
    mSet@peakAnnotation <- list()
    .dims_reset_ms2(mSet)
}

# Both DIMS workflows use the same ownership convention.
.dims_overlap_fraction <- function(overlap_method) {
    fractions <- c(midpoint = 0.5, lower = 1, upper = 0)
    if (is.character(overlap_method) && length(overlap_method) == 1L &&
        overlap_method %in% c(names(fractions), "combine"))
        return(if (overlap_method == "combine") NULL else fractions[[overlap_method]])
    if (is.numeric(overlap_method) && length(overlap_method) == 1L &&
        is.finite(overlap_method) && overlap_method >= 0 && overlap_method <= 1)
        return(overlap_method)
    stop("overlap_method must be midpoint, lower, upper, combine, or a number from 0 to 1")
}

# One row per acquired MS1 scan, in the same order as the extracted spectra.
.asari_dims_windows <- function(spec, metadata, indices, fraction = NULL) {
    n <- length(indices)
    if (identical(spec, "full")) return(NULL)
    if (identical(spec, "auto")) {
        fields <- c("scanWindowLowerLimit", "scanWindowUpperLimit")
        if (!all(fields %in% names(metadata))) return(NULL)
        w <- as.matrix(metadata[indices, fields, drop = FALSE])
        if (!is.numeric(w) || any(!is.finite(w)) || any(w[,1] < 0 | w[,1] >= w[,2]))
            return(NULL)
        observed <- all(c("lowMZ", "highMZ") %in% names(metadata)) &&
            isTRUE(all(w[,1] == metadata$lowMZ[indices] & w[,2] == metadata$highMZ[indices]))
        return(.dims_auto_windows(w, observed, fraction))
    }
    if (is.data.frame(spec)) spec <- as.matrix(spec)
    if (!is.matrix(spec) || !is.numeric(spec) || ncol(spec) != 2L || !nrow(spec) ||
        any(!is.finite(spec)) || any(spec[,1] < 0 | spec[,1] >= spec[,2]))
        stop("scan_windows must be 'auto', 'full', or a two-column matrix of lower and upper m/z limits")
    w <- spec[rep_len(seq_len(nrow(spec)), n), , drop = FALSE]
    storage.mode(w) <- "double"
    .asari_split_windows(w, fraction)
}

# mzXML can expose only the observed extrema. Distinguish segmented scans
# from drifting full-scan edges, ignoring isolated outliers in longer files.
.dims_auto_windows <- function(w, observed, fraction) {
    if (nrow(unique(w)) <= 1L) return(NULL)
    storage.mode(w) <- "double"
    require_repeats <- FALSE
    if (observed) {
        margin <- 0.1 * (w[,2] - w[,1])
        k <- floor(nrow(w) / 10) + 1L
        require_repeats <- sort(w[,1] + margin, decreasing = TRUE)[k] <=
                           sort(w[,2] - margin)[k]
        if (require_repeats && (is.null(fraction) || nrow(w) < 4L)) return(NULL)
    }
    .asari_split_windows(w, fraction, observed, require_repeats)
}

# Apply ownership to both peak selection and the scan-count denominator.
# The native reader uses inclusive limits. Move just the excluded endpoint
# by one representable double so an ion on a boundary is counted once.
.asari_split_windows <- function(w, fraction, observed = FALSE, require_repeats = FALSE) {
    # Pad observed outer limits for header rounding, but use the actual
    # metadata to locate the split so that padding cannot move the midpoint.
    bounds <- w
    if (observed) {
        w[,1] <- pmax(0, w[,1] * (1 - 1e-6))
        w[,2] <- w[,2] * (1 + 1e-6)
    }
    if (is.null(fraction) || nrow(w) < 2L) return(w)
    ord <- order(bounds[,1], bounds[,2])
    lo <- bounds[ord,1]
    hi <- bounds[ord,2]
    # Repeated scans of one band share a boundary. Observed centroid extrema
    # can shift between cycles, even with identical instrument settings.
    same <- diff(lo) == 0 & diff(hi) == 0
    if (observed) {
        width <- hi - lo
        shared <- pmin(hi[-1], hi[-length(hi)]) - lo[-1]
        same <- shared >= 0.8 * pmax(width[-1], width[-length(width)])
    }
    group <- cumsum(c(TRUE, !same))
    if (require_repeats) {
        # Broad overlaps can look like a single full scan. Require at least
        # two scans per band and a gap between bands larger than the drift
        # within either band, independently at both acquisition edges.
        if (length(unique(group)) < 2L || any(tabulate(group) < 2L)) return(NULL)
        distinct <- function(edge) {
            low <- as.numeric(tapply(edge, group, min))
            high <- as.numeric(tapply(edge, group, max))
            drift <- high - low
            n <- length(low)
            all(low[-1] - high[-n] > pmax(drift[-1], drift[-n]))
        }
        if (!distinct(lo) || !distinct(hi)) return(NULL)
    }
    if (group[length(group)] == 1L) return(w)
    first <- which(!duplicated(group))
    last <- which(!duplicated(group, fromLast = TRUE))
    left <- lo[first]
    right <- if (observed) as.numeric(tapply(hi, group, max)) else hi[last]
    if (any(diff(left) <= 0 | diff(right) <= 0)) {
        warning("Nested DIMS windows cannot be split without losing coverage. Combining this file's windows.")
        return(w)
    }
    k <- which(left[-1] <= right[-length(right)])
    if (!length(k)) return(w)
    start <- left[k+1L]
    end <- right[k]
    cut <- start + fraction * (end - start)
    lower <- rep(-Inf, length(left))
    upper <- rep(Inf, length(left))
    if (fraction == 1) {
        upper[k] <- end
        lower[k+1L] <- end + end * (0.625 * .Machine$double.eps)
    } else {
        upper[k] <- cut - cut * (0.5 * .Machine$double.eps)
        lower[k+1L] <- cut
    }
    w[ord,1] <- pmax(w[ord,1], lower[group])
    w[ord,2] <- pmin(w[ord,2], upper[group])
    w
}

.asari_profile <- function(mSet, Params, ncore, sample_order, dims, intensity_method = NULL,
                           scan_windows = "full", overlap_fraction = NULL) {
    direct <- is.character(mSet)
    if (direct) mSet <- .asari_import(mSet)
    if (!methods::is(mSet, "mSet") || !length(mSet@rawOnDisk))
        stop("Import centroided data into mSet in onDisk mode first")
    p <- .asari_params(Params, dims = dims)
    raw <- mSet@rawOnDisk
    files <- MSnbase::fileNames(raw)
    ns <- length(files)
    processing <- .asari_sample_order(files, sample_order)
    if (!is.numeric(ncore) || length(ncore) != 1 || !is.finite(ncore) ||
        ncore < 1 || ncore != floor(ncore)) stop("ncore must be a positive integer")
    ms1 <- which(MSnbase::msLevel(raw) == 1L)
    indices <- split(ms1, factor(MSnbase::fromFile(raw)[ms1], levels = seq_len(ns)))
    jobs <- lapply(indices, function(i) list(indices = i))
    if (dims) {
        if (any(lengths(indices) == 0L)) stop("Each DIMS sample needs MS1 scans")
        metadata <- Biobase::fData(raw)
        for (s in seq_along(jobs)) {
            jobs[[s]]$windows <- .asari_dims_windows(scan_windows, metadata, indices[[s]],
                                                    overlap_fraction)
        }
        p$scan_windows <- scan_windows
        p$windowed_samples <- vapply(jobs, function(job) !is.null(job$windows), logical(1))
        p$adaptive_timepoints <- is.null(Params$min_timepoints)
    } else {
        rt <- MSnbase::rtime(raw)
        times <- lapply(indices, function(i) unname(rt[i]))
        if (any(vapply(times, function(x) length(x) < 3 || any(!is.finite(x)) ||
                       is.unsorted(x, strictly = TRUE), logical(1))))
            stop("Each file needs at least three MS1 scans with increasing retention times")
    }
    workers <- min(ns, ncore)
    backend <- if (workers == 1) BiocParallel::SerialParam() else
        BiocParallel::SnowParam(workers)
    # Only bypass Spectrum1 construction for fresh imports. Existing objects
    # may carry queued MSnbase filters that must be applied when reading.
    if (direct) {
        sp <- Biobase::fData(raw)$spIdx
        for (s in seq_along(jobs)) {
            jobs[[s]]$file <- files[s]
            jobs[[s]]$scans <- sp[indices[[s]]]
        }
        samples <- BiocParallel::bplapply(jobs, .asari_extract_file, p = p, BPPARAM = backend)
    } else {
        samples <- BiocParallel::bplapply(jobs, .asari_extract, raw = raw, p = p,
                                          BPPARAM = backend)
    }
    grid <- asariGrid(samples[processing], p)
    # Restore every sample-indexed field before aligning and quantifying.
    restore <- order(processing)
    grid$reference <- processing[grid$reference]
    grid$index <- grid$index[restore, , drop = FALSE]
    grid$mass_shift_ppm <- grid$mass_shift_ppm[restore]
    grid$satellites <- grid$satellites[restore]
    if (!length(grid$mz) && dims)
        stop("No DIMS tracks passed the filters. Check scan_windows, min_timepoints, ",
             "min_intensity_threshold and min_peak_height. Windowed samples: ",
             sum(p$windowed_samples), "/", ns)
    if (!length(grid$mz)) stop("No mass tracks passed the intensity and scan thresholds")
    if (!dims) alignment <- .asari_align(samples, grid, times, p)
    for (s in seq_along(samples)) {
        extra <- grid$satellites[[s]]
        if (!length(extra)) next
        for (j in seq_len(ncol(extra))) {
            i <- extra[1, j]
            joined <- rbind(samples[[s]]$trace[[i]], samples[[s]]$trace[[extra[2, j]]])
            summed <- rowsum(joined[, 2, drop = FALSE], joined[, 1])
            samples[[s]]$trace[[i]] <- cbind(as.numeric(rownames(summed)), summed[, 1])
        }
    }
    if (dims) {
        p$effective_windows <- lapply(jobs, function(job) job$windows)
        p$intensity_method <- intensity_method
        return(.asari_dims_store(mSet, p, samples, grid, processing))
    }
    # Accumulate float32 values in Asari's reference-first order, then
    # restore the original sample indices expected by OptiLCMS.
    sample_order <- c(grid$reference, setdiff(processing, grid$reference))
    grid$sample_order <- sample_order
    result <- asariQuantify(samples[sample_order], grid$index[sample_order, , drop = FALSE],
                            alignment$maps[sample_order], length(alignment$rt), p)
    result$peaks[2, ] <- sample_order[result$peaks[2, ]]
    if (!ncol(result$features)) stop("No composite peaks passed the Asari filters")
    if (p$merge_split_features) result <- .asari_merge(result, grid$mz, p$mz_tolerance_ppm)
    .asari_store(mSet, p, result, grid, times, alignment)
}

.asari_store <- function(mSet, p, result, grid, times, alignment) {
    f <- t(result$features)
    z <- t(result$peaks)
    id <- z[, 1]
    sample <- z[, 2]
    ns <- length(times)
    ref <- alignment$rt
    mz <- grid$mz[f[, 1]]
    tol <- mz * p$mz_tolerance_ppm * 1e-6
    ft <- S4Vectors::DataFrame(mzmed = mz, mzmin = mz-tol, mzmax = mz+tol,
        rtmed = ref[f[, 2]], rtmin = ref[f[, 3]], rtmax = ref[f[, 4]],
        npeaks = tabulate(id, nrow(f)), row.names = paste0("FT", seq_len(nrow(f))))
    pd <- Biobase::pData(mSet@rawOnDisk)
    groups <- as.character(pd$sample_group)
    if (!length(groups)) groups <- rep("sample", ns)
    groups[is.na(groups)] <- "unknown"
    labels <- unique(groups)
    keys <- make.unique(c(names(ft), "peakidx", labels))
    for (k in seq_along(labels))
        ft[[keys[8L+k]]] <- tabulate(id[groups[sample] == labels[k]], nrow(f))
    ft$peakidx <- unname(split(seq_len(nrow(z)), id))
    area <- matrix(0, nrow(f), ns, dimnames = list(rownames(ft), rownames(pd)))
    if (length(pd$sample_name)) colnames(area) <- as.character(pd$sample_name)
    area[cbind(id, sample)] <- z[, 6]
    offsets <- c(0, cumsum(lengths(times)))[sample]
    peaks <- function(time) {
        x <- unlist(time, use.names = FALSE)
        cbind(mz = mz[id], mzmin = ft$mzmin[id], mzmax = ft$mzmax[id],
              rt = x[offsets+z[, 3]], rtmin = x[offsets+z[, 4]], rtmax = x[offsets+z[, 5]],
              into = z[, 6], intb = z[, 6], maxo = z[, 7], sn = f[id, 5], sample = sample)
    }
    cp <- peaks(times)
    rownames(cp) <- paste0("CP", seq_len(nrow(cp)))
    meta <- S4Vectors::DataFrame(ms_level = rep(1L, nrow(cp)),
        is_filled = rep(FALSE, nrow(cp)), row.names = rownames(cp))
    corrected <- peaks(alignment$adjusted)
    rownames(corrected) <- rownames(cp)
    mSet@params$BlankSub <- FALSE
    mSet@params$asari <- p
    mSet@peakpicking <- list(chromPeaks = cp, chromPeakData = meta)
    mSet@peakgrouping <- list(ft)
    mSet@peakRTcorrection <- list(chromPeaks = corrected, adjustedRT = alignment$adjusted,
                                   BlankSubstracted = FALSE)
    composite <- data.frame(id_number = paste0("F", result$numbers), mz = mz,
                            parent_masstrack_id = f[, 1]-1L,
                            detection_counts = ft$npeaks, rt = ft$rtmed, rtmin = ft$rtmin, rtmax = ft$rtmax,
                            peak_area = f[, 7], cSelectivity = f[, 8], height = f[, 9],
                            snr = f[, 5], goodness_fitting = f[, 6], row.names = rownames(ft))
    mSet@peakfilling <- list(FeatureGroupTable = ft,
        msFeatureData = list(chromPeaks = corrected, chromPeakData = meta,
                             adjustedRT = alignment$adjusted),
        asari = list(features = composite, area = area, reference = alignment$reference,
                     sample_order = grid$sample_order, mass_shift_ppm = grid$mass_shift_ppm,
                     landmarks = alignment$landmarks))
    mSet@peakAnnotation <- list()
    mSet
}

# Asari 2.1.22 default_parameters.py. Search order determines graph order.
.asari_patterns <- function(positive, tracing) {
    isotope <- c(M0 = 0, "13C/12C" = 1.003355, "13C/12C*2" = 2.00671,
                 "13C/12C*3" = 3.010065, "37Cl/35Cl" = 1.9970)
    if (tracing) {
        isotope <- c(isotope[1:4], stats::setNames(1.003355 * 4:12, paste0("13C/12C*", 4:12)))
    }
    adduct <- if (positive) {
        c("M+H+" = 0, "Na/H" = 21.98194, ACN = 41.026549, NaCOOH = 67.987424, "K/H" = 37.955882)
    } else {
        c("M-H-" = 0, "Na/H" = 21.98194, NaCOOH = 67.987424, ACN = 41.026549,
          "K/H" = 37.955882, "M+Cl-" = 35.976678, "M+HCOO-" = 46.005479)
    }
    extra <- c(none = 0, H = 1.0078, "-H" = -1.0078, "Na/H, double charged" = 10.991,
               "13C/12C, double charged" = 0.5017, "-NH3" = 117.02655, NH3 = 17.02655,
               "-H2O" = -18.0106, H2O = 18.0106, NH4 = 18.033823, HCN = 27.01089904,
               "Ca/H2" = 37.94694, MeOH = 32.026215, "Na2/H2" = 43.96389,
               NaCOOH = 67.987424, KCOOH = 83.961361, H2SO4 = 97.96737927, H3PO4 = 97.97689507)
    list(isotope = isotope, adduct = adduct, extra = extra)
}

.asari_annotation_params <- function(mSet, Params) {
    p <- list(mode = "pos", mz_tolerance_ppm = 5, khipu_rtime_tolerance = 2,
              khipu_workflow = "regular", check_isotope_ratio = FALSE,
              search_algorithm = "mz", lc_rt_tolerance = 10, preannotation = TRUE)
    if (!is.null(Params) && (!is.list(Params) || (length(Params) &&
        (is.null(names(Params)) || anyNA(names(Params)))))) stop("Params must be a named list")
    if (length(Params)) {
        names(Params)[names(Params) == "ppm"] <- "mz_tolerance_ppm"
        if (anyDuplicated(names(Params)) || !all(names(Params) %in% names(p)))
            stop("Unknown or duplicate setting. See ?PerformAsariPeakAnnotation")
        p[names(Params)] <- Params
    }
    if (!"mode" %in% names(Params)) {
        pol <- Biobase::fData(mSet@rawOnDisk)$polarity
        pol <- unique(pol[pol %in% c(0L, 1L)])
        if (length(pol) > 1L) stop("Mixed polarities. Profile each ion mode separately")
        if (length(pol) && pol == 0L) p$mode <- "neg"
    }
    if (!is.character(p$mode) || length(p$mode) != 1L || !p$mode %in% c("pos", "neg"))
        stop("mode must be 'pos' or 'neg'")
    if (!is.character(p$khipu_workflow) || length(p$khipu_workflow) != 1L ||
        !p$khipu_workflow %in% c("regular", "tracing"))
        stop("khipu_workflow must be 'regular' or 'tracing'")
    if (length(p$search_algorithm) != 1L || !is.character(p$search_algorithm) ||
        !p$search_algorithm %in% c("mz", "rtmz")) stop("search_algorithm must be 'mz' or 'rtmz'")
    if (!is.logical(p$preannotation) || length(p$preannotation) != 1L || is.na(p$preannotation))
        stop("preannotation must be TRUE or FALSE")
    for (key in c("mz_tolerance_ppm", "khipu_rtime_tolerance", "lc_rt_tolerance")) {
        v <- p[[key]]
        if (!is.numeric(v) || length(v) != 1L || !is.finite(v) || v < 0 ||
            (key == "mz_tolerance_ppm" && (v == 0 || v >= 1e6))) stop("Invalid ", key)
    }
    if (!is.logical(p$check_isotope_ratio) || length(p$check_isotope_ratio) != 1L ||
        is.na(p$check_isotope_ratio)) stop("check_isotope_ratio must be TRUE or FALSE")
    if (p$khipu_workflow == "tracing") p$check_isotope_ratio <- FALSE
    p
}

.asari_assignments <- function(f, p) {
    positive <- p$mode == "pos"
    tracing <- p$khipu_workflow == "tracing"
    proton <- if (positive) 1.00727646677 else -1.00727646677
    patterns <- .asari_patterns(positive, tracing)
    z <- asariDeconvolve(f, patterns, p$mz_tolerance_ppm, p$khipu_rtime_tolerance,
                         proton, tracing, p$check_isotope_ratio)
    single <- setdiff(seq_len(nrow(f)), z$index)
    i <- c(z$index, single)
    suffix <- ifelse(z$charge == 1, "", paste0(", ", z$charge, "x charged"))
    iso <- names(patterns$isotope)[z$row]
    mod <- names(patterns$adduct)[z$column]
    compound <- relation <- character(length(z$index))
    if (length(z$index)) {
        iso[z$row > 1] <- paste0(iso[z$row > 1], suffix[z$row > 1])
        mod <- paste0(mod, suffix)
        add <- z$extension > 1
        mod[add] <- paste0(mod[add], ",", names(patterns$extra)[z$extension[add]], suffix[add])
        relation <- paste(iso, mod, sep = ",")
        mass_label <- sub("0+$", "", sprintf("%.4f", z$mass))
        compound <- paste0("kp", z$number, "_", sub("[.]$", ".0", mass_label))
    }
    n <- length(single)
    data.frame(id = f$id_number[i], mz = f$mz[i], rtime = f$rt[i],
        empCpd = c(compound, rep("singleton", n)),
        neutral_formula_mass = c(round(z$mass, 6), round(f$mz[single]-proton, 4)),
        isotope = c(iso, rep("M0", n)), modification = c(mod, rep(names(patterns$adduct)[1], n)),
        ion_relation = c(relation, rep("", n)), charge = c(z$charge, rep(1L, n)),
        extended = c(z$extension > 1L, rep(FALSE, n)),
        id_number = f$id_number[i], optilcms_id = rownames(f)[i], stringsAsFactors = FALSE)
}

.asari_export_annotation <- function(result, prefix, spectra) {
    if (!is.character(prefix) || length(prefix) != 1L || is.na(prefix) || !nzchar(prefix))
        stop("output_prefix must be a nonempty file path without an extension")
    if (!requireNamespace("jsonlite", quietly = TRUE))
        stop("Install jsonlite to export Asari annotation files")
    paths <- paste0(prefix, "_list_khipus.", c("tsv", "json"))
    if (!is.null(result$matches)) {
        paths <- c(paths, paste0(prefix, "_Features.tsv"), paste0(prefix, "_Annotated_features.json"))
    }
    if (any(file.exists(paths))) stop("Annotation output already exists. Choose another output_prefix")
    if (!dir.exists(dirname(prefix))) stop("The output directory does not exist")
    tab <- result$table
    exported <- lapply(unname(result$empCpds), function(cp) {
        ions <- cp$MS1_pseudo_Spectra
        rownames(ions) <- NULL
        list(interim_id = cp$interim_id, neutral_formula_mass = cp$neutral_formula_mass,
             neutral_formula = NULL, Database_referred = list(), identity = list(),
             MS1_pseudo_Spectra = ions, MS2_Spectra = list(),
             khipugram = list(isotopes = I(unique(ions$isotope)),
                              adducts = I(unique(ions$modification)), charge = cp$charge))
    })
    json <- jsonlite::toJSON(exported, auto_unbox = TRUE, null = "null", digits = NA)
    if (!is.null(result$matches)) matches_json <- .asari_matches_json(result, spectra)
    utils::write.table(tab[c("id", "mz", "rtime", "empCpd", "neutral_formula_mass",
                             "isotope", "modification", "ion_relation")],
                       paths[1], row.names = FALSE, quote = FALSE, sep = "\t")
    writeLines(json, paths[2])
    if (!is.null(result$matches)) {
        utils::write.table(result$matches, paths[3], row.names = FALSE, quote = FALSE,
                           sep = "\t", na = "")
        writeLines(matches_json, paths[4])
    }
    invisible(paths)
}

#' Group Asari LC-MS features and optionally search a compound library
#'
#' @param mSet An mSet returned by PerformAsariPeakProfiling, including a saved
#' object restored with readRDS.
#' @param Params Named overrides for mode (pos or neg), mz_tolerance_ppm (5,
#' alias ppm), khipu_rtime_tolerance (2 seconds), check_isotope_ratio (FALSE)
#' and khipu_workflow (regular or tracing). Library settings include
#' search_algorithm (mz or rtmz), lc_rt_tolerance (10 seconds) and
#' preannotation (TRUE to combine hits using empirical compounds).
#' @param output_prefix Optional path prefix for _list_khipus.tsv and
#' _list_khipus.json. With annotation enabled, also writes _Features.tsv and
#' _Annotated_features.json. Export requires jsonlite, preserves existing
#' files and uses Asari feature numbers when available. The JSON grid axes
#' contain the observed ions.
#' @param annotate Enable the Asari LC-MS1 database search after grouping.
#' Defaults to FALSE.
#' @param database_path Optional path to an OptiLCMS spectral SQLite library.
#' NULL or an empty string selects the bundled library for the search algorithm.
#' @param databaseOptions SQLite sources as in PerformDBSearchingBatch,
#' for example "all" or c("hmdb_pre", "gnps").
#' @details This implements the LC workflow of Asari deconvolute. It uses the
#' stored composite peak areas and mass tracks. Polarity defaults to imported
#' metadata, then positive if unavailable. Groups coeluting isotopes and
#' adducts with charge states 1 through 3 without rereading spectra. The
#' regular workflow requires decreasing carbon isotopologue abundances;
#' optional ratio tests use composite peak areas. Tracing considers up to twelve
#' carbon labels and disables the ratio and decreasing-abundance checks. Input
#' masses and retention times are rounded to the precision of the Asari feature
#' table; for older profiles without Asari feature numbers, OptiLCMS feature IDs
#' break ties.
#'
#' By default `annotate = TRUE` searches the 570 neutral compounds in
#' `core_blood_metabolites_20250212.rds` using primary ions for the selected
#' polarity. The `rtmz` search uses the bundled positive-mode HILIC standards
#' in `v3_authlib2024_hilicpos.rds`. Use retention time matching only for
#' comparable chromatography and times in seconds.
#'
#' An explicit SQLite database is opened read-only. The search uses precursor
#' masses in the selected polarity's tables and collapses repeated spectral
#' records with identical precursor metadata within each source. Unknown
#' precursor types can match directly but cannot support a neutral mass
#' assignment. Missing or zero retention times are excluded from `rtmz`.
#' These are tentative MS1 matches without MS/MS similarity scoring.
#'
#' With `preannotation = TRUE`, direct matches consistent with a group's
#' neutral mass are ranked by isotope and ion type, and the best candidates
#' are shared across the group. Set `preannotation = FALSE` for direct
#' matches alone. Errors in ppm and retention time apply only to direct matches.
#' @return Updated mSet. The asari entry in peakAnnotation contains table
#' (assignments and singletons), empCpds (grouped MS1 spectra), and params.
#' When enabled, matches contains one row per feature and library candidate.
#' Join its feature column to table$id. The database field records the library path.
#' Both id and id_number contain the Asari identifier when available.
#' Use optilcms_id to match the saved feature and area row names.
#' Extended assignments may repeat an id. camera_output uses the first
#' assignment per feature and retains all sample intensities. The `match`
#' column distinguishes direct and empCpd assignments. The full deconvolution
#' table retains unmatched features.
#' @seealso \code{\link{PerformAsariPeakProfiling}},
#' \code{\link{PerformDBSearchingBatch}}
#' @export
#' @examples
#' \dontrun{
#' mSet <- PerformAsariPeakProfiling(mSet)
#' mSet <- PerformAsariPeakAnnotation(mSet, list(mode = "pos", ppm = 5),
#'                                    annotate = TRUE)
#' head(mSet@peakAnnotation$asari$matches)
#' mSet <- PerformAsariPeakAnnotation(mSet, annotate = TRUE,
#'     database_path = "metabolomics.sqlite", databaseOptions = c("hmdb_pre", "gnps"))
#' }
PerformAsariPeakAnnotation <- function(mSet, Params = NULL, output_prefix = NULL,
                                       annotate = FALSE, database_path = NULL, databaseOptions = "all") {
    if (!is.logical(annotate) || length(annotate) != 1L || is.na(annotate))
        stop("annotate must be TRUE or FALSE")
    if (!methods::is(mSet, "mSet")) stop("Expected an mSet object")
    profile <- mSet@peakfilling$asari
    f <- profile$features
    area <- profile$area
    fields <- c("mz", "rt", "rtmin", "rtmax", "parent_masstrack_id", "peak_area")
    if (!is.data.frame(f) || !nrow(f) || !all(fields %in% names(f)) ||
        !is.matrix(area) || !identical(rownames(f), rownames(area)))
        stop("Missing or inconsistent Asari results. Run PerformAsariPeakProfiling first")
    if (!all(vapply(f[fields], function(x) is.numeric(x) && all(is.finite(x)), logical(1))) ||
        any(f$mz <= 0 | f$peak_area < 0 | f$parent_masstrack_id < 0 |
            f$parent_masstrack_id > .Machine$integer.max | f$parent_masstrack_id %% 1 != 0))
        stop("Invalid mass, retention time, area or mass track in Asari features")
    p <- .asari_annotation_params(mSet, Params)
    if (is.null(f$id_number)) f$id_number <- rownames(f)
    if (!is.character(f$id_number) || anyNA(f$id_number) || anyDuplicated(f$id_number))
        stop("Invalid Asari feature identifiers")
    # Match the precision of Asari's intermediate Feature_table.tsv.
    f$mz <- round(f$mz, 4)
    f$rt <- round(f$rt, 2)
    tab <- .asari_assignments(f, p)
    grouped <- which(tab$empCpd != "singleton")
    keys <- unique(tab$empCpd[grouped])
    members <- split(grouped, factor(tab$empCpd[grouped], levels = keys))
    index <- match(tab$optilcms_id, rownames(f))
    spectra <- data.frame(id = f$id_number, id_number = f$id_number, mz = f$mz, rtime = f$rt,
                          apex = f$rt, rtime_left_base = round(f$rtmin, 2),
                          rtime_right_base = round(f$rtmax, 2), parent_masstrack_id = f$parent_masstrack_id,
                          peak_area = f$peak_area, representative_intensity = f$peak_area,
                          height = f$peak_area)
    for (key in intersect(c("snr", "detection_counts", "cSelectivity", "goodness_fitting"), names(f)))
        spectra[[key]] <- round(f[[key]], 2)
    annotations <- cbind(spectra[index, , drop = FALSE],
                         tab[c("isotope", "modification", "ion_relation")])
    compounds <- lapply(members, function(ii) {
        first <- ii[1L]
        list(interim_id = tab$empCpd[first], neutral_formula_mass = tab$neutral_formula_mass[first],
             charge = tab$charge[first], MS1_pseudo_Spectra = annotations[ii, , drop = FALSE])
    })

    # Keep the one-row-per-feature format consumed by FormatPeakList.
    primary <- tab[match(rownames(f), tab$optilcms_id), , drop = FALSE]
    group <- match(primary$empCpd, keys)
    singleton <- is.na(group)
    group[singleton] <- length(keys) + seq_len(sum(singleton))
    positive <- p$mode == "pos"
    sign <- if (positive) "+" else "-"
    isotope <- ifelse(primary$isotope == "M0", "[M]", paste0("[", primary$isotope, "]"))
    adduct <- sub("^M[+]H[+]", "[M+H]+", primary$modification)
    adduct <- sub("^M-H-", "[M-H]-", adduct)
    camera <- data.frame(mz = profile$features$mz, mzmin = profile$features$mz,
        mzmax = profile$features$mz, rt = profile$features$rt, rtmin = f$rtmin, rtmax = f$rtmax,
        area, isotopes = ifelse(singleton, "", paste0("[", group, "]", isotope, sign)),
        adduct = ifelse(singleton, "", adduct), pcgroup = group,
        row.names = rownames(f), check.names = FALSE)
    ft <- mSet@peakfilling$FeatureGroupTable
    if (!is.null(ft) && identical(rownames(ft), rownames(f))) {
        camera$mzmin <- ft$mzmin
        camera$mzmax <- ft$mzmax
    }
    result <- list(table = tab, empCpds = compounds, params = p)
    if (annotate) {
        search <- .asari_search(f, tab, members, p, database_path, databaseOptions)
        result$matches <- search$matches
        result$database <- search$database
    }
    if (!is.null(output_prefix)) result$files <- .asari_export_annotation(result, output_prefix, spectra)
    mSet@peakAnnotation <- list(asari = result, camera_output = camera)
    mSet
}

.asari_kovats_model <- function(standards) {
    if (is.character(standards) && length(standards) == 1L)
        standards <- utils::read.delim(standards, stringsAsFactors = FALSE)
    if (!is.data.frame(standards) || ncol(standards) < 2L)
        stop("Supply a Kovats TSV or data frame with index and time in minutes")
    number <- function(x) suppressWarnings(as.numeric(as.character(x)))
    ri <- number(standards[[1L]])
    time <- number(standards[[2L]])
    ok <- is.finite(ri) & is.finite(time)
    indices <- sort(unique(ri[ok]))
    times <- vapply(indices, function(k) stats::median(time[ok & ri == k]), numeric(1))
    keep <- diff(c(-Inf, cummax(times))) > 0
    if (any(!keep)) warning("Skipping non-increasing alkane times for RI ",
                            paste(indices[!keep], collapse = ", "))
    ri <- indices[keep]
    time <- times[keep]
    n <- length(ri)
    if (n < 2L) stop("Need at least two Kovats standards with increasing times")
    step <- 100 * diff(time) / diff(ri)
    data.frame(minutes = c(time[1]-step[1], time, time[n]+step[n-1L]),
               RI = c(ri[1]-100, ri, ri[n]+100))
}

.asari_gc_ri <- function(rt, model) {
    t <- rt / 60
    n <- nrow(model)
    before <- sum(t < model$minutes[2])
    after <- sum(t > model$minutes[n-1L])
    if (before + after > 0)
        warning(before, " features before and ", after, " after the standards. ",
                sum(t < model$minutes[1] | t > model$minutes[n]),
                " beyond the 100 RI extrapolation limit were capped.")
    round(stats::approx(model$minutes, model$RI, xout = t, rule = 2)$y, 2)
}

#' Profile GC-MS peaks with Asari
#'
#' @inheritParams PerformAsariPeakProfiling
#' @param kovats Optional tab-separated file with a header or data frame.
#' The first two columns give alkane retention index and measured time in minutes.
#' Can also be supplied as `Params$kovats`, but not both ways.
#' @details Asari GC process uses the same MS1 profiling settings as LC.
#' Replicate times are combined by median. Standards with non-increasing times
#' are discarded. Retention indices are linearly interpolated and extrapolation
#' is capped at 100 index units beyond either end. Feature times remain in seconds.
#' GC pseudospectrum deconvolution and library searching are separate steps.
#' @return A profiled mSet. With standards, peakfilling$asari$features includes
#' RI after detection_counts and peakfilling$asari$kovats stores the fitted model.
#' @seealso \code{\link{PerformAsariPeakProfiling}}
#' @export
PerformAsariGCPeakProfiling <- function(mSet, Params = NULL, ncore = 1L,
                                        sample_order = "auto", kovats = NULL) {
    if (!is.null(Params$kovats)) {
        if (!is.null(kovats)) stop("Supply kovats only once")
        kovats <- Params$kovats
        Params$kovats <- NULL
    }
    if (!is.null(kovats)) model <- .asari_kovats_model(kovats)
    mSet <- PerformAsariPeakProfiling(mSet, Params, ncore, sample_order)
    mSet@params$asari$workflow <- "GC"
    if (!is.null(kovats)) {
        f <- mSet@peakfilling$asari$features
        f$RI <- .asari_gc_ri(f$rt, model)
        cols <- append(setdiff(names(f), "RI"), "RI", after = match("detection_counts", names(f)))
        mSet@peakfilling$asari$features <- f[cols]
        mSet@peakfilling$asari$kovats <- model
    }
    mSet
}
