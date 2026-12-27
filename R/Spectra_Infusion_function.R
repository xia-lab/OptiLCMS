#' Import MS1 scans for direct or flow injection analysis
#'
#' @param filesPath Character vector of MS files with unique basenames.
#' @return An mSet with MS1 spectra, retention times and file names in MSnData.
#' @export
PerformInfusionImport <- function(filesPath = NA) {
    if (!is.character(filesPath) || !length(filesPath) || anyNA(filesPath) ||
        any(!file.exists(filesPath)) || any(dir.exists(filesPath)))
        stop("Provide one or more existing MS files.")
    if (anyDuplicated(basename(filesPath)))
        stop("Infusion files must have unique basenames.")

    read_file <- function(path) {
        handle <- mzR::openMSfile(path, backend = "pwiz")
        on.exit(mzR::close(handle))
        header <- mzR::header(handle)
        idx <- which(header$msLevel == 1L)
        if (!length(idx)) stop("No MS1 scans in ", path)
        scans <- mzR::peaks(handle, idx)
        if (is.matrix(scans)) scans <- list(scans)
        list(scans = scans, rt = header$retentionTime[idx],
             centroided = header$centroided[idx],
             observed = all(c("lowMZ", "highMZ", "scanWindowLowerLimit",
                              "scanWindowUpperLimit") %in% names(header)) &&
                 isTRUE(all(header$lowMZ[idx] == header$scanWindowLowerLimit[idx] &
                            header$highMZ[idx] == header$scanWindowUpperLimit[idx])),
             windows = if (all(c("scanWindowLowerLimit", "scanWindowUpperLimit") %in% names(header)))
                 cbind(header$scanWindowLowerLimit[idx], header$scanWindowUpperLimit[idx]),
             polarity = unique(header$polarity[idx]))
    }
    files <- lapply(unname(filesPath), read_file)
    polarity <- unlist(lapply(files, "[[", "polarity"))
    if (length(unique(polarity[!is.na(polarity)])) > 1L)
        stop("MS1 scans must have a single polarity.")

    mSet <- methods::new("mSet")
    mSet@MSnData <- list(scanrts_ms1 = lapply(files, "[[", "rt"),
                         scan_windows = lapply(files, "[[", "windows"),
                         window_extrema = vapply(files, "[[", logical(1), "observed"),
                         centroided = lapply(files, "[[", "centroided"),
                         scan_ms1 = lapply(files, "[[", "scans"),
                         fileNames = basename(filesPath))
    mSet
}

.infusion_number <- function(x, name, integer = FALSE) {
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x < 0 ||
        (integer && x != floor(x)))
        stop(name, " must be a non-negative ", if (integer) "integer." else "number.")
}

.infusion_groups <- function(groups, files) {
    if (is.null(groups)) return(rep("all", length(files)))
    if (is.data.frame(groups) || is.matrix(groups)) {
        if (ncol(groups) != 2L || anyDuplicated(groups[, 1L]))
            stop("Provide a two-column file/group table with unique files.")
        groups <- stats::setNames(as.character(groups[, 2L]), groups[, 1L])
    }
    if (is.list(groups)) {
        if (any(lengths(groups) != 1L)) stop("Provide one group per file.")
        groups <- vapply(groups, as.character, character(1))
    }
    if (!is.atomic(groups) || length(groups) != length(files))
        stop("Provide one group per file.")
    if (!is.null(names(groups))) groups <- groups[match(files, names(groups))]
    if (anyNA(groups) || any(!nzchar(as.character(groups))))
        stop("Missing group for one or more files.")
    as.character(groups)
}

#' Detect and align infusion peaks across files
#'
#' @param mSet An mSet returned by PerformInfusionImport.
#' @param method "cwt" for profile spectra or "KDE" for centroid spectra.
#' @param noise Intensity floor. NA uses zero for CWT. KDE estimates a floor
#'   per scan from the lower decile of positive intensities, shrinking toward
#'   100 in sparse or flat scans. Set explicitly for calibrated data.
#' @param snthresh Minimum signal-to-noise ratio.
#' @param ppm Positive mass tolerance in ppm. Caps both the mass span of
#'   a KDE candidate and the maximum pairwise mass difference for alignment.
#' @param mode KDE acquisition mode, "DIMS" or "FIA".
#' @param minScans Required supporting scans, consecutive for FIA. NULL uses
#'   two scans, or one when only one DIMS scan covers that mass.
#' @param minScanFraction Minimum proportion of covering scans supporting a DIMS ion.
#' @param bandwidth Optional positive KDE bandwidth in ppm, at most ppm.
#'   Changing this does not change preliminary grouping.
#' @param valleyRatio Propose a split when the density at a valley is at most
#'   this fraction of the smaller adjacent maximum. Zero disables valley
#'   splitting. Distinct same-scan centroids always remain separate.
#' @param scan_windows As in [PerformAsariDIMSPeakProfiling()], use "auto"
#'   for MS1 header limits, "full" to ignore window limits, or a two-column
#'   numeric matrix of lower and upper m/z bounds in acquisition order.
#'   Matrix rows repeat from the beginning of each file. When headers give
#'   observed extrema, "auto" splits clearly separated ranges or repeated
#'   bands with distinct lower and upper edges. Use explicit bounds for
#'   reproducible cut points across files with drifting observed extrema.
#' @param overlap_method "midpoint" assigns the lower half of each overlap
#'   to the lower m/z window and the midpoint and above to the higher window.
#'   "lower" or "upper" assigns the entire overlap to that window. A number
#'   from 0 to 1 specifies the lower window's fraction. "combine" retains
#'   both observations for the existing intensity calculation.
#' @details
#' Ownership is based on m/z, independent of scan order and intensity.
#' For windows 100-205 and 200-300 the default split is 202.5. There is
#' no fallback to the unassigned window. Repeated scans of a window remain
#' eligible. Nested windows are combined with a warning.
#' KDE uses the original overlapping observations for mass calibration,
#' then applies the assigned limits to detection and scan coverage. CWT
#' selects detected peaks by apex m/z. Inspect the assigned bounds in
#' `mSet@params$infusion$effective_windows`. For KDE, each file's
#' `MSnData$infusion_qc` entry reports the number of pooled observations
#' removed by the overlap rule in `excluded_by_window`.
#'
#' KDE pools centroids within each file. Exact duplicate masses in one scan
#' use the highest intensity. For automatic noise estimation the log-scale
#' weight of the lower decile is the smaller of one and (n - 1) / 100 times
#' the relative increase from the lower decile to the median, with that
#' relative increase capped at one. The remaining weight goes to 100.
#'
#' Inspired by Yu et al. (2009), doi:10.1093/bioinformatics/btp291, the
#' detector estimates excess small log-mass gaps against an exponential
#' background. Both use adjacent observations from different scans in
#' shared mass ranges. The candidate gap is twice the estimated cutoff,
#' capped at `ppm`. Chains exceeding `ppm` and repeated scan IDs are split
#' at the largest intervening gap. Without sufficient calibration evidence,
#' the gap defaults to `ppm` and the error scale and bandwidth to `ppm / 6`.
#'
#' The estimated mass error uses the median matched gap divided by
#' `sqrt(2) * qnorm(0.75)`. Automatic smoothing uses 0.9 times that scale,
#' bounded between 1 and 25 percent of `ppm`. Intensity-weighted KDE smooths
#' mass only. Each proposed component must pass the ordinary filters and
#' have at least two supporting scans. Its mean log mass must differ from
#' the other component by more than three combined standard errors, using
#' the larger of the within-component spread and estimated mass error for
#' each. This is a heuristic separation criterion. If no valley qualifies,
#' the detector tests the original group intact.
#'
#' KDE S/N is a signal-to-floor ratio. DIMS reports the median of supported
#' scan intensities. FIA integrates the largest contiguous event above a
#' lower-quintile baseline using scan times in seconds.
#' `MSnData$infusion_qc` records calibration counts, cutoff, actual gap,
#' bandwidth, fallback reason, mandatory centroid and span boundaries, and
#' proposed, accepted (`splits`) and rejected valley counts.
#' `MSnData$infusion_peaks` contains unaligned per-file peak tables.
#' @param scales Positive integer wavelet scales for CWT.
#' @param groups One label per file in input order, optionally named by file,
#'   or a two-column table of file names and labels. Defaults to one group.
#' @param ncores Positive integer number of workers (files for KDE, scans for CWT).
#' @return An mSet with MSnData$peak_matrix containing mzmed (mean m/z),
#'   mzmin, mzmax and one intensity column per file. Missing peaks are NA.
#' @export
PerformDIMSPeakProfiling <- function(mSet, method = "cwt", noise = NA,
                                     snthresh = 3, ppm = 10, scales = c(1, 4, 9),
                                     groups = NULL, ncores = 1L,
                                     mode = "DIMS", minScans = NULL, minScanFraction = 0.1,
                                     bandwidth = NULL, valleyRatio = 0.7,
                                     scan_windows = "auto", overlap_method = "midpoint") {
    files <- mSet@MSnData$fileNames
    labels <- .infusion_groups(groups, files)
    windows <- .infusion_windows(mSet@MSnData, scan_windows, overlap_method)
    detected <- .infusion_detect(mSet, method, noise, snthresh, ppm, scales, ncores,
                                 mode, minScans, minScanFraction, bandwidth, valleyRatio,
                                 windows)
    mSet@params$infusion <- list(scan_windows = scan_windows, overlap_method = overlap_method,
                                effective_windows = lapply(windows, "[[", "effective"))
    peaks <- do.call(rbind, detected)
    if (tolower(method) == "kde") {
        mSet@MSnData$infusion_qc <- stats::setNames(lapply(detected, attr, "qc"), files)
        mSet@MSnData$infusion_peaks <- stats::setNames(detected, files)
        bins <- .infusion_align(peaks, ppm)
    } else {
        mSet@MSnData$infusion_qc <- NULL
        mSet@MSnData$infusion_peaks <- NULL
        bins <- .infusion_bins(peaks$mz, ppm)
    }
    aligned <- infusionMatrix(bins, peaks$mz, peaks$sample, peaks$into, length(files))
    colnames(aligned) <- c("mzmed", "mzmin", "mzmax", files)
    mSet@MSnData$peak_matrix <- as.data.frame(aligned, optional = TRUE)
    mSet@MSnData$infusion_groups <- labels
    mSet
}

#' Save detected infusion peaks for one file
#'
#' @inheritParams PerformDIMSPeakProfiling
#' @return Invisibly, the path to the saved single-element list of peak tables.
#'   The file is named after the input with suffix _peakTable.qs in the working directory.
#' @export
PerformIndividualDIMSPeakProfiling <- function(mSet, method = "cwt", noise = NA,
                                               snthresh = 3, ppm = 10,
                                               scales = c(1, 4, 9), ncores = 1L,
                                               mode = "DIMS", minScans = NULL, minScanFraction = 0.1,
                                               bandwidth = NULL, valleyRatio = 0.7,
                                               scan_windows = "auto", overlap_method = "midpoint") {
    if (length(mSet@MSnData$scan_ms1) != 1L) stop("Expected exactly one file.")
    windows <- .infusion_windows(mSet@MSnData, scan_windows, overlap_method)
    peaks <- .infusion_detect(mSet, method, noise, snthresh, ppm, scales, ncores,
                              mode, minScans, minScanFraction, bandwidth, valleyRatio,
                              windows)
    stem <- tools::file_path_sans_ext(basename(mSet@MSnData$fileNames))
    ov_qs_save(peaks, file = paste0(stem, "_peakTable.qs"))
}

#' Deprecated infusion profiling names
#'
#' Use [PerformDIMSPeakProfiling()] to build an aligned feature matrix or
#' [PerformIndividualDIMSPeakProfiling()] to save a single-file peak table.
#' @param ... Arguments forwarded to the corresponding profiling function.
#' @return The return value of the corresponding profiling function.
#' @rdname infusion-deprecated
#' @keywords internal
#' @export
PerformInusionFeatureDection <- function(...) {
    .Deprecated("PerformDIMSPeakProfiling")
    PerformDIMSPeakProfiling(...)
}

#' @rdname infusion-deprecated
#' @export
PerformIndividualInusionFeatureDection <- function(...) {
    .Deprecated("PerformIndividualDIMSPeakProfiling")
    PerformIndividualDIMSPeakProfiling(...)
}

#' Filter aligned infusion features by sample coverage
#'
#' @param mSet An mSet with detected infusion features.
#' @param minFraction Minimum fraction of samples in at least one group.
#' @param minSamples Minimum total number of samples with a detected peak.
#' @return An mSet with the filtered MSnData$peak_matrix.
#' @export
FormatInfusionFeatureTable <- function(mSet, minFraction = 0.1, minSamples = 0) {
    .infusion_number(minFraction, "minFraction")
    .infusion_number(minSamples, "minSamples", TRUE)
    if (minFraction > 1) stop("minFraction cannot exceed one.")
    tab <- mSet@MSnData$peak_matrix
    files <- mSet@MSnData$fileNames
    if (!length(files) || is.null(tab) || !identical(colnames(tab)[-(1:3)], files))
        stop("Run PerformDIMSPeakProfiling before formatting.")
    groups <- .infusion_groups(mSet@MSnData$infusion_groups, files)
    present <- !is.na(tab[, -(1:3), drop = FALSE])
    keep <- rep(FALSE, nrow(tab))
    for (idx in split(seq_along(files), groups))
        keep <- keep | rowMeans(present[, idx, drop = FALSE]) >= minFraction
    mSet@MSnData$peak_matrix <- tab[keep & rowSums(present) >= minSamples, , drop = FALSE]
    mSet
}

# Sorted endpoints bound every member's deviation from the running mean.
# This avoids allocating a pairwise distance matrix for repeated scans.
.infusion_bins <- function(mz, ppm) {
    if (!length(mz)) return(list())
    idx <- order(mz)
    x <- mz[idx]
    starts <- logical(length(x))
    first <- 1L
    center <- x[1L]
    for (i in seq_along(x)) {
        candidate <- center + (x[i] - center) / (i - first + 1L)
        if (max(candidate - x[first], x[i] - candidate) > candidate * ppm * 1e-6) {
            starts[i] <- TRUE
            first <- i
            center <- x[i]
        } else center <- candidate
    }
    unname(split(idx, cumsum(starts)))
}

.infusion_windows <- function(data, spec, method) {
    fraction <- .dims_overlap_fraction(method)
    auto <- identical(spec, "auto")
    plans <- lapply(seq_along(data$scan_ms1), function(i) {
        idx <- seq_along(data$scan_ms1[[i]])
        if (auto) {
            raw <- data$scan_windows[[i]]
            if (!is.null(raw)) {
                if (!is.matrix(raw) || !is.numeric(raw) || !identical(dim(raw), c(length(idx), 2L)))
                    stop("Invalid MS1 window limits for ", data$fileNames[i])
                invalid <- !is.finite(raw[,1]) | !is.finite(raw[,2]) |
                           raw[,1] < 0 | raw[,1] >= raw[,2]
                raw[invalid, 1L] <- 0
                raw[invalid, 2L] <- Inf
            }
        } else {
            raw <- .asari_dims_windows(spec, NULL, idx)
        }
        effective <- raw
        if (auto && !is.null(raw) && !is.null(fraction)) {
            valid <- which(!invalid)
            observed <- data$window_extrema[[i]]
            if (is.null(observed)) {
                # Objects imported before window_extrema was recorded.
                observed <- all(vapply(valid, function(j) {
                    s <- data$scan_ms1[[i]][[j]]
                    length(s) > 0L && isTRUE(all.equal(range(s[,1], finite = TRUE),
                                                       unname(raw[j, ])))
                }, logical(1)))
            }
            assigned <- .dims_auto_windows(raw[valid, , drop = FALSE], isTRUE(observed), fraction)
            if (is.null(assigned)) effective <- NULL else effective[valid, ] <- assigned
        } else if (!auto && !is.null(raw)) {
            effective <- .asari_split_windows(raw, fraction)
        }
        list(raw = raw, effective = effective, method = method, explicit = !auto,
             split = !is.null(effective) && !identical(unname(effective), unname(raw)))
    })
    stats::setNames(plans, data$fileNames)
}

.infusion_detect <- function(mSet, method, noise, snthresh, ppm, scales, ncores,
                             mode, minScans, minScanFraction, bandwidth, valleyRatio,
                             windows) {
    scans <- mSet@MSnData$scan_ms1
    files <- mSet@MSnData$fileNames
    if (!is.list(scans) || !length(scans) || length(scans) != length(files) ||
        anyDuplicated(files) || anyNA(files) || any(!lengths(scans)))
        stop("Expected MS1 scans and a unique name for each file.")
    method <- tolower(method)
    if (length(method) != 1L || !method %in% c("cwt", "kde")) stop("Expected cwt or KDE.")
    .infusion_number(ppm, "ppm")
    .infusion_number(snthresh, "snthresh")
    .infusion_number(ncores, "ncores", TRUE)
    if (!ncores) stop("ncores must be positive.")
    if (!ppm) stop("ppm must be positive.")
    if (method == "kde") {
        if (any(unlist(mSet@MSnData$centroided) == FALSE, na.rm = TRUE))
            stop("KDE requires centroid MS1 spectra. Centroid profile data first.")
        mode <- match.arg(toupper(mode), c("DIMS", "FIA"))
        if (!is.null(minScans)) {
            .infusion_number(minScans, "minScans", TRUE)
            if (!minScans) stop("minScans must be positive.")
        }
        if (!is.null(bandwidth)) {
            .infusion_number(bandwidth, "bandwidth")
            if (!bandwidth || bandwidth > ppm) stop("Expected 0 < bandwidth <= ppm.")
        }
        .infusion_number(minScanFraction, "minScanFraction")
        .infusion_number(valleyRatio, "valleyRatio")
        if (max(minScanFraction, valleyRatio) > 1) stop("Fractions cannot exceed one.")
        if (length(noise) != 1L || !is.na(noise)) .infusion_number(noise, "noise")
        config <- list(mode = mode, minScans = minScans, fraction = minScanFraction,
                       bandwidth = bandwidth, valley = valleyRatio, noise = noise,
                       sn = snthresh, ppm = ppm)
        jobs <- lapply(seq_along(scans), function(i) {
            list(scans = scans[[i]], windows = windows[[i]],
                 rt = mSet@MSnData$scanrts_ms1[[i]], sample = i)
        })
        workers <- min(ncores, length(jobs))
        if (workers == 1L) return(lapply(jobs, .infusion_kde, config))
        cl <- parallel::makeCluster(workers)
        on.exit(parallel::stopCluster(cl))
        parallel::clusterExport(cl, c(".infusion_kde", ".infusion_pool", ".infusion_tolerance",
                                      ".infusion_modes", ".infusion_empty"),
                                envir = environment())
        return(parallel::parLapply(cl, jobs, .infusion_kde, config))
    }
    if (length(noise) == 1L && is.na(noise)) noise <- 0
    .infusion_number(noise, "noise")
    if (!requireNamespace("MassSpecWavelet", quietly = TRUE))
        stop("Install MassSpecWavelet for CWT peak detection.")
    if (!is.numeric(scales) || !length(scales) || any(!is.finite(scales)) ||
        any(scales < 1 | scales != floor(scales)))
        stop("Provide positive integer CWT scales.")
    scales <- sort(unique(scales))

    workers <- min(ncores, max(lengths(scans)))
    if (workers > 1L) {
        cl <- parallel::makeCluster(workers)
        on.exit(parallel::stopCluster(cl))
        parallel::clusterExport(cl, c(".infusion_scan", ".infusion_cwt",
                                      ".infusion_empty"), envir = environment())
    }
    lapply(seq_along(scans), function(i) {
        args <- list(method = method, noise = noise, snthresh = snthresh,
                     ppm = ppm, scales = scales)
        parts <- if (workers > 1L)
            parallel::parLapply(cl, scans[[i]], .infusion_scan, args)
        else lapply(scans[[i]], .infusion_scan, args)
        # Keep the full profile for the wavelet transform, then assign apices.
        w <- windows[[i]]$effective
        if (!is.null(w) && (windows[[i]]$split || windows[[i]]$explicit)) {
            for (j in seq_along(parts)) {
                x <- parts[[j]]
                parts[[j]] <- x[x$mz >= w[j, 1L] & x$mz <= w[j, 2L], , drop = FALSE]
            }
        }
        peaks <- do.call(rbind, parts)
        bins <- .infusion_bins(peaks$mz, ppm)
        best <- vapply(bins, function(idx) idx[which.max(peaks$sn[idx])], integer(1))
        peaks <- peaks[best, , drop = FALSE]
        peaks$sample <- rep.int(i, nrow(peaks))
        rownames(peaks) <- NULL
        peaks
    })
}

.infusion_empty <- function() {
    cols <- c("mz", "mzmin", "mzmax", "rt", "rtmin", "rtmax",
              "into", "maxo", "sn", "intf", "maxf")
    as.data.frame(matrix(numeric(), 0L, length(cols), dimnames = list(NULL, cols)))
}

.infusion_scan <- function(scan, args) {
    if (!length(scan)) return(.infusion_empty())
    if (is.data.frame(scan)) scan <- as.matrix(scan)
    if (!is.matrix(scan) || !is.numeric(scan) || ncol(scan) < 2L)
        stop("Each scan must have numeric m/z and intensity columns.")
    mz <- scan[, 1L]
    y <- scan[, 2L]
    valid <- which(is.finite(mz) & mz > 0 & is.finite(y))
    idx <- valid[order(mz[valid])]
    mz <- mz[idx]
    y <- pmax(0, y[idx])
    if (!any(y > args$noise)) return(.infusion_empty())
    peaks <- .infusion_cwt(mz, y, args)
    peaks[which(peaks$sn >= args$snthresh & peaks$maxo > args$noise), , drop = FALSE]
}

.infusion_cwt <- function(mz, y, args) {
    if (length(y) < 3L || diff(range(y)) == 0) return(.infusion_empty())
    # Pad short profiles so the wavelet transform has enough support.
    pad <- max(0, ceiling((max(64, 4 * max(args$scales)) - length(y)) / 2))
    signal <- c(numeric(pad), y, numeric(pad))
    info <- MassSpecWavelet::peakDetectionCWT(signal, scales = args$scales,
                                               SNR.Th = args$snthresh)$majorPeakInfo
    # peakIndex contains selected ridges, while scale and SNR cover all ridges.
    pos <- info$peakIndex - pad
    pos <- pos[which(pos >= 1L & pos <= length(y))]
    if (!length(pos)) return(.infusion_empty())
    ridge <- names(pos)
    width <- floor(info$peakScale[ridge])
    left <- pmax(1L, pos - width)
    right <- pmin(length(y), pos + width)
    windows <- Map(seq.int, left, right)
    data.frame(mz = mz[pos], mzmin = mz[left], mzmax = mz[right],
               rt = -1, rtmin = -1, rtmax = -1,
               into = vapply(windows, function(i) sum(y[i]), numeric(1)),
               maxo = vapply(windows, function(i) max(y[i]), numeric(1)),
               sn = info$peakSNR[ridge], intf = NA_real_, maxf = info$peakValue[ridge],
               row.names = NULL)
}

# Log-mass differences times 1e6 approximate relative errors in ppm.
.infusion_pool <- function(scans, noise, limits = NULL) {
    floor <- numeric(length(scans))
    observations <- lapply(seq_along(scans), function(i) {
        s <- scans[[i]]
        if (!length(s)) s <- matrix(numeric(), 0L, 2L)
        if (is.data.frame(s)) s <- as.matrix(s)
        if (!is.matrix(s) || !is.numeric(s) || ncol(s) < 2L)
            stop("Each centroid scan must have numeric m/z and intensity columns.")
        x <- s[, 1L]
        y <- s[, 2L]
        valid <- is.finite(x) & x > 0 & is.finite(y) & y > 0
        if (!is.null(limits)) valid <- valid & x >= limits[i, 1L] & x <= limits[i, 2L]
        x <- x[valid]
        y <- y[valid]
        # Exact duplicate records cannot supply independent scan evidence.
        # Keep the strongest record at an identical mass, never their sum.
        if (anyDuplicated(x)) {
            ord <- order(y, decreasing = TRUE)
            unique_mz <- ord[!duplicated(x[ord])]
            x <- x[unique_mz]
            y <- y[unique_mz]
        }
        level <- noise
        if (is.na(level)) {
            level <- 100
            if (length(y) > 1L) {
                q <- stats::quantile(y, c(0.1, 0.5), names = FALSE)
                # Shrink a poorly sampled or flat lower tail towards the
                # sparse-scan default. No abrupt switch at 20 observations.
                contrast <- min(1, (q[2] - q[1]) / q[1])
                weight <- min(1, (length(y) - 1) * contrast / 100)
                if (weight == 1) {
                    level <- q[1]
                } else if (weight > 0) {
                    level <- exp((1 - weight) * log(level) + weight * log(q[1]))
                }
            }
        }
        floor[i] <<- level
        take <- which(y > level)
        cbind(mz = x[take], y = y[take], scan = rep.int(i, length(take)))
    })
    p <- do.call(rbind, observations)
    p <- p[order(p[, "mz"]), , drop = FALSE]
    list(mz = p[, "mz"], y = p[, "y"], scan = p[, "scan"], floor = floor,
         mass = log(p[, "mz"]) * 1e6)
}

.infusion_tolerance <- function(p, ppm) {
    # Fit both the background and the excess to *cross-scan* gaps in
    # shared acquisition ranges. Single-window ions provide no calibration.
    right <- which(diff(p$scan) != 0) + 1L
    if (!is.null(p$windows) && length(right)) {
        w <- p$windows
        left <- right - 1L
        common <- p$mz[left] >= w[p$scan[right], 1L] &
                  p$mz[right] <= w[p$scan[left], 2L]
        right <- right[common]
    }
    gaps <- p$mass[right] - p$mass[right - 1L]
    tail <- gaps[gaps > ppm] - ppm
    near <- gaps[gaps <= ppm]
    result <- list(cutoff = ppm, adaptive = FALSE, rate = NA_real_,
                   near_pairs = length(near), background_pairs = length(tail),
                   error_ppm = NA_real_, fallback = "insufficient shared coverage")
    if (length(tail) < 30L || length(near) < 30L) return(result)

    # Exponential background spacing is memoryless above the ppm limit.
    # Extrapolate its tail and test for excess counts near zero.
    rate <- log(2) / stats::median(tail)
    edges <- seq(0, ppm, length.out = 21L)
    expected <- length(tail) * -diff(exp(rate * (ppm - edges)))
    observed <- tabulate(pmin(20L, 1L + floor(near * 20 / ppm)), 20L)
    result$rate <- rate
    result$edges <- edges
    result$observed <- observed
    result$expected <- expected
    result$fallback <- "no clear near-zero excess"
    if (any(!is.finite(expected))) return(result)
    excess <- observed > pmax(1.5 * expected, expected + 2 * sqrt(expected))
    if (!any(excess[1:3])) return(result)
    last <- which(excess)[1L]
    while (last < 20L && any(excess[(last + 1L):min(last + 2L, 20L)]))
        last <- last + 1L

    # Robust typical mass error from the absolute difference of two
    # observations. The normal-reference scale is a bandwidth heuristic,
    # not a requirement on the shape of either the ion or elution trace.
    matched <- near[near <= edges[last + 1L]]
    if (length(matched) < 10L) return(result)
    result$cutoff <- edges[last + 1L]
    result$error_ppm <- stats::median(matched) / (sqrt(2) * stats::qnorm(0.75))
    result$adaptive <- TRUE
    result$fallback <- NA_character_
    result
}

# Only mass is smoothed. The Gaussian kernel imposes no chromatographic shape.
.infusion_modes <- function(mass, intensity, bw, ratio) {
    x <- mass - mass[1L]
    # Gaussian components contained within two bandwidths are unimodal.
    if (ratio == 0 || max(x) <= 2 * bw) return(numeric())
    # A coarse grid can move a valley past a nearby centroid. Include
    # both three-bandwidth margins when setting the grid resolution.
    grid <- min(16384, max(1024, ceiling(128 * (max(x) / bw + 6))))
    d <- stats::density(x, weights = intensity / sum(intensity), bw = bw,
                        from = -3 * bw, to = max(x) + 3 * bw, n = grid)
    peaks <- which(diff(sign(diff(d$y))) < 0) + 1L
    peaks <- peaks[d$y[peaks] > max(d$y) * 1e-8]
    cuts <- numeric()
    if (length(peaks) < 2L) return(cuts)
    for (i in seq_len(length(peaks) - 1L)) {
        span <- peaks[i]:peaks[i + 1L]
        low <- span[which.min(d$y[span])]
        if (d$y[low] <= ratio * min(d$y[peaks[c(i, i + 1L)]]))
            cuts <- c(cuts, d$x[low] + mass[1L])
    }
    cuts
}

.infusion_kde <- function(job, config) {
    n <- length(job$scans)
    rt <- job$rt
    required <- config$minScans
    if (is.null(required)) required <- if (config$mode == "DIMS") 1L else 2L
    if (config$mode == "FIA" && (n < 2L || !is.numeric(rt) || length(rt) != n ||
               any(!is.finite(rt)) || any(diff(rt) <= 0))) {
        stop("FIA requires at least two strictly increasing MS1 retention times.")
    }
    plan <- job$windows
    p <- .infusion_pool(job$scans, config$noise, if (plan$explicit) plan$raw)
    # Both observations inform the mass error, even when just one will
    # contribute to quantification. Do not recalibrate on cropped scans.
    p$windows <- plan$raw
    fit <- .infusion_tolerance(p, config$ppm)
    w <- plan$effective
    excluded <- 0L
    if (plan$split) {
        keep <- p$mz >= w[p$scan, 1L] & p$mz <= w[p$scan, 2L]
        excluded <- sum(!keep)
        for (field in c("mass", "mz", "scan", "y")) p[[field]] <- p[[field]][keep]
    }
    p$windows <- if (!is.null(w) && nrow(unique(w)) > 1L) w
    # The candidate gap, smoothing bandwidth and cross-file tolerance
    # serve different purposes. Changing the bandwidth must not move a
    # preliminary boundary or change the uncertainty used to test a split.
    gap <- min(config$ppm, 2 * fit$cutoff)
    config$error <- if (fit$adaptive) fit$error_ppm else config$ppm / 6
    bw <- config$bandwidth
    if (is.null(bw)) {
        bw <- if (fit$adaptive) 0.9 * fit$error_ppm else config$ppm / 6
        bw <- max(config$ppm / 100, min(config$ppm / 4, bw))
    }
    result <- infusionCandidates(p, as.numeric(rt), config, required, gap, bw, .infusion_modes)
    peaks <- as.data.frame(result$peaks)
    # Retain the historical column order for serialized empty peak tables.
    support <- if (nrow(peaks)) c("nscans", "available") else c("available", "nscans")
    names(peaks) <- c(names(.infusion_empty()), support)
    peaks$sample <- rep.int(job$sample, nrow(peaks))
    attr(peaks, "qc") <- c(fit, list(mode = config$mode, bandwidth = bw, gap = gap,
                                    noise = p$floor, minScans = config$minScans,
                                    overlap_method = plan$method, effective_windows = w,
                                    excluded_by_window = excluded,
                                    overlap_config = if (plan$split) config,
                                    segmented = !is.null(p$windows),
                                    singletons = sum(peaks$nscans == 1L),
                                    observations = length(p$mz), evaluated = result$evaluated,
                                    proposed = result$proposed, splits = result$splits,
                                    rejected = result$proposed - result$splits,
                                    centroid_splits = result$centroid_splits,
                                    span_splits = result$span_splits,
                                    candidates = result$candidates,
                                    retained = nrow(peaks)))
    peaks
}

# Complete linkage limits the entire mass span. Forbid two peaks from the
# same file in an aligned feature, even if both lie inside the ppm window.
.infusion_align <- function(peaks, ppm) {
    if (!nrow(peaks)) return(list())
    ord <- order(peaks$mz)
    x <- log(peaks$mz) * 1e6
    resolve <- function(idx) {
        sample <- peaks$sample[idx]
        if (length(unique(sample)) == 1L) return(as.list(idx))
        distance <- stats::dist(x[idx])
        same <- stats::dist(sample) == 0
        distance[same] <- ppm + 1
        tree <- stats::hclust(distance, method = "complete")
        bins <- split(idx, stats::cutree(tree, h = ppm))
        bins[order(vapply(bins, function(i) mean(peaks$mz[i]), numeric(1)))]
    }
    infusionRegions(ord, x, peaks$sample, ppm, resolve)
}
