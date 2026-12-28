# Infusion diagnostics use the active device, including a caller's mfrow layout.
.infusion_plot_files <- function(data, files, xlim) {
    filenames <- data$fileNames
    if (!length(filenames))
        stop("Import MS1 files with PerformInfusionImport first.")
    if (!is.null(xlim) && (!is.numeric(xlim) || length(xlim) != 2L ||
                          any(!is.finite(xlim)) || xlim[1L] >= xlim[2L]))
        stop("xlim must contain two increasing, finite m/z values.")
    if (is.null(files)) return(seq_along(filenames))
    if (is.character(files)) files <- match(files, filenames)
    if (!is.numeric(files) || !length(files) || any(!is.finite(files)) ||
        any(files != floor(files) | files < 1 | files > length(filenames)) || anyDuplicated(files))
        stop("Select files by unique file names or one-based indices.")
    as.integer(files)
}

.infusion_plot_windows <- function(data, i) {
    n <- if (is.null(data$scan_indices)) length(data$scan_ms1[[i]]) else length(data$scan_indices[[i]])
    bounds <- data$scan_windows[[i]]
    if (is.null(bounds)) bounds <- matrix(NA_real_, n, 2L)
    if (!is.matrix(bounds) || !is.numeric(bounds) || !identical(dim(bounds), c(n, 2L)))
        stop("Invalid scan windows for ", data$fileNames[i])
    missing <- !is.finite(bounds[, 1L]) | !is.finite(bounds[, 2L]) |
        bounds[, 1L] < 0 | bounds[, 2L] <= bounds[, 1L]
    if (any(missing)) scans <- .infusion_scans(data, i)
    for (j in which(missing)) {
        mz <- if (length(scans[[j]])) scans[[j]][, 1L] else numeric()
        mz <- mz[is.finite(mz) & mz > 0]
        bounds[j, ] <- if (length(mz)) range(mz) else NA_real_
    }
    low <- bounds[, 1L]
    high <- bounds[, 2L]
    overlap <- rep(NA_real_, n)
    if (n > 1L) {
        overlap[-1L] <- pmax(0, pmin(high[-1L], high[-n]) - pmax(low[-1L], low[-n]))
    }
    data.frame(file = rep(data$fileNames[i], n), scan = seq_len(n),
               low = low, high = high, width = high - low, overlap_previous = overlap,
               source = ifelse(is.na(low), "missing", ifelse(missing, "observed", "header")))
}

.infusion_plot_title <- function(title, subtitle) {
    graphics::title(main = title, adj = 0, line = 1.6, cex.main = 1.12)
    graphics::mtext(subtitle, side = 3, adj = 0, line = 0.3, cex = 0.82)
}

#' Plot MS1 scan windows across infusion files
#'
#' @param mSet An mSet from [PerformInfusionImport()].
#' @param files Optional file names or one-based indices. The default uses
#'   all files. Within each scan, lines follow selection order from top to bottom.
#' @param xlim Optional increasing m/z limits for zooming.
#' @details Scan numbers are one-based MS1 positions within each file.
#'   Bounds come from the file header, falling back to the observed m/z range
#'   for missing or invalid limits. Even header limits can be empirical extrema.
#'   Single-mass scans are drawn as points. Scans without bounds or data are
#'   omitted from the plot but retained in the table.
#' @return Invisibly, a data frame of all selected scan windows, their widths,
#'   overlap with the previous scan in m/z units, and the source of the bounds.
#'   The first scan in each file has no previous overlap.
#' @seealso [PlotInfusionOverlap()]
#' @export
PlotInfusionScanWindows <- function(mSet, files = NULL, xlim = NULL) {
    data <- .infusion_ms1(.infusion_upgrade(mSet))
    ids <- .infusion_plot_files(data, files, xlim)
    w <- do.call(rbind, lapply(ids, function(i) .infusion_plot_windows(data, i)))
    if (!any(is.finite(w$low))) stop("No scan bounds or observed masses to plot.")
    if (is.null(xlim)) xlim <- range(w$low, w$high, na.rm = TRUE)
    n <- length(ids)
    offset <- (match(w$file, data$fileNames[ids]) - (n + 1) / 2) * 0.68 / n
    y <- w$scan + offset
    colors <- c("#027C77", "#2362A0")[1L + w$scan %% 2L]
    last <- max(w$scan)
    ticks <- if (last <= 12L) seq_len(last) else pretty(c(1, last), n = 8)
    old <- graphics::par(las = 1, fg = "#153148", col.axis = "#153148",
                         col.lab = "#153148", col.main = "#153148")
    on.exit(graphics::par(old))
    graphics::plot(NA, xlim = xlim, ylim = c(last + 0.5, 0.5), yaxt = "n",
                   xlab = "Observed m/z", ylab = "MS1 scan", bty = "n")
    graphics::axis(2, at = ticks[ticks >= 1 & ticks <= last])
    graphics::segments(w$low, y, w$high, y, col = colors, lwd = 2.1, lend = "butt")
    point <- which(w$width == 0)
    graphics::points(w$low[point], y[point], col = colors[point], pch = 16)
    label <- if (n == 1L) data$fileNames[ids] else sprintf("%d files, one line per file at each scan", n)
    .infusion_plot_title("Infusion scan windows",
                         sprintf("%s. Window widths span %.2f to %.2f m/z.", label,
                                 min(w$width, na.rm = TRUE), max(w$width, na.rm = TRUE)))
    invisible(w)
}

.infusion_pair_labels <- function(scans, noise, p) {
    labels <- rep(NA_character_, nrow(p))
    if (!nrow(p) || length(noise) != length(scans)) return(labels)
    # The retained mass intervals are disjoint and sorted. Look up the
    # original centroids because header limits can round off a boundary ion.
    hits <- integer(nrow(p))
    first <- integer(nrow(p))
    for (j in seq_along(scans)) {
        s <- scans[[j]]
        if (!length(s)) next
        mz <- s[, 1L]
        y <- s[, 2L]
        mz <- mz[is.finite(mz) & is.finite(y) & y > noise[j]]
        k <- findInterval(mz, p$mzmin)
        idx <- which(k > 0L)
        inside <- mz[idx] <= p$mzmax[k[idx]]
        peaks <- unique(k[idx[inside]])
        if (!length(peaks)) next
        hits[peaks] <- hits[peaks] + 1L
        new <- peaks[hits[peaks] == 1L]
        first[new] <- j
        paired <- peaks[hits[peaks] == 2L]
        labels[paired] <- paste(first[paired], j, sep = "+")
    }
    # More than two scans can pass the floor but only two pass S/N.
    # The original peak table does not identify which two in that case.
    labels[hits != 2L] <- NA_character_
    labels
}

.infusion_plot_pairs <- function(data, i, xlim, threshold, original) {
    peaks <- data$infusion_peaks[[i]]
    qc <- data$infusion_qc[[i]]
    if (is.null(peaks) || !identical(qc$mode, "DIMS"))
        stop("Run PerformDIMSPeakProfiling with method = 'KDE' and mode = 'DIMS' first.")
    # Compare the original pair, even when one side was excluded from the
    # reported matrix. Only reprocess the selected files, on demand.
    scans <- .infusion_scans(data, i)
    if (!is.null(qc$overlap_config)) {
        job <- list(scans = scans, windows = original[[i]], sample = i)
        peaks <- .infusion_kde(job, qc$overlap_config)
    }
    if (!is.null(xlim))
        peaks <- peaks[peaks$mz >= xlim[1L] & peaks$mz <= xlim[2L], , drop = FALSE]
    p <- peaks[peaks$nscans == 2L, , drop = FALSE]
    # For two supporting scans the DIMS median is the arithmetic mean of
    # the two scan totals. This identity does not hold for FIA areas or n > 2.
    high <- p$maxo
    low <- p$into - (high - p$into)
    if (any(!is.finite(low) | !is.finite(high) | low <= 0 | high < low))
        stop("Cannot recover positive scan intensities for ", data$fileNames[i])
    ratio <- high / low
    windows <- .infusion_pair_labels(scans, qc$noise, p)
    pairs <- data.frame(file = rep(data$fileNames[i], nrow(p)), scans = windows,
                        mz = p$mz, lower = low, higher = high, ratio = ratio,
                        flagged = ratio >= threshold)
    list(pairs = pairs, multiple = sum(peaks$nscans > 2L))
}

.infusion_ratio_summary <- function(ratio, threshold) {
    data.frame(pairs = length(ratio), flagged = sum(ratio >= threshold),
               median_ratio = stats::median(ratio),
               max_ratio = if (length(ratio)) max(ratio) else NA_real_)
}

#' Plot intensity disagreement between overlapping infusion scans
#'
#' @param mSet An mSet after [PerformDIMSPeakProfiling()] with
#'   `method = "KDE"` and `mode = "DIMS"`.
#' @param files Optional file names or one-based indices. The default uses all files.
#' @param xlim Optional increasing feature m/z limits for zooming.
#' @param threshold Highlight ratios greater than or equal to this value
#'   (default 5). Must be at least one. Does not filter peaks.
#' @param logRatio Use a logarithmic ratio axis for wide intensity ranges.
#' @details Each point represents a retained per-file feature supported by
#'   exactly two scans, before cross-file alignment and prevalence filtering.
#'   If profiling assigned an overlap to one side, the plot recomputes
#'   the selected files with `overlap_method = "combine"` to compare the
#'   original measurements. This leaves the profiled feature matrix unchanged.
#'   For two DIMS scan totals the median is their mean, so the lower intensity
#'   is twice the median minus the maximum. The ratio is higher divided by lower.
#'   Dashed lines show the median ratio and the highlight threshold.
#'   Features with more than two supporting scans cannot be reconstructed
#'   from these summaries and are counted separately. Limits apply to both
#'   the plot and the summaries.
#' @return Invisibly, a list with `pairs`, `summary`, `by_file`, `by_window`,
#'   and `threshold`. The window summary groups by one-based scan positions
#'   across selected files. Ambiguous scan labels are NA in `pairs` and omitted
#'   from `by_window`. The per-file table counts excluded features supported
#'   by more than two scans in `multiple`.
#' @seealso [PlotInfusionScanWindows()]
#' @export
PlotInfusionOverlap <- function(mSet, files = NULL, threshold = 5, xlim = NULL,
                                logRatio = FALSE) {
    mSet <- .infusion_upgrade(mSet)
    data <- .infusion_ms1(mSet)
    data$infusion_peaks <- mSet@peakfilling$infusion_peaks
    data$infusion_qc <- mSet@peakfilling$infusion_qc
    ids <- .infusion_plot_files(data, files, xlim)
    .infusion_number(threshold, "threshold")
    if (threshold < 1) stop("threshold must be at least one.")
    if (!is.logical(logRatio) || length(logRatio) != 1L || is.na(logRatio))
        stop("logRatio must be TRUE or FALSE.")
    original <- NULL
    if (any(vapply(data$infusion_qc[ids], function(q) !is.null(q$overlap_config), logical(1))))
        original <- .infusion_windows(data, mSet@params$infusion$scan_windows, "combine")
    parts <- lapply(ids, function(i) .infusion_plot_pairs(data, i, xlim, threshold, original))
    pairs <- do.call(rbind, lapply(parts, "[[", "pairs"))
    summary <- .infusion_ratio_summary(pairs$ratio, threshold)
    by_file <- do.call(rbind, lapply(seq_along(parts), function(k) {
        part <- parts[[k]]
        data.frame(file = data$fileNames[ids[k]], .infusion_ratio_summary(part$pairs$ratio, threshold),
                   multiple = part$multiple)
    }))
    ratios <- split(pairs$ratio, pairs$scans)
    by_window <- if (length(ratios)) {
        data.frame(scans = names(ratios), row.names = NULL,
                   do.call(rbind, lapply(ratios, .infusion_ratio_summary, threshold)))
    } else data.frame(scans = character(), summary[FALSE, ])
    result <- list(pairs = pairs, summary = summary, by_file = by_file,
                   by_window = by_window, threshold = threshold)

    old <- graphics::par(las = 1, fg = "#153148", col.axis = "#153148",
                         col.lab = "#153148", col.main = "#153148")
    on.exit(graphics::par(old))
    heading <- "Intensity disagreement in overlapping windows"
    if (!nrow(pairs)) {
        graphics::plot.new()
        .infusion_plot_title(heading, "No features supported by exactly two scans in this selection.")
        graphics::text(0.5, 0.5, sprintf("Features with more than two supporting scans: %d",
                                        sum(by_file$multiple)))
        return(invisible(result))
    }
    if (is.null(xlim)) xlim <- range(pairs$mz)
    graphics::plot(NA, xlim = xlim, ylim = c(1, max(1.1, threshold, ceiling(summary$max_ratio))),
                   log = if (logRatio) "y" else "",
                   xlab = "Feature m/z", ylab = "Higher / lower intensity", bty = "l")
    graphics::abline(h = c(threshold, summary$median_ratio),
                     col = c("#C9542B", "#027C77"), lty = 2)
    graphics::points(pairs$mz, pairs$ratio, pch = 16,
                     col = ifelse(pairs$flagged, "#C9542B92", "#027C7780"))
    .infusion_plot_title(heading, sprintf(
        "%d of %d pairs differ by at least %g-fold. Median ratio %.2f.",
        summary$flagged, summary$pairs, threshold, summary$median_ratio))
    invisible(result)
}
