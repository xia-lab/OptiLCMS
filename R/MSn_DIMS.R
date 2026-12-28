# Feature row numbers are no longer valid after profiling or filtering again.
.dims_reset_ms2 <- function(mSet) {
    if (!is.null(mSet@MSnData$dims_dda)) {
        mSet@MSnData[c("dims_dda", "peak_mtx", "ion_mode", "acquisitionMode", "database_path")] <- NULL
        mSet@MSnResults[c("dims_dda", "Concensus_spec", "DBMatchRes", "DBAnnoteRes")] <- NULL
    }
    mSet
}

# Direct infusion DDA has precursor selections but no chromatographic peak
# boundaries. Preserve the original feature row numbers for the native search.
.dims_dda_targets <- function(mSet) {
    d <- mSet@peakfilling
    raw <- .infusion_ms1(mSet)
    if (identical(mSet@params$asari$workflow, "DIMS")) {
        a <- mSet@peakfilling$asari
        mz <- a$features$mz
        area <- a$area
        shift <- a$mass_shift_ppm
        limits <- mSet@params$asari$effective_windows
        groups <- Biobase::pData(mSet@rawOnDisk)$sample_group
    } else if (!is.null(d$peak_matrix)) {
        mz <- d$peak_matrix$mzmed
        area <- as.matrix(d$peak_matrix[, -(1:3), drop = FALSE])
        if (!identical(colnames(area), raw$fileNames))
            stop("Infusion feature columns must match the imported sample order.")
        shift <- numeric(ncol(area))
        limits <- mSet@params$infusion$effective_windows
        groups <- d$infusion_groups
    } else {
        stop("Run PerformDIMSPeakProfiling() or PerformAsariDIMSPeakProfiling() first.")
    }
    if (!length(mz)) stop("No DI-MS features to search.")
    if (!is.numeric(mz) || any(!is.finite(mz) | mz <= 0) ||
        nrow(area) != length(mz) || length(shift) != ncol(area) || any(!is.finite(shift)))
        stop("Invalid DI-MS feature masses, sample columns or mass shifts.")
    targets <- cbind(mzmin = mz, mzmax = mz, rtmin = NA_real_, rtmax = NA_real_)
    rownames(targets) <- rownames(area)
    list(peaks = targets, area = area, files = raw$source_files, limits = limits,
         ms1 = raw$scan_indices, scans = raw$scan_ms1, shift = shift,
         polarity = raw$ion_mode, groups = groups)
}

# Independent batches have no correspondence between intensity columns and
# DDA files. Retain the caller's feature order for consensus and export.
.dims_target_matrix <- function(targetFeatures) {
    x <- targetFeatures
    if (is.numeric(x) && is.null(dim(x))) x <- cbind(mz = x)
    if (methods::is(x, "DataFrame")) x <- as.data.frame(x)
    if (!(is.matrix(x) || is.data.frame(x)) || !nrow(x) || !ncol(x))
        stop("targetFeatures must be a nonempty MS1 feature table or numeric m/z vector.")

    fields <- gsub("[^a-z0-9]", "", tolower(colnames(x)))
    center <- match(c("mzmed", "mz"), fields, nomatch = 0L)
    bounds <- match(c("mzmin", "mzmax"), fields)
    if (any(center > 0L)) {
        mz <- x[, center[center > 0L][1L], drop = TRUE]
    } else if (ncol(x) == 1L) {
        mz <- x[, 1L, drop = TRUE]
    } else {
        # Also accept the unnamed DDA target layout of PerformMSnImport.
        if (is.null(colnames(x)) && ncol(x) %in% c(2L, 4L)) bounds <- 1:2
        if (anyNA(bounds))
            stop("targetFeatures needs an mzmed or mz column, or mzmin and mzmax.")
        low <- x[, bounds[1L], drop = TRUE]
        high <- x[, bounds[2L], drop = TRUE]
        if (!is.numeric(low) || !is.numeric(high) ||
            any(!is.finite(low) | !is.finite(high) | low <= 0 | low > high))
            stop("Invalid m/z bounds in targetFeatures.")
        mz <- low + (high - low) / 2
    }
    if (!is.numeric(mz) || any(!is.finite(mz) | mz <= 0))
        stop("targetFeatures must contain finite positive numeric precursor masses.")
    peaks <- cbind(mzmin = mz, mzmax = mz, rtmin = NA_real_, rtmax = NA_real_)
    rownames(peaks) <- rownames(x)
    peaks
}

# Paired samples restrict the search to detected features. Independent
# acquisitions can share a single sorted index into the full target list.
.dims_dda_match <- function(precursor, mz, area, ppm, rows = NULL) {
    if (is.null(rows)) {
        rows <- which(is.finite(area) & area > 0)
        rows <- rows[order(mz[rows])]
    }
    if (!length(rows)) return(rep.int(NA_integer_, length(precursor)))
    pos <- findInterval(precursor, mz[rows])
    left <- rows[pmax(1L, pos)]
    right <- rows[pmin(length(rows), pos + 1L)]
    dl <- abs(precursor - mz[left]) / mz[left]
    dr <- abs(precursor - mz[right]) / mz[right]
    best <- ifelse(dl <= dr, left, right)
    best[!is.finite(precursor) | pmin(dl, dr) > ppm * 1e-6] <- NA_integer_
    best
}

.dims_dda_file <- function(path, sample, targets, ppm) {
    ms <- mzR::openMSfile(path, backend = "pwiz")
    on.exit(mzR::close(ms))
    h <- mzR::header(ms)
    ms1 <- which(h$msLevel == 1L)
    ms2 <- which(h$msLevel == 2L)
    independent <- is.null(targets$area)
    paired <- !independent && sample <= ncol(targets$area)
    correction <- if (paired) 1 + targets$shift[sample] * 1e-6 else 1
    scans <- if (paired) targets$scans[[sample]]
    if (independent && length(ms1)) {
        # Only the DDA acquisition's own survey scans can supply isotope
        # evidence. Pure MS2 files are valid and have no isotope component.
        scans <- mzR::peaks(ms, ms1)
        if (is.matrix(scans)) scans <- list(scans)
    } else if (paired && !is.null(targets$ms1)) {
        # Both profilers index MS1 on disk. A separate DDA acquisition
        # need not have the same MS1 scan count or acquisition windows.
        source <- targets$files[sample]
        raw <- ms
        if (source != path) {
            if (!file.exists(source))
                stop("The profiled MS1 file is unavailable: ", source)
            raw <- mzR::openMSfile(source, backend = "pwiz")
            on.exit(mzR::close(raw), add = TRUE)
        }
        scans <- mzR::peaks(raw, targets$ms1[[sample]])
        if (is.matrix(scans)) scans <- list(scans)
    }
    # Keep the original MS1 data intact. Use the same calibrated mass axis
    # and stitched scan ranges for the isotope component of the search.
    limits <- if (paired) targets$limits[[sample]]
    if (!is.null(limits) && length(scans) != nrow(limits))
        stop("MS1 scan count does not match the profiled windows for ", path)
    scans <- lapply(seq_along(scans), function(j) {
        x <- scans[[j]]
        if (!is.null(limits))
            x <- x[x[, 1] >= limits[j, 1] & x[, 1] <= limits[j, 2], , drop = FALSE]
        if (correction != 1) x[, 1] <- x[, 1] / correction
        x
    })
    result <- list(scans = scans, polarity = h$polarity[c(ms1, ms2)], n = length(ms2))
    if (!length(ms2)) return(result)
    mz <- h$precursorMZ[ms2] / correction
    rows <- if (paired) {
        .dims_dda_match(mz, targets$peaks[, 1], targets$area[, sample], ppm)
    } else {
        .dims_dda_match(mz, targets$peaks[, 1], NULL, ppm, targets$all_rows)
    }
    keep <- which(!is.na(rows))
    if (!length(keep)) return(result)
    idx <- ms2[keep]
    if (any(h$centroided[idx] == FALSE, na.rm = TRUE))
        stop("Centroid the DDA MS2 spectra before searching ", path)
    spectra <- mzR::peaks(ms, idx)
    if (is.matrix(spectra)) spectra <- list(spectra)
    spectra <- lapply(spectra, function(x) {
        x <- x[is.finite(x[,1]) & x[,1] > 0 & is.finite(x[,2]) & x[,2] > 0, 1:2, drop = FALSE]
        x[order(x[,1]), , drop = FALSE]
    })
    tic <- vapply(spectra, function(x) sum(x[,2]), numeric(1))
    # One representative spectrum per sample and feature. Repeated DDA
    # selections should not give one sample extra weight in the consensus.
    ranked <- order(tic, decreasing = TRUE)
    use <- ranked[!duplicated(rows[keep][ranked]) & tic[ranked] > 0]
    if (!length(use)) return(result)
    result$map <- data.frame(feature = rows[keep[use]], sample = sample,
                             scan = idx[use], precursor = mz[keep[use]], tic = tic[use])
    # Keep the precursor measurement separate from the MS2 fragment TIC.
    result$precursor_intensity <- if (is.null(h$precursorIntensity))
        rep(NA_real_, length(use)) else h$precursorIntensity[idx[use]]
    result$spectra <- spectra[use]
    result
}

#' Import direct infusion DDA spectra for profiled MS1 features
#'
#' @param mSet Result of [PerformDIMSPeakProfiling()] or [PerformAsariDIMSPeakProfiling()].
#'   Optional when supplying `targetFeatures`.
#' @param ms2_files Centroided DDA file paths or a directory of mzML or mzXML files.
#'   Without `targetFeatures`, supply one file per profiled sample in column
#'   order or omit to use the original acquisition paths.
#' @param ppm1 Positive precursor matching tolerance in ppm.
#' @param blank_files Additional centroided DDA blank files outside the MS1
#'   profile. These are matched to the complete target list without mass shift
#'   correction. Do not repeat blanks already included in the profile.
#' @param targetFeatures Independent MS1 targets. Supply a numeric m/z vector,
#'   a peak matrix, a data frame or a FeatureGroupTable. Uses `mzmed` or
#'   `mz`, otherwise the midpoint of `mzmin` and `mzmax`. Unnamed two- or
#'   four-column matrices use the first two columns as m/z bounds.
#' @param filesPath Alias for `ms2_files`, as in [PerformMSnImport()].
#' @details With `targetFeatures`, each DDA precursor is matched to the nearest
#'   target mass within `ppm1`, regardless of MS1 sample count or intensities.
#'   Explicit targets take precedence over the features in `mSet`. Row order
#'   and row names are preserved. No MS1 source files are needed. Only survey
#'   scans in the DDA files contribute to isotope scoring.
#'
#'   Without explicit targets, each precursor is matched to the nearest feature
#'   detected in its paired sample, using Asari mass corrections where applicable.
#'   In both modes the scan with the largest total fragment intensity
#'   represents each feature in each file.
#'   All subsequent stages use the imported data in memory.
#' @return An mSet with representative spectra, one-based scan and feature
#'   indices, paths and available MS1 scans in `MSnData$dims_dda`. Its
#'   `precursor_intensity` vector stores the DDA precursor intensity for
#'   each selection, when reported by the acquisition file.
#'   `MSnData$peak_mtx` holds the precursor masses in target row order.
#' @examples
#' \dontrun{
#' files <- list.files("optimized", pattern = "[.]mzXML$", full.names = TRUE)
#' ms1 <- PerformDIMSPeakProfiling(PerformInfusionImport(files), method = "KDE")
#' ms2 <- PerformDIMSnImport(filesPath = "dda/POS/1",
#'                          targetFeatures = ms1@peakfilling$peak_matrix)
#' ms2 <- PerformDIMSnBlankSubtraction(ms2)
#' ms2 <- PerformSpectrumConsenus(ms2, ppm2 = 15)
#' }
#' @seealso [PerformDIMSnBlankSubtraction()]
#' @export
PerformDIMSnImport <- function(mSet = NULL, ms2_files = NULL, ppm1 = 5, blank_files = NULL,
                               targetFeatures = NULL, filesPath = NULL) {
    .infusion_number(ppm1, "ppm1")
    if (!ppm1) stop("ppm1 must be positive.")
    if (!is.null(filesPath)) {
        if (!is.null(ms2_files)) stop("Supply either filesPath or ms2_files, not both.")
        ms2_files <- filesPath
    }
    independent <- !is.null(targetFeatures)
    if (is.null(mSet)) {
        if (!independent) stop("Supply a profiled mSet or targetFeatures.")
        mSet <- methods::new("mSet")
    }
    if (!methods::is(mSet, "mSet")) stop("Expected an mSet object.")
    mSet <- .infusion_upgrade(mSet)
    if (independent) {
        targets <- list(peaks = .dims_target_matrix(targetFeatures))
        if (length(mSet@rawOnDisk) || !is.null(mSet@peakfilling$infusion_ms1))
            targets$polarity <- .infusion_ms1(mSet)$ion_mode
    } else {
        targets <- .dims_dda_targets(mSet)
        if (is.null(ms2_files)) ms2_files <- targets$files
    }
    if (is.character(ms2_files) && length(ms2_files) == 1L && dir.exists(ms2_files))
        ms2_files <- list.files(ms2_files, pattern = "[.](mzML|mzXML)$",
                                full.names = TRUE, ignore.case = TRUE)
    if (!is.character(ms2_files) || !length(ms2_files) || anyNA(ms2_files) ||
        any(!file.exists(ms2_files) | dir.exists(ms2_files)))
        stop("Provide existing DDA files in ms2_files or filesPath.")
    if (!independent && length(ms2_files) != ncol(targets$area))
        stop("Provide one DDA file per profiled sample in sample order, ",
             "or supply targetFeatures for independent acquisitions.")
    if (!is.null(blank_files) && (!is.character(blank_files) || anyNA(blank_files) ||
        any(!file.exists(blank_files) | dir.exists(blank_files))))
        stop("Provide existing DDA files in blank_files.")
    paths <- unname(normalizePath(c(ms2_files, blank_files), mustWork = TRUE))
    if (anyDuplicated(paths)) stop("Duplicate DDA file paths.")
    n <- length(ms2_files)
    if (independent || length(blank_files)) targets$all_rows <- order(targets$peaks[, 1L])
    jobs <- lapply(seq_along(paths), function(i) .dims_dda_file(paths[i], i, targets, ppm1))
    polarity <- unique(c(targets$polarity, unlist(lapply(jobs, "[[", "polarity"))))
    polarity <- polarity[!is.na(polarity)]
    if (length(polarity) != 1L || !polarity %in% 0:1)
        stop("DI-MS profiles and DDA scans must have a single known polarity.")
    if (!sum(vapply(jobs, "[[", integer(1), "n")))
        stop("No MS2 scans found. Supply centroided DI-DDA files in ms2_files.")
    map <- do.call(rbind, lapply(jobs, "[[", "map"))
    if (is.null(map))
        stop("No usable DDA spectra matched detected DI-MS features within ppm1.")
    spectra <- do.call(c, lapply(jobs, "[[", "spectra"))
    precursor_intensity <- unlist(lapply(jobs, "[[", "precursor_intensity"), use.names = FALSE)
    blank <- grepl("(^|[^[:alpha:]])blank([^[:alpha:]]|$)", basename(paths),
                   ignore.case = TRUE)
    blank[which(toupper(targets$groups) == "BLANK")] <- TRUE
    mSet@MSnData$acquisitionMode <- "DDA"
    mSet@MSnData$ion_mode <- as.integer(polarity)
    mSet@MSnData$peak_mtx <- targets$peaks
    mSet@MSnData$dims_dda <- list(files = paths, selections = map, spectra = spectra,
                                  precursor_intensity = precursor_intensity,
                                  scans = lapply(jobs[seq_len(n)], "[[", "scans"),
                                  blanks = which(blank), ppm1 = ppm1, independent = independent)
    mSet@MSnResults[c("dims_dda", "DecRes", "Concensus_spec", "DBMatchRes", "DBAnnoteRes")] <- NULL
    mSet
}

# Each blank fragment contributes to at most one sample fragment. Keep the
# strongest matching centroid in a blank if several fall within tolerance.
.dims_subtract_fragments <- function(x, references, ppm2, scale) {
    if (!length(references) || !scale) return(x)
    background <- vapply(references, function(ref) {
        idx <- .dims_dda_match(ref[,1], x[,1], x[,2], ppm2)
        best <- order(ref[,2], decreasing = TRUE)
        best <- best[!is.na(idx[best]) & !duplicated(idx[best])]
        values <- numeric(nrow(x))
        values[idx[best]] <- ref[best, 2]
        values
    }, numeric(nrow(x)))
    dim(background) <- c(nrow(x), length(references))
    x[,2] <- x[,2] - scale * apply(background, 1, stats::median)
    x[x[,2] > 0, , drop = FALSE]
}

# Compare measurements on one intensity scale. A paired MS1 blank can
# quantify a precursor even when DDA did not select it for fragmentation.
.dims_blank_ratio <- function(mSet, samples, blanks) {
    raw <- mSet@MSnData$dims_dda
    map <- raw$selections
    features <- map$feature[samples]
    if (!isTRUE(raw$independent) && length(raw$files) == length(raw$scans)) {
        area <- .dims_dda_targets(mSet)$area
        intensity <- area[cbind(features, map$sample[samples])]
        ids <- unique(features)
        background <- vapply(ids, function(id) {
            x <- area[id, blanks]
            stats::median(x[is.finite(x) & x > 0])
        }, numeric(1))
        blank <- background[match(features, ids)]
        source <- "MS1 profile"
    } else {
        # Independent targets have no sample correspondence. Additional
        # blank files also lack profile columns, so use DDA for both sides.
        b <- which(map$sample %in% blanks & map$feature %in% features)
        values <- raw$precursor_intensity
        required <- c(b, samples[features %in% map$feature[b]])
        if (is.null(values)) values <- rep(NA_real_, nrow(map))
        if (any(!is.finite(values[required]) | values[required] <= 0))
            stop("Ratio filtering needs positive DDA precursor intensities for matched ",
                 "samples and blanks. Re-import with PerformDIMSnImport() or use another method.")
        intensity <- values[samples]
        background <- vapply(split(values[b], map$feature[b]), stats::median, numeric(1))
        blank <- unname(background[as.character(features)])
        source <- "DDA precursor"
    }
    list(sample = intensity, blank = blank, ratio = intensity / blank, source = source)
}

#' Filter blank-associated direct infusion DDA spectra
#'
#' @param mSet An mSet returned by [PerformDIMSnImport()].
#' @param blanks Optional one-based indices, unique base names, or logical mask
#'   for blanks among the imported DDA files. By default, file names with
#'   a blank token are recognized case-insensitively. Paired imports also
#'   recognize the BLANK sample group from the MS1 profile.
#'   Use integer(0) to disable automatic recognition. Additional blank files
#'   specified at import always count as blanks.
#' @param ppm2 Positive fragment mass tolerance in ppm.
#' @param scale Nonnegative multiplier for the median blank fragment intensity.
#' @param method One of `"fragment"` (default), `"precursor"`, `"ratio"`,
#'   `"hybrid"` or `"none"`.
#' @param blank_fraction Minimum fraction of all blank files with a matched
#'   MS2 spectrum for the precursor, from 0 to 1. Used by `"precursor"` and
#'   `"hybrid"`. Zero requires at least one detection.
#' @param sample_blank_ratio Positive minimum sample-to-blank precursor
#'   intensity ratio to retain a sample spectrum in `"ratio"` mode.
#' @details
#' * `"fragment"` subtracts the scaled median blank intensity for each
#'   fragment. Only blank spectra for the same precursor contribute. A blank
#'   fragment is assigned to the nearest sample fragment within `ppm2`.
#'   Missing fragments count as zero. Nonpositive residuals and empty
#'   spectra are discarded.
#' * `"precursor"` excludes a feature from all sample spectra if its blank
#'   MS2 detection frequency reaches `blank_fraction`.
#' * `"ratio"` divides each sample precursor intensity by the median of
#'   positive blank precursor intensities for that feature. Paired imports
#'   use the MS1 profile, including blank detections without MS2. With
#'   `targetFeatures` or additional `blank_files`, both sides use the DDA
#'   precursor intensity of the representative scan. Matched sample and
#'   blank scans must report positive precursor intensities in this case.
#' * `"hybrid"` applies `"precursor"` first and then `"fragment"` to survivors.
#' * `"none"` passes the sample spectra through unchanged.
#'
#' All methods exclude blank files from consensus and isotope scoring.
#' Without applicable blank evidence a spectrum is retained unchanged.
#' Intensity comparisons assume comparable acquisition scales. The original
#' imported spectra and MS1 feature table are preserved on repeated calls.
#' @return An mSet with filtered spectra, selections and settings in
#'   `MSnResults$dims_dda`. Its `summary` data frame records the decision,
#'   blank MS2 frequency, applicable ratios and fragment counts for each
#'   input sample spectrum. If all are removed, inspect the summary and
#'   adjust filtering before generating consensus spectra.
#' @examples
#' \dontrun{
#' mSet <- PerformDIMSnBlankSubtraction(mSet, method = "hybrid", blank_fraction = 0.5)
#' table(mSet@MSnResults$dims_dda$summary$decision)
#' }
#' @seealso [PerformSpectrumConsenus()]
#' @export
PerformDIMSnBlankSubtraction <- function(mSet, blanks = NULL, ppm2 = 15, scale = 1,
                                         method = c("fragment", "precursor", "ratio", "hybrid", "none"),
                                         blank_fraction = 0.5, sample_blank_ratio = 3) {
    raw <- mSet@MSnData$dims_dda
    if (is.null(raw)) stop("Run PerformDIMSnImport() first.")
    .infusion_number(ppm2, "ppm2")
    if (!ppm2) stop("ppm2 must be positive.")
    .infusion_number(scale, "scale")
    method <- match.arg(method)
    .infusion_number(blank_fraction, "blank_fraction")
    if (blank_fraction > 1) stop("blank_fraction must be between 0 and 1.")
    .infusion_number(sample_blank_ratio, "sample_blank_ratio")
    if (!sample_blank_ratio) stop("sample_blank_ratio must be positive.")
    n <- length(raw$scans)
    if (is.null(blanks)) blanks <- raw$blanks[raw$blanks <= n]
    if (is.logical(blanks)) {
        if (length(blanks) != n || anyNA(blanks)) stop("Expected one blank flag per sample.")
        blanks <- which(blanks)
    }
    if (is.character(blanks)) {
        labels <- basename(raw$files[seq_len(n)])
        if (anyDuplicated(labels)) stop("Use blank indices for duplicate file names.")
        blanks <- match(blanks, labels)
    }
    if (!is.numeric(blanks) || any(!is.finite(blanks) | blanks != floor(blanks) |
                                   blanks < 1 | blanks > n))
        stop("Unknown blank sample. Check blanks against the imported DDA files.")
    blanks <- union(as.integer(blanks), which(seq_along(raw$files) > n))
    map <- raw$selections
    is_blank <- map$sample %in% blanks
    samples <- which(!is_blank)
    if (!length(samples)) stop("No matched sample MS2 spectra remain after excluding blanks.")
    # Import retains at most one spectrum per file and feature.
    references <- split(raw$spectra[is_blank], map$feature[is_blank])
    qc <- map[samples, c("sample", "feature", "scan", "precursor")]
    ids <- as.character(qc$feature)
    qc$blank_count <- unname(lengths(references[ids]))
    qc$blank_fraction <- if (length(blanks)) qc$blank_count / length(blanks) else 0
    qc$fragments_before <- vapply(raw$spectra[samples], nrow, integer(1))
    qc$decision <- "retained"
    source <- NULL
    if (method %in% c("precursor", "hybrid")) {
        remove <- qc$blank_count > 0 & qc$blank_fraction >= blank_fraction
        qc$decision[remove] <- "precursor"
    } else if (method == "ratio") {
        ratios <- .dims_blank_ratio(mSet, samples, blanks)
        source <- ratios$source
        qc$sample_intensity <- ratios$sample
        qc$blank_median <- ratios$blank
        qc$ratio <- ratios$ratio
        qc$decision[!is.na(qc$ratio) & qc$ratio < sample_blank_ratio] <- "ratio"
    }
    corrected <- raw$spectra[samples]
    retained <- qc$decision == "retained"
    if (method %in% c("fragment", "hybrid")) {
        adjust <- which(retained & qc$blank_count > 0)
        corrected[adjust] <- lapply(adjust, function(i)
            .dims_subtract_fragments(corrected[[i]], references[[ids[i]]], ppm2, scale))
    }
    qc$fragments_after <- vapply(corrected, nrow, integer(1))
    qc$fragments_after[!retained] <- 0L
    qc$decision[retained & qc$fragments_after == 0L] <- "fragments"
    keep <- qc$decision == "retained"
    if (!any(keep))
        warning("Blank filtering removed all sample spectra. Inspect MSnResults$dims_dda$summary.")
    mSet@MSnResults$dims_dda <- list(files = raw$files, blanks = blanks,
        selections = map[samples[keep], , drop = FALSE], spectra = corrected[keep],
        ppm2 = ppm2, scale = scale, method = method, blank_fraction = blank_fraction,
        sample_blank_ratio = sample_blank_ratio, intensity_source = source, summary = qc)
    mSet@MSnResults[c("Concensus_spec", "DBMatchRes", "DBAnnoteRes")] <- NULL
    mSet
}

.dims_consensus <- function(mSet, ppm2, fraction, useEntropy) {
    data <- mSet@MSnResults$dims_dda
    if (is.null(data)) stop("Run PerformDIMSnBlankSubtraction() before consensus.")
    .infusion_number(ppm2, "ppm2")
    .infusion_number(fraction, "concensus_fraction")
    if (!ppm2 || fraction > 1) stop("Use a positive ppm2 and a consensus fraction from 0 to 1.")
    map <- data$selections
    if (!nrow(map)) stop("No sample spectra remain. Adjust PerformDIMSnBlankSubtraction() settings.")
    groups <- split(seq_len(nrow(map)), map$feature)
    ids <- as.integer(names(groups)) - 1L
    consensus <- lapply(groups, function(g) {
        if (length(g) == 1L) return(list(data$spectra[[g]]))
        inputs <- lapply(g, function(j)
            list(list(list(data$spectra[[j]])), list(0L), map$feature[j] - 1L))
        # The native consensus uses a strict count > floor(n * fraction).
        threshold <- if (fraction == 1) 1 - 0.5 / length(g) else fraction
        SpectrumConsensus(inputs, mSet@MSnData$peak_mtx, ppm2, threshold, FALSE,
                          ion_mode = mSet@MSnData$ion_mode, useEntropy = useEntropy)[[2L]][[1L]]
    })
    keep <- vapply(consensus, function(x) nrow(x[[1]]) > 0L, logical(1))
    if (!any(keep)) stop("No common fragments in the matched DI-DDA spectra.")
    mSet@MSnResults$Concensus_spec <- list(ids[keep], unname(consensus[keep]))
    mSet@MSnResults[c("DBMatchRes", "DBAnnoteRes")] <- NULL
    mSet
}
