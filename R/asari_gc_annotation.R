.asari_gc_tables <- function(hits, f, samples, tol) {
    field <- function(key, type = numeric(1)) vapply(hits, `[[`, type, key)
    q <- field("quant")
    ids <- sprintf("empCpd_%04d", seq_along(hits))
    ri <- field("ri")
    mass <- field("mass")
    peaks <- lapply(hits, function(h) h$query[, 1])
    present <- function(target) vapply(seq_along(hits), function(i)
        any(abs(peaks[[i]] - target[i]) < tol), logical(1))
    count <- lengths(peaks)
    compounds <- data.frame(empCpd = ids, name = field("name", ""),
        inchikey = field("inchikey", ""), formula = field("formula", ""),
        lib_exact_mass = mass, score_cosine = round(field("cosine"), 3),
        score_entropy = round(field("entropy"), 3), num_matched_peaks = count,
        quant_ion = f$id_number[q], mz_quant_ion = f$mz[q],
        "rtime_quant_ion(min)" = round(f$rt[q]/60, 2), RI_quant_ion = trunc(f$RI[q]),
        lib_RI = trunc(ri), delta_RI = round(f$RI[q]-ri),
        has_basepeak = present(field("base")), has_molecular_ion = present(mass-0.000549),
        presence_ratio = round(count/vapply(hits, function(h) nrow(h$library), integer(1)), 2),
        check.names = FALSE, stringsAsFactors = FALSE)
    i <- as.integer(unlist(lapply(hits, `[[`, "features")))
    j <- rep(seq_along(hits), count)
    matches <- data.frame(feature = f$id_number[i], mz = f$mz[i], rtime = f$rt[i],
        RI = f$RI[i], compounds[j, c("empCpd","quant_ion","score_cosine","score_entropy",
                                     "name","inchikey"), drop = FALSE],
        lib_RI = ri[j], delta_RI = round(f$RI[i]-ri[j], 3), peak_area = f$peak_area[i],
        cSelectivity = round(f$cSelectivity[i], 2), peak_shape = round(f$goodness_fitting[i], 2),
        snr = f$snr[i], detection_counts = f$detection_counts[i], row.names = NULL)
    spectra <- lapply(hits, function(h) {
        h$features <- f$id_number[h$features]
        h$quant_RI <- f$RI[h$quant]
        h$quant <- f$id_number[h$quant]
        h$sample <- samples[h$sample]
        h$entry <- sprintf("cpd%08d", h$entry)
        h
    })
    list(matches = matches, empCpds = compounds, spectra = stats::setNames(spectra, ids))
}

#' Annotate GC-MS features by Asari reverse library search
#'
#' @param mSet An mSet from [PerformAsariGCPeakProfiling()].
#' @param database_path Read-only GC SQLite library from
#' [ConvertAsariGCMSPToSQLite()], or an MSP library with RI or RETENTIONTIME
#' in index units.
#' @param Params Named search settings. See Details.
#' @param kovats Optional alkane standards as in PerformAsariGCPeakProfiling.
#' Supply when the saved profile lacks RI or to recalculate indices.
#' @param output_prefix Optional path prefix for `_Features.tsv` and
#' `_empCpds.tsv`, plus annotated pseudospectra in JSON and MSP formats.
#' Export requires jsonlite and does not overwrite existing files.
#' @details Library peaks between 50 and 750 m/z with intensity above one
#' percent of the base intensity are matched within `ms2_tolerance_in_da`
#' (0.005) and `ri_tolerance` (30). Set `quant_ion` to `"cor"` (highest
#' sum of correlations, default) or `"base"` (largest composite area). The
#' query uses ions correlated above `corr_cutoff` (0.6), with intensities from
#' the sample with the strongest quantification ion. A candidate passes if either
#' `score_cutoff_cosine` (0.4) or `score_cutoff_entropy` (0.4) is met.
#' Single-ion matches can be ambiguous.
#' @return An mSet with previous annotations replaced. The list in
#' `mSet@peakAnnotation$asari` contains feature-level `matches`, compound
#' candidates `empCpds`, paired query and reference `spectra` keyed by
#' empirical compound ID, and library entry and candidate counts.
#' @seealso \code{\link{PerformAsariGCPeakProfiling}}
#' @export
PerformAsariGCPeakAnnotation <- function(mSet, database_path, Params = NULL,
                                         kovats = NULL, output_prefix = NULL) {
    if (!methods::is(mSet, "mSet") || !identical(mSet@params$asari$workflow, "GC"))
        stop("Run PerformAsariGCPeakProfiling first")
    b <- mSet@peakfilling$asari
    f <- b$features
    if (!nrow(f) || nrow(f) != nrow(b$area) || !identical(rownames(f), rownames(b$area)))
        stop("Inconsistent GC profile")
    if (!is.character(database_path) || length(database_path) != 1L ||
        !file.exists(database_path) || dir.exists(database_path)) stop("Supply a GC SQLite or MSP library")
    p <- list(ms2_tolerance_in_da = 0.005, ri_tolerance = 30, corr_cutoff = 0.6,
              quant_ion = "cor", score_cutoff_cosine = 0.4, score_cutoff_entropy = 0.4)
    if (length(Params)) {
        if (!is.list(Params) || is.null(names(Params)) || anyDuplicated(names(Params)) ||
            !all(names(Params) %in% names(p))) stop("Invalid GC search settings")
        p[names(Params)] <- Params
    }
    for (key in setdiff(names(p), "quant_ion")) {
        x <- p[[key]]
        if (!is.numeric(x) || length(x) != 1L || !is.finite(x) ||
            (if (endsWith(key, "tolerance") || key == "ms2_tolerance_in_da") x <= 0 else
                x > 1 || x < if (key == "corr_cutoff") -1 else 0))
            stop("Invalid GC search setting ", key)
    }
    if (!is.character(p$quant_ion) || length(p$quant_ion)!=1L ||
        !p$quant_ion %in% c("cor","base")) stop("quant_ion must be cor or base")
    if (!is.null(kovats)) f$RI <- .asari_gc_ri(f$rt, .asari_kovats_model(kovats))
    if (is.null(f$RI) || !any(is.finite(f$RI))) stop("Supply kovats or a GC profile with RI")
    o <- order(-f$peak_area)
    f <- f[o, , drop = FALSE]
    f$mz <- round(f$mz, 4)
    f$rt <- round(f$rt, 2)
    db <- normalizePath(database_path, mustWork = TRUE)
    sqlite <- identical(readBin(db, "raw", n = 16L), c(charToRaw("SQLite format 3"), as.raw(0)))
    z <- asariGCSearch(if (sqlite) enc2utf8(db) else enc2native(db), f$mz, f$RI, f$peak_area,
                       round(b$area[o, , drop = FALSE]), p, sqlite)
    samples <- sub("\\.(mzML|mzXML)$", "", colnames(b$area), ignore.case = TRUE)
    out <- .asari_gc_tables(z$hits, f, samples, p$ms2_tolerance_in_da)
    out$params <- p
    out$database <- db
    out$entries <- z$entries
    out$candidates <- z$candidates
    if (!is.null(output_prefix)) {
        if (!is.character(output_prefix) || length(output_prefix)!=1L || is.na(output_prefix) ||
            !nzchar(output_prefix)) stop("Supply one output prefix")
        if (!requireNamespace("jsonlite", quietly = TRUE)) stop("Install jsonlite to export GC results")
        out$files <- paste0(output_prefix, c("_Features.tsv", "_empCpds.tsv",
            "_Annotated_pseudospectra.json", "_Annotated_pseudospectra.msp"))
        if (any(file.exists(out$files))) stop("Choose an unused output_prefix")
        .asari_gc_export_spectra(out)
        for (i in 1:2) utils::write.table(out[[i]], out$files[i], sep = "\t",
                                         quote = FALSE, row.names = FALSE)
    }
    mSet@peakAnnotation <- list(asari = out)
    mSet
}

.asari_gc_export_spectra <- function(out) {
    records <- lapply(seq_along(out$spectra), function(i) {
        h <- out$spectra[[i]]
        list(id = names(out$spectra)[i], RI = h$quant_RI, entropy_score = h$entropy,
             cosine_score = h$cosine, lib_entry_id = h$entry, name = h$name,
             inchikey = h$inchikey, features = I(h$features), quant_ion = h$quant,
             sample = h$sample, peaks_as_features = h$query, peaks_in_lib = h$library,
             has_basepeak = out$empCpds$has_basepeak[i],
             has_molecularion = out$empCpds$has_molecular_ion[i])
    })
    result <- list(type = "GCMS", database = out$database, algorithm = "asari-gc-reverse",
                   time_stamp = format(Sys.time(), "%m:%d:%H:%M:%S"), list_of_empCpds = records)
    jsonlite::write_json(result, out$files[3], auto_unbox = TRUE, digits = NA, pretty = TRUE)
    lines <- lapply(records, function(h) {
        peaks <- h$peaks_as_features
        c(paste("ID:", h$id), paste("Name:", h$name), paste("RETENTIONTIME:", h$RI),
          paste("InChIKey:", h$inchikey), paste("Features:", paste(h$features, collapse = ",")),
          paste("Num Peaks:", nrow(peaks)), sprintf("%.4f %.4f", peaks[,1], peaks[,2]), "")
    })
    writeLines(as.character(unlist(lines)), out$files[4])
}

#' Convert a GC MSP library to OptiLCMS SQLite
#'
#' Store GC library metadata, MSP records and ordered search peaks in SQLite
#' for repeated searches. Peak rows cover the Asari search range of 50 to
#' 750 m/z exclusive. The original MSP file is unchanged.
#'
#' @param msp_path Path to an MSP library with RI or RETENTIONTIME in index units.
#' @param output_path New SQLite file. Defaults to the MSP basename with a
#' .sqlite extension in the same directory. Existing files are never overwritten.
#' @return Absolute database path for [PerformAsariGCPeakAnnotation()].
#' @export
ConvertAsariGCMSPToSQLite <- function(msp_path,
                                       output_path = paste0(tools::file_path_sans_ext(msp_path), ".sqlite")) {
    if (!is.character(msp_path) || length(msp_path) != 1L ||
        !file.exists(msp_path) || dir.exists(msp_path)) stop("Supply an existing GC MSP library")
    if (!is.character(output_path) || length(output_path) != 1L || is.na(output_path) ||
        !nzchar(output_path) || !dir.exists(dirname(output_path)) || file.exists(output_path))
        stop("Supply a new SQLite filename in an existing directory")
    tmp <- tempfile("gc-", tmpdir = dirname(output_path), fileext = ".sqlite")
    on.exit(unlink(tmp))
    asariGCConvert(enc2native(normalizePath(msp_path)), enc2utf8(tmp))
    if (file.exists(output_path) || !file.rename(tmp, output_path))
        stop("Cannot save GC SQLite file")
    normalizePath(output_path)
}
