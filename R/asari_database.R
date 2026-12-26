# LC-MS1 annotation from Asari 2.1.22 annotate.py. Direct library matches
# seed the empirical-compound search, never the other way around.
.asari_library <- function(p, mz, database_path, databaseOptions) {
    positive <- p$mode == "pos"
    adduct <- .asari_patterns(positive, FALSE)$adduct
    proton <- if (positive) 1.00727646677 else -1.00727646677
    if (!is.null(database_path) && (!is.character(database_path) ||
        length(database_path) != 1L || is.na(database_path))) stop("Invalid database_path")
    if (!is.character(databaseOptions) || !length(databaseOptions) || anyNA(databaseOptions))
        stop("Invalid databaseOptions")
    if (is.null(database_path) || database_path == "") {
        if (!identical(databaseOptions, "all")) stop("databaseOptions requires a SQLite database_path")
        use_rt <- p$search_algorithm == "rtmz"
        if (use_rt && !positive)
            stop("The bundled HILIC standards are positive-mode only. Supply a negative-mode SQLite library")
        filename <- if (use_rt) "v3_authlib2024_hilicpos.rds" else "core_blood_metabolites_20250212.rds"
        path <- system.file("extdata", filename, package = "OptiLCMS", mustWork = TRUE)
        x <- readRDS(path)
        if (use_rt) {
            x$neutral_mass <- as.numeric(x$neutral_mass)
            x$inchikey <- NA_character_
        } else {
            # Expand each neutral compound in Asari's original ion order.
            i <- rep(seq_len(nrow(x)), each = length(adduct))
            j <- rep(seq_along(adduct), nrow(x))
            mass <- x$monoisotopic_molecular_weight[i]
            ion <- names(adduct)[j]
            formula <- ifelse(is.na(x$chemical_formula), x$formula, x$chemical_formula)
            x <- data.frame(id = paste0(x$id[i], "_", ion), name = x$name[i],
                identifier = x$id[i], ion = ion, isotope = "M0", formula = formula[i],
                mz = round(mass + proton + unname(adduct[j]), 6), rtime = x$rtime[i],
                neutral_mass = mass, inchikey = x$inchikey[i])
        }
    } else {
        if (!file.exists(database_path) || dir.exists(database_path) ||
            tolower(tools::file_ext(database_path)) != "sqlite")
            stop("database_path must point to an existing .sqlite file")
        path <- normalizePath(database_path, mustWork = TRUE)
        suffix <- if (positive) "_PosDB" else "_NegDB"
        tables <- character()
        if (!identical(databaseOptions, "all")) {
            mode <- if (positive) "positive" else "negative"
            tables <- vapply(unique(databaseOptions), function(option) {
                if (option == "all") stop("Use 'all' alone in databaseOptions")
                table <- tryCatch(trimws(generateMS2dbOpt_optilcms(option, mode)),
                                  error = function(e) "")
                if (!endsWith(table, suffix)) stop("Unsupported database option for ", mode, " mode: ", option)
                table
            }, character(1), USE.NAMES = FALSE)
        }
        x <- asariSQLite(path, tables, suffix, sort(unique(mz)), p$mz_tolerance_ppm)
        # Spectral libraries repeat a precursor across collision energies.
        # Collapse identical metadata within one source, retaining the first matching record.
        source <- sub(":.*", "", x$id)
        keep <- !duplicated(data.frame(source, x[names(x) != "id"]))
        x <- x[keep, , drop = FALSE]
        x$isotope <- rep("M0", nrow(x))
        # Only recognized precursor types can seed a neutral-mass assignment.
        # Others are still valid direct precursor matches.
        ion <- gsub("[[:space:]]", "", x$ion)
        ion <- sub("^\\[(.+)\\][1]?[+-]$", "\\1", ion)
        aliases <- if (positive) {
            c("M+H" = "M+H+", "M+Na" = "Na/H", "M+K" = "K/H",
              "M+ACN+H" = "ACN", "M+HCOONa+H" = "NaCOOH")
        } else {
            c("M-H" = "M-H-", "M+Cl" = "M+Cl-", "M+HCOO" = "M+HCOO-",
              "M+FA-H" = "M+HCOO-", "M-2H+Na" = "Na/H")
        }
        known <- ion %in% names(aliases)
        ion[known] <- aliases[ion[known]]
        x$ion <- ion
    }
    aliases <- if (positive) {
        c("M+H[1+]" = "M+H+", "M+Na[1+]" = "Na/H", "M+K[1+]" = "K/H",
          "M+ACN+H[1+]" = "ACN", "M+HCOONa+H[1+]" = "NaCOOH")
    } else {
        c("M-H[1-]" = "M-H-", "M-H[-]" = "M-H-", "M+Cl[1-]" = "M+Cl-",
          "M+Cl[-]" = "M+Cl-", "M+HCOO[1-]" = "M+HCOO-", "M+FA-H[1-]" = "M+HCOO-",
          "M-2H+Na[1-]" = "Na/H")
    }
    label <- x$ion
    known <- label %in% names(aliases)
    label[known] <- aliases[label[known]]
    if (!is.null(database_path) && nzchar(database_path)) {
        x$neutral_mass <- x$mz - proton - unname(adduct[label])
        x$ion <- label
    }
    x$priority <- match(label, names(adduct), nomatch = length(adduct)+1L) +
        (x$isotope != "M0") * (length(adduct)+1L)
    list(path = path, entries = x)
}

.asari_search <- function(f, tab, members, p, database_path, databaseOptions) {
    library <- .asari_library(p, f$mz, database_path, databaseOptions)
    db <- library$entries
    pairs <- asariLibraryPairs(f$mz, f$rt, db$mz, db$rtime, p$mz_tolerance_ppm,
                               p$lc_rt_tolerance, p$search_algorithm == "rtmz")
    direct <- split(pairs$library, factor(pairs$feature, levels = seq_len(nrow(f))))
    selected <- direct
    owner <- rep(NA_integer_, nrow(f))
    if (p$preannotation) {
        feature <- match(tab$id, f$id_number)
        # Prefer core memberships. Shared extensions belong to the first group.
        rows <- which(tab$empCpd != "singleton")
        rows <- rows[order(tab$extended[rows])]
        owner <- rows[match(seq_len(nrow(f)), feature[rows])]
        for (ii in members) {
            idx <- feature[ii]
            candidates <- unique(unlist(direct[idx], use.names = FALSE))
            if (!length(candidates)) next
            neutral <- tab$neutral_formula_mass[ii[1L]]
            delta <- abs(db$neutral_mass[candidates] - neutral)
            candidates <- candidates[is.finite(delta) & delta <= neutral*p$mz_tolerance_ppm*1e-6]
            if (!length(candidates)) next
            rank <- db$priority[candidates]
            best <- candidates[rank == min(rank)]
            update <- owner[idx] == ii & !(tab$extended[ii] & lengths(direct[idx]) > 0L)
            selected[idx[update]] <- list(best)
        }
    }
    n <- unname(lengths(selected))
    i <- rep(seq_len(nrow(f)), n)
    j <- as.integer(unlist(selected, use.names = FALSE))
    own <- owner[i]
    is_direct <- as.logical(unlist(Map(`%in%`, selected, direct), use.names = FALSE))
    ppm <- round((f$mz[i]-db$mz[j])/db$mz[j]*1e6, 2)
    delta <- round(f$rt[i]-db$rtime[j], 2)
    ppm[!is_direct] <- delta[!is_direct] <- NA_real_
    hits <- data.frame(feature = f$id_number[i], mz = f$mz[i], rtime = f$rt[i],
        empCpd = tab$empCpd[own], empCpd_neutral_mass = tab$neutral_formula_mass[own],
        feature_isotope = tab$isotope[own], feature_ion = tab$modification[own],
        number_of_matches = n[i], match = c("empCpd", "direct")[1L + is_direct],
        lib_id = db$id[j], name = db$name[j], identifier = db$identifier[j],
        ion = db$ion[j], isotope = db$isotope[j], formula = db$formula[j],
        lib_mz = db$mz[j], ppm = ppm, lib_rtime = db$rtime[j], delta_rtime = delta,
        neutral_mass = db$neutral_mass[j], inchikey = db$inchikey[j], row.names = NULL)
    hits <- hits[order(i, !is_direct, abs(ppm)), , drop = FALSE]
    rownames(hits) <- NULL
    list(matches = hits, database = library$path)
}

# Build the nested Asari Annotated_features document only for file export.
.asari_matches_json <- function(result, spectra) {
    hits <- result$matches
    p <- result$params
    ids <- unique(hits$feature)
    features <- spectra[match(ids, spectra$id_number), , drop = FALSE]
    features$representative_intensity <- features$height <- NULL
    lib <- hits[c("lib_id", "name", "identifier", "ion", "isotope", "formula", "lib_mz",
                  "ppm", "lib_rtime", "delta_rtime", "neutral_mass", "inchikey", "match")]
    names(lib) <- sub("^lib_", "", names(lib))
    groups <- split(seq_len(nrow(hits)), factor(hits$feature, levels = ids))
    records <- lapply(seq_along(ids), function(i) {
        ii <- groups[[i]]
        k <- ii[1L]
        f <- as.list(features[i, , drop = FALSE])
        f$matches <- lib[ii, , drop = FALSE]
        rownames(f$matches) <- NULL
        if (!is.na(hits$empCpd[k])) {
            f$empCpd <- list(interim_id = hits$empCpd[k],
                neutral_formula_mass = hits$empCpd_neutral_mass[k],
                isotope = hits$feature_isotope[k], modification = hits$feature_ion[k])
        }
        f
    })
    out <- list(type = "LCMS", database = result$database, algorithm = p$search_algorithm,
                mode = p$mode, mz_tolerance_ppm = p$mz_tolerance_ppm,
                number_of_features = nrow(spectra), number_of_annotated_features = length(ids),
                list_of_features = records)
    if (p$search_algorithm == "rtmz") out$lc_rt_tolerance <- p$lc_rt_tolerance
    jsonlite::toJSON(out, auto_unbox = TRUE, null = "null", na = "null", digits = NA)
}

# Rebuild the bundled reference libraries from the package root with
# .asari_build_databases("/path/to/asari/asari/db") after sourcing R/asari_database.R.
# Asari 2.1.22 (70e849b), Shuzhao Li and contributors. See inst/ASARI-LICENSE.
# The blood library contains example compounds from CSM. The HILIC library
# contains positive-mode authentic standards from the Li lab.
.asari_build_databases <- function(source_dir, output_dir = "inst/extdata") {
    if (!requireNamespace("jsonlite", quietly = TRUE)) {
        stop("Install jsonlite to rebuild the Asari databases.", call. = FALSE)
    }

    libraries <- c("core_blood_metabolites_20250212", "v3_authlib2024_hilicpos")
    databases <- lapply(libraries, function(name) {
        path <- file.path(source_dir, paste0(name, ".json"))
        lines <- readLines(path, encoding = "UTF-8", warn = FALSE)
        # Asari encodes some missing fields as bare Python NaN values.
        lines <- gsub('("[^"]+":[[:space:]]*)NaN([[:space:]]*[,}])', '\\1null\\2', lines)
        entries <- jsonlite::fromJSON(paste(lines, collapse = "\n"))
        if (!is.data.frame(entries) || !"id" %in% names(entries) ||
            anyNA(entries$id) || anyDuplicated(entries$id)) {
            stop("Expected unique, non-missing compound IDs in ", path, call. = FALSE)
        }
        entries
    })

    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    paths <- file.path(output_dir, paste0(libraries, ".rds"))
    for (i in seq_along(paths)) {
        saveRDS(databases[[i]], paths[i], compress = "xz", version = 2)
    }
    invisible(paths)
}
