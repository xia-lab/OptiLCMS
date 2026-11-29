.lipid_spectra_generator_fingerprint <- function() {
  env <- environment(.lipid_candidate_hypotheses)
  names <- sort(ls(env, all.names = TRUE))
  names <- names[grepl(
    "^(\\.lipid_|\\.eid_sg_|\\.oad_sg_|generate_.*_(eid|oad)_spectrum$|generate_(eid|oad)_lipid_spectrum$|get_eid_lipid_spectrum$|can_generate_(eid|oad)_lipid_spectrum$|%\\|\\|%)",
    names)]
  values <- lapply(names, function(name) {
    value <- get(name, envir = env, inherits = FALSE)
    if (is.function(value)) list(formals = formals(value), body = body(value)) else value
  })
  names(values) <- names
  path <- tempfile("lipid-generator-fingerprint-")
  on.exit(unlink(path), add = TRUE)
  con <- file(path, "wb")
  tryCatch(serialize(values, con, version = 2L), finally = close(con))
  unname(tools::md5sum(path))
}

#' Build a precomputed OAD or EID lipid reference database
#'
#' Generates positional hypotheses and their reference spectra using the same
#' OAD/EID generators as \code{PerformLipidsAnalysis()}, and stores them in a separate
#' SQLite database. This function does not change \code{PerformLipidsAnalysis()}
#' to use the database. Use \code{ReadPrecomputedLipidSpectra()} to extract spectra.
#'
#' @param lipids Character vector or list of lipid names, matched exactly against
#'   source abbreviations (or IUPAC names when the abbreviation is empty).
#'   \code{NULL} processes the entire source database.
#' @param database_path Path to the existing lipidomics SQLite database. Its
#'   lipid masses and positive/negative spectrum adducts are used for generation.
#' @param output_path Path to a separate SQLite file. Existing compatible files
#'   are resumed; other existing files are not overwritten.
#' @param collision_type Either \code{"OAD"} or \code{"EID"}. Use a separate
#'   output file for each collision type.
#' @param batch_size Positive integer number of hypotheses per write transaction.
#' @return A list with the output path, counts, unmatched requested names, and
#'   examples of unsupported inputs. Warnings summarize skipped inputs.
#' @details
#' A full database can produce a very large number of spectra and require
#' considerable time, memory, and disk space; hypotheses for each lipid are
#' generated in memory before spectra are written. This builder uses exhaustive
#' EID hydroxyl enumeration, unlike the default curated mode in
#' \code{PerformLipidsAnalysis()}. Work is saved in batches and can be resumed
#' by calling the function again with the same output file and generator
#' version. The output is append-only and does not remove entries deleted from
#' the source database. Names absent from the source database cannot be generated because
#' their neutral masses and adducts are unknown.
#'
#' Generated hypotheses are predictions, not confirmed assignments. Unsupported
#' names or adducts and candidates without a usable mass are reported and omitted.
#' Generated spectra retain their experimental model markers. Original source
#' database record identifiers are not assigned to precomputed spectra. Warnings
#' emitted by a generator are stored in the spectrum's
#' \code{generation_warnings} attribute.
#' @examples
#' \dontrun{
#' BuildLipidSpectraDatabase(c("LPC 18:2", "PC 16:0/18:1"),
#'                          output_path = "eid-reference.sqlite",
#'                          collision_type = "EID")
#' BuildLipidSpectraDatabase(output_path = "oad-reference.sqlite",
#'                          collision_type = "OAD")
#' spectra <- ReadPrecomputedLipidSpectra("eid-reference.sqlite", "LPC 18:2")
#' }
#' @export
BuildLipidSpectraDatabase <- function(
  lipids = NULL,
  database_path = "/Volumes/ExtremeSSD/Lipidomics_projects/database_curation/lipidomics_complete.sqlite",
  output_path,
  collision_type,
  batch_size = 128L) {

  if (is.list(lipids) && !is.data.frame(lipids)) {
    if (!length(lipids) || any(!vapply(lipids, function(x) {
      is.character(x) && length(x) > 0L && !anyNA(x) && all(nzchar(x))
    }, logical(1L)))) {
      stop("lipids must be NULL or a non-empty list or character vector of lipid names.", call. = FALSE)
    }
    lipids <- unlist(lipids, use.names = FALSE)
  }
  if (!is.null(lipids) &&
      (!is.character(lipids) || !length(lipids) || anyNA(lipids) || any(!nzchar(lipids)))) {
    stop("lipids must be NULL or a non-empty list or character vector of lipid names.", call. = FALSE)
  }
  lipids <- if (is.null(lipids)) character() else unique(enc2utf8(lipids))
  if (!is.character(database_path) || length(database_path) != 1L ||
      is.na(database_path) || !file.exists(database_path) || dir.exists(database_path)) {
    stop("database_path must be an existing SQLite file.", call. = FALSE)
  }
  if (!is.character(output_path) || length(output_path) != 1L ||
      is.na(output_path) || !nzchar(output_path) || dir.exists(output_path)) {
    stop("output_path must be a SQLite file path.", call. = FALSE)
  }
  if (!is.character(collision_type) || length(collision_type) != 1L ||
      is.na(collision_type) || !collision_type %in% c("EID", "OAD")) {
    stop('collision_type must be "EID" or "OAD".', call. = FALSE)
  }
  if (!is.numeric(batch_size) || is.complex(batch_size) || length(batch_size) != 1L ||
      is.na(batch_size) || !is.finite(batch_size) || batch_size < 1 ||
      batch_size != floor(batch_size) || batch_size > .Machine$integer.max - 1) {
    stop("batch_size must be a positive integer.", call. = FALSE)
  }
  batch_size <- as.integer(batch_size)
  database_path <- normalizePath(database_path, mustWork = TRUE)
  output_dir <- normalizePath(dirname(output_path), mustWork = TRUE)
  output_path <- file.path(output_dir, basename(output_path))
  if (file.exists(output_path)) output_path <- normalizePath(output_path, mustWork = TRUE)
  if (identical(database_path, output_path)) {
    stop("output_path must be separate from the source database.", call. = FALSE)
  }

  source <- lipid_cache_source_open_cpp(database_path, lipids)
  on.exit(lipid_cache_source_close_cpp(source), add = TRUE)
  cache <- lipid_cache_open_cpp(output_path, collision_type,
                                .lipid_spectra_generator_fingerprint(), !file.exists(output_path))
  on.exit(lipid_cache_close_cpp(cache), add = TRUE)
  generator <- if (collision_type == "EID") generate_eid_lipid_spectrum else generate_oad_lipid_spectrum
  can_generate <- if (collision_type == "EID") can_generate_eid_lipid_spectrum else can_generate_oad_lipid_spectrum
  seen <- new.env(hash = TRUE, parent = emptyenv())
  stats <- c(source_records = 0, completed_inputs = 0, reused_inputs = 0,
             generated_spectra = 0, reused_spectra = 0, unsupported_names = 0,
             unsupported_adducts = 0, missing_mass = 0, no_adduct = 0)
  examples <- character()

  repeat {
    records <- lipid_cache_source_next_cpp(source, 64L)
    if (!length(records)) break
    for (record in records) {
      stats[["source_records"]] <- stats[["source_records"]] + 1
      if (stats[["source_records"]] %% 1000 == 0) {
        message("Processed ", stats[["source_records"]], " lipid database records")
      }
      name <- record$name
      if (length(lipids)) assign(name, TRUE, envir = seen)
      if (!nzchar(name)) {
        stats[["unsupported_names"]] <- stats[["unsupported_names"]] + 1
        examples <- unique(c(examples, "<missing name>"))
        next
      }
      if (!length(record$adduct)) {
        stats[["no_adduct"]] <- stats[["no_adduct"]] + 1
        next
      }
      hypotheses <- NULL
      expanded <- FALSE
      for (i in seq_along(record$adduct)) {
        candidate <- list(Adduct = record$adduct[[i]], ExactMass = record$exact_mass,
                          MolecularWeight = record$molecular_weight)
        input <- .lipid_collision_reference_inputs(candidate, record$precursor[[i]],
                                                    collision_type, record$mode[[i]])
        if (!is.finite(input$mass) || input$mass <= 0) {
          stats[["missing_mass"]] <- stats[["missing_mass"]] + 1
          next
        }
        previous_skips <- lipid_cache_completed_cpp(cache, name, input$mass, input$adduct)
        if (previous_skips >= 0L) {
          stats[["reused_inputs"]] <- stats[["reused_inputs"]] + 1
          stats[["unsupported_adducts"]] <- stats[["unsupported_adducts"]] + previous_skips
          next
        }
        if (!expanded) {
          hypotheses <- .lipid_candidate_hypotheses(name, collision_type)
          expanded <- TRUE
          if (is.null(hypotheses)) {
            stats[["unsupported_names"]] <- stats[["unsupported_names"]] + 1
            if (length(examples) < 5L) examples <- unique(c(examples, name))
            break
          }
          hypotheses[is.na(hypotheses)] <- name
          hypotheses <- unique(hypotheses)
        }
        skipped <- 0L
        for (start in seq.int(1L, length(hypotheses), by = batch_size)) {
          part <- hypotheses[seq.int(start, min(length(hypotheses), as.double(start) + batch_size - 1))]
          allowed <- vapply(part, function(hypothesis) {
            isTRUE(can_generate(list(Name = hypothesis, Mass = input$mass), input$adduct))
          }, logical(1L))
          skipped <- skipped + sum(!allowed)
          part <- part[allowed]
          if (!length(part)) next
          existing <- lipid_cache_has_cpp(cache, part, input$mass, input$adduct)
          spectra <- vector("list", length(part))
          for (j in which(!existing)) {
            generation_warnings <- character()
            generated <- withCallingHandlers(
              tryCatch(generator(list(Name = part[[j]], Mass = input$mass), input$adduct),
                       error = function(e) stop("Spectrum generation failed for ", part[[j]],
                         " with adduct ", input$adduct, ": ", conditionMessage(e), call. = FALSE)),
              warning = function(w) generation_warnings <<- c(generation_warnings, conditionMessage(w)))
            if (is.null(generated) || is.null(generated$Spectrum) || !nrow(generated$Spectrum)) {
              stop("Spectrum generation produced no peaks for ", part[[j]],
                   " with adduct ", input$adduct, ".", call. = FALSE)
            }
            if (length(generation_warnings)) attr(generated, "generation_warnings") <- generation_warnings
            spectra[[j]] <- serialize(generated, NULL, version = 2L)
          }
          lipid_cache_write_cpp(cache, name, input$mass, input$adduct, part, spectra)
          stats[["generated_spectra"]] <- stats[["generated_spectra"]] + sum(!existing)
          stats[["reused_spectra"]] <- stats[["reused_spectra"]] + sum(existing)
        }
        lipid_cache_complete_cpp(cache, name, input$mass, input$adduct, skipped)
        stats[["unsupported_adducts"]] <- stats[["unsupported_adducts"]] + skipped
        stats[["completed_inputs"]] <- stats[["completed_inputs"]] + 1
      }
    }
  }
  missing <- lipids[!vapply(lipids, exists, logical(1L), envir = seen, inherits = FALSE)]
  if (length(missing)) warning("Lipid names not found in the source database: ",
                               paste(missing, collapse = ", "), call. = FALSE)
  skipped <- stats[c("unsupported_names", "unsupported_adducts", "missing_mass", "no_adduct")]
  if (any(skipped > 0)) {
    warning("Some source inputs were omitted: ",
            paste(names(skipped), skipped, sep = "=", collapse = ", "),
            if (length(examples)) paste0(". Unsupported examples: ", paste(examples, collapse = ", ")) else "",
            call. = FALSE)
  }
  list(output_path = output_path, collision_type = collision_type, counts = stats,
       unmatched_names = missing, unsupported_examples = examples)
}

#' Extract precomputed lipid reference spectra
#'
#' @param database_path Path to an EID or OAD SQLite reference file produced by
#'   \code{BuildLipidSpectraDatabase()}.
#' @param lipid_name One original lipid name used when building the database.
#' @param limit Maximum number of spectra to return, default 1000.
#' @param offset Number of matching spectra to skip, default 0.
#' @param hypothesis Optional exact generated hypothesis name.
#' @param neutral_mass Optional exact neutral mass.
#' @param adduct Optional exact adduct name.
#' @return A list containing \code{spectra}, a data frame with \code{Name},
#'   \code{NeutralMass}, \code{Adduct}, and a list-column \code{Spectrum}
#'   containing the complete generated reference objects. \code{next_offset}
#'   is \code{NULL} when no more records remain. \code{collision_type} identifies
#'   the spectrum model used.
#' @export
ReadPrecomputedLipidSpectra <- function(database_path, lipid_name, limit = 1000L, offset = 0L,
                                        hypothesis = NULL, neutral_mass = NULL, adduct = NULL) {
  if (!is.character(database_path) || length(database_path) != 1L ||
      is.na(database_path) || !file.exists(database_path) || dir.exists(database_path)) {
    stop("database_path must be an existing reference SQLite file.", call. = FALSE)
  }
  if (!is.character(lipid_name) || length(lipid_name) != 1L ||
      is.na(lipid_name) || !nzchar(lipid_name)) {
    stop("lipid_name must be one non-empty lipid name.", call. = FALSE)
  }
  valid_integer <- function(x, minimum) {
    is.numeric(x) && !is.complex(x) && length(x) == 1L && !is.na(x) &&
      is.finite(x) && x >= minimum && x == floor(x) && x <= .Machine$integer.max - 1
  }
  if (!valid_integer(limit, 1) || !valid_integer(offset, 0) ||
      offset + limit > .Machine$integer.max) {
    stop("limit and offset must be valid non-negative integers; limit must be positive.", call. = FALSE)
  }
  valid_filter <- function(x) is.null(x) || (is.character(x) && length(x) == 1L &&
                                                !is.na(x) && nzchar(x))
  if (!valid_filter(hypothesis) || !valid_filter(adduct) ||
      (!is.null(neutral_mass) && (!is.numeric(neutral_mass) || is.complex(neutral_mass) ||
       length(neutral_mass) != 1L || is.na(neutral_mass) || !is.finite(neutral_mass) || neutral_mass <= 0))) {
    stop("hypothesis and adduct must be non-empty strings, and neutral_mass must be positive and finite.",
         call. = FALSE)
  }
  result <- lipid_cache_read_cpp(database_path, enc2utf8(lipid_name),
    if (is.null(hypothesis)) "" else enc2utf8(hypothesis),
    if (is.null(neutral_mass)) NA_real_ else neutral_mass,
    if (is.null(adduct)) "" else enc2utf8(adduct), as.integer(limit), as.integer(offset))
  spectra <- data.frame(Name = result$name, NeutralMass = result$mass,
                        Adduct = result$adduct, stringsAsFactors = FALSE)
  spectra$Spectrum <- I(lapply(result$spectra, unserialize))
  list(spectra = spectra, next_offset = if (result$has_more) as.integer(offset + limit) else NULL,
       collision_type = result$collision_type)
}
