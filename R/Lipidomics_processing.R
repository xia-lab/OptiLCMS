#' Map lipid identifiers to pathway inputs
#'
#' Matches complete InChIKeys or lipid names against the \code{lipids2class}
#' table in a SQLite database. Repeated identifiers are queried once; all
#' matching database rows are returned, including multiple mappings.
#'
#' @param input_id Character vector of identifiers to match exactly. Supply
#'   lipid names here when \code{id_type = "Lipid Name"}.
#' @param database_path Path to the SQLite mapping database.
#' @param id_type Either \code{"InChIKey"} (the default) or \code{"Lipid Name"}.
#'   Lipid names are matched against the \code{IUPACName} column.
#' @return A data frame with columns \code{InChIKey} and \code{Pathway_Inputs}.
#'   Missing database values are returned as \code{NA}. Unmatched identifiers
#'   are omitted and row order is not guaranteed.
#' @export
PerformLipidIDMapping <- function(
  input_id,
  database_path = "",
  id_type = "InChIKey") {
  if (!is.character(input_id) || anyNA(input_id) || any(!nzchar(input_id))) {
    stop("input_id must be a character vector of identifiers without missing or empty values.")
  }
  if (!is.character(database_path) || length(database_path) != 1L ||
      is.na(database_path) || !nzchar(database_path) || !file.exists(database_path)) {
    stop("database_path must be the path to an existing SQLite database.")
  }
  if (!is.character(id_type) || length(id_type) != 1L || is.na(id_type) ||
      !id_type %in% c("InChIKey", "Lipid Name")) {
    stop('id_type must be either "InChIKey" or "Lipid Name".')
  }

  lipidomics_map_inchikeys_cpp(database_path, unique(enc2utf8(input_id)),
                              id_type == "Lipid Name")
}

.lipid_collision_reference_inputs <- function(candidate, precursor_mz, collision_type, ion_mode) {
  adduct <- if (!is.null(candidate$Adduct) &&
                !is.na(candidate$Adduct[[1L]]) &&
                nzchar(as.character(candidate$Adduct[[1L]]))) {
    as.character(candidate$Adduct)
  } else if (grepl("-$", ion_mode)) {
    "[M-H]-"
  } else {
    "[M+H]+"
  }
  neutral_mass <- suppressWarnings(as.numeric(candidate$ExactMass))
  if (!is.finite(neutral_mass)) {
    neutral_mass <- suppressWarnings(as.numeric(candidate$MolecularWeight))
  }
  if (!is.finite(neutral_mass)) {
    precursor <- suppressWarnings(as.numeric(precursor_mz))
    eid_mass <- function(carbon = 0, hydrogen = 0, nitrogen = 0, oxygen = 0) {
      carbon * 12 + hydrogen * 1.00782503223 + nitrogen * 14.00307400443 + oxygen * 15.99491461957
    }
    eid_proton <- 1.007276466621
    eid_electron <- 0.00054858026
    eid_h2o <- eid_mass(hydrogen = 2, oxygen = 1)
    neutral_mass <- switch(adduct,
      "[M+H]+" = if (collision_type == "OAD") precursor - .oad_sg_proton else precursor - eid_proton,
      "[M+Na]+" = if (collision_type == "OAD") precursor - .oad_sg_na else precursor - 22.989218,
      "[M+NH4]+" = if (collision_type == "OAD") precursor - .oad_sg_nh4 else precursor - eid_mass(hydrogen = 3, nitrogen = 1) - eid_proton,
      "[M+H-H2O]+" = if (collision_type == "OAD") precursor - .oad_sg_proton + .oad_sg_water else precursor - eid_proton + eid_h2o,
      "[M-H2O+H]+" = if (collision_type == "OAD") precursor - .oad_sg_proton + .oad_sg_water else precursor - eid_proton + eid_h2o,
      "[M-H]-" = if (collision_type == "OAD") precursor + .oad_sg_proton else precursor + eid_mass(hydrogen = 1) - eid_electron,
      "[M+HCOO]-" = if (collision_type == "OAD") precursor - .oad_sg_ion_mz(0, adduct) else precursor - eid_mass(carbon = 1, hydrogen = 1, oxygen = 2) + eid_electron,
      "[M+CH3COO]-" = if (collision_type == "OAD") precursor - .oad_sg_ion_mz(0, adduct) else precursor - eid_mass(carbon = 2, hydrogen = 3, oxygen = 2) + eid_electron,
      "[M+HCO3]-" = if (collision_type == "OAD") precursor - .oad_sg_ion_mz(0, adduct) else NA_real_,
      NA_real_
    )
  }
  list(adduct = adduct, mass = neutral_mass)
}

.lipid_shortlist_eid_class <- function(candidates, origins, eligible, class, scan, parameter,
                                      limit, precursor_mz, reference_inputs) {
  keep <- rep(TRUE, nrow(candidates))
  hypotheses <- candidates$GeneratedDoubleBondHypothesis
  if (length(eligible) <= limit) return(list(keep = keep, stats = NULL))

  tolerance <- parameter[["Ms2Tolerance"]]
  if (is.null(tolerance)) tolerance <- 0.025
  if (!is.numeric(tolerance) || is.complex(tolerance) || length(tolerance) != 1L ||
      !is.finite(tolerance) || tolerance <= 0) {
    stop("EID shortlisting requires a positive finite Ms2Tolerance.", call. = FALSE)
  }
  mz <- vapply(scan$Spectrum, function(peak) peak$Mass, numeric(1L))
  intensity <- vapply(scan$Spectrum, function(peak) peak$Intensity, numeric(1L))
  lower <- if (is.null(parameter$MassRangeBegin)) 0 else parameter$MassRangeBegin
  upper <- if (is.null(parameter$MassRangeEnd)) Inf else parameter$MassRangeEnd
  valid <- which(is.finite(mz) & is.finite(intensity) & intensity > 0 &
                   mz >= lower & mz <= upper & abs(mz - precursor_mz) > tolerance)
  valid <- valid[order(mz[valid], -intensity[valid])]
  valid <- valid[!duplicated(mz[valid])]
  mz <- mz[valid]
  intensity <- sqrt(intensity[valid])
  observed_matches <- function(target) {
    target <- target[is.finite(target)]
    if (!length(mz) || !length(target)) return(integer())
    index <- findInterval(target, mz)
    right <- pmin(index + 1L, length(mz))
    left <- pmax(index, 1L)
    nearest <- ifelse(abs(mz[left] - target) <= abs(mz[right] - target), left, right)
    sort(unique(nearest[abs(mz[nearest] - target) < tolerance]))
  }

  # Chain diagnostics depend on composition and sn-2 placement. Reuse each
  # diagnostic group across all double-bond positional isomers.
  is_tg <- identical(class, "TG")
  compositions <- gsub("\\([0-9ZEze,]+\\)", "", hypotheses[eligible])
  if (is_tg) {
    compositions <- substring(compositions, 4L)
  } else if (class != "Cer") {
    # Chain diagnostic masses depend on the oxygen count, even when OH sites differ.
    oxidized <- which(grepl("OH", compositions, fixed = TRUE))
    labels <- compositions[oxidized]
    sites <- gregexpr("\\((?:[0-9]+OH,?)+\\)", labels, perl = TRUE)
    replacement <- lapply(regmatches(labels, sites), function(x) {
      if (length(x)) paste0(";O", lengths(strsplit(x, ",", fixed = TRUE))) else character()
    })
    regmatches(labels, sites) <- replacement
    compositions[oxidized] <- labels
  }
  groups <- split(seq_along(eligible), origins[eligible])
  supported_chains <- matched_peaks <- integer(length(eligible))
  matched_intensity <- numeric(length(eligible))
  composition_groups <- character(length(eligible))
  precursor_error <- rep(Inf, length(eligible))
  for (group in groups) {
    j <- eligible[group[1L]]
    reference_mz <- as.numeric(candidates$PrecursorMZ[[j]])
    if (is.finite(reference_mz)) precursor_error[group] <- abs(reference_mz - precursor_mz)
    inputs <- reference_inputs(candidates[j, , drop = FALSE],
                              if (is.finite(reference_mz)) reference_mz else precursor_mz)
    composition_sets <- split(group, compositions[group])
    cache <- new.env(parent = emptyenv())
    chain_matches <- function(label, sn2) {
      key <- paste(sn2, label, sep = ":")
      if (!exists(key, envir = cache, inherits = FALSE)) {
        chain <- .eid_sg_parse_chains(list(Name = paste("TG", label)))
        peaks <- if (sn2) {
          .eid_sg_tg_position_peaks(NULL, inputs$mass, chain, inputs$adduct)
        } else .eid_sg_tg_chain_peaks(NULL, inputs$mass, chain, inputs$adduct)
        assign(key, observed_matches(peaks$Mass), envir = cache)
      }
      get(key, envir = cache, inherits = FALSE)
    }
    for (variants in composition_sets) {
      composition <- compositions[variants[1L]]
      if (is_tg) {
        tokens <- strsplit(composition, "/", fixed = TRUE)[[1L]]
        if (length(tokens) != 3L) next
        # Swapping outer chains leaves chain-level evidence unchanged.
        composition_groups[variants] <- paste(c(origins[j], tokens[2L], sort(tokens[c(1L, 3L)])),
                                              collapse = "/")
        if (!length(mz) || !is.finite(inputs$mass) ||
            !inputs$adduct %in% c("[M+H]+", "[M+NH4]+", "[M+Na]+")) next
        hits <- Map(chain_matches, tokens, c(FALSE, TRUE, FALSE))
        supported_chains[variants] <- length(unique(tokens[lengths(hits) > 0L]))
        matched <- sort(unique(unlist(hits, use.names = FALSE)))
      } else {
        composition_groups[variants] <- paste(origins[j], composition, sep = ":")
        lipid <- list(Name = composition, Mass = inputs$mass)
        if (!length(mz) || !is.finite(inputs$mass) ||
            !can_generate_eid_lipid_spectrum(lipid, inputs$adduct)) next
        peaks <- .eid_sg_generate_class(lipid, .eid_sg_class(composition), inputs$adduct)$Spectrum
        diagnostic <- grepl("(^|,)(acylchain|snposition)(,|$)", peaks$SpectrumComment)
        matched <- observed_matches(peaks$Mass[diagnostic])
      }
      matched_peaks[variants] <- length(matched)
      matched_intensity[variants] <- sum(intensity[matched])
    }
  }

  # Give equally supported compositions representation before filling the
  # remaining slots with additional double-bond positions from each group.
  within_composition <- stats::ave(seq_along(eligible), composition_groups, supported_chains,
                                  matched_peaks, matched_intensity, FUN = seq_along)
  ranked <- order(-supported_chains, -matched_peaks, -matched_intensity, within_composition, precursor_error,
                  hypotheses[eligible], method = "radix")
  selected <- ranked[seq_len(limit)]
  rejected <- ranked[seq.int(limit + 1L, length(ranked))]
  keep[eligible[rejected]] <- FALSE
  boundary <- ranked[c(limit, limit + 1L)]
  stats <- list(CandidatesBefore = length(eligible), CandidatesRetained = length(selected),
                CandidatesFiltered = length(rejected),
                CandidatesWithEvidence = sum(matched_peaks > 0L),
                RetainedWithEvidence = sum(matched_peaks[selected] > 0L),
                CutoffTied = length(unique(supported_chains[boundary])) == 1L &&
                  length(unique(matched_peaks[boundary])) == 1L &&
                  length(unique(matched_intensity[boundary])) == 1L)
  list(keep = keep, stats = stats)
}

.lipid_eid_hydroxyl_ladder_losses <- function(class, chains, chain_index, adduct, name) {
  if (class == "SHexCer") {
    if (!adduct %in% c("[M+H]+", "[M+Na]+") ||
        nrow(chains) != 2L || chain_index != 2L ||
        chains$type[1L] != "sphingo" || chains$type[2L] != "acyl" ||
        chains$oxidation[1L] != 2L || !grepl("/", name, fixed = TRUE)) return(NULL)
    return(.eid_sg_mass(0, 0, 0, 3, 0, 1) +
             if (adduct == "[M+H]+") .eid_sg_h2o else 0)
  }
  if (class == "Cer_NP") {
    if (!adduct %in% c("[M+H]+", "[M+H-H2O]+", "[M-H2O+H]+") ||
        nrow(chains) != 2L || chain_index != 1L ||
        chains$type[1L] != "sphingo" || chains$type[2L] != "acyl" ||
        chains$oxidation[2L] != 0L || !grepl("/", name, fixed = TRUE)) return(NULL)
    return(0)
  }
  protonated <- c("PC", "PE", "PS", "EtherPC", "EtherPE", "LPC", "LPE", "LPS")
  proton_or_ammonium <- c("PG", "PI", "PA", "DG", "TG", "LPG", "LPI")
  if ((class %in% protonated && adduct != "[M+H]+") ||
      (class %in% proton_or_ammonium && !adduct %in% c("[M+H]+", "[M+NH4]+")) ||
      !class %in% c(protonated, proton_or_ammonium)) return(NULL)
  expected_chains <- if (class == "TG") 3L else 2L
  if (nrow(chains) != expected_chains) return(NULL)
  if (class %in% c("EtherPC", "EtherPE")) {
    if (sum(chains$type == "alkyl") != 1L || sum(chains$type == "acyl") != 1L) return(NULL)
  } else if (any(chains$type != "acyl")) {
    return(NULL)
  }
  if (class %in% c("LPC", "LPE", "LPG", "LPI", "LPS") &&
      chains$carbon[3L - chain_index] != 0L) return(NULL)
  if (class %in% c("DG", "TG") && grepl(";", name, fixed = TRUE)) return(NULL)

  adduct_shift <- .eid_sg_ion_mz(0, adduct) - .eid_sg_proton
  switch(class,
    PC = 0, PE = c(0, .eid_sg_header$PE), PS = .eid_sg_header$PS,
    PG = .eid_sg_header$PG + adduct_shift,
    PI = .eid_sg_header$PI + adduct_shift,
    PA = .eid_sg_header$PA_H3PO4 + adduct_shift,
    EtherPC = 0, EtherPE = 0,
    LPC = 0, LPE = 0, LPS = 0,
    LPG = if (adduct == "[M+NH4]+") .eid_sg_ion_mz(0, adduct) + .eid_sg_h2o else .eid_sg_h2o,
    LPI = adduct_shift + .eid_sg_h2o,
    DG = adduct_shift + .eid_sg_h2o,
    TG = vapply(setdiff(seq_len(nrow(chains)), chain_index), function(i) {
      .eid_sg_typed_chain_mass(chains[i, , drop = FALSE]) + .eid_sg_o + adduct_shift
    }, numeric(1L))
  )
}

.lipid_filter_eid_hydroxyls <- function(candidates, scan, parameter, top_k, precursor_mz, ion_mode) {
  keep <- rep(TRUE, nrow(candidates))
  stats <- list(CandidatesBefore = nrow(candidates), CandidatesFiltered = 0L,
                GroupsEvaluated = 0L, GroupsWithEvidence = 0L,
                GroupsWithoutEvidenceCapped = 0L, GroupsWithTiesCapped = 0L)
  if (!identical(ion_mode, "Positive")) return(list(keep = keep, stats = stats))
  names <- candidates$GeneratedDoubleBondHypothesis
  adduct <- candidates$Adduct
  candidate_class <- sub("[[:space:]].*$", "", names)
  classes <- c("PC", "PE", "PS", "PG", "PI", "PA", "EtherPC", "EtherPE",
               "LPC", "LPE", "LPG", "LPI", "LPS", "DG", "TG", "Cer_NP", "SHexCer")
  eligible <- which(!is.na(names) & candidate_class %in% classes &
                    !is.na(adduct) & adduct %in%
                      c("[M+H]+", "[M+NH4]+", "[M+Na]+", "[M+H-H2O]+", "[M-H2O+H]+"))
  if (!length(eligible)) return(list(keep = keep, stats = stats))

  peaks <- scan$Spectrum
  mz <- vapply(peaks, function(peak) as.numeric(peak$Mass), numeric(1L))
  intensity <- vapply(peaks, function(peak) as.numeric(peak$Intensity), numeric(1L))
  if (any(!is.finite(mz)) || any(!is.finite(intensity)) || any(intensity < 0)) {
    stop("Experimental hydroxyl filtering requires finite peak masses and non-negative finite intensities.",
         call. = FALSE)
  }
  mz <- sort(mz[intensity > 0])

  oh_pattern <- "\\((?:[0-9]+OH,?)+\\)"
  matches <- gregexpr(oh_pattern, names[eligible], perl = TRUE)
  oh_labels <- regmatches(names[eligible], matches)
  single <- lengths(oh_labels) == 1L
  eligible <- eligible[single]
  oh_labels <- oh_labels[single]
  if (!length(eligible)) return(list(keep = keep, stats = stats))

  base_names <- gsub(oh_pattern, "(OH)", names[eligible], perl = TRUE)
  keys <- paste(match(base_names, unique(base_names)),
                match(candidates$Table[eligible], unique(candidates$Table[eligible])),
                match(candidates$ID[eligible], unique(candidates$ID[eligible])),
                match(candidates$ExactMass[eligible], unique(candidates$ExactMass[eligible])),
                match(candidates$MolecularWeight[eligible], unique(candidates$MolecularWeight[eligible])),
                match(candidates$PrecursorMZ[eligible], unique(candidates$PrecursorMZ[eligible])),
                match(adduct[eligible], unique(adduct[eligible])),
                sep = ":")
  groups <- split(seq_along(eligible), keys)
  for (group in groups) {
    if (length(group) <= top_k) next
    indices <- eligible[group]
    chains <- .eid_sg_parse_chains(list(Name = names[indices[1L]]))
    class <- .eid_sg_class(names[indices[1L]])
    if (!nrow(chains)) next
    if (class == "SHexCer") {
      if (nrow(chains) != 2L || chains$oxidation[2L] == 0L) next
      chain_index <- 2L
    } else {
      if (sum(chains$oxidation > 0L) != 1L) next
      chain_index <- which(chains$oxidation > 0L)
    }
    losses <- .lipid_eid_hydroxyl_ladder_losses(class, chains, chain_index,
                                                adduct[indices[1L]], names[indices[1L]])
    if (is.null(losses)) next
    chain <- chains[chain_index, , drop = FALSE]
    carbon <- chain$carbon
    bonds <- unlist(chain$positions, use.names = FALSE)
    if (carbon <= 1L || length(bonds) != chain$double_bond ||
        anyNA(bonds) || any(bonds < 1L | bonds >= carbon) || anyDuplicated(bonds)) next
    hydroxyls <- lapply(oh_labels[group], function(label) {
      as.integer(sub("OH$", "", strsplit(substr(label, 2L, nchar(label) - 1L), ",", fixed = TRUE)[[1L]]))
    })
    sphingo <- identical(as.character(chain$type), "sphingo")
    if (any(vapply(hydroxyls, function(positions) {
      length(positions) != chain$oxidation || anyNA(positions) ||
        any(positions < (if (sphingo) 1L else 2L) | positions > carbon) ||
        anyDuplicated(positions) > 0L
    }, logical(1L)))) next
    input <- .lipid_collision_reference_inputs(candidates[indices[1L], , drop = FALSE],
                                                precursor_mz, "EID", ion_mode)
    if (!is.finite(input$mass)) next
    reference_mz <- .eid_sg_ion_mz(input$mass, input$adduct)
    if (sphingo && carbon <= 3L) next
    cleavage <- seq.int(carbon, if (sphingo) 4L else 2L)
    n_steps <- length(cleavage)
    db_hydrogens <- vapply(cleavage, function(c) sum(bonds >= c) + sum(bonds + 1L >= c), integer(1L))
    if (sphingo) db_hydrogens <- db_hydrogens + sum(bonds < 3L) + sum(bonds + 1L < 3L)
    base <- reference_mz -
      seq_len(n_steps) * .eid_sg_ch2 - .eid_sg_h +
      if (sphingo) .eid_sg_o else 0
    base <- base + db_hydrogens * .eid_sg_h
    state_scores <- matrix(FALSE, nrow = n_steps, ncol = chain$oxidation + 1L)
    for (loss in if (length(mz)) losses else numeric()) {
      for (o in 0:chain$oxidation) {
        for (shift in c(-.eid_sg_h, 0, .eid_sg_h)) {
          target <- base - loss - o * .eid_sg_o + shift
          index <- findInterval(target, mz)
          left <- abs(target - mz[pmax(index, 1L)])
          right <- abs(target - mz[pmin(index + 1L, length(mz))])
          left[index == 0L] <- Inf
          right[index == length(mz)] <- Inf
          state_scores[, o + 1L] <- state_scores[, o + 1L] |
            (target >= parameter$MassRangeBegin & target <= parameter$MassRangeEnd &
               pmin(left, right) < parameter$Ms2Tolerance)
        }
      }
    }
    states <- vapply(hydroxyls, function(positions) {
      as.integer(rowSums(outer(cleavage, positions, `<=`)) +
                   if (sphingo) sum(positions < 3L) else 0L)
    }, integer(n_steps))
    matched <- matrix(state_scores[cbind(rep(seq_len(n_steps), length(group)),
                                        as.vector(states) + 1L)], nrow = n_steps)
    informative <- rowSums(matched) > 0L & rowSums(matched) < ncol(matched)
    stats$GroupsEvaluated <- stats$GroupsEvaluated + 1L
    scores <- colSums(matched[informative, , drop = FALSE])
    if (sum(informative) >= 2L && max(scores) >= 2L) {
      stats$GroupsWithEvidence <- stats$GroupsWithEvidence + 1L
    } else {
      stats$GroupsWithoutEvidenceCapped <- stats$GroupsWithoutEvidenceCapped + 1L
    }
    ranked <- order(-scores, seq_along(scores))
    if (scores[ranked[top_k]] == scores[ranked[top_k + 1L]]) {
      stats$GroupsWithTiesCapped <- stats$GroupsWithTiesCapped + 1L
    }
    keep[indices[ranked[-seq_len(top_k)]]] <- FALSE
  }
  stats$CandidatesFiltered <- sum(!keep)
  list(keep = keep, stats = stats)
}

#' PerformLipidsAnalysis
#'
#' Perform lipidomics database searching after MS2 consensus generation.
#' This function queries a large sqlite lipidomics database by precursor m/z
#' (within ppm tolerance) using Rcpp, then scores candidate spectra with
#' \code{calculate_score}.
#'
#' Expected upstream steps:
#' \code{PerformMSnImport()} -> \code{PerformDDADeconvolution()}/\code{PerformDIADeconvolution()} -> \code{PerformSpectrumConsenus()}.
#'
#' @param mSet mSet object containing consensus spectra in \code{mSet@MSnResults$Concensus_spec}.
#' @param database_path Path to lipidomics sqlite database.
#' @param precursor_ppm Numeric ppm tolerance used to extract precursor-matched candidates.
#' @param max_candidates Integer, max candidates fetched per feature across all tables.
#' @param max_per_table Integer, max candidates fetched from each table.
#' @param top_n Integer, number of top-scoring hits kept for each feature.
#'   For generated OAD/EID candidates, all hits tied at the cutoff are retained.
#' @param parameter Optional search parameter list used by \code{calculate_score}.
#'   When omitted, \code{new_ms_ref_search_parameter()} is used. To select the
#'   collision-energy spectrum model for generated lipid candidates, set its
#'   \code{CollisionType} field to \code{"OAD"}, \code{"EID"}, or \code{"EIEIO"}; for example,
#'   \code{parameter <- new_ms_ref_search_parameter(); parameter$CollisionType <- "EID"}.
#'   The collision type is used for real-time spectrum generation only when
#'   \code{source_type = "GeneratedLipid"}. For generated EID/OAD references,
#'   \code{candidate_selection} is \code{"all"} by default; set
#'   \code{parameter$candidate_selection <- "top_match"} to expand only the
#'   highest-scoring non-generated reference match.
#'   The database-fragment prefilter is enabled for generated EID/OAD searches;
#'   set \code{parameter$database_fragment_prefilter <- FALSE} to disable it.
#'   \code{parameter$eid_candidate_limit_per_class} limits generated EID
#'   hypotheses sent to full scoring to 2500 per lipid class per feature,
#'   including TG. Set it to \code{Inf} to score every generated hypothesis
#'   that passes the other filters.
#'   For generated EID references, \code{parameter$hydroxyl_position_mode}
#'   defaults to \code{"curated"}; set it to \code{"all"} to enumerate all
#'   available hydroxyl positions as before.
#'   \code{parameter$lipid_bond_rules} selects the acyl and sphingoid
#'   double-bond rules and the EID hydroxyl candidate dictionary.
#'   The choices are \code{"mammalian"} (default) and \code{"plant"}.
#'   Plant rules propose 16:1(3E) for phosphatidylglycerol at sn-2 when
#'   chain order is available. Sphingoid rules include delta-8 in plant mode
#'   and delta-14 in mammalian mode. Explicit double-bond positions are retained.
#'   Set \code{parameter$hydroxyl_prefilter <- TRUE} to enable the experimental
#'   hydroxyl prefilter, and optionally set \code{parameter$hydroxyl_prefilter_top_k}
#'   to a positive integer (default 10).
#' @param source_type Character source tag passed to \code{calculate_score}.
#'   Use \code{"GeneratedLipid"} together with \code{parameter$CollisionType}
#'   set to \code{"OAD"}, \code{"EID"}, or \code{"EIEIO"} to select the corresponding
#'   reference spectrum during analysis; other source types keep the database
#'   spectrum unchanged.
#' @param use_isotopes Logical, whether to extract scan isotope envelope around precursor and fetch reference isotope patterns (default FALSE).
#' @param ncore Positive integer number of workers for candidate scoring (default 1).
#'   Multiple workers score candidates within each feature; candidate expansion
#'   and database searching remain serial. Workers require additional memory.
#'
#' @return Updated \code{mSet} object with:
#' \itemize{
#'   \item \code{mSet@MSnResults$LipidMatchRes}: per-feature ranked scoring results.
#'   With \code{parameter$candidate_selection} set to \code{"top_match"} for generated EID/OAD,
#'   \code{SeedStatus} records whether a reference match was found, and
#'   \code{SeedScore} and \code{SeedCandidate} preserve the selected database
#'   annotation when present. \code{CandidateCount} remains the original
#'   number of precursor-matched records.
#'   When the experimental hydroxyl prefilter is applied, \code{HydroxylPrefilter}
#'   reports the number of candidates before filtering, candidates removed,
#'   groups evaluated, groups with sufficient evidence, groups capped without
#'   sufficient evidence and groups whose ties were split.
#'   \code{DatabaseFragmentPrefilter} reports the number of candidates before
#'   and removed by the database-fragment test when enabled. Counts are
#'   expanded hypotheses after any hydroxyl prefilter, not original records.
#'   \code{GeneratedEidTgBypassed} counts generated EID TG hypotheses routed
#'   directly to TG shortlisting and scoring.
#'   \code{GeneratedEidClassBypassed} counts generated EID hypotheses routed
#'   directly to shortlisting for other classes that exceed their limit.
#'   When the EID TG limit is reached, \code{EidTgShortlist} reports how many
#'   TG hypotheses were considered, retained, and supported by chain evidence,
#'   and whether the cutoff split equally supported candidates.
#'   \code{EidClassShortlist} reports the same diagnostics by lipid class.
#'   \code{EidTgBestHit} reports the highest-scoring generated EID TG
#'   hypothesis and its overall rank, including when it falls outside
#'   \code{LipidTopHits}.
#'   \item \code{mSet@MSnResults$LipidTopHits}: summary table of the top-\code{top_n} hits per feature.
#'   Its \code{ReferenceDoubleBondAnnotation} column contains the reference
#'   candidate's lipid name when it explicitly specifies double-bond positions
#'   for EID or OAD; otherwise it is \code{NA}. These are reference annotations,
#'   not positions independently localized or confirmed by the scoring workflow.
#'   \code{GeneratedDoubleBondHypothesis} contains the predicted candidate name
#'   when an OAD/EID positional hypothesis was generated, and \code{NA} otherwise.
#'   A hypothesis is not a confirmed double-bond assignment. \code{InChIKey} and
#'   \code{LibraryID} identify the original database record, not necessarily
#'   the generated isomer.
#' }
#' @details
#' To use OAD-generated references:
#' \preformatted{
#' parameter <- new_ms_ref_search_parameter()
#' parameter$CollisionType <- "OAD"
#' parameter$lipid_bond_rules <- "plant" # optional; default is "mammalian"
#' parameter$candidate_selection <- "top_match" # optional; default is "all"
#' mSet <- PerformLipidsAnalysis(mSet, parameter = parameter,
#'                               source_type = "GeneratedLipid")
#' }
#' Replace \code{"OAD"} with \code{"EID"} to use EID-generated references.
#' For supported unoxidized acyl lipids, including cardiolipin and cholesterol
#' esters and ether PC/PE lipids (plus selected isotope-labelled lipids for OAD), positional candidates
#' are expanded from all precursor-matched database records, including sum
#' compositions, before generating and scoring their reference spectra. Set
#' \code{parameter$candidate_selection <- "top_match"} to expand only the best
#' non-generated reference match instead.
#' Seed selection uses OptiLCMS non-generated scoring and its match thresholds;
#' this is not guaranteed to reproduce MSDIAL's seed scoring. If no reference
#' match is found, no generated hypotheses are scored and suggested database
#' annotations, if any, are returned instead. If no generated spectrum can be
#' scored, the original seed is returned. Ties between seed scores are resolved
#' by the original candidate order. OAD
#' uses a minimum chain length of 12 for sum-composition decomposition; EID
#' uses 8. OAD molecular-species chains are ordered by double-bond count
#' and carbon count, as in MSDIAL. Expansion may be computationally expensive.
#' Before final scoring, the database-fragment prefilter requires at least two
#' experimental peaks within strictly less than 0.01 Da of a database peak.
#' It uses all peaks, including precursor peaks, without intensity filtering;
#' multiple experimental peaks may match the same database peak. Empty
#' database spectra fail the test. This is a potentially lossy filter: database
#' spectra may differ from generated EID/OAD spectra, so valid candidates may be
#' discarded. The workflow warns when candidates are removed. It runs after
#' seed selection and hypothesis expansion, so it does not reduce their cost.
#' Generated EID TG hypotheses skip the library-fragment test because their
#' predicted diagnostic fragments can differ from the seed library spectrum.
#' After the enabled prefilters, the generated EID TG shortlist ranks excess
#' TG hypotheses by the number of distinct chains and experimental peaks that
#' match predicted acyl-chain or sn-2 diagnostic fragments. It uses
#' \code{parameter$Ms2Tolerance}, uses matched experimental intensity to
#' break count ties, and favors representing different chain
#' compositions when their evidence ties. Positional isomers can share the
#' same chain evidence, so a finite limit can discard the best full-spectrum
#' match.
#' For other generated EID classes above their configured cap, the workflow
#' skips the library-fragment test and ranks compositions using predicted
#' acyl-chain and sn-position fragments from the class's EID reference model.
#' It counts distinct matching experimental peaks and uses their intensities
#' and composition diversity to break ties. With weak or tied evidence, the
#' cap can remove valid positional isomers.
#' In \code{"curated"} mode, EID uses a dictionary keyed by chain type, carbon
#' count, product double-bond positions and oxygen count. It includes
#' documented structures such as selected free oxylipins and phytosphingosine,
#' additional position hypotheses, and combinations generated by rules for
#' very-long-chain fatty acids. These are positional candidates for spectral
#' matching. Evidence for a free fatty acid applies to that structure, and
#' occurrence in an esterified lipid, tissue, or species requires its own
#' evidence. Matching entries can supply missing double-bond positions for
#' oxidized chains. If no entry matches, the oxygen annotation stays unresolved
#' and the workflow warns. Explicit hydroxyl positions are preserved.
#' OAD uses the selected double-bond rules.
#' The separate \code{BuildLipidSpectraDatabase()} builder still uses exhaustive
#' EID hydroxyl enumeration.
#' The optional hydroxyl prefilter is unvalidated and may discard correct
#' structures or the best full-scoring result. It applies only to generated EID
#' PC, PE, PS, PG, PI, PA, ether PC/PE, LPC, LPE, LPG, LPI, LPS, DG, TG
#' and Cer_NP candidates with one explicitly hydroxylated chain and resolved
#' double bonds. SHexCer is also eligible when the sphingoid chain has the
#' standard \code{;O2} notation and its acyl chain is explicitly hydroxylated.
#' PC, PE, PS, ether PC/PE, LPC, LPE and LPS require \code{[M+H]+}; the other
#' supported glycerolipid classes also allow \code{[M+NH4]+}. Cer_NP accepts
#' \code{[M+H]+} and \code{[M+H-H2O]+}; SHexCer accepts \code{[M+H]+} and
#' \code{[M+Na]+}. The filter uses the generator's
#' class- and adduct-specific ladder neutral losses. Within each database
#' record, adduct, chain order and double-bond pattern, it ranks hydroxyl
#' placements by the number of
#' position-discriminating EID ladder cleavages with a matching observed peak.
#' It retains at most \code{parameter$hydroxyl_prefilter_top_k} placements per
#' eligible group, breaking ties by input order. This cap also applies when
#' fewer than two discriminating cleavages support a placement, including when
#' no peaks match. In those cases the selection may be arbitrary and is not
#' evidence of localization. A warning reports groups capped with insufficient
#' evidence or split ties. This count-based ranking differs from intensity-based
#' dynamic programming. Other candidates, including OAD
#' candidates and other structures with multiple oxidized chains, remain unchanged.
#' The filter runs after hypothesis expansion, so it does not reduce expansion memory.
#' Duplicate generated hypotheses with the same neutral mass and adduct are
#' scored once, using the first database record; other records' identifiers and
#' metadata are not retained for that hypothesis. Candidates without generated
#' hypotheses remain separate.
#' Existing E/Z labels are retained when other double-bond positions are
#' generated; MSDIAL's omega-series enumeration can discard these labels.
#' OAD also expands position-level ether LPC/LPE with one empty \code{0:0}
#' chain, using MSDIAL's default ether-lyso spectrum generator.
#' EID single-chain LPC, LPE, LPG, LPI and LPS candidates are expanded into
#' both sn arrangements, such as \code{LPC 18:2(9,12)/0:0} and
#' \code{LPC 0:0/18:2(9,12)}.
#' EID PC, PE, PS, LPC, LPE and LPS spectra require \code{[M+H]+}; EID DG, TG,
#' PA, PG, PI, LPG and LPI spectra require \code{[M+H]+} or \code{[M+NH4]+};
#' hypotheses with unsupported adducts are not scored.
#' OAD and EID also expand position-level sphingomyelin and Cer/Cer_NS/Cer_NDS
#' ceramides with a sphingoid chain expressed as \code{;O2} or
#' \code{(1OH,3OH)} and an unoxidized acyl chain. EID also expands SM and
#' ceramide sum compositions with \code{;O2} and requires \code{[M+H]+} or
#' \code{[M+Na]+} for SM. OAD expands SM and ceramide sums with \code{;O2}, using
#' corrected oxidation distribution rather than the inspected MSDIAL sum-chain
#' behavior. SM and ceramide OAD fragments localize the acyl chain, not the sphingoid chain.
#' OAD also expands \code{SM_d9} and \code{Cer_NS_d7} with the same chain rules.
#' EID and OAD expand Cer_AS/Cer_ADS and Cer_BS/Cer_BDS with respectively
#' \code{(2OH)} or \code{(3OH)} on the acyl chain, including \code{;O3} sum
#' compositions. EID also supports the corresponding position-level \code{Cer}
#' names, and accepts \code{[M+H]+} or \code{[M+H-H2O]+} but not \code{[M+Na]+}.
#' OAD uses an experimental extension of the ordinary ceramide generator for
#' these classes; it has not been validated by MSDIAL.
#' EID and OAD expand Cer_NP, Cer_AP and Cer_ABP with a saturated sphingoid chain
#' containing three hydroxyls, and their \code{;O3}, \code{;O4} and \code{;O5}
#' sum compositions, respectively. Cer_AP and Cer_ABP require \code{(2OH)} and
#' \code{(2OH,3OH)} on the acyl chain. EID uses MSDIAL's non-EID phytoceramide
#' generator; Cer_ABP is not registered in MSDIAL's EID facade. OAD uses an
#' experimental extension of MSDIAL's ordinary ceramide generator, not an
#' MSDIAL-validated phytoceramide model; the workflow warns when it is used.
#' OAD leaves unspecified sphingoid hydroxyl positions unresolved.
#' EID also expands HexCer_NS and HexCer_NDS with a \code{;O2} sphingoid chain
#' and unoxidized acyl chain, including \code{;O2} sums, using MSDIAL's non-EID
#' HexCer generator. Only its \code{[M+Na]+} spectra include double-bond ladders.
#' HexCer_NDS is not registered in MSDIAL's EID facade. The workflow warns
#' when experimental EID or OAD class extensions are used; generated spectra
#' expose \code{ExperimentalEID} or \code{ExperimentalOAD} markers.
#' EID expands SHexCer \code{;O2} sphingoid structures with an unoxidized or
#' hydroxylated acyl chain. Its class and chain peaks follow MSDIAL's default
#' SHexCer generator. The positional ladders are an experimental extension of
#' the commented-out ladder calls in that generator, not an MSDIAL-validated
#' model, and may give incorrect rankings. OAD SHexCer is not supported.
#' For single-chain oxidized LPC/LPE/LPG/LPI/LPS and chain-resolved oxidized PC/PE/PG/PI/PS/PA/DG/TG, OAD
#' preserves unspecified oxidation positions, while EID enumerates hydroxyl
#' positions and, for molecular-species inputs, both sn arrangements.
#' EID also scores the original position-level reference when its double bonds
#' are resolved but its hydroxyl positions are not, as in MSDIAL.
#' OAD also expands oxidized LPA; EID does not. Oxidized ether PC/PE and
#' oxidized PC/PE/PG/PI/PS/PA/DG/TG sum compositions are also expanded
#' with these oxidation rules. Oxidation is distributed between chains, correcting
#' the inspected MSDIAL sum-chain behavior. As in
#' MSDIAL, position-level PE/PG/PI/PS/PA/DG/TG and LPC/LPE/LPG/LPI/LPS/LPA OAD spectra have
#' no double-bond fragments.
#' Other ether, sphingoid, oxidized and unsupported structures are not expanded;
#' a warning is issued and their existing reference-scoring behavior is retained.
#' The current spectrum generators and scoring are not fully equivalent to
#' MSDIAL and the hypotheses must not be interpreted as confirmed positions.
#' EIEIO and EID use distinct scoring paths. EIEIO uses the translated
#' EIEIO diagnostic-fragment scorer; EID uses the EID scorer. Set
#' \code{parameter$CollisionType} to \code{"EIEIO"} for EIEIO scoring.
#' @export
PerformLipidsAnalysis <- function(
  mSet = NULL,
  database_path = "/Volumes/ExtremeSSD/Lipidomics_projects/database_curation/lipidomics_complete.sqlite",
  precursor_ppm = 10,
  max_candidates = 300L,
  max_per_table = 100L,
  top_n = 5L,
  parameter = NULL,
  source_type = "MspDB",
  use_isotopes = FALSE,
  ncore = 1L) {

  if (!is.numeric(ncore) || is.complex(ncore) || length(ncore) != 1L || is.na(ncore) ||
      !is.finite(ncore) || ncore < 1 || ncore != floor(ncore) ||
      ncore > .Machine$integer.max) {
    stop("ncore must be a positive finite integer.", call. = FALSE)
  }
  ncore <- as.integer(ncore)
  if (is.null(mSet)) {
    stop("mSet is required. Please run PerformSpectrumConsenus() first.")
  }
  if (is.null(mSet@MSnResults[["Concensus_spec"]])) {
    stop("Consensus spectra missing. Please run PerformSpectrumConsenus() first.")
  }
  if (!file.exists(database_path)) {
    stop("database_path does not exist: ", database_path)
  }
  if (!is.numeric(precursor_ppm) || precursor_ppm <= 0) {
    stop("precursor_ppm must be a positive numeric value.")
  }
  if (!is.integer(max_candidates)) {
    max_candidates <- as.integer(max_candidates)
  }
  if (!is.integer(max_per_table)) {
    max_per_table <- as.integer(max_per_table)
  }
  if (!is.integer(top_n)) {
    top_n <- as.integer(top_n)
  }
  if (max_candidates <= 0L || max_per_table <= 0L || top_n <= 0L) {
    stop("max_candidates, max_per_table and top_n must all be positive integers.")
  }
  if (!exists("calculate_score", mode = "function", inherits = TRUE)) {
    stop("calculate_score() was not found. Please ensure LipidsScoring.R is loaded.")
  }
  if (!exists("lipidomics_db_search_precursor_cpp", mode = "function", inherits = TRUE)) {
    stop("lipidomics_db_search_precursor_cpp() was not found. Reinstall/rebuild package to register Rcpp exports.")
  }

  if (is.null(parameter)) {
    parameter <- new_ms_ref_search_parameter()
  }
  candidate_selection <- parameter$candidate_selection
  if (is.null(candidate_selection)) candidate_selection <- "all"
  if (!is.character(candidate_selection) || length(candidate_selection) != 1L ||
      is.na(candidate_selection) || !candidate_selection %in% c("top_match", "all")) {
    stop('parameter$candidate_selection must be "top_match" or "all".', call. = FALSE)
  }
  database_fragment_prefilter <- parameter[["database_fragment_prefilter", exact = TRUE]]
  if (is.null(database_fragment_prefilter)) database_fragment_prefilter <- TRUE
  if (!is.logical(database_fragment_prefilter) || length(database_fragment_prefilter) != 1L ||
      is.na(database_fragment_prefilter)) {
    stop("parameter$database_fragment_prefilter must be TRUE or FALSE.", call. = FALSE)
  }
  eid_class_limit <- parameter[["eid_candidate_limit_per_class", exact = TRUE]]
  if (is.null(eid_class_limit)) eid_class_limit <- 2500L
  if (!is.numeric(eid_class_limit) || is.complex(eid_class_limit) ||
      length(eid_class_limit) != 1L || is.na(eid_class_limit) ||
      eid_class_limit < 1 || eid_class_limit != floor(eid_class_limit) ||
      (is.finite(eid_class_limit) && eid_class_limit > .Machine$integer.max)) {
    stop("parameter$eid_candidate_limit_per_class must be a positive integer or Inf.", call. = FALSE)
  }
  hydroxyl_position_mode <- parameter[["hydroxyl_position_mode", exact = TRUE]]
  if (is.null(hydroxyl_position_mode)) hydroxyl_position_mode <- "curated"
  if (!is.character(hydroxyl_position_mode) || length(hydroxyl_position_mode) != 1L ||
      is.na(hydroxyl_position_mode) || !hydroxyl_position_mode %in% c("curated", "all")) {
    stop('parameter$hydroxyl_position_mode must be "curated" or "all".', call. = FALSE)
  }
  lipid_bond_rules <- parameter[["lipid_bond_rules", exact = TRUE]]
  if (is.null(lipid_bond_rules)) lipid_bond_rules <- "mammalian"
  if (!is.character(lipid_bond_rules) || length(lipid_bond_rules) != 1L ||
      is.na(lipid_bond_rules) || !lipid_bond_rules %in% c("mammalian", "plant")) {
    stop('parameter$lipid_bond_rules must be "mammalian" or "plant".', call. = FALSE)
  }
  old_bond_rules <- options(OptiLCMS.lipid_bond_rules = lipid_bond_rules)
  on.exit(options(old_bond_rules), add = TRUE)
  hydroxyl_prefilter <- parameter[["hydroxyl_prefilter", exact = TRUE]]
  if (is.null(hydroxyl_prefilter)) hydroxyl_prefilter <- FALSE
  if (!is.logical(hydroxyl_prefilter) || length(hydroxyl_prefilter) != 1L ||
      is.na(hydroxyl_prefilter)) {
    stop("parameter$hydroxyl_prefilter must be TRUE or FALSE.", call. = FALSE)
  }
  hydroxyl_top_k <- parameter[["hydroxyl_prefilter_top_k", exact = TRUE]]
  if (is.null(hydroxyl_top_k)) hydroxyl_top_k <- 10L
  if (hydroxyl_prefilter &&
      (!is.numeric(hydroxyl_top_k) || is.complex(hydroxyl_top_k) ||
       length(hydroxyl_top_k) != 1L || is.na(hydroxyl_top_k) ||
       !is.finite(hydroxyl_top_k) || hydroxyl_top_k < 1 ||
       hydroxyl_top_k != floor(hydroxyl_top_k) || hydroxyl_top_k > .Machine$integer.max)) {
    stop("parameter$hydroxyl_prefilter_top_k must be a positive integer.", call. = FALSE)
  }
  if (hydroxyl_prefilter && identical(source_type, "GeneratedLipid") &&
      identical(parameter$CollisionType, "EID")) {
    for (field in c("Ms2Tolerance", "MassRangeBegin", "MassRangeEnd")) {
      value <- parameter[[field]]
      if (!is.numeric(value) || is.complex(value) || length(value) != 1L ||
          is.na(value) || !is.finite(value)) {
        stop("parameter$", field, " must be a finite numeric value for hydroxyl filtering.", call. = FALSE)
      }
    }
    if (parameter$Ms2Tolerance <= 0 || parameter$MassRangeBegin > parameter$MassRangeEnd) {
      stop("Hydroxyl filtering requires a positive Ms2Tolerance and a valid mass range.", call. = FALSE)
    }
  }

  .reference_double_bond_annotation <- function(names) {
    names <- as.character(names)
    has_positions <- !is.na(names) & grepl(
      "[0-9]+:[1-9][0-9]*\\([[:space:]]*[0-9]+[ZEze]?(?:[[:space:]]*,[[:space:]]*[0-9]+[ZEze]?)*[[:space:]]*\\)",
      names, perl = TRUE
    )
    if (any(has_positions)) names[which(has_positions)[1L]] else NA_character_
  }

  .assemble_candidates_from_list <- function(candidates_list) {
    if (length(candidates_list) == 0) return(data.frame())
    ncan <- length(candidates_list)
    Table <- character(ncan)
    ID <- integer(ncan)
    PrecursorMZ <- numeric(ncan)
    Adduct <- character(ncan)
    ExactMass <- numeric(ncan)
    MolecularWeight <- numeric(ncan)
    Name <- character(ncan)
    InChIKey <- character(ncan)
    CompoundClass <- character(ncan)
    Comment <- character(ncan)
    RetentionTime <- numeric(ncan)
    CollisionCrossSection <- numeric(ncan)
    MS2Peaks_list <- vector("list", ncan)
    AbbreName <- character(ncan)
    for (k in seq_len(ncan)) {
      cnd <- candidates_list[[k]]
      Table[k] <- if (!is.null(cnd$Table)) as.character(cnd$Table) else ""
      ID[k] <- if (!is.null(cnd$RecordIndex)) as.integer(cnd$RecordIndex) else NA_integer_
      PrecursorMZ[k] <- if (!is.null(cnd$PrecursorMZ)) as.numeric(cnd$PrecursorMZ) else NA_real_
      Adduct[k] <- if (!is.null(cnd$Adduct)) as.character(cnd$Adduct) else ""
      ExactMass[k] <- if (!is.null(cnd$ExactMass)) as.numeric(cnd$ExactMass) else NA_real_
      MolecularWeight[k] <- if (!is.null(cnd$MolecularWeight)) as.numeric(cnd$MolecularWeight) else NA_real_
      Name[k] <- if (!is.null(cnd$IUPACName) && nzchar(as.character(cnd$IUPACName))) as.character(cnd$IUPACName) else if (!is.null(cnd$AbbreName)) as.character(cnd$AbbreName) else ""
      AbbreName[k] <- if (!is.null(cnd$AbbreName)) as.character(cnd$AbbreName) else ""
      InChIKey[k] <- if (!is.null(cnd$InChIKey)) as.character(cnd$InChIKey) else ""
      CompoundClass[k] <- if (!is.null(cnd$SpecType)) as.character(cnd$SpecType) else ""
      Comment[k] <- ""
      RetentionTime[k] <- if (!is.null(cnd$RetentionTime)) as.numeric(cnd$RetentionTime) else NA_real_
      CollisionCrossSection[k] <- if (!is.null(cnd$CollisionCrossSection)) as.numeric(cnd$CollisionCrossSection) else NA_real_
      MS2Peaks_list[[k]] <- if (!is.null(cnd$Spectrum)) as.matrix(cnd$Spectrum) else matrix(numeric(0), ncol = 2)
    }
    df <- data.frame(
      Table = Table,
      ID = ID,
      Adduct = Adduct,
      ExactMass = ExactMass,
      MolecularWeight = MolecularWeight,
      AbbreName = AbbreName,
      PrecursorMZ = PrecursorMZ,
      Name = Name,
      InChIKey = InChIKey,
      CompoundClass = CompoundClass,
      Comment = Comment,
      RetentionTime = RetentionTime,
      CollisionCrossSection = CollisionCrossSection,
      stringsAsFactors = FALSE
    )
    df$MS2Peaks <- I(MS2Peaks_list)
    df
  }

  # if LipidDBMatchRes already computed, use it and skip DB searching
  precomputed_matches <- NULL
  if (!is.null(mSet@MSnResults[["LipidDBMatchRes"]])) {
    precomputed_matches <- mSet@MSnResults[["LipidDBMatchRes"]]
  }

  .matrix_to_peak_list <- function(spec_mtx) {
    if (is.null(spec_mtx) || length(spec_mtx) == 0) return(list())
    if (is.data.frame(spec_mtx)) {
      if (nrow(spec_mtx) == 0 || !all(c("Mass", "Intensity") %in% names(spec_mtx))) return(list())
      return(lapply(seq_len(nrow(spec_mtx)), function(i) {
        peak <- list(Mass = as.numeric(spec_mtx$Mass[i]), Intensity = as.numeric(spec_mtx$Intensity[i]))
        if ("Comment" %in% names(spec_mtx)) peak$Comment <- as.character(spec_mtx$Comment[i])
        if ("SpectrumComment" %in% names(spec_mtx)) peak$SpectrumComment <- as.character(spec_mtx$SpectrumComment[i])
        if ("IsAbsolutelyRequiredFragmentForAnnotation" %in% names(spec_mtx)) {
          peak$IsAbsolutelyRequiredFragmentForAnnotation <- as.logical(spec_mtx$IsAbsolutelyRequiredFragmentForAnnotation[i])
        }
        peak
      }))
    }
    spec_mtx <- as.matrix(spec_mtx)
    if (nrow(spec_mtx) == 0 || ncol(spec_mtx) < 2) return(list())
    lapply(seq_len(nrow(spec_mtx)), function(i) {
      list(Mass = as.numeric(spec_mtx[i, 1]), Intensity = as.numeric(spec_mtx[i, 2]))
    })
  }

  .collision_reference_inputs <- function(candidate, precursor_mz) {
    .lipid_collision_reference_inputs(candidate, precursor_mz,
                                      as.character(parameter$CollisionType), ion_mode)
  }

  .generate_realtime_collision_reference <- function(reference, candidate) {
    hypothesis <- if ("GeneratedDoubleBondHypothesis" %in% names(candidate)) {
      candidate$GeneratedDoubleBondHypothesis[[1L]]
    } else NA_character_
    required <- !is.na(hypothesis)
    collision_type <- as.character(parameter$CollisionType)
    if (!identical(source_type, "GeneratedLipid") ||
        !collision_type %in% c("EIEIO", "OAD", "EID")) {
      return(reference)
    }
    if (collision_type == "EIEIO") {
      generator_name <- "generate_eieio_spectrum"
      can_generate_name <- NULL
    } else {
      generator_name <- if (collision_type == "OAD") "generate_oad_lipid_spectrum" else "generate_eid_lipid_spectrum"
      can_generate_name <- if (collision_type == "OAD") "can_generate_oad_lipid_spectrum" else "can_generate_eid_lipid_spectrum"
    }
    if (!exists(generator_name, mode = "function", inherits = TRUE) ||
        (!is.null(can_generate_name) && !exists(can_generate_name, mode = "function", inherits = TRUE))) {
      if (required) stop("Spectrum generator is unavailable for ", hypothesis)
      return(reference)
    }

    lipid_name <- if (required) {
      hypothesis
    } else if (!is.null(candidate$AbbreName) &&
               !is.na(candidate$AbbreName[[1L]]) &&
               nzchar(as.character(candidate$AbbreName[[1L]]))) {
      as.character(candidate$AbbreName)
    } else {
      as.character(reference$Name)
    }
    if (expand_isomers && !required &&
        (is.na(lipid_name) || !nzchar(lipid_name) ||
         (exists(lipid_name, envir = isomer_cache, inherits = FALSE) &&
          is.null(get(lipid_name, envir = isomer_cache, inherits = FALSE))))) {
      return(reference)
    }
    inputs <- .collision_reference_inputs(candidate, reference$PrecursorMz)
    adduct <- inputs$adduct
    neutral_mass <- inputs$mass
    if (!is.finite(neutral_mass)) {
      if (required) stop("Cannot determine neutral mass for ", hypothesis)
      return(reference)
    }

    lipid <- list(
      Name = lipid_name,
      Mass = neutral_mass,
      InChIKey = reference$InChIKey
    )
    if (collision_type == "EIEIO") {
      candidate_class <- if (!is.null(candidate$CompoundClass)) as.character(candidate$CompoundClass[[1L]]) else ""
      eieio_classes <- if (exists(".eieio_sg_registered_classes", mode = "any", inherits = TRUE)) {
        get(".eieio_sg_registered_classes", mode = "any", inherits = TRUE)
      } else {
        character()
      }
      if (!nzchar(candidate_class) || !candidate_class %in% eieio_classes) {
        candidate_class <- sub("[ _].*$", "", lipid_name)
      }
      if (nzchar(candidate_class)) lipid$LipidClass <- candidate_class
    }
    generator <- get(generator_name, mode = "function", inherits = TRUE)
    if (!is.null(can_generate_name)) {
      can_generate <- get(can_generate_name, mode = "function", inherits = TRUE)
      if (!isTRUE(can_generate(lipid, adduct))) {
        if (required) {
          warning("Cannot generate a ", collision_type, " spectrum for ", hypothesis,
                  " with adduct ", adduct, "; hypothesis was not scored.", call. = FALSE)
          return(NULL)
        }
        return(reference)
      }
    }

    # Database identifiers affect scoring metadata, not the generated EID/OAD spectrum.
    cache_key <- if (collision_type %in% c("EID", "OAD") && candidate_count > 1L) {
      paste(as.character(serialize(list(collision_type, lipid$Name, lipid$Mass, adduct), NULL, version = 2L)), collapse = "")
    } else NULL
    cache <- spectrum_cache
    if (!is.null(cache_key) && exists(cache_key, envir = cache, inherits = FALSE)) {
      generated <- get(cache_key, envir = cache, inherits = FALSE)
    } else {
      generation_warned <- FALSE
      generated <- withCallingHandlers(
        tryCatch(
          generator(lipid, adduct),
          error = function(e) {
            if (required) stop("Spectrum generation failed for ", hypothesis, ": ", conditionMessage(e), call. = FALSE)
            NULL
          }
        ),
        warning = function(w) generation_warned <<- TRUE
      )
    }
    if (is.data.frame(generated)) {
      # The EIEIO generator returns the peak table itself rather than a spectrum record.
      generated <- list(
        Spectrum = generated,
        PrecursorMz = .eieio_sg_ion_mz(neutral_mass, adduct),
        Name = lipid_name,
        CompoundClass = if (!is.null(lipid$LipidClass)) lipid$LipidClass else reference$CompoundClass,
        AdductIonName = adduct
      )
    }
    if (is.null(generated) || is.null(generated$Spectrum) ||
        nrow(generated$Spectrum) == 0L) {
      if (required) {
        warning("Spectrum generation produced no peaks for ", hypothesis,
                "; hypothesis was not scored.", call. = FALSE)
        return(NULL)
      }
      return(reference)
    }
    if (isTRUE(generated$ExperimentalOAD)) {
      experimental_oad_classes <<- unique(c(experimental_oad_classes, generated$CompoundClass))
    }
    if (isTRUE(generated$ExperimentalEID)) {
      experimental_eid_classes <<- unique(c(experimental_eid_classes, generated$CompoundClass))
    }

    if (!is.null(cache_key) && !exists(cache_key, envir = cache, inherits = FALSE) &&
        !generation_warned && spectrum_cache_count < 2048L) {
      assign(cache_key, generated, envir = cache)
      spectrum_cache_count <<- spectrum_cache_count + 1L
    }
    reference$Spectrum <- .matrix_to_peak_list(generated$Spectrum)
    reference$PrecursorMz <- as.numeric(generated$PrecursorMz)
    reference$Name <- generated$Name
    reference$CompoundClass <- generated$CompoundClass
    reference$Adduct <- generated$AdductIonName
    reference
  }

  .parse_ms2peaks_local <- function(ms2peaks_str) {
    if (is.null(ms2peaks_str) || is.na(ms2peaks_str) || !nzchar(ms2peaks_str)) {
      return(matrix(numeric(0), ncol = 2))
    }
    if (exists("parse_ms2peaks", mode = "function", inherits = TRUE)) {
      return(parse_ms2peaks(ms2peaks_str))
    }

    lines <- strsplit(ms2peaks_str, "\n", fixed = TRUE)[[1]]
    lines <- lines[nzchar(lines)]
    if (length(lines) == 0) return(matrix(numeric(0), ncol = 2))

    vals <- lapply(lines, function(line) {
      sp <- strsplit(trimws(line), "[[:space:]]+", perl = TRUE)[[1]]
      nums <- suppressWarnings(as.numeric(sp))
      nums[!is.na(nums)]
    })
    vals <- vals[vapply(vals, function(x) length(x) >= 2, logical(1L))]
    if (length(vals) == 0) return(matrix(numeric(0), ncol = 2))

    mat <- do.call(rbind, lapply(vals, function(x) c(x[1], x[2])))
    matrix(as.numeric(mat), ncol = 2)
  }

  .get_feature_precursor_rt <- function(MSn_data, consensus_idx_zero_based) {
    row_idx <- consensus_idx_zero_based + 1L
    if (MSn_data$acquisitionMode == "DIA") {
      pk <- MSn_data$peak_mtx[[row_idx]]
      list(precursor = as.numeric(pk[1]), rt = as.numeric(pk[4]))
    } else {
      pk <- MSn_data$peak_mtx[row_idx, ]
      list(
        precursor = mean(as.numeric(pk[1:2]), na.rm = TRUE),
        rt = mean(as.numeric(pk[3:4]), na.rm = TRUE)
      )
    }
  }

  # isotope fetching is handled in C++: lipidomics_get_isotope_pattern_cpp(db_path, lipid_index)

  # Extract simple scan isotope envelope from consensus spec around precursor
  .extract_scan_isotopes <- function(spec_mtx, precursor_mz, ppm = 15, max_iso = 3) {
    if (is.null(spec_mtx) || length(spec_mtx) == 0 || !is.finite(precursor_mz)) return(matrix(numeric(0), ncol = 2))
    spec_mtx <- as.matrix(spec_mtx)
    if (nrow(spec_mtx) == 0 || ncol(spec_mtx) < 2) return(matrix(numeric(0), ncol = 2))
    iso_mass <- 1.003355
    out <- list()
    for (k in 0:max_iso) {
      target <- precursor_mz + k * iso_mass
      tol <- target * ppm / 1e6
      rows <- which(abs(spec_mtx[, 1] - target) <= tol)
      if (length(rows) == 0) next
      # sum intensities for this isotope bin
      mass <- mean(spec_mtx[rows, 1])
      inten <- sum(as.numeric(spec_mtx[rows, 2]), na.rm = TRUE)
      out[[length(out) + 1]] <- c(mass, inten)
    }
    if (length(out) == 0) return(matrix(numeric(0), ncol = 2))
    mat <- do.call(rbind, out)
    matrix(as.numeric(mat), ncol = 2)
  }

  consensus <- mSet@MSnResults[["Concensus_spec"]]
  feature_ids <- consensus[[1]]
  consensus_specs <- consensus[[2]]
  MSn_data <- mSet@MSnData
  ion_mode <- if (isTRUE(MSn_data$ion_mode == 1L)) "Positive" else "Negative"

  lipid_match_res <- vector("list", length(feature_ids))
  top_hit_rows <- vector("list", length(feature_ids))
  expand_isomers <- identical(source_type, "GeneratedLipid") &&
    !is.null(parameter$CollisionType) && parameter$CollisionType %in% c("EID", "OAD")
  isomer_cache <- new.env(hash = TRUE, parent = emptyenv())
  unsupported_isomers <- character()
  unresolved_hydroxyl_count <- 0L
  unresolved_hydroxyl_examples <- character()
  experimental_oad_classes <- character()
  experimental_eid_classes <- character()
  features_without_seed <- integer()
  features_without_generated_scores <- integer()
  hydroxyl_filtered_total <- 0L
  hydroxyl_weak_groups <- 0L
  hydroxyl_tied_groups <- 0L
  database_fragment_filtered_total <- 0L
  eid_class_filtered_total <- 0
  scoring_backend <- NULL
  scoring_workers <- 0L
  on.exit(if (!is.null(scoring_backend)) BiocParallel::bpstop(scoring_backend), add = TRUE)

  print_frq <- 50L
  if(identical(source_type, "GeneratedLipid")) print_frq <- 1L
  
  for (i in seq_along(feature_ids)) {
    
    if(identical(source_type, "GeneratedLipid")){
      cat("PerformLipidsAnalysis processed ", i, " / ", length(feature_ids), " consensus spectra ==> ")
    } else {
      if (i %% print_frq == 0L) {
        message("PerformLipidsAnalysis processed ", i, " / ", length(feature_ids), " consensus spectra")
      }
    }

    
    idx0 <- as.integer(feature_ids[[i]])
    spec_mtx <- consensus_specs[[i]][[1]]
    spec_list <- .matrix_to_peak_list(spec_mtx)

    if (length(spec_list) == 0) {
      lipid_match_res[[i]] <- list(
        FeatureIndex = idx0,
        CandidateCount = 0L,
        Scores = list(),
        CandidateMeta = data.frame()
      )
      top_hit_rows[[i]] <- NULL
      next
    }

    feature_info <- .get_feature_precursor_rt(MSn_data, idx0)
    precursor_mz <- feature_info$precursor
    feature_rt <- feature_info$rt

    if (!is.finite(precursor_mz) || precursor_mz <= 0) {
      lipid_match_res[[i]] <- list(
        FeatureIndex = idx0,
        CandidateCount = 0L,
        Scores = list(),
        CandidateMeta = data.frame()
      )
      top_hit_rows[[i]] <- NULL
      next
    }

    # If precomputed matches exist, use them; otherwise perform DB search
    if (!is.null(precomputed_matches)) {
      raw_cand <- precomputed_matches[[i]]
      if (is.data.frame(raw_cand)) {
        candidates <- raw_cand
        if (!"AbbreName" %in% names(candidates)) candidates$AbbreName <- ""
      } else if (is.list(raw_cand) && length(raw_cand) > 0) {
        candidates <- .assemble_candidates_from_list(raw_cand)
      } else {
        candidates <- data.frame()
      }
    } else {
      # Prefer blob-returning search (structured spectra) when available
      cpp_search_blob <- NULL
      if (exists("lipidomics_db_search_precursors_blob_cpp", mode = "function", inherits = TRUE)) {
        cpp_search_blob <- get("lipidomics_db_search_precursors_blob_cpp", mode = "function", inherits = TRUE)
      }

      if (!is.null(cpp_search_blob)) {
        spectra_table <- if (ion_mode == "Positive") "spectra_pos" else "spectra_neg"
        res_blob <- cpp_search_blob(
          database_path = database_path,
          spectra_table = spectra_table,
          precursor_mzs = as.numeric(c(precursor_mz)),
          ppm = precursor_ppm,
          max_candidates = max_candidates,
          max_per_table = max_per_table
        )
        # res_blob is a list per precursor; take first element
        candidates_list <- if (length(res_blob) >= 1) res_blob[[1]] else list()
        candidates <- .assemble_candidates_from_list(candidates_list)
      } else {
        cpp_search <- get("lipidomics_db_search_precursor_cpp", mode = "function", inherits = TRUE)
        candidates <- cpp_search(
          database_path = database_path,
          precursor_mz = precursor_mz,
          ppm = precursor_ppm,
          max_candidates = max_candidates,
          max_per_table = max_per_table
        )
        if (is.data.frame(candidates) && !"AbbreName" %in% names(candidates)) candidates$AbbreName <- ""
      }
    }

    if (nrow(candidates) == 0) {
      if (expand_isomers) cat("\n")
      lipid_match_res[[i]] <- list(
        FeatureIndex = idx0,
        CandidateCount = 0L,
        Scores = list(),
        CandidateMeta = candidates
      )
      top_hit_rows[[i]] <- NULL
      next
    }

    candidate_count <- nrow(candidates)
    candidates$GeneratedDoubleBondHypothesis <- NA_character_
    scan <- list(
      Spectrum = spec_list,
      PrecursorMz = precursor_mz,
      IonMode = ion_mode
    )

    property <- list(
      PrecursorMz = precursor_mz,
      ChromXs_RT = feature_rt,
      CollisionCrossSection = NA_real_
    )

    # prepare isotope info if requested
    if (use_isotopes) {
      scan_isotopes_pre <- .extract_scan_isotopes(spec_mtx, precursor_mz, ppm = precursor_ppm, max_iso = 3)
      scan_isotopes_arg <- if (is.matrix(scan_isotopes_pre) && nrow(scan_isotopes_pre) > 0) list(scan_isotopes_pre) else list()
    } else {
      scan_isotopes_arg <- list()
    }

    .score_candidates <- function(candidates, score_source = source_type) {
      scored <- vector("list", nrow(candidates))
      reference_annotations <- rep(NA_character_, nrow(candidates))
      spectrum_cache <- new.env(hash = TRUE, parent = emptyenv())
      spectrum_cache_count <- 0L
      experimental_oad_classes <- character()
      experimental_eid_classes <- character()
      .generate_realtime_collision_reference <- .generate_realtime_collision_reference
      environment(.generate_realtime_collision_reference) <- environment()
      for (j in seq_len(nrow(candidates))) {
        ms2p_obj <- candidates$MS2Peaks[[j]]
        if (is.matrix(ms2p_obj)) {
          ref_mtx <- as.matrix(ms2p_obj)
        } else {
          ref_mtx <- .parse_ms2peaks_local(ms2p_obj)
        }
        ref_spec <- .matrix_to_peak_list(ref_mtx)

        ref_prec <- as.numeric(candidates$PrecursorMZ[[j]])
        if (!is.finite(ref_prec)) ref_prec <- precursor_mz

        reference <- list(
          Spectrum = ref_spec,
          PrecursorMz = ref_prec,
          Name = as.character(candidates$Name[[j]]),
          ScanID = as.integer(candidates$ID[[j]]),
          InChIKey = as.character(candidates$InChIKey[[j]]),
          CompoundClass = as.character(candidates$CompoundClass[[j]]),
          Comment = as.character(candidates$Comment[[j]]),
          ChromXs_RT = as.numeric(candidates$RetentionTime[[j]]),
          CollisionCrossSection = as.numeric(candidates$CollisionCrossSection[[j]])
        )

        if (identical(score_source, source_type)) {
          reference <- .generate_realtime_collision_reference(reference, candidates[j, , drop = FALSE])
        }
        if (is.null(reference) || length(reference$Spectrum) == 0) {
          scored[j] <- list(NULL)
          next
        }

        if (!is.null(parameter$CollisionType) &&
            parameter$CollisionType %in% c("EID", "OAD")) {
          original_names <- c(candidates$AbbreName[[j]], candidates$Name[[j]])
          if (is.na(candidates$GeneratedDoubleBondHypothesis[j])) {
            original_names <- c(reference$Name, original_names)
          }
          reference_annotations[j] <- .reference_double_bond_annotation(original_names)
        }

        if (use_isotopes) {
          ref_iso_pre <- NULL
          if (exists("lipidomics_get_isotope_pattern_cpp", mode = "function", inherits = TRUE)) {
            ref_iso_pre <- lipidomics_get_isotope_pattern_cpp(database_path, as.integer(candidates$ID[[j]]))
          }
          ref_isotopes_arg <- if (!is.null(ref_iso_pre) && is.matrix(ref_iso_pre) && nrow(ref_iso_pre) > 0) list(ref_iso_pre) else list()
        } else {
          ref_isotopes_arg <- list()
        }

        scored[[j]] <- calculate_score(
          property = property,
          scan = scan,
          scan_isotopes = scan_isotopes_arg,
          reference = reference,
          reference_isotopes = ref_isotopes_arg,
          parameter = parameter,
          annotator_id = as.character(candidates$Table[[j]]),
          source_type = score_source,
          priority = 0L,
          use_ms2 = TRUE
        )
      }
      list(scored = scored, annotations = reference_annotations,
           experimental_oad = experimental_oad_classes,
           experimental_eid = experimental_eid_classes)
    }
    .score_chunk <- function(candidates) {
      warnings <- list()
      result <- withCallingHandlers(
        .score_candidates(candidates),
        warning = function(w) {
          warnings[[length(warnings) + 1L]] <<- w
          invokeRestart("muffleWarning")
        })
      result$warnings <- warnings
      result
    }

    seed_score <- NULL
    seed_candidate <- NULL
    seed_status <- NULL
    seed_only <- FALSE
    if (expand_isomers && candidate_selection == "top_match") {
      seed_results <- .score_candidates(candidates, score_source = "MspDB")
      reference_matches <- which(vapply(seed_results$scored, function(x) {
        !is.null(x) && isTRUE(x$IsReferenceMatched)
      }, logical(1L)))
      if (length(reference_matches)) {
        scores <- vapply(seed_results$scored[reference_matches], function(x) x$TotalScore, numeric(1L))
        if (any(!is.finite(scores))) stop("Non-finite score while ranking non-generated lipid matches.")
        selected <- reference_matches[which.max(scores)]
        seed_score <- seed_results$scored[[selected]]
        seed_candidate <- candidates[selected, , drop = FALSE]
        seed_status <- "reference_match"
        candidates <- seed_candidate
      } else {
        features_without_seed <- c(features_without_seed, idx0)
        seed_status <- "no_reference_match"
        suggested <- which(vapply(seed_results$scored, function(x) {
          !is.null(x) && isTRUE(x$IsAnnotationSuggested)
        }, logical(1L)))
        candidates <- candidates[suggested, , drop = FALSE]
        seed_results$scored <- seed_results$scored[suggested]
        seed_results$annotations <- seed_results$annotations[suggested]
        seed_only <- TRUE
      }
    }

    candidate_origins <- seq_len(nrow(candidates))
    if (expand_isomers && !seed_only) {
      n_candidates <- nrow(candidates)
      hypotheses <- lapply(seq_len(n_candidates), function(j) {
        abbr <- as.character(candidates$AbbreName[[j]])
        name <- if (!is.na(abbr) && nzchar(abbr)) abbr else as.character(candidates$Name[[j]])
        if (is.na(name) || !nzchar(name)) {
          unsupported_isomers <<- unique(c(unsupported_isomers, "<missing name>"))
          return(NA_character_)
        }
        if (!exists(name, envir = isomer_cache, inherits = FALSE)) {
          generated <- .lipid_candidate_hypotheses(name, parameter$CollisionType, hydroxyl_position_mode)
          if (identical(parameter$CollisionType, "EID") &&
              identical(hydroxyl_position_mode, "curated") && !is.null(generated)) {
            check_names <- generated[!is.na(generated)]
            if (!length(check_names)) check_names <- name
            for (check_name in check_names[grepl(";O", check_names, fixed = TRUE)]) {
              parsed <- .eid_sg_parse_chains(list(Name = check_name))
              if (nrow(parsed) && any(lengths(parsed$oxidation_positions) < parsed$oxidation)) {
                unresolved_hydroxyl_count <<- unresolved_hydroxyl_count + 1L
                if (length(unresolved_hydroxyl_examples) < 5L) {
                  unresolved_hydroxyl_examples <<- c(unresolved_hydroxyl_examples, name)
                }
                break
              }
            }
          }
          assign(name, generated, envir = isomer_cache)
        }
        generated <- get(name, envir = isomer_cache, inherits = FALSE)
        if (is.null(generated)) {
          unsupported_isomers <<- unique(c(unsupported_isomers, name))
          return(NA_character_)
        }
        generated
      })
      candidate_indices <- rep(seq_len(n_candidates), lengths(hypotheses))
      generated_hypotheses <- unlist(hypotheses, use.names = FALSE)
      generated_rows <- which(!is.na(generated_hypotheses))
      if (length(generated_rows) > 1L &&
          anyDuplicated(generated_hypotheses[generated_rows]) > 0L) {
        candidate_inputs <- lapply(seq_len(n_candidates), function(j) {
          if (!any(!is.na(hypotheses[[j]]))) return(NULL)
          reference_precursor <- as.numeric(candidates$PrecursorMZ[[j]])
          if (!is.finite(reference_precursor)) reference_precursor <- precursor_mz
          .collision_reference_inputs(candidates[j, , drop = FALSE], reference_precursor)
        })
        masses <- vapply(candidate_inputs, function(input) {
          if (is.null(input)) NA_real_ else input$mass
        }, numeric(1L))
        adducts <- vapply(candidate_inputs, function(input) {
          if (is.null(input)) NA_character_ else input$adduct
        }, character(1L))
        comparable <- generated_rows[is.finite(masses[candidate_indices[generated_rows]])]
        keys <- paste(match(generated_hypotheses[comparable], unique(generated_hypotheses[comparable])),
                      match(masses[candidate_indices[comparable]], unique(masses[candidate_indices[comparable]])),
                      match(adducts[candidate_indices[comparable]], unique(adducts[candidate_indices[comparable]])),
                      sep = ":")
        keep <- rep(TRUE, length(candidate_indices))
        keep[comparable] <- !duplicated(keys)
        candidate_indices <- candidate_indices[keep]
        generated_hypotheses <- generated_hypotheses[keep]
      }
      candidates <- candidates[candidate_indices, , drop = FALSE]
      candidate_origins <- candidate_origins[candidate_indices]
      candidates$GeneratedDoubleBondHypothesis <- generated_hypotheses
    }

    hydroxyl_filter_stats <- NULL
    if (hydroxyl_prefilter && expand_isomers && !seed_only &&
        identical(parameter$CollisionType, "EID")) {
      filtered <- .lipid_filter_eid_hydroxyls(candidates, scan, parameter,
                                              as.integer(hydroxyl_top_k),
                                              precursor_mz, ion_mode)
      hydroxyl_filter_stats <- filtered$stats
      hydroxyl_filtered_total <- hydroxyl_filtered_total + filtered$stats$CandidatesFiltered
      hydroxyl_weak_groups <- hydroxyl_weak_groups + filtered$stats$GroupsWithoutEvidenceCapped
      hydroxyl_tied_groups <- hydroxyl_tied_groups + filtered$stats$GroupsWithTiesCapped
      candidates <- candidates[filtered$keep, , drop = FALSE]
      candidate_origins <- candidate_origins[filtered$keep]
    }

    generated_classes <- character()
    capped_classes <- character()
    if (expand_isomers && !seed_only && identical(parameter$CollisionType, "EID") &&
        nrow(candidates) > eid_class_limit) {
      generated_classes <- sub("[[:space:]].*$", "", candidates$GeneratedDoubleBondHypothesis)
      class_counts <- table(generated_classes)
      capped_classes <- names(class_counts)[class_counts > eid_class_limit]
    }
    fragment_filter_stats <- NULL
    fragment_rejected_all <- FALSE
    if (expand_isomers && database_fragment_prefilter) {
      if (!"MS2Peaks" %in% names(candidates)) {
        stop("Database fragment filtering requires an MS2Peaks column.", call. = FALSE)
      }
      observed_mz <- vapply(scan$Spectrum, function(peak) peak$Mass, numeric(1L))
      if (any(!is.finite(observed_mz))) {
        stop("Database fragment filtering requires finite experimental peak masses.", call. = FALSE)
      }
      observed_mz <- sort(observed_mz)
      hypotheses <- candidates$GeneratedDoubleBondHypothesis
      # Generated EID TGs use predicted TG fragments for evidence. The seed's
      # library spectrum can have little overlap even when the EID model fits.
      keep <- if (identical(parameter$CollisionType, "EID")) {
        !is.na(hypotheses) & startsWith(hypotheses, "TG ")
      } else rep(FALSE, nrow(candidates))
      bypassed_tg <- sum(keep)
      bypassed_other <- 0L
      if (length(generated_classes)) {
        bypass <- generated_classes %in% setdiff(capped_classes, "TG")
        bypassed_other <- sum(bypass)
        keep <- keep | bypass
      }
      tested <- which(!keep)
      representatives <- tested[!duplicated(candidate_origins[tested])]
      matched <- vapply(representatives, function(j) {
        peaks <- candidates$MS2Peaks[[j]]
        if (!is.matrix(peaks)) {
          if (!is.null(peaks) && (!is.character(peaks) || length(peaks) != 1L || is.na(peaks))) {
            stop("Invalid database MS2 spectrum for candidate ", j, ".", call. = FALSE)
          }
          if (!is.null(peaks) && nzchar(peaks)) {
            lines <- strsplit(peaks, "\n", fixed = TRUE)[[1L]]
            lines <- lines[nzchar(trimws(lines))]
            if (!length(lines)) {
              stop("Invalid database MS2 spectrum for candidate ", j, ".", call. = FALSE)
            }
            valid <- vapply(lines, function(line) {
              fields <- strsplit(trimws(line), "[[:space:]]+")[[1L]]
              length(fields) >= 2L &&
                all(is.finite(suppressWarnings(as.numeric(fields[1:2]))))
            }, logical(1L))
            if (!all(valid)) {
              stop("Invalid database MS2 spectrum for candidate ", j, ".", call. = FALSE)
            }
          }
          peaks <- .parse_ms2peaks_local(peaks)
          if (exists("lines", inherits = FALSE) &&
              (!is.matrix(peaks) || nrow(peaks) != length(lines))) {
            stop("Invalid database MS2 spectrum for candidate ", j, ".", call. = FALSE)
          }
        }
        if (!is.matrix(peaks) || !is.numeric(peaks) || ncol(peaks) < 2L) {
          stop("Invalid database MS2 spectrum for candidate ", j, ".", call. = FALSE)
        }
        target <- peaks[, 1L]
        if (any(!is.finite(target))) {
          stop("Non-finite database fragment mass for candidate ", j, ".", call. = FALSE)
        }
        if (!length(target)) return(FALSE)
        target <- sort(target)
        index <- findInterval(observed_mz, target)
        left <- abs(observed_mz - target[pmax(index, 1L)])
        right <- abs(observed_mz - target[pmin(index + 1L, length(target))])
        left[index == 0L] <- Inf
        right[index == length(target)] <- Inf
        sum(pmin(left, right) < 0.01) >= 2L
      }, logical(1L))
      keep[tested] <- matched[match(candidate_origins[tested], candidate_origins[representatives])]
      fragment_filter_stats <- list(CandidatesBefore = nrow(candidates),
                                    CandidatesFiltered = sum(!keep))
      if (bypassed_tg) fragment_filter_stats$GeneratedEidTgBypassed <- bypassed_tg
      if (bypassed_other) fragment_filter_stats$GeneratedEidClassBypassed <- bypassed_other
      fragment_rejected_all <- length(keep) > 0L && !any(keep)
      database_fragment_filtered_total <- database_fragment_filtered_total + sum(!keep)
      candidates <- candidates[keep, , drop = FALSE]
      candidate_origins <- candidate_origins[keep]
      if (length(generated_classes)) generated_classes <- generated_classes[keep]
      if (seed_only) {
        seed_results$scored <- seed_results$scored[keep]
        seed_results$annotations <- seed_results$annotations[keep]
      }
    }
    eid_class_stats <- list()
    if (length(capped_classes)) {
      keep <- rep(TRUE, nrow(candidates))
      for (class in capped_classes) {
        eligible <- which(generated_classes == class)
        shortlisted <- .lipid_shortlist_eid_class(candidates, candidate_origins, eligible, class,
                                                   scan, parameter, eid_class_limit, precursor_mz,
                                                   .collision_reference_inputs)
        if (is.null(shortlisted$stats)) next
        eid_class_stats[[class]] <- shortlisted$stats
        keep <- keep & shortlisted$keep
        eid_class_filtered_total <- eid_class_filtered_total + shortlisted$stats$CandidatesFiltered
      }
      candidates <- candidates[keep, , drop = FALSE]
    }
    if (expand_isomers) cat(crayon::green(paste0(" ", nrow(candidates), " candidates have been prepared to predict and score.\n")))
    if (seed_only) {
      chunks <- list(seed_results)
    } else if (ncore == 1L || nrow(candidates) <= 1L) {
      chunks <- list(.score_candidates(candidates))
    } else {
      needed_workers <- min(ncore, nrow(candidates))
      if (is.null(scoring_backend) || scoring_workers < needed_workers) {
        if (!is.null(scoring_backend)) BiocParallel::bpstop(scoring_backend)
        scoring_backend <- NULL
        scoring_backend <- if (.Platform$OS.type == "windows") {
          BiocParallel::SnowParam(workers = needed_workers, stop.on.error = TRUE)
        } else {
          BiocParallel::MulticoreParam(workers = needed_workers, stop.on.error = TRUE)
        }
        scoring_backend <- BiocParallel::bpstart(scoring_backend)
        scoring_workers <- needed_workers
      }
      worker_env <- new.env(parent = parent.env(environment()))
      for (name in c(".score_chunk", ".score_candidates", ".generate_realtime_collision_reference",
                     ".collision_reference_inputs", ".reference_double_bond_annotation",
                     ".parse_ms2peaks_local", ".matrix_to_peak_list")) {
        fun <- get(name, envir = environment(), inherits = FALSE)
        environment(fun) <- worker_env
        assign(name, fun, envir = worker_env)
      }
      for (name in c("parameter", "source_type", "expand_isomers", "candidate_count",
                     "ion_mode", "precursor_mz", "scan", "property", "scan_isotopes_arg",
                     "database_path", "use_isotopes")) {
        assign(name, get(name, envir = environment(), inherits = FALSE), envir = worker_env)
      }
      worker_cache <- new.env(hash = TRUE, parent = emptyenv())
      for (name in unsupported_isomers) {
        assign(name, NULL, envir = worker_cache)
      }
      worker_env$isomer_cache <- worker_cache
      groups <- split(seq_len(nrow(candidates)),
                      cut(seq_len(nrow(candidates)), breaks = needed_workers,
                          labels = FALSE))
      candidate_chunks <- lapply(groups, function(indices) candidates[indices, , drop = FALSE])
      chunks <- BiocParallel::bplapply(candidate_chunks, worker_env$.score_chunk,
                                      BPPARAM = scoring_backend)
      chunks <- unname(chunks)
      for (chunk in chunks) {
        for (w in chunk$warnings) warning(w)
      }
    }
    scored <- unlist(lapply(chunks, `[[`, "scored"), recursive = FALSE)
    reference_annotations <- unlist(lapply(chunks, `[[`, "annotations"), use.names = FALSE)
    experimental_oad_classes <- unique(c(experimental_oad_classes,
                                          unlist(lapply(chunks, `[[`, "experimental_oad"))))
    experimental_eid_classes <- unique(c(experimental_eid_classes,
                                          unlist(lapply(chunks, `[[`, "experimental_eid"))))

    if (identical(seed_status, "reference_match") && !fragment_rejected_all &&
        !any(!vapply(scored, is.null, logical(1L)))) {
      features_without_generated_scores <- c(features_without_generated_scores, idx0)
      scored <- list(seed_score)
      reference_annotations <- seed_results$annotations[selected]
      candidates <- seed_candidate
    }

    keep <- !vapply(scored, is.null, logical(1L))
    scored <- scored[keep]
    reference_annotations <- reference_annotations[keep]
    cand_kept <- candidates[keep, , drop = FALSE]
    eid_tg_best_hit <- NULL

    if (length(scored) > 0) {
      scores <- vapply(scored, function(x) x$TotalScore, numeric(1L))
      if (expand_isomers && identical(parameter$CollisionType, "EID")) {
        generated <- cand_kept$GeneratedDoubleBondHypothesis
        tg_rows <- which(!is.na(generated) & startsWith(generated, "TG ") & is.finite(scores))
        if (length(tg_rows)) {
          best <- tg_rows[which.max(scores[tg_rows])]
          eid_tg_best_hit <- data.frame(
            LibraryID = cand_kept$ID[best], AbbreName = cand_kept$AbbreName[best],
            GeneratedDoubleBondHypothesis = generated[best], TotalScore = scores[best],
            Rank = 1L + sum(scores > scores[best], na.rm = TRUE),
            IsReferenceMatched = isTRUE(scored[[best]]$IsReferenceMatched),
            stringsAsFactors = FALSE
          )
        }
      }
      ord <- order(scores, decreasing = TRUE)
      cutoff <- min(length(ord), top_n)
      if (expand_isomers && length(ord) > cutoff) {
        if (any(!is.finite(scores))) stop("Non-finite score while ranking generated lipid hypotheses.")
        ord <- ord[scores[ord] >= scores[ord[cutoff]]]
      } else {
        ord <- ord[seq_len(cutoff)]
      }
      scored <- scored[ord]
      reference_annotations <- reference_annotations[ord]
      cand_kept <- cand_kept[ord, , drop = FALSE]

      # keep up to top_n rows for this feature (one per retained scored candidate)
      nr <- length(scored)
      rows <- vector("list", nr)
      for (k in seq_len(nr)) {
        s <- scored[[k]]
        rows[[k]] <- data.frame(
          FeatureIndex = idx0,
          PrecursorMz = precursor_mz,
          RT = feature_rt,
          LibraryID = s$LibraryID,
          Name = s$Name,
          AbbreName = if ("AbbreName" %in% names(cand_kept)) as.character(cand_kept$AbbreName[k]) else "",
          ReferenceDoubleBondAnnotation = reference_annotations[k],
          GeneratedDoubleBondHypothesis = cand_kept$GeneratedDoubleBondHypothesis[k],
          InChIKey = s$InChIKey,
          TotalScore = s$TotalScore,
          WeightedDotProduct = s$WeightedDotProduct,
          ReverseDotProduct = s$ReverseDotProduct,
          MatchedPeaksPercentage = s$MatchedPeaksPercentage,
          SourceTable = cand_kept$Table[[k]],
          stringsAsFactors = FALSE
        )
      }
      top_hit_rows[[i]] <- do.call(rbind, rows)
    } else {
      top_hit_rows[[i]] <- NULL
    }

    lipid_match_res[[i]] <- list(
      FeatureIndex = idx0,
      CandidateCount = as.integer(candidate_count),
      Scores = scored,
      CandidateMeta = cand_kept
    )
    if (expand_isomers && candidate_selection == "top_match") {
      lipid_match_res[[i]]$SeedStatus <- seed_status
      lipid_match_res[[i]]$SeedScore <- seed_score
      lipid_match_res[[i]]$SeedCandidate <- seed_candidate
    }
    if (!is.null(hydroxyl_filter_stats)) {
      lipid_match_res[[i]]$HydroxylPrefilter <- hydroxyl_filter_stats
    }
    if (!is.null(fragment_filter_stats)) {
      lipid_match_res[[i]]$DatabaseFragmentPrefilter <- fragment_filter_stats
    }
    if (length(eid_class_stats)) {
      lipid_match_res[[i]]$EidClassShortlist <- eid_class_stats
    }
    if (!is.null(eid_class_stats$TG)) {
      lipid_match_res[[i]]$EidTgShortlist <- eid_class_stats$TG
    }
    if (!is.null(eid_tg_best_hit)) {
      lipid_match_res[[i]]$EidTgBestHit <- eid_tg_best_hit
    }

  }

  top_hit_rows <- top_hit_rows[!vapply(top_hit_rows, is.null, logical(1L))]
  lipid_top_hits <- if (length(top_hit_rows) > 0) do.call(rbind, top_hit_rows) else data.frame()
  if (!"ReferenceDoubleBondAnnotation" %in% names(lipid_top_hits)) {
    lipid_top_hits$ReferenceDoubleBondAnnotation <- character()
  }
  if (!"GeneratedDoubleBondHypothesis" %in% names(lipid_top_hits)) {
    lipid_top_hits$GeneratedDoubleBondHypothesis <- character()
  }
  if (length(unsupported_isomers)) {
    warning("Isomer expansion was unavailable for ", length(unsupported_isomers),
            " lipid name(s); those candidates were not expanded. Examples: ",
            paste(utils::head(unsupported_isomers, 5L), collapse = ", "), call. = FALSE)
  }
  if (eid_class_filtered_total > 0) {
    warning("The per-class EID shortlist removed ", eid_class_filtered_total,
            " generated hypotheses before full scoring. See EidClassShortlist for per-class ",
            "evidence and cutoff ties. Set parameter$eid_candidate_limit_per_class = Inf to disable it.",
            call. = FALSE)
  }
  if (unresolved_hydroxyl_count > 0L) {
    warning("The curated hydroxyl dictionary left positions unresolved for ",
            unresolved_hydroxyl_count, " lipid name(s). The dictionary is incomplete; ",
            "positional ladder evidence may be unavailable. Examples: ",
            paste(unresolved_hydroxyl_examples, collapse = ", "), call. = FALSE)
  }
  if (length(features_without_seed)) {
    warning("No non-generated reference match for ", length(features_without_seed),
            " feature(s); generated EID/OAD hypotheses were not scored. Examples: ",
            paste(utils::head(features_without_seed, 5L), collapse = ", "),
            " (zero-based feature indices).", call. = FALSE)
  }
  if (length(features_without_generated_scores)) {
    warning("No generated EID/OAD spectrum could be scored for ",
            length(features_without_generated_scores),
            " feature(s); the non-generated seed was retained. Examples: ",
            paste(utils::head(features_without_generated_scores, 5L), collapse = ", "),
            " (zero-based feature indices).", call. = FALSE)
  }
  if (hydroxyl_filtered_total > 0L) {
    warning("Experimental EID hydroxyl prefilter removed ", hydroxyl_filtered_total,
            " candidate(s). It is not validated and may discard correct structures.",
            call. = FALSE)
  }
  if (hydroxyl_weak_groups > 0L || hydroxyl_tied_groups > 0L) {
    warning("Experimental EID hydroxyl prefilter capped ", hydroxyl_weak_groups,
            " group(s) with insufficient evidence and split ties in ",
            hydroxyl_tied_groups, " group(s). Ties are resolved by input order, ",
            "not by evidence.", call. = FALSE)
  }
  if (database_fragment_filtered_total > 0L) {
    warning("Database fragment prefilter removed ", database_fragment_filtered_total,
            " candidate(s). Database spectra may differ from generated EID/OAD references; ",
            "valid candidates may be discarded.", call. = FALSE)
  }
  if (length(experimental_oad_classes)) {
    warning("Experimental OAD ceramide spectra were used for ",
            paste(experimental_oad_classes, collapse = ", "),
            "; these models are not validated by MSDIAL.", call. = FALSE)
  }
  if (length(experimental_eid_classes)) {
    warning("Experimental EID spectra were used for ",
            paste(experimental_eid_classes, collapse = ", "),
            "; these models or extensions have not been validated by MSDIAL.", call. = FALSE)
  }

  mSet@MSnResults[["LipidMatchRes"]] <- lipid_match_res
  mSet@MSnResults[["LipidTopHits"]] <- lipid_top_hits
  mSet@MSnData[["lipidomics_database_path"]] <- database_path

  mSet
}

# Lipid-specific spectra searching wrapper (merged from R/lipid_db_search.R)
LipidSpectraSearching <- function(ConsensusRes, idxs, peak_matrix, ppm_ms1, ppm_ms2,
                                    rt_tol, rt_ms1, scan_ms1, ion_mode = 1,
                                    database_path = "/Volumes/ExtremeSSD/Lipidomics_projects/database_curation/lipidomics_complete.sqlite",
                                    database_table = "spectra_pos",
                                    use_rt = FALSE,
                                    enableNL = FALSE,
                                    useEntropy = FALSE) {
    if (!exists("lipidomics_db_search_precursors_blob_cpp", mode = "function", inherits = TRUE)) {
      stop("lipidomics_db_search_precursors_blob_cpp() not available. Rebuild package to register Rcpp exports.")
    }

    ft_idxs <- ConsensusRes[[1]]
    results <- vector("list", length(idxs))
    for (i in seq_along(idxs)) {
      this_idx <- ft_idxs[[idxs[[i]] + 1]]
      mz_min <- peak_matrix[this_idx + 1, 1]
      mz_max <- peak_matrix[this_idx + 1, 2]
      mz_med <- (mz_min + mz_max) / 2

      spectra_table <- database_table
      if (ion_mode == 1) spectra_table <- "spectra_pos" else spectra_table <- "spectra_neg"

      res_blob <- lipidomics_db_search_precursors_blob_cpp(database_path, spectra_table, as.numeric(c(mz_med)), ppm_ms1, max_candidates = 200, max_per_table = 100)
      if (length(res_blob) >= 1) {
        candidates <- res_blob[[1]]
      } else {
        candidates <- list()
      }
      results[[i]] <- candidates
    }
    return(results)
  }


  #' PerformLipidsDBSearchingBatch
  #'
  #' Batch database searching for lipidomics DB (sqlite). Stores results in mSet@MSnResults$LipidDBMatchRes
  #'
  #' @param mSet mSet Object contains raw spectral data after results consensus from \code{PerformSpectrumConsenus}.
  #' @param ppm1 Numeric, MS1 precursor tolerance in ppm (default 5).
  #' @param ppm2 Numeric, MS2 fragment tolerance in ppm (default 15).
  #' @param rt_tol Numeric, retention time tolerance in seconds (default 0).
  #' @param database_path Character, path to the lipidomics SQLite database.
  #' @param use_rt Logical, whether to use retention time during searching (default FALSE).
  #' @param ncores Integer, number of CPU cores to use (default 1L).
  #' @param useEntropy Logical, whether to use spectral entropy similarity in database matching (default FALSE).
  #'
  #' @return Updated mSet object with database search results stored in \code{mSet@MSnResults$LipidDBMatchRes}.
  #' @export
  PerformLipidsDBSearchingBatch <- function(mSet = NULL,
                                           ppm1 = 5,
                                           ppm2 = 15,
                                           rt_tol = 0,
                                           database_path = "/Volumes/ExtremeSSD/Lipidomics_projects/database_curation/lipidomics_complete.sqlite",
                                           use_rt = FALSE,
                                           ncores = 1L,
                                           useEntropy = FALSE) {
    require(parallel)
    if (is.null(mSet)) stop("mSet is required. Run PerformSpectrumConsenus() first.")
    if (!file.exists(database_path)) stop("Lipid database not found: ", database_path)

    ConsensusRes <- mSet@MSnResults[["Concensus_spec"]]
    if (is.null(ConsensusRes)) stop("Missing ConsensusRes. Run PerformSpectrumConsenus() first.")

    peak_matrix <- mSet@MSnData[["peak_mtx"]]
    num_fts <- length(ConsensusRes[[1]])
    seq_idx <- seq(0, num_fts - 1)

    if (ncores == 1) {
      res_list <- LipidSpectraSearching(ConsensusRes, seq_idx, peak_matrix, ppm1, ppm2, rt_tol,
                                        mSet@MSnData[["scanrts_ms1"]], mSet@MSnData[["scan_ms1"]],
                                        ion_mode = mSet@MSnData[["ion_mode"]],
                                        database_path = database_path,
                                        use_rt = use_rt,
                                        useEntropy = useEntropy)
      mSet@MSnResults[["LipidDBMatchRes"]] <- res_list
    } else {
      mem_num <- ceiling(num_fts / ncores)
      ft_idx_grps <- lapply(1:ncores, function(x) {
        rs <- seq_idx[(1 + (x - 1) * mem_num):(x * mem_num)]
        rs[!is.na(rs)]
      })
      cl <- makeCluster(getOption("cl.cores", ncores))
      clusterExport(cl, c("LipidSpectraSearching", "ConsensusRes", "peak_matrix", "ppm1", "ppm2", "rt_tol", "database_path", "use_rt", "useEntropy"), 
                    envir = environment())
      parts <- parLapply(cl, 1:ncores, function(x, ft_idx_grps, ConsensusRes, peak_matrix, ppm1, 
                                                ppm2, rt_tol, db_path, use_rt, useEntropy, scanrts_ms1, scan_ms1, ion_mode) {
        LipidSpectraSearching(ConsensusRes, ft_idx_grps[[x]], peak_matrix, ppm1, ppm2, rt_tol,
                              scanrts_ms1, scan_ms1,
                              ion_mode = ion_mode,
                              database_path = db_path,
                              use_rt = use_rt,
                              useEntropy = useEntropy)
      }, ft_idx_grps = ft_idx_grps, ConsensusRes = ConsensusRes, 
      peak_matrix = peak_matrix, ppm1 = ppm1, ppm2 = ppm2, rt_tol = rt_tol, 
      db_path = database_path, use_rt = use_rt, useEntropy = useEntropy, 
      scanrts_ms1 = mSet@MSnData[["scanrts_ms1"]], scan_ms1 = mSet@MSnData[["scan_ms1"]], ion_mode = mSet@MSnData[["ion_mode"]])
      stopCluster(cl)
      res <- do.call(c, parts)
      mSet@MSnResults[["LipidDBMatchRes"]] <- res
    }

    mSet@MSnData[["lipidomics_database_path"]] <- database_path
    return(mSet)
  }

#' PerformLipidSpecDeconvolution
#'
#' Deconvolve lipid DDA spectra with the native C++ deconvolution engine.
#' This function shares the same core deconvolution logic as
#' \code{PerformDDADeconvolution()}, but uses lipidomics sqlite schema
#' (\code{lipidomics_complete.sqlite}) for reference matching.
#'
#' @param mSet mSet object containing imported MSn data from \code{PerformMSnImport()}.
#' @param database_path Path to the lipidomics sqlite database.
#' @param ppm1 Numeric, MS1 precursor tolerance in ppm.
#' @param ppm2 Numeric, MS2 fragment tolerance in ppm.
#' @param sn Numeric, signal-to-noise threshold for deconvolution.
#' @param filtering Numeric, minimum intensity threshold used during preprocessing.
#' @param window_size Numeric, precursor isolation window size.
#' @param intensity_thresh Numeric, threshold for precursor intensity.
#' @param ncores Integer, number of CPU cores.
#' @param decoOn Logical, whether deconvolution is enabled.
#' @param useEntropy Logical, whether entropy similarity is used in candidate selection.
#'
#' @return mSet object with \code{mSet@MSnResults$LipidSpecDecRes} filled.
#' @export
PerformLipidSpecDeconvolution <- function(mSet = NULL,
                                          database_path = "/Volumes/ExtremeSSD/Lipidomics_projects/database_curation/lipidomics_complete.sqlite",
                                          ppm1 = 5,
                                          ppm2 = 15,
                                          sn = 12,
                                          filtering = 2000,
                                          window_size = 1,
                                          intensity_thresh = 1e3,
                                          ncores = 1L,
                                          decoOn = TRUE,
                                          useEntropy = FALSE) {
  require(parallel)
  if (is.null(mSet)) {
    stop("mSet is missing! Please import your MSn data first with function \"PerformMSnImport\" !")
  }
  if (ncores <= 0) {
    warning("At least 1 cpu core required for processing!")
  }
  if (!is.integer(ncores)) {
    stop("\"ncores\" must be an integer!")
  }
  if (!file.exists(database_path)) {
    stop("Your database doesnot exist in this path: ", database_path, ", please check!")
  }
  if (!exists("PerformLipidDDADeco", mode = "function", inherits = TRUE)) {
    stop("PerformLipidDDADeco() was not found. Reinstall/rebuild package to register Rcpp exports.")
  }
  cpp_deco <- get("PerformLipidDDADeco", mode = "function", inherits = TRUE)

  MSn_data <- mSet@MSnData
  idxVec <- seq_along(MSn_data[["scanrts_ms2"]])
  ion_mode <- MSn_data$ion_mode

  nPeaks <- nrow(MSn_data[["peak_mtx"]])
  if (ncores <= nPeaks) {
    Npbatch <- ceiling(nPeaks / ncores)
    batches <- split(c(1:nPeaks), ceiling(c(1:nPeaks) / Npbatch))
    if (length(batches) < ncores) {
      batches <- split(c(1:nPeaks), rep(c(1:ncores), Npbatch)[1:nPeaks])
    }
    col1 <- as.integer(vapply(idxVec, function(x) {rep(x, ncores)}, FUN.VALUE = integer(length = ncores)))
    col2 <- rep(1:ncores, length(idxVec))
  } else {
    batches <- list(seq(nPeaks))
    col1 <- idxVec
    col2 <- rep(1, length(idxVec))
  }

  ls_orches <- list(col1, col2, batches)

  if (ncores > 1) {
    cl <- makeCluster(getOption("cl.cores", ncores))
    clusterExport(cl, c("ls_orches", "MSn_data",
                        "window_size", "ppm1", "ppm2",
                        "sn", "filtering", "intensity_thresh",
                        "ion_mode", "database_path", "decoOn", "useEntropy",
                        "cpp_deco"), envir = environment())

    DecRes <- parLapply(cl,
                        seq(col1),
                        function(x, ls_orches, winSize, ppm1, ppm2, sn, filt,
                                 intensity_thresh, ionmode, db_path, decoOn, useEntropy){
                          x1 <- ls_orches[[1]][x]
                          x2 <- ls_orches[[3]][[ls_orches[[2]][x]]]
                          if (any(x2 == 1)) {showOutput <- TRUE} else {showOutput <- FALSE}
                          if (length(x2) == 1) {
                            peak_matrix <- matrix(MSn_data[["peak_mtx"]][x2, ],
                                                  ncol = length(MSn_data[["peak_mtx"]][x2, ]))
                          } else {
                            peak_matrix <- MSn_data[["peak_mtx"]][x2, ]
                          }

                          prec_mzs <- MSn_data[["precursors"]][[x1]]
                          scant1 <- MSn_data[["scanrts_ms1"]][[x1]]
                          scant2 <- MSn_data[["scanrts_ms2"]][[x1]]
                          scanms1 <- MSn_data[["scan_ms1"]][[x1]]
                          scanms2 <- MSn_data[["scan_ms2"]][[x1]]
                          fileName <- MSn_data[["fileNames"]][x1]
                          thread_int <- x

                          cpp_deco(peak_matrix,
                                   scant1, scant2,
                                   scanms1, scanms2,
                                   prec_mzs, winSize,
                                   ppm1, ppm2,
                                   sn, filt, intensity_thresh,
                                   ionmode, db_path,
                                   decoOn, useEntropy,
                                   showOutput, thread_int, fileName)
                        },
                        ls_orches = ls_orches,
                        winSize = window_size,
                        ppm1 = ppm1,
                        ppm2 = ppm2,
                        sn = sn,
                        filt = filtering,
                        intensity_thresh = intensity_thresh,
                        ionmode = ion_mode,
                        db_path = database_path,
                        decoOn = decoOn,
                        useEntropy = useEntropy)
    stopCluster(cl)
  } else {
    DecRes <- lapply(seq(col1),
                     function(x, ls_orches, winSize, ppm1, ppm2, sn, filt,
                              intensity_thresh, ionmode, db_path, decoOn, useEntropy){
                       x1 <- ls_orches[[1]][x]
                       x2 <- ls_orches[[3]][[ls_orches[[2]][x]]]
                       if (any(x2 == 1)) {showOutput <- TRUE} else {showOutput <- FALSE}
                       if (length(x2) == 1) {
                         peak_matrix <- matrix(MSn_data[["peak_mtx"]][x2, ],
                                               ncol = length(MSn_data[["peak_mtx"]][x2, ]))
                       } else {
                         peak_matrix <- MSn_data[["peak_mtx"]][x2, ]
                       }
                       prec_mzs <- MSn_data[["precursors"]][[x1]]
                       scant1 <- MSn_data[["scanrts_ms1"]][[x1]]
                       scant2 <- MSn_data[["scanrts_ms2"]][[x1]]
                       scanms1 <- MSn_data[["scan_ms1"]][[x1]]
                       scanms2 <- MSn_data[["scan_ms2"]][[x1]]
                       fileName <- MSn_data[["fileNames"]][x1]
                       thread_int <- x

                       cpp_deco(peak_matrix,
                                scant1, scant2,
                                scanms1, scanms2,
                                prec_mzs, winSize,
                                ppm1, ppm2,
                                sn, filt, intensity_thresh,
                                ionmode, db_path,
                                decoOn, useEntropy,
                                showOutput, thread_int, fileName)
                     },
                     ls_orches = ls_orches,
                     winSize = window_size,
                     ppm1 = ppm1,
                     ppm2 = ppm2,
                     sn = sn,
                     filt = filtering,
                     intensity_thresh = intensity_thresh,
                     ionmode = ion_mode,
                     db_path = database_path,
                     decoOn = decoOn,
                     useEntropy = useEntropy)
  }

  cat("\nLipid deconvolution executed successfully!")

  DecResx <- lapply(idxVec, function(x){
    idx0 <- c(ls_orches[[1]] == x)
    DecRes0 <- DecRes[which(idx0)]
    Spectra <- lapply(DecRes0, function(u){u[[1]]})
    Spectra <- do.call(c, Spectra)
    Indicator <- lapply(DecRes0, function(u){u[[2]]})
    Indicator <- do.call(c, Indicator)
    FeatureIdx <- lapply(seq_along(batches), function(u){
      d0 <- batches[[u]]
      d0[DecRes0[[u]][["FeatureIdx"]] + 1] - 1
    })
    FeatureIdx <- do.call(c, FeatureIdx)

    list(Spectra = Spectra,
         Indicator = Indicator,
         FeatureIdx = FeatureIdx)
  })

  mSet@MSnResults[["LipidSpecDecRes"]] <- DecResx
  mSet@MSnData[["lipidomics_database_path"]] <- database_path
  mSet
}


# Horizontal bar chart of the feature percentage per annotation level (base R graphics)
.plot_annotation_levels <- function(counts, plot_file, title = "Annotation levels") {
  lv <- names(counts)
  draw <- function() {
    pct <- counts / sum(counts) * 100
    cols <- c("Level 2a/3a" = "#2E7D32", "Level 3b" = "#66BB6A", "m/z only" = "#90CAF9",
              "Level 4" = "#FFA726", "Level 5" = "#BDBDBD")[lv]
    op <- graphics::par(mar = c(4.5, 6.5, 3, 2))
    on.exit(graphics::par(op))
    mids <- graphics::barplot(rev(pct), horiz = TRUE, names.arg = rev(lv), col = rev(cols),
                              las = 1, xlim = c(0, max(pct) * 1.35), xlab = "Features (%)",
                              main = sprintf("%s (n = %d features)", title, sum(counts)))
    graphics::text(rev(pct), mids, labels = sprintf("%.1f%% (%d)", rev(pct), rev(counts)),
                   pos = 4, cex = 0.9)
  }
  if (tolower(tools::file_ext(plot_file)) == "pdf") {
    grDevices::pdf(plot_file, width = 7, height = 4)
  } else {
    grDevices::png(plot_file, width = 1400, height = 800, res = 200)
  }
  tryCatch(draw(), finally = grDevices::dev.off())
  message("Level distribution plot saved to: ", plot_file)
  invisible(plot_file)
}

#' Summarize lipid annotation results into confidence levels
#'
#' Maps MS2-based lipid annotations and LipidNetID annotations onto the complete
#' MS1 feature table and assigns an annotation level to every feature:
#' \itemize{
#'   \item Level 2a/3a: annotated by MS2 spectral matching (best-scoring hit per feature)
#'   \item Level 3b: NetID compound-level annotation (annotation starts with "MetaboLipid_")
#'   \item Level 4: NetID formula-only annotation (annotation starts with "Peak "), or an
#'     Unknown/empty/NA annotation whose \code{formula} column holds a formula (the formula is reported as annotation)
#'   \item Level 5: everything else (unannotated, "Unknown", "No edge connections.", artifacts/adducts)
#' }
#' A feature keeps its highest-confidence level (2a/3a > 3b > 4 > 5).
#'
#' @param complete_feature_file Path to the complete MS1 feature csv (columns mz, mzmin, mzmax, rt, rtmin, rtmax, ...), regarded as the whole lipidome.
#' @param ms2_annotation_file Path to the MS2-based lipid annotation csv (columns FeatureIndex, AbbreName/Name, TotalScore).
#'   FeatureIndex is 0-based, i.e. 0 refers to the first row of the feature table.
#' @param netid_annotation_file Path to the LipidNetID annotation csv (columns medMz, medRt in minutes, annotation).
#' @param output_file Path of the output csv. Default writes "lipids_annotation_summary.csv" next to the feature file.
#' @param ppm Numeric, m/z tolerance (ppm) for matching NetID peaks to features.
#' @param rt_tol Numeric, retention time tolerance (seconds) for matching NetID peaks to features.
#' @param plot Logical, whether to draw and save a horizontal bar chart of the feature percentage per level.
#' @param plot_file Path of the plot image (.png or .pdf). Default is the output csv path with extension "_levels.png".
#' @return Invisibly, the summary data.frame with columns mz, mzmin, mzmax, rt, rtmin, rtmax, annotation, level.
#' @export
PerformLipidsResultSummary <- function(complete_feature_file,
                                       ms2_annotation_file,
                                       netid_annotation_file,
                                       output_file = file.path(dirname(complete_feature_file), "lipids_annotation_summary.csv"),
                                       ppm = 10,
                                       rt_tol = 15,
                                       plot = TRUE,
                                       plot_file = sub("\\.csv$", "_levels.png", output_file)) {
  for (f in c(complete_feature_file, ms2_annotation_file, netid_annotation_file)) {
    if (!file.exists(f)) stop("File not found: ", f)
  }
  
  feats <- utils::read.csv(complete_feature_file, check.names = FALSE, stringsAsFactors = FALSE)
  need <- c("mz", "mzmin", "mzmax", "rt", "rtmin", "rtmax")
  if (!all(need %in% colnames(feats))) {
    stop("Feature file must contain columns: ", paste(need, collapse = ", "))
  }
  n <- nrow(feats)
  out <- feats[, need]
  out$annotation <- ""
  out$level <- "Level 5"
  
  # ---- Level 2a/3a: MS2-based annotation (best total score per feature) ----
  ms2 <- utils::read.csv(ms2_annotation_file, stringsAsFactors = FALSE)
  if (nrow(ms2) > 0) {
    ms2 <- ms2[order(-ms2$TotalScore), , drop = FALSE]
    ms2 <- ms2[!duplicated(ms2$FeatureIndex), , drop = FALSE]
    rows <- ms2$FeatureIndex + 1L
    ok <- !is.na(rows) & rows >= 1 & rows <= n
    if (any(!ok)) warning(sum(!ok), " MS2 annotation(s) have a FeatureIndex outside the feature table and were ignored.")
    ms2 <- ms2[ok, , drop = FALSE]
    rows <- rows[ok]
    nm <- ifelse(is.na(ms2$AbbreName) | ms2$AbbreName == "", ms2$Name, ms2$AbbreName)
    out$annotation[rows] <- nm
    out$level[rows] <- "Level 2a/3a"
  }
  
  # ---- Level 3b / 4: NetID annotation matched by m/z and RT ----
  net <- utils::read.csv(netid_annotation_file, stringsAsFactors = FALSE)
  ann <- as.character(net$annotation)
  ann[is.na(ann)] <- ""
  net_level <- ifelse(grepl("^MetaboLipid_", ann), "Level 3b",
                      ifelse(grepl("^Peak ", ann), "Level 4", NA_character_))
  # Missing/"Unknown" annotation but a valid formula still counts as formula-level (Level 4)
  no_ann <- ann == "" | tolower(trimws(ann)) == "unknown"
  frm <- if ("formula" %in% colnames(net)) trimws(as.character(net$formula)) else rep("", nrow(net))
  frm[is.na(frm)] <- ""
  has_formula <- frm != "" & tolower(frm) != "unknown" & tolower(frm) != "na"
  formula_only <- no_ann & has_formula
  net_level[formula_only] <- "Level 4"
  ann[formula_only] <- frm[formula_only]
  keep <- which(!is.na(net_level))
  
  rank_of <- c("Level 2a/3a" = 1, "Level 3b" = 2, "Level 4" = 3, "Level 5" = 4)
  best_dist <- rep(Inf, n)
  ord <- order(feats$mz)
  mz_sorted <- feats$mz[ord]
  
  for (k in keep) {
    mz_k <- net$medMz[k]
    rt_k <- net$medRt[k] * 60
    tol <- mz_k * ppm / 1e6
    lo <- findInterval(mz_k - tol, mz_sorted, left.open = TRUE) + 1
    hi <- findInterval(mz_k + tol, mz_sorted)
    if (lo > hi) next
    cand <- ord[lo:hi]
    rt_diff <- abs(feats$rt[cand] - rt_k)
    cand <- cand[rt_diff <= rt_tol]
    if (length(cand) == 0) next
    rt_diff <- abs(feats$rt[cand] - rt_k)
    j <- cand[which.min(rt_diff)]
    if (out$level[j] == "Level 2a/3a") next
    cur_rank <- rank_of[[out$level[j]]]
    new_rank <- rank_of[[net_level[k]]]
    if (new_rank < cur_rank || (new_rank == cur_rank && min(rt_diff) < best_dist[j])) {
      out$annotation[j] <- ann[k]
      out$level[j] <- net_level[k]
      best_dist[j] <- min(rt_diff)
    }
  }
  
  utils::write.csv(out, output_file, row.names = FALSE)
  message("Annotation summary saved to: ", output_file)
  lv <- c("Level 2a/3a", "Level 3b", "Level 4", "Level 5")
  counts <- as.integer(table(factor(out$level, levels = lv)))
  names(counts) <- lv
  print(counts)
  
  if (plot) .plot_annotation_levels(counts, plot_file)
  invisible(out)
}


#' Summarize MS-DIAL lipid annotation results into confidence levels
#'
#' Reads an MS-DIAL alignment result export (tab-delimited "Height"/"Area" table with a
#' few sample-information rows above the header row starting with "Alignment ID") and assigns
#' an annotation level to every aligned feature, mirroring \code{PerformLipidsResultSummary}:
#' \itemize{
#'   \item Level 2a/3a: annotation supported by an MS/MS match (\code{MS/MS matched} is True)
#'   \item Level 3b: compound-level name without an MS/MS match that MS-DIAL does not mark as m/z only
#'   \item m/z only: accurate-mass suggestions (annotation tag 5xx, or a name prefixed "no MS2:" or
#'     "low score:" when the export has no tag column). These are not annotations: the name is
#'     returned in \code{suggestion} and \code{annotation} is empty
#'   \item Level 4: no name ("Unknown") but a formula is available
#'   \item Level 5: everything else (Unknown, no formula)
#' }
#'
#' @param msdial_file Path to the MS-DIAL alignment result txt file.
#' @param output_file Path of the output csv. Default writes "msdial_annotation_summary.csv" next to the input.
#' @param plot Logical, whether to draw and save the level distribution bar chart.
#' @param plot_file Path of the plot image (.png or .pdf). Default is the output csv path with extension "_levels.png".
#' @return Invisibly, a data.frame with columns mz, mzmin, mzmax, rt (seconds), rtmin, rtmax,
#'   annotation, level, plus adduct, formula, ontology, alignment_id and suggestion.
#'   MS-DIAL does not report mzmin/mzmax/rtmin/rtmax, so these are NA.
#' @export
PerformMSDIALLidpidSummary <- function(msdial_file,
                                       output_file = file.path(dirname(msdial_file), "msdial_annotation_summary.csv"),
                                       plot = TRUE,
                                       plot_file = sub("\\.csv$", "_levels.png", output_file)) {
  if (!file.exists(msdial_file)) stop("File not found: ", msdial_file)
  
  head_lines <- readLines(msdial_file, n = 50, warn = FALSE)
  hdr <- which(startsWith(head_lines, "Alignment ID"))[1]
  if (is.na(hdr)) stop("Cannot find the MS-DIAL header row (starting with 'Alignment ID') in the first 50 lines!")
  
  hdr_cols <- strsplit(head_lines[hdr], "\t", fixed = TRUE)[[1]]
  need <- c("Alignment ID", "Average Rt(min)", "Average Mz", "Metabolite name", "Adduct type",
            "Formula", "Ontology", "MS/MS matched")
  miss <- setdiff(need, hdr_cols)
  if (length(miss) > 0) stop("Missing expected MS-DIAL columns: ", paste(miss, collapse = ", "))
  
  tag_col <- grep("^Annotation tag", hdr_cols, value = TRUE)[1]
  dat <- data.table::fread(msdial_file, skip = hdr - 1, sep = "\t", select = c(need, stats::na.omit(tag_col)),
                           colClasses = "character", quote = "", data.table = FALSE,
                           na.strings = NULL)
  
  num <- function(x) suppressWarnings(as.numeric(x))
  nm <- trimws(dat[["Metabolite name"]])
  nm[is.na(nm)] <- ""
  clean_nm <- sub("^(no MS2|low score):\\s*", "", nm)
  is_unknown <- nm == "" | tolower(nm) == "unknown" | tolower(nm) == "null"
  msms <- tolower(trimws(dat[["MS/MS matched"]])) == "true"
  frm <- trimws(dat[["Formula"]])
  has_formula <- !is.na(frm) & frm != "" & tolower(frm) != "null" & tolower(frm) != "unknown"
  
  # Accurate-mass suggestions are kept apart from annotations
  mz_only <- grepl("^(no MS2|low score):", nm)
  if (!is.na(tag_col)) mz_only <- mz_only | grepl("^5[0-9]{2}$", trimws(dat[[tag_col]]))
  mz_only <- mz_only & !is_unknown & !msms
  
  level <- ifelse(!is_unknown & msms, "Level 2a/3a",
           ifelse(mz_only, "m/z only",
           ifelse(!is_unknown, "Level 3b",
           ifelse(has_formula, "Level 4", "Level 5"))))
  annotation <- ifelse(mz_only, "", ifelse(!is_unknown, clean_nm, ifelse(has_formula, frm, "")))
  
  clean_na <- function(x) { x <- trimws(x); x[is.na(x) | tolower(x) == "null"] <- ""; x }
  out <- data.frame(
    mz = num(dat[["Average Mz"]]), mzmin = NA_real_, mzmax = NA_real_,
    rt = num(dat[["Average Rt(min)"]]) * 60, rtmin = NA_real_, rtmax = NA_real_,
    annotation = annotation, level = level,
    adduct = clean_na(dat[["Adduct type"]]), formula = ifelse(has_formula, frm, ""),
    ontology = clean_na(dat[["Ontology"]]), alignment_id = dat[["Alignment ID"]],
    suggestion = ifelse(mz_only, clean_nm, ""),
    stringsAsFactors = FALSE)
  
  utils::write.csv(out, output_file, row.names = FALSE)
  message("MS-DIAL annotation summary saved to: ", output_file)
  lv <- c("Level 2a/3a", "Level 3b", "m/z only", "Level 4", "Level 5")
  counts <- as.integer(table(factor(out$level, levels = lv)))
  names(counts) <- lv
  print(counts)
  
  if (plot) .plot_annotation_levels(counts, plot_file, title = "MS-DIAL annotation levels")
  invisible(out)
}


