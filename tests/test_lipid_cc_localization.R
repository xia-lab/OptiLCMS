# C=C localization of derivatized lipids: chain handling, ties and exported entry points.
# Spectra are built from a known isomer, so the expected answer is certain.
suppressMessages(library(OptiLCMS))
ns <- asNamespace("OptiLCMS")

# exact diagnostic fragments of one PB isomer: list of (chain length, double-bond positions)
pb_spectrum <- function(precursor, chains) {
  peaks <- 184.0739
  for (ch in chains) {
    pos <- sort(ch$pos)
    for (j in seq_along(pos)) {
      w <- ch$c - pos[j]; eta <- length(pos) - j + 1
      peaks <- c(peaks,
                 precursor - (w * 12 + (2 * w + 2 - 2 * eta) * 1.00782503223 + 15.99491461957),
                 precursor - ((w + 3) * 12 + (2 * w - 2 * eta + 8) * 1.00782503223))
    }
  }
  cbind(mz = peaks, intensity = 100)
}
top <- function(name, chains, precursor = 870, ...) {
  res <- run_cc_direct_annotation_single(name, pb_spectrum(precursor, chains), precursor, method = "PB", ...)
  res[1, ]
}
has <- function(res, ...) for (p in c(...)) stopifnot(grepl(p, res$cc_position, fixed = TRUE))

# chains given in the name are used as they are
r <- top("PC 16:0_18:3", list(list(c = 18, pos = c(9, 12, 15))))
has(r, "FA16:0(Saturated)", "FA18:3(Delta9,12,15)")
stopifnot(!grepl("->", r$cc_position), r$cc_margin > 0)

# odd-carbon sum composition is split into two chains
r <- top("PC 37:3", list(list(c = 20, pos = c(8, 11, 14))), top_n = NULL)
all37 <- run_cc_direct_annotation_single("PC 37:3", pb_spectrum(870, list(list(c = 20, pos = c(8, 11, 14)))), 870, top_n = NULL)
stopifnot(any(grepl("FA17:0(Saturated) | FA20:3(Delta8,11,14)", all37$cc_position, fixed = TRUE)),
          !any(grepl("Single_C37", all37$cc_position)))

# a lyso lipid stays one chain
r <- top("LPC 20:4", list(list(c = 20, pos = c(5, 8, 11, 14))))
has(r, "Single_C20:4", "Delta5,8,11,14")

# two identical chains: one entry per pair of positions, not one per order
r <- run_cc_direct_annotation_single("PC 18:1_18:1",
       pb_spectrum(870, list(list(c = 18, pos = 9), list(c = 18, pos = 11))), 870, top_n = NULL)
stopifnot(!anyDuplicated(r$cc_position), nrow(r) == 13 * 14 / 2)
has(r[1, ], "FA18:1(Delta9)", "FA18:1(Delta11)")

# headgroup only: no candidate may look supported
r <- run_cc_direct_annotation_single("PC 16:0_18:1", cbind(184.0739, 100), 870)
stopifnot(all(grepl("no diagnostic fragment", r$cc_confidence)))

# sum composition: the position from the methyl end is clear although the chains are not
r <- top("PC 34:1", list(list(c = 18, pos = 9)))
stopifnot(r$cc_omega == "n-9", grepl("chain assignment not resolved", r$cc_confidence), r$cc_diagnostic == "2/2")
# even totals are read as two even chains
r <- run_cc_direct_annotation_single("PC 34:1", pb_spectrum(870, list(list(c = 18, pos = 9))), 870, top_n = NULL)
stopifnot(!any(grepl("FA17:|FA15:", r$cc_position)))

# class names are matched whole
stopifnot(identical(unname(sapply(c("Cer", "CE", "MGDG", "MG", "FAHFA", "FA", "PC", "TG", "EtherTG", "EtherLPC"),
                                  ns$.cc_chain_count)), c(2L, 1L, 2L, 1L, 2L, 1L, 2L, 3L, 3L, 1L)))

# paired route: lipids that cannot be enumerated are unresolved, not an error or "missing spectrum"
s2 <- rbind(pb_spectrum(870, list(list(c = 18, pos = 9))), c(300, 5))
paired <- function(nm) ns$adaptive_cc_localization(list(native_class = nm, native_mz = 812, deriv_mz = 870),
                                                   NULL, s2, sub(" .*", "", nm), "POS", "PB")
stopifnot(grepl("chain composition needed", paired("TG 52:2")$cc_position),
          grepl("^Unresolved", paired("CL 18:1_18:1_18:1_18:1")$cc_position),
          grepl("n-9, chain assignment not resolved", paired("PC 34:1")$cc_position))

# TG needs its chains; with them, three chains are handled
r <- run_cc_direct_annotation_single("TG 52:2", cbind(184.0739, 100), 870)
stopifnot(r$cc_position[1] == "No valid C=C candidates generated")
r <- top("TG 16:0_18:1_18:2", list(list(c = 18, pos = 9), list(c = 18, pos = c(9, 12))))
stopifnot(grepl("FA16:0", r$cc_position))

# non-methylene-interrupted chains only when asked for
nmi <- list(list(c = 18, pos = c(6, 12)))
a <- run_cc_direct_annotation_single("PC 16:0_18:2", pb_spectrum(870, nmi), 870, top_n = NULL)
b <- run_cc_direct_annotation_single("PC 16:0_18:2", pb_spectrum(870, nmi), 870, top_n = NULL,
                                     methylene_interrupted = FALSE)
stopifnot(!any(grepl("Delta6,12)", a$cc_position, fixed = TRUE)))
has(b[1, ], "Delta6,12")

# paired route: native and derivatized features, then localization with the named chains
spec <- pb_spectrum(760.5851 + 58.04186, list(list(c = 18, pos = 9)))
ms2 <- list(c(0, 1), list(list(cbind(c(184.0739, 500), c(100, 20))), list(spec)))
feats <- data.frame(mz = c(760.5851, 760.5851 + 58.04186), rt = c(600, 601), adduct = "[M+H]+")
pairs <- find_derivatization_pairs_hybrid_ms2(feats, ms2_list = ms2,
           db_hits = data.frame(FeatureIndex = 0, AbbreName = "PC 16:0_18:1"), ion_mode = "POS", method = "PB")
stopifnot(nrow(pairs) == 1)
loc <- run_cc_annotation_pipeline(pairs, list(ms2[[2]][[1]][[1]], spec), "POS", "PB")
stopifnot(grepl("FA16:0() | FA18:1(9)", loc$cc_position, fixed = TRUE))

# the headgroup is found wherever it is in a matrix spectrum, not only as the first peak
stopifnot(ns$check_headgroup_presence("PC 34:1", cbind(c(100, 184.0739), c(5, 100)), 760.585),
          ns$check_headgroup_presence2("PC 34:1", cbind(c(100, 184.0739), c(5, 100)), 760.585))

cat("lipid C=C localization tests passed\n")
