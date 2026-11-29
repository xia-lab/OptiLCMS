# ==============================================================================
# Mammalian acyl double-bond candidates (C14-C36)
# Includes documented structures and extrapolated omega-series patterns.
# ==============================================================================
.lipid_extra_acyl_bonds <- list(
  `14` = c("5", "7", "9", "5,8"),
  `15` = c("6", "9", "10"),
  `16` = c("6", "7", "9", "11", "7,10", "9,12", "7,10,13"),
  `17` = c("7", "9", "10", "9,12"),
  `18` = c("4", "6", "7", "9", "11", "13", "17",
           "2,4", "6,9", "9,11", "10,12", "9,12",
           "6,9,12", "9,11,13", "9,12,15",
           "3,7,13,16", "6,9,12,15", "9,11,13,15"),
  `20` = c("5", "9", "11", "13",
           "5,8", "8,11", "11,14",
           "5,8,11", "8,11,14", "11,14,17",
           "5,8,11,14", "5,8,10,14", "5,8,11,13", "6,8,11,14", "7,10,13,16", "8,11,14,17",
           "5,8,11,14,17"),
  `22` = c("9", "11", "13", "15",
           "13,16",
           "7,10,13", "10,13,16", "13,16,19",
           "7,10,13,16", "10,13,16,19",
           "4,7,10,13,16", "7,10,13,16,19",
           "4,7,10,13,16,19"),
  `24` = c("13", "15", "17",
           "15,18",
           "12,15,18", "15,18,21",
           "5,8,11,14", "9,12,15,18", "12,15,18,21",
           "6,9,12,15,18", "9,12,15,18,21",
           "6,9,12,15,18,21"),
  `26` = c("5", "15", "17", "19",
           "17,20",
           "14,17,20", "17,20,23",
           "11,14,17,20", "14,17,20,23",
           "8,11,14,17,20", "11,14,17,20,23",
           "8,11,14,17,20,23"),
  `28` = c("17", "19", "21",
           "19,22",
           "16,19,22", "19,22,25",
           "13,16,19,22", "16,19,22,25",
           "10,13,16,19,22", "13,16,19,22,25",
           "10,13,16,19,22,25"),
  `30` = c("19", "21", "23",
           "21,24",
           "18,21,24", "21,24,27",
           "15,18,21,24", "18,21,24,27",
           "12,15,18,21,24", "15,18,21,24,27",
           "12,15,18,21,24,27"),
  `32` = c("21", "23", "25",
           "23,26",
           "20,23,26", "23,26,29",
           "17,20,23,26", "20,23,26,29",
           "14,17,20,23,26", "17,20,23,26,29",
           "14,17,20,23,26,29"),
  `34` = c("23", "25", "27",
           "25,28",
           "22,25,28", "25,28,31",
           "19,22,25,28", "22,25,28,31",
           "16,19,22,25,28", "19,22,25,28,31",
           "16,19,22,25,28,31"),
  `36` = c("25", "27", "29",
           "27,30",
           "24,27,30", "27,30,33",
           "21,24,27,30", "24,27,30,33",
           "18,21,24,27,30", "21,24,27,30,33",
           "18,21,24,27,30,33")
)

# ==============================================================================
# Plant, algal and moss acyl double-bond candidates (C14-C32)
# Includes chloroplast C16 PUFAs, gymnosperm delta-5 FAs and extrapolated VLCFAs.
# ==============================================================================
.lipid_extra_acyl_bonds_plant <- list(
  `14` = c("5", "7", "9", "5,8"),
  `16` = c("7", "9", "11",
           "7,10", "9,12",
           "6,9,12", "7,10,13",
           "4,7,10,13", "6,9,12,15"),
  `17` = c("7", "9", "10", "9,12"),
  `18` = c("6", "9", "11", "13",
           "2,4", "5,9", "6,9", "8,10", "9,11", "9,12", "10,12",
           "5,9,12", "6,9,12", "8,10,12", "9,11,13", "9,12,15", "10,12,14",
           "5,9,12,15", "6,9,12,15", "9,11,13,15"),
  `20` = c("5", "9", "11", "13",
           "5,11", "11,14", "11,17",
           "5,8,11", "5,11,14", "8,11,14", "11,14,17",
           "5,8,11,14", "5,11,14,17", "8,11,14,17",
           "5,8,11,14,17"),
  `22` = c("11", "13", "15",
           "5,13", "13,16",
           "10,13,16", "13,16,19",
           "7,10,13,16", "10,13,16,19",
           "4,7,10,13,16", "7,10,13,16,19",
           "4,7,10,13,16,19"),
  `24` = c("13", "15", "17",
           "15,18",
           "12,15,18", "15,18,21",
           "9,12,15,18", "12,15,18,21",
           "9,12,15,18,21",
           "6,9,12,15,18,21"),
  `26` = c("15", "17", "19",
           "17,20",
           "14,17,20", "17,20,23",
           "11,14,17,20", "14,17,20,23",
           "11,14,17,20,23",
           "8,11,14,17,20,23"),
  `28` = c("17", "19", "21",
           "19,22",
           "16,19,22", "19,22,25",
           "13,16,19,22", "16,19,22,25",
           "13,16,19,22,25",
           "10,13,16,19,22,25"),
  `30` = c("19", "21", "23",
           "21,24",
           "18,21,24", "21,24,27",
           "15,18,21,24", "18,21,24,27",
           "15,18,21,24,27",
           "12,15,18,21,24,27"),
  `32` = c("21", "23", "25",
           "23,26",
           "20,23,26", "23,26,29",
           "17,20,23,26", "20,23,26,29",
           "17,20,23,26,29",
           "14,17,20,23,26,29")
)


# Adapted from MSDIAL's Omega3nChainGenerator and
# Omega3nChainNoOxiVariationGenerator (LGPL-3.0).
.lipid_extra_acyl_bonds_ori <- list(
  `14` = c("9"),
  `15` = c("9", "10"),
  `16` = c("7", "9"),
  `17` = c("9", "10", "9,12"),
  `18` = c("11", "13", "17", "4", "6", "7", "9", "2,4", "6,9",
           "9,11", "9,12", "6,9,12", "9,12,15", "3,7,13,16",
           "6,9,12,15", "9,11,13,15"),
  `20` = c("11", "13", "11,14", "5,8", "5,8,11", "8,11,14",
           "5,8,11,14", "5,8,10,14", "5,8,11,13", "6,8,11,14",
           "7,10,13,16", "5,8,11,14,17"),
  `22` = c("13", "13,16", "7,10,13,16", "4,7,10,13,16",
           "7,10,13,16,19", "4,7,10,13,16,19"),
  `24` = c("15", "5,8,11,14"),
  `26` = c("5", "5,9")
)

# Plant (and algal/moss) acyl chains. Same format as `.lipid_extra_acyl_bonds`:
# positions are counted from the carboxyl carbon. Entries are literature-based
# plant fatty acids (e.g. 16:1(3) of PG, petroselinic, pinolenic, sciadonic,
# punicic/eleostearic, calendic, erucic, nervonic and moss C20 PUFAs); omega-3n
# series chains are still generated by the generic rules.
.lipid_extra_acyl_bonds_plant_ori <- list(
  `14` = c("9"),
  `16` = c("3", "7", "9", "11"),
  `17` = c("9"),
  `18` = c("6", "9", "11", "2,4", "6,9", "9,11", "9,12", "10,12", "8,10",
           "5,9", "5,9,12", "6,9,12", "9,12,15", "9,11,13", "8,10,12",
           "10,12,14", "6,9,12,15", "9,11,13,15"),
  `20` = c("5", "9", "11", "13", "11,14", "5,11", "5,11,14", "11,14,17",
           "5,8,11,14", "5,8,11,14,17", "8,11,14", "5,8,11"),
  `22` = c("11", "13", "13,16", "7,10,13,16", "7,10,13,16,19",
           "4,7,10,13,16,19"),
  `24` = c("15"),
  `26` = c("17")
)

# .lipid_acyl_bond_rules <- function() {
#   rules <- getOption("OptiLCMS.lipid_bond_rules", "mammalian")
#   if (identical(rules, "plant")) .lipid_extra_acyl_bonds_plant else .lipid_extra_acyl_bonds
# }

# Complete OH patterns of documented free fatty acids and sphingoid bases.
# Keys: chain type, carbon count, product double-bond positions, OH count.
# PubChem CIDs identify the structures, not evidence for every esterified lipid.
.lipid_curated_hydroxyls_ori <- list(
  `acyl:18:10,12:1` = list(c(9L)),             # 9-HODE, CID 5282944
  `acyl:18:9,11:1` = list(c(13L)),             # 13-HODE, CID 5282947
  `acyl:18:12:2` = list(c(9L, 10L)),           # 9,10-DiHOME, CID 9966640
  `acyl:18:9:2` = list(c(12L, 13L)),           # 12,13-DiHOME, CID 10236635
  `acyl:20:6,8,11,14:1` = list(c(5L)),         # 5-HETE, CID 5280733
  `acyl:20:5,8,10,14:1` = list(c(12L)),        # 12-HETE, CID 13786989
  `acyl:20:5,8,11,13:1` = list(c(15L)),        # 15-HETE, CID 9966861
  `acyl:20:5,8,11,14:1` = list(c(20L)),        # 20-HETE, CID 5283157
  `acyl:20:8,11,14:2` = list(c(5L, 6L)),       # 5,6-DHET, CID 5283142
  `acyl:20:5,11,14:2` = list(c(8L, 9L)),       # 8,9-DHET, CID 5283144
  `acyl:20:5,8,14:2` = list(c(11L, 12L)),      # 11,12-DHET, CID 5283146
  `acyl:20:5,8,11:2` = list(c(14L, 15L)),      # 14,15-DHET, CID 5283147
  `acyl:20:7,9,11,13:3` = list(c(5L, 6L, 15L)), # lipoxin A4, CID 5280914
  `acyl:22:4,9,11,13,15,19:3` = list(c(7L, 8L, 17L)), # resolvin D1, CID 44251266
  `acyl:22:4,8,10,12,14,19:3` = list(c(7L, 16L, 17L)), # resolvin D2, CID 11383310
  `acyl:22:4,8,10,12,16,19:2` = list(c(7L, 14L)), # maresin 1, CID 60201795
  `sphingo:18::3` = list(c(1L, 3L, 4L))       # phytosphingosine, CID 122121
)

# ==============================================================================
# Species-Aware Acyl Double-Bond & Hydroxyl Prior Routing (OptiLCMS)
# Controlled dynamically via `options(OptiLCMS.lipid_bond_rules = "mammalian" | "plant")`
# ==============================================================================

.lipid_uses_plant_rules <- function() {
  identical(getOption("OptiLCMS.lipid_bond_rules", "mammalian"), "plant")
}

.lipid_acyl_bond_rules <- function() {
  if (.lipid_uses_plant_rules()) .lipid_extra_acyl_bonds_plant else .lipid_extra_acyl_bonds
}

.lipid_hydroxyl_rules <- function() {
  if (.lipid_uses_plant_rules()) .lipid_curated_hydroxyls_plant else .lipid_curated_hydroxyls
}

# Updated lookup function using dynamic species routing
.lipid_curated_oxidation <- function(carbon, count, positions, chain_type, bonds) {
  key <- paste(chain_type, carbon, paste(sort(bonds), collapse = ","), count, sep = ":")
  dict <- .lipid_hydroxyl_rules()
  entries <- dict[[key]]
  entries <- Filter(function(oxygen) all(positions %in% oxygen), entries)
  if (length(entries)) entries else list(NULL)
}

.lipid_curated_bonds <- function(carbon, count, positions, chain_type, oxidation, ox_positions) {
  dict <- .lipid_hydroxyl_rules()
  keys <- attr(dict, "chain_keys")[[paste(chain_type, carbon, sep = ":")]]
  if (!length(keys)) return(list())
  keys <- keys[endsWith(keys, paste0(":", oxidation))]
  keys <- Filter(function(key) {
    any(vapply(dict[[key]], function(oxygen) all(ox_positions %in% oxygen), logical(1L)))
  }, keys)
  labels <- sub("^[^:]+:[^:]+:([^:]*):[^:]+$", "\\1", keys)
  bonds <- lapply(strsplit(labels, ",", fixed = TRUE), as.integer)
  Filter(function(bond) length(bond) == count && all(positions %in% bond), bonds)
}

# ==============================================================================
# 1. Shared hydroxyl candidates (including documented LA/ALA oxylipins and sphingoid bases)
# Named compounds identify individual patterns within an entry. Other patterns are candidate priors.
# ==============================================================================
.lipid_curated_hydroxyls_core <- list(
  # --- C12 to C17 Universal Acyl Chains ---
  `acyl:12::1`              = list(c(2L), c(3L), c(11L), c(12L)),
  `acyl:12::2`              = list(c(2L, 12L), c(3L, 12L), c(11L, 12L)),
  `acyl:14::1`              = list(c(2L), c(3L), c(13L), c(14L)),
  `acyl:14::2`              = list(c(2L, 14L), c(3L, 14L), c(13L, 14L)),
  `acyl:14:5:1`             = list(c(2L), c(4L), c(7L), c(13L), c(14L)),
  `acyl:14:7:1`             = list(c(2L), c(6L), c(9L), c(13L), c(14L)),
  `acyl:14:9:1`             = list(c(2L), c(8L), c(11L), c(13L), c(14L)),
  `acyl:14:9:2`             = list(c(8L, 11L), c(8L, 14L), c(11L, 14L), c(13L, 14L)),
  `acyl:14:5,8:1`           = list(c(4L), c(7L), c(10L), c(14L)),
  `acyl:14:5,8:2`           = list(c(4L, 10L), c(7L, 10L), c(10L, 14L)),
  `acyl:15::1`              = list(c(2L), c(3L), c(14L), c(15L)),
  `acyl:15:9:1`             = list(c(2L), c(8L), c(11L), c(14L), c(15L)),
  `acyl:16::1`              = list(c(2L), c(3L), c(15L), c(16L)),
  `acyl:16::2`              = list(c(2L, 16L), c(15L, 16L)),
  `acyl:16:7:1`             = list(c(2L), c(6L), c(9L), c(15L), c(16L)),
  `acyl:16:7:2`             = list(c(6L, 9L), c(9L, 16L), c(10L, 11L)),
  `acyl:16:9:1`             = list(c(2L), c(8L), c(11L), c(15L), c(16L)),
  `acyl:16:9:2`             = list(c(8L, 11L), c(8L, 16L), c(11L, 16L), c(12L, 13L)),
  `acyl:16:11:1`            = list(c(2L), c(10L), c(13L), c(15L), c(16L)),
  `acyl:16:9,12:1`          = list(c(8L), c(11L), c(14L), c(16L)),
  `acyl:16:9,12:2`          = list(c(8L, 14L), c(11L, 14L), c(14L, 16L)),
  `acyl:17::1`              = list(c(2L), c(3L), c(16L), c(17L)),
  `acyl:17:7:1`             = list(c(2L), c(6L), c(9L), c(17L)),
  `acyl:17:9:1`             = list(c(2L), c(8L), c(11L), c(16L), c(17L)),
  `acyl:17:10:1`            = list(c(2L), c(9L), c(12L), c(16L), c(17L)),
  `acyl:17:9,12:1`          = list(c(8L), c(11L), c(14L), c(16L), c(17L)),
  `acyl:17:9,12:2`          = list(c(8L, 14L), c(11L, 14L), c(14L, 17L)),
  `acyl:17:9,12:3`          = list(c(8L, 11L, 14L), c(8L, 14L, 17L)),
  
  # --- C18 Universal Oxylipins (18:0, 18:1, LA 18:2, GLA/ALA 18:3, SDA 18:4) ---
  `acyl:18::1`              = list(c(2L), c(3L), c(9L), c(10L), c(17L), c(18L)),
  `acyl:18::2`              = list(c(2L, 18L), c(9L, 10L), c(12L, 13L)),
  `acyl:18:9:1`             = list(c(2L), c(8L), c(11L), c(17L), c(18L)),
  `acyl:18:9:2`             = list(c(12L, 13L), c(15L, 16L), c(8L, 11L), c(12L, 18L)), # 12,13-DiHOME, CID 10236635
  `acyl:18:9:3`             = list(c(12L, 13L, 15L), c(12L, 13L, 16L), c(12L, 13L, 18L), c(8L, 12L, 13L)),
  `acyl:18:9:4`             = list(c(12L, 13L, 15L, 16L), c(11L, 12L, 15L, 16L),
                                   c(12L, 13L, 17L, 18L), c(8L, 12L, 13L, 18L)),
  `acyl:18:10:3`            = list(c(9L, 12L, 13L)),                                   # 9,12,13-TriHOME
  `acyl:18:10:4`            = list(c(9L, 12L, 13L, 18L), c(9L, 12L, 13L, 17L), c(9L, 12L, 13L, 16L)),
  `acyl:18:11:1`            = list(c(2L), c(9L), c(10L), c(13L), c(17L), c(18L)),
  `acyl:18:11:2`            = list(c(9L, 10L), c(10L, 13L), c(10L, 18L)),
  `acyl:18:11:3`            = list(c(9L, 10L, 13L)),                                   # 9,10,13-TriHOME
  `acyl:18:11:4`            = list(c(9L, 10L, 13L, 18L), c(9L, 10L, 13L, 17L), c(9L, 10L, 13L, 16L)),
  `acyl:18:12:2`            = list(c(9L, 10L), c(15L, 16L)),                           # 9,10-DiHOME, CID 9966640
  `acyl:18:12:3`            = list(c(9L, 10L, 15L), c(9L, 10L, 16L), c(9L, 10L, 18L)),
  `acyl:18:12:4`            = list(c(9L, 10L, 15L, 16L), c(9L, 10L, 17L, 18L)),
  `acyl:18:13:1`            = list(c(2L), c(12L), c(15L), c(17L), c(18L)),
  `acyl:18:6,9:1`           = list(c(5L), c(8L), c(11L), c(17L), c(18L)),
  `acyl:18:6,9:2`           = list(c(5L, 11L), c(8L, 11L), c(12L, 13L)),
  `acyl:18:9,11:1`          = list(c(13L), c(8L), c(17L), c(18L)),                     # 13-HODE, CID 5282947
  `acyl:18:9,11:2`          = list(c(8L, 13L), c(13L, 18L), c(15L, 16L)),
  `acyl:18:10,12:1`         = list(c(9L), c(14L), c(17L), c(18L)),                     # 9-HODE, CID 5282944
  `acyl:18:10,12:2`         = list(c(9L, 14L), c(9L, 18L), c(15L, 16L)),
  `acyl:18:9,12:1`          = list(c(8L), c(11L), c(14L), c(17L), c(18L)),
  `acyl:18:9,12:2`          = list(c(15L, 16L), c(8L, 14L), c(11L, 14L), c(8L, 11L), c(14L, 18L)),
  `acyl:18:9,12:3`          = list(c(8L, 11L, 14L), c(8L, 14L, 18L), c(11L, 14L, 18L),
                                   c(14L, 15L, 16L), c(8L, 15L, 16L), c(11L, 15L, 16L)),
  `acyl:18:9,12:4`          = list(c(8L, 11L, 14L, 18L), c(8L, 11L, 15L, 16L),
                                   c(8L, 14L, 15L, 16L), c(11L, 14L, 15L, 16L)),
  `acyl:18:9,15:2`          = list(c(12L, 13L)),                                       # 12,13-DiHODE
  `acyl:18:9,15:3`          = list(c(8L, 12L, 13L), c(12L, 13L, 17L), c(12L, 13L, 18L)),
  `acyl:18:9,15:4`          = list(c(8L, 12L, 13L, 17L), c(8L, 12L, 13L, 18L)),
  `acyl:18:12,15:2`         = list(c(9L, 10L)),                                        # 9,10-DiHODE
  `acyl:18:12,15:3`         = list(c(9L, 10L, 14L), c(9L, 10L, 17L), c(9L, 10L, 18L)),
  `acyl:18:12,15:4`         = list(c(9L, 10L, 14L, 17L), c(9L, 10L, 14L, 18L)),
  `acyl:18:6,9,12:1`        = list(c(5L), c(8L), c(11L), c(14L), c(17L), c(18L)),
  `acyl:18:6,9,12:2`        = list(c(5L, 14L), c(8L, 14L), c(11L, 14L), c(15L, 16L)),
  `acyl:18:6,9,12:3`        = list(c(5L, 8L, 14L), c(5L, 11L, 14L), c(8L, 11L, 14L), c(5L, 14L, 18L)),
  `acyl:18:6,9,12:4`        = list(c(5L, 8L, 11L, 14L), c(5L, 8L, 14L, 18L),
                                   c(5L, 11L, 14L, 18L), c(5L, 14L, 15L, 16L)),
  `acyl:18:9,11,15:1`       = list(c(13L), c(8L), c(14L), c(17L)),                     # 13-HOTrE
  `acyl:18:10,12,15:1`      = list(c(9L), c(14L), c(17L)),                             # 9-HOTrE
  `acyl:18:9,12,15:1`       = list(c(8L), c(11L), c(14L), c(17L), c(18L)),
  `acyl:18:9,12,15:2`       = list(c(8L, 14L), c(8L, 17L), c(11L, 14L), c(11L, 17L), c(14L, 17L)),
  `acyl:18:9,12,15:3`       = list(c(8L, 11L, 14L), c(8L, 11L, 17L), c(8L, 14L, 17L), c(11L, 14L, 17L)),
  `acyl:18:9,12,15:4`       = list(c(8L, 11L, 14L, 17L), c(8L, 11L, 14L, 18L),
                                   c(8L, 14L, 17L, 18L), c(11L, 14L, 17L, 18L)),
  `acyl:18:6,9,12,15:1`     = list(c(5L), c(8L), c(11L), c(14L), c(17L), c(18L)),
  `acyl:18:6,9,12,15:2`     = list(c(5L, 14L), c(5L, 17L), c(8L, 14L), c(8L, 17L), c(11L, 17L)),
  `acyl:18:6,9,12,15:3`     = list(c(5L, 8L, 14L), c(5L, 11L, 17L), c(5L, 14L, 17L), c(8L, 14L, 17L)),
  `acyl:18:6,9,12,15:4`     = list(c(5L, 8L, 11L, 14L), c(5L, 8L, 14L, 17L),
                                   c(5L, 11L, 14L, 17L), c(8L, 11L, 14L, 17L), c(5L, 11L, 17L, 18L)),
  
  # --- C20 to C26 Shared Chains (Also present in moss/microalgae & mammals) ---
  `acyl:20::1`              = list(c(2L), c(3L), c(19L), c(20L)),
  `acyl:20::2`              = list(c(2L, 20L), c(3L, 20L), c(19L, 20L)),
  `acyl:20:9:1`             = list(c(2L), c(8L), c(11L), c(19L), c(20L)),
  `acyl:20:11:1`            = list(c(2L), c(10L), c(13L), c(19L), c(20L)),
  `acyl:20:13:1`            = list(c(2L), c(12L), c(15L), c(19L), c(20L)),
  `acyl:20:11,14:1`         = list(c(10L), c(13L), c(16L), c(19L), c(20L)),
  `acyl:20:11,14:2`         = list(c(5L, 6L), c(8L, 9L), c(10L, 16L), c(17L, 18L)),
  `acyl:20:11,14:3`         = list(c(5L, 6L, 16L), c(8L, 9L, 16L), c(10L, 13L, 16L), c(10L, 16L, 20L)),
  `acyl:20:11,14:4`         = list(c(5L, 6L, 8L, 9L), c(5L, 6L, 17L, 18L),
                                   c(8L, 9L, 17L, 18L), c(10L, 13L, 16L, 20L)),
  `acyl:20:8,11,14:1`       = list(c(5L), c(7L), c(10L), c(13L), c(16L), c(19L), c(20L)),
  `acyl:20:8,11,14:2`       = list(c(5L, 6L), c(7L, 16L), c(10L, 16L), c(16L, 20L), c(17L, 18L)),
  `acyl:20:8,11,14:3`       = list(c(5L, 6L, 16L), c(5L, 6L, 13L), c(5L, 6L, 20L),
                                   c(7L, 10L, 16L), c(7L, 13L, 16L), c(7L, 16L, 20L)),
  `acyl:20:8,11,14:4`       = list(c(5L, 6L, 13L, 16L), c(5L, 6L, 16L, 20L), c(5L, 6L, 17L, 18L),
                                   c(5L, 6L, 19L, 20L), c(7L, 10L, 13L, 16L), c(7L, 10L, 16L, 20L)),
  `acyl:20:11,14,17:1`      = list(c(10L), c(13L), c(16L), c(19L), c(20L)),
  `acyl:20:11,14,17:2`      = list(c(10L, 16L), c(10L, 19L), c(13L, 19L), c(5L, 6L), c(8L, 9L)),
  `acyl:20:11,14,17:3`      = list(c(10L, 13L, 19L), c(10L, 16L, 19L), c(8L, 9L, 19L)),
  `acyl:20:11,14,17:4`      = list(c(10L, 13L, 16L, 19L), c(5L, 6L, 8L, 9L), c(8L, 9L, 16L, 19L)),
  `acyl:20:8,11,14,17:1`    = list(c(7L), c(10L), c(13L), c(16L), c(19L), c(20L)),
  `acyl:20:8,11,14,17:2`    = list(c(5L, 6L), c(7L, 16L), c(7L, 19L), c(10L, 19L)),
  `acyl:20:8,11,14,17:3`    = list(c(5L, 6L, 19L), c(7L, 13L, 19L), c(10L, 16L, 19L)),
  `acyl:20:8,11,14,17:4`    = list(c(5L, 6L, 16L, 19L), c(7L, 10L, 16L, 19L), c(7L, 13L, 16L, 19L)),
  `acyl:20:5,8,11,14:1`     = list(c(16L), c(17L), c(18L), c(19L), c(20L), c(4L), c(7L), c(10L), c(13L)),
  `acyl:20:5,8,11,14:2`     = list(c(17L, 18L), c(4L, 16L), c(7L, 16L), c(10L, 16L), c(16L, 20L), c(19L, 20L)),
  `acyl:20:5,8,11,14:3`     = list(c(4L, 10L, 16L), c(7L, 10L, 16L), c(4L, 16L, 20L),
                                   c(10L, 16L, 20L), c(4L, 17L, 18L), c(16L, 19L, 20L)),
  `acyl:20:5,8,11,14:4`     = list(c(4L, 7L, 10L, 16L), c(4L, 10L, 13L, 16L), c(4L, 10L, 16L, 20L),
                                   c(7L, 10L, 13L, 16L), c(4L, 13L, 17L, 18L), c(7L, 16L, 19L, 20L)),
  `acyl:20:6,8,11,14:1`     = list(c(5L)),                                             # 5-HETE (mammals & moss/algae)
  `acyl:20:5,8,10,14:1`     = list(c(12L)),                                            # 12-HETE
  `acyl:20:5,8,11,13:1`     = list(c(15L)),                                            # 15-HETE
  `acyl:20:5,8,11,14,17:1`  = list(c(4L), c(7L), c(10L), c(13L), c(16L), c(19L), c(20L)),
  `acyl:20:5,8,11,14,17:2`  = list(c(4L, 16L), c(7L, 16L), c(10L, 19L), c(16L, 19L), c(19L, 20L)),
  `acyl:20:5,8,11,14,17:3`  = list(c(4L, 10L, 16L), c(4L, 13L, 19L), c(7L, 13L, 19L), c(10L, 16L, 19L)),
  `acyl:20:5,8,11,14,17:4`  = list(c(4L, 10L, 16L, 19L), c(4L, 10L, 16L, 20L),
                                   c(7L, 10L, 16L, 19L), c(7L, 13L, 16L, 19L)),
  
  `acyl:22::1`              = list(c(2L), c(3L), c(21L), c(22L)),
  `acyl:22::2`              = list(c(2L, 22L), c(2L, 21L), c(21L, 22L)),
  `acyl:22:11:1`            = list(c(2L), c(10L), c(13L), c(21L), c(22L)),
  `acyl:22:13:1`            = list(c(2L), c(12L), c(15L), c(21L), c(22L)),
  `acyl:22:13:2`            = list(c(2L, 22L), c(12L, 15L), c(15L, 22L)),
  `acyl:22:15:1`            = list(c(2L), c(14L), c(17L), c(21L), c(22L)),
  `acyl:22:13,16:1`         = list(c(12L), c(15L), c(18L), c(21L), c(22L)),
  `acyl:22:13,16:2`         = list(c(12L, 18L), c(15L, 18L), c(19L, 20L), c(18L, 22L)),
  `acyl:22:10,13,16:1`      = list(c(9L), c(12L), c(15L), c(18L), c(21L), c(22L)),
  `acyl:22:13,16,19:1`      = list(c(12L), c(15L), c(18L), c(21L), c(22L)),
  `acyl:22:13,16,19:2`      = list(c(12L, 18L), c(12L, 21L), c(15L, 21L)),
  `acyl:22:7,10,13,16:1`    = list(c(6L), c(9L), c(12L), c(15L), c(18L), c(21L), c(22L)),
  `acyl:22:7,10,13,16:2`    = list(c(6L, 18L), c(9L, 18L), c(12L, 18L), c(19L, 20L), c(18L, 22L)),
  `acyl:22:7,10,13,16:3`    = list(c(6L, 12L, 18L), c(6L, 15L, 18L), c(6L, 18L, 22L), c(9L, 15L, 18L)),
  `acyl:22:7,10,13,16:4`    = list(c(6L, 9L, 12L, 18L), c(6L, 12L, 15L, 18L),
                                   c(6L, 12L, 18L, 22L), c(6L, 15L, 19L, 20L)),
  `acyl:22:10,13,16,19:1`   = list(c(9L), c(12L), c(15L), c(18L), c(21L), c(22L)),
  `acyl:22:10,13,16,19:2`   = list(c(9L, 18L), c(9L, 21L), c(12L, 21L), c(7L, 8L)),
  `acyl:22:10,13,16,19:3`   = list(c(9L, 15L, 21L), c(12L, 18L, 21L), c(7L, 8L, 21L)),
  `acyl:22:10,13,16,19:4`   = list(c(9L, 12L, 18L, 21L), c(9L, 15L, 18L, 21L), c(7L, 8L, 15L, 21L)),
  `acyl:22:4,7,10,13,16:1`  = list(c(3L), c(6L), c(9L), c(12L), c(15L), c(18L), c(21L), c(22L)),
  `acyl:22:4,7,10,13,16:2`  = list(c(6L, 18L), c(9L, 18L), c(19L, 20L), c(18L, 22L)),
  `acyl:22:4,7,10,13,16:3`  = list(c(3L, 9L, 18L), c(6L, 12L, 18L), c(6L, 15L, 18L), c(9L, 15L, 18L)),
  `acyl:22:4,7,10,13,16:4`  = list(c(3L, 9L, 15L, 18L), c(6L, 9L, 12L, 18L),
                                   c(6L, 12L, 15L, 18L), c(6L, 12L, 18L, 22L)),
  `acyl:22:7,10,13,16,19:1` = list(c(6L), c(9L), c(12L), c(15L), c(18L), c(21L), c(22L)),
  `acyl:22:7,10,13,16,19:2` = list(c(6L, 18L), c(9L, 21L), c(12L, 21L), c(6L, 21L)),
  `acyl:22:7,10,13,16,19:3` = list(c(6L, 12L, 18L), c(6L, 15L, 21L), c(9L, 15L, 21L), c(12L, 18L, 21L)),
  `acyl:22:7,10,13,16,19:4` = list(c(6L, 12L, 18L, 21L), c(6L, 12L, 18L, 22L),
                                   c(6L, 15L, 18L, 21L), c(9L, 12L, 18L, 21L)),
  `acyl:22:4,7,10,13,16,19:1` = list(c(3L), c(6L), c(9L), c(12L), c(15L), c(18L), c(21L), c(22L)),
  `acyl:22:4,7,10,13,16,19:2` = list(c(6L, 18L), c(9L, 21L), c(12L, 21L), c(15L, 21L), c(21L, 22L)),
  `acyl:22:4,7,10,13,16,19:3` = list(c(3L, 9L, 18L), c(6L, 12L, 18L), c(6L, 15L, 21L), c(9L, 15L, 21L)),
  `acyl:22:4,7,10,13,16,19:4` = list(c(3L, 9L, 15L, 21L), c(6L, 12L, 18L, 21L),
                                     c(6L, 12L, 18L, 22L), c(6L, 15L, 18L, 21L)),
  
  `acyl:24::1`              = list(c(2L), c(3L), c(23L), c(24L)),
  `acyl:24::2`              = list(c(2L, 24L), c(2L, 23L), c(3L, 24L)),
  `acyl:24:15:1`            = list(c(2L), c(14L), c(17L), c(23L), c(24L)),
  `acyl:24:15:2`            = list(c(2L, 24L), c(2L, 23L), c(14L, 17L), c(14L, 24L)),
  `acyl:26::1`              = list(c(2L), c(3L), c(25L), c(26L)),
  `acyl:26::2`              = list(c(2L, 26L), c(2L, 25L), c(3L, 26L)),
  
  # --- Shared Sphingoid Bases ---
  `sphingo:14::2`           = list(c(1L, 3L)),
  `sphingo:14:4:2`          = list(c(1L, 3L)),
  `sphingo:16::1`           = list(c(3L)),
  `sphingo:16:4:1`          = list(c(3L)),
  `sphingo:16::2`           = list(c(1L, 3L)),
  `sphingo:16:4:2`          = list(c(1L, 3L)),
  `sphingo:16::3`           = list(c(1L, 3L, 4L)),
  `sphingo:17::2`           = list(c(1L, 3L)),
  `sphingo:17:4:2`          = list(c(1L, 3L)),
  `sphingo:18::1`           = list(c(3L), c(1L)),
  `sphingo:18:4:1`          = list(c(3L)),
  `sphingo:18::2`           = list(c(1L, 3L)),
  `sphingo:18:4:2`          = list(c(1L, 3L)),
  `sphingo:18::3`           = list(c(1L, 3L, 4L)), # phytosphingosine, CID 122121
  `sphingo:19::2`           = list(c(1L, 3L)),
  `sphingo:19:4:2`          = list(c(1L, 3L)),
  `sphingo:20::2`           = list(c(1L, 3L)),
  `sphingo:20:4:2`          = list(c(1L, 3L)),
  `sphingo:20::3`           = list(c(1L, 3L, 4L)),
  `sphingo:22::2`           = list(c(1L, 3L)),
  `sphingo:22:4:2`          = list(c(1L, 3L)),
  `sphingo:22::3`           = list(c(1L, 3L, 4L)),
  `sphingo:24::2`           = list(c(1L, 3L)),
  `sphingo:24:4:2`          = list(c(1L, 3L)),
  `sphingo:24::3`           = list(c(1L, 3L, 4L))
)

# ==============================================================================
# 2. Mammalian-Specific Hydroxyls (Sapienic, Mead, LTs/LXs/SPMs, Elovanoids, Cer[H])
# ==============================================================================
.lipid_curated_hydroxyls_mammalian_only <- list(
  `acyl:15:6:1`             = list(c(2L), c(5L), c(8L), c(15L)),
  `acyl:15:10:1`            = list(c(2L), c(9L), c(12L), c(14L), c(15L)),
  `acyl:16:6:1`             = list(c(2L), c(5L), c(8L), c(15L), c(16L)),               # sapienic acid parent
  `acyl:16:6:2`             = list(c(5L, 8L), c(8L, 16L), c(15L, 16L)),
  `acyl:18:4:1`             = list(c(2L), c(3L), c(6L), c(17L), c(18L)),
  `acyl:18:6:1`             = list(c(2L), c(5L), c(8L), c(17L), c(18L)),
  `acyl:18:7:1`             = list(c(2L), c(6L), c(9L), c(17L), c(18L)),
  
  # Mead acid, DHETs, LTB4, Lipoxins, HEPEs, Resolvins, Maresins, Protectins
  `acyl:20:5,8:1`           = list(c(4L), c(7L), c(10L), c(19L), c(20L)),
  `acyl:20:5,8:2`           = list(c(11L, 12L), c(14L, 15L), c(4L, 10L)),
  `acyl:20:5,8:3`           = list(c(11L, 12L, 20L), c(14L, 15L, 20L), c(4L, 11L, 12L)),
  `acyl:20:5,8:4`           = list(c(11L, 12L, 14L, 15L), c(11L, 12L, 17L, 18L), c(14L, 15L, 17L, 18L)),
  `acyl:20:8,11:1`          = list(c(7L), c(10L), c(13L), c(19L), c(20L)),
  `acyl:20:8,11:2`          = list(c(5L, 6L), c(14L, 15L), c(7L, 13L)),
  `acyl:20:8,11:4`          = list(c(5L, 6L, 14L, 15L), c(5L, 6L, 17L, 18L)),
  `acyl:20:5,8,11:1`        = list(c(4L), c(7L), c(10L), c(13L), c(14L), c(15L), c(19L), c(20L)),
  `acyl:20:5,8,11:2`        = list(c(14L, 15L), c(4L, 13L), c(7L, 13L), c(13L, 20L)), # 14,15-DHET, CID 5283147
  `acyl:20:5,8,11:3`        = list(c(4L, 14L, 15L), c(7L, 14L, 15L), c(10L, 14L, 15L),
                                   c(14L, 15L, 20L), c(4L, 7L, 13L)),
  `acyl:20:5,8,11:4`        = list(c(4L, 7L, 14L, 15L), c(4L, 10L, 14L, 15L), c(7L, 10L, 14L, 15L),
                                   c(14L, 15L, 17L, 18L), c(14L, 15L, 19L, 20L), c(4L, 14L, 15L, 20L)),
  `acyl:20:5,11,14:2`       = list(c(8L, 9L)),                                         # 8,9-DHET, CID 5283144
  `acyl:20:5,11,14:3`       = list(c(8L, 9L, 16L), c(8L, 9L, 20L), c(4L, 8L, 9L)),
  `acyl:20:5,11,14:4`       = list(c(8L, 9L, 16L, 20L), c(8L, 9L, 17L, 18L), c(4L, 8L, 9L, 16L)),
  `acyl:20:5,8,14:2`        = list(c(11L, 12L)),                                       # 11,12-DHET, CID 5283146
  `acyl:20:5,8,14:3`        = list(c(11L, 12L, 16L), c(11L, 12L, 20L), c(4L, 11L, 12L)),
  `acyl:20:5,8,14:4`        = list(c(11L, 12L, 16L, 20L), c(11L, 12L, 17L, 18L), c(4L, 11L, 12L, 16L)),
  `acyl:20:9,11,14:1`       = list(c(8L)),                                             # 8-HETrE
  `acyl:20:8,11,13:1`       = list(c(15L)),                                            # 15-HETrE
  `acyl:20:9,11,13:2`       = list(c(8L, 15L)),                                        # 8,15-DiHETrE
  `acyl:20:5,9,11,14:1`     = list(c(8L)),                                             # 8-HETE
  `acyl:20:5,7,11,14:1`     = list(c(9L)),                                             # 9-HETE
  `acyl:20:5,8,12,14:1`     = list(c(11L)),                                            # 11-HETE
  `acyl:20:6,8,10,14:2`     = list(c(5L, 12L)),                                        # LTB4
  `acyl:20:6,8,10,14:3`     = list(c(5L, 12L, 20L), c(5L, 12L, 19L)),                  # First pattern is 20-OH-LTB4
  `acyl:20:6,8,11,13:2`     = list(c(5L, 15L)),                                        # 5,15-DiHETE
  `acyl:20:5,9,11,13:2`     = list(c(8L, 15L)),                                        # 8,15-DiHETE
  `acyl:20:7,9,11,13:3`     = list(c(5L, 6L, 15L)),                                    # lipoxin A4, CID 5280914
  `acyl:20:7,9,11,13:4`     = list(c(5L, 6L, 15L, 20L), c(5L, 6L, 15L, 19L)),          # 20-OH-LXA4
  `acyl:20:6,8,10,12:3`     = list(c(5L, 14L, 15L)),                                   # lipoxin B4
  `acyl:20:6,8,10,12:4`     = list(c(5L, 14L, 15L, 20L), c(5L, 14L, 15L, 19L)),        # 20-OH-LXB4
  `acyl:20:7,10,13,16:1`    = list(c(6L), c(9L), c(12L), c(15L), c(18L), c(19L), c(20L)),
  `acyl:20:7,10,13,16:2`    = list(c(6L, 18L), c(9L, 18L), c(12L, 18L), c(18L, 20L)),
  `acyl:20:7,10,13,16:3`    = list(c(6L, 12L, 18L), c(6L, 15L, 18L), c(9L, 15L, 18L)),
  `acyl:20:7,10,13,16:4`    = list(c(6L, 9L, 12L, 18L), c(6L, 12L, 15L, 18L), c(6L, 12L, 18L, 20L)),
  `acyl:20:6,8,11,14,17:1`  = list(c(5L)),                                             # 5-HEPE
  `acyl:20:5,8,10,14,17:1`  = list(c(12L)),                                            # 12-HEPE
  `acyl:20:5,8,11,13,17:1`  = list(c(15L)),                                            # 15-HEPE
  `acyl:20:5,8,11,14,16:1`  = list(c(18L)),                                            # 18-HEPE
  `acyl:20:5,8,11,17:2`     = list(c(14L, 15L)),                                       # 14,15-DiHETE (EPA)
  `acyl:20:5,8,11,17:3`     = list(c(4L, 14L, 15L), c(14L, 15L, 19L), c(14L, 15L, 20L)),
  `acyl:20:5,8,11,17:4`     = list(c(4L, 14L, 15L, 19L), c(7L, 14L, 15L, 19L), c(14L, 15L, 19L, 20L)),
  `acyl:20:6,8,11,14,16:2`  = list(c(5L, 18L)),                                        # RvE2
  `acyl:20:5,8,11,13,15:2`  = list(c(17L, 18L)),                                       # RvE3
  `acyl:20:6,8,10,14,16:3`  = list(c(5L, 12L, 18L)),                                   # RvE1
  `acyl:20:6,8,10,14,16:4`  = list(c(5L, 12L, 18L, 20L), c(5L, 12L, 18L, 19L)),        # 20-OH-RvE1
  
  `acyl:22:9:1`             = list(c(2L), c(8L), c(11L), c(21L), c(22L)),
  `acyl:22:7,10,13:1`       = list(c(6L), c(9L), c(12L), c(15L), c(21L), c(22L)),
  `acyl:22:5,7,10,13,16,19:1` = list(c(4L)),                                           # 4-HDHA
  `acyl:22:4,8,10,13,16,19:1` = list(c(7L)),                                           # 7-HDHA
  `acyl:22:4,7,11,13,16,19:1` = list(c(10L)),                                          # 10-HDHA
  `acyl:22:4,7,10,12,16,19:1` = list(c(14L)),                                          # 14-HDHA
  `acyl:22:4,7,10,13,15,19:1` = list(c(17L)),                                          # 17-HDHA
  `acyl:22:4,7,10,13,16,18:1` = list(c(20L)),                                          # 20-HDHA
  `acyl:22:4,7,10,13,19:2`    = list(c(16L, 17L)),                                     # 16,17-DiHDPA
  `acyl:22:4,7,10,13,19:3`    = list(c(6L, 16L, 17L), c(16L, 17L, 21L), c(16L, 17L, 22L)),
  `acyl:22:4,7,10,13,19:4`    = list(c(6L, 12L, 16L, 17L), c(6L, 16L, 17L, 22L), c(16L, 17L, 21L, 22L)),
  `acyl:22:4,7,11,13,15,19:2` = list(c(10L, 17L)),                                     # protectin D1 / PDX
  `acyl:22:4,7,11,13,15,19:3` = list(c(10L, 17L, 22L), c(10L, 17L, 21L)),              # 22-OH-PD1
  `acyl:22:4,8,10,13,15,19:2` = list(c(7L, 17L)),                                      # resolvin D5
  `acyl:22:4,8,10,12,16,19:2` = list(c(7L, 14L)),                                      # maresin 1, CID 60201795
  `acyl:22:4,8,10,12,16,19:3` = list(c(7L, 14L, 22L), c(7L, 14L, 21L)),                # 22-OH-MaR1
  `acyl:22:4,9,11,13,15,19:3` = list(c(7L, 8L, 17L)),                                  # resolvin D1, CID 44251266
  `acyl:22:4,9,11,13,15,19:4` = list(c(7L, 8L, 17L, 22L), c(7L, 8L, 17L, 21L)),        # 22-OH-RvD1
  `acyl:22:4,8,10,12,14,19:3` = list(c(7L, 16L, 17L)),                                 # resolvin D2, CID 11383310
  `acyl:22:4,8,10,12,14,19:4` = list(c(7L, 16L, 17L, 22L), c(7L, 16L, 17L, 21L)),      # 22-OH-RvD2
  # RvD3 and RvD4 structures: https://doi.org/10.1038/srep18972
  `acyl:22:5,7,9,13,15,19:3`  = list(c(4L, 11L, 17L)),                                 # resolvin D3
  `acyl:22:6,8,10,13,15,19:3` = list(c(4L, 5L, 17L)),                                  # resolvin D4
  
  `acyl:24:5,8,11,14:1`         = list(c(4L), c(7L), c(10L), c(13L), c(16L), c(23L), c(24L)),
  `acyl:24:5,8,11,14:2`         = list(c(4L, 16L), c(7L, 16L), c(10L, 16L), c(16L, 24L)),
  `acyl:24:5,8,11,14:3`         = list(c(4L, 10L, 16L), c(7L, 10L, 16L), c(4L, 16L, 24L), c(10L, 16L, 24L)),
  `acyl:24:5,8,11,14:4`         = list(c(4L, 7L, 10L, 16L), c(4L, 10L, 13L, 16L), c(4L, 10L, 16L, 24L), c(7L, 10L, 13L, 16L)),
  `acyl:26:5:1`                 = list(c(2L), c(4L), c(7L), c(25L), c(26L)),
  `acyl:26:5:2`                 = list(c(2L, 26L), c(4L, 7L), c(4L, 26L)),
  `acyl:32:14,17,20,23,25,29:1` = list(c(27L)),                                        # 27-OH-32:6 (ELV-N32 precursor)
  `acyl:32:14,17,21,23,25,29:2` = list(c(20L, 27L)),                                   # Elovanoid-N32
  `acyl:34:16,19,22,25,27,31:1` = list(c(29L)),                                        # 29-OH-34:6 (ELV-N34 precursor)
  `acyl:34:16,19,23,25,27,31:2` = list(c(22L, 29L)),                                   # Elovanoid-N34
  
  # Mammalian-specific sphingoid bases (Skin 6-OH Cer[H], 14Z-deoxysphingosine, d18:2(4,14))
  `sphingo:18:14:1`         = list(c(3L)),
  `sphingo:18:4,14:2`       = list(c(1L, 3L)),
  `sphingo:18:4:3`          = list(c(1L, 3L, 6L)),
  `sphingo:20:4:3`          = list(c(1L, 3L, 6L))
)

# ==============================================================================
# 3. Plant/Algal-Specific Hydroxyls (Cutin/Suberin, Chloroplast 16:3/16:4, Ricinoleic, Gymnosperm FAs, d/t18:1(8))
# ==============================================================================
.lipid_curated_hydroxyls_plant_only <- list(
  # Cutin / Suberin polyhydroxy & Chloroplast C16 oxylipins
  `acyl:16::1`              = list(c(2L), c(3L), c(9L), c(10L), c(15L), c(16L)),
  `acyl:16::2`              = list(c(2L, 16L), c(9L, 10L), c(9L, 16L), c(10L, 16L), c(15L, 16L)),
  `acyl:16::3`              = list(c(9L, 10L, 16L)),                                   # cutin triOH-16:0
  `acyl:16:7,10:1`          = list(c(6L), c(9L), c(12L), c(15L), c(16L)),
  `acyl:16:7,10:2`          = list(c(6L, 12L), c(9L, 12L), c(13L, 14L), c(12L, 16L)),
  `acyl:16:6,9,12:1`        = list(c(5L), c(8L), c(11L), c(14L), c(16L)),
  `acyl:16:6,9,12:2`        = list(c(5L, 14L), c(8L, 14L), c(11L, 14L)),
  `acyl:16:6,9,12:3`        = list(c(5L, 8L, 14L), c(5L, 11L, 14L), c(8L, 11L, 14L)),
  `acyl:16:7,10,13:1`       = list(c(6L), c(9L), c(12L), c(15L), c(16L)),              # roughanic (16:3 plant MGDG)
  `acyl:16:7,10,13:2`       = list(c(6L, 12L), c(6L, 15L), c(9L, 15L), c(12L, 15L)),
  `acyl:16:7,10,13:3`       = list(c(6L, 9L, 15L), c(6L, 12L, 15L), c(9L, 12L, 15L)),
  `acyl:16:7,10,13:4`       = list(c(6L, 9L, 12L, 15L), c(6L, 9L, 15L, 16L)),
  `acyl:16:7,9,13:1`        = list(c(11L)),                                            # 11-HHTE
  `acyl:16:7,10,12:1`       = list(c(14L)),                                            # 14-hydroxyhexadecatrienoic acid
  `acyl:16:8,10,13:1`       = list(c(7L)),                                             # 7-HHTE
  `acyl:16:4,7,10,13:1`     = list(c(3L), c(6L), c(9L), c(12L), c(15L), c(16L)),       # algal 16:4
  `acyl:16:4,7,10,13:2`     = list(c(3L, 12L), c(6L, 12L), c(6L, 15L), c(9L, 15L)),
  `acyl:16:4,7,10,13:3`     = list(c(3L, 9L, 15L), c(6L, 9L, 15L), c(6L, 12L, 15L)),
  `acyl:16:4,7,10,13:4`     = list(c(3L, 6L, 12L, 15L), c(6L, 9L, 12L, 15L)),
  
  # Plant Seed Oils, Suberin & Gymnosperm Delta-5 FAs
  `acyl:18::1`              = list(c(2L), c(3L), c(9L), c(10L), c(12L), c(17L), c(18L)),
  `acyl:18::2`              = list(c(2L, 18L), c(9L, 10L), c(12L, 13L), c(9L, 18L), c(10L, 18L)),
  `acyl:18::3`              = list(c(9L, 10L, 18L), c(9L, 10L, 12L), c(9L, 10L, 13L), c(9L, 12L, 13L)), # First pattern is phloionolic acid
  `acyl:18::4`              = list(c(9L, 10L, 12L, 13L), c(9L, 10L, 12L, 18L),
                                   c(9L, 10L, 13L, 18L), c(9L, 10L, 15L, 16L)),
  `acyl:18:6:1`             = list(c(2L), c(5L), c(8L), c(17L), c(18L)),               # petroselinic
  `acyl:18:6:2`             = list(c(5L, 8L), c(8L, 18L), c(9L, 10L)),
  `acyl:18:9:1`             = list(c(2L), c(8L), c(11L), c(12L), c(17L), c(18L)),      # 12-OH ricinoleic (overrides core)
  `acyl:18:9,15:1`          = list(c(12L)),                                            # densipolic, doi:10.1104/pp.113.3.933
  `acyl:18:5,9:1`           = list(c(4L), c(7L), c(8L), c(11L), c(18L)),               # taxoleic acid parent
  `acyl:18:5,9:2`           = list(c(4L, 11L), c(7L, 11L), c(11L, 18L)),
  `acyl:18:5,9,12:1`        = list(c(4L), c(7L), c(8L), c(11L), c(14L), c(18L)),       # pinolenic acid parent
  `acyl:18:5,9,12:2`        = list(c(4L, 14L), c(8L, 14L), c(11L, 14L)),
  `acyl:18:5,9,12:3`        = list(c(4L, 8L, 14L), c(4L, 11L, 14L), c(8L, 11L, 14L)),
  `acyl:18:5,9,12:4`        = list(c(4L, 8L, 11L, 14L), c(4L, 8L, 14L, 18L)),
  `acyl:18:9,12,14:1`       = list(c(16L), c(8L), c(11L)),                             # 16-HOTrE
  `acyl:18:9,11,13:1`       = list(c(8L), c(15L), c(17L), c(18L)),                     # eleostearic / punicic
  `acyl:18:9,11,13:2`       = list(c(8L, 15L), c(15L, 18L)),
  `acyl:18:8,10,12:1`       = list(c(7L), c(14L), c(18L)),                             # calendic
  `acyl:18:10,12,14:1`      = list(c(9L), c(16L), c(18L)),
  `acyl:18:5,9,12,15:1`     = list(c(4L), c(7L), c(8L), c(11L), c(14L), c(17L), c(18L)), # coniferonic acid parent
  `acyl:18:5,9,12,15:2`     = list(c(4L, 14L), c(4L, 17L), c(8L, 17L), c(11L, 17L)),
  `acyl:18:5,9,12,15:3`     = list(c(4L, 8L, 17L), c(4L, 11L, 17L), c(4L, 14L, 17L), c(8L, 14L, 17L)),
  `acyl:18:5,9,12,15:4`     = list(c(4L, 8L, 11L, 17L), c(4L, 8L, 14L, 17L), c(4L, 11L, 14L, 17L)),
  
  `acyl:20:5:1`             = list(c(2L), c(4L), c(7L), c(19L), c(20L)),
  `acyl:20:11:1`            = list(c(2L), c(10L), c(13L), c(14L), c(19L), c(20L)),     # 14-OH lesquerolic (overrides core)
  `acyl:20:11:2`            = list(c(10L, 13L), c(14L, 15L), c(14L, 20L)),
  `acyl:20:11,17:1`         = list(c(14L)),                                            # auricolic, LMFA01050431
  `acyl:20:5,11:1`          = list(c(4L), c(7L), c(10L), c(13L), c(20L)),              # keteleeronic acid parent
  `acyl:20:5,11:2`          = list(c(4L, 13L), c(7L, 10L), c(13L, 20L)),
  `acyl:20:5,11,14:1`       = list(c(4L), c(7L), c(10L), c(13L), c(16L), c(20L)),      # sciadonic acid parent
  `acyl:20:5,11,14:2`       = list(c(8L, 9L), c(4L, 16L), c(10L, 16L)),
  `acyl:20:5,11,14:3`       = list(c(8L, 9L, 16L), c(4L, 10L, 16L), c(4L, 16L, 20L)),
  `acyl:20:5,11,14:4`       = list(c(4L, 8L, 9L, 16L), c(4L, 10L, 16L, 20L)),
  `acyl:20:5,11,14,17:1`    = list(c(4L), c(7L), c(10L), c(13L), c(16L), c(19L), c(20L)), # juniperonic acid parent
  `acyl:20:5,11,14,17:2`    = list(c(4L, 16L), c(4L, 19L), c(10L, 19L)),
  `acyl:20:5,11,14,17:3`    = list(c(4L, 10L, 19L), c(4L, 13L, 19L), c(10L, 16L, 19L)),
  `acyl:20:5,11,14,17:4`    = list(c(4L, 10L, 16L, 19L), c(4L, 10L, 19L, 20L)),
  `acyl:22:5,13:1`          = list(c(2L), c(4L), c(7L), c(12L), c(15L), c(22L)),       # meadowfoam 22:2(5,13)
  
  # Plant/Fungal Sphingoid Bases (Delta-8 unsaturation & GIPCs)
  `sphingo:18:8:2`          = list(c(1L, 3L)),
  `sphingo:18:4,8:2`        = list(c(1L, 3L)),
  `sphingo:18:8:3`          = list(c(1L, 3L, 4L)),
  `sphingo:18::4`           = list(c(1L, 3L, 4L, 5L), c(1L, 3L, 4L, 18L)),
  `sphingo:20:8:3`          = list(c(1L, 3L, 4L)),
  `sphingo:22:8:3`          = list(c(1L, 3L, 4L)),
  `sphingo:24:8:3`          = list(c(1L, 3L, 4L))
)

# ==============================================================================
# 4. VLCFA hydroxyl hypotheses and pre-compiled dictionaries
# ==============================================================================
.build_hydroxyl_dict <- function(base_dict, bond_rules, max_carbon = 36L) {
  extra <- list()
  make_key <- function(carbon, bonds, count) {
    paste("acyl", carbon, paste(sort(bonds), collapse = ","), count, sep = ":")
  }
  
  for (carbon in seq_len(max(0L, max_carbon - 23L)) + 23L) {
    ends <- c(carbon - 1L, carbon)
    
    # A. Saturated VLCFAs (1-OH to 3-OH)
    extra[[make_key(carbon, integer(), 1L)]] <- list(2L, 3L, carbon - 1L, carbon)
    extra[[make_key(carbon, integer(), 2L)]] <- list(
      c(2L, carbon - 1L), c(2L, carbon), c(3L, carbon), c(carbon - 1L, carbon)
    )
    extra[[make_key(carbon, integer(), 3L)]] <- list(
      c(2L, carbon - 1L, carbon), c(3L, carbon - 1L, carbon)
    )
    
    # B. Monoenoic VLCFAs from the species-specific `bond_rules`
    db_all <- bond_rules[[as.character(carbon)]]
    mono_strs <- unique(db_all[!grepl(",", db_all)])
    for (ms in mono_strs) {
      bond <- as.integer(ms)
      if (is.na(bond) || bond <= 3L || bond >= carbon) next
      vinylic <- c(bond, bond + 1L)
      keep <- function(oh) {
        all(oh >= 2L & oh <= carbon) && !any(oh %in% vinylic) && !anyDuplicated(oh)
      }
      
      one <- Filter(keep, list(2L, 3L, bond - 1L, bond + 2L, carbon - 1L, carbon))
      two <- Filter(keep, list(
        c(2L, carbon - 1L), c(2L, carbon), c(3L, carbon),
        c(bond - 1L, bond + 2L), c(bond - 1L, carbon), c(bond + 2L, carbon)
      ))
      three <- Filter(keep, list(
        c(2L, bond - 1L, carbon), c(2L, carbon - 1L, carbon), c(bond - 1L, bond + 2L, carbon)
      ))
      
      if (length(one))   extra[[make_key(carbon, bond, 1L)]] <- unique(lapply(one, sort))
      if (length(two))   extra[[make_key(carbon, bond, 2L)]] <- unique(lapply(two, sort))
      if (length(three)) extra[[make_key(carbon, bond, 3L)]] <- unique(lapply(three, sort))
    }
    
    # C. Polyunsaturated VLCFAs (>= 2 DBs) from the species-specific `bond_rules`
    poly_strs <- unique(db_all[grepl(",", db_all)])
    for (ps in poly_strs) {
      bonds <- sort(as.integer(strsplit(ps, ",")[[1]]))
      if (anyNA(bonds) || any(bonds < 2L | bonds >= carbon) || anyDuplicated(bonds)) next
      vinylic <- unique(c(bonds, bonds + 1L))
      allylic <- sort(setdiff(unique(c(bonds - 1L, bonds + 2L)), c(1L, vinylic)))
      allylic <- allylic[allylic >= 2L & allylic <= carbon]
      omega_valid <- setdiff(ends, vinylic)
      
      sites_1 <- sort(unique(c(if (!(2L %in% vinylic)) 2L, allylic, omega_valid)))
      extra[[make_key(carbon, bonds, 1L)]] <- as.list(sites_1)
      
      anchors <- sort(unique(c(
        head(allylic, 2L),
        if (length(allylic) >= 3L) allylic[ceiling(length(allylic) / 2)],
        tail(allylic, 2L),
        tail(omega_valid, 1L)
      )))
      
      for (cnt in 2:4) {
        if (length(anchors) >= cnt) {
          combs <- combn(anchors, cnt, simplify = FALSE)
          combs <- Filter(function(x) {
            if (length(x) < 3L) return(TRUE)
            r <- rle(diff(x) == 1L)
            !any(r$values & r$lengths >= 2L)
          }, combs)
          if (length(combs)) extra[[make_key(carbon, bonds, cnt)]] <- combs
        }
      }
    }
  }
  
  # Explicit dictionary entries take precedence over the rule-generated hypotheses.
  extra <- extra[setdiff(names(extra), names(base_dict))]
  dict <- c(base_dict, extra)
  attr(dict, "generated_keys") <- as.character(names(extra))
  keys <- as.character(names(dict))
  attr(dict, "chain_keys") <- split(keys, sub(":[^:]*:[^:]*$", "", keys))
  dict
}

# Pre-compile Mammalian dictionary (C12-C36, default `.lipid_curated_hydroxyls`)
.lipid_curated_hydroxyls <- local({
  mam_base <- .lipid_curated_hydroxyls_core
  mam_base[names(.lipid_curated_hydroxyls_mammalian_only)] <- .lipid_curated_hydroxyls_mammalian_only
  .build_hydroxyl_dict(mam_base, .lipid_extra_acyl_bonds, max_carbon = 36L)
})

# Pre-compile Plant/Algal dictionary (C12-C32, `.lipid_curated_hydroxyls_plant`)
.lipid_curated_hydroxyls_plant <- local({
  plant_base <- .lipid_curated_hydroxyls_core
  plant_base[names(.lipid_curated_hydroxyls_plant_only)] <- .lipid_curated_hydroxyls_plant_only
  .build_hydroxyl_dict(plant_base, .lipid_extra_acyl_bonds_plant, max_carbon = 32L)
})

# # Complete OH patterns of documented & biochemically plausible oxidized acyl chains
# # and sphingoid bases, aligned with `.lipid_extra_acyl_bonds`.
# # Keys: chain_type:carbon:sorted_double_bonds:oh_count
# .lipid_curated_hydroxyls <- list(
#   # --- C14 to C17 Acyl Chains ---
#   `acyl:14::1`              = list(c(2L), c(3L), c(13L), c(14L)),
#   `acyl:14:9:1`             = list(c(2L), c(8L), c(11L), c(14L)),
#   `acyl:14:9:2`             = list(c(8L, 11L), c(13L, 14L)),
#   `acyl:15::1`              = list(c(2L), c(3L), c(14L), c(15L)),
#   `acyl:15:9:1`             = list(c(2L), c(8L), c(11L), c(15L)),
#   `acyl:15:10:1`            = list(c(2L), c(9L), c(12L), c(15L)),
#   `acyl:16::1`              = list(c(2L), c(3L), c(15L), c(16L)),
#   `acyl:16::2`              = list(c(9L, 10L), c(10L, 16L), c(15L, 16L)),
#   `acyl:16:7:1`             = list(c(2L), c(6L), c(9L), c(15L), c(16L)),
#   `acyl:16:9:1`             = list(c(2L), c(8L), c(11L), c(15L), c(16L)),
#   `acyl:16:9:2`             = list(c(8L, 11L), c(11L, 16L)),
#   `acyl:17::1`              = list(c(2L), c(3L), c(16L), c(17L)),
#   `acyl:17:9:1`             = list(c(2L), c(8L), c(11L), c(17L)),
#   `acyl:17:10:1`            = list(c(2L), c(9L), c(12L), c(17L)),
#   `acyl:17:9,12:1`          = list(c(8L), c(11L), c(14L), c(17L)),
#   `acyl:17:9,12:2`          = list(c(8L, 14L), c(11L, 14L)),
# 
#   # --- C18 Acyl Chains (1-OH to 4-OH) ---
#   `acyl:18::1`              = list(c(2L), c(3L), c(9L), c(10L), c(12L), c(17L), c(18L)),
#   `acyl:18::2`              = list(c(9L, 10L), c(12L, 13L), c(9L, 18L), c(10L, 18L)),
#   `acyl:18::3`              = list(c(9L, 10L, 18L), c(9L, 10L, 12L), c(9L, 10L, 13L)),
#   `acyl:18::4`              = list(c(9L, 10L, 12L, 13L), c(9L, 10L, 12L, 18L), c(9L, 10L, 13L, 18L)), # double diol / omega-OH
#   `acyl:18:6:1`             = list(c(2L), c(5L), c(8L), c(18L)),
#   `acyl:18:9:1`             = list(c(2L), c(8L), c(11L), c(12L), c(17L), c(18L)), # 12-OH ricinoleic
#   `acyl:18:9:2`             = list(c(12L, 13L), c(8L, 11L), c(12L, 18L)),          # 12,13-DiHOME, CID 10236635
#   `acyl:18:9:3`             = list(c(12L, 13L, 15L), c(12L, 13L, 16L), c(12L, 13L, 18L)),
#   `acyl:18:9:4`             = list(c(12L, 13L, 15L, 16L), c(11L, 12L, 15L, 16L), c(12L, 13L, 17L, 18L)),
#   `acyl:18:10:3`            = list(c(9L, 12L, 13L)),                               # 9,12,13-TriHOME
#   `acyl:18:10:4`            = list(c(9L, 12L, 13L, 18L), c(9L, 12L, 13L, 17L)),
#   `acyl:18:11:1`            = list(c(2L), c(10L), c(13L), c(18L)),
#   `acyl:18:11:3`            = list(c(9L, 10L, 13L)),                               # 9,10,13-TriHOME
#   `acyl:18:11:4`            = list(c(9L, 10L, 13L, 18L), c(9L, 10L, 13L, 17L)),
#   `acyl:18:12:2`            = list(c(9L, 10L)),                                    # 9,10-DiHOME, CID 9966640
#   `acyl:18:12:3`            = list(c(9L, 10L, 15L), c(9L, 10L, 16L), c(9L, 10L, 18L)),
#   `acyl:18:12:4`            = list(c(9L, 10L, 15L, 16L), c(9L, 10L, 17L, 18L)),
#   `acyl:18:9,11:1`          = list(c(13L), c(8L), c(18L)),                         # 13-HODE, CID 5282947
#   `acyl:18:10,12:1`         = list(c(9L), c(14L), c(18L)),                         # 9-HODE, CID 5282944
#   `acyl:18:9,12:1`          = list(c(8L), c(11L), c(14L), c(17L), c(18L)),         # LA allylic / omega
#   `acyl:18:9,12:2`          = list(c(15L, 16L), c(8L, 14L), c(11L, 14L), c(14L, 18L)), # 15,16-DiHODE
#   `acyl:18:9,12:3`          = list(c(8L, 11L, 14L), c(8L, 14L, 18L), c(11L, 14L, 18L), c(14L, 15L, 16L)),
#   `acyl:18:9,12:4`          = list(c(8L, 11L, 14L, 18L), c(8L, 11L, 15L, 16L), c(8L, 14L, 15L, 16L)),
#   `acyl:18:6,9,12:1`        = list(c(5L), c(8L), c(11L), c(14L), c(18L)),          # GLA
#   `acyl:18:6,9,12:2`        = list(c(5L, 14L), c(8L, 14L), c(11L, 14L), c(15L, 16L)),
#   `acyl:18:6,9,12:3`        = list(c(5L, 8L, 14L), c(5L, 11L, 14L), c(8L, 11L, 14L), c(5L, 14L, 18L)),
#   `acyl:18:6,9,12:4`        = list(c(5L, 8L, 11L, 14L), c(5L, 8L, 14L, 18L), c(5L, 11L, 14L, 18L)),
#   `acyl:18:9,12,15:1`       = list(c(8L), c(11L), c(14L), c(17L), c(18L)),         # ALA
#   `acyl:18:9,12,15:2`       = list(c(8L, 14L), c(8L, 17L), c(11L, 14L), c(11L, 17L), c(14L, 17L)),
#   `acyl:18:9,12,15:3`       = list(c(8L, 11L, 14L), c(8L, 11L, 17L), c(8L, 14L, 17L), c(11L, 14L, 17L)),
#   `acyl:18:9,12,15:4`       = list(c(8L, 11L, 14L, 17L), c(8L, 11L, 14L, 18L), c(8L, 14L, 17L, 18L)),
#   `acyl:18:6,9,12,15:1`     = list(c(5L), c(8L), c(11L), c(14L), c(17L), c(18L)),  # SDA
#   `acyl:18:6,9,12,15:2`     = list(c(5L, 14L), c(5L, 17L), c(8L, 14L), c(11L, 17L)),
#   `acyl:18:6,9,12,15:3`     = list(c(5L, 8L, 14L), c(5L, 11L, 17L), c(5L, 14L, 17L), c(8L, 14L, 17L)),
#   `acyl:18:6,9,12,15:4`     = list(c(5L, 8L, 11L, 14L), c(5L, 8L, 14L, 17L), c(5L, 11L, 14L, 17L), c(8L, 11L, 14L, 17L)),
# 
#   # --- C20 Acyl Chains (1-OH to 4-OH, including DGLA/Mead/AA/EPA) ---
#   `acyl:20::1`              = list(c(2L), c(3L), c(19L), c(20L)),
#   `acyl:20:11:1`            = list(c(2L), c(10L), c(13L), c(14L), c(20L)),
#   `acyl:20:11,14:1`         = list(c(10L), c(13L), c(16L), c(19L), c(20L)),
#   `acyl:20:11,14:2`         = list(c(5L, 6L), c(8L, 9L), c(10L, 16L), c(17L, 18L)),
#   `acyl:20:11,14:3`         = list(c(5L, 6L, 16L), c(8L, 9L, 16L), c(10L, 13L, 16L), c(10L, 16L, 20L)),
#   `acyl:20:11,14:4`         = list(c(5L, 6L, 8L, 9L), c(5L, 6L, 17L, 18L), c(8L, 9L, 17L, 18L), c(10L, 13L, 16L, 20L)),
#   `acyl:20:5,8:2`           = list(c(11L, 12L), c(14L, 15L)),
#   `acyl:20:5,8:4`           = list(c(11L, 12L, 14L, 15L), c(11L, 12L, 17L, 18L), c(14L, 15L, 17L, 18L)),
#   `acyl:20:5,8,11:1`        = list(c(4L), c(7L), c(10L), c(13L), c(14L), c(15L), c(19L), c(20L)),
#   `acyl:20:5,8,11:2`        = list(c(14L, 15L), c(4L, 13L), c(7L, 13L), c(13L, 20L)), # 14,15-DHET, CID 5283147
#   `acyl:20:5,8,11:3`        = list(c(4L, 14L, 15L), c(7L, 14L, 15L), c(10L, 14L, 15L), c(14L, 15L, 20L), c(4L, 7L, 13L)),
#   `acyl:20:5,8,11:4`        = list(c(4L, 7L, 14L, 15L), c(4L, 10L, 14L, 15L), c(7L, 10L, 14L, 15L),
#                                    c(14L, 15L, 17L, 18L), c(14L, 15L, 19L, 20L), c(4L, 14L, 15L, 20L)),
#   `acyl:20:8,11,14:1`       = list(c(5L), c(7L), c(10L), c(13L), c(16L), c(19L), c(20L)),
#   `acyl:20:8,11,14:2`       = list(c(5L, 6L), c(7L, 16L), c(10L, 16L), c(16L, 20L)),  # 5,6-DHET, CID 5283142
#   `acyl:20:8,11,14:3`       = list(c(5L, 6L, 16L), c(5L, 6L, 13L), c(5L, 6L, 20L), c(7L, 10L, 16L), c(7L, 13L, 16L)),
#   `acyl:20:8,11,14:4`       = list(c(5L, 6L, 13L, 16L), c(5L, 6L, 16L, 20L), c(5L, 6L, 17L, 18L),
#                                    c(5L, 6L, 19L, 20L), c(7L, 10L, 13L, 16L), c(7L, 10L, 16L, 20L)),
#   `acyl:20:5,11,14:2`       = list(c(8L, 9L)),                                        # 8,9-DHET, CID 5283144
#   `acyl:20:5,11,14:3`       = list(c(8L, 9L, 16L), c(8L, 9L, 20L), c(4L, 8L, 9L)),
#   `acyl:20:5,11,14:4`       = list(c(8L, 9L, 16L, 20L), c(8L, 9L, 17L, 18L), c(4L, 8L, 9L, 16L)),
#   `acyl:20:5,8,14:2`        = list(c(11L, 12L)),                                      # 11,12-DHET, CID 5283146
#   `acyl:20:5,8,14:3`        = list(c(11L, 12L, 16L), c(11L, 12L, 20L), c(4L, 11L, 12L)),
#   `acyl:20:5,8,14:4`        = list(c(11L, 12L, 16L, 20L), c(11L, 12L, 17L, 18L), c(4L, 11L, 12L, 16L)),
#   `acyl:20:6,8,11,14:1`     = list(c(5L)),                                            # 5-HETE, CID 5280733
#   `acyl:20:5,8,10,14:1`     = list(c(12L)),                                           # 12-HETE, CID 13786989
#   `acyl:20:5,8,11,13:1`     = list(c(15L)),                                           # 15-HETE, CID 9966861
#   `acyl:20:5,8,11,14:1`     = list(c(16L), c(17L), c(18L), c(19L), c(20L), c(4L), c(7L), c(10L), c(13L)),
#   `acyl:20:5,8,11,14:2`     = list(c(17L, 18L), c(4L, 16L), c(7L, 16L), c(10L, 16L), c(16L, 20L)),
#   `acyl:20:5,8,11,14:3`     = list(c(4L, 10L, 16L), c(7L, 10L, 16L), c(4L, 16L, 20L), c(10L, 16L, 20L), c(4L, 17L, 18L)),
#   `acyl:20:5,8,11,14:4`     = list(c(4L, 7L, 10L, 16L), c(4L, 10L, 13L, 16L), c(4L, 10L, 16L, 20L),
#                                    c(7L, 10L, 13L, 16L), c(4L, 13L, 17L, 18L), c(7L, 16L, 19L, 20L)),
#   `acyl:20:7,9,11,13:3`     = list(c(5L, 6L, 15L)),                                   # lipoxin A4, CID 5280914
#   `acyl:20:7,9,11,13:4`     = list(c(5L, 6L, 15L, 20L), c(5L, 6L, 15L, 19L)),         # 20-OH-LXA4 / 19-OH-LXA4
#   `acyl:20:6,8,10,12:3`     = list(c(5L, 14L, 15L)),                                  # lipoxin B4
#   `acyl:20:6,8,10,12:4`     = list(c(5L, 14L, 15L, 20L), c(5L, 14L, 15L, 19L)),       # 20-OH-LXB4
#   `acyl:20:7,10,13,16:1`    = list(c(6L), c(9L), c(12L), c(15L), c(18L), c(20L)),
#   `acyl:20:7,10,13,16:3`    = list(c(6L, 12L, 18L), c(6L, 15L, 18L), c(9L, 15L, 18L)),
#   `acyl:20:7,10,13,16:4`    = list(c(6L, 9L, 12L, 18L), c(6L, 12L, 15L, 18L), c(6L, 12L, 18L, 20L)),
#   `acyl:20:5,8,11,14,17:1`  = list(c(4L), c(7L), c(10L), c(13L), c(16L), c(19L), c(20L)),
#   `acyl:20:5,8,11,14,17:3`  = list(c(4L, 10L, 16L), c(4L, 13L, 19L), c(7L, 13L, 19L), c(10L, 16L, 19L)),
#   `acyl:20:5,8,11,14,17:4`  = list(c(4L, 10L, 16L, 19L), c(4L, 10L, 16L, 20L), c(7L, 10L, 16L, 19L), c(7L, 13L, 16L, 19L)),
#   `acyl:20:6,8,10,14,16:3`  = list(c(5L, 12L, 18L)),                                  # resolvin E1
#   `acyl:20:6,8,10,14,16:4`  = list(c(5L, 12L, 18L, 20L), c(5L, 12L, 18L, 19L)),       # 20-OH-RvE1
# 
#   # --- C22 Acyl Chains (1-OH to 4-OH, including AdA/DPA/DHA/SPMs) ---
#   `acyl:22::1`              = list(c(2L), c(21L), c(22L)),
#   `acyl:22:13:1`            = list(c(2L), c(12L), c(15L), c(21L), c(22L)),
#   `acyl:22:13,16:1`         = list(c(12L), c(15L), c(18L), c(21L), c(22L)),
#   `acyl:22:13,16:2`         = list(c(12L, 18L), c(15L, 18L), c(19L, 20L)),
#   `acyl:22:7,10,13,16:1`    = list(c(6L), c(9L), c(12L), c(15L), c(18L), c(21L), c(22L)), # AdA
#   `acyl:22:7,10,13,16:3`    = list(c(6L, 12L, 18L), c(6L, 15L, 18L), c(6L, 18L, 22L), c(9L, 15L, 18L)),
#   `acyl:22:7,10,13,16:4`    = list(c(6L, 9L, 12L, 18L), c(6L, 12L, 15L, 18L), c(6L, 12L, 18L, 22L), c(6L, 15L, 19L, 20L)),
#   `acyl:22:4,7,10,13,16:3`  = list(c(3L, 9L, 18L), c(6L, 12L, 18L), c(6L, 15L, 18L), c(9L, 15L, 18L)),
#   `acyl:22:4,7,10,13,16:4`  = list(c(3L, 9L, 15L, 18L), c(6L, 9L, 12L, 18L), c(6L, 12L, 15L, 18L), c(6L, 12L, 18L, 22L)),
#   `acyl:22:7,10,13,16,19:3` = list(c(6L, 12L, 18L), c(6L, 15L, 21L), c(9L, 15L, 21L), c(12L, 18L, 21L)), # n-3 DPA
#   `acyl:22:7,10,13,16,19:4` = list(c(6L, 12L, 18L, 21L), c(6L, 12L, 18L, 22L), c(6L, 15L, 18L, 21L), c(9L, 12L, 18L, 21L)),
#   `acyl:22:4,7,10,13,16,19:1` = list(c(3L), c(6L), c(9L), c(12L), c(15L), c(18L), c(21L), c(22L)), # DHA
#   `acyl:22:4,7,10,13,16,19:3` = list(c(3L, 9L, 18L), c(6L, 12L, 18L), c(6L, 15L, 21L), c(9L, 15L, 21L)),
#   `acyl:22:4,7,10,13,16,19:4` = list(c(3L, 9L, 15L, 21L), c(6L, 12L, 18L, 21L), c(6L, 12L, 18L, 22L), c(6L, 15L, 18L, 21L)),
#   `acyl:22:4,8,10,12,16,19:2` = list(c(7L, 14L)),                                     # maresin 1, CID 60201795
#   `acyl:22:4,9,11,13,15,19:3` = list(c(7L, 8L, 17L)),                                 # resolvin D1, CID 44251266
#   `acyl:22:4,9,11,13,15,19:4` = list(c(7L, 8L, 17L, 22L), c(7L, 8L, 17L, 21L)),       # 22-OH-RvD1
#   `acyl:22:4,8,10,12,14,19:3` = list(c(7L, 16L, 17L)),                                # resolvin D2, CID 11383310
#   `acyl:22:4,8,10,12,14,19:4` = list(c(7L, 16L, 17L, 22L), c(7L, 16L, 17L, 21L)),     # 22-OH-RvD2
# 
#   # --- C24 to C26 Very Long-Chain Acyl Chains (1-OH to 4-OH) ---
#   `acyl:24::1`              = list(c(2L), c(23L), c(24L)),
#   `acyl:24::2`              = list(c(2L, 24L), c(2L, 23L)),
#   `acyl:24:15:1`            = list(c(2L), c(14L), c(17L), c(23L), c(24L)),
#   `acyl:24:15:2`            = list(c(2L, 24L), c(14L, 17L), c(14L, 24L)),
#   `acyl:24:5,8,11,14:1`     = list(c(4L), c(7L), c(10L), c(13L), c(16L), c(23L), c(24L)),
#   `acyl:24:5,8,11,14:2`     = list(c(4L, 16L), c(7L, 16L), c(10L, 16L), c(16L, 24L)),
#   `acyl:24:5,8,11,14:3`     = list(c(4L, 10L, 16L), c(7L, 10L, 16L), c(4L, 16L, 24L), c(10L, 16L, 24L)),
#   `acyl:24:5,8,11,14:4`     = list(c(4L, 7L, 10L, 16L), c(4L, 10L, 13L, 16L), c(4L, 10L, 16L, 24L), c(7L, 10L, 13L, 16L)),
#   `acyl:26::1`              = list(c(2L), c(25L), c(26L)),
#   `acyl:26::2`              = list(c(2L, 26L), c(2L, 25L)),
#   `acyl:26:5:1`             = list(c(2L), c(4L), c(7L), c(25L), c(26L)),
#   `acyl:26:5:2`             = list(c(2L, 26L), c(4L, 7L), c(4L, 26L)),
#   `acyl:26:5,9:1`           = list(c(2L), c(4L), c(7L), c(8L), c(11L), c(25L), c(26L)),
#   `acyl:26:5,9:2`           = list(c(4L, 11L), c(7L, 11L), c(4L, 26L), c(11L, 26L)),
#   `acyl:26:5,9:3`           = list(c(4L, 7L, 11L), c(4L, 11L, 26L), c(7L, 11L, 26L)),
#   `acyl:26:5,9:4`           = list(c(4L, 7L, 11L, 26L), c(2L, 4L, 11L, 26L), c(4L, 8L, 11L, 26L)),
# 
#   # --- Sphingoid Bases ---
#   `sphingo:16::2`           = list(c(1L, 3L)),
#   `sphingo:16:4:2`          = list(c(1L, 3L)),
#   `sphingo:18::1`           = list(c(3L)),
#   `sphingo:18:4:1`          = list(c(3L)),
#   `sphingo:18::2`           = list(c(1L, 3L)),
#   `sphingo:18:4:2`          = list(c(1L, 3L)),
#   `sphingo:18:4,14:2`       = list(c(1L, 3L)),
#   `sphingo:18::3`           = list(c(1L, 3L, 4L)), # phytosphingosine, CID 122121
#   `sphingo:18:4:3`          = list(c(1L, 3L, 6L)), # 6-hydroxysphingosine
#   `sphingo:18:8:3`          = list(c(1L, 3L, 4L)), # t18:1 4-hydroxysphingenine
#   `sphingo:20::2`           = list(c(1L, 3L)),
#   `sphingo:20:4:2`          = list(c(1L, 3L)),
#   `sphingo:20::3`           = list(c(1L, 3L, 4L))
# )
# 
# # Very long chains (> C26): saturated and omega-9/omega-7 monoenoic chains with
# # 2-OH (FA2H), 3-OH (elongation intermediates) and omega/(omega-1)-OH (CYP4F;
# # omega-hydroxy acyl chains of acylceramides). These are generic priors, not
# # structure-specific evidence; polyunsaturated VLC chains are not covered.
# .lipid_curated_hydroxyls <- local({
#   extra <- list()
#   for (carbon in 27:36) {
#     ends <- c(carbon, carbon - 1L)
#     key <- function(bonds, count) {
#       paste("acyl", carbon, paste(bonds, collapse = ","), count, sep = ":")
#     }
#     extra[[key(integer(), 1L)]] <- c(list(2L, 3L), as.list(ends))
#     extra[[key(integer(), 2L)]] <- list(c(2L, carbon), c(2L, carbon - 1L),
#                                         c(3L, carbon))
#     for (bond in c(carbon - 9L, carbon - 7L)) {
#       keep <- function(oh) !any(oh %in% c(bond, bond + 1L))
#       one <- Filter(keep, c(list(2L, 3L), as.list(ends)))
#       two <- Filter(keep, list(c(2L, carbon), c(2L, carbon - 1L), c(3L, carbon)))
#       extra[[key(bond, 1L)]] <- one
#       extra[[key(bond, 2L)]] <- two
#     }
#   }
#   extra <- extra[setdiff(names(extra), names(.lipid_curated_hydroxyls))]
#   c(.lipid_curated_hydroxyls, extra)
# })
# 
# .lipid_curated_oxidation <- function(carbon, count, positions, chain_type, bonds) {
#   key <- paste(chain_type, carbon, paste(sort(bonds), collapse = ","), count, sep = ":")
#   entries <- .lipid_curated_hydroxyls[[key]]
#   entries <- Filter(function(oxygen) all(positions %in% oxygen), entries)
#   if (length(entries)) entries else list(NULL)
# }

.lipid_omega_bond_series <- function(carbon, positions, undecided, required = positions) {
  bonds <- unique(c(positions, if (undecided > 0L) carbon - 3L * seq.int(0L, undecided - 1L)))
  head <- carbon - undecided * 3L
  tail <- carbon
  result <- list()
  if (head == tail) {
    if (all(required %in% bonds)) result[[1L]] <- sort(bonds)
    return(result)
  }
  while (head > 3L) {
    if (!head %in% bonds) {
      bonds <- c(bonds[bonds != tail], head)
      if (all(required %in% bonds)) result[[length(result) + 1L]] <- sort(bonds)
      tail <- tail - 3L
      if (tail %in% required) break
    }
    head <- head - 3L
  }
  result
}

.lipid_sphingo_bonds <- function(carbon, positions, undecided) {
  # Plant SLD adds Δ8 (doi:10.1111/j.1365-313X.2011.04829.x).
  # Mammalian FADS3 adds Δ14 (doi:10.1074/jbc.AC119.011883).
  targets <- if (.lipid_uses_plant_rules()) c(4L, 8L) else c(4L, 14L)
  available <- targets[targets < carbon & !targets %in% positions]
  if (undecided > length(available)) return(list())
  additions <- utils::combn(seq_along(available), undecided, simplify = FALSE)
  lapply(additions, function(indices) sort(c(positions, available[indices])))
}

.lipid_enumerate_double_bonds <- function(carbon, count, positions = integer(),
                                          chain_type = "acyl", curated_oxidation = 0L,
                                          ox_positions = integer(), pg_delta3 = FALSE) {
  if (length(carbon) != 1L || length(count) != 1L ||
      is.na(carbon) || is.na(count) || carbon < 0L || count < 0L ||
      carbon != as.integer(carbon) || count != as.integer(count) ||
      anyNA(positions) || any(positions != as.integer(positions)) ||
      any(positions < 1L | positions >= carbon) || anyDuplicated(positions) ||
      length(positions) > count ||
      !chain_type %in% c("acyl", "ether", "plasmalogen", "sphingo")) {
    stop("Invalid lipid chain or double-bond positions.")
  }
  positions <- sort(as.integer(positions))
  undecided <- count - length(positions)
  if (!undecided) return(list(positions))
  curated <- if (curated_oxidation > 0L) {
    .lipid_curated_bonds(carbon, count, positions, chain_type, curated_oxidation, ox_positions)
  } else list()
  if (chain_type == "sphingo") {
    return(unique(c(.lipid_sphingo_bonds(carbon, positions, undecided), curated)))
  }
  validity_count <- if (chain_type == "acyl") count else count - 1L
  if (validity_count < 0L || carbon < validity_count * 3L + 3L) return(curated)
  generic <- .lipid_omega_bond_series(carbon, positions, undecided)
  result <- list()
  if (chain_type == "acyl") {
    extras <- .lipid_acyl_bond_rules()[[as.character(carbon)]]
    for (entry in extras) {
      bonds <- as.integer(strsplit(entry, ",", fixed = TRUE)[[1L]])
      # Keep the generic series order for patterns it already generates.
      if (length(bonds) == count && all(positions %in% bonds) &&
          !list(bonds) %in% generic) {
        result[[length(result) + 1L]] <- bonds
      }
    }
  }
  result <- c(result, generic)
  # FAD4 introduces 3E into plastid PG's sn-2 palmitate (doi:10.1111/j.1365-313X.2009.04001.x).
  if (pg_delta3 && chain_type == "acyl" && carbon == 16L && count == 1L) {
    result <- c(result, list(3L))
  }
  if (chain_type == "ether") {
    result <- c(result, .lipid_omega_bond_series(
      carbon, unique(c(positions, 1L)), undecided - 1L, unique(c(positions, 1L))))
  }
  unique(c(result, curated))
}

.lipid_enumerate_oxidation <- function(carbon, count, positions = integer(),
                                        chain_type = "acyl", collision_type = "EID",
                                        hydroxyl_mode = "all", bond_positions = integer()) {
  if (length(carbon) != 1L || length(count) != 1L ||
      is.na(carbon) || is.na(count) || carbon < 0L || count < 0L ||
      carbon != as.integer(carbon) || count != as.integer(count) ||
      anyNA(positions) || any(positions != as.integer(positions)) ||
      any(positions < 1L | positions > carbon) || anyDuplicated(positions) ||
      length(positions) > count ||
      !chain_type %in% c("acyl", "ether", "plasmalogen", "sphingo") ||
      !collision_type %in% c("EID", "OAD") ||
      length(hydroxyl_mode) != 1L || is.na(hydroxyl_mode) ||
      !hydroxyl_mode %in% c("all", "curated")) {
    stop("Invalid lipid chain or oxidation positions.")
  }
  positions <- sort(as.integer(positions))
  remaining <- count - length(positions)
  if (!remaining || collision_type == "OAD") return(list(positions))
  if (identical(hydroxyl_mode, "curated")) {
    return(.lipid_curated_oxidation(carbon, count, positions, chain_type, bond_positions))
  }
  first <- if (chain_type == "sphingo") 4L else 2L
  available <- if (first <= carbon) setdiff(seq.int(first, carbon), positions) else integer()
  if (remaining > length(available)) return(list())
  choices <- utils::combn(available, remaining, simplify = FALSE)
  lapply(choices, function(choice) sort(c(positions, choice)))
}

.lipid_format_bond_positions <- function(positions, original, pg_delta3 = FALSE) {
  if (pg_delta3 && identical(positions, 3L) && !nzchar(original)) return("3E")
  labels <- as.character(positions)
  if (nzchar(original)) {
    known <- strsplit(original, ",", fixed = TRUE)[[1L]]
    indices <- match(as.integer(gsub("[ZEze]", "", known)), positions)
    labels[indices] <- known
  }
  paste(labels, collapse = ",")
}

.lipid_pg_bond_order_ok <- function(first, second, chains, ordered) {
  first_known <- chains[[1L]]$carbon == 16L && 3L %in% chains[[1L]]$positions
  second_known <- chains[[2L]]$carbon == 16L && 3L %in% chains[[2L]]$positions
  first_inferred <- !first_known & startsWith(first, "16:1(3E)")
  second_inferred <- !second_known & startsWith(second, "16:1(3E)")
  no_duplicate <- !(first_inferred & (second_inferred | second_known)) &
    !(first_known & second_inferred)
  if (ordered) no_duplicate & !first_inferred else no_duplicate
}

.lipid_generate_sphingo_sum_isomers <- function(name, class, collision_type) {
  fields <- regmatches(name, regexec(
    paste0("^", class, "[[:space:]]+([0-9]+):([0-9]+);O2$"), name, perl = TRUE))[[1L]]
  if (!length(fields)) return(NULL)
  carbon <- as.integer(fields[2L])
  count <- as.integer(fields[3L])
  minimum <- if (collision_type == "OAD") 12L else 8L
  if (carbon < 2L * minimum) return(NULL)
  result <- list()
  for (sc in seq.int(minimum, carbon - minimum)) {
    ac <- carbon - sc
    for (sd in seq.int(0L, count)) {
      ad <- count - sd
      if (class %in% c("Cer_NS", "Cer_NS_d7", "HexCer_NS") && sd == 0L) next
      if (class %in% c("Cer_NDS", "HexCer_NDS") && sd != 0L) next
      if (sc < sd * 3L + 3L || ac < ad * 3L + 3L) next
      sphingo <- .lipid_enumerate_double_bonds(sc, sd, chain_type = "sphingo")
      acyl <- .lipid_enumerate_double_bonds(ac, ad)
      if (!length(sphingo) || !length(acyl)) next
      label <- function(carbon, db, bonds) {
        vapply(bonds, function(pos) paste0(carbon, ":", db,
          if (length(pos)) paste0("(", paste(pos, collapse = ","), ")") else ""), character(1L))
      }
      result[[length(result) + 1L]] <- as.vector(outer(
        label(sc, sd, sphingo), label(ac, ad, acyl),
        function(s, a) paste0(class, " ", s, ";O2/", a)))
    }
  }
  if (length(result)) unique(unlist(result, use.names = FALSE)) else NULL
}

.lipid_generate_sphingo_isomers <- function(name, class, collision_type, hydroxyl_mode = "all") {
  sum_classes <- c("SM", "Cer", "Cer_NS", "Cer_NDS", "HexCer_NS", "HexCer_NDS", "SHexCer", "SM_d9", "Cer_NS_d7")
  if (class %in% sum_classes &&
      grepl(paste0("^", class, "[[:space:]]+[0-9]+:[0-9]+;O2$"), name)) {
    return(.lipid_generate_sphingo_sum_isomers(name, class, collision_type))
  }
  fields <- regmatches(name, regexec(
    paste0("^", class, "[[:space:]]+([0-9]+):([0-9]+)(?:\\(([0-9ZEze,]+)\\))?(;O2|\\(1OH,3OH\\))/([0-9]+):([0-9]+)(?:\\(([0-9ZEze,]+)\\))?(;O[0-9]*|\\((?:[0-9]+OH,?)+\\))?$"),
    name, perl = TRUE))[[1L]]
  if (!length(fields)) return(NULL)
  fields <- c(fields, rep("", 9L - length(fields)))
  sc <- as.integer(fields[2L])
  sd <- as.integer(fields[3L])
  acyl_oxidation <- fields[9L]
  if ((class %in% c("Cer_NS", "Cer_NS_d7", "Cer_AS", "Cer_BS", "HexCer_NS") && sd == 0L) ||
      (class %in% c("Cer_NDS", "Cer_ADS", "Cer_BDS", "HexCer_NDS") && sd != 0L) ||
      (nzchar(acyl_oxidation) && (class == "SM" ||
         (collision_type == "OAD" && !class %in% c("Cer_AS", "Cer_ADS", "Cer_BS", "Cer_BDS")))) ||
      (class %in% c("Cer_NS", "Cer_NDS", "HexCer_NS", "HexCer_NDS") && nzchar(acyl_oxidation)) ||
      (class %in% c("Cer_AS", "Cer_ADS") && acyl_oxidation != "(2OH)") ||
      (class %in% c("Cer_BS", "Cer_BDS") && acyl_oxidation != "(3OH)") ||
      (!class %in% c("Cer", "SM", "Cer_AS", "Cer_ADS", "Cer_BS", "Cer_BDS", "SHexCer") &&
       nzchar(acyl_oxidation)) ||
      (class == "Cer" && nzchar(acyl_oxidation) && !acyl_oxidation %in% c("(2OH)", "(3OH)"))) return(NULL)
  oxidation <- fields[5L]
  ac <- as.integer(fields[6L])
  ad <- as.integer(fields[7L])
  parse_positions <- function(value) {
    if (!nzchar(value)) return(integer())
    as.integer(gsub("[ZEze]", "", strsplit(value, ",", fixed = TRUE)[[1L]]))
  }
  sp <- parse_positions(fields[4L])
  ap <- parse_positions(fields[8L])
  if (!length(sp) && sd > 0L && oxidation == ";O2" && !.lipid_uses_plant_rules()) sp <- 4L
  sphingo <- .lipid_enumerate_double_bonds(sc, sd, sp, "sphingo")
  acyl_ox_positions <- if (startsWith(acyl_oxidation, "(")) {
    as.integer(gsub("OH", "", strsplit(substr(acyl_oxidation, 2L,
      nchar(acyl_oxidation) - 1L), ",", fixed = TRUE)[[1L]]))
  } else integer()
  acyl_ox_count <- if (length(acyl_ox_positions)) length(acyl_ox_positions) else if (nzchar(acyl_oxidation)) {
    if (acyl_oxidation == ";O") 1L else as.integer(sub(";O", "", acyl_oxidation))
  } else 0L
  if (is.na(acyl_ox_count) || (nzchar(acyl_oxidation) && acyl_ox_count == 0L)) return(NULL)
  curated <- identical(hydroxyl_mode, "curated") && collision_type == "EID"
  acyl <- .lipid_enumerate_double_bonds(ac, ad, ap, "acyl",
    curated_oxidation = if (curated) acyl_ox_count else 0L, ox_positions = acyl_ox_positions)
  if (!length(sphingo) || !length(acyl)) return(NULL)
  oxidations <- if (curated) {
    list(NULL)
  } else {
    .lipid_enumerate_oxidation(ac, acyl_ox_count, acyl_ox_positions,
                               collision_type = collision_type)
  }
  if (!length(oxidations)) return(NULL)
  if (length(sp) == sd && length(ap) == ad && (sd == 0L || nzchar(fields[4L])) &&
      (collision_type == "OAD" || length(acyl_ox_positions) == acyl_ox_count)) {
    return(character())
  }
  labels <- function(carbon, count, bonds, original) {
    vapply(bonds, function(pos) {
      suffix <- .lipid_format_bond_positions(pos, original)
      paste0(carbon, ":", count, if (nzchar(suffix)) paste0("(", suffix, ")") else "")
    }, character(1L))
  }
  sl <- labels(sc, sd, sphingo, fields[4L])
  al <- labels(ac, ad, acyl, fields[8L])
  if (curated && length(acyl_ox_positions) < acyl_ox_count) {
    return(unique(unlist(lapply(seq_along(acyl), function(i) {
      choices <- .lipid_enumerate_oxidation(ac, acyl_ox_count, acyl_ox_positions,
        collision_type = collision_type, hydroxyl_mode = hydroxyl_mode, bond_positions = acyl[[i]])
      unlist(lapply(choices, function(oxygen) {
        ox <- if (is.null(oxygen)) acyl_oxidation else paste0("(", paste0(oxygen, "OH", collapse = ","), ")")
        paste0(class, " ", sl, oxidation, "/", al[i], ox)
      }), use.names = FALSE)
    }), use.names = FALSE)))
  }
  unique(unlist(lapply(oxidations, function(oxygen) {
    ox <- if (length(oxygen)) paste0("(", paste0(oxygen, "OH", collapse = ","), ")") else acyl_oxidation
    as.vector(outer(sl, al, function(s, a) paste0(class, " ", s, oxidation, "/", a, ox)))
  }), use.names = FALSE))
}

.lipid_generate_hydroxy_cer_sum_isomers <- function(name, class, collision_type) {
  fields <- regmatches(name, regexec(
    paste0("^", class, "[[:space:]]+([0-9]+):([0-9]+);O3$"), name, perl = TRUE))[[1L]]
  if (!length(fields)) return(NULL)
  carbon <- as.integer(fields[2L])
  count <- as.integer(fields[3L])
  minimum <- if (collision_type == "OAD") 12L else 8L
  if (carbon < 2L * minimum) return(NULL)
  oxidation <- if (class %in% c("Cer_AS", "Cer_ADS")) "(2OH)" else "(3OH)"
  result <- list()
  for (sc in seq.int(minimum, carbon - minimum)) {
    ac <- carbon - sc
    for (sd in seq.int(0L, count)) {
      ad <- count - sd
      if ((class %in% c("Cer_AS", "Cer_BS") && sd == 0L) ||
          (class %in% c("Cer_ADS", "Cer_BDS") && sd != 0L) ||
          sc < sd * 3L + 3L || ac < ad * 3L + 3L) next
      sphingo <- .lipid_enumerate_double_bonds(sc, sd, chain_type = "sphingo")
      acyl <- .lipid_enumerate_double_bonds(ac, ad)
      if (!length(sphingo) || !length(acyl)) next
      label <- function(carbon, count, bonds) {
        vapply(bonds, function(bond) {
          paste0(carbon, ":", count, if (length(bond)) paste0("(", paste(bond, collapse = ","), ")") else "")
        }, character(1L))
      }
      result[[length(result) + 1L]] <- as.vector(outer(
        label(sc, sd, sphingo), label(ac, ad, acyl),
        function(s, a) paste0(class, " ", s, ";O2/", a, oxidation)))
    }
  }
  if (length(result)) unique(unlist(result, use.names = FALSE)) else NULL
}

.lipid_generate_phyto_cer_isomers <- function(name, class, collision_type, keep_resolved = FALSE,
                                               hydroxyl_mode = "all") {
  fields <- regmatches(name, regexec(
    paste0("^", class, "[[:space:]]+([0-9]+):([0-9]+)(?:\\(([0-9ZEze,]+)\\))?(;O3|\\((?:[0-9]+OH,?){3}\\))/([0-9]+):([0-9]+)(?:\\(([0-9ZEze,]+)\\))?(\\(2OH\\)|\\(2OH,3OH\\))?$"),
    name, perl = TRUE))[[1L]]
  if (!length(fields)) return(NULL)
  fields <- c(fields, rep("", 9L - length(fields)))
  expected_acyl_ox <- switch(class, Cer_NP = "", Cer_AP = "(2OH)", Cer_ABP = "(2OH,3OH)")
  if (fields[9L] != expected_acyl_ox) return(NULL)
  sc <- as.integer(fields[2L])
  sd <- as.integer(fields[3L])
  if (collision_type == "OAD" && sd != 0L) return(NULL)
  ac <- as.integer(fields[6L])
  ad <- as.integer(fields[7L])
  parse_positions <- function(value) {
    as.integer(gsub("[ZEze]", "", strsplit(value, ",", fixed = TRUE)[[1L]]))
  }
  sp <- parse_positions(fields[4L])
  ap <- parse_positions(fields[8L])
  ox_positions <- if (fields[5L] == ";O3") c(1L, 3L) else {
    as.integer(gsub("OH", "", strsplit(substr(fields[5L], 2L, nchar(fields[5L]) - 1L),
                                        ",", fixed = TRUE)[[1L]]))
  }
  if (!all(c(1L, 3L) %in% ox_positions)) return(NULL)
  curated <- identical(hydroxyl_mode, "curated") && collision_type == "EID"
  sphingo <- .lipid_enumerate_double_bonds(sc, sd, sp, "sphingo",
    curated_oxidation = if (curated) 3L else 0L, ox_positions = ox_positions)
  acyl <- .lipid_enumerate_double_bonds(ac, ad, ap)
  if (!length(sphingo) || !length(acyl)) return(NULL)
  acyl_labels <- vapply(acyl, function(bond) {
    db <- .lipid_format_bond_positions(bond, fields[8L])
    paste0(ac, ":", ad, if (nzchar(db)) paste0("(", db, ")") else "", fields[9L])
  }, character(1L))
  result <- unlist(lapply(sphingo, function(bond) {
    db <- .lipid_format_bond_positions(bond, fields[4L])
    oxidations <- .lipid_enumerate_oxidation(sc, 3L, ox_positions, "sphingo", collision_type,
                                             hydroxyl_mode, bond_positions = bond)
    unlist(lapply(oxidations, function(oxygen) {
      ox <- if ((collision_type == "OAD" && fields[5L] == ";O3") || is.null(oxygen)) ";O3" else {
        paste0("(", paste0(oxygen, "OH", collapse = ","), ")")
      }
      paste0(class, " ", sc, ":", sd, if (nzchar(db)) paste0("(", db, ")") else "", ox,
             "/", acyl_labels)
    }), use.names = FALSE)
  }), use.names = FALSE)
  if (!length(result)) return(NULL)
  if (!keep_resolved && length(sp) == sd && length(ap) == ad &&
      (collision_type == "OAD" || length(ox_positions) == 3L)) return(character())
  result
}

.lipid_generate_phyto_cer_sum_isomers <- function(name, class, collision_type, hydroxyl_mode = "all") {
  fields <- regmatches(name, regexec(
    paste0("^", class, "[[:space:]]+([0-9]+):([0-9]+);O([345])$"), name, perl = TRUE))[[1L]]
  if (!length(fields)) return(NULL)
  expected_oxidation <- switch(class, Cer_NP = 3L, Cer_AP = 4L, Cer_ABP = 5L)
  if (as.integer(fields[4L]) != expected_oxidation) return(NULL)
  carbon <- as.integer(fields[2L])
  count <- as.integer(fields[3L])
  minimum <- if (collision_type == "OAD") 12L else 8L
  if (carbon < 2L * minimum) return(NULL)
  acyl_oxidation <- switch(class, Cer_NP = "", Cer_AP = "(2OH)", Cer_ABP = "(2OH,3OH)")
  result <- lapply(seq.int(minimum, carbon - minimum), function(sc) {
    ac <- carbon - sc
    if (ac < count * 3L + 3L) return(NULL)
    .lipid_generate_phyto_cer_isomers(
      paste0(class, " ", sc, ":0;O3/", ac, ":", count, acyl_oxidation),
      class, collision_type, keep_resolved = TRUE, hydroxyl_mode = hydroxyl_mode)
  })
  result <- unique(unlist(result, use.names = FALSE))
  if (length(result)) result else NULL
}

.lipid_generate_oxidized_lyso_oad_isomers <- function(name, class) {
  fields <- regmatches(name, regexec(
    paste0("^", class, "[[:space:]]+(0:0/)?([0-9]+):([0-9]+)(?:\\(([0-9ZEze,]+)\\))?(;O[0-9]*|\\((?:[0-9]+OH,?)+\\))(/0:0)?$"),
    name, perl = TRUE))[[1L]]
  if (!length(fields)) return(NULL)
  fields <- c(fields, rep("", 7L - length(fields)))
  if (nzchar(fields[2L]) && nzchar(fields[7L])) return(NULL)
  carbon <- as.integer(fields[3L])
  count <- as.integer(fields[4L])
  ox_positions <- if (startsWith(fields[6L], "(")) {
    as.integer(gsub("OH", "", strsplit(sub("^\\((.*)\\)$", "\\1", fields[6L]), ",", fixed = TRUE)[[1L]]))
  } else integer()
  oxidation <- if (length(ox_positions)) length(ox_positions) else if (fields[6L] == ";O") 1L else as.integer(sub(";O", "", fields[6L]))
  if (is.na(oxidation) || oxidation < 1L) return(NULL)
  positions <- if (nzchar(fields[5L])) {
    as.integer(gsub("[ZEze]", "", strsplit(fields[5L], ",", fixed = TRUE)[[1L]]))
  } else integer()
  bonds <- .lipid_enumerate_double_bonds(carbon, count, positions)
  .lipid_enumerate_oxidation(carbon, oxidation, ox_positions, collision_type = "OAD")
  if (!length(bonds)) return(NULL)
  if (length(positions) == count) return(character())
  vapply(bonds, function(pos) paste0(class, " ", fields[2L], carbon, ":", count, "(",
                                    .lipid_format_bond_positions(pos, fields[5L]), ")", fields[6L], fields[7L]),
         character(1L))
}

.lipid_generate_oxidized_lyso_eid_isomers <- function(name, class, hydroxyl_mode = "all") {
  fields <- regmatches(name, regexec(
    paste0("^", class, "[[:space:]]+(0:0/)?([0-9]+):([0-9]+)(?:\\(([0-9ZEze,]+)\\))?(;O[0-9]*|\\((?:[0-9]+OH,?)+\\))(/0:0)?$"),
    name, perl = TRUE))[[1L]]
  if (!length(fields)) return(NULL)
  fields <- c(fields, rep("", 7L - length(fields)))
  if (nzchar(fields[2L]) && nzchar(fields[7L])) return(NULL)
  carbon <- as.integer(fields[3L])
  count <- as.integer(fields[4L])
  positions <- if (nzchar(fields[5L])) {
    as.integer(gsub("[ZEze]", "", strsplit(fields[5L], ",", fixed = TRUE)[[1L]]))
  } else integer()
  ox <- fields[6L]
  ox_positions <- if (startsWith(ox, "(")) {
    as.integer(gsub("OH", "", strsplit(sub("^\\((.*)\\)$", "\\1", ox), ",", fixed = TRUE)[[1L]]))
  } else integer()
  ox_count <- if (length(ox_positions)) length(ox_positions) else if (ox == ";O") 1L else as.integer(sub(";O", "", ox))
  if (is.na(ox_count) || ox_count < 1L) return(NULL)
  bonds <- .lipid_enumerate_double_bonds(carbon, count, positions,
    curated_oxidation = if (identical(hydroxyl_mode, "curated")) ox_count else 0L,
    ox_positions = ox_positions)
  if (!length(bonds)) return(NULL)
  oxidations <- if (identical(hydroxyl_mode, "all")) {
    .lipid_enumerate_oxidation(carbon, ox_count, ox_positions)
  } else NULL
  if (identical(hydroxyl_mode, "all") && !length(oxidations)) return(NULL)
  positioned <- nzchar(fields[2L]) || nzchar(fields[7L])
  if (positioned && length(positions) == count && length(ox_positions) == ox_count) return(character())
  labels <- unlist(lapply(bonds, function(bond) {
    db <- .lipid_format_bond_positions(bond, fields[5L])
    choices <- if (identical(hydroxyl_mode, "curated")) {
      .lipid_enumerate_oxidation(carbon, ox_count, ox_positions,
                                 hydroxyl_mode = hydroxyl_mode, bond_positions = bond)
    } else oxidations
    vapply(choices, function(oxygen) {
      paste0(carbon, ":", count, if (nzchar(db)) paste0("(", db, ")") else "",
             if (is.null(oxygen)) ox else paste0("(", paste0(oxygen, "OH", collapse = ","), ")"))
    }, character(1L))
  }), use.names = FALSE)
  if (!length(labels)) return(NULL)
  if (nzchar(fields[2L])) return(paste0(class, " 0:0/", labels))
  if (nzchar(fields[7L])) return(paste0(class, " ", labels, "/0:0"))
  c(paste0(class, " ", labels, "/0:0"), paste0(class, " 0:0/", labels))
}

.lipid_generate_oxidized_acyl_isomers <- function(name, class, collision_type, chain_count = 2L,
                                                  hydroxyl_mode = "all") {
  text <- sub("^[^[:space:]]+[[:space:]]+", "", name)
  separator <- if (grepl("/", text, fixed = TRUE)) "/" else if (grepl("_", text, fixed = TRUE)) "_" else ""
  if (!nzchar(separator)) return(NULL)
  tokens <- strsplit(text, separator, fixed = TRUE)[[1L]]
  if (length(tokens) != chain_count) return(NULL)
  chains <- lapply(tokens, function(token) {
    fields <- regmatches(token, regexec(
      "^([OP]-)?([0-9]+):([0-9]+)(?:\\(([0-9ZEze,]+)\\))?(?:;O([0-9]*)|\\(((?:[0-9]+OH,?)+)\\))?$",
      token, perl = TRUE))[[1L]]
    if (!length(fields)) return(NULL)
    fields <- c(fields, rep("", 7L - length(fields)))
    plasmalogen <- fields[2L] == "P-"
    positions <- if (nzchar(fields[5L])) {
      as.integer(gsub("[ZEze]", "", strsplit(fields[5L], ",", fixed = TRUE)[[1L]]))
    } else integer()
    if (plasmalogen) positions <- c(1L, positions)
    ox_positions <- if (nzchar(fields[7L])) {
      as.integer(gsub("OH", "", strsplit(fields[7L], ",", fixed = TRUE)[[1L]]))
    } else integer()
    oxidation <- if (length(ox_positions)) length(ox_positions) else if (grepl(";O", token, fixed = TRUE)) {
      if (nzchar(fields[6L])) as.integer(fields[6L]) else 1L
    } else 0L
    list(carbon = as.integer(fields[3L]), count = as.integer(fields[4L]) + as.integer(plasmalogen),
         positions = positions, original_positions = fields[5L],
         type = if (nzchar(fields[2L])) "ether" else "acyl",
         plasmalogen = plasmalogen,
         oxidation = oxidation, ox_positions = ox_positions,
         ox_label = if (grepl(";O", token, fixed = TRUE)) {
           paste0(";O", fields[6L])
         } else if (nzchar(fields[7L])) paste0("(", fields[7L], ")") else "")
  })
  if (any(vapply(chains, is.null, logical(1L)))) return(NULL)
  ether_count <- sum(vapply(chains, function(chain) chain$type == "ether", logical(1L)))
  if (ether_count > 1L || (ether_count > 0L && !class %in% c("PC", "PE", "EtherPC", "EtherPE")) ||
      (startsWith(class, "Ether") && ether_count != 1L)) return(NULL)
  if (any(vapply(chains, function(chain) chain$carbon == 0L ||
                 is.na(chain$oxidation) ||
                 (nzchar(chain$ox_label) && chain$oxidation == 0L), logical(1L))) ||
      !any(vapply(chains, function(chain) chain$oxidation > 0L, logical(1L)))) return(NULL)
  if (separator == "_") {
    chains <- chains[order(vapply(chains, function(chain) chain$type == "acyl", logical(1L)),
                           vapply(chains, `[[`, integer(1L), "count"),
                           vapply(chains, `[[`, integer(1L), "carbon"),
                           vapply(chains, `[[`, integer(1L), "oxidation"))]
  }
  curated <- identical(hydroxyl_mode, "curated") && collision_type == "EID"
  pg_delta3 <- class == "PG" && .lipid_uses_plant_rules()
  chains <- lapply(seq_along(chains), function(i) {
    chain <- chains[[i]]
    chain$pg_delta3 <- pg_delta3 && (separator != "/" || i == 2L)
    type <- if (chain$plasmalogen) "plasmalogen" else chain$type
    chain$bonds <- .lipid_enumerate_double_bonds(chain$carbon, chain$count, chain$positions, type,
      curated_oxidation = if (curated) chain$oxidation else 0L, ox_positions = chain$ox_positions,
      pg_delta3 = chain$pg_delta3)
    if (!curated) {
      chain$oxygens <- .lipid_enumerate_oxidation(chain$carbon, chain$oxidation,
                                                  chain$ox_positions, chain$type, collision_type)
    }
    chain
  })
  decided <- vapply(chains, function(chain) {
    length(chain$positions) == chain$count &&
      (collision_type == "OAD" || length(chain$ox_positions) == chain$oxidation)
  }, logical(1L))
  if (all(decided) && (collision_type == "OAD" || separator == "/")) return(character())
  variants <- lapply(chains, function(chain) {
    unlist(lapply(chain$bonds, function(bond) {
      plasmalogen <- chain$type == "ether" && 1L %in% bond
      visible <- if (plasmalogen) bond[bond != 1L] else bond
      known <- if (nzchar(chain$original_positions)) {
        labels <- strsplit(chain$original_positions, ",", fixed = TRUE)[[1L]]
        paste(labels[as.integer(gsub("[ZEze]", "", labels)) %in% visible], collapse = ",")
      } else ""
      positions <- .lipid_format_bond_positions(visible, known, chain$pg_delta3)
      oxygens <- if (curated) {
        .lipid_enumerate_oxidation(chain$carbon, chain$oxidation, chain$ox_positions,
                                   chain$type, collision_type, hydroxyl_mode, bond)
      } else chain$oxygens
      vapply(oxygens, function(oxygen) {
        oxidation <- if (collision_type == "OAD") chain$ox_label else if (length(oxygen)) {
          paste0("(", paste0(oxygen, "OH", collapse = ","), ")")
        } else if (is.null(oxygen)) chain$ox_label else ""
        paste0(if (plasmalogen) "P-" else if (chain$type == "ether") "O-" else "",
               chain$carbon, ":", chain$count - as.integer(plasmalogen),
               if (nzchar(positions)) paste0("(", positions, ")") else "", oxidation)
      }, character(1L))
    }), use.names = FALSE)
  })
  if (any(lengths(variants) == 0L)) return(NULL)
  products <- expand.grid(variants, stringsAsFactors = FALSE, KEEP.OUT.ATTRS = FALSE)
  delimiter <- if (collision_type == "EID") "/" else separator
  orders <- if (chain_count == 2L) {
    if (collision_type == "EID" && separator == "_") list(c(1L, 2L), c(2L, 1L))
    else list(c(1L, 2L))
  } else if (collision_type == "EID" && separator == "_") {
    list(c(1L, 2L, 3L), c(1L, 3L, 2L), c(2L, 1L, 3L),
         c(2L, 3L, 1L), c(3L, 1L, 2L), c(3L, 2L, 1L))
  } else list(c(1L, 2L, 3L))
  result <- unlist(lapply(orders, function(indices) {
    ordered <- products[indices]
    if (pg_delta3) {
      keep <- .lipid_pg_bond_order_ok(ordered[[1L]], ordered[[2L]], chains[indices], delimiter == "/")
      ordered <- ordered[keep, , drop = FALSE]
    }
    if (nrow(ordered)) paste0(class, " ", do.call(paste, c(ordered, sep = delimiter)))
  }), use.names = FALSE)
  unique(result)
}

.lipid_generate_oxidized_diacyl_sum_isomers <- function(name, class, collision_type, hydroxyl_mode = "all") {
  fields <- regmatches(name, regexec(
    paste0("^", class, "[[:space:]]+([OP]-)?([0-9]+):([0-9]+);O([0-9]*)$"),
    name, perl = TRUE))[[1L]]
  if (!length(fields)) return(NULL)
  fields <- c(fields, rep("", 5L - length(fields)))
  ether <- nzchar(fields[2L])
  plasmalogen <- fields[2L] == "P-"
  if (ether && !class %in% c("PC", "PE", "EtherPC", "EtherPE")) return(NULL)
  if (startsWith(class, "Ether") && !ether) return(NULL)
  carbon <- as.integer(fields[3L])
  count <- as.integer(fields[4L]) + as.integer(plasmalogen)
  oxidation <- if (nzchar(fields[5L])) as.integer(fields[5L]) else 1L
  minimum <- if (collision_type == "OAD") 12L else 8L
  if (carbon < 2L * minimum || is.na(oxidation) || oxidation < 1L) return(NULL)
  result <- list()
  ox_label <- function(n) if (n == 0L) "" else if (n == 1L) ";O" else paste0(";O", n)
  for (first_carbon in seq.int(minimum, carbon - minimum)) {
    second_carbon <- carbon - first_carbon
    if (!ether && first_carbon > second_carbon) next
    for (first_db in seq.int(0L, count)) {
      second_db <- count - first_db
      if (first_carbon < first_db * 3L + 3L ||
          second_carbon < second_db * 3L + 3L ||
          (plasmalogen && first_db == 0L) ||
          (!ether && first_carbon == second_carbon && first_db > second_db)) next
      for (first_ox in seq.int(0L, oxidation)) {
        second_ox <- oxidation - first_ox
        if (!ether && first_carbon == second_carbon && first_db == second_db &&
            first_ox > second_ox) next
        first <- paste0(if (ether) fields[2L] else "", first_carbon, ":",
                        first_db - as.integer(plasmalogen), ox_label(first_ox))
        second <- paste0(second_carbon, ":", second_db, ox_label(second_ox))
        if (!ether && (first_db > second_db ||
            (first_db == second_db && first_carbon > second_carbon) ||
            (first_db == second_db && first_carbon == second_carbon && first_ox > second_ox))) {
          tokens <- c(second, first)
        } else {
          tokens <- c(first, second)
        }
        separated <- paste0(class, " ", paste(tokens, collapse = "_"))
        generated <- .lipid_generate_oxidized_acyl_isomers(separated, class, collision_type,
                                                           hydroxyl_mode = hydroxyl_mode)
        if (is.null(generated)) next
        result[[length(result) + 1L]] <- if (length(generated)) generated else separated
      }
    }
  }
  if (length(result)) unique(unlist(result, use.names = FALSE)) else NULL
}

.lipid_generate_oxidized_tg_sum_isomers <- function(name, collision_type, hydroxyl_mode = "all") {
  fields <- regmatches(name, regexec("^TG[[:space:]]+([0-9]+):([0-9]+);O([0-9]*)$",
                                     name, perl = TRUE))[[1L]]
  if (!length(fields)) return(NULL)
  fields <- c(fields, rep("", 4L - length(fields)))
  carbon <- as.integer(fields[2L])
  count <- as.integer(fields[3L])
  oxidation <- if (nzchar(fields[4L])) as.integer(fields[4L]) else 1L
  minimum <- if (collision_type == "OAD") 12L else 8L
  if (carbon < 3L * minimum || is.na(oxidation) || oxidation < 1L) return(NULL)
  result <- list()
  for (c1 in seq.int(minimum, carbon %/% 3L)) {
    for (c2 in seq.int(c1, (carbon - c1) %/% 2L)) {
      carbons <- c(c1, c2, carbon - c1 - c2)
      for (d1 in seq.int(0L, count)) {
        for (d2 in seq.int(0L, count - d1)) {
          bonds <- c(d1, d2, count - d1 - d2)
          if (any(carbons < bonds * 3L + 3L) ||
              (c1 == c2 && d1 > d2) ||
              (c2 == carbons[3L] && d2 > bonds[3L])) next
          for (o1 in seq.int(0L, oxidation)) {
            for (o2 in seq.int(0L, oxidation - o1)) {
              oxygens <- c(o1, o2, oxidation - o1 - o2)
              if ((c1 == c2 && d1 == d2 && o1 > o2) ||
                  (c2 == carbons[3L] && d2 == bonds[3L] && o2 > oxygens[3L])) next
              labels <- paste0(carbons, ":", bonds,
                               ifelse(oxygens == 0L, "", ifelse(oxygens == 1L, ";O",
                                                                  paste0(";O", oxygens))))
              labels <- labels[order(bonds, carbons, oxygens)]
              separated <- paste0("TG ", paste(labels, collapse = "_"))
              generated <- .lipid_generate_oxidized_acyl_isomers(separated, "TG", collision_type, 3L,
                                                                  hydroxyl_mode)
              if (is.null(generated)) next
              result[[length(result) + 1L]] <- if (length(generated)) generated else separated
            }
          }
        }
      }
    }
  }
  if (length(result)) unique(unlist(result, use.names = FALSE)) else NULL
}

# Return NULL for structures not yet supported by the spectrum generators.
.lipid_candidate_hypotheses <- function(name, collision_type, hydroxyl_mode = "all") {
  generated <- .lipid_generate_acyl_isomers(name, collision_type, hydroxyl_mode)
  if (is.null(generated)) return(NULL)
  if (!length(generated)) return(NA_character_)
  if (identical(collision_type, "EID") &&
      grepl("/", name, fixed = TRUE) && grepl(";O", name, fixed = TRUE)) {
    chains <- .eid_sg_parse_chains(list(Name = name))
    if (nrow(chains) > 0L &&
        all(lengths(chains$positions) == chains$double_bond) &&
        any(lengths(chains$oxidation_positions) < chains$oxidation)) {
      return(c(NA_character_, generated[generated != name]))
    }
  }
  generated
}

.lipid_generate_acyl_isomers <- function(name, collision_type, hydroxyl_mode = "all") {
  if (length(name) != 1L || is.na(name) || !collision_type %in% c("EID", "OAD")) {
    stop("A lipid name and EID or OAD collision type are required.")
  }
  parts <- regmatches(name, regexec("^([^[:space:]]+)[[:space:]]+(.+)$", name, perl = TRUE))[[1L]]
  if (length(parts) != 3L) return(NULL)
  class <- parts[2L]
  if (class %in% c("HexCer_NS", "HexCer_NDS", "SHexCer")) {
    if (collision_type != "EID") return(NULL)
    return(.lipid_generate_sphingo_isomers(name, class, collision_type, hydroxyl_mode))
  }
  if (class %in% c("Cer_NP", "Cer_AP", "Cer_ABP")) {
    if (!grepl("/", parts[3L], fixed = TRUE)) return(.lipid_generate_phyto_cer_sum_isomers(name, class, collision_type, hydroxyl_mode))
    return(.lipid_generate_phyto_cer_isomers(name, class, collision_type, hydroxyl_mode = hydroxyl_mode))
  }
  if (class %in% c("Cer_AS", "Cer_ADS", "Cer_BS", "Cer_BDS") &&
      !grepl("/", parts[3L], fixed = TRUE)) {
    return(.lipid_generate_hydroxy_cer_sum_isomers(name, class, collision_type))
  }
  if (collision_type == "OAD" && class %in% c("SM_d9", "Cer_NS_d7")) {
    return(.lipid_generate_sphingo_isomers(name, class, collision_type, hydroxyl_mode))
  }
  if (class %in% c("SM", "Cer", "Cer_NS", "Cer_NDS", "Cer_AS", "Cer_ADS", "Cer_BS", "Cer_BDS")) {
    return(.lipid_generate_sphingo_isomers(name, class, collision_type, hydroxyl_mode))
  }
  if ((class %in% c("LPC", "LPE", "LPG", "LPI", "LPS") ||
       (class == "LPA" && collision_type == "OAD")) &&
      grepl(";|[0-9]OH", parts[3L])) {
    return(if (collision_type == "OAD") .lipid_generate_oxidized_lyso_oad_isomers(name, class)
           else .lipid_generate_oxidized_lyso_eid_isomers(name, class, hydroxyl_mode))
  }
  if (class == "TG" && grepl(";|[0-9]OH", parts[3L])) {
    if (!grepl("[/_]", parts[3L])) return(.lipid_generate_oxidized_tg_sum_isomers(name, collision_type, hydroxyl_mode))
    return(.lipid_generate_oxidized_acyl_isomers(name, class, collision_type, 3L, hydroxyl_mode))
  }
  if (class %in% c("PC", "PE", "PG", "PI", "PS", "PA", "DG", "EtherPC", "EtherPE") &&
      grepl(";|[0-9]OH", parts[3L])) {
    if (!grepl("[/_]", parts[3L])) {
      return(.lipid_generate_oxidized_diacyl_sum_isomers(name, class, collision_type, hydroxyl_mode))
    }
    return(.lipid_generate_oxidized_acyl_isomers(name, class, collision_type, hydroxyl_mode = hydroxyl_mode))
  }
  lyso <- c("LPC", "LPE", "LPG", "LPI", "LPS", "LPA", "MG", "CE")
  diacyl <- c("PC", "PE", "PG", "PI", "PS", "PA", "DG", "BMP", "EtherPC", "EtherPE")
  triacyl <- c("TG", "HBMP")
  if (collision_type == "OAD") {
    lyso <- c(lyso, "LPC_d5", "LPE_d5", "LPG_d5", "LPI_d5", "LPS_d5", "CE_d7")
    diacyl <- c(diacyl, "PC_d5", "PE_d5", "PG_d5", "PI_d5", "PS_d5", "DG_d5")
    triacyl <- c(triacyl, "TG_d5")
  }
  chain_count <- if (class %in% lyso) 1L else if (class %in% diacyl) 2L else if (class %in% triacyl) 3L else if (class == "CL") 4L else return(NULL)
  chain_text <- parts[3L]
  if (grepl(";", chain_text, fixed = TRUE)) return(NULL)
  separator <- if (grepl("/", chain_text, fixed = TRUE)) "/" else if (grepl("_", chain_text, fixed = TRUE)) "_" else ""
  tokens <- if (nzchar(separator)) strsplit(chain_text, separator, fixed = TRUE)[[1L]] else chain_text
  parsed <- lapply(tokens, function(token) {
    fields <- regmatches(token, regexec("^([OP]-)?([0-9]+):([0-9]+)(?:\\(([0-9ZEze,]+)\\))?$", token, perl = TRUE))[[1L]]
    if (length(fields) == 0L) return(NULL)
    positions <- if (length(fields) >= 5L && nzchar(fields[5L])) {
      as.integer(gsub("[ZEze]", "", strsplit(fields[5L], ",", fixed = TRUE)[[1L]]))
    } else integer()
    plasmalogen <- identical(fields[2L], "P-")
    if (plasmalogen) positions <- c(1L, positions)
    list(carbon = as.integer(fields[3L]),
         count = as.integer(fields[4L]) + as.integer(plasmalogen),
         positions = positions,
         original_positions = if (length(fields) >= 5L) fields[5L] else "",
         token = token,
         type = if (nzchar(fields[2L])) "ether" else "acyl")
  })
  if (any(vapply(parsed, is.null, logical(1L)))) return(NULL)
  ether_count <- sum(vapply(parsed, function(x) x$type == "ether", logical(1L)))
  if (ether_count > 0L || class %in% c("EtherPC", "EtherPE")) {
    ether_lyso <- collision_type == "OAD" && class %in% c("LPC", "LPE") &&
      length(parsed) == 2L && separator == "/" &&
      sum(vapply(parsed, function(x) x$type == "acyl" && x$carbon == 0L && x$count == 0L, logical(1L))) == 1L
    if ((!class %in% c("PC", "PE", "EtherPC", "EtherPE") && !ether_lyso) ||
        !length(parsed) %in% c(1L, 2L) || ether_count != 1L) return(NULL)
  }
  if (any(vapply(parsed, function(x) anyNA(x$positions) ||
                 anyDuplicated(x$positions) || length(x$positions) > x$count ||
                 any(x$positions < 1L | x$positions >= x$carbon), logical(1L)))) {
    stop("Invalid double-bond positions in lipid name: ", name)
  }
  if (length(parsed) > 1L && length(parsed) != chain_count &&
      !(chain_count == 1L && length(parsed) == 2L &&
        sum(vapply(parsed, function(x) x$carbon == 0L && x$count == 0L, logical(1L))) == 1L)) {
    return(NULL)
  }
  if (collision_type == "EID" && length(parsed) == 1L &&
      class %in% c("LPC", "LPE", "LPG", "LPI", "LPS")) {
    parsed <- c(parsed, list(list(carbon = 0L, count = 0L, positions = integer(),
                                  token = "0:0", type = "acyl")))
    separator <- "_"
  }

  unresolved_sum <- length(parsed) == 1L && chain_count > 1L
  if (!unresolved_sum && (collision_type == "OAD" || separator != "_") &&
      all(vapply(parsed, function(x) length(x$positions) == x$count, logical(1L)))) {
    return(character())
  }
  chain_sets <- list(parsed)
  if (unresolved_sum) {
    if (length(parsed[[1L]]$positions) &&
        !(identical(parsed[[1L]]$type, "ether") && startsWith(parsed[[1L]]$token, "P-") &&
          identical(parsed[[1L]]$positions, 1L))) return(NULL)
    minimum <- if (collision_type == "OAD") 12L else 8L
    chain_sets <- list()
    split_chains <- function(carbon, count, left, previous, current) {
      if (left == 1L) {
        if (carbon >= minimum && carbon >= count * 3L + 3L &&
            (carbon > previous[1L] || (carbon == previous[1L] && count >= previous[2L]))) {
          chain_sets[[length(chain_sets) + 1L]] <<- c(current, list(list(
            carbon = carbon, count = count, positions = integer(), token = paste0(carbon, ":", count))))
        }
        return()
      }
      first <- max(minimum, previous[1L])
      last <- carbon %/% left
      if (first > last) return()
      for (c in seq.int(first, last)) {
        max_db <- min(count, (c - 3L) %/% 3L)
        for (d in seq.int(0L, max_db)) {
          if (c == previous[1L] && d < previous[2L]) next
          next_chain <- list(carbon = c, count = d, positions = integer(), token = paste0(c, ":", d))
          split_chains(carbon - c, count - d, left - 1L, c(c, d), c(current, list(next_chain)))
        }
      }
    }
    if (identical(parsed[[1L]]$type, "ether")) {
      total_carbon <- parsed[[1L]]$carbon
      total_db <- parsed[[1L]]$count
      if (total_carbon >= 2L * minimum) {
        for (acyl_carbon in seq.int(minimum, total_carbon - minimum)) {
          alkyl_carbon <- total_carbon - acyl_carbon
          for (acyl_db in seq.int(0L, total_db)) {
            alkyl_db <- total_db - acyl_db
            if (acyl_carbon < acyl_db * 3L + 3L ||
                alkyl_carbon < alkyl_db * 3L + 3L) next
            chain_sets[[length(chain_sets) + 1L]] <- list(
              list(carbon = alkyl_carbon, count = alkyl_db, positions = integer(),
                   token = paste0("O-", alkyl_carbon, ":", alkyl_db), type = "ether"),
              list(carbon = acyl_carbon, count = acyl_db, positions = integer(),
                   token = paste0(acyl_carbon, ":", acyl_db), type = "acyl"))
          }
        }
      }
    } else {
      split_chains(parsed[[1L]]$carbon, parsed[[1L]]$count, chain_count, c(minimum, -1L), list())
    }
  }

  permutations <- function(x) {
    if (length(x) <= 1L) return(list(x))
    unlist(lapply(seq_along(x), function(i) {
      lapply(permutations(x[-i]), function(tail) c(x[i], tail))
    }), recursive = FALSE)
  }
  result <- list()
  pg_delta3 <- class %in% c("PG", "PG_d5") && .lipid_uses_plant_rules()
  for (chains in chain_sets) {
    if (separator != "/" && length(chains) > 1L) {
      chains <- chains[order(vapply(chains, function(x) identical(x$type, "acyl") || is.null(x$type), logical(1L)),
                             vapply(chains, `[[`, integer(1L), "count"),
                             vapply(chains, `[[`, integer(1L), "carbon"))]
    }
    variants <- lapply(seq_along(chains), function(i) {
      chain <- chains[[i]]
      infer_delta3 <- pg_delta3 && (separator != "/" || i == 2L)
      type <- if (identical(chain$type, "ether")) {
        if (1L %in% chain$positions) "plasmalogen" else "ether"
      } else "acyl"
      bonds <- .lipid_enumerate_double_bonds(chain$carbon, chain$count, chain$positions, type,
                                             pg_delta3 = infer_delta3)
      vapply(bonds, function(bond) {
        if (length(chain$positions) == chain$count) return(chain$token)
        plasmalogen <- type != "acyl" && 1L %in% bond
        prefix <- if (type == "acyl") "" else if (plasmalogen) "P-" else "O-"
        visible_bonds <- if (plasmalogen) bond[bond != 1L] else bond
        count <- chain$count - as.integer(plasmalogen)
        original <- if (is.null(chain$original_positions)) "" else chain$original_positions
        if (nzchar(original)) {
          known <- strsplit(original, ",", fixed = TRUE)[[1L]]
          original <- paste(known[as.integer(gsub("[ZEze]", "", known)) %in% visible_bonds],
                            collapse = ",")
        }
        bond_label <- .lipid_format_bond_positions(visible_bonds, original, infer_delta3)
        paste0(prefix, chain$carbon, ":", count,
               if (nzchar(bond_label)) paste0("(", bond_label, ")") else "")
      }, character(1L))
    })
    if (any(lengths(variants) == 0L)) next
    products <- expand.grid(variants, stringsAsFactors = FALSE, KEEP.OUT.ATTRS = FALSE)
    permute <- collision_type == "EID" && separator != "/"
    chain_order <- seq_along(chains)
    orders <- if (permute) permutations(chain_order) else list(chain_order)
    labels_for_set <- character(nrow(products) * length(orders))
    offset <- 0L
    delim <- if (collision_type == "EID" || separator == "/") "/" else "_"
    for (row in seq_len(nrow(products))) {
      labels <- as.character(products[row, , drop = TRUE])
      eligible <- if (pg_delta3) {
        Filter(function(indices) {
          .lipid_pg_bond_order_ok(labels[indices[1L]], labels[indices[2L]],
                                  chains[indices], delim == "/")
        }, orders)
      } else orders
      labels_for_row <- vapply(eligible, function(indices) {
        paste0(class, " ", paste(labels[indices], collapse = delim))
      }, character(1L))
      labels_for_set[offset + seq_along(labels_for_row)] <- labels_for_row
      offset <- offset + length(labels_for_row)
    }
    result[[length(result) + 1L]] <- labels_for_set[seq_len(offset)]
  }
  if (length(result)) unique(unlist(result, use.names = FALSE)) else NULL
}
