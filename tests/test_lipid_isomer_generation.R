library(OptiLCMS)

env <- new.env(parent = asNamespace("OptiLCMS"))
if (file.exists("R/LipidIsomerGeneration.R")) {
  sys.source("R/LipidIsomerGeneration.R", envir = env)
}
enumerate <- get(".lipid_enumerate_double_bonds", envir = env, inherits = TRUE)
oxidize <- get(".lipid_enumerate_oxidation", envir = env, inherits = TRUE)
lipids <- get(".lipid_generate_acyl_isomers", envir = env, inherits = TRUE)
names_of <- function(x) vapply(x, paste, collapse = ",", character(1L))

stopifnot(
  "SHexCer 18:1(4);O2/20:1(11)" %in%
    lipids("SHexCer 18:1;O2/20:1", "EID"),
  "SHexCer 18:1(4);O2/20:1(9)(12OH)" %in%
    lipids("SHexCer 18:1(4);O2/20:1(9);O", "EID"),
  identical(lipids("SHexCer 18:1(4);O2/20:1(9)(12OH)", "EID"), character()),
  "SHexCer 8:1(4);O2/8:0" %in% lipids("SHexCer 16:1;O2", "EID"),
  is.null(lipids("SHexCer 18:1;O2/20:1", "OAD"))
)

stopifnot(
  identical(names_of(enumerate(18, 2)), c("2,4", "9,11", "10,12", "12,15", "9,12", "6,9")),
  identical(names_of(enumerate(18, 2, 9)), c("9,11", "9,15", "9,12", "6,9")),
  identical(names_of(enumerate(18, 2, 12)), c("10,12", "12,15", "9,12")),
  identical(names_of(enumerate(18, 3, c(6, 12))), c("6,12,15", "6,9,12")),
  identical(names_of(enumerate(18, 2, chain_type = "ether")),
            c("12,15", "9,12", "6,9", "1,15", "1,12", "1,9", "1,6")),
  identical(names_of(enumerate(18, 2, 12, "ether")), c("12,15", "9,12", "1,12")),
  identical(names_of(enumerate(18, 2, 1, "plasmalogen")),
            c("1,15", "1,12", "1,9", "1,6")),
  identical(names_of(enumerate(18, 2, chain_type = "sphingo")),
            "4,14"),
  identical(names_of(enumerate(18, 2, 12, "sphingo")),
            c("4,12", "12,14")),
  identical(names_of(enumerate(18, 3, c(6, 12), "sphingo")),
            c("4,6,12", "6,12,14")),
  identical(enumerate(18, 2, c(9, 12)), list(c(9L, 12L))),
  length(enumerate(6, 2)) == 0L,
  identical(names_of(oxidize(5, 1)), c("2", "3", "4", "5")),
  identical(names_of(oxidize(6, 3, c(1, 3), "sphingo")),
            c("1,3,4", "1,3,5", "1,3,6")),
  identical(names_of(oxidize(5, 1, collision_type = "OAD")), ""),
  inherits(try(enumerate(18, 2, c(9, 9)), silent = TRUE), "try-error")
)

stopifnot(
  identical(oxidize(20, 2, 5L, "acyl", "EID", "curated", c(8L, 11L, 14L)),
            list(c(5L, 6L))),
  identical(oxidize(20, 2, 12L, "acyl", "EID", "curated", c(8L, 11L, 14L)),
            list(NULL)),
  identical(oxidize(20, 5, chain_type = "acyl", hydroxyl_mode = "curated",
                    bond_positions = c(8L, 11L, 14L)), list(NULL)),
  length(lipids("PS 24:0/20:3(8,11,14);O2", "EID", "curated")) == 5L,
  "PS 24:0/20:3(8,11,14)(5OH,6OH)" %in%
    lipids("PS 24:0/20:3(8,11,14);O2", "EID", "curated"),
  "PS 24:0/20:3(5,8,11)(14OH,15OH)" %in%
    lipids("PS 24:0/20:3(5,8,11);O2", "EID", "curated"),
  identical(lipids("PS 24:0/20:3(8,11,14);O6", "EID", "curated"),
            "PS 24:0/20:3(8,11,14);O6"),
  length(lipids("PS 24:0/20:3(8,11,14);O4", "EID", "all")) == 3876L,
  identical(lipids("PS 24:0/20:3(8,11,14)(9OH,12OH)", "EID", "curated"),
            character()),
  identical(lipids("PS 24:0/20:3;O2", "OAD", "curated"),
            lipids("PS 24:0/20:3;O2", "OAD", "all")),
  identical(lipids("Cer_NP 18:0;O3/24:1(15)", "EID", "curated"),
            "Cer_NP 18:0(1OH,3OH,4OH)/24:1(15)"),
  identical(lipids("Cer_NP 22:0;O3/24:1(15)", "EID", "curated"),
            "Cer_NP 22:0(1OH,3OH,4OH)/24:1(15)"),
  "LPC 18:1(10)(9OH,12OH,13OH)/0:0" %in% lipids("LPC 18:1;O3", "EID", "curated"),
  "PC 16:0/18:1(10)(9OH,12OH,13OH)" %in% lipids("PC 16:0/18:1;O3", "EID", "curated"),
  "LPC 18:1(10)(9OH,12OH,13OH)/0:0" %in%
    lipids("LPC 18:1(9OH,12OH,13OH)", "EID", "curated"),
  "SHexCer 18:1(4);O2/20:4(5,8,11,14)(20OH)" %in%
    lipids("SHexCer 18:1(4);O2/20:4(5,8,11,14);O", "EID", "curated")
)

stopifnot(
  all(c("LPC 18:2(9,12)/0:0", "LPC 0:0/18:2(9,12)") %in%
        lipids("LPC 18:2", "EID")),
  setequal(lipids("LPC 18:2(9,12)", "EID"),
           c("LPC 18:2(9,12)/0:0", "LPC 0:0/18:2(9,12)")),
  identical(lipids("LPC 18:2(9,12)/0:0", "EID"), character()),
  "LPC 18:2(9,12)" %in% lipids("LPC 18:2(9)", "OAD"),
  "PC 16:0/18:2(9,12)" %in% lipids("PC 16:0_18:2", "EID"),
  "PC 18:2(9,12)/16:0" %in% lipids("PC 16:0_18:2", "EID"),
  "PC 16:0_18:2(9,12)" %in% lipids("PC 16:0_18:2", "OAD"),
  "PC 16:0_18:2(9Z,12)" %in% lipids("PC 16:0_18:2(9Z)", "OAD"),
  "PC 18:2(9Z,12)/16:0" %in% lipids("PC 16:0_18:2(9Z)", "EID"),
  "PC P-18:2(9Z,12)/16:0" %in% lipids("PC P-18:2(9Z)/16:0", "OAD"),
  "PC P-18:2(9Z,12)/16:0" %in% lipids("PC O-18:3(1,9Z)/16:0", "OAD"),
  "PC 16:0_18:1(9)" %in% lipids("PC 34:1", "OAD"),
  "PC 18:0_16:1(9)" %in% lipids("PC 16:1_18:0", "OAD"),
  "PC 18:0_16:1(9)" %in% lipids("PC 34:1", "OAD"),
  !"PC 16:1(9)_18:0" %in% lipids("PC 34:1", "OAD"),
  !any(grepl("(^|[_/])8:", lipids("PC 34:1", "OAD"))),
  "CL 16:0/16:0/16:0/18:1(9)" %in%
    lipids("CL 16:0/16:0/16:0/18:1", "EID"),
  identical(lipids("CL 32:0", "EID"), "CL 8:0/8:0/8:0/8:0"),
  "CE 18:2(9,12)" %in% lipids("CE 18:2", "EID"),
  "PC_d5 18:0_16:1(9)" %in% lipids("PC_d5 34:1", "OAD"),
  "LPC_d5 18:2(9,12)" %in% lipids("LPC_d5 18:2", "OAD"),
  "CE_d7 18:2(9,12)" %in% lipids("CE_d7 18:2", "OAD"),
  is.null(lipids("PC_d5 34:1", "EID")),
  identical(lipids("PC O-18:1_18:0", "OAD"),
            c("PC O-18:1(15)_18:0", "PC O-18:1(12)_18:0",
              "PC O-18:1(9)_18:0", "PC O-18:1(6)_18:0", "PC P-18:0_18:0")),
  "PE P-18:1(9)/16:0" %in% lipids("PE P-18:1/16:0", "OAD"),
  "PC O-18:1(9)_16:0" %in% lipids("PC O-34:1", "OAD"),
  "PC P-18:0_16:0" %in% lipids("PC O-34:1", "OAD"),
  "PC O-16:0_18:1(9)" %in% lipids("PC O-34:1", "OAD"),
  "PC O-18:1(9)/18:0" %in% lipids("PC O-18:1_18:0", "EID"),
  "PC 18:0/O-18:1(9)" %in% lipids("PC O-18:1_18:0", "EID"),
  "PC P-18:0/18:0" %in% lipids("PC O-18:1_18:0", "EID"),
  "PC O-18:1(9)/16:0" %in% lipids("PC O-34:1", "EID"),
  "PE P-18:1(9)/16:0" %in% lipids("PE P-18:1/16:0", "EID"),
  is.null(lipids("TG O-18:1_18:0_18:0", "OAD")),
  "LPC O-18:1(9)/0:0" %in% lipids("LPC O-18:1/0:0", "OAD"),
  "LPE P-18:0/0:0" %in% lipids("LPE O-18:1/0:0", "OAD"),
  identical(lipids("LPC O-18:1(9)/0:0", "OAD"), character()),
  is.null(lipids("LPC O-18:1", "OAD")),
  is.null(lipids("LPC O-18:1/0:0", "EID")),
  identical(lipids("PC 18:1(9Z)/16:0", "EID"), character()),
  "SM 18:1(4);O2/16:1(9)" %in% lipids("SM 18:1;O2/16:1", "OAD"),
  identical(lipids("SM 18:2(4E);O2/16:0", "OAD"), "SM 18:2(4E,14);O2/16:0"),
  identical(lipids("SM 18:2;O2/16:0", "OAD"), "SM 18:2(4,14);O2/16:0"),
  "SM 18:2(4,8);O2/16:1(9)" %in% lipids("SM 18:2(4,8);O2/16:1", "OAD"),
  identical(lipids("SM 18:1(4);O2/16:1(9)", "OAD"), character()),
  "LPC 18:2(9,12);O" %in% lipids("LPC 18:2(9);O", "OAD"),
  "LPC 18:2(9Z,12);O" %in% lipids("LPC 18:2(9Z);O", "OAD"),
  "LPC 18:2(9,12);O2" %in% lipids("LPC 18:2;O2", "OAD"),
  all(c("LPC 18:2(9,12)(9OH)/0:0", "LPC 0:0/18:2(9,12)(9OH)") %in%
        lipids("LPC 18:2(9,12);O", "EID")),
  length(lipids("LPC 18:2(9,12);O", "EID")) == 34L,
  "LPC 18:2(9Z,12)(18OH)/0:0" %in% lipids("LPC 18:2(9Z);O", "EID"),
  "LPE 18:2(9,12)(9OH)" %in% lipids("LPE 18:2(9OH)", "OAD"),
  "LPC 18:2(9,12)(9OH)" %in% lipids("LPC 18:2(9OH)", "OAD"),
  "LPG 18:2(9,12);O" %in% lipids("LPG 18:2;O", "OAD"),
  "LPI 18:2(9Z,12)(9OH)" %in% lipids("LPI 18:2(9Z)(9OH)", "OAD"),
  "LPS 0:0/18:2(9,12);O" %in% lipids("LPS 0:0/18:2;O", "OAD"),
  all(c("LPG 18:2(9,12)(9OH)/0:0", "LPG 0:0/18:2(9,12)(9OH)") %in%
        lipids("LPG 18:2(9,12);O", "EID")),
  "LPI 18:2(9,12)(2OH,18OH)/0:0" %in% lipids("LPI 18:2(9,12);O2/0:0", "EID"),
  "LPS 0:0/18:1(9)(9OH)" %in% lipids("LPS 0:0/18:1(9);O", "EID"),
  identical(lipids("LPS 18:1(9)(9OH)/0:0", "EID"), character()),
  is.null(lipids("LPG O-18:1;O", "EID")),
  inherits(try(lipids("LPI 18:2(9,30);O", "OAD"), silent = TRUE), "try-error"),
  all(c("LPE 18:2(9,12)(9OH)/0:0", "LPE 0:0/18:2(9,12)(9OH)") %in%
        lipids("LPE 18:2(9,12);O", "EID")),
  identical(lipids("LPC 18:2(9,12)(9OH)/0:0", "EID"), character()),
  "LPC 18:0(2OH,18OH)/0:0" %in% lipids("LPC 18:0;O2/0:0", "EID"),
  "PC 16:0/18:2(9,12);O" %in% lipids("PC 16:0/18:2;O", "OAD"),
  "PC 16:0/18:2(9,12)(9OH)" %in% lipids("PC 16:0/18:2;O", "EID"),
  all(c("PE 16:0/18:2(9,12)(9OH)", "PE 18:2(9,12)(9OH)/16:0") %in%
        lipids("PE 16:0_18:2(9,12);O", "EID")),
  "PE 16:0_18:2(9,12);O" %in% lipids("PE 16:0_18:2;O", "OAD"),
  "PC 16:0/18:2(9Z,12)(9OH,15OH)" %in% lipids("PC 16:0/18:2(9Z)(9OH,15OH)", "EID"),
  identical(lipids("PC 16:0/18:2(9,12)(9OH)", "EID"), character()),
  all(c("PC 8:0/8:0(2OH)", "PC 8:0(2OH)/8:0") %in%
        lipids("PC 16:0;O", "EID")),
  length(lipids("PC 16:0;O", "EID")) == 14L,
  length(lipids("PC 16:0;O2", "EID")) == 91L,
  all(c("PC 8:0(2OH)/8:0(3OH)", "PC 8:0/8:0(2OH,3OH)") %in%
        lipids("PC 16:0;O2", "EID")),
  "PC 8:0/8:1(5)(2OH)" %in% lipids("PC 16:1;O", "EID"),
  "PC 12:0_12:1(9);O" %in% lipids("PC 24:1;O", "OAD"),
  identical(lipids("PE 24:0;O", "OAD"), "PE 12:0_12:0;O"),
  setequal(lipids("PC 24:0;O2", "OAD"),
           c("PC 12:0_12:0;O2", "PC 12:0;O_12:0;O")),
  "PG 16:0_18:1(9);O" %in% lipids("PG 16:0_18:1;O", "OAD"),
  "PI 16:0/18:1(9)(2OH)" %in% lipids("PI 16:0/18:1(9);O", "EID"),
  "PS 8:0/8:1(5)(2OH)" %in% lipids("PS 16:1;O", "EID"),
  "PG 12:0_12:1(9);O" %in% lipids("PG 24:1;O", "OAD"),
  "PI 12:0_12:1(9);O" %in% lipids("PI 24:1;O", "OAD"),
  "PS 12:0_12:1(9);O" %in% lipids("PS 24:1;O", "OAD"),
  "PA 12:0_12:1(9);O" %in% lipids("PA 24:1;O", "OAD"),
  "DG 12:0_12:1(9);O" %in% lipids("DG 24:1;O", "OAD"),
  "DG 16:0/18:1(9)(9OH)" %in% lipids("DG 16:0/18:1(9);O", "EID"),
  all(c("DG 8:0/8:0(2OH)", "DG 8:0(2OH)/8:0") %in% lipids("DG 16:0;O", "EID")),
  "TG 16:0_18:0_18:1(9);O" %in% lipids("TG 16:0_18:0_18:1;O", "OAD"),
  all(c("TG 16:0/18:0/18:1(9)(9OH)", "TG 18:1(9)(9OH)/16:0/18:0",
        "TG 18:0/18:1(9)(9OH)/16:0") %in%
        lipids("TG 16:0_18:0_18:1(9);O", "EID")),
  "TG 16:0/18:0/18:1(9)(9OH)" %in% lipids("TG 16:0/18:0/18:1(9);O", "EID"),
  identical(lipids("TG 16:0/18:0/18:1(9)(9OH)", "EID"), character()),
  "TG 12:0_12:0_12:1(9);O" %in% lipids("TG 36:1;O", "OAD"),
  setequal(lipids("TG 36:0;O2", "OAD"),
           c("TG 12:0_12:0_12:0;O2", "TG 12:0_12:0;O_12:0;O")),
  length(lipids("TG 24:0;O", "EID")) == 21L,
  is.null(lipids("TG 35:1;O", "OAD")),
  is.null(lipids("TG O-16:0/18:0/18:1;O", "OAD")),
  inherits(try(lipids("TG 16:0/18:0/18:1(30);O", "OAD"), silent = TRUE), "try-error"),
  "PA 16:0/18:1(9)(9OH)" %in% lipids("PA 16:0/18:1(9);O", "EID"),
  all(c("PA 8:0/8:0(2OH)", "PA 8:0(2OH)/8:0") %in% lipids("PA 16:0;O", "EID")),
  "LPA 18:2(9,12);O" %in% lipids("LPA 18:2;O", "OAD"),
  "LPA 0:0/18:2(9,12)(9OH)" %in% lipids("LPA 0:0/18:2(9OH)", "OAD"),
  is.null(lipids("LPA 18:2;O", "EID")),
  is.null(lipids("PA O-16:0/18:1;O", "OAD")),
  is.null(lipids("PG O-16:0/18:1;O", "OAD")),
  "PC O-12:0_12:1(9);O" %in% lipids("PC O-24:1;O", "OAD"),
  "PC P-12:0;O_12:0" %in% lipids("PC O-24:1;O", "OAD"),
  "PE P-8:0(2OH)/8:0" %in% lipids("PE P-16:0;O", "EID"),
  is.null(lipids("PC 23:1;O", "OAD")),
  "PC O-16:0/18:2(9,12);O" %in% lipids("PC O-16:0/18:2;O", "OAD"),
  "PC P-18:0_16:0;O" %in% lipids("PC O-18:1_16:0;O", "OAD"),
  "PE P-18:1(9)(2OH)/16:0" %in% lipids("PE P-18:1(2OH)/16:0", "OAD"),
  all(c("PC O-18:1(9)/16:0(9OH)", "PC 16:0(9OH)/O-18:1(9)") %in%
        lipids("PC O-18:1(9)_16:0;O", "EID")),
  "EtherPE O-18:1(9)(9OH)/16:0" %in%
    lipids("EtherPE O-18:1(9);O/16:0", "EID"),
  "PC P-18:0/16:1(9)(2OH)" %in%
    lipids("PC O-18:1(1)/16:1(2OH)", "EID"),
  is.null(lipids("PC O-16:0/O-18:2;O", "OAD")),
  inherits(try(lipids("PC 16:0/18:2(9,30);O", "OAD"), silent = TRUE), "try-error"),
  "SM 18:1(4);O2/16:1(9)" %in% lipids("SM 18:1;O2/16:1", "EID"),
  all(c("SM 18:1(4);O2/16:0", "SM 18:1(14);O2/16:0",
        "SM 18:0;O2/16:1(9)") %in% lipids("SM 34:1;O2", "EID")),
  "SM 12:0;O2/12:1(9)" %in% lipids("SM 24:1;O2", "OAD"),
  "SM_d9 18:1(4);O2/16:1(9)" %in% lipids("SM_d9 18:1;O2/16:1", "OAD"),
  "SM_d9 12:0;O2/12:1(9)" %in% lipids("SM_d9 24:1;O2", "OAD"),
  "Cer_NS_d7 18:1(4);O2/16:1(9)" %in% lipids("Cer_NS_d7 18:1;O2/16:1", "OAD"),
  "Cer_NS_d7 12:1(4);O2/12:0" %in% lipids("Cer_NS_d7 24:1;O2", "OAD"),
  is.null(lipids("Cer_NS_d7 18:0;O2/16:1", "OAD")),
  is.null(lipids("SM_d9 18:1;O2/16:1", "EID")),
  is.null(lipids("SM 23:1;O2", "OAD")),
  setequal(lipids("SM 18:1(1OH,3OH)/16:1(9)", "EID"),
           c("SM 18:1(4)(1OH,3OH)/16:1(9)",
             "SM 18:1(14)(1OH,3OH)/16:1(9)")),
  is.null(lipids("SM 18:1;O3/16:1", "OAD")),
  is.null(lipids("SM 18:1/16:0", "OAD")),
  "Cer 18:1(4);O2/16:1(9)" %in% lipids("Cer 18:1;O2/16:1", "OAD"),
  "Cer_NS 18:1(4);O2/16:1(9)" %in% lipids("Cer_NS 18:1;O2/16:1", "EID"),
  "Cer_NDS 18:0;O2/16:1(9)" %in% lipids("Cer_NDS 18:0;O2/16:1", "OAD"),
  "Cer_AS 18:1(4);O2/16:1(9)(2OH)" %in%
    lipids("Cer_AS 18:1;O2/16:1(2OH)", "EID"),
  "Cer_BDS 18:0;O2/16:1(9)(3OH)" %in%
    lipids("Cer_BDS 18:0;O2/16:1(3OH)", "EID"),
  "Cer 18:1(4);O2/16:1(9)(2OH)" %in%
    lipids("Cer 18:1;O2/16:1(2OH)", "EID"),
  is.null(lipids("Cer_AS 18:1;O2/16:1(3OH)", "EID")),
  "Cer_AS 18:1(4);O2/16:1(9)(2OH)" %in%
    lipids("Cer_AS 18:1;O2/16:1(2OH)", "OAD"),
  "Cer_BS 18:1(4);O2/16:1(9)(3OH)" %in%
    lipids("Cer_BS 18:1;O2/16:1(3OH)", "OAD"),
  "Cer_ADS 12:0;O2/12:1(9)(2OH)" %in% lipids("Cer_ADS 24:1;O3", "OAD"),
  "Cer_BDS 12:0;O2/12:0(3OH)" %in% lipids("Cer_BDS 24:0;O3", "OAD"),
  "Cer_AS 18:1(14);O2/16:0(2OH)" %in% lipids("Cer_AS 34:1;O3", "EID"),
  "Cer_BS 18:1(14);O2/16:0(3OH)" %in% lipids("Cer_BS 34:1;O3", "OAD"),
  is.null(lipids("Cer_BS 24:0;O3", "OAD")),
  is.null(lipids("Cer_NS 18:0;O2/16:1", "OAD")),
  is.null(lipids("Cer_NDS 18:1;O2/16:1", "EID")),
  all(c("Cer 8:1(4);O2/8:0", "Cer 8:0;O2/8:1(5)") %in%
        lipids("Cer 16:1;O2", "EID")),
  "Cer_NS 8:1(4);O2/8:0" %in% lipids("Cer_NS 16:1;O2", "EID"),
  "Cer_NDS 8:0;O2/8:1(5)" %in% lipids("Cer_NDS 16:1;O2", "EID"),
  !any(grepl("^Cer_NS [0-9]+:0;O2/", lipids("Cer_NS 16:1;O2", "EID"))),
  !any(grepl("^Cer_NDS [0-9]+:[1-9]", lipids("Cer_NDS 16:1;O2", "EID"))),
  all(c("Cer 12:1(4);O2/12:0", "Cer 12:0;O2/12:1(9)") %in%
        lipids("Cer 24:1;O2", "OAD")),
  "Cer_NS 12:1(4);O2/12:0" %in% lipids("Cer_NS 24:1;O2", "OAD"),
  "Cer_NDS 12:0;O2/12:1(9)" %in% lipids("Cer_NDS 24:1;O2", "OAD"),
  is.null(lipids("Cer 16:1;O2", "OAD")),
  is.null(lipids("Cer 24:1;O3", "OAD")),
  is.null(lipids("Cer 18:1;O2/16:1;O", "EID"))
)

stopifnot(
  "Cer_NP 18:0(1OH,3OH,4OH)/16:1(9)" %in%
    lipids("Cer_NP 18:0;O3/16:1", "EID"),
  "Cer_AP 18:0(1OH,3OH,4OH)/16:1(9)(2OH)" %in%
    lipids("Cer_AP 18:0;O3/16:1(2OH)", "EID"),
  "Cer_AP 8:0(1OH,3OH,4OH)/8:1(5)(2OH)" %in%
    lipids("Cer_AP 16:1;O4", "EID"),
  length(lipids("Cer_NP 18:0(1OH,3OH,5OH)/16:1(9)", "EID")) == 0L,
  is.null(lipids("Cer_AP 18:0;O3/16:1", "EID")),
  "Cer_NP 18:0;O3/16:1(9)" %in% lipids("Cer_NP 18:0;O3/16:1", "OAD"),
  "Cer_AP 12:0;O3/12:1(9)(2OH)" %in% lipids("Cer_AP 24:1;O4", "OAD"),
  "Cer_NP 12:0;O3/12:0" %in% lipids("Cer_NP 24:0;O3", "OAD"),
  "Cer_ABP 18:0(1OH,3OH,4OH)/16:1(9)(2OH,3OH)" %in%
    lipids("Cer_ABP 18:0;O3/16:1(2OH,3OH)", "EID"),
  "Cer_ABP 18:0;O3/16:1(9)(2OH,3OH)" %in%
    lipids("Cer_ABP 18:0;O3/16:1(2OH,3OH)", "OAD"),
  "Cer_ABP 8:0(1OH,3OH,4OH)/8:1(5)(2OH,3OH)" %in%
    lipids("Cer_ABP 16:1;O5", "EID"),
  is.null(lipids("Cer_ABP 18:0;O3/16:1(2OH)", "EID")),
  is.null(lipids("Cer_ABP 23:1;O5", "OAD"))
)
stopifnot(
  "HexCer_NS 18:1(4);O2/16:1(9)" %in%
    lipids("HexCer_NS 18:1;O2/16:1", "EID"),
  "HexCer_NS 8:1(4);O2/8:0" %in% lipids("HexCer_NS 16:1;O2", "EID"),
  "HexCer_NDS 18:0;O2/16:1(9)" %in% lipids("HexCer_NDS 18:0;O2/16:1", "EID"),
  "HexCer_NDS 8:0;O2/8:1(5)" %in% lipids("HexCer_NDS 16:1;O2", "EID"),
  is.null(lipids("HexCer_NDS 18:1;O2/16:0", "EID")),
  is.null(lipids("HexCer_NS 18:0;O2/16:1", "EID")),
  is.null(lipids("HexCer_NS 18:1;O2/16:1", "OAD"))
)

local({
  previous <- options(OptiLCMS.lipid_bond_rules = "plant")
  on.exit(options(previous), add = TRUE)
  plant <- get(".lipid_curated_hydroxyls_plant", envir = env)
  overrides <- get(".lipid_curated_hydroxyls_plant_only", envir = env)
  stopifnot(
    identical(plant[names(overrides)], overrides),
    any(vapply(enumerate(18L, 3L, c(5L, 9L)), identical, logical(1L), c(5L, 9L, 12L))),
    !3L %in% unlist(enumerate(16L, 1L)),
    !any(grepl("(3E)", lipids("PC 18:0/16:1", "EID"), fixed = TRUE)),
    "PG 18:0/16:1(3E)" %in% lipids("PG 18:0/16:1", "EID"),
    "PG 18:0_16:1(3E)" %in% lipids("PG 18:0_16:1", "OAD"),
    !any(grepl("(3E)", lipids("PG 16:1/18:0", "OAD"), fixed = TRUE)),
    any(grepl("/16:1(3E)", lipids("PG 16:1_18:0;O", "EID", "curated"), fixed = TRUE)),
    !any(startsWith(lipids("PG 16:1_16:1", "EID"), "PG 16:1(3E)/")),
    !"PG 16:1(3E)_16:1(3E)" %in% lipids("PG 16:1_16:1", "OAD"),
    identical(lipids("SM 18:2;O2/16:0", "EID"), "SM 18:2(4,8);O2/16:0"),
    "5,11" %in% names_of(enumerate(20L, 2L)),
    "5,11,14" %in% names_of(enumerate(20L, 3L)),
    "5,11,14,17" %in% names_of(enumerate(20L, 4L)),
    !anyDuplicated(enumerate(24L, 3L)),
    "LPC 18:1(9)(12OH)/0:0" %in% lipids("LPC 18:1(9);O", "EID", "curated"),
    "LPC 20:2(5,11)(4OH)/0:0" %in% lipids("LPC 20:2;O", "EID", "curated"),
    "LPC 18:2(9,15)(12OH)/0:0" %in% lipids("LPC 18:2;O", "EID", "curated"),
    "LPC 20:2(11,17)(14OH)/0:0" %in% lipids("LPC 20:2;O", "EID", "curated"),
    identical(lipids("Cer_NP 18:1(8Z);O3/16:0", "EID", "curated"),
              "Cer_NP 18:1(8Z)(1OH,3OH,4OH)/16:0"),
    "Cer_NP 18:1(8)(1OH,3OH,4OH)/16:0" %in%
      lipids("Cer_NP 18:1;O3/16:0", "EID", "curated")
  )
  options(OptiLCMS.lipid_bond_rules = "mammalian")
  stopifnot(
    !3L %in% unlist(enumerate(16L, 1L)),
    !"PG 18:0/16:1(3E)" %in% lipids("PG 18:0/16:1", "EID"),
    !"LPC 18:1(9)(12OH)/0:0" %in% lipids("LPC 18:1(9);O", "EID", "curated"),
    !"5,9" %in% names_of(enumerate(26L, 2L)),
    !"LPC 26:2(5,9)(2OH)/0:0" %in% lipids("LPC 26:2;O", "EID", "curated"),
    "LPC 26:2(5Z,9Z)(2OH)/0:0" %in% lipids("LPC 26:2(5Z,9Z)(2OH)", "EID", "curated"),
    "LPC 22:6(5,7,9,13,15,19)(4OH,11OH,17OH)/0:0" %in%
      lipids("LPC 22:6;O3", "EID", "curated"),
    "LPC 22:6(6,8,10,13,15,19)(4OH,5OH,17OH)/0:0" %in%
      lipids("LPC 22:6;O3", "EID", "curated")
  )
})

build_hydroxyl_dict <- get(".build_hydroxyl_dict", envir = env)
terminal <- build_hydroxyl_dict(list(), list(`24` = c("22", "23", "24")), 24L)
stopifnot(
  !length(build_hydroxyl_dict(list(), list(), 23L)),
  !any(grepl("^acyl:24:24:", names(terminal))),
  identical(terminal[["acyl:24:23:1"]], list(2L, 3L, 22L)),
  "acyl:24:23:1" %in% attr(terminal, "generated_keys"),
  all(lengths(terminal[["acyl:24:22:2"]]) == 2L),
  all(vapply(terminal[["acyl:24:22:2"]], anyDuplicated, integer(1L)) == 0L)
)

cat("Lipid isomer chain-generation checks passed\n")
