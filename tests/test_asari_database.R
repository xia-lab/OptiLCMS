library(OptiLCMS)

# A singly protonated creatinine feature, its 13C isotope and an unmatched ion.
profile <- function(mz, rt = rep(30, length(mz))) {
    m <- new("mSet")
    f <- data.frame(mz = mz, rt = rt, rtmin = rt-1, rtmax = rt+1,
                    peak_area = rev(seq_along(mz))*1e5, parent_masstrack_id = seq_along(mz),
                    id_number = paste0("F", seq_along(mz)), row.names = paste0("FT", seq_along(mz)))
    m@peakfilling$asari <- list(features = f, area = matrix(f$peak_area, ncol = 1,
                                   dimnames = list(rownames(f), "QC")))
    m
}
m <- profile(c(114.0662, 115.0695, 4500))
run <- function(m, ...) PerformAsariPeakAnnotation(m, annotate = TRUE, ...)@peakAnnotation$asari
basic <- PerformAsariPeakAnnotation(m)@peakAnnotation$asari
a <- run(m)
hits <- a$matches
stopifnot(is.null(basic$matches), identical(a$table, basic$table), nrow(a$table) == 3L,
          basename(a$database) == "core_blood_metabolites_20250212.rds",
          nrow(readRDS(a$database)) == 570L, ncol(hits) == 21L,
          all(c("direct", "empCpd") %in% hits$match), !"F3" %in% hits$feature,
          any(hits$identifier == "MDB0000003r1" & hits$feature == "F2" & is.na(hits$ppm)))
direct <- run(m, Params = list(preannotation = FALSE))$matches
stopifnot(all(direct$match == "direct"), all(is.na(direct$empCpd)),
          !any(direct$identifier == "MDB0000003r1" & direct$feature == "F2"))
negative <- run(profile(112.0516), Params = list(mode = "neg"))
stopifnot(any(negative$matches$lib_id == "MDB0000003r1_M-H-"))
rt <- run(profile(c(100.0761, 100.0761), c(49.25, 60)), Params = list(search_algorithm = "rtmz"))
stopifnot(identical(rt$matches$feature, "F1"), rt$matches$delta_rtime == 7.33)
empty <- run(profile(4500))
stopifnot(nrow(empty$matches) == 0, identical(names(empty$matches), names(hits)))
stopifnot(inherits(try(run(m, database_path = tempfile()), silent = TRUE), "try-error"),
          inherits(try(run(m, Params = list(search_algorithm = "other")), silent = TRUE), "try-error"))
if (requireNamespace("jsonlite", quietly = TRUE)) {
    exported <- run(m, output_prefix = tempfile())
    document <- jsonlite::read_json(exported$files[4])
    stopifnot(length(exported$files) == 4L, document$number_of_annotated_features == 2,
              length(document$list_of_features[[1]]$matches) >= 1L,
              nrow(read.delim(exported$files[3])) == nrow(hits))
}

# Use a tiny indexed spectral library to exercise source and polarity filters.
if (nzchar(Sys.which("sqlite3"))) {
    path <- tempfile(fileext = ".sqlite")
    sql <- c("CREATE TABLE GNPS_PosDB (ID INTEGER, CompoundName TEXT, DBID TEXT, PrecursorMZ REAL, PrecursorType TEXT, Formula TEXT, InchiKey TEXT, RetentionTime REAL);",
             "INSERT INTO GNPS_PosDB VALUES (1,'Example','G1',114.0662,'[M+H]+','C4H7N3O','test',30);",
             "INSERT INTO GNPS_PosDB SELECT 2,CompoundName,DBID,PrecursorMZ,PrecursorType,Formula,InchiKey,RetentionTime FROM GNPS_PosDB;",
             "CREATE INDEX mz ON GNPS_PosDB(PrecursorMZ);",
             "CREATE TABLE MoNA_PosDB AS SELECT * FROM GNPS_PosDB WHERE ID=1;",
             "CREATE TABLE GNPS_NegDB AS SELECT * FROM GNPS_PosDB WHERE ID=1;")
    stopifnot(system2("sqlite3", shQuote(path), input = sql) == 0L)
    sql_hits <- run(m, database_path = path, databaseOptions = "gnps")$matches
    stopifnot(nrow(sql_hits) == 2, all(sql_hits$identifier == "G1"),
              identical(sql_hits$match, c("direct", "empCpd")),
              nrow(run(m, database_path = path)$matches) == 4,
              nrow(run(m, database_path = path, databaseOptions = c("gnps", "mona"))$matches) == 4,
              !nrow(run(profile(114.0662, 60), database_path = path,
                        Params = list(search_algorithm = "rtmz"))$matches),
              !nrow(run(profile(4500), database_path = path)$matches),
              inherits(try(run(m, database_path = path, databaseOptions = "missing"),
                           silent = TRUE), "try-error"))
}

# Optional full comparison with an Asari LC run using --preannotation.
feature_path <- Sys.getenv("ASARI_REFERENCE_TABLE")
annotation_path <- Sys.getenv("ASARI_ANNOTATED_TABLE")
if (nzchar(feature_path) && nzchar(annotation_path)) {
    v <- read.delim(feature_path, quote = "", comment.char = "")
    expected <- read.delim(annotation_path, quote = "", comment.char = "", na.strings = "")
    m <- profile(v$mz, v$rtime)
    f <- m@peakfilling$asari$features
    f$id_number <- v$id_number
    f$parent_masstrack_id <- v$parent_masstrack_id
    f$peak_area <- v$peak_area
    m@peakfilling$asari$features <- f
    actual <- run(m)$matches
    stopifnot(identical(names(actual), names(expected)), nrow(actual) == nrow(expected))
    for (key in names(actual)) {
        stopifnot(isTRUE(all.equal(actual[[key]], expected[[key]], tolerance = 1e-12,
                                   check.attributes = FALSE)))
    }
}
