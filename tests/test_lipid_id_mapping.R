library(OptiLCMS)

sqlite_cli <- Sys.which("sqlite3")
if (nzchar(sqlite_cli)) {
database_path <- tempfile(fileext = ".sqlite")
setup <- system2(sqlite_cli, shQuote(database_path), input = c(
  "CREATE TABLE lipids2class (InChIKey TEXT, Pathway_Inputs TEXT, IUPACName TEXT);",
  "INSERT INTO lipids2class VALUES ('KEY-A', 'first', 'lipid A'),",
  "('KEY-A', 'second', 'lipid A'), ('KEY-B', 'third', 'lipid B'),",
  "('KEY-C', NULL, 'lipid C'), ('KEY-''', 'quoted', 'lipid ''quote'''),",
  "(NULL, 'missing key', 'no key');"
))
stopifnot(setup == 0L)
result <- PerformLipidIDMapping(input_id = c("KEY-A", "KEY-A", "KEY-C", "KEY-'", "missing"),
                                database_path = database_path)
result <- result[order(result$InChIKey, result$Pathway_Inputs), , drop = FALSE]
rownames(result) <- NULL
expected <- data.frame(
  InChIKey = c("KEY-'", "KEY-A", "KEY-A", "KEY-C"),
  Pathway_Inputs = c("quoted", "first", "second", NA),
  stringsAsFactors = FALSE
)
stopifnot(identical(result, expected))
name_result <- PerformLipidIDMapping(input_id = c("lipid A", "lipid A", "lipid C", "lipid 'quote'",
                                                  "no key", "missing"),
                                     database_path = database_path, id_type = "Lipid Name")
name_result <- name_result[order(name_result$InChIKey, name_result$Pathway_Inputs), , drop = FALSE]
rownames(name_result) <- NULL
stopifnot(identical(name_result, rbind(expected, data.frame(
  InChIKey = NA_character_, Pathway_Inputs = "missing key", stringsAsFactors = FALSE
))))
stopifnot(nrow(PerformLipidIDMapping("LIPID A", database_path, id_type = "Lipid Name")) == 0L)
stopifnot(nrow(PerformLipidIDMapping(character(), database_path, id_type = "Lipid Name")) == 0L)
stopifnot(inherits(try(PerformLipidIDMapping("lipid A", database_path, id_type = "name"),
                       silent = TRUE), "try-error"))
stopifnot(nrow(PerformLipidIDMapping(character(), database_path)) == 0L)
stopifnot(nrow(PerformLipidIDMapping("missing", database_path)) == 0L)
large_result <- PerformLipidIDMapping(c(paste0("missing-", seq_len(1200)), "KEY-B"),
                                      database_path)
stopifnot(identical(large_result$Pathway_Inputs, "third"))
stopifnot(inherits(try(PerformLipidIDMapping(c("KEY-A", NA), database_path),
                       silent = TRUE), "try-error"))
stopifnot(inherits(try(PerformLipidIDMapping("KEY-A", paste0(database_path, ".missing")),
                       silent = TRUE), "try-error"))
invalid_database <- tempfile(fileext = ".sqlite")
stopifnot(system2(sqlite_cli, shQuote(invalid_database),
                  input = "CREATE TABLE unrelated (value TEXT);") == 0L)
stopifnot(inherits(try(PerformLipidIDMapping("KEY-A", invalid_database),
                       silent = TRUE), "try-error"))
unlink(invalid_database)
unlink(database_path)
} else {
  message("Skipping lipid ID mapping tests: sqlite3 command not found.")
}
