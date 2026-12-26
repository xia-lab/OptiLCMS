# MS-DIAL accurate-mass suggestions (tag 5xx or name prefix) are not counted as annotations.
suppressMessages(library(OptiLCMS))
h <- c("Alignment ID", "Average Rt(min)", "Average Mz", "Metabolite name", "Adduct type", "Formula",
       "Ontology", "MS/MS matched", "Annotation tag (VS1.0)")
rows <- list(c(0, 1, 760.58, "PC 34:1", "[M+H]+", "C42H82NO8P", "PC", "True", 430),
             c(1, 2, 786.60, "no MS2: PC 36:2", "[M+H]+", "C44H84NO8P", "PC", "False", 530),
             c(2, 3, 788.61, "PC 36:1", "[M+H]+", "C44H86NO8P", "PC", "False", 530),
             c(3, 4, 500.10, "Unknown", "[M+H]+", "null", "null", "False", 999))
run <- function(cols) {
  f <- tempfile(fileext = ".txt")
  writeLines(c("Class\tA", vapply(c(list(h), rows), function(x) paste(x[cols], collapse = "\t"), "")), f)
  suppressMessages(PerformMSDIALLidpidSummary(f, output_file = tempfile(fileext = ".csv"), plot = FALSE))
}
x <- run(seq_along(h))
stopifnot(identical(x$level, c("Level 2a/3a", "m/z only", "m/z only", "Level 5")),
          identical(x$annotation, c("PC 34:1", "", "", "")),
          identical(x$suggestion, c("", "PC 36:2", "PC 36:1", "")))
# without the tag column only the name prefix can be used
stopifnot(identical(run(1:8)$level, c("Level 2a/3a", "m/z only", "Level 3b", "Level 5")))
cat("MS-DIAL summary tests passed\n")
