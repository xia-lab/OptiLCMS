# From the package root, run Rscript data-raw/asari_databases.R /path/to/asari/asari/db
# Asari 2.1.22 (70e849b), Shuzhao Li and contributors. See inst/ASARI-LICENSE.
# The blood library contains example compounds from CSM. The HILIC library
# contains positive-mode authentic standards from the Li lab.
source_dir <- commandArgs(trailingOnly = TRUE)
stopifnot(length(source_dir) == 1L)
dir.create("inst/extdata", recursive = TRUE, showWarnings = FALSE)
for (library_name in c("core_blood_metabolites_20250212", "v3_authlib2024_hilicpos")) {
    path <- file.path(source_dir, paste0(library_name, ".json"))
    lines <- readLines(path, encoding = "UTF-8", warn = FALSE)
    # Missing fields can be encoded as bare Python NaN values.
    lines <- sub('("[^"]+":[[:space:]]*)NaN,', '\\1null,', lines)
    entries <- jsonlite::fromJSON(paste(lines, collapse = "\n"))
    stopifnot(is.data.frame(entries), !anyNA(entries$id), !anyDuplicated(entries$id))
    saveRDS(entries, file.path("inst/extdata", paste0(library_name, ".rds")),
            compress = "xz", version = 2)
}
