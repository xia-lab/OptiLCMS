library(OptiLCMS)
standards <- data.frame(index = c(900, 800, 800, 1000, 1100), minutes = c(5, 2, 4, 4, 9))
model <- suppressWarnings(OptiLCMS:::.asari_kovats_model(standards))
stopifnot(identical(model$minutes, c(1, 3, 5, 9, 11)),
    identical(suppressWarnings(OptiLCMS:::.asari_gc_ri(60*c(0, 2, 4, 7, 10, 15), model)),
              c(700, 750, 850, 1000, 1150, 1200)),
    inherits(try(OptiLCMS:::.asari_kovats_model(standards[1, ]), silent = TRUE), "try-error"))

folder <- Sys.getenv("ASARI_GC_DIR")
if (nzchar(folder)) {
    m <- PerformAsariGCPeakProfiling(folder)
    b <- m@peakfilling$asari
    stopifnot(validObject(m), m@params$asari$workflow == "GC", is.null(b$features$RI))
    path <- tempfile(fileext = ".tsv")
    write.table(data.frame(index = c(600, 3600), minutes = c(0, 30)), path,
                sep = "\t", row.names = FALSE)
    calibrated <- PerformAsariGCPeakProfiling(m, kovats = path)@peakfilling$asari
    stopifnot(identical(b$area, calibrated$area),
              all(abs(calibrated$features$RI - (600 + b$features$rt * 100/60)) <= 0.005001))
}
