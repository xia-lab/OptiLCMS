library(OptiLCMS)

# Sparse consensus indices, an unmatched feature and a blank library entry
# must not shift the feature or library rank used for subsequent plots.
local({
    out <- tempfile("mirror-")
    dir.create(out)
    previous <- setwd(out)
    on.exit(setwd(previous))
    x <- new("mSet")
    x@MSnData <- list(acquisitionMode = "DDA", dims_dda = list(independent = TRUE),
                      peak_mtx = cbind(c(80, 95, 100, 125, 125), c(80, 95, 100, 125, 125),
                                       NA_real_, NA_real_))
    observed <- cbind(c(50, 75), c(100, 50))
    hit <- list(MS2Pekas = c("", "50  100\n50.0002\t80\n75\t50\n"),
                Compounds = c("A", "B"), Database = c("demo", "demo"), Scores = c(90, 80))
    x@MSnResults <- list(Concensus_spec = list(c(2L, 3L, 4L), rep(list(list(observed)), 3)),
                          DBAnnoteRes = list(list(), list(hit), list(hit)))
    device <- dev.cur()
    files <- PerformMirrorPlotting(x, ppm = 15, dpi = 72)
    stopifnot(identical(files, paste0("mirrorplot_DI_feature", 4:5, "_mz125.000000_72_2.png")),
              all(file.size(files) > 0), identical(dev.cur(), device))
    pdf(NULL)
    tryCatch(stopifnot(!length(PerformMirrorPlotting(x, display_plot = TRUE))),
             finally = dev.off())
    stopifnot(identical(dev.cur(), device), length(list.files()) == 2L)

    # A fragment with two reference matches still gets a marker.
    p <- OptiLCMS:::MirrorPlotting(observed, OptiLCMS:::parse_ms2peaks(hit$MS2Pekas[2]), ppm = 15)
    stopifnot(all(is.finite(p$layers[[3]]$data$star_intensity)))
    x@MSnResults$DBAnnoteRes[[2]][[1]]$MS2Pekas <- NULL
    stopifnot(grepl("type = 0L", try(PerformMirrorPlotting(x), silent = TRUE)))

    # The LC-DDA midpoint uses both bounds. LC-DIA stores a list of targets.
    x@MSnData$dims_dda <- NULL
    x@MSnResults$Concensus_spec <- list(1L, list(list(observed)))
    x@MSnResults$DBAnnoteRes <- list(list(list(MS2Peaks = "50 100", Compounds = "B",
                                               Scores = 90, Database = "demo")))
    x@MSnData$peak_mtx <- rbind(c(80, 80, 0, 10), c(99, 101, 10, 20))
    dda <- PerformMirrorPlotting(x, format = "pdf")
    x@MSnData$acquisitionMode <- "DIA"
    x@MSnData$peak_mtx <- list(c(80, 79, 81, 5), c(105, 104, 106, 20))
    dia <- PerformMirrorPlotting(x, format = "pdf")
    stopifnot(identical(dda, "mirrorplot_100_15_300_1.pdf"),
              identical(dia, "mirrorplot_105_20_300_1.pdf"),
              all(file.size(c(dda, dia)) > 0))
})
