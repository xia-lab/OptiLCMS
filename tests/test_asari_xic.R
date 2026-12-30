library(OptiLCMS)
stopifnot(inherits(try(PlotAsariXIC(new("mSet"), 1), silent = TRUE), "try-error"))

# Group summaries interpolate onto reference times and include zero feature
# areas in the CV even when the raw MS1 trace shows signal.
x <- list(feature = data.frame(id_number = "F0", mz = 100, rt = 2, rtmin = 1, rtmax = 3),
          area = c(12, 0, 5), labels = c("A", "B", "C"), groups = c("Case","Case","QC"),
          reference = 1L, traces = data.frame(rt = c(1,2,3,1,3,1,2,3),
          intensity = c(0,10,0,2,6,1,4,2), file = rep(1:3,c(3,2,3))))
g <- OptiLCMS:::.asari_xic_plot(x, TRUE, TRUE, TRUE)
stopifnot(identical(g$data$intensity, c(1,7,3,1,4,2)),
          identical(levels(g$data$series), c("Case  (CV 141.4%)","QC")))

folder <- Sys.getenv("ASARI_MZML_DIR")
if (nzchar(folder)) {
    m <- PerformAsariPeakProfiling(folder)
    b <- m@peakfilling$asari
    i <- which.max(b$features$detection_counts)
    f <- b$features[i, ]
    raw <- m@rawOnDisk
    x <- OptiLCMS:::.asari_xic_data(m, f$id_number)
    stopifnot(identical(x$feature, f), identical(x$labels, colnames(b$area)),
              identical(x$area, b$area[i, ]), all(x$groups == "All samples"),
              inherits(try(PlotAsariXIC(m, 0), silent = TRUE), "try-error"))
    # Independently check each plotted scan against the original file.
    check_file <- function(s) {
        h <- mzR::openMSfile(MSnbase::fileNames(raw)[s])
        on.exit(mzR::close(h))
        d <- x$traces[x$traces$file == s, ]
        idx <- match(d$rt, m@peakRTcorrection$adjustedRT[[s]])
        scans <- which(mzR::header(h)$msLevel == 1L)[idx]
        spectra <- mzR::peaks(h, scans)
        if (is.matrix(spectra)) spectra <- list(spectra)
        expected <- vapply(spectra, function(scan) {
            mass <- scan[,1] / (1 + b$mass_shift_ppm[s] * 1e-6)
            max(0, scan[abs(mass / f$mz - 1) * 1e6 <= m@params$asari$mz_tolerance_ppm,2])
        }, numeric(1))
        stopifnot(length(expected) > 0L, all(d$intensity == expected))
    }
    for (s in seq_along(x$labels)) check_file(s)
    output <- tempfile()
    dir.create(output)
    before <- dev.cur()
    title <- PlotAsariXIC(m, i, output_dir = output)
    files <- file.path(output, paste0("EIC_", title, "_", c("sample","group"), "_72.png"))
    stopifnot(all(file.size(files) > 0L), identical(before, dev.cur()))
    pdf(tempfile(fileext = ".pdf"))
    stopifnot(identical(title, PlotAsariXIC(m, rownames(f), TRUE, FALSE,
                                           sample_filled = TRUE, group_filled = FALSE)))
    dev.off()
}
