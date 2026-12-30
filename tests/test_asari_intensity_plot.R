library(OptiLCMS)

# Exercise saved feature areas independently of chromatograms or annotations.
m <- new("mSet")
m@peakfilling$asari <- list(area = cbind(
    sample_one = c(0, 2, 4, 8, NA_real_),
    sample_two = c(Inf, 0, 0, 0, 0),
    sample_three = c(1, 16, 0, 0, 0)))
img <- tempfile(fileext = ".png")
before <- dev.cur()
result <- PlotAsariSpectraIntensityStatistics(m, img)
stopifnot(file.size(img) > 0, identical(before, dev.cur()),
          identical(result$names, colnames(m@peakfilling$asari$area)),
          all(result$n == c(3, 0, 2)), result$stats[3,1] == 2,
          result$stats[3,3] == 2, all(is.na(result$stats[,2])))
pdf(tempfile(fileext = ".pdf"))
margin <- par("mar")
stopifnot(identical(PlotAsariSpectraIntensityStatistics(m), result),
          identical(par("mar"), margin))
dev.off()
m@peakfilling$asari$area[] <- 0
stopifnot(inherits(try(PlotAsariSpectraIntensityStatistics(m), silent = TRUE), "try-error"),
          inherits(try(PlotAsariSpectraIntensityStatistics(new("mSet")), silent = TRUE), "try-error"))

folder <- Sys.getenv("ASARI_MZML_DIR")
if (nzchar(folder)) {
    profiled <- PerformAsariPeakProfiling(folder)
    pdf(tempfile(fileext = ".pdf"))
    a <- PlotAsariSpectraIntensityStatistics(profiled)
    standard <- PlotSpectraIntensityStatistics(profiled)
    dev.off()
    area <- profiled@peakfilling$asari$area
    stopifnot(identical(a$names, colnames(area)), all(a$n == colSums(area > 0)),
              identical(a$stats, standard$stats))
}
