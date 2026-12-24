library(OptiLCMS)

profile <- function(mz, rt, intensity, track = seq_along(mz)) {
    f <- data.frame(mz = mz, rt = rt, rtmin = rt-1, rtmax = rt+1,
                    peak_area = intensity, parent_masstrack_id = track,
                    row.names = paste0("FT", seq_along(mz)))
    m <- new("mSet")
    m@peakfilling$asari <- list(features = f,
        area = matrix(intensity, ncol = 1, dimnames = list(rownames(f), "QC")))
    m
}

# No raw data, no Python and no original Asari IDs are needed.
m <- profile(c(100, 101.0034, 121.9819, 200), c(10, 10, 10, 25), c(100, 20, 40, 12))
saved <- tempfile(fileext = ".rds")
saveRDS(m, saved)
a <- PerformAsariPeakAnnotation(readRDS(saved))
b <- a@peakAnnotation$asari
stopifnot(validObject(a), identical(a@peakfilling, m@peakfilling),
          length(b$empCpds) == 1, nrow(b$empCpds[[1]]$MS1_pseudo_Spectra) == 3,
          identical(b$table$modification, c("M+H+", "M+H+", "Na/H", "M+H+")),
          identical(b$table$isotope, c("M0", "13C/12C", "M0", "M0")),
          b$table$empCpd[4] == "singleton", b$table$neutral_formula_mass[4] == 198.9927,
          identical(a@peakAnnotation$camera_output$QC, unname(m@peakfilling$asari$area[, 1])))

# IDs can skip numbers after Asari filters features. Preserve both keys.
numbered <- m
numbered@peakfilling$asari$features$id_number <- c("F0", "F3", "F7", "F10")
updated <- PerformAsariPeakAnnotation(numbered)
result <- updated@peakAnnotation$asari
stopifnot(identical(result$table$id, c("F0", "F3", "F7", "F10")),
          identical(result$table$id, result$table$id_number),
          identical(result$table$optilcms_id, rownames(m@peakfilling$asari$area)),
          identical(result$empCpds[[1]]$MS1_pseudo_Spectra$id, c("F0", "F3", "F7")),
          identical(updated@peakAnnotation$camera_output, a@peakAnnotation$camera_output))

annotate <- function(m, ...) PerformAsariPeakAnnotation(m, list(...))@peakAnnotation$asari
single <- annotate(profile(200, 10, 30), mode = "neg")
stopifnot(!length(single$empCpds), single$table$modification == "M-H-",
          single$table$neutral_formula_mass == 201.0073)
pair <- profile(c(100, 101.0034), c(10, 11), c(100, 90))
stopifnot(length(annotate(pair)$empCpds) == 1,
          !length(annotate(pair, check_isotope_ratio = TRUE)$empCpds),
          !length(annotate(pair, khipu_rtime_tolerance = 0.5)$empCpds),
          !length(annotate(pair, ppm = 0.2)$empCpds))
labelled <- profile(c(100, 104.0134), c(10, 10), c(10, 100))
traced <- annotate(labelled, khipu_workflow = "tracing", check_isotope_ratio = TRUE)
stopifnot(!length(annotate(labelled)$empCpds), !traced$params$check_isotope_ratio,
          traced$table$isotope[2] == "13C/12C*4")
double <- profile(c(100, 100.5017), c(10, 10), c(100, 40))
stopifnot(all(annotate(double)$table$charge == 2))
# Water loss from one group and addition to another both match FT5.
shared <- profile(c(100, 101.0034, 136.0212, 137.0246, 118.0106),
                  rep(10, 5), c(100, 20, 100, 20, 10))
extended <- annotate(shared)$table
stopifnot(sum(extended$id == "FT5" & extended$extended) == 2)
for (args in list(list(mode = "mixed"), list(ppm = -1), list(check_isotope_ratio = 1),
                  list(khipu_workflow = "other"), list(unknown = 1))) {
    stopifnot(inherits(try(PerformAsariPeakAnnotation(m, args), silent = TRUE), "try-error"))
}
stopifnot(inherits(try(PerformAsariPeakAnnotation(new("mSet")), silent = TRUE), "try-error"))

if (requireNamespace("jsonlite", quietly = TRUE)) {
    prefix <- tempfile()
    exported <- PerformAsariPeakAnnotation(m, output_prefix = prefix)@peakAnnotation$asari
    tab <- read.delim(exported$files[1])
    cp <- jsonlite::read_json(exported$files[2])
    stopifnot(nrow(tab) == 4L, length(cp) == 1L, length(cp[[1]]$MS1_pseudo_Spectra) == 3L,
              identical(cp[[1]]$MS1_pseudo_Spectra[[1]]$id, "FT1"))
}

# Optional comparison with a Python Asari feature table and deconvolution TSV.
features_path <- Sys.getenv("ASARI_REFERENCE_TABLE")
khipu_path <- Sys.getenv("ASARI_KHIPU_TABLE")
if (nzchar(features_path) && nzchar(khipu_path)) {
    v <- read.delim(features_path)
    m <- profile(v$mz, v$rtime, v$peak_area, v$parent_masstrack_id)
    m@peakfilling$asari$features$id_number <- v$id_number
    tab <- annotate(m)$table
    ref <- read.delim(khipu_path, quote = "", comment.char = "")
    stopifnot(nrow(tab) == nrow(ref))
    for (key in names(ref)) stopifnot(all(tab[[key]] == ref[[key]]))
}
