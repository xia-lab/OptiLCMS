suppressPackageStartupMessages(library(OptiLCMS))
suppressPackageStartupMessages(library(MSnbase))
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(readr))

local({
  scan_rt <- c(3, 1, 2, 4)
  scan_mz <- list(c(99, 100, 100, 101), c(101, 100, 99),
                  c(99, 101), c(100, 101))
  scan_intensity <- list(c(1, 2, NA, 4), c(4, 3, 1),
                         c(5, 6), c(NaN, NA))
  rt_ranges <- rbind(c(1, 3), c(2, 4), c(5, 6))
  mz_ranges <- rbind(c(100, 100), c(101, 100), c(100, 100))
  stopifnot(identical(OptiLCMS:::eic_scan_indices_cpp(scan_rt, rt_ranges), 1:4))
  actual <- OptiLCMS:::extract_eics_cpp(scan_rt, scan_mz, scan_intensity,
                                        rt_ranges, mz_ranges)
  for (i in seq_len(nrow(rt_ranges))) {
    selected <- which(scan_rt >= rt_ranges[i, 1] & scan_rt <= rt_ranges[i, 2])
    expected <- vapply(selected, function(j) {
      hit <- which(scan_mz[[j]] >= min(mz_ranges[i, ]) &
                     scan_mz[[j]] <= max(mz_ranges[i, ]))
      if (length(hit)) sum(scan_intensity[[j]][hit], na.rm = TRUE) else NA_real_
    }, numeric(1))
    stopifnot(isTRUE(all.equal(actual[[i]]$rtime, scan_rt[selected])),
              isTRUE(all.equal(actual[[i]]$intensity, expected)))
  }

  source_file <- system.file("extdata", "dummyiTRAQ.mzXML", package = "MSnbase")
  if (!nzchar(source_file)) stop("MSnbase example mzXML is unavailable")
  fixture <- tempfile(fileext = ".mzXML")
  dir <- tempfile()
  dir.create(dir)
  old_wd <- getwd()
  on.exit({
    setwd(old_wd)
    unlink(fixture)
    unlink(dir, recursive = TRUE)
  }, add = TRUE)
  writeLines(sub('msLevel="2"', 'msLevel="1"', readLines(source_file, warn = FALSE)),
             fixture)
  files <- c(A = fixture, B = fixture)
  peaks <- data.frame(groupId = rep(1:3, each = 2),
                      sample = rep(c("A", "B"), 3),
                      mz = c(150, 150, 300, 10000, 10000, 10000),
                      rt = rep(1501.7, 6))
  raw <- MSnbase::readMSData(fixture, msLevel = 1, mode = "onDisk")
  setwd(dir)

  for (absolute in c(FALSE, TRUE)) {
    filled <- lapply(names(files), function(sample) {
      sample_peaks <- peaks[peaks$sample == sample, ]
      mz_ranges <- if (absolute) {
        cbind(sample_peaks$mz - 10, sample_peaks$mz + 10)
      } else {
        cbind(sample_peaks$mz * 0.9, sample_peaks$mz * 1.1)
      }
      rt_ranges <- cbind(sample_peaks$rt - 30, sample_peaks$rt + 30)
      chrs <- suppressWarnings(MSnbase::chromatogram(raw, mz = mz_ranges, rt = rt_ranges))
      lapply(seq_len(nrow(sample_peaks)), function(i) {
        chr <- chrs[i]
        int <- MSnbase::intensity(chr)
        rt <- MSnbase::rtime(chr)
        gate <- length(int) - sum(is.na(int)) >= 4 &&
          OptiLCMS:::Find_M_Data(chr, 5, 30)
        if (!gate) return(list(intensity = 0, rtime = 0))
        fit <- approx(MSnbase::intensity(chr) ~ MSnbase::rtime(chr),
                      xout = seq(min(rt), by = 0.2, length.out = 301),
                      yleft = min(int, na.rm = TRUE), yright = min(int, na.rm = TRUE),
                      ties = "ordered")
        list(intensity = fit$y, rtime = fit$x)
      })
    })
    kept <- vapply(seq_len(3), function(i) {
      any(vapply(filled, function(sample) sum(sample[[i]]$intensity, na.rm = TRUE) != 0,
                 logical(1)))
    }, logical(1))
    stopifnot(any(kept), any(!kept))
    actual <- suppressWarnings(OptiLCMS:::Get_Raw_Peaks_N(
      0.1, 30, peaks, files, 1, abs = absolute))
    stopifnot(isTRUE(all.equal(actual@id, unique(peaks$groupId)[kept])))
    for (j in seq_along(actual@id)) {
      i <- which(kept)[j]
      missing <- vapply(filled, function(sample) sum(sample[[i]]$intensity, na.rm = TRUE) == 0,
                        logical(1))
      source <- ifelse(missing, which(!missing)[1], seq_along(files))
      expected_intensity <- setNames(lapply(source, function(k) filled[[k]][[i]]$intensity),
                                     names(files))
      expected_rtime <- setNames(lapply(source, function(k) filled[[k]][[i]]$rtime),
                                 names(files))
      expected_peaks <- peaks[peaks$groupId == actual@id[j], ]
      stopifnot(
        isTRUE(all.equal(actual@intensity_list[[j]], expected_intensity)),
        isTRUE(all.equal(actual@rtime_list[[j]], expected_rtime)),
        isTRUE(all.equal(actual@Mz[[j]], setNames(expected_peaks$mz, names(files)))),
        isTRUE(all.equal(actual@Rt[[j]],
                         setNames(expected_peaks$rt * ifelse(missing, 60, 1), names(files))))
      )
    }
  }
})
