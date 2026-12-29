# A blank group is recognised in any case, and a blank with few features does not stop the run.
library(OptiLCMS)
is_blank <- getFromNamespace(".ov_is_blank_group", "OptiLCMS")
stopifnot(all(is_blank(c("BLANK", "Blank", "blanks", "BLK", "Blank_1", " Blank ", "Solvent blank", "process-blank"))))
stopifnot(!any(is_blank(c("QC", "Control", "Blanket", "Unblanked", "Sample", "MS2", "", NA)) %in% TRUE))

subtract <- getFromNamespace("PerformBlankSubstraction", "OptiLCMS")
DF <- getFromNamespace("DataFrame", "S4Vectors")
for (n in c(0, 1, 3, 4, 40)) {
  # n features are in the blank (sample 1), 5 are not; samples 2 and 3 are regular samples
  m <- n + 5L; k <- 0L; rows <- list(); idx <- vector("list", m)
  for (i in seq_len(m)) for (s in if (i <= n) 1:3 else 2:3) {
    k <- k + 1L; idx[[i]] <- c(idx[[i]], k); rows[[k]] <- c(into = if (s == 1) 100 else 100 * i, sample = s)
  }
  g <- DF(mzmed = seq_len(m), BLANK = as.numeric(seq_len(m) <= n), Control = 2)
  g$peakidx <- idx; rownames(g) <- paste0("FT", seq_len(m))
  x <- new("mSet")
  x@params <- list(BlankSub = TRUE)
  x@peakgrouping <- list(g)
  x@peakpicking <- list(chromPeaks = do.call(rbind, rows), chromPeakData = DF(ms_level = rep(1L, k)))
  r <- new(getClass("OnDiskMSnExp", where = asNamespace("MSnbase")))
  r@phenoData <- new(getClass("NAnnotatedDataFrame", where = asNamespace("MSnbase")),
                     data.frame(sample_name = c("b", "x", "y"), sample_group = c("BLANK", "Control", "Control")))
  x@rawOnDisk <- r
  kept <- nrow(subtract(x)@peakgrouping[[1]])
  stopifnot(kept >= 5, kept <= m)
}
cat("blank group tests passed\n")
