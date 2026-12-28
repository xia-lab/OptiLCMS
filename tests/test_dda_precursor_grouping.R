library(OptiLCMS)

run_dda <- getFromNamespace("PerformDDADeco", "OptiLCMS")

scan_rts <- c(6, 1, 5, 3, 10)
precursors <- cbind(c(200, 100, 100.5, 100.4, 200.5), rep(100, 5))
peak_matrix <- rbind(
    c(99, 101, 0, 5),
    c(199, 201, 5, 10)
)
scan_ms2 <- lapply(seq_len(nrow(precursors)), function(i) {
    matrix(c(50 + i, 10), ncol = 2L)
})

result <- run_dda(
    peak_matrix, numeric(), scan_rts, list(), scan_ms2, precursors,
    1, 0, 15, 12, 2000, 1000, 1, "", FALSE, FALSE, FALSE, 1L, "test"
)

stopifnot(
    identical(result$FeatureIdx, c(0L, 1L)),
    length(result$Spectra) == 2L,
    identical(as.numeric(result$Spectra[[1]][[1]][, 1]), c(52, 54)),
    identical(as.numeric(result$Spectra[[2]][[1]][, 1]), 51)
)
