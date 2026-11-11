# WriteMzMLWithoutLockMass: the named spectra are left out, the rest are numbered again from 0, the spectrum count is corrected and
# the index is dropped. Run from the package root: Rscript tests/test_lockmass_copy.R (sources the one file; no compiled code needed).
ok <- function(label, cond) { if (!isTRUE(cond)) stop("FAIL: ", label, call. = FALSE); cat("ok:", label, "\n") }
MessageOutput <- function(...) invisible(NULL)
src <- parse("R/Spectra_import.R")
for (e in src) if (is.call(e) && identical(e[[1]], as.name("<-")) && as.character(e[[2]]) %in% c(".lockMassScans", "WriteMzMLWithoutLockMass")) eval(e)

spec <- function(i, id) c(sprintf('      <spectrum index="%d" id="%s" defaultArrayLength="2">', i, id), '        <binary>AAAA</binary>', '      </spectrum>')
ids <- c("function=1 process=0 scan=1", "function=2 process=0 scan=1", "function=1 process=0 scan=2", "function=2 process=0 scan=2", "function=1 process=0 scan=3")
mz <- c('<indexedmzML>', ' <mzML>', '  <run>', '    <spectrumList count="5">', unlist(Map(spec, 0:4, ids)), '    </spectrumList>', '  </run>', ' </mzML>',
        ' <indexList count="1">', '  <index name="spectrum">', '   <offset idRef="x">10</offset>', '  </index>', ' </indexList>',
        ' <indexListOffset>123</indexListOffset>', ' <fileChecksum>abc</fileChecksum>', '</indexedmzML>')
f <- tempfile(fileext = ".mzML"); d <- tempfile(fileext = ".mzML"); writeLines(mz, f)

n <- WriteMzMLWithoutLockMass(f, d, ids = ids[c(2, 4)])
out <- readLines(d)
ok("two spectra are left out and the number is returned", identical(n, 2L) && sum(grepl("<spectrum ", out, fixed = TRUE)) == 3L)
ok("no lock-mass scan is in the copy", !any(grepl("function=2", out, fixed = TRUE)))
ok("their closing tags and binary went with them", sum(grepl("</spectrum>", out, fixed = TRUE)) == 3L && sum(grepl("<binary>", out, fixed = TRUE)) == 3L)
ok("the kept spectra are numbered 0, 1, 2", identical(sub('^.*index="([0-9]+)".*$', "\\1", grep("<spectrum ", out, fixed = TRUE, value = TRUE)), c("0", "1", "2")))
ok("the spectrum count is corrected", any(grepl('<spectrumList count="3">', out, fixed = TRUE)))
ok("the index is left out", !any(grepl("indexList|<offset |indexedmzML|fileChecksum", out)))
ok("the kept scans are the sample scans, in order", identical(sub('^.* id="([^"]*)".*$', "\\1", grep("<spectrum ", out, fixed = TRUE, value = TRUE)), ids[c(1, 3, 5)]))

d2 <- tempfile(fileext = ".mzML")
ok("a file with nothing to leave out writes nothing and returns 0", identical(WriteMzMLWithoutLockMass(f, d2, ids = character(0)), 0L) && !file.exists(d2))

hd <- data.frame(spectrumId = c(rep("function=1 process=0 scan=1", 40), rep("function=2 process=0 scan=1", 4), rep("function=3 process=0 scan=1", 10)),
                 msLevel = c(rep(1L, 44), rep(2L, 10)), stringsAsFactors = FALSE)
ok("the rule: a second MS1 function with under a quarter of the scans is the lock-mass channel", identical(.lockMassScans(hd), 41:44))
hd$spectrumId <- sub("^function=", "controllerType=0 controllerNumber=", hd$spectrumId)
ok("a file of another vendor has none", length(.lockMassScans(hd)) == 0L)
cat("test_lockmass_copy: all checks passed\n")
