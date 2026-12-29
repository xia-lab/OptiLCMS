Changes after version 1.9.3
+ Blank samples are recognised whatever the case of their group label ("Blank", "blanks", "BLK", "Solvent blank"): blank subtraction looked for "BLANK" exactly and was skipped otherwise.
+ Blank subtraction no longer stops the run when the blank has fewer than four features: the fold change of 10 is used.

Changes in version 1.9.3 (2026-11-16)
+ Network annotation (PerformExpNetAnalysis): each isotope edge is scored against the theoretical ratio of its own formula, not the first edge's; a dataset without isotope edges no longer stops with an error.

Changes in version 1.9.2 (2026-11-11)
+ Peak grouping across samples uses an m/z tolerance in ppm instead of fixed 0.25 Da slices: SetPeakParam(group_ppm = ), by default the ppm of the peak picking, else 10. The binSize argument and the Da slices are removed; a parameter set with no positive tolerance stops PerformPeakGrouping with a message.
+ The MS/MS targets taken from an MS1 result are the features' own m/z, not the extent of their peak groups, and the library is searched at that m/z within ppm1.
+ Waters spectra: WatersLockMassScanIds() gives the LockSpray reference scans of an mzML file and WriteMzMLWithoutLockMass() writes a copy without them, for a program that reads every MS1 scan (asari); the MS1 import goes on when the BPI and TIC overview plots cannot be drawn for a file the reader cannot decode.

Changes in version 0.99.0 (2021-07-15)
+ Initialized and Submitted to Bioconductor
