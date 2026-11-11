Changes in version 1.9.2 (2026-11-11)
+ Peak grouping across samples uses an m/z tolerance in ppm instead of fixed 0.25 Da slices: SetPeakParam(group_ppm = ), by default the ppm of the peak picking, else 10. The binSize argument and the Da slices are removed; a parameter set with no positive tolerance stops PerformPeakGrouping with a message.
+ The MS/MS targets taken from an MS1 result are the features' own m/z, not the extent of their peak groups, and the library is searched at that m/z within ppm1.

Changes in version 0.99.0 (2021-07-15)
+ Initialized and Submitted to Bioconductor
