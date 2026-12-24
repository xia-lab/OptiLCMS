\name{PerformAsariPeakProfiling}
\alias{PerformAsariPeakProfiling}
\title{Profile centroided LC-MS data using an Asari-style composite mass map}
\usage{
PerformAsariPeakProfiling(mSet, Params = NULL, ncore = 1L, sample_order = "auto")
}
\arguments{
\item{mSet}{An onDisk mSet, a directory of centroided mzML or mzXML files,
or a character vector of file paths. Directory searches are nonrecursive.
Path input retains onDisk metadata and reads MS1 peaks directly with mzR.}
\item{Params}{Named list of Asari settings. See Details for defaults.}
\item{ncore}{Number of workers for independent sample extraction.}
\item{sample_order}{Mass matching order. The default "auto" uses Asari's
directory order for sorted files in one directory and otherwise keeps the
input order. Use "input", "directory" or a permutation of file indices to
override this. Output columns always follow the imported sample order.}
}
\description{
Profile centroided LC-MS data using an Asari-style composite mass map.
}
\details{
This is a native port of the default LC-MS1 process workflow in Asari 2.1.22
(commit 70e849b). It uses grid Gaussian fitting and sum quantification.
Supply named overrides in Params. The defaults are mz_tolerance_ppm (5,
alias ppm), correction_tolerance_ppm (1), min_timepoints (6),
min_intensity_threshold (1000), min_peak_height (100000), signal_noise_ratio
(2), gaussian_shape (0.5), min_peak_ratio (0.001), and wlen (25 scans).
Unless overridden, min_prominence_threshold is the integer part of 0.33
times min_peak_height and cal_min_peak_height is ten times min_peak_height.

Studies with at most project_sample_number_small (10) samples use sequential
mass matching. Larger studies use centroiding. Both merge_complementary_rows
and merge_split_features default to TRUE. The order of input files can affect
sequential matching. For comparisons, use the same non-reference file order
as the Python run.

With rt_align_on (TRUE), alignment requires more than peak_number_rt_calibration
(20) landmarks. max_retention_shift limits the absolute scan difference
(default effectively unlimited). num_lowess_iterations defaults to 3.
Samples with insufficient landmarks retain the identity scan mapping.
Retention times are reported in seconds. The area matrix follows input file
order. Composite peak_area is measured on the cleaned signal and can differ
from the sum of raw sample areas. This function replaces prior profiling
and annotation results and sets BlankSub to FALSE.
}
\value{
Updated mSet with peak picking, alignment, grouping and filling results.
The peakfilling list includes an asari entry with summed scan intensities
(area, zero for missing signals), composite features and alignment metadata.
}
