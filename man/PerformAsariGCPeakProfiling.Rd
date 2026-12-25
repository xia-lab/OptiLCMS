\name{PerformAsariGCPeakProfiling}
\alias{PerformAsariGCPeakProfiling}
\title{Profile GC-MS peaks with Asari}
\usage{
PerformAsariGCPeakProfiling(mSet, Params = NULL, ncore = 1L,
    sample_order = "auto", kovats = NULL)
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
\item{kovats}{Optional tab-separated file with a header or data frame.
The first two columns give alkane retention index and measured time in minutes.
Can also be supplied as \code{Params$kovats}.}
}
\description{Profile centroided GC-MS data using the Asari GC process workflow.}
\details{
See \code{\link{PerformAsariPeakProfiling}} for profiling settings and defaults.
Replicate standard times are combined by median. Standards with non-increasing
times are discarded. Retention indices are interpolated linearly and extrapolation
is capped at 100 index units beyond either end. Feature times remain in seconds.
GC pseudospectrum deconvolution and library searching are separate steps.
}
\value{A profiled mSet. With standards, \code{peakfilling$asari$features} includes
RI after detection_counts and \code{peakfilling$asari$kovats} stores the fitted model.}
