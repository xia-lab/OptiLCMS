\name{PerformAsariGCPeakAnnotation}
\alias{PerformAsariGCPeakAnnotation}
\title{Annotate GC-MS features by Asari reverse library search}
\usage{
PerformAsariGCPeakAnnotation(mSet, database_path, Params = NULL,
                            kovats = NULL, output_prefix = NULL)
}
\arguments{
\item{mSet}{An mSet returned by \code{\link{PerformAsariGCPeakProfiling}}.}
\item{database_path}{Path to a read-only GC SQLite library created by \code{\link{ConvertAsariGCMSPToSQLite}}, or an MSP library with RI or RETENTIONTIME in index units.}
\item{Params}{Named list of search settings. See Details.}
\item{kovats}{Optional alkane standards file or data frame as in GC profiling.
Required if the profile lacks retention indices. Overrides stored indices for this search.}
\item{output_prefix}{Optional path prefix for \code{_Features.tsv} and \code{_empCpds.tsv}, plus annotated pseudospectra in JSON and MSP formats. Export requires jsonlite.}
}
\description{Perform the Asari high-resolution GC reverse search against an MSP library.}
\details{
Library peaks between 50 and 750 m/z above one percent of base intensity
are matched within \code{ms2_tolerance_in_da} (0.005) and \code{ri_tolerance} (30).
Set \code{quant_ion} to \code{"cor"} (highest sum of correlations, default)
or \code{"base"} (largest composite area). The query uses ions correlated
above \code{corr_cutoff} (0.6) in the sample with the strongest quantification ion.
A candidate passes if either \code{score_cutoff_cosine} (0.4) or
\code{score_cutoff_entropy} (0.4) is met. Single-ion matches can be ambiguous.
}
\value{An mSet with previous annotations replaced. The list in
\code{mSet@peakAnnotation$asari} includes feature-level \code{matches},
compound candidates \code{empCpds}, paired query and reference \code{spectra}
keyed by empirical compound ID, and library entry and candidate counts.}
