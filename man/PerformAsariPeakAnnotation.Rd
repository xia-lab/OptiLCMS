\name{PerformAsariPeakAnnotation}
\alias{PerformAsariPeakAnnotation}
\title{Group Asari LC-MS features into empirical compounds}
\usage{
PerformAsariPeakAnnotation(mSet, Params = NULL, output_prefix = NULL)
}
\arguments{
\item{mSet}{An mSet returned by \code{PerformAsariPeakProfiling}, including an object restored with \code{readRDS}.}
\item{Params}{Named list of overrides for \code{mode} (pos or neg),
\code{mz_tolerance_ppm} (5, alias ppm), \code{khipu_rtime_tolerance}
(2 seconds), \code{check_isotope_ratio} (FALSE) and \code{khipu_workflow}
(regular or tracing).}
\item{output_prefix}{Optional path prefix for \code{_list_khipus.tsv} and
\code{_list_khipus.json}. Export requires jsonlite and uses Asari feature
numbers when available. The JSON grid axes contain the observed ions.
Existing files are preserved.}
}
\description{
Group coeluting isotopes and adducts using the LC workflow of Asari
deconvolute, with charge states 1 through 3. No database search or raw
spectrum access is performed.
}
\details{
Polarity defaults to imported metadata, then positive if unavailable.
The regular workflow requires decreasing carbon isotopologue abundances.
Optional ratio tests use composite peak areas. Tracing considers up to twelve
carbon labels and disables the ratio and decreasing-abundance checks.
Input masses and retention times are rounded to the precision of the Asari
feature table. For profiles saved before Asari feature numbers were retained,
OptiLCMS feature IDs break ties.
}
\value{
An updated mSet. The \code{asari} entry in \code{peakAnnotation} contains
\code{table} (assignments and singletons), \code{empCpds} (grouped MS1 spectra)
and \code{params}. Both \code{id} and \code{id_number} contain the original
Asari identifier when available. Use \code{optilcms_id} to match the row
names of the saved features and sample areas. Extended assignments may
repeat an id. The \code{camera_output} table retains the first assignment
per feature and all sample intensities.
}
\examples{
\dontrun{
mSet <- PerformAsariPeakProfiling(mSet)
mSet <- PerformAsariPeakAnnotation(mSet, list(mode = "pos", ppm = 5))
head(mSet@peakAnnotation$asari$table)
}
}
\seealso{\code{\link{PerformAsariPeakProfiling}}}
