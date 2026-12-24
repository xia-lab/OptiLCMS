\name{PerformAsariPeakAnnotation}
\alias{PerformAsariPeakAnnotation}
\title{Group Asari LC-MS features and optionally search a compound library}
\usage{
PerformAsariPeakAnnotation(mSet, Params = NULL, output_prefix = NULL,
                           annotate = FALSE, database_path = NULL,
                           databaseOptions = "all")
}
\arguments{
\item{mSet}{An mSet returned by \code{PerformAsariPeakProfiling}, including an object restored with \code{readRDS}.}
\item{Params}{Named list of overrides for \code{mode} (pos or neg),
\code{mz_tolerance_ppm} (5, alias ppm), \code{khipu_rtime_tolerance}
(2 seconds), \code{check_isotope_ratio} (FALSE), \code{khipu_workflow}
(regular or tracing), \code{search_algorithm} (mz or rtmz),
\code{lc_rt_tolerance} (10 seconds) and \code{preannotation} (TRUE).}
\item{output_prefix}{Optional path prefix for \code{_list_khipus.tsv} and
\code{_list_khipus.json}. With annotation enabled, also writes
\code{_Features.tsv} and \code{_Annotated_features.json}. Export requires
jsonlite and preserves existing files. The JSON grid axes contain observed ions.}
\item{annotate}{Enable an LC-MS1 library search after grouping. Defaults to FALSE.}
\item{database_path}{Optional path to an OptiLCMS spectral SQLite database.
NULL or an empty string selects the bundled library for the search algorithm.}
\item{databaseOptions}{SQLite sources as in \code{PerformDBSearchingBatch},
for example \code{"all"} or \code{c("hmdb_pre", "gnps")}.}
}
\description{
Group coeluting isotopes and adducts with charge states 1 through 3,
then optionally match compounds using the LC workflow of Asari annotate.
Uses saved profiling results without rereading spectra.
}
\details{
Polarity defaults to imported metadata, then positive if unavailable.
The regular workflow requires decreasing carbon isotopologue abundances.
Optional ratio tests use composite peak areas. Tracing considers up to twelve
carbon labels and disables the ratio and decreasing-abundance checks.
Input masses and retention times are rounded to the precision of the Asari
feature table. For profiles saved before Asari feature numbers were retained,
OptiLCMS feature IDs break ties.

By default \code{annotate = TRUE} searches the 570 neutral compounds in
\code{core_blood_metabolites_20250212.rds} using the primary ions for the
selected polarity. The \code{rtmz} search uses the bundled positive-mode
HILIC standards in \code{v3_authlib2024_hilicpos.rds}. Use retention time
matching only for comparable chromatography and times in seconds.

An explicit SQLite database is opened read-only. The search uses precursor
masses in the selected polarity's tables and collapses repeated spectral
records with identical precursor metadata within each source. Unknown
precursor types can match directly but cannot support a neutral mass
assignment. Missing or zero retention times are excluded from rtmz.
These are tentative MS1 matches without MS/MS similarity scoring.

With \code{preannotation = TRUE}, direct matches consistent with a group's
neutral mass are ranked by isotope and ion type, and the best candidates
are shared across the group. Set \code{preannotation = FALSE} for direct
matches alone. Errors in ppm and retention time apply only to direct matches.
}
\value{
An updated mSet. The \code{asari} entry in \code{peakAnnotation} contains
\code{table} (assignments and singletons), \code{empCpds} (grouped MS1 spectra)
and \code{params}. Both \code{id} and \code{id_number} contain the original
Asari identifier when available. Use \code{optilcms_id} to match the row
names of the saved features and sample areas. Extended assignments may
repeat an id. The \code{camera_output} table retains the first assignment
per feature and all sample intensities.

When enabled, \code{matches} contains one row per matched feature and library
candidate. Join its \code{feature} column to \code{table$id}. The \code{match}
column distinguishes direct and empCpd assignments. \code{database} records
the library path. The full deconvolution table retains unmatched features.
}
\examples{
\dontrun{
mSet <- PerformAsariPeakProfiling(mSet)
mSet <- PerformAsariPeakAnnotation(mSet, list(mode = "pos", ppm = 5),
                                   annotate = TRUE)
head(mSet@peakAnnotation$asari$matches)
mSet <- PerformAsariPeakAnnotation(mSet, annotate = TRUE,
    database_path = "metabolomics.sqlite", databaseOptions = c("hmdb_pre", "gnps"))
}
}
\seealso{\code{\link{PerformAsariPeakProfiling}}, \code{\link{PerformDBSearchingBatch}}}
