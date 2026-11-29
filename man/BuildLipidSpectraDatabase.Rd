% Generated from R/LipidSpectraDatabase.R
\name{BuildLipidSpectraDatabase}
\alias{BuildLipidSpectraDatabase}
\title{Build a precomputed OAD or EID lipid reference database}
\usage{
BuildLipidSpectraDatabase(
  lipids = NULL,
  database_path =
    "/Volumes/ExtremeSSD/Lipidomics_projects/database_curation/lipidomics_complete.sqlite",
  output_path,
  collision_type,
  batch_size = 128L
)
}
\arguments{
\item{lipids}{Character vector or list of lipid names, matched exactly against
source abbreviations (or IUPAC names when the abbreviation is empty).
\code{NULL} processes the entire source database.}
\item{database_path}{Path to the existing lipidomics SQLite database. Its
lipid masses and positive/negative spectrum adducts are used for generation.}
\item{output_path}{Path to a separate SQLite file. Existing compatible files
are resumed; other existing files are not overwritten.}
\item{collision_type}{Either \code{"OAD"} or \code{"EID"}. Use a separate
output file for each collision type.}
\item{batch_size}{Positive integer number of hypotheses per write transaction.}
}
\value{
A list with the output path, counts, unmatched requested names, and
examples of unsupported inputs. Warnings summarize skipped inputs.
}
\description{
Generates positional hypotheses and their reference spectra using the same
OAD/EID generators as \code{PerformLipidsAnalysis()}, and stores them in a separate
SQLite database. This function does not change \code{PerformLipidsAnalysis()}
to use the database. Use \code{ReadPrecomputedLipidSpectra()} to extract spectra.
}
\details{
A full database can produce a very large number of spectra and require
considerable time, memory, and disk space; hypotheses for each lipid are
generated in memory before spectra are written. This builder uses exhaustive
EID hydroxyl enumeration, unlike the default curated mode in
\code{PerformLipidsAnalysis()}. Work is saved in batches and can be resumed
by calling the function again with the same output file and generator
version. The output is append-only and does not remove entries deleted from
the source database. Names absent from the source database cannot be generated because
their neutral masses and adducts are unknown.

Generated hypotheses are predictions, not confirmed assignments. Unsupported
names or adducts and candidates without a usable mass are reported and omitted.
Generated spectra retain their experimental model markers. Original source
database record identifiers are not assigned to precomputed spectra. Warnings
emitted by a generator are stored in the spectrum's
\code{generation_warnings} attribute.
}
\examples{
\dontrun{
BuildLipidSpectraDatabase(c("LPC 18:2", "PC 16:0/18:1"),
                         output_path = "eid-reference.sqlite",
                         collision_type = "EID")
BuildLipidSpectraDatabase(output_path = "oad-reference.sqlite",
                         collision_type = "OAD")
spectra <- ReadPrecomputedLipidSpectra("eid-reference.sqlite", "LPC 18:2")
}
}
