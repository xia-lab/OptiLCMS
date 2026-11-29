% Generated from R/LipidSpectraDatabase.R
\name{ReadPrecomputedLipidSpectra}
\alias{ReadPrecomputedLipidSpectra}
\title{Extract precomputed lipid reference spectra}
\usage{
ReadPrecomputedLipidSpectra(
  database_path,
  lipid_name,
  limit = 1000L,
  offset = 0L,
  hypothesis = NULL,
  neutral_mass = NULL,
  adduct = NULL
)
}
\arguments{
\item{database_path}{Path to an EID or OAD SQLite reference file produced by
\code{BuildLipidSpectraDatabase()}.}
\item{lipid_name}{One original lipid name used when building the database.}
\item{limit}{Maximum number of spectra to return, default 1000.}
\item{offset}{Number of matching spectra to skip, default 0.}
\item{hypothesis}{Optional exact generated hypothesis name.}
\item{neutral_mass}{Optional exact neutral mass.}
\item{adduct}{Optional exact adduct name.}
}
\value{
A list containing \code{spectra}, a data frame with \code{Name},
\code{NeutralMass}, \code{Adduct}, and a list-column \code{Spectrum}
containing the complete generated reference objects. \code{next_offset}
is \code{NULL} when no more records remain. \code{collision_type} identifies
the spectrum model used.
}
\description{
Extract precomputed lipid reference spectra.
}
