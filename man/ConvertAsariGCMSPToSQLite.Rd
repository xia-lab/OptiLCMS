\name{ConvertAsariGCMSPToSQLite}
\alias{ConvertAsariGCMSPToSQLite}
\title{Convert a GC MSP library to OptiLCMS SQLite}
\usage{
ConvertAsariGCMSPToSQLite(msp_path,
    output_path = paste0(tools::file_path_sans_ext(msp_path), ".sqlite"))
}
\arguments{
\item{msp_path}{Path to an MSP library with RI or RETENTIONTIME in index units.}
\item{output_path}{New SQLite filename. Defaults to the same directory and basename
as the MSP library. Existing files are never overwritten.}
}
\description{Store GC library metadata, MSP records and ordered search peaks in
SQLite for repeated searches. Peak rows cover the Asari search range of 50 to
750 m/z exclusive. The original MSP file is unchanged.}
\value{Absolute database path for \code{\link{PerformAsariGCPeakAnnotation}}.}
