library(OptiLCMS)

# FormatMSnAnnotation writes two index files in the working directory.
local({
    out <- tempfile("first-feature-")
    dir.create(out)
    previous <- setwd(out)
    on.exit(setwd(previous))
    obj <- new("mSet")
    mz <- c(150,180,200,250)
    peaks <- cbind(mzmin=mz,mzmax=mz,rtmin=10,rtmax=30)
    rownames(peaks) <- paste0("FT",seq_along(mz))
    obj@MSnData <- list(peak_mtx=peaks, ion_mode=1L, acquisitionMode="AIF",
                        scan_ms1=list(), scanrts_ms1=list())
    spectrum <- list(cbind(c(50,75),c(1,.5)))
    obj@MSnResults$Concensus_spec <- list(c(3L,0L,2L),rep(list(spectrum),3))
    hit <- list(IDs=41L, Compounds="Example", InchiKeys="ABC", Formula="C8H6O3",
                Database="GNPS", Scores=75)
    empty <- lapply(hit,function(x) x[0])
    check <- function(x,lipids=FALSE) {
        tab <- FormatMSnAnnotation(x,topN=1L,isLipidomics=lipids)
        idx <- ov_qs_read("compound_msn_results_index.qs")
        ms1 <- ov_qs_read("compound_msn_results_index2MS1.qs")
        stopifnot(nrow(tab)==1L,tab$mzmin==150,tab$Score_1>0,
                  idx$peak_idx_vals==1,ms1$MS1_peak_idx_identified=="FT1")
        tab
    }
    obj@MSnResults$DBAnnoteRes <- list(list(empty),list(hit),list(empty))
    stopifnot(check(obj)$Compound_1=="Example")
    obj@MSnResults$DBAnnoteRes <- list(list(),list(empty,hit),list(empty))
    stopifnot(check(obj,TRUE)$InchiKey_1=="ABC")
    for (field in c("Compounds","InchiKeys","Formula")) {
        obj@MSnResults$DBAnnoteRes[[2]] <- list(hit[c("IDs",field,"Scores")])
        check(obj)
    }
    obj@MSnResults$DBAnnoteRes <- rep(list(list(empty)),3)
    stopifnot(nrow(suppressWarnings(FormatMSnAnnotation(obj)))==0L)

    # A matched first feature must survive. Gaps must not shift the MS1 indices.
    if (nzchar(Sys.which("sqlite3"))) {
        db <- file.path(out,"first.sqlite")
        sql <- c("CREATE TABLE Index_table (DB_Tables TEXT, Min_ID INTEGER, Max_ID INTEGER);",
                 "INSERT INTO Index_table VALUES ('GNPS_PosDB',41,41);",
                 "CREATE TABLE GNPS_PosDB (ID INTEGER, PrecursorMZ REAL, Formula TEXT, RetentionTime REAL, MS2Peaks TEXT, CompoundName TEXT, InchiKey TEXT);",
                 "INSERT INTO GNPS_PosDB VALUES (41,150,'C8H6O3',20,'50'||char(9)||'100'||char(10)||'75'||char(9)||'50'||char(10),'Example','ABC');")
        stopifnot(system2("sqlite3",shQuote(db),input=sql)==0L)
        for (idx in list(c(3L,0L,2L),c(0L,3L,2L))) {
            obj@MSnResults$Concensus_spec[[1]] <- idx
            searched <- PerformDBSearchingBatch(obj,database_path=db,databaseOptions="gnps")
            matches <- searched@MSnResults$DBMatchRes
            stopifnot(length(matches)==3L,identical(matches[[which(idx==0L)]]$IDs,41L),
                      all(vapply(matches,function(x) length(x$IDs),integer(1))==(idx==0L)))
            exported <- PerformResultsExport(searched)
            stopifnot(check(exported)$Compound_1=="Example")
        }
    }
})
