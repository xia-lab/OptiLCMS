library(OptiLCMS)
header <- OptiLCMS:::.aif_header
h <- data.frame(msLevel=rep(c(1,2,2),10),collisionEnergy=rep(c(NA,10,20),10),
                polarity=1,centroided=TRUE,retentionTime=1:30)
stopifnot(identical(names(header(h)$channels),c("CE10","CE20")))
h$msLevel <- 1L
stopifnot(inherits(try(header(h),silent=TRUE),"try-error"),
          length(header(h,function(x) rep(c("MS1","high",NA),10))$low)==10)
low <- 0:30
high <- low[-1]-.5
x <- exp(-.5*((low-13)/3)^2)
y <- exp(-.5*((low-16)/3)^2)
u <- approx(low,x,high)$y
v <- approx(low,y,high)$y
m <- new("mSet")
m@MSnData <- list(acquisitionMode="AIF",energies="CE20",ppm1=5,ion_mode=1L,
    peak_mtx=rbind(c(400,400,0,30),c(500,500,0,30)),
    scanrts_ms1=rep(list(low),6),scanrts_aif=rep(list(list(CE20=high)),6),
    scan_ms1=lapply(1:6,function(i) lapply(seq_along(low),function(j)
        cbind(c(400,500),i*c(x[j],y[j])))),
    scan_aif=lapply(1:6,function(i) list(CE20=lapply(seq_along(high),function(j)
        cbind(c(100,150,200,250),i*c(10*u[j],6*u[j]+4*v[j],8*v[j],1))))))
fit <- PerformAIFDeconvolution(m)
d <- fit@MSnResults$DecRes[[1]]
a <- d$FragmentAssignment
stopifnot(identical(d$FeatureIdx,0:1),all(a$sampleCor>.999),sum(a$keep)==4,
          max(abs(a$intensity[a$mz==150]-c(6*max(u),4*max(v))))<1e-4)
cs <- PerformSpectrumConsenus(fit,ppm2=10,user_dbCorrection=FALSE)
stopifnot(length(cs@MSnResults$Concensus_spec[[1]])==2)
m@MSnData$peak_mtx[2,] <- m@MSnData$peak_mtx[1,]
d <- PerformAIFDeconvolution(m)@MSnResults$DecRes[[1]]
stopifnot(!length(d$FeatureIdx),any(d$FragmentAssignment$ambiguous==1))
m@MSnData$peak_mtx[,4] <- 1
stopifnot(!length(PerformAIFDeconvolution(m)@MSnResults$DecRes[[1]]$Spectra))
sparse <- h[rep(1,100),]
sparse$retentionTime <- 1:100
sparse$msLevel[c(1,45,90)] <- 2
sparse$collisionEnergy <- 4
stopifnot(identical(header(sparse)$sparse,"CE4"))
sparse$basePeakMZ <- 557.32
stopifnot(grepl("Sparse fragmentation",tryCatch(header(sparse),error=conditionMessage)))
m@MSnData$energies <- c("CE20","CE40")
stopifnot(inherits(try(PerformAIFDeconvolution(m),silent=TRUE),"try-error"))
# A missing sample correlation should leave single-file scores usable.
stopifnot(all(is.na(PerformAIFDeconvolution(fit,useSampleCor=FALSE)@MSnResults$DecRes[[1]]$FragmentAssignment$sampleCor)))

# Two MS1 acquisition functions must not be silently interleaved.
multi <- data.frame(msLevel=rep(c(1,2,1),10),collisionEnergy=rep(c(NA,20,NA),10),
                    spectrumId=rep(paste0("function=",1:3," process=0"),10),
                    polarity=0,centroided=TRUE,retentionTime=1:30)
stopifnot(grepl("Multiple MS1", tryCatch(header(multi),error=conditionMessage)))
selected <- header(multi,function(x) rep(c("MS1","CE20",NA),10))
stopifnot(identical(selected$low,seq(1L,30L,3L)),length(selected$channels$CE20)==10L)

# Apply the mass constraint before assigning signal to competing profiles.
charged <- fit
charged@MSnData$scan_aif <- lapply(fit@MSnData$scan_aif,function(s)
    list(CE20=lapply(s$CE20,function(x) rbind(x,c(400,x[1,2]),c(600,x[1,2])))))
strict <- PerformAIFDeconvolution(charged,singlyCharged=TRUE)
stopifnot(identical(strict@MSnResults$DecRes,fit@MSnResults$DecRes))
empty <- PerformAIFDeconvolution(fit,minFragmentIntensity=1000)
stopifnot(!length(empty@MSnResults$DecRes[[1]]$FeatureIdx))

# Consensus fractions are inclusive. One observation among six cannot
# satisfy 50%, even when there are no other spectra for that feature.
partial <- fit
partial@MSnResults$DecRes[2:6] <- empty@MSnResults$DecRes[2:6]
consensus <- function(x, fraction) PerformSpectrumConsenus(x,ppm2=10,
    concensus_fraction=fraction,user_dbCorrection=FALSE)@MSnResults$Concensus_spec[[1]]
stopifnot(!length(consensus(partial,.5)),length(consensus(fit,1))==2L)
partial@MSnResults$DecRes[2:3] <- fit@MSnResults$DecRes[2:3]
stopifnot(length(consensus(partial,.5))==2L)

# The same target at dense, short, single and zero coverage. Use only the
# first precursor so the file-level tests have an unambiguous profile.
thin <- function(ix) {
    obj <- fit
    obj@MSnData$peak_mtx <- fit@MSnData$peak_mtx[1,,drop=FALSE]
    for (i in 1:6) {
        obj@MSnData$scanrts_aif[[i]]$CE20 <- high[ix]
        obj@MSnData$scan_aif[[i]]$CE20 <- fit@MSnData$scan_aif[[i]]$CE20[ix]
    }
    obj
}
runSparse <- function(obj,...) {
    warnings <- character()
    ans <- withCallingHandlers(PerformAIFDeconvolution(obj,...),warning=function(w) {
        warnings <<- c(warnings,conditionMessage(w))
        invokeRestart("muffleWarning")
    })
    stopifnot(length(warnings)==1,grepl("false assignments",warnings))
    ans@MSnResults
}
single <- thin(13)
one <- runSparse(single)
stopifnot(all(one$AIFCoverage==1),any(one$AIFPooled$mz==100),
          !length(one$DecRes[[1]]$Spectra),all(one$AIFPooled$files==6))
stopifnot(!nrow(runSparse(single,minSamples=7)$AIFPooled),
          !nrow(runSparse(single,method="dense")$AIFPooled),
          !nrow(runSparse(single,useSampleCor=FALSE)$AIFPooled))
# A single extreme value cannot rescue an inverse trend in the other files.
bad <- single
for (i in 1:6) {
    b <- if (i==6) 1000 else 6-i
    bad@MSnData$scan_aif[[i]]$CE20[[1]][1,2] <- b
    if (i==6) bad@MSnData$scan_ms1[[i]] <- lapply(bad@MSnData$scan_ms1[[i]],function(x) {
        x[1,2] <- 1000
        x
    })
}
stopifnot(!any(runSparse(bad)$AIFPooled$mz==100))
short <- thin(c(5,13,22))
s <- runSparse(short)
stopifnot(all(s$AIFCoverage==3),any(s$AIFShort$keep),
          !length(s$DecRes[[1]]$Spectra),
          length(runSparse(short,includeSparse=TRUE)$DecRes[[1]]$Spectra)==1L)
ref <- data.frame(id=c("matched","absent","wrongRT"),precursor=400,
                  fragment=c(100,101,100),rt=c(13,13,60))
hits <- runSparse(single,reference=ref)$AIFReference
stopifnot(nrow(hits)==6,all(hits$id=="matched"),all(hits$method=="library_assisted"))
none <- runSparse(thin(integer()),reference=ref[1,,drop=FALSE])
stopifnot(all(none$AIFCoverage==0),!nrow(none$AIFPooled),!nrow(none$AIFShort),
          all(none$AIFReference$method=="MS1_transfer_candidate"),
          nrow(none$AIFReference)==6,all(is.na(none$AIFReference$referenceMz)))

# An opted-in short fit still needs independent evidence. Empty and
# unbracketed spectra do not count toward the coverage threshold.
uncorroborated <- runSparse(short,includeSparse=TRUE,useSampleCor=FALSE)
stopifnot(!any(uncorroborated$AIFShort$keep),
          !length(uncorroborated$DecRes[[1]]$Spectra))
mixed <- thin(c(1,5,13,22,30))
mixed@MSnData$scanrts_aif[[1]]$CE20[c(1,5)] <- c(-1,31)
mixed@MSnData$scan_aif[[2]]$CE20[[1]] <- matrix(numeric(),0,2)
coverage <- runSparse(mixed)$AIFCoverage
stopifnot(all(coverage[1,]==c(3L,4L,5L,5L,5L,5L)))

# Progress must leave both the spectra and their file order unchanged.
stopifnot(OptiLCMS:::.aif_duration(3723)=="01:02:03")
quiet <- capture.output(silentFit <- PerformAIFDeconvolution(fit,progress=FALSE),type="message")
shown <- capture.output(parFit <- PerformAIFDeconvolution(fit,ncores=2L),type="message")
stopifnot(!length(quiet),identical(silentFit@MSnResults,parFit@MSnResults),
          identical(fit@MSnResults,parFit@MSnResults),
          any(grepl("Fitting profiles.*100[.]00%.*stage ETA",shown)),
          any(grepl("Complete.*elapsed",shown)),
          inherits(try(PerformAIFDeconvolution(fit,progressInterval=0),silent=TRUE),"try-error"))
percent <- capture.output({
    tick <- OptiLCMS:::.aif_stage("Fitting profiles",586487,proc.time()[[3L]],0)
    tick(58)
    tick(5812)
},type="message")
stopifnot(any(grepl("(0.01%)",percent,fixed=TRUE)),
          any(grepl("(0.99%)",percent,fixed=TRUE)))

# Scan selection, channel mapping and recovery from a failed mzR bulk read.
# 65 selected scans force the last chunk through mzR's single-matrix path.
meta <- list(low=seq(1L,65L,2L), channels=list(CE20=seq(2L,64L,2L)),
             counts=rep(1L,66), rt=seq_len(66)/2, ids=paste0("scan=",1:66))
readScans <- OptiLCMS:::.aif_read_scans
readOne <- function(j) cbind(mz=j+100,intensity=j)
reopens <- 0L
recovered <- readScans(meta,"example.mzML",function(idx,reopen) {
    if (length(idx)>1L) stop("Sizes of mz and intensity arrays don't match")
    if (reopen) reopens <<- reopens+1L
    stopifnot(idx!=66L)
    readOne(idx)
})
stopifnot(reopens==1L,identical(recovered$low,lapply(meta$low,readOne)),
          identical(recovered$high$CE20,lapply(meta$channels$CE20,readOne)))
# One persistently incomplete scan must fail with context, never be skipped.
err <- tryCatch(readScans(meta,"example.mzML",function(idx,reopen) {
    x <- lapply(idx,function(j) if (j==42L) matrix(numeric(),0,2) else readOne(j))
    if (length(idx)==1L) x[[1]] else x
}),error=conditionMessage)
stopifnot(grepl("example.mzML at scan 42",err,fixed=TRUE),
          grepl("scan=42, RT 21 s",err,fixed=TRUE),
          grepl("Expected 1 peaks, read 0",err,fixed=TRUE))
