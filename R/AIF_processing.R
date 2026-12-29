.aif_header <- function(h, scanGroups = NULL) {
    if (is.null(scanGroups)) {
        if (!is.null(h$spectrumId)) {
            ids <- h$spectrumId[h$msLevel == 1L]
            functions <- unique(sub(" .*", "", grep("^function=[0-9]+ ", ids, value=TRUE)))
            if (length(functions) > 1L)
                stop("Multiple MS1 acquisition functions detected. Use scanGroups to select the precursor scans and exclude reference scans.")
        }
        frag <- h$msLevel == 2L
        if (any(h$isolationWindowLowerOffset[frag] + h$isolationWindowUpperOffset[frag] < 100,
                na.rm = TRUE))
            stop("Narrow isolation windows detected. Check acquisition mode or supply scanGroups.")
        group <- rep(NA_character_, nrow(h))
        group[h$msLevel == 1L] <- "MS1"
        group[frag] <- paste0("CE", h$collisionEnergy[frag])
    } else {
        group <- as.character(scanGroups(h))
    }
    if (length(group) != nrow(h) || any(group == "", na.rm = TRUE))
        stop("Expected one scan group per header row")
    low <- which(group == "MS1")
    channels <- split(which(!is.na(group) & group != "MS1"),
                      group[!is.na(group) & group != "MS1"])
    if (length(low) < 2L || !length(channels))
        stop("Missing precursor or AIF channel. Supply scanGroups for nonstandard scan encoding.")
    rt <- h$retentionTime
    for (idx in c(list(low), channels)) {
        if (any(!is.finite(rt[idx])) || any(diff(rt[idx]) <= 0))
            stop("Scan times must increase within each channel")
        if (any(!h$centroided[idx], na.rm = TRUE)) stop("Centroided spectra required")
    }
    sparse <- character()
    for (name in names(channels)) {
        idx <- channels[[name]]
        if (length(idx) >= 3L &&
            stats::median(diff(rt[idx])) <= 20 * stats::median(diff(rt[low]))) next
        # Low acquisition frequency alone cannot distinguish reference scans.
        # A stable dominant ion in a low-energy channel warrants manual review.
        base <- h$basePeakMZ[idx]
        ce <- h$collisionEnergy[idx]
        if (is.null(scanGroups) && length(idx) >= 3L && length(base) &&
            length(ce) && all(is.finite(ce) & ce <= 5) &&
            sum(abs(base - stats::median(base, na.rm=TRUE)) <= 0.03, na.rm=TRUE) >= .7*length(idx))
            stop("Sparse fragmentation channel ", name, " resembles reference scans ",
                 "(low energy and persistent base peak). Verify acquisition metadata. ",
                 "Only select confirmed analytical scans with scanGroups.")
        sparse <- c(sparse, name)
    }
    list(low=low, channels=channels, rt=rt, sparse=sparse,
         counts=h$peaksCount, ids=h$spectrumId,
         polarity=unique(h$polarity[!is.na(group)]))
}

# Preserve original scan positions when auxiliary functions are excluded.
# A failed bulk getPeakList call can still contain individually readable scans.
.aif_read_scans <- function(meta, path, read) {
    selected <- sort(c(meta$low, unlist(meta$channels, use.names=FALSE)))
    scans <- vector("list", length(meta$rt))
    checked <- function(idx, reopen=FALSE) {
        x <- read(idx, reopen)
        if (is.matrix(x)) x <- list(x)  # mzR unwraps single scans
        if (!is.list(x) || length(x) != length(idx))
            stop("Unexpected number of spectra")
        for (k in seq_along(idx)) {
            m <- x[[k]]
            if (!is.matrix(m) || !is.numeric(m) || ncol(m) != 2L)
                stop("Expected paired m/z and intensity columns")
            n <- meta$counts[idx[k]]
            if (length(n) && !is.na(n) && nrow(m) != n)
                stop("Expected ", n, " peaks, read ", nrow(m))
        }
        x
    }
    for (start in seq.int(1L, length(selected), by=64L)) {
        idx <- selected[start:min(start+63L, length(selected))]
        batch <- tryCatch(checked(idx), error=function(e) e)
        if (inherits(batch, "error")) {
            batch <- lapply(idx, function(j) {
                tryCatch(checked(j, reopen=j==idx[1L])[[1L]], error=function(e) {
                    stop("AIF import failed in ", basename(path), " at scan ", j,
                         " (", meta$ids[j], ", RT ", meta$rt[j], " s) after retry: ",
                         conditionMessage(e), call.=FALSE)
                })
            })
            message("AIF import: recovered all ", length(idx), " selected scans in ",
                    basename(path), " (rows ", idx[1L], "-", idx[length(idx)],
                    ") by reading them individually. No scans were dropped.")
        }
        scans[idx] <- batch
    }
    list(low=scans[meta$low], high=lapply(meta$channels, function(j) scans[j]))
}

.aif_import <- function(mSet, paths, targets, ppm1, scanGroups) {
    if (!length(paths)) stop("Supply AIF files")
    meta <- lapply(paths, function(path) {
        f <- mzR::openMSfile(path)
        on.exit(mzR::close(f))
        .aif_header(mzR::header(f), scanGroups)
    })
    flagged <- lengths(lapply(meta, function(x) x$sparse)) > 0L
    if (any(flagged))
        warning("Sparse MS2 acquisition in ", sum(flagged), " of ", length(paths),
                " files. Verify these are analytical fragmentation scans. Reference scans ",
                "can cause false assignments and narrow peaks may have no MS2 coverage.",
                call.=FALSE)
    energies <- names(meta[[1]]$channels)
    mode <- unique(unlist(lapply(meta, function(x) x$polarity)))
    if (length(mode) != 1L || !mode %in% 0:1) stop("Expected a single known polarity")
    if (!all(vapply(meta, function(x) identical(names(x$channels), energies), logical(1))))
        stop("AIF channels differ across files")
    if (is.null(targets)) {
        if (is.null(mSet) || (is.null(mSet@peakAnnotation$groupmat) &&
                              is.null(mSet@peakAnnotation$camera_output)))
            stop("Supply MS1 features or targetFeatures")
        features <- .msn_ms1_targets(mSet, NULL, "DIA", ppm1)
        targets <- t(vapply(features, function(x) x[c(1,1,5,6)], numeric(4)))
    }
    targets <- as.matrix(targets)
    if (!is.numeric(targets) || ncol(targets)!=4L || !nrow(targets) ||
        any(!is.finite(targets)) || any(targets[,1]<=0 | targets[,1]>targets[,2] |
                                         targets[,3]>=targets[,4]))
        stop("Expected numeric mzmin, mzmax, rtmin, rtmax (seconds)")
    raw <- lapply(seq_along(paths), function(i) {
        f <- mzR::openMSfile(paths[i])
        on.exit(mzR::close(f))
        .aif_read_scans(meta[[i]], paths[i], function(idx, reopen) {
            if (reopen) {
                fresh <- mzR::openMSfile(paths[i])
                mzR::close(f)
                f <<- fresh
            }
            mzR::peaks(f, idx)
        })
    })
    obj <- new("mSet")
    obj@MSnData <- list(acquisitionMode="AIF", peak_mtx=targets, ion_mode=mode,
        fileNames=basename(paths), energies=energies, ppm1=ppm1,
        scan_ms1=lapply(raw, function(x) x$low), scan_aif=lapply(raw, function(x) x$high),
        scanrts_ms1=lapply(meta, function(x) x$rt[x$low]),
        scanrts_aif=lapply(meta, function(x) lapply(x$channels, function(j) x$rt[j])))
    obj
}

.aif_score <- function(a, ppm, useSampleCor, sampleCor, minScore, minSamples) {
    a$sampleCor <- rep(NA_real_, nrow(a))
    if (useSampleCor && length(unique(a$file)) >= minSamples) {
        # Match to a fixed mass anchor within each feature. Multiple hits from
        # one sample make an abundance series ambiguous, so skip that series.
        idx <- order(a$feature, a$mz)
        a$sampleCor[idx] <- aif_sample_cor(a$feature[idx], a$mz[idx], a$file[idx],
                                           a$precursor[idx], a$observed[idx], ppm, minSamples)
    }
    base <- .5*a$shape + .35*pmax(0,1-a$residual) + .15*(1-a$delay)
    a$score <- ifelse(is.na(a$sampleCor), base, .8*base+.2*pmax(0,a$sampleCor))
    a$keep <- a$ambiguous==0 & a$intensity>0 & a$score>=minScore &
        (is.na(a$sampleCor) | a$sampleCor>=sampleCor)
    a
}

.aif_result <- function(a, energy) {
    keep <- which(a$keep)
    ids <- sort(unique(as.integer(a$feature[keep])))
    groups <- split(keep, factor(a$feature[keep], levels=ids))
    spectra <- lapply(groups, function(j) {
        j <- j[order(a$mz[j])]
        list(cbind(mz=a$mz[j], intensity=a$intensity[j]))
    })
    list(Spectra=unname(spectra), Indicator=rep(list(1L), length(ids)),
         FeatureIdx=ids-1L, FragmentAssignment=a, CollisionEnergy=energy)
}

.aif_duration <- function(seconds) {
    s <- round(seconds)
    sprintf("%02d:%02d:%02d", s %/% 3600, s %/% 60 %% 60, s %% 60)
}

# Each stage has its own throughput. Pooling a feature across files can
# take much longer than fitting a single chromatographic profile.
.aif_stage <- function(label, total, started, interval) {
    if (is.null(started) || total == 0) return(NULL)
    begin <- proc.time()[[3L]]
    nextUpdate <- begin + min(2, interval)
    message(sprintf("[AIF] %s | 0/%d (0.00%%) | estimating time remaining", label, total))
    function(done, finish=FALSE) {
        now <- proc.time()[[3L]]
        if (!finish && (now < nextUpdate || done >= total)) return(invisible(NULL))
        nextUpdate <<- now + interval
        eta <- if (finish) "00:00:00" else if (done == 0) "estimating" else
            .aif_duration(max(1, (now-begin) * (total-done) / done))
        message(sprintf("[AIF] %s | %d/%d (%.2f%%) | elapsed %s | stage ETA %s",
                        label, done, total, 100 * done / total,
                        .aif_duration(now-started), eta))
        invisible(NULL)
    }
}

# Only the parent writes console messages. Each fork publishes one cumulative
# counter atomically, so polling never sees a partial write or spectrum data.
.aif_parallel_fit <- function(files, workers, run, units, report, interval) {
    groups <- split(files, rep_len(seq_len(workers), length(files)))
    paths <- tempfile(rep("aif-progress-", workers), fileext=".txt")
    pending <- list()
    on.exit({
        if (length(pending)) {
            for (job in pending) tools::pskill(job$pid, tools::SIGTERM)
            parallel::mccollect(pending)
        }
        unlink(c(paths,paste0(paths,".new")))
    }, add=TRUE)
    worker <- function(k) {
        path <- paths[k]
        done <- 0
        nextUpdate <- 0
        tick <- function(n) {
            now <- proc.time()[[3L]]
            if (now >= nextUpdate) {
                tmp <- paste0(path,".new")
                writeLines(as.character(done+n),tmp)
                file.rename(tmp,path)
                nextUpdate <<- now + min(1,interval)
            }
        }
        lapply(groups[[k]],function(i) {
            x <- run(i,tick)
            done <<- done + units[i]
            tick(0) # A small file may finish in a single C++ block.
            x
        })
    }
    for (k in seq_along(groups)) {
        job <- parallel::mcparallel(worker(k), name=as.character(k))
        pending[[as.character(k)]] <- job
    }
    out <- vector("list",length(files))
    totals <- vapply(groups,function(g) sum(units[g]),numeric(1))
    counts <- numeric(workers)
    while (length(pending)) {
        ready <- parallel::mccollect(pending,wait=FALSE,timeout=min(1,interval))
        pending[names(ready)] <- NULL
        for (key in names(ready)) {
            result <- ready[[key]]
            if (is.null(result) || inherits(result,"try-error"))
                stop("AIF worker ",key," failed. ", as.character(result))
            out[groups[[key]]] <- result
            counts[as.integer(key)] <- totals[[key]]
        }
        for (k in as.integer(names(pending))) {
            if (file.exists(paths[k])) counts[k] <- as.numeric(readLines(paths[k],n=1L))
        }
        report(sum(counts))
    }
    out
}

#' Reconstruct pseudo-MS/MS from one AIF channel
#' @param mSet Output of PerformMSnImport with acquisitionMode = "AIF".
#' @param ppm1,ppm2 Precursor and fragment mass tolerances in ppm.
#' @param minFragmentIntensity Discard MS2 centroids below this raw intensity
#'   before trace construction. Zero retains all positive intensities.
#' @param singlyCharged If TRUE, assume singly charged precursors and retain
#'   only ions below the precursor by more than the sum of both ppm tolerances.
#' @param sn Minimum fragment apex to lower quintile intensity ratio.
#' @param minScans Minimum positive observations per trace.
#' @param shapeCor Minimum within-window Pearson correlation.
#' @param rtTol Maximum apex separation as a fraction of window scan count.
#' @param sampleCor Minimum abundance correlation when estimable.
#' @param useSampleCor Use observed fragment and precursor apex correlations
#'   across files with unambiguous mass matches.
#' @param method "auto" assesses sparse windows separately. "dense" skips them.
#' @param minSamples Minimum distinct files for abundance correlation (at least 5).
#' @param includeSparse If TRUE, allow tentative short-profile fits in DecRes
#'   spectra and downstream consensus. Pooled and reference evidence stays separate.
#' @param reference Optional data frame for the selected polarity and energy,
#'   with id, precursor, fragment (m/z, NA for MS1-only) and rt (seconds,
#'   NA if unknown). Supply curated reference ions or known QC annotations.
#' @param minScore Minimum heuristic score, between zero and one.
#' @param progress Print stage progress, total elapsed time and estimated time
#'   remaining in the current stage. Set FALSE to silence progress messages.
#' @param progressInterval Positive number of seconds between updates (default 10).
#'   The first estimate is attempted after two seconds. Estimates use average
#'   throughput and may change with peak density and worker load.
#' @param ncores File workers. Windows uses serial execution.
#' @param energy One label from mSet@MSnData$energies. Required for multiple channels.
#' @details Supply aligned MS1 targets in mzmin, mzmax, rtmin, rtmax order
#'   with times in seconds. Each mass midpoint is extracted within ppm1.
#'   Use raw-time windows covering each sample. Run separately per energy.
#'   Coverage counts nonempty MS2 scans within both the target and MS1 time ranges.
#'   By default five scans are required for dense fitting. Windows with three
#'   or more scans below minScans use a 5 percent ridge penalty and require
#'   shape correlation of at least 0.9. Short profiles can correlate by chance.
#'   Only short fits with shape correlation of at least 0.95, cross-file
#'   correlation of at least 0.9 and relative residual at most 0.2 can pass
#'   the keep filter.
#'   With one or two scans, auto mode tests marginal associations using one
#'   observation per file at the strongest interpolated precursor signal.
#'   Matched ions must occur in at least minSamples and 75 percent of all
#'   files, have relative residual at most 0.2 and pass sampleCor (at least 0.9)
#'   even after deleting any one file. This requires useSampleCor and
#'   independent, variable samples. The slope uses a nonnegative fit through
#'   the origin with a 5 percent ridge penalty. These filters are heuristic.
#'   Co-varying precursors and acquisition timing can still cause false matches.
#'   No MS2 signal is imputed. Reference matches are tentative and should
#'   not be counted as independent library confirmation.
#'   The NNLS fit excludes nearly indistinguishable assignments from spectra.
#' @return An mSet with MSnResults$DecRes ready for PerformSpectrumConsenus.
#'   MSnResults also includes AIFCoverage (feature by file), AIFShort
#'   (tentative short profiles), AIFPooled (cross-file associations), and
#'   AIFReference (observed library ions or MS1-only transfer candidates).
#'   FragmentAssignment uses one-based feature numbers and FeatureIdx is zero-based.
#' @export
PerformAIFDeconvolution <- function(mSet, ppm1=mSet@MSnData$ppm1, ppm2=10, sn=3,
    minScans=5L, shapeCor=.8, rtTol=.2, sampleCor=.7, useSampleCor=TRUE,
    minScore=.7, ncores=1L, energy=NULL, minFragmentIntensity=0, singlyCharged=FALSE,
    method=c("auto","dense"), minSamples=5L, includeSparse=FALSE, reference=NULL,
    progress=TRUE, progressInterval=10) {
    method <- match.arg(method)
    d <- mSet@MSnData
    if (!identical(d$acquisitionMode, "AIF")) stop("Import AIF data first")
    if (is.null(energy)) energy <- d$energies
    energy <- as.character(energy)
    if (length(energy)!=1L || !energy %in% d$energies)
        stop("Select one energy from ", paste(d$energies,collapse=", "))
    pars <- list(ppm1, ppm2, sn, minScans, ncores, shapeCor, rtTol, sampleCor, minScore, minFragmentIntensity, minSamples)
    if (!all(vapply(pars, function(x) is.numeric(x) && length(x)==1 && is.finite(x), logical(1))) ||
        minSamples<5 || minSamples!=floor(minSamples) || minSamples>.Machine$integer.max ||
        !is.logical(includeSparse) || length(includeSparse)!=1L || is.na(includeSparse) ||
        !is.logical(singlyCharged) || length(singlyCharged)!=1L || is.na(singlyCharged) ||
        minFragmentIntensity<0 || min(ppm1,ppm2,sn)<=0 || minScans<3 || minScans!=floor(minScans) ||
        ncores<1 || ncores!=floor(ncores) || any(abs(c(shapeCor,sampleCor))>1) ||
        min(rtTol,minScore)<0 || max(rtTol,minScore)>1 || !is.logical(useSampleCor) ||
        length(useSampleCor)!=1L || is.na(useSampleCor)) stop("Invalid AIF parameters")
    if (!is.logical(progress) || length(progress)!=1L || is.na(progress) ||
        !is.numeric(progressInterval) || length(progressInterval)!=1L ||
        !is.finite(progressInterval) || progressInterval<=0)
        stop("progress must be TRUE or FALSE and progressInterval must be positive")
    started <- if (progress) proc.time()[[3L]]
    p <- d$peak_mtx
    targets <- cbind(rowMeans(p[,1:2,drop=FALSE]),p[,3:4,drop=FALSE],seq_len(nrow(p)))
    targets <- targets[order(targets[,2]),,drop=FALSE]
    files <- seq_along(d$scan_ms1)
    workers <- if (.Platform$OS.type=="windows") 1L else min(length(files),ncores)
    if (progress) message(sprintf("[AIF] %s | files %d | features %d | workers %d | Checking coverage",
                                  energy,length(files),nrow(p),workers))
    high <- lapply(d$scan_aif, function(x) x[[energy]])
    times <- lapply(d$scanrts_aif, function(x) x[[energy]])
    coverage <- matrix(0L, nrow(p), length(files),
                       dimnames=list(rownames(p), d$fileNames))
    for (i in files) {
        rt <- times[[i]]
        low <- d$scanrts_ms1[[i]]
        if (length(rt)!=length(high[[i]]) || length(low)<2L || any(!is.finite(rt)) ||
            is.unsorted(rt, strictly=TRUE)) stop("Invalid AIF scan times")
        valid <- rt>=low[1] & rt<=low[length(low)] & lengths(high[[i]])>0L
        times[[i]] <- rt <- rt[valid]
        high[[i]] <- high[[i]][valid]
        coverage[,i] <- findInterval(p[,4],rt) - findInterval(p[,3],rt,left.open=TRUE)
    }
    short <- coverage>=3L & coverage<minScans
    few <- coverage>0L & coverage<3L
    auto <- method=="auto"
    poolMin <- max(minSamples,ceiling(.75*length(files)))
    pool <- auto && useSampleCor && length(files)>=poolMin
    if (minScans<5L && any(coverage>=minScans & coverage<5L))
        warning("Sparse MS2: minScans below 5 allows chance correlations in short profiles ",
                "to enter dense spectra. Use minScans=5 for conservative processing.",call.=FALSE)
    if (any(coverage<minScans)) {
        warning(sprintf(paste0("Sparse MS2 (%s): %d/%d feature-file windows below %d scans ",
            "(%d empty, %d with 1-2, %d short profiles). "), energy, sum(coverage<minScans),
            length(coverage), minScans, sum(coverage==0L), sum(few), sum(short)),
            "Missing fragments and false assignments from chance coelution or correlated ",
            "samples are possible. Empty windows remain MS1-only. ",
            if (!auto) "Sparse windows skipped. " else if (includeSparse)
                "Tentative short fits may enter consensus. " else
                "Sparse evidence is separate from spectra. ",
            if (auto && any(few | short) && !pool)
                paste0("Cross-file support needs useSampleCor=TRUE and at least ",minSamples,
                       " independent files. "),
            "Check MSnResults$AIFCoverage and confirm tentative matches independently.", call.=FALSE)
    }
    units <- nrow(targets) + auto * colSums(short)
    report <- .aif_stage("Fitting profiles", sum(units), started, progressInterval)
    run <- function(i,tick=NULL) {
        # Fit the two groups separately to preserve the dense NNLS results.
        fit <- function(t, n, cutoff, penalty, offset=0) {
            callback <- if (!is.null(tick)) function(done) tick(offset+done)
            x <- aif_fit(t,d$scanrts_ms1[[i]],d$scan_ms1[[i]],times[[i]],high[[i]],
                         ppm1,ppm2,n,sn,cutoff,rtTol,minFragmentIntensity,singlyCharged,penalty,callback)
            cbind(x,file=rep(i,nrow(x)))
        }
        dense <- fit(targets,minScans,shapeCor,0)
        if (!auto || !any(short[,i])) return(dense)
        sel <- short[targets[,4],i]
        rbind(dense,fit(targets[sel,,drop=FALSE],3L,max(.9,shapeCor),.05,nrow(targets)))
    }
    if (!progress) {
        out <- parallel::mclapply(files,run,mc.cores=workers)
    } else if (workers == 1L) {
        offsets <- c(0,cumsum(units))
        out <- lapply(files,function(i) {
            x <- run(i,function(n) report(offsets[i]+n))
            report(offsets[i+1L])
            x
        })
    } else {
        out <- .aif_parallel_fit(files, workers, run, units, report, progressInterval)
    }
    if (!all(vapply(out,is.matrix,logical(1)))) stop("AIF worker failed")
    if (progress) {
        report(sum(units),finish=TRUE)
        message("[AIF] Scoring fragment assignments")
    }
    a <- as.data.frame(do.call(rbind,out))
    a$scans <- coverage[cbind(a$feature,a$file)]
    a$method <- ifelse(a$scans<minScans,"short_ridge","dense_nnls")
    score <- function(x) .aif_score(x,ppm2,useSampleCor,sampleCor,minScore,minSamples)
    tentative <- score(a[a$scans<minScans,,drop=FALSE])
    a <- score(a[a$scans>=minScans,,drop=FALSE])
    tentative$keep <- tentative$keep & !is.na(tentative$sampleCor) &
        tentative$sampleCor>=.9 & tentative$shape>=.95 & tentative$residual<=.2
    if (includeSparse) a <- rbind(a,tentative)
    eligible <- pool & rowSums(few)>0L & rowSums(coverage>0L)>=poolMin
    report <- .aif_stage("Pooling sparse features",sum(eligible),started,progressInterval)
    pooled <- aif_pool(targets[eligible[targets[,4]],,drop=FALSE],
                       d$scanrts_ms1,d$scan_ms1,times,high,ppm1,ppm2,minFragmentIntensity,
                       singlyCharged,poolMin,max(.9,sampleCor),report)
    if (!is.null(report)) report(sum(eligible),finish=TRUE)
    pooled <- pooled[pooled[,"residual"]<=.2,,drop=FALSE]
    refs <- if (auto && !is.null(reference))
        .aif_reference(reference,p,coverage,minScans,d,times,high,ppm1,ppm2,
                       minFragmentIntensity,singlyCharged,started,progressInterval) else data.frame()
    report <- .aif_stage("Assembling spectra",length(files),started,progressInterval)
    results <- lapply(files,function(i) {
        x <- .aif_result(a[a$file==i,,drop=FALSE],energy)
        if (progress) report(i)
        x
    })
    mSet@MSnResults <- list(DecRes=results,
        AIFCoverage=coverage, AIFShort=tentative, AIFPooled=as.data.frame(pooled),
        AIFSettings=list(energy=energy,method=method,minScans=minScans,minSamples=minSamples,
                         poolMin=poolMin,includeSparse=includeSparse,useSampleCor=useSampleCor),
        AIFReference=refs)
    if (progress) {
        report(length(files),finish=TRUE)
        message("[AIF] Complete | elapsed ",.aif_duration(proc.time()[[3L]]-started))
    }
    mSet
}

# Retain only observed reference ions. A known RT is required for transfer
# and the original annotation ID is preserved even when several match.
.aif_reference <- function(ref,p,coverage,minScans,d,times,high,ppm1,ppm2,threshold,single,started,interval) {
    if (is.data.frame(ref)) {
        for (key in c("fragment","rt"))
            if (is.logical(ref[[key]]) && all(is.na(ref[[key]]))) ref[[key]] <- as.numeric(ref[[key]])
    }
    if (!is.data.frame(ref) || !all(c("id","precursor","fragment","rt") %in% names(ref)) ||
        !is.numeric(ref$precursor) || !is.numeric(ref$fragment) || !is.numeric(ref$rt) ||
        anyNA(ref$id) || any(!is.finite(ref$precursor) | ref$precursor<=0) ||
        any(!is.na(ref$fragment) & (!is.finite(ref$fragment) | ref$fragment<=0)))
        stop("Expected reference columns id, precursor, fragment and rt")
    mz <- rowMeans(p[,1:2,drop=FALSE])
    pairs <- asariLibraryPairs(mz,numeric(),ref$precursor,numeric(),ppm1,0,FALSE)
    hits <- list()
    report <- .aif_stage("Checking reference matches",length(pairs$feature),started,interval)
    for (k in seq_along(pairs$feature)) {
        if (!is.null(report)) report(k-1L)
        j <- pairs$feature[k]
        r <- ref[pairs$library[k],]
        if (!is.na(r$rt) && (r$rt<p[j,3] || r$rt>p[j,4])) next
        for (i in which(coverage[j,]<minScans)) {
            low <- d$scanrts_ms1[[i]]
            scans <- which(low>=p[j,3] & low<=p[j,4])
            hasIon <- function(x,m,ppm,limit) {
                any(abs(x[,1]-m)<=m*ppm*1e-6 & x[,2]>0 & x[,2]>=limit)
            }
            if (!any(vapply(d$scan_ms1[[i]][scans],hasIon,logical(1),mz[j],ppm1,0))) next
            if (coverage[j,i]==0L) {
                if (is.na(r$rt)) next
                fragment <- NA_real_
                method <- "MS1_transfer_candidate"
            } else {
                fragment <- r$fragment
                if (is.na(fragment) || (single && fragment>=mz[j]*(1-(ppm1+ppm2)*1e-6))) next
                idx <- which(times[[i]]>=p[j,3] & times[[i]]<=p[j,4])
                if (!any(vapply(high[[i]][idx],hasIon,logical(1),fragment,ppm2,threshold))) next
                method <- "library_assisted"
            }
            hits[[length(hits)+1L]] <- data.frame(feature=j,file=i,id=r$id,
                referenceMz=fragment,method=method)
        }
    }
    if (!is.null(report)) report(length(pairs$feature),finish=TRUE)
    if (length(hits)) unique(do.call(rbind,hits)) else data.frame()
}
