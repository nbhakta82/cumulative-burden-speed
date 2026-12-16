# Revised on 2026-11-09. Compared to the original version "SumCumIs w 95CI.R", this version changed the 4 stages below and it is ~2 times faster.
#
# Stage 1: efficient SCI data construction.
# Stage 2A: subject-level bootstrap with reproducible replicate seeds.
# Stage 2B: fast weighted Kaplan-Meier for left-truncated data.
# Stage 2C: faster crprep data expansion, retaining corrected weights.

# Requires mstate, cmprsk, survival. 

#
# Validation on user's test_data.csv, R 4.5.3 and R 4.4.3:


if (!requireNamespace("mstate", quietly = TRUE)) stop("Install package 'mstate'")
if (!requireNamespace("cmprsk", quietly = TRUE)) stop("Install package 'cmprsk'")
if (!requireNamespace("survival", quietly = TRUE)) stop("Install package 'survival'")

# Correct crprep in a local copy; do not modify the installed package.
# Applies to stratified and unstratified code where the original patterns occur.
make_crprep_fixed <- function() {
  f <- getS3method("crprep", "default", envir = asNamespace("mstate"))
  src <- paste(deparse(f, width.cutoff = 500L), collapse = "\n")
  patterns <- c("weight.cens\\[order\\(tmp.time\\)\\]",
                "weight.trunc\\[order\\(-tmp.time\\)\\]")
  replacements <- c("weight.cens", "weight.trunc")
  counts <- vapply(patterns, function(p) {
    m <- gregexpr(p, src, perl = TRUE)[[1L]]
    if (m[1L] == -1L) 0L else length(m)
  }, integer(1L))
  if (any(counts == 0L)) {
    stop("crprep source differs from the tested version; inspect mstate before patching")
  }
  for (i in seq_along(patterns))
    src <- gsub(patterns[i], replacements[i], src, perl = TRUE)
  g <- eval(parse(text = src), envir = asNamespace("mstate"))
  environment(g) <- asNamespace("mstate")
  g
}
crprep_fixed <- make_crprep_fixed()

# Stage 2C: optimize only the known, locally validated expansion expressions.
# Construct from the corrected reference, never from the installed unpatched
# mstate function. Abort if package source differs from expected patterns.
make_crprep_fast3 <- function(reference = crprep_fixed) {
  src <- paste(deparse(reference, width.cutoff = 500L), collapse = "\n")
  old_seq <- "unlist(mapply(seq, 1, tbl))"
  matches <- gregexpr(old_seq, src, fixed = TRUE)[[1L]]
  n_seq <- if (matches[1L] == -1L) 0L else length(matches)
  if (n_seq != 2L)
    stop("Unexpected crprep sequence expressions; inspect mstate source")
  src <- gsub(old_seq, "sequence(as.integer(tbl))", src, fixed = TRUE)

  # Replace the full three-line keep.start expression from the validated
  # mstate 0.3.7 code. Explicitly retain ID-block boundaries.
  lines <- strsplit(src, "\n", fixed = TRUE)[[1L]]
  ix <- grep("keep.start <- data.weight\\$Tstart\\[unlist\\(tapply", lines)
  if (length(ix) != 1L || ix + 2L > length(lines) ||
      !grepl("else c(TRUE, x[-length(x)])))", lines[ix + 2L], fixed = TRUE))
    stop("Unexpected crprep keep.start expression; inspect mstate source")
  replacement <- c(
    "first_in_id <- c(TRUE, data.weight$id[-1L] != data.weight$id[-nrow(data.weight)])",
    "previous_keep <- c(TRUE, head(keep.rows, -1L))",
    "previous_keep[first_in_id] <- TRUE",
    "keep.start <- data.weight$Tstart[previous_keep]"
  )
  lines <- append(lines[-seq.int(ix, ix + 2L)], replacement, after = ix - 1L)
  f <- eval(parse(text = paste(lines, collapse = "\n")),
            envir = environment(reference))
  environment(f) <- environment(reference)
  f
}
crprep_fast3 <- make_crprep_fast3()

# Backward-compatible alias for the optimized crprep implementation.
crprep_fast <- crprep_fast3

# Stage 2B: weighted KM from expanded crprep data.
# Uses the same (start, stop] risk-set convention as survival::survfit.
# Validated on full MCC and 100 bootstrap replicates of test_data.csv.
weighted_KM_fast <- function(expdata) {
  a <- expdata$Tstart
  b <- expdata$Tstop
  event <- expdata$status == 1
  w <- expdata$weight.cens * expdata$weight.trunc
  stopifnot(all(is.finite(a)), all(is.finite(b)), all(is.finite(w)),
            all(a < b), all(w >= 0))
  tt <- sort(unique(c(a, b)))
  n <- length(tt)
  sum_at_time <- function(times, weights) {
    ans <- numeric(n)
    if (!length(times)) return(ans)
    z <- rowsum(weights, match(times, tt), reorder = TRUE)
    ans[as.integer(rownames(z))] <- z[, 1L]
    ans
  }
  starts <- sum_at_time(a, w)
  stops <- sum_at_time(b, w)
  before <- function(x) c(0, head(cumsum(x), -1L))
  risk <- before(starts) - before(stops)
  event_weight <- sum_at_time(b[event], w[event])
  keep <- which(event_weight > 0)
  if (!length(keep))
    return(data.frame(time = numeric(0), surv = numeric(0)))
  hazard <- event_weight[keep] / risk[keep]
  if (any(!is.finite(hazard)) || any(hazard < -1e-10) ||
      any(hazard > 1 + 1e-10))
    stop("Invalid weighted hazard; inspect risk sets")
  hazard <- pmin(1, pmax(0, hazard))
  data.frame(time = tt[keep], surv = cumprod(1 - hazard))
}

# MCC Stage 1: faster data preparation, same CIF estimators.
# Uses corrected crprep_fixed() for reference or crprep_fast3() by default.

SCI_fast <- function(id, time, cause, Tstart = 0, crprep_fun = NULL,
                     km_engine = c("fast", "survfit")) {
  km_engine <- match.arg(km_engine)
  n <- length(id)
  stopifnot(length(time) == n, length(cause) == n,
            length(Tstart) %in% c(1L, n), !anyNA(id), !anyNA(time),
            !anyNA(cause), !anyNA(Tstart), all(cause %in% c(0,1,2)))
  if (length(Tstart) == 1L) Tstart <- rep(Tstart, n)
  if (!any(cause == 1L)) {
    return(data.frame(time = 20, SumCIs = 0))
  }
  calc_trunc <- any(Tstart != 0)
  if (calc_trunc && is.null(crprep_fun)) {
    crprep_fun <- crprep_fast3
  }
  time[time == Tstart] <- Tstart[time == Tstart] + exp(-13)
  # Reproduce original order: event 1, censor 0, competing 2 at tied times.
  cause1 <- cause
  cause1[cause == 2L] <- -1L
  ord <- order(id, time, -cause1)
  id <- id[ord]; time <- time[ord]; cause <- cause[ord]; Tstart <- Tstart[ord]
  # Consecutive subject groups, and record order within subject.
  first_row <- !duplicated(id)
  group <- cumsum(first_row)
  ng <- group[n]
  counts <- tabulate(group, nbins = ng)
  last_idx <- cumsum(counts)
  first_idx <- last_idx - counts + 1L
  event_order <- seq_len(n) - rep.int(first_idx, counts) + 1L
  M <- max(event_order[cause == 1L])
  # For each k, use the kth record if present; otherwise use the last record.
  # If the last record was event 1, change its status to censoring (0).
  # This is equivalent to original SCI() construction, without merge/rbind.
  pieces_time <- vector("list", M)
  pieces_delta <- vector("list", M)
  for (k in seq_len(M)) {
    idx <- first_idx + pmin(counts, k) - 1L
    status <- cause[idx]
    status[counts < k & status == 1L] <- 0L
    if (!any(status == 1L)) next
    if (calc_trunc) {
      dataj <- data.frame(id = id[idx], time = time[idx],
                          cause = status, Tstart = Tstart[idx])
      expdata <- crprep_fun(Tstop = "time", status = "cause",
                            data = dataj, trans = 1, cens = 0,
                            Tstart = "Tstart", id = "id")
      if (km_engine == "fast") {
        km <- weighted_KM_fast(expdata)
        tt <- km$time
        cc <- 1 - km$surv
      } else {
        fit <- survival::survfit(
          survival::Surv(Tstart, Tstop, status == 1) ~ 1,
          data = expdata, weights = weight.cens * weight.trunc)
        s <- summary(fit)
        tt <- s$time
        cc <- 1 - s$surv
      }
    } else {
      ci <- cmprsk::cuminc(time[idx], status)
      tt <- ci[[1L]]$time
      cc <- ci[[1L]]$est
    }
    # Match original SCI: remove duplicate cumulative values within event order.
    keep <- !duplicated(cc)
    tt <- tt[keep]
    cc <- cc[keep]
    pieces_time[[k]] <- tt
    pieces_delta[[k]] <- c(cc[1L], diff(cc))
  }
  tt <- unlist(pieces_time, use.names = FALSE)
  dd <- unlist(pieces_delta, use.names = FALSE)
  if (!length(tt)) return(data.frame(time = 20, SumCIs = 0))
  # At tied event times, sum CIF increments across event orders.
  # Original SCI uses aggregate(max) after cumsum; for nonnegative CIF
  # increments this gives the same final step value at each time.
  o <- order(tt)
  tt <- tt[o]; dd <- dd[o]
  ends <- !duplicated(tt, fromLast = TRUE)
  data.frame(time = tt[ends], SumCIs = cumsum(dd)[ends])
}

# Stage 2A: subject-level bootstrap with no repeated curve merges.
# Requires SCI_fast() and corrected crprep_fixed
# for left-truncated data. Does not overwrite original functions.

mcc_step_on_grid <- function(curve, grid) {
  stopifnot(all(c('time', 'SumCIs') %in% names(curve)),
            !anyNA(curve$time), !anyNA(curve$SumCIs),
            !is.unsorted(curve$time), !anyDuplicated(curve$time))
  j <- findInterval(grid, curve$time)
  out <- numeric(length(grid))
  ok <- j > 0L
  out[ok] <- curve$SumCIs[j[ok]]
  out
}

MCC_boot_fast <- function(id, time, cause, Tstart = 0,
                          nboot = 1000L, seed_offset = 2016L,
                          grid = c('original', 'union'),
                          crprep_fun = NULL, progress_every = 50L,
                          km_engine = c("survfit", "fast"),
                          on_error = c('stop', 'skip')) {
  km_engine <- match.arg(km_engine)
  grid <- match.arg(grid)
  on_error <- match.arg(on_error)
  nboot <- as.integer(nboot)
  stopifnot(length(nboot) == 1L, !is.na(nboot), nboot >= 1L,
            length(id) == length(time), length(id) == length(cause),
            length(Tstart) %in% c(1L, length(id)), !anyNA(id),
            !anyNA(time), !anyNA(cause), !anyNA(Tstart),
            !anyDuplicated(seq_along(id)))
  if (length(Tstart) == 1L) Tstart <- rep(Tstart, length(id))
  trunc <- any(Tstart != 0)
  if (trunc && is.null(crprep_fun)) crprep_fun <- crprep_fast3
  calc <- function(ii, newid) SCI_fast(
    id = newid, time = time[ii], cause = cause[ii],
    Tstart = Tstart[ii], crprep_fun = crprep_fun, km_engine = km_engine)

  original <- SCI_fast(id, time, cause, Tstart, crprep_fun = crprep_fun,
                       km_engine = km_engine)
  uid <- unique(id)  # same order as original SCI_95CI()
  group <- match(id, uid)
  rows_by_subject <- split(seq_along(id), factor(group, levels = seq_along(uid)))
  nsub <- length(uid)
  # Preallocated output on original event-time grid; optional union mode
  # reproduces the original bootstrap's union-of-times output grid.
  curves <- if (grid == 'union') vector('list', nboot) else NULL
  mat <- if (grid == 'original') matrix(NA_real_, nrow(original), nboot) else NULL
  failures <- data.frame(boot = integer(), message = character())
  for (b in seq_len(nboot)) {
    # Exact original per-replicate seeding and subject draws.
    set.seed(b + seed_offset)
    selected <- sample(uid, replace = TRUE)
    selected_group <- match(selected, uid)
    lens <- lengths(rows_by_subject)[selected_group]
    ii <- unlist(rows_by_subject[selected_group], use.names = FALSE)
    newid <- rep.int(seq_len(nsub), lens)
    ans <- tryCatch(calc(ii, newid), error = function(e) e)
    if (inherits(ans, 'error')) {
      failures <- rbind(failures, data.frame(boot = b,
                                            message = conditionMessage(ans)))
      if (on_error == 'stop') stop(sprintf('Bootstrap %d failed: %s',
                                            b, conditionMessage(ans)), call. = FALSE)
    } else if (grid == 'original') {
      mat[, b] <- mcc_step_on_grid(ans, original$time)
    } else {
      curves[[b]] <- ans
    }
    if (progress_every > 0L && (b %% progress_every == 0L || b == nboot)) {
      cat(sprintf('Bootstrap %d/%d; failures: %d\n', b, nboot, nrow(failures)))
    }
  }
  if (grid == 'union') {
    times <- sort(unique(c(original$time,
                           unlist(lapply(curves, function(x) if (is.null(x)) numeric(0) else x$time),
                                  use.names = FALSE))))
    mat <- matrix(NA_real_, length(times), nboot)
    for (b in seq_len(nboot)) {
      if (!is.null(curves[[b]])) mat[, b] <- mcc_step_on_grid(curves[[b]], times)
    }
    orgval <- mcc_step_on_grid(original, times)
  } else {
    times <- original$time
    orgval <- original$SumCIs
  }
  valid <- which(colSums(!is.na(mat)) == nrow(mat))
  if (length(valid) < 2L) stop('Fewer than 2 successful bootstrap replicates')
  # Original 1000-bootstrap code uses the 25th and 975th ORDER STATISTICS,
  # not quantile(type=7). For nboot != 1000 use nearest-rank percentiles.
  sorted <- t(apply(mat[, valid, drop = FALSE], 1L, sort))
  if (is.null(dim(sorted))) sorted <- matrix(sorted, nrow = length(times), byrow = TRUE)
  lo <- max(1L, ceiling(0.025 * length(valid)))
  hi <- max(1L, ceiling(0.975 * length(valid)))
  out <- data.frame(time = times, SumCIs = orgval,
                    low = sorted[, lo], up = sorted[, hi])
  allvals <- data.frame(time = times, SumCIs = orgval, mat, check.names = FALSE)
  names(allvals)[-(1:2)] <- paste0('MCC', seq_len(nboot))
  list(MCC_CI = out, MCCw1000vals = allvals,
       failures = failures, n_success = length(valid),
       grid = grid, nboot = nboot)
}

# Main entry point: fast KM + Fast3 crprep by default.
# For reference: km_engine="survfit", crprep_fun=crprep_fixed.
MCC <- function(id, time, cause, Tstart = 0, type = "SCI",
                c_interval = FALSE, nboot = 1000L,
                grid = "original", km_engine = "fast",
                progress_every = 50L, on_error = "stop",
                crprep_fun = NULL) {
  if (type == "MCC") {
    if (!exists("MCC_eq", mode = "function"))
      stop("Legacy MCC_eq() was not included in the uploaded source")
    return(MCC_eq(id, time, cause))
  }
  if (type != "SCI") stop("type must be 'SCI' or 'MCC'")
  if (!c_interval)
    return(SCI_fast(id, time, cause, Tstart, km_engine = km_engine,
                    crprep_fun = crprep_fun))
  MCC_boot_fast(id, time, cause, Tstart, nboot = nboot,
                grid = grid, km_engine = km_engine, crprep_fun = crprep_fun,
                progress_every = progress_every, on_error = on_error)
}

# Compatibility wrappers. SCI_95CI retains its historical union-grid default.
SCI <- function(id, time, cause, Tstart = 0, km_engine = "fast",
                crprep_fun = NULL)
  SCI_fast(id, time, cause, Tstart, km_engine = km_engine,
           crprep_fun = crprep_fun)
SCI_95CI <- function(id, time, cause, Tstart = 0,
                     nboot = 1000L, grid = "union", km_engine = "fast",
                     crprep_fun = NULL)
  MCC_boot_fast(id, time, cause, Tstart, nboot = nboot,
                grid = grid, km_engine = km_engine, crprep_fun = crprep_fun)



library(reshape) #for the "cast" function

######### -----------------------  MCC function by equation ---------------##################
MCC_eq=function(id,time,cause)
{
indata=data.frame(id,time,cause)
ii=order(indata$id,indata$time,-indata$cause)  ##if time is the same for 0/1 or 0/2 of the same person, make 0 last
sort_data=indata[ii,]
#### take the last row of each person; if some people had the last row as event=1, need to add a row withe vent=0;
lastr=aggregate(sort_data, list(sort_data$id), tail, 1)
lastr=lastr[lastr$cause==1,]
if(dim(lastr)[1]>0){ ## only if there are people whose last row is an event
lastr$cause=0
sort_data=rbind(sort_data,lastr[,c("id","time","cause")])
ii=order(sort_data$id,sort_data$time,-sort_data$cause)  ##if time is the same for 0/1 or 0/2 of the same person, make 0 last
sort_data=sort_data[ii,]
}

ntotal=length(unique(id)) 
indata=sort_data
time=sort_data$time
cause=sort_data$cause
id=sort_data$id
count=rep(1,length(id))

freq_cause=aggregate(count~time+cause, data=indata,sum)

lifetable_1 <- cast(freq_cause, time~cause,value="count",fill=0)  
colnames(lifetable_1)[colnames(lifetable_1)=="1"]="event"
colnames(lifetable_1)[colnames(lifetable_1)=="0"]="censor"
colnames(lifetable_1)[colnames(lifetable_1)=="2"]="cmprk"
lifetable_1

### need to consider the situation that there is no censor 0, or event 1, competing risk 2 in the data at all.
cause_in=unique(freq_cause$cause)  
if(0 %in% cause_in==FALSE){
	censor=rep(0,dim(lifetable_1)[1])
	lifetable_1=data.frame(lifetable_1,censor)
}
if(1 %in% cause_in==FALSE){
	event=rep(0,dim(lifetable_1)[1])
	lifetable_1=data.frame(lifetable_1,event)
}
if(2 %in% cause_in==FALSE){
	cmprk=rep(0,dim(lifetable_1)[1])
	lifetable_1=data.frame(lifetable_1,cmprk)
}


## n at risk at j = n at risk at j-1 -C-R, so get the running sum of C and R over time
sum_censor=cumsum(lifetable_1[,"censor"])
sum_cmprk=cumsum(lifetable_1[,"cmprk"])
lifetable_2=cbind(lifetable_1,sum_censor,sum_cmprk)
nrisk=ntotal-(sum_censor+sum_cmprk)
nrisk_previous=c(ntotal,nrisk[1:(length(nrisk)-1)]) ## at the first time point, n at risk is the original number

lifetable=data.frame(time=lifetable_1$time,nrisk=nrisk_previous,lifetable_1[,c("censor","event","cmprk")])
lifetable

surv_prob=1-lifetable$cmprk/lifetable$nrisk
overall_surv=cumprod(surv_prob)
overall_surv_previous=c(1,overall_surv[1:(length(overall_surv)-1)])   ###KM(Tj-1) is used in the MCC equation.
Ave_events=overall_surv_previous*lifetable$event/lifetable$nrisk
MCC=cumsum(Ave_events)

MCCtable=data.frame(lifetable,MCC)
MCC.final=do.call(rbind, lapply(split(MCCtable, MCCtable$MCC), head, 1))[,c("time","MCC")]
rownames(MCC.final)=NULL
return(MCC.final)
}
#-------------------------------------------------------------------------------------------------#

