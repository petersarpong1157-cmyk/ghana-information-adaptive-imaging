# Stage 04B: larger finite-support development benchmarks
# Base R. No Ghana data or historical code execution. No baseline writes.
options(stringsAsFactors=FALSE)
root <- normalizePath(Sys.getenv("GHANA_V5_ROOT", unset = getwd()), winslash="/", mustWork=TRUE)
stopifnot(dir.exists(root))
out <- file.path(root,'10_Development_Experiments',paste0('S04B_',format(Sys.time(),'%Y%m%d_%H%M%S')))
stopifnot(!dir.exists(out)); dir.create(out,recursive=TRUE)
writeLines('INCOMPLETE',file.path(out,'STATUS.txt'))
tol <- 1e-10
bits <- function(n) as.integer(2^(seq_len(n)-1L))
mask <- function(s,n) as.integer(sum(bits(n)[s]))
ids <- function(m,n) which(bitwAnd(m,bits(n))!=0L)
key <- function(m,n) if(m==0L) 'EMPTY' else paste(ids(m,n),collapse=',')
subsets <- function(n,k) if(k==0L) list(integer()) else combn(seq_len(n),k,simplify=FALSE)
states <- function(n) as.matrix(expand.grid(rep(list(0:1),n),KEEP.OUT.ATTRS=FALSE))
# Exact finite-state payoff table. Actions remain common across states.
make_random <- function(n,eta,support){
 d <- 36L; m <- 10L; K <- 2L; region <- rep_len(1:3,d)
 F <- matrix(rbinom(d*n,1,.22),d,n); B <- matrix(rbinom(d*m,1,.30),d,m)
 pop <- sample(1:30,d,replace=TRUE); A <- states(n); A <- A[sample.int(nrow(A),support),,drop=FALSE]
 q <- runif(n,.25,.75); lo <- pmax(.05,q-.2); hi <- pmin(.95,q+.2)
 p <- .5*apply(A,1,function(a)prod(ifelse(a==1,lo,1-lo)))+.5*apply(A,1,function(a)prod(ifelse(a==1,hi,1-hi))); p <- p/sum(p)
 fixed <- F%*%t(A)>0; acts <- subsets(m,K)
 U <- vapply(acts,function(s){
  z <- fixed | matrix(rowSums(B[,s,drop=FALSE])>0,d,nrow(A))
  nat <- colSums(z*pop)/sum(pop)
  reg <- vapply(1:3,function(r)colSums(z[region==r,,drop=FALSE]*pop[region==r])/sum(pop[region==r]),numeric(nrow(A)))
  (1-eta)*nat+eta*apply(reg,1,min)
 },numeric(nrow(A)))
 list(A=A,p=p,U=U)
}
make_blocks <- function(block_sizes,w){
 n <- sum(block_sizes); L <- length(w); A <- states(n); acts <- states(L)
 p <- rep(1/nrow(A),nrow(A)); U <- matrix(0,nrow(A),nrow(acts)); end <- cumsum(block_sizes); start <- c(1,head(end,-1)+1)
 for(l in seq_len(L)){
  available <- rowSums(A[,start[l]:end[l],drop=FALSE])>0
  for(j in seq_len(nrow(acts))) U[,j] <- U[,j]+if(acts[j,l]==0) rep(2*w[l],nrow(A)) else w[l]*(1+2*available)
 }
 list(A=A,p=p,U=U/(3*sum(w)))
}
prepare <- function(obj){
 n <- ncol(obj$A); stopifnot(n<=16L,all(obj$p>0),abs(sum(obj$p)-1)<tol,all(obj$A%in%0:1),all(is.finite(obj$U)))
 W <- obj$U*obj$p; sm <- as.integer(obj$A%*%bits(n)); stopifnot(!anyDuplicated(sm))
 best <- apply(W,1,max); pp <- combn(seq_len(nrow(W)),2L)
 loss <- vapply(seq_len(ncol(pp)),function(i){a<-pp[1,i]; b<-pp[2,i]; max(0,best[a]+best[b]-max(W[a,]+W[b,]))},numeric(1))
 # Roundoff-scale losses omitted conservatively.
 keep <- which(loss>tol); keep <- keep[order(-loss[keep],keep)]
 a <- pp[1,keep]; b <- pp[2,keep]
 list(n=n,W=W,sm=sm,PI=sum(best),a=a,b=b,loss=loss[keep],diff=bitwXor(sm[a],sm[b]))
}
# One optimal common action per observation cell, using unconditional weights.
value <- function(P,S){
 scores <- rowsum(P$W,group=bitwAnd(P$sm,S),reorder=FALSE)
 sum(apply(scores,1,max))
}
# Budget-aware bound: choose disjoint pairs still indistinguishable at S.
# Pair losses cannot be avoided unless at least one differentiating feature is selected.
# Top-k sum of feature incident weights overestimates removable pair losses.
pair_bound <- function(P,S,R,k){
 eligible <- which(bitwAnd(P$diff,S)==0L)
 used <- rep(FALSE,nrow(P$W)); chosen <- integer()
 for(i in eligible){
  a <- P$a[i]; b <- P$b[i]
  if(!used[a]&&!used[b]){chosen<-c(chosen,i);used[c(a,b)]<-TRUE}
 }
 L <- sum(P$loss[chosen]); remain <- ids(R,P$n)
 removable <- vapply(remain,function(f)sum(P$loss[chosen][bitwAnd(P$diff[chosen],bits(P$n)[f])!=0L]),numeric(1))
 top <- sum(head(sort(removable,decreasing=TRUE),k))
 P$PI-max(0,L-top)
}
# Local budget relaxation. Blocks are disjoint and lie within S-observation cells.
# Each block is allowed its own verification subset of size <= k. This relaxes
# the global shared subset requirement, so summing local optima is an upper bound.
block_bound <- function(P,S,R,k,cap=8L){
  cells <- split(seq_len(nrow(P$W)),bitwAnd(P$sm,S))
  remain <- ids(R,P$n); blocks <- list(); local_evals <- 0L
  # Place high-conflict disjoint pairs together, then pack into small blocks.
  for(cell in cells){
    used <- rep(FALSE,nrow(P$W)); in_cell <- used; in_cell[cell] <- TRUE
    ordered <- integer()
    for(i in which(in_cell[P$a] & in_cell[P$b])){
      a<-P$a[i]; b<-P$b[i]
      if(!used[a] && !used[b]){ordered<-c(ordered,a,b);used[c(a,b)]<-TRUE}
    }
    ordered<-c(ordered,cell[!used[cell]])
    blocks<-c(blocks,unname(split(ordered,ceiling(seq_along(ordered)/cap))))
  }
  bound <- 0
  for(g in blocks){
    # Each feature induces a binary partition on this block. Drop constant
    # features and equivalent partitions (including complementary bit patterns).
    signatures <- vapply(remain,function(f){
      a<-as.integer(bitwAnd(P$sm[g],bits(P$n)[f])!=0L)
      if(a[1L]==1L) a<-1L-a
      paste(a,collapse='')
    },character(1))
    keep <- !duplicated(signatures) & grepl('1',signatures)
    f <- remain[keep]; kk <- min(k,length(f))
    # Exact kk suffices by free-information monotonicity within each block.
    local_sets <- if(kk==0L) list(integer()) else lapply(subsets(length(f),kk),function(j)f[j])
    local_values <- vapply(local_sets,function(t){
      scores<-rowsum(P$W[g,,drop=FALSE],group=bitwAnd(P$sm[g],mask(t,P$n)),reorder=FALSE)
      sum(apply(scores,1,max))
    },numeric(1))
    local_evals <- local_evals+length(local_values)
    bound <- bound+max(local_values)
  }
  stopifnot(length(unlist(blocks))==nrow(P$W),!anyDuplicated(unlist(blocks)))
  list(ub=bound,evals=local_evals,blocks=length(blocks))
}
# Exact-cardinality reference is valid for at-most budgets by free-information monotonicity.
reference <- function(P,b){
 masks <- vapply(subsets(P$n,b),mask,integer(1),n=P$n)
 vals <- vapply(masks,function(s)value(P,s),numeric(1))
 list(masks=masks,vals=vals,opt=max(vals))
}
solve <- function(P,b,ref,method,audit_enabled=TRUE){
 start_time <- proc.time()[[3L]]; audit_seconds <- 0; skipped <- 0L; block_seconds <- 0
 n <- P$n; full <- mask(seq_len(n),n); cache <- new.env(hash=TRUE,parent=emptyenv())
 queries <- 0L; requests <- 0L; nodes <- 0L; pruned <- 0L; forced <- 0L; tightened <- 0L; audit <- 0L; min_slack <- Inf; block_tightened <- 0L; local_evals <- 0L; block_count <- 0L; block_calls <- 0L
 oracle <- function(s){
  requests <<- requests+1L; nm <- as.character(s)
  if(!exists(nm,envir=cache,inherits=FALSE)){assign(nm,value(P,s),envir=cache);queries<<-queries+1L}
  get(nm,envir=cache,inherits=FALSE)
 }
 # Same greedy incumbent and feature ordering for both solvers.
 S <- 0L
 for(i in seq_len(b)){
  cand <- bits(n)[bitwAnd(S,bits(n))==0L]; v <- vapply(bitwOr(S,cand),oracle,numeric(1)); S <- bitwOr(S,cand[which.max(v)])
 }
 incumbent <- oracle(S); best_set <- S
 order_f <- order(-vapply(bits(n),oracle,numeric(1)),seq_len(n))
 improve <- function(s){v<-oracle(s);if(v>incumbent){incumbent<<-v;best_set<<-s}}
 dfs <- function(S,R,k){
  nodes <<- nodes+1L; nr <- length(ids(R,n)); stopifnot(k>=0L,k<=nr)
  if(k==0L){improve(S);forced<<-forced+1L;return(invisible(NULL))}
  if(k==nr){improve(bitwOr(S,R));forced<<-forced+1L;return(invisible(NULL))}
  ub0 <- oracle(bitwOr(S,R)); ub <- ub0
  if(method!='monotone_BB'){ub<-min(ub0,pair_bound(P,S,R,k));if(ub<ub0-tol)tightened<<-tightened+1L}
  bb <- NULL
  use_block <- method=='block_bound_BB' || (method=='selective_BB' && ub>incumbent+tol && (ub-incumbent <= 0.025 || k<=2L))
  if(method=='selective_BB' && !use_block) skipped <<- skipped+1L
  if(use_block){
    bt <- proc.time()[[3L]]
    bb<-block_bound(P,S,R,k)
    block_seconds <<- block_seconds+proc.time()[[3L]]-bt
    local_evals<<-local_evals+bb$evals;block_count<<-block_count+bb$blocks;block_calls<<-block_calls+1L
    if(bb$ub<ub-tol)block_tightened<<-block_tightened+1L
    # Audit the block bound itself, even when another bound is tighter.
    ub<-min(ub,bb$ub)
  }
  # Independent audit only: exhaustive reference values never enter search decisions.
  if(audit_enabled){
  at <- proc.time()[[3L]]
  allowed <- bitwOr(S,R); eligible <- bitwAnd(ref$masks,S)==S & bitwAnd(ref$masks,allowed)==ref$masks
  stopifnot(any(eligible)); slack <- ub-max(ref$vals[eligible]); stopifnot(slack>=-tol); if(!is.null(bb))stopifnot(bb$ub>=max(ref$vals[eligible])-tol)
  audit_seconds <<- audit_seconds+proc.time()[[3L]]-at
  audit <<- audit+1L; min_slack <<- min(min_slack,slack)
  }
  if(ub<=incumbent+tol){pruned<<-pruned+1L;return(invisible(NULL))}
  f <- order_f[which(bitwAnd(R,bits(n)[order_f])!=0L)[1L]]; bit <- bits(n)[f]; rest <- bitwXor(R,bit)
  dfs(bitwOr(S,bit),rest,k-1L); dfs(S,rest,k)
  invisible(NULL)
 }
 dfs(0L,full,b)
 stopifnot(length(ids(best_set,n))==b); if(!is.null(ref)) stopifnot(abs(incumbent-ref$opt)<=tol)
 list(search_seconds=max(0,proc.time()[[3L]]-start_time-audit_seconds),audit_seconds=audit_seconds,block_seconds=block_seconds,skipped=skipped,value=incumbent,set=key(best_set,n),nodes=nodes,pruned=pruned,forced=forced,unique_queries=queries,oracle_requests=requests,tightened=tightened,block_tightened=block_tightened,local_evals=local_evals,block_count=block_count,block_calls=block_calls,bound_audits=audit,min_bound_slack=if(audit)min_slack else NA_real_)
}
# Fixed new development design; no threshold tuning on these instances.
set.seed(20261216)
methods <- c("monotone_BB","pair_bound_BB","block_bound_BB","selective_BB")
rows <- list(); timings <- list(); prep <- list(); reps <- 3L
for(i in seq_len(6L)){
 n <- rep(c(10L,12L,14L),each=2L)[i]; eta <- rep(c(0,.75),3L)[i]
 support <- if(n==10L)128L else 256L
 obj <- make_random(n,eta,support)
 t0 <- proc.time()[[3L]]; P <- prepare(obj); prep_s <- proc.time()[[3L]]-t0
 base <- value(P,0L)
 for(b in c(2L,4L)){
  t0 <- proc.time()[[3L]]; ref <- reference(P,b); ref_s <- proc.time()[[3L]]-t0
  prep[[length(prep)+1L]] <- data.frame(instance=i,budget=b,prepare_seconds=prep_s,reference_seconds=ref_s,reference_subsets=length(ref$masks))
  audited <- lapply(methods,function(m)solve(P,b,ref,m,TRUE)); names(audited)<-methods
  # Timed runs do not access the exhaustive reference or node audits.
  for(r in seq_len(reps)){
   for(m in sample(methods)){
    t0 <- proc.time()[[3L]]; z <- solve(P,b,NULL,m,FALSE); elapsed <- proc.time()[[3L]]-t0
    stopifnot(abs(z$value-ref$opt)<=tol,z$nodes==audited[[m]]$nodes,z$unique_queries==audited[[m]]$unique_queries)
    timings[[length(timings)+1L]] <- data.frame(instance=i,budget=b,method=m,replicate=r,elapsed_seconds=elapsed)
   }
  }
  for(m in methods){
   z<-audited[[m]]
   rows[[length(rows)+1L]]<-data.frame(instance=i,facilities=n,states=support,eta=eta,budget=b,method=m,base=base,exact=ref$opt,perfect_info=P$PI,as.data.frame(z),gap=ref$opt-z$value)
  }
  cat('Instance',i,'budget',b,': PASS\n'); flush.console()
 }
}
res<-do.call(rbind,rows); tm<-do.call(rbind,timings); prep<-do.call(rbind,prep)
stopifnot(nrow(res)==48L,nrow(tm)==144L,all(abs(res$gap)<=tol),all(res$value>=res$base-tol),all(res$value<=res$perfect_info+tol))
med<-aggregate(elapsed_seconds~instance+budget+method,tm,median)
summary<-aggregate(cbind(nodes,pruned,unique_queries,local_evals,block_calls,bound_audits)~method,res,sum)
summary<-merge(summary,aggregate(elapsed_seconds~method,med,sum),by='method'); names(summary)[names(summary)=='elapsed_seconds']<-'sum_case_median_seconds'
write.csv(res,file.path(out,'Certified_Search_Results.csv'),row.names=FALSE)
write.csv(tm,file.path(out,'Unaudited_Timing_Repeats.csv'),row.names=FALSE)
write.csv(med,file.path(out,'Case_Median_Timings.csv'),row.names=FALSE)
write.csv(prep,file.path(out,'Preprocessing_and_Reference_Timings.csv'),row.names=FALSE)
write.csv(summary,file.path(out,'Search_Work_Summary.csv'),row.names=FALSE)
report<-c('STAGE 04B LARGER FINITE-SUPPORT DEVELOPMENT BENCHMARK',paste('Exact optimum reconciliations:',sum(abs(res$gap)<=tol),'/',nrow(res)),paste('Unaudited timed runs:',nrow(tm)),paste('Node upper-bound audits:',sum(res$bound_audits)),paste('Maximum absolute gap:',max(abs(res$gap))),'Finite support sampled without replacement; normalized latent-mixture weights on sampled states only. Not full-distribution optima.','Common pair preprocessing and exhaustive reference excluded from search timings; preprocessing separately recorded once per instance (repeated in budget rows).','All methods retain the same branching and incumbent rules; selective threshold unchanged.','Ghana data used: NO','Fresh confirmatory evaluation: NO','STAGE 04B PASS',paste('Output:',out))
writeLines(report,file.path(out,'Stage_04B_Report.txt'));writeLines(capture.output(sessionInfo()),file.path(out,'R_Environment.txt'));writeLines('PASS',file.path(out,'STATUS.txt'));cat(paste(report,collapse='\n'),'\n');print(summary,row.names=FALSE);print(med,row.names=FALSE)
