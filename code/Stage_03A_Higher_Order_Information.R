# Stage 03A: higher-order information value and local-search limitations
# Base R. Synthetic development evidence only. No historical data writes.
options(stringsAsFactors=FALSE)
root <- normalizePath(Sys.getenv("GHANA_V5_ROOT", unset = getwd()), winslash="/", mustWork=TRUE)
stopifnot(dir.exists(root))
out <- file.path(root,'10_Development_Experiments',paste0('S03A_',format(Sys.time(),'%Y%m%d_%H%M%S')))
stopifnot(!dir.exists(out)); dir.create(out,recursive=TRUE)
writeLines('INCOMPLETE',file.path(out,'STATUS.txt'))
tol <- 1e-10
key <- function(S) if(length(S)) paste(sort(unique(S)),collapse=',') else 'EMPTY'
subs <- function(x,k) if(k==0L) list(integer()) else lapply(combn(seq_along(x),k,simplify=FALSE),function(i)x[i])
allsets <- function(n) unlist(lapply(0:n,function(k)subs(seq_len(n),k)),recursive=FALSE)
# Exact observation-cell optimization. Probabilities are unconditional weights.
value <- function(S,A,U,p){
 h <- if(length(S)) apply(A[,S,drop=FALSE],1,paste,collapse=':') else rep('none',nrow(A))
 groups <- split(seq_len(nrow(A)),h); chosen <- integer(nrow(A))
 for(idx in groups) chosen[idx] <- which.max(colSums(U[idx,,drop=FALSE]*p[idx]))
 stopifnot(all(vapply(groups,function(idx)length(unique(chosen[idx]))==1L,logical(1))))
 sum(p*U[cbind(seq_along(p),chosen)])
}
# Each block contains a fixed-service community A of weight 2w and an
# uncovered community B of weight w. Exactly one mobile unit per block.
# All fixed facilities within a block serve A. All states are independent fair bits.
instance <- function(block_sizes,w){
 n <- sum(block_sizes); L <- length(w)
 stopifnot(length(block_sizes)==L,all(w>0),all(block_sizes>=1))
 A <- as.matrix(expand.grid(rep(list(0:1),n)))
 p <- rep(1/nrow(A),nrow(A))
 acts <- as.matrix(expand.grid(rep(list(0:1),L))) # 0=A, 1=B
 U <- matrix(0,nrow(A),nrow(acts)); end <- cumsum(block_sizes); start <- c(1,head(end,-1)+1)
 for(l in seq_len(L)){
  available <- rowSums(A[,start[l]:end[l],drop=FALSE])>0
  for(j in seq_len(nrow(acts))) U[,j] <- U[,j]+if(acts[j,l]==0) rep(2*w[l],nrow(A)) else w[l]*(1+2*available)
 }
 U <- U/(3*sum(w)); S <- allsets(n)
 vals <- setNames(vapply(S,value,numeric(1),A=A,U=U,p=p),vapply(S,key,character(1)))
 base <- vals[['EMPTY']]; pi <- sum(p*apply(U,1,max))
 stopifnot(all(vals>=base-tol),all(vals<=pi+tol),abs(vals[[key(seq_len(n))]]-pi)<tol)
 for(s in S) for(f in setdiff(seq_len(n),s)) stopifnot(vals[[key(c(s,f))]]>=vals[[key(s)]]-tol)
 list(vals=vals,sets=S,base=base,pi=pi,n=n)
}
search <- function(obj,b,look=2L,swap=FALSE){
 S <- integer(); pool <- seq_len(obj$n); seen <- character()
 oracle <- function(s){k<-key(s);seen<<-union(seen,k);obj$vals[[k]]}
 best <- function(cands) cands[[which.max(vapply(cands,oracle,numeric(1)))]]
 while(length(S)<b){
  k <- min(look,b-length(S)); S <- best(lapply(subs(setdiff(pool,S),k),function(z)sort(c(S,z))))
 }
 if(swap) repeat {
  if(!length(S)||length(S)==obj$n) break
  candidates <- unlist(lapply(S,function(f)lapply(setdiff(pool,S),function(g)sort(c(setdiff(S,f),g)))),recursive=FALSE)
  z <- best(candidates); if(oracle(z)<=oracle(S)+tol) break; S<-z
 }
 stopifnot(length(S)==b,!anyDuplicated(S))
 list(set=key(S),v=oracle(S),queries=length(seen))
}
# General m-way complementarity family. Every proper subset has zero VOI.
rows <- list()
for(m in 2:6){
 obj <- instance(m,1); expected0 <- 1-2^(1-m)/3; expectedPI <- 1-2^(-m)/3
 stopifnot(abs(obj$base-expected0)<tol,abs(obj$pi-expectedPI)<tol)
 sizes <- lengths(obj$sets)
 stopifnot(all(abs(obj$vals[sizes<m]-obj$base)<tol))
 for(k in 0:m) rows[[length(rows)+1L]] <- data.frame(m=m,verified=k,subsets=sum(sizes==k),min_value=min(obj$vals[sizes==k]),max_value=max(obj$vals[sizes==k]),max_voi=max(obj$vals[sizes==k])-obj$base)
 cat('Higher-order family m =',m,': PASS\n')
}
family <- do.call(rbind,rows)
# Three-block counterexample: one core block (3 facilities) and two
# small independent distractor blocks (1 facility each). One mobile per block.
# Core joint raw gain = 1/8; each distractor raw gain = epsilon/2.
# For 0 < epsilon < 1/8, both distractors together are worse than core.
results <- list(); sets_out <- list()
for(eps in c(.1,.02,.005,.001)){
 obj <- instance(c(3L,1L,1L),c(1,eps,eps)); b <- 3L
 idx <- which(lengths(obj$sets)<=b); opt <- idx[which.max(obj$vals[idx])]
 optval <- obj$vals[opt]; optset <- key(obj$sets[[opt]])
 stopifnot(optset=='1,2,3',abs(optval-obj$base-(1/8)/(3*(1+2*eps)))<tol)
 for(method in c('greedy','pair','pair_swap','triple')){
  a <- search(obj,b,if(method=='greedy')1L else if(method=='triple')3L else 2L,method=='pair_swap')
  stopifnot(a$v<=optval+tol)
  if(method=='pair_swap') stopifnot(abs(a$v-obj$base-eps/(3*(1+2*eps)))<tol,a$v<optval-tol)
  if(method=='triple') stopifnot(abs(a$v-optval)<tol)
  results[[length(results)+1L]] <- data.frame(epsilon=eps,method=method,set=a$set,exact_set=optset,base=obj$base,value=a$v,exact=optval,gap=optval-a$v,voi=a$v-obj$base,voi_ratio=(a$v-obj$base)/(optval-obj$base),unique_queries=a$queries)
 }
 sets_out[[length(sets_out)+1L]] <- data.frame(epsilon=eps,set=names(obj$vals),value=unname(obj$vals))
 cat('Distractor counterexample epsilon =',eps,': PASS\n')
}
res <- do.call(rbind,results)
write.csv(family,file.path(out,'Higher_Order_Family.csv'),row.names=FALSE)
write.csv(res,file.path(out,'Distractor_Algorithm_Results.csv'),row.names=FALSE)
write.csv(do.call(rbind,sets_out),file.path(out,'Distractor_All_Subset_Values.csv'),row.names=FALSE)
report <- c('STAGE 03A HIGHER-ORDER INFORMATION VALUE','General complementarity family m=2,...,6: PASS','All proper subsets have zero VOI: PASS','Monotonicity and perfect-information bounds: PASS','Pair plus single exchange counterexample (partitioned fleet): PASS','Triple lookahead on constructed examples: PASS','No positive constant VOI approximation ratio for this pair-swap rule on the constructed family as epsilon tends to zero (analytical argument; not a total utility ratio)','Ghana data used: NO','Fresh confirmatory evaluation: NO','STAGE 03A PASS',paste('Output:',out))
writeLines(report,file.path(out,'Stage_03A_Report.txt')); writeLines(capture.output(sessionInfo()),file.path(out,'R_Environment.txt')); writeLines('PASS',file.path(out,'STATUS.txt'))
cat(paste(report,collapse='\n'),'\n'); print(family,row.names=FALSE); print(res,row.names=FALSE)
