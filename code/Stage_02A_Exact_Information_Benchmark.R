# Stage 02A: exact finite-state information acquisition benchmark
# Base R only. Synthetic examples; no historical scripts or data modified.
options(stringsAsFactors=FALSE)
root <- normalizePath(Sys.getenv("GHANA_V5_ROOT", unset = getwd()), winslash="/", mustWork=TRUE)
stopifnot(dir.exists(root))
out <- file.path(root,'10_Development_Experiments',paste0('S02A_',format(Sys.time(),'%Y%m%d_%H%M%S')))
stopifnot(!dir.exists(out)); dir.create(out,recursive=TRUE)
writeLines('INCOMPLETE',file.path(out,'STATUS.txt'))
tol <- 1e-9
subsets <- function(n,k) if(k==0L) list(integer()) else combn(seq_len(n),k,simplify=FALSE)
key <- function(s) if(length(s)) paste(sort(s),collapse=',') else 'EMPTY'
# F: demand by fixed facility; B: demand by mobile site; A: state by facility.
# Utility = weighted national coverage plus realized worst-region coverage.
# The latter is E[min regional coverage], not min of expected regional coverage.
make_payoff <- function(F,B,A,pop,region,K,eta){
 stopifnot(nrow(F)==nrow(B),ncol(F)==ncol(A),length(pop)==nrow(F),length(region)==length(pop),all(pop>0),eta>=0,eta<=1)
 acts <- subsets(ncol(B),K); fixed <- (F %*% t(A))>0
 U <- matrix(0,nrow(A),length(acts)); N <- U; E <- U
 for(j in seq_along(acts)){
  mobile <- rowSums(B[,acts[[j]],drop=FALSE])>0
  covered <- fixed | matrix(mobile,nrow(F),nrow(A))
  N[,j] <- colSums(covered*pop)/sum(pop)
  reg <- sapply(unique(region),function(r) colSums(covered[region==r,,drop=FALSE]*pop[region==r])/sum(pop[region==r]))
  E[,j] <- apply(matrix(reg,nrow=nrow(A)),1,min)
 }
 U <- (1-eta)*N+eta*E
 list(U=U,N=N,E=E,acts=acts)
}
# Each observation cell gets one common allocation. No hidden state access.
value <- function(S,A,p,U){
 h <- if(length(S)) apply(A[,S,drop=FALSE],1,paste,collapse=':') else rep('none',nrow(A))
 choice <- integer(nrow(A)); total <- 0
 for(idx in split(seq_len(nrow(A)),h)){
  scores <- colSums(U[idx,,drop=FALSE]*p[idx]); a <- which.max(scores)
  choice[idx] <- a; total <- total+scores[a]
 }
 stopifnot(all(vapply(split(choice,h),function(z)length(unique(z))==1L,logical(1))))
 stopifnot(abs(total-sum(p*U[cbind(seq_along(p),choice)]))<tol)
 list(v=total,choice=choice,observation=h)
}
# Exhaustive independent check: enumerate all policies on small observation partitions.
policy_check <- function(S,A,p,U,limit=100000){
 h <- if(length(S)) apply(A[,S,drop=FALSE],1,paste,collapse=':') else rep('none',nrow(A))
 groups <- split(seq_len(nrow(A)),h); g <- length(groups); m <- ncol(U)
 if(g*log(m)>log(limit)) return(NA_real_)
 grid <- expand.grid(rep(list(seq_len(m)),g),KEEP.OUT.ATTRS=FALSE)
 scores <- vapply(seq_len(nrow(grid)),function(i){sum(vapply(seq_len(g),function(k){idx<-groups[[k]];sum(p[idx]*U[idx,grid[i,k]])},numeric(1)))},numeric(1))
 max(scores)
}
run <- function(label,F,B,A,p,pop,region,K,eta){
 stopifnot(all(p>0),abs(sum(p)-1)<tol,all(A %in% 0:1))
 pay <- make_payoff(F,B,A,pop,region,K,eta); U <- pay$U; n <- ncol(A)
 sets <- unlist(lapply(0:n,function(k)subsets(n,k)),recursive=FALSE)
 names(sets) <- vapply(sets,key,character(1)); vals <- vapply(sets,function(s)value(s,A,p,U)$v,numeric(1))
 base <- vals[['EMPTY']]; pi <- sum(p*apply(U,1,max)); stopifnot(all(vals>=base-tol),all(vals<=pi+tol),abs(vals[[key(seq_len(n))]]-pi)<tol)
 checks <- 0L; violations <- list(); monotone <- 0L
 for(s in sets) for(t in sets){
  if(!all(s %in% t)) next
  stopifnot(vals[[key(t)]]>=vals[[key(s)]]-tol); monotone <- monotone+1L
  for(f in setdiff(seq_len(n),t)){
   d1 <- vals[[key(c(s,f))]]-vals[[key(s)]]; d2 <- vals[[key(c(t,f))]]-vals[[key(t)]]; checks <- checks+1L
   if(d2>d1+tol) violations[[length(violations)+1L]] <- data.frame(instance=label,eta=eta,S=key(s),T=key(t),facility=f,marginal_S=d1,marginal_T=d2,excess=d2-d1)
  }
 }
 # Greedy adds the facility with largest marginal value; deterministic tie break.
 g <- integer(); rows <- list(); policies <- list()
 for(b in 0:n){
  eligible <- which(lengths(sets)<=b); best <- eligible[which.max(vals[eligible])]; opt <- sets[[best]]
  if(b>0){ cand <- setdiff(seq_len(n),g); gains <- vapply(cand,function(f)vals[[key(c(g,f))]],numeric(1));g<-sort(c(g,cand[which.max(gains)])) }
  # Exact random-subset benchmark and uncertainty-only benchmark at same budget.
  exact_b <- which(lengths(sets)==b); marg <- colSums(A*p); uncertainty <- order(-marg*(1-marg),seq_len(n)); us <- head(uncertainty,b)
  v <- value(opt,A,p,U); idx <- cbind(seq_along(p),v$choice)
  stopifnot(vals[[key(g)]]<=v$v+tol)
  rows[[b+1L]] <- data.frame(instance=label,eta=eta,budget=b,exact_set=key(opt),greedy_set=key(g),uncertainty_set=key(us),no_info=base,perfect_info=pi,exact=v$v,greedy=vals[[key(g)]],random_mean=mean(vals[exact_b]),uncertainty=vals[[key(us)]],voi=v$v-base,greedy_gap=v$v-vals[[key(g)]],expected_national=sum(p*pay$N[idx]),expected_worst_region=sum(p*pay$E[idx]))
  policies[[b+1L]] <- data.frame(instance=label,eta=eta,budget=b,state=seq_along(p),probability=p,observation=v$observation,allocation=vapply(pay$acts[v$choice],key,character(1)))
 }
 # Independent policy enumeration where tractable.
 ref <- vapply(sets,function(s)policy_check(s,A,p,U,limit=10000),numeric(1)); ok <- !is.na(ref); stopifnot(all(abs(ref[ok]-vals[ok])<tol))
 list(results=do.call(rbind,rows),policies=do.call(rbind,policies),values=data.frame(instance=label,eta=eta,set=names(sets),value=unname(vals)),violations=if(length(violations))do.call(rbind,violations) else NULL,checks=checks,monotone=monotone,policy_checks=sum(ok))
}
# Analytical counterexample: two independent fixed facilities serve the same demand.
# Mobile can serve that demand (weight 2) or an uncovered alternative (weight 1).
# Either observation alone has zero value; together they have positive value.
F <- matrix(c(1,0,1,0),2,2); B <- diag(2); A <- as.matrix(expand.grid(0:1,0:1)); p <- rep(.25,4)
# Under one observation, knowing one facility is down leaves a tie, hence zero VOI.
ce <- run('analytic_complementarity',F,B,A,p,c(2,1),c(1,2),1,0)
v <- setNames(ce$values$value,ce$values$set)
stopifnot(abs(v[['EMPTY']]-5/6)<tol,abs(v[['1']]-5/6)<tol,abs(v[['2']]-5/6)<tol,abs(v[['1,2']]-11/12)<tol,nrow(ce$violations)>0)
all_runs <- list(ce)
# Synthetic development instances with correlated states through a latent mixture.
set.seed(20261214)
for(rep in 1:12){
 n <- 5L; d <- 12L; m <- 5L; region <- rep_len(1:3,d)
 F <- matrix(rbinom(d*n,1,.28),d,n); B <- matrix(rbinom(d*m,1,.36),d,m)
 pop <- sample(1:20,d,replace=TRUE); A <- as.matrix(expand.grid(rep(list(0:1),n)))
 q <- runif(n,.25,.75); lo <- pmax(.05,q-.2); hi <- pmin(.95,q+.2)
 p <- .5*apply(A,1,function(a)prod(ifelse(a==1,lo,1-lo)))+.5*apply(A,1,function(a)prod(ifelse(a==1,hi,1-hi))); p <- p/sum(p)
 for(eta in c(0,.25,.5,.75)) all_runs[[length(all_runs)+1L]] <- run(sprintf('synthetic_%02d',rep),F,B,A,p,pop,region,2,eta)
 cat('Synthetic instance',rep,'/ 12 complete\n')
}
combine <- function(nm)do.call(rbind,lapply(all_runs,`[[`,nm))
results <- combine('results'); violations <- combine('violations'); policies <- combine('policies'); values <- combine('values')
write.csv(results,file.path(out,'Exact_Benchmark_Results.csv'),row.names=FALSE)
write.csv(violations,file.path(out,'Submodularity_Violations.csv'),row.names=FALSE)
write.csv(policies,file.path(out,'Nonanticipative_Policies.csv'),row.names=FALSE)
write.csv(values,file.path(out,'All_Subset_Values.csv'),row.names=FALSE)
report <- c('STAGE 02A EXACT SYNTHETIC BENCHMARK',paste('Instance/objective combinations:',length(all_runs)),paste('Budget comparisons:',nrow(results)),paste('Monotonicity checks:',sum(sapply(all_runs,`[[`,'monotone'))),paste('Diminishing returns checks:',sum(sapply(all_runs,`[[`,'checks'))),paste('Diminishing returns violations:',nrow(violations)),paste('Independent policy enumeration checks:',sum(sapply(all_runs,`[[`,'policy_checks'))),paste('Greedy strictly suboptimal budget cases:',sum(results$greedy_gap>tol)),paste('Maximum greedy utility gap:',max(results$greedy_gap)), 'Analytical complementarity example: PASS','Nonanticipativity and perfect information bounds: PASS','Ghana data used: NO','Fresh confirmatory evaluation: NO','STAGE 02A PASS',paste('Output:',out))
writeLines(report,file.path(out,'Stage_02A_Report.txt')); writeLines(capture.output(sessionInfo()),file.path(out,'R_Environment.txt')); writeLines('PASS',file.path(out,'STATUS.txt')); cat(paste(report,collapse='\n'),'\n'); print(results[results$instance=='analytic_complementarity',],row.names=FALSE)
