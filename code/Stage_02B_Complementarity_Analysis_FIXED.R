# Stage 02B: structural analysis and pair-lookahead development benchmark
# Base R; reads Stage 02A outputs only; never executes historical source.
options(stringsAsFactors=FALSE)
root <- normalizePath(Sys.getenv("GHANA_V5_ROOT", unset = getwd()), winslash="/", mustWork=TRUE)
parent <- file.path(root,'10_Development_Experiments')
inp <- normalizePath(Sys.getenv("GHANA_STAGE_02A_DIR"),winslash="/",mustWork=TRUE)
stopifnot(identical(readLines(file.path(inp,'STATUS.txt'),warn=FALSE),'PASS'))
V <- read.csv(file.path(inp,'All_Subset_Values.csv'),colClasses=c(set='character'))
R <- read.csv(file.path(inp,'Exact_Benchmark_Results.csv'))
stopifnot(nrow(R)==291L,all(is.finite(V$value)),!anyDuplicated(V[c('instance','eta','set')]))
out <- file.path(parent,paste0('S02B_',format(Sys.time(),'%Y%m%d_%H%M%S')))
stopifnot(!dir.exists(out)); dir.create(out,recursive=TRUE)
writeLines('INCOMPLETE',file.path(out,'STATUS.txt'))
tol <- 1e-9
key <- function(s) if(length(s)) paste(sort(unique(s)),collapse=',') else 'EMPTY'
parse_set <- function(s) if(s=='EMPTY') integer() else as.integer(strsplit(s,',',fixed=TRUE)[[1]])
# Enumerate positions, not numeric values: combn(5,1) otherwise expands 1:5.
subs <- function(x,k) {
 stopifnot(length(k)==1L,k>=0L,k<=length(x))
 if(k==0L) return(list(integer()))
 lapply(combn(seq_along(x),k,simplify=FALSE),function(idx) x[idx])
}
stopifnot(identical(subs(5L,1L),list(5L)),
          identical(subs(c(2L,5L),2L),list(c(2L,5L))))
# Simulated value oracle: count unique queries and total requests for each policy.
# The lookup table is exact Stage 02A development evidence, not a runtime solver.
search_policy <- function(vals,n,b,mode,greedy_path=NULL){
 seen <- character(); calls <- 0L
 oracle <- function(s){ k <- key(s); calls <<- calls+1L; seen <<- union(seen,k); z <- unname(vals[k]); stopifnot(length(z)==1L,is.finite(z)); z }
 choose <- function(cands){ scores <- vapply(cands,oracle,numeric(1)); cands[[which.max(scores)]] }
 S <- integer(); pool <- seq_len(n)
 while(length(S)<b){
  rem <- setdiff(pool,S); k <- if(mode=='greedy') 1L else min(2L,b-length(S))
  # Pair-first blocks; if odd budget the final block is a singleton.
  cands <- lapply(subs(rem,k),function(z)sort(c(S,z)))
  stopifnot(all(lengths(cands)==length(S)+k))
  if(mode=='greedy' && !is.null(greedy_path)){
   # Replay the historical greedy path; CSV rounding can break exact ties.
   scores <- vapply(cands,oracle,numeric(1))
   target <- greedy_path[[length(S)+2L]]
   idx <- match(key(target),vapply(cands,key,character(1)))
   stopifnot(!is.na(idx),scores[idx]>=max(scores)-tol)
   S <- cands[[idx]]
  } else S <- choose(cands)
 }
 if(mode=='pair_swap'){
  repeat {
   old <- oracle(S); rem <- setdiff(pool,S)
   if(!length(S)||!length(rem)) break
   cands <- unlist(lapply(S,function(f)lapply(rem,function(g)sort(c(setdiff(S,f),g)))),recursive=FALSE)
   best <- choose(cands)
   if(oracle(best)<=old+tol) break
   S <- best
  }
 }
 val <- oracle(S)
 list(set=key(S),value=val,unique_queries=length(seen),requests=calls)
}
rows <- list(); pairs <- list(); eq <- list()
G <- unique(V[c('instance','eta')])
stopifnot(nrow(G)==49L)
for(i in seq_len(nrow(G))){
 label <- G$instance[i]; eta <- G$eta[i]
 v <- V[V$instance==label & V$eta==eta,]; r <- R[R$instance==label & R$eta==eta,]
 sets <- lapply(v$set,parse_set); n <- max(unlist(sets)); pool <- seq_len(n)
 stopifnot(nrow(v)==2^n,setequal(v$set,unlist(lapply(0:n,function(k)vapply(subs(pool,k),key,character(1))))))
 greedy_path <- lapply(as.character(r$greedy_set[match(0:n,r$budget)]),parse_set)
 stopifnot(identical(as.integer(lengths(greedy_path)),0:n))
 vals <- setNames(v$value,v$set); base <- vals[['EMPTY']]; pi <- vals[[key(pool)]]
 for(b in 0:n){
  rr <- r[r$budget==b,]; stopifnot(nrow(rr)==1L)
  optimum <- max(v$value[lengths(sets)<=b]); stopifnot(abs(optimum-rr$exact)<tol)
  for(mode in c('greedy','pair','pair_swap')){
   a <- search_policy(vals,n,b,mode,greedy_path)
   stopifnot(a$value>=base-tol,a$value<=optimum+tol,a$value<=pi+tol,length(parse_set(a$set))==b)
   if(mode=='greedy') stopifnot(abs(a$value-rr$greedy)<tol)
   rows[[length(rows)+1L]] <- data.frame(instance=label,eta=eta,budget=b,method=mode,set=a$set,value=a$value,exact=optimum,greedy=rr$greedy,base=base,perfect=pi,gap=max(0,optimum-a$value),gain_vs_greedy=a$value-rr$greedy,unique_queries=a$unique_queries,requests=a$requests)
  }
  # Record all tied optimal sets under the at-most budget (free observations).
  opt <- v$set[lengths(sets)<=b & abs(v$value-optimum)<tol]
  eq[[length(eq)+1L]] <- data.frame(instance=label,eta=eta,budget=b,optimal_sets=paste(sort(opt),collapse=' | '),optimal_count=length(opt))
 }
 for(S in sets){
  rem <- setdiff(pool,S); if(length(rem)<2L) next
  for(ab in subs(rem,2L)){
   vs <- vals[[key(S)]]; va <- vals[[key(c(S,ab[1]))]]; vb <- vals[[key(c(S,ab[2]))]]; vab <- vals[[key(c(S,ab))]]
   pairs[[length(pairs)+1L]] <- data.frame(instance=label,eta=eta,S=key(S),f=ab[1],g=ab[2],single_f=va-vs,single_g=vb-vs,joint=vab-vs,interaction=vab-va-vb+vs)
  }
 }
}
res <- do.call(rbind,rows); pair <- do.call(rbind,pairs); eq <- do.call(rbind,eq)
stopifnot(nrow(res)==873L)
ce <- pair[pair$instance=='analytic_complementarity' & pair$S=='EMPTY',]
stopifnot(nrow(ce)==1L,abs(ce$interaction-1/12)<tol)
# Count equity-related changes only when tied optimal set collections are disjoint.
changes <- list()
for(label in unique(eq$instance)) for(b in unique(eq$budget[eq$instance==label])){
 z <- eq[eq$instance==label & eq$budget==b,]; ref <- z[z$eta==0,]; if(nrow(ref)!=1L) next
 for(j in which(z$eta>0)){
  a <- strsplit(ref$optimal_sets,' | ',fixed=TRUE)[[1]]; d <- strsplit(z$optimal_sets[j],' | ',fixed=TRUE)[[1]]
  changes[[length(changes)+1L]] <- data.frame(instance=label,budget=b,eta=z$eta[j],disjoint_optima=!length(intersect(a,d)),eta0_sets=ref$optimal_sets,weighted_sets=z$optimal_sets[j])
 }
}
changes <- do.call(rbind,changes)
summary <- do.call(rbind,lapply(split(res,res$method),function(z)data.frame(method=z$method[1],cases=nrow(z),exact_hits=sum(z$gap<=tol),better_than_greedy=sum(z$gain_vs_greedy>tol),worse_than_greedy=sum(z$gain_vs_greedy < -tol),mean_gap=mean(z$gap),max_gap=max(z$gap),mean_unique_queries=mean(z$unique_queries),total_requests=sum(z$requests))))
for(nm in c('res','pair','eq','changes','summary')) write.csv(get(nm),file.path(out,paste0(nm,'.csv')),row.names=FALSE)
report <- c('STAGE 02B DEVELOPMENT ANALYSIS',paste('Policy comparisons:',nrow(res)),paste('Local pair interaction checks:',nrow(pair)),paste('Positive interactions:',sum(pair$interaction>tol)),paste('Negative interactions:',sum(pair$interaction < -tol)),paste('Zero interactions:',sum(abs(pair$interaction)<=tol)),paste('Zero singleton gains with positive joint gain:',sum(abs(pair$single_f)<=tol & abs(pair$single_g)<=tol & pair$joint>tol)),paste('Disjoint optimal set collections across equity weights:',sum(changes$disjoint_optima),'/',nrow(changes)), 'Analytical interaction 1/12: PASS','Exact bounds and historical greedy replay: PASS','Heuristic cardinality checks: PASS','Equity tie comparison uses at-most budgets','Oracle lookup only; no solver timing claim','Fresh evaluation: NO','Ghana data used: NO','STAGE 02B PASS',paste('Output:',out))
writeLines(report,file.path(out,'Stage_02B_Report.txt'));writeLines(capture.output(sessionInfo()),file.path(out,'R_Environment.txt'));writeLines('PASS',file.path(out,'STATUS.txt'))
cat(paste(report,collapse='\n'),'\n');print(summary,row.names=FALSE)
cat('\nGREEDY FAILURE CASES AND ALTERNATIVES:\n');print(res[res$exact-res$greedy>tol,c('instance','eta','budget','method','set','gap','gain_vs_greedy','unique_queries')],row.names=FALSE)
