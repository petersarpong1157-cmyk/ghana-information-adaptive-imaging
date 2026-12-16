# Execute from the candidate root; base R only.
(function(){
 root <- normalizePath(getwd(),winslash='/',mustWork=TRUE)
 stages <- c('02A','02B','03A','03B','03C','04A','04B')
 m <- read.csv(file.path(root,'Code_Provenance.csv'),stringsAsFactors=FALSE)
 stopifnot(nrow(m)==7L,all(startsWith(m$file,paste0('Stage_',stages,'_'))))
 work <- tempfile('ghana_synthetic_'); dir.create(work)
 logs <- file.path(work,'logs'); dir.create(logs)
 exe <- file.path(R.home('bin'),if(.Platform$OS.type=='windows') 'Rscript.exe' else 'Rscript')
 oldenv <- Sys.getenv(c('GHANA_V5_ROOT','GHANA_STAGE_02A_DIR'),unset=NA_character_)
 on.exit({for(n in names(oldenv)) if(is.na(oldenv[[n]])) Sys.unsetenv(n) else do.call(Sys.setenv,setNames(list(oldenv[[n]]),n))},add=TRUE)
 Sys.setenv(GHANA_V5_ROOT=normalizePath(work,winslash='/')); Sys.unsetenv('GHANA_STAGE_02A_DIR')
 count <- 0L
 for(i in seq_along(stages)){
  s <- stages[i]; log <- file.path(logs,paste0(s,'.txt'))
  status <- system2(exe,args=c('--vanilla',shQuote(file.path(root,'code',m$file[i]))),stdout=log,stderr=log)
  if(status!=0L) stop('Stage ',s,' failed; inspect ',log)
  dirs <- list.dirs(file.path(work,'10_Development_Experiments'),recursive=FALSE,full.names=TRUE)
  d <- dirs[startsWith(basename(dirs),paste0('S',s,'_'))]
  stopifnot(length(d)==1L,identical(readLines(file.path(d,'STATUS.txt')),'PASS'))
  if(i==1L) Sys.setenv(GHANA_STAGE_02A_DIR=normalizePath(d,winslash='/'))
  ref <- file.path(root,'reference',s); files <- list.files(ref,pattern='[.]csv$')
  stopifnot(length(files)==c(4,5,3,2,2,2,5)[i],setequal(files,list.files(d,pattern='[.]csv$')))
  for(f in files){
   p <- read.csv(file.path(ref,f),colClasses='character',check.names=FALSE)
   q <- read.csv(file.path(d,f),colClasses='character',check.names=FALSE)
   stopifnot(identical(names(p),names(q)),nrow(p)==nrow(q))
   timing <- grepl('seconds|elapsed|(^|_)time($|_)',names(p),ignore.case=TRUE)
   for(n in names(p)[!timing]){
    u <- p[[n]]; v <- q[[n]]; stopifnot(identical(is.na(u),is.na(v)))
    u <- u[!is.na(u)]; v <- v[!is.na(v)]
    un <- suppressWarnings(as.numeric(u)); vn <- suppressWarnings(as.numeric(v))
    ok <- if(all(is.finite(un))&&all(is.finite(vn))) all(abs(un-vn)<=1e-9*pmax(1,abs(un))) else identical(u,v)
    if(!ok) stop('Mismatch: ',s,' / ',f,' / ',n)
   }
   count <- count+1L
  }
  cat('Stage',s,'PASS:',length(files),'tables\n')
 }
 stopifnot(count==23L)
 cat('SYNTHETIC RELEASE CANDIDATE REPLAY PASS\nTables reconciled:',count,'\nWorkspace:',work,'\n')
})()
