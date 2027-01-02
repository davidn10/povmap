# megb(): 1 or 5 runs of every setting, all or 75 percent of the covariates. Made-up data. Rules are in CRITERIA_runs.md.
# Rscript runs_check_par.R repository_folder output_folder workers [first] [random settings, for a trial only]
a<-commandArgs(TRUE); root<-a[1]; out<-a[2]; dir.create(out,FALSE,TRUE); Sys.setenv(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1")
W<-read.csv(file.path(root,"overnight/wide_design/samples.csv")); O<-read.csv(file.path(root,"overnight/simple_candidates/samples.csv")); O<-O[O$g!="ea_wide",]
S<-rbind(do.call(rbind,lapply(split(O,O$g),tail,6))[,1:5],tail(W[1:20,1:5],6)); stopifnot(nrow(S)==42)
U<-merge(data.frame(i=seq_len(42)),expand.grid(col=c(1,.75),search=1:2),by=NULL); w<-c(rare=6,many=5,ea_wide=3,eus_pov=3,weak=2,ea=1,syn=1)[S$g[U$i]]*ifelse(U$search==1,2,1); U<-U[order(-w),]   # long ones first
if(length(a)>3) U<-utils::tail(U,as.integer(a[4])); n_iter<-if(length(a)>4) as.integer(a[5]) else 50L
unit<-function(u){ g<-S$g[u$i];s<-as.integer(S$s[u$i]); o<-file.path(out,sprintf("%s_%s_%s_%s.rds",g,s,u$col*100,u$search)); if(file.exists(o)) return("there"); memo<<-NULL; d<-mkd(g,s)
 if(nrow(d$smp)!=S$n[u$i]||abs(sum(as.numeric(d$smp$y))-as.numeric(S$sy[u$i]))>1e-6) stop("the sample differs: ",g," ",s); cl<-d$call[c("smp_weights","pop_weights","domains","transformation")]; set<-c(s,s+10000L,s+20000L)
 f<-function(runs,fit){ t0<-proc.time()[[3]]; new<-is.null(memo)
  r<-suppressMessages(suppressWarnings(do.call(megb,c(list(fixed=d$fx,smp_data=d$smp,pop_data=d$pop,mse=FALSE,cpus=1,seed=set[fit],tune=TRUE,tune_rule="shared",tune_cores=1,tune_args=list(n_iter=n_iter,max_depth=6,colsample_bytree=u$col,runs=runs)),cl))))
  n<-nrow(r$megb_model$tune$configs); if(length(r$megb_model$tune$bags$bag)!=n*runs) stop("wrong number of runs")
  list(g=g,s=s,col=u$col,runs=runs,search=u$search,fit=fit,e=setNames(r$ind$Mean,as.character(r$ind$Domain)),sec=proc.time()[[3]]-t0,searched=new,n_settings=n,best=r$megb_model$tune$configs[1,]) }
 k<-expand.grid(runs=c(1L,5L),fit=if(u$search==1) c(1L,3L) else 2L)       # fit seed 3 keeps the settings of search 1, so only the runs are new
 r<-lapply(seq_len(nrow(k)),function(j) f(k$runs[j],k$fit[j])); saveRDS(list(truth=d$truth,sampled=as.character(unique(d$smp[[cl$domains]])),fits=r),paste0(o,".tmp")); file.rename(paste0(o,".tmp"),o); sum(vapply(r,`[[`,0,"sec")) }
cl<-parallel::makeCluster(as.integer(a[3])); parallel::clusterCall(cl,function(l) .libPaths(l),.libPaths()); parallel::clusterExport(cl,c("S","out","n_iter","root","unit"))
invisible(parallel::clusterEvalQ(cl,{ suppressMessages(library(povmap)); source(file.path(root,"overnight/simple_candidates/designs.R"))
 search0<-povmap:::.tune_shared; memo<-NULL       # the search runs once for 1 and 5 runs, because the number of runs does not enter it
 assignInNamespace(".tune_shared",function(...,spec){ if(is.null(memo)) memo<<-search0(...,spec=spec); r<-memo; r$spec<-spec; r },"povmap"); NULL }))
cat("povmap",as.character(packageVersion("povmap")),"fastmegb",as.character(packageVersion("fastmegb")),"lightgbm",as.character(packageVersion("lightgbm")),R.version$platform,nrow(U),"units\n")
t0<-proc.time()[[3]]; z<-parallel::parLapplyLB(cl,split(U,seq_len(nrow(U))),function(u) tryCatch(unit(u),error=function(e) paste(S$g[u$i],S$s[u$i],conditionMessage(e))),chunk.size=1L); parallel::stopCluster(cl)
b<-vapply(z,is.character,NA)&!vapply(z,identical,NA,"there"); if(any(b)) {cat("FAILED\n"); print(unlist(z[b]))}; cat("done in",round((proc.time()[[3]]-t0)/60,1),"minutes, core-hours",round(sum(unlist(z[vapply(z,is.numeric,NA)]))/3600,2),"\n")
