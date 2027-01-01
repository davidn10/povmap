# Cheaper tuning searches for xgb(), tested on made-up samples. Every fit uses one core.
# Rscript cheap.R <libraries, separated by commas> <folder with this file> <output folder> <arms, e.g. base,s64,A,B> <row numbers of samples.csv, e.g. 1,7,13>
# base: 256 bins and all seven parameters, the current reference rule. s64: the same with 64 bins in the search. A: 64 bins in the search, depth 6 and both sampling shares .75 fixed.
# F50: as B50 with all rows and covariates. G50: the same with depths 1, 2, 3, 4 and 6 mixed among the candidates.
# D50, added for ../better_search: as B50, with depths 1, 2, 3, 4 and 6 mixed among the candidates.
# B: as A, searched at twice the learning rate and half the rounds. A and B are read with their first 50, 35 and 25 settings. The final fit always uses 256 bins and the original values.
a<-commandArgs(TRUE); .libPaths(c(strsplit(a[1],",")[[1]],.libPaths())); Sys.setenv(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1")
suppressMessages(library(povmap)); options(povmap.skip_xgb_version_check=TRUE,povmap.xgb_untuned_message=FALSE); source(file.path(a[2],"designs.R")); S0<-read.csv(file.path(a[2],"samples.csv")); out<-a[3]; dir.create(out,FALSE,TRUE)
HP<-povmap:::.xgb_hp_names; SH<-c(.66,.4,.2)
REF<-as.data.frame(lapply(lapply(formals(xgb_tune)[HP],eval),function(v) as.numeric(v[1]))); DS<-povmap:::.XGB_DEFAULT_SET; names(DS)[names(DS)=="nrounds"]<-"nround"; REF[names(DS)]<-DS
# own copy of the search in xgb_tune(), with every fold fit kept so that 50, 35 and 25 settings share them
mksearch<-function(d,seed,bins=64,fixed=c(max_depth=6,subsample=.75,colsample_bytree=.75),speed=1){ s<-as.data.frame(d$smp); cl<-d$call; raw<-s$y; dom<-as.character(s[[cl$domains]]); w<-as.numeric(s[[cl$smp_weights]]); X<-data.matrix(s[all.vars(d$fx[[3]])])
 y<-if(cl$transformation=="arcsin") asin(sqrt(raw)) else raw; set.seed(seed); u<-unique(dom); fa<-sample(rep_len(1:10,length(u))); fold<-fa[match(dom,u)]
 cand<-as.data.frame(lapply(lapply(formals(xgb_tune)[HP],eval),function(v) rep(v[1],50))); b<-povmap:::.xgb_sample_bounds(povmap:::.XGB_DEFAULT_BOUNDS,50); cand[names(b)]<-b; for(n in names(fixed)) cand[[n]]<-fixed[[n]]; cand<-rbind(cand[HP],REF); sc<-cand; if(speed!=1){sc$eta<-sc$eta*speed; sc$nround<-pmax(1,round(sc$nround/speed))}
 W<-tapply(w,dom,sum)[u]; nn<-as.numeric(table(dom)[u]); am<-function(v)(rowsum(v*w,dom)[u,]/as.numeric(W)); lab<-am(y); E<-matrix(NA_real_,length(u),51); sec<-matrix(NA_real_,51,10)
 fit<-function(i,k){ if(!is.na(sec[i,k])) return(); t0<-proc.time()[[3]]; h<-fold==k; dt<-xgboost::xgb.DMatrix(X[!h,],label=y[!h],weight=povmap:::.xgb_fit_weights(w[!h],dom[!h])); bst<-xgboost::xgb.train(c(as.list(sc[i,setdiff(HP,"nround")]),list(nthread=1,seed=seed,max_bin=bins)),dt,nrounds=sc$nround[i],verbose=0)
  p<-numeric(length(y)); p[h]<-predict(bst,X[h,,drop=FALSE]); q<-fa==k; E[q,i]<<-(lab[q]-am(p)[q])^2; sec[i,k]<<-proc.time()[[3]]-t0 }
 run<-function(n){ al<-1:n; used<-matrix(FALSE,51,10); st<-list(1,2,3:5,6:10); for(j in 1:4){ for(k in st[[j]]) for(i in c(al,51)) fit(i,k); used[c(al,51),st[[j]]]<-TRUE
   if(j<4){ q<-fa<=max(st[[j]]); m<-colSums(E[q,c(al,51),drop=FALSE]*nn[q])/sum(nn[q]); nk<-min(length(al),max(1L,round(SH[j]*n))); ord<-c(al,51)[order(m)][seq_len(min(nk,length(m)))]; al<-setdiff(ord,51) } }
  e<-E*nn/mean(nn); sr<-colMeans(e); tu<-al[order(sr[al])]; vs<-function(r,b0){dd<-e[,r,drop=FALSE]-e[,b0]; list(m=colMeans(dd),se=apply(dd,2,sd)/sqrt(nrow(dd)))}; r<-vs(tu[1],51); kept<-!(r$m< -r$se)
  rows<-if(kept) 51 else {v<-vs(tu,tu[1]); near<-v$m<=v$se; near[1]<-TRUE; head(tu[near],8)}; list(rows=rows,kept=kept,sec=sum(sec[used]),nfit=sum(used)) }
 list(run=run,cand=cand,fold=setNames(fa,u),keep=function() list(cand=cand,E=E,n=nn,fold=setNames(fa,u),sec=sec)) }
final<-function(d,seed,cfg,bins=NULL){ names(cfg)[names(cfg)=="nround"]<-"nrounds"; t0<-proc.time()[[3]]; r<-q(do.call(povmap::xgb,c(list(fixed=d$fx,smp_data=d$smp,pop_data=d$pop,seed=seed,n_bag=5,bootstrap=FALSE,area_pool="in_sample",configs=cfg),if(!is.null(bins)) list(max_bin=bins),d$call))); list(est=setNames(r$ind$Mean,r$ind$Domain),sec=proc.time()[[3]]-t0) }

# estimates of every setting that finished the ten folds, one column each, so that other averaging rules can be read without new fits
allest<-function(d,seed,cfg){ names(cfg)[names(cfg)=="nround"]<-"nrounds"; r<-q(do.call(povmap::xgb,c(list(fixed=d$fx,smp_data=d$smp,pop_data=d$pop,seed=seed,n_bag=5,bootstrap=FALSE,area_pool="in_sample",configs=cfg),d$call))); M<-as.matrix(r$ind_by_config[grep("^Mean_config",names(r$ind_by_config))]); rownames(M)<-r$ind_by_config$Domain; M }
ARM<-list(base=list(bins=256,fixed=c(),speed=1,k=50),s64=list(bins=64,fixed=c(),speed=1,k=50),A=list(bins=64,fixed=FX<-c(max_depth=6,subsample=.75,colsample_bytree=.75),speed=1,k=c(50,35,25)),B=list(bins=64,fixed=FX,speed=2,k=c(50,35,25)),
 A50=list(bins=64,fixed=FX,speed=1,k=50),A35=list(bins=64,fixed=FX,speed=1,k=35),A25=list(bins=64,fixed=FX,speed=1,k=25),B50=list(bins=64,fixed=FX,speed=2,k=50),B35=list(bins=64,fixed=FX,speed=2,k=35),B25=list(bins=64,fixed=FX,speed=2,k=25),
 F50=list(bins=64,fixed=c(max_depth=6,subsample=1,colsample_bytree=1),speed=2,k=50),G50=list(bins=64,fixed=list(max_depth=rep_len(c(1,2,3,4,6),50),subsample=1,colsample_bytree=1),speed=2,k=50),
 D50=list(bins=64,fixed=list(max_depth=rep_len(c(1,2,3,4,6),50),subsample=.75,colsample_bytree=.75),speed=2,k=50))
use<-strsplit(a[4],",")[[1]]; for(p in c("povmap","xgboost")) cat(p,as.character(packageVersion(p)),find.package(p),"\n")
for(i in as.integer(strsplit(a[5],",")[[1]])){ g<-S0$g[i]; s<-S0$s[i]; o<-file.path(out,sprintf("%s_%d.csv",g,s)); if(file.exists(o)) next; d<-mkd(g,s)
 if(nrow(d$smp)!=S0$n[i]||abs(sum(as.numeric(d$smp$y))-S0$sy[i])>1e-6||abs(sum(d$truth[!is.na(d$truth)])-S0$st[i])>1e-6) stop("sample ",g," ",s," differs from the cloud sample")
 mem<-list(); R<-NULL; KP<-list(); for(v in if(i%%2) use else rev(use)){ A<-ARM[[v]]; S<-mksearch(d,s,bins=A$bins,fixed=A$fixed,speed=A$speed)
  for(k in A$k){ r<-S$run(k); key<-paste(unlist(S$cand[r$rows,]),collapse="_"); if(is.null(mem[[key]])) mem[[key]]<-final(d,s,S$cand[r$rows,]); m<-mem[[key]]; tr<-d$truth[names(m$est)]; e<-as.numeric(m$est-tr)*d$unit; sm<-names(tr)%in%d$sampled; rms<-function(x) sqrt(mean(x^2))
   R<-rbind(R,data.frame(i=i,g=g,s=s,v=if(length(A$k)>1) paste0(v,k) else v,all=rms(e),smp=rms(e[sm]),uns=rms(e[!sm]),search=r$sec,final=m$sec,kept=as.integer(r$kept),k=length(r$rows),nfit=r$nfit)); KP[[paste0(v,k)]]<-c(list(rows=r$rows,est=m$est),if(k==A$k[1]) {Kp<-S$keep(); fn<-which(colSums(is.na(Kp$E))==0); c(Kp,list(fin=fn,byset=allest(d,s,S$cand[fn,])))}) } }
 KP$truth<-d$truth; KP$sampled<-d$sampled; KP$unit<-d$unit; saveRDS(KP,sub("csv$","rds",o))
 write.csv(R,paste0(o,".part"),row.names=FALSE); file.rename(paste0(o,".part"),o); cat(g,s,"ok",round(R$search+R$final),"\n") }
cat("finished\n")
