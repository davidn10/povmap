# megb() with the settings found by xgb()'s own search, against today's megb(). Made-up samples, one core, point estimates only.
# Every run of every setting is saved (rows run after 8:25 AM ET on January 1), so that fewer settings or runs can be read without new fits.
# Rscript shared.R <libraries, separated by commas> <folder with this file> <folder with the .rds files of the xgb() searches> <output folder> <row numbers of samples.csv>
# This copy for ../wide_design fits only version L50_A (50 random settings, equal weights). The rest is ../megb_shared_search/shared.R.
# Two searches, each read with 50 and 25 random settings. L: megb()'s own trees (LightGBM, random splits), without the random effect, with the candidates, folds, cuts
# and score of xgb()'s faster search. X: the saved xgboost search itself (empty folder name "-" leaves X out). The errors by area give the weights of versions A (equal) and B (gradual), see ../xgb_averaging. megb() then fits
# each setting that has weight, with every round kept, and the fits are averaged. A setting with weight w gets at least 5w runs, so each version rests on about 5 runs or more.
a<-commandArgs(TRUE); .libPaths(c(strsplit(a[1],",")[[1]],.libPaths())); Sys.setenv(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1")
suppressMessages(library(povmap)); options(povmap.skip_xgb_version_check=TRUE,fastmegb.lgb_cv="lean"); source(file.path(a[2],"designs.R")); S0<-read.csv(file.path(a[2],"samples.csv")); inn<-a[3]; out<-a[4]; dir.create(out,FALSE,TRUE)
# keep every round, as in ../megb_fixed_step1.R
ns<-asNamespace("fastmegb"); own<-get(".lgb_cv_lean",ns); nch<-0L; keep<-quote(best<-r)
edit<-function(e){ if(is.call(e)&&identical(e[[1]],as.name("if"))&&identical(e[[3]],keep)){nch<<-nch+1L; return(keep)}; if(is.call(e)) for(i in seq_along(e)) if(is.call(e[[i]])) e[[i]]<-edit(e[[i]]); e }
allr<-own; body(allr)<-edit(body(own)); stopifnot(nch==1L)
wA<-function(E,cap=8){ m<-colMeans(E); b<-which.min(m); d<-E-E[,b]; k<-colMeans(d)<=apply(d,2,sd)/sqrt(nrow(d)); k[b]<-TRUE; o<-order(m); o<-head(o[k[o]],cap); w<-numeric(ncol(E)); w[o]<-1/length(o); w }
wB<-function(E,n){ set.seed(1); R<-rmultinom(1000,nrow(E),rep(1,nrow(E))); w<-tabulate(max.col(-t(crossprod(E,R)),"first"),ncol(E))/1000; w[w<.01]<-0; w/sum(w) }
HP<-povmap:::.xgb_hp_names; SH<-c(.66,.4,.2); REF<-as.data.frame(lapply(lapply(formals(xgb_tune)[HP],eval),function(v) as.numeric(v[1]))); DS<-povmap:::.XGB_DEFAULT_SET; names(DS)[names(DS)=="nrounds"]<-"nround"; REF[names(DS)]<-DS
# the search of ../xgb_cheaper/cheap.R with twice the learning rate, half the rounds, depth 6, both sampling shares .75 and 64 bins. Only the trees differ.
lsearch<-function(d,seed){ s<-as.data.frame(d$smp); cl<-d$call; raw<-s$y; dom<-as.character(s[[cl$domains]]); w<-as.numeric(s[[cl$smp_weights]]); X<-data.matrix(s[all.vars(d$fx[[3]])])
 y<-if(cl$transformation=="arcsin") asin(sqrt(raw)) else raw; set.seed(seed); u<-unique(dom); fa<-sample(rep_len(1:10,length(u))); fold<-fa[match(dom,u)]
 cand<-as.data.frame(lapply(lapply(formals(xgb_tune)[HP],eval),function(v) rep(v[1],50))); b<-povmap:::.xgb_sample_bounds(povmap:::.XGB_DEFAULT_BOUNDS,50); cand[names(b)]<-b; cand$max_depth<-6; cand$subsample<-cand$colsample_bytree<-.75; cand<-rbind(cand[HP],REF); sc<-cand; sc$eta<-sc$eta*2; sc$nround<-pmax(1,round(sc$nround/2))
 W<-tapply(w,dom,sum)[u]; nn<-as.numeric(table(dom)[u]); am<-function(v)(rowsum(v*w,dom)[u,]/as.numeric(W)); lab<-am(y); E<-matrix(NA_real_,length(u),51); sec<-matrix(NA_real_,51,10); DT<-list()
 fit<-function(i,k){ if(!is.na(sec[i,k])) return(); t0<-proc.time()[[3]]; h<-fold==k; if(length(DT)<k||is.null(DT[[k]])){ DT[[k]]<<-lightgbm::lgb.Dataset(X[!h,,drop=FALSE],label=y[!h],weight=fastmegb:::.rescale_weights(w[!h],dom[!h]),params=list(max_bin=64L,verbose=-1L,feature_pre_filter=FALSE,min_data_in_bin=1L,num_threads=1L),free_raw_data=FALSE) }
  p<-as.list(sc[i,setdiff(HP,c("nround","colsample_bylevel"))]); pp<-fastmegb:::.lgb_params(c(p,list(nthread=1,extra_trees=TRUE,max_bin=64L)),seed); bst<-lightgbm::lgb.train(pp,DT[[k]],nrounds=sc$nround[i],verbose=-1L); q<-fa==k; v<-numeric(length(y)); v[h]<-predict(bst,X[h,,drop=FALSE]); E[q,i]<<-(lab[q]-am(v)[q])^2; sec[i,k]<<-proc.time()[[3]]-t0 }
 run<-function(n){ al<-1:n; used<-matrix(FALSE,51,10); st<-list(1,2,3:5,6:10); for(j in 1:4){ for(k in st[[j]]) for(i in c(al,51)) fit(i,k); used[c(al,51),st[[j]]]<-TRUE
   if(j<4){ q<-fa<=max(st[[j]]); m<-colSums(E[q,c(al,51),drop=FALSE]*nn[q])/sum(nn[q]); nk<-min(length(al),max(1L,round(SH[j]*n))); ord<-c(al,51)[order(m)][seq_len(min(nk,length(m)))]; al<-setdiff(ord,51) } }
  list(cand=cand,E=E,n=nn,fin=sort(c(al,51L)),fold=setNames(fa,u),sec=sum(sec[used])) }
 list(L50=run(50),L25=run(25)) }
for(i in as.integer(strsplit(a[5],",")[[1]])){ g<-S0$g[i]; s<-S0$s[i]; o<-file.path(out,sprintf("%s_%d.rds",g,s)); if(file.exists(o)) next; d<-mkd(g,s)
 if(nrow(d$smp)!=S0$n[i]||abs(sum(as.numeric(d$smp$y))-S0$sy[i])>1e-6) stop("sample ",g," ",s," differs"); z<-lsearch(d,s); if(inn!="-"){ x<-readRDS(file.path(inn,sprintf("%s_%d.rds",g,s))); z$X50<-x$B5050; z$X25<-x$B2525; stopifnot(length(z)==4,isTRUE(all.equal(z$X50$cand,z$L50$cand,check.attributes=FALSE)),identical(unname(z$X50$fold),unname(z$L50$fold))) }
 cl<-d$call[c("smp_weights","pop_weights","domains","transformation")]; est<-function(...){ r<-q(do.call(povmap::megb,c(list(fixed=d$fx,smp_data=d$smp,pop_data=d$pop,mse=FALSE,...),cl))); list(e=setNames(r$ind$Mean,as.character(r$ind$Domain)),n=r$megb_model$best_iter) }
 W<-list(); key<-character(); CF<-NULL; for(v in names(z)){ x<-z[[v]]; E<-x$E[,x$fin,drop=FALSE]*x$n/mean(x$n); cf<-x$cand[x$fin,,drop=FALSE]; k<-apply(signif(cf,10),1,paste,collapse="_"); CF<-rbind(CF,cf[!k%in%key,,drop=FALSE]); key<-c(key,k[!k%in%key]); W[[paste0(v,"_A")]]<-setNames(wA(E),k); W[[paste0(v,"_B")]]<-setNames(wB(E),k) }
 W<-W["L50_A"]; W<-sapply(W,function(w){ r<-numeric(length(key)); r[match(names(w),key)]<-w; r }); nr<-apply(W,1,function(w) max(ceiling(5*w-1e-9))); names(CF)[names(CF)=="nround"]<-"nrounds"; stopifnot(all(CF$colsample_bylevel==1)); CF$colsample_bylevel<-NULL
 t0<-proc.time()[[3]]; now<-est(seed=s,tune=TRUE,tune_cores=1)$e; tnow<-proc.time()[[3]]-t0; M<-matrix(NA_real_,length(now),length(key),dimnames=list(names(now),NULL)); sec<-rep(NA_real_,length(key)); RN<-vector("list",length(key)); utils::assignInNamespace(".lgb_cv_lean",allr,ns="fastmegb")
 for(j in which(nr>0)){ t0<-proc.time()[[3]]; RN[[j]]<-sapply(seq_len(nr[j]),function(r){ f<-est(seed=s+1000L*(r-1L),tune=FALSE,early_stopping=FALSE,n_bag=1,gradient_params=as.list(CF[j,])); stopifnot(all(f$n==round(CF$nrounds[j]))); f$e[names(now)] }); M[,j]<-rowMeans(RN[[j]]); sec[j]<-proc.time()[[3]]-t0 }
 utils::assignInNamespace(".lgb_cv_lean",own,ns="fastmegb"); u<-which(nr>0); e<-cbind(now=now,M[,u,drop=FALSE]%*%W[u,,drop=FALSE]); saveRDS(list(g=g,s=s,est=e,byrun=RN,W=W,runs=nr,search=z,cand=CF,sec=sec,tnow=tnow,truth=d$truth,sampled=d$sampled,unit=d$unit),o)
 er<-(e-as.numeric(d$truth[rownames(e)]))*d$unit; cat(g,s,"now",round(tnow),"s, shared",round(sum(sec[u])),"s, searches",round(sapply(z,function(x) if(is.null(x$sec)) NA else sum(x$sec,na.rm=TRUE))),"s, settings",length(u),"runs",sum(nr),"| RMSE",paste(colnames(e),signif(sqrt(colMeans(er^2)),4)),"\n") }
cat("finished\n")
