# Better searches for megb() with random splits: tree depths mixed among the candidates, and no sampling of rows or covariates. Made-up samples, one core, point estimates only.
# Rscript better.R <libraries, separated by commas> <folder with this file> <- or folders with saved files of this script> <output folder> <row numbers of samples.csv> <arms, separated by commas> [<1 to run today's megb() too>]
# Arms: old (depth 6, shares .75), depth (depths 1, 2, 3, 4 and 6, shares .75), full (depth 6, no sampling), both (the same depths, no sampling).
# plain, added for ../same_final_fits: as both, and the fixed settings are not sampled either. Fits with the same settings are taken from the folder with saved files, if one is given in place of -.
# Everything else is the shared search of ../megb_shared_search with 50 random settings and the fixed settings. The best three within one standard error get one full run each with the faster trees.
a<-commandArgs(TRUE); .libPaths(c(strsplit(a[1],",")[[1]],.libPaths())); Sys.setenv(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1")
suppressMessages(library(povmap)); options(povmap.skip_xgb_version_check=TRUE,fastmegb.lgb_cv="lean"); source(file.path(a[2],"designs.R")); S0<-read.csv(file.path(a[2],"samples.csv")); inn<-a[3]; out<-a[4]; dir.create(out,FALSE,TRUE)
# keep every round, as in ../megb_fixed_step1.R
ns<-asNamespace("fastmegb"); own<-get(".lgb_cv_lean",ns); nch<-0L; keep<-quote(best<-r)
edit<-function(e){ if(is.call(e)&&identical(e[[1]],as.name("if"))&&identical(e[[3]],keep)){nch<<-nch+1L; return(keep)}; if(is.call(e)) for(i in seq_along(e)) if(is.call(e[[i]])) e[[i]]<-edit(e[[i]]); e }
allr<-own; body(allr)<-edit(body(own)); stopifnot(nch==1L)
wA<-function(E,cap=8){ m<-colMeans(E); b<-which.min(m); d<-E-E[,b]; k<-colMeans(d)<=apply(d,2,sd)/sqrt(nrow(d)); k[b]<-TRUE; o<-order(m); o<-head(o[k[o]],cap); w<-numeric(ncol(E)); w[o]<-1/length(o); w }
ns0<-asNamespace("fastmegb"); utils::assignInNamespace(".lgb_cv_lean",allr,ns="fastmegb"); lmm0<-get("ri_lmm",ns0); fit0<-get("megb_fit",ns0); START<-NULL; Y0<-NULL; LAST<-NULL; hit<-0L
utils::assignInNamespace("ri_lmm",function(y,...){ r<-lmm0(y,...); if(!is.null(START)&&length(y)==length(Y0)&&identical(as.numeric(y),Y0)){ hit<<-hit+1L; r$intercept<-0; r$fitted<-START }; r },ns="fastmegb")
utils::assignInNamespace("megb_fit",function(y,...){ Y0<<-as.numeric(y); r<-fit0(y,...); LAST<<-r; r },ns="fastmegb")
HP<-povmap:::.xgb_hp_names; SH<-c(.66,.4,.2); REF<-as.data.frame(lapply(lapply(formals(xgb_tune)[HP],eval),function(v) as.numeric(v[1]))); DS<-povmap:::.XGB_DEFAULT_SET; names(DS)[names(DS)=="nrounds"]<-"nround"; REF[names(DS)]<-DS
# the search of ../xgb_cheaper/cheap.R with twice the learning rate, half the rounds, depth 6, both sampling shares .75 and 64 bins. Only the trees differ.
lsearch<-function(d,seed,dep=6,share=.75,own=FALSE){ s<-as.data.frame(d$smp); cl<-d$call; raw<-s$y; dom<-as.character(s[[cl$domains]]); w<-as.numeric(s[[cl$smp_weights]]); X<-data.matrix(s[all.vars(d$fx[[3]])])
 y<-if(cl$transformation=="arcsin") asin(sqrt(raw)) else raw; set.seed(seed); u<-unique(dom); fa<-sample(rep_len(1:10,length(u))); fold<-fa[match(dom,u)]
 cand<-as.data.frame(lapply(lapply(formals(xgb_tune)[HP],eval),function(v) rep(v[1],50))); b<-povmap:::.xgb_sample_bounds(povmap:::.XGB_DEFAULT_BOUNDS,50); cand[names(b)]<-b; cand$max_depth<-rep_len(dep,50); cand$subsample<-cand$colsample_bytree<-share; RF<-REF; if(own) RF$subsample<-RF$colsample_bytree<-1; cand<-rbind(cand[HP],RF); sc<-cand; sc$eta<-sc$eta*2; sc$nround<-pmax(1,round(sc$nround/2))
 W<-tapply(w,dom,sum)[u]; nn<-as.numeric(table(dom)[u]); am<-function(v)(rowsum(v*w,dom)[u,]/as.numeric(W)); lab<-am(y); E<-matrix(NA_real_,length(u),51); sec<-matrix(NA_real_,51,10); DT<-list()
 fit<-function(i,k){ if(!is.na(sec[i,k])) return(); t0<-proc.time()[[3]]; h<-fold==k; if(length(DT)<k||is.null(DT[[k]])){ DT[[k]]<<-lightgbm::lgb.Dataset(X[!h,,drop=FALSE],label=y[!h],weight=fastmegb:::.rescale_weights(w[!h],dom[!h]),params=list(max_bin=64L,verbose=-1L,feature_pre_filter=FALSE,min_data_in_bin=1L,num_threads=1L),free_raw_data=FALSE) }
  p<-as.list(sc[i,setdiff(HP,c("nround","colsample_bylevel"))]); pp<-fastmegb:::.lgb_params(c(p,list(nthread=1,extra_trees=TRUE,max_bin=64L)),seed); bst<-lightgbm::lgb.train(pp,DT[[k]],nrounds=sc$nround[i],verbose=-1L); q<-fa==k; v<-numeric(length(y)); v[h]<-predict(bst,X[h,,drop=FALSE]); E[q,i]<<-(lab[q]-am(v)[q])^2; sec[i,k]<<-proc.time()[[3]]-t0 }
 run<-function(n){ al<-1:n; used<-matrix(FALSE,51,10); st<-list(1,2,3:5,6:10); for(j in 1:4){ for(k in st[[j]]) for(i in c(al,51)) fit(i,k); used[c(al,51),st[[j]]]<-TRUE
   if(j<4){ q<-fa<=max(st[[j]]); m<-colSums(E[q,c(al,51),drop=FALSE]*nn[q])/sum(nn[q]); nk<-min(length(al),max(1L,round(SH[j]*n))); ord<-c(al,51)[order(m)][seq_len(min(nk,length(m)))]; al<-setdiff(ord,51) } }
  list(cand=cand,E=E,n=nn,fin=sort(c(al,51L)),fold=setNames(fa,u),sec=sum(sec[used])) }
 run(50) }
DEP<-c(1,2,3,4,6); ARM<-list(old=list(6,.75),depth=list(DEP,.75),full=list(6,1),both=list(DEP,1),plain=list(DEP,1,TRUE)); use<-strsplit(a[6],",")[[1]]; stopifnot(use%in%names(ARM)); today<-length(a)>6&&a[7]=="1"
for(i in as.integer(strsplit(a[5],",")[[1]])){ g<-S0$g[i]; s<-S0$s[i]; o<-file.path(out,sprintf("%s_%d.rds",g,s)); if(file.exists(o)) next; d<-mkd(g,s); cl<-d$call[c("smp_weights","pop_weights","domains","transformation")]
 if(nrow(d$smp)!=S0$n[i]||abs(sum(as.numeric(d$smp$y))-S0$sy[i])>1e-6) stop("sample ",g," ",s," differs")
 one<-function(...){ t0<-proc.time()[[3]]; f<-q(do.call(povmap::megb,c(list(fixed=d$fx,smp_data=d$smp,pop_data=d$pop,mse=FALSE,seed=s,...),cl))); list(e=setNames(f$ind$Mean,as.character(f$ind$Domain)),v=c(u=LAST$sigma_u^2,e=LAST$sigma_e^2),sec=proc.time()[[3]]-t0,n=f$megb_model$best_iter) }
 sf<-file.path(strsplit(a[3],",")[[1]],basename(o)); sf<-sf[a[3]!="-"&file.exists(sf)]; SV<-if(length(sf)) readRDS(sf[1])$arms$both else NULL; key<-function(x) apply(signif(as.matrix(x[HP]),10),1,paste,collapse="_")
 now<-if(today){ utils::assignInNamespace(".lgb_cv_lean",own,ns="fastmegb"); r<-one(tune=TRUE,tune_cores=1); utils::assignInNamespace(".lgb_cv_lean",allr,ns="fastmegb"); r } else NULL
 R<-lapply(setNames(use,use),function(v){ t0<-proc.time()[[3]]; x<-lsearch(d,s,ARM[[v]][[1]],ARM[[v]][[2]],length(ARM[[v]])>2); ts<-proc.time()[[3]]-t0; E<-x$E[,x$fin,drop=FALSE]*x$n/mean(x$n); w<-wA(E); top<-which(w>0); top<-top[order(colMeans(E)[top])]; cf<-x$cand[x$fin[top],,drop=FALSE]; cf$score<-sqrt(colMeans(E)[top]); cf$fixed<-x$fin[top]==51
  p<-cf[HP]; names(p)[names(p)=="nround"]<-"nrounds"; p$colsample_bylevel<-NULL; p$eta<-pmin(1,2*p$eta); p$nrounds<-pmax(1,round(p$nrounds/2)); F<-lapply(seq_len(min(3,length(top))),function(j){ if(!is.null(SV)){ k<-key(SV$cf[seq_along(SV$full),])==key(cf[j,]); if(any(k)) return(SV$full[[which(k)[1]]]) }; f<-one(tune=FALSE,early_stopping=FALSE,n_bag=1,gradient_params=as.list(p[j,])); stopifnot(f$n==round(p$nrounds[j])); f })
  list(cf=cf,full=F,search=ts,x=x) })
 saveRDS(list(g=g,s=s,now=now,arms=R,truth=d$truth,sampled=d$sampled,unit=d$unit),o); cat(g,s,if(today) paste("today",round(now$sec)),paste(use,"search",round(sapply(R,`[[`,"search")),"fits",round(sapply(R,function(r) sum(sapply(r$full,`[[`,"sec")))),"depth",sapply(R,function(r) paste(head(r$cf$max_depth,3),collapse="/"))),"\n") }
cat("finished\n")
