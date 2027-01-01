# The random effect averaged over two full runs and shared, with four settings averaged for the trees, against separate runs. Made-up samples, one core, point estimates only.
# Rscript two_four.R <libraries, separated by commas> <folder with this file> <output folder of ../megb_shared_search/shared.R> <output folder> <row numbers of samples.csv>
# All final fits use the faster trees (twice the learning rate, half the rounds), one run for each setting. The settings are those of the search with 50 random settings, best first.
# Full runs of the best three settings give the separate versions with 1, 2 or 3 settings. The mean area effect of the first two full runs starts settings 3 and 4, which then take two steps.
# Rows 37 to 54 are done with four seeds (new folds, candidates and fits), to measure how much the estimates jump. The first seed uses the saved search.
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
lsearch<-function(d,seed){ s<-as.data.frame(d$smp); cl<-d$call; raw<-s$y; dom<-as.character(s[[cl$domains]]); w<-as.numeric(s[[cl$smp_weights]]); X<-data.matrix(s[all.vars(d$fx[[3]])])
 y<-if(cl$transformation=="arcsin") asin(sqrt(raw)) else raw; set.seed(seed); u<-unique(dom); fa<-sample(rep_len(1:10,length(u))); fold<-fa[match(dom,u)]
 cand<-as.data.frame(lapply(lapply(formals(xgb_tune)[HP],eval),function(v) rep(v[1],50))); b<-povmap:::.xgb_sample_bounds(povmap:::.XGB_DEFAULT_BOUNDS,50); cand[names(b)]<-b; cand$max_depth<-6; cand$subsample<-cand$colsample_bytree<-.75; cand<-rbind(cand[HP],REF); sc<-cand; sc$eta<-sc$eta*2; sc$nround<-pmax(1,round(sc$nround/2))
 W<-tapply(w,dom,sum)[u]; nn<-as.numeric(table(dom)[u]); am<-function(v)(rowsum(v*w,dom)[u,]/as.numeric(W)); lab<-am(y); E<-matrix(NA_real_,length(u),51); sec<-matrix(NA_real_,51,10); DT<-list()
 fit<-function(i,k){ if(!is.na(sec[i,k])) return(); t0<-proc.time()[[3]]; h<-fold==k; if(length(DT)<k||is.null(DT[[k]])){ DT[[k]]<<-lightgbm::lgb.Dataset(X[!h,,drop=FALSE],label=y[!h],weight=fastmegb:::.rescale_weights(w[!h],dom[!h]),params=list(max_bin=64L,verbose=-1L,feature_pre_filter=FALSE,min_data_in_bin=1L,num_threads=1L),free_raw_data=FALSE) }
  p<-as.list(sc[i,setdiff(HP,c("nround","colsample_bylevel"))]); pp<-fastmegb:::.lgb_params(c(p,list(nthread=1,extra_trees=TRUE,max_bin=64L)),seed); bst<-lightgbm::lgb.train(pp,DT[[k]],nrounds=sc$nround[i],verbose=-1L); q<-fa==k; v<-numeric(length(y)); v[h]<-predict(bst,X[h,,drop=FALSE]); E[q,i]<<-(lab[q]-am(v)[q])^2; sec[i,k]<<-proc.time()[[3]]-t0 }
 run<-function(n){ al<-1:n; used<-matrix(FALSE,51,10); st<-list(1,2,3:5,6:10); for(j in 1:4){ for(k in st[[j]]) for(i in c(al,51)) fit(i,k); used[c(al,51),st[[j]]]<-TRUE
   if(j<4){ q<-fa<=max(st[[j]]); m<-colSums(E[q,c(al,51),drop=FALSE]*nn[q])/sum(nn[q]); nk<-min(length(al),max(1L,round(SH[j]*n))); ord<-c(al,51)[order(m)][seq_len(min(nk,length(m)))]; al<-setdiff(ord,51) } }
  list(cand=cand,E=E,n=nn,fin=sort(c(al,51L)),fold=setNames(fa,u),sec=sum(sec[used])) }
 run(50) }
for(i in as.integer(strsplit(a[5],",")[[1]])){ g<-S0$g[i]; s<-S0$s[i]; o<-file.path(out,sprintf("%s_%d.rds",g,s)); if(file.exists(o)) next; G<-readRDS(file.path(inn,sprintf("%s_%d.rds",g,s))); d<-mkd(g,s); cl<-d$call[c("smp_weights","pop_weights","domains","transformation")]
 if(nrow(d$smp)!=S0$n[i]||abs(sum(as.numeric(d$smp$y))-S0$sy[i])>1e-6) stop("sample ",g," ",s," differs"); nrep<-if(length(a)>5) as.integer(a[6]) else if(i%in%37:54) 4L else 1L
 one<-function(...){ t0<-proc.time()[[3]]; f<-q(do.call(povmap::megb,c(list(fixed=d$fx,smp_data=d$smp,pop_data=d$pop,mse=FALSE,tune=FALSE,early_stopping=FALSE,n_bag=1,...),cl))); m<-LAST$members[[1]]$lmm; list(e=setNames(f$ind$Mean,as.character(f$ind$Domain))[rownames(G$est)],v=c(u=LAST$sigma_u^2,e=LAST$sigma_e^2,it=mean(LAST$bag_iterations)),U=m$fitted-m$intercept,sec=proc.time()[[3]]-t0,n=f$megb_model$best_iter) }
 P<-lapply(seq_len(nrep),function(r){ sd0<-s+10000L*(r-1L); x<-if(r==1) G$search$L50 else lsearch(d,sd0); E<-x$E[,x$fin,drop=FALSE]*x$n/mean(x$n); w<-wA(E); top<-which(w>0); top<-top[order(colMeans(E)[top])]; cf<-x$cand[x$fin[top],,drop=FALSE]; names(cf)[names(cf)=="nround"]<-"nrounds"; cf$colsample_bylevel<-NULL; cf$eta<-pmin(1,2*cf$eta); cf$nrounds<-pmax(1,round(cf$nrounds/2)); J<-length(top)
  START<<-NULL; F<-lapply(seq_len(min(3,J)),function(j){ f<-one(seed=sd0,gradient_params=as.list(cf[j,])); stopifnot(f$n==round(cf$nrounds[j])); f }); U<-rowMeans(sapply(F[seq_len(min(2,J))],`[[`,"U"))
  H<-list(); for(j in seq_len(min(4,J))[-(1:2)]){ START<<-U; h0<-hit; f<-one(seed=sd0,gradient_params=as.list(cf[j,]),em_maxit=2,em_combine="last"); START<<-NULL; stopifnot(hit==h0+1L,f$v[["it"]]==2,f$n==round(cf$nrounds[j])); H<-c(H,list(f)) }
  cl2<-function(L) lapply(L,function(f) f[c("e","v","sec")]); list(full=cl2(F),shared=cl2(H),settings=J,search=sum(x$sec,na.rm=TRUE)) })
 saveRDS(list(g=g,s=s,est=G$est[,c("now","L50_A")],reps=P,tnow=G$tnow,truth=G$truth,sampled=G$sampled,unit=G$unit),o); cat(g,s,"seeds",nrep,"settings",sapply(P,`[[`,"settings"),"seconds",round(sum(sapply(P,function(p) sum(sapply(c(p$full,p$shared),`[[`,"sec"))))),"\n") }
cat("finished\n")
