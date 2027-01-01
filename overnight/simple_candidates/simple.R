# A simple candidate and fewer rounds in megb()'s search. Made-up samples, one core, point estimates only. Every finalist is fitted, so that rules can be compared without new fits.
# Rscript simple.R <libraries, separated by commas> <folder with this file> <- or folders with saved files of ../better_search/better.R (version "both")> <output folder> <row numbers of samples.csv> [<1 to run today's megb() too>]
# With SHORT=1 only the fits that the rules both, simple, rounds and simple+rounds need are made. The other rules are then missing.
# The ten random settings that reach all ten folds, the fixed settings and the simple candidate get one full run each, with the faster trees. Where a share of the rounds scored better, that is fitted too.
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
# the search "both" of ../better_search (depths 1, 2, 3, 4 and 6, no sampling), with two additions. SIM is a simple candidate close to megb()'s own default (depth 2, leaf weight 10) that is never dropped.
# Every fold fit is also scored at a quarter, half and three quarters of its rounds.
SIM<-REF; SIM$max_depth<-2; SIM$min_child_weight<-10; SIM$subsample<-SIM$colsample_bytree<-1; SIM$eta<-.025; SIM$nround<-600; SIM$lambda<-1; DEP<-c(1,2,3,4,6); FR<-c(.25,.5,.75,1)
msearch<-function(d,seed){ s<-as.data.frame(d$smp); cl<-d$call; raw<-s$y; dom<-as.character(s[[cl$domains]]); w<-as.numeric(s[[cl$smp_weights]]); X<-data.matrix(s[all.vars(d$fx[[3]])])
 y<-if(cl$transformation=="arcsin") asin(sqrt(raw)) else raw; set.seed(seed); u<-unique(dom); fa<-sample(rep_len(1:10,length(u))); fold<-fa[match(dom,u)]
 cand<-as.data.frame(lapply(lapply(formals(xgb_tune)[HP],eval),function(v) rep(v[1],50))); b<-povmap:::.xgb_sample_bounds(povmap:::.XGB_DEFAULT_BOUNDS,50); cand[names(b)]<-b; cand$max_depth<-rep_len(DEP,50); cand$subsample<-cand$colsample_bytree<-1; cand<-rbind(cand[HP],REF,SIM); KE<-51:52; sc<-cand; sc$eta<-pmin(1,sc$eta*2); sc$nround<-pmax(1,round(sc$nround/2))
 W<-tapply(w,dom,sum)[u]; nn<-as.numeric(table(dom)[u]); am<-function(v)(rowsum(v*w,dom)[u,]/as.numeric(W)); lab<-am(y); E<-array(NA_real_,c(length(u),52,4)); sec<-matrix(NA_real_,52,10); DT<-list()
 fit<-function(i,k){ if(!is.na(sec[i,k])) return(); t0<-proc.time()[[3]]; h<-fold==k; if(length(DT)<k||is.null(DT[[k]])){ DT[[k]]<<-lightgbm::lgb.Dataset(X[!h,,drop=FALSE],label=y[!h],weight=fastmegb:::.rescale_weights(w[!h],dom[!h]),params=list(max_bin=64L,verbose=-1L,feature_pre_filter=FALSE,min_data_in_bin=1L,num_threads=1L),free_raw_data=FALSE) }
  p<-as.list(sc[i,setdiff(HP,c("nround","colsample_bylevel"))]); pp<-fastmegb:::.lgb_params(c(p,list(nthread=1,extra_trees=TRUE,max_bin=64L)),seed); bst<-lightgbm::lgb.train(pp,DT[[k]],nrounds=sc$nround[i],verbose=-1L); q<-fa==k
  for(f in 1:4){ v<-numeric(length(y)); v[h]<-predict(bst,X[h,,drop=FALSE],num_iteration=max(1L,as.integer(round(FR[f]*sc$nround[i])))); E[q,i,f]<<-(lab[q]-am(v)[q])^2 }; sec[i,k]<<-proc.time()[[3]]-t0 }
 al<-1:50; st<-list(1,2,3:5,6:10); for(j in 1:4){ for(k in st[[j]]) for(i in c(al,KE)) fit(i,k)
   if(j<4){ q<-fa<=max(st[[j]]); cc<-c(al,51); m<-colSums(E[q,cc,4,drop=FALSE]*nn[q])/sum(nn[q]); nk<-min(length(al),max(1L,round(SH[j]*50))); ord<-cc[order(m)][seq_len(min(nk,length(m)))]; al<-setdiff(ord,51) } }
 list(cand=cand,final=sc,E=E,n=nn,fin=sort(c(al,KE)),fold=setNames(fa,u),sec=sum(sec,na.rm=TRUE)) }
short<-nzchar(Sys.getenv("SHORT")); for(i in as.integer(strsplit(a[5],",")[[1]])){ g<-S0$g[i]; s<-S0$s[i]; o<-file.path(out,sprintf("%s_%d.rds",g,s)); if(file.exists(o)) next; d<-mkd(g,s); cl<-d$call[c("smp_weights","pop_weights","domains","transformation")]
 if(nrow(d$smp)!=S0$n[i]||abs(sum(as.numeric(d$smp$y))-S0$sy[i])>1e-6) stop("sample ",g," ",s," differs")
 one<-function(...){ t0<-proc.time()[[3]]; f<-q(do.call(povmap::megb,c(list(fixed=d$fx,smp_data=d$smp,pop_data=d$pop,mse=FALSE,seed=s,...),cl))); list(e=setNames(f$ind$Mean,as.character(f$ind$Domain)),v=c(u=LAST$sigma_u^2,e=LAST$sigma_e^2),sec=proc.time()[[3]]-t0,n=f$megb_model$best_iter) }
 now<-if(length(a)>5&&a[6]=="1"){ utils::assignInNamespace(".lgb_cv_lean",own,ns="fastmegb"); r<-one(tune=TRUE,tune_cores=1); utils::assignInNamespace(".lgb_cv_lean",allr,ns="fastmegb"); r } else NULL
 sf<-file.path(strsplit(a[3],",")[[1]],basename(o)); sf<-sf[a[3]!="-"&file.exists(sf)]; SV<-if(length(sf)) readRDS(sf[1])$arms$both else NULL; key<-function(x) apply(signif(as.matrix(x[HP]),10),1,paste,collapse="_")
 t0<-proc.time()[[3]]; x<-msearch(d,s); ts<-proc.time()[[3]]-t0; if(!is.null(SV)) stopifnot(identical(as.integer(SV$x$fin),as.integer(setdiff(x$fin,52))),isTRUE(all.equal(SV$x$E[,51],x$E[,51,4])))
 sco<-apply(x$E,2:3,function(e) sum(e*x$n)/sum(x$n)); bf<-apply(sco[x$fin,,drop=FALSE],1,which.min); kk<-if(is.null(SV)) character() else key(SV$cf[seq_along(SV$full),])
 run<-function(c0,f){ if(f==4&&key(x$cand[c0,])%in%kk) return(SV$full[[match(key(x$cand[c0,]),kk)]]); p<-x$final[c0,setdiff(HP,"colsample_bylevel")]; names(p)[names(p)=="nround"]<-"nrounds"; p$nrounds<-max(1,round(FR[f]*p$nrounds)); r<-one(tune=FALSE,early_stopping=FALSE,n_bag=1,gradient_params=as.list(p)); stopifnot(r$n==p$nrounds); r }
 W<-x$n/mean(x$n); nF<-length(x$fin); E4<-x$E[,x$fin,4]*W; Eb<-sapply(seq_len(nF),function(j) x$E[,x$fin[j],bf[j]]*W); near3<-function(E,S){ E<-E[,S,drop=FALSE]; m<-colMeans(E); b<-which.min(m); v<-E-E[,b]; k<-colMeans(v)<=apply(v,2,sd)/sqrt(nrow(v)); k[b]<-TRUE; o<-order(m); head(S[o[k[o]]],3) }
 nb<-seq_len(nF)[x$fin!=52]; al<-seq_len(nF); n4<-if(short) c(near3(E4,nb),near3(E4,al)) else al; nb2<-if(short) c(near3(Eb,nb),near3(Eb,al)) else al; n4<-union(n4,nb2[bf[nb2]==4]); none<-list(e=NA,v=c(NA,NA),sec=0,n=NA); run0<-run; run<-function(c0,f){ j<-match(c0,x$fin); if(f==4&&!j%in%n4||f<4&&!j%in%nb2) none else run0(c0,f) }
 full<-lapply(x$fin,run,f=4); nm<-names(full[[n4[1]]]$e); full<-lapply(full,function(r) if(is.na(r$e[1])) { r$e<-setNames(rep(NA_real_,length(nm)),nm); r } else r); part<-lapply(seq_along(x$fin),function(j) if(bf[j]<4) run(x$fin[j],bf[j]) else NULL)
 part<-lapply(part,function(r) if(!is.null(r)&&is.na(r$e[1])) { r$e<-setNames(rep(NA_real_,length(nm)),nm); r } else r)
 saveRDS(list(g=g,s=s,now=now,x=x,bf=bf,full=full,part=part,search=ts,truth=d$truth,sampled=d$sampled,unit=d$unit),o); cat(g,s,"search",round(ts),"fits",round(sum(sapply(full,`[[`,"sec"))),"with fewer rounds",sum(bf<4),round(sum(unlist(lapply(part,`[[`,"sec")))),"rank of the simple candidate",rank(sco[x$fin,4])[length(x$fin)],"of",length(x$fin),"\n") }
cat("finished\n")
