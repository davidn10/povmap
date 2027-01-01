# megb() with fewer averaged settings and fewer runs, and with the faster trees in the final fits too. Made-up samples, one core, point estimates only.
# This copy for ../wide_design makes one fast run for each of the best three settings. The slow runs are the saved ones.
# Rscript fewer_fast.R <libraries, separated by commas> <folder with this file> <output folder of shared.R> <output folder> <row numbers of samples.csv>
# The settings are those of the saved search L50 (50 random settings, random splits), at most 8 within one paired standard error of the best, best first.
# slow: as chosen. fast: twice the learning rate and half the rounds. Runs by rank: the best gets 5 (fast: 2), the second and third 2, the others 1. Seeds are those of shared.R, and runs saved there are used again.
a<-commandArgs(TRUE); .libPaths(c(strsplit(a[1],",")[[1]],.libPaths())); Sys.setenv(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1")
suppressMessages(library(povmap)); options(povmap.skip_xgb_version_check=TRUE,fastmegb.lgb_cv="lean"); source(file.path(a[2],"designs.R")); S0<-read.csv(file.path(a[2],"samples.csv")); inn<-a[3]; out<-a[4]; dir.create(out,FALSE,TRUE)
# keep every round, as in ../megb_fixed_step1.R
ns<-asNamespace("fastmegb"); own<-get(".lgb_cv_lean",ns); nch<-0L; keep<-quote(best<-r)
edit<-function(e){ if(is.call(e)&&identical(e[[1]],as.name("if"))&&identical(e[[3]],keep)){nch<<-nch+1L; return(keep)}; if(is.call(e)) for(i in seq_along(e)) if(is.call(e[[i]])) e[[i]]<-edit(e[[i]]); e }
allr<-own; body(allr)<-edit(body(own)); stopifnot(nch==1L)
wA<-function(E,cap=8){ m<-colMeans(E); b<-which.min(m); d<-E-E[,b]; k<-colMeans(d)<=apply(d,2,sd)/sqrt(nrow(d)); k[b]<-TRUE; o<-order(m); o<-head(o[k[o]],cap); w<-numeric(ncol(E)); w[o]<-1/length(o); w }
utils::assignInNamespace(".lgb_cv_lean",allr,ns="fastmegb")
for(i in as.integer(strsplit(a[5],",")[[1]])){ g<-S0$g[i]; s<-S0$s[i]; o<-file.path(out,sprintf("%s_%d.rds",g,s)); if(file.exists(o)) next; G<-readRDS(file.path(inn,sprintf("%s_%d.rds",g,s))); d<-mkd(g,s); cl<-d$call[c("smp_weights","pop_weights","domains","transformation")]
 if(nrow(d$smp)!=S0$n[i]||abs(sum(as.numeric(d$smp$y))-S0$sy[i])>1e-6) stop("sample ",g," ",s," differs")
 x<-G$search$L50; E<-x$E[,x$fin,drop=FALSE]*x$n/mean(x$n); w<-wA(E); top<-which(w>0); top<-top[order(colMeans(E)[top])]; cf<-x$cand[x$fin[top],,drop=FALSE]; names(cf)[names(cf)=="nround"]<-"nrounds"; cf$colsample_bylevel<-NULL
 gk<-apply(signif(G$cand,10),1,paste,collapse="_"); at<-match(apply(signif(cf,10),1,paste,collapse="_"),gk); stopifnot(!anyNA(at),isTRUE(all.equal(unname(sort(G$W[at,"L50_A"])),unname(sort(w[top])))))
 one<-function(p,r){ t0<-proc.time()[[3]]; f<-q(do.call(povmap::megb,c(list(fixed=d$fx,smp_data=d$smp,pop_data=d$pop,mse=FALSE,seed=s+1000L*(r-1L),tune=FALSE,early_stopping=FALSE,n_bag=1,gradient_params=as.list(p)),cl))); stopifnot(f$megb_model$best_iter==round(p$nrounds)); list(e=setNames(f$ind$Mean,as.character(f$ind$Domain))[rownames(G$est)],sec=proc.time()[[3]]-t0) }
 R<-list(slow=list(),fast=list()); S<-R; new<-0; for(j in seq_along(top)){ p<-cf[j,]; old<-if(is.null(G$byrun)) NULL else G$byrun[[at[j]]]; nr<-c(slow=1,fast=if(j<=3) 1 else 0)
  for(v in names(R)){ pp<-p; if(v=="fast"){pp$eta<-min(1,2*p$eta); pp$nrounds<-max(1,round(p$nrounds/2))}; M<-NULL; z<-NULL; for(r in seq_len(nr[[v]])){ if(v=="slow"&&!is.null(old)&&ncol(old)>=r){ M<-cbind(M,old[,r]); z<-c(z,G$sec[at[j]]/ncol(old)) } else { f<-one(pp,r); M<-cbind(M,f$e); z<-c(z,f$sec); new<-new+f$sec } }; R[[v]][[j]]<-M; S[[v]][[j]]<-z } }
 saveRDS(list(g=g,s=s,est=G$est[,c("now","L50_A")],runs=R,sec=S,tnow=G$tnow,search=sum(x$sec,na.rm=TRUE),cand=cf,truth=G$truth,sampled=G$sampled,unit=G$unit),o); cat(g,s,"settings",length(top),"seconds of new fits",round(new),"\n") }
cat("finished\n")
