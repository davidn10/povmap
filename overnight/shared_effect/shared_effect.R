# megb() with the random effect estimated once by quick trees and shared by the averaged settings. Made-up samples, one core, point estimates only.
# Rscript shared_effect.R <libraries, separated by commas> <folder with this file> <output folder of ../megb_shared_search/shared.R> <output folder> <row numbers of samples.csv>
# The quick fit is megb() without tuning (its own defaults, early stopping, 5 runs). Its area effects start each setting's fit, which then takes one or two steps instead of 7 or more.
# The settings are those of the saved search L50, at most 8, best first. A setting with weight w gets at least 5w runs, as in shared.R. Every run is saved.
# A second arm, David's idea, starts from one full run of the best setting instead of the quick fit. That run also counts as the first run of that setting.
# The same full run is used to compare the variances of the random effect and the error.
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
for(i in as.integer(strsplit(a[5],",")[[1]])){ g<-S0$g[i]; s<-S0$s[i]; o<-file.path(out,sprintf("%s_%d.rds",g,s)); if(file.exists(o)) next; G<-readRDS(file.path(inn,sprintf("%s_%d.rds",g,s))); d<-mkd(g,s); cl<-d$call[c("smp_weights","pop_weights","domains","transformation")]
 if(nrow(d$smp)!=S0$n[i]||abs(sum(as.numeric(d$smp$y))-S0$sy[i])>1e-6) stop("sample ",g," ",s," differs")
 x<-G$search$L50; E<-x$E[,x$fin,drop=FALSE]*x$n/mean(x$n); w<-wA(E); top<-which(w>0); top<-top[order(colMeans(E)[top])]; cf<-x$cand[x$fin[top],,drop=FALSE]; names(cf)[names(cf)=="nround"]<-"nrounds"; cf$colsample_bylevel<-NULL
 one<-function(...){ t0<-proc.time()[[3]]; f<-q(do.call(povmap::megb,c(list(fixed=d$fx,smp_data=d$smp,pop_data=d$pop,mse=FALSE,tune=FALSE,...),cl))); list(e=setNames(f$ind$Mean,as.character(f$ind$Domain))[rownames(G$est)],v=c(u=LAST$sigma_u^2,e=LAST$sigma_e^2,it=mean(LAST$bag_iterations)),sec=proc.time()[[3]]-t0,n=f$megb_model$best_iter) }
 START<-NULL; U<-function() rowMeans(sapply(LAST$members,function(m) m$lmm$fitted-m$lmm$intercept)); qk<-one(seed=s,n_bag=5); st<-list(quick=U()); full<-one(seed=s,n_bag=1,early_stopping=FALSE,gradient_params=as.list(cf[1,])); st$normal<-U(); nr<-ceiling(5/length(top)); R<-V<-S<-list()
 for(w0 in names(st)) for(k in 1:2){ nm<-paste0(w0,k); R[[nm]]<-V[[nm]]<-S[[nm]]<-list(); for(j in seq_along(top)){ M<-vv<-z<-NULL; for(r in seq_len(nr)){ if(w0=="normal"&&j==1&&r==1) { f<-full; f$sec<-0 } else { START<-st[[w0]]; h0<-hit; f<-one(seed=s+1000L*(r-1L),n_bag=1,early_stopping=FALSE,gradient_params=as.list(cf[j,]),em_maxit=k,em_combine="last"); START<-NULL; stopifnot(hit==h0+1L,f$v[["it"]]==k,f$n==round(cf$nrounds[j])) }
   M<-cbind(M,f$e); vv<-rbind(vv,f$v); z<-c(z,f$sec) }; R[[nm]][[j]]<-M; V[[nm]][[j]]<-vv; S[[nm]][[j]]<-z } }
 saveRDS(list(g=g,s=s,est=G$est[,c("now","L50_A")],quick=qk,runs=R,v=V,sec=S,full=full,tnow=G$tnow,search=sum(x$sec,na.rm=TRUE),cand=cf,truth=G$truth,sampled=G$sampled,unit=G$unit),o); cat(g,s,"settings",length(top),"seconds quick",round(qk$sec),"normal",round(full$sec),"then",paste(names(S),round(sapply(S,function(x) sum(unlist(x))))),"\n") }
cat("finished\n")
