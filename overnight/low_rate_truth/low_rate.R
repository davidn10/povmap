# Low rates with weak covariates: megb() with fixed trees of depth 2 (fastmegb's own values, without tuning) against the shared search. Made-up data.
# Rules are in CRITERIA_low_rate.md. Rscript low_rate.R output_folder workers samples samples_with_SEs [bootstrap draws] [designs, for a trial only]
# 400 areas with 20 sub-areas each, 360 areas sampled with 3 sub-areas of 30 persons, 46 related covariates, a rate near 4 percent.
gen<-function(seed,form,sig,nd=400,ns=360,Nsub=20,m=3,per=30,mu=-3.3,su=.35,sa=.5,K=46,nf=8,idio=.6){
 set.seed(seed); dom<-rep(seq_len(nd),each=Nsub); n<-length(dom); F<-matrix(rnorm(nd*nf),nd)[dom,]*.8+matrix(rnorm(n*nf),n)*.6
 set.seed(77); B<-matrix(rnorm(nf*K),nf)*matrix(runif(nf*K)<.4,nf); b<-rnorm(nf); set.seed(seed+1e5)
 X<-scale(F%*%B)*sqrt(1-idio^2)+matrix(rnorm(n*K),n)*idio; X[,1:(K/2)]<-pnorm(X[,1:(K/2)]); colnames(X)<-paste0("x",1:K)
 add<-drop(F%*%b)/sqrt(sum(b^2))                                                     # additive part, the same in both forms
 f<-if(form=="smooth") add+.5*sin(1.5*F[,1])+.3*F[,2]^2/sqrt(2) else .6*add+.8*F[,1]*F[,2]+.9*(F[,3]>0&F[,4]>0)*F[,5]+.8*(F[,6]>.5)*(F[,7]<0)   # pairs and triples of factors
 p<-plogis(mu+sig*as.numeric(scale(f))+rnorm(nd,0,su)[dom]+rnorm(n,0,sa)); pop<-data.frame(dom=sprintf("%03d",dom),sub=sprintf("%03d_%02d",dom,sequence(rep(Nsub,nd))),npop=round(runif(n,100,900)),X)
 truth<-tapply(p*pop$npop,pop$dom,sum)/tapply(pop$npop,pop$dom,sum); sd_<-sort(sample(nd,ns)); i<-unlist(lapply(sd_,function(d) sample(which(dom==d),m))); s<-pop[i,]
 s$y<-rbinom(length(i),per,p[i])/per; s$w<-pop$npop[i]*Nsub/m; s$s2<-mean(s$y*(1-s$y))/(per-1); list(pop=pop,smp=s,truth=truth,sampled=sprintf("%03d",sd_),fx=reformulate(colnames(X),"y")) }
one<-function(u){ o<-file.path(out,sprintf("%s_%s_%03d_%s_%s.rds",u$form,u$sig*100,u$s,u$arm,if(u$se) "se" else "pt")); if(file.exists(o)) return(0); d<-gen(10000+1000*match(u$form,c("smooth","interact"))+100*(u$sig>.7)+u$s,u$form,u$sig)
 a<-list(fixed=d$fx,smp_data=d$smp,pop_data=d$pop,smp_weights="w",pop_weights="npop",domains="dom",sub_domains="sub",transformation="no",cpus=1,seed=u$s,mse=u$se); if(u$se) a$B<-B
 a<-c(a,if(u$arm=="fixed2") list(tune=FALSE) else list(tune=TRUE,tune_rule="shared",tune_cores=1,tune_args=list(max_depth=6)))
 t0<-proc.time()[[3]]; r<-suppressMessages(suppressWarnings(do.call(povmap::megb,a))); sec<-proc.time()[[3]]-t0; k<-function(x,v) if(is.null(x)) NA else as.numeric(x[[v]])[match(r$ind$Domain,x$Domain)]
 e<-data.frame(dom=as.character(r$ind$Domain),est=r$ind$Mean,truth=as.numeric(d$truth[as.character(r$ind$Domain)]),var=k(r$var,"Mean"),lo=k(r$CI,"Lower"),hi=k(r$CI,"Upper")); e$sampled<-e$dom%in%d$sampled
 if(anyNA(e$est)||anyNA(e$truth)||(u$se&&anyNA(e$var))) stop("missing values"); cf<-r$megb_model$tune$configs
 saveRDS(list(u=u,e=e,sec=sec,rounds=r$megb_model$best_iter,depth=cf$max_depth,types=r$megb_model$tune$types),paste0(o,".tmp")); file.rename(paste0(o,".tmp"),o); sec }
a<-commandArgs(TRUE); out<-a[1]; dir.create(out,FALSE,TRUE); S<-as.integer(a[3]); SE<-as.integer(a[4]); B<-if(length(a)>4) as.integer(a[5]) else 100L; Sys.setenv(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1")
U<-expand.grid(arm=c("new","fixed2"),form=c("smooth","interact"),sig=c(.5,.9),s=seq_len(S),stringsAsFactors=FALSE); U$se<-U$s<=SE; U<-U[order(!U$se,U$arm!="new",U$s),]; if(length(a)>5) U<-utils::head(U[U$form=="interact"&U$sig==.5,],as.integer(a[6]))
cl<-parallel::makeCluster(as.integer(a[2])); invisible(parallel::clusterCall(cl,function(l) .libPaths(l),.libPaths())); parallel::clusterExport(cl,c("gen","one","out","B")); cat("povmap",parallel::clusterEvalQ(cl,as.character(packageVersion("povmap")))[[1]],nrow(U),"fits\n")
z<-parallel::parLapplyLB(cl,split(U,seq_len(nrow(U))),function(u) tryCatch(one(u),error=function(e) paste(u$form,u$sig,u$s,u$arm,conditionMessage(e))),chunk.size=1L); parallel::stopCluster(cl)
if(any(b<-vapply(z,is.character,NA))){cat("FAILED\n");print(unlist(z[b]))}; cat("done, core-hours",round(sum(unlist(z[!b]))/3600,2),"\n")
