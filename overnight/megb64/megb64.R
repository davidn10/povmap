# megb() today against megb() with 64 bins in the tuning search only. Made-up samples, one core for each fit.
# Rscript megb64.R <libraries, separated by commas> <folder with this file> <output folder> <row numbers of samples.csv, e.g. 1,7,13>
a<-commandArgs(TRUE); .libPaths(c(strsplit(a[1],",")[[1]],.libPaths())); Sys.setenv(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1")
suppressMessages(library(povmap)); options(povmap.skip_xgb_version_check=TRUE); source(file.path(a[2],"designs.R")); S<-read.csv(file.path(a[2],"samples.csv")); out<-a[3]; dir.create(out,FALSE,TRUE)
ns<-asNamespace("povmap"); old<-get(".megb_tune_params",ns); BIN<-NULL; TS<-NA
new<-function(Y,X,dom,weights,gradient_params,...){t0<-proc.time()[[3]]; if(!is.null(BIN)) gradient_params<-c(as.list(gradient_params),list(max_bin=BIN)); r<-old(Y,X,dom,weights,gradient_params,...); r$params$max_bin<-NULL; TS<<-proc.time()[[3]]-t0; r}
unlockBinding(".megb_tune_params",ns); assign(".megb_tune_params",new,ns)
for(i in as.integer(strsplit(a[4],",")[[1]])){ g<-S$g[i]; s<-S$s[i]; o<-file.path(out,sprintf("%s_%d.csv",g,s)); if(file.exists(o)) next; d<-mkd(g,s)
 if(nrow(d$smp)!=S$n[i]||abs(sum(as.numeric(d$smp$y))-S$sy[i])>1e-6||abs(sum(d$truth[!is.na(d$truth)])-S$st[i])>1e-6) stop("sample ",g," ",s," differs from the cloud sample")
 cl<-d$call[c("smp_weights","pop_weights","domains","transformation")]; R<-NULL
 for(v in if(i%%4<2) c("base","s64") else c("s64","base")){ BIN<-if(v=="s64") 64 else NULL; t0<-proc.time()[[3]]; r<-q(do.call(povmap::megb,c(list(fixed=d$fx,smp_data=d$smp,pop_data=d$pop,seed=s,mse=FALSE,tune=TRUE,tune_cores=1),cl))); sec<-proc.time()[[3]]-t0
  e<-setNames(r$ind$Mean,as.character(r$ind$Domain)); tr<-d$truth[names(e)]; e<-as.numeric(e-tr)*d$unit; sm<-names(tr)%in%d$sampled; rms<-function(x) sqrt(mean(x^2)); p<-r$megb_model$tune$params
  R<-rbind(R,data.frame(i=i,g=g,s=s,v=v,all=rms(e),smp=rms(e[sm]),uns=rms(e[!sm]),sec=sec,tsec=TS,depth=p$max_depth,mcw=p$min_child_weight,host=Sys.info()[["nodename"]])) }
 write.csv(R,paste0(o,".part"),row.names=FALSE); file.rename(paste0(o,".part"),o); cat(g,s,"ok",round(R$sec),"\n") }
cat("finished\n")
