# megb(): today's single setting against averages of the tuned settings. Made-up samples, one core for each fit, point estimates only.
# TSEED=<0..3> Rscript megb_avg.R <libraries, separated by commas> <folder with this file> <output folder> <row numbers of samples.csv>
# The tuning runs as in megb(). Its errors by area are kept, and every setting that was scored on all folds gets its own final fit. The averaging
# rules are then read from the saved file without new fits. TSEED changes the seed of the tuning only.
a<-commandArgs(TRUE); .libPaths(c(strsplit(a[1],",")[[1]],.libPaths())); Sys.setenv(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1")
suppressMessages(library(povmap)); options(povmap.skip_xgb_version_check=TRUE); source(file.path(a[2],"designs.R")); S0<-read.csv(file.path(a[2],"samples.csv")); out<-a[3]; dir.create(out,FALSE,TRUE); TS<-as.integer(Sys.getenv("TSEED","0"))
swap<-function(pkg,name,f){ ns<-asNamespace(pkg); unlockBinding(name,ns); assign(name,f,ns) }
task0<-get(".tune_task",asNamespace("fastmegb")); REC<-list(); TD<-NULL
swap("fastmegb",".tune_task",function(i,td){ r<-task0(i,td); TD<<-td[c("folds","tasks","y","w","domain","grid")]; REC[[length(REC)+1]]<<-list(i=i,pm=r$pm); r })
tune0<-get(".megb_tune_params",asNamespace("povmap")); STORED<-NULL; PICK<-NULL; TSEC<-NA
swap("povmap",".megb_tune_params",function(...){ arg<-list(...); if(!is.null(PICK)){ r<-STORED; r$params<-utils::modifyList(r$params,as.list(r$table[PICK,c("max_depth","min_child_weight")])); r$chosen<-PICK; return(r) }
  n<-names(formals(tune0)); if(is.null(names(arg))) names(arg)<-rep("",length(arg)); free<-setdiff(n,names(arg)); names(arg)[names(arg)==""]<-free[seq_len(sum(names(arg)==""))]; arg$seed<-arg$seed+10000L*TS
  t0<-proc.time()[[3]]; r<-do.call(tune0,arg); TSEC<<-proc.time()[[3]]-t0; STORED<<-r; r })
for(i in as.integer(strsplit(a[4],",")[[1]])){ g<-S0$g[i]; s<-S0$s[i]; o<-file.path(out,sprintf("%s_%d%s.rds",g,s,if(TS) paste0("_t",TS) else "")); if(file.exists(o)) next; d<-mkd(g,s)
 if(nrow(d$smp)!=S0$n[i]||abs(sum(as.numeric(d$smp$y))-S0$sy[i])>1e-6||abs(sum(d$truth[!is.na(d$truth)])-S0$st[i])>1e-6) stop("sample ",g," ",s," differs from the cloud sample")
 cl<-d$call[c("smp_weights","pop_weights","domains","transformation")]; REC<-list(); PICK<-NULL
 run<-function(){ r<-q(do.call(povmap::megb,c(list(fixed=d$fx,smp_data=d$smp,pop_data=d$pop,seed=s,mse=FALSE,tune=TRUE,tune_cores=1),cl))); setNames(r$ind$Mean,as.character(r$ind$Domain)) }
 t0<-proc.time()[[3]]; now<-run(); sec<-proc.time()[[3]]-t0; tab<-STORED$table; dm<-tapply(TD$w*TD$y,TD$domain,sum)/tapply(TD$w,TD$domain,sum); n<-table(TD$domain); D<-rownames(TD$folds); n<-as.numeric(n[D]); dm<-dm[D]
 E<-array(NA_real_,c(length(D),nrow(tab),ncol(TD$folds)),list(D,NULL,NULL)); for(r in REC) E[names(r$pm),TD$tasks$config[r$i],TD$tasks$split[r$i]]<-(r$pm-dm[names(r$pm)])^2
 fin<-which(tab$finalist); E<-apply(E[,fin,,drop=FALSE],c(1,2),mean); sc<-colSums(E*n)/sum(n); stopifnot(max(abs(sc/tab$score[fin]-1))<1e-8)
 t1<-proc.time()[[3]]; M<-sapply(fin,function(j){ PICK<<-j; run()[names(now)] }); fsec<-proc.time()[[3]]-t1; PICK<-NULL; ch<-match(STORED$chosen,fin); gap<-0; ch0<-which(tab$chosen); stopifnot(max(abs(M[,match(ch0,fin)]-now))<1e-8)
 saveRDS(list(i=i,g=g,s=s,ts=TS,now=now,est=M,E=E,n=n,table=tab,fin=fin,chosen=match(ch0,fin),ref=match(1L,fin),truth=d$truth,sampled=d$sampled,unit=d$unit,sec=sec,tsec=TSEC,fsec=fsec),o); cat(g,s,TS,"ok",round(c(sec,TSEC,fsec)),"finalists",length(fin),"\n") }
cat("finished\n")
