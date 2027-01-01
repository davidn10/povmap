# Error of xgb() with fewer averaged settings, from saved files. Rscript caps_xgb.R <folders with .rds files, commas> <searches, e.g. B5050,B2525>
a<-commandArgs(TRUE); fs<-unlist(lapply(strsplit(a[1],",")[[1]],list.files,pattern="rds$",full.names=TRUE)); C<-c(1,2,3,5,8)
wA<-function(E,cap=8){ m<-colMeans(E); b<-which.min(m); d<-E-E[,b]; k<-colMeans(d)<=apply(d,2,sd)/sqrt(nrow(d)); k[b]<-TRUE; o<-order(m); o<-head(o[k[o]],cap); w<-numeric(ncol(E)); w[o]<-1/length(o); w }
sm<-function(x,g){ m<-tapply(x,g,mean); v<-tapply(x,g,function(u) var(u)/length(u)); c(mean(m),sqrt(sum(v))/length(m)) }
for(arm in strsplit(a[2],",")[[1]]){ R<-lapply(fs,function(f){ z<-readRDS(f); x<-z[[arm]]; E<-x$E[,x$fin]*x$n/mean(x$n); M<-x$byset; tr<-as.numeric(z$truth[rownames(M)]); b<-z$base50; r<-function(e) sqrt(mean((e-tr)^2))*z$unit; W<-sapply(C,function(k) wA(E,k))
  c(today=r(as.numeric(b$est[rownames(M)])),setNames(apply(M%*%W,2,r),paste0("cap",C)),setNames(colSums(W>0),paste0("k",C))) }); X<-do.call(rbind,R); g<-sub("_\\d+\\.rds$","",basename(fs)); sc<-ave(X[,"today"],g)
 cat("\n==",arm,nrow(X),"samples; settings averaged",paste(C,round(colMeans(X[,paste0("k",C)]),1),sep=": "),"\n")
 for(base in c("cap8","today")) for(k in paste0("cap",C)) if(k!=base){ x<-100*(X[,k]-X[,base])/sc; m<-sm(x,g); d<-tapply(x,g,mean); cat(sprintf("%s against %s %6.2f (%.2f) upper %5.2f worst design %5.1f |",k,base,m[1],m[2],m[1]+1.645*m[2],max(d)),paste(names(d),round(d,1)),"\n") } }
