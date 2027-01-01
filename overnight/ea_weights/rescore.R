# New area weights from saved searches, without fits. Rscript rescore.R <folder with designs.R> <folders with .rds files, commas> <search, e.g. B2525> <A|B>
a<-commandArgs(TRUE); source(file.path(a[1],"designs.R")); fs<-unlist(lapply(strsplit(a[2],",")[[1]],list.files,pattern="rds$",full.names=TRUE)); arm<-a[3]; ver<-a[4]
wA<-function(E,cap=8){ m<-colMeans(E); b<-which.min(m); d<-E-E[,b]; k<-colMeans(d)<=apply(d,2,sd)/sqrt(nrow(d)); k[b]<-TRUE; o<-order(m); o<-head(o[k[o]],cap); w<-numeric(ncol(E)); w[o]<-1/length(o); w }
wB<-function(E,cap=NULL){ set.seed(1); R<-rmultinom(1000,nrow(E),rep(1,nrow(E))); w<-tabulate(max.col(-t(crossprod(E,R)),"first"),ncol(E))/1000; w[w<.01]<-0; w/sum(w) }
V<-if(ver=="A") wA else wB
T<-do.call(rbind,lapply(fs,function(f){ z<-readRDS(f); x<-z[[arm]]; b<-sub("\\.rds$","",basename(f)); g<-sub("_\\d+$","",b); d<-mkd(g,as.integer(sub(".*_","",b))); s<-as.data.frame(d$smp); cl<-d$call
 y<-as.numeric(s$y); if(cl$transformation=="arcsin") y<-asin(sqrt(y)); dm<-as.character(s[[cl$domains]]); ea<-paste(dm,s[[cl$sub_domains]]); w<-as.numeric(s[[cl$smp_weights]]); X<-data.matrix(s[all.vars(d$fx[[3]])]); W<-rowsum(w,ea)[,1]; M<-rowsum(cbind(y,X)*w,ea)/W; D<-dm[match(rownames(M),ea)]
 share<-W/ave(W,D,FUN=sum); M<-M-rowsum(M*share,D)[D,]; multi<-ave(W,D,FUN=length)>1; r<-lm.fit(M[multi,-1,drop=FALSE],M[multi,1]); df<-sum(multi)-length(unique(D[multi]))-r$rank; u<-names(x$fold); k2<-tapply(share^2,D,sum)[u]
 E<-x$E[,x$fin,drop=FALSE]; n<-x$n; if(df>5){ s2<-sum(r$residuals^2)/df; v<-s2*k2; t2<-max(0,mean(rowMeans(E)-v)); q<-1/(t2+v) } else { s2<-t2<-NA; q<-n }
 est<-function(h) drop(x$byset%*%V(E*h/mean(h))); tr<-as.numeric(z$truth[rownames(x$byset)]); sp<-rownames(x$byset)%in%z$sampled; o<-V(E*n/mean(n)); p<-V(E*as.numeric(q)/mean(q)); q1<-V(E); e<-sapply(list(size=o,ea=p,equal=q1),function(w) (drop(x$byset%*%w)-tr)*z$unit); rr<-function(i) sqrt(colMeans(e[i,,drop=FALSE]^2)); ra<-rr(TRUE); rs<-rr(sp); ru<-rr(!sp)
 data.frame(g=g,t(ra),smp=rs["ea"]/rs["size"]-1,uns=ru["ea"]/ru["size"]-1,changed=max(abs(o-p))>1e-9,t2=t2,vbar=if(is.na(s2)) NA else mean(v),cn=cor(n,q),row.names=b) })); write.csv(T,"rescore.csv")
sm<-function(x,g){ m<-tapply(x,g,mean); v<-tapply(x,g,function(u) var(u)/length(u)); c(mean(m),sqrt(sum(v))/length(m)) }
for(k in c("ea","equal")){ x<-100*(T[[k]]-T$size)/ave(T$size,T$g); cat(k,"weights against sample size, percent",sprintf("%.2f (%.2f)",sm(x,T$g)[1],sm(x,T$g)[2]),"|",paste(names(tapply(x,T$g,mean)),round(tapply(x,T$g,mean),2)),"| worst sample",round(max(x),1),"\n") }
cat("choice changed in",round(mean(T$changed),2),"| sampled",round(100*sm(T$smp,T$g),2),"| unsampled",round(100*sm(T$uns,T$g),2),"| samples without EA variance",sum(is.na(T$t2)),"\n"); print(aggregate(cbind(t2,vbar,cn,changed)~g,T,mean))
