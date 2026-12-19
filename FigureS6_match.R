if (!nzchar(Sys.getenv("LUAD_ROOT"))) stop("Set LUAD_ROOT or use pipeline.py")
source("scripts/基础环境.R",encoding="UTF-8")
pat=fread(src(6,"E_H_K_Q_S_全患者.csv"))[,.(pid,study,group,T1original=T1)]
d8=readRDS(file.path(work,"Figure6/cache/CD8.rds"))
stopifnot(identical(d8$h$cell,colnames(d8$x)))
h=d8$h[state=="CD8 GZMB"&umi>=1500 & pid%in%pat[is.finite(T1original),pid],.(cell,pid,umi)]
h[,hit:=as.numeric(d8$x["ITGB1",cell])>0]
nc=h[,.(nt=.N,npos=sum(hit),nneg=sum(!hit)),pid]
match_depth=function(x){
 a=x[hit==TRUE][order(umi,cell)];b=x[hit==FALSE][order(umi,cell)]
 rev=nrow(a)>nrow(b)
 if(rev){temp=a;a=b;b=temp}
 if(!nrow(a))return(NULL)
 rb=log(b$umi);ra=log(a$umi);idx=rep(NA_integer_,nrow(a))
 for(i in seq_len(nrow(a))){
   loss=abs(rb-ra[i]);j=which.min(loss)
   if(loss[j]>log(1.10)+1e-10)next
   idx[i]=j;rb[j]=Inf
 }
 u=a[!is.na(idx)];v=b[na.omit(idx)]
 if(rev){temp=u;u=v;v=temp}
 data.table(high=u$cell,low=v$cell,umiH=u$umi,umiL=v$umi)
}
tm=h[,match_depth(.SD),pid]
nc=merge(nc,tm[,.(pairsT=.N),pid],all.x=T,by='pid')
nc[is.na(pairsT),pairsT:=0L]
nc[,keepT:=nt>=20&pairsT>=5]
tm=tm[pid%in%nc[keepT==TRUE,pid]]
stopifnot(!anyDuplicated(c(tm$high,tm$low)),all(d8$x['ITGB1',tm$high]>0),all(d8$x['ITGB1',tm$low]==0),max(abs(log(tm$umiH/tm$umiL)))<=log(1.10)+1e-9)
pat=merge(pat,nc,by='pid',all.x=T)
tp=agg(d8$x[,tm$high],tm$pid);tn=agg(d8$x[,tm$low],tm$pid)
stopifnot(identical(colnames(tp),colnames(tn)))
tcount=cbind(tp,tn);colnames(tcount)=c(paste0(colnames(tp),"_pos"),paste0(colnames(tn),"_neg"))
put(tm,"A_T1按ITGB1检出匹配.csv.gz")
outmat(tcount,"A_T1原始配对计数.csv.gz")

fixed=fread("inputs/A_冻结基因范围.csv")
sig=fread('tables/A_冻结的人源参考与原始权重.csv')
stopifnot(setequal(fixed$gene,sig$gene),nrow(tm)==9429)
sig[,common:=fixed$common[match(gene,fixed$gene)]]
stopifnot(all(sig[common==TRUE,gene]%in%rownames(tcount)))
sig[common==TRUE,usedWeight:=direction/.N,.(program,direction)]
put(sig,'A_保留特征和覆盖.csv')
