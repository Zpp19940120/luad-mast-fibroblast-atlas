if (!nzchar(Sys.getenv("LUAD_ROOT"))) stop("Set LUAD_ROOT or use pipeline.py")
source("scripts/公共设置.R",encoding="UTF-8")
de=fread('tables/C_分选PD1高相对中表达全部基因.csv.gz')
orig=fread('tables/C_独立肺癌PD1高表达特征权重.csv')
path=readRDS(file.path(work,'Figure3/response/cache/全通路.rds'))
cy=unique(unlist(path[c('GOBP_CELL_CYCLE','GOBP_DNA_REPLICATION','REACTOME_CELL_CYCLE')],use.names=FALSE))
stopifnot(length(cy)>1500)
alt=de[eligible==TRUE&!gene%in%cy][order(-abs(HI_t),gene)][,head(.SD,50),direction]
alt[,program:="PDnoncycling"];alt[,weight:=direction/.N,direction]
labels=rbind(sg,orig[,.(gene,program,direction,weight)],alt[,.(gene,program,direction,weight)])
stopifnot(!any(labels$gene%in%c('ITGB1','PDCD1','TIGIT','HAVCR2','LAG3','CXCL13','TCF7','TOX','GZMB')))
put(labels,"CD_全部独立特征与方向.csv")
put(data.table(gene=sort(cy)),"C_细胞周期与DNA复制排除表.csv")
association=function(t1){
 result=rbindlist(lapply(c("PDhigh","PDnoncycling"),function(k)rbindlist(lapply(c("CR","RA"),function(x){
   xi=t1[[x]];yi=t1[[k]]
   test=cor.test(xi,yi,method="spearman",exact=FALSE)
   out=data.table(x=x,y=k,n=nrow(t1),rho=unname(test$estimate),p=test$p.value)
   if(nrow(t1)>=15){
    other=if(x=="CR")'RA' else 'CR'
    covars=data.frame(other=rank(t1[[other]]),study=t1$study,group=t1$group)
    covars=covars[,sapply(covars,function(v) length(unique(v))>1),drop=FALSE]
    X=model.matrix(~.,data=covars)
    aa=lm.fit(X,rank(xi))$residuals;bb=lm.fit(X,rank(yi))$residuals
    r=cor(aa,bb);dof=nrow(t1)-qr(X)$rank-1
    out[,partial:=r];out[,pPartial:=2*pt(-abs(r)*sqrt(dof/(1-r^2)),df=dof)]
   }
   out
 }))))
 result[,q:=p.adjust(p,'BH')];result
}
pair_score=function(mat,who){
 sig=score(Elog(mat),labels)
 put(sig,paste0(who,"_每组独立特征读数.csv"))
 coverage=labels[,.(found=sum(gene%in%rownames(mat)),size=.N),.(program,direction)]
 put(coverage,paste0(who,"_特征基因覆盖.csv"))
 sig[,pid:=sub("_.*","",sample)]
 plus=sig[endsWith(sample,'_pos')];minus=sig[endsWith(sample,'_neg')][match(plus$pid,pid)]
 stopifnot(identical(plus$pid,minus$pid),nrow(plus)==nrow(sig)/2)
 ans=plus[,.(pid)]
 for(j in unique(labels$program))set(ans,j=j,value=plus[[j]]-minus[[j]])
 ans
}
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
