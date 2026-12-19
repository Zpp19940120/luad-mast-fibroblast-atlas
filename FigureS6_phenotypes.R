if (!nzchar(Sys.getenv("LUAD_ROOT"))) stop("Set LUAD_ROOT or use pipeline.py")
source('scripts/03_参考锁定与统计工具.R',encoding='UTF-8')
ri=function(s){f=paste0("计算/",s,".bin");readBin(f,integer(),n=file.size(f)/4,size=4,endian='little')}
m=fread("tables/GSE243013_CD8细胞清单.csv.gz")
g=fread("inputs/GSE243013_genes.csv.gz")$geneSymbol
raw=new("dgCMatrix",i=ri("gene"),x=as.numeric(ri("value")),p=ri("ptr"),Dim=as.integer(c(length(g),nrow(m))),Dimnames=list(g,m$cell))
stopifnot(all(colSums(raw)==m$umi))
m[,ITGB1:=as.numeric(raw["ITGB1",])]
m=m[umi>=1500 & !grepl('MAIT|NK-like',state)]
m[,hit:=state%in%c("CD8T_terminal_Tex_LAYN","CD8T_Tex_CXCL13")]
m[,group:=ifelse(response=="NMPR","NMPR","MPR+")]
results=list();est=list()
for(arm in c("detected","undetected","withinTex")){
 h=switch(arm,detected=m[ITGB1>0],undetected=m[ITGB1==0],withinTex=m[ITGB1>0&hit==TRUE])
 if(arm=="withinTex")h[,hit:=state=="CD8T_terminal_Tex_LAYN"]
 tm=h[,match_depth(.SD),pid][,if(.N>=5).SD,pid]
 stopifnot(!anyDuplicated(c(tm$high,tm$low)),max(abs(log(tm$umiH/tm$umiL)))<=log(1.1)+1e-10)
 put(tm,paste0('E_',arm,'_耗竭状态内匹配.csv.gz'))
 tp=agg(raw[,tm$high],tm$pid);tn=agg(raw[,tm$low],tm$pid)
 stopifnot(identical(colnames(tp),colnames(tn)))
 count=cbind(tp,tn);colnames(count)=c(paste0(colnames(tp),"_pos"),paste0(colnames(tn),"_neg"))
 outmat(count,paste0('E_',arm,'_原始计数.csv.gz'))
 z=pair_score(count,paste0("E_",arm))
 z[,group:=m$group[match(pid,m$pid)]];z[tm[,.(n=.N),pid],on="pid",pairs:=i.n]
 stats=paired(unique(labels$program),list(All=z,NMPR=z[group=="NMPR"],MPRplus=z[group=="MPR+"]))
 stats[,arm:=arm]
 cat(arm,nrow(z),"patients",nrow(tm),"pairs\n")
 print(stats[population=='All'])
 results[[arm]]=stats;est[[arm]]=z
}
both=merge(est$detected,est$undetected,by='pid',suffixes=c("_d","_u"))
for(k in unique(labels$program)) set(both,j=k,value=both[[paste0(k,'_d')]]-both[[paste0(k,'_u')]])
adj=paired(unique(labels$program),list(All=both))
adj[,arm:="Tex_difference_by_ITGB1"]
print(adj)
results[['contrast']]=adj
put(rbindlist(results),"E_表型方向及ITGB1分层差异.csv");put(rbindlist(est,idcol="arm"),"E_分层患者差值汇总.csv")
ext=fread('tables/D_Conventional_外部逐患者估计.csv')
cmp=rbindlist(lapply(c("Tex","terminal","CXCL13","PDhigh","CR","RA","PDnoncycling"),function(k){
 vv=ext[[k]]; data.table(metric=k,nNMPR=sum(ext$group=="NMPR"),nMPRplus=sum(ext$group=="MPR+"),nup=sum(vv>0),median=median(vv),median_nm=median(vv[ext$group=="NMPR"]),median_mp=median(vv[ext$group=="MPR+"]),p=wilcox.test(vv~ext$group,exact=!anyDuplicated(vv))$p.value)
}))
cmp[,q:=p.adjust(p,'BH')]
print(cmp[,.(metric,p)])
put(cmp,"D_外部病理组间直接比较.csv")
x=fread('tables/AC_病理分组直接比较.csv');x[,q:=p.adjust(p,'BH')];put(x,"AC_病理分组直接比较.csv")
