if (!nzchar(Sys.getenv("LUAD_ROOT"))) stop("Set LUAD_ROOT or use pipeline.py")
source('scripts/03_参考锁定与统计工具.R',encoding="UTF-8")
count=fread("tables/A_T1原始配对计数.csv.gz")
mat=as.matrix(count[,-1]);rownames(mat)=count$gene
t=pair_score(mat,"AC")
info=fread("inputs/A_首版患者和刺激特征复核.csv")[keepT==TRUE,.(pid,study,group,pairsT,deltaCR,deltaRA)]
t=merge(info,t,by='pid')
stopifnot(nrow(t)==64,sum(t$pairsT)==9429,max(abs(t$CR-t$deltaCR))<1e-10,max(abs(t$RA-t$deltaRA))<1e-10)
put(t,'AC_患者内独立特征配对差值.csv')
scope=list(All=t,NMPR=t[group=='NMPR'],MPRplus=t[group=='MPR+'])
for(k in unique(t$study))scope[[k]]=t[study==k]
st=paired(unique(labels$program),scope)
put(st,'AC_各状态在主队列的配对差值检验.csv')
print(st[population=='All'])
ass=rbindlist(lapply(names(scope),function(j){o=association(scope[[j]]);o[,population:=j];o}),fill=TRUE)
print(ass[population=='All'])
put(ass,'C_独立分选特征与刺激特征的患者级关联.csv')
cmp=rbindlist(lapply(unique(labels$program),function(j) {
 v=t[[j]];data.table(metric=j,medNMPR=median(v[t$group=="NMPR"]),medMPR=median(v[t$group=="MPR+"]),p=wilcox.test(v~t$group,exact=TRUE)$p.value)
}))
print(cmp);put(cmp,"AC_病理分组直接比较.csv")
