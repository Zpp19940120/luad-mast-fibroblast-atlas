if (!nzchar(Sys.getenv("LUAD_ROOT"))) stop("Set LUAD_ROOT or use pipeline.py")
export3 <- Sys.getenv("FIG3_OUT",file.path(Sys.getenv("LUAD_ROOT"),"analysis/Figure3/response/checks/plots结果"))
for(dir3 in c("单图","scripts","tables")) dir.create(file.path(export3,dir3),recursive=TRUE,showWarnings=FALSE)

if(Sys.getenv("FIG3_PLOT_ONLY")!="1") local({
f2 <- file.path(Sys.getenv("LUAD_ROOT"),"analysis/Figure2")
root <- file.path(Sys.getenv("LUAD_ROOT"),"analysis/Figure3")
atlas <- file.path(Sys.getenv("LUAD_ROOT"),"analysis/Figure1/reconstruction")
scratch <- file.path(Sys.getenv("LUAD_ROOT"),"analysis/shared")
options(SCP_env_init=FALSE,stringsAsFactors=FALSE)
library(Matrix)
library(data.table)
setDTthreads(2)
dir.create(root,recursive=TRUE,showWarnings=FALSE)
dir.create(root, recursive=TRUE, showWarnings=FALSE)
invisible(setwd(root))
for (path in c("cache","tables","checks")) dir.create(path,showWarnings=FALSE)
seed <- 20261218L
set.seed(seed)

families <- c(Mast="Mast cells",Fib="Fibroblasts",T="T cells")
pat <- fread(file.path(atlas,"tables/样本来源及病理分组.csv"))
stopifnot(nrow(pat)==66, sum(pat$n)==516962)
a <- readRDS(file.path(f2,"cache/统计.rds"))
ref <- fread(file.path(f2,"tables/M_各患者分析宽表.csv"))

IFN <- strsplit("IFIT1 IFIT2 IFIT3 IFI6 IFI44L MX1 RSAD2 OAS1 OAS2 IRF7 STAT1"," ")[[1]]
tex <- c("PDCD1","HAVCR2","LAG3","TIGIT","TOX")
cp <- tex[1:4]
fg <- fread(file.path(f2,"tables/M_程序基因.csv"))
sets <- list(
 T=list(Tex=tex,Extended=c("TOX2","CTLA4","ENTPD1"),Memory=c("IL7R","TCF7"),Early=c("FOS","JUN","EGR1","CD69"),IFN=IFN),
 Fib=list(ECM=fg[program=="ECM",gene],TGFB=fg[program=="TGFB",gene],IFN=IFN,Contractile=c("ACTA2","TAGLN","MYL9","TPM2"),Inflammatory=c("IL6","CXCL1","CXCL2","CXCL8","CCL2"),MHCII=c("CD74","HLA-DRA","HLA-DRB1","HLA-DPA1","HLA-DPB1")),
 Mast=list(IFN=IFN))
mark <- list(T=c("CD3D","CD3E","TRAC","CD8A","CD8B","CXCL13","LAYN","LAG3","ITGAE","ISG15","MKI67","ZNF683","CD274","PDCD1LG2","CXCR3","CXCR4","TGFBR2","HAVCR2"),
 Fib=c("DCN","LUM","COL11A1","ISG15","VCAM1","FAP","LRRC15","CXCL9","CXCL10","CXCL11","CD274","PDCD1LG2","LGALS9","CXCL12","TGFB1","NECTIN2","PVR","C7","CCL19","CCL21","CTHRC1"),
 Mast=c("KIT","CPA3","TPSAB1","CTSD","EGR1","REL","ISG15","CXCL9","CXCL10","CXCL11","CD274","PDCD1LG2","LGALS9","TGFB1","IFNG","TNF","IL13","VEGFA","FGF2","AREG","IL4","CCL2"))
all <- list()
profile <- list()
coverage <- list()
for(k in names(sets)){
 cat("Start",k,"\n")
 d <- readRDS(file.path(f2,paste0("cache/",k,"_h.rds")))$d
 d[,state:=a$map[[k]][cl]]
 x <- readRDS(file.path(f2,paste0("cache/",k,"_raw.rds")))$x
 stopifnot(identical(d$cell,colnames(x)))
 genes <- unique(c(unlist(sets[[k]],use.names=FALSE),mark[[k]]))
 coverage[[k]] <- rbindlist(lapply(names(c(sets[[k]],list(single=mark[[k]]))),function(s){
 g <- if(s=="single")mark[[k]] else sets[[k]][[s]]
 data.table(lineage=k,program=s,gene=g,measured=g %in% rownames(x))}))
 print(setdiff(genes,rownames(x)))
 xx <- x[intersect(genes,rownames(x)),,drop=FALSE]
 xx@x <- log1p(xx@x*rep(1e4/d$umi,diff(xx@p)))
 if(k=="Mast"){
 dm <- d[!is.na(state),.(pid,cell,umi,m4=state=="ISG15")]
 dm[,idx:=.GRP,by=.(pid,m4)]
 key <- dm[,.(n=.N,depth=sum(umi)),by=.(idx,pid,m4)][order(idx)]
 pb <- as.matrix(x[,dm$cell]%*%sparseMatrix(i=seq_len(nrow(dm)),j=dm$idx,x=1))
 saveRDS(list(key=key,pb=pb),"cache/Mast_伪批量.rds")
 }
 rm(x);gc()
 keep <- !is.na(d$state)
 if(k=="T")keep <- d$state%in%c("CD8 GZMB","CD8 GZMK") & colSums(xx[c("CD8A","CD8B"),]>0)>=1 & colSums(xx[c("CD3D","CD3E","TRAC"),]>0)>=2
 d <- d[which(keep)]
 xx <- xx[,keep,drop=FALSE]
 profile[[k]] <- rbindlist(lapply(unique(d$state),function(s){
   xx1 <- xx[,d$state==s,drop=FALSE]
   data.table(lineage=k,state=s,gene=rownames(xx1),cells=ncol(xx1),expressing=rowSums(xx1>0),pct=100*rowMeans(xx1>0),avg=rowMeans(xx1))
 }))
 mat <- as.data.table(as.matrix(t(xx)))
 for(nm in names(sets[[k]])){
 gg <- intersect(sets[[k]][[nm]],rownames(xx))
 mat[,(nm):=as.numeric(colMeans(xx[gg,,drop=FALSE]))]
 }
 mat[,depth:=log1p(d$umi)]
 if(k=="T"){
 nc <- colSums(xx[cp,]>0)
 mat[,multi:=100*(nc>=2)]
 mat[,pdplus:=100*(nc>=2&PDCD1>0)]
 mat[,toxm:=100*(nc>=2&TOX>0)]
 mat[,triple:=100*(nc>=3)]
 mat[,t1pct:=100*(d$state=="CD8 GZMB")]
 }
 if(k=="Mast")mat[,pos:=100*(ISG15>0)]
 mat[,pid:=d$pid]
 cat(k,nrow(d),"\n")
 idx <- list(All=seq_len(nrow(d)))
 for(st in unique(d$state))idx[[st]] <- which(d$state==st)
 if(k=="Fib")idx[["nonF3"]] <- which(d$state!="COL11A1")
 if(k=="Mast")idx[["nonM4"]] <- which(d$state!="ISG15")
 all[[k]] <- rbindlist(lapply(names(idx),function(s){
  t <- mat[idx[[s]]]
  w <- t[,lapply(.SD,mean),by=pid]
  w[,ncell:=t[,.N,by=pid]$N]
  w[,subset:=s]
  w[,lineage:=k]
  w}))
 fwrite(all[[k]],paste0("tables/",k,"_患者原始值.csv"))
 rm(xx,mat); gc()
}
fwrite(rbindlist(coverage),"tables/程序及单基因覆盖.csv")
fwrite(rbindlist(profile),"tables/谱系状态表达和检出.csv")
z <- merge(ref,a$rawmat[,.(pid,VCAM1,CFD,C7,CTSD,EGR1,REL)],by="pid")
for(k in names(all))for(s in unique(all[[k]]$subset)){
 tmp <- all[[k]][subset==s & ncell>=20]
 tmp[,c("subset","lineage"):=NULL]
 prefix <- paste0(k,"_",if(s=="All")"" else paste0(gsub(" ","",s),"_"))
 setnames(tmp,names(tmp)[-1],paste0(prefix,names(tmp)[-1]))
 z <- merge(z,tmp,by="pid",all.x=TRUE)
}
for(pr in list(c("Exhaustion","T_Tex"),c("ECM","Fib_ECM"),c("TGFB","Fib_TGFB"),c("Exhaustion_T1","T_CD8GZMB_Tex"),c("Exhaustion_T2","T_CD8GZMK_Tex"))){
 print(pr);stopifnot(isTRUE(all.equal(z[[pr[1]]],z[[pr[2]]],tolerance=1e-7)))
}
z[,tri:=is.finite(ISG15+Exhaustion+COL11A1)]
print(z[tri==TRUE,.N,by=.(group,study)])
saveRDS(z,"cache/患者.rds")
fwrite(z,"tables/患者级整合数据.csv")
})
gc()

if(Sys.getenv("FIG3_PLOT_ONLY")!="1") local({
f2 <- file.path(Sys.getenv("LUAD_ROOT"),"analysis/Figure2")
root <- file.path(Sys.getenv("LUAD_ROOT"),"analysis/Figure3")
atlas <- file.path(Sys.getenv("LUAD_ROOT"),"analysis/Figure1/reconstruction")
scratch <- file.path(Sys.getenv("LUAD_ROOT"),"analysis/shared")
options(SCP_env_init=FALSE,stringsAsFactors=FALSE)
library(Matrix)
library(data.table)
setDTthreads(2)
dir.create(root,recursive=TRUE,showWarnings=FALSE)
dir.create(root, recursive=TRUE, showWarnings=FALSE)
invisible(setwd(root))
for (path in c("cache","tables","checks")) dir.create(path,showWarnings=FALSE)
seed <- 20261218L
set.seed(seed)

families <- c(Mast="Mast cells",Fib="Fibroblasts",T="T cells")
pat <- fread(file.path(atlas,"tables/样本来源及病理分组.csv"))
stopifnot(nrow(pat)==66, sum(pat$n)==516962)
a <- readRDS(file.path(f2,"cache/统计.rds"))
ref <- fread(file.path(f2,"tables/M_各患者分析宽表.csv"))

z <- readRDS("cache/患者.rds")
for(k in c("T","Fib")){
 d <- readRDS(file.path(f2,paste0("cache/",k,"_h.rds")))$d
 d[,state:=a$map[[k]][cl]]
 xx <- readRDS(file.path(f2,paste0("cache/",k,"_genes.rds")))
 if(k=="T"){
  ok <- d$state%in%c("CD8 GZMB","CD8 GZMK") & colSums(xx[c("CD8A","CD8B"),]>0)>=1 & colSums(xx[c("CD3D","CD3E","TRAC"),]>0)>=2
  d[,IFNG:=as.numeric(xx["IFNG",])]
  z <- merge(z,d[ok,.(T_IFNG=if(.N>=20) mean(IFNG) else NA_real_),by=pid],all.x=TRUE,by="pid")
 }else{
  x <- readRDS(file.path(f2,"cache/Fib_raw.rds"))$x
  stopifnot(identical(d$cell,colnames(x)))
  y <- x[c("DCN","LUM","COL1A1","COL1A2","PTPRC","CD3D","LYZ","CD68","EPCAM","PECAM1","CXCL9"),]
  d[,strict:=colSums(y[1:4,]>0)>=2 & colSums(y[5:10,]>0)==0]
  d[,raw:=as.numeric(y["CXCL9",])]
  d[,cx:=log1p(1e4*raw/umi)]
  d <- d[!is.na(state)]
  d[,sid:=match(state,a$st$Fib)]
  fwrite(d[,.(cells=.N,npos=sum(raw>0),pct=100*mean(raw>0),avg=mean(cx)),by=.(pid,group,state,strict)],"tables/CXCL9_身份复核.csv")
  u <- d[,.(cxpos=100*mean(raw>0),pbCX=log1p(1e6*sum(raw)/sum(umi)),clean_n=sum(strict),cleanCX=if(sum(strict)>=20)mean(cx[strict]) else NA_real_,non4CX=if(sum(sid!=4)>=20)mean(cx[sid!=4]) else NA_real_),by=pid]
  z <- merge(z,u,by="pid",all.x=TRUE)
  z[!is.finite(Fib_ncell),c("cxpos","pbCX"):=NA_real_]
  paired <- d[,.(n=.N,avg=mean(cx),pct=100*mean(raw>0),npos=sum(raw>0)),by=.(pid,group,state)]
  fwrite(paired,"tables/CXCL9_分状态.csv")
  pair <- d[,.(f4=sum(sid==4),other=sum(sid!=4),a=mean(cx[sid==4]),b=mean(cx[sid!=4]),pct4=100*mean(raw[sid==4]>0),pctOther=100*mean(raw[sid!=4]>0)),by=.(pid,group)]
  pair[,included:=f4>=20 & other>=20]
  fwrite(pair,"tables/CXCL9_配对.csv")
  print(pair[included==TRUE,.(n=.N,nplus=sum(a>b),medA=median(a),medB=median(b),P=wilcox.test(a,b,paired=TRUE,exact=FALSE)$p.value),by=group])
  print(d[,.(cells=.N,cx=sum(raw>0)),by=.(state,strict)])
 }
}
saveRDS(z,"cache/复核.rds")
fwrite(z,"tables/患者级整合数据.csv")
p <- readRDS("cache/Mast_伪批量.rds")
w <- p$key
out <- list()
for(threshold in c(5,3)){
 ids <- intersect(w[m4==TRUE&n>=threshold,pid],w[m4==FALSE&n>=20,pid])
 j <- w[m4==TRUE][match(ids,pid),idx]
 h <- w[m4==FALSE][match(ids,pid),idx]
 stopifnot(all(w$pid[j]==w$pid[h]))
 sums <- rowSums(p$pb[,c(j,h)])
 take <- sums>=10 & rowSums(p$pb[,j]+p$pb[,h]>0)>=ceiling(length(j)/2)
 m <- log2(1+sweep(p$pb[take,],2,w$depth,"/")*1e6)
 diff <- m[,j]-m[,h]
 ps <- apply(diff,1,function(b) if(all(b==0))1 else wilcox.test(b,exact=FALSE)$p.value)
 tt <- data.table(gene=rownames(m),minM4=threshold,n=length(j),avgDelta=rowMeans(diff),medianDelta=apply(diff,1,median),up=rowSums(diff>0),p=ps,q=p.adjust(ps,"BH"))
 setorder(tt,q,-avgDelta)
 out[[as.character(threshold)]] <- tt
 if(threshold==5){
  print(tt[gene %in% c("ISG15","IFI6","IFIT3","MX1","STAT1","LGALS9","PDCD1LG2","CD274","TGFB1")])
  fwrite(data.table(pid=ids,n_M4=w$n[j],n_other=w$n[h],t(diff[c("ISG15","IFI6","IFIT3","MX1","STAT1","LGALS9","PDCD1LG2","CD274","TGFB1"),])),"tables/M4_配对差值.csv")
 }
}
fwrite(rbindlist(out),"tables/M4_配对全基因排序.csv.gz")
})
gc()

if(Sys.getenv("FIG3_PLOT_ONLY")!="1") local({
f2 <- file.path(Sys.getenv("LUAD_ROOT"),"analysis/Figure2")
root <- file.path(Sys.getenv("LUAD_ROOT"),"analysis/Figure3")
atlas <- file.path(Sys.getenv("LUAD_ROOT"),"analysis/Figure1/reconstruction")
scratch <- file.path(Sys.getenv("LUAD_ROOT"),"analysis/shared")
options(SCP_env_init=FALSE,stringsAsFactors=FALSE)
library(Matrix)
library(data.table)
setDTthreads(2)
dir.create(root,recursive=TRUE,showWarnings=FALSE)
dir.create(root, recursive=TRUE, showWarnings=FALSE)
invisible(setwd(root))
for (path in c("cache","tables","checks")) dir.create(path,showWarnings=FALSE)
seed <- 20261218L
set.seed(seed)

families <- c(Mast="Mast cells",Fib="Fibroblasts",T="T cells")
pat <- fread(file.path(atlas,"tables/样本来源及病理分组.csv"))
stopifnot(nrow(pat)==66, sum(pat$n)==516962)
a <- readRDS(file.path(f2,"cache/统计.rds"))
ref <- fread(file.path(f2,"tables/M_各患者分析宽表.csv"))

z <- readRDS("cache/复核.rds")
cd <- c("T_PDCD1","T_HAVCR2","T_LAG3","T_TIGIT","T_TOX","T_ENTPD1","T_CTLA4","T_TOX2","T_CXCL13","T_LAYN","T_Extended","T_Early","T_Memory","T_IFN","T_IFNG","T_multi","T_pdplus","T_toxm","T_triple","T_t1pct")
fs <- c("CFD","C7","COL11A1","VCAM1","ECM","TGFB","Fib_Contractile","Fib_Inflammatory","Fib_MHCII","Fib_IFN")
lig <- paste0("Fib_",c("CXCL9","CXCL10","CXCL11","CXCL12","TGFB1","LGALS9","CD274","PDCD1LG2","PVR","NECTIN2","CCL19","CCL21"))
plan <- rbindlist(list(
 data.table(fam="CD8",x="ISG15",y=cd),
 data.table(fam="Mast",x=c("ISG15","Mast_pos","Mast_IFN","Mast_nonM4_IFN","CTSD","EGR1","REL"),y="Exhaustion"),
 cbind(fam="Fib",CJ(x=c("ISG15","Exhaustion"),y=fs)),
 cbind(fam="signal",CJ(x=c("ISG15","Exhaustion"),y=lig)),
 cbind(fam="check",CJ(x=c("ISG15","Exhaustion"),y=c("cleanCX","non4CX","pbCX","cxpos","Fib_VCAM1_CXCL9","Fib_ncell","T_IFN","Fib_nonF3_IFN","T_CXCR3"))),
 cbind(fam="context",CJ(x=c("Fib_CXCL9","Fib_IFN"),y=c("T_IFNG","T_IFN","T_Memory","T_toxm","T_CXCR3","T_Extended","T_Early","Fib_ncell","VCAM1")))))
B <- 5000L
boot <- list()
rr <- list()
for(i in seq_len(nrow(plan))){
 u <- plan$x[i];v <- plan$y[i];f <- plan$fam[i]
 sub <- z[if(f %in% c("Mast","CD8"))is.finite(ISG15+Exhaustion) else tri==TRUE]
 sub <- sub[is.finite(get(u)+get(v))]
 for(g in c("MPR+","NMPR")){
  h <- sub[group==g];N <- nrow(h);x <- h[[u]];y <- h[[v]]
  r <- p <- lo <- hi <- NA_real_
  if(N>=5 & length(unique(x))>1 & length(unique(y))>1){
   t <- cor.test(x,y,method="spearman",exact=FALSE)
   r <- unname(t$estimate);p <- t$p.value
   if(f %in% c("Mast","CD8","check") || v %in% c("Fib_CXCL9","Fib_IFN","ECM","COL11A1")){
    if(is.null(boot[[as.character(N)]]))boot[[as.character(N)]] <- matrix(sample.int(N,B*N,replace=TRUE),N,B)
    ids <- boot[[as.character(N)]]
    rb <- suppressWarnings(vapply(seq_len(B),function(j)cor(x[ids[,j]],y[ids[,j]],method="spearman"),numeric(1)))
    ci <- quantile(rb,c(.025,.975),na.rm=TRUE);lo <- ci[1];hi <- ci[2]
   }
  }
  rr[[length(rr)+1]] <- data.table(fam=f,x=u,y=v,group=g,n=N,rho=r,lo=lo,hi=hi,p=p)
 }
}
eff <- rbindlist(rr)
eff[,q:=p.adjust(p,"BH"),by=.(group,fam)]
fwrite(eff,"tables/全部关联和区间.csv")
print(eff[group=="NMPR" & (y %in% c("Fib_IFN","Fib_CXCL9","T_toxm","T_Extended","T_Memory","cleanCX","non4CX")|fam=="Mast"),.(fam,x,y,n,rho,p,q)])
})
gc()

if(Sys.getenv("FIG3_PLOT_ONLY")!="1") local({
f2 <- file.path(Sys.getenv("LUAD_ROOT"),"analysis/Figure2")
root <- file.path(Sys.getenv("LUAD_ROOT"),"analysis/Figure3")
atlas <- file.path(Sys.getenv("LUAD_ROOT"),"analysis/Figure1/reconstruction")
scratch <- file.path(Sys.getenv("LUAD_ROOT"),"analysis/shared")
options(SCP_env_init=FALSE,stringsAsFactors=FALSE)
library(Matrix)
library(data.table)
setDTthreads(2)
dir.create(root,recursive=TRUE,showWarnings=FALSE)
dir.create(root, recursive=TRUE, showWarnings=FALSE)
invisible(setwd(root))
for (path in c("cache","tables","checks")) dir.create(path,showWarnings=FALSE)
seed <- 20261218L
set.seed(seed)

families <- c(Mast="Mast cells",Fib="Fibroblasts",T="T cells")
pat <- fread(file.path(atlas,"tables/样本来源及病理分组.csv"))
stopifnot(nrow(pat)==66, sum(pat$n)==516962)
a <- readRDS(file.path(f2,"cache/统计.rds"))
ref <- fread(file.path(f2,"tables/M_各患者分析宽表.csv"))

z <- readRDS("cache/复核.rds")
rr <- fread("tables/全部关联和区间.csv")

p <- unique(rr[fam%in%c("CD8","Fib","signal"),.(fam,x,y)])
res <- list()
for(nm in c("Exhaustion","T_toxm","T_Extended","T_IFN","T_Memory","VCAM1","COL11A1","ECM","Fib_IFN","Fib_CXCL9")){
 h <- if(nm%in%c("VCAM1","COL11A1","ECM","Fib_IFN","Fib_CXCL9"))z[tri==TRUE] else z[is.finite(ISG15+Exhaustion)]
 a1 <- h[group=="NMPR"][[nm]];a2 <- h[group=="MPR+"][[nm]]
 res[[nm]] <- data.table(measure=nm,n1=length(a1),n2=length(a2),NMPR=median(a1),MPRplus=median(a2),p=wilcox.test(a1,a2,exact=FALSE)$p.value)
}
gr <- rbindlist(res);gr[,q:=p.adjust(p,"BH")]
print(gr,digits=3)
fwrite(gr,"tables/指标组间比较.csv")
B <- 30000L
wide <- list()
for(ty in c("CD8","tri")){
 sc <- if(ty=="CD8")p[fam=="CD8"] else p[fam!="CD8"]
 d <- if(ty=="CD8")z[is.finite(ISG15+Exhaustion)] else z[tri==TRUE]
 nm <- d$group=="NMPR";ii <- split(seq_len(nrow(d)),d$batch)
 perm <- cbind(nm,replicate(B,{m <- nm;for(idx in ii)m[idx] <- nm[idx][sample.int(length(idx))];m}))
 marker <- unique(c(sc$x,sc$y));stopifnot(all(is.finite(as.matrix(d[,..marker]))))
 R <- lapply(marker,function(m)sign(outer(d[[m]],d[[m]],"-")))
 names(R) <- marker
 ans <- matrix(NA_real_,nrow(sc),B+1)
 for(first in seq(1,B+1,by=1000)){
  ids <- first:min(B+1,first+999)
  for(side in c(1,-1)){
   sel <- if(side==1)perm[,ids,drop=FALSE]*1 else 1-perm[,ids,drop=FALSE]
   mat <- lapply(R,function(A){
    s <- (A%*%sel)*sel
    sweep(s,2,sqrt(colSums(s*s)),"/")
   })
   for(i in seq_len(nrow(sc))){
    r <- colSums(mat[[sc$x[i]]]*mat[[sc$y[i]]])
    ans[i,ids] <- if(side==1)r else ans[i,ids]-r
   }
  }
 }
 permuted <- ans[,-1,drop=FALSE]
 sc[,delta:=ans[,1]]
 sc[,valid:=rowSums(is.finite(permuted))]
 sc[,p:=(rowSums(abs(permuted)>=abs(delta)-1e-12,na.rm=TRUE)+1)/(valid+1)]
 wide[[ty]] <- sc
}
wide <- rbindlist(wide)
wide[,q64:=p.adjust(p,"BH")]
print(wide[order(p)][1:8])
cc <- merge(dcast(rr[fam%in%c("CD8","Fib","signal")],fam+x+y~group,value.var="rho"),wide,by=c("fam","x","y"))
stopifnot(nrow(cc)==64,max(abs(cc$NMPR-cc[["MPR+"]]-cc$delta))<1e-10)
fwrite(wide,"tables/全部64项组间关联差异.csv")
})
gc()

if(Sys.getenv("FIG3_PLOT_ONLY")!="1") local({
root <- Sys.getenv("F3_REV",file.path(Sys.getenv("LUAD_ROOT"),"analysis/Figure3/response"))
dir.create(root, recursive=TRUE, showWarnings=FALSE)
invisible(setwd(root))
f3 <- dirname(root); f2 <- file.path(dirname(f3),"Figure2")
options(SCP_env_init=FALSE,stringsAsFactors=FALSE,width=145)
library(Matrix)
library(data.table)
setDTthreads(3)
seed <- 20261220L
set.seed(seed)
z <- readRDS(file.path(f3,"cache/复核.rds"))
d <- z[is.finite(ISG15)&is.finite(COL11A1)]
stopifnot(nrow(d)==47,!anyDuplicated(d$pid))
lrfile <- "../networks/网络/lr_network_human_21122021.rds"
ltfile <- "../networks/网络/ligand_target_matrix_nsga2r_final.rds"
at <- readRDS(file.path(f2,"cache/统计.rds"))
pop <- list()
for(k in c("Mast","Fib")){
 h <- readRDS(file.path(f2,paste0("cache/",k,"_h.rds")))$d
 h[,state:=at$map[[k]][cl]]
 x <- readRDS(file.path(f2,paste0("cache/",k,"_raw.rds")))$x
 stopifnot(identical(h$cell,colnames(x)),!anyDuplicated(rownames(x)))
 keep <- !is.na(h$state)&h$pid%in%d$pid
 x <- x[,keep,drop=FALSE];h <- h[keep]
 if(k=='Fib')counts <- x
 x@x <- log1p(x@x*rep(1e4/h$umi,diff(x@p)))
 Y <- x;Y@x[] <- 1
 ind <- match(h$pid,d$pid)
 groups <- if(k=="Mast")list(M4=h$state=="ISG15",Mrest=h$state!="ISG15") else list(F3=h$state=="COL11A1",Frest=h$state!="COL11A1")
 for(nm in names(groups)){
  j <- which(groups[[nm]])
  des <- sparseMatrix(i=j,j=ind[j],x=1,dims=c(nrow(h),nrow(d)),dimnames=list(NULL,d$pid))
  cnt <- as.numeric(colSums(des))
  norm <- des%*%Diagonal(x=1/pmax(cnt,1))
  m <- as.matrix(x%*%norm);det <- as.matrix(Y%*%des)
  colnames(m) <- d$pid;m[,cnt==0] <- NA_real_
  pop[[nm]] <- list(n=cnt,m=m,det=det,pct=rowSums(det)/sum(cnt),np=rowSums(det>0),depth=as.numeric(crossprod(norm,h$umi)))
  if(nm=="F3")pb <- as.matrix(counts%*%des)
  if(nm=="F3")saveRDS(list(Y=Y[,j],id=ind[j],pid=h$pid[j]),"cache/F3单细胞.rds",compress=FALSE)
  cat(nm,sum(cnt),sum(cnt>=3),sum(cnt>=20),"\n")
 }
}
stopifnot(max(abs(d$ISG15-100*pop$M4$n/(pop$M4$n+pop$Mrest$n)))<1e-6,max(abs(d$COL11A1-100*pop$F3$n/(pop$F3$n+pop$Frest$n)))<1e-6)

d <- d[,.(pid,study,group,ISG15,COL11A1)]
d[,":="(M4n=pop$M4$n,Mrest=pop$Mrest$n,F3n=pop$F3$n,Frest=pop$Frest$n,F3depth=pop$F3$depth)]
saveRDS(list(d=d,pop=pop,pb=pb),"cache/独立计数.rds",compress=FALSE)
fwrite(d,"tables/G_可评估患者.csv")
fitresp <- function(j,depth=FALSE){
 a <- d[j]; y <- edgeR::DGEList(counts=pb[,j])
 xx <- as.numeric(scale(rank(a$ISG15)))
 design <- if(uniqueN(a$study)>1)model.matrix(~study+xx,a) else model.matrix(~xx,a)
 if(depth)design <- cbind(design,logDepth=log(a$F3depth))
 keep <- rowSums(edgeR::cpm(y)>=1)>=ceiling(nrow(a)*.3)&rowSums(y$counts)>=15
 y <- edgeR::calcNormFactors(y[keep,,keep.lib.sizes=FALSE])
 vo <- limma::voom(y,design,plot=FALSE)
 fit <- limma::eBayes(limma::lmFit(vo,design),robust=TRUE)
 tab <- as.data.table(limma::topTable(fit,coef="xx",number=Inf,sort.by="none"),keep.rownames="gene")
 setorder(tab,-t,gene)
 tab[,":="(gene_rank=.I,top=.I<=ceiling(.N*.05)&t>0)]
 list(tab=tab,E=vo$E,n=nrow(a),ids=a$pid)
}
ix <- d$group=="NMPR"&d$F3n>=20
stopifnot(sum(ix)==17,identical(colnames(pb),d$pid))
fits <- list(main=fitresp(ix),depth=fitresp(ix,TRUE),lower=fitresp(d$group=="NMPR"&d$F3n>=10),internal=fitresp(ix&d$study=="In-house"),public=fitresp(ix&d$study=="GSE241934"),MPRplus=fitresp(d$group=="MPR+"&d$F3n>=20))
saveRDS(fits,"cache/全基因模型.rds")
fwrite(rbindlist(lapply(names(fits),function(i)cbind(model=i,n=fits[[i]]$n,fits[[i]]$tab))),"tables/G_全基因排名与敏感性.csv.gz")
fwrite(fits$main$tab,"tables/G_NMPR全基因逐项统计.csv")
print(fits$main$tab[,.(total=.N,nominal=sum(P.Value<.05),adj=sum(adj.P.Val<.05),n_top=sum(top))])
print(head(fits$main$tab,10))
})
gc()

if(Sys.getenv("FIG3_PLOT_ONLY")!="1") local({
root <- Sys.getenv("F3_REV",file.path(Sys.getenv("LUAD_ROOT"),"analysis/Figure3/response"))
dir.create(root, recursive=TRUE, showWarnings=FALSE)
invisible(setwd(root))
f3 <- dirname(root); f2 <- file.path(dirname(f3),"Figure2")
options(SCP_env_init=FALSE,stringsAsFactors=FALSE,width=145)
library(Matrix)
library(data.table)
setDTthreads(3)
seed <- 20261220L
set.seed(seed)
z <- readRDS(file.path(f3,"cache/复核.rds"))
d <- z[is.finite(ISG15)&is.finite(COL11A1)]
stopifnot(nrow(d)==47,!anyDuplicated(d$pid))
lrfile <- "../networks/网络/lr_network_human_21122021.rds"
ltfile <- "../networks/网络/ligand_target_matrix_nsga2r_final.rds"
at <- readRDS(file.path(f2,"cache/统计.rds"))
gg <- as.data.table(msigdbr::msigdbr(species="Homo sapiens",category="C5",subcategory="GO:BP"))[,.(gs_name,gene_symbol)]
rr <- as.data.table(msigdbr::msigdbr(species="Homo sapiens",category="C2",subcategory="CP:REACTOME"))[,.(gs_name,gene_symbol)]
p <- unique(rbind(gg,rr))
sets <- split(p$gene_symbol,p$gs_name)
saveRDS(sets,"cache/全通路.rds")
print(grep("(^GOBP_EXTRACELLULAR_MATRIX_ORGANIZATION|^REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION|COLLAGEN_FIBRIL_ORGANIZATION)",names(sets),value=T))
fit <- readRDS("cache/全基因模型.rds")$main
r <- setNames(fit$tab$t,fit$tab$gene)
en <- fgsea::fgseaMultilevel(pathways=sets,stats=r,minSize=15,maxSize=500,nPermSimple=3000,eps=1e-9,nproc=1)
setorder(en,pval,pathway)
saveRDS(en,"cache/富集.rds")
fwrite(en,"tables/H_全通路富集.csv",sep2=c("","|",""))
print(head(en[,.(pathway,NES,pval,padj)],8))
print(en[grepl("EXTRACELLULAR_MATRIX_ORGANIZATION|COLLAGEN_FIBRIL_ORGANIZATION|COLLAGEN_FORMATION|DEGRADATION_OF_THE_EXTRACELLULAR_MATRIX",pathway),.(pathway,NES,pval,padj,size)])
})
gc()

if(Sys.getenv("FIG3_PLOT_ONLY")!="1") local({
root <- Sys.getenv("F3_REV",file.path(Sys.getenv("LUAD_ROOT"),"analysis/Figure3/response"))
dir.create(root, recursive=TRUE, showWarnings=FALSE)
invisible(setwd(root))
f3 <- dirname(root); f2 <- file.path(dirname(f3),"Figure2")
options(SCP_env_init=FALSE,stringsAsFactors=FALSE,width=145)
library(Matrix)
library(data.table)
setDTthreads(3)
seed <- 20261220L
set.seed(seed)
z <- readRDS(file.path(f3,"cache/复核.rds"))
d <- z[is.finite(ISG15)&is.finite(COL11A1)]
stopifnot(nrow(d)==47,!anyDuplicated(d$pid))
lrfile <- "../networks/网络/lr_network_human_21122021.rds"
ltfile <- "../networks/网络/ligand_target_matrix_nsga2r_final.rds"
at <- readRDS(file.path(f2,"cache/统计.rds"))
v <- readRDS("cache/独立计数.rds");d <- v$d;pop <- v$pop;a <- pop$M4;b <- pop$F3
fits <- readRDS("cache/全基因模型.rds"); fit <- fits$main
sets <- readRDS("cache/全通路.rds");en <- readRDS("cache/富集.rds")
ix <- which(d$pid%in%fit$ids);stopifnot(identical(d$pid[ix],colnames(fit$E)),length(ix)==17)
ec <- sets$REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION
resp <- fit$tab[top==TRUE,gene]
ecresp <- intersect(resp,ec)
lr <- unique(as.data.table(readRDS(lrfile))[,.(L=from,R=to)])
lt <- readRDS(ltfile)
bg <- intersect(fit$tab$gene,rownames(lt))
lp <- rowSums(a$det[,ix])/sum(a$n[ix]);rp <- rowSums(b$det[,ix])/sum(b$n[ix])
lr[,":="(ld=lp[L],rd=rp[R])]
lr[,meas:=is.finite(ld+rd)]
lr[meas==TRUE,joint:=rowSums(a$det[L,ix,drop=FALSE]>0&b$det[R,ix,drop=FALSE]>0)]
lr[,eligible:=meas&ld>=.01&rd>=.01&joint>=5&L%in%colnames(lt)]
cand <- sort(unique(lr[eligible==TRUE,L]))
cat("Inputs",length(bg),length(resp),length(ecresp),length(intersect(resp,bg)),length(intersect(ecresp,bg)),length(cand),"\n")
act <- data.table(L=cand)
gs <- list(all=resp,ecm=ecresp)
for(nm in names(gs)){
 gene <- intersect(bg,gs[[nm]])
 u <- as.data.table(nichenetr::predict_ligand_activities(geneset=gene,background_expressed_genes=bg,ligand_target_matrix=lt,potential_ligands=cand))
 setnames(u,"test_ligand","L");setorder(u,-aupr_corrected,L);u[,priority:=.I]
 setnames(u,names(u)[-1],paste0(nm,"_",names(u)[-1]));act <- merge(act,u,by="L")
}
data("CellChatDB.human",package="CellChat")
db <- as.data.table(CellChatDB.human$interaction)
lr[,":="(exact=paste(L,R)%in%paste(db$ligand,db$receptor),secreted=paste(L,R)%in%db[annotation=="Secreted Signaling",paste(ligand,receptor)])]
yy <- readRDS("cache/F3单细胞.rds")
mk <- c("DCN","LUM","COL1A1","COL1A2","PTPRC","CD3D","LYZ","CD68","EPCAM","PECAM1","CD3E","TRAC","CD8A","CD8B","NKG7","GNLY","GZMA","GZMB")
good <- colSums(yy$Y[mk[1:4],])>=2&colSums(yy$Y[mk[-(1:4)],])==0
mat <- as.matrix(yy$Y[unique(c(lr[eligible==TRUE,R],ecresp)),])>0
lr[eligible==TRUE,filtered:=vapply(seq_len(.N),function(i)length(intersect(unique(yy$id[good&mat[R[i],]]),ix[a$det[L[i],ix]>0])),integer(1))]
tk <- rbindlist(lapply(cand,function(g){
 h <- data.table(gene=bg,w=lt[bg,g]);setorder(h,-w,gene)
 h[,":="(rank=.I,L=g,response=gene%in%resp,ecm=gene%in%ecresp)]
 h[rank<=200|response]
}))
fwrite(tk,"tables/配体至F3全响应靶点权重.csv.gz")
act <- merge(act,tk[,.(all100=sum(rank<=100&response),n100=sum(rank<=100&ecm),n200=sum(rank<=200&ecm),best=min(rank[ecm]),targets=paste(gene[rank<=100&ecm],collapse="|")),by=L],by="L")
j <- ix[a$n[ix]>=3]; jj <- j[pop$Mrest$n[j]>=20]
delta <- a$m[cand,jj,drop=FALSE]-pop$Mrest$m[cand,jj,drop=FALSE]
act[,":="(nM4=length(j),npaired=length(jj),delta=rowMeans(delta),wins=rowSums(delta>0),losses=rowSums(delta<0),p=apply(delta,1,function(z)if(all(z==0))1 else wilcox.test(z,exact=FALSE)$p.value))]
act[,q:=p.adjust(p,"BH")]
act[,prefer:=delta>0&wins>losses]
act <- merge(act,lr[eligible==TRUE,.(nLR=.N,nfiltered=sum(filtered>=5),db=sum(exact&filtered>=5),sec=sum(secreted&filtered>=5)),by=L],by="L")
act[,consensus:=(all_priority+ecm_priority)/2]
setorder(act,consensus,ecm_priority,L)
act[,order_id:=.I]
fwrite(act,"tables/K_全部配体双排序.csv")
fwrite(lr,"tables/J_全部受体配体检出.csv")
print(lr[eligible==TRUE,.(pairs=.N,L=uniqueN(L),strict=sum(filtered>=5),db=sum(exact&filtered>=5),sec=sum(secreted&filtered>=5))])
print(act[n100>=1&sec>0,.(L,all_priority,ecm_priority,n100,targets,delta,prefer)][1:min(.N,16)])
print(act[n100>0&prefer==TRUE,.(L,db,sec,all_priority,ecm_priority,targets)][1:min(.N,9)])
saveRDS(list(lr=lr,tk=tk,act=act,bg=bg,ecresp=ecresp),"cache/反推.rds")
})
gc()

if(Sys.getenv("FIG3_PLOT_ONLY")!="1") local({
root <- Sys.getenv("F3_REV",file.path(Sys.getenv("LUAD_ROOT"),"analysis/Figure3/response"))
dir.create(root, recursive=TRUE, showWarnings=FALSE)
invisible(setwd(root))
f3 <- dirname(root); f2 <- file.path(dirname(f3),"Figure2")
options(SCP_env_init=FALSE,stringsAsFactors=FALSE,width=145)
library(Matrix)
library(data.table)
setDTthreads(3)
seed <- 20261220L
set.seed(seed)
z <- readRDS(file.path(f3,"cache/复核.rds"))
d <- z[is.finite(ISG15)&is.finite(COL11A1)]
stopifnot(nrow(d)==47,!anyDuplicated(d$pid))
lrfile <- "../networks/网络/lr_network_human_21122021.rds"
ltfile <- "../networks/网络/ligand_target_matrix_nsga2r_final.rds"
at <- readRDS(file.path(f2,"cache/统计.rds"))
v <- readRDS("cache/独立计数.rds");d <- v$d;pop <- v$pop;a <- pop$M4;b <- pop$F3
fits <- readRDS("cache/全基因模型.rds"); fit <- fits$main
sets <- readRDS("cache/全通路.rds");en <- readRDS("cache/富集.rds")
ix <- which(d$pid%in%fit$ids);stopifnot(identical(d$pid[ix],colnames(fit$E)),length(ix)==17)
ec <- sets$REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION
resp <- fit$tab[top==TRUE,gene]
ecresp <- intersect(resp,ec)
net <- readRDS("cache/反推.rds"); act <- net$act;lr <- net$lr;tk <- net$tk
data("CellChatDB.human",package="CellChat")
db <- as.data.table(CellChatDB.human$interaction);cx <- CellChatDB.human$complex
recs <- unique(db[annotation=="Secreted Signaling" & ligand%in%act$L,.(L=ligand,label=receptor)])
subunits <- function(s)if(s%in%rownames(cx))setdiff(as.character(unlist(cx[s,])),c("",NA)) else s
yy <- readRDS("cache/F3单细胞.rds")
mk <- c("DCN","LUM","COL1A1","COL1A2","PTPRC","CD3D","LYZ","CD68","EPCAM","PECAM1","CD3E","TRAC","CD8A","CD8B","NKG7","GNLY","GZMA","GZMB")
good <- colSums(yy$Y[mk[1:4],])>=2&colSums(yy$Y[mk[-(1:4)],])==0
mat <- as.matrix(yy$Y[unique(c(lr[eligible==TRUE,R],ecresp)),])>0

dd <- list();colocs <- list()
for(ii in seq_len(nrow(recs))){
 li <- recs$L[ii];rr <- subunits(recs$label[ii])
 supported <- all(rr%in%lr[L==li&eligible==TRUE,R])
 cc <- rep(FALSE,ncol(mat))
 if(supported)cc <- colSums(mat[rr,,drop=FALSE])==length(rr)
 la <- ix[a$det[li,ix]>0]
 c1 <- cc & yy$id%in%ix
 co <- c1 & good & yy$id%in%la
 nj <- uniqueN(yy$id[co])
 dd[[ii]] <- data.table(L=li,label=recs$label[ii],R=paste(rr,collapse="+"),supported=supported,nsub=length(rr),n=sum(c1),pct=100*sum(c1)/sum(b$n[ix]),strict_pairs=nj,keep=supported&nj>=5)
 if(supported){
  for(gt in ecresp)colocs[[length(colocs)+1]] <- data.table(L=li,R=paste(rr,collapse="+"),gene=gt,nco=uniqueN(yy$id[co&mat[gt,]]))
 }
}
dball <- unique(rbindlist(dd),by=c("L","R"))
fwrite(dball,"tables/K_所有分泌信号受体复合体.csv")
valid <- dball[keep==TRUE]
co <- unique(rbindlist(colocs))
tot <- merge(merge(valid,tk[ecm==TRUE],by="L",allow.cartesian=TRUE),co,by=c("L","R","gene"))
tot <- merge(tot,act[,.(L,all_priority,ecm_priority,consensus)],by="L")
setorder(tot,consensus,-strict_pairs,rank)
tot[,":="(top100=rank<=100,strict=rank<=100&nco>=5)]
fwrite(tot,"tables/L_全部分泌配体受体和靶点.csv")
print(tot[top100==TRUE,.(L,R,gene,rank,pct,strict_pairs,nco)])
saveRDS(list(valid=valid,tot=tot),"cache/受体共检.rds")
})
gc()

if(Sys.getenv("FIG3_PLOT_ONLY")!="1") local({
root <- Sys.getenv("F3_REV",file.path(Sys.getenv("LUAD_ROOT"),"analysis/Figure3/response"))
dir.create(root, recursive=TRUE, showWarnings=FALSE)
invisible(setwd(root))
f3 <- dirname(root); f2 <- file.path(dirname(f3),"Figure2")
options(SCP_env_init=FALSE,stringsAsFactors=FALSE,width=145)
library(Matrix)
library(data.table)
setDTthreads(3)
seed <- 20261220L
set.seed(seed)
z <- readRDS(file.path(f3,"cache/复核.rds"))
d <- z[is.finite(ISG15)&is.finite(COL11A1)]
stopifnot(nrow(d)==47,!anyDuplicated(d$pid))
lrfile <- "../networks/网络/lr_network_human_21122021.rds"
ltfile <- "../networks/网络/ligand_target_matrix_nsga2r_final.rds"
at <- readRDS(file.path(f2,"cache/统计.rds"))
v <- readRDS("cache/独立计数.rds");d <- v$d;pop <- v$pop;a <- pop$M4;b <- pop$F3
fits <- readRDS("cache/全基因模型.rds"); fit <- fits$main
sets <- readRDS("cache/全通路.rds");en <- readRDS("cache/富集.rds")
ix <- which(d$pid%in%fit$ids);stopifnot(identical(d$pid[ix],colnames(fit$E)),length(ix)==17)
ec <- sets$REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION
resp <- fit$tab[top==TRUE,gene]
ecresp <- intersect(resp,ec)
stroot <- file.path(Sys.getenv("LUAD_ROOT"),"inputs","spatial")
sp <- fread(file.path(stroot,"sections.csv"),colClasses="character")
stopifnot(all(c("pid","letter","pathology","imaging") %in% names(sp)),nrow(sp)==4L,
          all(grepl("^ST-[0-9]+$",sp$pid)),!anyDuplicated(sp$pid),
          all(sp$pathology %in% c("MPR","NMPR")))
sp[,project:=pid]

sets <- list(F3=ecresp[1],ECM=ecresp,Epi=c("EPCAM","KRT8","KRT19","KRT7"),CD8="CD8A",Tcell=c("CD3D","CD3E","TRAC"),Fib=c("DCN","LUM","COL1A1","COL1A2"))
fwrite(rbindlist(lapply(names(sets),function(i)data.table(set=i,gene=sets[[i]]))),"tables/空间_评分基因.csv")
sp <- sp[order(pid)]
spot <- list()
for(i in 1:4){
 path <- file.path(stroot,sp$project[i],"filtered_feature_bc_matrix.h5")
 stopifnot(length(path)==1)
 H <- function(n)rhdf5::h5read(path,paste0("/matrix/",n))
 X <- sparseMatrix(i=as.integer(H("indices"))+1,p=as.integer(H("indptr")),x=as.numeric(H("data")),dims=as.integer(H("shape")),dimnames=list(as.vector(H("features/name")),as.vector(H("barcodes"))))
 b <- fread(file.path(dirname(path),"spatial/tissue_positions.csv"))[match(colnames(X),barcode)]
 stopifnot(all(b$barcode==colnames(X)),all(b$in_tissue==1),all(unlist(sets)%in%rownames(X)))
 b[,":="(pid=sp$pid[i],umi=colSums(X),ng=colSums(X>0),x=pxl_col_in_fullres,y=pxl_row_in_fullres)]
 j <- b$umi>=500&b$ng>=200
 cat(sp$pid[i],nrow(b),sum(j),median(b$umi),"\n")
 X <- X[,j];b <- b[j]
 G <- unique(unlist(sets))
 raw <- as.matrix(X[G,]);norm <- log1p(sweep(raw,2,b$umi,"/")*1e4)
 for(k in names(sets))b[,(k):=colMeans(norm[sets[[k]],,drop=FALSE])]
 b[,":="(CD8umi=colSums(raw[sets$CD8,,drop=FALSE]),Tumi=colSums(raw[sets$Tcell,]),lead=norm[ecresp[1],])]
 b[,CD8T:=as.integer(CD8umi>=1&Tumi>=1)]
 spot[[i]] <- b
 saveRDS(list(spot=b,x=X),paste0("cache/",sp$pid[i],"_ST.rds"),compress=FALSE)
}
spt <- rbindlist(spot)
fwrite(spt,"tables/空间_各点原始评分.csv.gz")
print(spt[,.(n=.N,med=median(umi),CD8pos=mean(CD8T),Tpos=mean(Tumi>0),F3pos=mean(F3>0),EpiPos=mean(Epi>0)),by=pid])
S <- fread("tables/空间_各点原始评分.csv.gz")
fn <- function(b,prob=.75,near=2){
 b <- copy(b)
 offsets <- matrix(c(0,2,0,-2,1,1,1,-1,-1,1,-1,-1),ncol=2,byrow=TRUE)
 id <- paste(b$array_row,b$array_col)
 nei <- sapply(1:6,function(i)match(paste(b$array_row+offsets[i,1],b$array_col+offsets[i,2]),id))
 neigh <- function(x)rowSums(matrix(x[nei],ncol=6),na.rm=TRUE)
 hi <- b$Epi>=quantile(b$Epi,prob)&b$Epi>0
 inside <- hi&neigh(hi)>=near
 outer <- !hi&neigh(inside)>0
 inner <- inside&neigh(outer)>0
 b[,zone:=fcase(inner,"inner",outer,"outer",inside,"core",default="other")]
 b[,cd8norm:=CD8*as.integer(Tumi>0)]
 b[,depth_res:=residuals(glm(CD8T~splines::ns(log(umi),df=3),family=binomial(),data=b),type="response")]
 a <- b[zone%in%c("inner","outer"),.(n=.N,umi=as.numeric(median(umi)),F3=mean(F3),ECM=mean(ECM),CD8T=mean(CD8T)*100,CD8norm=mean(cd8norm),CD8A=mean(CD8),adj=mean(depth_res)*100),by=.(pid,zone)]
 list(b=b,a=a)
}
ss <- split(S,S$pid);rs <- lapply(ss,fn)
sp <- rbindlist(lapply(rs,"[[","b"))
ab <- rbindlist(lapply(rs,"[[","a"))
stopifnot(nrow(sp)==13850,nrow(ab)==8)
fwrite(sp,"tables/空间_各点分区.csv.gz")
fwrite(ab,"tables/空间_各切片边界汇总.csv")
saveRDS(list(sp=sp,ab=ab),"cache/空间结果.rds")
print(ab)
})
gc()

if(Sys.getenv("FIG3_PLOT_ONLY")!="1") local({
root <- Sys.getenv("F3_REV",file.path(Sys.getenv("LUAD_ROOT"),"analysis/Figure3/response"))
dir.create(root, recursive=TRUE, showWarnings=FALSE)
invisible(setwd(root))
f3 <- dirname(root); f2 <- file.path(dirname(f3),"Figure2")
options(SCP_env_init=FALSE,stringsAsFactors=FALSE,width=145)
library(Matrix)
library(data.table)
setDTthreads(3)
seed <- 20261220L
set.seed(seed)
z <- readRDS(file.path(f3,"cache/复核.rds"))
d <- z[is.finite(ISG15)&is.finite(COL11A1)]
stopifnot(nrow(d)==47,!anyDuplicated(d$pid))
lrfile <- "../networks/网络/lr_network_human_21122021.rds"
ltfile <- "../networks/网络/ligand_target_matrix_nsga2r_final.rds"
at <- readRDS(file.path(f2,"cache/统计.rds"))
stroot <- file.path(Sys.getenv("LUAD_ROOT"),"inputs","spatial")
sp <- fread(file.path(stroot,"sections.csv"),colClasses="character")
stopifnot(all(c("pid","letter","pathology","imaging") %in% names(sp)),nrow(sp)==4L,
          all(grepl("^ST-[0-9]+$",sp$pid)),!anyDuplicated(sp$pid),
          all(sp$pathology %in% c("MPR","NMPR")))
sp[,project:=pid]
sp <- sp[order(pid),.(pid,letter,pathology,imaging)]

fwrite(sp,"tables/spatial_groups.csv")
})
gc()

if(Sys.getenv("FIG3_PLOT_ONLY")!="1") local({
root <- Sys.getenv("F3_REV",file.path(Sys.getenv("LUAD_ROOT"),"analysis/Figure3/response"))
dir.create(root, recursive=TRUE, showWarnings=FALSE)
invisible(setwd(root))
f3 <- dirname(root); f2 <- file.path(dirname(f3),"Figure2")
options(SCP_env_init=FALSE,stringsAsFactors=FALSE,width=145)
library(Matrix)
library(data.table)
setDTthreads(3)
seed <- 20261220L
set.seed(seed)
z <- readRDS(file.path(f3,"cache/复核.rds"))
d <- z[is.finite(ISG15)&is.finite(COL11A1)]
stopifnot(nrow(d)==47,!anyDuplicated(d$pid))
lrfile <- "../networks/网络/lr_network_human_21122021.rds"
ltfile <- "../networks/网络/ligand_target_matrix_nsga2r_final.rds"
at <- readRDS(file.path(f2,"cache/统计.rds"))
v <- readRDS("cache/独立计数.rds");d <- v$d;pop <- v$pop;a <- pop$M4;b <- pop$F3
fits <- readRDS("cache/全基因模型.rds"); fit <- fits$main
sets <- readRDS("cache/全通路.rds");en <- readRDS("cache/富集.rds")
ix <- which(d$pid%in%fit$ids);stopifnot(identical(d$pid[ix],colnames(fit$E)),length(ix)==17)
ec <- sets$REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION
resp <- fit$tab[top==TRUE,gene]
ecresp <- intersect(resp,ec)
net <- readRDS("cache/反推.rds"); act <- net$act;lr <- net$lr;tk <- net$tk
f <- readRDS("cache/受体共检.rds");s <- readRDS("cache/空间结果.rds")
t0 <- f$tot[strict==TRUE]
setorder(t0,consensus,rank)
stopifnot(nrow(t0)==8L)
fwrite(t0,"tables/L_8条候选路径与共检.csv")
stgroup <- fread("tables/spatial_groups.csv")
stopifnot(setequal(stgroup$pid,unique(s$sp$pid)),!anyDuplicated(stgroup$pid))
s$sp[,pathology:=stgroup$pathology[match(pid,stgroup$pid)]]
fwrite(s$sp[,.(pid,pathology,barcode,x,y,Epi,zone)],"tables/M_上皮富集区边界.csv.gz")
fwrite(s$sp[,.(spots=.N),by=.(pid,pathology,zone)],"tables/M_分区点数.csv")
tb <- fit$tab[gene%in%ecresp];fwrite(tb,"tables/I_14个ECM相关基因.csv")
ord <- order(d$ISG15[ix],d$pid[ix]); hm <- t(scale(t(fit$E[ecresp,ord])))
fwrite(cbind(d[ix[ord],.(pid,ISG15)],as.data.table(t(hm))),"tables/I_逐患者标准化热图.csv")
stamp <- function(x,lab)data.table(step=lab,ligands=uniqueN(x$L),pairs=uniqueN(paste(x$L,x$R)),paths=if("gene"%in%names(x))nrow(x) else NA_integer_)
steps <- rbindlist(list(stamp(lr,"NicheNet"),stamp(lr[meas==TRUE],"Measured"),stamp(lr[meas&ld>=.01&rd>=.01],"Both >=1%"),stamp(lr[eligible==TRUE],"Shared >=5"),stamp(f$valid,"CellChat secreted and all subunits"),stamp(f$tot[top100==TRUE],"ECM response, top 100"),stamp(t0,"Same F3 >=5")))
print(steps);fwrite(steps,"tables/J_筛选轨迹.csv")
rr <- copy(act)
rr[,":="(receptor_supported=L%in%f$valid$L,top_hit=L%in%f$tot[top100==TRUE,L],supported=L%in%t0$L)]
setnames(rr,c("db","sec"),c("single_exact","single_secreted"))
fwrite(rr,"tables/K_165种配体完整排序与筛选.csv")
namesH <- c("GOBP_INNATE_IMMUNE_RESPONSE","REACTOME_SIGNALING_BY_INTERLEUKINS","GOBP_INFLAMMATORY_RESPONSE","REACTOME_INTERFERON_ALPHA_BETA_SIGNALING","REACTOME_COLLAGEN_FORMATION","REACTOME_COLLAGEN_DEGRADATION","REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION","GOBP_EXTRACELLULAR_MATRIX_ASSEMBLY")
path <- en[match(namesH,pathway)]
fwrite(path,"tables/H_图示通路.csv",sep2=c("","|",""))
ob <- dcast(s$ab,pid~zone,value.var=c("ECM","CD8norm","CD8T"))
ob[,":="(ECMratio=ECM_outer/ECM_inner,CD8ratio=CD8norm_outer/CD8norm_inner)]
ob <- merge(stgroup[,.(pid,pathology,letter)],ob,by="pid")
setorder(ob,pathology,pid)
stopifnot(identical(ob$pid,sort(unique(s$sp$pid))))
fwrite(ob,"tables/O_空间内外缘对照.csv")
print(t0[,.(L,R,gene,rank,nco)])
saveRDS(list(t0=t0,tb=tb,steps=steps,rr=rr,ob=ob,hm=hm,ord=ord,path=path),"cache/图表.rds")
})
gc()

local({
root <- Sys.getenv("F3_REV",file.path(Sys.getenv("LUAD_ROOT"),"analysis/Figure3/response"))
dir.create(root, recursive=TRUE, showWarnings=FALSE)
invisible(setwd(root))
f3 <- dirname(root); f2 <- file.path(dirname(f3),"Figure2")
options(SCP_env_init=FALSE,stringsAsFactors=FALSE,width=145)
library(Matrix)
library(data.table)
setDTthreads(3)
seed <- 20261218L
set.seed(seed)
z <- readRDS(file.path(f3,"cache/复核.rds"))
d <- z[tri==TRUE]
stopifnot(nrow(d)==46, !anyDuplicated(d$pid),sum(d$group=="NMPR")==31)
lrfile <- "../networks/网络/lr_network_human_21122021.rds"
ltfile <- "../networks/网络/ligand_target_matrix_nsga2r_final.rds"
lr <- unique(as.data.table(readRDS(lrfile))[,.(L=from,R=to)])
a <- readRDS(file.path(f2,"cache/统计.rds"))
library(grid)
rr <- fread(file.path(f3,"tables/全部关联和区间.csv"))
dif <- fread(file.path(f3,"tables/全部64项组间关联差异.csv"))
dg <- fread(file.path(f3,"tables/谱系状态表达和检出.csv"))
pp <- fread(file.path(f3,"tables/M4_配对差值.csv"))
gp <- c("MPR+"="#3283A6","NMPR"="#E37632")
mc <- c("#524079","#E37632","#0F8B88","#E73F62")
fc <- c("#72BA28","#3283A6","#AA3844","#F2C81C")
zpal <- colorRampPalette(c("#DCE9F1","#8BC3DB","#3283A6","#885287","#AA3844","#780205"),space="Lab")(201)
rpal <- colorRampPalette(c("#4C9FC1","#FFFFFF","#DA6F6B"),space="Lab")(201)
txt <- function(x,y,t,sz=8,j="centre",rot=0)grid.text(t,x=unit(x,"native"),y=unit(y,"native"),just=j,rot=rot,gp=gpar(col="black",fontfamily="Arial",fontsize=sz,fontface=1))
ln <- function(x1,y1,x2,y2,clr="black",l=.7,lt=1)grid.segments(x1,y1,x2,y2,default.units="native",gp=gpar(col=clr,lwd=l,lty=lt,lineend="butt"))
box <- function(x,y,w,h,fill=NA,col=NA,l=.7)grid.rect(x=x,y=y+h,width=w,height=h,just=c("left","top"),default.units="native",gp=gpar(fill=fill,col=col,lwd=l,linejoin="mitre"))
cir <- function(x,y,r,fill,col=NA,l=.45)grid.circle(x,y,r=unit(r,"mm"),default.units="native",gp=gpar(fill=fill,col=col,lwd=l))
tag <- function(x,y,id,title,center,sz=9.7){
 txt(x,y+.15,LETTERS[id],18,c("left","top"))
 txt(center,y+3.6,title,sz)
}
grad <- function(x,y,w,pal)grid.raster(as.raster(matrix(pal,nrow=1)),x=x,y=y,width=w,height=2.7,default.units="native")

fmt <- function(v)sub("^-","−",sprintf("%.2f",ifelse(abs(v)<.005,0,v)))
pval <- function(p)ifelse(p<.001,"P < 0.001",sprintf("P = %.3f",p))
heatcol <- function(v)rpal[1+round(100*(1+pmin(1,pmax(-1,v/.8))))]
set.seed(seed)
windows3 <- rbind(c(0,0,210,297),
 c(0,0,76,57.9),c(76,0,140,57.9),c(140,0,210,57.9),
 c(0,57.3,75.4,115.6),c(75.4,57.3,140,115.6),c(140,57.3,210,115.6),
 c(0,115.6,67.1,176),c(67.1,115.6,138.2,176),c(138.2,115.6,210,176),
 c(0,176,56.6,234.1),c(56.6,176,101.4,234.1),c(101.4,176,162.8,234.1),c(162.8,176,210,234.1),
 c(0,233.8,121.2,288.1),c(121.2,233.8,210,288.1))
for(slice3 in 1:16){
set.seed(seed)
crop3 <- windows3[slice3,]
out3 <- if(slice3==1) "Figure3.pdf" else paste0("单图/Figure3",LETTERS[slice3-1],".pdf")
message(out3)
cairo_pdf(file.path(export3,out3),width=(crop3[3]-crop3[1])/25.4,height=(crop3[4]-crop3[2])/25.4,family="Arial",bg="white",fallback_resolution=600)

grid.newpage()
pushViewport(viewport(x=unit(-crop3[1],"mm"),y=unit(1,"npc")+unit(crop3[2],"mm"),width=unit(210,"mm"),height=unit(297,"mm"),just=c("left","top"),xscale=c(0,210),yscale=c(297,0)))
bubble <- list()
for(k in "Mast"){
 mast <- k=="Mast"
 top <- if(mast)1 else 177
 if(mast){
  gn <- c("KIT","CPA3","TPSAB1","ISG15","IFI6","IFIT3","MX1","STAT1","LGALS9","CD274")
  bands <- c(3,5,2);bn <- c("Identity","IFN response","Ligands")
  cc <- mc;ss <- paste0("M",1:4)
 }
 tag(2,top,if(mast)1 else 10,if(mast)"ISG15-high mast cells (M4)" else "Fibroblast chemokine expression",40)
 b <- copy(dg[lineage==k&gene%in%gn])
 b[,zscore:=as.numeric(scale(avg)),by=gene]
 b[,row:=match(state,a$st[[k]])];b[,col:=match(gene,gn)]
 stopifnot(nrow(b)==40,all(is.finite(b$zscore)))
 bubble[[k]] <- b
 left <- 10;wd <- 6.5;hh <- 5.85;ty <- top+14
 edge <- c(0,cumsum(bands))
 for(j in seq_along(bands)){
   xx <- left+wd*edge[j];wi <- wd*bands[j]
   txt(xx+wi/2,top+9,bn[j],7.55)
   box(xx,top+11.4,wi-.16,1.85,if(mast)c("#D9CC97","#E73F62","#885287")[j] else c("#72BA28","#F2C81C","#E73F62","#0F8B88")[j])
 }
 box(left,ty,65,hh*4,NA,"black",.85)
 for(j in 1:4){
  yc <- ty+hh*(j-.5);txt(4.9,yc,ss[j],8.4);box(8,yc-2.55,1.35,5.1,cc[j])
 }
 cir(left+(b$col-.5)*wd,ty+(b$row-.5)*hh,2.58*sqrt(b$pct/100),zpal[1+round(100*(1+b$zscore/1.5))],"black",.33)
 for(j in 1:10)txt(left+(j-.5)*wd+.45,ty+hh*4+1.25,gn[j],7.5,"right",52)
 y <- top+53.4
 txt(2.2,y,"Z",7.7,"left");grad(19.6,y,16,zpal);txt(c(8.1,30.4),y,c("−1.5","1.5"),7.2)
 for(j in 1:3){
  pct <- c(10,50,100)[j];xi <- c(37,49,62)[j]
  cir(xi,y,2.58*sqrt(pct/100),"#F8E288","black",.42);txt(xi+3.25,y,paste0(pct,"%"),7.4,"left")
 }
}
fwrite(rbindlist(bubble),"tables/A_气泡绘图.csv")
tag(77,1,2,"M4 vs other mast cells",110)
txt(109,10,"Paired pseudobulk  (n = 17)",8.2)
gn <- c("ISG15","IFI6","IFIT3","MX1","STAT1","LGALS9","PDCD1LG2","CD274","TGFB1")
xp <- function(x)96+(x+8)/16*43
stopifnot(all(abs(as.matrix(pp[,..gn]))<=8))
ln(96,48.3,139,48.3);ln(xp(0),13,xp(0),48.3,lt=2)
for(i in 1:9){
 yy <- 14.9+(i-1)*3.92;v <- pp[[gn[i]]]
 txt(94.7,yy,gn[i],7.5,"right")
 cir(xp(v),yy+runif(length(v),-.86,.86),.64,if(i<=5)"#E73F62C5" else "#885287AD","black",.24)
 ln(xp(median(v)),yy-1.65,xp(median(v)),yy+1.65,l=1.65)
}
for(t in c(-8,-4,0,4,8)){ln(xp(t),48.3,xp(t),49.1);txt(xp(t),51,sub("-","−",t),7.4)}
txt(117.5,55.1,"Δ log2 (CPM + 1)",8.3)
for(id in c(3,4)){
 if(id==3){
  tag(141,1,3,"Mast features vs CD8 Tex",177)
  txt(175,10,"NMPR  (n = 34)",8.4)
  vs <- c("CTSD","EGR1","REL","ISG15","Mast_pos","Mast_IFN","Mast_nonM4_IFN")
  ll <- c("M1 %","M2 %","M3 %","M4 %","ISG15+ %","IFN, all mast","IFN, non-M4")
  xl <- 163;xr <- 206.5;yt <- 13;yb <- 48.3;gg <- "NMPR"
 }else{
  tag(2,58,4,"M4 vs CD8 gene expression",40)
  cir(c(13.5,45),67.3,.94,gp,"black");txt(c(16,47.5),67.3,c("MPR+  (n = 20)","NMPR  (n = 34)"),8,"left")
  ll <- c("PDCD1","HAVCR2","LAG3","TIGIT","TOX","ENTPD1","CTLA4","TOX2","CXCL13","LAYN");vs <- paste0("T_",ll)
  xl <- 17;xr <- 73.5;yt <- 70.5;yb <- 105.9;gg <- names(gp)
 }
 xp <- function(x)xl+(x+1)/2*(xr-xl)
 ln(xp(0),yt,xp(0),yb,lt=2)
 for(i in seq_along(vs)){
  yy <- yt+(yb-yt)*(i-.5)/length(vs)
  txt(xl-1.4,yy,ll[i],7.7,"right")
  for(g in gg){
   r <- if(id==3)rr[fam=="Mast"&x==vs[i]&group==g] else rr[fam=="CD8"&y==vs[i]&group==g]
   stopifnot(nrow(r)==1L)
   sy <- yy+if(id==3)0 else if(g=="NMPR").76 else -.76
   cl <- if(id==3)c(mc,"#3E5B85","#885287","#885287")[i] else gp[g]
   ln(xp(r$lo),sy,xp(r$hi),sy,cl,1.48);cir(xp(r$rho),sy,if(id==3).87 else .65,cl,"black",.39)
   if(r$q<.05)txt(xp(r$hi)+1.75,sy+.53,"*",8.7)
  }
 }
 box(xl,yt,xr-xl,yb-yt,NA,"black",.83)
 for(t in c(-1,-.5,0,.5,1)){ln(xp(t),yb,xp(t),yb+.82);txt(xp(t),yb+2.72,sub("^-","−",t),7.3)}
 txt((xl+xr)/2,yb+6.72,"Spearman ρ  (95% CI)",8.25)
}

pointdata <- list()
for(id in 5){
 if(id==5){
  top <- 58;xl <- 88;xr <- 137.5;left <- 76;title <- "Checkpoint co-expression"
  xx <- "ISG15";yy <- "T_toxm";xs <- seq(0,16,4);ys <- seq(0,60,15)
  xlab <- "M4 / mast cells (%)";ylab <- "TOX+ with ≥2 IRs (% CD8)"
 }
 sub <- if(id==5)z[is.finite(ISG15+Exhaustion)] else z[tri==TRUE]
 r <- rr[(x==xx&y==yy)|(x==yy&y==xx)][match(names(gp),group)]
 stopifnot(nrow(r)==2,sum(r$n)==nrow(sub),max(sub[[xx]])<=max(xs)+1e-6,max(sub[[yy]])<=max(ys))
 tag(left,top,id,title,(left+xr)/2+3.3,9.45)
 yt <- top+17.1;yb <- top+if(id==9)50 else if(id==13)44 else 47
 xp <- function(x)xl+1.3+(xr-xl-2.6)*x/max(xs)
 yp <- function(x)yb-1.2-(yb-yt-2.4)*x/max(ys)
 ln(xl,yt,xl,yb);ln(xl,yb,xr,yb)
 for(t in xs){ln(xp(t),yb,xp(t),yb+.78);txt(xp(t),yb+2.65,as.character(round(t,2)),7.6)}
 for(t in ys){ln(xl-.75,yp(t),xl,yp(t));txt(xl-1.25,yp(t),as.character(round(t,2)),7.6,"right")}
 test <- dif[(x==xx&y==yy)|(x==yy&y==xx)]
 stopifnot(nrow(test)==1,abs(test$delta-diff(r$rho))<1e-8)
 txt((left+xr)/2+3.3,top+14.15,paste0("Δρ = ",fmt(test$delta),"    ",pval(test$p)),7.7)
 txt((xl+xr)/2,yb+6.9,xlab,if(id==13)8.1 else 8.5);txt(left+1.8,(yt+yb)/2,ylab,8,rot=90)
 pointdata[[as.character(id)]] <- sub[,.(pid,group,X=get(xx),Y=get(yy),featureX=xx,featureY=yy,panel=LETTERS[id])]
 for(j in 1:2){
  g <- names(gp)[j]
  sx <- if(id==13)left+1.6+(j-1)*22.6 else left+2.6+(j-1)*31.5
  cir(sx,top+9.45,1,gp[j],"black")
  txt(sx+2,top+9.45,paste0(g,if(id==13)" ρ=" else "  ρ = ",fmt(r$rho[j])),if(id==13)7.08 else 7.8,"left")
  d <- sub[group==g]
  cir(xp(d[[xx]]),yp(d[[yy]]),if(id==13).84 else 1.01,adjustcolor(gp[j],.82),"black",.46)
 }
}
fwrite(rbindlist(pointdata),"tables/E_患者散点.csv")
heatdat <- list()
for(id in 6){
 if(id==6){
  top <- 58;x0 <- 141;left <- 166;right <- 207.5;yt <- 72;yb <- 112.6
  spec <- c("T_Extended","T_Memory","T_Early","T_IFN","T_IFNG","T_multi","T_triple")
  lab <- c("Extended Tex","Memory","Early response","IFN response","IFNG","≥2 IRs","≥3 IRs")
  title <- "M4 vs CD8 features";fa <- "CD8";nx <- 2
 }
 tag(x0,top,id,title,(x0+right)/2+3.2,9.5)
 w <- (right-left)/nx;h <- (yb-yt)/length(spec)
 for(i in seq_len(2)){
  sx <- left+(i-.5)*(right-left)/2
  txt(sx,top+9.55,if(id==6)names(gp)[i] else paste0(names(gp)[i],"  (",c(15,31)[i],")"),7.95)
  box(sx-(right-left)/4,top+11.65,(right-left)/2-.1,.9,gp[i])
  if(id!=6)txt(sx+c(-1,1)*w/2,top+15.15,c("M4","Tex"),7.8)
 }
 for(i in seq_along(spec)){
  yy <- yt+(i-.5)*h;txt(left-1.25,yy,lab[i],if(id==6)8 else 7.6,"right")
  for(j in seq_len(nx)){
   g <- names(gp)[ceiling(j*2/nx)];v <- if(nx==2||j%%2==1)"ISG15" else "Exhaustion"
   r <- rr[fam==fa & group==g & x==v & y==spec[i]]
   stopifnot(nrow(r)==1)
   heatdat[[length(heatdat)+1]] <- cbind(panel=LETTERS[id],row=i,col=j,r)
   sx <- left+(j-1)*w
   box(sx,yy-h/2,w+.01,h+.01,heatcol(r$rho))
   if(r$q<.05&&r$rho>0)box(sx+.1,yy-h/2+.08,w-.2,h-.16,NA,"black",1.02)
   txt(sx+w/2,yy,paste0(fmt(r$rho),if(r$q<.05)"*" else ""),if(id==6)8.6 else 7.3)
  }
 }
 if(nx==4)ln(left+2*w,yt,left+2*w,yb,l=.55)
 box(left,yt,right-left,yb-yt,NA,"black",.67)
}
fwrite(rbindlist(heatdat),"tables/F_关联矩阵.csv")
u <- readRDS("cache/图表.rds")
h <- readRDS("cache/全基因模型.rds")$main
s <- readRDS("cache/空间结果.rds")
dd <- fread("tables/G_可评估患者.csv")
pink <- "#E73F62";teal <- "#0F8B88";blue <- "#3283A6";purple <- "#885287";orange <- "#E37632";red <- "#AA3844"
abbr <- function(v)ifelse(v<.001,"<0.001",sprintf("%.3f",v))
tag(2,116.4,7,"F3 expression vs M4 abundance",37.7,9.22)
txt(35.3,125.8,"17 NMPR patients   /   12,626 genes",7.6)
xl <- 12.4;xr <- 65.8;yt <- 129.1;yb <- 165.9
xp <- function(x)xl+(x+2.1)/4.2*(xr-xl)
yp <- function(y)yb-y/5.3*(yb-yt)
z1 <- h$tab
ln(xp(0),yt,xp(0),yb,lt=2,l=.52)
cir(xp(z1$logFC),yp(-log10(z1$P.Value)),.355,"#3283A646")
w <- z1[top==TRUE]
cir(xp(w$logFC),yp(-log10(w$P.Value)),.44,"#0F8B8895")
w <- u$tb
cir(xp(w$logFC),yp(-log10(w$P.Value)),.7,pink,"black",.4)
for(t in -2:2){ln(xp(t),yb,xp(t),yb+.72);txt(xp(t),yb+2.58,sub("^-","−",t),7.15)}
for(t in 0:5){ln(xl-.68,yp(t),xl,yp(t));txt(xl-1.15,yp(t),t,7.1,"right")}
box(xl,yt,xr-xl,yb-yt,NA,"black",.78)
txt(4.1,147.5,"−log10 P",7.8,rot=90)
txt(38.6,173.1,"log2 change per SD of M4 rank",7.6)
for(i in 1:3){
 lx <- c(58.9,60,45.3)[i];ly <- c(131.9,141.5,138.3)[i]
 ln(xp(w$logFC[i]),yp(-log10(w$P.Value[i])),lx,ly+1.38,l=.55)
 txt(lx,ly,w$gene[i],7.05)
}
cir(c(15.3,15.3),c(135.8,140.1),.75,c(teal,pink),"black",.3)
txt(17,135.8,"Top 5%",6.95,"left");txt(17,140.1,"ECM hits",6.95,"left")
tag(68,116.4,8,"F3 pathway enrichment",103,9.5)
pa <- u$path;labs <- c("Innate immunity","Interleukin signaling","Inflammation","IFN-α/β signaling","Collagen formation","Collagen degradation","ECM organization","ECM assembly")
xl <- 101.6;xr <- 126.35;yt <- 130.1;yb <- 165.9
xp <- function(x)xl+(x+1.86)/4.56*(xr-xl)
txt(100.6,125.7,"4,388 gene sets tested",7.6)
txt(132,128.3,"P",7.3)
ln(xp(0),yt,xp(0),yb,lt=2)
for(i in 1:8){
 yy <- yt+(i-.5)*(yb-yt)/8
 co <- if(i<=4)purple else teal
 txt(xl-.95,yy,labs[i],7.16,"right")
 ln(xp(0),yy,xp(pa$NES[i]),yy,co,1.6)
 cir(xp(pa$NES[i]),yy,.93,co,"black")
 txt(132.1,yy,abbr(pa$pval[i]),7.05)
}
ln(xl,148,xr,148,l=.56);box(xl,yt,xr-xl,yb-yt,NA,"black",.76)
for(t in -1:2){ln(xp(t),yb,xp(t),yb+.66);txt(xp(t),yb+2.71,sub("^-","−",t),7.15)}
txt(104.7,173.15,"Normalized enrichment score",7.65)
tag(139,116.4,9,"ECM-related F3 genes",177,9.45)
txt(174.4,125.55,"632 top-ranked genes  /  14 ECM hits",7.5)
hm <- u$hm
xl <- 156;xr <- 207.2;yt <- 132.35;yb <- 170.6;hh <- (yb-yt)/nrow(hm);ww <- (xr-xl)/ncol(hm)
ab <- dd[match(colnames(hm),pid),ISG15]
txt(xl-1,129.48,"M4 %",7.25,"right")
for(i in 1:ncol(hm))box(xl+(i-1)*ww,131.65-ab[i]/10*4.2,ww-.18,ab[i]/10*4.2,pink)
ln(xl,131.7,xr,131.7,l=.54)
for(i in 1:nrow(hm)){
 yy <- yt+(i-.5)*hh
 txt(xl-.78,yy,rownames(hm)[i],6.98,"right")
 for(j in seq_len(ncol(hm)))box(xl+(j-1)*ww,yy-hh/2,ww+.01,hh+.01,heatcol(hm[i,j]*.4))
}
box(xl,yt,xr-xl,yb-yt,NA,"black",.8)
txt(147.8,173.42,"Row Z",7.18);txt(c(157.8,190),173.42,c("−2","2"),7.15);grad(174,173.42,23,rpal)
txt(201,173.42,"n = 17",7.25)
tag(2,176.7,10,"M4 → F3 screen",29.3,9.37)
txt(27.8,186.3,"17 NMPR patients",7.5)
sx <- c(31,41.3,51.3)
txt(3,191,"Step",7.3,"left");txt(sx,191,c("LR","Lig.","Paths"),7.12)
labels <- c("Human pairs","Measured","Both ≥1%","Shared ≥5","Secreted LR","Top 100 hit","Same F3 ≥5")
for(i in 1:7){
 yy <- 193.3+(i-1)*4.43
 box(2.4,yy,53.4,4.43,if(i==7)"#ACDFD9" else if(i==4)"#FCD6E1" else if(i%%2)"#E8F3F7" else "white")
 box(2.4,yy,.75,4.43,if(i<4)blue else if(i==4)pink else teal)
 txt(4,yy+2.21,labels[i],7.05,"left")
 row <- u$steps[i]
 txt(sx,yy+2.21,c(format(row$pairs,big.mark=","),format(row$ligands,big.mark=","),ifelse(is.na(row$paths),"–",row$paths)),7.13)
}
for(i in c(0,4,7))ln(2.4,193.3+i*4.43,55.8,193.3+i*4.43,l=.6)
txt(29.1,227.9,"LR includes receptor complexes",7.1)
txt(29.1,231.5,"Lig. = unique ligands",7.05)
tag(57.3,176.7,11,"Ligand ranks",82.4,9.2)
txt(79.85,186.4,"165 ligands, √rank scale",7.1)
xl <- 69.1;xr <- 100.1;yt <- 191.3;yb <- 224.4
xp <- function(v)xl+(sqrt(v)-.38)/13.05*(xr-xl)
yp <- function(v)yt+(sqrt(v)-.38)/13.05*(yb-yt)
aa <- u$rr;ax <- aa[supported==TRUE]
cir(xp(aa$all_priority),yp(aa$ecm_priority),.49,"#3283A694")
cir(xp(ax$all_priority),yp(ax$ecm_priority),.83,pink,"black",.45)
for(i in seq_len(nrow(ax))){
 tx <- c(81.5,80.8,77.7,93.2)[i];ty <- c(193.3,198.5,207.1,204.25)[i]
 ln(xp(ax$all_priority[i]),yp(ax$ecm_priority[i]),tx,ty,l=.53)
 box(tx-4.37,ty-1.4,8.74,2.8,"#FFFFFFEA")
 txt(tx,ty,ax$L[i],6.95)
}
box(xl,yt,xr-xl,yb-yt,NA,"black",.75)
for(t in c(1,25,75,150)){
 ln(xp(t),yb,xp(t),yb+.62);txt(xp(t),yb+2.62,t,7)
 ln(xl-.68,yp(t),xl,yp(t));txt(xl-1.12,yp(t),t,7,"right")
}
txt(58.9,208.1,"ECM response rank",7.48,rot=90);txt(83.1,231.5,"Full response rank",7.5)
tag(102.2,176.7,12,"Predicted routes",134.2,9.38)
txt(132.85,186.4,"M4 ligand → F3 receptor and target",7.38)
xc <- c(109.15,129.5,147.6,157.6)
txt(xc,191,c("M4","F3 receptor","Target","n"),7.05)
yt <- 193.4
t0 <- u$t0
cc <- c(pink,teal,orange,purple)[match(t0$L,unique(t0$L))]
for(i in seq_len(nrow(t0))){
 yy <- yt+(i-.5)*3.9
 box(102.6,yy-1.95,59.35,3.9,if(i<=5)"#FCE5EC" else c("#D6F2F0","#FCE9D7","#ECDFF1")[i-5])
 box(102.6,yy-1.95,.76,3.9,cc[i])
 if(i==5||i>=6){
  yc <- if(i==5)yy-7.8 else yy
  txt(xc[1],yc,t0$L[i],7.01)
  txt(xc[2],yc,t0$R[i],7.02)
 }
 txt(xc[3:4],yy,c(t0$gene[i],t0$nco[i]),7.05)
}
for(i in c(0,5:8))ln(102.6,yt+i*3.9,161.95,yt+i*3.9,l=.55)
txt(132.1,228.3,"n = patients with ligand and same-cell",7.04)
txt(132.1,231.85,"receptor–target detection",7.05)
tag(163.65,176.7,13,"Epithelial margins",188.6,8.92)
sp <- s$sp
groupcol <- ifelse(u$ob$pathology=="MPR",unname(gp[1]),unname(gp[2]))
cols_zone <- c(core="#3E5B85",inner="#28B6D1",outer="#E37632",other="#DEE8EE")
stopifnot(all(sp$zone%in%names(cols_zone)),nrow(sp)==13850)
for(i in 1:4){
 h <- sp[pid==u$ob$pid[i]]
 xc <- c(174,196.6)[1+(i-1)%%2]
 yc <- c(196.8,217.95)[1+(i-1)%/%2]
 txt(xc,yc-10.16,paste(u$ob$pid[i],u$ob$pathology[i]),7.04)
 sc <- min(21/diff(range(h$x)),16.25/diff(range(h$y)))
 sx <- xc+(h$x-mean(range(h$x)))*sc
 sy <- yc+(h$y-mean(range(h$y)))*sc
 j <- order(h$array_row,h$array_col)
 pitch <- median(sqrt(diff(h$x[j])^2+diff(h$y[j])^2))*sc
 cir(sx,sy,.54*pitch,cols_zone[h$zone])
}
cir(c(165,179.2,194.1),230.05,.92,cols_zone[1:3],"black",.4)
txt(c(166.9,181.1,196),230.05,c("Core","Inner","Outer"),7.14,"left")
ob <- u$ob
tag(2,234.1,14,"ECM-related F3 genes and CD8 in tissue",62.5,9.55)
sp <- s$sp
ramp <- function(knots,col,limits) {
  cv <- grDevices::colorRamp(col,space="Lab")
  xs <- seq(limits[1],limits[2],length.out=501)
  zz <- cv(approx(knots,seq(0,1,length.out=length(knots)),xs,rule=2)$y)
  rgb(zz[,1],zz[,2],zz[,3],maxColorValue=255)
}
lims <- c(.15,.85)
epal <- ramp(c(.15,.29,.38,.45,.52,.65,.85),c("#3E5B85","#3283A6","#9DDBE8","#FFF4D4","#F7AA55","#BE3241","#650015"),lims)
idx <- function(x,limits) 1+round(500*pmax(0,pmin(1,(x-limits[1])/diff(limits))))
cdlim <- c(0,1.4)
ppal <- ramp(c(0,.16,.4,.7,1,1.4),c("#E9EFF5","#8CCFE0","#3283A6","#524079","#971949","#570328"),cdlim)
for(i in 1:4){
 h <- sp[pid==ob$pid[i]]
 xc <- 22.75+(i-1)*24.28
 txt(xc,243.48,paste(ob$pid[i],ob$pathology[i]),7.75)
 box(xc-11.60,245.34,23.20,.68,groupcol[i])
 scale0 <- min(23.15/diff(range(h$x)),19.04/diff(range(h$y)))
 sx <- xc+(h$x-mean(range(h$x)))*scale0
 sy <- (h$y-mean(range(h$y)))*scale0
 pitch <- median(sqrt(diff(h$x[order(h$array_row,h$array_col)])^2+diff(h$y[order(h$array_row,h$array_col)])^2))*scale0
 for(j in 1:2){
  fill <- if(j==1)epal[idx(h$ECM,lims)] else ppal[idx(h$cd8norm,cdlim)]
  cir(sx,c(256.10,276.35)[j]+sy,.535*pitch,fill)
 }
}
txt(6.5,256.10,"14 genes",7.5,rot=90);txt(6.5,276.35,"CD8 proxy",7.45,rot=90)
keybar <- function(y,pal,labels){
 xx <- 110.3; h <- 17.4;wd <- 2.95
 grid.raster(as.raster(matrix(pal,ncol=1)),x=xx,y=y,width=wd,height=h,default.units="native")
 box(xx-wd/2,y-h/2,wd,h,NA,"black",.48)
 sy <- y+seq(h/2,-h/2,length.out=length(labels))
 for(j in seq_along(labels))ln(xx+wd/2,sy[j],xx+wd/2+.6,sy[j],l=.48)
 txt(xx+wd/2+1,sy,labels,6.95,"left")
}
keybar(256.10,epal,c("≤0.15","0.33","0.50","0.68","≥0.85"))
keybar(276.35,ppal,c("0","0.35","0.70","1.05","≥1.40"))
fwrite(data.table(i=0:500,score=seq(.15,.85,length.out=501),score_color=epal,CD8=seq(0,1.4,length.out=501),CD8_color=ppal),"tables/N_统一色阶.csv")
fwrite(sp[,.(spots=.N,low=sum(ECM<.15),high=sum(ECM>.85),cd8_high=sum(cd8norm>1.4),Q25=quantile(ECM,.25),Q50=median(ECM),Q75=quantile(ECM,.75)),by=pid],"tables/N_截色核查.csv")
tag(122.1,234.1,15,"Outer vs inner epithelial margins",168.1,9.35)
xl <- 143.8;xr <- 180.9;yt <- 247.6;yb <- 279.1
xp <- function(v)xl+(v-.86)/1.2*(xr-xl)
txt(132.4,244.2,"Patient",7.6)
txt(162.3,244.2,"Outer / inner ratio",7.6)
colpt <- c(teal,purple)
cir(c(183.45,198.15),244.2,.84,colpt,"black",.45)
txt(c(185.1,199.8),244.2,c("14 genes","CD8"),7.18,"left")
ln(xp(1),yt,xp(1),yb,lt=2,l=.72)
for(i in 1:4){
 yc <- yt+(i-.5)*(yb-yt)/4
 box(122.65,yc-2.97,1.08,5.94,groupcol[i])
 txt(125.0,yc,paste(ob$pid[i],ob$pathology[i]),7.33,"left")
 vals <- c(ob$ECMratio[i],ob$CD8ratio[i])
 for(j in 1:2){
  sy <- yc+c(-1.29,1.29)[j]
  ln(xp(1),sy,xp(vals[j]),sy,colpt[j],1.85)
  cir(xp(vals[j]),sy,.98,colpt[j],"black",.48)
 }
 txt(c(189.6,202.5),yc,sprintf("%.2f",vals),8.2)
}
box(xl,yt,xr-xl,yb-yt,NA,"black",.78)
for(t in c(1,1.25,1.5,1.75,2)){ln(xp(t),yb,xp(t),yb+.67);txt(xp(t),yb+2.72,sprintf("%.2f",t),7.28)}
txt(165,285.53,"Ratio > 1 indicates higher signal at the outer margin",7.3)
txt(2.4,290.1,"Spearman ρ",7.9,"left");grad(45.5,290.1,29,rpal);txt(c(26.7,64),290.1,c("−0.8","0.8"),7.4)
txt(71,290.1,"*  C–F, q < 0.05",7.85,"left")
box(108,288.7,3.2,2.85,"#F2A49C","black",.96)
txt(113,290.1,"F, positive ρ, q < 0.05",7.85,"left")
cir(c(155,181),290.1,1.04,gp,"black");txt(c(157.5,183.5),290.1,names(gp),8,"left")
txt(2.4,294.65,"CD8 proxy = log-normalized CD8A at spots with CD3D, CD3E or TRAC",7.45,"left")
txt(105,294.65,"M–O, 4 Visium sections (1 MPR and 3 NMPR)",7.45,"left")
popViewport()
dev.off()
}
})
gc()

if(Sys.getenv("FIG3_PLOT_ONLY")!="1") local({
root <- Sys.getenv("F3_REV",file.path(Sys.getenv("LUAD_ROOT"),"analysis/Figure3/response"))
dir.create(root, recursive=TRUE, showWarnings=FALSE)
invisible(setwd(root))
f3 <- dirname(root); f2 <- file.path(dirname(f3),"Figure2")
options(SCP_env_init=FALSE,stringsAsFactors=FALSE,width=145)
library(Matrix)
library(data.table)
setDTthreads(3)
seed <- 20261220L
set.seed(seed)
z <- readRDS(file.path(f3,"cache/复核.rds"))
d <- z[is.finite(ISG15)&is.finite(COL11A1)]
stopifnot(nrow(d)==47,!anyDuplicated(d$pid))
lrfile <- "../networks/网络/lr_network_human_21122021.rds"
ltfile <- "../networks/网络/ligand_target_matrix_nsga2r_final.rds"
at <- readRDS(file.path(f2,"cache/统计.rds"))
v <- readRDS("cache/独立计数.rds");d <- v$d;pop <- v$pop;a <- pop$M4;b <- pop$F3
fits <- readRDS("cache/全基因模型.rds"); fit <- fits$main
sets <- readRDS("cache/全通路.rds");en <- readRDS("cache/富集.rds")
ix <- which(d$pid%in%fit$ids);stopifnot(identical(d$pid[ix],colnames(fit$E)),length(ix)==17)
ec <- sets$REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION
resp <- fit$tab[top==TRUE,gene]
ecresp <- intersect(resp,ec)
net <- readRDS("cache/反推.rds"); act <- net$act;lr <- net$lr;tk <- net$tk
f <- readRDS("cache/受体共检.rds"); q <- readRDS("cache/图表.rds");s <- readRDS("cache/空间结果.rds")
stopifnot(sum(fit$tab$top)==632,nrow(fit$tab)==12626,sum(fit$tab$adj.P.Val<.05)==0,nrow(en)==4388,length(ecresp)==14,nrow(q$t0)==8)
raw <- readRDS(file.path(f2,"cache/Fib_raw.rds"))$x;hh <- readRDS(file.path(f2,"cache/Fib_h.rds"))$d
stopifnot(identical(hh$cell,colnames(raw)))
for(id in fit$ids){
 j <- which(hh$pid==id & at$map$Fib[hh$cl]=="COL11A1")
 stopifnot(all(rowSums(raw[,j,drop=FALSE])==v$pb[,id]))
}
lt <- readRDS(ltfile)
x <- lt[net$bg,act$L]
for(arg in c("all","ecm")){
 y <- as.numeric(net$bg%in%if(arg=="all")resp else ecresp)
 stopifnot(max(abs(cor(y,x)-act[[paste0(arg,"_pearson")]]))<1e-7,
 max(abs(act[[paste0(arg,"_aupr")]]-mean(y)-act[[paste0(arg,"_aupr_corrected")]]))<1e-7)
}
yy <- readRDS("cache/F3单细胞.rds")
mk <- c("DCN","LUM","COL1A1","COL1A2","PTPRC","CD3D","LYZ","CD68","EPCAM","PECAM1","CD3E","TRAC","CD8A","CD8B","NKG7","GNLY","GZMA","GZMB")
good <- colSums(yy$Y[mk[1:4],])>=2&colSums(yy$Y[mk[-(1:4)],])==0
mat <- as.matrix(yy$Y[unique(c(lr[eligible==TRUE,R],ecresp)),])>0

for(i in 1:nrow(q$t0)){
 w <- q$t0[i]
 genes <- c(strsplit(w$R,"+",fixed=TRUE)[[1]],w$gene)
 jj <- intersect(yy$id[good&colSums(mat[genes,,drop=FALSE])==length(genes)],ix[a$det[w$L,ix]>0])
 stopifnot(length(jj)==w$nco,match(w$gene,net$bg[order(-x[,w$L],net$bg)])==w$rank)
}
for(id in unique(s$sp$pid)){
 bb <- s$sp[pid==id]; ob <- readRDS(paste0("cache/",id,"_ST.rds"))
 stopifnot(identical(colnames(ob$x),bb$barcode),all(colSums(ob$x)==bb$umi))
 t1 <- log1p(ob$x["CD8A",]*1e4/bb$umi)*(colSums(ob$x[c("CD3D","CD3E","TRAC"),])>0)
 score <- colMeans(log1p(sweep(as.matrix(ob$x[ecresp,]),2,bb$umi,"/")*1e4))
 stopifnot(max(abs(score-bb$ECM))<1e-8,max(abs(t1-bb$cd8norm))<1e-8)
 inn <- bb[zone=="inner"];out <- bb[zone=="outer"]
 xy <- cbind(bb$array_row*sqrt(3),bb$array_col)
 kn <- RANN::nn2(xy,k=7)
 hood <- kn$nn.idx[,2:7]; hood[kn$nn.dists[,2:7]>2.001] <- NA_integer_
 adj <- function(x)rowSums(matrix(x[hood],ncol=6),na.rm=TRUE)
 hi <- bb$Epi>=quantile(bb$Epi,.75)&bb$Epi>0
 core <- hi&adj(hi)>=2
 outer <- !hi&adj(core)>0
 inner <- core&adj(outer)>0
 stopifnot(all(outer==(bb$zone=="outer")),all(inner==(bb$zone=="inner")))
 val <- q$ob[pid==id]
 stopifnot(abs(mean(score[outer])/mean(score[inner])-val$ECMratio)<1e-8,
           abs(mean(t1[outer])/mean(t1[inner])-val$CD8ratio)<1e-8)
 cat(id,nrow(bb),nrow(inn),nrow(out),"\n")
}
stopifnot(nrow(s$sp)==13850,sum(q$ob$ECMratio>1)==3)
capture.output(list(R=R.version.string, packages=loadedNamespaces()),sapply(c("nichenetr","CellChat","limma","edgeR","fgsea","msigdbr","rhdf5","RANN"),function(p)as.character(packageVersion(p))),file="checks/运行版本.txt")
old <- "checks/原M图版本/图表.rds"
if(file.exists(old)){
 prior <- readRDS(old)
 stopifnot(identical(prior$t0[,.(L,R,gene,rank,nco)],q$t0[,.(L,R,gene,rank,nco)]),isTRUE(all.equal(prior$ob,q$ob[,names(prior$ob),with=FALSE],check.attributes=FALSE)))
}
stopifnot(setequal(unique(s$sp$zone),c("core","outer","inner","other")))
cat("PASS. Pseudobulk, activities, subunits, joint evidence, spatial scores and adjacency.\n")

stopifnot(identical(q$ob$pathology,c("MPR","NMPR","NMPR","NMPR")),identical(q$ob$letter,c("C","A","B","D")))
ix0 <- fread("tables/N_统一色阶.csv")
stopifnot(nrow(ix0)==501,all(diff(ix0$score)>0),all(diff(ix0$CD8)>0),sum(fread("tables/N_截色核查.csv")$spots)==13850)
cat("PASS. spatial grouping, shared color limits, original numerical results.\n")
})
gc()
setwd(file.path(Sys.getenv("LUAD_ROOT"),"analysis/Figure3/response"))
src3 <- c(list.files("tables",full.names=TRUE),file.path("../tables",c("全部关联和区间.csv","全部64项组间关联差异.csv","谱系状态表达和检出.csv","M4_配对差值.csv","M4_配对全基因排序.csv.gz","患者级整合数据.csv","程序及单基因覆盖.csv","Mast_患者原始值.csv","T_患者原始值.csv","Fib_患者原始值.csv")))
stopifnot(all(file.copy(src3,file.path(export3,"tables"),overwrite=TRUE)))
file.copy("checks/运行版本.txt",file.path(export3,"scripts"),overwrite=TRUE)
