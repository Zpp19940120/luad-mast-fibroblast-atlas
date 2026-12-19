if (!nzchar(Sys.getenv("LUAD_ROOT"))) stop("Set LUAD_ROOT or use pipeline.py")
root <- file.path(Sys.getenv("LUAD_ROOT"),"analysis/Figure2")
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

if(Sys.getenv("F2_REBUILD","0")=="1"){

local({
set.seed(seed)

ann <- fread(file.path(atlas,"tables/TSNE及逐细胞注释.csv.gz"),select=c("cell","pid","type","group","batch"))
stopifnot(!anyDuplicated(ann$cell), nrow(ann)==sum(pat$n))
q <- readRDS(file.path(atlas,"cache/66例/pca.rds"))
genes <- q$genes
stopifnot(length(genes)>10000)
rm(q)
allm <- list()
for(pid0 in pat$pid){
 path <- file.path(if(as.integer(sub("P","",pid0))<=20) file.path(atlas,"cache") else scratch,paste0(pid0,".rds"))
 rec <- readRDS(path)
 d <- ann[pid==pid0 & type %in% families]
 a <- rec$x[,d$cell,drop=FALSE]
 d[,umi:=as.numeric(colSums(a))]
 d[,detected:=as.numeric(colSums(a>0))]
 a <- a[intersect(rownames(a),genes),,drop=FALSE]
 a <- sparseMatrix(i=match(rownames(a),genes)[a@i+1L],p=a@p,x=a@x,dims=c(length(genes),ncol(a)),dimnames=list(genes,d$cell))
 allm[[pid0]] <- list(d=d,a=a)
 message(pid0," ",ncol(a))
}
for(key in names(families)){
 dl <- rbindlist(lapply(allm,function(l)l$d[type==families[[key]]]))
 X <- do.call(cbind,lapply(allm,function(l)l$a[,l$d$type==families[[key]],drop=FALSE]))
 stopifnot(identical(colnames(X),dl$cell))
 saveRDS(list(x=X,d=dl),paste0("cache/",key,"_raw.rds"),compress=FALSE)
 message(key," ",ncol(X))
}
})
gc()

local({
set.seed(seed)

args <- character()
for(key in if(length(args)) args else names(families)){
 stopifnot(key %in% names(families))
 msg <- function(...) message(Sys.time()," ",key," ",...)
 set.seed(seed)
 rec <- readRDS(paste0("cache/",key,"_raw.rds"))
 x <- rec$x
 d <- rec$d
 rm(rec)
 x@x <- log1p(x@x*rep(10000/d$umi,diff(x@p)))
 good <- !grepl("^MT-|^RP[SL][0-9]|^ENSG|^HB[AB]|^IG[HLK][VDJC]|^TR[ABGD][VJ]|^MALAT1$|^XIST$|^RPS4Y|^HSP[AB]|^DNAJB1$|^FOS[B]?$|^JUN[B]?$",rownames(x))
 hv <- rbindlist(lapply(unique(d$pid),function(id){
  ii <- which(d$pid==id)
  if(length(ii)<40)return(NULL)
  m <- x[,ii,drop=FALSE]
  avg <- rowMeans(m)
  v <- rowMeans(m^2)-avg^2
  k <- which(good & avg>.015 & v>0)
  if(length(k)<150)return(NULL)
  fit <- loess(log(v[k])~log(avg[k]),span=.32)
  u <- head(k[order(resid(fit),decreasing=TRUE)],1200)
  data.table(gene=rownames(x)[u],r=seq_along(u))
 }))[,.(freq=.N,m=mean(r)),by=gene][order(-freq,m)]
 hv <- hv[gene %in% rownames(x)[rowMeans(x>0)>.005]]
 fwrite(hv,paste0("checks/",key,"_HVG.csv"))
 z <- t(as.matrix(x[head(hv$gene,1500),]))
 z <- scale(z)
 z[z>8] <- 8
 msg("PCA ",ncol(z))
 pc <- irlba::prcomp_irlba(z,n=25,center=FALSE,scale.=FALSE,work=60,tol=.0001)$x
 rm(z);gc()
 msg("Harmony")
 h <- harmony::RunHarmony(pc,data.frame(batch=d$batch,pid=d$pid),c("batch","pid"),theta=c(2,1),nclust=if(key=="Mast")25 else 50,max_iter=10,ncores=4,verbose=FALSE)
 u <- h/sqrt(rowSums(h^2))
 msg("KNN")
 nn <- RcppHNSW::hnsw_knn(u,k=91,M=16,ef_construction=130,ef=125,n_threads=6,verbose=FALSE)
 ix <- nn$idx
 ds <- nn$dist
 for(j in which(ix[,1]!=seq_len(nrow(ix)))){
   w <- head(which(ix[j,]!=j),90);ix[j,2:91]<-ix[j,w];ds[j,2:91]<-ds[j,w]
 }
 ix <- ix[,-1]; ds <- ds[,-1]
 stopifnot(all(ix!=seq_len(nrow(ix))))
 msg("Louvain")
 edges <- cbind(rep(seq_len(nrow(ix)),30),as.vector(ix[,1:30]))
 graph <- igraph::graph_from_edgelist(edges,directed=FALSE)
 graph <- igraph::simplify(igraph::set_edge_attr(graph,"weight",value=exp(-as.vector(ds[,1:30])/median(ds[,30]))),edge.attr.comb="sum")
 set.seed(seed)
 cl <- igraph::membership(igraph::cluster_louvain(graph,resolution=c(Mast=.55,Fib=.65,T=.65)[[key]]))
 d[,cl:=match(as.integer(cl),as.integer(names(sort(table(cl),decreasing=TRUE))))]
 print(table(d$cl))
 saveRDS(list(h=h,d=d,pc=pc),paste0("cache/",key,"_h.rds"),compress=FALSE)
 groups <- sparseMatrix(i=seq_len(nrow(d)),j=d$cl,x=1)
 sizes <- colSums(groups)
 sx <- as.matrix(x%*%groups)
 hits <- as.matrix((x>0)%*%groups)
 mk <- rbindlist(lapply(seq_along(sizes),function(i){
  avg <- sx[,i]/sizes[i]; ref <- (rowSums(sx)-sx[,i])/(ncol(x)-sizes[i])
  det <- hits[,i]/sizes[i]; refdet <- (rowSums(hits)-hits[,i])/(ncol(x)-sizes[i])
  data.table(gene=rownames(x),cl=i,avg,ref,det,refdet,score=(avg-ref)*sqrt(pmax(0,det-refdet)/(avg+.01)))
 }))
 fwrite(mk,paste0("tables/",key,"_全基因标记.csv.gz"))
 mk1 <- mk[det>.08 & !grepl("^MT-|^RP[LS]",gene)][order(cl,-score),head(.SD,30),by=cl]
 fwrite(mk1,paste0("checks/",key,"_top.csv"))
 tmp <- d[,.(N=.N,pts=uniqueN(pid),maxfrac=round(max(table(pid))/.N,2),med=median(as.numeric(detected))),by=cl][order(cl)]
 tmp <- merge(tmp,mk1[,.(markers=paste(head(gene,15),collapse=" ")),by=cl],by="cl")
 fwrite(tmp,paste0("checks/",key,"_概览.csv"))
 msg("tSNE")
 base <- paste0("cache/",key)
 writeBin(as.integer(t(ix)-1),paste0(base,"_i.bin"))
 writeBin(as.double(t(ds)),paste0(base,"_d.bin"))
 writeBin(as.double(t(u)),paste0(base,"_u.bin"))
 py <- r"(
import os,sys
sys.path.insert(0,sys.argv[1])
os.environ["OPENBLAS_NUM_THREADS"]="2"
os.environ["OMP_NUM_THREADS"]="8"
import numpy as np
from openTSNE import affinity,initialization,TSNEEmbedding
b=sys.argv[2]
idx=np.fromfile(b+"_i.bin",dtype=np.int32).reshape(-1,90)
dist=np.fromfile(b+"_d.bin",dtype=np.float64).reshape(-1,90)
X=np.fromfile(b+"_u.bin",dtype=np.float64).reshape(len(idx),-1)
a=affinity.PrecomputedAffinities(affinity.joint_probabilities_nn(idx,dist,[30],n_jobs=8))
init=initialization.pca(X,random_state=20261218)
emb=TSNEEmbedding(init,a,negative_gradient_method="fft",n_jobs=8,random_state=20261218)
emb.optimize(n_iter=250,exaggeration=12,momentum=.5,inplace=True)
emb.optimize(n_iter=500,exaggeration=(2 if len(idx)>100000 else 1),momentum=.8,inplace=True)
assert np.isfinite(emb).all()
np.asarray(emb,dtype=np.float64).tofile(b+"_out.bin")
print(emb.kl_divergence)
)"
 pp <- paste0("checks/",key,"_tsne.py")
 writeLines(enc2utf8(py),pp,useBytes=TRUE)
 stopifnot(system2("python",c("-u",pp,shQuote(file.path(atlas,"cache/tsne_py")),shQuote(base)))==0)
 ts <- matrix(readBin(paste0(base,"_out.bin"),"double",n=nrow(d)*2),ncol=2,byrow=TRUE)
 stopifnot(nrow(ts)==nrow(d),all(is.finite(ts)))
 d[,":="(tSNE1=ts[,1],tSNE2=ts[,2])]
 saveRDS(d,paste0(base,"_ts.rds"))
 msg("Done")
}
})
gc()

local({
set.seed(seed)

probes <- list(Mast="KIT TPSAB1 TPSB2 CPA3 CTSD TXNIP FCER1G EGR1 HSPH1 KLF2 REL VEGFA NFKB1 ISG15 IFI6 STAT1 CXCR4 HLA-DRA C1QA LYZ TRAC CD3D CD3E DCN COL1A1 LUM MS4A1",
 Fib="DCN LUM COL1A1 COL1A2 CFD PTGDS TCF21 C7 C3 COL14A1 MMP11 COL11A1 CTHRC1 VCAM1 CYP1B1 CCL19 KIT TPSAB1 TPSB2 CPA3 CD3D CD3E TRAC PTPRC LYZ C1QA EPCAM KRT19 COL3A1 POSTN FN1 THBS2 SPARC LOX LOXL2 COL5A1",
 T="CD3D CD3E TRAC CD4 CD8A CD8B CD79A LYZ EPCAM TPSAB1 DCN GNLY NKG7 CCL5 PRF1 GZMB GZMH GZMA GZMK IFNG TCF7 CCR7 IL7R SELL CXCL13 PDCD1 LAG3 HAVCR2 TOX CTLA4 TIGIT FOXP3 IL2RA TNFRSF18 TRDC TRGC1 KLRB1 ITGAE CD69 ZNF683 CXCR6 ISG15 IFIT3 IFI6 MKI67 TOP2A HLA-DRA CD74 FCGR3A FGFBP2 GZMM")
for(k in names(probes)){
 rec <- readRDS(paste0("cache/",k,"_raw.rds"))
 g <- intersect(strsplit(probes[[k]]," ")[[1]],rownames(rec$x))
 p <- rec$x[g,,drop=FALSE]
 p@x <- log1p(p@x*rep(1e4/rec$d$umi,diff(p@p)))
 saveRDS(p,paste0("cache/",k,"_genes.rds"),compress=FALSE)
 message(k," ",length(g))
 rm(rec,p);gc()
}
})
gc()

local({
set.seed(seed)

map <- list(Mast=c("CTSD","EGR1","REL",NA,NA,"REL",NA,"ISG15",NA),
 Fib=c("CFD",NA,"C7","COL11A1","VCAM1",NA,"CFD",NA,"COL11A1",NA,NA,NA),
 T=c("CD8 GZMB","CD8 GZMK","FOXP3","CD4 IL7R","CD4 IL7R","CD4 CXCL13",NA,"CD8 GZMK","KLRB1","MX1"))
alltab <- list(); mtables <- list(); anno <- list()
for(k in names(map)){
 d <- readRDS(paste0("cache/",k,"_h.rds"))$d
 d[,state:=map[[k]][cl]]
 d[,key:=k]
 stopifnot(length(map[[k]])==max(d$cl))
 anno[[k]] <- d
 z <- unique(na.omit(map[[k]]))
 w <- merge(CJ(pid=pat$pid,state=z),d[!is.na(state),.(count=.N),by=.(pid,state)],all.x=TRUE)
 w[is.na(count),count:=0L]
 w <- merge(w,pat,by="pid")
 w[,total:=sum(count),by=pid]
 w[,":="(pct=100*count/total,tissue=100*count/n,key=k)]
 alltab[[k]] <- w
 b <- fread(paste0("tables/",k,"_全基因标记.csv.gz"))
 b <- merge(b,d[,.(N=.N),by=.(cl,state)],by="cl")
 v <- b[!is.na(state),.(avg=sum(avg*N)/sum(N),pct=100*sum(det*N)/sum(N)),by=.(gene,state)]
 v[,z:=as.numeric(scale(avg)),by=gene]
 v[!is.finite(z),z:=0]
 v[,key:=k]
 mtables[[k]] <- v
}
ann <- rbindlist(anno)
w <- rbindlist(alltab)
mm <- rbindlist(mtables)
fwrite(ann[,.(key,cl,state,pid,group,batch,cell,umi,detected)],"tables/三谱系分群纳排.csv.gz")
fwrite(ann[,.(cells=.N,patients=uniqueN(pid),max_patient_share=max(table(pid))/.N),by=.(key,cl,state)][order(key,cl)],"tables/细分簇审核表.csv")
fwrite(w,"tables/患者亚群丰度.csv")
fwrite(mm,"tables/各亚群标记表达.csv.gz")
lin <- dcast(ann[!is.na(state),.(cnt=.N),by=.(pid,key)],pid~key,value.var="cnt",fill=0)
lin <- merge(pat,lin,all.x=TRUE,by="pid")
for(k in names(map)) lin[is.na(get(k)),(k):=0L]
fwrite(lin,"tables/患者保留细胞数.csv")
library(stats)
summ <- function(d){
 a <- d[group=="MPR+",pct];b <- d[group=="NMPR",pct]
 r <- d[,.(y=rank(pct),nm=as.numeric(group=="NMPR"),ba=factor(batch))]
 fit <- lm(y~nm+ba,r)
 list(ref_n=length(a),nm_n=length(b),ref=median(a),nm=median(b),
      dmean=mean(b)-mean(a),p=wilcox.test(b,a,exact=FALSE)$p.value,
      adj_rank=unname(coef(fit)[2]),adj_p=unname(summary(fit)$coefficients[2,4]))
}
res <- rbindlist(lapply(c("20","10","40","no_pCR","tissue"),function(tag){
 y <- if(tag=="tissue") copy(w)[,pct:=tissue] else if(tag=="no_pCR") w[total>=20 & pathology!="pCR"] else w[total>=as.numeric(tag)]
 a <- y[,summ(.SD),by=.(key,state)]
 a[,":="(setting=tag,q=p.adjust(p,"BH"),adj_q=p.adjust(adj_p,"BH"))];a
}))
fwrite(res,"tables/患者间病理分组对比与敏感性.csv")
print(res[setting=="20",.(key,state,ref_n,nm_n,ref=round(ref,2),nm=round(nm,2),p=signif(p,3),q=signif(q,2),adj_p=signif(adj_p,2))])
fwrite(w[total>=20,.(patients=.N,med=median(pct),avg=mean(pct)),by=.(study,key,state,group)],"tables/各研究患者构成.csv")
org <- fread(file.path(atlas,"tables/患者细胞组成.csv"))
freq <- dcast(org,pid~type,value.var="pct")
cln <- copy(lin)
for(k in names(map))cln[,(k):=100*get(k)/n]
cln <- merge(cln,freq[,.(pid,Endothelial,Mural)],by="pid")
ls0 <- c(names(map),"Endothelial","Mural")
cr <- function(a,b){
 ok <- is.finite(a)&is.finite(b)
 if(sum(ok)<5 || sd(a[ok])==0 || sd(b[ok])==0)return(list(n=sum(ok),rho=NA_real_,p=NA_real_))
 h <- cor.test(a[ok],b[ok],method="spearman",exact=FALSE)
 list(n=sum(ok),rho=as.numeric(h$estimate),p=h$p.value)
}
broad <- rbindlist(lapply(combn(ls0,2,simplify=FALSE),function(z){
 cln[,cr(get(z[1]),get(z[2])),by=group][,":="(x=z[1],y=z[2])]
}))
broad[,q:=p.adjust(p,"BH"),by=group]
fwrite(broad,"tables/排除混合簇后谱系相关.csv")
print(broad[group=="NMPR"])
st <- lapply(map,function(v)unique(na.omit(v)))
pairs <- rbindlist(lapply(combn(names(map),2,simplify=FALSE),function(u)CJ(x=st[[u[1]]],y=st[[u[2]]])))
pairs <- rbind(pairs,CJ(x=c(st$Mast,st$Fib),y=c("Endothelial","Mural")))
spec <- list()
for(cut in c(20,10,40,0)){
 tmp <- copy(w)
 if(cut==0) tmp[,pct:=tissue] else tmp[total<cut,pct:=NA_real_]
 mat <- merge(dcast(tmp,pid~state,value.var="pct"),cln[,.(pid,group,Endothelial,Mural,batch,study)],by="pid")
 if(cut==20) rawmat <- mat
 spec[[as.character(cut)]] <- rbindlist(lapply(seq_len(nrow(pairs)),function(j){
  xx <- pairs$x[j];yy <- pairs$y[j]
  mat[,cr(get(xx),get(yy)),by=group][,":="(x=xx,y=yy,threshold=cut)]
 }))
}
co <- rbindlist(spec)
co[,q:=p.adjust(p,"BH",n=nrow(pairs)),by=.(group,threshold)]
fwrite(co,"tables/各亚群跨谱系相关及敏感性.csv")
print(co[threshold==20 & group=="NMPR"][order(p)][1:12])
saveRDS(list(map=map,st=st,w=w,mm=mm,res=res,broad=broad,co=co,rawmat=rawmat,cln=cln,pairs=pairs),"cache/统计.rds")
})
gc()

local({
set.seed(seed)

a <- readRDS("cache/统计.rds")
r <- copy(a$rawmat)
pairs <- copy(a$pairs)
stopifnot(nrow(pairs)==88L)
set.seed(seed+334)
B <- 10000
blocks <- 20
rs <- function(x,y)cor(x,y,method="spearman")
res <- list(); ds <- list(); dirs <- list()
for(j in seq_len(nrow(pairs))){
 u <- pairs$x[j]; v <- pairs$y[j]
 q <- r[is.finite(get(u)) & is.finite(get(v)),.(xx=get(u),yy=get(v),group,batch,study)]
 tmp <- q[,{
   cc <- cor.test(xx,yy,method="spearman",exact=FALSE)
   H <- model.matrix(~factor(batch))
   ar <- cor(lm.fit(H,rank(xx))$residuals,lm.fit(H,rank(yy))$residuals)
   loo <- sapply(seq_along(xx),function(i)rs(xx[-i],yy[-i]))
   .(n=.N,rho=as.numeric(cc$estimate),p=cc$p.value,adjusted=ar,loo_min=min(loo),loo_max=max(loo))
 },by=group]
 tmp[,":="(x=u,y=v,family="fractions")]
 res[[j]] <- tmp
 dirs[[j]] <- q[,.(x=u,y=v,n=.N,rho=if(.N>=5)rs(xx,yy) else NA_real_),by=.(study,group)]
 dif <- tmp[group=="NMPR",rho]-tmp[group=="MPR+",rho]
 z <- q$group=="NMPR"
 nul <- unlist(lapply(seq_len(blocks),function(ib){
 perm <- matrix(z,nrow=length(z),ncol=B)
 for(id in split(seq_along(z),q$batch)){
   if(length(unique(z[id]))==1)next
   perm[id,] <- matrix(z[id][(order(col(perm[id,,drop=FALSE]),runif(length(id)*B))-1L) %% length(id) + 1L],length(id),B)
 }
 cp <- function(ind){
  rk <- function(x){
    m <- matrix(rep(x,B)[ind],ncol=B)
    y <- matrixStats::colRanks(m,ties.method="average",preserveShape=TRUE)
    y-(nrow(m)+1)/2
  }
  xx <- rk(q$xx); yy <- rk(q$yy)
  colSums(xx*yy)/sqrt(colSums(xx^2)*colSums(yy^2))
 }
 cp(perm)-cp(!perm)
 }))
 ds[[j]] <- data.table(x=u,y=v,delta=dif,nperm=sum(is.finite(nul)),p=(1+sum(abs(nul)>=abs(dif)-1e-12,na.rm=TRUE))/(1+sum(is.finite(nul))),family=tmp$family[1])
}
eff <- rbindlist(res)
eff[,q:=p.adjust(p,"BH"),by=.(group,family)]
ref <- merge(eff,a$co[threshold==20],by=c("x","y","group"))
stopifnot(max(abs(ref$rho.x-ref$rho.y))<1e-9, max(abs(ref$q.x-ref$q.y))<1e-9)
diffs <- rbindlist(ds)
diffs[,q:=p.adjust(p,"BH"),by=family]
fwrite(eff,"tables/跨谱系与功能相关.csv")
fwrite(diffs,"tables/组间相关差异分层置换.csv")
fwrite(rbindlist(dirs),"tables/各研究亚群相关方向.csv")
fwrite(r,"tables/相关分析宽表.csv")
print(eff[q<.05])
print(diffs[order(q)][1:4])
saveRDS(list(eff=eff,diffs=diffs,r=r),"cache/共现.rds")
})
gc()

local({
set.seed(seed)

s <- readRDS("cache/统计.rds")
cross <- list();test <- list()
for(k in names(s$map)){
 d <- readRDS(paste0("cache/",k,"_h.rds"))$d
 d[,state:=s$map[[k]][cl]]
 x <- readRDS(paste0("cache/",k,"_genes.rds"))
 stopifnot(identical(d$cell,colnames(x)))
 gm <- function(g,t=2L) as.numeric(colSums(x[intersect(rownames(x),strsplit(g," ")[[1]]),,drop=FALSE]>0)>=t)
 d[,":="(M=gm("TPSAB1 TPSB2 KIT CPA3"),F=gm("COL1A1 LUM DCN"),Tcell=gm("CD3D TRAC CD3E"),My=gm("C1QA LYZ"))]
 cross[[k]] <- d[,.(n=.N,key=k,Mast=mean(M),Fib=mean(F),T=mean(Tcell),Myeloid=mean(My)),by=.(cl,state)]
 if(k=="Mast")d[,keep:=M>0 & !(F+Tcell+My>0)]
 if(k=="Fib")d[,keep:=F>0 & !(M+Tcell+My>0)]
 if(k=="T")d[,keep:=Tcell>0 & gm("LYZ DCN TPSAB1 CD79A EPCAM")==0]
 z <- d[keep==TRUE & !is.na(state)]
 u <- merge(CJ(pid=pat$pid,state=s$st[[k]]),z[,.(num=.N),by=.(pid,state)],all.x=TRUE,by=c("pid","state"))
 u[is.na(num),num:=0]
 u[,tot:=sum(num),by=pid];u[,pct:=100*num/tot]
 test[[k]] <- u[tot>=20]
 if(k=="T"){
  d[,":="(treg=gm("FOXP3",1)*gm("IL2RA CTLA4 TIGIT TNFRSF18",1),
            cd8k=gm("CD8A CD8B",1)*gm("GZMK",1))]
  y <- d[keep==TRUE,.(den=.N,FOXP3_gate=mean(treg)*100,CD8K_gate=mean(cd8k)*100),by=.(pid,group)]
  fwrite(y,"checks/独立标记门控.csv")
  print(y[,.(Treg=median(FOXP3_gate),CD8K=median(CD8K_gate)),by=group])
 }
}
fwrite(rbindlist(cross),"checks/跨谱系共检出.csv")
u <- merge(rbindlist(test),pat,by="pid")
res <- u[,.(ref=median(pct[group=="MPR+"]),nm=median(pct[group=="NMPR"]),p=wilcox.test(pct~group,exact=FALSE)$p.value),by=state]
res[,q:=p.adjust(p,"BH")]
print(res[order(p)])
fwrite(res,"checks/严格标记过滤后组间对比.csv")
v <- merge(dcast(u,pid+group~state,value.var="pct"),y,by=c("pid","group"))
print(v[,.(rho_M_CD4=cor(ISG15,`CD4 IL7R`,use="complete.obs",method="spearman"),rho_F_CD8K=cor(C7,CD8K_gate,use="complete.obs",method="spearman")),by=group])
fwrite(v,"checks/严格门控后的患者数据.csv")
})
gc()

local({
set.seed(seed)

a <- readRDS("cache/统计.rds")
rr <- readRDS("cache/共现.rds")
z <- copy(a$rawmat)
stopifnot(!anyDuplicated(z$pid),setequal(z$pid,pat$pid))
v <- c("ISG15","COL11A1","FOXP3")
L <- rbindlist(lapply(v[-1],function(nm){
  data.table(z[,.(pid,study,batch,group)],x=z$ISG15,y=z[[nm]],target=nm)[is.finite(x)&is.finite(y)]
}))
Lstat <- rr$eff[x=="ISG15" & y %in% v[-1]]
for(i in seq_len(nrow(Lstat))){
 li <- Lstat[i];dd <- L[target==li$y & group==li$group]
 stopifnot(nrow(dd)==li$n,abs(cor(dd$x,dd$y,method="spearman")-li$rho)<1e-10)
}
fwrite(L,"tables/L_配对患者散点.csv")
fwrite(Lstat,"tables/L_组内关联.csv")
fwrite(rr$diffs[x=="ISG15" & y%in%v[-1]],"tables/L_组间相关差异.csv")
sets <- list(ECM=c("COL1A1","COL1A2","COL3A1","COL5A1","FN1","POSTN","THBS2","SPARC","LOX","LOXL2"),
             Treg=c("CTLA4","TIGIT","TNFRSF18"),
             Exhaustion=c("PDCD1","HAVCR2","LAG3","TIGIT","TOX"))
hm <- strsplit("ACVR1 APC ARID4B BCAR3 BMP2 BMPR1A BMPR2 CDH1 CDK9 CDKN1C CTNNB1 ENG FKBP1A FNTA FURIN HDAC1 HIPK2 ID1 ID2 ID3 IFNGR2 JUNB KLF10 LEFTY2 LTBP2 MAP3K7 NCOR2 NOG PMEPA1 PPM1A PPP1CA PPP1R15A RAB31 RHOA SERPINE1 SKI SKIL SLC20A1 SMAD1 SMAD3 SMAD6 SMAD7 SMURF1 SMURF2 SPTBN1 TGFB1 TGFBR1 TGIF1 THBS1 TJP1 TRIM33 UBE2D3 WWTR1 XIAP"," ")[[1]]
fib <- readRDS("cache/Fib_raw.rds")$x
sets$TGFB <- intersect(hm,rownames(fib))
stopifnot(length(hm)==54L,length(sets$TGFB)==52L,length(intersect(sets$ECM,sets$TGFB))==0L)
fwrite(data.table(gene=hm,measured=hm %in% sets$TGFB,source="MSigDB M5896 Hallmark TGF beta"),"tables/M_TGFb覆盖.csv")
fwrite(rbindlist(lapply(names(sets),function(nm)data.table(program=nm,gene=sets[[nm]]))),"tables/M_程序基因.csv")
one <- function(k){
 d <- readRDS(paste0("cache/",k,"_h.rds"))$d
 xx <- readRDS(paste0("cache/",k,"_genes.rds"))
 stopifnot(identical(d$cell,colnames(xx)))
 if(k=="Fib"){
   stopifnot(identical(d$cell,colnames(fib)))
   tt <- fib[sets$TGFB,,drop=FALSE]
   tt@x <- log1p(tt@x*rep(1e4/d$umi,diff(tt@p)))
   xx <- rbind(xx[!rownames(xx) %in% rownames(tt),,drop=FALSE],tt)
 }
 d[,state:=a$map[[k]][cl]]
 fun <- function(label,genes,keep){
   stopifnot(all(genes %in% rownames(xx)))
   t <- d[which(keep),.(pid,cell,umi)]
   t[,score:=as.numeric(colMeans(xx[genes,cell,drop=FALSE]))]
   t[,.(program=label,ncell=.N,score=mean(score),meanDepth=mean(log1p(umi))),by=pid]
 }
 if(k=="Fib"){
  return(rbind(fun("ECM",sets$ECM,!is.na(d$state)),
               fun("TGFB",sets$TGFB,!is.na(d$state)),
               fun("TGFB_nonF3",sets$TGFB,!is.na(d$state)&d$state!="COL11A1"),
               fun("ECM_nonF3",sets$ECM,!is.na(d$state)&d$state!="COL11A1")))
 }
 ok <- colSums(xx[c("CD8A","CD8B"),]>0)>=1 & colSums(xx[c("CD3D","CD3E","TRAC"),]>0)>=2
 rbind(fun("Treg",sets$Treg,d$state=="FOXP3"),
       fun("Exhaustion",sets$Exhaustion,d$state%in%c("CD8 GZMK","CD8 GZMB") & ok),
       fun("Exhaustion_T1",sets$Exhaustion,d$state=="CD8 GZMB" & ok),
       fun("Exhaustion_T2",sets$Exhaustion,d$state=="CD8 GZMK" & ok))
}
scores <- rbind(one("Fib"),one("T"))
scores[,included:=ncell>=20]
fwrite(scores,"tables/M_细胞程序原始分及纳排.csv")
d <- merge(z[,.(pid,group,study,batch,ISG15,COL11A1,FOXP3)],dcast(scores[included==TRUE],pid~program,value.var="score"),by="pid",all.x=TRUE)
fwrite(d,"tables/M_各患者分析宽表.csv")
programs <- names(sets)
perm <- function(df){
 J <- df$group=="NMPR"; N <- length(J)
 lev <- split(seq_len(N),df$batch)
 B <- 2500
 ret <- unlist(lapply(seq_len(20),function(ib){
   Z <- matrix(J,N,B)
   for(ii in lev){
    m <- length(ii); if(length(unique(J[ii]))<2)next
    Z[ii,] <- matrix(J[ii][(order(col(Z[ii,,drop=FALSE]),runif(m*B))-1L)%%m+1L],m,B)
   }
   rc <- function(idx){
    rz <- function(value){
     mt <- matrix(rep(value,B)[idx],ncol=B)
     matrixStats::colRanks(mt,ties.method="average",preserveShape=TRUE)-(nrow(mt)+1)/2
    }
    p <- rz(df$x);q <- rz(df$y)
    colSums(p*q)/sqrt(colSums(p^2)*colSums(q^2))
   }
   rc(Z)-rc(!Z)
 }))
 ret[is.finite(ret)]
}
set.seed(seed+708)
result <- list();diffs <- list();perstudy <- list()
for(m in v)for(s in c(programs,"ECM_nonF3","TGFB_nonF3","Exhaustion_T1","Exhaustion_T2")){
 id <- paste(m,s,sep="_")
 df <- merge(d[is.finite(get(m)) & is.finite(get(s)),.(pid,group,batch,study,x=get(m),y=get(s))],scores[program==s,.(pid,meanDepth)],by="pid")
 res <- df[,{
  fit <- cor.test(x,y,method="spearman",exact=FALSE)
  mat <- model.matrix(~factor(batch)+rank(meanDepth))
  adj <- cor(lm.fit(mat,rank(x))$residuals,lm.fit(mat,rank(y))$residuals)
  loo <- sapply(seq_along(x),function(j)cor(x[-j],y[-j],method="spearman"))
  .(state=m,program=s,n=.N,rho=as.numeric(fit$estimate),p=fit$p.value,partial_source_depth=adj,min_loo=min(loo),max_loo=max(loo))
 },by=group]
 perstudy[[id]] <- df[,.(state=m,program=s,n=.N,rho=if(.N>=5)cor(x,y,method="spearman") else NA_real_),by=.(study,group)]
 result[[id]] <- res
 if(s %in% programs){
   obs <- res[group=="NMPR",rho]-res[group=="MPR+",rho]
   null <- perm(df)
   diffs[[id]] <- data.table(state=m,program=s,delta=obs,B=length(null),p=(1+sum(abs(null)>=abs(obs)-1e-12))/(1+length(null)))
 }
}
sub <- rbindlist(result)
sub[,family:=ifelse(program%in%programs,"primary","sensitivity")]
sub[,q:=p.adjust(p,"BH"),by=.(group,family)]
diffs <- rbindlist(diffs)
diffs[,q:=p.adjust(p,"BH")]
set.seed(seed+711)
boot <- function(xx,yy,B=5000L){
 n <- length(xx)
 jj <- matrix(sample.int(n,n*B,replace=TRUE),n,B)
 centr <- function(val)matrixStats::colRanks(matrix(val[jj],n,B),ties.method="average",preserveShape=TRUE)-(n+1)/2
 x <- centr(xx); y <- centr(yy)
 r <- colSums(x*y)/sqrt(colSums(x^2)*colSums(y^2))
 qq <- quantile(r,c(.025,.975),na.rm=TRUE,names=FALSE)
 c(qq,sum(is.finite(r)))
}
sub[,":="(lo=NA_real_,hi=NA_real_,boot_n=NA_real_)]
for(i in which(sub$family=="primary")){
 a0 <- sub[i]
 dat <- d[group==a0$group & is.finite(get(a0$state)) & is.finite(get(a0$program))]
 stopifnot(nrow(dat)==a0$n)
 bb <- boot(dat[[a0$state]],dat[[a0$program]])
 sub[i,":="(lo=bb[1],hi=bb[2],boot_n=bb[3])]
}
stopifnot(nrow(sub[family=="primary"])==24, nrow(diffs)==12, all(diffs$B==50000), !anyNA(sub[family=="primary",q]))
fwrite(sub,"tables/M_患者级功能程序相关及敏感性.csv")
fwrite(diffs,"tables/M_功能程序组间相关差异.csv")
fwrite(rbindlist(perstudy),"tables/M_各研究方向.csv")
print(sub[family=="primary",.(state,program,group,n,rho,p,q,partial_source_depth)])
print(sub[program=="ECM_nonF3" & state=="COL11A1"])
print(diffs)
saveRDS(list(L=L,Lstat=Lstat,M=sub[family=="primary"],Mdiff=diffs),"cache/LM新分析.rds")
})
gc()

local({
set.seed(seed)

library(ggplot2)
library(grid)
a <- readRDS("cache/统计.rds")
states <- a$st
st <- unlist(states,use.names=FALSE)
codes <- setNames(unlist(lapply(names(states),function(k)paste0(substr(k,1,1),seq_along(states[[k]])))),st)
cols <- setNames(c("#524079","#E37632","#0F8B88","#E73F62","#72BA28","#3283A6","#AA3844","#F2C81C","#3E5B85","#28B6D1","#780205","#72BA28","#E37632","#885287","#E29099"),st)
gp <- c("MPR+"="#3283A6","NMPR"="#E37632")

library(SeuratObject)
png(tempfile(fileext=".png"),width=210,height=297,units="mm",res=400,type="cairo",bg="white")
out <- list()
for(k in names(states)){
 d <- readRDS(paste0("cache/",k,"_ts.rds"))
 d[,state:=a$map[[k]][cl]]
 d <- d[!is.na(state)]
 ts <- as.matrix(d[,.(tSNE1,tSNE2)])
 rownames(ts) <- d$cell; colnames(ts) <- c("TSNE_1","TSNE_2")
 X <- readRDS(paste0("cache/",k,"_genes.rds"))[,d$cell,drop=FALSE]
 lev <- states[[k]]
 srt <- CreateSeuratObject(counts=CreateAssayObject(data=X,check.matrix=FALSE),project="LUAD",meta.data=data.frame(lineage=factor(d$state,levels=lev),row.names=d$cell))
 srt[["tsne"]] <- CreateDimReducObject(embeddings=ts,key="TSNE_",assay="RNA")
 xr <- range(ts[,1]);yr <- range(ts[,2])
 xr <- xr+c(-1,1)*.035*diff(xr);yr <- yr+c(-1,1)*.035*diff(yr)
 aspect <- diff(yr)/diff(xr)
 set.seed(seed)
 pick <- sample(d$cell)
 u <- SCP::CellDimPlot(srt=srt,cells=pick,group.by="lineage",reduction="tsne",theme_use="theme_blank",pt.size=c(Mast=5.2,Fib=3.9,T=2.5)[[k]],raster=TRUE,raster.dpi=c(1100,round(1100*aspect)),palcolor=unname(cols[lev]),show_stat=FALSE,legend.position="none",aspect.ratio=aspect,combine=FALSE)[[1]]
 if(length(u$layers)==3) u$layers[[1]] <- NULL
 u$scales$scales <- Filter(function(sc)!any(sc$aesthetics %in% c("fill","x","y")),u$scales$scales)
 u <- u+coord_fixed(xlim=xr,ylim=yr,expand=FALSE)+theme_void(base_family="Arial")+theme(legend.position="none",aspect.ratio=aspect,plot.margin=margin(0,0,0,0))+labs(title=NULL,subtitle=NULL,x=NULL,y=NULL)
 built <- ggplot_build(u)
 stopifnot(nrow(built$data[[2]])==nrow(d),all(toupper(built$plot$scales$get_scales("colour")$map(lev))==toupper(unname(cols[lev]))))
 labs <- d[,.(x=median(tSNE1),y=median(tSNE2),N=.N),by=state]
 labs[,":="(px=(x-xr[1])/diff(xr),py=(yr[2]-y)/diff(yr))]
 print(k);print(as.data.frame(labs));print(aspect)
 out[[k]] <- list(g=ggplotGrob(u),labs=labs,aspect=aspect,n=nrow(d))
 fwrite(d,paste0("tables/",k,"_tSNE及亚群.csv.gz"))
}
saveRDS(out,"cache/三个SCP图.rds",compress=FALSE)
dev.off()
writeLines(capture.output(list(R=R.version.string, packages=loadedNamespaces())),"checks/绘图环境.txt")
})
gc()
}

library(ggplot2)
library(grid)
a <- readRDS("cache/统计.rds")
states <- a$st
st <- unlist(states,use.names=FALSE)
codes <- setNames(unlist(lapply(names(states),function(k)paste0(substr(k,1,1),seq_along(states[[k]])))),st)
cols <- setNames(c("#524079","#E37632","#0F8B88","#E73F62","#72BA28","#3283A6","#AA3844","#F2C81C","#3E5B85","#28B6D1","#780205","#72BA28","#E37632","#885287","#E29099"),st)
gp <- c("MPR+"="#3283A6","NMPR"="#E37632")

emb <- readRDS("cache/三个SCP图.rds")
rr <- readRDS("cache/共现.rds")
eff <- rr$eff
lab <- setNames(c("CTSD","EGR1","REL","ISG15","CFD","C7","COL11A1","VCAM1","CD8 GZMB","CD8 GZMK","FOXP3 Treg","CD4 IL7R","CD4 CXCL13","KLRB1","MX1"),st)
genes <- list(Mast=c("TPSAB1 KIT","CTSD TXNIP","EGR1 HSPH1","REL NFKB1 VEGFA","ISG15 IFI6 STAT1"),
 Fib=c("DCN LUM","CFD TCF21","C7 C3 COL14A1","COL11A1 MMP11 CTHRC1","VCAM1 CYP1B1 CCL19"),
 T=c("CD3D CD8A CD4","GZMB ZNF683","GZMK EOMES","FOXP3 IL2RA","IL7R CCR7","CXCL13 MAF","KLRB1 SLC4A10","MX1 IFI6"))
gene_table <- rbindlist(lapply(names(genes),function(k){
 g <- strsplit(genes[[k]]," "); f <- unlist(g)
 m <- copy(a$mm[key==k & gene %in% f]);stopifnot(nrow(m)==length(f)*length(states[[k]]))
 m[,":="(col=match(gene,f),row=match(state,states[[k]]),section=rep(seq_along(g),lengths(g))[match(gene,f)])]
 m
}))
fwrite(gene_table,"tables/三谱系标记气泡表.csv")
fwrite(data.table(state=st,code=unname(codes),color=unname(cols),label=unname(lab)),"tables/亚群颜色和编号.csv")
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
axis <- function(x,y){
 ln(x,y,x+5.3,y);ln(x,y,x,y-5.3)
 ln(x+4.2,y-.42,x+5.3,y);ln(x+4.2,y+.42,x+5.3,y)
 ln(x-.42,y-4.2,x,y-5.3);ln(x+.42,y-4.2,x,y-5.3)
 txt(x+3.2,y+1.85,"t-SNE 1",6.3);txt(x-1.8,y-3.2,"t-SNE 2",6.3,rot=90)
}
out <- Sys.getenv("FIG2_OUT","checks/交付准备")
dir.create(file.path(out,"单图"),showWarnings=FALSE,recursive=TRUE)
bounds <- rbind(c(0,0,210,297),
 c(0,0,50.5,49.4),c(50,0,134,49.4),c(134,0,209,49.4),
 c(0,49,50.5,98.5),c(50,49,134,98.5),c(134,49,209,98.5),
 c(0,98,57.7,156.4),c(57,98,139,156.4),c(139,98,209,156.4),
 c(0,162.5,42.5,221.5),c(42.5,162.5,84.5,221.5),c(84,162.5,150.2,222),c(150.3,162.5,209,222),
 c(0,222,104.3,285.8),c(104.5,222,209,285.8))
for(panel in 0:15){
 bds <- bounds[panel+1,]+if(panel==0) 0 else c(-1,-1,1,1)
 fw <- bds[3]-bds[1];fh <- bds[4]-bds[2]
 pth <- if(panel==0) file.path(out,"Figure2.pdf") else file.path(out,"单图",paste0("Figure2",LETTERS[panel],".pdf"))
 cairo_pdf(pth,width=fw/25.4,height=fh/25.4,family="Arial",bg="white",fallback_resolution=500)
 grid.newpage()
 pushViewport(viewport(xscale=bds[c(1,3)],yscale=bds[c(4,2)]))
set.seed(20261218)
for(i in 1:3){
 if(panel!=0 && !panel%in%((3*i-2):(3*i)) && panel%%3!=0)next
 k <- names(states)[i];ss <- states[[k]];nr <- length(ss)
 y0 <- c(.7,49.7,98.7)[i]; y1 <- c(49.4,98.4,156.6)[i]
 e <- emb[[k]]
 tw <- c(49,49,56)[i];mid <- tw/2+1
 if(panel %in% c(0,3*i-2)){
 tag(2,y0,3*i-2,paste0(c("Mast cells","Fibroblasts","T cells")[i],"  (",format(e$n,big.mark=","),")"),mid+2,9.3)
 pw <- min(tw-1,(y1-y0-8)/e$aspect);ph <- pw*e$aspect
 px <- mid-pw/2; py <- y0+7.1+(y1-y0-8-ph)/2
 pushViewport(viewport(x=unit(px,"native"),y=unit(py,"native"),width=unit(pw,"mm"),height=unit(ph,"mm"),just=c("left","top")))
 grid.draw(e$g);popViewport()
 for(l in 1:nrow(e$labs)){
  dt <- e$labs[l];sub <- dt$state
  xx <- px+pw*dt$px; yy <- py+ph*dt$py
  if(sub=="MX1") {ln(xx,yy,xx+5,yy-4);xx<-xx+5;yy<-yy-4}
  if(sub=="ISG15"){ln(xx,yy,xx+3.5,yy+5);xx<-xx+3.5;yy<-yy+5}
  box(xx-2.45,yy-1.75,4.9,3.5,"#FFFFFFE6")
  txt(xx,yy,codes[sub],7.6)
 }
 axis(5.8,py+ph-3.4)
 }
 sx <- tw+2
 dx <- if(i<3)74 else 82; xe <- if(i<3)133 else 138
 if(panel %in% c(0,3*i-1))tag(sx,y0,3*i-1,"Marker expression",(dx+xe)/2)
 if(panel %in% c(0,3*i))tag(xe+2,y0,3*i,paste0("Within lineage (%)   n = ",a$res[setting=="20" & key==k,ref_n][1],", ",a$res[setting=="20" & key==k,nm_n][1]),(xe+209)/2+3,9.3)
 yt <- y0+10.6;yb <- y1-11.65;rh <- (yb-yt)/nr
 if(panel %in% c(0,3*i-1)){
 m <- gene_table[key==k]
 ww <- (xe-dx)/max(m$col)
 for(g in unique(m$section)){
  ii <- range(m[section==g,col])
  box(dx+(ii[1]-1)*ww+.08,yt-3.15,diff(ii)*ww+ww-.16,2.35,if(g==1)"#D9CC97" else cols[ss[g-1]])
 }
 for(j in seq_along(ss)){
  y <- yt+rh*(j-.5)
  box(sx+.3,y-1.25,2.5,2.5,cols[ss[j]])
  txt(sx+3.5,y,paste(codes[ss[j]],lab[ss[j]]),if(i==3)7.05 else 7.7,"left")
 }
 for(j in seq_len(nrow(m))){
  if(m$pct[j]<.1)next
  cir(dx+(m$col[j]-.5)*ww,yt+rh*(m$row[j]-.5),sqrt(m$pct[j]/100)*1.55,zpal[1+round(pmin(1,pmax(0,(m$z[j]+1.5)/3.8))*200)],"black",.36*sqrt(m$pct[j]/100))
 }
 box(dx,yt,xe-dx,yb-yt,NA,"black",.88)
 for(j in 1:max(m$col))txt(dx+ww*(j-.5)+.65,yb+1,unique(m[col==j,gene]),if(i<3)7.5 else 7.13,"right",53)
 }
 if(panel!=0 && panel!=3*i){
  if(panel%%3==0 && 3*i<panel){
   dat <- a$w[key==k & total>=20]
   invisible(runif(nrow(dat)))
  }
  next
 }
 l <- xe+9.2; r <- 195.4
 dat <- a$w[key==k & total>=20]
 limit <- if(i==3)max(60,ceiling(max(dat$pct)/20)*20) else 100
 xs <- function(v)l+v/limit*(r-l)
 tick <- seq(0,limit,if(limit==100)25 else 20)
 for(v in tick){ln(xs(v),yb,xs(v),yb+.65,"black",.65);txt(xs(v),yb+2.55,v,7.3)}
 txt(202.5,yt-1.6,"P value",7.8)
 for(j in seq_along(ss)){
  y <- yt+rh*(j-.5)
  txt(l-1.35,y,codes[ss[j]],7.6,"right")
  for(g in names(gp)){
   yy <- y+if(g=="MPR+")-rh*.213 else rh*.213
   v <- dat[state==ss[j] & group==g,pct];qt <- quantile(v,c(.25,.5,.75))
   cir(xs(v),yy+runif(length(v),-.135,.135)*rh,if(i==3).38 else .45,adjustcolor(gp[g],alpha.f=.65))
   ln(xs(qt[1]),yy,xs(qt[3]),yy,gp[g],2.6)
   ln(xs(qt[2]),yy-.92,xs(qt[2]),yy+.92,"black",1.05)
  }
  pval <- a$res[setting=="20" & state==ss[j],p]
  check_p <- wilcox.test(pct~group,data=dat[state==ss[j]],alternative="two.sided",exact=FALSE)$p.value
  stopifnot(length(pval)==1L,is.finite(pval),abs(pval-check_p)<1e-10)
  if(pval<.05)box(197.65,y-1.85,9.7,3.7,"#F8E288")
  txt(202.5,y,if(pval<.001)"<0.001" else sprintf("%.3f",pval),7.7)
 }
 ln(l,yb,r,yb);ln(l,yt,l,yb)
}
if(panel==0){
ly <- 159.2
txt(2.5,ly,"Detected (%)",7.8,"left")
for(j in 1:4){
 cir(15+j*11.1,ly,1.55*sqrt(j/4),"#3E5B85","black",.4)
 txt(17.4+j*11.1,ly,j*25,7.6,"left")
}
txt(70,ly,"Mean expr. (z)",7.8,"left")
grad(117,ly,24,zpal)
txt(c(101,132.5),ly,c("−1.5","2.3"),7.4)
for(j in 1:2){xx <- c(141,159)[j];cir(xx,ly,1.02,gp[j]);txt(xx+2.3,ly,names(gp)[j],8,"left")}
ln(176.5,ly,183,ly,gp[1],2.7);ln(179.6,ly-1.1,179.6,ly+1.1,"black",1.2)
txt(184.6,ly,"Median, IQR",7.8,"left")

}
ms <- states$Mast;fs <- states$Fib;tt <- states$T;vs <- c(ms,fs)
heat <- function(x0,y0,ww,hh,g,xx,yy,mode=1){
 cw <- ww/length(xx);rh <- hh/length(yy)
 for(i in seq_along(xx)){
  x1 <- x0+(i-.5)*cw
  box(x1-cw/2+.1,y0-2.1,cw-.2,1.72,cols[xx[i]])
  txt(x1,y0+hh+2.15,codes[xx[i]],7.6)
  for(j in seq_along(yy)){
   y1 <- y0+(j-.5)*rh
   a1 <- if(mode==1)eff[group==g & x==yy[j] & y==xx[i]] else eff[group==g & x==xx[i] & y==yy[j]]
   stopifnot(nrow(a1)==1,is.finite(a1$rho))
   a2 <- rr$diffs[x==a1$x & y==a1$y]
   fill <- rpal[1+round((pmin(.8,pmax(-.8,a1$rho))+.8)/1.6*200)]
   box(x1-cw/2,y1-rh/2,cw,rh,fill,"white",.72)
   if(a1$q<.05 && a1$rho>0)box(x1-cw/2+.16,y1-rh/2+.16,cw-.32,rh-.32,NA,"black",1.25)
   nr <- sprintf("%.2f",a1$rho)
   if(nr=="-0.00")nr <- "0.00"
   nr <- sub("^-","−",nr)
   stopifnot(grepl("^−?[01][.][0-9]{2}$",nr))
   label <- paste0(nr,if(a1$q<.05)"*" else if(a2$q<.05)"†" else "")
   fs0 <- if(mode==1)7.6 else 7.7
   sw <- convertWidth(grobWidth(textGrob(label,gp=gpar(fontfamily="Arial",fontsize=fs0))),"mm",valueOnly=TRUE)
   stopifnot(sw<cw-.65)
   txt(x1,y1,label,fs0)
  }
 }
 for(j in seq_along(yy)){
  y1 <- y0+(j-.5)*rh
  box(x0-2.1,y1-rh/2+.09,1.62,rh-.18,cols[yy[j]])
  txt(x0-2.8,y1,if(mode==1)codes[yy[j]] else paste(codes[yy[j]],lab[yy[j]]),if(mode==1)8.2 else 7.8,"right")
 }
 if(mode!=1){
  ln(x0+4*cw,y0-2.2,x0+4*cw,y0+hh,"black",.83)

 }
 box(x0,y0,ww,hh,NA,"black",.85)
}
for(i in 1:2){
 if(!panel%in%c(0,9+i)) next
 g <- names(gp)[i];shift <- (i-1)*41.8
 tag(1.9+shift,163.3,9+i,paste0("Mast–Fib  ",g," (",if(i==1)15 else 32,")"),25+shift,8.8)
 heat(10+shift,174,31.65,42.6,g,fs,ms)
}
lm2 <- readRDS("cache/LM新分析.rds")
stopifnot(nrow(eff)==176L,nrow(rr$diffs)==88L,length(tt)==7L,nrow(lm2$M)==24,nrow(lm2$Mdiff)==12)
if(panel%in%c(0,12)){
tag(85,163.3,12,"ISG15 mast cell associations",120,9.15)
fmt <- function(x) sub("^-","−",sprintf("%.2f",ifelse(abs(x)<.005,0,x)))
for(j in 1:2){
 nm <- c("COL11A1","FOXP3")[j]
 x0 <- c(91.1,124.4)[j];x2 <- x0+25
 yy <- 210.3;yt <- 175
 top <- c(90,36)[j]
 data1 <- lm2$L[target==nm]
 sp <- lm2$Lstat[y==nm][match(names(gp),group)]
 stopifnot(max(data1$x)<=16,max(data1$y)<=top)
 tx <- function(x)x0+1+x/16*(x2-x0-1.6)
 ty <- function(y)yy-.95-y/top*(yy-yt-1.25)
 txt((x0+x2)/2,172,c("F3  COL11A1 (%)","T3  FOXP3 (%)")[j],7.9)
 for(t in seq(0,16,4)){
    ln(tx(t),yy,tx(t),yy+.55)
    txt(tx(t),yy+2.25,t,6.9)
 }
 for(t in seq(0,top,length.out=4L)){
    ln(x0-.5,ty(t),x0,ty(t))
    txt(x0-.85,ty(t),t,6.85,"right")
 }
 ln(x0,yt,x0,yy);ln(x0,yy,x2,yy)
 ord <- order(data1$pid)
 cir(tx(data1$x[ord]),ty(data1$y[ord]),.72,adjustcolor(unname(gp[data1$group[ord]]),alpha.f=.80),"black",.33)
 for(ii in 1:2){
  xx <- x0-1.0+(ii-1)*14.9
  cir(xx,215.4,.74,gp[ii])
  txt(xx+1.35,215.4,paste0("ρ ",fmt(sp$rho[ii])),7.1,"left")
 }
}
txt(120,219.8,"M4  ISG15 mast cells (%)",8.05)
}
if(panel%in%c(0,13)){
tag(151,163.3,13,"Transcriptional programs",182.8,9.15)
xl <- 173.2; xr <- 206.4
xp <- function(z) xl+(z+1)*(xr-xl)/2
txt(165.5,171.85,"Score",7.55)
txt((xl+xr)/2,171.85,"ρ  (95% CI)",7.6)
ln(xp(0),174,xp(0),216.6,"black",.6,2)
for(i in 1:3){
 s <- c("ISG15","COL11A1","FOXP3")[i]
 yc <- 174+(i-.5)*14.2
 box(151.5,yc-6.85,1.25,13.70,cols[s])
 txt(155.7,yc,codes[s],7.6)
 for(j in 1:4){
   prog <- c("ECM","TGFB","Treg","Exhaustion")[j]
   y1 <- 174+((i-1)*4+j-.5)*42.6/12
   txt(xl-1.1,y1,c("ECM","TGF-β","Treg","CD8 exh.")[j],7.25,"right")
   mom <- lm2$M[state==s & program==prog][match(names(gp),group)]
   comp <- lm2$Mdiff[state==s & program==prog]
   stopifnot(nrow(mom)==2,nrow(comp)==1,all(is.finite(mom$lo)),all(mom$lo<=mom$rho & mom$rho<=mom$hi))
   for(ii in 1:2){
    yy <- y1+c(-.79,.79)[ii]
    ln(xp(mom$lo[ii]),yy,xp(mom$hi[ii]),yy,gp[ii],1.25)
    cir(xp(mom$rho[ii]),yy,.61,gp[ii],"black",.32)
    if(mom$q[ii]<.05){
      xx <- xp(mom$rho[ii])
      if(mom$rho[ii]>0)box(xx-.92,yy-.92,1.84,1.84,NA,"black",.85)
      txt(min(xr-1.1,xp(mom$hi[ii])+1.05),yy+.40,"*",8.35)
    }
   }
   if(comp$q<.05)txt(207.6,y1,"†",8)
 }
 if(i<3)ln(158.6,yc+7.1,xr,yc+7.1,"black",.65)
}
box(xl,174,xr-xl,42.6,NA,"black",.82)
for(t in c(-1,-.5,0,.5,1)){
 ln(xp(t),216.6,xp(t),217.25)
 txt(xp(t),219.05,sub("^-","−",as.character(t)),7.25)
}
}
for(i in 1:2){
 if(!panel%in%c(0,13+i))next
 g <- names(gp)[i];shift <- (i-1)*104
 tag(2+shift,222.6,13+i,paste0(g,"   T-cell co-occurrence"),57+shift,9.6)
 txt(c(46.5,85)+shift,231.9,c("Mast cells","Fibroblasts"),8.4)
 heat(27.5+shift,236.8,76,43.8,g,vs,tt,2)
}
if(panel==0){
txt(2.5,287.6,"Spearman ρ",8.3,"left")
grad(45.5,287.6,34,rpal);txt(c(24.5,45.5,66),287.6,c("−0.8","0","0.8"),7.6)
txt(72,287.6,"*  Within-group q < 0.05",7.9,"left")
box(109,286.1,3.4,3,"#F1A7A1","black",1.07)
txt(114,287.6,"Positive ρ, q < 0.05",7.9,"left")
txt(147,287.6,"†  Between-group q < 0.05",7.9,"left")
txt(2.5,293.2,"M = mast cells     F = fibroblasts     T = T cells",7.9,"left")
txt(76,293.2,"CD8 exh. = exhaustion-related expression",7.9,"left")
txt(154,293.2,"n in C, F, I = MPR+, NMPR",7.9,"left")
}
popViewport()
dev.off()
}
