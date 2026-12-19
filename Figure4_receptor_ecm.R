if (!nzchar(Sys.getenv("LUAD_ROOT"))) stop("Set LUAD_ROOT or use pipeline.py")
root <- Sys.getenv("F4_HOME",file.path(Sys.getenv("LUAD_ROOT"),"analysis/Figure4/receptor"))
dir.create(root, recursive=TRUE, showWarnings=FALSE)
invisible(setwd(root))
f2 <- file.path(dirname(dirname(root)),"Figure2")
prev <- file.path(dirname(dirname(root)),"Figure3","response")
library(Matrix)
library(data.table)
setDTthreads(3)
options(width=150)
set.seed(20261221)
for(p in c("cache","checks","tables"))dir.create(p,showWarnings=FALSE)

outdir4 <- Sys.getenv("FIG4_OUT", file.path(root,"checks","plots"))
for(sub4 in c("scripts","单图","tables"))dir.create(file.path(outdir4,sub4),showWarnings=FALSE,recursive=TRUE)

if(Sys.getenv("FIG4_PLOT_ONLY")!="1")local({
root <- Sys.getenv("F4_HOME",file.path(Sys.getenv("LUAD_ROOT"),"analysis/Figure4/receptor"))
dir.create(root, recursive=TRUE, showWarnings=FALSE)
invisible(setwd(root))
f2 <- file.path(dirname(dirname(root)),"Figure2")
prev <- file.path(dirname(dirname(root)),"Figure3","response")
library(Matrix)
library(data.table)
setDTthreads(3)
options(width=150)
set.seed(20261221)
at <- readRDS(file.path(f2,"cache/统计.rds"))
old <- fread(file.path(prev,"tables/G_可评估患者.csv"))
ids <- readRDS(file.path(prev,"cache/全基因模型.rds"))$main$ids
ec <- fread(file.path(prev,"tables/I_14个ECM相关基因.csv"))$gene
rs <- readRDS(file.path(prev,"cache/全通路.rds"))
ms <- as.data.table(msigdbr::msigdbr(species="Homo sapiens",category="H"))
ex <- c(ec,"COL11A1","TGFB1","TGFBR1","TGFBR2","ADAM12")
sets <- list(TGF=setdiff(ms[gs_name=="HALLMARK_TGF_BETA_SIGNALING",gene_symbol],rs$REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION),
 Formation=rs$REACTOME_COLLAGEN_FORMATION,
 Assembly=rs$REACTOME_ASSEMBLY_OF_COLLAGEN_FIBRILS_AND_OTHER_MULTIMERIC_STRUCTURES,
 Degradation=rs$REACTOME_COLLAGEN_DEGRADATION,
 Matrix=rs$REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION,
 Proteases=rs$REACTOME_ACTIVATION_OF_MATRIX_METALLOPROTEINASES,
 IFN=ms[gs_name=="HALLMARK_INTERFERON_ALPHA_RESPONSE",gene_symbol])
gs <- c("ADAM12","TGFB1","TGFBR1","TGFBR2","SMAD7","TGFBI","SERPINE1","PMEPA1","CTGF","COL1A1","COL1A2","COL3A1","COL5A1","COL5A2","LOX","LOXL2","PCOLCE","FN1","POSTN","MMP2","MMP14","TIMP1","FAP","ACTA2","DCN","LUM","COL11A1","PLOD2","ITGAV","VCAN","ADAM19")
for(k in c("Mast","Fib")){
 h <- readRDS(file.path(f2,paste0("cache/",k,"_h.rds")))$d
 x <- readRDS(file.path(f2,paste0("cache/",k,"_raw.rds")))$x
 stopifnot(identical(h$cell,colnames(x)))
 h[,state:=at$map[[k]][cl]]
 kk <- which(h$state==if(k=="Mast")"ISG15" else "COL11A1")
 h <- h[kk];x <- x[,kk]
 h[,sub:=paste0(substr(k,1,1),match(state,at$st[[k]]))]
 if(k=="Mast")tgRaw <- as.numeric(x["TGFB1",])
 x@x <- log1p(x@x*rep(1e4/h$umi,diff(x@p)))
 if(k=="Mast"){
  mast <- h[,.(cell,pid,group,sub,umi)]
  mast[,raw:=tgRaw]
  mast[,TGFB1:=as.numeric(x["TGFB1",])]
  next
 }
 sets <- lapply(sets,function(g)intersect(setdiff(unique(g),ex),rownames(x)))
 print(lengths(sets))
 for(n in names(sets))h[,(n):=as.numeric(colMeans(x[sets[[n]],,drop=FALSE]))]
 gs <- intersect(gs,rownames(x))
 for(n in gs)h[,(n):=as.numeric(x[n,])]
}
h[,both:=as.numeric(TGFBR1>0&TGFBR2>0)]
h[,pos:=as.numeric(ADAM12>0)]
h[,found:=pid%in%ids]
h[,triple:=both*pos]
print(h[,.(n=.N,n20=sum(table(pid)>=20),mean=mean(ADAM12),pct=mean(pos),both=mean(both),triple=mean(triple)),by=sub])
f <- h[sub=="F3"]
print(f[,.N,by=.(pid,group,found)][N>=20,.N,by=.(group,found)])
print(mast[,.(n=.N,pt=uniqueN(pid),pct=mean(TGFB1>0)),by=sub])
print(f[,.(n=.N,pt=uniqueN(pid),umi=median(umi),TGF=mean(TGF),collagen=mean(Formation)),by=.(pos,both)])
fwrite(rbindlist(lapply(names(sets),function(s)data.table(program=s,gene=sets[[s]]))),"tables/评分基因.csv")
fwrite(h,"tables/成纤维逐细胞数据.csv.gz")
fwrite(mast,"tables/肥大细胞TGFB1检出.csv.gz")
saveRDS(list(h=h,mast=mast,sets=sets,gs=gs,ids=ids),"cache/F4.rds")
})
gc()

if(Sys.getenv("FIG4_PLOT_ONLY")!="1")local({
root <- Sys.getenv("F4_HOME",file.path(Sys.getenv("LUAD_ROOT"),"analysis/Figure4/receptor"))
dir.create(root, recursive=TRUE, showWarnings=FALSE)
invisible(setwd(root))
f2 <- file.path(dirname(dirname(root)),"Figure2")
prev <- file.path(dirname(dirname(root)),"Figure3","response")
library(Matrix)
library(data.table)
setDTthreads(3)
options(width=150)
set.seed(20261221)
v <- readRDS("cache/F4.rds")
h <- v$h; mast <- v$mast;gs <- v$gs;sets <- v$sets
f <- h[sub=="F3"]
f[,rec:=as.numeric(TGFBR1>0)+as.numeric(TGFBR2>0)]
f[,sn:=.I]
f <- f[,if(.N>=20).SD,by=pid]
ff <- f[both==1];ff[,dual:=pos];plan <- c("both","pos","dual")
L <- list();M <- list()
for(a in plan){
 g <- if(a=="dual")ff else f
 for(id in unique(g$pid)){
  r <- g[pid==id]
  i <- which(r[[a]]==1);j <- which(r[[a]]==0)
  if(min(length(i),length(j))<5) next
  dif <- abs(outer(log(r$umi[i]),log(r$umi[j]),"-"))
  wh <- which(dif<=log(1.1),arr.ind=TRUE)
  if(nrow(wh)<5) next
  ij <- wh[order(dif[wh]),,drop=FALSE]
  u <- rep(FALSE,length(i));w <- rep(FALSE,length(j));take <- logical(nrow(ij))
  for(k in seq_len(nrow(ij))){
    ii <- ij[k,1];jj <- ij[k,2]
    if(!u[ii]&&!w[jj]){take[k]<-TRUE;u[ii]<-TRUE;w[jj]<-TRUE}
  }
  if(sum(take)<5)next
  ix <- i[ij[take,1]];jx <- j[ij[take,2]]
  stopifnot(!anyDuplicated(c(ix,jx)))
  M[[paste(a,id)]] <- data.table(contrast=a,pid=id,high=r$cell[ix],low=r$cell[jx],umiH=r$umi[ix],umiL=r$umi[jx])
  vars <- c("umi","pos","both",names(sets),gs)
  A <- colMeans(r[ix,..vars]); B <- colMeans(r[jx,..vars])
  L[[paste(a,id)]] <- data.table(contrast=a,pid=id,group=r$group[1],discovery=r$found[1],pairs=length(ix),variable=vars,high=A,low=B,d=A-B)
 }
}
m <- rbindlist(M);res <- rbindlist(L)
stats <- res[,.(n=.N,cells=sum(pairs),up=sum(d>0),high=median(high),low=median(low),delta=median(d),avg=mean(d),p=if(all(d==0))1 else wilcox.test(d,exact=length(d)<10 && all(d!=0) && !anyDuplicated(abs(d)))$p.value),by=.(contrast,variable)]
stats[,kind:=ifelse(variable%in%names(sets),"program","gene")]
stats[,q:=p.adjust(p,"BH"),by=.(contrast,kind)]
print(stats[variable%in%c("umi","pos","both","ADAM12",names(sets))])
print(stats[contrast=="pos"][order(p)][1:12])
fwrite(m,"tables/细胞匹配.csv.gz");fwrite(res,"tables/患者内配对差值.csv");fwrite(stats,"tables/匹配比较统计.csv")
saveRDS(list(stats=stats,m=m,res=res),"cache/配对.rds")
m <- m[contrast=="pos"]
x <- readRDS(file.path(f2,"cache/Fib_raw.rds"))$x
stopifnot(all(c(m$high,m$low)%in%colnames(x)))
ind <- factor(m$pid)
design <- sparse.model.matrix(~ind-1)
u <- as.matrix(x[,m$high]%*%design);w <- as.matrix(x[,m$low]%*%design)
colnames(u)<-paste0(levels(ind),"_pos");colnames(w)<-paste0(levels(ind),"_neg")
y <- edgeR::DGEList(cbind(w,u))
patient <- factor(rep(levels(ind),2))
positive <- rep(0:1,each=ncol(w))
X <- model.matrix(~patient+positive)
keep <- rowSums(edgeR::cpm(y)>=1)>=ceiling(ncol(y)*.3)&rowSums(y$counts)>=15
y <- edgeR::calcNormFactors(y[keep,,keep.lib.sizes=FALSE])
vo <- limma::voom(y,X,plot=FALSE)
fit <- limma::eBayes(limma::lmFit(vo,X),robust=TRUE)
tab <- as.data.table(limma::topTable(fit,coef="positive",n=Inf,sort.by="none"),keep.rownames="gene")
tab <- tab[gene!="ADAM12"][order(-t)]
tab[,rank:=.I]
tab[,ECM:=gene%in%sets$Matrix]
fwrite(tab,"tables/F3_ADAM12配对全基因差异.csv")
print(tab[1:7]); print(tab[ECM==TRUE][1:8])
r <- setNames(tab$t,tab$gene)
rs <- readRDS(file.path(prev,"cache/全通路.rds"))
rs <- lapply(rs,function(g)setdiff(g,c("ADAM12","COL11A1",fread(file.path(prev,"tables/I_14个ECM相关基因.csv"))$gene)))
en <- fgsea::fgseaMultilevel(rs,r,minSize=15,maxSize=500,nproc=1,eps=1e-10)
setorder(en,pval)
fwrite(en,"tables/配对全通路富集.csv")
print(en[1:8,.(pathway,NES,pval,padj)])
print(en[grepl("^REACTOME_.*(MATRIX|COLLAGEN|TGF_BETA)",pathway),.(pathway,NES,pval,padj)])
})
gc()

if(Sys.getenv("FIG4_PLOT_ONLY")!="1")local({
root <- Sys.getenv("F4_HOME",file.path(Sys.getenv("LUAD_ROOT"),"analysis/Figure4/receptor"))
dir.create(root, recursive=TRUE, showWarnings=FALSE)
invisible(setwd(root))
f2 <- file.path(dirname(dirname(root)),"Figure2")
prev <- file.path(dirname(dirname(root)),"Figure3","response")
library(Matrix)
library(data.table)
setDTthreads(3)
options(width=150)
set.seed(20261221)
v <- readRDS("cache/F4.rds")
h <- v$h; mast <- v$mast;gs <- v$gs;sets <- v$sets
rs <- readRDS(file.path(prev,"cache/全通路.rds"))
genes <- fread("tables/F3_ADAM12配对全基因差异.csv")
en <- fread("tables/配对全通路富集.csv")
print(genes[,.(N=.N,up=sum(adj.P.Val<.05&logFC>0),down=sum(adj.P.Val<.05&logFC<0),min=min(logFC),max=max(logFC))])
print(genes[adj.P.Val<.05,.(gene,logFC,t)][1:20])
print(en[grepl("^REACTOME_COLLAGEN_(DEGRADATION|FORMATION)$",pathway),leadingEdge])
s0 <- list(Both=intersect(sets$Formation,sets$Degradation),Form=setdiff(sets$Formation,sets$Degradation),Degr=setdiff(sets$Degradation,sets$Formation))
for(n in names(s0)){
 print(n);print(genes[gene%in%s0[[n]],.(gene,t)][1:6])
}
s <- readRDS("cache/配对.rds")
ix <- s$m[contrast=="pos"]
x <- readRDS(file.path(f2,"cache/Fib_raw.rds"))$x
x <- x[,c(ix$high,ix$low)]
x@x <- log1p(x@x*rep(1e4/c(ix$umiH,ix$umiL),diff(x@p)))
tab <- rbindlist(lapply(names(s0),function(n){
 vals <- colMeans(x[s0[[n]],,drop=FALSE])
 ix[,.(program=n,d=mean(vals[.I]-vals[nrow(ix)+.I])),by=pid]
}))
print(tab[,.(n=.N,up=sum(d>0),med=median(d),p=wilcox.test(d,exact=FALSE)$p.value),by=program])
fwrite(tab,"tables/胶原形成与降解分解.csv")
fwrite(rbindlist(lapply(names(s0),function(n)data.table(program=n,gene=s0[[n]]))),"tables/胶原功能交集基因.csv")
sp <- readRDS(file.path(prev,"cache/空间结果.rds"))$sp
gr <- fread(file.path(prev,"tables/spatial_groups.csv"))
print(names(gr))
out <- list()
for(id in gr$pid){
 b <- readRDS(file.path(prev,paste0("cache/",id,"_ST.rds")))
 z <- sp[pid==id,.(pid,barcode,x,y,array_row,array_col,umi,zone)]
 g <- intersect(sets$Formation,rownames(b$x))
 X <- b$x[c("ADAM12",g),z$barcode]
 stopifnot(all(colnames(X)==z$barcode))
 X@x <- log1p(X@x*rep(1e4/z$umi,diff(X@p)))
 z[,ADAM12:=as.numeric(X["ADAM12",])]
 z[,Formation:=as.numeric(colMeans(X[g,]))]
 z[,bin:=ceiling(10*frank(umi,ties.method="first")/.N)]
 z[,ng:=length(g)]
 out[[id]] <- z
}
ss <- rbindlist(out)
print(ss[,.(n=.N,genes=ng[1],pct=mean(ADAM12>0),avg=mean(ADAM12),q=quantile(ADAM12,.95),q1=quantile(Formation,.05),q2=quantile(Formation,.95),H=mean(Formation[ADAM12>0]),L=mean(Formation[ADAM12==0])),by=pid])
zz <- ss[,.(n=.N,n1=sum(ADAM12>0),H=mean(Formation[ADAM12>0]),L=mean(Formation[ADAM12==0])),by=.(pid,bin)]
ab <- zz[is.finite(H+L),.(bins=.N,high=weighted.mean(H,n),low=weighted.mean(L,n)),by=pid]
print(ab)
fwrite(zz,"tables/切片测序量分层.csv")
fwrite(ab,"tables/各片胶原形成.csv")
fwrite(ss,"tables/切片空间表达.csv.gz")
saveRDS(list(ss=ss,ab=ab,tab=tab,s0=s0),"cache/组织.rds")
})
gc()

if(Sys.getenv("FIG4_PLOT_ONLY")!="1")local({
root <- Sys.getenv("F4_HOME",file.path(Sys.getenv("LUAD_ROOT"),"analysis/Figure4/receptor"))
dir.create(root, recursive=TRUE, showWarnings=FALSE)
invisible(setwd(root))
f2 <- file.path(dirname(dirname(root)),"Figure2")
prev <- file.path(dirname(dirname(root)),"Figure3","response")
library(Matrix)
library(data.table)
setDTthreads(3)
options(width=150)
set.seed(20261221)
v <- readRDS("cache/F4.rds")
h <- v$h; mast <- v$mast;gs <- v$gs;sets <- v$sets
s <- readRDS("cache/配对.rds");ss <- readRDS("cache/组织.rds")
r <- s$res
genes <- fread("tables/F3_ADAM12配对全基因差异.csv")
en <- fread("tables/配对全通路富集.csv")
gr <- fread(file.path(prev,"tables/spatial_groups.csv"))
stopifnot(all(h$sub=="F3"),all(mast$sub=="M4"))
a <- mast[,.(n=.N),by=.(k=pmin(raw,5))][order(k)]
a[,pct:=100*n/sum(n)]
b <- h[,.(n=.N,ADAM12=sum(pos),frac=mean(pos)),by=.(r1=as.integer(TGFBR1>0),r2=as.integer(TGFBR2>0))][order(r1+r2,-r1)]
targets <- fread(file.path(prev,"tables/L_8条候选路径与共检.csv"))[L=="TGFB1"&R=="TGFBR1+TGFBR2",gene]
mi <- s$m[contrast=="both"]
cc <- melt(h[match(c(mi$low,mi$high),cell)],id.vars="both",measure.vars=targets,variable.name="gene")[,.(n=.N,pct=100*mean(value>0),avg=mean(value)),by=.(both,gene)]
fwrite(a,"tables/A_M4配体计数.csv");fwrite(b,"tables/B_F3受体状态.csv");fwrite(cc,"tables/C_匹配F3预测靶点.csv")
fwrite(r[contrast=="dual"],"tables/LM_双受体F3配对.csv")
print(a);print(b);print(cc)
ci <- r[variable%in%c(names(sets),"ADAM12","COL1A1","COL5A1","FN1","LOX","TIMP1","VCAN","COL3A1","MMP14","MMP2"),{
 bo <- replicate(3000,median(sample(d,replace=TRUE)))
 .(lo=quantile(bo,.025),hi=quantile(bo,.975))
},by=.(contrast,variable)]
ci <- merge(ci,s$stats)
fwrite(ci,"tables/患者配对区间.csv")
x <- readRDS(file.path(f2,"cache/Fib_raw.rds"))$x
ix <- s$m[contrast=="pos"]
gl <- genes[adj.P.Val<.05,gene]
x <- x[gl,c(ix$high,ix$low)]
x@x <- log1p(x@x*rep(1e4/c(ix$umiH,ix$umiL),diff(x@p)))
eh <- as.matrix(x[,seq_len(nrow(ix))]-x[,nrow(ix)+seq_len(nrow(ix))])
hm <- sapply(sort(unique(ix$pid)),function(p)rowMeans(eh[,ix$pid==p,drop=FALSE]))
fwrite(as.data.table(hm,keep.rownames="gene"),"tables/G_表达差热图.csv")
ne <- c("COLLAGEN_BIOSYNTHESIS_AND_MODIFYING_ENZYMES","COLLAGEN_CHAIN_TRIMERIZATION","COLLAGEN_FORMATION","ASSEMBLY_OF_COLLAGEN_FIBRILS_AND_OTHER_MULTIMERIC_STRUCTURES","COLLAGEN_DEGRADATION","DEGRADATION_OF_THE_EXTRACELLULAR_MATRIX","EXTRACELLULAR_MATRIX_ORGANIZATION","SIGNALING_BY_TGF_BETA_RECEPTOR_COMPLEX")
ge <- en[match(paste0("REACTOME_",ne),pathway)]
ge[,label:=c("Biosynthesis","Trimerization","Formation","Fibril assembly","Degradation","ECM breakdown","ECM organization","TGF-β receptor")]
fwrite(ge,"tables/图示富集.csv")
rs <- readRDS(file.path(prev,"cache/全通路.rds"))
ec <- fread(file.path(prev,"tables/I_14个ECM相关基因.csv"))$gene
run <- rbindlist(lapply(c(3,5),function(i){
 hit <- genes$gene%in%setdiff(rs[[ge$pathway[i]]],c(ec,"COL11A1"))
 w <- abs(genes$t)*hit
 data.table(id=i,rank=genes$rank,hit=hit,es=cumsum(w/sum(w)-(!hit)/sum(!hit)))
}))
fwrite(run,"tables/富集曲线.csv")
lead <- lapply(ge$leadingEdge[c(3,5)],function(m)strsplit(m,"|",fixed=TRUE)[[1]])
print(intersect(lead[[1]],lead[[2]]))
print(ci[variable%in%names(sets),.(contrast,variable,lo,hi)])
print(range(run$es));print(quantile(hm,c(.02,.98)))
saveRDS(list(r=r,a=a,b=b,cc=cc,ci=ci,hm=hm,ge=ge,run=run,lead=lead,gr=gr,ss=ss,genes=genes),"cache/图4.rds")
})
gc()

local({
root <- Sys.getenv("F4_HOME",file.path(Sys.getenv("LUAD_ROOT"),"analysis/Figure4/receptor"))
dir.create(root, recursive=TRUE, showWarnings=FALSE)
invisible(setwd(root))
f2 <- file.path(dirname(dirname(root)),"Figure2")
prev <- file.path(dirname(dirname(root)),"Figure3","response")
library(Matrix)
library(data.table)
setDTthreads(3)
options(width=150)
set.seed(20261221)
library(grid)
list2env(readRDS("cache/图4.rds"),envir=environment())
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
teal <- "#0F8B88";blue <- "#3283A6";navy <- "#3E5B85";pink <- "#E73F62";red <- "#AA3844";gold <- "#F2C81C";orange <- "#E37632";purp <- "#885287";vio <- "#524079"
mc <- c(vio,orange,teal,pink);fc <- c("#72BA28",blue,red,gold)
pal <- colorRampPalette(c(navy,"#28B6D1","white","#E29099",red,"#780205"))(501)
ramp <- colorRampPalette(c(blue,"#FFFFFF",red))(501)
heat <- function(z,m=1)ramp[1+round(250*(1+pmax(-1,pmin(1,z/m))))]
pv <- function(z)ifelse(z<.001,"<0.001",sprintf("%.3f",z))
axisX <- function(xp,y,t,labels=t,sz=7.3){
 ln(xp(t),y,xp(t),y+.78)
 txt(xp(t),y+2.8,labels,sz)
}
axisY <- function(yp,x,t,labels=t,sz=7.3){
 ln(x-.78,yp(t),x,yp(t))
 txt(x-1.23,yp(t),labels,sz,"right")
}
set.seed(20261221)
idx4 <- rbind(c(0,0,210,297),c(0,0,47.45,55.25),c(47.45,0,100.65,55.25),c(100.65,0,155.35,55.25),c(155.35,0,210,55.25),
c(0,55.25,65.05,113),c(65.05,55.25,135,113),c(135,55.25,210,113),
c(0,113,69.2,171.2),c(69.2,113,139,171.2),c(135.9,113,210,171.2),
c(0,171.2,80.35,226.95),c(80.35,171.2,141.25,226.95),c(141.25,171.2,210,226.95),
c(0,226.95,129.38,287.25),c(129.38,226.95,210,287.25))
for(n4 in 1:16){
set.seed(20261221)
cr4 <- idx4[n4,]
fn4 <- if(n4==1)"Figure4.pdf" else paste0("单图/Figure4",LETTERS[n4-1],".pdf")
cairo_pdf(file.path(outdir4,fn4),width=(cr4[3]-cr4[1])/25.4,height=(cr4[4]-cr4[2])/25.4,family="Arial",fallback_resolution=600,bg="white")
grid.newpage()
pushViewport(viewport(x=unit(-cr4[1],"mm"),y=unit(1,"npc")+unit(cr4[2],"mm"),width=unit(210,"mm"),height=unit(297,"mm"),just=c("left","top"),xscale=c(0,210),yscale=c(297,0)))
tag(1.8,1,1,"TGFB1 in M4",26.1,9.55)
txt(24.3,10.2,sprintf("%d of %d cells (%.1f%%)",a[k>0,sum(n)],sum(a$n),a[k>0,sum(pct)]),7.55)
yp <- function(y)44.2-y*.28
ln(11.8,13.3,11.8,44.2);ln(11.8,44.2,46.6,44.2)
axisY(yp,11.8,c(0,25,50,75,100),sz=7.05)
txt(2.5,29,"M4 cells",7.58,rot=90)
for(i in 1:nrow(a)){
 xx <- 14.88+(i-1)*5.74
 box(xx-2.22,yp(a$n[i]),4.44,44.2-yp(a$n[i]),if(i==1)"#D9CC97" else pink,"black",.6)
 txt(xx,yp(a$n[i])-1.83,a$n[i],7.18)
 txt(xx,46.98,c(as.character(0:4),"≥5")[i],7.32)
}
txt(28.2,52,"TGFB1 UMI per cell",7.7)
tag(48.2,1,2,"Receptors in F3",76.3,9.47)
txt(74.55,10.2,"5,275 cells   ·   878 dual positive",7.45)
yp <- function(y)38.1-y*.0095
xx <- c(69.4,78.05,86.7,95.35)
ln(65,13.7,65,38.1);ln(65,38.1,99.6,38.1)
axisY(yp,65,c(0,1000,2000),c("0","1,000","2,000"),7.1)
txt(50.95,26,"F3 cells",7.5,rot=90)
for(i in 1:4){
 box(xx[i]-3.04,yp(b$n[i]),6.08,38.1-yp(b$n[i]),c("#D9CC97",blue,teal,red)[i],"black",.56)
 txt(xx[i],yp(b$n[i])-1.95,format(b$n[i],big.mark=","),7.02)
}
txt(65.05,c(43.85,50.05),c("TGFBR1","TGFBR2"),7.57,"right")
ln(xx[4],43.85,xx[4],50.05,l=1.2)
cir(xx,43.85,1.65,ifelse(b$r1==1,blue,"white"),"black",.69)
cir(xx,50.05,1.65,ifelse(b$r2==1,teal,"white"),"black",.69)
tag(101.6,1,3,"Predicted targets in F3",131.65,9.22)
txt(128.6,10.2,"TGFB1 targets   ·   742 cell pairs",7.51)
txt(c(119.1,132.5,145.7),15.05,c("Matrix","Integrin","ADAMs"),7.1)
x <- 115.28+8.53*(0:4)
txt(110.45,c(23.1,31.5),c("0 / 1","Both"),7.32,"right")
gn <- c("PLOD2","VCAN","ITGAV","ADAM19","ADAM12")
box(111.25,17.08,16.54,1.42,orange);box(128.15,17.08,8.3,1.42,teal);box(136.78,17.08,16.59,1.42,purp)
box(111.18,19,42.47,16.6,NA,"black",.77)
cpal <- colorRampPalette(c("#E3F2F5","#28B6D1",navy,purp,red,"#780205"))(351)
for(i in 1:2){
 q <- cc[both==(i-1)][match(gn,gene)]
 cir(x,c(23.1,31.5)[i],3.47*sqrt(q$pct/100),cpal[1+round(100*pmin(q$avg,3.5))],"black",.64)
}
for(i in 1:5)txt(x[i]+.84,36.55,gn[i],7.05,c("right","centre"),51)
txt(105.8,51.45,"Mean",6.95);txt(112.2,51.45,"0",6.95)
grad(119.2,51.45,9.5,cpal);txt(127.2,51.45,"3.5",6.95)
cir(c(133.5,144.6),51.45,3.47*sqrt(c(.25,.75)),"#F8E288","black",.55)
txt(c(138.65,151.1),51.45,c("25%","75%"),6.9)
tag(156,1,4,"ADAM12 in F3",185,9.4)
txt(183.6,10,paste0(nrow(r[contrast=="both"&variable=="ADAM12"])," patients    P = ",pv(ci[contrast=="both"&variable=="ADAM12",p])),7.55)
q <- r[contrast=="both"&variable=="ADAM12"]
yp <- function(v)44-v*18.5
box(169,13.85,38.3,30.15,NA,"black")
axisY(yp,169,c(0,.5,1,1.5),c("0","0.5","1.0","1.5"))
txt(158.35,29,"Mean expression",7.65,rot=90)
x1 <- 176+runif(nrow(q),-.87,.87);x2 <- 199+runif(nrow(q),-.87,.87)
ln(x1,yp(q$low),x2,yp(q$high),ifelse(q$d>0,"#E29099","#3283A6"),.74)
cir(x1,yp(q$low),.9,blue,"black")
cir(x2,yp(q$high),.9,pink,"black")
ln(c(172.8,195.8),yp(c(median(q$low),median(q$high))),c(179.2,202.2),yp(c(median(q$low),median(q$high))),l=1.65)
txt(c(176,199),47,c("0 or 1","Both"),7.65)
txt(182.5,52,"TGFBR1 / TGFBR2 detected",7.52)
tag(1.8,56,5,"Dual-receptor F3",36.1,9.5)
txt(33.2,65.5,"Both vs 0 or 1 receptor   ·   742 pairs",7.5)
zz <- c("TGF","Matrix","Formation","Assembly","Degradation","Proteases","IFN")
labs <- c("TGF-β response","ECM organization","Collagen formation","Fibril assembly","Degradation","MMP activation","IFN-α response")
zzc <- c(purp,red,orange,pink,teal,navy,blue)
d <- ci[contrast=="both"][match(zz,variable)]
xp <- function(t)29.5+(t+.035)*206
box(29.5,69,25,33.8,NA,"black")
ln(xp(0),69,xp(0),102.8,"black",.6,2)
txt(60.2,68.4,"P",7.12)
for(i in 1:7){
 y <- 71.7+(i-1)*4.72;txt(28.4,y,labs[i],7.36,"right")
 ln(xp(d$lo[i]),y,xp(d$hi[i]),y,zzc[i],1.52)
 cir(xp(d$delta[i]),y,.98,zzc[i],"black",.67)
 txt(60.2,y,pv(d$p[i]),7.25)
}
axisX(xp,102.8,c(-.03,0,.04,.08),c("−0.03","0","0.04","0.08"),7)
txt(33.8,110.3,"Median score difference (95% CI)",7.7)
tag(66,56,6,"ADAM12+ vs ADAM12− F3",102,9.38)
txt(99.9,65.5,"22 patients   ·   1,070 cell pairs",7.6)
xp <- function(t)78.8+(t+1.3)*18.75;yp <- function(t)102.8-t*3.92
box(78.8,68.9,54.6,33.9,NA,"black")
axisY(yp,78.8,seq(0,8,2))
txt(68.4,86.3,"−log10 P",7.65,rot=90)
axisX(xp,102.8,c(-1,-.5,0,.5,1,1.5),c("−1","−0.5","0","0.5","1","1.5"))
txt(106,110.3,"log2 fold change",7.7)
g <- genes[order(-adj.P.Val)]
idx <- g$adj.P.Val<.05
cir(xp(g$logFC[!idx]),yp(-log10(g$P.Value[!idx])),.36,"#3283A654")
cir(xp(g$logFC[idx]),yp(-log10(g$P.Value[idx])),.88,ifelse(g$logFC[idx]>0,red,navy),"black",.5)
for(i in 1:5){
 n <- c("FN1","COL6A3","COL3A1","CXCL13","FTL")[i];d <- g[gene==n]
 x <- c(118,90,90,124,87)[i]; y <- c(71.5,71.6,75.65,83.5,84.9)[i]
 ln(xp(d$logFC),yp(-log10(d$P.Value)),x+sign(xp(d$logFC)-x)*c(3.8,6.1,6.1,6.2,3.6)[i],y,l=.52)
 txt(x,y,n,7.24)
}
tag(136,56,7,"Paired expression shifts",176,9.5)
txt(173.7,65.5,"12 higher and 1 lower in ADAM12+ F3",7.5)
for(i in 1:nrow(hm)){
 y <- 68.8+2.8*(i-1)
 txt(153.25,y+1.4,rownames(hm)[i],7.12,"right")
 box(154.45+2.4*(0:21),y,2.4,2.8,heat(hm[i,],.8))
}
box(154.45,68.8,52.8,36.4,NA,"black")
txt(148,109.6,"22 patients",7.35)
grad(184,109.6,23,ramp);txt(c(166.9,199.6),109.6,c("−0.8","0.8"),7.15)
tag(1.8,114,8,"F3 pathway enrichment",38,9.45)
txt(35.4,123.5,"ADAM12+ vs ADAM12− F3",7.7)
xp <- function(x)30.5+(x+1.6)*5.72
box(30.5,127.4,27.1,33.6,NA,"black")
ln(xp(0),127.4,xp(0),161,"black",.65,2)
txt(64,126.5,"P",7.2)
for(i in 1:8){
 y <- 129.6+(i-1)*4.17;txt(29.4,y,ge$label[i],7.42,"right")
 col <- c(orange,orange,red,orange,teal,teal,purp,blue)[i]
 ln(xp(0),y,xp(ge$NES[i]),y,col,1.35)
 cir(xp(ge$NES[i]),y,1.12,col,"black",.55);txt(64,y,pv(ge$pval[i]),7.15)
}
axisX(xp,161,-1:3,c("−1",0:3))
txt(35.6,168.5,"Normalized enrichment score",7.7)
if(n4!=11){
tag(70,114,9,"Collagen gene ranks",104,9.45)
xp <- function(x)82.7+51*x/nrow(genes);yp <- function(y)153-29*y
box(82.7,127.4,51,28.4,NA,"black")
axisY(yp,82.7,c(0,.2,.4,.6,.8),c("0","0.2","0.4","0.6","0.8"))
txt(72.2,141.6,"Enrichment score",7.6,rot=90)
ln(82.7,yp(0),133.7,yp(0),"black",.55,2)
for(i in 1:2){
 v <- run[id==c(3,5)[i]]
 col <- c(red,teal)[i]
 x <- 75.5+(i-1)*28
 ln(x,123.6,x+4,123.6,col,1.8)
 txt(x+5.1,123.6,c("Formation","Degradation")[i],7.5,"left")
 grid.lines(xp(v$rank),yp(v$es),default.units="native",gp=gpar(col=col,lwd=1.32))
 ix <- xp(v[hit==TRUE,rank])
 ln(ix,156.65+(i-1)*2.75,ix,158.9+(i-1)*2.75,col,.61)
}
axisX(xp,161.7,c(1,4000,8000,nrow(genes)),c("1","4,000","8,000","11,638"))
txt(106,168.5,"Rank by moderated t statistic",7.55)
}
if(n4!=10){
tag(136.7,114,10,"Shared and distinct genes",175,9.48)
txt(172.3,123.5,"Collagen gene sets   ·   22 patients",7.6)
yp <- function(t)160.7-(t+.15)*76
box(150,127.2,57.2,33.5,NA,"black")
axisY(yp,150,c(-.1,0,.1,.2),c("−0.1","0","0.1","0.2"))
txt(138.65,144.2,"Paired score change",7.6,rot=90)
ln(150,yp(0),207.2,yp(0),"black",.62,2)
for(i in 1:3){
 key <- c("Both","Form","Degr")[i];v <- ss$tab[program==key,d]
 x <- 159.9+(i-1)*18.6
 col <- c(purp,red,teal)[i]
 qt <- quantile(v,c(.25,.5,.75))
 box(x-4.68,yp(qt[3]),9.36,yp(qt[1])-yp(qt[3]),paste0(col,"26"),"black",.53)
 cir(x+runif(length(v),-4.25,4.25),yp(v),.86,col,"black",.5)
 ln(x-4.68,yp(qt[2]),x+4.68,yp(qt[2]),l=1.34)
 txt(x,129.3,paste0("P = ",pv(wilcox.test(v,exact=FALSE)$p.value)),7.05)
 txt(x,163.6,c("Shared","Formation","Degradation")[i],7.26)
 txt(x,167.35,c("39 genes","42 unique","15 unique")[i],7.1)
}
}
tag(1.8,172,11,"ADAM12-linked programs in F3",42,9.32)
txt(39.7,181.3,"ADAM12+ minus ADAM12− per patient",7.55)
txt(74.7,184.7,"P",7.2)
for(i in 1:7){
 y <- 187.05+(i-1)*4.5
 z <- r[contrast=="pos"&variable==zz[i]][order(pid)]
 stopifnot(identical(z$pid,colnames(hm)))
 txt(26.8,y+2.25,labs[i],7.14,"right")
 box(27.85+1.84*(0:21),y,1.84,4.5,heat(z$d,.10))
 txt(74.7,y+2.25,pv(ci[contrast=="pos"&variable==zz[i],p]),7.14)
}
box(27.85,187.05,40.48,31.5,NA,"black")
txt(15.6,223.2,"22 patients",7.6)
grad(51,223.2,27,ramp);txt(c(31.6,69.8),223.2,c("−0.10","0.10"),7.16)
tag(81,172,12,"Dual-receptor F3",112.9,9.44)
txt(111.55,181.25,"6 NMPR patients   ·   173 cell pairs",7.47)
u <- r[contrast=="dual"&variable=="Formation"][order(pid)]
stopifnot(all(u$group=="NMPR"),nrow(u)==6)
xp <- function(q)91.45+(q-.695)*250
cir(c(84.8,106.1),186.35,1.03,c(blue,red),"black")
txt(c(86.85,108.17),186.35,c("ADAM12−","ADAM12+"),7.18,"left")
txt(139.35,186.35,paste0("P = ",pv(ci[contrast=="dual"&variable=="Formation",p])),7.24,"right")
box(91.45,189.8,47.5,27.5,NA,"black")
for(i in 1:6){
 y <- 192.35+(i-1)*4.5
 txt(90.25,y,u$pid[i],7.2,"right")
 ln(xp(u$low[i]),y+.63,xp(u$high[i]),y-.63,purp,1.27)
 cir(xp(u$low[i]),y+.63,.95,blue,"black",.55)
 cir(xp(u$high[i]),y-.63,.95,red,"black",.55)
}
axisX(xp,217.3,c(.7,.75,.8,.85),c("0.70","0.75","0.80","0.85"))
txt(113.6,224.15,"Collagen formation score",7.54)
tag(142.7,172,13,"Matrix genes in dual-positive F3",178.7,9.18)
txt(175.4,181.3,"ADAM12+ minus ADAM12−",7.64)
vars <- c("COL1A1","COL3A1","COL5A1","FN1","LOX","MMP2","MMP14","TIMP1")
txt(161.5+(0:5+.5)*5.52,186.2,u$pid,7.06)
txt(201.3,186.2,"P",7.25)
for(i in 1:8){
 y <- 188.48+(i-1)*3.68
 z <- r[contrast=="dual"&variable==vars[i]][order(pid)]
 stopifnot(identical(z$pid,u$pid))
 txt(160.25,y+1.84,vars[i],7.32,"right")
 box(161.5+5.52*(0:5),y,5.52,3.68,heat(z$d,.8))
 txt(201.3,y+1.84,pv(ci[contrast=="dual"&variable==vars[i],p]),7.12)
}
box(161.5,188.48,33.12,29.44,NA,"black")
txt(151.87,223.17,"Change",7.37)
grad(179.9,223.17,24.7,ramp)
txt(c(162.35,196.7),223.17,c("−0.80","0.80"),7.14)
tag(1.8,227.5,14,"ADAM12 and collagen formation in tissue",67,9.55)
colsA <- colorRampPalette(c("#E6F0F5","#28B6D1",navy,vio,"#780205"))(501)
colsB <- colorRampPalette(c(navy,blue,"#D7EEF2","#F8E288",orange,red,"#780205"))(501)
ab <- ss$ab
for(i in 1:4){
 id <- ab$pid[i]
 z <- ss$ss[pid==id];x <- 21.35+26.5*(i-1)
 txt(x,237.37,paste(id,gr[pid==id,pathology]),7.7)
 box(x-12.15,239.55,24.3,.64,if(i==1)blue else orange)
 sc <- min(24.5/diff(range(z$x)),20.25/diff(range(z$y)))
 xx <- x+(z$x-mean(range(z$x)))*sc
 yy <- (z$y-mean(range(z$y)))*sc
 j <- order(z$array_row,z$array_col)
 pitch <- median(sqrt(diff(z$x[j])^2+diff(z$y[j])^2))*sc
 cir(xx,251.3+yy,.535*pitch,colsA[1+round(500*pmin(1,z$ADAM12/.65))])
 cir(xx,274.7+yy,.535*pitch,colsB[1+round(500*pmax(0,pmin(1,(z$Formation-.25)/.85)))])
}
for(i in 1:2){
 y <- c(251.3,274.7)[i]
 txt(5.3,y,c("ADAM12","Collagen")[i],7.8,rot=90)
 grid.raster(as.raster(matrix(if(i==1)colsA else colsB,ncol=1)),x=116.6,y=y,width=3.15,height=20,default.units="native")
 txt(119.1,y+seq(10,-10,length.out=5),if(i==1)c("0","0.16","0.33","0.49","≥0.65") else c("≤0.25","0.46","0.68","0.89","≥1.10"),7.04,"left")
}
tag(130,227.5,15,"Collagen formation by spot",173,9.55)
cir(c(137.5,173),237.55,1.1,c(blue,red),"black")
txt(c(140.1,175.55),237.55,c("ADAM12−","ADAM12+"),7.65,"left")
xp <- function(t)151+(t-.38)*74
box(151,242.5,40.7,34.3,NA,"black")
txt(c(196.6,204.5),241.25,c("−","+"),8)
for(i in 1:4){
 y <- 247.15+(i-1)*8.28
 id <- ab$pid[i]
 txt(149.8,y,paste(id,gr[pid==id,pathology]),7.3,"right")
 box(130.7,y-2.86,1.35,5.72,if(i==1)blue else orange)
 ln(xp(ab$low[i]),y+1.12,xp(ab$high[i]),y-1.12,purp,1.28)
 cir(xp(ab$low[i]),y+1.12,1.07,blue,"black")
 cir(xp(ab$high[i]),y-1.12,1.07,red,"black")
 txt(c(196.6,204.5),y,fmt(c(ab$low[i],ab$high[i])),7.1)
}
axisX(xp,276.8,seq(.4,.9,.1),sprintf("%.1f",seq(.4,.9,.1)))
txt(170,284.45,"Depth-standardized mean score",7.75)
txt(2.4,289.65,"M4, ISG15-high mast cells     F3, COL11A1-high fibroblasts     Dual positive, TGFBR1 and TGFBR2 detected",7.7,"left")
txt(2.4,294.1,"C–M, cells matched within patients by UMI depth     G and K, one column per patient     N–O, 13,850 Visium spots",7.6,"left")
popViewport()
dev.off()
}
})
gc()

local({
root <- Sys.getenv("F4_HOME",file.path(Sys.getenv("LUAD_ROOT"),"analysis/Figure4/receptor"))
dir.create(root, recursive=TRUE, showWarnings=FALSE)
invisible(setwd(root))
f2 <- file.path(dirname(dirname(root)),"Figure2")
prev <- file.path(dirname(dirname(root)),"Figure3","response")
library(Matrix)
library(data.table)
setDTthreads(3)
options(width=150)
set.seed(20261221)
v <- readRDS("cache/F4.rds")
h <- v$h; mast <- v$mast;gs <- v$gs;sets <- v$sets
s <- readRDS("cache/配对.rds")
ss <- readRDS("cache/组织.rds")
genes <- fread("tables/F3_ADAM12配对全基因差异.csv")
stopifnot(nrow(genes)==11638,genes[adj.P.Val<.05&logFC>0,.N]==12,genes[adj.P.Val<.05&logFC<0,.N]==1)
stopifnot(length(intersect(unlist(sets),c("ADAM12","TGFBR1","TGFBR2","TGFB1","COL11A1",fread(file.path(prev,"tables/I_14个ECM相关基因.csv"))$gene)))==0)
stopifnot(nrow(ss$ss)==13850,all(ss$ab$high>ss$ab$low),all(ss$ab$bins==10))
print(s$m[,.(n=.N,patients=uniqueN(pid)),by=contrast])
for(a in c("both","pos","dual")){
 m <- s$m[contrast==a]
 stopifnot(!anyDuplicated(c(m$low,m$high)),max(abs(log(m$umiH/m$umiL)))<=log(1.1))
 hi <- h[match(m$high,cell)];lo <- h[match(m$low,cell)]
 stopifnot(all(hi$pid==m$pid & lo$pid==m$pid),all(hi$sub=="F3"))
 if(a=="both")stopifnot(all(hi$TGFBR1*hi$TGFBR2>0 & lo$TGFBR1*lo$TGFBR2==0))
 if(a=="pos")stopifnot(all(hi$ADAM12>0 & lo$ADAM12==0 & lo$sub=="F3"))
 if(a=="dual")stopifnot(all(hi$ADAM12>0 & lo$ADAM12==0 & hi$both==1 & lo$both==1 & lo$sub=="F3"))
 for(vv in c("ADAM12",names(sets))){
  y <- tapply(hi[[vv]]-lo[[vv]],hi$pid,mean)
  d <- s$res[contrast==a&variable==vv][order(pid)]
  stopifnot(all(names(y)==d$pid),max(abs(y-d$d))<1e-8)
 }
}
x <- readRDS(file.path(f2,"cache/Fib_raw.rds"))$x
y <- x[c("ADAM12","TGFBR1","TGFBR2"),h[sub=="F3",cell]]
stopifnot(sum(colSums(y>0)==3)==562,sum(y[1,]>0)==1999,ncol(y)==5275)
stopifnot(s$m[contrast=="dual",.N]==173,s$m[contrast=="dual",uniqueN(pid)]==6)
print(s$stats[contrast=="pos"&variable=="Formation"])
print(ss$ab)
print(ss$tab[,.(n=.N,med=median(d),P=wilcox.test(d,exact=FALSE)$p.value),by=program])
a <- fread("tables/A_M4配体计数.csv")
stopifnot(a[k>0,sum(n)]==131,sum(a$n)==228,all(mast$sub=="M4"),all(h$sub=="F3"))
stopifnot(fread("tables/B_F3受体状态.csv")[r1*r2==1,n]==878,all(fread("tables/C_匹配F3预测靶点.csv")$n==742))
stopifnot(file.exists(file.path(outdir4,"Figure4.pdf")))
writeLines(capture.output(list(R=R.version.string, packages=loadedNamespaces()),sapply(c("limma","edgeR","msigdbr","fgsea","Matrix","data.table"),packageVersion)),"checks/会话.txt")
cat("PASS\n")
})
gc()
stopifnot(all(file.copy(list.files("tables",full.names=TRUE),file.path(outdir4,"tables"),overwrite=TRUE)))
file.copy("checks/会话.txt",file.path(outdir4,"scripts"),overwrite=TRUE)
