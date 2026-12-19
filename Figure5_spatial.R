if (!nzchar(Sys.getenv("LUAD_ROOT"))) stop("Set LUAD_ROOT or use pipeline.py")
root <- Sys.getenv("F5_HOME",file.path(Sys.getenv("LUAD_ROOT"),"analysis/Figure5/spatial"))
dir.create(root, recursive=TRUE, showWarnings=FALSE)
invisible(setwd(root))
atlas <- file.path(dirname(dirname(root)),"Figure1","reconstruction")
f2 <- file.path(dirname(dirname(root)),"Figure2")
f3 <- file.path(dirname(dirname(root)),"Figure3","response")
f4 <- file.path(dirname(dirname(root)),"Figure4","receptor")
library(Matrix)
library(data.table)
setDTthreads(3)
options(width=160,stringsAsFactors=FALSE)
set.seed(20261222)
for(p in c("tables","checks","cache"))dir.create(p,showWarnings=FALSE)
de <- fread(file.path(f4,"tables/F3_ADAM12配对全基因差异.csv"))
ec <- readRDS(file.path(f3,"cache/全通路.rds"))$REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION
mat <- de[adj.P.Val<.05&logFC>0&gene%in%ec,gene]
gr <- fread(file.path(f3,"tables/spatial_groups.csv"))[order(pid)]

outdir5 <- Sys.getenv("FIG5_OUT", file.path(root,"checks","plots"))
for(sub5 in c("scripts","单图","tables"))dir.create(file.path(outdir5,sub5),showWarnings=FALSE,recursive=TRUE)

if(Sys.getenv("FIG5_PLOT_ONLY")!="1")local({
root <- Sys.getenv("F5_HOME",file.path(Sys.getenv("LUAD_ROOT"),"analysis/Figure5/spatial"))
dir.create(root, recursive=TRUE, showWarnings=FALSE)
invisible(setwd(root))
atlas <- file.path(dirname(dirname(root)),"Figure1","reconstruction")
f2 <- file.path(dirname(dirname(root)),"Figure2")
f3 <- file.path(dirname(dirname(root)),"Figure3","response")
f4 <- file.path(dirname(dirname(root)),"Figure4","receptor")
library(Matrix)
library(data.table)
setDTthreads(3)
options(width=160,stringsAsFactors=FALSE)
set.seed(20261222)
for(p in c("tables","checks","cache"))dir.create(p,showWarnings=FALSE)
de <- fread(file.path(f4,"tables/F3_ADAM12配对全基因差异.csv"))
ec <- readRDS(file.path(f3,"cache/全通路.rds"))$REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION
mat <- de[adj.P.Val<.05&logFC>0&gene%in%ec,gene]
gr <- fread(file.path(f3,"tables/spatial_groups.csv"))[order(pid)]
h <- readRDS(file.path(f4,"cache/F4.rds"))$h
af <- fread(file.path(f2,"tables/患者保留细胞数.csv"))
tt <- fread(file.path(f2,"tables/患者亚群丰度.csv"))
tp <- tt[key=="T"&state%in%c("CD8 GZMB","CD8 GZMK"),.(cd8=sum(count),cd8t=sum(pct),cd8all=sum(tissue)),by=pid]
d <- merge(af,tp,by="pid")
u <- h[,.(F3=.N,Apos=sum(pos),expr=mean(ADAM12),Formation=mean(Formation),Matrix=mean(Matrix),depth=median(umi)),by=pid]
d <- merge(d,u,by="pid",all.x=TRUE)
d[is.na(F3),c("F3","Apos"):=0L]
d[,":="(f3fib=100*F3/Fib,afib=100*Apos/Fib,af3=100*Apos/F3,aall=100*Apos/n,cd8nonfib=100*cd8/(n-Fib))]
d <- d[Fib>=20&T>=20]
fwrite(d,"tables/患者内细胞丰度.csv")

m <- fread(file.path(f4,"tables/细胞匹配.csv.gz"))[contrast=="pos"]
x <- readRDS(file.path(f2,"cache/Fib_raw.rds"))$x[c(mat,"ADAM12"),m$high]
stopifnot(all(x["ADAM12",]>0),all(m$high%in%h$cell),!anyDuplicated(m$high))
xx <- log1p(sweep(as.matrix(x[mat,]),2,m$umiH,"/")*10000)
ac <- cbind(m[,.(pid,high,umiH)],as.data.table(t(xx)))
sc <- ac[,lapply(.SD,mean),by=pid,.SDcols=mat]
sc[,score:=rowMeans(.SD),.SDcols=mat]
sc <- merge(sc,m[,.(matched=.N),by=pid],by="pid")
q <- merge(sc,d,by="pid")
setorder(q,pid)
stopifnot(nrow(q)==22,nrow(ac)==1070)
fwrite(ac,"tables/A_阳性F3逐细胞六基因.csv.gz")
fwrite(q,"tables/A_阳性F3按患者汇总.csv")
print(summary(q[,..mat]))
d[,aneg:=100*(F3-Apos)/n]
fwrite(d,"tables/B_患者细胞构成.csv")
st <- d[,.(n=.N,rho=cor(aall,cd8all,method="spearman"),p=cor.test(aall,cd8all,method="spearman",exact=FALSE)$p.value),by=.(g=group)]
fwrite(st,"tables/B_两组相关.csv")
set.seed(20261223)
h <- d[group=="NMPR"]
rhoP <- cor(h$aall,h$cd8all,method="spearman")
rhoN <- cor(h$aneg,h$cd8all,method="spearman")
rb <- replicate(10000,{z<-h[sample.int(nrow(h),replace=TRUE)];cor(z$aall,z$cd8all,method="spearman")-cor(z$aneg,z$cd8all,method="spearman")})
cmp <- data.table(n=nrow(h),rhoPos=rhoP,rhoNeg=rhoN,delta=rhoP-rhoN,low=quantile(rb,.025),high=quantile(rb,.975))
print(cmp)
fwrite(cmp,"tables/原C_阳性阴性相关系数配对差值.csv")
fwrite(data.table(iter=seq_along(rb),delta=rb),"tables/原C_患者重抽样.csv.gz")
zq <- rbindlist(lapply(c("aall","score"),function(k)q[,.(variable=k,n=.N,rho=cor(get(k),cd8all,method="spearman"),p=cor.test(get(k),cd8all,method="spearman",exact=FALSE)$p.value),by=group]))
fwrite(zq,"tables/图4匹配集_丰度及表达与CD8.csv")
saveRDS(list(d=d,st=st,q=q,cmp=cmp),"cache/单细胞.rds")
})
gc()

if(Sys.getenv("FIG5_PLOT_ONLY")!="1")local({
root <- Sys.getenv("F5_HOME",file.path(Sys.getenv("LUAD_ROOT"),"analysis/Figure5/spatial"))
dir.create(root, recursive=TRUE, showWarnings=FALSE)
invisible(setwd(root))
atlas <- file.path(dirname(dirname(root)),"Figure1","reconstruction")
f2 <- file.path(dirname(dirname(root)),"Figure2")
f3 <- file.path(dirname(dirname(root)),"Figure3","response")
f4 <- file.path(dirname(dirname(root)),"Figure4","receptor")
library(Matrix)
library(data.table)
setDTthreads(3)
options(width=160,stringsAsFactors=FALSE)
set.seed(20261222)
for(p in c("tables","checks","cache"))dir.create(p,showWarnings=FALSE)
de <- fread(file.path(f4,"tables/F3_ADAM12配对全基因差异.csv"))
ec <- readRDS(file.path(f3,"cache/全通路.rds"))$REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION
mat <- de[adj.P.Val<.05&logFC>0&gene%in%ec,gene]
gr <- fread(file.path(f3,"tables/spatial_groups.csv"))[order(pid)]
rc <- copy(gr)
fwrite(rc,"tables/spatial_labels.csv")

spot <- list()
sp <- readRDS(file.path(f3,"cache/空间结果.rds"))$sp
for(id in gr$pid){
 b <- readRDS(file.path(f3,"cache",paste0(id,"_ST.rds")))
 z <- sp[pid==id,.(pid,barcode,x,y,array_row,array_col,umi,zone,Epi,cd8norm,CD8T,Tcell)]
 X <- b$x[,z$barcode]
 stopifnot(identical(colnames(X),z$barcode),all(colSums(X)==z$umi))
 gn <- unique(c(mat,"COL11A1","ADAM12","FAP","CD8A","CD3D","CD3E","TRAC","CD4","PTPRC","DCN","LUM","NKG7","CD68"))
 raw <- as.matrix(X[gn,]);norm <- log1p(sweep(raw,2,z$umi,"/")*1e4)
 for(g in gn)z[,(g):=norm[g,]]
 z[,ECM6:=colMeans(norm[mat,])]
 z[,CD8ab:=norm["CD8A",]*as.numeric(Tcell>0)]
 z[,CD8pos:=as.integer(CD8ab>0)]

 z[,pathology:=gr[pid==id,pathology]]
 z[,RECIST:=rc[pid==id,imaging]]
 z[,ring:=fcase(zone=="other",1,zone=="outer",2,zone=="inner",3,zone=="core",4)]
 z[,ep:=as.integer(ring>=3)]
 spot[[id]]<-z
}
z <- rbindlist(spot)
print(max(abs(z$CD8ab-z$cd8norm)));stopifnot(max(abs(z$CD8ab-z$cd8norm))<1e-10)
fwrite(z,"tables/切片逐点信号.csv.gz")
areas <- z[,.(n=.N,sites=sum(ep),total=sum(cd8norm),inside=sum(cd8norm*ep),
 sitePct=100*mean(ep),cdPct=100*sum(cd8norm*ep)/sum(cd8norm)),by=.(pid,pathology,RECIST)]
areas[,":="(ratio=cdPct/sitePct,pp=cdPct-sitePct)]
areas[,":="(meanInside=inside/sites,meanSection=total/n,relativeChangePct=100*(ratio-1))]
stopifnot(max(abs(areas$meanInside/areas$meanSection-areas$ratio))<1e-10)
setorder(areas,pid)
fwrite(areas,"tables/C_上皮区位点与CD8信号份额.csv")
print(areas)
saveRDS(list(z=z,areas=areas),"cache/信号.rds")
})
gc()

if(Sys.getenv("FIG5_PLOT_ONLY")!="1")local({
root <- Sys.getenv("F5_HOME",file.path(Sys.getenv("LUAD_ROOT"),"analysis/Figure5/spatial"))
dir.create(root, recursive=TRUE, showWarnings=FALSE)
invisible(setwd(root))
atlas <- file.path(dirname(dirname(root)),"Figure1","reconstruction")
f2 <- file.path(dirname(dirname(root)),"Figure2")
f3 <- file.path(dirname(dirname(root)),"Figure3","response")
f4 <- file.path(dirname(dirname(root)),"Figure4","receptor")
library(Matrix)
library(data.table)
setDTthreads(3)
options(width=160,stringsAsFactors=FALSE)
set.seed(20261222)
for(p in c("tables","checks","cache"))dir.create(p,showWarnings=FALSE)
de <- fread(file.path(f4,"tables/F3_ADAM12配对全基因差异.csv"))
ec <- readRDS(file.path(f3,"cache/全通路.rds"))$REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION
mat <- de[adj.P.Val<.05&logFC>0&gene%in%ec,gene]
gr <- fread(file.path(f3,"tables/spatial_groups.csv"))[order(pid)]
a <- readRDS("cache/信号.rds"); z <- a$z
off <- matrix(c(0,2,0,-2,1,1,1,-1,-1,1,-1,-1),ncol=2,byrow=TRUE)
glist <- c("ECM6","cd8norm","Tcell","CD8A","Epi","ADAM12","COL11A1","PTPRC","CD68","CD4","DCN","LUM","umi",mat)
dl <- list()
for(id in gr$pid){
 s <- z[pid==id]
 pos <- s$barcode
 key <- paste(s$array_row,s$array_col)
 nei <- sapply(1:6,function(i)match(paste(s$array_row+off[i,1],s$array_col+off[i,2]),key))
 for(k in 1:6){
  core <- which(s$zone=="core")
  inn <- nei[core,k]
  out <- nei[inn,k]
  idx <- which(s$zone[inn]=="inner"&s$zone[out]=="outer")
  if(!length(idx))next
  ix <- c(core[idx],inn[idx],out[idx])
  dl[[length(dl)+1]] <- cbind(data.table(pid=id,core=rep(pos[core[idx]],3),direction=k,position=rep(1:3,each=length(idx))),s[ix,c("barcode","array_col","array_row","x","y",glist),with=FALSE])
 }
}
tr <- rbindlist(dl)
summary0 <- tr[,lapply(.SD,mean),by=.(pid,core,position),.SDcols=glist]
tmu <- summary0[,c(list(n=.N),lapply(.SD,mean)),by=.(pid,position),.SDcols=glist]
print(tr[position==3,.(routes=.N,cores=uniqueN(core),outer=uniqueN(barcode)),by=pid])
print(tmu[,.(pid,position,n,ECM6,cd8norm,Tcell,Epi,ADAM12,COL11A1)])
fwrite(tr,"tables/沿六方向穿越上皮边界.csv.gz")
fwrite(summary0,"tables/核心位点等权汇总.csv.gz")
fwrite(tmu,"tables/三段路径均值.csv")
wd <- dcast(summary0,pid+core~position,value.var=glist)
wd[,":="(de=ECM6_3-ECM6_1,dc=cd8norm_3-cd8norm_1,dt=Tcell_3-Tcell_1,dp=Epi_3-Epi_1)]
print(wd[,.(n=.N,nE=sum(de>0),nC=sum(dc>0),nEq=sum(dc==0),both=sum(de>0&dc>0),rho=cor(de,dc,method="spearman"),t=cor(de,dt,method="spearman"),raw=cor(ECM6_3,dc,method="spearman"),medC=median(dc),medE=median(de)),by=pid])
print(wd[,.(n=.N,rC=mean(cd8norm_1)/mean(cd8norm_3),rT=mean(Tcell_1)/mean(Tcell_3),rE=mean(ECM6_1)/mean(ECM6_3),rA=mean(ADAM12_1)/mean(ADAM12_3)),by=pid])
print(z[,.(med=median(ECM6),q05=quantile(ECM6,.05),q95=quantile(ECM6,.95),p90=quantile(cd8norm,.90)),by=pid])
fwrite(wd,"tables/同一路径的外缘核心差.csv")
saveRDS(list(tr=tr,profile=tmu,wd=wd,sm=summary0),"cache/路径.rds")
})
gc()

if(Sys.getenv("FIG5_PLOT_ONLY")!="1")local({
root <- Sys.getenv("F5_HOME",file.path(Sys.getenv("LUAD_ROOT"),"analysis/Figure5/spatial"))
dir.create(root, recursive=TRUE, showWarnings=FALSE)
invisible(setwd(root))
atlas <- file.path(dirname(dirname(root)),"Figure1","reconstruction")
f2 <- file.path(dirname(dirname(root)),"Figure2")
f3 <- file.path(dirname(dirname(root)),"Figure3","response")
f4 <- file.path(dirname(dirname(root)),"Figure4","receptor")
library(Matrix)
library(data.table)
setDTthreads(3)
options(width=160,stringsAsFactors=FALSE)
set.seed(20261222)
for(p in c("tables","checks","cache"))dir.create(p,showWarnings=FALSE)
de <- fread(file.path(f4,"tables/F3_ADAM12配对全基因差异.csv"))
ec <- readRDS(file.path(f3,"cache/全通路.rds"))$REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION
mat <- de[adj.P.Val<.05&logFC>0&gene%in%ec,gene]
gr <- fread(file.path(f3,"tables/spatial_groups.csv"))[order(pid)]
a <- readRDS("cache/信号.rds"); z <- a$z;areas <- a$areas
v <- readRDS("cache/路径.rds");u <- v$profile;wd <- v$wd
sc <- readRDS("cache/单细胞.rds");q <- sc$q;d <- sc$d;st <- sc$st
vis <- list();edges <- list();fields <- list()
for(id in gr$pid){
 s <- z[pid==id]; corids <- wd[pid==id,core]
 s[,usable:=barcode%in%corids]
 ij <- as.matrix(s[,.(x,y)])
 nd <- RANN::nn2(ij,k=7)
 pitch <- median(nd$nn.dists[,2])
 ii <- which(s$usable)
 nx <- 13.2;ny <- 11.7
 candidates <- rbindlist(lapply(ii,function(i){
 j <- abs(s$x-s$x[i])<pitch*nx/2 & abs(s$y-s$y[i])<pitch*ny/2
 data.table(center=i,eligible=sum(j&s$usable),n=sum(j))
 }))
 p <- candidates[order(-eligible,-n,center)][1]
 x0 <- s$x[p$center];y0 <- s$y[p$center]
 s[,":="(dx=(x-x0)/pitch,dy=(y-y0)/pitch)]
 s[,zoom:=abs(dx)<nx/2&abs(dy)<ny/2]
 fld <- data.table(pid=id,pitch=pitch,x0=x0,y0=y0,nx=nx,ny=ny,eligible=p$eligible,n=p$n)
 fields[[id]]<-fld
 vis[[id]] <- s
 edge <- rbindlist(lapply(which(s$ep==1),function(i){
 j <- nd$nn.idx[i,-1][nd$nn.dists[i,-1]<1.15*pitch]
 j <- j[s$ep[j]==0]
 if(!length(j))return(NULL)
 dx <- s$dx[j]-s$dx[i];dy <- s$dy[j]-s$dy[i]
 cx <- s$dx[i]+dx/2;cy <- s$dy[i]+dy/2
 data.table(pid=id,x1=cx-dy/sqrt(12),x2=cx+dy/sqrt(12),y1=cy+dx/sqrt(12),y2=cy-dx/sqrt(12))
 }))
 edges[[id]] <- edge
}
fields <- rbindlist(fields);edges <- rbindlist(edges);vis <- rbindlist(vis)
print(fields);fwrite(fields,"tables/DK_局部视野.csv");fwrite(edges,"tables/HK_边界线段.csv");fwrite(vis[zoom==TRUE],"tables/HK_局部信号.csv")
sig <- c("ECM6","cd8norm","Tcell",mat,"ADAM12","COL11A1","CD8A","PTPRC","CD4","CD68","DCN","LUM")
tb <- melt(u,id.vars=c("pid","position","n"),measure.vars=sig,variable.name="signal")
tb[,rel:=value/value[position==3],by=.(pid,signal)]
fwrite(tb,"tables/路径表达与外缘归一化.csv")
rate <- wd[,.(n=.N,both=mean(de>0&dc>0),matrix=mean(de>0&dc<=0),cd=mean(de<=0&dc>0),other=mean(de<=0&dc<=0),rho=cor(de,dc,method="spearman"),nonzero=sum(dc!=0)),by=pid]
print(rate)
fwrite(rate,"tables/同向变化与梯度关联.csv")
pt <- z[,.(total=mean(cd8norm),o=mean(cd8norm[ring==2]),core=mean(cd8norm[ring==4]),inner=mean(cd8norm[ring==3]),n=.N),by=pid]
fwrite(pt,"tables/全片区域均值.csv")
saveRDS(list(st=st,d=d,vis=vis,fields=fields,edges=edges,rate=rate,q=q,areas=areas,tb=tb,pt=pt,gr=gr,mat=mat),"cache/图5.rds")
})
gc()

local({
root <- Sys.getenv("F5_HOME",file.path(Sys.getenv("LUAD_ROOT"),"analysis/Figure5/spatial"))
dir.create(root, recursive=TRUE, showWarnings=FALSE)
invisible(setwd(root))
atlas <- file.path(dirname(dirname(root)),"Figure1","reconstruction")
f2 <- file.path(dirname(dirname(root)),"Figure2")
f3 <- file.path(dirname(dirname(root)),"Figure3","response")
f4 <- file.path(dirname(dirname(root)),"Figure4","receptor")
library(Matrix)
library(data.table)
setDTthreads(3)
options(width=160,stringsAsFactors=FALSE)
set.seed(20261222)
for(p in c("tables","checks","cache"))dir.create(p,showWarnings=FALSE)
de <- fread(file.path(f4,"tables/F3_ADAM12配对全基因差异.csv"))
ec <- readRDS(file.path(f3,"cache/全通路.rds"))$REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION
mat <- de[adj.P.Val<.05&logFC>0&gene%in%ec,gene]
gr <- fread(file.path(f3,"tables/spatial_groups.csv"))[order(pid)]
library(grid)
list2env(readRDS("cache/图5.rds"),envir=environment())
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

set.seed(20261222)
idx5 <- rbind(c(0,0,210,297),c(0,0,65.5,56.7),c(65.5,0,137,56.7),c(137,0,210,56.7),
c(0,56.7,52.75,109.8),c(52.75,56.7,104.4,109.8),c(104.4,56.7,155.95,109.8),c(155.95,56.7,210,109.8),
c(0,114.28,52.75,166.9),c(52.75,114.28,104.4,166.9),c(104.4,114.28,155.95,166.9),c(155.95,114.28,210,166.9),
c(0,172,52.75,225),c(52.75,172,104.4,225),c(104.4,172,155.95,225),c(155.95,172,210,225),
c(0,231,65.1,288.1),c(65.1,231,135,288.1),c(135,231,210,288.1))
for(n5 in 1:19){
list2env(readRDS("cache/图5.rds"),envir=environment())
set.seed(20261222)
cr5 <- idx5[n5,]
fn5 <- if(n5==1)"Figure5.pdf" else paste0("单图/Figure5",LETTERS[n5-1],".pdf")
cairo_pdf(file.path(outdir5,fn5),width=(cr5[3]-cr5[1])/25.4,height=(cr5[4]-cr5[2])/25.4,family="Arial",fallback_resolution=600,bg="white")
grid.newpage()
pushViewport(viewport(x=unit(-cr5[1],"mm"),y=unit(1,"npc")+unit(cr5[2],"mm"),width=unit(210,"mm"),height=unit(297,"mm"),just=c("left","top"),xscale=c(0,210),yscale=c(297,0)))
cool <- colorRampPalette(c("#E4F2F8","#28B6D1",navy,purp,red,"#780205"))(501)
rc <- fread("tables/spatial_labels.csv")
stopifnot(identical(rc$pid,gr$pid),identical(rc$pathology,gr$pathology),identical(areas$RECIST,rc$imaging))
rcpal <- c("PR"=teal,"SD"=purp,"PD"=red)
tag(1.8,1,1,"Matrix genes in ADAM12+ F3",36.4,9.34)
txt(33.9,10.3,paste0(format(sum(q$matched),big.mark=",")," cells   ·   ",nrow(q)," patients"),7.62)
hh <- t(as.matrix(q[,..mat]))
xl <- 18.75;ww <- 2.04
cpal <- colorRampPalette(c("#E1EEF7","#28B6D1",navy,purp,"#E73F62","#780205"))(601)
for(i in 1:6){
 y <- 14.18+(i-1)*5.01
 txt(xl-1.0,y+2.5,rownames(hh)[i],7.4,"right")
 box(xl+(0:21)*ww,y,ww,5.01,cpal[1+round(hh[i,]*100)])
}
box(xl,14.18,22*ww,30.06,NA,"black",.77)
txt(41.14,47.37,"One column per patient",7.32)
txt(13.6,53.1,"Mean log1p",7.4)
grad(44.64,53.1,25.14,cpal);txt(c(29.1,60.3),53.1,c("0","6"),7.2)
tag(66.6,1,2,"ADAM12+ F3 and CD8 T cells",104.8,9.35)
gc1 <- c("NMPR"=orange,"MPR+"=blue)
xp <- function(x)81.15+sqrt(x)*24.65
yp <- function(y)45.04-y*.66
box(79.57,15.5,56.3,30.9,NA,"black",.76)
axisY(yp,79.57,c(0,10,20,30,40))
axisX(xp,46.4,c(0,.25,1,2.25,4),c("0","0.25","1","2.25","4"))
txt(68.32,31.1,"CD8 T / all cells (%)",7.6,rot=90)
txt(106.6,54.2,"ADAM12+ F3 / all cells (%)",7.7)
ii <- sample(seq_len(nrow(d)))
cir(xp(d$aall[ii]),yp(d$cd8all[ii]),1.08,gc1[d$group[ii]],"black",.52)
for(j in 1:2){
 a <- st[g==names(gc1)[j]];stopifnot(nrow(a)==1L,a$n==sum(d$group==a$g))
 x0 <- 70.1+(j-1)*34.3
 cir(x0,9.34,1.04,gc1[j],"black")
 txt(x0+2.25,9.34,paste0(a$g," (n = ",a$n,")"),7.34,"left")
 txt(x0-.65,13.11,paste0("ρ = ",fmt(a$rho),"   ",pval(a$p)),7.06,"left")
}
tag(138.2,1,3,"Epithelial share of each section",176.4,9.15)
cir(141.6,10.25,1.07,"white","black",.79)
txt(144.2,10.25,"Tissue spots",7.3,"left")
cir(170.35,10.25,1.07,navy,"black",.66)
txt(173.04,10.25,"CD8 proxy signal",7.3,"left")
pathpal <- c("MPR"=blue,"NMPR"=orange)
stopifnot(identical(areas$pid,rc$pid),identical(areas$pathology,rc$pathology),
          identical(rc$pathology,c("MPR","NMPR","NMPR","NMPR")))
txt(c(141.0,149.92,161.08),14.14,c("ID","Path.","RECIST"),7.03)
xv <- function(x)167.5+(x-10)*1.35
box(167.5,16.45,21.6,30.15,NA,"black",.74)
txt(c(194.55,204.0),14.1,c("Spots","CD8"),7.06)
for(i in 1:4){
 y <- 20.18+(i-1)*7.56
 txt(141.0,y,rc$pid[i],7.14)
 txt(149.92,y,rc$pathology[i],7.14)
 txt(161.08,y,rc$imaging[i],7.14)
 box(145.68,y+1.96,8.48,.65,pathpal[rc$pathology[i]])
 box(158.43,y+1.96,5.30,.65,rcpal[rc$imaging[i]])
 a <- areas[pid==rc$pid[i]]
 ln(xv(a$sitePct),y,xv(a$cdPct),y,rcpal[rc$imaging[i]],1.7)
 cir(xv(a$sitePct),y,1.03,"white","black",.78)
 cir(xv(a$cdPct),y,1.03,navy,"black",.58)
 txt(c(194.55,204.0),y,sprintf("%.1f",c(a$sitePct,a$cdPct)),7.2)
}
axisX(xv,46.6,c(10,15,20,25))
txt(174.44,54.04,"Epithelial region / whole section (%)",7.5)
centers <- c(27.8,79.32,130.84,182.36)
ecol <- colorRampPalette(c("#FFF6D9","#F8E288","#E37632","#AA3844","#780205"),space="Lab")(501)
getec <- function(v)ecol[1+round(pmax(0,pmin(1,(v-.35)/3.25))*500)]
cdcol <- "#28B6D1"
for(i in 1:4){
 id <- gr$pid[i]; group <- gr$pathology[i]
 s <- vis[pid==id];f <- fields[pid==id]
 cx <- centers[i];cc <- if(i==1)blue else orange
 tag(cx-25.4,57.7,i+3,paste0(id,"   ",group,"    RECIST ",rc$imaging[i]),cx+3,8.26)
 box(cx-18.7,64.75,17.7,1.14,cc)
 box(cx-.4,64.75,22.2,1.14,rcpal[rc$imaging[i]])
 sc <- min(46.8/(diff(range(s$x))+f$pitch),41.2/(diff(range(s$y))+f$pitch))
 x <- cx+(s$x-mean(range(s$x)))*sc
 y <- 87.45+(s$y-mean(range(s$y)))*sc
 cir(x,y,f$pitch*.544*sc,getec(s$ECM6))
 box(cx+(f$x0-mean(range(s$x)))*sc-f$nx*f$pitch*sc/2,87.45+(f$y0-mean(range(s$y)))*sc-f$ny*f$pitch*sc/2,
  f$nx*f$pitch*sc,f$ny*f$pitch*sc,NA,"white",2.22)
 box(cx+(f$x0-mean(range(s$x)))*sc-f$nx*f$pitch*sc/2,87.45+(f$y0-mean(range(s$y)))*sc-f$ny*f$pitch*sc/2,
  f$nx*f$pitch*sc,f$ny*f$pitch*sc,NA,"black",1.09)
 tag(cx-25.4,115.7,i+7,paste0(id,"   ·   ",group,"   ·   ",rc$imaging[i]),cx+2.4,8.85)
 sx <- min(47/f$nx,41.2/f$ny)
 pushViewport(viewport(x=unit(cx,"native"),y=unit(144.9,"native"),width=unit(sx*f$nx,"mm"),height=unit(sx*f$ny,"mm"),xscale=c(-1,1)*f$nx/2,yscale=c(1,-1)*f$ny/2,clip="on"))
 loc <- s[abs(dx)<f$nx/2+1 & abs(dy)<f$ny/2+1]
 ii <- RANN::nn2(as.matrix(loc[,.(dx,dy)]),k=7)$nn.idx[which.min(loc$dx^2+loc$dy^2),-1]
 ang <- atan2(loc$dy[ii[1]],loc$dx[ii[1]])+pi/6+(0:5)*pi/3
 grid.polygon(x=rep(loc$dx,each=6)+.587*cos(ang),y=rep(loc$dy,each=6)+.587*sin(ang),
 id=rep(seq_len(nrow(loc)),each=6),default.units="native",gp=gpar(col=NA,fill=getec(loc$ECM6)))
 e <- edges[pid==id]
 ln(e$x1,e$y1,e$x2,e$y2,"white",2.2)
 ln(e$x1,e$y1,e$x2,e$y2,"black",1.04)
 poi <- loc[cd8norm>0]
 cir(poi$dx,poi$dy,1.34*sqrt(pmin(poi$cd8norm/1.3,1)),cdcol,"black",.54)
 core <- loc[usable==TRUE]
 cir(core$dx,core$dy,.38,"black","white",.5)
 popViewport()
 box(cx-sx*f$nx/2,144.9-sx*f$ny/2,sx*f$nx,sx*f$ny,NA,"black",.64)
}
txt(3.17,111.81,"ADAM12+ F3 matrix score",7.64,"left")
grad(76.4,111.81,42.2,ecol)
txt(c(49.8,103.12),111.81,c("≤0.35","≥3.60"),7.4)
box(117,110.27,4.55,3.06,NA,"black",.97);txt(123.4,111.81,"Enlarged below",7.5,"left")
txt(206.5,111.81,"13,850 spots",7.5,"right")
txt(3.35,169.54,"CD8 proxy",7.54,"left")
cir(c(22.6,36.4,50.1),169.54,1.34*sqrt(c(.2,.6,1.3)/1.3),cdcol,"black",.55)
txt(c(28.65,42.4,57.5),169.54,c("0.20","0.60","≥1.30"),7.24)
ln(69.55,169.55,76.05,169.55,"black",1.2);txt(78.38,169.55,"Epithelial boundary",7.5,"left")
cir(115.4,169.5,.72,"black");txt(117.5,169.55,"Profiled core",7.5,"left")
txt(206.5,169.55,"Background as in D–G",7.5,"right")
clrs <- c(red,teal,navy)
for(i in 1:4){
 id <- gr$pid[i];cx <- centers[i]
 n0 <- rate[pid==id,n]
 tag(cx-25.4,173.1,i+11,paste0(id,"  ",gr$pathology[i],"  ",rc$imaging[i],"  (",n0,")"),cx+2.5,8.35)
 xp <- c(cx-11.9,cx+3.35,cx+18.6)
 yp <- function(v)218.9-v*27.1
 box(cx-15.3,183.65,37.1,35.25,NA,"black",.73)
 axisY(yp,cx-15.3,c(0,.5,1),c("0","0.5","1.0"),7.22)
 ln(cx-15.3,yp(1),cx+21.8,yp(1),l=.53,lt=2)
 for(j in 1:3){
  g <- c("ECM6","Tcell","cd8norm")[j]
  h <- tb[pid==id&signal==g][order(-position)]
  ln(xp[1:2],yp(h$rel[1:2]),xp[2:3],yp(h$rel[2:3]),clrs[j],1.46)
  if(j==2)box(xp[2:3]-.91,yp(h$rel[2:3])-.91,1.82,1.82,clrs[j],"black",.48) else cir(xp[2:3],yp(h$rel[2:3]),if(j==1)1.06 else .84,clrs[j],"black",.43)
 }
 cir(xp[1],yp(1),1.04,"white","black",.82)
 txt(xp[3]-1.1,yp(h$rel[3])+if(i==1)-2.49 else 3.04,fmt(h$rel[3]),7.08)
 txt(xp,221.93,c("Outer","Inner","Core"),7.57)
}
txt(3.3,227.41,"Signal relative to the outer margin",7.58,"left")
for(j in 1:3){
 xx <- c(70,111,148)[j]
 ln(xx,227.41,xx+5.4,227.41,clrs[j],1.39)
 if(j==2)box(xx+1.85,226.56,1.7,1.7,clrs[j],"black",.5) else cir(xx+2.7,227.41,.99,clrs[j],"black",.45)
 txt(xx+7,227.41,c("ECM score","Pan-T","CD8 proxy")[j],7.55,"left")
}
txt(206.7,227.41,"513 paths",7.5,"right")
tag(1.8,231.9,16,"Core / outer expression",35.8,9.5)
gl <- c("ADAM12",mat)
txt(21.25+(1:4-.5)*10.6,242,gr$pid,7.66)
for(i in 1:7){
 yy <- 244.8+(i-1)*5.22
 val <- tb[signal==gl[i]&position==1][order(pid),rel]
 txt(20.1,yy+2.61,gl[i],7.59,"right")
 box(21.25+(0:3)*10.6,yy,10.6,5.22,heat(val-1,.95))
 txt(21.25+(1:4-.5)*10.6,yy+2.61,fmt(val),7.27)
}
box(21.25,244.8,42.4,36.54,NA,"black",.7)
txt(11.45,285.77,"Ratio",7.5)
grad(39,285.77,29.8,heat(seq(-.6,.6,length.out=201),.95))
txt(c(19.54,58.6),285.77,c("0.40","1.60"),7.15)
tag(66.1,231.9,17,"CD8 signal across tissue",103.7,9.4)
txt(102.27,241.9,"Whole section and matched paths",7.51)
xp <- function(x)84.5+x*86
box(84.5,245.45,48.59,33.7,NA,"black",.78)
for(i in 1:4){
 yy <- 249.65+(i-1)*8.34;id <- gr$pid[i]
 xx <- tb[pid==id&signal=="cd8norm"&position!=2][order(position),value]
 txt(83.3,yy,id,7.6,"right")
 box(71.47,yy-2.8,1.32,5.6,if(i==1)blue else orange)
 ln(xp(xx[1]),yy+.82,xp(xx[2]),yy-.82,purp,1.05)
 cir(xp(xx),yy+c(.82,-.82),1.06,c(navy,orange),"black",.54)
 xq <- xp(pt[pid==id,total])
 box(xq-.87,yy-2.75,1.74,1.74,"white","black",.8)
}
axisX(xp,279.15,seq(0,.5,.1),c("0","0.1","0.2","0.3","0.4","0.5"),7.04)
box(71,285.02,1.83,1.83,"white","black",.76)
txt(74.24,285.94,"Whole",7.3,"left")
cir(c(93.7,114.5),285.94,.99,c(orange,navy),"black")
txt(c(95.9,116.7),285.94,c("Outer","Core"),7.3,"left")
tag(136,231.9,18,"Local core-to-margin changes",175.92,9.13)
txt(170.78,241.88,"Lower signal in core (%)",7.57);txt(202.96,241.88,"ρ",8.37)
cols <- c("#B887AF","#E29099","#28B6D1","#F8E288")
for(i in 1:4){
 id <- gr$pid[i];q <- rate[pid==id]
 yy <- 249.53+(i-1)*8.29
 txt(149.04,yy,id,7.62,"right")
 v <- unlist(q[,.(both,matrix,cd,other)]);w <- c(0,cumsum(v)*45.5)
 for(j in 1:4)if(v[j]>0)box(150.26+w[j],yy-2.85,v[j]*45.5,5.7,cols[j],"black",.48)
 txt(150.26+w[2]/2,yy,sprintf("%.0f",100*v[1]),7.17)
 txt(202.96,yy,fmt(q$rho),7.14)
}
axisX(function(x)150.26+.455*x,278.44,c(0,25,50,75,100),sz=7.16)
box(c(137.7,152.4,166.7,181.6),284.65,2.65,2.65,cols,"black",.55)
txt(c(141.42,156.12,170.42,185.32),285.97,c("Both","ECM","CD8","Neither"),7.13,"left")
txt(2.7,290.78,"ECM score, six matrix genes     CD8 proxy, CD8A at T-marker-positive spots     Pan-T, CD3D / CD3E / TRAC     L–O, (n) cores",7.51,"left")
txt(2.7,294.69,"B, square-root x scale     R, Spearman ρ between local ECM and CD8 changes     Core and margins refer to epithelial enrichment",7.34,"left")
popViewport()
dev.off()
}
})
gc()

local({
root <- Sys.getenv("F5_HOME",file.path(Sys.getenv("LUAD_ROOT"),"analysis/Figure5/spatial"))
dir.create(root, recursive=TRUE, showWarnings=FALSE)
invisible(setwd(root))
atlas <- file.path(dirname(dirname(root)),"Figure1","reconstruction")
f2 <- file.path(dirname(dirname(root)),"Figure2")
f3 <- file.path(dirname(dirname(root)),"Figure3","response")
f4 <- file.path(dirname(dirname(root)),"Figure4","receptor")
library(Matrix)
library(data.table)
setDTthreads(3)
options(width=160,stringsAsFactors=FALSE)
set.seed(20261222)
for(p in c("tables","checks","cache"))dir.create(p,showWarnings=FALSE)
de <- fread(file.path(f4,"tables/F3_ADAM12配对全基因差异.csv"))
ec <- readRDS(file.path(f3,"cache/全通路.rds"))$REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION
mat <- de[adj.P.Val<.05&logFC>0&gene%in%ec,gene]
gr <- fread(file.path(f3,"tables/spatial_groups.csv"))[order(pid)]
a <- readRDS("cache/信号.rds"); z <- a$z
v <- readRDS("cache/路径.rds")
q <- readRDS("cache/图5.rds")
stopifnot(nrow(z)==13850,!anyDuplicated(z[,.(pid,barcode)]),length(mat)==6,nrow(q$d)==55,nrow(q$q)==22,sum(q$q$matched)==1070,nrow(v$wd)==265)
rc <- fread("tables/spatial_labels.csv");stopifnot(all(rc$pathology==q$gr$pathology))
at <- readRDS(file.path(f2,"cache/统计.rds"))
fib <- readRDS(file.path(f2,"cache/Fib_h.rds"))$d
fmat <- readRDS(file.path(f2,"cache/Fib_raw.rds"))$x
fib[,st:=at$map$Fib[cl]]
fib[,det:=as.numeric(fmat["ADAM12",cell]>0)]
x <- fib[!is.na(st),.(nF=.N,apos=sum(st=="COL11A1"&det>0)),by=pid]
tt <- readRDS(file.path(f2,"cache/T_h.rds"))$d
tt[,st:=at$map$T[cl]]
x <- merge(x,tt[!is.na(st),.(nT=.N,c8=sum(st%in%c("CD8 GZMK","CD8 GZMB"))),by=pid],by="pid")
x <- merge(x,q$d,by="pid");stopifnot(nrow(x)==55,all(x$apos==x$Apos),all(x$c8==x$cd8),all(x$Fib==x$nF),all(x$T==x$nT))
for(u in c("NMPR","MPR+")){
 r <- x[group==u,cor(apos/n,c8/n,method="spearman")]
 stopifnot(abs(r-q$st[g==u,rho])<1e-8)
}
checks <- list()
for(id in gr$pid){
 b <- readRDS(file.path(f3,"cache",paste0(id,"_ST.rds")))
 s <- z[pid==id];t <- v$tr[pid==id][order(core,direction,position)]
 X <- b$x[,s$barcode];umi <- colSums(X)
 e<-colMeans(log1p(t(t(as.matrix(X[mat,,drop=FALSE]))*1e4/umi)))
 cc<-log1p(X["CD8A",]*1e4/umi)*(colSums(X[c("CD3D","CD3E","TRAC"),])>0)
 stopifnot(max(abs(e-s$ECM6))<1e-8,max(abs(cc-s$cd8norm))<1e-8)
 ij <- match(t$barcode,s$barcode)
 stopifnot(all(s$zone[ij]==c("core","inner","outer")[t$position]),!anyDuplicated(t[,.(core,direction,position)]))
 test <- t[,.(n=.N,linear=diff(diff(array_row))==0 & diff(diff(array_col))==0,near=all(diff(array_row)^2*3+diff(array_col)^2==4)),by=.(core,direction)]
 stopifnot(all(test$n==3&test$linear&test$near))
 t[,w:=3/.N,by=core]
 cs <- t[,weighted.mean(cd8norm,w),by=position][order(position),V1]
 es <- t[,weighted.mean(ECM6,w),by=position][order(position),V1]
 stopifnot(max(abs(cs-q$tb[pid==id&signal=="cd8norm"][order(position),value]))<1e-9)
 stopifnot(max(abs(es-q$tb[pid==id&signal=="ECM6"][order(position),value]))<1e-9)
 region <- s$zone%in%c("inner","core")
 stats <- q$areas[pid==id]
 stopifnot(stats$pathology==rc[pid==id,pathology],stats$RECIST==rc[pid==id,imaging],stats$sites==sum(region),stats$n==length(cc),abs(stats$ratio-mean(cc[region])/mean(cc))<1e-9)
 stopifnot(abs(stats$cdPct-100*sum(cc[region])/sum(cc))<1e-8,abs(stats$sitePct-mean(region)*100)<1e-8)
 checks[[id]] <- data.table(pid=id,n=nrow(s),paths=nrow(test),core=uniqueN(t$core),cdRatio=cs[1]/cs[3],matrixRatio=es[1]/es[3])
}
qa <- rbindlist(checks);print(qa);stopifnot(sum(qa$paths)==513,sum(qa$core)==265)
fwrite(qa,"checks/独立复算.csv")
stopifnot(file.exists(file.path(outdir5,"Figure5.pdf")))
capture.output(list(R=R.version.string, packages=loadedNamespaces()),sapply(c("RANN","Matrix","data.table"),packageVersion),file="checks/会话.txt")
cat("PASS\n")
})
gc()
stopifnot(all(file.copy(list.files("tables",full.names=TRUE),file.path(outdir5,"tables"),overwrite=TRUE)))
file.copy("checks/会话.txt",file.path(outdir5,"scripts"),overwrite=TRUE)
