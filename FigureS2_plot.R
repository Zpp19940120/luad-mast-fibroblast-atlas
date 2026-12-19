if (!nzchar(Sys.getenv("LUAD_ROOT"))) stop("Set LUAD_ROOT or use pipeline.py")
library(data.table)
sourcePath <- Sys.getenv("S2_SOURCE",file.path(normalizePath(".",winslash="/"),"tables"))
out <- Sys.getenv("S2_OUTPUT",file.path(tempdir(),"S2_render"))
dir.create(out,showWarnings=FALSE,recursive=TRUE)
gps <- c("MPR+","NMPR")
A <- fread(file.path(sourcePath,"A_展示通路及核心基因.csv"))
stopifnot(nrow(A)==10)
B <- fread(file.path(sourcePath,"B_共现与95CI.csv"))
C <- fread(file.path(sourcePath,"C_两组免疫状态比较.csv"))
D <- fread(file.path(sourcePath,"D_M4样与耗竭型CD8.csv"))
ex <- fread(file.path(sourcePath,"CD_外部逐样本.csv"))
gcol <- c("MPR+"="#3283A6","NMPR"="#E37632")
fcol <- c("F2"="#3283A6","F3"="#AA3844")
black <- "#000000"
L <- c(1.2,104.7,1.2,104.7)
T0 <- c(1,1,79,79)
pos <- data.table(panel=LETTERS[1:4],left=L,top=T0,right=c(104.6,209.5,104.6,209.5),bottom=c(78.8,78.8,155,155))
for(tag in c("",LETTERS[1:4])){
selected <- if(tag=="")1:4 else match(tag,LETTERS)
pageh <- 155.5
pad <- 0
prepdf <- file.path(out,paste0("FigureS2",tag,".pdf"))
cairo_pdf(prepdf,width=210/25.4,height=pageh/25.4,pointsize=9,family="Arial",bg="white")
par(mar=rep(0,4),mgp=c(0,0,0),xaxs="i",yaxs="i",xpd=NA,ps=9,family="Arial",font=1,font.main=1,fg=black,col=black,col.axis=black,col.lab=black,lwd=.98)
plot.new();plot.window(xlim=c(0,210),ylim=c(155.5+pad,-pad))
text(L[selected]+.6,T0[selected]+3.9,LETTERS[selected],cex=18/9,adj=c(0,.5))
ix3 <- intersect(selected,1:3)
if(length(ix3)>0)text(L[ix3]+8.8,T0[ix3]+4.1,c("Paired F2 and F3 profiles in 24 patients","Fibroblast–vascular cell correlations","Immune cell fractions in GSE243013")[ix3],cex=11.1/9,adj=c(0,.5))
if(4%in%selected)text(L[4]+8.8,T0[4]+4.1,expression(plain("CD8")^"+"~plain("T cell exhaustion in GSE243013")),cex=11.1/9,adj=c(0,.5))
if(1%in%selected){
rect(c(18,56),10.75,c(23.4,61.4),13.6,col=fcol,border=NA)
text(c(25.3,63.3),12.25,expression(plain("F2   C7")^"+",plain("F3   COL11A1")^"+"),cex=9.4/9,adj=c(0,.5))
text(97.8,12.2,"NES",cex=9.2/9)
ay <- c(seq(19,39,5),seq(45,65,5))
xzero <- 68
astep <- 7.05
text(2.6,ay,A$display,cex=8.65/9,adj=c(0,.5))
rect(xzero,ay-1.52,xzero+A$NES*astep,ay+1.52,col=fcol[A$direction],border=NA)
segments(xzero,16.55,xzero,68,lwd=.82)
text(97.8,ay,sub("^-","−",sprintf("%.2f",A$NES)),cex=8.65/9)
xt <- -2:3
segments(xzero-2.7*astep,68,xzero+3.22*astep,68,lwd=.95)
segments(xzero+xt*astep,68,xzero+xt*astep,69.15)
text(xzero+xt*astep,71.6,sub("^-","−",xt),cex=8.4/9)
text(70.5,76.05,"Normalized enrichment score",cex=8.8/9)
}
if(2%in%selected){
bname <- c("F2 – Endothelial","F2 – Mural","F3 – Endothelial","F3 – Mural")
bp <- c(23.1,35.4,47.7,60)
bzero <- 160.2; bstep <- 22.5
xx <- bzero+c(-1,1)*bstep
points(c(116.8,161.5),c(12,12),pch=c(21,22),cex=1.31,bg=gcol,col=black,lwd=.79)
text(c(120,164.7),12,paste0(gps,"  (n = ",B[match(gps,group),n],")"),cex=9.2/9,adj=c(0,.5))
text(c(120.4,190.2,202.6),17.2,c("Cell pair","ρ","P"),cex=8.75/9)
rect(xx[1],16.1,xx[2],68,col=NA,border=black,lwd=.93)
segments(bzero,16.1,bzero,68,lty="22",lwd=.73)
text(106.5,bp,bname,adj=c(0,.5),cex=8.7/9)
for(ii in 1:4){
 sub <- B[x==c("C7","C7","COL11A1","COL11A1")[ii] & y==c("Endothelial","Mural","Endothelial","Mural")[ii]]
 sub <- sub[match(gps,group)]
 yy <- bp[ii]+c(-2.55,2.55)
 lo <- bzero+bstep*sub$lo; hi <- bzero+bstep*sub$hi
 segments(lo,yy,hi,yy,col=gcol,lwd=1.72)
 segments(c(lo,hi),rep(yy,2)-.92,c(lo,hi),rep(yy,2)+.92,col=rep(gcol,2),lwd=1.26)
 points(bzero+bstep*sub$rho,yy,pch=c(21,22),cex=1.2,bg=gcol,lwd=.8)
 text(190.2,yy,sub("^-","−",sprintf("%.2f",sub$rho)),cex=8.5/9)
 text(202.6,yy,ifelse(sub$p<.001,"<0.001",sprintf("%.3f",sub$p)),cex=8.4/9)
}
bt <- seq(-1,1,.5)
segments(bzero+bt*bstep,68,bzero+bt*bstep,69.15)
text(bzero+bt*bstep,71.6,sub("^-","−",bt),cex=8.4/9)
text(bzero,76.05,"Spearman ρ (95% CI)",cex=8.8/9)
}
y0 <- 137.8
baseY <- 139.5
if(3%in%selected){
y0 <- 137.8
baseY <- 139.5
cx0 <- c(10.4,61.8)
cx1 <- c(50.1,101.5)
for(ii in 1:2){
 ep <- C[ii]
 x0 <- cx0[ii]; x1 <- cx1[ii]
 center <- (x0+x1)/2
 text(center,91.2,expression(plain("FOXP3")^"+"~plain("Treg / T cells (%)"),plain("M4-like cells / mast cells (%)"))[ii],cex=9.55/9)
 text(center,97.05,sprintf("P = %.3f",ep$p),cex=9/9)
 gy <- if(ii==1)c(0,5,10,15,20) else c(0,1,3,10,32)
 gy0 <- if(ii==1)gy else log1p(gy)
 ys <- 35.3/max(gy0)
 segments(x0,101.2,x0,baseY+.05,lwd=.98)
 segments(x0,baseY,x1,baseY,lwd=.98)
 segments(x0-1.15,y0-ys*gy0,x0,y0-ys*gy0)
 text(x0-2.45,y0-ys*gy0,gy,cex=8.6/9,adj=c(1,.5))
 xs <- x0+c(.26,.75)*(x1-x0)
 segments(xs[1],99.95,xs[2],99.95,lwd=.85)
 segments(xs,99.95,xs,101.05,lwd=.85)
 for(jj in 1:2){
  vals <- sort(ex[group==gps[jj] & !is.na(get(ep$variable)),get(ep$variable)])
  x <- xs[jj]
  ink <- gcol[jj]
  br <- quantile(vals,c(.25,.5,.75),names=FALSE)
  iqr <- br[3]-br[1]
  ends <- range(vals[vals>=br[1]-1.5*iqr & vals<=br[3]+1.5*iqr])
  rr <- if(ii==1)c(ends,br) else log1p(c(ends,br))
  p0 <- y0-ys*rr
  segments(x,p0[1],x,p0[3],lwd=.95)
  segments(x,p0[2],x,p0[5],lwd=.95)
  segments(x-2.2,p0[1:2],x+2.2,p0[1:2],lwd=.95)
  rect(x-5.35,p0[5],x+5.35,p0[3],col=adjustcolor(ink,alpha.f=.18),border=black,lwd=1.0)
  segments(x-5.3,p0[4],x+5.3,p0[4],lwd=1.75)
  py <- y0-ys*if(ii==1)vals else log1p(vals)
  shift <- rep(0,length(py))
  for(kk in seq_along(py)){
   idx <- seq_len(kk-1)
   for(dd in c(0,as.vector(rbind(1:18,-(1:18))))*.42){
    if(all((dd-shift[idx])^2+(py[kk]-py[idx])^2>=2.43^2)){shift[kk]<-dd;break}
   }
  }
  points(x+shift,py,bg=ink,pch=21,lwd=.77,cex=1.12)
  text(x,144.4,gps[jj],cex=9.1/9)
  text(x,149.6,sprintf("n = %d",length(vals)),cex=8.6/9)
 }
}
}
if(4%in%selected){
dx0 <- c(119.7,166.6)
dx1 <- c(160.25,207.15)
xstep <- 34.95/log1p(32)
yt <- c(0,15,30,45,60)
ystep <- 35.3/60
text(107.2,120.7,expression(plain("Exhausted / CD8")^"+"~plain("T cells (%)")),srt=90,cex=8.9/9)
for(ii in 1:2){
 z <- ex[group==gps[ii] & useD==TRUE][order(m4_pct,tex_pct)]
 sumr <- D[group==gps[ii]]
 x0 <- dx0[ii];x1 <- dx1[ii];mid <- (x0+x1)/2
 text(mid,91.2,sprintf("%s  (n = %d)",gps[ii],nrow(z)),cex=9.55/9)
 text(mid,97.05,sub("−0.00","0.00",gsub("-","−",sprintf("ρ = %.2f    P = %.3f",sumr$rho,sumr$p))),cex=8.7/9)
 segments(x0,101.2,x0,baseY,lwd=.98)
 segments(x0,baseY,x1,baseY,lwd=.98)
 segments(x0-1.1,y0-yt*ystep,x0,y0-yt*ystep)
 if(ii==1)text(x0-2.4,y0-yt*ystep,yt,adj=c(1,.5),cex=8.5/9)
 xt <- c(0,1,3,10,32)
 xt0 <- x0+3.75+xstep*log1p(xt)
 segments(xt0,baseY,xt0,baseY+1.2)
 text(xt0,143.35,xt,cex=8.45/9)
 px <- x0+3.75+xstep*log1p(z$m4_pct)
 py <- y0-ystep*z$tex_pct
 offset <- rep(0,length(px))
 ix <- which(z$m4_pct==0)
 if(length(ix)>1){
  overlap <- cumsum(c(1,abs(diff(py[ix]))>2.15))
  for(id in unique(overlap)){
   sel <- ix[overlap==id]; offset[sel] <- 2.13*(seq_along(sel)-(length(sel)+1)/2)
  }
 }
 points(px+offset,py,bg=gcol[ii],pch=21,lwd=.81,cex=1.13)
}
text(163.3,149.45,"M4-like cells / mast cells (%)",cex=9.4/9)
}
invisible(dev.off())
}
