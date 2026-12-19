if (!nzchar(Sys.getenv("LUAD_ROOT"))) stop("Set LUAD_ROOT or use pipeline.py")
library(data.table)
sourcePath <- Sys.getenv("S3_SOURCE",file.path(normalizePath(".",winslash="/"),"tables"))
outdir <- Sys.getenv("S3_OUTPUT",file.path(tempdir(),"S3_render"))
dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
af <- fread(file.path(sourcePath,"A_51个关联ECM14的调控因子.csv"))
bf <- fread(file.path(sourcePath,"B_活性和靶点效应与置信区间.csv"))
cf <- fread(file.path(sourcePath,"C_共同功能模块成员变化.csv"))
df <- fread(file.path(sourcePath,"D_共同模块患者配对差值.csv"))
ts <- fread(file.path(sourcePath,"D_共同模块患者统计.csv"))
stopifnot(nrow(af)==51,all(bf$beta[1:2]<0),nrow(cf)==22,nrow(df)==42)
flag <- af$screen & af$rec_same & af$Rec_p<.05
stopifnot(sum(flag)==1,af$source[flag]=="FOSL1")
black <- "#000000";red <- "#AA3844";blue <- "#3283A6";teal <- "#0F8B88"
orange <- "#E37632";purp <- "#524079"
hh <- 171.5
for(tag3 in c("",LETTERS[1:4])){
sel3 <- if(tag3=="")seq_len(4L) else match(tag3,LETTERS)
cairo_pdf(file.path(outdir,paste0("FigureS3",tag3,".pdf")),width=210/25.4,height=hh/25.4,pointsize=9,family="Arial",bg="white")
par(mar=rep(0,4),mgp=c(0,0,0),xaxs="i",yaxs="i",xpd=NA,ps=9,family="Arial",font=1,font.main=1,fg=black,col=black,col.axis=black,col.lab=black,lwd=.97)
plot.new();plot.window(xlim=c(0,210),ylim=c(hh,0))
x0 <- c(1.8,83.2,1.8,105.3);y0 <- c(5.3,5.3,79.5,79.5)
text(x0[sel3],y0[sel3],LETTERS[sel3],cex=18/9,adj=c(0,.5))
text(x0[sel3]+7.65,y0[sel3]+.15,c("ECM-linked regulators in F3","FOSL1 activity and ITGAV expression","ITGAV and the syndecan module","Syndecan interactions in F3")[sel3],cex=11.25/9,adj=c(0,.5))
if(1%in%sel3){
ax0 <- 14.6; ax1 <- 78.9; ay0 <- 61.7; ay1 <- 16.9
sx <- (ax1-ax0)/2.2;sy <- (ay0-ay1)/1.35
xx <- ax0+sx*.9;yy <- ay1+sy*.6
text(4.1,12,"ECM14 targets",adj=c(0,.5),cex=8.85/9)
points(c(29,40,52),rep(12,3),pch=21,cex=.93*sqrt(c(1,3,6)),bg="#7CC7CF",lwd=.76)
text(c(32.25,43.3,55.8),12,c("1","3","6"),cex=8.75/9)
text(70.7,12,"51 TFs",cex=8.75/9)
rx <- c(-.8,-.4,0,.4,.8,1.2)
ry <- c(-.6,-.3,0,.3,.6)
rect(ax0,ay1,ax1,ay0,border=black,lwd=.94)
segments(xx,ay1,xx,ay0,lwd=.76,lty="32")
segments(ax0,yy,ax1,yy,lwd=.76,lty="32")
segments(xx+sx*rx,ay0,xx+sx*rx,ay0+1.1)
segments(ax0-1.1,yy-sy*ry,ax0,yy-sy*ry)
text(xx+sx*rx,ay0+3.6,sub("^-","−",rx),cex=8.35/9)
text(ax0-2.1,yy-sy*ry,sub("^-","−",ry),cex=8.35/9,adj=c(1,.5))
text((ax0+ax1)/2,70.4,"TF activity vs. M4 abundance (β)",cex=8.95/9)
text(3.45,(ay0+ay1)/2,"Dual-receptor contrast (β)",cex=9/9,srt=90)
xi <- xx+sx*af$M4_beta;yi <- yy-sy*af$Rec_beta
ord <- order(-af$n14)
for(jj in ord[!flag[ord]])points(xi[jj],yi[jj],pch=21,cex=.93*sqrt(af$n14[jj]),bg=adjustcolor("#28B6D1",alpha.f=.59),lwd=.67)
points(xi[flag],yi[flag],pch=21,bg=orange,lwd=.75,cex=.93*sqrt(af$n14[flag]))
points(xi[flag],yi[flag],pch=1,col=orange,lwd=1.04,cex=1.71)
text(xi[flag]+3.2,yi[flag]+.3,"FOSL1",cex=9.1/9,adj=c(0,.5))
}
if(2%in%sel3){
bx <- 165.15; stepb <- 21.65; bl <- bx-1.4*stepb;br <- bx+.7*stepb
text(c(96.1,129.3,157.5,187.1,202.1),12.2,c("F3 comparison","n","Estimate (95% CI)","β","P"),adj=c(.5,.5),cex=8.9/9)
text(85,18.3,"FOSL1 activity",adj=c(0,.5),cex=9.5/9)
text(85,39.25,"ITGAV expression",adj=c(0,.5),cex=9.5/9)
rect(bl,16.2,br,61.7,lwd=.94,border=black)
segments(bx,16.2,bx,61.7,lty="32",lwd=.77)
yb <- c(24.15,31.15,44.8,51.75,58.65)
bLabs <- c("M4 abundance","TGFBR1/2 co-detection","M4 abundance","TGFBR1/2 co-detection","ADAM12 detection")
text(85,yb,bLabs,cex=8.75/9,adj=c(0,.5))
text(129.3,yb,bf$n,cex=8.8/9)
ins <- c(blue,blue,red,red,red)
lo <- bx+stepb*bf$low;hi <- bx+stepb*bf$high
segments(lo,yb,hi,yb,col=ins,lwd=1.65)
segments(c(lo,hi),rep(yb,2)-1.05,c(lo,hi),rep(yb,2)+1.05,col=rep(ins,2),lwd=1.15)
points(bx+stepb*bf$beta,yb,pch=c(21,21,22,22,22),cex=1.34,bg=ins,lwd=.81)
text(187.1,yb,sub("^-","−",sprintf("%.2f",bf$beta)),cex=8.75/9)
text(202.1,yb,ifelse(bf$p<.001,"<0.001",sprintf("%.3f",bf$p)),cex=8.7/9)
bti <- c(-1,-.5,0,.5)
segments(bx+bti*stepb,61.7,bx+bti*stepb,62.85)
text(bx+bti*stepb,65.3,sub("^-","−",bti),cex=8.35/9)
text((bl+br)/2,70.4,"Model coefficient (β)",cex=8.95/9)
}
if(3%in%sel3){
cx <- 52.8;cy <- 124.5
palf <- colorRampPalette(c("#3E5B85","#3283A6","#A4DBE1","#FFF8E8","#F8CB78","#E37632","#AA3844"),space="Lab")(241)
sm <- 0.60
n3 <- nrow(cf)
ang <- -pi/2+((seq_len(n3)-.5)*2*pi/n3)
for(j in seq_len(n3)){
 v <- ang[j]
 aj <- seq(v-pi/n3+.010,v+pi/n3-.010,length.out=41)
 for(k in 1:2){
  val <- c(cf$avg_Rec[j],cf$avg_ADAM[j])[k]
  colour <- palf[1+round(240*(max(-sm,min(sm,val))+sm)/(sm*2))]
  r1 <- c(22.2,28.2)[k];r2 <- r1+5.6
  polygon(cx+c(r1*cos(aj),r2*cos(rev(aj))),cy+c(r1*sin(aj),r2*sin(rev(aj))),col=colour,border=black,lwd=.52)
 }
 xt <- cx+35.7*cos(v)
 yt <- cy+35.55*sin(v)
 text(xt,yt,cf$gene[j],adj=c(if(cos(v)>0)0 else 1,.5),cex=8.35/9)
}
text(cx,cy-13.25,"CollecTRI prior",cex=8.9/9)
points(c(cx-11,cx+11),rep(cy-5.65,2),pch=c(21,22),bg=c(blue,red),cex=2.25,lwd=.84)
segments(cx-8.8,cy-5.65,cx+7.5,cy-5.65,lty="42",lwd=1.4)
segments(cx+7.55,cy-7.8,cx+7.55,cy-3.5,lwd=1.5)
text(c(cx-11,cx+11),cy-.65,c("FOSL1","ITGAV"),cex=8.9/9)
text(cx,cy+6.5,"Inner   TGFBR1/2",cex=8.3/9)
text(cx,cy+11.4,"Outer   ADAM12",cex=8.3/9)
text(5,165.9,expression(plain("Mean Δ log")[2]~plain("CPM")),adj=c(0,.5),cex=8.8/9)
vb <- seq(37,97,length.out=242)
rect(vb[-242],163.15,vb[-1],166.15,border=NA,col=palf)
rect(37,163.15,97,166.15,border=black,lwd=.7)
text(seq(37,97,length.out=5),168.65,c("−0.6","−0.3","0","0.3","0.6"),cex=8.25/9)
}
if(4%in%sel3){
x0 <- 121.3;x1 <- 206.8
yx <- 129.7;ys <- 51.4
dc <- c(144,185)
dots <- c("#0F8B88","#885287")
text(dc,87.9,c("TGFBR1/2 co-detection","ADAM12 detection"),cex=9.3/9)
text(dc,93.55,sprintf("n = %d     P = %.3f",ts$n,ts$p),cex=8.95/9)
segments(x0,yx-.61*ys,x0,yx+.53*ys,lwd=.97)
segments(x0,yx+.53*ys,x1,yx+.53*ys,lwd=.97)
yticks <- seq(-.4,.6,.2)
yticks[abs(yticks)<1e-6] <- 0
segments(x0-1.2,yx-yticks*ys,x0,yx-yticks*ys)
text(x0-2.65,yx-yticks*ys,sub("^-","−",yticks),cex=8.65/9,adj=c(1,.5))
text(109.1,127.65,"Paired change in module score",cex=9.05/9,srt=90)
segments(x0,yx,x1,yx,lty="32",lwd=.78)
for(j in 1:2){
 z <- sort(df[context==ts$context[j],delta])
 x <- dc[j];ink <- dots[j]
 quart <- quantile(z,c(.25,.5,.75),names=FALSE)
 iqr <- quart[3]-quart[1]
 bounds <- range(z[z>=quart[1]-1.5*iqr & z<=quart[3]+1.5*iqr])
 qq <- yx-ys*c(bounds,quart)
 segments(x,qq[1],x,qq[3],lwd=1)
 segments(x,qq[2],x,qq[5],lwd=1)
 segments(x-3.7,qq[1:2],x+3.7,qq[1:2],lwd=1)
 rect(x-8.2,qq[5],x+8.2,qq[3],col=adjustcolor(ink,alpha.f=.17),border=black,lwd=1.03)
 segments(x-8.2,qq[4],x+8.2,qq[4],lwd=1.85)
 vy <- yx-ys*z
 off <- rep(0,length(z))
 for(k in seq_along(z)){
  prior <- seq_len(k-1)
  for(shift in c(0,as.vector(rbind(1:30,-(1:30))))*.35){
   if(all((shift-off[prior])^2+(vy[k]-vy[prior])^2>=2.75^2)){off[k]<-shift;break}
  }
 }
 points(x+off,vy,pch=21,bg=ink,cex=1.4,lwd=.79)
 text(x,161.2,sprintf("Higher in %d/%d",sum(z>0),length(z)),cex=8.8/9)
 text(x,166.45,sprintf("Median Δ = %+.3f",median(z)),cex=8.6/9)
}
}
invisible(dev.off())
}
