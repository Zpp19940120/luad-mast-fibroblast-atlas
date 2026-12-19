if (!nzchar(Sys.getenv("LUAD_ROOT"))) stop("Set LUAD_ROOT or use pipeline.py")
library(data.table)
library(png)
out <- Sys.getenv("S5_OUTPUT",file.path(tempdir(),"S5_render"))
layer <- Sys.getenv("S5_LAYERS",file.path(normalizePath(".",winslash="/"),"scripts","inputs"))
dir.create(out,recursive=TRUE,showWarnings=FALSE)
a <- fread("tables/A_两组绘图宽表.csv")
b <- fread("tables/B_两区绘图宽表.csv")[is.finite(d_Stroma+d_Tumor)]
c1 <- fread("tables/C_克隆内比较绘图宽表.csv")
st <- fread("tables/ABC_患者级配对检验.csv")
r <- fread("tables/BC_空间视野与克隆.csv")
cam <- fread("tables/BC_空间图颜色.csv")
clr <- setNames(cam$color,cam$label)
a[,id:=as.integer(sub("LUAD_P","",pid))]
a[,delta:=ECM_Detected-ECM_Undetected]
setorder(a,id)
c1[,id:=as.integer(sub('LUAD_P','',pid))]
setorder(c1,id)
stopifnot(nrow(a)==11,nrow(b)==10,nrow(c1)==7,all(c1$clones_Stroma==c1$clones_Tumor),all(r$width/r$height==11/8))
black <- "#000000";org <- "#E37632";navy <- "#3E5B85";teal <- clr[['Stroma']];violet <- clr[['Tumor']]
w <- 210;h <- 150
for (tag5 in c("",LETTERS[1:3])){
sel <- if(tag5=="")1:3 else match(tag5,LETTERS)
cairo_pdf(file.path(out,paste0("FigureS5",tag5,".pdf")),width=w/25.4,height=h/25.4,pointsize=9,bg="white",family="Arial")
par(mar=rep(0,4),xaxs="i",yaxs="i",xpd=NA,ps=9,family="Arial",font=1,font.main=1,fg=black,col=black,col.axis=black,col.lab=black,lwd=1,lend="butt")
plot.new()
plot.window(xlim=c(0,w),ylim=c(h,0))
text(c(1.7,64,1.7)[sel],c(5,5,81.2)[sel],LETTERS[sel],cex=18/9,adj=c(0,.5))
text(c(9.5,71.8,9.5)[sel],c(5.1,5.1,81.3)[sel],c("Fibroblast ECM program","CD8+ T-cell proximity to ADAM12-positive fibroblasts","CD8+ T cells sharing TCRα and TCRβ CDR3 sequences across regions")[sel],cex=11.15/9,adj=c(0,.5))
if(1 %in% sel){
ax <- 11;ar <- 61
ay <- seq(21.3,60.8,length.out=nrow(a))
s <- (ar-ax)/.235;az <- ax+.055*s
text(31.7,11.4,"ADAM12 detected − undetected",cex=9.7/9)
text(31.7,16.4,sprintf("%s pairs     n = %d     P = %.3f",format(sum(fread("tables/A_患者基质评分及VCAN.csv")[arm=="Detected"]$n),big.mark=","),nrow(a),st$p[1]),cex=9.5/9)
rect(pmin(az,az+s*a$delta),ay-1.33,pmax(az,az+s*a$delta),ay+1.33,col=ifelse(a$delta>0,org,navy),border=NA)
segments(az,19.2,az,63.5,col=black,lwd=.96)
text(ax-1.05,ay,paste0("P",a$id),adj=c(1,.5),cex=1)
segments(ax,63.5,ar,63.5)
ticks <-c(-.05,0,.05,.10,.15)
segments(az+ticks*s,63.5,az+ticks*s,64.5)
text(az+ticks*s,66.9,gsub("-","−",sprintf("%.2f",ticks),fixed=TRUE),cex=1)
text((ax+ar)/2,72.25,"Paired change in ECM score",cex=9.8/9)
}
for(i in which(2:3%in%sel)){
 im <- png::readPNG(file.path(layer,paste0(r$tag[i],"_空间多边形.png")),native=TRUE)
 stopifnot(abs(ncol(im)/nrow(im)-11/8)<.001)
 left <- c(65.2,2.3)[i];top <- c(15.4,90.3)[i]
 wi <- c(72.6,78.1)[i];he <- wi*8/11
 rasterImage(im,left,top+he,left+wi,top,interpolate=TRUE)
 rect(left,top,left+wi,top+he,border=black,lwd=1,col=NA)
 if(i==1){
   rcenter <- .5+(r$cy[2]-r$cy[1])/r$height[1]
   rect(left+wi*.25,top+he*(rcenter-.25),left+wi*.75,top+he*(rcenter+.25),border=black,lwd=1.4,col=NA)
 }
 if(i==2){
   f <- fread('tables/C_显示的共享克隆细胞.csv')
   xt <- left+wi*((f$x-r$cx[2])/r$width[2]+.5)
   yt <- top+he*((f$y-r$cy[2])/r$height[2]+.5)
   dx <- ifelse(f$x>7200,ifelse(f$x<7240,-1,1),1)
   dx[f$x>7290] <- -1
   dy <- ifelse(f$y>8900,ifelse(f$x<7240,-.95,-.2),-.72)
   dy[f$y<8750] <- .60
   for(j in 1:nrow(f)){
     arrows(xt[j]+5.55*dx[j],yt[j]+5.55*dy[j],xt[j]+1.9*dx[j],yt[j]+1.9*dy[j],length=.072,angle=24,lwd=2.7,col="#FFFFFF")
     arrows(xt[j]+5.55*dx[j],yt[j]+5.55*dy[j],xt[j]+1.9*dx[j],yt[j]+1.9*dy[j],length=.072,angle=24,lwd=1.34,col=black)
   }
 }
 scaleum <- c(100,50)[i];len <- wi*scaleum/r$width[i]
 scaleLeft <- left
 if(i==1){
  rect(left+wi-28.5,top+he-5.7,left+wi-.65,top+he-.72,col="#FFFFFF",border=NA)
  text(left+wi-20.3,top+he-3.06,"100 µm",cex=1)
  segments(left+wi-1.6-len,top+he-3.06,left+wi-1.6,top+he-3.06,lwd=2.75)
 } else {
 rect(scaleLeft+1.1,top+he-7.4,scaleLeft+21.3,top+he-1.1,col="#FFFFFF",border=NA)
 text(scaleLeft+11.2,top+he-5.13,paste(scaleum,"µm"),cex=9/9)
 segments(scaleLeft+11.2-len/2,top+he-2.37,scaleLeft+11.2+len/2,top+he-2.37,lwd=2.7)
 }
}
if(2%in%sel){
text(101.5,11.5,"LUAD_P9  ·  Tumor–stroma interface",cex=9.7/9)
bx <- 153.9;br <- 207.2;bt <- 19.1;bottom <- 62.35
text(174.8,11.5,"Nearest ADAM12+ fibroblast",cex=9.6/9)
text(180.3,16.1,sprintf("n = 10     P = %.3f",st$p[3]),cex=9.6/9)
segments(bx,bt,bx,bottom)
segments(bx,bottom,br,bottom)
yt <- seq(0,200,50)
ys <- bottom-yt/225*(bottom-bt)
segments(bx-1.2,ys,bx,ys)
text(bx-1.8,ys,yt,cex=1,adj=c(1,.5))
text(142.6,mean(c(bt,bottom)),"Median distance (µm)",cex=9.7/9,srt=90)
xpair <- c(166.45,194.9)
text(xpair,66.1,c("Stroma","Tumor"),cex=1.08)
y0 <- bottom-b$d_Stroma/225*(bottom-bt)
y1 <- bottom-b$d_Tumor/225*(bottom-bt)
o0 <- c(0,1.5,-1.5,1.5,-1.5,1.5,-1.5,1.5,-1.5,0)[rank(y0)]
o1 <- c(0,1.5,-1.5,1.5,-1.5,1.5,-1.5,1.5,-1.5,0)[rank(y1)]
segments(xpair[1]+o0,y0,xpair[2]+o1,y1,col="#6486AC",lwd=1.02)
points(xpair[1]+o0,y0,pch=21,col=black,bg=teal,lwd=.8,cex=1.48)
points(xpair[2]+o1,y1,pch=21,col=black,bg=violet,lwd=.8,cex=1.48)
legx <- c(66.8,96.5,140.1,176.7)
points(legx,rep(73,4),pch=rep(22,4),cex=1.35,lwd=.75,bg=clr[c("Cancer","ADAM12","Stroma","Tumor")])
text(legx+2.75,73,c("Cancer cell","ADAM12+ fibroblast","Stromal CD8","Tumor CD8"),adj=c(0,.5),cex=9.35/9)
}
if(3%in%sel){
text(41.35,86.9,"LUAD_P9  ·  One shared clonotype",cex=9.7/9)
text(145.3,86.9,sprintf("%d shared clonotypes    ·    %d cells    ·    %d patients    ·    P = %.3f",sum(c1$clones_Stroma),sum(c1$cells_Stroma+c1$cells_Tumor),nrow(c1),st$p[4]),cex=9.65/9)
cx <- 136.7;cr <- 207.1
cy <- seq(99.2,133.4,length.out=nrow(c1))
text(c(88.8,103.8,121.2),93.3,c("Case","Clones","CD8 cells"),cex=9.4/9)
points(c(151.7,181.5),rep(93.3,2),pch=21,bg=c(teal,violet),cex=1.26,lwd=.8)
text(c(154.3,184.1),93.3,c("Stroma","Tumor"),cex=9.4/9,adj=c(0,.5))
text(88.8,cy,paste0("P",c1$id),cex=1.04)
text(103.8,cy,c1$clones_Stroma,cex=1.04)
text(121.2,cy,c1$cells_Tumor+c1$cells_Stroma,cex=1.04)
stx <- cx+(cr-cx)*c1$med_Stroma/180
tux <- cx+(cr-cx)*c1$med_Tumor/180
segments(stx,cy,tux,cy,lwd=1.18,col=navy)
points(stx,cy,pch=21,col=black,bg=teal,lwd=.85,cex=1.5)
points(tux,cy,pch=21,col=black,bg=violet,lwd=.85,cex=1.5)
segments(cx,137.1,cr,137.1)
tick <- seq(0,180,30)
xs <- cx+(cr-cx)*tick/180
segments(xs,137.1,xs,138.2)
text(xs,140.7,tick,cex=1)
text((cx+cr)/2,146.2,"Distance to ADAM12+ fibroblasts (µm)",cex=9.75/9)
}
invisible(dev.off())
}
