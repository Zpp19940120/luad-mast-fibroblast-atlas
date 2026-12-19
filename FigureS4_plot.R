if (!nzchar(Sys.getenv("LUAD_ROOT"))) stop("Set LUAD_ROOT or use pipeline.py")
library(data.table)
src <- Sys.getenv("S4_TABLES","tables")
out <- Sys.getenv("S4_OUTPUT",file.path(tempdir(),"S4_render"))
dir.create(out,showWarnings=FALSE,recursive=TRUE)
aa <- fread(file.path(src,"A_患者刺激特征分数.csv"))
ast <- fread(file.path(src,"A_实验应答与M4比例模型.csv"))
bb <- fread(file.path(src,"B_配体刺激与联合处理效应.csv"))
cc <- fread(file.path(src,"C_各动物的Adam12与ECM.csv"))
dd <- fread(file.path(src,"D_各样本的ECM.csv"))
eff <- fread(file.path(src,"CD_逐模型效应及双侧精确置换检验.csv"))
nw <- fread(file.path(src,"CD_全量人鼠同源基因及固定权重.csv"))[included==TRUE,.N]
ma <- lm(score~M4z+study,data=aa)
stopifnot(nrow(aa)==17,nrow(bb)==3,nrow(cc)==6,nrow(dd)==7,nrow(eff)==3,
          max(abs(ast$beta-coef(ma)))<1e-7)
bta <- ast[term=='M4z']
aa[,adjusted:=as.numeric(residuals(ma))+M4z*bta$beta]
grid <- seq(min(aa$M4z),max(aa$M4z),length.out=240)
Z <- cbind(1,grid,mean(aa$study=="In-house"))
fity <- drop(Z%*%coef(ma))
moe <- sqrt(diag(Z%*%vcov(ma)%*%t(Z)))*qt(.975,df.residual(ma))
stopifnot(max(abs(fity-grid*bta$beta))<1e-7,abs(coef(lm(adjusted~M4z,data=aa))[2]-bta$beta)<1e-7)
if (dir.exists('计算')){
  fwrite(aa,'计算/A_各患者在图中坐标.csv')
  fwrite(data.table(x=grid,y=fity,low=fity-moe,high=fity+moe),'计算/A_回归线与均值区间.csv')
}
black <- "#000000"
blue <- "#3283A6"
teal <- "#0F8B88"
red <- "#AA3844"
navy <- "#3E5B85"
orange <- "#E37632"
purple <- "#885287"
pale <- "#BCE5EB"
w <- 210; h <- 132
for (tag4 in c("",LETTERS[1:4])){
choose4 <- if(tag4=="")1:4 else which(LETTERS[1:4]==tag4)
cairo_pdf(file.path(out,paste0("FigureS4",tag4,".pdf")),width=w/25.4,height=h/25.4,pointsize=9,bg="white",family="Arial")
par(mar=rep(0,4),xaxs='i',yaxs='i',xpd=NA,ps=9,family="Arial",font=1,font.main=1,fg=black,col=black,col.axis=black,col.lab=black,lwd=1,lend="butt")
plot.new()
plot.window(xlim=c(0,w),ylim=c(h,0))
text(c(1.7,81.3,1.7,81.3)[choose4],c(5,5,71.1,71.1)[choose4],LETTERS[choose4],cex=18/9,adj=c(0,.5))
text(c(9.5,89.1,9.5,89.1)[choose4],c(5.2,5.2,71.3,71.3)[choose4],
    c("M4 abundance and F3 response","ADAM12 response in human lung fibroblasts",
      "Adam12 after Tgfbr2 deletion","ADAM12")[choose4],cex=11/9,adj=c(0,.5))
if(4 %in% choose4){
dx <- 89.1+strwidth("ADAM12",cex=11/9)
text(dx+.05,70.35,"+",cex=8.5/9,adj=c(0,.5))
text(dx+2.8,71.3,"F3 matrix program in mouse lung fibroblasts",cex=11/9,adj=c(0,.5))
}
if(1 %in% choose4){
ax <- 13.5;ar <- 77.2;at <- 15.8;ab <- 54.5
xx <- ax+(aa$M4z+1.78)/3.56*(ar-ax)
yy <- ab-(aa$adjusted+2.12)/4.24*(ab-at)
gx <- ax+(grid+1.78)/3.56*(ar-ax)
gy <- ab-(fity+2.12)/4.24*(ab-at)
gm <- moe/4.24*(ab-at)
polygon(c(gx,rev(gx)),c(gy-gm,rev(gy+gm)),col="#CFEBEF",border=NA)
lines(gx,gy,col=navy,lwd=1.5)
points(xx,yy,pch=21,cex=1.44,bg=teal,col=black,lwd=.83)
segments(ax,at,ax,ab)
segments(ax,ab,ar,ab)
ticks <- seq(-1.5,1.5,.5)
x0 <- ax+(ticks+1.78)/3.56*(ar-ax)
segments(x0,ab,x0,ab+1.1)
text(x0,ab+3.55,gsub("-","−",as.character(ticks),fixed=T),cex=.98)
y0 <- ab-((-2:2)+2.12)/4.24*(ab-at)
segments(ax-1.1,y0,ax,y0)
text(ax-1.55,y0,gsub("-","−",as.character(-2:2),fixed=T),adj=c(1,.5),cex=.99)
text(3.5,(ab+at)/2,"F3 TGF-β1 response (z)",cex=9.6/9,srt=90)
text(mean(c(ax,ar)),63.1,"M4 fraction in mast cells (rank z)",cex=10/9)
text(mean(c(ax,ar)),11.6,sprintf("NMPR  ·  n = %d     β = %.2f     P = %.3f",nrow(aa),bta$beta,bta$p),cex=9.4/9)
}
if(2 %in% choose4){
bx <- 132.9;br <- 181.2;bt <- 15.8;bbot <-54.5
yb <- c(22.25,35.15,48.05)
text(c(188.3,201.7),11.6,c("FC","P"),cex=9.4/9)
axisTitle <- "fold change (95% CI)"
logx <- mean(c(bx,br))-(strwidth("log",cex=9.4/9)+strwidth(axisTitle,cex=9.4/9)+2.55)/2
text(logx,11.6,"log",cex=9.4/9,adj=c(0,.5))
logx <- logx+strwidth("log",cex=9.4/9)
text(logx+.05,12.43,"2",cex=7.3/9,adj=c(0,.5))
text(logx+2.55,11.6,axisTitle,cex=9.4/9,adj=c(0,.5))
text(83.2,11.6,"Study and contrast",cex=9.4/9,adj=c(0,.5))
text(83.2,yb-c(2.5,2.5,4.1),c("GSE201506  ·  4 paired lines","GSE60880  ·  6 vs 5 arrays","GSE60880  ·  3 vs 6 arrays"),cex=9/9,adj=c(0,.5))
text(83.2,yb+c(2.0,2.0,.15),c("TGF-β1 vs control","TGF-β vs control","TGF-β + GW849825X"),cex=9.7/9,adj=c(0,.5))
text(83.2,yb+4.45,c("","","vs TGF-β alone"),cex=9.7/9,adj=c(0,.5))
rect(bx,bt,br,bbot,border=black,lwd=1)
bs <- (br-bx)/6.6
bz <- bx+bs*1.8
segments(bz,bt,bz,bbot,lty=2,lwd=.78)
bcol <- c(orange,orange,blue)
segments(bz+bb$low*bs,yb,bz+bb$high*bs,yb,col=bcol,lwd=1.8)
for(lim in c("low","high")){
  bx1 <- bz+bb[[lim]]*bs
  segments(bx1,yb-1.25,bx1,yb+1.25,col=bcol,lwd=1.12)
}
points(bz+bb$effect*bs,yb,pch=c(21,22,22),col=black,bg=bcol,cex=1.56,lwd=.86)
btic <- -1:4
segments(bz+btic*bs,bbot,bz+btic*bs,bbot+1.1)
text(bz+btic*bs,bbot+3.55,gsub("-","−",as.character(btic),fixed=T),cex=1)
text(188.3,yb,sprintf("%.2f",bb$fold),cex=9.6/9)
text(201.7,yb,ifelse(bb$p<.001,"<0.001",sprintf("%.3f",bb$p)),cex=9.3/9)
text(c(bx+8.6,br-9.9),63.1,c("Lower","Higher"),cex=9.4/9)
}
if(any(3:4%in%choose4)){
l4 <- which(c(3L,4L,4L) %in% choose4)
text(c(45.35,122.35,180.15)[l4],77.8,c("GSE296918  ·  Lung injury","GSE296918  ·  Lung injury","GSE278974  ·  B16F10 lung model")[l4],cex=9.45/9)
C0 <- c(13.5,97,153.5)
C1 <- c(77.2,147.7,206.8)
ct <- 86.9;cb <- 120.4
for(l in l4){
  gf <- if(l<3)cc else dd
  yv <- if(l==1)gf$logCPM else gf$ECM
  gko <- grepl('cKO',gf$group)
  lx <- C0[l];rx <- C1[l]
  xc <- lx+c(.25,.75)*(rx-lx)
  lim <- if(l==1)c(2.82,4.51) else c(-.55,.55)
  yt <- if(l==1)c(3,3.5,4,4.5) else seq(-.5,.5,.25)
  tick <- cb-(yt-lim[1])/diff(lim)*(cb-ct)
  segments(lx,cb,rx,cb)
  if(l!=3){
    segments(lx,ct,lx,cb)
    segments(lx-1.1,tick,lx,tick)
    text(lx-1.7,tick,gsub("-","−",if(l==1)sprintf("%.1f",yt) else sprintf("%.2f",yt),fixed=TRUE),adj=c(1,.5),cex=1)
    if(l==1){
      l1 <- "Adam12 (log";l2 <- "CPM)"
      posy <- (ct+cb)/2+(strwidth(l1,cex=9.7/9)+strwidth(l2,cex=9.7/9)+2.7)/2
      text(3.5,posy,l1,cex=9.7/9,srt=90,adj=c(0,.5))
      posy <- posy-strwidth(l1,cex=9.7/9)
      text(4.35,posy-.05,"2",cex=7.5/9,srt=90,adj=c(0,.5))
      text(3.5,posy-2.7,l2,cex=9.7/9,srt=90,adj=c(0,.5))
    } else text(83.4,(ct+cb)/2,paste0(nw,"-gene ECM score"),srt=90,cex=9.7/9)
  }
  for(u in 1:2){
    ys <- yv[gko==(u==2)]
    ord <- order(ys)
    off <- if(length(ys)==3)c(-3.75,3.75,0) else c(0,-3.75,3.75,0)
    ypt <- cb-(ys[ord]-lim[1])/diff(lim)*(cb-ct)
    ybar <- mean(ypt)
    col1 <- if(u==1)teal else if(l==3)purple else orange
    segments(xc[u]-6.85,ybar,xc[u]+6.85,ybar,lwd=1.5)
    points(xc[u]+off,ypt,pch=21,col=black,bg=col1,lwd=.85,cex=1.72)
  }
  delta <- gsub("-","−",sprintf("%+.3f",eff$diff[l]),fixed=TRUE)
  text(mean(xc),83.55,sprintf("Δ = %s    P = %.3f",delta,eff$p[l]),cex=9.5/9)
  text(xc,124.4,if(l==3)c("Control","Adam12 cKO") else c("WT","Tgfbr2 cKO"),cex=9.65/9)
  text(xc,128.7,paste("n =",c(eff$ctrl_n[l],eff$ko_n[l])),cex=9/9)
}
}
invisible(dev.off())
}
