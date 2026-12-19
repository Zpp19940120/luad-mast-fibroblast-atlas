if (!nzchar(Sys.getenv("LUAD_ROOT"))) stop("Set LUAD_ROOT or use pipeline.py")
source('scripts/公共设置.R',encoding="UTF-8")
a=fread("tables/AC_患者内独立特征配对差值.csv")
sta=fread("tables/AC_各状态在主队列的配对差值检验.csv")[population=="All"]
b=fread("tables/B_分选细胞逐患者3种状态读数.csv")
stb=fread("tables/B_分选表型与持续刺激配对检验.csv")[label=="ITGB1"]
d=fread("tables/D_Conventional_外部逐患者估计.csv")[order(Tex)]
std=fread("tables/D_全部预设外部状态及覆盖检验.csv")[population=="All"&arm=="Conventional"]
e=fread("tables/E_三亚群逐患者转录读数.csv")[status=="detected"]
ste=fread("tables/E_三亚群配对及Friedman检验.csv")[status=="detected"&score=="CR"]
stopifnot(nrow(a)==64,nrow(b)==33,nrow(d)==25,nrow(e)==60,sum(a$pairsT)==9429,sum(d$n)==11900,sum(e$n)/3==929,all(d$CXCL13*d$terminal>=0),max(abs(d$Tex-d$CXCL13-d$terminal))<1e-6)
ink="#000000";red="#AA3844";teal="#0F8B88";blue="#3283A6";purple="#524079";orange="#E37632";navy="#3E5B85";gold="#F2C81C";cyan="#28B6D1"
colpat=c('MPR+'=blue,NMPR=orange)
fmt=function(x,d=2)sub("-","−",formatC(x,digits=d,format='f'),fixed=TRUE)
pval=function(v)ifelse(v<0.001,"P < 0.001",paste0("P = ",fmt(v,3)))
out=Sys.getenv("S6_OUTPUT","plots")
dir.create(out,showWarnings=FALSE,recursive=TRUE)
for(tag in c("",LETTERS[1:5])){
w=210;h=if(tag=="D")153 else 145
pdfpath=file.path(out,paste0("FigureS6",tag,".pdf"))
cairo_pdf(pdfpath,width=w/25.4,height=h/25.4,pointsize=9,bg='white',family="Arial")
par(mar=rep(0,4),xaxs="i",yaxs="i",xpd=NA,ps=9,family="Arial",font=1,font.main=1,fg=ink,col=ink,col.axis=ink,col.lab=ink,lwd=1,lend='butt')
plot.new();plot.window(xlim=c(0,w),ylim=c(h,0))
tx=function(x,y,s,size=9,adj=.5,rot=0)text(x,y,s,adj=c(adj,.50),srt=rot,col=ink,font=1,family="Arial",cex=size/9)
ln=function(x,y,X,Y,l=1,co=ink,lt=1)segments(x,y,X,Y,col=co,lwd=l,lty=lt)
pt=function(x,y,fill,r=1.05,l=.68,shape=21)points(x,y,pch=shape,bg=fill,col=ink,lwd=l,cex=r*1.43)
scale01=function(from,to,x0,x1)function(x)x0+(x-from)*(x1-x0)/(to-from)
axes=function(x0,x1,y0,y1,yr,yt,ylab,dy=11,dig=1){
 yy=scale01(yr[1],yr[2],y1,y0)
 ln(x0,y0,x0,y1);ln(x0,y1,x1,y1)
 ln(x0-1,yy(yt),x0,yy(yt));tx(x0-1.8,yy(yt),ifelse(yt==0,"0",fmt(yt,dig)),8.8,1)
 tx(x0-dy,mean(c(y0,y1)),ylab,9.7,rot=90)
 yy
}
ticks=function(x,y,lab){ln(x,y,x,y+1);tx(x,y+3.5,lab,8.8)}
midbar=function(x,y,dx=4){ln(x-dx,y,x+dx,y,2.0)}
base_text=tx
tx=function(x,y,s,size=9,adj=.5,rot=0){
 if(length(s)>1||!grepl("[⁺₂]",s))return(base_text(x,y,s,size,adj,rot))
 parts=strsplit(gsub("([⁺₂])","|\\1|",s),"|",fixed=TRUE)[[1]]
 sc=ifelse(parts%in%c("⁺","₂"),.75,1)
 off=ifelse(parts=="⁺",-.116*size,ifelse(parts=="₂",.083*size,0))
 parts=chartr("⁺₂","+2",parts)
 widths=vapply(seq_along(parts),function(i)strwidth(parts[i],units="user",cex=size*sc[i]/9,font=1),numeric(1))
 start=c(0,cumsum(widths))[-(length(widths)+1)]-adj*sum(widths)
 for(i in seq_along(parts)){
  if(rot==90)base_text(x+off[i],y-start[i],parts[i],size*sc[i],0,90) else base_text(x+start[i],y+off[i],parts[i],size*sc[i],0)
 }
}
headp=function(x,y,letter,name){
 tx(x,y,letter,18,0);tx(x+7.2,y+.10,name,11.35,0)
}

swarm=function(yy,cx,bw,rad=.84){
  jj=order(yy);x=rep(NA_real_,length(yy));grid=c(0,as.vector(rbind(seq(.3,bw,.3),-seq(.3,bw,.3))))
  for(i in jj){
   z=which(is.finite(x)&abs(yy-yy[i])<2*rad)
   ok=rep(TRUE,length(grid))
   for(q in z)ok=ok&((x[q]-grid)^2+(yy[q]-yy[i])^2>=(2*rad)^2)
   if(!any(ok))stop("swarm crowded")
   x[i]=grid[which(ok)[1]]
  }
  cx+x
}

br=function(x1,x2,y,lab){
 ln(x1,y,x2,y,.85);ln(c(x1,x2),y,c(x1,x2),y+1.2,.85)
 tx(mean(c(x1,x2)),y-2.65,lab,8.85)
}
if(tag%in%c("","A")){
headp(1.4,4.6,'A','ITGB1 and CD8⁺ T1 cell states')
tx(37,11.15,"64 patients   ·   9,429 matched T1 pairs",9.25)
Y=axes(13.8,67.4,16.1,59.1,c(-1,1.23),c(-.8,-.4,0,.4,.8),"T1 score difference",11.05)
ln(13.8,Y(0),67.4,Y(0),.68,ink,2)
for(j in 1:2){
 k=c('CR','RA')[j];dd=a[[k]];xc=c(27.4,54.15)[j]
 sy=Y(dd);sx=swarm(sy,xc,12.6,.74)
 pt(sx,sy,colpat[a$group],.62,.48)
 midbar(xc,Y(median(dd)),6.45)
 tx(xc,18.5,pval(sta[score==k,p]),9.25)
 tx(xc,62.8,c("Chronic","Recent")[j],9.55)
}
tx(40.6,68.6,"ITGB1 detected − undetected",9.65)
}
if(tag%in%c("","B")){
headp(70,4.6,'B','ITGB1 in sorted CD8⁺ T cells')
tx(106,11.15,"GSE99531   ·   11 NSCLC patients",9.25)
Y=axes(83.15,137.25,16.1,59.1,c(7.10,10.76),seq(7.5,10,.5),"ITGB1 expression (log₂ CPM)",10.95)
x=c(89,110,131)
bm=dcast(b,donor~type,value.var="ITGB1")
br(x[1],x[3],19.7,pval(stb[comparison=="high-neg",p]))
br(x[2],x[3],26.15,pval(stb[comparison=="high-int",p]))
xy=sapply(c('neg','int','high'),function(k)Y(bm[[k]]))
xx=sapply(1:3,function(j)swarm(xy[,j],x[j],4,.88))
for(i in 1:nrow(bm))lines(xx[i,],xy[i,],col=adjustcolor(navy,.62),lwd=.97)
for(j in 1:3){
 midbar(x[j],median(xy[,j]),4.25)
 pt(xx[,j],xy[,j],c("#D9CC97",cyan,red)[j],.79,.60)
}
tx(x,62.8,c("Negative","Intermediate","High"),9.2)
tx(110.2,68.6,"Surface PD-1 expression",9.65)
}
if(tag%in%c("","C")){
headp(140.1,4.6,"C","PD-1-high CD8⁺ T-cell signature")
pt(155,11.1,blue,.97);tx(157.4,11.1,"MPR/pCR",9.1,0);pt(181.2,11.1,orange,.97);tx(183.6,11.1,"NMPR",9.1,0)
X=scale01(-.66,1.26,143.5,207.6)

for(j in 1:2){
 dt=list(a,d)[[j]];yc=c(27.3,48.8)[j]
 tx(143.7,yc-10.1,c("Primary T1 cells  ·  n = 64","GSE243013  ·  n = 25")[j],9.5,0)
 tx(207.25,yc-10.10,pval(list(sta,std)[[j]][score=="PDhigh",p]),9.3,1)
 dd=dt$PDhigh;xx=X(dd);yy=swarm(xx,yc,9,.76)
 ln(X(0),yc-7.1,X(0),yc+7.1,.72,ink,2)
 ln(X(median(dd)),yc-6.9,X(median(dd)),yc+6.9,2)
 pt(xx,yy,colpat[dt$group],.666,.47)
}
ln(143.5,59.1,207.6,59.1)
ticks(X(c(-.5,0,.5,1)),59.1,c('−0.5','0','0.5','1.0'))
tx(175.55,68.6,"Score difference by ITGB1 status",9.45)
}
if(tag%in%c("","D")){
headp(1.4,76.65,'D','Exhausted CD8⁺ T-cell enrichment by ITGB1 status')
tx(55,83.4,"GSE243013   ·   25 LUAD patients   ·   11,900 matched pairs",9.65)
Y=axes(13.8,106.5,94.5,132.3,c(-9.5,26.5),c(-8,0,8,16,24),"Tex difference (percentage points)",10.6,0)
xx=seq(16.25,104.15,length.out=nrow(d))
rect(14.4,88,17.4,91,col=teal,border=ink,lwd=.6)
tx(18.9,89.5,"CXCL13⁺ Tex",9.15,0)
rect(45,88,48,91,col=purple,border=ink,lwd=.6)
tx(49.4,89.5,"LAYN⁺ terminal Tex",9.15,0)
tx(105.8,89.5,pval(std[score=="Tex",p]),9.15,1)
for(i in 1:nrow(d)){
 l=xx[i]-1.50;r=xx[i]+1.50
 if(d$Tex[i]!=0){
 rect(l,Y(0),r,Y(d$CXCL13[i]),col=teal,border=ink,lwd=.48)
 rect(l,Y(d$CXCL13[i]),r,Y(d$Tex[i]),col=purple,border=ink,lwd=.48)
 }else pt(xx[i],Y(0),"white",.58,.55)
}
ln(13.8,Y(0),106.5,Y(0),.88)
rect(xx-1.52,133.6,xx+1.52,136.4,col=colpat[d$group],border=ink,lwd=.45)
tx(59.9,140.8,"Patients ranked by difference (ITGB1 detected − undetected)",9.15)
tx(17.1,98.1,"Median difference",9.18,0)
tx(17.1,103.4,paste0("+",fmt(median(d$Tex))," percentage points"),9.25,0)
}
if(tag%in%c("","E")){
headp(110.3,76.65,"E","Chronic stimulation in ITGB1⁺ CD8⁺ T cells")
tx(161.8,83.4,"GSE243013   ·   20 patients   ·   929 matched triplets",9.5)
Y=axes(123.8,207.4,88.5,132.3,c(-.47,.68),seq(-.4,.4,.2),"Chronic stimulation score",11.35)
em=dcast(e,pid~tier,value.var="CR")
x=c(135.8,165.35,194.6)
br(x[1],x[2]-.96,91.65,pval(ste[contrast=="CXCL13-Tem",p]))
br(x[2]+.96,x[3],91.65,pval(ste[contrast=="LAYN-CXCL13",p]))
xy=sapply(c('Tem','CXCL13','LAYN'),function(k)Y(em[[k]]))
xx=sapply(1:3,function(j)swarm(xy[,j],x[j],7.9,.89))
for(i in 1:nrow(em))lines(xx[i,],xy[i,],col=adjustcolor(navy,.56),lwd=.88)
for(j in 1:3){
 midbar(x[j],median(xy[,j]),6.5)
 pt(xx[,j],xy[,j],c('#F2C81C',teal,purple)[j],.78,.54)
}
tx(x[1],137.95,"Effector memory",9.3)
tx(x[2],137.95,"CXCL13⁺ Tex",9.3)
tx(x[3],136.3,"LAYN⁺",9.3);tx(x[3],140.6,"terminal Tex",9.3)
}
if(tag%in%c("A","D")){
 x0=if(tag=="A")14.6 else 32.7
 y0=if(tag=="A")75.2 else 148.3
 pt(x0,y0,blue,.97);tx(x0+2.4,y0,"MPR/pCR",9.1,0);pt(x0+26.2,y0,orange,.97);tx(x0+28.6,y0,"NMPR",9.1,0)
}
dev.off()
}
