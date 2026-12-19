if (!nzchar(Sys.getenv("LUAD_ROOT"))) stop("Set LUAD_ROOT or use pipeline.py")
root <- Sys.getenv("F6_HOME",file.path(Sys.getenv("LUAD_ROOT"),"analysis/Figure6"))
dir.create(root, recursive=TRUE, showWarnings=FALSE)
invisible(setwd(root))
atlas <- file.path(dirname(root),"Figure1","reconstruction")
f2 <- file.path(dirname(root),"Figure2")
f3 <- file.path(dirname(root),"Figure3","response")
f4 <- file.path(dirname(root),"Figure4","receptor")
library(Matrix)
library(data.table)
setDTthreads(3)
options(width=160,stringsAsFactors=FALSE)
set.seed(20261222)
for(p in c("tables","checks","cache"))dir.create(p,showWarnings=FALSE)
f5 <- file.path(dirname(root),"Figure5","spatial")

out6 <- Sys.getenv("FIG6_OUT", file.path(root,"checks","plots"))
for(sub6 in c("scripts","单图","tables"))dir.create(file.path(out6,sub6),showWarnings=FALSE,recursive=TRUE)

if(Sys.getenv("FIG6_PLOT_ONLY")!="1")local({
root <- Sys.getenv("F6_HOME",file.path(Sys.getenv("LUAD_ROOT"),"analysis/Figure6"))
dir.create(root, recursive=TRUE, showWarnings=FALSE)
invisible(setwd(root))
atlas <- file.path(dirname(root),"Figure1","reconstruction")
f2 <- file.path(dirname(root),"Figure2")
f3 <- file.path(dirname(root),"Figure3","response")
f4 <- file.path(dirname(root),"Figure4","receptor")
library(Matrix)
library(data.table)
setDTthreads(3)
options(width=160,stringsAsFactors=FALSE)
set.seed(20261222)
for(p in c("tables","checks","cache"))dir.create(p,showWarnings=FALSE)
f5 <- file.path(dirname(root),"Figure5","spatial")
h <- readRDS(file.path(f2,"cache/T_h.rds"))$d
x <- readRDS(file.path(f2,"cache/T_raw.rds"))$x
print(dim(x));print(head(colnames(x)));stopifnot(identical(colnames(x),h$cell))
h[,state:=readRDS(file.path(f2,"cache/统计.rds"))$map$T[cl]]
kk <- h$state%in%c("CD8 GZMB","CD8 GZMK") & colSums(x[c("CD8A","CD8B"),]>0)>=1 & colSums(x[c("CD3D","CD3E","TRAC"),]>0)>=2
h <- h[kk];x <- x[,kk]
m <- fread(file.path(atlas,"tables/样本来源及病理分组.csv"))
m <- merge(m,h[,.(nc=.N,reads=sum(umi),eff=sum(state=="CD8 GZMB")),pid],by="pid")
print(m[,.(n=.N,ncell=sum(nc),min=min(nc)),by=.(study,group)])
pb <- as.matrix(x%*%sparseMatrix(i=seq_len(ncol(x)),j=match(h$pid,m$pid),x=1))
colnames(pb) <- m$pid
saveRDS(list(h=h,x=x,m=m,pb=pb),"cache/CD8.rds",compress=FALSE)
fwrite(m,"tables/CD8计数.csv")
fwrite(as.data.table(pb,keep.rownames="gene"),"tables/CD8患者伪汇总原始计数.csv.gz")
})
gc()

if(Sys.getenv("FIG6_PLOT_ONLY")!="1")local({
root <- Sys.getenv("F6_HOME",file.path(Sys.getenv("LUAD_ROOT"),"analysis/Figure6"))
dir.create(root, recursive=TRUE, showWarnings=FALSE)
invisible(setwd(root))
atlas <- file.path(dirname(root),"Figure1","reconstruction")
f2 <- file.path(dirname(root),"Figure2")
f3 <- file.path(dirname(root),"Figure3","response")
f4 <- file.path(dirname(root),"Figure4","receptor")
library(Matrix)
library(data.table)
setDTthreads(3)
options(width=160,stringsAsFactors=FALSE)
set.seed(20261222)
for(p in c("tables","checks","cache"))dir.create(p,showWarnings=FALSE)
f5 <- file.path(dirname(root),"Figure5","spatial")
library(edgeR);library(limma)
d <- readRDS("cache/CD8.rds")
m <- d$m[nc>=30];print(table(m$group))
des <- model.matrix(~study+group,data=m)
y <- DGEList(counts=d$pb[,m$pid]);y <- calcNormFactors(y[filterByExpr(y,design=des),,keep.lib.sizes=FALSE])
v <- voom(y,des)
fit <- eBayes(lmFit(v,des),robust=TRUE)
de <- as.data.table(topTable(fit,coef="groupNMPR",number=Inf),keep.rownames="gene")
fwrite(de,"tables/CD8全基因NMPR对MPR.csv")
saveRDS(list(m=m,v=v,de=de),"cache/差异.rds")
print(head(de,10))
sets <- readRDS(file.path(f3,"cache/全通路.rds"))
r <- sort(setNames(de$t,de$gene),decreasing=TRUE)
gs <- fgsea::fgseaMultilevel(sets,r,minSize=15,maxSize=400,nproc=1,eps=1e-8)
setorder(gs,pval)
fwrite(gs,"tables/CD8全通路排序.csv")
print(gs[1:10,.(pathway,pval,padj,NES)])
})
gc()

if(Sys.getenv("FIG6_PLOT_ONLY")!="1")local({
root <- Sys.getenv("F6_HOME",file.path(Sys.getenv("LUAD_ROOT"),"analysis/Figure6"))
dir.create(root, recursive=TRUE, showWarnings=FALSE)
invisible(setwd(root))
atlas <- file.path(dirname(root),"Figure1","reconstruction")
f2 <- file.path(dirname(root),"Figure2")
f3 <- file.path(dirname(root),"Figure3","response")
f4 <- file.path(dirname(root),"Figure4","receptor")
library(Matrix)
library(data.table)
setDTthreads(3)
options(width=160,stringsAsFactors=FALSE)
set.seed(20261222)
for(p in c("tables","checks","cache"))dir.create(p,showWarnings=FALSE)
f5 <- file.path(dirname(root),"Figure5","spatial")
library(limma)
d <- readRDS("cache/CD8.rds")
l <- readRDS("cache/差异.rds")
ge <- readRDS(file.path(f3,"cache/全通路.rds"))$REACTOME_INTERFERON_ALPHA_BETA_SIGNALING
g <- intersect(ge,rownames(l$v$E))
si <- c("PDCD1","TIGIT","LAG3","HAVCR2","CTLA4")
stopifnot(!any(si%in%g))
m <- copy(l$m)
m[,IFN:=colMeans(l$v$E[g,])]
m[,check:=colMeans(l$v$E[si,])]
m[,ISG:=colMeans(l$v$E[grep("^(IFI|ISG|OAS|MX[12]|XAF1|RSAD2|BST2|USP18)",g,value=T),])]
m[,XAF1:=l$v$E["XAF1",]]
m[,GZMB:=l$v$E["GZMB",]]
h <- d$h
h[,num:=colSums(d$x[si,]>0)]
h[,dual:=num>=2]
h[,PD:=d$x["PDCD1",]>0]
h[,ifn:=colMeans(log1p(d$x[g,]%*%Diagonal(x=1e4/h$umi)))]
for(s in c(si,"XAF1","TOX","TCF7","CXCL13"))h[,(s):=as.numeric(d$x[s,]>0)]
m <- merge(m,h[,.(multi=mean(dual)*100,single=mean(num==1)*100,zero=mean(num==0)*100,pd=mean(PD)*100,med=median(umi),gm=100*mean(state=="CD8 GZMB"),both=mean(PD&dual)*100,ifn1=mean(ifn)),pid],by="pid")
e <- fread(file.path(f3,"tables/E_患者散点.csv"))
m <- merge(m,e[,.(pid,M4=X,f3ex=Y)],by="pid",all.x=TRUE)
a <- fread(file.path(f5,"tables/B_患者细胞构成.csv"))
m <- merge(m,a[,.(pid,aall,af3,cd8all,cd8t,Tcell=100*T/n)],by="pid",all.x=TRUE)
fwrite(m,"tables/患者状态.csv")
fwrite(h,"tables/CD8逐细胞状态.csv.gz")
vars <- c("IFN","ISG","XAF1","check","multi","pd","both","gm","ifn1","med","M4","aall","cd8all","Tcell","cd8t")
comp <- rbindlist(lapply(vars,function(s){
 u <- m[is.finite(get(s))];u[,z:=get(s)]
 r <- summary(lm(z~study+group,u))$coef["groupNMPR",]
 rbindlist(lapply(c("All",unique(u$study)),function(b){
 w <- if(b=="All")u else u[study==b]
 data.table(v=s,study=b,N=nrow(w),A=median(w[group=="NMPR",z]),B=median(w[group=="MPR+",z]),delta=if(b=="All")r[1] else mean(w[group=="NMPR",z])-mean(w[group=="MPR+",z]),p=if(b=="All")r[4] else if(uniqueN(w$group)<2) NA_real_ else wilcox.test(z~group,w,exact=F)$p.value)
 }))
}))
fwrite(comp,"tables/病理组比较和各来源.csv")
result <- rbindlist(lapply(c("All","NMPR","MPR+"),function(b){
 w <- if(b=="All")m else m[group==b]
 rbindlist(lapply(c("M4","aall","IFN","ISG","multi","XAF1","med"),function(x)
 rbindlist(lapply(setdiff(vars,x),function(y){
 z <- w[is.finite(get(x))&is.finite(get(y))]
 t <- cor.test(z[[x]],z[[y]],method="spearman",exact=FALSE)
 data.table(group=b,x,y,n=nrow(z),rho=t$estimate,p=t$p.value)
 }))))
}))
result[,q:=p.adjust(p,"BH"),by=group]
fwrite(result,"tables/全关联.csv")
saveRDS(list(m=m,h=h,g=g,si=si,comp=comp,r=result),"cache/状态.rds")
})
gc()

if(Sys.getenv("FIG6_PLOT_ONLY")!="1")local({
root <- Sys.getenv("F6_HOME",file.path(Sys.getenv("LUAD_ROOT"),"analysis/Figure6"))
dir.create(root, recursive=TRUE, showWarnings=FALSE)
invisible(setwd(root))
atlas <- file.path(dirname(root),"Figure1","reconstruction")
f2 <- file.path(dirname(root),"Figure2")
f3 <- file.path(dirname(root),"Figure3","response")
f4 <- file.path(dirname(root),"Figure4","receptor")
library(Matrix)
library(data.table)
setDTthreads(3)
options(width=160,stringsAsFactors=FALSE)
set.seed(20261222)
for(p in c("tables","checks","cache"))dir.create(p,showWarnings=FALSE)
f5 <- file.path(dirname(root),"Figure5","spatial")
u<-readRDS("cache/状态.rds");m<-copy(u$m)
d<-readRDS("cache/CD8.rds")
si <- c("PDCD1","TIGIT","LAG3","HAVCR2")
other <- c("TOX","CXCL13","TCF7")
idx <- u$h$umi>=1500 & u$h$pid%in%m$pid
h <- u$h[idx,.(cell,pid,group,state,umi)]
a <- as.matrix(d$x[c(si,other,"CTLA4"),idx])
L <- h$umi; stopifnot(all(L>=colSums(a)),all(a==floor(a)))
none <- function(k)phyper(0,k,L-k,1500)
multi <- function(genes,extra=0){
 total <- colSums(a[genes,])
 prob <- none(extra)+(length(genes)-1)*none(extra+total)
 for(s in genes)prob <- prob-none(extra+total-a[s,])
 pmax(0,pmin(1,prob))
}
h[,p2:=multi(si)]
h[,p0:=none(colSums(a[si,]))]
h[,raw:=as.numeric(colSums(a[si,]>0)>=2)]
h[,five:=multi(c(si,"CTLA4"))]
for(s in other){
 h[,(s):=1-none(a[s,])]
 h[,(paste0("J",s)):=p2-multi(si,a[s,])]
}
for(s in si)h[,(s):=1-none(a[s,])]
for(i in 1:3)for(j in (i+1):4)h[,(paste0(si[i],"_",si[j])):=multi(si[c(i,j)])]
stopifnot(all(h$p2<=h$raw+1e-9),all(h$p2+h$p0<=1.0000001),all(h$JTOX>=-1e-7))
h[,subtype:=ifelse(state=="CD8 GZMB","T1","T2")]
ag <- function(x)x[,c(list(N=.N),lapply(.SD,function(z)100*mean(z))),.SDcols=names(h)[6:(ncol(h)-1)],by=.(pid,group,subtype)]
v <- rbind(ag(h),ag(copy(h)[,subtype:="CD8"]))
v[,p1:=100-p0-p2]
fwrite(h,"tables/04_等深度逐细胞概率.csv.gz")
v <- merge(v,m[,.(pid,study,IFN,M4,aall,cd8t,cd8all,Tcell)],by="pid")
v[,eligible:=N>=ifelse(subtype=="CD8",30,20)]
fwrite(v,"tables/04_患者亚群等深度.csv")
vv <- v[eligible==TRUE]
w <- dcast(vv,pid+study+group~subtype,value.var="p2")
w[,gap:=T1-T2]
m <- merge(m,w[,.(pid,CD8,T1,T2,gap)],by="pid")
z <- rbindlist(lapply(other,function(s){
 b <- vv[,.(pid,group,subtype,N,n2=N*p2/100,n01=N*(100-p2)/100,high=100*get(paste0("J",s))/p2,low=100*(get(s)-get(paste0("J",s)))/(100-p2))]
 b[,gene:=s];b[,diff:=high-low];b
}))
fwrite(z,"tables/04_标志物高低共检.csv")
zz <- z[n2>=5&n01>=5]
tab <- zz[,.(n=.N,H=median(high),L=median(low),delta=median(diff),p=wilcox.test(diff,exact=FALSE)$p.value),by=.(subtype,gene,group)]
tab[,q:=p.adjust(p,"BH")]
fwrite(tab,"tables/04_标志物配对结果.csv")
cmp <- function(d,s){
 t <- d[is.finite(get(s))];t[,y:=get(s)]
 fit <- lm(y~study+group,t);r <- summary(fit)$coef["groupNMPR",];ci <- confint(fit)["groupNMPR",]
 data.table(field=s,n=nrow(t),N=sum(t$group=="NMPR"),R=sum(t$group=="MPR+"),medN=median(t[group=="NMPR",y]),medR=median(t[group=="MPR+",y]),delta=r[1],lo=ci[1],hi=ci[2],p=r[4])
}
ct <- rbindlist(lapply(c("IFN","CD8","T1","T2","gap"),function(s)cmp(m,s)));ct[,q:=p.adjust(p,"BH")]
fwrite(ct,"tables/04_病理组与亚群差异.csv")
spl <- rbindlist(lapply(c("IFN","CD8","T1","T2","gap"),function(s)m[is.finite(get(s)),.(field=s,n=.N,delta=mean(get(s)[group=="NMPR"])-mean(get(s)[group=="MPR+"]),p=wilcox.test(get(s)~group,exact=F)$p.value),study]))
fwrite(spl,"tables/04_分来源完整结果.csv")
cp <- rbindlist(lapply(c(si,grep("_",names(v),value=T),"raw","five","p0","p1","p2"),function(s)rbindlist(lapply(c("CD8","T1","T2"),function(t)cbind(subtype=t,cmp(vv[subtype==t],s))))))
cp[,q:=p.adjust(p,"BH")]
fwrite(cp,"tables/04_受体及两两组合.csv")
print(ct,digits=3);print(tab[group=="NMPR"],digits=3);print(spl,digits=3)
saveRDS(list(m=m,v=vv,z=zz,ct=ct,cp=cp,spl=spl,tab=tab,si=si),"cache/共检.rds")
})
gc()

if(Sys.getenv("FIG6_PLOT_ONLY")!="1")local({
root <- Sys.getenv("F6_HOME",file.path(Sys.getenv("LUAD_ROOT"),"analysis/Figure6"))
dir.create(root, recursive=TRUE, showWarnings=FALSE)
invisible(setwd(root))
atlas <- file.path(dirname(root),"Figure1","reconstruction")
f2 <- file.path(dirname(root),"Figure2")
f3 <- file.path(dirname(root),"Figure3","response")
f4 <- file.path(dirname(root),"Figure4","receptor")
library(Matrix)
library(data.table)
setDTthreads(3)
options(width=160,stringsAsFactors=FALSE)
set.seed(20261222)
for(p in c("tables","checks","cache"))dir.create(p,showWarnings=FALSE)
f5 <- file.path(dirname(root),"Figure5","spatial")
library(limma)
u <- readRDS("cache/状态.rds")
d <- readRDS("cache/CD8.rds");y<-readRDS("cache/共检.rds")
si<-y$si
idx <- u$h$umi>=1500 & u$h$pid%in%y$m$pid
h <- u$h[idx,.(cell,pid,group,state,umi)]
a <- as.matrix(d$x[si,idx])
L <- h$umi
none <- function(k)phyper(0,k,L-k,1500)
multi <- function(extra){
 total <- colSums(a)
 prob <- none(extra)+3*none(extra+total)
 for(s in si)prob <- prob-none(extra+total-a[s,])
 pmax(0,pmin(1,prob))
}
h[,p2:=multi(0)]
h[,hits:=0];h[,joint:=0]
for(s in u$g){
 x<-d$x[s,idx]
 h[,hits:=hits+1-none(x)];h[,joint:=joint+p2-multi(x)]
}
z <- h[state=="CD8 GZMB",.(N=.N,n2=sum(p2),n01=sum(1-p2),high=sum(joint)/sum(p2),low=sum(hits-joint)/sum(1-p2)),by=.(pid,group)]
z <- z[N>=20&n2>=5&n01>=5];z[,diff:=high-low];z[,gene:="IFN"];z[,subtype:="T1"]
fwrite(z,"tables/P_IFN基因检出种数.csv")
zz <- rbindlist(list(y$z[subtype=="T1"],z),use.names=TRUE)
marks <- zz[,.(n=.N,highmed=median(high),lowmed=median(low),delta=median(diff),p=wilcox.test(diff,exact=FALSE)$p.value),.(group,gene)]
marks[,q:=p.adjust(p,"BH")]
fwrite(marks,"tables/M_P_配对检验.csv")
m<-y$m;v<-y$v;ct<-y$ct;cp<-y$cp
ab <- fread(file.path(f5,"tables/B_患者细胞构成.csv"))
ab[,Tcell:=100*T/n]
fwrite(ab,"tables/AB_患者组成.csv")
joint <- m[is.finite(M4+aall+T1+T2)]
assoc <- function(df,x,y,tag){
 b <- df[is.finite(get(x)+get(y))]
 if(nrow(b)<3||uniqueN(b[[x]])<2||uniqueN(b[[y]])<2)return(data.table(test=tag,x=x,y=y,n=nrow(b),rho=NA_real_,p=NA_real_))
 tt <- cor.test(b[[x]],b[[y]],method="spearman",exact=FALSE)
 pv <- tt$p.value
 if(nrow(b)<=7){
   perm <- function(a){if(length(a)==1)return(matrix(a,ncol=1));do.call(rbind,lapply(seq_along(a),function(i)cbind(a[i],perm(a[-i]))))}
   z <- perm(rank(b[[y]]));r0 <- rank(b[[x]])-mean(rank(b[[x]]))
   pv <- mean(abs(drop(z%*%r0))>=abs(sum(r0*rank(b[[y]])))-1e-8)
 }
 data.table(test=tag,x=x,y=y,n=nrow(b),rho=as.numeric(tt$estimate),p=pv)
}
rr<-list()
for(gp in c("NMPR","MPR+"))for(co in c("All",unique(m$study))){
 sl <- function(a)a[group==gp&(co=="All"|study==co)]
 r<-rbindlist(c(list(assoc(sl(ab),"aall","Tcell","A"),assoc(sl(ab),"aall","cd8t","B"),
 assoc(sl(m),"M4","IFN","Q"),assoc(sl(m),"IFN","CD8","R"),assoc(sl(m),"M4","CD8","S")),
 lapply(c("M4","aall"),function(xx)rbindlist(lapply(c("Tcell","cd8all","cd8t","IFN","T1","T2"),function(yy)assoc(sl(joint),xx,yy,"T"))))))
 r[,group:=gp];r[,study:=co];r[,q:=p.adjust(p,"BH")]
 rr[[length(rr)+1]]<-r
}
res <- rbindlist(rr);fwrite(res,"tables/AB_QT_各来源及合并相关.csv");fwrite(joint,"tables/T_共同患者.csv")
r <- res[study=="All"&group=="NMPR"]
l<-readRDS("cache/差异.rds")
gs<-fread("tables/CD8全通路排序.csv")[order(-NES)]
stopifnot(gs$pathway[1]=="REACTOME_INTERFERON_ALPHA_BETA_SIGNALING")
gs[,ord:=.I];fwrite(gs,"tables/C_通路按NES排序.csv")
rk <- l$de[order(-t),.(gene,t)];rk[,hit:=gene%in%u$g];rk[,ord:=.I]
rk[,run:=cumsum(ifelse(hit,abs(t)/sum(abs(t[hit])),-1/sum(!hit)))]
stopifnot(abs(max(rk$run)-gs$ES[1])<1e-6)
fwrite(rk,"tables/D_富集曲线.csv")
top<-rk[hit==TRUE,head(gene,10)]
ord<-m[order(group,IFN),pid]
expr<-t(scale(t(l$v$E[top,ord])))
fwrite(as.data.table(expr,keep.rownames="gene"),"tables/F_前十个核心基因Z值.csv")
fwrite(m,"tables/E_H_K_Q_S_全患者.csv")
print(marks,digits=3);print(r,digits=3);print(zz[gene=="IFN",range(c(high,low))])
saveRDS(list(m=m,ab=ab,ct=ct,cp=cp,r=r,v=v,gs=gs,rk=rk,expr=expr,marks=marks,zz=zz,si=si),"cache/图6.rds")
})
gc()

local({
root <- Sys.getenv("F6_HOME",file.path(Sys.getenv("LUAD_ROOT"),"analysis/Figure6"))
dir.create(root, recursive=TRUE, showWarnings=FALSE)
invisible(setwd(root))
atlas <- file.path(dirname(root),"Figure1","reconstruction")
f2 <- file.path(dirname(root),"Figure2")
f3 <- file.path(dirname(root),"Figure3","response")
f4 <- file.path(dirname(root),"Figure4","receptor")
library(Matrix)
library(data.table)
setDTthreads(3)
options(width=160,stringsAsFactors=FALSE)
set.seed(20261222)
for(p in c("tables","checks","cache"))dir.create(p,showWarnings=FALSE)
f5 <- file.path(dirname(root),"Figure5","spatial")
library(grid)
list2env(readRDS("cache/图6.rds"),envir=environment())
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
coord6 <- rbind(c(0,0,210,297),do.call(rbind,lapply(1:5,function(j)cbind(c(0,52.45,104.15,155.85),c(0,58.3,116.6,176,234.25)[j],c(52.45,104.15,155.85,210),c(58.3,116.6,176,234.25,291.95)[j]))))
coord6[4,3]<-156.68;coord6[5,1]<-156.68;coord6[18:21,4]<-292.45
for(i6 in 1:21){
set.seed(20261222)
list2env(readRDS("cache/图6.rds"),envir=environment())
cr6 <- coord6[i6,]
fn6 <- if(i6==1)"Figure6.pdf" else paste0("单图/Figure6",LETTERS[i6-1],".pdf")
cairo_pdf(file.path(out6,fn6),width=(cr6[3]-cr6[1])/25.4,height=(cr6[4]-cr6[2])/25.4,family="Arial",fallback_resolution=600,bg="white")
grid.newpage()
pushViewport(viewport(x=unit(-cr6[1],"mm"),y=unit(1,"npc")+unit(cr6[2],"mm"),width=unit(210,"mm"),height=unit(297,"mm"),just=c("left","top"),xscale=c(0,210),yscale=c(297,0)))

side <- c(1.5,53.2,104.9,156.6)
gcol <- c("MPR+"=blue,"NMPR"=orange)
panel <- function(k,t,title,sz=9.3){
 x <- side[(k-1)%%4+1]
 tag(x,t,k,title,x+28.4,sz)
}
xf <- function(v,a,b,lim) a+(v-lim[1])*(b-a)/diff(lim)
dots <- function(k,y,title,xlab,ylab,xt,yt,xrange,yrange,col,sc=FALSE){
 x <- side[(k-1)%%4+1]
 panel(k,y,title)
 rr <- r[test==LETTERS[k]]
 dt <- if(k<3)ab[group=="NMPR"] else m[group=="NMPR"]
 x1<-dt[[rr$x]];y1<-dt[[rr$y]];ok<-is.finite(x1+y1)
 x1<-x1[ok];y1<-y1[ok]
 stopifnot(sum(ok)==rr$n,max(x1)<=xrange[2],min(x1)>=xrange[1],max(y1)<=yrange[2],min(y1)>=yrange[1])
 trans <- if(sc)sqrt else identity
 xp <- function(u)xf(trans(u),x+12.3,x+48.1,trans(xrange))
 yp <- function(u)xf(u,y+45.6,y+15.2,yrange)
 txt(x+25.4,y+10.15,paste0("n = ",rr$n,"    ρ = ",if(k==2)"−0.002" else fmt(rr$rho),"    ",pval(rr$p)),7.4)
 box(x+10.6,y+13.5,39.25,33.75,NA,"black",.8)
 axisX(xp,y+47.25,xt,sz=7.1);axisY(yp,x+10.6,yt,sz=7.1)
 txt(x+2.05,y+30.45,ylab,7.64,rot=90)
 txt(x+30,y+54.57,xlab,7.63)
 cir(xp(x1),yp(y1),1.04,col,"black",.52)
}
violin <- function(k,y,title,field,lab,tics,lim,sz=9.15){
 x<-side[(k-1)%%4+1]
 panel(k,y,title,sz)
 jj<-field;tt<-ct[field==jj]
 yy<-function(u)xf(u,y+44.8,y+15.15,lim)
 txt(x+26.5,y+10.08,paste0("n = ",tt$R," / ",tt$N,"      ",pval(tt$p)),7.6)
 box(x+10.65,y+13.45,39.3,33,NA,"black",.8);axisY(yy,x+10.65,tics)
 txt(x+2.1,y+30,lab,7.5,rot=90)
 for(i in 1:2){
   g1 <- names(gcol)[i];vals <- m[group==g1][[field]];vals<-vals[is.finite(vals)]
   stopifnot(min(vals)>=lim[1],max(vals)<=lim[2])
   u<-x+20+(i-1)*20
   den<-density(vals,n=201,from=min(vals),to=max(vals))
   W<-den$y/max(den$y)*8.25
   grid.polygon(c(u-W,rev(u+W)),yy(c(den$x,rev(den$x))),default.units="native",gp=gpar(fill=adjustcolor(gcol[i],.22),col=gcol[i],lwd=.8))
   jitter <- runif(length(vals),-.86,.86)*approx(den$x,W,vals,rule=2)$y
   cir(u+jitter,yy(vals),.83,gcol[i],"black",.39)
   ln(u-4.5,yy(median(vals)),u+4.5,yy(median(vals)),"black",1.55)
   txt(u,y+49.7,g1,7.55)
   txt(u,y+54.1,if(field=="IFN")fmt(median(vals)) else sprintf("%.1f%%",median(vals)),7.57)
 }
}

dots(1,1,"T cells in NMPR","ADAM12+ F3 / all cells (%)","T / all cells (%)",c(0,.25,1,2.25,4),seq(0,60,20),c(0,4.6),c(0,66),teal,TRUE)
dots(2,1,"CD8 fraction in NMPR","ADAM12+ F3 / all cells (%)","CD8 / T cells (%)",c(0,.25,1,2.25,4),seq(20,60,10),c(0,4.6),c(20,65),navy,TRUE)
panel(3,1,"CD8 pathway ranking")
txt(131.7,11.15,"NMPR vs MPR+   ·   4,106 sets",7.32)
xp<-function(x)116.7+36.8*(x-1)/(nrow(gs)-1)
yp<-function(x)30.2-4.93*x
box(115.67,14.5,38.84,33.75,NA,"black",.8)
axisY(yp,115.67,c(-3,-2,-1,0,1,2,3))
txt(106.95,31,"NES",7.57,rot=90)
ln(115.67,yp(0),154.5,yp(0),"black",.45,2)
cir(xp(gs$ord),yp(gs$NES),.45,ifelse(gs$padj<.05,ifelse(gs$NES>0,red,blue),"#A7BB81"))
cir(xp(1),yp(gs$NES[1]),1.06,orange,"black")
ln(117.7,17,123,17)
txt(124.1,17.4,"IFN-α/β",7.66,"left")
txt(124.1,21.1,"Rank 1",7.3,"left")
cir(c(119.4,119.4,119.4),c(34,38.45,42.9),.85,c(red,blue,"#A7BB81"),"black",.37)
txt(121.5,c(34,38.45,42.9),c("NMPR (221)","MPR+ (19)","Other sets"),6.88,"left")
if(i6==4){axisX(xp,48.25,c(1,2000,4106),c("1","2,000",""));txt(155.1,51.05,"4,106",7.3,"right")}else axisX(xp,48.25,c(1,2000,4106),c("1","2,000","4,106"))
txt(135,55.57,"Pathway rank",7.61)
panel(4,1,"IFN-α/β signaling")
txt(182.29,11.15,paste0("NES = ",fmt(gs$NES[1]),"     ",pval(gs$pval[1])),7.7)
xp<-function(v)167.7+38.1*v/nrow(rk)
yp<-function(v)41.25-33.1*v
box(167.36,14.5,38.88,33.75,NA,"black",.8)
axisY(yp,167.36,c(0,.2,.4,.6))
txt(158.85,30.9,"Enrichment score",7.65,rot=90)
ln(167.36,yp(0),206.24,yp(0),"black",.5)
grid.lines(xp(rk$ord),yp(rk$run),default.units="native",gp=gpar(lwd=1.12,col=red))
ii<-which.max(rk$run)
cir(xp(ii),yp(rk$run[ii]),.96,orange,"black")
ln(xp(ii),yp(rk$run[ii])+1,xp(ii),yp(0),"black",.55,2)
txt(195,18.64,"33 of 55",7.57);txt(195,22.51,"core genes",7.36)
ln(xp(rk$ord[rk$hit]),43.4,xp(rk$ord[rk$hit]),47.24,ifelse(rk$ord[rk$hit]<=ii,red,navy),.66)
txt(167.4,51.12,"NMPR",7.3,"left");txt(206.25,51.12,"MPR+",7.3,"right")
txt(187,55.57,"11,644 ranked genes",7.57)
violin(5,59.2,"CD8 IFN-α/β program","IFN","Mean log2 CPM",seq(5.8,6.8,.2),c(5.8,6.85))
panel(6,59.2,"IFN leading edge")
txt(71.65,69.3,"MPR+",7.21);txt(92.13,69.3,"NMPR",7.21)
x0<-67.61;wx<-.551
box(x0,71.42,23*wx,1.65,blue);box(x0+23*wx,71.42,42*wx,1.65,orange)
for(i in 1:10){
 yy<-73.78+(i-1)*3.36
 txt(x0-.99,yy+1.68,rownames(expr)[i],7.16,"right")
 box(x0+wx*(0:64),yy,wx,3.36,heat(expr[i,],2))
}
box(x0,73.78,65*wx,33.6,NA,"black")
ln(x0+23*wx,73.78,x0+23*wx,107.38)
txt(54.7,112.18,"Row z",7.3,"left")
grad(85.6,112.18,21,ramp)
txt(c(71.9,98.5),112.18,c("−2","2"),7.25)
panel(7,59.2,"Checkpoint transcripts",8.97)
cir(c(126.7,142.2),69.3,.98,c(blue,orange),"black");txt(c(128.9,144.4),69.3,c("MPR+","NMPR"),7.33,"left")
xp<-function(t)121.9+1.185*t
box(121.9,72.65,32.95,32.94,NA,"black",.8)
for(i in 1:4){
 b<-cp[subtype=="CD8"&field==si[i]]
 yy<-76.8+(i-1)*8.11
 txt(120.63,yy,si[i],7.44,"right")
 ln(xp(b$medR),yy,xp(b$medN),yy,"black",.84)
 cir(xp(c(b$medR,b$medN)),yy,1.38,c(blue,orange),"black",.55)
}
axisX(xp,105.59,seq(0,25,5))
txt(137.4,113.44,"Median positive fraction (%)",7.45)
violin(8,59.2,"Co-detection in CD8","CD8","≥2 receptors (%)",seq(0,50,10),c(0,55))
violin(9,117.5,"T1   GZMB+ CD8","T1","≥2 receptors (%)",seq(0,60,15),c(0,65))
violin(10,117.5,"T2   GZMK+ CD8","T2","≥2 receptors (%)",seq(0,30,10),c(0,35))
panel(11,117.5,"Within-patient gap")
txt(131.83,127.58,paste0("T1 − T2     ",pval(ct[field=="gap",p])),7.65)
yp<-function(v)162.3-.45*v
box(115.5,130.95,39.3,33,NA,"black",.8)
axisY(yp,115.5,seq(0,60,15))
txt(106.96,147.3,"≥2 receptors (%)",7.46,rot=90)
for(i in 1:2){
 a<-m[group==names(gcol)[i]&is.finite(gap)]
 x<-120.15+(i-1)*19.7
 ln(x,yp(a$T1),x+10,yp(a$T2),adjustcolor(gcol[i],.56),.75)
 cir(x,yp(a$T1),.65,gcol[i],"black",.3);cir(x+10,yp(a$T2),.65,gcol[i],"black",.3)
 ln(x,yp(median(a$T1)),x+10,yp(median(a$T2)),"black",1.52)
 txt(c(x,x+10),167.23,c("T1","T2"),7.17)
 txt(x+5,171.62,paste0(names(gcol)[i]," (",nrow(a),")"),7.25)
}
panel(12,117.5,"Receptor pairs")
txt(169.44,127.65,"NMPR − MPR+",7.19);txt(c(189.1,201.1),127.65,c("T1","T2"),7.53)
keys<-cp[subtype=="T1"&grepl("_",field),field]
for(i in 1:6){
 yy<-130.1+(i-1)*5.95
 txt(181.76,yy+2.98,sub("_"," / ",keys[i]),7.03,"right")
 vals<-cp[field==keys[i]&subtype%in%c("T1","T2"),delta]
 box(c(183.1,195.1),yy,12,5.95,colorRampPalette(c("#FEF4DF","#F8E288",orange))(101)[1+round(vals*100/7)])
 txt(c(189.1,201.1),yy+2.98,fmt(vals),7.24)
}
box(183.1,130.1,24,35.7,NA,"black")
txt(182,169.1,"Difference in percentage points",7.14)
grad(182,173.02,22,colorRampPalette(c("#FEF4DF","#F8E288",orange))(101));txt(c(168.6,195.6),173.02,c("0","7"),7.15)

for(i in 1:4){
 s<-c("TOX","CXCL13","TCF7","IFN")[i]
 b<-zz[gene==s&group=="NMPR"]
 panel(12+i,177.1,c("TOX in T1","CXCL13 in T1","TCF7 in T1","IFN genes in T1")[i])
 x<-side[i]
 txt(x+26.4,187.2,paste0("NMPR   n = ",nrow(b),"    ",pval(marks[group=="NMPR"&gene==s,p])),7.4)
 tt<-list(seq(0,50,10),seq(0,80,20),seq(0,30,10),seq(9,15,2))[[i]]
 yp<-function(u)xf(u,221.85,192.84,c(if(i==4)8.7 else 0,max(tt)))
 box(x+10.65,190.65,39.3,33,NA,"black",.8)
 axisY(yp,x+10.65,tt)
 txt(x+2.09,207.14,if(i==4)"Genes detected per cell" else "Marker-positive T1 (%)",7.6,rot=90)
 a<-x+18.5+runif(nrow(b),-2.5,2.5)
 ln(a,yp(b$low),a+23.4,yp(b$high),adjustcolor(ifelse(i==3,blue,purp),.42),.67)
 cir(a,yp(b$low),.78,"#28B6D1","black",.39)
 cir(a+23.4,yp(b$high),.78,pink,"black",.39)
 for(j in 1:2){
  v1<-if(j==1)b$low else b$high
  xx<-x+18.5+(j-1)*23.4
  ln(xx-4.6,yp(median(v1)),xx+4.6,yp(median(v1)),"black",1.48)
  txt(xx,226.96,c("0–1","≥2")[j],7.52)
  txt(xx,231.25,if(i==4)fmt(median(v1)) else sprintf("%.1f%%",median(v1)),7.49)
 }
}
dots(17,235.2,"M4 and CD8 IFN","M4 / mast cells (%)","IFN mean log2 CPM",seq(0,15,5),seq(5.8,6.8,.2),c(0,16),c(5.8,6.85),purp)
dots(18,235.2,"IFN and co-detection","IFN mean log2 CPM","CD8 with ≥2 (%)",seq(5.8,6.8,.2),seq(0,50,10),c(5.8,6.85),c(0,55),teal)
dots(19,235.2,"M4 and checkpoints","M4 / mast cells (%)","CD8 with ≥2 (%)",seq(0,15,5),seq(0,50,10),c(0,16),c(0,55),pink)
panel(20,235.2,"Matched NMPR cases",9.04)
txt(167.8,245.32,"n = 29",7.56);txt(c(184.87,199.45),245.32,c("M4","A+ F3"),7.48)
for(i in 1:6){
 v<-r[test=="T"&y==c("Tcell","cd8all","cd8t","IFN","T1","T2")[i],rho]
 yy<-247.9+5.83*(i-1)
 txt(176.44,yy+2.91,c("T / all","CD8 / all","CD8 / T","CD8 IFN","T1 ≥2","T2 ≥2")[i],7.34,"right")
 box(c(177.7,192.16),yy,14.46,5.83,heat(v,1))
 txt(c(184.93,199.39),yy+2.91,fmt(v),7.51)
}
box(177.7,247.9,28.92,34.98,NA,"black",.76)
txt(161.56,287.4,"ρ",8.28)
grad(186.5,287.4,24,ramp)
txt(c(169.4,202.8),287.4,c("−1","1"),7.22)
if(i6==1)txt(2.2,294.53,"MPR+ includes pCR     A–B, Q–T, NMPR     A+ F3, ADAM12+ F3 / all cells     G–P, checkpoint transcripts at 1,500 UMIs per cell",7.52,"left")
popViewport()
dev.off()
}
})
gc()

local({
root <- Sys.getenv("F6_HOME",file.path(Sys.getenv("LUAD_ROOT"),"analysis/Figure6"))
dir.create(root, recursive=TRUE, showWarnings=FALSE)
invisible(setwd(root))
atlas <- file.path(dirname(root),"Figure1","reconstruction")
f2 <- file.path(dirname(root),"Figure2")
f3 <- file.path(dirname(root),"Figure3","response")
f4 <- file.path(dirname(root),"Figure4","receptor")
library(Matrix)
library(data.table)
setDTthreads(3)
options(width=160,stringsAsFactors=FALSE)
set.seed(20261222)
for(p in c("tables","checks","cache"))dir.create(p,showWarnings=FALSE)
f5 <- file.path(dirname(root),"Figure5","spatial")
f <- readRDS("cache/图6.rds")
m <- f$m
a <- fread("tables/04_等深度逐细胞概率.csv.gz")
d <- readRDS("cache/CD8.rds")
ii <- match(a$cell,d$h$cell)
stopifnot(!anyNA(ii),!anyDuplicated(ii),identical(a$pid,d$h$pid[ii]),nrow(a)==57836,
nrow(m)==65,sum(m$nc)==60902,nrow(f$rk)==11644,nrow(f$gs)==4106,
sum(f$rk$hit[1:which.max(f$rk$run)])==33,sum(f$rk$hit)==55,
sum(f$gs$NES>0&f$gs$padj<.05)==221,sum(f$gs$NES<0&f$gs$padj<.05)==19)
k <- as.matrix(d$x[f$si,ii])
z <- matrix(0,5,length(ii))
for(mask in 0:15){
 b <- as.logical(intToBits(mask)[1:4]);t<-colSums(k[b,,drop=F])
 z[1+sum(b),]<-z[1+sum(b),]+exp(lchoose(a$umi-t,1500)-lchoose(a$umi,1500))
}
err <- max(abs(a$p2-(1-z[4,]+3*z[5,])))
stopifnot(err<1e-7,all(a$p2<=1+1e-9),all(a$p2>=0))
b<-merge(a[,.(rate=mean(p2)*100),pid],m,by="pid")
stopifnot(max(abs(b$rate-b$CD8))<1e-7)
mh <- readRDS(file.path(f2,"cache/Mast_h.rds"))$d
mh[,state:=readRDS(file.path(f2,"cache/统计.rds"))$map$Mast[cl]]
mm <- mh[!is.na(state),.(mast=.N,frac=100*mean(state=="ISG15")),pid]
test <- merge(m,mm[mast>=20],by="pid")
stopifnot(nrow(test)==sum(is.finite(m$M4)),max(abs(test$M4-test$frac))<1e-9)
stopifnot(all(f$marks[group=="NMPR",n]==40),all(f$marks[group=="NMPR",p]<.001),all(f$ct[field=="gap",p]<.001))
ad <- rbindlist(lapply(c("M4","IFN"),function(x){
 b<-m[group=="NMPR"&is.finite(get(x))]
 b[,v:=rank(get(x))]
 fit<-lm(rank(CD8)~v+study+log(med)+gm,b)
 t<-summary(fit)$coef["v",];int<-confint(fit)["v",]
 data.table(predictor=x,N=nrow(b),b=t[1],L=int[1],U=int[2],P=t[4])
}))
fwrite(ad,"tables/checks_来源深度与T1比例.csv")
print(ad);cat("Max abs error",err,"\n")
capture.output(list(R=R.version.string, packages=loadedNamespaces()),sapply(c("fgsea","limma","Matrix","edgeR","data.table"),function(pkg)as.character(packageVersion(pkg))),file="checks/R版本.txt")
stopifnot(file.exists(file.path(out6,"Figure6.pdf")))
cat("PASS\n")
})
gc()
files6<-list.files("tables",full.names=TRUE)
files6<-files6[!grepl("^等深度",basename(files6))]
stopifnot(all(file.copy(files6,file.path(out6,"tables"),overwrite=TRUE)))
file.copy("checks/R版本.txt",file.path(out6,"scripts"),overwrite=TRUE)
