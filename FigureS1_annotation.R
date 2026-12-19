if (!nzchar(Sys.getenv("LUAD_ROOT"))) stop("Set LUAD_ROOT or use pipeline.py")
project <- Sys.getenv("LUAD_ROOT")
out <- Sys.getenv("S1_OUT",file.path(project,"analysis/supplement/FigureS1/复现"))
stage <- Sys.getenv("S1_STAGE","all")
stopifnot(stage %in% c("all","plot"))
src <- file.path(project,"results/Figure1/tables")
cache <- file.path(project,"analysis/Figure1/reconstruction/cache")
public <- file.path(Sys.getenv("LUAD_ROOT"),"analysis/shared")
library(data.table)
library(Matrix)
setDTthreads(4)
RhpcBLASctl::blas_set_num_threads(4)
dir.create(out,recursive=TRUE,showWarnings=FALSE)
dir.create(out, recursive=TRUE, showWarnings=FALSE)
invisible(setwd(out))
dir.create("tables",showWarnings=FALSE)
dir.create("计算",showWarnings=FALSE)
dir.create("checks",showWarnings=FALSE)
options(stringsAsFactors=FALSE,warn=1)
seed <- 20261220L
set.seed(seed)
screen <- fread(file.path(src,"69例筛查与去留.csv"))
comp <- fread(file.path(src,"患者细胞组成.csv"))
ty <- unique(comp$type)
gr <- c("MPR+","NMPR")
coh <- c("In-house","GSE241934","GSE207422")
pat <- unique(comp[,.(pid,study,group,pathology,n,batch)])[order(pid)]
stopifnot(nrow(pat)==66L,sum(pat$n)==516962L,all(comp[,sum(cells)==unique(n),pid]$V1),
  identical(pat$pid,sort(screen[include==TRUE,pid])),length(ty)==14,all(table(pat$group)==c(23,43)))
files <- file.path(ifelse(pat$study=="In-house",cache,public),paste0(pat$pid,".rds"))

if(stage=="all"){
meta <- fread(file.path(src,"TSNE及逐细胞注释.csv.gz"),select=c("cell","pid","type","group","batch"))
obj <- readRDS(file.path(cache,"66例/pca.rds"))
id <- match(meta$cell,obj$d$cell)
stopifnot(!anyNA(id),!anyDuplicated(id),nrow(meta)==516962L,identical(meta$pid,obj$d$pid[id]),
          identical(meta$group,as.character(obj$d$group[id])),all(meta$type %in% ty))
meta[, `:=`(study=pat$study[match(pid,pat$pid)],umi=obj$d$UMI[id],idx=.I)]
stopifnot(all(merge(comp,meta[,.N,.(pid,type)],by=c("pid","type"),all.x=TRUE)[,fcoalesce(N,0L)==cells]))
stopifnot(all(file.exists(files)))
common <- obj$genes
excluded36 <- unique(fread(file.path(src,"注释气泡图数据.csv"))$gene)
stopifnot(length(excluded36)==36)
units <- meta[,.N,by=.(pid,type,study)]
units[,u:=.I]
mu <- matrix(0,length(common),nrow(units),dimnames=list(common,NULL))

for(i in seq_len(nrow(pat))){
 cat("Expression ",i," ",pat$pid[i]," ",format(Sys.time()),"\n")
 a <- readRDS(files[i])$x
 z <- meta[pid==pat$pid[i]]
 jj <- match(z$cell,colnames(a))
 stopifnot(!anyNA(jj))
 use <- intersect(rownames(a),common)
 a <- a[use,jj,drop=FALSE]
 tmp <- units[pid==pat$pid[i]]
 w <- sparseMatrix(i=seq_len(nrow(z)),j=match(z$type,tmp$type),x=1/tmp$N[match(z$type,tmp$type)],dims=c(nrow(z),nrow(tmp)))
 a@x <- log1p(a@x*rep(1e4/z$umi,diff(a@p)))
 mu[use,tmp$u] <- as.matrix(a %*% w)
}
saveRDS(list(mu=mu,units=units),"计算/分患者谱系均值.rds",compress=FALSE)
fold <- list()
for(test in coh){
 tr <- units[study!=test & N>=5]
 counts <- table(factor(tr$type,levels=ty))
 stopifnot(all(counts>0))
 meanclass <- mu[,tr$u,drop=FALSE] %*% sparseMatrix(i=seq_len(nrow(tr)),j=match(tr$type,ty),x=1/as.numeric(counts[match(tr$type,ty)]))
 meanclass <- as.matrix(meanclass)
 colnames(meanclass) <- ty
 score <- (meanclass-rowMeans(meanclass))*length(ty)/(length(ty)-1)
 sel <- as.data.table(as.table(score))
 setnames(sel,c("gene","type","contrast"))
 sel <- sel[!gene %in% excluded36 & !grepl("^MT-|^RP[LS][0-9]",gene) & contrast>0][order(-contrast,gene)]
 fold[[test]] <- sel[,head(.SD,32),by=type][,heldout:=test]
}
features <- rbindlist(fold)
stopifnot(!any(features$gene %in% excluded36))
fwrite(features,"tables/A_各训练折的特征全表.csv")
genesG <- unique(features$gene)
XX <- list()
for(i in seq_len(nrow(pat))){
 a <- readRDS(files[i])$x
 z <- meta[pid==pat$pid[i]]
 keep <- intersect(genesG,rownames(a))
 v <- a[keep,match(z$cell,colnames(a)),drop=FALSE]
 v@x <- log1p(v@x*rep(1e4/z$umi,diff(v@p)))
 XX[[i]] <- sparseMatrix(i=match(keep,genesG),j=seq_along(keep),x=1,dims=c(length(genesG),length(keep))) %*% v
}
xg <- do.call(cbind,XX)
rownames(xg) <- genesG
xg <- t(xg[,match(meta$cell,colnames(xg))])
stopifnot(identical(rownames(xg),meta$cell))
saveRDS(xg,"计算/A_候选特征矩阵.rds",compress=FALSE)
set.seed(seed+3L)
pred <- rep(NA_character_,nrow(meta))
stopifnot(all(is.finite(xg@x)),identical(rownames(xg),meta$cell))
for(test in coh){
 cat("Classifier ",test," ",format(Sys.time()),"\n")
 idxtrain <- meta[study!=test, .(id=idx[sample.int(.N,min(50L,.N))]),by=.(pid,type)]$id
 idxvalid <- which(meta$study==test)
 stopifnot(!any(idxtrain %in% idxvalid))
 xx <- xg[,unique(features[heldout==test,gene])]
 yy <- factor(meta$type[idxtrain],levels=ty)
 xtrain <- as.matrix(xx[idxtrain,])
 ng <- as.numeric(table(yy))
 stopifnot(all(ng>0))
 center <- rowsum(xtrain,yy,reorder=TRUE)[ty,]/ng
 err <- xtrain-center[as.character(yy),]
 cv <- crossprod(err)/(nrow(err)-length(ty))
 reg <- 0.9*cv+0.1*diag(mean(diag(cv)),ncol(cv))
 beta <- solve(reg,t(center))
 offset <- colSums(t(center)*beta)/2
 logits <- sweep(as.matrix(xx[idxvalid,]%*%beta),2,offset,"-")
 stopifnot(all(is.finite(logits)))
 pred[idxvalid] <- ty[max.col(logits,ties.method="first")]
 saveRDS(list(train=meta$cell[idxtrain],weights=beta,intercepts=-offset,classes=ty,features=colnames(xx)),paste0("计算/A_",test,".rds"))
}
stopifnot(!anyNA(pred),all(pred %in% ty))
meta[,predicted:=pred]
fwrite(meta[,.(cell,pid,study,type,predicted)],"tables/A_逐细胞留队列预测.csv.gz")
fwrite(meta[,.N,.(study,pid,type,predicted)],"tables/A_逐例分类计数.csv")
conf <- meta[,.N,.(type,predicted)]
conf[,pct:=100*N/sum(N),by=type]
fwrite(conf,"tables/A_留队列混淆矩阵.csv")
fwrite(meta[,.(n=.N,recall=100*mean(type==predicted)),by=.(study,type)],"tables/A_各来源一致率.csv")
print(meta[,.(n=.N,recall=100*mean(type==predicted)),by=type])
g <- fread("tables/A_逐例分类计数.csv")
stopifnot(sum(g$N)==sum(pat$n),uniqueN(g$pid)==66,all(g$predicted %in% ty))
key3 <- c("Mast cells","Fibroblasts","T cells")
z <- merge(comp[,.(pid,study,group,type,n,ref=cells)],g[,.(estimated=sum(N)),by=.(pid,type=predicted)],by=c("pid","type"),all.x=TRUE)
z <- merge(z,g[type==predicted,.(pid,type,tp=N)],by=c("pid","type"),all.x=TRUE)
z[is.na(estimated),estimated:=0L]
z[is.na(tp),tp:=0L]
z[, `:=`(refPct=100*ref/n,predPct=100*estimated/n)]
z[,errorPP:=predPct-refPct]
stopifnot(all(z[,sum(estimated)==unique(n),pid]$V1),all(z$tp<=z$estimated & z$tp<=z$ref))
allcells <- rbind(z,copy(z)[,study:="Pooled"])
acc <- allcells[,.(patients=.N,annotated=sum(ref),predicted=sum(estimated),match=sum(tp),
     recall=100*sum(tp)/sum(ref),precision=100*sum(tp)/sum(estimated),
     F1=200*sum(tp)/(sum(estimated)+sum(ref))),by=.(study,type)]
fwrite(acc,"tables/AB_按队列和谱系分类表现.csv")
agree <- allcells[type %in% key3,.(patients=.N,rho=cor(refPct,predPct,method="spearman"),
   median_absolute_error_pp=median(abs(errorPP)),mean_absolute_error_pp=mean(abs(errorPP)),
   signed_bias_pp=mean(errorPP)),by=.(study,type)]
fwrite(agree,"tables/CDE_患者丰度一致性.csv")
fwrite(z,"tables/CDE_逐例注释与预测丰度.csv")
ab <- dcast(z[type %in% key3],pid+group+study+n~type,value.var="predPct")
setnames(ab,key3,c("Mast","Fib","Tcell"))
stopifnot(nrow(ab)==66,identical(sort(ab$pid),pat$pid))
fwrite(ab,"tables/F_预测标签下的患者丰度.csv")
set.seed(seed+27L)
co <- list()
nperm <- 99999L
for(gp in gr){
 s <- ab[group==gp]
 x <- as.numeric(scale(rank(s$Mast)))
 y <- as.numeric(scale(rank(s$Fib)))
 m <- nrow(s)
 obs <- cor(x,y)
 idxp <- matrixStats::colRanks(matrix(runif(m*nperm),m),ties.method="first",preserveShape=TRUE)
 null <- as.numeric(crossprod(x,matrix(y[idxp],m)))/(m-1)
 p <- (1+sum(abs(null)>=abs(obs)-1e-12))/(nperm+1)
 co[[gp]] <- data.table(group=gp,n=m,rho=obs,p=p,B=nperm)
}
assoc <- rbindlist(co)
assoc[,q:=p.adjust(p,method="BH")]
fwrite(assoc,"tables/F_组内共现_预测标签.csv")
sub <- ab[,.(patients=.N,rho=if(.N>=3) cor(Mast,Fib,method="spearman") else NA_real_),.(study,group)]
fwrite(sub,"tables/F_各队列描述性结果.csv")
print(assoc)
print(acc[study=="Pooled" & type %in% key3])
print(agree[study=="Pooled"])
print(sub)
A_check <- fread("tables/A_逐细胞留队列预测.csv.gz")
stopifnot(!anyDuplicated(A_check$cell),nrow(A_check)==516962L)
for(test in coh){
 tr <- readRDS(paste0("计算/A_",test,".rds"))
 stopifnot(!any(tr$train %in% A_check[study==test,cell]))
 stopifnot(!any(tr$features %in% excluded36))
}
tc <- A_check[,.(nr=.N),by=.(pid,type)]
stopifnot(all(merge(comp,tc,by=c("pid","type"),all.x=TRUE)[,fcoalesce(nr,0L)==cells]))
for(gp in gr){
 zz <- ab[group==gp]
 stopifnot(abs(cor(zz$Mast,zz$Fib,method="spearman")-assoc[group==gp,rho])<1e-12)
}
writeLines(c("All 516962 predictions unique. No overlap of training and held-out cells in any fold.",
 "All 36 displayed atlas markers excluded in each fold. Counts agree with Figure 1 by patient.",
 "Within-group Spearman correlations confirmed."),"checks/checks记录.txt")
}
library(data.table)
cm <- fread("tables/A_留队列混淆矩阵.csv")
acc <- fread("tables/AB_按队列和谱系分类表现.csv")
agree <- fread("tables/CDE_患者丰度一致性.csv")
z <- fread("tables/CDE_逐例注释与预测丰度.csv")
ab <- fread("tables/F_预测标签下的患者丰度.csv")
assoc <- fread("tables/F_组内共现_预测标签.csv")
key3 <- c("Mast cells","Fibroblasts","T cells")
coCol <- setNames(c("#0F8B88","#524079","#E37632"),coh)
coSym <- setNames(c(21,22,24),coh)
tint <- setNames(c("#524079","#F2C81C","#3E5B85"),key3)
gCol <- c("MPR+"="#3283A6","NMPR"="#E37632")
black <- "#000000"
tshort <- c("T","NK","B","Plasma","Mac","Mono","DC","Neut","Mast","Endo","Mural","Fib","Epi","Cycling")
names(tshort) <- ty
xleft <- c(1.3,109.3,1.3,71.1,140.5,1.3)
ytop <- c(1.1,1.1,90.9,90.9,90.9,172.3)
xright <- c(109.3,209.65,71.1,140.5,209.65,209.65)
ybottom <- c(90.9,90.9,172.3,172.3,172.3,251.2)
pos <- data.table(panel=LETTERS[1:6],left=xleft,top=ytop,right=xright,bottom=ybottom)
fwrite(pos,"checks/面板位置.csv")
dir.create("单图",showWarnings=FALSE)
borders <- data.table(tag=c("All",LETTERS[1:6]),
  l=c(0,0,108.3,0,69.6,139.0,0),r=c(210,108.5,210,70.8,140.4,210,210),
  t=c(0,0,0,90,90,90,171),b=c(251.5,92,92,173,173,173,257))
fwrite(borders,"tables/图面范围_毫米.csv")
for(tag0 in borders$tag){
 area <- borders[tag==tag0]
 ix <- if(tag0=="All") 1:6 else match(tag0,LETTERS)
 fname <- if(tag0=="All") "FigureS1.pdf" else paste0("单图/FigureS1",tag0,".pdf")
 cairo_pdf(fname,width=(area$r-area$l)/25.4,height=(area$b-area$t)/25.4,pointsize=9,family="Arial",bg="white")
par(mar=rep(0,4),mgp=c(0,0,0),xaxs="i",yaxs="i",xpd=NA,ps=9,family="Arial",font=1,font.main=1,fg=black,col=black,col.axis=black,col.lab=black,lwd=.98)
plot.new()
plot.window(xlim=c(area$l,area$r),ylim=c(area$b,area$t))
text(xleft[ix]+.45,ytop[ix]+4.05,LETTERS[ix],cex=18/9,adj=c(0,.5))
titles <- c("Cross-cohort label transfer","Lineage recovery by cohort","Mast cells","Fibroblasts","T cells","Mast cell and fibroblast abundance after label transfer")
text(c(57.4,163,37.5,106.5,176,105)[ix],ytop[ix]+4.42,titles[ix],cex=11.6/9)
if(1 %in% ix){
gx <- 20.6;gy <- 16.5;step <- 4.31
cm[, `:=`(xx=gx+(match(predicted,ty)-.5)*5,yy=gy+(match(type,ty)-.5)*step)]
ht <- colorRampPalette(c("#FFFFFF","#C9EAE8","#87D0C9","#36ACA9","#0F8B88"))(101)
text(37,12.85,"Row percentage",cex=1.0)
rect(56.8+0:99*.24,11.7,57.06+0:99*.24,14.1,col=ht[1:100],border=NA)
rect(56.8,11.7,80.82,14.1)
text(c(54.4,86.25),12.9,c("0","100%"),cex=.96)
text(99.2,12.9,"Recall",cex=1)
rect(cm$xx-2.5,cm$yy-step/2,cm$xx+2.5,cm$yy+step/2,col=ht[1+round(cm$pct)],border=NA)
segments(gx+(1:13)*5,gy,gx+(1:13)*5,gy+14*step,col="#B4D9D7",lwd=.52)
segments(gx,gy+(1:13)*step,gx+70,gy+(1:13)*step,col="#B4D9D7",lwd=.52)
rect(gx,gy,gx+70,gy+14*step)
idy <- gy+(.5+0:13)*step
for(i in match(key3,ty)){
 rect(92.7,idy[i]-2.06,105.65,idy[i]+2.06,col="#FFF1BD",border=NA)
}
text(gx-1.4,idy,tshort,adj=1,cex=.956)
text(99.15,idy,sprintf("%.1f",acc[study=="Pooled"][match(ty,type),recall]),cex=1)
for(i in seq_along(ty)) text(gx+(.5+i-1)*step+.42,78.2,tshort[i],adj=c(1,.5),srt=53,cex=.88)
text(54.6,88.57,"Predicted cell type",cex=.995)
}
if(2 %in% ix){
points(c(129,172),c(12.8,12.8),pch=c(21,23),bg=c("#3283A6","#E37632"),cex=c(1.24,1.39))
text(c(132,175),12.8,c("Recall","Precision"),adj=0,cex=1)
text(c(123,141,166.25,192.7,203.2),17.55,c("Cohort","Cells","Rate (%)","Rec.","Prec."),cex=.92)
sub0 <- acc[type %in% key3 & study!="Pooled"]
sub0[,y:=27.46+20.65*(match(type,key3)-1)+5.06*(match(study,coh)-1)]
sub0[,xr:=150.5+(recall-90)*3.5]
sub0[,xp:=150.5+(precision-90)*3.5]
for(i in 1:3){
 yb <- 22.1+(i-1)*20.65
 rect(110.95,yb-2.04,208.1,yb+2.04,col=adjustcolor(tint[i],if(i==2).28 else .14),border=NA)
 rect(110.95,yb-2.04,112.32,yb+2.04,col=tint[i],border=NA)
 text(114,yb,key3[i],adj=0,cex=1)
}
text(110.95,sub0$y,sub("In-house","Local",sub0$study),adj=0,cex=.89)
text(146.8,sub0$y,format(sub0$annotated,big.mark=",",trim=TRUE),adj=1,cex=.93)
segments(sub0$xr,sub0$y-.85,sub0$xp,sub0$y+.85)
points(sub0$xr,sub0$y-.87,pch=21,bg="#3283A6",cex=1.12)
points(sub0$xp,sub0$y+.87,pch=23,bg="#E37632",cex=1.23)
text(192.7,sub0$y,sprintf("%.1f",sub0$recall),cex=.916)
text(203.2,sub0$y,sprintf("%.1f",sub0$precision),cex=.916)
segments(150.5,81.44,185.5,81.44)
bt <- 150.5+seq(0,10,2)*3.5
segments(bt,81.44,bt,82.49)
text(bt,84.51,seq(90,100,2),cex=.89)
text(159.5,88.65,"36 atlas markers excluded from training",cex=.935)
}
ticks3 <- list(0:5,c(0,1,3,10,30,75),c(0,20,40,60,80))
bounds3 <- c(5.6,log1p(75),80)
for(i in intersect(1:3,ix-2)){
 xx <- xleft[i+2]+14.55
 size <- 49.25
 base <- 153.65
 tmp <- z[type==key3[i]]
 val <- agree[type==key3[i] & study=="Pooled"]
 rx <- tmp$refPct; ry <- tmp$predPct
 t0 <- ticks3[[i]]; tk <- t0
 if(i==2){rx <- log1p(rx);ry <- log1p(ry);tk <- log1p(tk)}
 stopifnot(max(c(rx,ry))<=bounds3[i])
 text(xx+size/2-1.6,100.61,sprintf("ρ = %.3f     MedAE = %.2f pp",val$rho,val$median_absolute_error_pp),cex=.97)
 a <- size/bounds3[i]
 xt <- xx+tk*a;yt <- base-tk*a
 lines(c(xx-1.2,xx-1.2,xx+size+1),c(base-size-.9,base+1.2,base+1.2))
 segments(xt,base+1.2,xt,base+2.33)
 text(xt,base+4.52,t0,cex=.94)
 segments(xx-2.42,yt,xx-1.2,yt)
 text(xx-3.07,yt,t0,adj=1,cex=.94)
 text(xx-11.3,base-size/2,"Predicted fraction (%)",srt=90,cex=1)
 text(xx+size/2,162.89,"Atlas fraction (%)",cex=1)
 segments(xx,base,xx+size,base-size,lty=2,lwd=1)
 points(xx+rx*a,base-ry*a,pch=coSym[tmp$study],cex=ifelse(tmp$study==coh[3],1.52,1.21),bg=adjustcolor(coCol[tmp$study],.76),lwd=.86)
}
if(tag0=="All"){
legx <- c(22.1,72.6,135.9)
points(legx,rep(168.85,3),pch=coSym,bg=coCol,cex=c(1.35,1.25,1.55))
text(legx+3.15,168.85,c("Local (n = 20)","GSE241934 (n = 40)","GSE207422 (n = 6)"),adj=0,cex=1.03)
} else if(tag0 %in% c("C","D","E")){
 legx <- area$l+c(3.2,18.7,44.8)
 points(legx,rep(168.85,3),pch=coSym,bg=coCol,cex=c(1.22,1.12,1.38))
 text(legx+2.2,168.85,c("Local","GSE241934","GSE207422"),adj=0,cex=.89)
}
if(6 %in% ix){
for(i in 1:2){
 gp <- c("NMPR","MPR+")[i]
 tmp <- ab[group==gp]
 result <- assoc[group==gp]
 xbase <- c(16.5,120)[i]
 end <- xbase+82.5; bottom <- 232.96
 mid <- (xbase+end)/2
 rect(xbase-1,180.6,end+.9,187.75,col=adjustcolor(gCol[gp],alpha.f=.16),border=NA)
 text(xbase+2.28,184.2,sprintf("%s  (n = %d)",gp,nrow(tmp)),cex=1.11,adj=0)
 pstr <- if(result$p<.001)"P < 0.001" else sprintf("P = %.3f",result$p)
 text(end-1.58,184.2,sprintf("Spearman ρ = %.2f     %s",result$rho,pstr),cex=1.022,adj=1)
 tx <- c(0,.25,.5,1,2,3,4,5)
 yv <- c(0,1,3,5,10,20,40,75)
 xt <- xbase+log1p(tx)/log1p(5.7)*82.5
 yt <- bottom-log1p(yv)/log1p(75)*42.45
 lines(c(xbase,xbase,end),c(bottom-43.3,bottom+1.46,bottom+1.46))
 segments(xt,bottom+1.46,xt,bottom+2.53)
 text(xt,bottom+4.68,c("0","0.25","0.5","1","2","3","4","5"),cex=.97)
 segments(xbase-1.26,yt,xbase,yt)
 text(xbase-2.14,yt,yv,adj=1,cex=.97)
 text(xbase-10.3,bottom-20.84,"Fibroblasts (% of cells)",srt=90,cex=1.08)
 text(mid,bottom+9.98,"Mast cells (% of cells)",cex=1.075)
 stopifnot(max(tmp$Mast)<5.7,max(tmp$Fib)<75)
 coordX <- xbase+log1p(tmp$Mast)/log1p(5.7)*82.5
 coordY <- bottom-log1p(tmp$Fib)/log1p(75)*42.45
 fit <- lm(log1p(Fib)~log1p(Mast),data=tmp)
 curveDat <- data.frame(Mast=seq(min(tmp$Mast),max(tmp$Mast),length.out=201))
 band <- predict(fit,newdata=curveDat,interval="confidence",level=.95)
 lineX <- xbase+log1p(curveDat$Mast)/log1p(5.7)*82.5
 polygon(c(lineX,rev(lineX)),bottom-pmax(0,c(band[,"lwr"],rev(band[,"upr"])))/log1p(75)*42.45,col=adjustcolor(gCol[gp],alpha.f=.141),border=NA)
 lines(lineX,bottom-band[,"fit"]/log1p(75)*42.45,col=gCol[gp],lwd=1.84)
 fwrite(data.table(group=gp,Mast=curveDat$Mast,fit=band[,"fit"],lwr=band[,"lwr"],upr=band[,"upr"]),paste0("tables/F_显示尺度趋势_",gp,".csv"))
 points(coordX,coordY,pch=coSym[tmp$study],cex=ifelse(tmp$study==coh[3],1.95,1.63),bg=adjustcolor(coCol[tmp$study],.85),lwd=1)
}
if(tag0=="All"){
segments(3,245.8,207,245.8,lwd=.83)
text(105,248.84,"C–E   MedAE = median absolute error in percentage points     ·     D, F   log(1 + %) axes     ·     F   Within-group permutation P",cex=.93)
} else {
 legx <- c(22.1,72.6,135.9)
 points(legx,rep(249.2,3),pch=coSym,bg=coCol,cex=c(1.35,1.25,1.55))
 text(legx+3.15,249.2,c("Local (n = 20)","GSE241934 (n = 40)","GSE207422 (n = 6)"),adj=0,cex=1.03)
 text(105,254.15,"Axes show log(1 + %)     ·     Within-group permutation P",cex=.93)
}
}
dev.off()
}
capture.output(list(R=R.version.string, packages=loadedNamespaces()),file="checks/R环境.txt")
