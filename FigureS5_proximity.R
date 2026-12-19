if (!nzchar(Sys.getenv("LUAD_ROOT"))) stop("Set LUAD_ROOT or use pipeline.py")
library(data.table)
library(Matrix)
library(edgeR)
library(limma)
setDTthreads(4L)
RhpcBLASctl::blas_set_num_threads(4)
options(width=160,stringsAsFactors=FALSE,warn=1)
set.seed(42)
for(dir in c('tables','计算','checks','预览'))dir.create(dir,showWarnings=FALSE)
ns <- fread("tables/00_原始细胞清点.csv")
ww <- fread("tables/00_来自S4的固定投影权重.csv")
stopifnot(nrow(ww)==170,all(ns$nECM==170),!any(c("ADAM12","VCAN")%in%ww$gene))
gp <- c(ww$gene,"VCAN")
arm <- c('Undetected','Detected')
fb <- tb <- list()
for (id in ns$pid){
  fb[[id]] <- fread(paste0('计算/',id,'_Fib.csv.gz'))
  tb[[id]] <- fread(paste0('计算/',id,'_CD8.csv.gz'))
}
F1 <- rbindlist(fb,use.names=TRUE)
T1 <- rbindlist(tb,use.names=TRUE)
stopifnot(nrow(F1)==59340,nrow(T1)==10744,all(F1$umi>0),all(T1$umi>0))
F1[,fid:=.I]
F1[,case:=ADAM12>0]
pairs <- list()
for (id in ns$pid){
 for (ar in c("Stroma","Tumor")){
  v <- F1[pid==id & area==ar,.(fid,umi,case,cell)]
  high <- v[case==TRUE][order(-umi,cell)]
  low <- v[case==FALSE][order(umi,cell)]
  if (!nrow(high) || !nrow(low))next
  sel <- rep(NA_integer_,nrow(high))
  ava <- rep(TRUE,nrow(low))
  for (i in seq_len(nrow(high))){
    ok <- which(ava & low$umi*1.10>=high$umi[i] & low$umi<=1.10*high$umi[i])
    if (!length(ok))next
    j <- ok[which.min(abs(log(low$umi[ok]/high$umi[i])))]
    sel[i]<-j
    ava[j]<-FALSE
  }
  q <- which(!is.na(sel))
  if(length(q))pairs[[paste(id,ar)]] <- data.table(pid=id,area=ar,yes=high$fid[q],no=low$fid[sel[q]])
 }
}
pa <- rbindlist(pairs)
stopifnot(!anyDuplicated(c(pa$yes,pa$no)),all(F1$case[pa$yes]),all(!F1$case[pa$no]))
pa[,':='(yes_cell=F1$cell[yes],no_cell=F1$cell[no],yes_umi=F1$umi[yes],no_umi=F1$umi[no])]
fwrite(pa,'tables/A_同患者同分区深度匹配.csv')
fwrite(F1[,c('pid','cell','area','fid','umi','ADAM12',gp),with=FALSE],'tables/A_成纤维细胞基质计数.csv.gz')
long <- rbindlist(list(pa[,.(pid,arm=arm[1],idx=no)],pa[,.(pid,arm=arm[2],idx=yes)]))
long[,key1:=paste(pid,arm)]
f <- F1[long$idx]
agg <- f[,lapply(.SD,sum),by=.(pid,arm=long$arm),.SDcols=c("umi",gp)]
z <- log2(1+sweep(as.matrix(agg[,ww$gene,with=FALSE]),1,agg$umi,'/')*1e6)
nz <- apply(z,2,sd)>0
Z <- scale(z[,nz,drop=FALSE]);wt <- ww$weight[nz]/sum(abs(ww$weight[nz]))
stopifnot(identical(colnames(Z),ww$gene[nz]))
fwrite(agg,'tables/A_配对伪合并原始计数.csv')
fwrite(data.table(gene=ww$gene,variable=nz,weight=ww$weight),'tables/A_170基因投影可测性.csv')
agg[,ECM:=drop(Z%*%wt)]
agg[,VCANlog:=log2(1+VCAN/umi*1e6)]
agg[,n:=pa[,.N,by=pid]$N[match(pid,pa[,.N,by=pid]$pid)]]
ags <- agg[,.(pid,arm,n,ECM,VCANlog,umi,VCAN)]
fwrite(ags,'tables/A_患者基质评分及VCAN.csv')
A <- dcast(ags,pid~arm,value.var=c('ECM','VCANlog'))
print(c(samples=nrow(A),pairs=nrow(pa),genes=sum(nz)))
tt <- T1[area%in%c('Stroma','Tumor')]
tt[,tex:=as.integer(state=='CD8_Tex')]
tt[,tg:=as.integer(CD3D+CD3E+TRAC+CD247>0)]
tt[,receptorN:=(TIGIT>0)+(PDCD1>0)+(LAG3>0)+(HAVCR2>0)]
for(id in ns$pid){
 q <- which(tt$pid==id)
 d <- F1[pid==id & case==TRUE]
 f0 <- F1[pid==id]
 stopifnot(nrow(d)>0,nrow(f0)>0,length(q)>0)
 kn <- RANN::nn2(d[,.(x,y)],tt[q,.(x,y)],k=1)
 kn2 <- RANN::nn2(f0[,.(x,y)],tt[q,.(x,y)],k=1)
 tt[q,':='(near_pos=d$cell[kn$nn.idx[,1]],dist=kn$nn.dists[,1],distFib=kn2$nn.dists[,1])]
}
tt[,isShared:=clone>0 & uniqueN(area)==2,by=.(pid,clone)]
ts <- tt[,.(n=.N,d=median(dist),general=median(distFib),tex=100*mean(tex),two=sum(receptorN>=2)),by=.(pid,area)]
B <- dcast(ts,pid~area,value.var=c("n","d","general","tex"))
fwrite(tt,'tables/BC_逐细胞位置表型及克隆编号.csv.gz')
fwrite(ts,'tables/B_患者分区及最近距离.csv')
fwrite(F1[,.(pid,cell,x,y,area,state,umi,ADAM12,VCAN)],'tables/B_成纤维细胞空间坐标.csv.gz')
tc <- tt[isShared==TRUE,.(n=.N,d=median(dist),general=median(distFib),tex=100*mean(tex),two=sum(receptorN>=2),d1=sum(receptorN>=1)),by=.(pid,clone,area)]
pc <- tc[,.(clones=.N,cells=sum(n),med=mean(d),general=mean(general),tex=mean(tex),two=sum(two),d1=sum(d1)),by=.(pid,area)]
C <- dcast(pc,pid~area,value.var=c('clones','cells','med','tex','general'))
fwrite(tc,'tables/C_每位患者各共享克隆的区域汇总.csv')
fwrite(pc,'tables/C_患者内克隆等权汇总.csv')
fwrite(A,"tables/A_两组绘图宽表.csv")
fwrite(B,"tables/B_两区绘图宽表.csv")
fwrite(C,"tables/C_克隆内比较绘图宽表.csv")
stopifnot(nrow(tc)==2*sum(ns$shared_clones),sum(pc$cells)==sum(ns$shared_cells),
          sum(tc$two)==sum(tt[isShared==TRUE]$receptorN>=2),all(pc$clones>0))
print(B);print(C)
print(tt[isShared==TRUE,.(n=.N,two=sum(receptorN>=2),Tex=sum(tex)),by=area])
print(tt[isShared==TRUE,.N,by=state])
print(tt[,.(cells=.N,shared=sum(isShared),clones=uniqueN(paste(pid[isShared],clone[isShared])))])
st <- list()
for (metric in c('A_ECM','A_VCAN','B_ADAM12_distance','C_shared_distance','C_shared_Tex','B_any_fib_distance','C_any_fib_distance')){
 x <- switch(metric,A_ECM=A$ECM_Undetected,A_VCAN=A$VCANlog_Undetected,B_ADAM12_distance=B$d_Stroma,C_shared_distance=C$med_Stroma,C_shared_Tex=C$tex_Stroma,B_any_fib_distance=B$general_Stroma,C_any_fib_distance=C$general_Stroma)
 y <- switch(metric,A_ECM=A$ECM_Detected,A_VCAN=A$VCANlog_Detected,B_ADAM12_distance=B$d_Tumor,C_shared_distance=C$med_Tumor,C_shared_Tex=C$tex_Tumor,B_any_fib_distance=B$general_Tumor,C_any_fib_distance=C$general_Tumor)
 ix <- which(is.finite(x+y))
 x <- x[ix];y <- y[ix]
 delta <- y-x
 s <- delta[abs(delta)>1e-10]
 if(length(s)){
  rk <- rank(abs(round(s,10)))
  all <- as.matrix(expand.grid(rep(list(c(-1,1)),length(rk))))%*%rk
  p <- mean(abs(all)>=abs(sum(sign(s)*rk))-1e-9)
 }else{p <- NA_real_}
 st[[metric]] <- data.table(metric=metric,n=length(x),positive=sum(delta>1e-10),negative=sum(delta< -1e-10),zero=sum(abs(delta)<=1e-10),median0=median(x),median1=median(y),paired=median(delta),p=p)
}
su <- rbindlist(st)
su[,q_all:=p.adjust(p,"BH")]
print(su)
fwrite(su,'tables/ABC_患者级配对检验.csv')
saveRDS(list(a=A,b=B,c=C,cc=tc,tt=tt,f=F1[,.(pid,cell,x,y,area,case)],stat=su),'计算/patients.rds')
