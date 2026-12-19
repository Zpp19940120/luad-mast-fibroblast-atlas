if (!nzchar(Sys.getenv("LUAD_ROOT"))) stop("Set LUAD_ROOT or use pipeline.py")
prior <- Sys.getenv("F7_HOME",file.path(Sys.getenv("LUAD_ROOT"),"analysis/Figure7"))
root <- file.path(prior,"ligands")
dir.create(root,showWarnings=FALSE);setwd(root)
atlas <- file.path(dirname(prior),"Figure1","reconstruction")
f2 <- file.path(dirname(prior),"Figure2")
f3 <- file.path(dirname(prior),"Figure3","response")
f4 <- file.path(dirname(prior),"Figure4","receptor")
library(Matrix)
library(data.table)
setDTthreads(3)
options(width=160,stringsAsFactors=FALSE)
set.seed(20261222)
for(p in c("tables","checks","cache"))dir.create(p,showWarnings=FALSE)
f5 <- file.path(dirname(prior),"Figure5","spatial")
f6 <- file.path(dirname(prior),"Figure6")
net <- file.path(dirname(f3),"networks","网络")

depth <- 1500
threshold <- 0.01
min_patients <- 5L
min_T1 <- 20L
cp4 <- c("PDCD1","TIGIT","LAG3","HAVCR2")
seed <- 20261228L
set.seed(seed)
mode <- Sys.getenv("F7_STAGE","all")

if(mode%in%c("all","prep")){
 pat<-fread(file.path(atlas,"tables/样本来源及病理分组.csv"))
 tpat<-fread(file.path(f6,"tables/E_H_K_Q_S_全患者.csv"))
 mt<-fread(file.path(f4,"tables/细胞匹配.csv.gz"))
 f<-fread(file.path(f4,"tables/成纤维逐细胞数据.csv.gz"))
 fib<-readRDS(file.path(f2,"cache/Fib_raw.rds"))$x
 f[,positive:=as.numeric(fib["ADAM12",cell]>0)]
 stopifnot(all(f$positive==f$pos),all(f$sub=="F3"),!anyDuplicated(f$cell))
 m<-mt[contrast=="pos"];m[pat,on="pid",group:=i.group]
 stopifnot(!anyDuplicated(c(m$high,m$low)),all(fib["ADAM12",m$high]>0),all(fib["ADAM12",m$low]==0),max(abs(log(m$umiH/m$umiL)))<=log(1.1)+1e-9)
 de<-list()
 for(s0 in c("All","NMPR")){
  sel<-if(s0=="All")m else m[group=="NMPR"]
  ind<-factor(sel$pid);design<-sparse.model.matrix(~ind-1)
  pos<-as.matrix(fib[,sel$high]%*%design);neg<-as.matrix(fib[,sel$low]%*%design)
  colnames(neg)<-paste0(levels(ind),"_neg");colnames(pos)<-paste0(levels(ind),"_pos")
  y<-edgeR::DGEList(cbind(neg,pos))
  patient<-factor(rep(levels(ind),2));positive<-rep(0:1,each=nlevels(ind))
  X<-model.matrix(~patient+positive)
  keep<-rowSums(edgeR::cpm(y)>=1)>=ceiling(ncol(y)*.3)&rowSums(y$counts)>=15
  y<-edgeR::calcNormFactors(y[keep,,keep.lib.sizes=FALSE])
  vo<-limma::voom(y,X,plot=FALSE)
  fit<-limma::eBayes(limma::lmFit(vo,X),robust=TRUE)
  tab<-as.data.table(limma::topTable(fit,coef="positive",n=Inf,sort.by="none"),keep.rownames="gene")
  tab<-tab[gene!="ADAM12"][order(-t)]
  tab[,rank:=.I];tab[,up:=logFC>0&P.Value<.05]
  de[[s0]]<-tab
  fwrite(tab,paste0("tables/01_ADAM12配对转录差异_",s0,".csv"))
 }
 old<-fread(file.path(f4,"tables/F3_ADAM12配对全基因差异.csv"))
 stopifnot(max(abs(de$All$logFC-old$logFC[match(de$All$gene,old$gene)]))<1e-5)
 print(m[,.(cases=uniqueN(pid),pairs=.N),group])
 print(de$All[,.(total=.N,nUp=sum(up),bh=sum(logFC>0&adj.P.Val<.05))])
data("CellChatDB.human",package="CellChat")
db <- unique(as.data.table(CellChatDB.human$interaction)[,.(L=ligand,R=receptor,kind=annotation)])
cpx <- CellChatDB.human$complex
for(i in seq_len(nrow(cpx))){
 ss<-sort(setdiff(as.character(unlist(cpx[i,])),""))
 db[L==rownames(cpx)[i],L:=paste(ss,collapse="+")]
 db[R==rownames(cpx)[i],R:=paste(ss,collapse="+")]
}
db<-db[,.(kind=paste(unique(kind),collapse="|"),CellChat=TRUE),.(L,R)]
nl <- unique(as.data.table(readRDS(file.path(net,"lr_network_human_21122021.rds")))[,.(L=from,R=to)])
nl[,NicheNet:=TRUE]
lr <- merge(nl,db,by=c("L","R"),all=T)
lr[is.na(NicheNet),NicheNet:=FALSE];lr[is.na(CellChat),CellChat:=FALSE]
lr[is.na(kind),kind:="NicheNet"]
sender <- sort(unique(lr$L));receiver<-sort(unique(lr$R))

 d8<-readRDS(file.path(f6,"cache/CD8.rds"))
 h<-d8$h
 stopifnot(identical(h$cell,colnames(d8$x)))
 ti<-which(h$state=="CD8 GZMB"&h$umi>=depth&h$pid%in%tpat[is.finite(T1),pid])
 tt<-copy(h[ti,.(cell,pid,umi,group)])
 tt[pat,on="pid",study:=i.study]
 ids<-intersect(m[group=="NMPR",unique(pid)],tt[group=="NMPR",unique(pid)])
 fs<-f[pid%in%ids&positive==1&umi>=depth]
 st<-match(fs$cell,colnames(fib))
 mg<-intersect(unique(unlist(strsplit(sender,"+",fixed=TRUE))),rownames(fib))
 tg<-intersect(unique(c(unlist(strsplit(receiver,"+",fixed=TRUE)),cp4,"TOX","CXCL13","TCF7","GZMB")),rownames(d8$x))
 xm<-as.matrix(fib[mg,st,drop=FALSE]);xt<-as.matrix(d8$x[tg,ti,drop=FALSE])
 tx<-d8$x[,ti,drop=FALSE]
 stopifnot(identical(colnames(xm),fs$cell),identical(colnames(xt),tt$cell),all(colSums(tx)<=tt$umi))
 rm(fib,d8);gc()
 rt<-tt$pid%in%ids
 LP<-matrix(NA_real_,length(sender),length(ids),dimnames=list(sender,ids))
 RP<-matrix(NA_real_,length(receiver),length(ids),dimnames=list(receiver,ids))
 for(i in seq_along(sender)){
  k<-strsplit(sender[i],"+",fixed=TRUE)[[1]]
  if(!all(k%in%mg))next
  ispos<-colSums(xm[k,,drop=FALSE]>0)==length(k)
  LP[i,]<-tabulate(match(fs$pid[ispos],ids),nbins=length(ids))
 }
 for(i in seq_along(receiver)){
  k<-strsplit(receiver[i],"+",fixed=TRUE)[[1]]
  if(!all(k%in%tg))next
  ispos<-colSums(xt[k,,drop=FALSE]>0)==length(k)
  RP[i,]<-tabulate(match(tt$pid[ispos&rt],ids),nbins=length(ids))
 }
 lr[,ld:=rowSums(LP)[L]/nrow(fs)];lr[,rd:=rowSums(RP)[R]/sum(rt)]
 lr[,joint:=rowSums(LP[L,,drop=FALSE]>0&RP[R,,drop=FALSE]>0)]
 lr[,meas:=is.finite(ld+rd)];lr[,det:=meas&ld>=threshold&rd>=threshold]
 lr[,ok:=det&joint>=min_patients]
 lr[,single:=!grepl("+",L,fixed=TRUE)]
 lr[de$All,on=.(L=gene),":="(fc=i.logFC,pDE=i.P.Value,qDE=i.adj.P.Val)]
 lr[de$NMPR,on=.(L=gene),fcN:=i.logFC]
 lr[,up:=is.finite(pDE)&pDE<.05&fc>0&is.finite(fcN)&fcN>0]
 for(k0 in unique(lr[single==FALSE,L])){
  g0<-strsplit(k0,"+",fixed=TRUE)[[1]]
  if(all(g0%in%de$All$gene)&all(g0%in%de$NMPR$gene)){
   lr[L==k0,up:=all(g0%in%de$All[up==TRUE,gene])&all(g0%in%de$NMPR[logFC>0,gene])]
  }
 }
 fwrite(lr,"tables/01_配体受体并集及表达筛选.csv")
 print(lr[,.(all=.N,both=sum(meas),det=sum(det),shared=sum(ok),L=uniqueN(L[ok]),R=uniqueN(R[ok]),up=sum(ok&up),upL=uniqueN(L[ok&up]))])
 print(lr[ok&up,.(n=.N,fc=fc[1],p=pDE[1],q=qDE[1]),L][order(p)][1:20])
 cat("joint n, F3+, T1",length(ids),nrow(fs),sum(rt),"\n")
 saveRDS(list(lr=lr,tt=tt,xt=xt,ids=ids,f=f,m=m,tpat=tpat,pat=pat,de=de,fs=fs), "cache/基础.rds",compress=FALSE)
 saveRDS(tx,"cache/全T1.rds",compress=FALSE)
 rm(tx);gc()
}

if(mode%in%c("all","source")){
 v<-readRDS("cache/基础.rds")
 ann<-fread(file.path(atlas,"tables/TSNE及逐细胞注释.csv.gz"),select=c("cell","pid","type"))
 hh<-readRDS(file.path(f2,"cache/Fib_h.rds"))$d
 at<-readRDS(file.path(f2,"cache/统计.rds"))
 hh[,state:=at$map$Fib[cl]]
 hh[,ctnew:=paste0("F",match(state,at$st$Fib))]
 ann[,ct:=type]
 ann[ct=="Fibroblasts",ct:="Unassigned"]
 ann[hh[!is.na(state)],on="cell",ct:=i.ctnew]
 ann[v$f,on="cell",ct:=ifelse(i.pos==1,"A+F3","A-F3")]
 stopifnot(nrow(ann)==516962,ann[ct=="A+F3",.N]==sum(v$f$pos))
 target<-sort(unique(v$lr[ok==TRUE,L]))
 parts<-strsplit(target,"+",fixed=TRUE)
 unitGenes<-unique(unlist(parts))
 cpx<-which(lengths(parts)>1L)
 stopifnot(max(lengths(parts))<=2)
 mast<-fread(file.path(f4,"tables/肥大细胞TGFB1检出.csv.gz"))
 oldL<-fread(file.path(f3,"tables/K_165种配体完整排序与筛选.csv"))
 upid<-readRDS(file.path(f3,"cache/全基因模型.rds"))$main$ids
 stopifnot(length(upid)==17L)
 stopifnot(nrow(mast)==228L,all(mast$cell%in%ann$cell),uniqueN(oldL$L)==165L)
 rows<-list();uprows<-list()
 for(id in v$pat$pid){
  file<-file.path(if(as.integer(sub("P","",id))<=20)file.path(atlas,"cache") else file.path(Sys.getenv("LUAD_ROOT"),"analysis/shared"),paste0(id,".rds"))
  obj<-readRDS(file)
  sub<-ann[pid==id]
  z<-obj$x[,sub$cell,drop=FALSE]
  stopifnot(identical(colnames(z),sub$cell))
  lib<-as.numeric(colSums(z))
  eligible<-lib>=depth
  okfeature<-unitGenes%in%union(rownames(z),obj$features)
  names(okfeature)<-unitGenes
  x<-matrix(0L,nrow=length(unitGenes),ncol=ncol(z),dimnames=list(unitGenes,NULL))
  ok<-intersect(unitGenes,rownames(z))
  x[ok,]<-as.matrix(z[ok,,drop=FALSE])
  ds<-x[,eligible,drop=FALSE]
  lib2<-lib[eligible]
  idx<-which(ds>0,arr.ind=TRUE)
  prob<-matrix(0,nrow(ds),ncol(ds),dimnames=list(unitGenes,NULL))
  prob[idx]<-1-phyper(0,ds[idx],lib2[idx[,2]]-ds[idx],depth)
  xx<-matrix(0,nrow=length(target),ncol=ncol(ds))
  xx[-cpx,]<-prob[target[-cpx],,drop=FALSE]
  good<-okfeature[target]
  for(i in cpx){
    k<-parts[[i]]
    both<-colSums(ds[k,,drop=FALSE])
    xx[i,]<-pmax(0,colSums(prob[k,,drop=FALSE])-1+phyper(0,both,lib2-both,depth))
    good[i]<-all(okfeature[k])
  }
  stopifnot(min(xx)>=0,max(xx)<=1+1e-7)
  cls<-factor(ifelse(sub$cell%in%mast$cell,"M4",sub$ct))
  ki<-sparse.model.matrix(~cls-1)
  mm<-intersect(oldL$L,rownames(z))
  mk<-as.matrix(z[mm,,drop=FALSE])
  ct0<-as.matrix(mk%*%ki)
  ks<-mk[,eligible,drop=FALSE];ix<-which(ks>0,arr.ind=TRUE)
  ks[ix]<-1-phyper(0,ks[ix],lib2[ix[,2]]-ks[ix],depth)
  h0<-as.matrix(ks%*%ki[eligible,,drop=FALSE])
  uprows[[id]]<-data.table(pid=id,L=rep(mm,ncol(ki)),ct=rep(levels(cls),each=length(mm)),n=rep(colSums(ki[eligible,,drop=FALSE]),each=length(mm)),umi=as.vector(ct0),hits=as.vector(h0))
  ct<-factor(sub$ct)
  ind<-sparse.model.matrix(~ct-1)
  ie<-ind[eligible,,drop=FALSE]
  raw<-as.matrix(x%*%ind)
  cnt<-as.matrix(xx%*%ie)
  rc<-matrix(NA_real_,nrow=length(target),ncol=ncol(ind))
  rc[-cpx,]<-raw[match(target[-cpx],unitGenes),,drop=FALSE]
  cnt[!good,]<-NA_real_;rc[!good,]<-NA_real_
  tot<-colSums(ind);n<-colSums(ie)
  rows[[id]]<-data.table(pid=id,L=rep(target,ncol(ind)),ct=rep(levels(ct),each=length(target)),measured=rep(unname(good),ncol(ind)),cells=rep(tot,each=length(target)),n=rep(n,each=length(target)),rawUMI=as.vector(rc),hits=as.vector(cnt))
  rm(obj,z,x,ds,prob,xx)
 }
 ur<-rbindlist(uprows);ur[,rate:=100*hits/n];ur[n==0,rate:=NA_real_]
 fwrite(ur,"tables/02_图3上游165种配体逐例来源.csv.gz")
 uu<-list()
 for(sel in c("fig3NMPR","paired","all66")){
   a<-switch(sel,fig3NMPR=ur[pid%in%upid],paired=ur[pid%in%v$ids],all66=ur)
   f<-a[,.(cases=uniqueN(pid),n=sum(n),rate=mean(rate,na.rm=TRUE),umi=sum(umi)),.(L,ct)]
   f[,total:=sum(umi),L];f[,share:=100*umi/total]
   f[,rankUMI:=frank(-share,ties.method="min"),L]
   f[,source:=sel];f[,largest:=ct[which.max(umi)],L]
   comp<-merge(a[ct!="M4"&ct!="Unassigned"&is.finite(rate)],a[ct=="M4"&is.finite(rate),.(pid,L,m4r=rate)],by=c("pid","L"))
   comp<-comp[,.(nc=.N,d=mean(m4r-rate)),.(L,ct)]
   f[comp,on=.(L,ct),":="(paired_n=i.nc,M4_minus_other=i.d)]
   f[comp[nc>=5,.(topRate=min(d)>0),L],on="L",topRate:=i.topRate]
   uu[[sel]]<-f
 }
 urank<-rbindlist(uu)
 fwrite(urank,"tables/02_M4上游配体各群检出与贡献.csv")
 mtab<-merge(oldL,urank[ct=="M4"],by="L")
 fwrite(mtab,"tables/02_M4上游165种配体及贡献排名.csv")
 print(mtab[supported==TRUE,.(L,source,share,rankUMI,largest,topRate)])
 print(mtab[,.(n=.N,top=sum(rankUMI==1),dual=sum(rankUMI==1&topRate)),source])
 stopifnot(all(mtab[, .N,source]$N==165L))
 src<-rbindlist(rows)
 src[v$pat,on="pid",study:=i.study]
 src[,rate:=100*hits/n]
 src[!measured|n==0,rate:=NA_real_]
 src[,share:=100*rawUMI/sum(rawUMI),by=.(pid,L)]
 fwrite(src,"tables/02_403配体全图谱来源.csv.gz")
 saveRDS(src,"cache/全来源.rds")
 print(src[ct=="A+F3",.(minN=min(sum(measured)),n=.N,eligible=sum(is.finite(rate))),L][,table(eligible)])
 print(src[L==target[1]&pid%in%v$ids,.(n=.N,cell=sum(cells),total=sum(n)),ct])
}

if(mode%in%c("all","response")){
 v<-readRDS("cache/基础.rds");tx<-readRDS("cache/全T1.rds")
 tt<-copy(v$tt)
 stopifnot(identical(tt$cell,colnames(tx)))
 tt[,nCP:=colSums(tx[cp4,]>0)]
 mats<-list()
 for(id in unique(tt[group=="NMPR",pid])){
  r<-tt[pid==id]
  a<-which(r$nCP>=2);b<-which(r$nCP<2)
  if(min(length(a),length(b))<5)next
  dif<-abs(outer(log(r$umi[a]),log(r$umi[b]),"-"))
  wh<-which(dif<=log(1.1),arr.ind=TRUE)
  if(nrow(wh)<5)next
  ij<-wh[order(dif[wh]),,drop=FALSE]
  kpa<-rep(FALSE,length(a));kpb<-rep(FALSE,length(b));take<-logical(nrow(ij))
  for(j in seq_len(nrow(ij))){
   ia<-ij[j,1];ib<-ij[j,2]
   if(!kpa[ia]&&!kpb[ib]){kpa[ia]<-TRUE;kpb[ib]<-TRUE;take[j]<-TRUE}
  }
  if(sum(take)<5)next
  i<-a[ij[take,1]];k<-b[ij[take,2]]
  mats[[id]]<-data.table(pid=id,high=r$cell[i],low=r$cell[k],umiH=r$umi[i],umiL=r$umi[k])
 }
 mat<-rbindlist(mats)
 stopifnot(!anyDuplicated(c(mat$high,mat$low)),max(abs(log(mat$umiH/mat$umiL)))<=log(1.1)+1e-9)
 fwrite(mat,"tables/03_T1患者内测序深度匹配.csv.gz")
 ind<-factor(mat$pid);des<-sparse.model.matrix(~ind-1)
 high<-as.matrix(tx[,mat$high]%*%des);low<-as.matrix(tx[,mat$low]%*%des)
 colnames(high)<-paste0(levels(ind),"_cp2");colnames(low)<-paste0(levels(ind),"_cp01")
 y<-edgeR::DGEList(cbind(low,high))
 patient<-factor(rep(levels(ind),2));multi<-rep(0:1,each=nlevels(ind))
 X<-model.matrix(~patient+multi)
 keep<-rowSums(edgeR::cpm(y)>=1)>=ceiling(ncol(y)*.3)&rowSums(y$counts)>=15
 y<-edgeR::calcNormFactors(y[keep,,keep.lib.sizes=FALSE])
 vo<-limma::voom(y,X,plot=FALSE)
 fit<-limma::eBayes(limma::lmFit(vo,X),robust=TRUE)
 tde<-as.data.table(limma::topTable(fit,coef="multi",n=Inf,sort.by="none"),keep.rownames="gene")
 tde<-tde[!gene%in%cp4][order(-t)]
 tde[,response:=logFC>0&adj.P.Val<.05]
 tde[,nominal:=logFC>0&P.Value<.05]
 fwrite(tde,"tables/03_T1多检查点相关基因.csv")
 cat("T1 pairs n, donors n",nrow(mat),uniqueN(mat$pid),"\n")
 print(tde[,.(all=.N,up=sum(nominal),FDR=sum(response))])
 print(tde[1:8,.(gene,logFC,adj.P.Val)])
 lt<-readRDS(file.path(net,"ligand_target_matrix_nsga2r_final.rds"))
 bg<-intersect(tde$gene,rownames(lt))
 rs<-intersect(tde[response==TRUE,gene],bg)
 stopifnot(length(rs)>=10)
 allL<-sort(unique(v$lr[ok&single,L]))
 cand<-intersect(allL,colnames(lt))
 Sys.setenv("_R_CHECK_STOP_ON_INVALID_NUMERIC_VERSION_INPUTS_"="false")
 act<-as.data.table(nichenetr::predict_ligand_activities(geneset=rs,background_expressed_genes=bg,ligand_target_matrix=lt,potential_ligands=cand))
 setnames(act,"test_ligand","L");setorder(act,-aupr_corrected,L);act[,rankAct:=.I]
 fwrite(act,"tables/03_NicheNet全配体活性排序.csv")
 writeLines(c(sprintf("T1 background %d",length(bg)),sprintf("T1 response %d",length(rs)),sprintf("ligands %d",nrow(act))),"checks/T1靶基因数.txt")
 w<-lt[bg,cand,drop=FALSE]; top<-list()
 for(g in cand){
  ix<-order(w[,g],decreasing=TRUE)[seq_len(100)]
  ix<-ix[w[ix,g]>0]
  top[[g]]<-data.table(L=g,gene=bg[ix],rank=seq_along(ix),weight=as.numeric(w[ix,g]),hit=bg[ix]%in%rs)
 }
 tar<-rbindlist(top)
 tar[tde,on="gene",":="(fc=i.logFC,p=i.P.Value,q=i.adj.P.Val)]
 fwrite(tar,"tables/03_预测靶点与实际响应交集.csv.gz")
 act<-merge(act,tar[,.(hits=sum(hit),targets=paste(gene[hit],collapse="|")),L],by="L",all.x=TRUE)
 print(act[L%in%v$lr[ok&up,L]][order(rankAct)][1:10,.(L,rankAct,aupr_corrected,hits)])
 saveRDS(list(tde=tde,mat=mat,tar=tar,act=act,rs=rs,bg=bg,ids=levels(ind),E=vo$E),"cache/T1应答.rds")
 rm(lt,tx);gc()
}

if(mode%in%c("all","receiver")){
v<-readRDS("cache/基础.rds")
tt<-v$tt;xt<-v$xt;Rset<-sort(unique(v$lr[ok==TRUE,R]))
D<-tt$umi;td<-list()
max_k<-max(colSums(xt[cp4,])+2*apply(xt,2,max))
kmax<-min(240L,max_k)
none<-matrix(0,nrow(tt),kmax+1)
none[,1]<-1
for(j in 1:kmax)none[,j+1]<-pmax(0,none[,j]*(1-depth/(D-j+1)))
rid<-seq_along(D)
for(j in seq_along(Rset)){
 rec<-Rset[j];subR<-strsplit(rec,"+",fixed=T)[[1]]
 refs<-setdiff(cp4,subR)
 kcp<-colSums(xt[refs,,drop=FALSE])
 offsets<-list(rep(0L,length(D)));coef<-1
 for(recg in subR){
   plus<-offsets
   for(ii in seq_along(plus))plus[[ii]]<-plus[[ii]]+xt[recg,]
   offsets<-c(offsets,plus);coef<-c(coef,-coef)
 }
 stopifnot(length(coef)==2^length(subR))
 pRec<-joint<-0
 for(o in seq_along(offsets)){
   kk<-offsets[[o]]
   q<-none[cbind(rid,pmin(kmax,kk)+1)]
   if(any(kk>kmax)){ii<-kk>kmax;q[ii]<-phyper(0,kk[ii],D[ii]-kk[ii],depth)}
   pRec<-pRec+coef[o]*q
   portions<-c(list(kcp),asplit(kcp-t(xt[refs,,drop=FALSE]),2))
   signs<-c(length(refs)-1,rep(-1,length(refs)))
   for(l in seq_along(portions)){
    nu<-kk+portions[[l]]
    pp<-none[cbind(rid,pmin(kmax,nu)+1L)]
    if(any(nu>kmax)){ii<-nu>kmax;pp[ii]<-phyper(0,nu[ii],D[ii]-nu[ii],depth)}
    q<-q+signs[l]*pp
   }
   if(o==1)multi<-q
   joint<-joint+coef[o]*q
 }
 stopifnot(min(joint)>-1e-7,max(joint-pRec)<1e-7,max(joint-multi)<1e-7)
 tt[,positive:=pmin(1,pmax(0,pRec))]
 tt[,pos_multi:=pmax(0,joint)];tt[,neg_multi:=pmax(0,multi-joint)]
 tmp<-tt[,.(n=.N,nPos=sum(positive),nNeg=sum(1-positive),freq=mean(positive)*100,high=100*sum(pos_multi)/sum(positive),low=100*sum(neg_multi)/sum(1-positive)),.(pid,study,group)]
 tmp[,R:=rec];tmp[,compared:=paste(refs,collapse="|")]
 tmp[,eligible:=nPos>=5&nNeg>=5];tmp[,diff:=high-low]
 td[[j]]<-tmp
}
tp<-rbindlist(td)
fwrite(tp,"tables/04_全部受体及去自身后多检查点共检出.csv.gz")
rs<-tp[eligible==TRUE,.(nr=.N,high=median(high),low=median(low),dr=median(diff),nHigher=sum(diff>0),pr=if(.N<5||all(abs(diff)<1e-8))1 else wilcox.test(diff,exact=F)$p.value),.(R,group)]
rs[,qr:=p.adjust(pr,method="BH",n=length(Rset)),group]
out<-tp[,{
 f<-lm(freq~study+group)
 cf<-summary(f)$coef["groupNMPR",]
 ci<-confint(f)["groupNMPR",]
 .(mn=median(freq[group=="NMPR"]),mr=median(freq[group=="MPR+"]),dgroup=cf[1],lo=ci[1],hi=ci[2],pg=cf[4])
},R]
out[,qg:=p.adjust(pg,"BH")]
fwrite(out,"tables/04_受体全排序与病理组比较.csv")
fwrite(rs,"tables/04_受体与检查点检验.csv")
spl<-tp[,.(nN=sum(group=="NMPR"),nR=sum(group=="MPR+"),dgroup=mean(freq[group=="NMPR"])-mean(freq[group=="MPR+"]),dr=median(diff[eligible&group=="NMPR"])),.(study,R)]
fwrite(spl,"tables/04_受体各来源差值.csv")
saveRDS(list(tp=tp,rs=rs,out=out,spl=spl),"cache/受体.rds")
print(table(rs$group))
}

if(mode%in%c("all","sources")){
 v<-readRDS("cache/基础.rds");s<-readRDS("cache/全来源.rds")
 src<-list();cm<-list();su<-list()
 for(set0 in c("paired","all66")){
   a<-if(set0=="paired")s[pid%in%v$ids] else s
   ff<-a[,.(N=sum(is.finite(rate)),nRaw=sum(cells),nOK=sum(n[measured]),rate=mean(rate,na.rm=TRUE),umi=if(all(is.na(rawUMI)))NA_real_ else sum(rawUMI,na.rm=TRUE)),.(L,ct)]
   ff[,share:=100*umi/sum(umi),L]
   ff[,umiRank:=frank(-share,ties.method="min",na.last="keep"),L]
   ff[,set:=set0];src[[set0]]<-ff
   sa<-a[ct=="A+F3"&is.finite(rate),.(pid,L,H=rate)]
   ab<-merge(a[!ct%in%c("A+F3","Unassigned")&is.finite(rate)],sa,by=c("pid","L"))
   ab[,diff:=H-rate];ab[abs(diff)<1e-8,diff:=0]
   b<-ab[,.(n=.N,hi=mean(H),lo=mean(rate),d=mean(diff),wins=sum(diff>0),ties=sum(diff==0),p=if(.N<5||all(diff==0))NA_real_ else wilcox.test(diff,exact=FALSE)$p.value),.(L,ct)]
   b[,BH:=p.adjust(p,"BH")];b[,set:=set0];cm[[set0]]<-b
   u<-b[n>=min_patients,.(nCT=.N,higher=sum(d>0),minDiff=min(d),nearest=ct[which.min(d)],H=hi[which.min(d)],alt=lo[which.min(d)],against=paste(ct[d<=0],collapse="|")),L]
   u<-merge(u,ff[ct=="A+F3",.(L,valid=N,share,umiRank,meanA=rate)],by="L")
   u[,topRate:=minDiff>0&nCT==max(nCT)]
   u[,topUMI:=umiRank==1&is.finite(umiRank)]
   u[,set:=set0]
   su[[set0]]<-u
 }
 src<-rbindlist(src);cm<-rbindlist(cm);stats<-rbindlist(su)
 fwrite(src,"tables/05_按来源检出率与原始转录本贡献.csv")
 fwrite(cm,"tables/05_逐配体来源配对比较.csv")
 fwrite(stats,"tables/05_来源强度与排名.csv")
 z<-merge(stats[set=="paired"],stats[set=="all66",.(L,share66=share,rank66=umiRank,topRate66=topRate,gap66=minDiff,nearest66=nearest)],by="L")
 z<-merge(z,unique(v$lr[ok==TRUE,.(L,fc,pDE,qDE,fcN,up)]),by="L")
 z[,source:=topRate&topUMI]
 z[,dominant:=source&rank66==1]
 setorder(z,-dominant,-source,-topRate,-share)
 fwrite(z,"tables/05_全部403个配体来源排名.csv")
 saveRDS(list(src=src,cm=cm,z=z),"cache/来源排名.rds")
 print(z[up==TRUE,table(topRate,topUMI)])
 print(z[up==TRUE&topRate==TRUE,.(L,share,share66,umiRank,rank66,minDiff,nearest,fc,qDE)],digits=3)
}

if(mode%in%c("all","rank")){
v<-readRDS("cache/基础.rds");s<-readRDS("cache/来源排名.rds");rc<-readRDS("cache/受体.rds");te<-readRDS("cache/T1应答.rds")
u<-merge(v$lr[ok==TRUE],s$z,by=c("L","fc","pDE","qDE","fcN","up"),all.x=TRUE)
u<-merge(u,rc$rs[group=="NMPR"],by="R",all.x=T);u<-merge(u,rc$out,by="R",all.x=T);u<-merge(u,te$act,by="L",all.x=T)
m4<-fread(file.path(f3,"tables/G_NMPR全基因逐项统计.csv"));u[m4,on=.(L=gene),":="(xm4=i.logFC,pm4=i.P.Value)]

 u[m4,on=.(L=gene),":="(m4Rank=i.gene_rank,m4Top=i.top,m4q=i.adj.P.Val)]
 u[,pool:=up&source&is.finite(rankAct)]
 u[,linked:=pool&m4Top%in%TRUE&xm4>0&pm4<.05]
 u[,otherCP:=nr>=min_patients&dr>0&pr<.05&is.finite(pr)]
 u[,pathology:=dgroup>0&pg<.05]
 u[,pass:=linked&otherCP&pathology]
 u[,reason:=fcase(!up,"F3 expression",!topRate,"Detection rank",!topUMI,"UMI rank",!is.finite(rankAct),"No activity score",!linked,"M4 association",!otherCP,"T1 co-detection",!pathology,"Pathological response",default="exploratory")]
 u[,fullyAdjusted:=pass&qDE<.05&m4q<.05&qr<.05&qg<.05]
 setorder(u,-pass,-linked,-pool,-up,-source,rankAct,-otherCP,-pathology,-joint,L,R,na.last=TRUE)
 u[,priority:=.I]
 setcolorder(u,c("priority","L","R","pass","fullyAdjusted","reason","up","source","linked","otherCP","pathology","share","share66","rankAct","hits"))
 fwrite(u,"tables/06_全部1098对候选通讯排序和排除依据.csv")
 zz<-unique(u[,.(L,up,fc,fcN,pDE,qDE,meanA,minDiff,nearest,topRate,topUMI,share,share66,rank66,rankAct,aupr_corrected,hits,targets,pool,xm4,pm4,m4q,m4Rank,m4Top,linked)])
 setorder(zz,-pool,-up,-topRate,-topUMI,rankAct,L,na.last=TRUE)
 zz[pool==TRUE,among:=.I]
 fwrite(zz,"tables/06_403个配体综合排序.csv")
 fwrite(zz[pool==TRUE],"tables/06_来源优先配体排序及靶基因.csv")
 key<-zz[pool==TRUE][order(rankAct)][1,L]
 lead<-u[pass==TRUE][1]
 stopifnot(key==lead$L,nrow(u[pass==TRUE])==1)
 cand<-u[L==key][order(-dr)]
 fwrite(cand,"tables/06_优先配体全部受体比较.csv")
 fl<-list()
 flags<-list(measured=v$lr$meas,detected=v$lr$det,cohort=v$lr$ok)
 for(nm in names(flags)){
   b<-v$lr[which(flags[[nm]])]
   fl[[nm]]<-data.table(stage=nm,nLR=nrow(b),nL=uniqueN(b$L))
 }
 ok<-rep(TRUE,nrow(u))
 for(nm in c("up","topRate","topUMI","pool","linked","otherCP","pathology")){
   ok<-ok&u[[nm]]
   fl[[nm]]<-data.table(stage=nm,nLR=sum(ok),nL=uniqueN(u$L[ok]))
 }
 fl<-rbindlist(fl)
 fwrite(fl,"tables/06_逐步筛选计数.csv")
 print(fl)
 print(zz[pool==TRUE,.(L,rankAct,among,share,share66,m4Rank,pm4,m4Top)],digits=3)
 print(lead[,.(L,R,dr,pr,qr,dgroup,pg,qg)])
 saveRDS(list(u=u,zz=zz,fl=fl,lead=lead,cand=cand),"cache/入选.rds")
}

if(mode%in%c("all","bridge")){
 v<-readRDS("cache/基础.rds");k<-readRDS("cache/入选.rds");t1<-readRDS("cache/T1应答.rds")
 rc<-readRDS("cache/受体.rds")
 L0<-k$lead$L;R0<-k$lead$R
 path<-fread(file.path(f3,"tables/L_8条候选路径与共检.csv"))
 path<-path[gene%in%c(L0,"ADAM12")]
 fwrite(path,"tables/07_M4上游预测的共靶基因.csv")
 mp<-fread(file.path(f3,"tables/G_可评估患者.csv"))
 f3dat<-readRDS(file.path(f3,"cache/全基因模型.rds"))$main
 pop<-mp[match(f3dat$ids,pid)]
 stopifnot(identical(pop$pid,colnames(f3dat$E)))
 pop[,expr:=as.numeric(f3dat$E[L0,])]
 pop[,adam:=as.numeric(f3dat$E["ADAM12",])]
 fwrite(pop,"tables/07_M4相关F3患者响应.csv")
 pre<-fread(file.path(f3,"tables/G_全基因排名与敏感性.csv.gz"))[gene==L0]
 fwrite(pre,"tables/07_上游关联模型明细.csv")
 x<-readRDS(file.path(f2,"cache/Fib_raw.rds"))$x
 h<-copy(v$f);h[,expL:=log1p(1e4*as.numeric(x[L0,cell])/umi)]
 rm(x);gc()
 mm<-fread(file.path(f4,"tables/细胞匹配.csv.gz"))
 mm[,valH:=h$expL[match(high,h$cell)]]
 mm[,valL:=h$expL[match(low,h$cell)]]
 pf<-mm[,.(n=.N,hi=mean(valH),lo=mean(valL)),.(pid,contrast)]
 pf[v$pat,on="pid",":="(study=i.study,group=i.group)]
 pf[,d:=hi-lo]
 pfstat<-pf[,.(n=.N,up=sum(d>0),hi=median(hi),lo=median(lo),p=wilcox.test(d,exact=.N<10)$p.value),contrast]
 fwrite(pf,"tables/07_入选配体F3配对表达.csv")
 fwrite(pfstat,"tables/07_入选配体F3配对统计.csv")
 tx<-readRDS("cache/全T1.rds")
 tt<-copy(v$tt);D<-tt$umi
 targets<-t1$tar[L==L0&hit==TRUE][order(rank)]
 sel<-setdiff(targets$gene,c(cp4,R0))
 stopifnot(length(sel)>0,all(sel%in%rownames(tx)),R0%in%rownames(tx))
 key<-as.numeric(tx[R0,])
 pR<-1-phyper(0,key,D-key,depth)
 tt[,pos:=pR]
 gs<-unique(c(sel,"TOX","TCF7","CXCL13","GZMB",cp4))
 high<-low<-matrix(0,nrow(tt),length(gs),dimnames=list(NULL,gs))
 for(g in gs){
   a<-as.numeric(tx[g,])
   low[,g]<-pmax(0,1-pR-phyper(0,key+a,D-key-a,depth))
   high[,g]<-pmax(0,1-phyper(0,a,D-a,depth)-low[,g])
 }
 high<-cbind(high,targets=rowSums(high[,sel,drop=FALSE]));low<-cbind(low,targets=rowSums(low[,sel,drop=FALSE]))
 ls<-list()
 for(g in colnames(high)){
   tt[,joint:=high[,g]];tt[,only:=low[,g]]
   a<-tt[,.(n=.N,npos=sum(pos),nneg=sum(1-pos),high=sum(joint)/sum(pos),low=sum(only)/sum(1-pos)),.(pid,study,group)]
   if(g!="targets")a[,":="(high=high*100,low=low*100)]
   a[,eligible:=npos>=5&nneg>=5]
   a[,gene:=g];a[,diff:=high-low]
   ls[[g]]<-a
 }
 states<-rbindlist(ls)
 stats<-states[eligible==TRUE,.(n=.N,up=sum(diff>0),hi=median(high),lo=median(low),d=median(diff),p=if(all(diff==0))1 else wilcox.test(diff,exact=FALSE)$p.value),.(group,gene)]
 stats[,BH:=p.adjust(p,"BH"),group]
 fwrite(states,"tables/07_受体分层程序与标记患者值.csv")
 fwrite(stats,"tables/07_受体分层配对统计.csv")
 fwrite(targets,"tables/07_预测靶基因在多检查点T1中的真实变化.csv")
 ff<-h[,.(allLig=mean(expL),APLig=mean(expL[positive==1]),frac=100*mean(positive==1),nF=.N,nPos=sum(positive==1)),pid]
 z<-merge(ff,v$tpat[,.(pid,study,group,M4,T1)],by="pid")
 z<-merge(z,rc$tp[R==R0,.(pid,receptor=freq,multiPos=high)],by="pid")
 z<-z[pid%in%v$ids]
 z[,joint:=is.finite(M4)]
 fwrite(z,"tables/07_共同患者状态衔接.csv")
 tests<-list()
 for(x0 in c("M4","frac","APLig","allLig")){
  for(y0 in c("frac","APLig","allLig","receptor","T1","multiPos")){
   if(x0==y0)next
   w<-z[joint==TRUE]
   res<-cor.test(w[[x0]],w[[y0]],method="spearman",exact=FALSE)
   tests[[paste(x0,y0)]]<-data.table(x=x0,y=y0,n=nrow(w),rho=as.numeric(res$estimate),p=res$p.value)
  }
 }
 link<-rbindlist(tests);link[,BH:=p.adjust(p,"BH")]
 fwrite(link,"tables/07_共同患者关联.csv")
 saveRDS(list(pf=pf,pfstat=pfstat,pop=pop,states=states,stats=stats,targets=targets,link=link,z=z,path=path),"cache/衔接.rds")
 print(pfstat);print(stats[group=="NMPR"&gene%in%c("targets","TOX","TCF7","GZMB","CXCL13")],digits=3)
 print(link[x=="M4"|x=="APLig"],digits=3)
 rm(tx);gc()
}

if(mode%in%c("all","extra")){
 v<-readRDS("cache/基础.rds");b<-readRDS("cache/衔接.rds"); k<-readRDS("cache/入选.rds")
 s<-readRDS("cache/全来源.rds");r<-readRDS("cache/受体.rds")
 z<-b$z[joint==TRUE][order(pid)]
 stopifnot(nrow(z)==13L,uniqueN(z$study)==2L)
 dat<-as.data.frame(z[,.(M4,frac,APLig,T1)])
 for(nm in colnames(dat))dat[[nm]]<-as.numeric(scale(rank(dat[[nm]])))
 dat$study<-factor(z$study)
 set.seed(seed)
 ix<-matrix(NA_integer_,nrow(z),10001)
 ix[,1]<-seq_len(nrow(z))
 for(st in unique(z$study)){
   id<-which(z$study==st)
   ix[id,-1]<-sample(id,10000L*length(id),replace=TRUE)
 }
 res<-list()
 for(med in c("frac","APLig")){
   ab<-matrix(NA_real_,ncol=5,nrow=ncol(ix),dimnames=list(NULL,c("a","b","product","direct","total")))
   for(ii in seq_len(ncol(ix))){
     jj<-ix[,ii]
     M<-dat[[med]][jj]
     Y<-dat$T1[jj]
     X<-cbind(1,as.numeric(dat$study[jj]),dat$M4[jj])
     a<-lm.fit(X,M)$coefficients[3]
     cf<-lm.fit(cbind(X,M),Y)$coefficients
     ab[ii,]<-c(a,cf[4],a*cf[4],cf[3],lm.fit(X,Y)$coefficients[3])
   }
   stopifnot(abs(ab[1,3]+ab[1,4]-ab[1,5])<1e-7)
   res[[med]]<-data.table(mediator=med,n=nrow(z),component=colnames(ab),estimate=ab[1,],valid=colSums(is.finite(ab[-1,])),low=apply(ab[-1,],2,quantile,.025,na.rm=TRUE),high=apply(ab[-1,],2,quantile,.975,na.rm=TRUE))
 }
 paths<-rbindlist(res)

 fwrite(paths,"tables/07b_同患者探索性路径及区间.csv")

 us<-list()
 for(ss in c("paired","joint","all66")){
   ids<-switch(ss,paired=v$ids,joint=z$pid,all66=v$pat$pid)

   w<-s[pid%in%ids&L==k$lead$L,.(umi=sum(rawUMI),n=uniqueN(pid),rate=mean(rate,na.rm=TRUE)),ct]
   w[,share:=100*umi/sum(umi)];w[,rr:=frank(-umi)]
   w[,sample_set:=ss];w[,patients:=length(ids)]
   us[[ss]]<-w
 }
 tmp<-rbindlist(us)
 print(tmp[ct=="A+F3"])
 fwrite(tmp,"tables/07b_入选配体相同患者和全图谱来源核对.csv")
 tp<-r$tp[R==k$lead$R]
 st<-list()
 for(ss in "all"){
   td<-tp

  cf<-summary(lm(freq~study+group,td))$coef["groupNMPR",]
  st[[ss]]<-td[eligible==TRUE&group=="NMPR",.(sample_set=ss,study_n=nrow(td),n=.N,up=sum(diff>0),mean_adj=cf[1],p=cf[4],median_delta=median(diff),p_pair=wilcox.test(diff,exact=FALSE)$p.value)]
 }
 fwrite(rbindlist(st),"tables/07b_组别与受体核对.csv")
 w<-tp[,.(pid,freq,low,high)]
 w[,recomputed:=freq/100*high+(1-freq/100)*low]
 w[v$tpat,on="pid",ref:=i.T1]
 w[,delta:=recomputed-ref]
 stopifnot(nrow(w)==64L,max(abs(w$delta))<1e-6)
 fwrite(w,"checks/与图6多检查点口径复核.csv")
}

if(mode%in%c("all","spatial")){
 k<-readRDS("cache/入选.rds");L0<-k$lead$L;R0<-k$lead$R
 g<-fread(file.path(f5,"tables/spatial_labels.csv"))
 raw<-fread(file.path(f5,"tables/切片逐点信号.csv.gz"))
 off<-matrix(c(0,2,0,-2,1,1,1,-1,-1,1,-1,-1),ncol=2,byrow=TRUE)
 spots<-list()
 for(id in g$pid){
   z<-raw[pid==id,.(pid,barcode,x,y,array_row,array_col,zone,umi,pathology,RECIST)]
   ob<-readRDS(file.path(f3,"cache",paste0(id,"_ST.rds")))
   X<-ob$x[,z$barcode]
   stopifnot(identical(colnames(X),z$barcode),all(colSums(X)==z$umi),all(z$RECIST==g[pid==id,imaging]),all(z$pathology==g[pid==id,pathology]))
   gn<-unique(c(L0,R0,"ADAM12","COL11A1","CD8A","CD3D","CD3E","TRAC","TOX","CXCL13","TCF7",cp4))
   stopifnot(all(gn%in%rownames(X)))
   b<-as.matrix(X[gn,,drop=FALSE]);e<-log1p(sweep(b,2,z$umi,"/")*10000)
   z[,lig:=e[L0,]];z[,rec:=e[R0,]]
   z[,adam:=e["ADAM12",]];z[,f3:=e["COL11A1",]];z[,dbl:=adam>0&f3>0]
   z[,T_umi:=colSums(b[c("CD3D","CD3E","TRAC"),,drop=FALSE])]
   z[,CD8_umi:=colSums(b[c("CD8A"),,drop=FALSE])]
   z[,CD8T:=T_umi>0&CD8_umi>0]
   z[,CP:=colSums(b[cp4,,drop=FALSE]>0)]
   z[,CPsignal:=colMeans(e[cp4,,drop=FALSE])]
   z[,TOX:=e["TOX",]]
   z[,multi:=CP>=2]
   pos<-paste(z$array_row,z$array_col)
   stopifnot(!anyDuplicated(pos))
   nei<-matrix(NA_integer_,nrow(z),6)
   for(j in 1:6)nei[,j]<-match(paste(z$array_row+off[j,1],z$array_col+off[j,2]),pos)
   z[,nnb:=rowSums(!is.na(nei))]
   z[,ligNb:=rowMeans(matrix(lig[as.vector(nei)],nrow=.N),na.rm=TRUE)]
   z[,dblNb:=rowMeans(matrix(dbl[as.vector(nei)],nrow=.N),na.rm=TRUE)]
   z[,valid:=nnb>=3]
   z[,umiBand:=pmin(10L,ceiling(10*frank(umi,ties.method="average")/.N))]
   z[,tBand:=pmin(3,T_umi)]
   z[,quartile:=NA_integer_]
   z[valid==TRUE&CD8T==TRUE,quartile:=pmin(4L,ceiling(4*frank(ligNb,ties.method="average")/.N))]
   spots[[id]]<-z
 }
 a<-rbindlist(spots)
 fwrite(a,"tables/08_四例原位表达与六邻域.csv.gz")
 da<-a[valid==TRUE,.(n1=sum(dbl),n0=sum(!dbl),d=mean(ligNb[dbl]),s=mean(ligNb[!dbl])),.(pid,umiBand)]
 da[,n:=pmin(n1,n0)]
 aa<-da[n>0,.(nL=sum(n0),nH=sum(n1),hi=weighted.mean(d,n),lo=weighted.mean(s,n)),pid]
 aa[,diff:=hi-lo]
 b<-a[valid&CD8T&quartile%in%c(1,4)]
 out<-list()
 for(fld in c("rec","multi","CPsignal","CP","TOX")){
   b[,val:=as.numeric(get(fld))]
   pp<-b[,.(n1=sum(quartile==4),n0=sum(quartile==1),d=mean(val[quartile==4]),s=mean(val[quartile==1])),.(pid,umiBand,tBand)]
   pp[,n:=pmin(n1,n0)]
   qq<-pp[n>0,.(nL=sum(n0),nH=sum(n1),hi=weighted.mean(d,n),lo=weighted.mean(s,n)),pid]
   qq[,variable:=fld];qq[,diff:=hi-lo];out[[fld]]<-qq
 }
 qs<-rbindlist(out)
 bands<-a[valid&CD8T,.(n=.N,avg=mean(ligNb),rec=mean(rec),CPmean=mean(CPsignal),multi=mean(multi),tox=mean(TOX)),.(pid,quartile)]
 fwrite(bands,"tables/08_按邻域四分位分片读数.csv")
 fwrite(da,"tables/08_局部基质分层计算.csv")
 fwrite(aa,"tables/08_双标位点邻域基质.csv")
 fwrite(qs,"tables/08_CD8及T标志位点分层比较.csv")
 print(aa);print(qs[variable%in%c("multi","rec","CPsignal")])
 print(a[,.(spots=.N,dual=sum(dbl),marked=sum(CD8T),bound=quantile(ligNb,.98,na.rm=TRUE)),pid])
 saveRDS(list(a=a,aa=aa,qs=qs,bands=bands,g=g),"cache/空间.rds")
}

if(mode%in%c("all","plot")){
library(grid)
v<-readRDS("cache/基础.rds");s<-readRDS("cache/来源排名.rds")
rc<-readRDS("cache/受体.rds");t1<-readRDS("cache/T1应答.rds")
k<-readRDS("cache/入选.rds");b<-readRDS("cache/衔接.rds");spa<-readRDS("cache/空间.rds")
L0<-k$lead$L;R0<-k$lead$R
ink<-"#000000";teal<-"#0F8B88";cyan<-"#28B6D1";navy<-"#3E5B85";blue<-"#3283A6"
red<-"#AA3844";pink<-"#E73F62";orange<-"#E37632";yellow<-"#F8E288";purple<-"#885287";violet<-"#524079";sage<-"#A7BB81"
pal<-colorRampPalette(c(blue,"#FFFFFF",red))(401)
out<-Sys.getenv("F7_OUT",file.path(Sys.getenv("LUAD_ROOT"),"results/Figure7"))
for(dd in c(out,file.path(out,"单图"),file.path(out,"tables")))dir.create(dd,recursive=TRUE,showWarnings=FALSE)
bounds<-data.frame(panel=c("",LETTERS[1:21]),
 x0=c(0,0,50,101.6,152,0,54.8,110.8,155.7,0,51.64,103.7,156,0,56,95.3,139,0,37.82,74.55,111.2,147.5),
 x1=c(210,50,101.6,152,210,54.8,110.8,155.7,210,51.64,103.7,156,210,56,95.3,139,210,37.82,74.55,111.2,147.5,210),
 y0=c(0,rep(c(0,57.4,116,174,232),c(4,4,4,4,5))),y1=c(297,rep(c(57.4,116,174,232,289.25),c(4,4,4,4,5))))
bounds[which(bounds$panel=="G"),"x0"]<-94.2
bounds[which(bounds$panel%in%LETTERS[17:20]),"y1"]<-295.45
fwrite(bounds,"tables/导出面板坐标毫米.csv")
for(ii in 1:nrow(bounds)){
 if(nzchar(Sys.getenv("F7_PANEL")) && !bounds$panel[ii]%in%strsplit(Sys.getenv("F7_PANEL"),"",fixed=TRUE)[[1]])next
 bd<-bounds[ii,]
 fn<-if(ii==1) file.path(out,"Figure7.pdf") else file.path(out,"单图",paste0("Figure7",bd$panel,".pdf"))
 set.seed(seed)
 cairo_pdf(fn,width=(bd$x1-bd$x0)/25.4,height=(bd$y1-bd$y0)/25.4,family="Arial",bg="white",fallback_resolution=600)
grid.newpage()
pushViewport(viewport(x=unit(-bd$x0,"mm"),y=unit(1,"npc")+unit(bd$y0,"mm"),width=unit(210,"mm"),height=unit(297,"mm"),just=c("left","top"),xscale=c(0,210),yscale=c(297,0)))
z<-b$z[joint==TRUE]
co<-b$link[x=="M4"&y=="frac"]
grid.text("A",x=unit(1.5,"native"),y=unit(.89+0.5,"native"),just=c("left","top"),rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=18,fontface=1))
grid.text("M4 and ADAM12+ F3",x=unit(27.71,"native"),y=unit(.89+3.9,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=9.15,fontface=1))
grid.text(sprintf("n = %d   ρ = %.2f   P = %.3f",co$n,co$rho,co$p),x=unit(25.9,"native"),y=unit(11.2,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.36,fontface=1))
grid.rect(12.22,14.66,width=36.94,height=32.76,just=c("left","bottom"),default.units="native",gp=gpar(col=ink,fill=NA,lwd=.78,linejoin="mitre"))
at<-seq(0,80,20)
grid.segments(12.22-.8,45.85-at*.357,12.22,45.85-at*.357,default.units="native",gp=gpar(col="#000000",lwd=0.72,lty=1,lineend="butt"))
grid.text(at,x=unit(12.22-1.28,"native"),y=unit(45.85-at*.357,"native"),just="right",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.28,fontface=1))
grid.text("ADAM12+ / F3 (%)",x=unit(3.58,"native"),y=unit(31.13,"native"),just="centre",rot=90,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.52,fontface=1))
at<-seq(0,10,2)
grid.segments(13.61+at*3.375,47.42,13.61+at*3.375,47.42+.8,default.units="native",gp=gpar(col="#000000",lwd=0.72,lty=1,lineend="butt"))
grid.text(at,x=unit(13.61+at*3.375,"native"),y=unit(47.42+2.94,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.25,fontface=1))
grid.text("M4 / mast cells (%)",x=unit(30.54,"native"),y=unit(54.7,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.46,fontface=1))
grid.circle(13.61+z$M4*3.375,45.85-z$frac*.357,r=unit(1.21,"mm"),default.units="native",gp=gpar(col=ink,fill=purple,lwd=.51))
grid.text("B",x=unit(50.59,"native"),y=unit(.89+0.5,"native"),just=c("left","top"),rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=18,fontface=1))
grid.text("ADAM12+ vs − F3",x=unit(77.54,"native"),y=unit(.89+3.9,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=9.14,fontface=1))
grid.text("1,070 matched pairs  ·  22 patients",x=unit(75.57,"native"),y=unit(11.2,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.24,fontface=1))
d<-copy(v$de$All)
d[,xx:=78.1+logFC*14.75];d[,yy:=46.28+log10(P.Value)*3.77]
d[,cat:=fcase(gene%in%k$zz[up==TRUE,L],"Ligand",P.Value<.05&logFC>0,"Up",P.Value<.05&logFC<0,"Down",default="Other")]
grid.rect(59.26,14.66,width=41.45,height=32.76,just=c("left","bottom"),default.units="native",gp=gpar(col=ink,fill=NA,lwd=.77,linejoin="mitre"))
at<-seq(0,8,2)
grid.segments(59.26-.8,46.28-at*3.77,59.26,46.28-at*3.77,default.units="native",gp=gpar(col="#000000",lwd=0.72,lty=1,lineend="butt"))
grid.text(at,x=unit(59.26-1.28,"native"),y=unit(46.28-at*3.77,"native"),just="right",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.23,fontface=1))
grid.text("−log10 P",x=unit(52.36,"native"),y=unit(31.17,"native"),just="centre",rot=90,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.51,fontface=1))
at<-c(-1,0,1)
grid.segments(78.1+at*14.75,47.42,78.1+at*14.75,47.42+.8,default.units="native",gp=gpar(col="#000000",lwd=0.72,lty=1,lineend="butt"))
grid.text(c("−1","0","1"),x=unit(78.1+at*14.75,"native"),y=unit(47.42+2.94,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.23,fontface=1))
grid.text("log2 fold change",x=unit(79.95,"native"),y=unit(54.7,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.46,fontface=1))
for(h0 in c("Other","Down","Up","Ligand")){
 cur<-d[cat==h0]
 grid.circle(cur$xx,cur$yy,r=unit(if(h0=="Ligand").65 else .31,"mm"),default.units="native",gp=gpar(col=if(h0=="Ligand")ink else NA,fill=c(Other="#D9CC97",Down=blue,Up=orange,Ligand=red)[h0],lwd=.34))
}
grid.segments(59.26,46.28+log10(.05)*3.77,100.71,46.28+log10(.05)*3.77,default.units="native",gp=gpar(col=ink,lwd=.51,lty=2,lineend="butt"))
grid.circle(61.47,18.55,r=unit(.78,"mm"),default.units="native",gp=gpar(col="#000000",fill=red,lwd=0.45))
grid.text("47 ligands",x=unit(63.22,"native"),y=unit(18.55,"native"),just="left",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.03,fontface=1))
grid.segments(60.76,22.24,63.42,22.24,default.units="native",gp=gpar(col=ink,lwd=.58,lty=2,lineend="butt"))
grid.text("P = 0.05",x=unit(64.26,"native"),y=unit(22.24,"native"),just="left",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.01,fontface=1))
grid.text("C",x=unit(102.31,"native"),y=unit(.89+0.5,"native"),just=c("left","top"),rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=18,fontface=1))
grid.text("F3–T1 screening",x=unit(126.77,"native"),y=unit(.89+3.9,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=9.14,fontface=1))
z<-rbind(data.table(nLR=nrow(v$lr),nL=uniqueN(v$lr$L)),k$fl[1:6,.(nLR,nL)])
yy<-17.46+5.19*(0:6)
grid.text(c("Filter","Kept","Pairs","Ligands"),x=unit(c(111.4,126.32,136.48,146.98),"native"),y=unit(11.21,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=6.96,fontface=1))
grid.text(c("Database","Measured","Both ≥1%","≥5 cases","F3 up","Top rate","Top share"),x=unit(120.8,"native"),y=unit(yy,"native"),just="right",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.16,fontface=1))
grid.rect(121.91,yy-1.57,width=9.4*z$nLR/c(z$nLR[1],z$nLR[-7]),height=3.14,just=c("left","bottom"),default.units="native",gp=gpar(col=NA,fill=c(navy,blue,blue,teal,orange,purple,red),lwd=0.72,linejoin="mitre"))
grid.text(format(z$nLR,big.mark=",",trim=TRUE),x=unit(140.13,"native"),y=unit(yy,"native"),just="right",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.11,fontface=1))
grid.text(format(z$nL,big.mark=",",trim=TRUE),x=unit(150.59,"native"),y=unit(yy,"native"),just="right",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.11,fontface=1))
grid.text("16 paired NMPR patients",x=unit(126.32,"native"),y=unit(54.7,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.35,fontface=1))
grid.text("D",x=unit(152.85,"native"),y=unit(.89+0.5,"native"),just=c("left","top"),rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=18,fontface=1))
grid.text("Ligand sources",x=unit(183.45,"native"),y=unit(.89+3.9,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=9.32,fontface=1))
z<-k$zz[up==TRUE]
grid.text("14 of 47 lead on both measures",x=unit(181,"native"),y=unit(11.24,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.29,fontface=1))
grid.rect(164.43,14.66,width=43.45,height=32.76,just=c("left","bottom"),default.units="native",gp=gpar(col=ink,fill=NA,lwd=.77,linejoin="mitre"))
at<-seq(0,40,10)
grid.segments(164.43-.8,45.86-at*.681,164.43,45.86-at*.681,default.units="native",gp=gpar(col="#000000",lwd=0.72,lty=1,lineend="butt"))
grid.text(at,x=unit(164.43-1.28,"native"),y=unit(45.86-at*.681,"native"),just="right",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.23,fontface=1))
grid.text("A+ F3 UMI share (%)",x=unit(155.2,"native"),y=unit(31.1,"native"),just="centre",rot=90,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.45,fontface=1))
at<-c(-50,-30,-10,0,15)
grid.segments(165.97+(at+50)*.61,47.42,165.97+(at+50)*.61,47.42+.8,default.units="native",gp=gpar(col="#000000",lwd=0.72,lty=1,lineend="butt"))
grid.text(c("−50","−30","−10","0","15"),x=unit(165.97+(at+50)*.61,"native"),y=unit(47.42+2.94,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.07,fontface=1))
grid.text("Smallest detection gap (pp)",x=unit(185.92,"native"),y=unit(54.7,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.34,fontface=1))
grid.segments(196.47,14.66,196.47,47.42,default.units="native",gp=gpar(col=ink,lwd=.58,lty=2,lineend="butt"))
for(f in c(1,2,3)){
 cur<-z[1L+topRate+topUMI==f]
 grid.circle(165.97+(cur$minDiff+50)*.61,45.86-cur$share*.681,r=unit(1.01,"mm"),default.units="native",gp=gpar(col=ink,fill=c("#D9CC97",cyan,red)[f],lwd=.46))
}
grid.circle(167.3,c(18.23,22.24,26.25),r=unit(.92,"mm"),default.units="native",gp=gpar(col="#000000",fill=c(red,cyan,"#D9CC97"),lwd=0.45))
grid.text(c("Both","Rate only","Other"),x=unit(169.28,"native"),y=unit(c(18.23,22.24,26.25),"native"),just="left",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.02,fontface=1))
grid.text("E",x=unit(1.45,"native"),y=unit(58.73+0.5,"native"),just=c("left","top"),rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=18,fontface=1))
grid.text("T1 transcriptional response",x=unit(30.07,"native"),y=unit(58.73+3.9,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=8.81,fontface=1))
grid.text("≥2 vs 0–1 checkpoints  ·  40 cases",x=unit(27.5,"native"),y=unit(69.08,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.03,fontface=1))
ss<-c("TOX","CXCL13","GZMB","TCF7")
sy<-c(head(setdiff(t1$tde[response==TRUE,gene],ss),4),ss)
n<-length(t1$ids)
eh<-t1$E[sy,n+seq_len(n)]-t1$E[sy,seq_len(n)]
colnames(eh)<-t1$ids
fwrite(as.data.table(eh,keep.rownames="gene"),"tables/E_逐例T1转录响应.csv")
for(i in 1:8){
 yy<-72.59+(i-1)*4.18
 grid.text(sy[i],x=unit(15.21,"native"),y=unit(yy+2.09,"native"),just="right",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.04,fontface=1))
 grid.rect(16.19+(0:39)*.935,yy,width=.935,height=4.18,just=c("left","bottom"),default.units="native",gp=gpar(col=NA,fill=pal[201+round(200*pmax(-1,pmin(1,eh[i,]/2)))],lwd=0.72,linejoin="mitre"))
}
grid.rect(16.19,72.59,width=37.4,height=33.44,just=c("left","bottom"),default.units="native",gp=gpar(col=ink,fill=NA,lwd=.72,linejoin="mitre"))
grid.text("Δ log2 CPM",x=unit(2.55,"native"),y=unit(110.66,"native"),just="left",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.19,fontface=1))
grid.raster(as.raster(matrix(pal,nrow=1)),x=37.66,y=109.17,width=26.3,height=2.41,default.units="native")
grid.text(c("−2","0","+2"),x=unit(c(24.51,37.66,50.81),"native"),y=unit(113.07,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.05,fontface=1))
grid.text("F",x=unit(55.68,"native"),y=unit(58.73+0.5,"native"),just=c("left","top"),rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=18,fontface=1))
if(bd$panel!="G")grid.text("NicheNet activity",x=unit(86.66,"native"),y=unit(58.73+3.9,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=9.12,fontface=1))
grid.text("G",x=unit(if(bd$panel=="G")95.65 else 111.45,"native"),y=unit(58.73+0.5,"native"),just=c("left","top"),rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=18,fontface=1))
grid.text("M4 vs F3 expression",x=unit(135.28,"native"),y=unit(58.73+3.9,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=9.09,fontface=1))
z<-k$zz[pool==TRUE][order(among)]
y<-73.18+(0:13)*2.99
if(bd$panel!="G")grid.text(c("Ligand","cAUPR","Rank / 393","Hits"),x=unit(c(65.37,82.92,98.54,108.6),"native"),y=unit(69.01,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=6.91,fontface=1))
grid.text(c("Effect","β","P"),x=unit(c(124.11,140.02,151.52),"native"),y=unit(69.01,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.09,fontface=1))
grid.rect(if(bd$panel=="G")95.19 else 55.99,71.71,width=if(bd$panel=="G")60.14 else if(bd$panel=="F")54.64 else 99.34,height=2.99,just=c("left","bottom"),default.units="native",gp=gpar(col=ink,fill="#F9EDAE",lwd=.67,linejoin="mitre"))
if(bd$panel!="G"){
grid.text(z$L,x=unit(72.55,"native"),y=unit(y,"native"),just="right",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=6.91,fontface=1))
grid.rect(73.77,y-.96,width=z$aupr_corrected*618,height=1.92,just=c("left","bottom"),default.units="native",gp=gpar(col=NA,fill=ifelse(z$L==L0,red,teal),lwd=0.72,linejoin="mitre"))
grid.text(z$rankAct,x=unit(98.8,"native"),y=unit(y,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=6.99,fontface=1))
grid.text(z$hits,x=unit(108.6,"native"),y=unit(y,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=6.99,fontface=1))
}else{
 grid.text("Ligand",x=unit(104.24,"native"),y=unit(69.01,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.1,fontface=1))
 grid.text(z$L,x=unit(112.41,"native"),y=unit(y,"native"),just="right",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.05,fontface=1))
}
xx<-117.7+z$xm4*20
grid.segments(117.7,71.7,117.7,113.6,default.units="native",gp=gpar(col=ink,lwd=.62,lty=1,lineend="butt"))
grid.segments(117.7,y,xx,y,default.units="native",gp=gpar(col=ifelse(z$xm4>=0,orange,blue),lwd=1.04,lty=1,lineend="butt"))
grid.circle(xx,y,r=unit(.77,"mm"),default.units="native",gp=gpar(col=ink,fill=ifelse(z$xm4>=0,orange,blue),lwd=.38))
grid.text(sub("^-","−",sprintf("%+.2f",z$xm4)),x=unit(139.82,"native"),y=unit(y,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=6.96,fontface=1))
grid.text(sprintf("%.3f",z$pm4),x=unit(151.5,"native"),y=unit(y,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=6.96,fontface=1))
grid.text("H",x=unit(156.7,"native"),y=unit(58.73+0.5,"native"),just=c("left","top"),rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=18,fontface=1))
grid.text(paste0(L0," transcript share"),x=unit(185.53,"native"),y=unit(58.73+3.9,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=9.03,fontface=1))
grid.text(c("n = 16","n = 66"),x=unit(c(186.19,201.02),"native"),y=unit(69.08,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.18,fontface=1))
ct<-c("A+F3","A-F3","F4","F1","Macrophages","Neutrophils")
h<-copy(s$src[L==L0])
h[!ct%in%c("A+F3","A-F3","F4","F1","Macrophages","Neutrophils"),ct:="Rest"]
hh<-dcast(h,ct~set,value.var="share",fun.aggregate=sum)
ref<-c("A+F3","A-F3","F4","F1","Macrophages","Neutrophils","Rest")
hh<-hh[match(ref,ct)]
fwrite(hh,"tables/H_配体贡献率.csv")
ht<-colorRampPalette(c("#FFFFFF","#F9E4AD",orange))(101)
for(i in 1:7){
 yy<-72.46+(i-1)*5.06
 va<-c(hh$paired[i],hh$all66[i])
 grid.text(c("A+ F3","A− F3","F4","F1","Macrophage","Neutrophil","Others")[i],x=unit(177.8,"native"),y=unit(yy+2.53,"native"),just="right",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.08,fontface=1))
 grid.rect(c(178.74,193.46),yy,width=14.72,height=5.06,just=c("left","bottom"),default.units="native",gp=gpar(col=NA,fill=ht[1+round(pmin(1,va/25)*100)],lwd=0.72,linejoin="mitre"))
 grid.text(sprintf("%.1f",va),x=unit(c(186.1,200.82),"native"),y=unit(yy+2.53,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.21,fontface=1))
}
grid.rect(178.74,72.46,width=29.44,height=5.06,just=c("left","bottom"),default.units="native",gp=gpar(col=ink,fill=NA,lwd=.87,linejoin="mitre"))
grid.rect(178.74,72.46,width=29.44,height=35.42,just=c("left","bottom"),default.units="native",gp=gpar(col=ink,fill=NA,lwd=.76,linejoin="mitre"))
grid.text(paste0("Share of all ",L0," UMIs (%)"),x=unit(184.05,"native"),y=unit(112.22,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.13,fontface=1))
grid.text("I",x=unit(1.48,"native"),y=unit(117.1+0.5,"native"),just=c("left","top"),rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=18,fontface=1))
grid.text("Predicted F3 targets",x=unit(28.77,"native"),y=unit(117.1+3.9,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=9.2,fontface=1))
up0<-fread("tables/02_M4上游165种配体及贡献排名.csv")
up0<-up0[source=="fig3NMPR"&L%in%b$path$L][order(order_id)]
grid.text(c("Ligand","Receptor","ADAM12",L0),x=unit(c(7.65,20.63,34.81,45.93),"native"),y=unit(127.57,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=6.60,fontface=1))
hb<-colorRampPalette(c("#F9EAB8",orange))(101)
for(i in seq_len(nrow(up0))){
 yl<-131.33+(i-1)*10.96
 grid.text(up0$L[i],x=unit(7.4,"native"),y=unit(yl+5.48,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.16,fontface=1))
 recs<-strsplit(b$path[L==up0$L[i],R][1],"+",fixed=TRUE)[[1]]
 grid.text(paste(recs,collapse="\n"),x=unit(20.58,"native"),y=unit(yl+5.48,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=6.71,fontface=1))
 for(j in 1:2){
  val<-b$path[L==up0$L[i]&gene==c("ADAM12",L0)[j],rank]
  xl<-27.94+11.58*(j-1)
  grid.rect(xl,yl,width=11.58,height=10.96,just=c("left","bottom"),default.units="native",gp=gpar(col=ink,fill=if(length(val))hb[101-val] else "white",lwd=.52,linejoin="mitre"))
  grid.text(if(length(val))val else "–",x=unit(xl+5.79,"native"),y=unit(yl+5.48,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=8.4,fontface=1))
 }
}
grid.text("Target rank in F3 (top 100)",x=unit(26.1,"native"),y=unit(167.03,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.21,fontface=1))
grid.text("Ligand–receptor predictions",x=unit(26.1,"native"),y=unit(170.98,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.21,fontface=1))
z<-b$pf[contrast=="both"]

px0<-51.88;py0<-117.1;pw<-51.5
lowval<-z$lo;hival<-z$hi;pval<-b$pfstat[contrast=="both",p]
stopifnot(all(is.finite(lowval+hival)),min(lowval,hival)>=1.5-.00001,max(lowval,hival)<=4+.00001)
grid.text("J",x=unit(px0,"native"),y=unit(py0+0.5,"native"),just=c("left","top"),rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=18,fontface=1))
grid.text(paste0(L0," by TGFBR1/2"),x=unit(px0+pw*.55+1,"native"),y=unit(py0+3.9,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=9.2,fontface=1))
grid.text(paste0("n = ",length(lowval),"    ",if(pval<.001)"P < 0.001" else sprintf("P = %.3f",pval)),x=unit(px0+pw/2+1,"native"),y=unit(py0+10.46,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.56,fontface=1))
xb<-px0+10.75;we<-pw-12.55
grid.rect(xb,py0+13.8,width=we,height=32.64,just=c("left","bottom"),default.units="native",gp=gpar(col=ink,fill=NA,lwd=.76,linejoin="mitre"))
at<-seq(1.5,4,.5);yt<-py0+44.7-(at-1.5)*29.36/(4-1.5)
grid.segments(xb-.8,yt,xb,yt,default.units="native",gp=gpar(col="#000000",lwd=0.72,lty=1,lineend="butt"))
grid.text(at,x=unit(xb-1.28,"native"),y=unit(yt,"native"),just="right",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.21,fontface=1))
grid.text("F3 mean log1p CP10k",x=unit(px0+2.03,"native"),y=unit(py0+30.05,"native"),just="centre",rot=90,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.58,fontface=1))
xt1<-xb+.215*we;xt2<-xb+.785*we
jx<-runif(length(lowval),-2.17,2.17)
yl<-py0+44.7-(lowval-1.5)*29.36/(4-1.5)
yh<-py0+44.7-(hival-1.5)*29.36/(4-1.5)
grid.segments(xt1+jx,yl,xt2+jx,yh,default.units="native",gp=gpar(col=adjustcolor(purple,.48),lwd=.63,lty=1,lineend="butt"))
grid.circle(xt1+jx,yl,r=unit(.778,"mm"),default.units="native",gp=gpar(col=ink,fill=cyan,lwd=.4))
grid.circle(xt2+jx,yh,r=unit(.778,"mm"),default.units="native",gp=gpar(col=ink,fill=purple,lwd=.4))
xt<-c(xt1,xt2)
center<-c(median(lowval),median(hival))
yc<-py0+44.7-(center-1.5)*29.36/(4-1.5)
grid.segments(xt-3.8,yc,xt+3.8,yc,default.units="native",gp=gpar(col=ink,lwd=1.6,lty=1,lineend="butt"))
grid.text(c("0–1","Both"),x=unit(xt,"native"),y=unit(py0+49.65,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.48,fontface=1))
grid.text(sprintf("%.2f",center),x=unit(xt,"native"),y=unit(py0+53.79,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.48,fontface=1))
z<-b$pf[contrast=="pos"]

px0<-104.21;py0<-117.1;pw<-51.5
lowval<-z$lo;hival<-z$hi;pval<-b$pfstat[contrast=="pos",p]
stopifnot(all(is.finite(lowval+hival)),min(lowval,hival)>=0-.00001,max(lowval,hival)<=4+.00001)
grid.text("K",x=unit(px0,"native"),y=unit(py0+0.5,"native"),just=c("left","top"),rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=18,fontface=1))
grid.text(paste0(L0," by ADAM12"),x=unit(px0+pw*.55+1,"native"),y=unit(py0+3.9,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=9.2,fontface=1))
grid.text(paste0("n = ",length(lowval),"    ",if(pval<.001)"P < 0.001" else sprintf("P = %.3f",pval)),x=unit(px0+pw/2+1,"native"),y=unit(py0+10.46,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.56,fontface=1))
xb<-px0+10.75;we<-pw-12.55
grid.rect(xb,py0+13.8,width=we,height=32.64,just=c("left","bottom"),default.units="native",gp=gpar(col=ink,fill=NA,lwd=.76,linejoin="mitre"))
at<-0:4;yt<-py0+44.7-(at-0)*29.36/(4-0)
grid.segments(xb-.8,yt,xb,yt,default.units="native",gp=gpar(col="#000000",lwd=0.72,lty=1,lineend="butt"))
grid.text(at,x=unit(xb-1.28,"native"),y=unit(yt,"native"),just="right",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.21,fontface=1))
grid.text("F3 mean log1p CP10k",x=unit(px0+2.03,"native"),y=unit(py0+30.05,"native"),just="centre",rot=90,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.58,fontface=1))
xt1<-xb+.215*we;xt2<-xb+.785*we
jx<-runif(length(lowval),-2.17,2.17)
yl<-py0+44.7-(lowval-0)*29.36/(4-0)
yh<-py0+44.7-(hival-0)*29.36/(4-0)
grid.segments(xt1+jx,yl,xt2+jx,yh,default.units="native",gp=gpar(col=adjustcolor(red,.48),lwd=.63,lty=1,lineend="butt"))
grid.circle(xt1+jx,yl,r=unit(.778,"mm"),default.units="native",gp=gpar(col=ink,fill=cyan,lwd=.4))
grid.circle(xt2+jx,yh,r=unit(.778,"mm"),default.units="native",gp=gpar(col=ink,fill=red,lwd=.4))
xt<-c(xt1,xt2)
center<-c(median(lowval),median(hival))
yc<-py0+44.7-(center-0)*29.36/(4-0)
grid.segments(xt-3.8,yc,xt+3.8,yc,default.units="native",gp=gpar(col=ink,lwd=1.6,lty=1,lineend="butt"))
grid.text(c("A− F3","A+ F3"),x=unit(xt,"native"),y=unit(py0+49.65,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.48,fontface=1))
grid.text(sprintf("%.2f",center),x=unit(xt,"native"),y=unit(py0+53.79,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.48,fontface=1))
grid.text("L",x=unit(156.64,"native"),y=unit(117.1+0.5,"native"),just=c("left","top"),rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=18,fontface=1))
grid.text("Links across 13 cases",x=unit(185.48,"native"),y=unit(117.1+3.9,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=9.22,fontface=1))
z<-rbind(b$link[x=="M4"&y=="APLig"],b$link[x=="frac"&y=="APLig"],b$link[x=="M4"&y=="T1"],b$link[x=="frac"&y=="T1"],b$link[x=="APLig"&y=="T1"])
grid.text(c("Trait 1","Trait 2","ρ","P"),x=unit(c(164.12,178.79,191.66,202.78),"native"),y=unit(127.57,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.41,fontface=1))
yy<-131.33+(0:4)*6.576
grid.rect(157.49,131.33,width=50.46,height=32.88,just=c("left","bottom"),default.units="native",gp=gpar(col=ink,fill=NA,lwd=.76,linejoin="mitre"))
grid.rect(186.72,yy,width=9.86,height=6.576,just=c("left","bottom"),default.units="native",gp=gpar(col=NA,fill=pal[201+round(150*z$rho)],lwd=0.72,linejoin="mitre"))
grid.text(c("M4","A+ F3","M4","A+ F3",L0),x=unit(164.39,"native"),y=unit(yy+3.29,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.37,fontface=1))
grid.text(c(L0,L0,"T1 CP","T1 CP","T1 CP"),x=unit(178.83,"native"),y=unit(yy+3.29,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.37,fontface=1))
grid.text(sprintf("%.2f",z$rho),x=unit(191.65,"native"),y=unit(yy+3.29,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.39,fontface=1))
grid.text(sprintf("%.3f",z$p),x=unit(202.26,"native"),y=unit(yy+3.29,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.39,fontface=1))
grid.segments(157.49,144.48,207.95,144.48,default.units="native",gp=gpar(col=ink,lwd=.67,lty=1,lineend="butt"))
grid.text(paste0(L0," expression in A+ F3"),x=unit(182.86,"native"),y=unit(167.02,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.28,fontface=1))
grid.text("T1 CP = T1 cells with ≥2 CP (%)",x=unit(182.86,"native"),y=unit(170.96,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.14,fontface=1))
grid.text("M",x=unit(1.39,"native"),y=unit(175.34+0.5,"native"),just=c("left","top"),rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=18,fontface=1))
grid.text(paste0(L0," receptor screen"),x=unit(30.7,"native"),y=unit(175.34+3.9,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=9.16,fontface=1))
z<-k$cand[order(-dr)]
grid.text(c("≥2 CP (pp)","NMPR (pp)"),x=unit(c(23.75,44.6),"native"),y=unit(185.62,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.23,fontface=1))
grid.text(c("Gene","Δ","P","Δ","P"),x=unit(c(8.12,18.59,28.97,39.16,49.54),"native"),y=unit(189.63,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.21,fontface=1))
for(i in 1:5){
 yy<-192.15+(i-1)*6.14
 grid.text(z$R[i],x=unit(13.7,"native"),y=unit(yy+3.07,"native"),just="right",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.05,fontface=1))
 va<-c(z$dr[i],z$dgroup[i]);vp<-c(z$pr[i],z$pg[i])
 grid.rect(c(14.34,34.88),yy,width=9.61,height=6.14,just=c("left","bottom"),default.units="native",gp=gpar(col=NA,fill=pal[201+round(152*pmax(-1,pmin(1,va/6)))],lwd=0.72,linejoin="mitre"))
 grid.text(sub("^-","−",sprintf("%+.1f",va)),x=unit(c(19.13,39.69),"native"),y=unit(yy+3.07,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.23,fontface=1))
 grid.text(ifelse(vp<.001,"<0.001",sprintf("%.3f",vp)),x=unit(c(29.07,49.89),"native"),y=unit(yy+3.07,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=6.88,fontface=1))
 if(z$R[i]==R0){
  grid.rect(1.8,yy,width=53.64,height=6.14,just=c("left","bottom"),default.units="native",gp=gpar(col=ink,fill=NA,lwd=.82,linejoin="mitre"))
 }
}
grid.text("Receptor+ vs − T1",x=unit(28.66,"native"),y=unit(226.25,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.28,fontface=1))
grid.text("NMPR vs MPR+",x=unit(28.66,"native"),y=unit(230.09,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.28,fontface=1))
px<-56.88
a1<-rc$tp[R==R0]
z<-k$lead
grid.text("N",x=unit(px,"native"),y=unit(175.34+0.5,"native"),just=c("left","top"),rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=18,fontface=1))
grid.text(paste0(R0," in T1"),x=unit(px+22.39,"native"),y=unit(175.34+3.9,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=9.28,fontface=1))
grid.text(sprintf("n = 23 / 41    P = %.3f",z$pg),x=unit(px+19.8,"native"),y=unit(185.8,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.22,fontface=1))
xt<-px+c(16.77,31.28)
xb<-px+10
grid.rect(xb,189.14,width=27.92,height=32.64,just=c("left","bottom"),default.units="native",gp=gpar(col=ink,fill=NA,lwd=.76,linejoin="mitre"))
at<-c(0,20,40,60,70)
grid.segments(xb-.8,220.04-at*.41943,xb,220.04-at*.41943,default.units="native",gp=gpar(col="#000000",lwd=0.72,lty=1,lineend="butt"))
grid.text(at,x=unit(xb-1.28,"native"),y=unit(220.04-at*.41943,"native"),just="right",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.23,fontface=1))
grid.text("Detection (%)",x=unit(px+1.43,"native"),y=unit(205.39,"native"),just="centre",rot=90,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.54,fontface=1))
for(j in 1:2){
 vals<-a1[group==c("MPR+","NMPR")[j],freq]
 stopifnot(length(vals)==c(23,41)[j],max(vals)<70)
 xx<-xt[j]
 cc<-c(blue,orange)[j]
 st4<-220.04-.41943*boxplot.stats(vals)$stats
 grid.segments(xx,st4[1],xx,st4[5],default.units="native",gp=gpar(col=ink,lwd=.72,lty=1,lineend="butt"))
 grid.segments(xx-1.97,st4[c(1,5)],xx+1.97,st4[c(1,5)],default.units="native",gp=gpar(col=ink,lwd=.72,lty=1,lineend="butt"))
 grid.rect(xx-4.12,st4[4],width=8.24,height=st4[2]-st4[4],just=c("left","bottom"),default.units="native",gp=gpar(col=ink,fill=adjustcolor(cc,.24),lwd=.73,linejoin="mitre"))
 grid.circle(xx+runif(length(vals),-3.49,3.49),220.04-.41943*vals,r=unit(.78,"mm"),default.units="native",gp=gpar(col=ink,fill=adjustcolor(cc,.86),lwd=.39))
 grid.segments(xx-4.12,st4[3],xx+4.12,st4[3],default.units="native",gp=gpar(col=ink,lwd=1.47,lty=1,lineend="butt"))
}
grid.text(c("MPR+","NMPR"),x=unit(xt,"native"),y=unit(224.99,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.48,fontface=1))
grid.text(sprintf("%.1f%%",c(z$mr,z$mn)),x=unit(xt,"native"),y=unit(229.13,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.48,fontface=1))
z<-rc$tp[R==R0&group=="NMPR"&eligible==TRUE]

px0<-95.9;py0<-175.34;pw<-42.7
lowval<-z$low;hival<-z$high;pval<-k$lead$pr
stopifnot(all(is.finite(lowval+hival)),min(lowval,hival)>=0-.00001,max(lowval,hival)<=70+.00001)
grid.text("O",x=unit(px0,"native"),y=unit(py0+0.5,"native"),just=c("left","top"),rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=18,fontface=1))
grid.text("T1 checkpoints",x=unit(px0+pw*.55+1,"native"),y=unit(py0+3.9,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=9.17,fontface=1))
grid.text(paste0("n = ",length(lowval),"    ",if(pval<.001)"P < 0.001" else sprintf("P = %.3f",pval)),x=unit(px0+pw/2+1,"native"),y=unit(py0+10.46,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.56,fontface=1))
xb<-px0+10.75;we<-pw-12.55
grid.rect(xb,py0+13.8,width=we,height=32.64,just=c("left","bottom"),default.units="native",gp=gpar(col=ink,fill=NA,lwd=.76,linejoin="mitre"))
at<-c(0,20,40,60,70);yt<-py0+44.7-(at-0)*29.36/(70-0)
grid.segments(xb-.8,yt,xb,yt,default.units="native",gp=gpar(col="#000000",lwd=0.72,lty=1,lineend="butt"))
grid.text(at,x=unit(xb-1.28,"native"),y=unit(yt,"native"),just="right",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.21,fontface=1))
grid.text("≥2 checkpoints (%)",x=unit(px0+2.03,"native"),y=unit(py0+30.05,"native"),just="centre",rot=90,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.58,fontface=1))
xt1<-xb+.215*we;xt2<-xb+.785*we
jx<-runif(length(lowval),-2.17,2.17)
yl<-py0+44.7-(lowval-0)*29.36/(70-0)
yh<-py0+44.7-(hival-0)*29.36/(70-0)
grid.segments(xt1+jx,yl,xt2+jx,yh,default.units="native",gp=gpar(col=adjustcolor(red,.48),lwd=.63,lty=1,lineend="butt"))
grid.circle(xt1+jx,yl,r=unit(.778,"mm"),default.units="native",gp=gpar(col=ink,fill=cyan,lwd=.4))
grid.circle(xt2+jx,yh,r=unit(.778,"mm"),default.units="native",gp=gpar(col=ink,fill=red,lwd=.4))
xt<-c(xt1,xt2)
center<-c(median(lowval),median(hival))
yc<-py0+44.7-(center-0)*29.36/(70-0)
grid.segments(xt-3.8,yc,xt+3.8,yc,default.units="native",gp=gpar(col=ink,lwd=1.6,lty=1,lineend="butt"))
grid.text(c("ITGB1−","ITGB1+"),x=unit(xt,"native"),y=unit(py0+49.65,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.48,fontface=1))
grid.text(sprintf("%.1f%%",center),x=unit(xt,"native"),y=unit(py0+53.79,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.48,fontface=1))
grid.text("P",x=unit(139.68,"native"),y=unit(175.34+0.5,"native"),just=c("left","top"),rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=18,fontface=1))
grid.text(paste0("Predicted ",L0," targets in T1"),x=unit(177.36,"native"),y=unit(175.34+3.9,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=9.1,fontface=1))
grid.text(paste0(R0,"+ vs ",R0,"−  ·  41 NMPR cases"),x=unit(173.91,"native"),y=unit(185.8,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.28,fontface=1))
sg<-b$targets$gene
xx<-dcast(b$states[group=="NMPR"&eligible==TRUE&gene%in%sg],gene~pid,value.var="diff")
hm<-as.matrix(xx[match(sg,gene),-1])
stopifnot(ncol(hm)==41,length(sg)==nrow(hm))
ht<-32.64/nrow(hm);wd<-51.84/ncol(hm)
for(i in seq_along(sg)){
 yy<-189.14+(i-1)*ht
 grid.text(sg[i],x=unit(155.16,"native"),y=unit(yy+ht*.5,"native"),just="right",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=6.83,fontface=1))
 grid.rect(156.16+(0:40)*wd,yy,width=wd,height=ht,just=c("left","bottom"),default.units="native",gp=gpar(col=NA,fill=pal[201+round(200*pmax(-1,pmin(1,hm[i,]/15)))],lwd=0.72,linejoin="mitre"))
}
grid.rect(156.16,189.14,width=51.84,height=32.64,just=c("left","bottom"),default.units="native",gp=gpar(col=ink,fill=NA,lwd=.77,linejoin="mitre"))
grid.text("Δ detection (pp)",x=unit(141.16,"native"),y=unit(226.52,"native"),just="left",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.24,fontface=1))
grid.raster(as.raster(matrix(pal,nrow=1)),x=188.15,y=224.79,width=33.18,height=2.34,default.units="native")
grid.text(c("−15","0","+15"),x=unit(c(171.56,188.15,204.74),"native"),y=unit(228.91,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.09,fontface=1))
stp<-colorRampPalette(c("#FAF5DB",yellow,orange,red,violet))(301)
for(j in 1:4){
 id<-spa$g$pid[j];px<-1.1+(j-1)*36.66
 z<-spa$a[pid==id&valid==TRUE]
 grid.text(LETTERS[16+j],x=unit(px,"native"),y=unit(233.61+0.5,"native"),just=c("left","top"),rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=18,fontface=1))
 grid.text(id,x=unit(px+19.81,"native"),y=unit(233.61+3.9,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=9.74,fontface=1))
 grid.text(paste0(z$pathology[1],"  ·  ",z$RECIST[1]),x=unit(px+18.22,"native"),y=unit(243.28,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.61,fontface=1))
 mag<-34.37/max(diff(range(z$x)),diff(range(z$y)))
 xx<-px+18.4+(z$x-mean(range(z$x)))*mag
 yy<-263.34+(z$y-mean(range(z$y)))*mag
 cc<-stp[1+round(300*pmax(0,pmin(1,z$ligNb/2.7)))]
 grid.circle(xx,yy,r=unit(.248,"mm"),default.units="native",gp=gpar(col=NA,fill=cc,lwd=0.45))
}
if(!bd$panel%in%LETTERS[17:20]){
grid.text(paste0("Neighbouring ",L0,"  ·  mean log1p CP10k"),x=unit(2.29,"native"),y=unit(285.41,"native"),just="left",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.46,fontface=1))
grid.raster(as.raster(matrix(stp,nrow=1)),x=101.18,y=283.77,width=84.43,height=2.3,default.units="native")
grid.text(c("0","0.9","1.8","2.7"),x=unit(c(58.965,87.108,115.252,143.395),"native"),y=unit(287.25,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.11,fontface=1))
}else{
 xc<-(bd$x0+bd$x1)/2
 grid.text(paste0(L0,"  ·  log1p CP10k"),x=unit(xc,"native"),y=unit(284,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.06,fontface=1))
 grid.raster(as.raster(matrix(stp,nrow=1)),x=xc,y=287.24,width=30.33,height=2.19,default.units="native")
 grid.text(c("0","0.9","1.8","2.7"),x=unit(xc+c(-15,-5,5,15),"native"),y=unit(291.72,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.06,fontface=1))
}
grid.text("U",x=unit(148.31,"native"),y=unit(233.61+0.5,"native"),just=c("left","top"),rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=18,fontface=1))
grid.text("Spatial contrasts",x=unit(181.69,"native"),y=unit(233.61+3.9,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=9.37,fontface=1))
grid.text(c("Double+","High vs low VCAN"),x=unit(c(168.48,191.89),"native"),y=unit(243.47,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.03,fontface=1))
grid.segments(161.08,245.5,175.93,245.5,default.units="native",gp=gpar(col=ink,lwd=.56,lty=1,lineend="butt"))
grid.segments(176.78,245.5,208.22,245.5,default.units="native",gp=gpar(col=ink,lwd=.56,lty=1,lineend="butt"))
grid.text(c(L0,R0,"≥2 CP (pp)"),x=unit(c(168.48,184.58,200.45),"native"),y=unit(248.16,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.25,fontface=1))
hm<-cbind(spa$aa[match(spa$g$pid,pid),diff],spa$qs[variable=="rec"][match(spa$g$pid,pid),diff],100*spa$qs[variable=="multi"][match(spa$g$pid,pid),diff])
rownames(hm)<-spa$g$pid;colnames(hm)<-c("ligand","receptor","multi_pp")
fwrite(as.data.table(hm,keep.rownames="pid"),"tables/U_逐切片邻域比较.csv")
for(i in 1:4){
 yy<-250.66+(i-1)*7.16
 grid.text(rownames(hm)[i],x=unit(159.36,"native"),y=unit(yy+3.58,"native"),just="right",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.49,fontface=1))
 va<-hm[i,]
 grid.rect(160.54+15.9*(0:2),yy,width=15.9,height=7.16,just=c("left","bottom"),default.units="native",gp=gpar(col=NA,fill=pal[201+round(151*pmax(-1,pmin(1,va/c(.30,.30,12))))],lwd=0.72,linejoin="mitre"))
 grid.text(sub("^-","−",c(sprintf("%+.3f",va[1:2]),sprintf("%+.1f",va[3]))),x=unit(168.49+15.9*(0:2),"native"),y=unit(yy+3.58,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.34,fontface=1))
}
grid.rect(160.54,250.66,width=47.7,height=28.64,just=c("left","bottom"),default.units="native",gp=gpar(col=ink,fill=NA,lwd=.74,linejoin="mitre"))
grid.segments(176.44,250.66,176.44,279.3,default.units="native",gp=gpar(col=ink,lwd=.64,lty=1,lineend="butt"))
grid.text("Double+ = ADAM12 and COL11A1",x=unit(178.54,"native"),y=unit(282.88,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.06,fontface=1))
grid.text("High vs low at CD8 / T-marked spots",x=unit(178.54,"native"),y=unit(287.09,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.06,fontface=1))
if(bd$panel==""){
grid.segments(1.87,289.66,208.09,289.66,default.units="native",gp=gpar(col=ink,lwd=.63,lty=1,lineend="butt"))
grid.text("M4 = ISG15+ mast cells     ·     A+ F3 = ADAM12+ F3 fibroblasts     ·     T1 = GZMB+ CD8+ T cells     ·     MPR+ includes pCR",x=unit(105,"native"),y=unit(291.91,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.12,fontface=1))
grid.text("CP = checkpoints (PDCD1, TIGIT, LAG3, HAVCR2)     ·     pp = percentage points     ·     P values are nominal",x=unit(105,"native"),y=unit(295.33,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.12,fontface=1))
}
popViewport()
invisible(dev.off())
}
invisible(file.copy(list.files('tables',full.names=TRUE),file.path(out,'tables'),overwrite=TRUE))
capture.output(list(R=R.version.string, packages=loadedNamespaces()),sapply(c("Matrix","limma","data.table","CellChat","nichenetr"),packageVersion),file="checks/绘图环境.txt")
}
