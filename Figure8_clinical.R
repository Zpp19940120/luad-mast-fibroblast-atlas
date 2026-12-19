if (!nzchar(Sys.getenv("LUAD_ROOT"))) stop("Set LUAD_ROOT or use pipeline.py")
root<-Sys.getenv("F8D_HOME",file.path(Sys.getenv("LUAD_ROOT"),"analysis/Figure8/bulk"))
dir.create(root, recursive=TRUE, showWarnings=FALSE)
invisible(setwd(root))
library(data.table);library(survival)
setDTthreads(4);set.seed(20261230);options(width=160)
for(nm in c("tables","checks","cache"))dir.create(nm,showWarnings=FALSE)
geo<-file.path(Sys.getenv("LUAD_ROOT"),"inputs/survival")
cli<-file.path(Sys.getenv("LUAD_ROOT"),"inputs/clinical")
im<-file.path(Sys.getenv("LUAD_ROOT"),"inputs/immunotherapy")
im2<-file.path(Sys.getenv("LUAD_ROOT"),"inputs/clinical_extra")
resp<-file.path(Sys.getenv("LUAD_ROOT"),"inputs/response")
f5<-file.path(dirname(dirname(root)),"Figure5/spatial/tables")
co<-c("TCGA","GSE13213","GSE26939","GSE29016","GSE30219","GSE31210","GSE42127","GSE68465")
ecm<-names(fread(file.path(f5,"A_阳性F3按患者汇总.csv"),nrows=0))[2:7]
stopifnot(identical(ecm,c("FN1","COL6A3","COL3A1","VCAN","COL5A1","COL5A2")))
cd<-c("CD8A","CD8B","CD3D","CD3E","TRAC")
cp<-c("PDCD1","TIGIT","LAG3","HAVCR2")
gn<-unique(c(ecm,"ADAM12","COL11A1","ITGB1",cd,cp,"TOX","CXCL13","ISG15","TPSAB1","GZMB","TCF7","CD274"))

base8<-dirname(root);pre<-dirname(base8)
atlas<-file.path(pre,"Figure1/reconstruction")
f2<-file.path(pre,"Figure2")
f4<-file.path(pre,"Figure4/receptor")
f6<-file.path(pre,"Figure6")
f7<-file.path(pre,"Figure7/ligands")
mode<-Sys.getenv("F8D_STAGE","all")
dir.create("补充文件",showWarnings=FALSE)
cli8<-c(co,"OAK","POPLAR","SU2C")

out<-Sys.getenv("F8D_OUT",file.path(root,"checks/确认交付/Figure8"))
for(pd in c("","单图","补充文件","补充文件/单图","scripts","tables"))dir.create(file.path(out,pd),recursive=TRUE,showWarnings=FALSE)
if(mode%in%c("all","agg")){
 library(Matrix)
 anno<-fread(file.path(atlas,"tables/TSNE及逐细胞注释.csv.gz"),select=c("pid","cell","type"))
 pat<-fread(file.path(atlas,"tables/样本来源及病理分组.csv"))
 mt<-fread(file.path(f2,"tables/Mast_tSNE及亚群.csv.gz"))
 ft<-fread(file.path(f2,"tables/Fib_tSNE及亚群.csv.gz"))
 tt<-fread(file.path(f2,"tables/T_tSNE及亚群.csv.gz"))
 f<-fread(file.path(f4,"tables/成纤维逐细胞数据.csv.gz"))
 anno[,ct:=type]
 anno[type=="Mast cells",ct:="Mrest"]
 anno[mt[state=="ISG15"],on="cell",ct:="M4"]
 anno[type=="Fibroblasts",ct:="Frest"]
 anno[f,on="cell",ct:=ifelse(i.pos==1,"Fpos","Fneg")]
 anno[tt[state%in%c("CD8 GZMB","CD8 GZMK")],on="cell",ct:="CD8"]
 anno[tt[state=="MX1"],on="cell",ct:="T_IFN"]
 stopifnot(nrow(anno)==516962,nrow(pat)==66,anno[ct=="M4",.N]==228,anno[ct%in%c("Fpos","Fneg"),.N]==5275)
 print(anno[,.N,ct])
 agg<-meta<-det<-list()
 for(ix in seq_len(nrow(pat))){
   id<-pat$pid[ix]
   fn<-file.path(if(as.integer(sub("P","",id))<=20)file.path(atlas,"cache") else file.path(Sys.getenv("LUAD_ROOT"),"analysis/shared"),paste0(id,".rds"))
   obj<-readRDS(fn)
   a<-anno[pid==id]
   x<-obj$x[,a$cell,drop=FALSE]
   stopifnot(identical(colnames(x),a$cell),!anyDuplicated(rownames(x)))
   ct<-factor(a$ct)
   it<-sparse.model.matrix(~ct-1)
   cc<-x%*%it
   hh<-(x>0)%*%it
   colnames(cc)<-colnames(hh)<-paste(id,levels(ct),sep="_")
   agg[[ix]]<-cc;det[[ix]]<-hh
   meta[[ix]]<-data.table(pid=id,ct=levels(ct),code=colnames(cc),n=as.numeric(table(ct)),lib=as.numeric(colSums(cc)))
   if(ix%%10==0)cat(ix,"donors\n")
 }
 m<-rbindlist(meta);m[pat,on="pid",":="(study=i.study,group=i.group)]
 genes<-sort(unique(unlist(lapply(agg,rownames))))
 cnt<-matrix(0L,length(genes),nrow(m),dimnames=list(genes,m$code));hit<-cnt
 for(ix in seq_along(agg)){
   cc<-agg[[ix]]
   cnt[rownames(cc),colnames(cc)]<-as.integer(as.matrix(cc))
   hit[rownames(cc),colnames(cc)]<-as.integer(as.matrix(det[[ix]]))
 }
 stopifnot(all(colSums(cnt)==m$lib))
 fwrite(m,"tables/01_细胞分型及原始分母.csv",bom=TRUE)
 saveRDS(list(m=m,cnt=cnt,hit=hit,pat=pat),file="cache/分类计数.rds",compress=FALSE)
 cat("PASS",nrow(m),length(genes),"genes\n")
 rm(agg,det,hit,cnt,obj,x);gc()
}
if(mode%in%c("all","check","cv")){
 sc<-readRDS("cache/分类计数.rds")
 m<-sc$m;pat<-sc$pat
 df8<-c(file.path(geo,paste0(co,".csv")),file.path(im2,paste0("survival_",c("OAK","POPLAR","SU2C"),".csv")))
 head8<-lapply(df8,function(fn)names(fread(fn,nrows=1)))
 shared<-Reduce(intersect,head8)
 saveRDS(list(files=df8,header=head8,common=shared),"cache/跨平台基因.rds")
 g<-intersect(rownames(sc$cnt),shared)
 g<-g[!grepl("^MT-|^RP[SL][0-9]|^RPS[A-Z]|^MALAT1$|^HB[AB]",g)]
 ct<-sort(unique(m$ct))
 mm<-factor(m$ct,levels=ct)
 ctN<-table(mm)
 counts<-sc$cnt[g,];hits<-sc$hit[g,]
 C<-t(rowsum(t(counts),mm));H<-t(rowsum(t(hits),mm))
 N<-as.numeric(rowsum(m$n,mm));L<-as.numeric(rowsum(m$lib,mm))
 stopifnot(identical(colnames(C),ct))
 tax<-c("M4","Mrest","Fpos","Fneg","Frest","CD8","T_IFN")
 pred<-list();markers<-list();source8<-list()
 splits<-c(pat$pid,unique(pat$study),"Full")
 for(sp in splits){
  valid<-which(m$pid==sp|m$study==sp)
  a<-C;b<-H;ntr<-N;ltr<-L
  if(length(valid)>0){
   fac<-droplevels(mm[valid]);ind<-match(levels(fac),ct)
   a[,ind]<-C[,ind]-t(rowsum(t(counts[,valid,drop=FALSE]),fac))
   b[,ind]<-H[,ind]-t(rowsum(t(hits[,valid,drop=FALSE]),fac))
   ntr[ind]<-N[ind]-as.numeric(rowsum(m$n[valid],fac))
   ltr[ind]<-L[ind]-as.numeric(rowsum(m$lib[valid],fac))
  }
  stopifnot(all(ntr>0),all(ltr>0))
  meanLib<-ltr/ntr
  cpm<-sweep(a,2,ltr,"/")*1e6
  freq<-sweep(b,2,ntr,"/")
  peak<-do.call(pmax,as.data.frame(cpm))
  med<-rowMeans(cpm)
  total<-rowSums(a)
  mk<-list()
  for(j in seq_along(ct)){
   alt<-do.call(pmax,as.data.frame(cpm[,-j]))
   rat<-log2((cpm[,j]+5)/(alt+5))
   score<-rat+.4*log2((cpm[,j]+5)/(med+5))+.5*log2(freq[,j]+.01)
   ok<-which(freq[,j]>=.075 & a[,j]>=12 & cpm[,j]>med*1.25)
   jj<-head(ok[order(-score[ok],g[ok])],30)
   mk[[j]]<-data.table(fold=sp,celltype=ct[j],gene=g[jj],score=score[jj],rank=seq_along(jj),source=a[jj,j]/total[jj],specific=rat[jj])
   if(sp=="Full" & ct[j]%in%tax){
    source8[[ct[j]]]<-data.table(gene=g,celltype=ct[j],umi=a[,j],total=total,freq=freq[,j],ratio=rat,source=a[,j]/pmax(1,total),score=score,used=g%in%g[jj])
   }
  }
  mk<-rbindlist(mk)
  markers[[sp]]<-mk
  if(sp=="Full")next
  sel<-match(unique(mk$gene),g)
  w<-pmax(peak[sel],50)
  ref<-cpm[sel,]/w
  for(id8 in unique(m$pid[valid])){
   use<-which(m$pid==id8)
   truth<-setNames(rep(0,length(ct)),ct)
   truth[m$ct[use]]<-m$n[use]
   for(trial in c("Observed","NoM4","NoFpos","NoMast")){
    skip<-switch(trial,Observed=character(),NoM4="M4",NoFpos="Fpos",NoMast=c("M4","Mrest"))
    v<-use[!m$ct[use]%in%skip]
    y<-rowSums(counts[sel,v,drop=FALSE])*1e6/sum(m$lib[v])
    q<-nnls::nnls(ref,y/w)
    stopifnot(q$mode==1)
    hat<-q$x/meanLib
    hat<-setNames(100*hat/sum(hat),ct)
    truth2<-truth;truth2[skip]<-0;truth2<-100*truth2/sum(truth2)
    for(z in c("Mast","M4","F3","Fpos","CD8","T_IFN","M4share","Fshare")){
     ix<-switch(z,Mast=c("Mrest","M4"),F3=c("Fpos","Fneg"),M4share="M4",Fshare="Fpos",z)
     den<-switch(z,M4share=c("Mrest","M4"),Fshare=c("Fpos","Fneg"),ct)
     okDen<-sum(truth[den])>=20
     val<-100*sum(truth2[ix])/sum(truth2[den])
     fit<-100*sum(hat[ix])/sum(hat[den])
     if(!is.finite(fit))fit<-0
     if(!okDen||!is.finite(val))next
     pred[[length(pred)+1L]]<-data.table(pid=id8,split=if(sp==id8)"Patient" else "Study",fold=sp,trial=trial,target=z,actual=val,fit=fit,coef0=sum(hat[den])<1e-10)
    }
   }
  }
 }
 pred<-rbindlist(pred)
 pred[pat,on="pid",":="(study=i.study,group=i.group)]
 mkall<-rbindlist(markers)
 src<-rbindlist(source8)
 fwrite(pred,"tables/02_反卷积逐例实测与预测.csv",bom=TRUE)
 fwrite(mkall,"tables/02_各折参考基因及来源.csv.gz",bom=TRUE)
 fwrite(src,"tables/02_参考候选全基因得分.csv.gz",bom=TRUE)
 met<-pred[trial=="Observed",{
   hi<-actual>median(actual)
   np<-sum(hi);nn<-.N-np
   r1<-suppressWarnings(cor.test(actual,fit,method="spearman",exact=FALSE))
   .(n=.N,nPos=sum(actual>0),nDetected=sum(fit>0),rho=as.numeric(r1$estimate),p=r1$p.value,MAE=mean(abs(fit-actual)),RMSE=sqrt(mean((fit-actual)^2)),meanTrue=mean(actual),meanFit=mean(fit),auc=(sum(rank(fit)[hi])-np*(np+1)/2)/(np*nn),nZeroDen=sum(coef0))
 },by=.(split,target)]
 rem<-dcast(pred[target%in%c("M4","Fpos","Mast","F3","CD8")],pid+study+split+target~trial,value.var="fit")
 rem[,ablated:=fcase(target=="M4",NoM4,target=="Fpos",NoFpos,target=="Mast",NoMast,default=NA_real_)]
 gap<-rem[is.finite(ablated),.(orig=mean(Observed),ablation=mean(ablated),drop=100*(1-mean(ablated)/mean(Observed)),above=sum(ablated>median(Observed)),same=sum((Observed>median(Observed))==(ablated>median(Observed)))),by=.(split,target)]
 print(met[,.(split,target,n,rho,MAE,meanTrue,meanFit,auc)],digits=3)
 print(gap,digits=3)
 print(src[celltype%in%c("M4","Fpos","CD8")&freq>=.10 & ratio>0,.(ng=.N,source50=sum(source>=.5),genes=paste(head(gene[order(-source)],7),collapse=" ")),celltype])
 fwrite(met,"tables/02_反卷积准确性.csv",bom=TRUE)
 fwrite(gap,"tables/02_去除目标细胞检验.csv",bom=TRUE)
 fwrite(rem,"tables/02_去除目标逐例估计.csv",bom=TRUE)
 saveRDS(list(pred=pred,met=met,rem=rem,gap=gap,src=src,mk=mkall),"cache/反卷积.rds")
}

if(mode%in%c("all","check","weighted")){
 sc<-readRDS("cache/分类计数.rds")
 m<-sc$m;pat<-sc$pat
 shared<-readRDS("cache/跨平台基因.rds")$common
 g<-intersect(rownames(sc$cnt),shared)
 g<-g[!grepl("^MT-|^RP[SL][0-9]|^RPS[A-Z]|^MALAT1$|^HB[AB]",g)]
 ct<-sort(unique(m$ct))
 mm<-factor(m$ct,levels=ct)
 ctN<-table(mm)
 counts<-sc$cnt[g,];hits<-sc$hit[g,]
 C<-t(rowsum(t(counts),mm));H<-t(rowsum(t(hits),mm))
 N<-as.numeric(rowsum(m$n,mm));L<-as.numeric(rowsum(m$lib,mm))
 stopifnot(identical(colnames(C),ct))
 tax<-c("M4","Mrest","Fpos","Fneg","Frest","CD8","T_IFN")
 pred<-list();markers<-list();source8<-list()
 splits<-c(pat$pid,unique(pat$study),"Full")
 for(sp in splits){
  valid<-which(m$pid==sp|m$study==sp)
  a<-C;b<-H;ntr<-N;ltr<-L
  if(length(valid)>0){
   fac<-droplevels(mm[valid]);ind<-match(levels(fac),ct)
   a[,ind]<-C[,ind]-t(rowsum(t(counts[,valid,drop=FALSE]),fac))
   b[,ind]<-H[,ind]-t(rowsum(t(hits[,valid,drop=FALSE]),fac))
   ntr[ind]<-N[ind]-as.numeric(rowsum(m$n[valid],fac))
   ltr[ind]<-L[ind]-as.numeric(rowsum(m$lib[valid],fac))
  }
  stopifnot(all(ntr>0),all(ltr>0))
  meanLib<-ltr/ntr
  cpm<-sweep(a,2,ltr,"/")*1e6
  freq<-sweep(b,2,ntr,"/")
  peak<-do.call(pmax,as.data.frame(cpm))
  med<-rowMeans(cpm)
  total<-rowSums(a)
  mk<-list()
  for(j in seq_along(ct)){
   alt<-do.call(pmax,as.data.frame(cpm[,-j]))
   rat<-log2((cpm[,j]+5)/(alt+5))
   score<-log2((a[,j]+.1)/(total+1))+.45*rat+.35*log2(freq[,j]+.01)
   ok<-which(freq[,j]>=.075 & a[,j]>=12 & cpm[,j]>med*1.25)
   jj<-head(ok[order(-score[ok],g[ok])],20)
   mk[[j]]<-data.table(fold=sp,celltype=ct[j],gene=g[jj],score=score[jj],rank=seq_along(jj),source=a[jj,j]/total[jj],specific=rat[jj])
   if(sp=="Full" & ct[j]%in%tax){
    source8[[ct[j]]]<-data.table(gene=g,celltype=ct[j],umi=a[,j],total=total,freq=freq[,j],ratio=rat,source=a[,j]/pmax(1,total),score=score,used=g%in%g[jj])
   }
  }
  mk<-rbindlist(mk)
  markers[[sp]]<-mk
  if(sp=="Full")next
  sel<-match(unique(mk$gene),g)
  w<-pmax(1e6*total[sel]/sum(ltr),5)
  ref<-cpm[sel,]/w
  for(id8 in unique(m$pid[valid])){
   use<-which(m$pid==id8)
   truth<-setNames(rep(0,length(ct)),ct)
   truth[m$ct[use]]<-m$n[use]
   for(trial in c("Observed","NoM4","NoFpos","NoMast")){
    skip<-switch(trial,Observed=character(),NoM4="M4",NoFpos="Fpos",NoMast=c("M4","Mrest"))
    v<-use[!m$ct[use]%in%skip]
    y<-rowSums(counts[sel,v,drop=FALSE])*1e6/sum(m$lib[v])
    q<-nnls::nnls(ref,y/w)
    stopifnot(q$mode==1)
    hat<-q$x/meanLib
    hat<-setNames(100*hat/sum(hat),ct)
    truth2<-truth;truth2[skip]<-0;truth2<-100*truth2/sum(truth2)
    for(z in c("Mast","M4","F3","Fpos","CD8","T_IFN","M4share","Fshare")){
     ix<-switch(z,Mast=c("Mrest","M4"),F3=c("Fpos","Fneg"),M4share="M4",Fshare="Fpos",z)
     den<-switch(z,M4share=c("Mrest","M4"),Fshare=c("Fpos","Fneg"),ct)
     okDen<-sum(truth[den])>=20
     val<-100*sum(truth2[ix])/sum(truth2[den])
     fit<-100*sum(hat[ix])/sum(hat[den])
     if(!is.finite(fit))fit<-0
     if(!okDen||!is.finite(val))next
     pred[[length(pred)+1L]]<-data.table(pid=id8,split=if(sp==id8)"Patient" else "Study",fold=sp,trial=trial,target=z,actual=val,fit=fit,coef0=sum(hat[den])<1e-10)
    }
   }
  }
 }
 pred<-rbindlist(pred)
 pred[pat,on="pid",":="(study=i.study,group=i.group)]
 mkall<-rbindlist(markers)
 src<-rbindlist(source8)
 fwrite(pred,"tables/03_反卷积逐例实测与预测.csv",bom=TRUE)
 fwrite(mkall,"tables/03_各折参考基因及来源.csv.gz",bom=TRUE)
 fwrite(src,"tables/03_参考候选全基因得分.csv.gz",bom=TRUE)
 met<-pred[trial=="Observed",{
   hi<-actual>median(actual)
   np<-sum(hi);nn<-.N-np
   r1<-suppressWarnings(cor.test(actual,fit,method="spearman",exact=FALSE))
   .(n=.N,nPos=sum(actual>0),nDetected=sum(fit>0),rho=as.numeric(r1$estimate),p=r1$p.value,MAE=mean(abs(fit-actual)),RMSE=sqrt(mean((fit-actual)^2)),meanTrue=mean(actual),meanFit=mean(fit),auc=(sum(rank(fit)[hi])-np*(np+1)/2)/(np*nn),nZeroDen=sum(coef0))
 },by=.(split,target)]
 rem<-dcast(pred[target%in%c("M4","Fpos","Mast","F3","CD8")],pid+study+split+target~trial,value.var="fit")
 rem[,ablated:=fcase(target=="M4",NoM4,target=="Fpos",NoFpos,target=="Mast",NoMast,default=NA_real_)]
 gap<-rem[is.finite(ablated),.(orig=mean(Observed),ablation=mean(ablated),drop=100*(1-mean(ablated)/mean(Observed)),above=sum(ablated>median(Observed)),same=sum((Observed>median(Observed))==(ablated>median(Observed)))),by=.(split,target)]
 print(met[,.(split,target,n,rho,MAE,meanTrue,meanFit,auc)],digits=3)
 print(gap,digits=3)
 print(src[celltype%in%c("M4","Fpos","CD8")&freq>=.10 & ratio>0,.(ng=.N,source50=sum(source>=.5),genes=paste(head(gene[order(-source)],7),collapse=" ")),celltype])
 fwrite(met,"tables/03_反卷积准确性.csv",bom=TRUE)
 fwrite(gap,"tables/03_去除目标细胞检验.csv",bom=TRUE)
 fwrite(rem,"tables/03_去除目标逐例估计.csv",bom=TRUE)
 saveRDS(list(pred=pred,met=met,rem=rem,gap=gap,src=src,mk=mkall),"cache/加权反卷积.rds")
}
if(mode%in%c("all","direct")){
 m<-fread("tables/01_细胞分型及原始分母.csv")
 mt<-fread(file.path(f2,"tables/患者亚群丰度.csv"))[key=="Mast"&state=="ISG15",.(pid,typed=total,M4n=count,M4pct=pct)]
 p<-dcast(m,pid+study+group~ct,value.var="n",fill=0)
 p[,tot:=rowSums(.SD),.SDcols=setdiff(names(p),c("pid","study","group"))]
 p[mt,on="pid",":="(nType=i.typed,M4a=ifelse(i.typed>=20,i.M4pct,NA_real_))]
 p[,":="(nf=Fpos+Fneg,F3a=ifelse(Fpos+Fneg>=20,100*Fpos/(Fpos+Fneg),NA_real_),mT=100*M4/tot,fT=100*Fpos/tot,MastAll=100*(M4+Mrest)/tot,cd8All=100*CD8/tot)]
 v<-fread(file.path(f6,"tables/E_H_K_Q_S_全患者.csv"))
 p[v,on="pid",":="(t1=ifelse(i.nc>=30,i.T1,NA_real_),nc=i.nc,eff=i.eff)]
 st5<-fread(file.path(f5,"A_阳性F3按患者汇总.csv"))
 p[st5,on="pid",matrixF:=i.score]
 p[,paired:=is.finite(M4a+F3a)]
 for(z in c("M4a","F3a","mT","fT","MastAll","cd8All","t1","matrixF")){
  vals<-p[[z]]
  p[,(paste0("z",z)):=as.numeric(scale(rank(vals,na.last="keep")))]
 }
 p[paired==TRUE,":="(mg=ifelse(M4a>median(M4a),"H","L"),fg=ifelse(F3a>median(F3a),"H","L"),axis=(rank(M4a)+rank(F3a))/(2*.N))]
 p[paired==TRUE,pair:=paste0(mg,fg)]
 p[,tissuePair:=paste0(ifelse(mT>median(mT),"H","L"),ifelse(fT>median(fT),"H","L"))]
 p[,density:=(rank(mT)+rank(fT))/(2*.N)]
 p[,bad:=as.integer(group=="NMPR")]
 rel8<-list();dif8<-list();ct8<-list()
 for(study0 in c("All",unique(p$study))){
  q<-if(study0=="All")p else p[study==study0]
  for(z in c("M4a","F3a","mT","fT","MastAll","cd8All","t1","matrixF","axis","density")){
   set<-q[is.finite(get(z))]
   if(uniqueN(set$group)<2L||uniqueN(set[[z]])<2L)next
   aa<-set[group=="MPR+",get(z)];bb<-set[group=="NMPR",get(z)]
   rs<-wilcox.test(aa,bb,exact=FALSE)
   dif8[[length(dif8)+1]]<-data.table(study=study0,name=z,n=nrow(set),nR=length(aa),nN=length(bb),medR=median(aa),medN=median(bb),p=rs$p.value)
  }
  for(pair0 in c("pair","tissuePair")){
   q1<-q[!is.na(get(pair0))]
   if(!nrow(q1))next
   df<-q1[,.(n=.N,nNM=sum(bad),rate=mean(bad),medT1=median(t1,na.rm=TRUE),nT1=sum(is.finite(t1)),nmT=median(cd8All)),by=.(status=get(pair0))]
   df[,":="(study=study0,definition=pair0)]
   df[,lo:=(rate+1.96^2/2/n-1.96*sqrt(rate*(1-rate)/n+1.96^2/(4*n*n)))/(1+1.96^2/n)]
   df[,hi:=(rate+1.96^2/2/n+1.96*sqrt(rate*(1-rate)/n+1.96^2/(4*n*n)))/(1+1.96^2/n)]
   tb<-table(q1[[pair0]],q1$bad)
   df[,p:=if(min(dim(tb))>1)fisher.test(tb)$p.value else NA_real_]
   ct8[[length(ct8)+1L]]<-df
  }
  for(x0 in c("M4a","mT","MastAll","F3a","fT","axis","density")){
   for(y0 in c("F3a","fT","cd8All","matrixF","t1")){
    if(x0==y0)next
    for(pop in c("All","NMPR","MPR+")){
     rr<-q[(pop=="All"|group==pop)&is.finite(get(x0)+get(y0))]
     if(nrow(rr)<5||uniqueN(rr[[x0]])<2L||uniqueN(rr[[y0]])<2L)next
     cr<-cor.test(rr[[x0]],rr[[y0]],method="spearman",exact=FALSE)
     rel8[[length(rel8)+1L]]<-data.table(study=study0,pop=pop,x=x0,y=y0,n=nrow(rr),rho=as.numeric(cr$estimate),p=cr$p.value)
    }
   }
  }
 }
 df<-rbindlist(dif8);cc<-rbindlist(ct8);rr<-rbindlist(rel8)
 print(df[study=="All"],digits=3);print(cc[study=="All"],digits=3)
 print(rr[study=="All"&pop=="All"&x%in%c("M4a","F3a","axis","density")],digits=3)
 adj<-list()
 for(z in c("M4a","F3a","mT","fT","MastAll","cd8All","t1","matrixF","axis","density")){
   w<-p[is.finite(get(z))];w[,val:=as.numeric(scale(rank(get(z))))]
   if(uniqueN(w$study)<2L||uniqueN(w$bad)<2L)next
   mod<-glm(bad~val+study,data=w,family=binomial())
   s<-summary(mod)$coef[2,]
   adj[[z]]<-data.table(score=z,n=nrow(w),OR=exp(s[1]),lo=exp(s[1]-1.96*s[2]),hi=exp(s[1]+1.96*s[2]),p=s[4])
 }
 adj<-rbindlist(adj)
 print(adj,digits=3)
 fwrite(df,"tables/04_病理分组实测值比较.csv",bom=TRUE)
 fwrite(p,"tables/04_单细胞逐患者实测构成.csv",bom=TRUE)
 fwrite(cc,"tables/04_联合状态与病理缓解.csv",bom=TRUE)
 fwrite(rr,"tables/04_分来源及合并相关.csv",bom=TRUE)
 fwrite(adj,"tables/04_病理缓解研究校正模型.csv",bom=TRUE)
 saveRDS(list(p=p,df=df,cc=cc,rr=rr,adj=adj),"cache/实测病理.rds")
}

if(mode%in%c("all","read","bulk")){
 src8<-file.path(base8,"cache",c("cdr.tsv",paste0(co[-1],".tsv"),"Table_S1_Clinical_Annotations.xlsx"))
 for(sf in src8)if(!file.exists(file.path("cache",basename(sf))))stopifnot(file.copy(sf,"cache"))
 
 dirs<-c(file.path(geo,paste0(co,".csv")),file.path(im,paste0(c("OAK","POPLAR"),".csv")),file.path(im2,paste0("survival_",c("OAK","POPLAR","SU2C"),".csv")),file.path(resp,paste0("combined_",c("OAK","POPLAR","SU2C"),".csv")))
 code<-c(co,"OAK1","POP1","OAK2","POP2","SU2C","OAK_R","POP_R","SU2C_R")
 raw<-list();us<-list()
 for(j in seq_along(dirs)){
  nm<-code[j];fn<-dirs[j]
  h<-names(fread(fn,nrows=1))
  idx<-sort(unique(c(1,which(h%in%c("Response","futime","fustat","OS_Month","OS_Event","PFS_Month","PFS_Event",gn,"CSPG2","DFNA9","TIM3")))))
  x<-fread(fn,select=idx);setnames(x,1,"id")
  if(!"VCAN"%in%names(x)&&"CSPG2"%in%names(x))setnames(x,"CSPG2","VCAN")
  if(nm%in%co){
   cl<-fread(file.path(cli,paste0("cli_",nm,".txt")))
   setnames(cl,1,"id")
   cl<-unique(cl,by="id")
   cl<-cl[,intersect(names(cl),c("id","Age","Gender","Stage","T","N")),with=FALSE]
   x<-merge(x,cl,by="id",all.x=TRUE,sort=FALSE)
  }
  raw[[nm]]<-x
  us[[nm]]<-data.table(cohort=nm,total=nrow(x),unique_ids=uniqueN(x$id),path=basename(fn),missing=paste(setdiff(gn,names(x)),collapse="|"))
  cat(nm,nrow(x),uniqueN(x$id),paste(setdiff(gn,names(x)),collapse=" "), "TC:",range(x$VCAN,na.rm=TRUE),"\n")
  if(nm%in%co)print(x[,.(y=min(futime),max=max(futime),d=sum(fustat),age=paste(range(Age,na.rm=TRUE),collapse=","),sex=paste(unique(Gender),collapse=","),ncl=sum(!is.na(Age)))])
  if("Response"%in%names(x))print(table(x$Response,useNA="always"))
  if("OS_Event"%in%names(x))print(x[,.(os=sum(OS_Event),pfs=sum(PFS_Event),min=min(OS_Month),max=max(OS_Month))])
 }
 fwrite(rbindlist(us),"tables/01_队列来源与覆盖.csv")
 saveRDS(raw,"cache/inputs.rds")
}

if(mode%in%c("all","data","bulk")){
 raw<-readRDS("cache/inputs.rds")
 if(!file.exists("cache/cdr.tsv"))download.file("https://pancanatlas.xenahubs.net/download/Survival_SupplementalTable_S1_20171025_xena_sp","cache/cdr.tsv",mode="wb")
 h<-fread("cache/cdr.tsv")
 w<-h[get("cancer type abbreviation")=="LUAD"&substr(sample,14,15)=="01"&histological_type=="Lung Adenocarcinoma"]
 stopifnot(!anyDuplicated(w[["_PATIENT"]]))
 om<-c(co,"OAK","POPLAR","SU2C","OAK_subset","POPLAR_subset")
 keys<-c(co,"OAK2","POP2","SU2C","OAK1","POP1")
 rz<-list();aa<-list();align<-list()
 for(i in seq_along(keys)){
   nm<-om[i];x<-copy(raw[[keys[i]]]);x[,cohort:=nm]
   x[,":="(histology="NSCLC",reason="",stage=NA_character_,PFS=NA_real_,pe=NA_integer_,rel=NA_real_,re=NA_integer_,resp=NA_character_,age=NA_real_,sex=NA_character_,eligible=TRUE)]
   if(nm%in%co){
    x[,histology:="LUAD"]
    x[,":="(os=as.numeric(futime)*12,ev=as.integer(fustat),age=as.numeric(Age),sex=as.character(Gender))]
    if("Stage"%in%names(x))x[,stage:=as.character(Stage)]
    if(nm=="TCGA"){
     z<-w[match(x$id,w[["_PATIENT"]])]
     stopifnot(identical(z[["_PATIENT"]],x$id))
     x[,":="(os=z$OS.time/30.4375,ev=as.integer(z$OS),age=as.numeric(z$age_at_initial_pathologic_diagnosis),sex=z$gender,stage=as.character(match(sub("[AB]$","",sub("^Stage ","",z$ajcc_pathologic_tumor_stage)),c("I","II","III","IV"))),rel=z$PFI.time/30.4375,re=as.integer(z$PFI))]
    }else{
     fp<-paste0("cache/",nm,".tsv")
     if(!file.exists(fp)){
       url<-paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/",substr(nm,1,nchar(nm)-3),"nnn/",nm,"/matrix/",nm,"_series_matrix.txt.gz")
       conn<-gzcon(url(url,"rb"));ln<-character()
       repeat{li<-readLines(conn,n=1,warn=FALSE);if(!length(li)||startsWith(li,"!series_matrix_table_begin"))break
        if(startsWith(li,"!Sample_"))ln<-c(ln,li)}
       close(conn);writeLines(ln,fp)
     }
     s<-readLines(fp,encoding="UTF-8");idd<-strsplit(gsub('"','',s[grepl('^!Sample_geo_accession',s)]),"\t")[[1]][-1]
     stopifnot(all(x$id%in%idd),!anyDuplicated(idd))
     qq<-list();l<-0L
     for(li in s[grepl('^!Sample_characteristics_ch1',s)]){
       ln<-strsplit(gsub('"','',li),'\t')[[1]][-1][match(x$id,idd)]
       l<-l+1L;qq[[l]]<-data.table(id=x$id,field=tolower(sub(": .*","",ln)),value=sub("^.*?: ","",ln))
     }
     attrs<-rbindlist(qq)
     if(nm%in%c("GSE13213","GSE29016","GSE30219","GSE42127","GSE68465")){
       hist<-attrs[field%in%c("histology","disease_state")]
       x[hist,on="id",histology:=i.value]
       x[!histology%in%c("AD","ADC","AC","Adenocarcinoma","Lung Adenocarcinoma"),reason:="histology"]
     }
     if(nm=="GSE31210")x[attrs[grepl("^exclude for prognosis",field)&value=="exclude"],on="id",reason:="GEO exclusion"]
     timeName<-c(GSE13213="survival (days)",GSE26939="survival_months",GSE29016="os",GSE30219="follow-up time (months)",GSE31210="days before death/censor",GSE42127="overall survival months",GSE68465="months_to_last_contact_or_death")[nm]
     mask<-attrs[field==timeName];stopifnot(uniqueN(mask$id)==nrow(x))
     fac<-if(nm%in%c("GSE13213","GSE31210"))1/30.4375 else if(nm=="GSE29016")12 else 1
     x[mask,on="id",os:=as.numeric(i.value)*fac]
     st<-attrs[grepl("^survival_status|^osbin$|^status$|^death$|^survival status$|^vital_status$",field)]
     stopifnot(uniqueN(st$id)==nrow(x),all(tolower(st$value)%in%c("a","d","alive","dead","0","1")))
     x[st,on="id",ev:=as.integer(tolower(i.value)%in%c("dead","d","1"))]
     if(nm=="GSE31210"){
       x[attrs[field=="days before relapse/censor"],on="id",rel:=as.numeric(i.value)/30.4375]
       x[attrs[field=="relapse"],on="id",re:=as.integer(i.value=="relapsed")]
     }
     if(nm=="GSE30219"){
       x[attrs[field=="disease free survival in months"],on="id",rel:=as.numeric(i.value)]
       x[attrs[grepl("^relapse \\(",field)],on="id",re:=as.integer(i.value)]
     }
     if(nm%in%c("GSE30219","GSE68465"))x[,stage:=fifelse(grepl("1|2|3",as.character(N)),"N+",fifelse(grepl("0",as.character(N)),"N0",NA_character_))]
     fwrite(attrs[field%in%c(timeName,"histology","disease_state","relapse","osbin","death","status","vital_status","survival status")|grepl("^exclude for prognosis|^survival_status",field)],paste0("checks/",nm,"原始注释核对.csv"))
    }
    print(x[,.(name=nm,exclude=sum(reason!=""),missing=sum(!is.finite(os)),event_diff=sum(ev!=fustat,na.rm=TRUE),zero=sum(os<=0,na.rm=TRUE),d=sum(ev,na.rm=TRUE))])
   }else{
     x[,":="(os=as.numeric(OS_Month),ev=as.integer(OS_Event),PFS=as.numeric(PFS_Month),pe=as.integer(PFS_Event))]
     ref<-raw[[if(grepl("^OAK",nm))"OAK_R" else if(grepl("^POP",nm))"POP_R" else "SU2C_R"]]
     x[ref,on="id",resp:=i.Response]
     z<-merge(x,ref,by="id")
     stopifnot(all(x[!is.na(resp),resp]%in%c("Responder","Non-responder")))
     if(nm=="SU2C"){
       st<-as.data.table(readxl::read_excel("cache/Table_S1_Clinical_Annotations.xlsx",skip=2))
       yy<-st[match(x$id,Harmonized_SU2C_RNA_Tumor_Sample_ID_v2)]
       stopifnot(identical(x$id,yy$Harmonized_SU2C_RNA_Tumor_Sample_ID_v2),uniqueN(yy$Harmonized_SU2C_Participant_ID_v2)==130,
        all(yy$Harmonized_PFS_Event==x$pe),all(yy$Harmonized_OS_Event==x$ev),max(abs(yy$Harmonized_OS_Days-x$os*30))<.01,max(abs(yy$Harmonized_PFS_Days-x$PFS*30))<.01)
       x[,localResp:=resp];x[,BOR:=yy$Harmonized_Confirmed_BOR]
       x[,resp:=fcase(BOR%in%c("CR","PR"),"Responder",BOR%in%c("SD","PD"),"Non-responder",default=NA_character_)]
       x[,histology:=yy$Histology_Harmonized]
       x[,os:=yy$Harmonized_OS_Days/30.4375];x[,PFS:=yy$Harmonized_PFS_Days/30.4375]
       fwrite(x[,.(id,histology,localResp,BOR,resp,ev,pe,os,PFS)],"tables/02_SU2C原研究逐例核对.csv")
       print(table(x$resp,x$localResp,useNA="always"))
     }
     ee<-max(abs(as.matrix(z[,paste0(ecm,".x"),with=FALSE])-as.matrix(z[,paste0(ecm,".y"),with=FALSE])),na.rm=TRUE)
     align[[nm]]<-data.table(dataset=nm,n=nrow(x),matched=nrow(z),r=sum(x$resp=="Responder",na.rm=TRUE),maxDiff=ee)
     if(ee>.001)warning("Mismatch in expression files ",nm)
   }
   x[reason==""&(!is.finite(os)|os<=0|!ev%in%c(0,1)),reason:="OS unavailable or <=0"]
   x[,eligible:=reason==""]
   aa[[nm]]<-x[,.(cohort,id,os,ev,histology,eligible,reason)]
   x<-x[eligible==TRUE]
   stopifnot(!anyDuplicated(x$id),all(c(ecm,"ADAM12","COL11A1","CD8A","ITGB1")%in%names(x)))
   for(g in intersect(gn,names(x))){
     val<-x[[g]]
     stopifnot(all(is.finite(val)))
     x[,(paste0("z",g)):=as.numeric(scale(rank(val,ties.method="average")))]
   }
   x[,ECM:=as.numeric(scale(rowMeans(.SD))),.SDcols=paste0("z",ecm)]
   x[,Balance:=as.numeric(scale(ECM-zCD8A))]
   x[,Pair:=as.numeric(scale(zVCAN+zITGB1))]
   x[,Tcell:=as.numeric(scale(zCD3D+zCD3E+zCD8A))]
   x[,Checkpoint:=as.numeric(scale(rowMeans(.SD))),.SDcols=paste0("z",intersect(cp,names(x)))]
   x[,":="(side=ifelse(ECM>median(ECM),"High","Low"),half=ifelse(Balance>median(Balance),"High","Low"))]
   x[,joint:=paste0(ifelse(ECM>median(ECM),"H","L"),ifelse(zCD8A>median(zCD8A),"H","L"))]
   rz[[nm]]<-x
 }
 al<-rbindlist(align);print(al)
 ex<-rbindlist(aa);fwrite(ex,"tables/02_入组和排除记录.csv")
 fwrite(al,"tables/02_疗效表逐例表达核对.csv")
 dat<-rbindlist(rz,fill=TRUE)
 fwrite(dat,"tables/02_患者级随访及评分.csv.gz")
 saveRDS(rz,"cache/评分.rds")
 print(dat[,.(n=.N,d=sum(ev),resp=sum(!is.na(resp)),median=median(os),nS=sum(!is.na(stage))),cohort])
}

if(mode%in%c("all","stats","bulk")){
 rz<-readRDS("cache/评分.rds")
 lu<-rbindlist(rz[co],fill=TRUE)
 lu[,ds:=factor(cohort)]
 lu[,sexIn:=interaction(ds,sex,drop=TRUE)]
 lu[,class:=interaction(ds,stage,drop=TRUE)]
 cat("LUAD",nrow(lu),sum(lu$ev),"\n")
 corMat<-list();out<-list();km<-list();risk<-list();fits<-list();scores<-list();mr<-list();respStat<-list()
 for(nm in names(rz)){
  x<-copy(rz[[nm]])
  for(g in c("ADAM12","COL11A1","ITGB1","ISG15","CD8A","PDCD1","LAG3","GZMB","TOX","CXCL13")){
    rs<-cor.test(x$ECM,x[[g]],method="spearman",exact=FALSE)
    corMat[[paste(nm,g)]]<-data.table(cohort=nm,gene=g,n=nrow(x),rho=unname(rs$estimate),p=rs$p.value)
  }
  for(ep in c("OS","PFS","PFI","RFS")){
   if(ep=="PFS"&&nm%in%co)next
   if(ep=="PFI"&&nm!="TCGA")next
   if(ep=="RFS"&&!nm%in%c("GSE31210","GSE30219"))next
   if(ep=="OS")x[,":="(tm=os,event=ev)]
   if(ep=="PFS")x[,":="(tm=PFS,event=pe)]
   if(ep%in%c("PFI","RFS"))x[,":="(tm=rel,event=re)]
   d<-x[is.finite(tm)&tm>0&event%in%c(0,1)]
   for(f in c("ECM","zCD8A","Balance","Pair","zADAM12","zVCAN","zITGB1","zCOL11A1","jointModel","interaction","stageAdjusted","jointGroups")){
    if(f=="stageAdjusted"&&!nm%in%co)next
    if(f=="jointGroups"&&nm%in%co)next
    if(f=="stageAdjusted"){
      fm<-coxph(Surv(tm,event)~ECM+age+factor(sex)+strata(stage),data=d)
    }else if(f=="jointModel"){
      fm<-coxph(Surv(tm,event)~ECM+zCD8A,data=d)
    }else if(f=="interaction"){
      fm<-coxph(Surv(tm,event)~ECM*zCD8A,data=d)
    }else if(f=="jointGroups"){
      fm<-coxph(Surv(tm,event)~relevel(factor(joint),ref="LH"),data=d)
    }else{
      fm<-coxph(as.formula(paste("Surv(tm,event)~",f)),data=d)
    }
    sm<-summary(fm)
    a<-data.table(cohort=nm,ep=ep,model=f,term=rownames(sm$coef),n=fm$n,events=fm$nevent,b=sm$coef[,1],se=sm$coef[,3],hr=sm$coef[,2],lo=sm$conf.int[,3],hi=sm$conf.int[,4],p=sm$coef[,5],C=sm$concordance[1])
    a[,ph:=as.numeric(cox.zph(fm,terms=FALSE)$table[seq_len(nrow(a)),3])]
    out[[paste(nm,ep,f)]]<-a
   }
   for(f in c("ECM","Balance","Pair","zITGB1","zADAM12","zVCAN")){
    d[,side:=factor(ifelse(get(f)>median(x[[f]]),"High","Low"),levels=c("Low","High"))]
    dif<-survdiff(Surv(tm,event)~side,d)
    ft<-coxph(Surv(tm,event)~side,d);ss<-summary(ft)
    key<-paste(nm,ep,f)
    scores[[key]]<-data.table(cohort=nm,ep=ep,feature=f,n=nrow(d),events=sum(d$event),med=median(x[[f]]),p=pchisq(dif$chisq,1,lower.tail=FALSE),hr=ss$coef[2],lo=ss$conf.int[3],hi=ss$conf.int[4])
    for(side0 in c("Low","High")){
     m<-d[side==side0];ff<-survfit(Surv(tm,event)~1,m)
     km[[paste(key,side0)]]<-data.table(cohort=nm,ep=ep,feature=f,group=side0,time=c(0,ff$time),surv=c(1,ff$surv),lo=c(1,ff$lower),hi=c(1,ff$upper),nc=c(0,ff$n.censor),ne=c(0,ff$n.event),nr=c(nrow(m),ff$n.risk))
     grid<-if(nm%in%co)seq(0,120,12) else seq(0,36,3)
     sf<-summary(ff,times=grid,extend=TRUE)
     risk[[paste(key,side0)]]<-data.table(cohort=nm,ep=ep,feature=f,group=side0,time=grid,surv=ifelse(sf$n.risk>0,sf$surv,NA_real_),lo=sf$lower,hi=sf$upper,n=sf$n.risk,median=summary(ff)$table["median"])
    }
   }
  }
  if(!nm%in%co){
   e<-x[!is.na(resp)]
   e[,respond:=as.integer(resp=="Responder")]
   for(f in c("ECM","Balance","Pair","zCD8A","zITGB1","zVCAN","zADAM12")){
    e[,v:=get(f)]
    mod<-glm(respond~v,e,family=binomial());bet<-summary(mod)$coef[2,]
    sta<-wilcox.test(v~resp,data=e,exact=FALSE)
    respStat[[paste(nm,f)]]<-data.table(cohort=nm,feature=f,n=nrow(e),r=sum(e$respond),OR=exp(bet[1]),lo=exp(bet[1]-1.96*bet[2]),hi=exp(bet[1]+1.96*bet[2]),p=bet[4],wilcox=sta$p.value,medNR=median(e[respond==0,v]),medR=median(e[respond==1,v]))
   }
   for(g in c("joint","side","half")){
    rr<-e[,.(n=.N,r=sum(respond)),by=.(level=get(g))]
    rr[,rate:=r/n];rr[,":="(lo=(rate+1.96^2/2/n-1.96*sqrt(rate*(1-rate)/n+1.96^2/(4*n*n)))/(1+1.96^2/n),hi=(rate+1.96^2/2/n+1.96*sqrt(rate*(1-rate)/n+1.96^2/(4*n*n)))/(1+1.96^2/n))]
    rr[,":="(cohort=nm,feature=g,p=fisher.test(table(e[[g]],e$respond))$p.value)]
    mr[[paste(nm,g)]]<-rr
   }
  }
 }
 corMat<-rbindlist(corMat);corMat[,BH:=p.adjust(p,"BH")]
 out<-rbindlist(out);out[,BH:=p.adjust(p,"BH"),.(ep,model,term,grepl("_subset",cohort))]
 km<-rbindlist(km);risk<-rbindlist(risk);scores<-rbindlist(scores)
 respStat<-rbindlist(respStat);respStat[,bh:=p.adjust(wilcox,"BH"),.(feature,grepl("_subset",cohort))];mr<-rbindlist(mr)
 ma<-list()
 for(f in c("ECM","Balance","Pair","zCD8A","zADAM12","zVCAN","zITGB1","zCOL11A1","stageAdjusted")){
  for(gs in c("LUAD","GEO","NSCLC")){
   if(gs=="NSCLC"&&f=="stageAdjusted")next
   sets<-switch(gs,LUAD=co,GEO=co[-1],NSCLC=c("OAK","POPLAR","SU2C"))
   for(endpoint in if(gs=="NSCLC")c("OS","PFS") else "OS"){
    z<-out[cohort%in%sets&ep==endpoint&model==f&term==if(f=="stageAdjusted")"ECM" else f]
    stopifnot(nrow(z)==length(sets))
    a<-metafor::rma.uni(yi=z$b,sei=z$se,method="REML")
    ak<-metafor::rma.uni(yi=z$b,sei=z$se,method="REML",test="knha")
    ma[[paste(f,gs,endpoint)]]<-data.table(series=gs,ep=endpoint,model=f,term=f,n=sum(z$n),events=sum(z$events),k=a$k,hr=exp(a$b[1]),lo=exp(a$ci.lb),hi=exp(a$ci.ub),p=a$pval,I2=a$I2,tau2=a$tau2,Qp=a$QEp,KHlo=exp(ak$ci.lb),KHhi=exp(ak$ci.ub),KHp=ak$pval)
   }
  }
 }
 ma<-rbindlist(ma)
 pool<-list()
 for(f in c("ECM","Balance","Pair","zADAM12","zITGB1","zVCAN","zCD8A")){
  lu[,v:=get(f)]
  for(j in 1:3){
   ff<-switch(j,coxph(Surv(os,ev)~v+strata(ds),lu),coxph(Surv(os,ev)~v+age+strata(class)+strata(sexIn),lu),coxph(Surv(os,ev)~v+age+strata(class)+strata(sexIn),lu[stage%in%as.character(1:4)]))
   s<-summary(ff);pool[[paste(f,j)]]<-data.table(feature=f,model=j,n=ff$n,d=ff$nevent,hr=s$coef[1,2],lo=s$conf.int[1,3],hi=s$conf.int[1,4],p=s$coef[1,5],ph=cox.zph(ff)$table[1,3])
  }
 }
 pool<-rbindlist(pool)
 mult<-rbind(ma[series=="LUAD"&model=="ECM",.(cohort=series,model,p)],out[cohort=="OAK"&model=="ECM"&ep=="OS",.(cohort,model,p)])
 mult[,holm:=p.adjust(p,"holm")]
 mr[!grepl("_subset",cohort),bh:=p.adjust(p,"BH",n=.N),by=.(feature,level)]
 for(i in c("corMat","out","scores","km","risk","respStat","mr","ma","pool","mult"))fwrite(get(i),paste0("tables/03_",i,".csv"))
 saveRDS(list(corMat=corMat,out=out,scores=scores,km=km,risk=risk,respStat=respStat,mr=mr,ma=ma,pool=pool,mult=mult),"cache/结果.rds")
 print(ma[series=="LUAD"|series=="NSCLC"&model=="Balance"],digits=3)
 print(pool[feature%in%c("ECM","Balance","Pair")],digits=3)
 print(scores[cohort%in%c("TCGA","OAK","GSE31210")&feature%in%c("ECM","Balance")],digits=3)
 print(respStat[feature=="Balance"],digits=3)
 print(out[cohort=="OAK"&model%in%c("jointModel","interaction")],digits=3)
}

if(mode%in%c("all","extra","bulk")){
 z<-readRDS("cache/结果.rds");r<-readRDS("cache/评分.rds")
 sc<-fread(file.path(pre,"Figure7/ligands/tables/05_按来源检出率与原始转录本贡献.csv"))
 sub<-sc[set=="all66"&L%in%ecm]
 fwrite(sub,"tables/04_前图单细胞贡献与检出.csv")
 all<-rbindlist(r[co],fill=TRUE);all[,code:=factor(cohort)];all[,stratum:=interaction(code,stage,drop=TRUE)];all[,sx:=interaction(code,sex,drop=TRUE)]
 ld<-all[stage%in%as.character(1:4)]
 stmodel<-lm(ECM~factor(stage)+code,ld)
 pstage<-anova(lm(ECM~code,ld),stmodel)$"Pr(>F)"[2]
 stage<-ld[,.(n=.N,median=median(ECM),p=pstage),stage][order(stage)]
 st<-list()
 for(j in 1:4){
  d<-ld[stage==as.character(j)]
  f<-coxph(Surv(os,ev)~Balance+strata(cohort),d)
  ss<-summary(f);st[[j]]<-data.table(stage=as.character(j),n=nrow(d),hr=ss$coef[2],lo=ss$conf.int[3],hi=ss$conf.int[4],p=ss$coef[5])
 }
 staged<-rbindlist(st)
 tpart<-list()
 for(j in c("Pair","ECM","Balance")){
  for(per in c("0-24",">24")){
   d<-copy(all);d[,v:=get(j)]
   if(per=="0-24")d[,":="(ev=ev*(os<=24),os=pmin(os,24))] else d<-d[os>24]
   f<-coxph(Surv(os,ev)~v+age+strata(stratum)+strata(sx),data=d);ss<-summary(f)
   tpart[[paste(j,per)]]<-data.table(feature=j,period=per,n=f$n,d=f$nevent,hr=ss$coef[1,2],lo=ss$conf.int[1,3],hi=ss$conf.int[1,4],p=ss$coef[1,5])
  }
 }
 tp<-rbindlist(tpart)
 ix<-c("OAK","POPLAR","SU2C")
 qq<-list();qs<-list();qr<-list();rmst<-list()
 for(nm in ix){
  d<-r[[nm]]
  for(ep in c("OS","PFS")){
   if(ep=="OS")d[,":="(tm=os,event=ev)] else d[,":="(tm=PFS,event=pe)]
   df<-survdiff(Surv(tm,event)~joint,d)
   tau<-if(ep=="OS")24 else 12
   for(g in c("LL","LH","HL","HH")){
    a<-d[joint==g];ff<-survfit(Surv(tm,event)~1,data=a);key<-paste(nm,ep,g)
    qs[[key]]<-data.table(cohort=nm,ep=ep,group=g,n=nrow(a),median=summary(ff)$table["median"],p=pchisq(df$chisq,3,lower.tail=FALSE))
    qq[[key]]<-data.table(cohort=nm,ep=ep,group=g,time=c(0,ff$time),surv=c(1,ff$surv),nc=c(0,ff$n.censor))
    h<-summary(ff,times=seq(0,24,6),extend=TRUE)
    qr[[key]]<-data.table(cohort=nm,ep=ep,group=g,time=h$time,n=h$n.risk)
   }
   tab<-summary(survfit(Surv(tm,event)~half,data=d),rmean=tau)$table
   dd<-tab["half=High","rmean"]-tab["half=Low","rmean"]
   se<-sqrt(sum(tab[,"se(rmean)"]^2))
   rmst[[paste(nm,ep)]]<-data.table(cohort=nm,ep=ep,tau=tau,high=tab["half=High","rmean"],low=tab["half=Low","rmean"],d=dd,lo=dd-1.96*se,hi=dd+1.96*se,p=2*pnorm(-abs(dd/se)))
  }
 }
 qq<-rbindlist(qq);qs<-rbindlist(qs);qr<-rbindlist(qr);rmst<-rbindlist(rmst)
 bh<-z$out[cohort%in%ix&model%in%c("Balance","Pair","ECM","zCD8A"),.(cohort,ep,model,p)]
 bh[,bh:=p.adjust(p,"BH"),cohort]
 for(ab in c("OAK","POPLAR")){
   a<-r[[ab]];b<-r[[paste0(ab,"_subset")]]
   stopifnot(all(b$id%in%a$id))
   ab0<-merge(a,b,by="id")
   stopifnot(max(abs(ab0$os.x-ab0$os.y))<.001,all(ab0$ev.x==ab0$ev.y))
 }
 stopifnot(!anyDuplicated(all$id),length(intersect(r$OAK$id,r$POPLAR$id))==0)
 for(i in c("stage","staged","tp","qq","qs","qr","rmst","bh"))fwrite(get(i),paste0("tables/04_",i,".csv"))
 saveRDS(list(sub=sub,stage=stage,staged=staged,tp=tp,qq=qq,qs=qs,qr=qr,rmst=rmst,bh=bh),"cache/补充统计.rds")
 su<-r$SU2C[histology=="Adeno"]
 sb<-list()
 for(g in c("ECM","Pair","Balance")){
  su[,v:=get(g)]
  for(endpoint in c("OS","PFS")){
    ft<-if(endpoint=="OS")coxph(Surv(os,ev)~v,su) else coxph(Surv(PFS,pe)~v,su)
    ss<-summary(ft)
    sb[[paste(g,endpoint)]]<-data.table(feature=g,endpoint=endpoint,n=ft$n,d=ft$nevent,hr=ss$coef[2],lo=ss$conf.int[3],hi=ss$conf.int[4],p=ss$coef[5])
  }
 }
 suad<-rbindlist(sb)
 fwrite(suad,"tables/04_SU2C肺腺癌亚组.csv")
 print(suad)
 print(stage);print(staged);print(tp,digits=3);print(qs[cohort=="OAK"]);print(rmst,digits=4);print(bh[cohort=="OAK"])
}

if(mode%in%c("all","tissue")){
 u<-readRDS("cache/实测病理.rds")
 p<-u$p
 sc<-readRDS("cache/分类计数.rds")
 m<-sc$m
 pn<-c("CPA3","HDC","MS4A2","KIT")
 ifg<-c("STAT1","IFITM1","IFI6","ISG15","IFITM3","RSAD2","IFIT3","PSMB9","UBE2L6","B2M")
 genes<-unique(c(pn,ifg,ecm,"ADAM12","COL11A1","ITGB1","CD8A"))
 cm<-sc$cnt[genes,];hit<-sc$hit[genes,]
 allct<-m$ct
 m[,line:=fcase(ct=="M4","M4",ct=="Mrest","Other mast",ct=="Fpos","A+F3",ct=="Fneg","A-F3",ct=="Frest","Other Fib",ct=="CD8","CD8",default="Other")]
 out<-list()
 for(i in sort(unique(m$line))){
   ix<-m$line==i
   out[[i]]<-data.table(ct=i,gene=genes,n=sum(m$n[ix]),umi=rowSums(cm[,ix]),percent=100*rowSums(cm[,ix])/rowSums(cm),detect=100*rowSums(hit[,ix])/sum(m$n[ix]),cpm=1e6*rowSums(cm[,ix])/sum(m$lib[ix]))
 }
 sr<-rbindlist(out)
 data8<-list();rl<-list()
 for(drop8 in c("Full","NoM4","NoFpos","NoMast")){
   omit<-switch(drop8,Full=character(),NoM4="M4",NoFpos="Fpos",NoMast=c("M4","Mrest"))
   ix<-!m$ct%in%omit
   y<-rowsum(t(cm[,ix]),m$pid[ix])
   x<-as.data.table(y/as.numeric(rowsum(m$lib[ix],m$pid[ix]))*1e6,keep.rownames="pid")
   x<-x[match(p$pid,pid)]
   for(g8 in genes)x[,(paste0("z",g8)):=as.numeric(scale(rank(get(g8))))]
   x[,Mast:=as.numeric(scale(rowMeans(.SD))),.SDcols=paste0("z",pn)]
   x[,IFN:=as.numeric(scale(rowMeans(.SD))),.SDcols=paste0("z",ifg)]
   x[,ECM:=as.numeric(scale(rowMeans(.SD))),.SDcols=paste0("z",ecm)]
   x[,Balance:=as.numeric(scale(ECM-zCD8A))]
   x[,Fprog:=as.numeric(scale(zADAM12+zCOL11A1))]
   x[,Pair:=as.numeric(scale(zVCAN+zITGB1))]
   x[,trial:=drop8]
   data8[[drop8]]<-x
   for(sc8 in c("Mast","IFN","ECM","Balance","Fprog","Pair","zADAM12","zCD8A")){
    for(tr in c("M4a","F3a","MastAll","fT","mT","cd8All","matrixF","t1","density")){
     ok<-is.finite(p[[tr]])
     cs<-cor.test(x[[sc8]][ok],p[[tr]][ok],method="spearman",exact=FALSE)
     rl[[length(rl)+1L]]<-data.table(trial=drop8,score=sc8,true=tr,n=sum(ok),rho=as.numeric(cs$estimate),p=cs$p.value)
    }
   }
 }
 r<-rbindlist(rl)
 z<-data8$Full
 print(r[trial=="Full"&((score%in%c("Fprog","ECM","Balance")&true%in%c("M4a","F3a","fT","matrixF","density","cd8All"))|(score=="zCD8A"&true=="cd8All"))],digits=3)
 print(sr[ct=="A+F3"&gene%in%c(ecm,"ADAM12","COL11A1"),.(gene,percent,detect)],digits=3)
 h<-p[,.(pid,tissuePair,group,study,tot,mT,fT,t1)]
 h<-cbind(h,z[,.(ECM,Fprog,Pair,Balance,zCD8A)])
 lab<-list()
 for(v0 in c("t1","ECM","Fprog","Pair","Balance","zCD8A")){
  sub<-h[is.finite(get(v0))]
  sub[,val:=get(v0)]
  lab[[v0]]<-data.table(score=v0,global=kruskal.test(val~tissuePair,sub)$p.value,HH=median(sub[tissuePair=="HH",val]),LL=median(sub[tissuePair=="LL",val]),N=nrow(sub))
 }
 lab<-rbindlist(lab);print(lab,digits=3)
 p[,localgrp:=paste0(ifelse(mT>median(mT),"H","L"),ifelse(fT>median(fT),"H","L")),by=study]
 p[,cohigh:=as.integer(tissuePair=="HH")]
 p[,localhigh:=as.integer(localgrp=="HH")]
 p[,Nscaled:=as.numeric(scale(log(tot)))]
 tests<-list()
 for(var in c("cohigh","localhigh")){
   t8<-table(p[[var]],p$bad)
   ft<-fisher.test(t8)
   tests[[length(tests)+1]]<-data.table(score=var,contrast="HH vs others",OR=unname(ft$estimate),lo=ft$conf.int[1],hi=ft$conf.int[2],p=ft$p.value)
   for(form8 in c("study","study+Nscaled")){
    fit<-glm(as.formula(paste0("bad~",var,"+",form8)),p,family=binomial())
    su<-summary(fit)$coef[2,]
    tests[[length(tests)+1]]<-data.table(score=var,contrast=form8,OR=exp(su[1]),lo=exp(su[1]-1.96*su[2]),hi=exp(su[1]+1.96*su[2]),p=su[4])
   }
 }
 tests<-rbindlist(tests);print(tests,digits=3)
 model<-glm(bad~zmT*zfT+study,p,family=binomial())
 inter<-as.data.table(summary(model)$coef,keep.rownames="term")
 print(inter,digits=3)
 blocks<-list()
 for(v0 in c("tissuePair","localgrp","pair")){
   xx<-p[!is.na(get(v0))]
   ex<-xx[,.(n=.N,nN=sum(bad),rate=mean(bad)),by=.(level=get(v0),study)]
   ex[,what:=v0];blocks[[v0]]<-ex
 }
 fwrite(rbindlist(blocks),"tables/05_中位数与队列分层计数.csv",bom=TRUE)
 fwrite(sr,"tables/05_程序分基因转录来源.csv",bom=TRUE)
 fwrite(r,"tables/05_组织特征与细胞实测相关.csv",bom=TRUE)
 fwrite(tests,"tables/05_双高对照及敏感性分析.csv",bom=TRUE)
 fwrite(inter,"tables/05_连续丰度交互.csv",bom=TRUE)
 fwrite(rbindlist(data8),"tables/05_组织程序逐患者tables.csv.gz",bom=TRUE)
 fwrite(lab,"tables/05_联合状态的组织读数.csv",bom=TRUE)
 saveRDS(list(src=sr,r=r,lab=lab,h=h,z=z,p=p,tests=tests,inter=inter),"cache/投射.rds")
}
if(mode%in%c("all","clinical")){
 spec<-readRDS("cache/跨平台基因.rds")
 clinNames<-cli8;files8<-setNames(spec$files,clinNames)
 names(spec$header)<-cli8
 spec$pan<-c("CPA3","HDC","MS4A2","KIT","CMA1")
 spec$m4<-c("STAT1","IFITM1","IFI6","ISG15","IFITM3","RSAD2","IFIT3","PSMB9","UBE2L6","B2M")
 pn<-intersect(spec$pan,spec$common);ms<-spec$m4
 stopifnot(length(ms)==10,length(pn)==5)
 raw8<-readRDS("cache/评分.rds")[clinNames]
 cache<-list()
 for(nm in clinNames){
  dat<-raw8[[nm]];gset<-unique(c(pn,ms,"CD8A","ADAM12","TGFB1"))
  h<-spec$header[[nm]]
  gset<-intersect(gset,h)
  cols<-sort(c(1,match(gset,h)))
  inp<-fread(files8[nm],select=cols);setnames(inp,1,"id")
  inp<-inp[match(dat$id,id)]
  stopifnot(identical(inp$id,dat$id),max(abs(inp$CD8A-dat$CD8A))<1e-6,all(is.finite(as.matrix(inp[,-1]))))
  for(g in gset){
    stopifnot(sd(inp[[g]])>0)
    dat[,(g):=inp[[g]]]
    dat[,(paste0("z",g)):=as.numeric(scale(rank(inp[[g]],ties.method="average")))]
  }
  dat[,Mast:=as.numeric(scale(rowMeans(.SD))),.SDcols=paste0("z",pn)]
  dat[,M4IFN:=as.numeric(scale(rowMeans(.SD))),.SDcols=paste0("z",ms)]
  dat[,F3:=as.numeric(scale(zADAM12+zCOL11A1))]
  dat[,mh:=ifelse(Mast>median(Mast),"H","L")]
  dat[,ih:=ifelse(M4IFN>median(M4IFN),"H","L")]
  dat[,bh:=ifelse(Balance>median(Balance),"H","L")]
  dat[,mb:=paste0(mh,bh)]
  dat[,ib:=paste0(ih,bh)]
  dat[,mi:=paste0(mh,ih)]
  cache[[nm]]<-dat
  cat(nm,nrow(dat),"complete\n")
 }
 gv<-rbindlist(cache,fill=TRUE)

 saveRDS(cache,"cache/M4随访.rds")
}
if(mode%in%c("all","clinical")){
 ca<-list(pn=c("CPA3","HDC","MS4A2","KIT"))
 cache<-readRDS("cache/M4随访.rds")
 stopifnot(identical(ca$pn,c("CPA3","HDC","MS4A2","KIT")))
 for(nm in clinNames){
  dat<-cache[[nm]]
  dat[,Mast5:=Mast]
  dat[,Mast:=as.numeric(scale(rowMeans(.SD))),.SDcols=paste0("z",ca$pn)]
  dat[,mh:=ifelse(Mast>median(Mast),"H","L")]
  dat[,mb:=paste0(mh,bh)]
  dat[,mi:=paste0(mh,ih)]
  cache[[nm]]<-dat
 }
 gv<-rbindlist(cache,fill=TRUE)
 fwrite(gv,"tables/14_临床个体评分随访数据.csv.gz",bom=TRUE)
 saveRDS(cache,"cache/M4临床.rds")
 lu<-gv[cohort%in%co]
 lu[,ds:=factor(cohort)]
 lu[,sexIn:=interaction(ds,sex,drop=TRUE)]
 lu[,class:=interaction(ds,stage,drop=TRUE)]
 sets<-c(cache,list(LUAD=lu,SU2C_LUAD=gv[cohort=="SU2C"&histology=="Adeno"]))
 out<-list();rel8<-list();km<-list();scores<-list();risk<-list();cats<-list();rates<-list()
 for(nm in names(sets)){
  x<-copy(sets[[nm]])
  isn<-nm%in%c("OAK","POPLAR","SU2C","SU2C_LUAD")
  pool<-nm=="LUAD"
  for(aa in c("Mast","M4IFN")){
   for(bb in c("zADAM12","zCOL11A1","ECM","Pair","zCD8A","Checkpoint","Balance","F3","zVCAN","zITGB1")){
    rtest<-cor.test(x[[aa]],x[[bb]],method="spearman",exact=FALSE)
    rel8[[length(rel8)+1L]]<-data.table(cohort=nm,score=aa,target=bb,n=nrow(x),rho=as.numeric(rtest$estimate),p=rtest$p.value)
   }
  }
  if(isn){
   for(aa in c("Mast","M4IFN","Balance","F3")){
    e<-x[!is.na(resp)]
    e[,v:=get(aa)]
    mod<-glm(I(resp=="Responder")~v,e,family=binomial())
    sm<-summary(mod)$coef[2,]
    rates[[length(rates)+1L]]<-data.table(cohort=nm,score=aa,n=nrow(e),response=sum(e$resp=="Responder"),OR=exp(sm[1]),lo=exp(sm[1]-1.96*sm[2]),hi=exp(sm[1]+1.96*sm[2]),p=sm[4])
   }
  }
  for(ep in c("OS",if(isn)"PFS",if(nm=="TCGA")"PFI",if(nm%in%c("GSE31210","GSE30219"))"RFS")){
   if(ep=="OS")x[,":="(tm=os,event=ev)]
   if(ep=="PFS")x[,":="(tm=PFS,event=pe)]
   if(ep%in%c("PFI","RFS"))x[,":="(tm=rel,event=re)]
   d<-x[is.finite(tm)&tm>0&event%in%c(0,1)]
   d[,mb:=factor(mb,levels=c("HL","LL","HH","LH"))]
   d[,ib:=factor(ib,levels=c("LL","HL","LH","HH"))]
   d[,mi:=factor(mi,levels=c("HL","LL","HH","LH"))]
   for(f in c("Mast","M4IFN","Mast5","zISG15","F3","ECM","Pair","Balance","zCD8A","zADAM12","zCOL11A1","Checkpoint","Mast+M4IFN","Mast+M4IFN+Balance","Mast+M4IFN+ECM+zCD8A","Mast*M4IFN","M4IFN*Balance","Mast*Balance","mi","mb","ib","Mast+F3+Balance","Mast*F3",if(pool)c("adjF3","adjClin","adjMast","adjIFN","adjBalance","adjMastIFN","adjAxis","adjSplit"))){
    form8<-switch(f,adjF3="F3",adjClin="Mast+F3+Balance",adjMast="Mast",adjIFN="M4IFN",adjBalance="Balance",adjMastIFN="Mast+M4IFN",adjAxis="Mast+M4IFN+Balance",adjSplit="Mast+M4IFN+ECM+zCD8A",f)
    plus8<-if(!pool)"" else if(startsWith(f,"adj"))"+age+strata(sexIn)+strata(class)" else "+strata(ds)"
    fm<-coxph(as.formula(paste("Surv(tm,event)~",form8,plus8)),data=d)
    sm<-summary(fm)
    zz<-data.table(cohort=nm,ep=ep,model=f,term=rownames(sm$coef),n=fm$n,events=fm$nevent,b=sm$coef[,1],se=sm$coef[,3],hr=sm$coef[,2],lo=sm$conf.int[,3],hi=sm$conf.int[,4],p=sm$coef[,5],C=sm$concordance[1])
    zz[,ph:=as.numeric(cox.zph(fm,terms=FALSE)$table[seq_len(nrow(zz)),3])]
    out[[length(out)+1]]<-zz
   }
   for(gg in c("mi","mb","ib")){
    cats[[length(cats)+1]]<-d[,.(cohort=nm,ep=ep,n=.N,events=sum(event),medianOSorPFS=summary(survfit(Surv(tm,event)~1,data=.SD))$table["median"],response=sum(resp=="Responder",na.rm=TRUE),denom=sum(!is.na(resp))),by=.(scheme=rep(gg,nrow(d)),level=get(gg))]
   }
   for(f in c("Mast","M4IFN","Balance","ECM","F3")){
    if("side"%in%names(d))d[,side:=NULL]
    d[,side:=factor(ifelse(get(f)>median(get(f)),"High","Low"),levels=c("Low","High")),by=cohort]
    if(pool){
     dif<-survdiff(Surv(tm,event)~side+strata(ds),d)
     ft<-coxph(Surv(tm,event)~side+strata(ds),d)
    }else{
     dif<-survdiff(Surv(tm,event)~side,d)
     ft<-coxph(Surv(tm,event)~side,d)
    }
    stopifnot(identical(names(coef(ft)),"sideHigh"))
    ss<-summary(ft)
    key<-paste(nm,ep,f)
    scores[[key]]<-data.table(cohort=nm,ep=ep,feature=f,n=nrow(d),events=sum(d$event),med=if(pool)NA_real_ else median(x[[f]]),p=pchisq(dif$chisq,1,lower.tail=FALSE),hr=ss$coef[2],lo=ss$conf.int[3],hi=ss$conf.int[4])
    for(side0 in c("Low","High")){
     m<-d[side==side0];ff<-survfit(Surv(tm,event)~1,m)
     km[[paste(key,side0)]]<-data.table(cohort=nm,ep=ep,feature=f,group=side0,time=c(0,ff$time),surv=c(1,ff$surv),lo=c(1,ff$lower),hi=c(1,ff$upper),nc=c(0,ff$n.censor),ne=c(0,ff$n.event),nr=c(nrow(m),ff$n.risk))
     ticks8<-if(!isn)seq(0,120,12) else seq(0,36,3)
     sf<-summary(ff,times=ticks8,extend=TRUE)
     risk[[paste(key,side0)]]<-data.table(cohort=nm,ep=ep,feature=f,group=side0,time=ticks8,surv=ifelse(sf$n.risk>0,sf$surv,NA_real_),lo=sf$lower,hi=sf$upper,n=sf$n.risk,median=summary(ff)$table["median"])
    }
   }
  }
 }
 st8<-rbindlist(out);km8<-rbindlist(km);risk8<-rbindlist(risk);sc8<-rbindlist(scores)
 rho8<-rbindlist(rel8);cc8<-rbindlist(cats);rsp8<-rbindlist(rates)
 ma8<-list()
 for(series in c("LUAD","NSCLC")){
  for(ep0 in if(series=="LUAD")"OS" else c("OS","PFS")){
   for(f in c("Mast","M4IFN","Mast5","zISG15","F3","ECM","Pair","Balance","zCD8A","zADAM12","zCOL11A1","Checkpoint","Mast+M4IFN+Balance")){
    grp<-if(series=="LUAD")co else c("OAK","POPLAR","SU2C")
    ss8<-st8[cohort%in%grp & model==f & ep==ep0]
    for(tt in unique(ss8$term)){
     z<-ss8[term==tt]
     a<-metafor::rma.uni(yi=z$b,sei=z$se,method="REML")
     ma8[[length(ma8)+1]]<-data.table(series=series,ep=ep0,model=f,term=tt,n=sum(z$n),events=sum(z$events),k=nrow(z),hr=exp(a$beta[1]),lo=exp(a$ci.lb),hi=exp(a$ci.ub),p=a$pval,I2=a$I2,hetP=a$QEp)
    }
   }
  }
 }
 ma8<-rbindlist(ma8)
 st8[,qBH:=p.adjust(p,"BH"),by=.(cohort,ep)]
 ma8[,qBH:=p.adjust(p,"BH"),by=.(series,ep)]
 rho8[,qBH:=p.adjust(p,"BH"),by=cohort]
 all8<-list(Cox=st8,REML=ma8,cor=rho8,scores=sc8,km=km8,risk=risk8,groups=cc8,response=rsp8)
 for(nm in names(all8))fwrite(all8[[nm]],paste0("tables/16_肥大细胞_",nm,".csv.gz"),bom=TRUE)
 saveRDS(all8,"cache/M4生存结果.rds")
 print(st8[cohort=="LUAD"&model%in%c("adjF3","adjClin"),.(term,n,hr,lo,hi,p)],digits=4)
 print(sc8[feature=="F3"&cohort%in%c("LUAD","OAK")])
 print(ma8[model%in%c("Mast","M4IFN","Balance","Mast+M4IFN+Balance"),.(series,ep,model,term,hr,lo,hi,p,I2)],digits=3)
 print(st8[cohort%in%c("LUAD","OAK") & ep=="OS"&model%in%c("Mast","M4IFN","adjAxis","Mast+M4IFN+Balance","adjMast","adjIFN","adjSplit"),.(cohort,model,term,n,hr,lo,hi,p,ph)],digits=3)
 print(sc8[cohort%in%c("LUAD","OAK","TCGA")&ep=="OS"],digits=3)
}

if(mode%in%c("all","plot")){
 library(grid)
 t8<-readRDS("cache/结果.rds");u8<-readRDS("cache/补充统计.rds");r<-readRDS("cache/评分.rds")
 lu<-rbindlist(r[co],fill=TRUE);oak<-r$OAK
 ink<-"#000000";teal<-"#0F8B88";blue<-"#3283A6";cyan<-"#28B6D1";navy<-"#3E5B85";yellow<-"#F8E288";orange<-"#E37632";red<-"#AA3844";violet<-"#524079";purple<-"#885287";sage<-"#A7BB81";pink<-"#E73F62"
 gc4<-c(LH=blue,HH=teal,LL=orange,HL=red);gc2<-c(Low=blue,High=red)
 f2pal<-colorRampPalette(c("#FFFFFF","#F8E288","#E37632"))(101)
 sepal<-colorRampPalette(c("#F9FBFC","#B4E7E6","#28B6D1"))(101)
 direct<-readRDS("cache/实测病理.rds");tissue<-readRDS("cache/投射.rds")
 p<-tissue$p;h<-tissue$h
 gpal<-c(LL=blue,HL=purple,LH=orange,HH=red)
 cpal<-c("MPR+"=teal,NMPR=red)
 st<-readRDS("cache/M4生存结果.rds")
 for(i in c("km","risk","scores"))t8[[i]]<-rbindlist(list(t8[[i]],st[[i]][cohort=="LUAD"|feature%in%c("Mast","M4IFN","F3")]),fill=TRUE)
 sheetName<-"Figure8"
 sheetFolder<-out
 xb8<-rbind(c(0,47.29,100.69,154.48,210),c(0,53.67,104.98,156.48,210),c(0,47.71,104.46,156.64,210),c(0,51.38,99.87,154.74,210),c(0,52.32,104.24,155.98,210))
 yb8<-c(0,57.03,115.22,173.86,231.05,288.86)
 bounds8<-data.table(panel=c("Full",LETTERS[1:20]),x0=c(0,as.vector(t(xb8[,1:4]))),x1=c(210,as.vector(t(xb8[,2:5]))),y0=c(0,rep(yb8[1:5],each=4)),y1=c(297,rep(yb8[2:6],each=4)))
 fwrite(bounds8,file.path("tables",paste0(sheetName,"_面板边界毫米.csv")),bom=TRUE)
 for(page8 in seq_len(nrow(bounds8))){
  bd8<-bounds8[page8]
  name8<-if(page8==1L)file.path(sheetFolder,paste0(sheetName,".pdf")) else file.path(sheetFolder,"单图",paste0(sheetName,bd8$panel,".pdf"))
  set.seed(9928)
  ww8<-bd8$x1-bd8$x0;hh8<-bd8$y1-bd8$y0
  grDevices::cairo_pdf(name8,width=ww8/25.4,height=hh8/25.4,family="Arial",bg="white",fallback_resolution=600)
  grid.newpage()
  pushViewport(viewport(x=unit(-bd8$x0,"mm"),y=unit(1,"npc")+unit(bd8$y0,"mm"),width=unit(210,"mm"),height=unit(297,"mm"),just=c("left","top"),xscale=c(0,210),yscale=c(297,0)))

grid.text("A",x=unit(1.17,"native"),y=unit(.63+0.5,"native"),just=c("left","top"),rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=18,fontface=1))
grid.text("ISG15+ mast cells",x=unit(26.36,"native"),y=unit(.63+3.9,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=9.48,fontface=1))
d<-direct$df[study=="All"&name=="M4a"]
grid.text(sprintf("M4 fraction    P = %.3f",d$p),x=unit(24.74,"native"),y=unit(10.6,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.43,fontface=1))
grid.segments(11.69,14.32,11.69,46.3,default.units="native",gp=gpar(col=ink,lwd=.83,lty=1,lineend="butt"))
grid.segments(11.69,46.3,46.7,46.3,default.units="native",gp=gpar(col=ink,lwd=.83,lty=1,lineend="butt"))
at<-seq(0,16,4)
grid.segments(11.69-.8,46.3-at*1.925,11.69,46.3-at*1.925,default.units="native",gp=gpar(col="#000000",lwd=0.72,lty=1,lineend="butt"))
grid.text(at,x=unit(11.69-1.28,"native"),y=unit(46.3-at*1.925,"native"),just="right",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.15,fontface=1))
grid.text("M4 / typed mast cells (%)",x=unit(3.36,"native"),y=unit(30.4,"native"),just="centre",rot=90,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.53,fontface=1))
for(i in 1:2){
 x0<-19.91+17.71*(i-1);v<-p[group==names(cpal)[i]&is.finite(M4a),M4a]
 bs<-46.3-boxplot.stats(v)$stats*1.925
 grid.segments(x0,bs[1],x0,bs[5],default.units="native",gp=gpar(col=ink,lwd=.77,lty=1,lineend="butt"))
 grid.rect(x0-4.4,bs[4],width=8.8,height=bs[2]-bs[4],just=c("left","bottom"),default.units="native",gp=gpar(col=ink,fill=adjustcolor(cpal[i],.23),lwd=.77,linejoin="mitre"))
 grid.segments(x0-4.4,bs[3],x0+4.4,bs[3],default.units="native",gp=gpar(col=ink,lwd=1.09,lty=1,lineend="butt"))
 grid.circle(x0+runif(length(v),-3.67,3.67),46.3-1.925*v,r=unit(.76,"mm"),default.units="native",gp=gpar(col=ink,fill=adjustcolor(cpal[i],.85),lwd=.39))
 grid.circle(x0-6.07,49.95,r=unit(.88,"mm"),default.units="native",gp=gpar(col=ink,fill=cpal[i],lwd=.4))
 grid.text(names(cpal)[i],x=unit(x0+1.2,"native"),y=unit(49.95,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.52,fontface=1))
 grid.text(paste0("n = ",length(v)),x=unit(x0,"native"),y=unit(54.04,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.19,fontface=1))
}
for(i in 1:3){
 x0<-c(48.1,101.61,155.37)[i]
 grid.text(c("B","C","D")[i],x=unit(x0,"native"),y=unit(.63+0.5,"native"),just=c("left","top"),rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=18,fontface=1))
 grid.text(c("ADAM12+ F3","F3 matrix program","CD8 checkpoints")[i],x=unit(x0+28.69,"native"),y=unit(.63+3.9,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=9.33,fontface=1))
 g<-c("F3a","matrixF","t1")[i]
 d<-p[is.finite(M4a+get(g))]
 r8<-direct$rr[study=="All"&x=="M4a"&y==g&pop=="All"]
 cap<-sprintf("n = %d    ρ = %.2f    %s",r8$n,r8$rho,if(r8$p<.001)"P < 0.001" else sprintf("P = %.3f",r8$p))
 grid.text(cap,x=unit(x0+26.93,"native"),y=unit(10.6,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.44,fontface=1))
 xa<-x0+11.82;xb<-x0+50.36;yt<-14.25;yb<-46.18
 xt<-if(i<3)seq(0,10,2) else c(0,4,8,12,16)
 xm<-if(i<3)10.6 else 16.4
 at<-list(0:4*25,1:4,0:3*20)[[i]]
 ymin<-c(0,.83,0)[i];ymax<-c(100,4.09,65)[i]
 xx<-xa+d$M4a*(xb-xa)/xm
 yy<-yb-(d[[g]]-ymin)*(yb-yt)/(ymax-ymin)
 grid.segments(xa,yt,xa,yb,default.units="native",gp=gpar(col=ink,lwd=.82,lty=1,lineend="butt"))
 grid.segments(xa,yb,xb,yb,default.units="native",gp=gpar(col=ink,lwd=.82,lty=1,lineend="butt"))
 grid.segments(xa-.8,yb-(at-ymin)*(yb-yt)/(ymax-ymin),xa,yb-(at-ymin)*(yb-yt)/(ymax-ymin),default.units="native",gp=gpar(col="#000000",lwd=0.72,lty=1,lineend="butt"))
 grid.text(at,x=unit(xa-1.28,"native"),y=unit(yb-(at-ymin)*(yb-yt)/(ymax-ymin),"native"),just="right",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.07,fontface=1))
 grid.segments(xa+xt*(xb-xa)/xm,yb,xa+xt*(xb-xa)/xm,yb+.8,default.units="native",gp=gpar(col="#000000",lwd=0.72,lty=1,lineend="butt"))
 grid.text(xt,x=unit(xa+xt*(xb-xa)/xm,"native"),y=unit(yb+2.94,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.07,fontface=1))
 grid.text(c("ADAM12+ / F3 (%)","ECM in ADAM12+ F3","Multi-checkpoint T1 (%)")[i],x=unit(x0+2.17,"native"),y=unit(30.04,"native"),just="centre",rot=90,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.41,fontface=1))
 grid.text("M4 / typed mast cells (%)",x=unit(x0+30.07,"native"),y=unit(54.03,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.31,fontface=1))
 fit<-lm(yy~xx)
 gx<-seq(min(xx),max(xx),length.out=70)
 gy<-predict(fit,newdata=data.frame(xx=gx),interval="confidence")
 idx<-gy[,1]>=yt&gy[,1]<=yb
 grid.polygon(x=c(gx,rev(gx)),y=pmin(yb,pmax(yt,c(gy[,2],rev(gy[,3])))),default.units="native",gp=gpar(fill=adjustcolor(blue,.135),col=NA))
 grid.lines(x=gx[idx],y=gy[idx,1],default.units="native",gp=gpar(col=navy,lwd=1.16))
 grid.circle(xx,yy,r=unit(.915,"mm"),default.units="native",gp=gpar(col=ink,fill=adjustcolor(cpal[d$group],.87),lwd=.42))
}
grid.text("E",x=unit(1.17,"native"),y=unit(58+0.5,"native"),just=c("left","top"),rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=18,fontface=1))
grid.text("M4 and ADAM12+ F3",x=unit(30.16,"native"),y=unit(58+3.9,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=9.16,fontface=1))
grid.text("Cells per 10,000    ·    n = 66",x=unit(27.88,"native"),y=unit(68.23,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.36,fontface=1))
xa<-12.06;xb<-52.23;yt<-72.19;yb<-104.13
xx<-xa+log1p(100*p$mT)/log(44)*(xb-xa);yy<-yb-log1p(100*p$fT)/log(560)*(yb-yt)
midX<-xa+log1p(100*median(p$mT))/log(44)*(xb-xa)
midY<-yb-log1p(100*median(p$fT))/log(560)*(yb-yt)
grid.rect(c(xa,midX,xa,midX),c(yt,yt,midY,midY),width=c(midX-xa,xb-midX,midX-xa,xb-midX),height=c(midY-yt,midY-yt,yb-midY,yb-midY),just=c("left","bottom"),default.units="native",gp=gpar(col=NA,fill=adjustcolor(gpal[c("LH","HH","LL","HL")],.082),lwd=0.72,linejoin="mitre"))
grid.segments(xa,yt,xa,yb,default.units="native",gp=gpar(col=ink,lwd=.82,lty=1,lineend="butt"))
grid.segments(xa,yb,xb,yb,default.units="native",gp=gpar(col=ink,lwd=.82,lty=1,lineend="butt"))
grid.segments(midX,yt,midX,yb,default.units="native",gp=gpar(col=ink,lwd=.68,lty=2,lineend="butt"))
grid.segments(xa,midY,xb,midY,default.units="native",gp=gpar(col=ink,lwd=.68,lty=2,lineend="butt"))
at<-c(0,1,10,100,500)
grid.segments(xa-.8,yb-log1p(at)/log(560)*(yb-yt),xa,yb-log1p(at)/log(560)*(yb-yt),default.units="native",gp=gpar(col="#000000",lwd=0.72,lty=1,lineend="butt"))
grid.text(at,x=unit(xa-1.28,"native"),y=unit(yb-log1p(at)/log(560)*(yb-yt),"native"),just="right",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=6.96,fontface=1))
xt<-c(0,1,5,15,40)
grid.segments(xa+log1p(xt)/log(44)*(xb-xa),yb,xa+log1p(xt)/log(44)*(xb-xa),yb+.8,default.units="native",gp=gpar(col="#000000",lwd=0.72,lty=1,lineend="butt"))
grid.text(xt,x=unit(xa+log1p(xt)/log(44)*(xb-xa),"native"),y=unit(yb+2.94,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.07,fontface=1))
grid.circle(xx,yy,r=unit(.8,"mm"),default.units="native",gp=gpar(col=ink,fill=adjustcolor(gpal[p$tissuePair],.87),lwd=.42))
grid.text("ADAM12+ F3",x=unit(2.34,"native"),y=unit(88.02,"native"),just="centre",rot=90,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.54,fontface=1))
grid.text("ISG15+ M4",x=unit(32.22,"native"),y=unit(112.3,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.65,fontface=1))
grid.text("F",x=unit(54.61,"native"),y=unit(58+0.5,"native"),just=c("left","top"),rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=18,fontface=1))
grid.text("Pathological response",x=unit(81.75,"native"),y=unit(58+3.9,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=8.85,fontface=1))
d<-direct$cc[study=="All"&definition=="tissuePair"][match(names(gpal),status)]
grid.text(sprintf("M4 / ADAM12+ F3    P = %.3f",d$p[1]),x=unit(79.5,"native"),y=unit(68.23,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.22,fontface=1))
xa<-65.25;yb<-104.13
grid.segments(xa,73.61,xa,yb,default.units="native",gp=gpar(col=ink,lwd=.82,lty=1,lineend="butt"))
grid.segments(xa,yb,103.89,yb,default.units="native",gp=gpar(col=ink,lwd=.82,lty=1,lineend="butt"))
at<-0:4*25
grid.segments(xa-.8,yb-.299*at,xa,yb-.299*at,default.units="native",gp=gpar(col="#000000",lwd=0.72,lty=1,lineend="butt"))
grid.text(at,x=unit(xa-1.28,"native"),y=unit(yb-.299*at,"native"),just="right",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.01,fontface=1))
grid.text("NMPR (%)",x=unit(56.64,"native"),y=unit(88.66,"native"),just="centre",rot=90,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.58,fontface=1))
xx<-70.52+9.36*0:3
grid.rect(xx-3.12,yb-29.9*d$rate,width=6.24,height=29.9*d$rate,just=c("left","bottom"),default.units="native",gp=gpar(col=ink,fill=gpal,lwd=.67,linejoin="mitre"))
grid.segments(xx,yb-29.9*d$lo,xx,yb-29.9*d$hi,default.units="native",gp=gpar(col=ink,lwd=.8,lty=1,lineend="butt"))
grid.segments(xx-1.2,yb-29.9*d$lo,xx+1.2,yb-29.9*d$lo,default.units="native",gp=gpar(col=ink,lwd=.8,lty=1,lineend="butt"))
grid.segments(xx-1.2,yb-29.9*d$hi,xx+1.2,yb-29.9*d$hi,default.units="native",gp=gpar(col=ink,lwd=.8,lty=1,lineend="butt"))
grid.text(sprintf("%.1f",100*d$rate),x=unit(xx,"native"),y=unit(yb-29.9*d$hi-2.07,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.06,fontface=1))
grid.text(names(gpal),x=unit(xx,"native"),y=unit(107.71,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.27,fontface=1))
grid.text(paste0(d$nNM,"/",d$n),x=unit(xx,"native"),y=unit(112.2,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.04,fontface=1))
for(i in 1:2){
 x0<-c(105.6,157.16)[i];g8<-c("ECM","zCD8A")[i]
 grid.text(c("G","H")[i],x=unit(x0,"native"),y=unit(58+0.5,"native"),just=c("left","top"),rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=18,fontface=1))
 grid.text(c("Matrix expression","CD8A expression")[i],x=unit(x0+28.01,"native"),y=unit(58+3.9,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=9.17,fontface=1))
 pv<-tissue$lab[score==g8,global]
 grid.text(paste("M4 / ADAM12+ F3   ",if(pv<.001)"P < 0.001" else sprintf("P = %.3f",pv)),x=unit(x0+25.55,"native"),y=unit(68.23,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.17,fontface=1))
 xa<-x0+10.43;yb<-104.14
 grid.segments(xa,72.1,xa,yb,default.units="native",gp=gpar(col=ink,lwd=.79,lty=1,lineend="butt"))
 grid.segments(xa,yb,x0+50.64,yb,default.units="native",gp=gpar(col=ink,lwd=.79,lty=1,lineend="butt"))
 at<-(-2):2
 grid.segments(xa-.8,88.12-at*7.76,xa,88.12-at*7.76,default.units="native",gp=gpar(col="#000000",lwd=0.72,lty=1,lineend="butt"))
 grid.text(sub("^-","−",at),x=unit(xa-1.28,"native"),y=unit(88.12-at*7.76,"native"),just="right",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.1,fontface=1))
 grid.text(c("ECM score (SD)","CD8A rank (SD)")[i],x=unit(x0+2.22,"native"),y=unit(88.12,"native"),just="centre",rot=90,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.54,fontface=1))
 for(j in 1:4){
  xx<-xa+5.19+(j-1)*9.85
  vv<-h[tissuePair==names(gpal)[j],get(g8)]
  bb<-88.12-7.76*boxplot.stats(vv)$stats
  grid.segments(xx,bb[1],xx,bb[5],default.units="native",gp=gpar(col=ink,lwd=.72,lty=1,lineend="butt"))
  grid.rect(xx-2.94,bb[4],width=5.88,height=bb[2]-bb[4],just=c("left","bottom"),default.units="native",gp=gpar(col=ink,fill=adjustcolor(gpal[j],.27),lwd=.76,linejoin="mitre"))
  grid.circle(xx+runif(length(vv),-2.48,2.48),88.12-7.76*vv,r=unit(.692,"mm"),default.units="native",gp=gpar(col=ink,fill=adjustcolor(gpal[j],.84),lwd=.37))
  grid.segments(xx-2.94,bb[3],xx+2.94,bb[3],default.units="native",gp=gpar(col=ink,lwd=1.16,lty=1,lineend="butt"))
  grid.text(names(gpal)[j],x=unit(xx,"native"),y=unit(107.71,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.27,fontface=1))
  grid.text(length(vv),x=unit(xx,"native"),y=unit(112.2,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.07,fontface=1))
 }
 grid.text("n",x=unit(xa-1.7,"native"),y=unit(112.2,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.11,fontface=1))
}
grid.text("I",x=unit(1.17,"native"),y=unit(116.1+0.5,"native"),just=c("left","top"),rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=18,fontface=1))
grid.text("Tissue readouts",x=unit(26.2,"native"),y=unit(116.1+3.9,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=9.24,fontface=1))
grid.text("Cell fractions   ·   Spearman ρ",x=unit(23.98,"native"),y=unit(126.15,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.26,fontface=1))
pal8<-colorRampPalette(c("#57B8CC","#FFFFFF","#F8E288","#E37632"))(201)
tx<-22.76+9.56*(0:2)
grid.text(c("M4","A+F3","CD8"),x=unit(tx,"native"),y=unit(131.09,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.25,fontface=1))
tg<-c("mT","fT","cd8All")
yy<-133.68+(0:5)*5.24
scn<-c("Mast","Fprog","Pair","ECM","zCD8A","Balance")
grid.text(c("Mast","A + C","V + I","ECM","CD8A","ECM−CD8A"),x=unit(16.96,"native"),y=unit(yy+2.62,"native"),just="right",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=6.96,fontface=1))
for(k in 1:3){
 val<-tissue$r[trial=="Full"&true==tg[k]][match(scn,score),rho]
 grid.rect(tx[k]-4.78,yy,width=9.56,height=5.24,just=c("left","bottom"),default.units="native",gp=gpar(col=NA,fill=pal8[pmax(1,pmin(201,round(70+130*val)+1))],lwd=0.72,linejoin="mitre"))
 grid.text(sub("^-","−",sprintf("%.2f",val)),x=unit(tx[k],"native"),y=unit(yy+2.62,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=6.94,fontface=1))
}
grid.rect(17.98,133.68,width=28.68,height=31.44,just=c("left","bottom"),default.units="native",gp=gpar(col=ink,fill=NA,lwd=.76,linejoin="mitre"))
grid.text("66 paired pseudobulks",x=unit(24.08,"native"),y=unit(169.77,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.18,fontface=1))
grid.text("J",x=unit(48.51,"native"),y=unit(116.1+0.5,"native"),just=c("left","top"),rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=18,fontface=1))
grid.text("LUAD mortality",x=unit(78.98,"native"),y=unit(116.1+3.9,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=9.24,fontface=1))
fe<-c("Mast","zADAM12","zCOL11A1","F3","Pair","ECM","zCD8A","Balance")
d<-st$REML[series=="LUAD"&ep=="OS"][match(fe,model)]
yl<-131.14+4.49*0:7
grid.text(c("Score","95% CI","HR","P"),x=unit(c(57.24,75.72,89.5,99.79),"native"),y=unit(126.3,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.16,fontface=1))
grid.rect(65.81,128.55,width=19.25,height=36.44,just=c("left","bottom"),default.units="native",gp=gpar(col=ink,fill=NA,lwd=.74,linejoin="mitre"))
grid.segments(75.72,128.55,75.72,164.99,default.units="native",gp=gpar(col=ink,lwd=.55,lty=2,lineend="butt"))
grid.text(c("Mast","ADAM12","COL11A1","A + C","V + I","ECM","CD8A","ECM−CD8A"),x=unit(64.96,"native"),y=unit(yl,"native"),just="right",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=6.87,fontface=1))
grid.segments(75.72+log(d$lo)*24.42,yl,75.72+log(d$hi)*24.42,yl,default.units="native",gp=gpar(col=ink,lwd=.86,lty=1,lineend="butt"))
grid.circle(75.72+log(d$hr)*24.42,yl,r=unit(.96,"mm"),default.units="native",gp=gpar(col=ink,fill=c(teal,purple,purple,purple,navy,orange,blue,red),lwd=.43))
grid.text(sprintf("%.2f",d$hr),x=unit(89.49,"native"),y=unit(yl,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.05,fontface=1))
grid.text(ifelse(d$p<.001,"<0.001",sprintf("%.3f",d$p)),x=unit(99.57,"native"),y=unit(yl,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=6.88,fontface=1))
at<-c(.75,1,1.3)
grid.segments(75.72+log(at)*24.42,164.99,75.72+log(at)*24.42,164.99+.8,default.units="native",gp=gpar(col="#000000",lwd=0.72,lty=1,lineend="butt"))
grid.text(c("0.75","1","1.3"),x=unit(75.72+log(at)*24.42,"native"),y=unit(164.99+2.94,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=6.71,fontface=1))
grid.text("8 studies   ·   Random effects",x=unit(75.81,"native"),y=unit(171.77,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.04,fontface=1))
defs<-data.table(tag=c("K","L","O","P"),x=c(105.04,157.29,100.41,155.2),pw=c(51.06,51.12,54,54.28),y=c(116.1,116.1,174.21,174.21),title=c("LUAD · OS","LUAD · OS","OAK · OS","OAK · PFS"),pop=c("LUAD","LUAD","OAK","OAK"),endp=c("OS","OS","OS","PFS"),feat=c("F3","Balance","joint","joint"),last=c(96,96,24,24))
kmAnn<-list()
for(i in 1:nrow(defs)){
 aa<-defs[i];x0<-aa$x;y0<-aa$y;pw<-aa$pw
 ep0<-aa$endp;nm<-aa$pop;f<-aa$feat;four<-f=="joint";end<-aa$last
 cols<-if(four)gc4 else gc2
 if(four){
  fitline<-t8$out[cohort==nm&ep==ep0&model=="jointGroups"&endsWith(term,"HL")]
  pv<-u8$qs[cohort==nm&ep==ep0,p][1]
  a<-u8$qq[cohort==nm&ep==ep0];rr<-u8$qr[cohort==nm&ep==ep0]
 }else{
  fitline<-t8$scores[cohort==nm&ep==ep0&feature==f]
  pv<-fitline$p
  a<-t8$km[cohort==nm&ep==ep0&feature==f];rr<-t8$risk[cohort==nm&ep==ep0&feature==f]
 }
 varlab<-switch(f,F3="ADAM12 + COL11A1",M4IFN="Tissue IFN",Mast="Mast abundance",Pair="VCAN + ITGB1",ECM="ECM",joint="Four groups",Balance="ECM−CD8A")
 grid.text(aa$tag,x=unit(x0,"native"),y=unit(y0+0.5,"native"),just=c("left","top"),rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=18,fontface=1))
 grid.text(aa$title,x=unit(x0+pw*.56,"native"),y=unit(y0+3.9,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=9.1,fontface=1))
 stopifnot(nrow(fitline)==1L, sum(rr[time==0,n])==fitline$n)
 ptxt<-if(pv<.001)"P < 0.001" else sprintf("P = %.3f",pv)
 countTxt<-sprintf("n = %d   ·   %d events",fitline$n,fitline$events)
 hdr<-if(four)paste0(countTxt,"     Global ",ptxt) else paste0(varlab,"    ",ptxt)
 grid.text(hdr,x=unit(x0+pw*.525,"native"),y=unit(y0+10.1,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.17,fontface=1))
 xa<-x0+11.38;wid<-pw-14.12;yt<-y0+13.8;ht<-if(four)21.02 else 26.22
 tick<-seq(0,end,length.out=5);xs<-xa+tick*wid/end
 if(!four){
  for(m in names(cols)){
   da<-a[group==m&time<=end]
   xx<-xa+da$time*wid/end
   xx2<-c(xx[-1],xa+wid*min(1,max(a[group==m,time])/end))
   xx3<-as.vector(rbind(xx,xx2))
   top<-rep(yt+ht*(1-da$hi),each=2)
   bot<-rep(yt+ht*(1-da$lo),each=2)
   grid.polygon(x=c(xx3,rev(xx3)),y=c(top,rev(bot)),default.units="native",gp=gpar(fill=adjustcolor(cols[m],.113),col=NA))
  }
 }
 grid.segments(xa,yt,xa,yt+ht,default.units="native",gp=gpar(col=ink,lwd=.86,lty=1,lineend="butt"))
 grid.segments(xa,yt+ht,xa+wid,yt+ht,default.units="native",gp=gpar(col=ink,lwd=.86,lty=1,lineend="butt"))
 at<-if(four)c(0,50,100) else c(0,25,50,75,100)
 grid.segments(xa-.8,yt+ht-at*ht/100,xa,yt+ht-at*ht/100,default.units="native",gp=gpar(col="#000000",lwd=0.72,lty=1,lineend="butt"))
 grid.text(at,x=unit(xa-1.28,"native"),y=unit(yt+ht-at*ht/100,"native"),just="right",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=6.99,fontface=1))
 grid.segments(xs,yt+ht,xs,yt+ht+.8,default.units="native",gp=gpar(col="#000000",lwd=0.72,lty=1,lineend="butt"))
 grid.text(tick,x=unit(xs,"native"),y=unit(yt+ht+2.94,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=6.95,fontface=1))
 for(m in names(cols)){
  da<-a[group==m&time<=end]
  xx<-xa+da$time*wid/end; yy<-yt+ht*(1-da$surv)
  prev<-c(yy[1],head(yy,-1))
  xx2<-c(xx[-1],xa+wid*min(1,max(a[group==m,time])/end))
  grid.segments(xx,yy,xx2,yy,default.units="native",gp=gpar(col=cols[m],lwd=1.35,lty=1,lineend="butt"))
  grid.segments(xx,prev,xx,yy,default.units="native",gp=gpar(col=cols[m],lwd=1.35,lty=1,lineend="butt"))
  ix<-da$nc>0
  if(any(ix)){
   grid.segments(xx[ix],yy[ix]-.435,xx[ix],yy[ix]+.435,default.units="native",gp=gpar(col=cols[m],lwd=.76,lty=1,lineend="butt"))
  }
  rowi<-match(m,names(cols))-1
  yb<-if(four)y0+41.92+rowi*4.03 else y0+48.11+rowi*4.51
  ro<-rr[group==m&time%in%tick][order(time)]
  stopifnot(nrow(ro)==5L)
  grid.rect(x0+0.61,yb-1.17,width=1.43,height=2.34,just=c("left","bottom"),default.units="native",gp=gpar(col=NA,fill=cols[m],lwd=0.72,linejoin="mitre"))
  grid.text(m,x=unit(x0+5.01,"native"),y=unit(yb,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=6.73,fontface=1))
  grid.text(ro$n,x=unit(xs,"native"),y=unit(yb,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=6.93,fontface=1))
 }
 topRight<-ep0=="PFS"
 annX<-if(topRight)xa+wid-.42 else xa+1.48
 annY<-if(topRight)yt+2.27 else yt+ht-5.68
 annJust<-if(topRight)"right" else "left"
 lineA<-if(four)"HL vs LH" else sprintf("n=%d, %d events",fitline$n,fitline$events)
 lineB<-sprintf("HR %.2f (%.2f–%.2f)",fitline$hr,fitline$lo,fitline$hi)
 grid.text(lineA,x=unit(annX,"native"),y=unit(annY,"native"),just=annJust,rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.02,fontface=1))
 grid.text(lineB,x=unit(annX,"native"),y=unit(annY+3.36,"native"),just=annJust,rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.22,fontface=1))
 kmAnn[[i]]<-data.table(panel=aa$tag,cohort=nm,endpoint=ep0,score=f,n=fitline$n,events=fitline$events,contrast=if(four)"HL vs LH (4-group Cox)" else "High vs Low",hr=fitline$hr,ci95_low=fitline$lo,ci95_high=fitline$hi,logrank_scope=if(four)"global (4 groups)" else "2 groups",logrank_p=pv,header=hdr,annotation_1=lineA,annotation_2=lineB)
}
fwrite(rbindlist(kmAnn),"tables/18_主图KM标注.csv",bom=TRUE)

grid.text("M",x=unit(1.17,"native"),y=unit(174.21+0.5,"native"),just=c("left","top"),rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=18,fontface=1))
grid.text("OAK survival",x=unit(28.56,"native"),y=unit(174.21+3.9,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=9.13,fontface=1))
ff<-c("Mast","F3","Pair","ECM","zCD8A","Balance")
grid.text(c("Score","95% CI","HR","P"),x=unit(c(9.77,25.36,38.51,47.93),"native"),y=unit(184.82,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.05,fontface=1))
grid.rect(17.52,187.39,width=16.29,height=35.21,just=c("left","bottom"),default.units="native",gp=gpar(col=ink,fill=NA,lwd=.73,linejoin="mitre"))
grid.segments(25.79,187.39,25.79,222.6,default.units="native",gp=gpar(col=ink,lwd=.56,lty=2,lineend="butt"))
for(k in 1:2){
 d<-st$Cox[cohort=="OAK"&model%in%ff&ep==c("OS","PFS")[k]][match(ff,model)]
 yy<-189.03+(0:5)*5.94+(k-1)*2.49
 if(k==1){
  grid.text(c("Mast","A + C","V + I","ECM","CD8A","ECM−CD8A"),x=unit(16.66,"native"),y=unit(yy+1.22,"native"),just="right",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=6.79,fontface=1))
 }
 grid.segments(25.79+log(d$lo)*19.2,yy,25.79+log(d$hi)*19.2,yy,default.units="native",gp=gpar(col=ink,lwd=.76,lty=1,lineend="butt"))
 grid.circle(25.79+log(d$hr)*19.2,yy,r=unit(.847,"mm"),default.units="native",gp=gpar(col=ink,fill=c(purple,orange)[k],lwd=.43))
 grid.text(sprintf("%.2f",d$hr),x=unit(38.52,"native"),y=unit(yy,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=6.94,fontface=1))
 grid.text(ifelse(d$p<.001,"<0.001",sprintf("%.3f",d$p)),x=unit(47.87,"native"),y=unit(yy,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=6.79,fontface=1))
}
at<-c(.7,1,1.4)
grid.segments(25.79+log(at)*19.2,222.6,25.79+log(at)*19.2,222.6+.8,default.units="native",gp=gpar(col="#000000",lwd=0.72,lty=1,lineend="butt"))
grid.text(at,x=unit(25.79+log(at)*19.2,"native"),y=unit(222.6+2.94,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=6.82,fontface=1))
grid.circle(c(15.6,30.3),229.02,r=unit(.89,"mm"),default.units="native",gp=gpar(col="#000000",fill=c(purple,orange),lwd=0.45))
grid.text(c("OS","PFS"),x=unit(c(17.78,32.47),"native"),y=unit(229.02,"native"),just="left",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.05,fontface=1))
pushViewport(viewport(x=0,y=unit(58.11,"native"),width=unit(210,"mm"),height=unit(297,"mm"),just=c("left","top"),xscale=c(0,210),yscale=c(297,0)))
grid.text("N",x=unit(52.01,"native"),y=unit(116.1+0.5,"native"),just=c("left","top"),rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=18,fontface=1))
grid.text("OAK response",x=unit(78.72,"native"),y=unit(116.1+3.9,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=9.17,fontface=1))
d<-t8$mr[cohort=="OAK"&feature=="joint"][match(names(gc4),level)]
grid.text(sprintf("n = %d    P = %.3f",sum(d$n),d$p[1]),x=unit(75.4,"native"),y=unit(126.25,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.35,fontface=1))
grid.segments(61.98,129.91,61.98,161.62,default.units="native",gp=gpar(col=ink,lwd=.86,lty=1,lineend="butt"))
grid.segments(61.98,161.62,98.75,161.62,default.units="native",gp=gpar(col=ink,lwd=.86,lty=1,lineend="butt"))
at<-0:4*10
grid.segments(61.98-.8,161.62-at*.748,61.98,161.62-at*.748,default.units="native",gp=gpar(col="#000000",lwd=0.72,lty=1,lineend="butt"))
grid.text(at,x=unit(61.98-1.28,"native"),y=unit(161.62-at*.748,"native"),just="right",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.03,fontface=1))
grid.text("Responders (%)",x=unit(54.22,"native"),y=unit(145.82,"native"),just="centre",rot=90,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.29,fontface=1))
xx<-66.67+0:3*9.18
grid.rect(xx-2.97,161.62-d$rate*74.8,width=5.94,height=d$rate*74.8,just=c("left","bottom"),default.units="native",gp=gpar(col=ink,fill=gc4,lwd=.62,linejoin="mitre"))
grid.segments(xx,161.62-d$lo*74.8,xx,161.62-d$hi*74.8,default.units="native",gp=gpar(col=ink,lwd=.76,lty=1,lineend="butt"))
grid.segments(xx-1.42,161.62-d$lo*74.8,xx+1.42,161.62-d$lo*74.8,default.units="native",gp=gpar(col=ink,lwd=.76,lty=1,lineend="butt"))
grid.segments(xx-1.42,161.62-d$hi*74.8,xx+1.42,161.62-d$hi*74.8,default.units="native",gp=gpar(col=ink,lwd=.76,lty=1,lineend="butt"))
grid.text(sprintf("%.1f",100*d$rate),x=unit(xx,"native"),y=unit(159.26-d$hi*74.8,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.1,fontface=1))
grid.text(d$level,x=unit(xx,"native"),y=unit(164.95,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.29,fontface=1))
grid.text(paste0(d$r,"/",d$n),x=unit(xx,"native"),y=unit(169.21,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=6.85,fontface=1))
popViewport()
pushViewport(viewport(x=unit(-159.83,"native"),y=unit(57.27,"native"),width=unit(210,"mm"),height=unit(297,"mm"),just=c("left","top"),xscale=c(0,210),yscale=c(297,0)))
grid.text("Q",x=unit(161.07,"native"),y=unit(174.21+0.5,"native"),just=c("left","top"),rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=18,fontface=1))
grid.text("OAK survival time",x=unit(187.81,"native"),y=unit(174.21+3.9,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=9.02,fontface=1))
grid.text("ECM−CD8A  ·  RMST (mo)",x=unit(185.53,"native"),y=unit(184.57,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.16,fontface=1))
d<-u8$rmst[cohort=="OAK"]
for(j in 1:2){
 yy<-189.72+(j-1)*20.92
 grid.text(c("OS to 24 months","PFS to 12 months")[j],x=unit(185.59,"native"),y=unit(yy,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.63,fontface=1))
 va<-c(d$low[j],d$high[j]);yl<-yy+c(4.59,9.96)
 grid.text(c("Low","High"),x=unit(169.72,"native"),y=unit(yl,"native"),just="right",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.13,fontface=1))
 grid.rect(170.96,yl-1.89,width=va*27.37/16,height=3.78,just=c("left","bottom"),default.units="native",gp=gpar(col=ink,fill=gc2,lwd=.56,linejoin="mitre"))
 grid.text(sprintf("%.2f",va),x=unit(172.09+va*27.37/16,"native"),y=unit(yl,"native"),just="left",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.13,fontface=1))
 grid.text(sprintf("Δ = %+.2f    %s",d$d[j],if(d$p[j]<.001)"P < 0.001" else sprintf("P = %.3f",d$p[j])),x=unit(185.59,"native"),y=unit(yy+15.17,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.25,fontface=1))
}

popViewport()
for(j in 2:3){
 x0<-c(1.24,53.26,104.79)[j];y0<-231.48
 grid.text(c("Q","R","S")[j],x=unit(x0,"native"),y=unit(y0+0.5,"native"),just=c("left","top"),rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=18,fontface=1))
 grid.text(c("LUAD by stage","NSCLC · OS","NSCLC · PFS")[j],x=unit(x0+28.06,"native"),y=unit(y0+3.9,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=9.16,fontface=1))
 grid.text("ECM−CD8A  ·  HR per SD",x=unit(x0+25.46,"native"),y=unit(241.88,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.11,fontface=1))
 if(j==1){
  d<-u8$staged;lab<-c("I","II","III","IV")
 }else{
  ep0<-c("OS","PFS")[j-1]
  d<-rbindlist(list(t8$out[cohort%in%c("OAK","POPLAR","SU2C")&model=="Balance"&ep==ep0],t8$ma[series=="NSCLC"&ep==ep0&model=="Balance"]),fill=TRUE)
  ad<-fread("tables/04_SU2C肺腺癌亚组.csv")[feature=="Balance"&endpoint==ep0]
  d<-rbindlist(list(d,ad),fill=TRUE)
  lab<-c("OAK","POPLAR","SU2C","All 569","LUAD*")
 }
 yy<-if(j==1)252.32+(0:3)*8.01 else 251.87+(0:4)*6.23
 grid.text(c(if(j==1)"Stage" else "Study","95% CI","HR","P"),x=unit(c(x0+7.29,x0+21.97,x0+35.54,x0+45.23),"native"),y=unit(246.84,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.12,fontface=1))
 if(j>1){
  grid.rect(x0+.12,yy[4]-2.85,width=50.13,height=5.70,just=c("left","bottom"),default.units="native",gp=gpar(col=NA,fill="#FFF0BF",lwd=0.72,linejoin="mitre"))
 }
 grid.text(lab,x=unit(x0+13.24,"native"),y=unit(yy,"native"),just="right",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=6.92,fontface=1))
 xmid<-if(j==1)x0+21.5 else x0+18.02
 fac<-if(j==1)11.45 else 23.7
 grid.rect(x0+14.21,249.22,width=16.52,height=30.31,just=c("left","bottom"),default.units="native",gp=gpar(col=ink,fill=NA,lwd=.76,linejoin="mitre"))
 grid.segments(xmid,249.22,xmid,279.53,default.units="native",gp=gpar(col=ink,lwd=.57,lty=2,lineend="butt"))
 grid.segments(xmid+log(d$lo)*fac,yy,xmid+log(d$hi)*fac,yy,default.units="native",gp=gpar(col=ink,lwd=.83,lty=1,lineend="butt"))
 grid.circle(xmid+log(d$hr)*fac,yy,r=unit(1.07,"mm"),default.units="native",gp=gpar(col=ink,fill=if(j==1)c(teal,teal,teal,teal) else c(teal,teal,teal,red,purple),lwd=.46))
 grid.text(sprintf("%.2f",d$hr),x=unit(x0+35.39,"native"),y=unit(yy,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.12,fontface=1))
 grid.text(ifelse(d$p<.001,"<0.001",sprintf("%.3f",d$p)),x=unit(x0+45.33,"native"),y=unit(yy,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=6.84,fontface=1))
 at<-if(j==1)c(.6,1,2) else c(1,1.5)
 grid.segments(xmid+log(at)*fac,279.53,xmid+log(at)*fac,279.53+.8,default.units="native",gp=gpar(col="#000000",lwd=0.72,lty=1,lineend="butt"))
 grid.text(at,x=unit(xmid+log(at)*fac,"native"),y=unit(279.53+2.94,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=6.95,fontface=1))
 grid.text(if(j==1)"1,082 with TNM stage" else "* SU2C LUAD subset (n = 95)",x=unit(x0+25.32,"native"),y=unit(286.76,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.12,fontface=1))
}
grid.text("T",x=unit(156.44,"native"),y=unit(231.48+0.5,"native"),just=c("left","top"),rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=18,fontface=1))
grid.text("Response by study",x=unit(185.33,"native"),y=unit(231.48+3.9,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=9.1,fontface=1))
grid.text("ECM−CD8A groups",x=unit(182.62,"native"),y=unit(241.86,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.33,fontface=1))
grid.segments(166.73,246.65,166.73,276.21,default.units="native",gp=gpar(col=ink,lwd=.85,lty=1,lineend="butt"))
grid.segments(166.73,276.21,208.44,276.21,default.units="native",gp=gpar(col=ink,lwd=.85,lty=1,lineend="butt"))
at<-0:3*20
grid.segments(166.73-.8,276.21-.415*at,166.73,276.21-.415*at,default.units="native",gp=gpar(col="#000000",lwd=0.72,lty=1,lineend="butt"))
grid.text(at,x=unit(166.73-1.28,"native"),y=unit(276.21-.415*at,"native"),just="right",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.06,fontface=1))
grid.text("Responders (%)",x=unit(158.79,"native"),y=unit(261.56,"native"),just="centre",rot=90,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.23,fontface=1))
for(i in 1:3){
 nm<-c("OAK","POPLAR","SU2C")[i]
 d<-t8$mr[feature=="half"&cohort==nm][match(c("Low","High"),level)]
 xmid<-173.88+13.55*(i-1);xx<-xmid+c(-2.68,2.68)
 grid.rect(xx-2.29,276.21-41.5*d$rate,width=4.58,height=41.5*d$rate,just=c("left","bottom"),default.units="native",gp=gpar(col=ink,fill=gc2,lwd=.56,linejoin="mitre"))
 grid.segments(xx,276.21-41.5*d$lo,xx,276.21-41.5*d$hi,default.units="native",gp=gpar(col=ink,lwd=.72,lty=1,lineend="butt"))
 grid.segments(xx-1.13,276.21-41.5*d$lo,xx+1.13,276.21-41.5*d$lo,default.units="native",gp=gpar(col=ink,lwd=.72,lty=1,lineend="butt"))
 grid.segments(xx-1.13,276.21-41.5*d$hi,xx+1.13,276.21-41.5*d$hi,default.units="native",gp=gpar(col=ink,lwd=.72,lty=1,lineend="butt"))
 grid.text(sprintf("%.1f",100*d$rate),x=unit(xx,"native"),y=unit(274.25-41.5*d$hi,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=6.49,fontface=1))
 grid.text(nm,x=unit(xmid,"native"),y=unit(279.41,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=6.99,fontface=1))
 grid.text(sprintf("%.3f",d$p[1]),x=unit(xmid,"native"),y=unit(283.03,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=6.94,fontface=1))
}
grid.text("P",x=unit(163.39,"native"),y=unit(283.03,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.05,fontface=1))
grid.rect(c(173.38,188.88),285.46,width=3.32,height=2.12,just=c("left","bottom"),default.units="native",gp=gpar(col=ink,fill=gc2,lwd=.53,linejoin="mitre"))
grid.text(c("Low","High"),x=unit(c(177.75,193.24),"native"),y=unit(286.48,"native"),just="left",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.08,fontface=1))
grid.segments(1.76,289.14,208.08,289.14,default.units="native",gp=gpar(col=ink,lwd=.62,lty=1,lineend="butt"))
grid.text("A + C = ADAM12 + COL11A1    ·    V + I = VCAN + ITGB1    ·    E–H = M4 / ADAM12+ F3    ·    N–P = ECM / CD8A    ·    H = high, L = low",x=unit(105,"native"),y=unit(291.57,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.15,fontface=1))
grid.text("Survival (%) by month with numbers at risk    ·    Group HR (95% CI) on curves    ·    Forest HR per SD    ·    Nominal P values",x=unit(105,"native"),y=unit(295.05,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.08,fontface=1))
popViewport()
invisible(dev.off())
 }
capture.output(list(R=R.version.string, packages=loadedNamespaces()),file="checks/R环境.txt")
}

if(mode%in%c("all","plot")){
 library(grid)
 t8<-readRDS("cache/结果.rds");u8<-readRDS("cache/补充统计.rds");r<-readRDS("cache/评分.rds")
 lu<-rbindlist(r[co],fill=TRUE);oak<-r$OAK
 ink<-"#000000";teal<-"#0F8B88";blue<-"#3283A6";cyan<-"#28B6D1";navy<-"#3E5B85";yellow<-"#F8E288";orange<-"#E37632";red<-"#AA3844";violet<-"#524079";purple<-"#885287";sage<-"#A7BB81";pink<-"#E73F62"
 gc4<-c(LH=blue,HH=teal,LL=orange,HL=red);gc2<-c(Low=blue,High=red)
 f2pal<-colorRampPalette(c("#FFFFFF","#F8E288","#E37632"))(101)
 sepal<-colorRampPalette(c("#F9FBFC","#B4E7E6","#28B6D1"))(101)
 direct<-readRDS("cache/实测病理.rds");tissue<-readRDS("cache/投射.rds")
 p<-tissue$p;h<-tissue$h
 gpal<-c(LL=blue,HL=purple,LH=orange,HH=red)
 cpal<-c("MPR+"=teal,NMPR=red)
 st<-readRDS("cache/M4生存结果.rds")
 for(i in c("km","risk","scores"))t8[[i]]<-rbindlist(list(t8[[i]],st[[i]][cohort=="LUAD"|feature%in%c("Mast","M4IFN","F3")]),fill=TRUE)
 sheetName<-"Figure8_S"
 sheetFolder<-file.path(out,"补充文件")
 xb8<-rbind(c(0,46.85,102.18,155.15,210),c(0,51,104.99,156.25,210),c(0,52.25,104.68,156.93,210),c(0,59,110.99,160.62,210),c(0,52.08,104.29,156.13,210))
 yb8<-c(0,57.03,115.22,173.86,231.05,288.86)
 bounds8<-data.table(panel=c("Full",LETTERS[1:20]),x0=c(0,as.vector(t(xb8[,1:4]))),x1=c(210,as.vector(t(xb8[,2:5]))),y0=c(0,rep(yb8[1:5],each=4)),y1=c(297,rep(yb8[2:6],each=4)))
 fwrite(bounds8,file.path("tables",paste0(sheetName,"_面板边界毫米.csv")),bom=TRUE)
 for(page8 in seq_len(nrow(bounds8))){
  bd8<-bounds8[page8]
  name8<-if(page8==1L)file.path(sheetFolder,paste0(sheetName,".pdf")) else file.path(sheetFolder,"单图",paste0(sheetName,bd8$panel,".pdf"))
  set.seed(9928)
  ww8<-bd8$x1-bd8$x0;hh8<-bd8$y1-bd8$y0
  grDevices::cairo_pdf(name8,width=ww8/25.4,height=hh8/25.4,family="Arial",bg="white",fallback_resolution=600)
  grid.newpage()
  pushViewport(viewport(x=unit(-bd8$x0,"mm"),y=unit(1,"npc")+unit(bd8$y0,"mm"),width=unit(210,"mm"),height=unit(297,"mm"),just=c("left","top"),xscale=c(0,210),yscale=c(297,0)))

std<-readRDS("cache/反卷积.rds");wei<-readRDS("cache/加权反卷积.rds")
grid.text("A",x=unit(1.1,"native"),y=unit(.58+0.5,"native"),just=c("left","top"),rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=18,fontface=1))
grid.text("Transcript origin",x=unit(27.68,"native"),y=unit(.58+3.9,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=9.28,fontface=1))
grid.text("Share of total UMI (%)",x=unit(25.51,"native"),y=unit(10.56,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.41,fontface=1))
gene8<-c("ISG15","STAT1","IFIT3","CPA3","HDC","ADAM12","COL11A1","CD8A")
cells8<-c("M4","Other mast","A+F3","CD8")
xx<-18.62+7.84*0:3
grid.text(c("M4","Rest¹","A+F3","CD8"),x=unit(xx,"native"),y=unit(15.43,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=6.78,fontface=1))
yy<-17.92+4.27*0:7
grid.text(gene8,x=unit(13.8,"native"),y=unit(yy+2.135,"native"),just="right",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=6.87,fontface=1))
for(k in 1:4){
 d<-tissue$src[ct==cells8[k]][match(gene8,gene),percent]
 grid.rect(xx[k]-3.92,yy,width=7.84,height=4.27,just=c("left","bottom"),default.units="native",gp=gpar(col=NA,fill=f2pal[1+round(100*sqrt(d/100))],lwd=0.72,linejoin="mitre"))
 grid.text(ifelse(d<.01,"<0.01",ifelse(d<1,sprintf("%.2f",d),sprintf("%.1f",d))),x=unit(xx[k],"native"),y=unit(yy+2.135,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=6.54,fontface=1))
}
grid.rect(14.7,17.92,width=31.36,height=34.16,just=c("left","bottom"),default.units="native",gp=gpar(col=ink,fill=NA,lwd=.69,linejoin="mitre"))
grid.text("¹ Other mast cells",x=unit(24.28,"native"),y=unit(55.08,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=6.93,fontface=1))
grid.text("B",x=unit(47.4,"native"),y=unit(.58+0.5,"native"),just=c("left","top"),rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=18,fontface=1))
grid.text("Held-out accuracy",x=unit(77.53,"native"),y=unit(.58+3.9,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=9.28,fontface=1))
grid.text("Predicted vs measured  ·  ρ",x=unit(75.68,"native"),y=unit(10.59,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.46,fontface=1))
tg<-c("Mast","M4","F3","Fpos","CD8","M4share","Fshare")
xx<-68.34+9.27*0:3
grid.text(c("Standard","Weighted"),x=unit(c(72.98,91.52),"native"),y=unit(15.34,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.17,fontface=1))
grid.text(rep(c("Pt","Study"),2),x=unit(xx,"native"),y=unit(19.54,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=6.84,fontface=1))
yy<-21.62+(0:6)*4.37
grid.text(c("Mast","M4","F3","A+F3","CD8","M4/Mast","A+/F3"),x=unit(62.8,"native"),y=unit(yy+2.185,"native"),just="right",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=6.9,fontface=1))
for(k in 1:4){
 tab<-if(k<3)std$met else wei$met
 val<-tab[split==rep(c("Patient","Study"),2)[k]][match(tg,target),rho]
 grid.rect(xx[k]-4.635,yy,width=9.27,height=4.37,just=c("left","bottom"),default.units="native",gp=gpar(col=NA,fill=sepal[1+round(100*pmax(0,val))],lwd=0.72,linejoin="mitre"))
 grid.text(sprintf("%.2f",val),x=unit(xx[k],"native"),y=unit(yy+2.185,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.04,fontface=1))
}
grid.rect(63.705,21.62,width=37.08,height=30.59,just=c("left","bottom"),default.units="native",gp=gpar(col=ink,fill=NA,lwd=.75,linejoin="mitre"))
grid.segments(82.245,21.62,82.245,52.21,default.units="native",gp=gpar(col=ink,lwd=.72,lty=1,lineend="butt"))
grid.text("Pt = leave one patient out",x=unit(75.6,"native"),y=unit(55.1,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.03,fontface=1))
for(i in 1:2){
 x0<-c(103.11,156.04)[i]
 t0<-c("M4","Fpos")[i]
 d<-wei$rem[target==t0&split=="Patient"]
 rp<-wei$gap[target==t0&split=="Patient"]
 grid.text(c("C","D")[i],x=unit(x0,"native"),y=unit(.58+0.5,"native"),just=c("left","top"),rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=18,fontface=1))
 grid.text(c("M4 removal","A+F3 removal")[i],x=unit(x0+28.74,"native"),y=unit(.58+3.9,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=9.27,fontface=1))
 grid.text(sprintf("Mean estimate fell by %.1f%%",rp$drop),x=unit(x0+26.87,"native"),y=unit(10.58,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.28,fontface=1))
 xa<-x0+11.67;xb<-x0+48.2;yb<-46.28;yt<-14.42
 at<-list(0:4,seq(0,6,2))[[i]]
 mx<-max(at)
 grid.segments(xa,yt,xa,yb,default.units="native",gp=gpar(col=ink,lwd=.84,lty=1,lineend="butt"))
 grid.segments(xa,yb,xb,yb,default.units="native",gp=gpar(col=ink,lwd=.84,lty=1,lineend="butt"))
 grid.segments(xa,yb,xb,yt,default.units="native",gp=gpar(col=ink,lwd=.71,lty=2,lineend="butt"))
 grid.segments(xa-.8,yb-at/mx*(yb-yt),xa,yb-at/mx*(yb-yt),default.units="native",gp=gpar(col="#000000",lwd=0.72,lty=1,lineend="butt"))
 grid.text(at,x=unit(xa-1.28,"native"),y=unit(yb-at/mx*(yb-yt),"native"),just="right",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.09,fontface=1))
 grid.segments(xa+at/mx*(xb-xa),yb,xa+at/mx*(xb-xa),yb+.8,default.units="native",gp=gpar(col="#000000",lwd=0.72,lty=1,lineend="butt"))
 grid.text(at,x=unit(xa+at/mx*(xb-xa),"native"),y=unit(yb+2.94,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.09,fontface=1))
 grid.circle(xa+d$Observed/mx*(xb-xa),yb-d$ablated/mx*(yb-yt),r=unit(.77,"mm"),default.units="native",gp=gpar(col=ink,fill=adjustcolor(c(purple,orange)[i],.74),lwd=.39))
 grid.text("After removal (%)",x=unit(x0+2.9,"native"),y=unit(30.18,"native"),just="centre",rot=90,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.33,fontface=1))
 grid.text("Original estimate (%)",x=unit(x0+29.56,"native"),y=unit(54.24,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.33,fontface=1))
}

grid.text("E",x=unit(1.17,"native"),y=unit(58+0.5,"native"),just=c("left","top"),rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=18,fontface=1))
grid.text("ADAM12+ fraction",x=unit(27.54,"native"),y=unit(58+3.9,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=9.06,fontface=1))
d<-direct$df[study=="All"&name=="F3a"]
grid.text(sprintf("n = %d    P = %.3f",d$n,d$p),x=unit(25.08,"native"),y=unit(68.33,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.46,fontface=1))
grid.segments(11.84,72.46,11.84,104.16,default.units="native",gp=gpar(col=ink,lwd=.81,lty=1,lineend="butt"))
grid.segments(11.84,104.16,48,104.16,default.units="native",gp=gpar(col=ink,lwd=.81,lty=1,lineend="butt"))
at<-seq(0,100,25)
grid.segments(11.84-.8,104.16-at*.31,11.84,104.16-at*.31,default.units="native",gp=gpar(col="#000000",lwd=0.72,lty=1,lineend="butt"))
grid.text(at,x=unit(11.84-1.28,"native"),y=unit(104.16-at*.31,"native"),just="right",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.1,fontface=1))
grid.text("ADAM12+ / F3 (%)",x=unit(2.55,"native"),y=unit(88.24,"native"),just="centre",rot=90,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.56,fontface=1))
for(i in 1:2){
 xx<-20.65+17.63*(i-1);vv<-p[group==names(cpal)[i]&is.finite(F3a),F3a]
 bb<-104.16-boxplot.stats(vv)$stats*.31
 grid.segments(xx,bb[1],xx,bb[5],default.units="native",gp=gpar(col=ink,lwd=.79,lty=1,lineend="butt"))
 grid.rect(xx-4.17,bb[4],width=8.34,height=bb[2]-bb[4],just=c("left","bottom"),default.units="native",gp=gpar(col=ink,fill=adjustcolor(cpal[i],.22),lwd=.78,linejoin="mitre"))
 grid.circle(xx+runif(length(vv),-3.77,3.77),104.16-.31*vv,r=unit(.78,"mm"),default.units="native",gp=gpar(col=ink,fill=cpal[i],lwd=.39))
 grid.segments(xx-4.17,bb[3],xx+4.17,bb[3],default.units="native",gp=gpar(col=ink,lwd=1.16,lty=1,lineend="butt"))
 grid.text(names(cpal)[i],x=unit(xx,"native"),y=unit(107.71,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.32,fontface=1))
 grid.text(paste0("n = ",length(vv)),x=unit(xx,"native"),y=unit(112.16,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.09,fontface=1))
}
grid.text("F",x=unit(52.0,"native"),y=unit(58+0.5,"native"),just=c("left","top"),rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=18,fontface=1))
grid.text("Lineage groups",x=unit(81.75,"native"),y=unit(58+3.9,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=8.85,fontface=1))
d<-direct$cc[study=="All"&definition=="pair"][match(names(gpal),status)]
grid.text(sprintf("Within lineages    P = %.3f",d$p[1]),x=unit(79.5,"native"),y=unit(68.23,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.22,fontface=1))
xa<-65.25;yb<-104.13
grid.segments(xa,73.61,xa,yb,default.units="native",gp=gpar(col=ink,lwd=.82,lty=1,lineend="butt"))
grid.segments(xa,yb,103.89,yb,default.units="native",gp=gpar(col=ink,lwd=.82,lty=1,lineend="butt"))
at<-0:4*25
grid.segments(xa-.8,yb-.299*at,xa,yb-.299*at,default.units="native",gp=gpar(col="#000000",lwd=0.72,lty=1,lineend="butt"))
grid.text(at,x=unit(xa-1.28,"native"),y=unit(yb-.299*at,"native"),just="right",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.01,fontface=1))
grid.text("NMPR (%)",x=unit(56.64,"native"),y=unit(88.66,"native"),just="centre",rot=90,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.58,fontface=1))
xx<-70.52+9.36*0:3
grid.rect(xx-3.12,yb-29.9*d$rate,width=6.24,height=29.9*d$rate,just=c("left","bottom"),default.units="native",gp=gpar(col=ink,fill=gpal,lwd=.67,linejoin="mitre"))
grid.segments(xx,yb-29.9*d$lo,xx,yb-29.9*d$hi,default.units="native",gp=gpar(col=ink,lwd=.8,lty=1,lineend="butt"))
grid.segments(xx-1.2,yb-29.9*d$lo,xx+1.2,yb-29.9*d$lo,default.units="native",gp=gpar(col=ink,lwd=.8,lty=1,lineend="butt"))
grid.segments(xx-1.2,yb-29.9*d$hi,xx+1.2,yb-29.9*d$hi,default.units="native",gp=gpar(col=ink,lwd=.8,lty=1,lineend="butt"))
grid.text(sprintf("%.1f",100*d$rate),x=unit(xx,"native"),y=unit(yb-29.9*d$hi-2.07,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.06,fontface=1))
grid.text(names(gpal),x=unit(xx,"native"),y=unit(107.71,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.27,fontface=1))
grid.text(paste0(d$nNM,"/",d$n),x=unit(xx,"native"),y=unit(112.2,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.04,fontface=1))
for(i in 1:2){
 x0<-c(105.6,157.16)[i];g8<-c("pair","tissuePair")[i]
 grid.text(c("G","H")[i],x=unit(x0,"native"),y=unit(58+0.5,"native"),just=c("left","top"),rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=18,fontface=1))
 grid.text(c("Within lineages","All-cell fractions")[i],x=unit(x0+28.01,"native"),y=unit(58+3.9,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=9.17,fontface=1))
 sub<-p[!is.na(get(g8))&is.finite(t1)]
 pv<-kruskal.test(sub$t1,sub[[g8]])$p.value
 grid.text(sprintf("n = %d    P = %.3f",nrow(sub),pv),x=unit(x0+25.55,"native"),y=unit(68.23,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.31,fontface=1))
 xa<-x0+10.43;yb<-104.14
 grid.segments(xa,72.1,xa,yb,default.units="native",gp=gpar(col=ink,lwd=.79,lty=1,lineend="butt"))
 grid.segments(xa,yb,x0+50.64,yb,default.units="native",gp=gpar(col=ink,lwd=.79,lty=1,lineend="butt"))
 at<-0:3*20
 grid.segments(xa-.8,yb-at*.483,xa,yb-at*.483,default.units="native",gp=gpar(col="#000000",lwd=0.72,lty=1,lineend="butt"))
 grid.text(at,x=unit(xa-1.28,"native"),y=unit(yb-at*.483,"native"),just="right",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.1,fontface=1))
 grid.text("Multi-checkpoint T1 (%)",x=unit(x0+2.22,"native"),y=unit(88.12,"native"),just="centre",rot=90,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.38,fontface=1))
 for(j in 1:4){
  xx<-xa+5.19+(j-1)*9.85
  vv<-sub[get(g8)==names(gpal)[j],t1]
  bb<-yb-.483*boxplot.stats(vv)$stats
  grid.segments(xx,bb[1],xx,bb[5],default.units="native",gp=gpar(col=ink,lwd=.72,lty=1,lineend="butt"))
  grid.rect(xx-2.94,bb[4],width=5.88,height=bb[2]-bb[4],just=c("left","bottom"),default.units="native",gp=gpar(col=ink,fill=adjustcolor(gpal[j],.27),lwd=.76,linejoin="mitre"))
  grid.circle(xx+runif(length(vv),-2.48,2.48),yb-.483*vv,r=unit(.72,"mm"),default.units="native",gp=gpar(col=ink,fill=adjustcolor(gpal[j],.84),lwd=.37))
  grid.segments(xx-2.94,bb[3],xx+2.94,bb[3],default.units="native",gp=gpar(col=ink,lwd=1.16,lty=1,lineend="butt"))
  grid.text(names(gpal)[j],x=unit(xx,"native"),y=unit(107.71,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.27,fontface=1))
  grid.text(length(vv),x=unit(xx,"native"),y=unit(112.2,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.07,fontface=1))
 }
 grid.text("n",x=unit(xa-1.7,"native"),y=unit(112.2,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.1,fontface=1))
}
for(i in 1:2){
 x0<-c(1.22,52.82)[i]
 sc8<-c("F3","Balance")[i]
 grid.text(c("I","J")[i],x=unit(x0,"native"),y=unit(116.1+0.5,"native"),just=c("left","top"),rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=18,fontface=1))
 grid.text(c("A + C · LUAD OS","ECM−CD8A · OS")[i],x=unit(x0+27.98,"native"),y=unit(116.1+3.9,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=9.06,fontface=1))
 d<-rbindlist(list(st$Cox[cohort%in%co&ep=="OS"&model==sc8][match(co,cohort)],st$REML[series=="LUAD"&model==sc8]),fill=TRUE)
 yy<-131.6+(0:8)*4.09
 grid.text(c("Study","95% CI","HR","P"),x=unit(x0+c(7.48,24.09,36.74,45.88),"native"),y=unit(126.5,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.05,fontface=1))
 grid.rect(x0+.1,yy[9]-1.99,width=50.95,height=3.98,just=c("left","bottom"),default.units="native",gp=gpar(col=NA,fill="#FFF0BF",lwd=0.72,linejoin="mitre"))
 grid.text(c(co,"Pooled"),x=unit(x0+15.08,"native"),y=unit(yy,"native"),just="right",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=6.84,fontface=1))
 grid.rect(x0+16.24,129.42,width=16.81,height=37.13,just=c("left","bottom"),default.units="native",gp=gpar(col=ink,fill=NA,lwd=.72,linejoin="mitre"))
 grid.segments(x0+22.22,129.42,x0+22.22,166.55,default.units="native",gp=gpar(col=ink,lwd=.56,lty=2,lineend="butt"))
 grid.segments(x0+22.22+log(d$lo)*9.92,yy,x0+22.22+log(d$hi)*9.92,yy,default.units="native",gp=gpar(col=ink,lwd=.77,lty=1,lineend="butt"))
 grid.circle(x0+22.22+log(d$hr)*9.92,yy,r=unit(c(rep(.87,8),1.04),"mm"),default.units="native",gp=gpar(col=ink,fill=c(rep(teal,8),red),lwd=.44))
 grid.text(sprintf("%.2f",d$hr),x=unit(x0+37,"native"),y=unit(yy,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=6.81,fontface=1))
 grid.text(ifelse(d$p<.001,"<0.001",sprintf("%.3f",d$p)),x=unit(x0+46.1,"native"),y=unit(yy,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=6.74,fontface=1))
 at<-c(.7,1,2)
 grid.segments(x0+22.22+log(at)*9.92,166.55,x0+22.22+log(at)*9.92,166.55+.8,default.units="native",gp=gpar(col="#000000",lwd=0.72,lty=1,lineend="butt"))
 grid.text(at,x=unit(x0+22.22+log(at)*9.92,"native"),y=unit(166.55+2.94,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=6.79,fontface=1))
 grid.text(sprintf("Random effects   ·   I² = %.1f%%",d$I2[9]),x=unit(x0+25.36,"native"),y=unit(172.02,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=6.92,fontface=1))
}
defs<-data.table(tag=c("K","L","N","O"),x=c(105.04,157.29,61.66,111.35),pw=c(51.06,51.12,48.97,48.91),y=c(116.1,116.1,174.21,174.21),title=c("LUAD · OS","OAK · PFS","OAK · OS","OAK · PFS"),pop=c("LUAD","OAK","OAK","OAK"),endp=c("OS","PFS","OS","PFS"),feat=c("M4IFN","M4IFN","Balance","Balance"),last=c(96,24,24,24))
kmAnn<-list()
for(i in 1:nrow(defs)){
 aa<-defs[i];x0<-aa$x;y0<-aa$y;pw<-aa$pw
 ep0<-aa$endp;nm<-aa$pop;f<-aa$feat;four<-f=="joint";end<-aa$last
 cols<-if(four)gc4 else gc2
 if(four){
  fitline<-t8$out[cohort==nm&ep==ep0&model=="jointGroups"&endsWith(term,"HL")]
  pv<-u8$qs[cohort==nm&ep==ep0,p][1]
  a<-u8$qq[cohort==nm&ep==ep0];rr<-u8$qr[cohort==nm&ep==ep0]
 }else{
  fitline<-t8$scores[cohort==nm&ep==ep0&feature==f]
  pv<-fitline$p
  a<-t8$km[cohort==nm&ep==ep0&feature==f];rr<-t8$risk[cohort==nm&ep==ep0&feature==f]
 }
 varlab<-switch(f,F3="ADAM12 + COL11A1",M4IFN="Tissue IFN",Mast="Mast abundance",Pair="VCAN + ITGB1",ECM="ECM",joint="Four groups",Balance="ECM−CD8A")
 grid.text(aa$tag,x=unit(x0,"native"),y=unit(y0+0.5,"native"),just=c("left","top"),rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=18,fontface=1))
 grid.text(aa$title,x=unit(x0+pw*.56,"native"),y=unit(y0+3.9,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=9.1,fontface=1))
 stopifnot(nrow(fitline)==1L, sum(rr[time==0,n])==fitline$n)
 ptxt<-if(pv<.001)"P < 0.001" else sprintf("P = %.3f",pv)
 countTxt<-sprintf("n = %d   ·   %d events",fitline$n,fitline$events)
 hdr<-if(four)paste0(countTxt,"     Global ",ptxt) else paste0(varlab,"    ",ptxt)
 grid.text(hdr,x=unit(x0+pw*.525,"native"),y=unit(y0+10.1,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.17,fontface=1))
 xa<-x0+11.38;wid<-pw-14.12;yt<-y0+13.8;ht<-if(four)21.02 else 26.22
 tick<-seq(0,end,length.out=5);xs<-xa+tick*wid/end
 if(!four){
  for(m in names(cols)){
   da<-a[group==m&time<=end]
   xx<-xa+da$time*wid/end
   xx2<-c(xx[-1],xa+wid*min(1,max(a[group==m,time])/end))
   xx3<-as.vector(rbind(xx,xx2))
   top<-rep(yt+ht*(1-da$hi),each=2)
   bot<-rep(yt+ht*(1-da$lo),each=2)
   grid.polygon(x=c(xx3,rev(xx3)),y=c(top,rev(bot)),default.units="native",gp=gpar(fill=adjustcolor(cols[m],.113),col=NA))
  }
 }
 grid.segments(xa,yt,xa,yt+ht,default.units="native",gp=gpar(col=ink,lwd=.86,lty=1,lineend="butt"))
 grid.segments(xa,yt+ht,xa+wid,yt+ht,default.units="native",gp=gpar(col=ink,lwd=.86,lty=1,lineend="butt"))
 at<-if(four)c(0,50,100) else c(0,25,50,75,100)
 grid.segments(xa-.8,yt+ht-at*ht/100,xa,yt+ht-at*ht/100,default.units="native",gp=gpar(col="#000000",lwd=0.72,lty=1,lineend="butt"))
 grid.text(at,x=unit(xa-1.28,"native"),y=unit(yt+ht-at*ht/100,"native"),just="right",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=6.99,fontface=1))
 grid.segments(xs,yt+ht,xs,yt+ht+.8,default.units="native",gp=gpar(col="#000000",lwd=0.72,lty=1,lineend="butt"))
 grid.text(tick,x=unit(xs,"native"),y=unit(yt+ht+2.94,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=6.95,fontface=1))
 for(m in names(cols)){
  da<-a[group==m&time<=end]
  xx<-xa+da$time*wid/end; yy<-yt+ht*(1-da$surv)
  prev<-c(yy[1],head(yy,-1))
  xx2<-c(xx[-1],xa+wid*min(1,max(a[group==m,time])/end))
  grid.segments(xx,yy,xx2,yy,default.units="native",gp=gpar(col=cols[m],lwd=1.35,lty=1,lineend="butt"))
  grid.segments(xx,prev,xx,yy,default.units="native",gp=gpar(col=cols[m],lwd=1.35,lty=1,lineend="butt"))
  ix<-da$nc>0
  if(any(ix)){
   grid.segments(xx[ix],yy[ix]-.435,xx[ix],yy[ix]+.435,default.units="native",gp=gpar(col=cols[m],lwd=.76,lty=1,lineend="butt"))
  }
  rowi<-match(m,names(cols))-1
  yb<-if(four)y0+41.92+rowi*4.03 else y0+48.11+rowi*4.51
  ro<-rr[group==m&time%in%tick][order(time)]
  stopifnot(nrow(ro)==5L)
  grid.rect(x0+0.61,yb-1.17,width=1.43,height=2.34,just=c("left","bottom"),default.units="native",gp=gpar(col=NA,fill=cols[m],lwd=0.72,linejoin="mitre"))
  grid.text(m,x=unit(x0+5.01,"native"),y=unit(yb,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=6.73,fontface=1))
  grid.text(ro$n,x=unit(xs,"native"),y=unit(yb,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=6.93,fontface=1))
 }
 topRight<-ep0=="PFS"
 annX<-if(topRight)xa+wid-.42 else xa+1.48
 annY<-if(topRight)yt+2.27 else yt+ht-5.68
 annJust<-if(topRight)"right" else "left"
 lineA<-if(four)"HL vs LH" else sprintf("n=%d, %d events",fitline$n,fitline$events)
 lineB<-sprintf("HR %.2f (%.2f–%.2f)",fitline$hr,fitline$lo,fitline$hi)
 grid.text(lineA,x=unit(annX,"native"),y=unit(annY,"native"),just=annJust,rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.02,fontface=1))
 grid.text(lineB,x=unit(annX,"native"),y=unit(annY+3.36,"native"),just=annJust,rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.22,fontface=1))
 kmAnn[[i]]<-data.table(panel=aa$tag,cohort=nm,endpoint=ep0,score=f,n=fitline$n,events=fitline$events,contrast=if(four)"HL vs LH (4-group Cox)" else "High vs Low",hr=fitline$hr,ci95_low=fitline$lo,ci95_high=fitline$hi,logrank_scope=if(four)"global (4 groups)" else "2 groups",logrank_p=pv,header=hdr,annotation_1=lineA,annotation_2=lineB)
}
fwrite(rbindlist(kmAnn),"tables/18_补充KM标注.csv",bom=TRUE)

pushViewport(viewport(x=unit(3.55,"native"),y=unit(58.11,"native"),width=unit(210,"mm"),height=unit(297,"mm"),just=c("left","top"),xscale=c(0,210),yscale=c(297,0)))
grid.text("M",x=unit(1.19,"native"),y=unit(116.1+0.5,"native"),just=c("left","top"),rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=18,fontface=1))
grid.text("OAK phenotypes",x=unit(28.63,"native"),y=unit(116.1+3.9,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=9.16,fontface=1))
grid.text("ECM / CD8A   ·   n = 344",x=unit(26.63,"native"),y=unit(126.25,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.39,fontface=1))
dy<-median(oak$ECM);dx<-median(oak$zCD8A)
xt<-c(-1.5,0,1.5);yt<-(-2):2
xb<-31.22+dx*10.17;yb<-145.76-dy*6.42
grid.rect(c(11.65,xb,11.65,xb),c(129.91,129.91,yb,yb),width=c(xb-11.65,50.8-xb,xb-11.65,50.8-xb),height=c(yb-129.91,yb-129.91,161.62-yb,161.62-yb),just=c("left","bottom"),default.units="native",gp=gpar(col=NA,fill=adjustcolor(gc4[c("HL","HH","LL","LH")],.068),lwd=0.72,linejoin="mitre"))
grid.segments(11.65,129.91,11.65,161.62,default.units="native",gp=gpar(col=ink,lwd=.83,lty=1,lineend="butt"))
grid.segments(11.65,161.62,50.8,161.62,default.units="native",gp=gpar(col=ink,lwd=.83,lty=1,lineend="butt"))
grid.segments(31.22+xt*10.17,161.62,31.22+xt*10.17,161.62+.8,default.units="native",gp=gpar(col="#000000",lwd=0.72,lty=1,lineend="butt"))
grid.text(c("−1.5","0","1.5"),x=unit(31.22+xt*10.17,"native"),y=unit(161.62+2.94,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.03,fontface=1))
grid.segments(11.65-.8,145.76-yt*6.42,11.65,145.76-yt*6.42,default.units="native",gp=gpar(col="#000000",lwd=0.72,lty=1,lineend="butt"))
grid.text(sub("^-","−",yt),x=unit(11.65-1.28,"native"),y=unit(145.76-yt*6.42,"native"),just="right",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.08,fontface=1))
grid.text("ECM (SD)",x=unit(3.47,"native"),y=unit(145.81,"native"),just="centre",rot=90,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.55,fontface=1))
grid.text("CD8A (SD)",x=unit(31.13,"native"),y=unit(169.14,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.52,fontface=1))
grid.segments(31.22+dx*10.17,129.91,31.22+dx*10.17,161.62,default.units="native",gp=gpar(col=ink,lwd=.65,lty=2,lineend="butt"))
grid.segments(11.65,145.76-dy*6.42,50.8,145.76-dy*6.42,default.units="native",gp=gpar(col=ink,lwd=.65,lty=2,lineend="butt"))
grid.circle(31.22+oak$zCD8A*10.17,145.76-oak$ECM*6.42,r=unit(.628,"mm"),default.units="native",gp=gpar(col=ink,fill=gc4[oak$joint],lwd=.30))
grid.rect(c(11.87,44.87,11.87,44.87),c(129.83,129.83,158.87,158.87),width=5.78,height=2.62,just=c("left","bottom"),default.units="native",gp=gpar(col=NA,fill=NA,lwd=0.72,linejoin="mitre"))
grid.text(c("HL","HH","LL","LH"),x=unit(c(14.66,47.79,14.66,47.79),"native"),y=unit(c(131.32,131.32,160.20,160.20),"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=6.82,fontface=1))
popViewport()
grid.text("P",x=unit(161.07,"native"),y=unit(174.21+0.5,"native"),just=c("left","top"),rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=18,fontface=1))
grid.text("OAK · Tissue IFN",x=unit(187.93,"native"),y=unit(174.21+3.9,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=9.03,fontface=1))
grid.text("Per SD   ·   95% CI",x=unit(185.39,"native"),y=unit(184.69,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.25,fontface=1))
d<-st$Cox[cohort=="OAK"&model=="M4IFN"]
rs<-st$response[cohort=="OAK"&score=="M4IFN"]
coefs<-c(d$hr,rs$OR)
lows<-c(d$lo,rs$lo);upp<-c(d$hi,rs$hi)
pv<-c(d$p,rs$p)
yy<-194.93+0:2*10.87
grid.rect(163.36,189.15,width=44.36,height=34.31,just=c("left","bottom"),default.units="native",gp=gpar(col=ink,fill=NA,lwd=.8,linejoin="mitre"))
grid.segments(180.1,189.15,180.1,223.46,default.units="native",gp=gpar(col=ink,lwd=.51,lty=2,lineend="butt"))
grid.segments(180.1+log(lows)*31,yy,180.1+log(upp)*31,yy,default.units="native",gp=gpar(col=ink,lwd=.93,lty=1,lineend="butt"))
grid.circle(180.1+log(coefs)*31,yy,r=unit(.96,"mm"),default.units="native",gp=gpar(col=ink,fill=c(teal,orange,purple),lwd=.43))
grid.text(c("OS","PFS","Response"),x=unit(164.35,"native"),y=unit(yy-3.3,"native"),just="left",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.14,fontface=1))
grid.text(sprintf("%s %.2f   P = %.3f",c("HR","HR","OR"),coefs,pv),x=unit(206.73,"native"),y=unit(yy+3.36,"native"),just="right",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.05,fontface=1))
at<-c(.7,1,1.5,2)
grid.segments(180.1+log(at)*31,223.46,180.1+log(at)*31,223.46+.8,default.units="native",gp=gpar(col="#000000",lwd=0.72,lty=1,lineend="butt"))
grid.text(at,x=unit(180.1+log(at)*31,"native"),y=unit(223.46+2.94,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.03,fontface=1))
for(j in 1:2){
 x0<-c(1.14,53.09)[j]
 grid.text(c("Q","R")[j],x=unit(x0,"native"),y=unit(231.48+0.5,"native"),just=c("left","top"),rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=18,fontface=1))
 grid.text(c("LUAD · Adjusted OS","OAK · Joint model")[j],x=unit(x0+28.02,"native"),y=unit(231.48+3.9,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=9.01,fontface=1))
 grid.text(c("n = 1,594   ·   657 deaths","n = 344   ·   Three scores")[j],x=unit(x0+25.8,"native"),y=unit(241.67,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.29,fontface=1))
 grid.text(c("Score","95% CI","HR","P"),x=unit(x0+c(7.86,24.96,37.63,46.73),"native"),y=unit(246.64,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.11,fontface=1))
 for(k in 1:2){
  if(j==1){
   if(k==1)d<-st$Cox[cohort=="LUAD"&model%in%c("adjMast","adjF3","adjBalance")&term!="age"][match(c("Mast","F3","Balance"),term)]
   if(k==2)d<-st$Cox[cohort=="LUAD"&model=="adjClin"&term!="age"]
  }else{
   d<-st$Cox[cohort=="OAK"&ep==c("OS","PFS")[k]&model=="Mast+F3+Balance"]
  }
  yy<-255.49+(0:2)*4.14+(k-1)*17.19
  grid.rect(x0+.28,yy[1]-6.43,width=50.13,height=3.94,just=c("left","bottom"),default.units="native",gp=gpar(col=NA,fill=c("#DFF3F1","#FFF0BF")[k],lwd=0.72,linejoin="mitre"))
  grid.text(if(j==1)c("Individual models","Joint model")[k] else c("Overall survival","Progression-free survival")[k],x=unit(x0+25.39,"native"),y=unit(yy[1]-4.46,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.05,fontface=1))
  grid.text(c("Mast","A + C","ECM−CD8A"),x=unit(x0+16.31,"native"),y=unit(yy,"native"),just="right",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=6.84,fontface=1))
  grid.rect(x0+17.18,yy[1]-1.94,width=15.84,height=12.18,just=c("left","bottom"),default.units="native",gp=gpar(col=ink,fill=NA,lwd=.7,linejoin="mitre"))
  grid.segments(x0+24.32,yy[1]-1.94,x0+24.32,yy[1]+10.24,default.units="native",gp=gpar(col=ink,lwd=.57,lty=2,lineend="butt"))
  grid.segments(x0+24.32+log(d$lo)*16.94,yy,x0+24.32+log(d$hi)*16.94,yy,default.units="native",gp=gpar(col=ink,lwd=.82,lty=1,lineend="butt"))
  grid.circle(x0+24.32+log(d$hr)*16.94,yy,r=unit(.9,"mm"),default.units="native",gp=gpar(col=ink,fill=c(teal,purple,red),lwd=.43))
  grid.text(sprintf("%.2f",d$hr),x=unit(x0+37.42,"native"),y=unit(yy,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.01,fontface=1))
  grid.text(ifelse(d$p<.001,"<0.001",sprintf("%.3f",d$p)),x=unit(x0+46.73,"native"),y=unit(yy,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=6.79,fontface=1))
 }
 at<-c(.75,1,1.5)
 grid.segments(x0+24.32+log(at)*16.94,282.92,x0+24.32+log(at)*16.94,282.92+.8,default.units="native",gp=gpar(col="#000000",lwd=0.72,lty=1,lineend="butt"))
 grid.text(c("0.75","1","1.5"),x=unit(x0+24.32+log(at)*16.94,"native"),y=unit(282.92+2.94,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=6.76,fontface=1))
}
for(i in 1:2){
 x0<-c(104.92,156.73)[i];ep0<-c("OS","PFS")[i]
 grid.text(c("S","T")[i],x=unit(x0,"native"),y=unit(231.48+0.5,"native"),just=c("left","top"),rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=18,fontface=1))
 grid.text(c("A + C · NSCLC OS","A + C · NSCLC PFS")[i],x=unit(x0+28.62,"native"),y=unit(231.48+3.9,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=9.04,fontface=1))
 grid.text("ADAM12 + COL11A1   ·   HR per SD",x=unit(x0+25.55,"native"),y=unit(241.84,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.07,fontface=1))
 d<-rbindlist(list(st$Cox[cohort%in%c("OAK","POPLAR","SU2C")&model=="F3"&ep==ep0],st$REML[series=="NSCLC"&model=="F3"&ep==ep0],st$Cox[cohort=="SU2C_LUAD"&model=="F3"&ep==ep0]),fill=TRUE)
 yy<-251.87+0:4*6.23
 grid.text(c("Study","95% CI","HR","P"),x=unit(x0+c(6.94,22.43,35.73,45.47),"native"),y=unit(246.84,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.08,fontface=1))
 grid.rect(x0+.22,yy[4]-2.85,width=50.09,height=5.7,just=c("left","bottom"),default.units="native",gp=gpar(col=NA,fill="#FFF0BF",lwd=0.72,linejoin="mitre"))
 grid.text(c("OAK","POPLAR","SU2C","All 569","LUAD*"),x=unit(x0+13.36,"native"),y=unit(yy,"native"),just="right",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=6.86,fontface=1))
 grid.rect(x0+14.32,249.22,width=16.66,height=30.31,just=c("left","bottom"),default.units="native",gp=gpar(col=ink,fill=NA,lwd=.75,linejoin="mitre"))
 grid.segments(x0+20.99,249.22,x0+20.99,279.53,default.units="native",gp=gpar(col=ink,lwd=.55,lty=2,lineend="butt"))
 grid.segments(x0+20.99+log(d$lo)*17.44,yy,x0+20.99+log(d$hi)*17.44,yy,default.units="native",gp=gpar(col=ink,lwd=.79,lty=1,lineend="butt"))
 grid.circle(x0+20.99+log(d$hr)*17.44,yy,r=unit(1,"mm"),default.units="native",gp=gpar(col=ink,fill=c(teal,teal,teal,red,purple),lwd=.43))
 grid.text(sprintf("%.2f",d$hr),x=unit(x0+35.61,"native"),y=unit(yy,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.04,fontface=1))
 grid.text(sprintf("%.3f",d$p),x=unit(x0+45.71,"native"),y=unit(yy,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=6.86,fontface=1))
 at<-c(.8,1,1.5)
 grid.segments(x0+20.99+log(at)*17.44,279.53,x0+20.99+log(at)*17.44,279.53+.8,default.units="native",gp=gpar(col="#000000",lwd=0.72,lty=1,lineend="butt"))
 grid.text(at,x=unit(x0+20.99+log(at)*17.44,"native"),y=unit(279.53+2.94,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=6.77,fontface=1))
 grid.text("* SU2C LUAD subset (n = 95)",x=unit(x0+25.49,"native"),y=unit(286.76,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.09,fontface=1))
}
grid.segments(1.76,289.14,208.08,289.14,default.units="native",gp=gpar(col=ink,lwd=.62,lty=1,lineend="butt"))
grid.text("A+F3 = ADAM12+ F3    ·    F–H = M4 / A+F3    ·    M = ECM / CD8A    ·    A + C = ADAM12 + COL11A1    ·    H = high, L = low",x=unit(105,"native"),y=unit(291.57,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.2,fontface=1))
grid.text("Survival (%) by month with numbers at risk    ·    Group HR (95% CI) on curves    ·    Forest estimates per SD    ·    Nominal P values",x=unit(105,"native"),y=unit(295.05,"native"),just="centre",rot=0,gp=gpar(col="#000000",fontfamily="Arial",fontsize=7.12,fontface=1))
popViewport()
invisible(dev.off())
 }
}
if(mode%in%c("all","audit","verify")){
 t8d<-readRDS("cache/投射.rds")
 w<-copy(t8d$p)
 set.seed(31522)
 nd<-min(w$tot)
 reps<-1000L
 m1<-matrix(rhyper(reps*nrow(w),w$M4,w$tot-w$M4,nd),nrow(w),reps)
 m2<-matrix(rhyper(length(m1),w$Fpos,w$tot-w$M4-w$Fpos,nd-as.vector(m1)),nrow(w),reps)
 stopifnot(all(m1+m2<=nd),all(m1<=w$M4),all(m2<=w$Fpos))
 hh<-sweep(m1,2,apply(m1,2,median),">") & sweep(m2,2,apply(m2,2,median),">")
 rr8<-data.table(rep=seq_len(reps),nH=colSums(hh),nmprHigh=colSums(hh*w$bad)/colSums(hh),nmprOther=colSums((!hh)*w$bad)/colSums(!hh),remain=colSums(hh*w$cohigh)/sum(w$cohigh))
 rr8[,delta:=nmprHigh-nmprOther]
 print(rr8[,lapply(.SD,quantile,c(.025,.5,.975)),.SDcols=c("nH","nmprHigh","nmprOther","delta","remain")])
 print(mean(rr8$delta>0))
 fwrite(rr8,"tables/06_固定细胞数重抽样.csv",bom=TRUE)
 held<-list()
 for(study8 in unique(w$study)){
  j<-w[study!=study8]
  s<-w[study==study8]
  s[,hi:=mT>median(j$mT)&fT>median(j$fT)]
  held[[study8]]<-s[,.(pid,study,group,bad,hi)]
 }
 lab<-rbindlist(held)
 print(lab[,.(n=.N,k=sum(bad)),hi])
 fwrite(lab,"tables/06_留出来源转移阈值.csv",bom=TRUE)
 a<-w[paired==TRUE]
 td<-w[,table(tissuePair,group)]
 print(td)
 print(w[,table(localgrp,group)])
 print(a[,table(pair,group)])
 print(t8d$r[trial=="Full"&score=="Balance"&true%in%c("fT","cd8All")])
 dr8<-readRDS("cache/实测病理.rds")
 main8<-data.table(panel=c("A","B","C","D","F","G","H"),p=c(dr8$df[study=="All"&name=="M4a",p],dr8$rr[study=="All"&pop=="All"&x=="M4a"][match(c("F3a","matrixF","t1"),y),p],dr8$cc[study=="All"&definition=="tissuePair",p][1],t8d$lab[match(c("ECM","zCD8A"),score),global]))
 main8[,bh:=p.adjust(p,method="BH")]
 fwrite(main8,"tables/06_图8单细胞主要比较.csv",bom=TRUE)
 print(main8)
}

if(mode%in%c("all","verify")){
 x<-readRDS("cache/评分.rds")
 obj<-readRDS("cache/结果.rds");ex8<-readRDS("cache/补充统计.rds")
 raw<-readRDS("cache/inputs.rds")
 stopifnot(sum(sapply(x[co],nrow))==1631,all(x$GSE29016$histology=="AC"),
  sum(vapply(x[co],function(a)sum(a$ev),numeric(1)))==673L,all(obj$out[model=="ECM"&ep=="OS"&cohort%in%co,n]==sapply(x[co],nrow)),
  all(obj$mr[feature=="half"&!grepl("_subset",cohort)&level=="High",rate]<obj$mr[feature=="half"&!grepl("_subset",cohort)&level=="Low",rate]),
  all(is.na(x$SU2C$localResp)==is.na(x$SU2C$resp)),all(x$SU2C$localResp!=x$SU2C$resp,na.rm=TRUE),sum(!is.na(x$SU2C$resp))==122)
 for(nm in c(co,"OAK","POPLAR","SU2C")){
  d<-x[[nm]]
  ind<-scale(rowMeans(scale(apply(as.matrix(d[,..ecm]),2,rank))))
  b0<-as.numeric(scale(ind-scale(rank(d$CD8A))))
  stopifnot(max(abs(b0-d$Balance))<1e-8)
 }
 o<-x$OAK
 stopifnot(nrow(o)==344L,sum(!is.na(o$resp))==318L,
 sum(o$resp=="Responder",na.rm=TRUE)==48L,max(abs(obj$out[cohort=="OAK"&model=="Balance"&ep=="OS",hr]-exp(coef(coxph(Surv(o$os,o$ev)~o$Balance)))))<1e-9)
 for(epx in c("OS","PFS")){
   k0<-obj$km[cohort=="OAK"&feature=="Balance"&ep==epx]
   rm<-ex8$rmst[cohort=="OAK"&ep==epx]
   for(h0 in c("Low","High")){
    tr<-if(epx=="OS")o$os else o$PFS
    v<-obj$risk[cohort=="OAK"&feature=="Balance"&ep==epx&group==h0]
    stopifnot(all(v$n==sapply(v$time,function(tt)sum(tr>=tt&o$half==h0))))
    ar<-k0[group==h0&time<rm$tau,sum(surv*diff(c(time,rm$tau)))]
    stopifnot(abs(ar-rm[[tolower(h0)]])<.0001)
   }
 }
 v8<-readRDS("cache/M4临床.rds")
 ca<-list(pn=c("CPA3","HDC","MS4A2","KIT"),ms=c("STAT1","IFITM1","IFI6","ISG15","IFITM3","RSAD2","IFIT3","PSMB9","UBE2L6","B2M"))
 clinNames<-cli8
 res8<-readRDS("cache/M4生存结果.rds")
 for(nm in clinNames){
   z<-v8[[nm]]
   for(sc8 in c("Mast","M4IFN","F3")){
     g8<-if(sc8=="Mast")ca$pn else if(sc8=="F3")c("ADAM12","COL11A1") else ca$ms
     val<-as.numeric(scale(rowMeans(scale(apply(as.matrix(z[,..g8]),2,rank)))))
     stopifnot(max(abs(z[[sc8]]-val))<1e-8)
     model8<-coxph(Surv(os,ev)~val,z)
     stopifnot(abs(unname(exp(coef(model8)))-res8$Cox[cohort==nm&ep=="OS"&model==sc8,hr])<1e-8)
   }
 }
 v8[["LUAD"]]<-rbindlist(v8[co],fill=TRUE)
 lab8<-rbindlist(list(fread("tables/18_主图KM标注.csv"),fread("tables/18_补充KM标注.csv")))
 stopifnot(nrow(lab8)==8L)
 for(i in 1:nrow(lab8)){
  p0<-lab8[i];dd<-copy(v8[[p0$cohort]])
  if(p0$endpoint=="OS")dd[,":="(time=os,outcome=ev)]
  if(p0$endpoint=="PFS")dd[,":="(time=PFS,outcome=pe)]
  if(p0$endpoint%in%c("PFI","RFS"))dd[,":="(time=rel,outcome=re)]
  dd<-dd[time>0&is.finite(time)&outcome%in%c(0,1)]
  if(p0$score=="joint"){
   dd[,testgroup:=factor(joint,levels=c("LH","HL","LL","HH"))]
  }else{
   dd[,testgroup:=as.integer(get(p0$score)>quantile(get(p0$score),.5)),by=cohort]
  }
  if(p0$cohort=="LUAD"){
    testfit<-coxph(Surv(time,outcome)~testgroup+strata(cohort),data=dd)
    lr<-survdiff(Surv(time,outcome)~testgroup+strata(cohort),data=dd)
  }else{
    testfit<-coxph(Surv(time,outcome)~testgroup,data=dd)
    lr<-survdiff(Surv(time,outcome)~testgroup,data=dd)
  }
  checkvals<-c(exp(coef(testfit)[1]),exp(confint(testfit)[1,]),pchisq(lr$chisq,length(lr$n)-1,lower.tail=FALSE))
  stopifnot(p0$n==nrow(dd),p0$events==sum(dd$outcome),max(abs(checkvals-c(p0$hr,p0$ci95_low,p0$ci95_high,p0$logrank_p)))<1e-7)
  if(p0$score!="joint"){
    for(k in 0:1){
     riskrows<-res8$risk[cohort==p0$cohort&ep==p0$endpoint&feature==p0$score&group==c("Low","High")[k+1]]
     stopifnot(all(riskrows$n==vapply(riskrows$time,function(t0)dd[time>=t0&testgroup==k,.N],integer(1))))
    }
  }
 }
 tt8<-readRDS("cache/实测病理.rds")
 md<-tt8$p
 stopifnot(nrow(md)==66L,sum(md$M4)==228L,sum(is.finite(md$M4a))==55L,
  sum(md$tot)==516962L,sum(md$Fpos)==1999L,sum(md$paired)==25L,
  abs(fisher.test(table(md$tissuePair,md$group))$p.value-tt8$cc[definition=="tissuePair"&study=="All",p][1])<1e-10,md[tissuePair=="HH",sum(bad)]==19L,md[tissuePair=="HH",.N]==20L,
  nrow(unique(v8$LUAD,by=c("cohort","id")))==1631L,
  all(res8$REML[series=="NSCLC",n]==569L),all(res8$REML[series=="LUAD",n]==1631L))
 script<-readLines(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1]),encoding="UTF-8")
 tt<-grep("^ *grid.text",script,value=TRUE)
 stopifnot(length(tt)>95,all(grepl('col="#000000",fontfamily="Arial"',tt,fixed=TRUE)),all(grepl("fontface=1",tt,fixed=TRUE)))
 for(nm in c("反卷积","加权反卷积")){
  chk<-readRDS(file.path("cache",paste0(nm,".rds")))
  for(kind in c("Patient","Study")){
   z0<-chk$pred[trial=="Observed"&split==kind&target=="M4"]
   stopifnot(nrow(z0)==66L,uniqueN(z0$pid)==66L,all(abs(z0$actual-md$mT[match(z0$pid,md$pid)])<1e-6))
   if(kind=="Patient")stopifnot(all(z0$pid==z0$fold))
   if(kind=="Study")stopifnot(all(z0$study==z0$fold))
   for(tt0 in c("M4","Fpos","Mast")){
    rd<-chk$rem[split==kind&target==tt0]
    stopifnot(nrow(rd)==66L,abs(100*(1-sum(rd$ablated)/sum(rd$Observed))-chk$gap[split==kind&target==tt0,drop])<1e-7)
   }
  }
 }
 cat("PASS held-out deconvolution assignments and drop-out estimates.\n")
 writeLines(c("PASS 66 atlas patients, 6295 typed mast cells, 228 M4, 55 evaluable M4 fractions",
 "PASS 1,631 LUAD and 673 deaths, 344 OAK and 318 response labels, NSCLC total 569",
 "PASS 8 survival panels refitted with same risk denominators, direction, HR, CI and log-rank P",
 "PASS independent rank-score calculations in 11 studies and RMST from OAK survival curves",
 "PASS all grid text uses pure black Arial regular. Panel labels 18 pt."),"checks/全图综合复核.txt")
 cat("PASS\n")
}
if(mode%in%c("plot","all","verify")){src8<-list.files("tables",full.names=TRUE);stopifnot(all(file.copy(src8,file.path(out,"tables"),overwrite=TRUE)))}
