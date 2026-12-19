if (!nzchar(Sys.getenv("LUAD_ROOT"))) stop("Set LUAD_ROOT or use pipeline.py")
home=Sys.getenv("S7_HOME",normalizePath(".",winslash="/"))
if(!dir.exists(file.path(home,"scripts/inputs")) && dir.exists(file.path(home,"inputs"))) home=file.path(home,"..")
home=normalizePath(home,winslash="/",mustWork=TRUE)
sourcefolder=file.path(home,"scripts/inputs")
stopifnot(dir.exists(sourcefolder))
project=normalizePath(file.path(home,"../.."),winslash="/",mustWork=TRUE)
output0=if (basename(dirname(home))=="results") file.path(project,"analysis/supplement/FigureS7/checks/用户复算") else file.path(dirname(home),"S7_用户复算")
work=Sys.getenv("S7_WORK",output0)
dir.create(work,recursive=TRUE,showWarnings=FALSE)
work=normalizePath(work,winslash="/",mustWork=TRUE)
stopifnot(work!=home,work!=sourcefolder)
dir.create(work, recursive=TRUE, showWarnings=FALSE)
invisible(setwd(work))
for (d in c("inputs","checks","tables","预览")) dir.create(d,showWarnings=FALSE)
suppressPackageStartupMessages({
 library(data.table)
 library(cmprsk)
 library(readxl)
 library(grid)
})
setDTthreads(4)
if(requireNamespace("RhpcBLASctl",quietly=TRUE)) RhpcBLASctl::blas_set_num_threads(1)
options(stringsAsFactors=FALSE, width=144, scipen=5)
Bperm = 99999L
Bresample = 5000L
landmark = 183
horizon = 3
ecm = c("FN1","COL6A3","COL3A1","VCAN","COL5A1","COL5A2")
markers = c(ecm,"CD8A")
stopifnot(identical(ecm,names(fread(file.path(sourcefolder,"A_阳性F3按患者汇总.csv"),nrows=0))[2:7]))
files = file.path(sourcefolder,c("04_单细胞逐患者实测构成.csv",
  "AC_患者内独立特征配对差值.csv","14_临床个体评分随访数据.csv.gz","Table_S1_Clinical_Annotations.xlsx"))
stopifnot(all(file.exists(files)))
gfile = "inputs/GSE50081_series_matrix.txt.gz"
geo = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE50nnn/GSE50081/matrix/GSE50081_series_matrix.txt.gz"
if(file.exists(file.path(sourcefolder,basename(gfile)))) gfile=file.path(sourcefolder,basename(gfile))
if (!file.exists(gfile)) {
 options(timeout=600)
 download.file(geo, destfile=gfile, mode="wb",method="libcurl")
}
stopifnot(unname(tools::md5sum(gfile))=="9dee944f1cc4254180e284a603c02897")
fwrite(data.table(file=c(files,gfile),md5=unname(tools::md5sum(c(files,gfile)))), "checks/inputs文件.csv", bom=TRUE)

cells = fread(files[1],select=c("pid","study","group","mT","fT","tissuePair"))
states = fread(files[2],select=c("pid","study","group","pairsT","PDhigh","PDnoncycling"))
stopifnot(!anyDuplicated(cells$pid),!anyDuplicated(states$pid),nrow(cells)==66L)
stopifnot(all(cells$tissuePair==paste0(ifelse(cells$mT>median(cells$mT),"H","L"),ifelse(cells$fT>median(cells$fT),"H","L"))))
pa = merge(cells,states,by=c("pid","study","group"),all=TRUE)
pa[,include:=is.finite(PDhigh)]
fwrite(pa,"tables/A_患者纳入及冻结分组.csv",bom=TRUE)
pa = pa[include==TRUE]
pa[,HH:=as.integer(tissuePair=="HH")]
pa[,pos:=match(tissuePair,c("LL","HL","LH","HH"))]
stopifnot(nrow(pa)==64L, all(tabulate(pa$pos)==c(19,13,12,20)),sum(pa$pairsT)==9429)
ag = pa[,.(n=.N,q1=quantile(PDhigh,0.25),median=median(PDhigh),q3=quantile(PDhigh,0.75),positive=sum(PDhigh>0)),by=.(pos,tissuePair)][order(pos)]
fwrite(ag,"tables/A_四组患者分布.csv",bom=TRUE)
set.seed(780107)
nullA = numeric(Bperm)
bootA = numeric(Bresample)
astrata = data.table()
for (s in sort(unique(pa$study))) {
 subA = pa[study==s]
 high = subA[HH==1,PDhigh]
 other = subA[HH==0,PDhigh]
 m=length(high)
 n=length(other)
 stopifnot(m>0,n>0)
 w=m*n/(m+n+1)
 dif=outer(high,other,"-")
 W=(dif>0)+0.5*(dif==0)
 astrata=rbind(astrata,data.table(study=s,HH=m,others=n,weight=w,prob=mean(W),medHH=median(high),medOther=median(other)))
 ranks=rank(subA$PDhigh,ties.method="average")
 draw=replicate(Bperm,sample.int(m+n,m,replace=FALSE))
 permU=colSums(matrix(ranks[draw],nrow=m))-m*(m+1)/2
 nullA=nullA+w*permU/(m*n)
 freqH=rmultinom(Bresample,m,rep(1,m))
 freqO=rmultinom(Bresample,n,rep(1,n))
 bootA=bootA+w*colSums(freqH*(W%*%freqO))/(m*n)
}
aw=sum(astrata$weight)
aest=weighted.mean(astrata$prob,astrata$weight)
ap=(1+sum(abs(nullA/aw-0.5)>=abs(aest-0.5)-1e-12))/(Bperm+1)
aci=quantile(bootA/aw,c(.025,.975),names=FALSE)
fwrite(astrata,"tables/A_各来源估计与权重.csv",bom=TRUE)
ares=data.table(panel="A",n=nrow(pa),measure="Within-source probability of superiority",estimate=aest,lo=aci[1],hi=aci[2],p=ap)
print(ag)
print(astrata)
print(ares)
print(pa[,.(range=range(PDhigh)),by=tissuePair])

zz=gzfile(gfile,"rt",encoding="UTF-8")
headG=readLines(zz,n=82)
close(zz)
stopifnot(grepl("series_matrix_table_begin",headG[81]))
headG=gsub('"',"",headG,fixed=TRUE)
idB=strsplit(headG[82],"\t")[[1]][-1]
stopifnot(length(idB)==181,!anyDuplicated(idB),identical(idB,strsplit(grep("^!Sample_geo_accession",headG,value=TRUE),"\t")[[1]][-1]))
allB=data.table(id=idB)
for (lineB in grep("^!Sample_characteristics_ch1",headG,value=TRUE)) {
 v=strsplit(lineB,"\t")[[1]][-1]
 nm=sub(": .*","",v[1])
 stopifnot(length(v)==181L)
 allB[,(nm):=sub("^[^:]*: ","",v)]
}
setnames(allB,c("survival time","disease-free survival time","Stage"),c("osYears","dfsYears","substage"))
allB[,osYears:=as.numeric(osYears)]
allB[,dfsYears:=as.numeric(dfsYears)]
allB[,reason:=fcase(histology!="adenocarcinoma","Other histology",!recurrence%chin%c("Y","N"),"Recurrence unknown",default="Include")]
allB[,stage:=substr(substage,1,1)]
allB[,difference:=dfsYears-osYears]
allB[reason=="Include",cause:=fcase(recurrence=="Y",1L,recurrence=="N" & status=="dead",2L,recurrence=="N" & status=="alive",0L)]
fwrite(allB,"tables/B_GEO全队列筛选及时间核对.csv",bom=TRUE)
pb=allB[reason=="Include"]
stopifnot(nrow(pb)==124L,sum(pb$cause==1)==37L,sum(pb$cause==2)==23L,
 all(pb$difference<=0.00551),all(abs(pb[recurrence=="N",difference])<=0.00551),
 all(pb$dfsYears>0),all(pb$stage%in%c("1","2")),all(is.finite(pb$cause)))
pb[,stageII:=as.integer(stage=="2")]
pb[,years:=dfsYears]
print(summary(pb$years))
print(table(pb$cause,pb$years<=horizon))
db=hgu133plus2.db::hgu133plus2.db
pr=AnnotationDbi::select(db,keys=markers,keytype="SYMBOL",columns="PROBEID")
mp=unique(as.data.table(AnnotationDbi::select(db,keys=unique(pr$PROBEID),keytype="PROBEID",columns="SYMBOL")))
mp[,nSymbols:=uniqueN(SYMBOL),by=PROBEID]
mp[,include:=nSymbols==1 & SYMBOL%chin%markers]
setorder(mp,SYMBOL,PROBEID)
fwrite(mp,"tables/B_探针映射与保留.csv",bom=TRUE)
print(mp[,.(used=sum(include),total=.N),by=SYMBOL])
matB=fread(gfile,skip=81,nrows=54675L,header=TRUE,check.names=FALSE,showProgress=FALSE)
stopifnot(nrow(matB)==54675L,identical(names(matB)[-1],idB),!anyDuplicated(matB$ID_REF))
stopifnot(!any(duplicated(as.matrix(matB[,..idB]),MARGIN=2L)))
exprB=matB[match(mp[include==TRUE,PROBEID],ID_REF),c("ID_REF",pb$id),with=FALSE]
stopifnot(!anyNA(exprB))
fwrite(exprB,"tables/B_入组病例原始探针表达.csv",bom=TRUE)
for (g in markers) {
 ids=mp[SYMBOL==g & include==TRUE,PROBEID]
 stopifnot(length(ids)>=1)
 vals=as.matrix(exprB[ID_REF%chin%ids,-1,with=FALSE])
 stopifnot(identical(colnames(vals),pb$id))
 pb[,(g):=as.numeric(apply(vals,2,median))]
 pb[,(paste0("z",g)):=as.numeric(scale(rank(get(g),ties.method="average")))]
}
pb[,ECM:=as.numeric(scale(rowMeans(.SD))),.SDcols=paste0("z",ecm)]
pb[,Balance:=as.numeric(scale(ECM-zCD8A))]
fwrite(pb,"tables/B_评分分期与竞争结局.csv",bom=TRUE)
qb=as.numeric(quantile(pb$Balance,c(.25,.75)))
covB=as.matrix(pb[,.(Balance,stageII)])
fitB=crr(pb$years,pb$cause,cov1=covB,failcode=1,cencode=0)
stopifnot(fitB$converged)
sigmaB=sqrt(diag(fitB$var))
bc=fitB$coef
bres=data.table(panel="B",n=nrow(pb),measure="Stage-adjusted subdistribution HR per score SD",
 estimate=exp(bc[1]),lo=exp(bc[1]-qnorm(.975)*sigmaB[1]),hi=exp(bc[1]+qnorm(.975)*sigmaB[1]),
 p=2*pnorm(-abs(bc[1]/sigmaB[1])))
fwrite(data.table(term=names(bc),coef=bc,se=sigmaB,ratio=exp(bc),p=2*pnorm(-abs(bc/sigmaB))),"tables/B_FineGray分期调整.csv",bom=TRUE)
xB=rbind(cbind(qb,0),cbind(qb,1))
predB=predict(fitB,cov1=xB)
w2=mean(pb$stageII)
curveB=data.table(years=predB[,1],q25=(1-w2)*predB[,2]+w2*predB[,4],q75=(1-w2)*predB[,3]+w2*predB[,5])
curveB=curveB[years<=horizon]
pB=unlist(tail(curveB[,.(q25,q75)],1))
fwrite(curveB,"tables/B_校正后累积复发曲线.csv",bom=TRUE)
print(bres)
print(qb)
print(pB)
set.seed(780207)
bootsB=matrix(NA_real_,nrow=Bresample,ncol=3L,dimnames=list(NULL,c("q25","q75","difference")))
st1=which(pb$stageII==0)
st2=which(pb$stageII==1)
for (i in seq_len(Bresample)) {
 take=c(sample(st1,replace=TRUE),sample(st2,replace=TRUE))
 fb=try(crr(pb$years[take],pb$cause[take],cov1=covB[take,],failcode=1,cencode=0,variance=FALSE),silent=TRUE)
 if(inherits(fb,"try-error") || !fb$converged) next
 pp=predict(fb,cov1=xB)
 pp=pp[max(which(pp[,1]<=horizon)),-1]
 rr=(1-w2)*pp[1:2]+w2*pp[3:4]
 bootsB[i,]=c(rr,diff(rr))
}
stopifnot(sum(complete.cases(bootsB))>=.99*Bresample)
limsB=apply(bootsB,2,quantile,probs=c(0.025,0.975),na.rm=TRUE)
effectB=data.table(measure=c("Q25","Q75","Q75 minus Q25"),score=c(qb,NA_real_),risk=c(pB,diff(pB)),
 lo=limsB[1,],hi=limsB[2,],years=horizon,replicates=sum(complete.cases(bootsB)))
print(effectB)
fwrite(effectB,"tables/B_三年复发概率与风险差.csv",bom=TRUE)

iso = fread(files[3])[cohort=="SU2C", c("id","Balance","ECM",markers),with=FALSE]
x = as.data.table(read_excel(files[4],skip=2,col_types="text"))
clin = x[!is.na(Harmonized_SU2C_RNA_Tumor_Sample_ID_v2),
 .(id=Harmonized_SU2C_RNA_Tumor_Sample_ID_v2,patient=Harmonized_SU2C_Participant_ID_v2,
 hist=Histology_Harmonized,qc=`Pre-treatment_RNA_Sample_QC`,drug=Agent_PD1,therapy=Agent_PD1_Category,
 line=as.numeric(Line_of_Therapy),best=Harmonized_Confirmed_BOR,days=as.numeric(Harmonized_PFS_Days),event=as.integer(Harmonized_PFS_Event))]
stopifnot(nrow(iso)==130,!anyDuplicated(iso$id),!anyDuplicated(clin$id))
for (g in markers) iso[,(paste0("z",g)):=as.numeric(scale(rank(get(g),ties.method="average")))]
iso[,rescore:=as.numeric(scale(rowMeans(.SD))),.SDcols=paste0("z",ecm)]
iso[,rebal:=as.numeric(scale(rescore-zCD8A))]
stopifnot(max(abs(iso$rebal-iso$Balance))<1e-8)
pool = merge(iso,clin,by="id",all.x=TRUE)
stopifnot(!anyNA(pool$patient),!anyDuplicated(pool$patient))
pool[,reason:=fcase(is.na(hist)|hist!="Adeno","Histology",
 is.na(qc)|qc!="Keep","Pre-treatment RNA QC",
 is.na(therapy)|therapy!="PD(L)1","Combination regimen",
 !best%chin%c("CR","PR","SD","PD"),"BOR unavailable",
 is.na(days)|!event%in%c(0,1)|days<0,"PFS unavailable",
 days<landmark & event==0,"Censored before day 183",
 default="Include")]
print(pool[,.N,by=reason])
fwrite(pool,"tables/C_逐例匹配与纳入.csv",bom=TRUE)
pc=pool[reason=="Include"]
stopifnot(nrow(pc)==69L,!anyNA(pc$line),all(pc$line>=1),all(pc[best=="PD",event==1 & days<=landmark]))
pc[,later:=as.integer(line>1)]
pc[,durable:=as.integer(best%chin%c("CR","PR","SD") & (days>landmark | (days==landmark & event==0)))]
pc[,kind:=fcase(durable==1 & best=="SD","Durable SD",durable==1,"Durable CR/PR",default="No durable control")]
ctab=pc[,.(n=.N,median=median(Balance),lower=quantile(Balance,.25),upper=quantile(Balance,.75)),by=.(kind,best)]
fwrite(ctab,"tables/C_最佳疗效和持续控制.csv",bom=TRUE)
print(ctab)
fitC=glm(durable~Balance+later,family=binomial(),data=pc)
stopifnot(fitC$converged,all(is.finite(coef(fitC))))
cc=coef(summary(fitC))
cres=data.table(panel="C",n=nrow(pc),measure="Adjusted OR per SU2C score SD",estimate=exp(cc[2,1]),
 lo=exp(cc[2,1]-qnorm(.975)*cc[2,2]),hi=exp(cc[2,1]+qnorm(.975)*cc[2,2]),p=cc[2,4])
fwrite(as.data.table(cc,keep.rownames="term"),"tables/C_线数校正模型.csv",bom=TRUE)
xx=sort(unique(c(seq(min(pc$Balance),max(pc$Balance),length.out=301),quantile(pc$Balance,c(.25,.75)),0)))
laterFrac=mean(pc$later)
eta=coef(fitC)[1]+coef(fitC)[2]*xx
p1=plogis(eta)
p2=plogis(eta+coef(fitC)[3])
pred=(1-laterFrac)*p1+laterFrac*p2
g1=(1-laterFrac)*p1*(1-p1)
g2=laterFrac*p2*(1-p2)
grad=cbind(g1+g2,xx*(g1+g2),g2)/(pred*(1-pred))
se=sqrt(rowSums((grad%*%vcov(fitC))*grad))
curveC=data.table(score=xx,prob=pred,lo=plogis(qlogis(pred)-qnorm(.975)*se),hi=plogis(qlogis(pred)+qnorm(.975)*se))
qC=curveC[score%in%quantile(pc$Balance,c(.25,.75))]
fwrite(curveC,"tables/C_六个月持续疾病控制概率.csv",bom=TRUE)
fwrite(pc,"tables/C_逐患者疗效和评分.csv",bom=TRUE)
print(cres)
fwrite(qC,"tables/C_四分位点评分及控制概率.csv",bom=TRUE)
print(qC)
print(range(pc$Balance))
print(table(pc$later,pc$durable))

combined=rbind(ares,bres,cres)
combined[,BH:=p.adjust(p,method="BH")]
fwrite(combined,"tables/ABC_三个主要比较及BH校正.csv",bom=TRUE)
fwrite(data.table(A=bootA/aw,as.data.table(bootsB)),"tables/AB_各自分层重抽样.csv.gz",bom=TRUE)
saveRDS(list(pa=pa,ag=ag,ares=ares,astrata=astrata,pb=pb,bres=bres,effectB=effectB,curveB=curveB,
 pc=pc,curveC=curveC,cres=cres,qC=qC,results=combined),"checks/复算结果.rds")
writeLines(capture.output(list(R=R.version.string, packages=loadedNamespaces())),"checks/R环境.txt")
print(combined)

ink="#000000"
blue="#3283A6"
navy="#3E5B85"
red="#AA3844"
teal="#0F8B88"
orange="#E37632"
purple="#524079"
groupColors=c(LL=blue,HL=purple,LH=orange,HH=red)
w=210
h=163
ax=18
ar=103
at=19.6
ab=61.6
bx=121.5
br=207.6
bt=15.6
bb=57.6
cx=40.5
cr=207.6
ct=91
cb=130.5
centers=ax+(1:4-0.5)*(ar-ax)/4
ayMin= -0.60
ayMax=1.25
sy=(ab-at)/(ayMax-ayMin)
pa[,y:=ab-(PDhigh-ayMin)*sy]
pa[,x:=0.0]
for (j in 1:4) {
 ids=which(pa$pos==j)
 ids=ids[order(pa$y[ids])]
 done=integer(0)
 for (i in ids) {
  x0=centers[j]+1.65
  possible=x0+c(0,as.vector(rbind(1:130,-(1:130))))*0.16
  near=done[abs(pa$y[done]-pa$y[i])<1.99]
  for (k in near) possible=possible[(possible-pa$x[k])^2+(pa$y[i]-pa$y[k])^2>=1.99^2]
  pa$x[i]=possible[1]
  done=c(done,i)
 }
 pa$x[ids]=pa$x[ids]-mean(range(pa$x[ids]))+centers[j]+2.25
}
stopifnot(!anyNA(pa$x))
fwrite(pa,"tables/A_分组散点位置.csv",bom=TRUE)
xlimC=c(-2.12,2.18)
dxC=(cr-cx)/diff(xlimC)
pc[,x:=cx+(Balance-xlimC[1])*dxC]
pc[,row:=match(kind,c("Durable CR/PR","Durable SD","No durable control"))]
rowsC=c(134.7,140.1,146.8)
pc[,y:=0.0]
for(j in 1:3) {
 done=integer(0)
 ids=which(pc$row==j)
 for(i in ids[order(pc$x[ids])]) {
  possible=rowsC[j]+c(0,as.vector(rbind(1:45,-(1:45))))*0.12
  near=done[abs(pc$x[done]-pc$x[i])<2.06]
  for(k in near) possible=possible[(possible-pc$y[k])^2+(pc$x[i]-pc$x[k])^2>=2.06^2]
  pc$y[i]=possible[1]
  done=c(done,i)
 }
 pc$y[ids]=pc$y[ids]-mean(range(pc$y[ids]))+rowsC[j]
}
fwrite(pc[,.(id,kind,best,days,event,Balance,x,y,row)],"tables/C_逐患者散点位置.csv",bom=TRUE)
print(pa[,.(minOffset=min(x-centers[pos]),maxOffset=max(x-centers[pos])),by=pos])
print(pc[,.(y1=min(y),y2=max(y)),by=row])
stopifnot(!anyNA(pc$y))
bnd=data.table(panel=c("A","B","C"),left=c(0,105,0),right=c(105,210,210),top=c(0,0,79),bottom=c(79,79,h),
 plotLeft=c(ax,bx,cx),plotRight=c(ar,br,cr),plotTop=c(at,bt,ct),plotBottom=c(ab,bb,cb))
fwrite(bnd,"checks/面板边界毫米.csv",bom=TRUE)
for (panel7 in c("ABC","A","B","C")) {
 bound=bnd[panel==panel7]
 if (panel7=="ABC") bound=data.table(left=0,right=w,top=0,bottom=h)
 pdf7=file.path("checks",paste0("S7_",panel7,"_校样.pdf"))
 cairo_pdf(pdf7,width=(bound$right-bound$left)/25.4,height=(bound$bottom-bound$top)/25.4,family="Arial",pointsize=10,bg="white")
 par(mar=rep(0,4),xaxs="i",yaxs="i",xpd=NA,ps=10,family="Arial",font=1,font.main=1,
     fg=ink,col=ink,col.axis=ink,col.lab=ink,lwd=1,lend="butt",ljoin="round")
 plot.new()
 plot.window(xlim=c(bound$left,bound$right),ylim=c(bound$bottom,bound$top))
 if (panel7 %in% c("ABC","A")) {
  text(1,4.8,"A",adj=c(0,.5),cex=1.8)
  for (ii in 1:4) {
   xx0=c(9.8,9.8,1.1,1.1)[ii]
   yy0=c(4.8,11,65.4,70.4)[ii]
   sz=c(1.18,.958,.91,.91)[ii]
   lhs=c("M4–F3 status and CD8","ITGB1 detected − undetected in CD8","ISG15","ADAM12")[ii]
   rhs=c(" T cell state"," T1 cells  (n = 64)"," M4"," F3")[ii]
   text(xx0,yy0,lhs,adj=c(0,.5),cex=sz)
   xplus=xx0+strwidth(lhs,cex=sz,units="user")
   text(xplus,yy0-1.12*sz,"+",adj=c(0,.5),cex=.76*sz)
   text(xplus+strwidth("+",cex=sz*.76,units="user"),yy0,rhs,adj=c(0,.5),cex=sz)
  }
  text((ax+ar)/2,16.1,sprintf("Both high vs. others     P = %.3f",ares$p),cex=.95)
  ticksA=c(-.6,-.3,0,.3,.6,.9,1.2)
  ty=ab-(ticksA-ayMin)*sy
  segments(ax,ty,ax-1.2,ty,lwd=1.12)
  text(ax-2.3,ty,c("−0.6","−0.3","0","0.3","0.6","0.9","1.2"),adj=c(1,.5),cex=.92)
  text(3.4,(at+ab)/2,"Δ PD-1-high signature",srt=90,cex=.986)
  segments(ax,ab+ayMin*sy,ar,ab+ayMin*sy,lty="32",col=ink,lwd=.85)
  lines(c(ax,ax,ar),c(at,ab,ab),lwd=1.25)
  for (j in 1:4) {
   ix=which(pa$pos==j)
   xt=centers[j]-6.5
   yq=ab-(c(ag$q1[j],ag$median[j],ag$q3[j])-ayMin)*sy
   rect(xt-1.55,yq[1],xt+1.55,yq[3],col=adjustcolor(groupColors[j],alpha.f=.31),border=ink,lwd=1.1)
   segments(xt-1.9,yq[2],xt+1.9,yq[2],lwd=2.25)
   points(pa$x[ix],pa$y[ix],pch=21,bg=groupColors[j],col=ink,cex=.99,lwd=.87)
  }
  text(1.1,75.4,"Patients",adj=c(0,.5),cex=.91)
  text(centers,65.4,c("Low","High","Low","High"),cex=.95)
  text(centers,70.4,c("Low","Low","High","High"),cex=.95)
  text(centers,75.4,ag$n,cex=.95)
 }

 if (panel7 %in% c("ABC","B")) {
  text(106,4.8,"B",adj=c(0,.5),cex=1.8)
  text(114.7,4.8,"Postoperative recurrence in LUAD",adj=c(0,.5),cex=1.18)
  text(114.7,11,sprintf("GSE50081    ·    Stage I–II    ·    %d patients",nrow(pb)),adj=c(0,.5),cex=.97)
  sb=(bb-bt)/.30
  ticksB=seq(0,.3,.1)
  ty=bb-ticksB*sb
  segments(bx,ty,bx-1.2,ty,lwd=1.12)
  text(bx-2.2,ty,round(100*ticksB),adj=c(1,.5),cex=.94)
  text(109.4,(bt+bb)/2,"Cumulative recurrence (%)",srt=90,cex=.985)
  tx=seq(bx,br,length.out=4)
  segments(tx,bb,tx,bb+1.15,lwd=1.1)
  text(tx,bb+3.45,0:3,cex=.94)
  text((bx+br)/2,bb+7.8,"Years after surgery",cex=.97)
  lines(c(bx,bx,br),c(bt,bb,bb),lwd=1.25)
  for(j in 1:2) {
   times=c(0,curveB$years,3)
   vals=c(0,curveB[[1+j]],effectB$risk[j])
   lines(bx+(br-bx)*times/3,bb-vals*sb,type="s",col=c(blue,red)[j],lwd=2.4)
   points(br,bb-vals[length(vals)]*sb,pch=21,cex=1.1,col=ink,bg=c(blue,red)[j],lwd=.9)
  }
  text(bx+2.1,17.8,sprintf("sHR per SD  %.2f (95%% CI %.2f–%.2f)",bres$estimate,bres$lo,bres$hi),adj=c(0,.5),cex=.955)
  text(bx+2.1,23.3,sprintf("P = %.3f",bres$p),adj=c(0,.5),cex=.955)
  text(br-1,42,"3-year risk difference",adj=c(1,.5),cex=.938)
  text(br-1,47.3,sprintf("%+.1f percentage points",100*effectB$risk[3]),adj=c(1,.5),cex=.954)
  text(br-1,52.6,sub("-","−",sprintf("95%% CI %.1f to %+.1f",100*effectB$lo[3],100*effectB$hi[3]),fixed=TRUE),adj=c(1,.5),cex=.931)
  for(j in 1:2) {
   yy=65.45+j*5
   segments(108,yy,114,yy,lwd=2.9,col=c(blue,red)[j])
   text(115.6,yy,paste0("ECM−CD8A  ",c("25th","75th")[j]," percentile"),adj=c(0,.5),cex=.926)
   text(208.3,yy,sprintf("%.1f%%  (95%% CI %.1f–%.1f)",100*effectB$risk[j],100*effectB$lo[j],100*effectB$hi[j]),adj=c(1,.5),cex=.927)
  }
 }

 if(panel7 %in% c("ABC","C")) {
  text(1,84.3,"C",adj=c(0,.5),cex=1.8)
  text(9.8,84.3,"Six-month disease control with PD-1 or PD-L1 blockade",adj=c(0,.5),cex=1.18)
  text(208.1,84.3,sprintf("SU2C-MARK    ·    %d patients with LUAD",nrow(pc)),adj=c(1,.5),cex=1.01)
  sc=cb-ct
  xg=cx+dxC*(curveC$score-xlimC[1])
  polygon(c(xg,rev(xg)),c(cb-sc*curveC$lo,rev(cb-sc*curveC$hi)),col="#DDECF0",border=NA)
  lines(xg,cb-sc*curveC$prob,lwd=2.65,col=navy)
  for(j in 1:2) {
   xm=cx+dxC*(qC$score[j]-xlimC[1])
   ym=cb-sc*qC$prob[j]
   segments(xm,ym,xm,cb,lty="32",lwd=1.03,col=c(blue,red)[j])
   points(xm,ym,pch=21,bg=c(blue,red)[j],cex=1.25,lwd=.88)
   text(xm,ym-5.4,sprintf("%s    %.1f%%",c("25th percentile","75th percentile")[j],qC$prob[j]*100),cex=.982)
  }
  lines(c(cx,cx,cr),c(ct,cb,cb),lwd=1.18)
  ty=seq(cb,ct,length.out=5)
  segments(cx,ty,cx-1.2,ty,lwd=1.1)
  text(cx-2.25,ty,seq(0,100,25),adj=c(1,.5),cex=.95)
  text(17.2,110.8,"Disease control\nprobability (%)",cex=1.01)
  text(cr-1,94.1,sprintf("Adjusted OR per SD  %.2f (95%% CI %.2f–%.2f)",cres$estimate,cres$lo,cres$hi),adj=c(1,.5),cex=.996)
  text(cr-1,99.6,sprintf("P = %.3f",cres$p),adj=c(1,.5),cex=.98)
  text(cx+2.1,cb-3.2,sprintf("6-month control    %d/%d  (%.1f%%)",sum(pc$durable),nrow(pc),100*mean(pc$durable)),adj=c(0,.5),cex=.967)
  for(j in 1:3) {
   k=which(pc$row==j)
   text(cx-1.9,rowsC[j],paste0(c("Control, CR/PR","Control, SD","No control")[j],"  (",length(k),")"),adj=c(1,.5),cex=.932)
   points(pc$x[k],pc$y[k],pch=c(21,24,22)[j],col=ink,bg=c(teal,purple,orange)[j],cex=c(1,1.04,.96)[j],lwd=.87)
  }
  baseC=151.4
  segments(cx,baseC,cr,baseC,lwd=1.1)
  xt=cx+dxC*((-2:2)-xlimC[1])
  segments(xt,baseC,xt,baseC+1.14,lwd=1.1)
  text(xt,baseC+3.38,c("−2","−1","0","1","2"),cex=.95)
  text((cx+cr)/2,159.7,"Pretreatment ECM−CD8A score (SD)",cex=1.04)
 }
 dev.off()
}
invisible(pdftools::pdf_convert("checks/S7_ABC_校样.pdf",format="png",dpi=600,filenames="预览/FigureS7_高清预览_v%d.%s",verbose=FALSE))
for (panel7 in c("ABC","A","B","C")) {
 invisible(pdftools::pdf_convert(file.path("checks",paste0("S7_",panel7,"_校样.pdf")),format="png",dpi=164,
  filenames=file.path("checks",paste0("S7_",panel7,"_检查%d.%s")),verbose=FALSE))
}

for (dd in c("复算图","复算图/单图")) dir.create(dd,showWarnings=FALSE)
for (kk in c("ABC","A","B","C")) {
 pdfin=file.path("checks",paste0("S7_",kk,"_校样.pdf"))
 if (kk=="ABC") {
  dest="复算图/FigureS07"
  pngfile="预览/FigureS7_高清预览_v1.png"
 } else {
  dest=file.path("复算图/单图",paste0("FigureS07",kk))
  pngfile=pdftools::pdf_convert(pdfin,format="png",dpi=600,filenames=file.path("checks",paste0("S7_",kk,"_600dpi_%d.%s")),verbose=FALSE)
 }
 stopifnot(file.copy(pdfin,paste0(dest,".pdf"),overwrite=TRUE))
 pix=png::readPNG(pngfile,native=TRUE)
 grDevices::tiff(paste0(dest,".tif"),width=ncol(pix),height=nrow(pix),units="px",res=600,compression="lzw",type="cairo",bg="white")
 grid::grid.raster(pix,width=unit(1,"npc"),height=unit(1,"npc"),interpolate=FALSE)
 dev.off()
}
writeLines(capture.output(list(R=R.version.string, packages=loadedNamespaces())),"checks/R环境.txt")
message("Done")
