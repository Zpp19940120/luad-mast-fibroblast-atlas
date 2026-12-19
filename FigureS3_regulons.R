if (!nzchar(Sys.getenv("LUAD_ROOT"))) stop("Set LUAD_ROOT or use pipeline.py")
root <- Sys.getenv("S3_PROJECT",Sys.getenv("LUAD_ROOT"))
work <- file.path(root,"analysis/supplement/FigureS3/regulons")
scriptHome <- Sys.getenv("S3_SCRIPTS",file.path(root,"results/FigureS3/scripts"))
work <- Sys.getenv("S3_WORK",file.path(work,"checks","定稿复现"))
dir.create(work,showWarnings=FALSE,recursive=TRUE)
dir.create(work, recursive=TRUE, showWarnings=FALSE)
invisible(setwd(work))
library(data.table);library(Matrix)
setDTthreads(4);RhpcBLASctl::blas_set_num_threads(4)
options(width=158,stringsAsFactors=FALSE,warn=1)
seed <- 20261223L
set.seed(seed)
for(s in c("inputs","计算","tables","checks"))dir.create(s,showWarnings=FALSE)
fig2 <- file.path(root,"results/Figure2/tables")
fig3 <- file.path(root,"results/Figure3/tables")
fig4 <- file.path(root,"results/Figure4/tables")
f2tmp <- file.path(root,"analysis/Figure2/cache")
f3tmp <- file.path(root,"analysis/Figure3/response/cache")
setfile <- file.path(f3tmp,"全通路.rds")
ec14 <- fread(file.path(fig3,"I_14个ECM相关基因.csv"))$gene
db <- file.path(scriptHome,"inputs/OmniPath_CollecTRI.tsv")

library(edgeR);library(limma)
url_net <- "https://omnipathdb.org/interactions?datasets=collectri&genesymbols=1&fields=references,sources&organisms=9606&format=tsv"
stopifnot(file.exists(db))
net0 <- fread(db,quote="")
stopifnot(nrow(net0)==64516,all(grepl("(^|;)CollecTRI(;|$)",net0$sources)))
net0[,s:=source_genesymbol]
net0[grepl("_",s) & grepl("FOS|JUN",s),s:="AP1_complex"]
net0[grepl("_",s) & grepl("REL|NFKB",s),s:="NFKB_complex"]
raw <- net0[is_directed==TRUE & xor(consensus_stimulation,consensus_inhibition) & target_genesymbol!=s,.(source=s,target=target_genesymbol,mor=ifelse(consensus_stimulation,1,-1),protein=source_genesymbol,references,sources)]
net <- raw[,.(mor=mean(mor),nSign=uniqueN(mor),proteins=paste(sort(unique(protein)),collapse="|")),.(source,target)][nSign==1]
net[,nSign:=NULL]
stopifnot(!anyDuplicated(net[,.(source,target)]))
fwrite(net,"tables/01_CollecTRI共识有向网络.csv.gz")
sets <- readRDS(setfile)
ecm <- sets[["REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION"]]
stopifnot(length(ec14)==14,length(ecm)==301,all(ec14%in%ecm))
fib <- fread(file.path(fig2,"Fib_tSNE及亚群.csv.gz"))[state=="COL11A1"]
d <- fread(file.path(fig3,"G_可评估患者.csv"))[group=="NMPR" & F3n>=20]
stopifnot(nrow(d)==17)
x <- readRDS(file.path(f2tmp,"Fib_raw.rds"))$x
x <- x[,fib$cell,drop=FALSE]
ix <- which(fib$pid%in%d$pid)
design_pb <- sparseMatrix(i=ix,j=match(fib$pid[ix],d$pid),x=1,dims=c(nrow(fib),nrow(d)),dimnames=list(NULL,d$pid))
pb <- as.matrix(x%*%design_pb)
stopifnot(all(colSums(design_pb)==d$F3n))
co <- as.data.table(fread(file.path(fig4,"细胞匹配.csv.gz")))[contrast=="both"]
stopifnot(nrow(co)==742,uniqueN(co$pid)==20,all(c(co$high,co$low)%in%colnames(x)),!anyDuplicated(c(co$high,co$low)))
both <- as.numeric(x["TGFBR1",]>0)+as.numeric(x["TGFBR2",]>0)
names(both) <- colnames(x)
stopifnot(all(both[co$high]==2),all(both[co$low]<2))
du <- sort(unique(co$pid))
ind <- sparseMatrix(i=seq_len(nrow(co)),j=match(co$pid,du),x=1)
lo <- as.matrix(x[,co$low]%*%ind)
hi <- as.matrix(x[,co$high]%*%ind)
pm <- cbind(lo,hi)
colnames(pm) <- paste0(rep(du,2),rep(c("_ref","_dual"),each=length(du)))
pair <- data.table(sample=colnames(pm),pid=rep(du,2),dual=rep(0:1,each=length(du)))
pair[,shared:=pid%in%d$pid]
pair[,group:=fib$group[match(pid,fib$pid)]]
pair[,pairs:=as.numeric(colSums(ind))[match(pid,du)]]
fwrite(d,"tables/01_主图3患者与M4丰度.csv");fwrite(pair,"tables/01_主图4受体配对患者.csv")
fwrite(co,"tables/01_受体状态原始匹配细胞.csv.gz")
fwrite(data.table(gene=rownames(pb),pb),"tables/01_M4模型原始计数.csv.gz")
fwrite(data.table(gene=rownames(pm),pm),"tables/01_双受体模型原始计数.csv.gz")
xr <- as.numeric(scale(rank(d$ISG15)))
ds <- model.matrix(~study+xr,d)
dm <- model.matrix(~factor(pid)+dual,pair)
Es<-list();gt<-list()
for(k in c("M4","Rec")){
 design <- if(k=="M4")ds else dm
 count <- if(k=="M4")pb else pm
 y <- DGEList(counts=count)
 keep <- rowSums(cpm(y)>=1)>=ceiling(ncol(count)*.30) & rowSums(y$counts)>=15
 y <- calcNormFactors(y[keep,,keep.lib.sizes=FALSE])
 v <- voom(y,design,plot=FALSE)
 fit <- eBayes(lmFit(v,design),robust=TRUE)
 tab <- as.data.table(topTable(fit,coef=ncol(design),number=Inf,sort.by="none"),keep.rownames="gene")
 if(k=="M4"){
  expect <- fread(file.path(fig3,"G_NMPR全基因逐项统计.csv"))
  stopifnot(setequal(tab$gene,expect$gene),max(abs(tab$t-expect$t[match(tab$gene,expect$gene)]))<1e-6)
 }
 Es[[k]] <- v$E;gt[[k]] <- tab
 fwrite(tab[order(-t)],paste0("tables/01_",k,"_全基因统计.csv.gz"))
}
saveRDS(list(net=net,gs=sets,ecm=ecm,d=d,pair=pair,ds=ds,dm=dm,Es=Es,gt=gt),"计算/inputs.rds")
print(c(raw=nrow(net0),net=nrow(net),tf=uniqueN(net$source),n=nrow(d),cells=sum(d$F3n),pair=nrow(co),overlap=length(intersect(du,d$pid)),nM=nrow(Es$M4),nR=nrow(Es$Rec)))

library(limma)
b <- readRDS("计算/inputs.rds")
common <- intersect(rownames(b$Es$M4),rownames(b$Es$Rec))
leave <- unique(c(b$ecm,"TGFB1","TGFBR1","TGFBR2"))
pool <- setdiff(common,leave)
net <- b$net
non <- net[target%in%pool]
elig <- non[,.N,source][N>=10 & (source%in%common | source%in%c("AP1_complex","NFKB_complex")),source]
net0 <- non[source%in%elig,.(source,target,mor)]
stopifnot(!any(net0$target%in%leave))
fwrite(net0,"tables/02_活性推断实际靶点_不含ECM.csv.gz")
acts <- list();stats <- list()
for(k in c("M4","Rec")){
 a <- b$Es[[k]][pool,,drop=FALSE]
 z <- t(scale(t(a)))
 z[!is.finite(z)]<-0
 ul <- as.data.table(decoupleR::run_ulm(mat=z,network=as.data.frame(net0),.source="source",.target="target",.mor="mor",minsize=10L,center=FALSE))
 stopifnot(!anyDuplicated(ul[,.(source,condition)]))
 m <- dcast(ul,source~condition,value.var="score")
 X <- as.matrix(m[,colnames(z),with=FALSE]);rownames(X) <- m$source
 stopifnot(all(is.finite(X)),setequal(rownames(X),elig))
 acts[[k]] <- X
 fwrite(data.table(TF=rownames(X),X),paste0("tables/02_",k,"_调控子活性.csv"))
 des <- if(k=="M4")b$ds else b$dm
 fit <- eBayes(lmFit(X,des),robust=TRUE)
 s <- as.data.table(topTable(fit,coef=ncol(des),number=Inf,sort.by="none",confint=TRUE),keep.rownames="source")
 s <- s[,.(source,beta=logFC,lo=CI.L,hi=CI.R,t,p=P.Value,q=adj.P.Val)]
 if(k=="Rec"){
  delta <- X[,21:40]-X[,1:20]
  s[,':='(n_up=rowSums(delta>0),med=apply(delta,1,median))]
  colnames(delta) <- b$pair[dual==1,pid]
  fwrite(data.table(TF=rownames(delta),delta),"tables/02_受体配对活性差值.csv")
 }
 setnames(s,names(s)[-1],paste0(k,"_",names(s)[-1]))
 stats[[k]] <- s
}
joint <- merge(stats$M4,stats$Rec,by="source")
joint <- merge(joint,net0[,.(n_tf=.N),source],by="source")
targets <- net[source%in%elig & target%in%ec14]
targets <- merge(targets,joint,by='source')
targets[,':='(predict=sign(mor*M4_beta),consistent=mor*M4_beta>0)]
info <- targets[,.(n14=.N,n_match=sum(consistent),target14=paste0(target,ifelse(mor>0,"(+)","(-)"),collapse="|")),source]
joint <- merge(joint,info,by="source",all.x=TRUE)
joint[is.na(n14),':='(n14=0L,n_match=0L)]
setorder(joint,M4_p,source)
joint[,rank_M4:=.I]
joint[,screen:=M4_p<.05 & n_match>=1]
joint[,rec_same:=sign(M4_beta)==sign(Rec_beta)]
fwrite(joint,"tables/02_全部转录因子排名与双受体checks.csv")
fwrite(targets,"tables/02_ECM14全部调控方向.csv")
saveRDS(list(acts=acts,delta=delta,s=joint,tg=targets,non=net0),"计算/调控子.rds")
print(joint[,.(n=.N,n14=sum(n14>0),nom=sum(M4_p<.05),sig=sum(M4_q<.05),screen=sum(screen))])
print(joint[screen==TRUE,.(source,M4_beta,M4_p,M4_q,Rec_beta,Rec_p,Rec_q,n_match,target14)],digits=3)

library(limma);library(edgeR)
b <- readRDS("计算/inputs.rds")
ac <- readRDS("计算/调控子.rds")
hits <- ac$tg[source%in%ac$s[screen==TRUE,source] & consistent==TRUE]
stopifnot(nrow(hits)==1L)
tf <- hits$source
tg <- hits$target
a <- fread(file.path(fig4,"细胞匹配.csv.gz"))[contrast=="pos"]
x <- readRDS(file.path(f2tmp,"Fib_raw.rds"))$x
stopifnot(nrow(a)==1070,uniqueN(a$pid)==22,all(x["ADAM12",a$high]>0),all(x["ADAM12",a$low]==0))
pid <- sort(unique(a$pid));ind <- sparseMatrix(i=seq_len(nrow(a)),j=match(a$pid,pid),x=1)
cm <- cbind(as.matrix(x[,a$low]%*%ind),as.matrix(x[,a$high]%*%ind))
colnames(cm)<-paste0(rep(pid,2),rep(c("_ref","_pos"),each=length(pid)))
fwrite(a,"tables/03_ADAM12匹配编号.csv.gz")
fwrite(data.table(gene=rownames(cm),cm),"tables/03_ADAM12匹配原始计数.csv.gz")
d <- data.frame(pid=rep(pid,2),pos=rep(0:1,each=length(pid)))
des <- model.matrix(~factor(pid)+pos,d)
y <- DGEList(counts=cm)
keep <- rowSums(cpm(y)>=1)>=ceiling(ncol(cm)*.30) & rowSums(y$counts)>=15
y <- calcNormFactors(y[keep,,keep.lib.sizes=FALSE])
vo <- voom(y,des,plot=FALSE)
fa <- eBayes(lmFit(vo,des),robust=TRUE)
gt <- as.data.table(topTable(fa,coef=ncol(des),n=Inf,sort.by="none",confint=TRUE),keep.rownames="gene")
old <- fread(file.path(fig4,"F3_ADAM12配对全基因差异.csv"))
stopifnot(max(abs(gt$t[match(old$gene,gt$gene)]-old$t))<1e-6)
b$Es$ADAM <- vo$E
b$gt$ADAM <- gt
fwrite(gt,"tables/03_ADAM12患者配对表达统计.csv.gz")
univ <- intersect(rownames(b$Es$Rec),rownames(b$Es$ADAM))
skip <- unique(c(ec14,"COL11A1","TGFBR1","TGFBR2"))
genes <- list()
for(k in grep("^REACTOME_",names(b$gs),value=TRUE)){
 st <- unique(b$gs[[k]])
 if(!tg%in%st || any(!st%in%b$ecm) || length(st)>=length(b$ecm))next
 ge <- intersect(univ,setdiff(st,skip))
 if(length(ge)>=10L)genes[[k]] <- ge
}
allp <- as.data.table(utils::stack(genes))
setnames(allp,c("gene","module"));allp[,module:=as.character(module)]
fwrite(allp,"tables/03_全部非循环基质模块基因.csv")
sur <- list();plst <-list()
for(key in c("Rec","ADAM")){
 expr <- b$Es[[key]]
 nt <- ncol(expr)/2
 pat <- sub("_[^_]+$","",colnames(expr)[1:nt])
 stopifnot(identical(pat,sub("_[^_]+$","",colnames(expr)[nt+1:nt])))
 for(nm in names(genes)){
  gg <- genes[[nm]]
  sc <- colMeans(expr[gg,,drop=FALSE])
  V <- data.table(context=key,module=nm,pid=pat,high=as.numeric(sc[nt+1:nt]),low=as.numeric(sc[1:nt]))
  V[,delta:=high-low]
  wp <- wilcox.test(V$delta,mu=0,alternative="two.sided",exact=TRUE)
  sur[[paste(key,nm)]] <- data.table(context=key,module=nm,n=nt,nGenes=length(gg),up=sum(V$delta>0),median=median(V$delta),avg=mean(V$delta),p=wp$p.value)
  plst[[paste(key,nm)]] <- V
 }
}
mm <- rbindlist(sur)
mm[,q:=p.adjust(p,"BH"),by=context]
mm[,q_all:=p.adjust(p,"BH")]
fwrite(mm,"tables/03_配对功能模块统计.csv")
fwrite(rbindlist(plst),"tables/03_逐患者功能模块差值.csv")
edge <- fread(db,quote="")[source_genesymbol==tf & target_genesymbol%in%b$ecm]
fwrite(edge,"tables/03_候选因子所有ECM调控记录.csv")
G <- list()
for(k in names(b$gt)){
 sel <- b$gt[[k]][gene%in%c(tf,ec14,b$net[source==tf&target%in%b$ecm,target]),.(gene,logFC,t,P.Value,adj.P.Val)]
 sel[,context:=k]
 G[[k]] <- sel
}
gtab <- rbindlist(G)
fwrite(gtab,"tables/03_调控关系及基因效应.csv")
xp <- data.table(pid=b$d$pid,study=b$d$study,M4=b$d$ISG15,FOSL1_activity=ac$acts$M4[tf,],ITGAV=b$Es$M4[tg,])
fwrite(xp,"tables/03_17例患者候选与靶点.csv")
cc <- summary(lm(ITGAV~study+FOSL1_activity,data=xp))$coefficients
fwrite(as.data.table(cc,keep.rownames="variable"),"tables/03_先验边与患者表达方向.csv")
print(mm[,.(context,module=sub("REACTOME_","",module),nGenes,up,median,p,q,q_all)],digits=3)
print(gtab[gene==tg],digits=3)
saveRDS(list(hits=hits,genes=genes,mm=mm,pl=rbindlist(plst),gt=gtab,Es=b$Es,xp=xp),"计算/功能模块.rds")

library(limma);library(edgeR)
ac <- readRDS("计算/调控子.rds")
b <- readRDS("计算/inputs.rds")
z <- readRDS("计算/功能模块.rds")
ft <- z$hits$source;tag <- z$hits$target
screen <- ac$s[n14>0]
stopifnot(nrow(screen)==51,ft=="FOSL1",tag=="ITGAV",z$hits$mor==-1)
fwrite(screen,"tables/A_51个关联ECM14的调控因子.csv")
fwrite(data.table(stage=c("signed_regulators","expressed_and_10_targets","linked_ECM14","nominal_and_compatible","replicated_direction_nominal"),n=c(uniqueN(b$net$source),nrow(ac$s),nrow(screen),sum(screen$screen),sum(screen$screen&screen$rec_same&screen$Rec_p<.05))),"tables/A_入选轨迹.csv")
eff <- list()
for(k in c("M4","Rec","ADAM")){
 if(k!="ADAM"){
  s <- ac$s[source==ft]
  p <- if(k=="M4")s$M4_p else s$Rec_p
  pv <- if(k=="M4")s$M4_q else s$Rec_q
  a <- if(k=="M4")s$M4_beta else s$Rec_beta
  lo <- if(k=="M4")s$M4_lo else s$Rec_lo
  hi <- if(k=="M4")s$M4_hi else s$Rec_hi
  eff[[paste0("TF",k)]] <- data.table(metric=ft,model=k,n=if(k=="M4")17L else 20L,beta=a,low=lo,high=hi,p=p,q=pv)
 }
 fn <- switch(k,M4="01_M4模型原始计数.csv.gz",Rec="01_双受体模型原始计数.csv.gz",ADAM="03_ADAM12匹配原始计数.csv.gz")
 v <- fread(file.path("tables",fn))
 mat <- as.matrix(v[,-1]);rownames(mat) <- v$gene
 n <- switch(k,M4=17L,Rec=20L,ADAM=22L)
 pid <- rep(seq_len(n),2);pos <- rep(0:1,each=n)
 des <- switch(k,M4=b$ds,Rec=b$dm,ADAM=model.matrix(~factor(pid)+pos))
 y <- DGEList(counts=mat)
 keep <- rowSums(cpm(y)>=1)>=ceiling(ncol(mat)*.3) & rowSums(y$counts)>=15
 y <- calcNormFactors(y[keep,,keep.lib.sizes=FALSE])
 vo <- voom(y,des,plot=FALSE)
 fit <- eBayes(lmFit(vo,des),robust=TRUE)
 tab <- as.data.table(topTable(fit,coef=ncol(des),number=Inf,sort.by="none",confint=TRUE),keep.rownames="gene")
 tt <- tab[gene==tag]
 stopifnot(abs(tt$logFC-z$gt[gene==tag & context==k,logFC])<1e-7)
 eff[[paste0("gene",k)]] <- data.table(metric=tag,model=k,n=n,beta=tt$logFC,low=tt$CI.L,high=tt$CI.R,p=tt$P.Value,q=tt$adj.P.Val)
}
x <- rbindlist(eff)
x <- x[order(match(metric,c(ft,tag)),match(model,c("M4","Rec","ADAM")))]
fwrite(x,"tables/B_活性和靶点效应与置信区间.csv")
shared <- z$mm[,.(ntests=.N,both=sum(median>0 & q<.05)),module][ntests==2 & both==2,module]
stopifnot(length(shared)==1,shared=="REACTOME_SYNDECAN_INTERACTIONS")
fwrite(z$mm[module==shared],"tables/D_共同模块患者统计.csv")
fwrite(z$pl[module==shared],"tables/D_共同模块患者配对差值.csv")
members <- z$genes[[shared]]
cg <- list()
for(k in c("Rec","ADAM")){
 ex <- z$Es[[k]][members,,drop=FALSE]
 n <- ncol(ex)/2
 dm <- ex[,n+1:n]-ex[,1:n]
 rownames(dm) <- members
 colnames(dm) <- sub("_[^_]+$","",colnames(ex)[1:n])
 cg[[k]] <- data.table(gene=members,avg=rowMeans(dm),median=apply(dm,1,median),up=rowSums(dm>0),context=k)
 fwrite(data.table(gene=members,dm),paste0("tables/C_",k,"_22成员逐例变化.csv"))
}
m <- dcast(rbindlist(cg),gene~context,value.var=c("avg","median","up"))
m[,family:=fcase(grepl("^SDC",gene),"Syndecans",grepl("^ITG",gene),"Integrins",grepl("^COL",gene),"Collagens",gene%in%c("FN1","THBS1","TNC"),"Matrix proteins",default="Other")]
m <- m[order(match(family,c("Syndecans","Integrins","Collagens","Matrix proteins","Other")),gene)]
fwrite(m,"tables/C_共同功能模块成员变化.csv")
fwrite(data.table(source=ft,target=tag,relation="CollecTRI negative prior",evidence="PMID 23319049",sign=-1),"tables/C_先验调控边.csv")
p <- z$pl[module==shared]
pool <- dcast(p,pid~context,value.var="delta")
print(x,digits=4);print(z$mm[module==shared],digits=4)
print(pool[complete.cases(pool),.(n=.N,both=sum(Rec>0&ADAM>0))])
print(m[,.(n=.N,means_up=sum(avg_Rec>0 & avg_ADAM>0))])
fwrite(pool,"tables/D_共同患者模块变化.csv")

writeLines(capture.output(list(R=R.version.string, packages=loadedNamespaces())),"checks/R环境.txt")
Sys.setenv(S3_SOURCE=file.path(work,"tables"),S3_OUTPUT=file.path(work,"plots"))
source(file.path(scriptHome,"02_plots拼图与独立面板.R"),encoding="UTF-8")
source(file.path(scriptHome,"06_实测值复核.R"),encoding="UTF-8")
