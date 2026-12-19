if (!nzchar(Sys.getenv("LUAD_ROOT"))) stop("Set LUAD_ROOT or use pipeline.py")
project <- Sys.getenv("S2_PROJECT",Sys.getenv("LUAD_ROOT"))
scripts <- Sys.getenv("S2_SCRIPTS", file.path(project,"results/FigureS2/scripts"))
wd <- file.path(project,"analysis/supplement/FigureS2")
dir.create(wd, recursive=TRUE, showWarnings=FALSE)
invisible(setwd(wd))
library(Matrix)
library(data.table)
setDTthreads(3);RhpcBLASctl::blas_set_num_threads(4)
options(stringsAsFactors=FALSE, warn=1,width=132)
seed <- 20261221L;set.seed(seed)
src <- file.path(project,"results/Figure2/tables")
ca <- file.path(project,"analysis/Figure2/cache")
refgeo <- file.path(Sys.getenv("LUAD_ROOT"),"inputs/geo/GSE243013")
cohort <- c("In-house","GSE241934","GSE207422")
gps <- c("MPR+","NMPR")

for(folder in c("计算","checks","tables","inputs"))dir.create(folder,showWarnings=FALSE)
if(Sys.getenv("S2_REEXTRACT","0")=="1"){
 for(f in c("公开队列元数据去重预核对.py","01_外部病例与标签.py","02_提取外部计数.cpp","02b_从完整矩阵提取.py")){
   stopifnot(file.copy(file.path(scripts,f),file.path(wd,f),overwrite=TRUE))
 }
 python <- Sys.getenv("S2_PYTHON","python")
 if(!file.exists(python))python <- "python"
 for(f in c("公开队列元数据去重预核对.py","01_外部病例与标签.py","02b_从完整矩阵提取.py")){
  status <- system2(python,shQuote(file.path(wd,f)))
  stopifnot(status==0)
 }
}
stopifnot(file.exists("checks/外部计数校验.txt"),file.exists("计算/selected.tsv"))
u <- as.data.table(readRDS("../../Figure1/reconstruction/cache/66例/pca.rds")$d)
u[,bc:=sub("-[0-9]+$","",sub(".*_","",cell))]
inc <- fread("队列去重预核对.csv")
keepID <- inc[grepl("^候选",预审状态),GSE243013]
meta <- fread(file.path(refgeo,"../../肺腺癌免疫治疗样本.tsv"))[cohort=="GSE243013" & sample_id %in% keepID]
stopifnot(nrow(meta)==25,uniqueN(meta$patient_id)==25,all(meta$timepoint=="post"),all(meta$tissue=="primary_tumor_or_tumor_bed"),
          all(meta$regimen_stratum=="anti_PD1_plus_chemo" & meta$histology=="LUAD" & meta$targeted_therapy=="No"))
a <- fread(file.path(refgeo,"GSE243013_NSCLC_immune_scRNA_metadata.csv.gz"),select=c("sampleID","cellID","n_genes_by_counts","total_counts","cancer_type","pathological_response","targeted_therapy","anti-PD1_therapy","chemotherapy"))[sampleID %in% keepID]
setnames(a,c("n_genes_by_counts","total_counts"),c("nGene","UMI"))
a[,bc:=sub("-[0-9]+$","",sub("^[^-_]+[-_]","",cellID))]
stopifnot(all(grepl("^[ACGT]{16}$",a$bc)),all(a$cancer_type=="LUAD"),all(a$targeted_therapy=="No"))
r <- unique(a[,.(sampleID,pathological_response,anti_PD1=get("anti-PD1_therapy"),chemotherapy)])
stopifnot(nrow(r)==25,all(r$pathological_response==meta$path_response_reported[match(r$sampleID,meta$sample_id)]))
s <- u[grepl("^[ACGT]{16}$",bc),.(pid,batch,bc,UMI,nGene)]
cross <- merge(a[,.(sampleID,bc,UMI,nGene)],s,by=c("bc","UMI","nGene"),allow.cartesian=TRUE)
self <- merge(a[,.(sampleID,bc,UMI,nGene)],a[,.(id2=sampleID,bc,UMI,nGene)],by=c("bc","UMI","nGene"),allow.cartesian=TRUE)[sampleID!=id2]
meta[,match_main:=tabulate(match(cross$sampleID,sample_id),nbins=.N)]
meta[,match_external:=tabulate(match(self$sampleID,sample_id),nbins=.N)]
fwrite(meta[,.(patient_id,sample_id,histology,timepoint,tissue,pd1_agent,chemotherapy,targeted_therapy,path_response,n_cells,match_main,match_external)],"tables/CD_去重样本及临床记录.csv",bom=TRUE)
print(table(meta$path_response));print(u[,.(patients=uniqueN(pid),barcode_comparable=sum(grepl("^[ACGT]{16}$",bc))),batch])
print(c(nrow(cross),nrow(self)));print(meta[match_main>0|match_external>0,.(sample_id,match_main,match_external)])

q <- readRDS(file.path(ca,"Fib_raw.rds"))
a <- fread(file.path(src,"Fib_tSNE及亚群.csv.gz"))
st0 <- fread(file.path(src,"患者亚群丰度.csv"))[key=="Fib" & total>=20]
u <- dcast(st0,pid+group+study+total~state,value.var="count")
eligible <- u[C7>=10 & COL11A1>=10]
stopifnot(nrow(eligible)==24,sum(eligible$group=="NMPR")==15)
a <- a[pid%in%eligible$pid & state %in% c("C7","COL11A1")]
a[,code:=ifelse(state=="C7","F2","F3")]
a[,id:=paste(pid,code,sep="_")]
samples <- a[,.(cells=.N,rawUMI=sum(umi)),.(pid,group,code,id)][order(pid,code)]
stopifnot(nrow(samples)==48,all(samples$cells>=10),all(a$cell %in% colnames(q$x)))
x <- q$x[,a$cell,drop=FALSE]
m <- sparseMatrix(i=seq_len(nrow(a)),j=match(a$id,samples$id),x=1)
y <- as.matrix(x%*%m)
colnames(y)<-samples$id
samples[,modelUMI:=colSums(y)]
fwrite(samples,"tables/A_逐患者配对信息.csv")
fwrite(data.table(gene=rownames(y),y),"tables/A_配对伪合并原始计数.csv.gz")
rm(q,x);invisible(gc())
library(edgeR);library(limma)
design <- model.matrix(~factor(pid)+factor(code,levels=c("F2","F3")),data=samples)
stopifnot(ncol(design)==25,qr(design)$rank==25)
dge <- DGEList(counts=y)
ok <- filterByExpr(dge,group=samples$code,min.count=5,min.total.count=15)
dge <- calcNormFactors(dge[ok,,keep.lib.sizes=FALSE],method="TMM")
vo <- voom(dge,design,plot=FALSE)
model <- eBayes(lmFit(vo,design),robust=TRUE)
de <- as.data.table(topTable(model,coef=ncol(design),number=Inf,sort.by="none"),keep.rownames="gene")
omit <- unique(fread(file.path(src,"三谱系标记气泡表.csv"))[key=="Fib",gene])
de[,rank_included:=!(gene %in% omit)]
fwrite(de[order(P.Value)],"tables/A_F3比F2_全部差异.csv")
pathsets <- file.path(project,"analysis/Figure3/response/cache/全通路.rds")
if(file.exists(pathsets)){
 sets <- readRDS(pathsets)
} else {
 go <- as.data.table(msigdbr::msigdbr(species="Homo sapiens",category="C5",subcategory="GO:BP"))[,.(gs_name,gene_symbol)]
 re <- as.data.table(msigdbr::msigdbr(species="Homo sapiens",category="C2",subcategory="CP:REACTOME"))[,.(gs_name,gene_symbol)]
 gs <- unique(rbind(go,re))
 sets <- split(gs$gene_symbol,gs$gs_name)
}
r <- de[rank_included==TRUE,setNames(t,gene)]
set.seed(seed)
en <- fgsea::fgseaMultilevel(pathways=sets,stats=r,minSize=15,maxSize=500,eps=1e-9,nPermSimple=3000,nproc=1)
setorder(en,pval,pathway)
saveRDS(en,"计算/A_通路.rds")
fwrite(en,"tables/A_GO和Reactome全部通路.csv",sep2=c("","|",""))
print(table(samples$code));print(c(nGenes=nrow(de),nPath=nrow(en),nSig=sum(en$padj<.05)))
print(en[NES<0,.(pathway,NES,pval,padj)][1:9],digits=3)
print(en[NES>0,.(pathway,NES,pval,padj)][1:9],digits=3)

q <- readRDS(file.path(ca,"Mast_raw.rds"))
ref <- fread(file.path(src,"Mast_tSNE及亚群.csv.gz"))
stopifnot(nrow(ref)==6295,sum(ref$state=="ISG15")==228)
glist <- fread(file.path(refgeo,"GSE243013_genes.csv.gz"))[[1]]
stopifnot(length(glist)==31831)
eligible <- intersect(rownames(q$x),unique(glist))
eligible <- eligible[!grepl("^(MT-|RP[SL][0-9]|ENSG)",eligible)]
xx <- q$x[eligible,ref$cell,drop=FALSE]
xx@x <- log1p(xx@x*rep(1e4/ref$umi,diff(xx@p)))
ref[,isM4:=state=="ISG15"]
set.seed(seed+3)
ids <- ref[,.(M4=sum(isM4),cells=.N),by=pid][order(-M4,-cells,pid)]
ids[,fold:=rep(1:5,length.out=.N)]
ref[,fold:=ids$fold[match(pid,ids$pid)]]
ref[,oof:=NA_real_]
loggenes <- list()
for(k in c(1:5,0)){
 tr <- if(k==0)seq_len(nrow(ref)) else which(ref$fold!=k)
 tf <- copy(ref[tr])
 tf[,id:=paste(pid,isM4,sep="_")]
 n <- tf[,.N,by=.(pid,isM4,id)]
 n[,keep:=.N==2,by=pid]
 ok <- n[keep==TRUE,pid]
 ix <- which(tf$pid %in% ok)
 mix <- sparseMatrix(i=ix,j=rep(1L,length(ix)),x=ifelse(tf$isM4[ix],1,-1)/n$N[match(tf$id[ix],n$id)]/uniqueN(ok),dims=c(nrow(tf),1))
 effects <- as.numeric(xx[,tr]%*%mix)
 stat <- data.table(gene=rownames(xx),diff=effects)[order(-diff,gene)]
 feat <- rbind(head(stat,30),tail(stat,15))
 loggenes[[paste0("fold",k)]] <- feat[,fold:=k]
 dat <- as.data.frame(t(as.matrix(xx[feat$gene,,drop=FALSE])))
 train <- dat[tr,,drop=FALSE]
 train$label <- factor(ifelse(ref$isM4[tr],"M4","other"),levels=c("other","M4"))
 mod <- ranger::ranger(dependent.variable.name="label",data=train,probability=TRUE,num.trees=500,mtry=7,min.node.size=5,seed=seed+5+k,num.threads=4)
 if(k!=0){
  va <- which(ref$fold==k)
  stopifnot(!any(ref$pid[tr] %in% ref$pid[va]))
  ref$oof[va] <- predict(mod,data=dat[va,,drop=FALSE],num.threads=4)$predictions[,"M4"]
 }
}
ref[,classPred:=oof>=0.5]
tp <- ref[isM4==TRUE & classPred==TRUE,.N]
fp <- ref[isM4==FALSE & classPred==TRUE,.N]
fn <- ref[isM4==TRUE & classPred==FALSE,.N]
P <- tp/(tp+fp);R <- tp/(tp+fn)
perf <- data.table(n=nrow(ref),truth=sum(ref$isM4),tp,fp,fn,precision=P,recall=R,F1=2*P*R/(P+R),threshold=.5)
fwrite(perf,"tables/C_M4识别性能.csv")
fwrite(ref[,.(pid,cell,state,fold,oof,classPred)],"tables/C_主队列按患者留出预测.csv.gz")
fwrite(rbindlist(loggenes),"tables/C_M4各折建模特征.csv")
saveRDS(list(fit=mod,features=feat$gene,threshold=.5),"计算/M4模型.rds")
print(perf);print(feat$gene)

fib <- fread(file.path(src,"患者亚群丰度.csv"))[key=="Fib" & total>=20]
fib <- dcast(fib,pid+study+group+total~state,value.var="pct")
org <- fread(file.path(project,"results/Figure1/tables/患者细胞组成.csv"))[type %in% c("Endothelial","Mural")]
org <- dcast(org,pid~type,value.var="pct")
old <- readRDS(file.path(ca,"统计.rds"))
pred <- list()
stopifnot(nrow(old$pairs)==88L)
for(k in seq_len(nrow(old$pairs))){
 xa <- old$pairs$x[k];yb <- old$pairs$y[k]
 z <- old$rawmat[is.finite(get(xa)) & is.finite(get(yb)),.(a=get(xa),b=get(yb),group)]
 pred[[k]] <- z[,{
  tt <- cor.test(a,b,method="spearman",exact=FALSE)
  .(n=.N,rho=as.numeric(tt$estimate),p=tt$p.value,x=xa,y=yb)
 },by=group]
}
pre <- rbindlist(pred)
pre[,q:=p.adjust(p,"BH"),by=group]
fwrite(pre,"tables/B_原比较集合及校正.csv")
d <- merge(fib,org,by="pid")
stopifnot(nrow(d)==55)
fwrite(d,"tables/B_患者级基质血管组成.csv")
cmp <- pre[x %in% c("C7","COL11A1") & y %in% c("Endothelial","Mural"),.(group,x,y,n,rho,p,q)]
set.seed(seed+101L)
pairs <- list()
for(ii in seq_len(nrow(cmp))){
 el <- cmp[ii]
 sub <- d[group==el$group]
 a <- sub[[el$x]]; b <- sub[[el$y]]
 n <- nrow(sub)
 obs <- cor.test(a,b,method="spearman",exact=FALSE)
 stopifnot(n==el$n,abs(el$rho-unname(obs$estimate))<1e-9,abs(el$p-obs$p.value)<1e-8)
 ids <- matrix(sample.int(n,5000*n,replace=TRUE),n)
 ra <- matrixStats::colRanks(matrix(a[ids],n),ties.method="average",preserveShape=TRUE)-(n+1)/2
 rb <- matrixStats::colRanks(matrix(b[ids],n),ties.method="average",preserveShape=TRUE)-(n+1)/2
 z <- colSums(ra*rb)/sqrt(colSums(ra^2)*colSums(rb^2))
 pairs[[ii]] <- cbind(el,data.table(lo=unname(quantile(z,.025,na.rm=TRUE)),hi=unname(quantile(z,.975,na.rm=TRUE))))
}
B <- rbindlist(pairs)
fwrite(B,"tables/B_共现与95CI.csv")
print(B,digits=4)
ext <- fread("tables/C_D_候选病例及原注释细胞数.csv")
ext[, `:=`(reg_pct=100*Treg/T,tex_pct=100*Tex/CD8)]
stopifnot(nrow(ext)==25,all(ext$CD8>=20),all(ext$T>=20),sum(ext$Mast>=20)==21)
fwrite(ext,"tables/CD_外部免疫构成.csv")
print(ext[,.(n=.N,reg=median(reg_pct),tex=median(tex_pct)),group])
print(wilcox.test(reg_pct~group,ext,exact=FALSE,correct=FALSE))

library(ranger)
stopifnot(file.exists("checks/外部计数校验.txt"))
ids <- fread("计算/rows.tsv",header=FALSE,col.names=c("i","sid","bc","umi","ng"))
v <- fread("计算/selected.tsv",header=FALSE,col.names=c("i","j","x"))
glist <- fread(file.path(refgeo,"GSE243013_genes.csv.gz"))[[1]]
stopifnot(length(glist)==31831,uniqueN(ids$bc)==nrow(ids),setequal(ids$i,v$i))
mat <- sparseMatrix(i=match(v$i,ids$i),j=v$j,x=as.numeric(v$x),dims=c(nrow(ids),31831),dimnames=list(ids$bc,glist))
ids[,umi_read:=as.numeric(Matrix::rowSums(mat))]
ids[,ng_read:=as.numeric(Matrix::rowSums(mat>0))]
print(ids[,.(cells=.N,umis=sum(umi),nonzeros=sum(ng),umi_match=sum(umi==umi_read),ng_match=sum(ng==ng_read))])
stopifnot(all(ids$umi==ids$umi_read),all(ids$ng==ids$ng_read))
mdl <- readRDS("计算/M4模型.rds")
gj <- match(glist,mdl$features)
ix <- which(!is.na(gj))
stopifnot(length(unique(gj[ix]))==45,mdl$threshold==0.5)
map <- sparseMatrix(i=ix,j=gj[ix],x=1,dims=c(length(glist),length(mdl$features)),dimnames=list(glist,mdl$features))
X <- as.matrix(mat %*% map)
dat <- as.data.frame(log1p(X/ids$umi*1e4))
ids[,score:=predict(mdl$fit,data=dat,num.threads=4)$predictions[,"M4"]]
ids[,M4like:=score>=mdl$threshold]
fwrite(cbind(ids,as.data.table(X)),"tables/C_外部肥大细胞预测和45基因计数.csv.gz")
ext <- fread("tables/CD_外部免疫构成.csv")
merged <- merge(ext,ids[,.(nM=.N,k=sum(M4like),m4_pct=100*mean(M4like)),sid],by="sid",all=TRUE)
stopifnot(nrow(merged)==25,all(merged$nM==merged$Mast))
merged[,useD:=(Mast>=20 & CD8>=20)]
merged[Mast<20,m4_pct:=NA_real_]
fwrite(merged,"tables/CD_外部逐样本.csv")
print(merged[,.(sid,group,Mast,k,m4_pct,reg_pct,tex_pct)][order(group,m4_pct)],digits=3)

summaryC <- list()
for(z in c("reg_pct","m4_pct")){
 ar <- merged[group=="MPR+" & !is.na(get(z)),get(z)]
 br <- merged[group=="NMPR" & !is.na(get(z)),get(z)]
 wt <- wilcox.test(br,ar,exact=FALSE,correct=FALSE,alternative="two.sided")
 summaryC[[z]] <- data.table(variable=z,nM=length(ar),nN=length(br),medianM=median(ar),q25M=quantile(ar,.25),q75M=quantile(ar,.75),medianN=median(br),q25N=quantile(br,.25),q75N=quantile(br,.75),delta=median(br)-median(ar),U=as.numeric(wt$statistic),p=wt$p.value)
}
statC <- rbindlist(summaryC)
statC[,q:=p.adjust(p,"BH")]
fwrite(statC,"tables/C_两组免疫状态比较.csv")
set.seed(seed+207L)
summaryD <- list()
for(z in gps){
 sub <- merged[useD==TRUE & group==z][order(sid)]
 n <- nrow(sub)
 x <- as.numeric(scale(rank(sub$m4_pct)))
 y <- as.numeric(scale(rank(sub$tex_pct)))
 rho <- sum(x*y)/(n-1)
 stopifnot(abs(rho-cor(sub$m4_pct,sub$tex_pct,method="spearman"))<1e-10)
 b <- 99999L
 ip <- matrixStats::colRanks(matrix(runif(n*b),n),ties.method="first",preserveShape=TRUE)
 null <- as.numeric(crossprod(x,matrix(y[ip],n)))/(n-1)
 prob <- (1+sum(abs(null)>=abs(rho)-1e-12))/(b+1)
 summaryD[[z]] <- data.table(group=z,n=n,rho=rho,p=prob,permutations=b)
}
statD <- rbindlist(summaryD)
statD[,q:=p.adjust(p,"BH")]
fwrite(statD,"tables/D_M4样与耗竭型CD8.csv")
print(statC);print(statD)

en <- readRDS("计算/A_通路.rds")
show <- c("GOBP_HUMORAL_IMMUNE_RESPONSE","REACTOME_COMPLEMENT_CASCADE","GOBP_RESPONSE_TO_CYTOKINE","GOBP_REGULATION_OF_INFLAMMATORY_RESPONSE","GOBP_NEGATIVE_REGULATION_OF_ENDOTHELIAL_CELL_APOPTOTIC_PROCESS",
 "REACTOME_COLLAGEN_FORMATION","REACTOME_INTEGRIN_CELL_SURFACE_INTERACTIONS","REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION","REACTOME_ECM_PROTEOGLYCANS","REACTOME_DEGRADATION_OF_THE_EXTRACELLULAR_MATRIX")
lab <- c("Humoral immune response","Complement cascade","Response to cytokines","Inflammatory regulation","Endothelial apoptosis inhibition","Collagen formation","Integrin interactions","ECM organization","ECM proteoglycans","ECM degradation")
A <- en[match(show,pathway)]
stopifnot(all(A$pathway==show),all(A$padj<.05))
A[,display:=lab]
A[,direction:=ifelse(NES>0,"F3","F2")]
fwrite(A,"tables/A_展示通路及核心基因.csv",sep2=c("","|",""))

writeLines(capture.output(list(R=R.version.string, packages=loadedNamespaces())),"checks/R环境.txt")
Sys.setenv(S2_SOURCE=file.path(wd,"tables"),S2_OUTPUT=file.path(wd,"checks","复现成图"))
source(file.path(scripts,"02_plots拼图与独立面板.R"),encoding="UTF-8")
