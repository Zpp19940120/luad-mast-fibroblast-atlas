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
b <- readRDS("计算/F3.rds")
root <- normalizePath(Sys.getenv("S4_PROJECT","../../.."),winslash="/")
pos <- fread(file.path(root,"results/Figure4/tables/F3_ADAM12配对全基因差异.csv"))
pool <- setdiff(pos[ECM==TRUE]$gene,c('TGFB1','TGFBR1','TGFBR2','ADAM12'))
print(setdiff(b$gt[gene%in%b$ecm]$gene,pos[ECM==TRUE]$gene))
stopifnot(all(pool%in%b$ecm))
mg <- fread('inputs/MGI.txt',select=c(1,3,4,6,7),quote="")
setnames(mg,c('key1','taxon','symbol','mgi','hgnc'))
mg<-unique(mg[taxon%in%c(9606,10090)])
mg<-mg[,if(.N==2L & uniqueN(taxon)==2L).(gene=symbol[taxon==9606],mouse=symbol[taxon==10090],hgnc=hgnc[taxon==9606],mgi=mgi[taxon==10090]),by=key1]
mg <- mg[!duplicated(gene) & !duplicated(gene,fromLast=TRUE) & !duplicated(mouse) & !duplicated(mouse,fromLast=TRUE)]
gi <- fread('tables/C_小鼠原始注释.csv.gz')[kind=='Gene Expression']
gi <- gi[!duplicated(symbol) & !duplicated(symbol,fromLast=TRUE)]
cc <- fread("tables/C_逐鼠原始计数.csv.gz")
C <- as.matrix(cc[,-1]);rownames(C)<-cc$gene
mm <- fread('inputs/GSE278974_B16F10_counts_matrix.csv.gz')
D <- as.matrix(mm[,grep('^fibroblast_',names(mm)),with=FALSE]);rownames(D) <- mm[[1]]
stopifnot(ncol(C)==6,ncol(D)==7,all(D==round(D)),all(D>=0),!anyDuplicated(rownames(D)))
nc <- calcNormFactors(DGEList(C))
nd <- calcNormFactors(DGEList(D))
w <- merge(b$gt[gene%in%pool,.(gene,logFC,t)],mg,by="gene",all.x=TRUE)
w[,ensembl:=gi$ensembl[match(mouse,gi$symbol)]]
okc <- rownames(C)[rowSums(cpm(nc)>=1)>=2]
okd <- rownames(D)[rowSums(cpm(nd)>=1)>=3]
w[,inC:=mouse%in%okc];w[,inD:=ensembl%in%okd]
w[,included:=inC & inD]
w[included==TRUE,weight:=t/sum(abs(t))]
wt <- w[included==TRUE]
stopifnot(!anyDuplicated(wt$ensembl),all(complete.cases(wt$weight)),abs(sum(abs(wt$weight))-1)<1e-8)
fwrite(w,'tables/CD_全量人鼠同源基因及固定权重.csv')
print(w[,.(candidate=.N,oneToOne=sum(!is.na(mouse)),C=sum(inC),D=sum(inD),both=sum(included))])
q1 <- fread("tables/C_逐鼠Adam12表达.csv")
stopifnot(identical(q1$mouse,colnames(C)))
q2 <- data.table(sample=colnames(D),group=ifelse(grepl('ctrl',colnames(D)),'Control','Adam12 cKO'),reads=colSums(D),TMM=nd$samples$norm.factors)
q2[,Adam12_norm:=cpm(nd)[gi[symbol=='Adam12']$ensembl,]]
Cnorm <- cpm(nc,log=TRUE,prior.count=1)
Dnorm <- cpm(nd,log=TRUE,prior.count=1)
stopifnot(all(abs(Cnorm['Adam12',]-q1$logCPM)<1e-6))
for(k in c('C','D')){
 L <- if(k=='C')Cnorm[wt$mouse,,drop=FALSE] else Dnorm[wt$ensembl,,drop=FALSE]
 rownames(L) <- wt$gene
 Z <- scale(t(L))
 H <- t(Z)*wt$weight
 stopifnot(all(is.finite(H)))
 sc <- colSums(H)
 if(k=='C') q1[,ECM:=sc] else q2[,ECM:=sc]
 fwrite(data.table(gene=rownames(L),L),paste0('tables/',k,'_各基因标准化表达.csv'))
 fwrite(data.table(gene=rownames(L),H),paste0('tables/',k,'_每个基因的分数贡献.csv'))
}
fwrite(q1,'tables/C_各动物的Adam12与ECM.csv')
fwrite(q2,'tables/D_各样本的ECM.csv')
res <- list()
for(i in seq_len(3)){
 dt <- if(i<3)q1 else q2
 col <- c("logCPM","ECM","ECM")[i]
 X <- dt[[col]]
 ko <- grepl("cKO",dt$group)
 u <- mean(X[ko])-mean(X[!ko])
 perms <- combn(length(X),sum(ko),FUN=function(j)mean(X[j])-mean(X[-j]))
 pv <- mean(abs(perms)>=(abs(u)-1e-12))
 res[[i]] <- data.table(model=c("Tgfbr2 cKO","Tgfbr2 cKO","Adam12 cKO")[i],endpoint=col,control=mean(X[!ko]),KO=mean(X[ko]),diff=u,
                         ctrl_n=sum(!ko),ko_n=sum(ko),nPerm=length(perms),p=pv)
 fwrite(data.table(delta=perms),paste0('tables/CD_',i,'_全部置换效应.csv'))
}
eff <- rbindlist(res)
eff[,q:=p.adjust(p,"BH")]
fwrite(eff,'tables/CD_逐模型效应及双侧精确置换检验.csv')
print(q2);print(eff);print(round(Cnorm[c('Adam12','Tgfbr2','Lrrc15','Col1a1','Col3a1'),],2))
