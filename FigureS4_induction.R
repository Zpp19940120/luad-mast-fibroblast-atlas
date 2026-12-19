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
xx <- readxl::read_xlsx("inputs/GSE201506_Total_RNA_Control_TGF-beta1.xlsx",sheet=1)
ids <- as.character(xx[[1]])
X <- as.matrix(xx[,-1])
rownames(X) <- ids
stopifnot(ncol(X)==8,all(is.finite(X)),min(X)>=0,!anyDuplicated(ids))
donors <- c('F2','F5','M2','M3')
stopifnot(identical(sub('-.*','',colnames(X)),rep(donors,2)),all(grepl("Control",colnames(X)[1:4])),all(grepl("TGF",colnames(X)[5:8])))
hgnc <- fread("inputs/human_mouse_HGNC.txt",quote="",select=c('hgnc_id','symbol','ensembl_gene_id','status'))
hgnc <- hgnc[status=="Approved" & nzchar(ensembl_gene_id) & !is.na(ensembl_gene_id)]
hgnc <- hgnc[!duplicated(ensembl_gene_id) & !duplicated(ensembl_gene_id,fromLast=TRUE)]
g <- hgnc$symbol[match(ids,hgnc$ensembl_gene_id)]
L <- log2(X+1)
del <- L[,5:8]-L[,1:4]
colnames(del) <- donors
z <- data.table(ensembl=ids,gene=g,abundant=rowSums(X>=10)>=4,logFC=rowMeans(del),del)
exclude <- unique(c('TGFB1','TGFBR1','TGFBR2','ADAM12','ISG15','COL11A1',b$ecm,b$ec14,b$syn))
z[,removed:=gene%in%exclude]
z[,common:=gene%in%rownames(b$patient)]
z[,selected:=common & abundant & !removed & !is.na(gene)]
z[selected==TRUE,weight:=logFC/sum(abs(logFC))]
w <- z[selected==TRUE]
stopifnot(!anyDuplicated(w$gene),abs(sum(abs(w$weight))-1)<1e-8,all(!w$gene%in%exclude))
q <- b$patient[w$gene,,drop=FALSE]
stopifnot(all(b$d$pid==colnames(q)))
sc <- scale(t(q))
weighted <- drop(sc%*%w$weight)
d <- b$d
d[,rawScore:=weighted]
d[,score:=as.numeric(scale(rawScore))]
ma <- lm(score~M4z+study,data=d)
ma1 <- summary(ma)$coefficients
ci <- confint(ma)
fwrite(data.table(term=rownames(ma1),beta=ma1[,1],se=ma1[,2],t=ma1[,3],p=ma1[,4],low=ci[,1],high=ci[,2],n=nrow(d),genes=nrow(w)), "tables/A_实验应答与M4比例模型.csv")
fwrite(z,"tables/A_全部人肺成纤维细胞刺激效应和使用权重.csv.gz")
fwrite(data.table(gene=rownames(q),q),"tables/A_纳入投影的F3表达.csv.gz")
fwrite(d,"tables/A_患者刺激特征分数.csv")
fwrite(data.table(gene=exclude),"tables/A_事前排除基因.csv")
j <- which(g=='ADAM12')
stopifnot(length(j)==1)
p1 <- data.table(id=donors,ensembl=ids[j],control=X[j,1:4],treated=X[j,5:8],controlLog=L[j,1:4],treatedLog=L[j,5:8],logFC=del[j,])
fwrite(p1,'tables/B_四株人肺成纤维细胞ADAM12配对.csv')
tt <- t.test(p1$logFC)
print(w[1,.(gene,logFC)])
print(nrow(w));print(ma1);print(ci);print(p1)
ff <- "inputs/GSE60880_series_matrix.txt.gz"
con <- gzfile(ff,'rt')
hd <- readLines(con,n=130,warn=FALSE)
close(con)
getInfo <- function(s)gsub('"','',strsplit(s,'\t',fixed=TRUE)[[1]][-1],fixed=TRUE)
si <- data.table(gsm=getInfo(hd[startsWith(hd,'!Sample_geo_accession')]),title=getInfo(hd[startsWith(hd,'!Sample_title')]),
  treatment=getInfo(hd[grepl('^!Sample_characteristics_ch1.*treatment:',hd)]),
  time=getInfo(hd[grepl('^!Sample_characteristics_ch1.*time:',hd)]))
si <- si[time=="time: 8" & treatment%in%c('treatment: NULL','treatment: TGFBeta','treatment: TGFbeta and GW849825X')]
si[,arm:=c('Control','TGFb','TGFb + GW849825X')[match(treatment,c('treatment: NULL','treatment: TGFBeta','treatment: TGFbeta and GW849825X'))]]
stopifnot(all(as.integer(table(si$arm))==c(5,6,3)))
pg <- readLines(gzfile("inputs/GPL571.annot.gz"),warn=FALSE)
pg <- pg[grepl('\tADAM12\t',pg)]
pr <- sub('\t.*','',pg)
stopifnot(length(pr)==4)
fwrite(data.table(probe=pr,gene='ADAM12'),'tables/B_芯片探针注释.csv')
allm <- readLines(gzfile(ff),warn=FALSE)
i <- which(startsWith(allm,'!series_matrix_table_begin'))+1
j <- which(startsWith(allm,'!series_matrix_table_end'))-1
dat <- fread(text=paste(allm[i:j],collapse='\n'),select=c('ID_REF',si$gsm))
arr <- as.matrix(dat[match(pr,ID_REF),-1])
rownames(arr) <- pr
stopifnot(all(is.finite(arr)),identical(si$gsm,colnames(arr)))
p2 <- cbind(si,as.data.table(t(arr)))
p2[,meanLog2:=colMeans(arr)]
fwrite(p2,"tables/B_三组芯片与各探针ADAM12表达.csv")
contr <- list()
for (i in seq_len(2)){
 high <- c("TGFb","TGFb + GW849825X")[i]
 low <- c("Control","TGFb")[i]
 u <- t.test(p2[arm==high]$meanLog2,p2[arm==low]$meanLog2)
 contr[[i]] <- data.table(dataset="GSE60880",contrast=c('TGFb vs control','Co-treatment vs TGFb')[i],unit="array",n1=sum(p2$arm==high),n0=sum(p2$arm==low),
    effect=unname(u$estimate[1]-u$estimate[2]),low=u$conf.int[1],high=u$conf.int[2],p=u$p.value)
}
B <- rbindlist(c(list(data.table(dataset="GSE201506",contrast='TGFb1 vs control',unit="paired line",n1=4,n0=4,effect=as.numeric(tt$estimate),low=tt$conf.int[1],high=tt$conf.int[2],p=tt$p.value)),contr))
B[,fold:=2^effect]
B[,BH:=p.adjust(p,"BH")]
fwrite(B,"tables/B_配体刺激与联合处理效应.csv")
print(p2[,lapply(.SD,mean),by=arm,.SDcols=c(pr,'meanLog2')])
print(B)
