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
oldFlag <- Sys.getenv("_R_CHECK_STOP_ON_INVALID_NUMERIC_VERSION_INPUTS_",unset=NA_character_)
Sys.setenv("_R_CHECK_STOP_ON_INVALID_NUMERIC_VERSION_INPUTS_"="false")
tryCatch(library(Seurat),finally={
 if(is.na(oldFlag)) Sys.unsetenv("_R_CHECK_STOP_ON_INVALID_NUMERIC_VERSION_INPUTS_") else
 Sys.setenv("_R_CHECK_STOP_ON_INVALID_NUMERIC_VERSION_INPUTS_"=oldFlag)
})
library(rhdf5)
cFile <- sort(list.files('inputs',pattern='^GSE296918_SAM.*[.]h5$',full.names=TRUE))
stopifnot(length(cFile)==2,grepl('24418717_',cFile[1]),grepl('24418718_',cFile[2]))
genotypes <- c("WT","Tgfbr2 cKO")
Ccells<-Cpb<-list()
for (k in seq_along(cFile)) {
 f <- cFile[k]
 dims <- as.integer(h5read(f,'matrix/shape'))
 id <- as.vector(h5read(f,'matrix/features/id'))
 gs <- as.vector(h5read(f,'matrix/features/name'))
 barcodes <- as.vector(h5read(f,'matrix/barcodes'))
 kind <- as.vector(h5read(f,'matrix/features/feature_type'))
 mat <- sparseMatrix(i=as.integer(h5read(f,'matrix/indices'))+1L,p=as.integer(h5read(f,'matrix/indptr')),x=as.numeric(h5read(f,'matrix/data')),dims=dims,dimnames=list(make.unique(gs),barcodes))
 if (k==1)fwrite(data.table(ensembl=id,symbol=gs,kind=kind),"tables/C_小鼠原始注释.csv.gz")
 if (k==2)stopifnot(identical(firstid,id))
 firstid<-id
 rna <- mat[kind=='Gene Expression',]
 hto <- mat[kind=='Antibody Capture',]
 stopifnot(identical(rownames(hto),paste0('HTO',1:3)),sum(gs=='Adam12')==1)
 bar <- colnames(hto)[colSums(hto)>0]
 obj <- CreateSeuratObject(counts=hto[,bar],assay='HTO',min.cells=0,min.features=0)
 obj <- NormalizeData(obj,assay='HTO',normalization.method='CLR',margin=1,verbose=FALSE)
 obj <- HTODemux(obj,assay='HTO',positive.quantile=0.99,kfunc='clara',nsamples=100,seed=42,verbose=FALSE)
 mm <- obj[[]]
 i <- match(barcodes,rownames(mm))
 z <- data.table(library=basename(f),group=genotypes[k],barcode=barcodes,
    umi=colSums(rna),genes=colSums(rna>0),mito=colSums(rna[grepl('^mt-',rownames(rna)),])/pmax(colSums(rna),1),
    t(as.matrix(hto)),class=mm$HTO_classification.global[i],tag=mm$HTO_maxID[i],Adam12=as.numeric(rna['Adam12',]))
 z[is.na(class),class:='Untagged']
 z[,keep:=class=='Singlet' & genes>=400 & mito<=0.15]
 z[keep==TRUE,mouse:=paste0(c('WT','KO')[k],"_",tag)]
 print(z[,.(n=.N,retained=sum(keep)),by=class])
 Ccells[[k]] <- z
 b <- which(z$keep)
 m <- sort(unique(z$mouse[b]))
 stopifnot(length(m)==3L)
 agg <- sparseMatrix(i=b,j=match(z$mouse[b],m),x=1,dims=c(nrow(z),length(m)),dimnames=list(barcodes,m))
 Cpb[[k]] <- as.matrix(rna%*%agg)
 rm(obj,mat,rna,hto)
 gc()
}
um <- do.call(cbind,Cpb)
meta <- rbindlist(Ccells)
stat <- meta[keep==TRUE,.(group=group[1],cells=.N,reads=sum(umi),Adam12=sum(Adam12),detected=sum(Adam12>0),percent=100*mean(Adam12>0),mt=median(mito)),by=mouse]
stat <- stat[match(colnames(um),mouse)]
stopifnot(all(stat$reads==colSums(um)),all(stat$Adam12==um['Adam12',]),min(stat$cells)>0)
y <- calcNormFactors(DGEList(um))
stat[,TMM:=y$samples$norm.factors]
stat[,logCPM:=cpm(y,log=TRUE,prior.count=1)['Adam12',]]
stat[,CPM:=cpm(y)['Adam12',]]
fwrite(meta,"tables/C_逐细胞标签调用与质控.csv.gz")
fwrite(data.table(gene=rownames(um),um),"tables/C_逐鼠原始计数.csv.gz")
fwrite(stat,"tables/C_逐鼠Adam12表达.csv")
print(stat)
print(stat[,.(N=sum(cells),logCPM=mean(logCPM),CPM=mean(CPM)),by=group])
