if (!nzchar(Sys.getenv("LUAD_ROOT"))) stop("Set LUAD_ROOT or use pipeline.py")
suppressPackageStartupMessages({library(data.table);library(Matrix);library(edgeR);library(limma)})
setDTthreads(4L)
RhpcBLASctl::blas_set_num_threads(4)
options(width=142,stringsAsFactors=FALSE,warn=1)
set.seed(612604)
for(dir in c('tables','计算','checks','预览'))dir.create(dir,showWarnings=FALSE)
proj=normalizePath(Sys.getenv('S6_PROJECT','../../../..'),winslash='/')
fig=file.path(proj,'results')
work=file.path(proj,'analysis')
src=function(k,s)file.path(fig,paste0('Figure',k),'tables',s)
put=function(x,name)fwrite(x,file.path('tables',name),bom=TRUE)
agg=function(x,id){g=factor(id);m=as.matrix(x%*%sparseMatrix(i=seq_along(g),j=as.integer(g),x=1));colnames(m)=levels(g);m}
outmat=function(x,nm){put(as.data.table(x,keep.rownames='gene'),nm)}
