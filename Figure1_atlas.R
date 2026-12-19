if (!nzchar(Sys.getenv("LUAD_ROOT"))) stop("Set LUAD_ROOT or use pipeline.py")
fresh <- FALSE
run_id <- format(Sys.time(),"%Y%m%d_%H%M%S")
root <- file.path(Sys.getenv("LUAD_ROOT"),"analysis/Figure1/reconstruction")
tsne_lib <- file.path(root,'cache','tsne_py')
if(fresh) root <- file.path(root,paste0("rerun_",run_id))
input <- file.path(Sys.getenv("LUAD_ROOT"),"inputs/sc")
options(SCP_env_init=FALSE,stringsAsFactors=FALSE)
library(Matrix)
library(data.table)
setDTthreads(2)
dir.create(root,recursive=TRUE,showWarnings=FALSE)
dir.create(root, recursive=TRUE, showWarnings=FALSE)
invisible(setwd(root))
for (path in c("cache","tables","checks")) dir.create(path,showWarnings=FALSE)
seed <- 20261218L
set.seed(seed)
design <- fread(file.path(input,"patients.csv"),colClasses="character")
stopifnot(nrow(design)==20L,all(c("sample_id","batch","pathology","rec") %in% names(design)),
          all(grepl("^SC-[0-9]+$",design$sample_id)),!anyDuplicated(design$sample_id))
design[,pid:=sprintf("P%02d",seq_len(.N))]
design[,group:=factor(ifelse(pathology=="NMPR","NMPR","MPR+"),levels=c("MPR+","NMPR"))]
design[,folder:=file.path(input,sample_id)]

design[,file:=paste0("cache/",pid,".rds")]
stopifnot(nrow(design)==20,uniqueN(design$sample_id)==20,sum(design$group=="MPR+")==8)
scratch <- file.path(Sys.getenv("LUAD_ROOT"),"analysis/shared")
if(fresh) scratch <- paste0(file.path(Sys.getenv("LUAD_ROOT"),"analysis/rerun_"),run_id)
dir.create(scratch,showWarnings=FALSE)
geo <- file.path(Sys.getenv("LUAD_ROOT"),"inputs/geo")
g1 <- file.path(geo,"GSE241934")
g2 <- file.path(geo,"GSE207422")
files_geo <- c(file.path(g2,"GSE207422_NSCLC_scRNAseq_UMI_matrix.txt.gz"),file.path(g1,paste0("GSE241934_",c("IIT","Real"),"_Matrix.mtx.gz")))
for(f in files_geo){
 dest <- file.path(scratch,basename(f))
 if(!file.exists(dest) || file.size(dest)!=file.size(f)) stopifnot(file.copy(f,dest,overwrite=TRUE))

}
clinical <- list()
for(key in c("Real","IIT")){
 meta <- fread(file.path(g1,paste0("GSE241934_",key,"_Meta.txt.gz")),select=c("sampleID","cellID","Histology","PD1","Pathological Response","nCount_RNA"))
 sm <- unique(meta[,.(sample_id=sampleID,hist=Histology,agent=PD1,pathology=`Pathological Response`)])
 stopifnot(!anyDuplicated(sm$sample_id))
 sm <- sm[hist=="LUAD" & !is.na(agent)]
 sm[pathology=="non-MPR",pathology:="NMPR"]
 sm[,batch:=ifelse(key=="Real","RWC","IIT")]
 clinical[[key]] <- sm[,.(sample_id,pathology,batch)]
}
x2 <- as.data.table(readxl::read_xlsx(file.path(g2,"GSE207422_NSCLC_scRNAseq_metadata.xlsx"),range="A1:L16"))
clinical[["BD"]] <- x2[Pathology=="Adeno" & Resource=="Post-treatment surgery" & !is.na(`PD1 Antibody`) & !is.na(Chemotherapy),.(sample_id=Sample,pathology=`Pathologic Response`,batch="BD")]
info <- rbindlist(clinical)
info[,pid:=sprintf("P%02d",.I+20)]
info[,group:=factor(ifelse(pathology=="NMPR","NMPR","MPR+"),levels=c("MPR+","NMPR"))]
info[,file:=file.path(scratch,paste0(pid,".rds"))]
stopifnot(nrow(info)==49,!anyDuplicated(info$sample_id),all(info$pathology %in% c("MPR","pCR","NMPR")))
design <- rbindlist(list(design,info),use.names=TRUE,fill=TRUE)
design[,study:=fifelse(batch=="BD","GSE207422",fifelse(batch %in% c("IIT","RWC"),"GSE241934","In-house"))]
print(table(design$batch,design$pathology))

stopifnot(nrow(design)==69,sum(design$group=="MPR+")==26)
if(any(!file.exists(info$file)) && !all(file.exists(file.path(scratch,paste0(info$pid,"_raw.rds"))))){
 Sys.setenv(PKG_LIBS="-lz")
 Rcpp::cppFunction(includes="#include <zlib.h>",code='
 Rcpp::List geo_read(std::string path, int nr, int nc, int nnz, Rcpp::IntegerVector cols) {
   gzFile f=gzopen(path.c_str(),"rb");
   if(!f) Rcpp::stop("Cannot read archive");
   gzbuffer(f,1048576);
   const int len=8388608;
   std::vector<char> buf(len);
   if (!gzgets(f,buf.data(),len)) Rcpp::stop("empty");
   if(nr>0){
     int r,c,n;
     if(!gzgets(f,buf.data(),len)||sscanf(buf.data(),"%d %d %d",&r,&c,&n)!=3||r!=nr||c!=nc||n!=nnz) Rcpp::stop("shape");
     Rcpp::IntegerVector ii(n), pp(nc+1);
     Rcpp::NumericVector xx(n);
     int prev=0;
     for(int a=0;a<n;a++){
       if(!gzgets(f,buf.data(),len)) Rcpp::stop("short");
       char *p=buf.data();
       int z[3]={0,0,0};
       for(int k=0;k<3;k++){
        while(*p && *p<=32) ++p;
        while(*p>=48&&*p<=57){z[k]=z[k]*10+(*p-48);++p;}
       }
       if(z[0]<1||z[0]>nr||z[1]<1||z[1]>nc||z[1]<prev||z[2]<1) Rcpp::stop("unexpected matrix row");
       prev=z[1];ii[a]=z[0]-1;pp[prev]++;xx[a]=z[2];
     }
     for(int j=1;j<=nc;j++) pp[j]+=pp[j-1];
     gzclose(f);return Rcpp::List::create(ii,pp,xx);
   }
   std::vector<int> ii,jj,xx;
   std::vector<std::string> genes;
   int r=0;
   while(gzgets(f,buf.data(),len)){
     char *p=buf.data();
     while(*p && *p!=9) ++p;
     if(!*p) Rcpp::stop("gene");
     genes.emplace_back(buf.data(),p);++r;
     for(int j=0;j<nc;j++){
       if(*p!=9) Rcpp::stop("missing field"); ++p;
       int v=0;
       while(*p>=48&&*p<=57){v=v*10+*p-48;++p;}
       if(v>0&&cols[j]){ii.push_back(r);jj.push_back(cols[j]);xx.push_back(v);}
     }
     if(*p==9) Rcpp::stop("extra field");
   }
   gzclose(f);return Rcpp::List::create(ii,jj,xx,genes);
 }')
 for(key in c("BD","IIT","Real")){
  layer <- if(key=="Real") "RWC" else key
  subset_info <- info[batch==layer]
  if(all(file.exists(file.path(scratch,paste0(subset_info$pid,"_raw.rds"))))) next
  message(Sys.time()," parsing ",key)
  if(key=="BD"){
   f <- file.path(scratch,basename(files_geo[1]))
   con <- gzfile(f,"rt")
   bc <- strsplit(readLines(con,1),"\t")[[1]][-1]
   close(con)
   selected <- which(sub("_[^_]+$","",bc) %in% subset_info$sample_id)
   cols <- integer(length(bc));cols[selected] <- seq_along(selected)
   res <- geo_read(f,0L,length(bc),0L,cols)
   feat <- res[[4]]
   bc <- bc[selected]
   m <- sparseMatrix(i=res[[1]],j=res[[2]],x=as.numeric(res[[3]]),dims=c(length(feat),length(bc)),dimnames=list(feat,bc))
   patients <- sub("_[^_]+$","",bc)
  }else{
   prefix <- file.path(g1,paste0("GSE241934_",layer))
   f <- file.path(scratch,paste0("GSE241934_",key,"_Matrix.mtx.gz"))
   bc <- fread(paste0(prefix,"_barcodes.tsv.gz"),header=FALSE)[[1]]
   feat <- fread(paste0(prefix,"_features.tsv.gz"),header=FALSE)[[2]]
   meta <- fread(file.path(g1,paste0("GSE241934_",key,"_Meta.txt.gz")),select=c("sampleID","cellID","nCount_RNA"))
   meta <- meta[match(bc,cellID)]
   stopifnot(identical(meta$cellID,bc))
   patients <- meta$sampleID
   con <- gzfile(f,"rt")
   nval <- scan(text=readLines(con,2)[2],quiet=TRUE)[3];close(con)
   res <- geo_read(f,length(feat),length(bc),nval,integer())
   m <- new("dgCMatrix",i=res[[1]],p=res[[2]],x=res[[3]],Dim=c(length(feat),length(bc)),Dimnames=list(feat,bc))
   print(summary(colSums(m)/meta$nCount_RNA))
  }
  stopifnot(!anyDuplicated(bc),!anyDuplicated(feat),all(subset_info$sample_id %in% patients))
  for(j in seq_len(nrow(subset_info))){
   mat <- m[,patients==subset_info$sample_id[j],drop=FALSE]
   colnames(mat) <- paste0(subset_info$pid[j],"_",colnames(mat))
   saveRDS(mat,file.path(scratch,paste0(subset_info$pid[j],"_raw.rds")),compress=FALSE)
  }
  rm(m,res,mat);gc()
  message(Sys.time()," finished ",key)
 }
}
pending <- which(!file.exists(design$file))

if(length(pending)){
 pool <- parallel::makeCluster(min(6L,length(pending)),outfile="checks/并行质控.log")
 parallel::clusterExport(pool,c("root","design","scratch","seed"),envir=environment())
 parallel::clusterEvalQ(pool,{setwd(root);library(Matrix);library(data.table);setDTthreads(1);RhpcBLASctl::blas_set_num_threads(1);NULL})
 done <- parallel::parLapplyLB(pool,pending,function(ii){
 samples_to_run <- ii
if(!exists("samples_to_run")) samples_to_run <- 1:nrow(design)
for(i in samples_to_run){
 if(file.exists(design$file[i])) next
 set.seed(seed+i)
 if(i<=20){
 folder <- design$folder[i]
 message(Sys.time()," ",design$pid[i]," 开始")
 features <- fread(file.path(folder,"features.tsv.gz"),header=FALSE,sep="\t")
 symbols <- if(ncol(features)>=2) features[[2]] else features[[1]]
 barcodes <- fread(file.path(folder,"barcodes.tsv.gz"),header=FALSE)[[1]]
 stream <- gzfile(file.path(folder,"matrix.mtx.gz"),"rt")
 skip_n <- 0L
 head_line <- readLines(stream,1)
 while(startsWith(head_line,"%")) {skip_n <- skip_n+1L; head_line <- readLines(stream,1)}
 shape <- scan(text=head_line,quiet=TRUE)
 close(stream)
 tri <- fread(file.path(folder,"matrix.mtx.gz"),skip=skip_n+1L,header=FALSE,sep="auto",showProgress=FALSE)
 if(nrow(tri)==shape[3]+1) tri <- tri[-1]
 stopifnot(ncol(tri)==3,nrow(tri)==shape[3],length(symbols)==shape[1],length(barcodes)==shape[2],!anyDuplicated(barcodes))
 gene <- unique(symbols)
 mat <- sparseMatrix(i=match(symbols,gene)[tri[[1]]],j=tri[[2]],x=as.numeric(tri[[3]]),dims=c(length(gene),length(barcodes)),dimnames=list(gene,paste0(design$pid[i],"_",barcodes)))
 rm(tri)
 }else{
  mat <- readRDS(file.path(scratch,paste0(design$pid[i],"_raw.rds")))
  gene <- rownames(mat)
  message(Sys.time()," ",design$pid[i]," 开始")
 }
 umi <- colSums(mat)
 qc <- data.table(cell=colnames(mat),pid=design$pid[i],nGene=colSums(mat>0),UMI=umi,
   mt=100*colSums(mat[grepl("^MT-",gene),,drop=FALSE])/pmax(1,umi),
   hb=100*colSums(mat[gene %in% c("HBA1","HBA2","HBB","HBD","HBE1","HBG1","HBG2","HBM","HBQ1","HBZ"),,drop=FALSE])/pmax(1,umi))
 qc[,pass:=nGene>=200 & nGene<=6000 & UMI<=30000 & mt<20 & hb<10]
 stopifnot(sum(qc$pass)>200)
 a <- mat[,qc$pass]
 mu <- rowMeans(a)
 va <- rowMeans(a^2)-mu^2
 use <- which(mu>0.005 & va>0 & !grepl("^MT-|^RP[SL][0-9]|^ENSG|^HB[AB][12]?$",gene))
 fit <- loess(log10(va[use])~log10(mu[use]),span=0.3)
 hvg <- gene[use[order(residuals(fit),decreasing=TRUE)]]
 n <- ncol(a)
 pair1 <- sample.int(n,floor(n/2),replace=TRUE)
 pair2 <- (pair1-1L+sample.int(n-1L,length(pair1),replace=TRUE))%%n+1L
 b <- a[head(hvg,1200),]
 y <- cbind(b,b[,pair1]+b[,pair2])
 lib <- colSums(a)
 y <- log1p(y %*% Diagonal(x=1e4/c(lib,lib[pair1]+lib[pair2])))
 pc <- irlba::prcomp_irlba(as.matrix(t(y)),n=20,center=TRUE,scale.=FALSE,tol=1e-4)$x
 nn <- RcppHNSW::hnsw_knn(pc,k=41,M=12,ef_construction=90,ef=80,n_threads=1,verbose=FALSE)$idx
 score <- rowMeans(nn[seq_len(n),-1,drop=FALSE]>n)
 qc[,doublet_score:=NA_real_]
 qc[pass==TRUE,doublet_score:=score]
 qc[,keep:=pass & doublet_score<0.65]
 keep <- mat[,qc$keep]
 keep <- keep[rowSums(keep)>0,]
 fwrite(qc,file.path(dirname(design$file[i]),paste0(design$pid[i],"_qc.csv")))
 saveRDS(list(x=keep,qc=qc,hvg=hvg,features=gene),design$file[i],compress=FALSE)
 message(Sys.time()," ",design$pid[i]," 起始 ",nrow(qc)," 质控 ",n," 保留 ",sum(qc$keep))
 rm(mat,a,b,y,keep,pc,nn)
 gc()
}

 return(ii)
 })
 parallel::stopCluster(pool)
}
qc_69 <- list()
for(i in seq_len(nrow(design))){
 qq <- fread(file.path(dirname(design$file[i]),paste0(design$pid[i],"_qc.csv")))
 qc_69[[i]] <- qq[,.(barcodes=.N,qc_pass=sum(pass),suspected=sum(pass & !keep),retained=sum(keep))]
}
screened <- cbind(design,rbindlist(qc_69))
excluded <- screened[retained<1000]
stopifnot(nrow(excluded)==3L)
fwrite(screened[,.(pid,study,batch,pathology,group,barcodes,qc_pass,suspected,retained,include=retained>=1000)],"tables/69例筛查与去留.csv")
fwrite(excluded[,.(pid,sample_id,study,batch,pathology,group,barcodes,qc_pass,suspected,retained)],"tables/排除记录.csv")
design <- design[!pid %in% excluded$pid]
stopifnot(nrow(design)==66,sum(design$group=="MPR+")==23)
print(table(design$batch,design$group))
dir.create("cache/66例",showWarnings=FALSE)
RhpcBLASctl::blas_set_num_threads(6)
if(!file.exists("cache/66例/pca.rds")){
 sample_list <- vector("list",66)
 qc_list <- hvg_list <- feature_list <- vector("list",66)
 for(i in 1:66){
  rec_i <- readRDS(design$file[i])
  sample_list[[i]] <- rec_i$x
  qc_list[[i]] <- rec_i$qc
  feature_list[[i]] <- rec_i$features
  hvg_list[[i]] <- data.table(gene=head(rec_i$hvg,2500),r=seq_along(head(rec_i$hvg,2500)))
 }
 qc <- rbindlist(qc_list)
 stopifnot(sum(qc$pid %in% design$pid[1:20])==222447,uniqueN(qc$pid)==66,uniqueN(qc$cell)==nrow(qc))
 qs <- qc[,.(input=.N,initial=sum(pass),doublet_flag=sum(pass & !keep),retained=sum(keep),genes=as.numeric(median(nGene[keep])),med_umi=as.numeric(median(UMI[keep])),med_mt=median(mt[keep])),by=pid]
 print(qs)
 fwrite(qs,"tables/逐例质控.csv")
 d <- qc[keep==TRUE]
 d <- cbind(d,design[match(d$pid,design$pid),.(batch,group,pathology,rec,study)])
 genes <- Reduce(intersect,feature_list)
 hv <- rbindlist(hvg_list)[gene %in% genes,.(occurrence=.N,rankmean=mean(r)),by=gene][order(-occurrence,rankmean,gene)]
 hv_genes <- head(hv$gene,2000)
 fwrite(hv,"tables/变异基因排序.csv")
 message(Sys.time()," common genes ",length(genes)," cells ",nrow(d))
 parts <- vector("list",66)
 for(i in 1:66){
  a <- sample_list[[i]]
  idx <- match(hv_genes,rownames(a))
  b <- a[idx[!is.na(idx)],,drop=FALSE]
  b@x <- log1p(b@x*rep(10000/d$UMI[d$pid==design$pid[i]],diff(b@p)))
  b <- sparseMatrix(i=which(!is.na(idx))[b@i+1L],p=b@p,x=b@x,dims=c(length(idx),ncol(a)))
  parts[[i]] <- as.matrix(t(b))
 }
 rm(sample_list,b,a);gc()
 dense <- do.call(rbind,parts)
 rm(parts);gc()
 message(Sys.time()," Scaling and PCA")
 for(j in seq(1,ncol(dense),by=100)){
  ix <- j:min(j+99,ncol(dense))
  sl <- dense[,ix]; sl <- sweep(sl,2,colMeans(sl),"-"); sl <- sweep(sl,2,sqrt(colSums(sl^2)/(nrow(sl)-1)),"/"); sl[sl>10] <- 10; dense[,ix] <- sl
 }
 set.seed(seed)
 message(Sys.time()," Scaled. Computing PCs")
 pcs <- irlba::prcomp_irlba(dense,n=30,center=FALSE,scale.=FALSE,work=80,tol=1e-4)
 pca <- pcs$x
 stopifnot(all(is.finite(pca)))
 rownames(pca) <- d$cell
 fwrite(data.table(PC=1:30,sd=pcs$sdev),"tables/PCA标准差.csv")
 saveRDS(list(pca=pca,d=d,genes=genes,hv=hv_genes,loadings=pcs$rotation),"cache/66例/pca.rds",compress=FALSE)
 rm(dense,pcs);gc()
}
if(!file.exists("cache/66例/harmony.rds")){
 obj <- readRDS("cache/66例/pca.rds")
 set.seed(seed)
 message(Sys.time()," Harmony")
 stopifnot(packageVersion("harmony")>="1.2.0")
 harm <- harmony::RunHarmony(obj$pca,data.frame(pid=obj$d$pid,batch=obj$d$batch),c("batch","pid"),theta=c(2,1),nclust=80,max_iter=10,ncores=6,verbose=TRUE)
 stopifnot(nrow(harm)==nrow(obj$d),all(is.finite(harm)))
 saveRDS(harm,"cache/66例/harmony.rds",compress=FALSE)
}
if(!file.exists("cache/66例/nn.rds")){
 harm <- readRDS("cache/66例/harmony.rds")
 set.seed(seed)
 message(Sys.time()," KNN")
 nn <- uwot:::annoy_nn(harm,k=31,metric="cosine",n_trees=40,search_k=2200,n_threads=10,verbose=TRUE)
 nn$dist <- pmax(nn$dist,0)
 saveRDS(nn,"cache/66例/nn.rds",compress=FALSE)
}
if(!file.exists("cache/66例/clusters.rds")){
 nn <- readRDS("cache/66例/nn.rds")
 message(Sys.time()," Louvain")
 edges <- cbind(rep(seq_len(nrow(nn$idx)),ncol(nn$idx)-1),as.vector(nn$idx[,-1]))
 graph <- igraph::graph_from_edgelist(edges,directed=FALSE)
 graph <- igraph::simplify(igraph::set_edge_attr(graph,"weight",value=exp(-as.vector(nn$dist[,-1])/median(nn$dist[,31]))),edge.attr.comb="sum")
 set.seed(seed)
 cc <- igraph::cluster_louvain(graph,resolution=0.9)
 cl <- match(as.integer(igraph::membership(cc)),as.integer(names(sort(table(igraph::membership(cc)),decreasing=TRUE))))-1L
 print(table(cl))
 saveRDS(cl,"cache/66例/clusters.rds")
 rm(graph,edges);gc()
}
if(!file.exists("cache/66例/tsne.rds")){
 set.seed(seed)
 harm <- readRDS("cache/66例/harmony.rds")
 zh <- harm/sqrt(rowSums(harm^2))
 stopifnot(all(is.finite(zh)))
 if(!file.exists("cache/66例/knn90.rds")){
   nei <- uwot:::annoy_nn(zh,k=91,metric="euclidean",n_trees=50,search_k=4500,n_threads=12,verbose=TRUE)
   saveRDS(nei,"cache/66例/knn90.rds",compress=FALSE)
 } else nei <- readRDS("cache/66例/knn90.rds")
 xidx <- nei$idx[,-1]
 xdist <- nei$dist[,-1]
 for(j in which(nei$idx[,1]!=seq_len(nrow(zh)))){
   others <- head(which(nei$idx[j,]!=j),90)
   xidx[j,] <- nei$idx[j,others]
   xdist[j,] <- nei$dist[j,others]
 }
 stopifnot(all(xidx!=seq_len(nrow(zh))),all(is.finite(xdist)))
 writeBin(as.integer(t(xidx)-1),"cache/66例/idx.bin")
 writeBin(as.double(t(xdist)),"cache/66例/dist.bin")
 writeBin(as.double(t(zh)),"cache/66例/harm.bin")
 py <- r"(
import sys, os
sys.path.insert(0,os.path.abspath(sys.argv[1]))
os.environ["OPENBLAS_NUM_THREADS"]="2"
os.environ["OMP_NUM_THREADS"]="12"
from openTSNE import affinity, initialization, TSNEEmbedding
import openTSNE, numpy as np, scipy, sklearn
print(openTSNE.__version__, np.__version__, scipy.__version__, sklearn.__version__,flush=True)
os.chdir("cache/66例")
ind=np.fromfile("idx.bin",dtype=np.int32).reshape(-1,90)
dist=np.fromfile("dist.bin",dtype=np.float64).reshape(-1,90)
X=np.fromfile("harm.bin",dtype=np.float64).reshape(len(ind),-1)
print(X.shape,flush=True)
p=affinity.joint_probabilities_nn(ind,dist,[30],n_jobs=12)
aff=affinity.PrecomputedAffinities(p)
init=initialization.pca(X,random_state=20261218)
emb=TSNEEmbedding(init,aff,negative_gradient_method="fft",n_jobs=12,random_state=20261218,verbose=True)
emb.optimize(n_iter=250,exaggeration=12,momentum=0.5,inplace=True)
emb.optimize(n_iter=500,exaggeration=4,momentum=0.8,inplace=True)
assert np.isfinite(emb).all()
np.asarray(emb,dtype=np.float64).tofile("tsne_final.bin")
print("KL",emb.kl_divergence,flush=True)
)"
 writeLines(enc2utf8(py),"checks/tsne_fft.py",useBytes=TRUE)
 status <- system2("python",c("-u","checks/tsne_fft.py",shQuote(tsne_lib)))
 stopifnot(status==0,file.size("cache/66例/tsne_final.bin")==nrow(zh)*16)
 ts <- matrix(readBin("cache/66例/tsne_final.bin","double",n=nrow(zh)*2),ncol=2,byrow=TRUE)
 stopifnot(nrow(ts)==nrow(zh),all(is.finite(ts)))
 saveRDS(ts,"cache/66例/tsne.rds")
 rm(nei,zh,xidx,xdist);gc()
}
set.seed(seed)
obj <- readRDS("cache/66例/pca.rds")
harm <- readRDS("cache/66例/harmony.rds")
stopifnot(all(is.finite(harm)),nrow(harm)==520382)
idx <- obj$d[,.(idx=sample(.I,min(300,.N))),by=pid]$idx
meta_mix <- obj$d[idx]
stratum <- meta_mix$batch
pat <- meta_mix$pid
out <- list()
for(v in c("PCA","Harmony")){
 xy <- if(v=="PCA") obj$pca[idx,] else harm[idx,]
 nei <- RcppHNSW::hnsw_knn(xy,k=31,distance="cosine",ef=90,n_threads=1)$idx[,-1]
 out[[v]] <- data.table(space=v,pid=pat,batch=stratum,other_sample=rowMeans(matrix(pat[nei],nrow(nei))!=pat),other_source=rowMeans(matrix(stratum[nei],nrow(nei))!=stratum))
}
mx <- rbindlist(out)
mix <- mx[,.(across_patient=mean(other_sample),across_source=mean(other_source)),by=.(space,pid,batch)]
print(mix[,.(across_patient=mean(across_patient),across_source=mean(across_source)),by=.(space,batch)])
print(mix[,.(across_patient=mean(across_patient),across_source=mean(across_source)),by=space])
fwrite(mix,"checks/降维前后近邻来源.csv")
obj <- readRDS("cache/66例/pca.rds")
d <- copy(obj$d)
d[,cluster:=readRDS("cache/66例/clusters.rds")]
genes <- obj$genes
if(!file.exists("cache/66例/markers.rds")){
 K <- max(d$cluster)+1L
 panel <- unique(strsplit("PTPRC TRAC CD3D CD3E IL7R CD4 CD8A CD8B FOXP3 CTLA4 IL2RA TIGIT NKG7 GNLY KLRD1 PRF1 GZMK MS4A1 CD79A CD79B MZB1 JCHAIN XBP1 LYZ LST1 FCN1 VCAN FCGR3A C1QA C1QB APOE CD68 CD163 MARCO S100A8 S100A9 CSF3R FCGR3B CXCR2 CD1C CLEC10A FCER1A CLEC9A LILRA4 TPSAB1 TPSB2 KIT EPCAM KRT8 KRT18 KRT19 CLDN4 KRT5 KRT17 TP63 KRT15 SCGB1A1 MUC5AC SFTPC SFTPB SFTPA1 ABCA3 AGER CAV1 RTKN2 FOXJ1 TPPP3 PIFO COL1A1 COL1A2 DCN LUM PDGFRA RGS5 ACTA2 MYH11 TAGLN MCAM PECAM1 VWF CLDN5 CDH5 MKI67 TOP2A BIRC5 UBE2C STMN1 HBB HBA1 PPBP PF4 GZMA GZMB IFNG CCL5 CXCL13 PDCD1 LAG3 HAVCR2 TOX TIGIT LAYN CD274 PVR NECTIN2 HLA-DRA HLA-DPA1 HLA-DPB1 CD74 B2M HLA-A HLA-B HLA-C TAP1 TAP2 STAT1 ISG15 IFIT1 IFIT2 IFIT3 MX1 OAS1 IFI6 IFI27 CXCL9 CXCL10 CXCL11 CXCR3 CCL3 CCL4 CCR5 TGFB1 TGFBR1 TGFBR2 LGALS9 SPP1 CD44 CXCL12 CXCR4 VEGFA KDR CXCL8 CXCR1 CCL2 CCR2 IL10 IL10RA CD86 CD28 CTLA4 TNF TNFRSF1A COL3A1 COL5A1 FN1 SPARC MMP2 MMP9 POSTN COL6A1 COL6A2 TIMP1 FAP C1QC MS4A7 FCGR1A FCER1G TYROBP TRBC2 CCL19 CCR7 KRT14 KRT7 CEACAM6 SLC26A3 KRT6A IL32 HLA-DQA1 CD2 IL32 CD247 TRBC1 GZMH KLRB1 CD79B CCL21 PROX1 LYVE1 ACKR1 CXCL13 PECAM1 ENG RAMP2 EMP2 CA4 CD34 CD14 LILRB1 CD83 CD1E CLEC10A CCR7 LAMP3 CD40 GZMB GZMK PRDM1 TNFRSF17 AIF1 CSF1R MRC1 CD209 HLA-DQB1 CD36 CSTA AREG PLIN2 CX3CR1 CST3 CCR2 NAPSA SFTPD CLDN18 KRT7 GSTA1 GSTA2 CDH1 MUC1 CDKN2A KRT16 KRT13 AGR2 AGR3 CD24 TFF3 CXCL17 MSLN TM4SF1 KRT4 KRT6B KRT6C SOX2 TFPI2 ITGA6 KRT19 KRT15 KRT17 KRT5 MKI67 UBE2C NUSAP1 CENPF TYMS TYROBP MS4A2 CPA3 HDC CFD S100B CD1A KDR CD63 SPARCL1 PLVAP CCL2 FOS JUN CXCL2 CXCL3 KRT8 KRT18 IL1B CCL18 CCL22 FOLR2 CHIT1 NKG7 LTB PTPRC EOMES CD69 CCL20 ITGA1 ITGB1 ITGAV CD44 HLA-E ICAM1 ITGAL ITGB2 LTB LTBR CD80 CD86 CD274 PDCD1LG2 CD40LG TNFRSF14 NECTIN2 TIGIT TGFBR2 COL1A1 COL1A2 FAP VIM CXCL16 CXCR6"," ")[[1]])
 panel <- intersect(panel,genes)
 sums <- hits <- matrix(0,nrow=length(genes),ncol=K,dimnames=list(genes,0:(K-1)))
 XP <- vector("list",66)
 for(i in 1:66){
  a <- readRDS(design$file[i])$x
  keep_names <- intersect(genes,rownames(a))
  ids <- d[pid==design$pid[i]]
  stopifnot(identical(ids$cell,colnames(a)))
  prop <- a[keep_names,] %*% Diagonal(x=1e4/ids$UMI)
  mat <- sparseMatrix(i=seq_len(ncol(a)),j=ids$cluster+1L,x=1,dims=c(ncol(a),K))
  sums[keep_names,] <- sums[keep_names,]+as.matrix(prop%*%mat)
  hits[keep_names,] <- hits[keep_names,]+as.matrix((prop>0)%*%mat)
  px <- matrix(0,length(panel),ncol(a),dimnames=list(panel,ids$cell))
  ok_genes <- intersect(panel,keep_names)
  px[ok_genes,] <- as.matrix(log1p(prop[ok_genes,]))
  XP[[i]] <- as(px,"dgCMatrix")
  message(Sys.time()," ",design$pid[i]," expression")
 }
 X <- do.call(cbind,XP)
 stopifnot(identical(d$cell,colnames(X)))
 n <- as.numeric(table(d$cluster))
 avg <- sweep(sums,2,n,"/")
 pct <- sweep(hits,2,n,"/")*100
 rest <- sweep(rowSums(sums)-sums,2,sum(n)-n,"/")
 restpct <- sweep(rowSums(hits)-hits,2,sum(n)-n,"/")*100
 fc <- log2((avg+0.05)/(rest+0.05))
 markers <- data.table(cluster=rep(0:(K-1),each=length(genes)),gene=rep(genes,K),log2FC=as.vector(fc),pct=as.vector(pct),pct_rest=as.vector(restpct),mean10k=as.vector(avg))
 markers[,rank_score:=log2FC*(pct-pct_rest)/100]
 markers <- markers[pct>=10 & pct>pct_rest & log2FC>0.25 & !grepl("^ENSG|^MT-|^RP[SL][0-9]",gene)][order(cluster,-rank_score)]
 fwrite(markers,"tables/各簇描述性marker.csv")
 saveRDS(list(X=X,avg=avg,pct=pct,markers=markers),"cache/66例/markers.rds",compress=FALSE)
 rm(XP,a,prop,mat,px);gc()
}
aa <- readRDS("cache/66例/markers.rds")
X <- aa$X
qa <- d[,.(n=.N,nPat=uniqueN(pid),top=names(which.max(table(pid))),share=round(max(table(pid))/.N*100),B2=round(mean(batch=="B2")*100),genes=as.numeric(median(nGene)),DB=round(median(doublet_score),3)),by=cluster][order(cluster)]
qa <- merge(qa,aa$markers[,.(top_genes=paste(head(gene,14),collapse=" ")),by=cluster],by="cluster",all.x=TRUE)
fwrite(qa,"tables/簇审核.csv")
for(i in seq_len(nrow(qa))) cat(unlist(qa[i]),"\n")

paths <- c(file.path(design$folder[1:20],"features.tsv.gz"),file.path(design$folder[1:20],"matrix.mtx.gz"),file.path(design$folder[1:20],"barcodes.tsv.gz"),file.path(g2,"GSE207422_NSCLC_scRNAseq_metadata.xlsx"),files_geo,list.files(g1,pattern="(Meta.txt|barcodes.tsv|features.tsv).gz$",full.names=TRUE))
stopifnot(all(file.exists(paths)))
fwrite(data.table(path=basename(paths),bytes=file.size(paths),modified=as.character(file.mtime(paths))),"checks/inputs文件记录.csv")
pkgs <- c("Seurat","SeuratObject","SCP","Matrix","data.table","Rcpp","RcppHNSW","readxl","R.utils","irlba","RhpcBLASctl","harmony","uwot","igraph","ggplot2","ragg","scattermore")
versions <- data.table(pkg=pkgs,version=rep("",length(pkgs)))
versions[,version:=unlist(lapply(pkgs,function(p)as.character(packageVersion(p))))]
fwrite(versions,"checks/软件版本.csv")

line_markers <- list(T=c("TRAC","CD3D","CD3E","TRBC2"),NK=c("NKG7","GNLY","KLRD1","PRF1"),B=c("CD79A","CD79B","MS4A1"),Plasma=c("MZB1","JCHAIN","XBP1"),Myeloid=c("LYZ","LST1","TYROBP","FCER1G","C1QA","CD68"),Epi=c("KRT8","KRT18","KRT19","EPCAM","KRT17","KRT15"),Fib=c("DCN","COL1A1","LUM","COL1A2"),Endo=c("VWF","PECAM1","CLDN5","CDH5"),Mural=c("RGS5","ACTA2","MYH11","TAGLN"),Div=c("MKI67","BIRC5","TOP2A","UBE2C"))
sets <- list()
for(nm in names(line_markers)){
 gm <- intersect(line_markers[[nm]],rownames(X))
 sets[[nm]] <- colSums(X[gm,]>0)>=2
}
sets$ImmEpi <- (sets$T | sets$B | sets$Myeloid) & sets$Epi
sets$FibEpi <- sets$Fib & sets$Epi
sets$ImmStr <- (sets$T | sets$B | sets$Myeloid) & (sets$Fib | sets$Endo)
cdetect <- as.data.table(sets)
cdetect[,cluster:=d$cluster]
chk <- cdetect[,lapply(.SD,mean),by=cluster][order(cluster)]
coh <- as.data.table(table(cluster=d$cluster,batch=d$batch))
coh[,cluster:=as.integer(as.character(cluster))]
coh[,pct:=round(100*N/sum(N),1),by=cluster]
fwrite(coh,"tables/每簇五层来源.csv")
fwrite(chk,"tables/多标记共检出比例.csv")
print(cbind(cluster=chk$cluster,round(as.matrix(chk[,-1])*100)))

nature18 <- c("#D9CC97","#F8E288","#F2C81C","#E37632","#780205","#AA3844","#E73F62","#E29099","#A76F98","#885287","#524079","#28B6D1","#3283A6","#3E5B85","#0F8B88","#CAE462","#72BA28","#A7BB81")

types <- c("T cells","NK-like","B cells","Plasma","Macrophages","Monocytes","DCs","Neutrophils","Mast cells","Endothelial","Mural","Fibroblasts","Epithelial","Cycling","Unresolved")
pal <- setNames(nature18[c(14,12,15,13,6,8,9,7,11,17,18,3,4,10,1)],types)
bycluster <- c(1,3,1,1,1,5,12,13,2,8,10,11,3,4,7,9,14,13,13,15,15,13,7,6,rep(15,12))
stopifnot(identical(sort(unique(d$cluster)),0:35))
anchor <- strsplit("IL7R MS4A1 GZMK CD8A FOXP3 C1QC LUM KRT19 GNLY CSF3R VWF TAGLN CD79A MZB1 CD1C TPSAB1 MKI67 SFTPA1 CAPS COL1A1 PARD3 AGER LILRA4 FCN1"," ")[[1]]
anchor_pass <- mapply(function(g,s) g %in% strsplit(s," ")[[1]],anchor,qa$top_genes[match(0:23,qa$cluster)])
if(!all(anchor_pass)) stop("重跑后簇的标记特征已改变，需根据簇审核表核对谱系映射。")
d[,type:=types[bycluster[cluster+1L]]]
qa[,type:=types[bycluster[cluster+1L]]]
qa[,confidence:=fifelse(type=="Unresolved","Low",fifelse(type %in% c("NK-like","Monocytes","Cycling"),"Provisional","Supported"))]
qa[,flag:=fifelse(share>=50,"Single patient >=50%","")]
fwrite(qa,"tables/独立注释与证据.csv")
print(table(d$type))
stopifnot(!anyNA(d$type),nrow(d)==520382)

stopifnot(identical(colnames(aa$X),d$cell))
atlas_keep <- which(d$type!="Unresolved")
loss <- d[,.(before=.N,excluded=sum(type=="Unresolved"),retained=sum(type!="Unresolved"),excluded_pct=mean(type=="Unresolved")*100),by=.(pid,study,batch,group)]
stopifnot(nrow(loss)==66L,all(loss$retained>0),sum(loss$excluded)==3420L)
fwrite(loss,"tables/逐例未定义细胞排除记录.csv")
fwrite(d[type=="Unresolved",.(cell,pid,group,batch,cluster,type)],"checks/排除的未定义细胞.csv.gz")
print(loss[,.(patients=.N,before=sum(before),removed=sum(excluded),kept=sum(retained)),by=group])
d <- d[atlas_keep]
types <- setdiff(types,"Unresolved")
pal <- pal[types]
stopifnot(nrow(d)==516962L,length(types)==14,all(d$type %in% types),identical(d$cell,obj$d$cell[atlas_keep]))

patients <- design[,.(pid,batch,study,group,pathology)]
patients[,n:=as.integer(table(factor(d$pid,levels=pid)))]
comp <- as.data.table(table(pid=d$pid,type=factor(d$type,levels=types)))
setnames(comp,"N","cells")
comp <- merge(comp,patients,by="pid")
comp[,pct:=100*cells/n]
stopifnot(nrow(comp)==66*length(types),all(abs(comp[,sum(pct),by=pid]$V1-100)<1e-6))
fwrite(comp,"tables/患者细胞组成.csv")
fwrite(patients,"tables/样本来源及病理分组.csv")
X <- aa$X[,atlas_keep,drop=FALSE]
stopifnot(identical(colnames(X),d$cell))
grp <- c("MPR+","NMPR")
pmeta <- copy(patients)[order(pid)]
pmeta[,group:=factor(group,levels=grp)]
cnt <- as.matrix(xtabs(cells~pid+type,data=comp))[pmeta$pid,types,drop=FALSE]
stopifnot(all(rowSums(cnt)==pmeta$n),all(dim(cnt)==c(66L,14L)),sum(cnt)==516962,!anyNA(cnt))
freq <- cnt/rowSums(cnt)
gidx <- lapply(grp,function(g) which(pmeta$group==g))
obs <- sapply(gidx,function(ix) colSums(cnt[ix,,drop=FALSE]))
dimnames(obs) <- list(types,grp)
expected <- outer(rowSums(obs),colSums(obs))/sum(obs)
roe <- obs/expected
stopifnot(max(abs(unname(expected)-unname(chisq.test(obs,correct=FALSE)$expected)))<1e-8)
percap <- sapply(gidx,function(ix) colMeans(freq[ix,,drop=FALSE]))/colMeans(freq)
roe_dt <- data.table(cell_type=rep(types,2),group=rep(grp,each=length(types)),
 observed=as.numeric(obs),expected=as.numeric(expected),RoE=as.numeric(roe),log2RoE=log2(as.numeric(roe)),
 pooled_pct=as.numeric(sweep(obs,2,colSums(obs),"/")*100),equal_patient_RoE=as.numeric(percap))
stopifnot(all(roe_dt$observed>0),all(abs(colSums(obs)-c(180027,336935))==0))
fwrite(roe_dt,"tables/G_两组14类细胞_ROE.csv")
print(round(roe,3))
strata_roe <- list()
for(stu in unique(pmeta$study)){
 ix <- which(pmeta$study==stu)
 z <- sapply(gidx,function(gg) colSums(cnt[intersect(ix,gg),,drop=FALSE]))
 zroe <- z/(outer(rowSums(z),colSums(z))/sum(z))
 strata_roe[[stu]] <- data.table(study=stu,cell_type=types,MPRplus=zroe[,1],NMPR=zroe[,2])
}
fwrite(rbindlist(strata_roe),"tables/G_独立队列ROE.csv")
loo_roe <- lapply(seq_len(nrow(cnt)),function(j){
 z <- obs
 gj <- as.integer(pmeta$group[j])
 z[,gj] <- z[,gj]-cnt[j,]
 zz <- z/(outer(rowSums(z),colSums(z))/sum(z))
 data.table(exclude=pmeta$pid[j],cell_type=types,MPRplus=zz[,1],NMPR=zz[,2])
})
fwrite(rbindlist(loo_roe),"checks/G_ROE逐患者剔除.csv")
set.seed(seed+91L)
Bwithin <- 49999L
Bdiff <- 199999L
pairidx <- which(upper.tri(diag(length(types))),arr.ind=TRUE)
pairnames <- data.table(cell1=types[pairidx[,1]],cell2=types[pairidx[,2]])
within_res <- list()
for(k in seq_along(grp)){
 ix <- gidx[[k]]
 vals <- freq[ix,,drop=FALSE]
 m <- nrow(vals)
 ranks <- scale(apply(vals,2,rank,ties.method="average"))/sqrt(m-1)
 rr <- crossprod(ranks)
 r <- rr[pairidx]
 stopifnot(all(is.finite(rr)),max(abs(rr-cor(vals,method="spearman")))<1e-10)
 ge <- integer(length(r))
 for(b in seq_len(Bwithin)){
   rp <- crossprod(ranks,ranks[sample.int(m),,drop=FALSE])[pairidx]
   ge <- ge+as.integer(abs(rp)>=abs(r)-1e-12)
 }
 pv <- (1+ge)/(1+Bwithin)
 clr <- log(cnt[ix,,drop=FALSE]+.5)
 clr <- clr-rowMeans(clr)
 r_clr <- cor(clr,method="spearman")[pairidx]
 r_partial <- cor(qr.resid(qr(model.matrix(~0+factor(pmeta$batch[ix]))),ranks))[pairidx]
 w <- cbind(copy(pairnames),data.table(group=grp[k],n=m,rho=r,p=pv,q=p.adjust(pv,"BH"),rho_source_partial=r_partial,rho_clr=r_clr))
 within_res[[k]] <- w
 print(w[order(q,-abs(rho))][1:7])
}
within_pairs <- rbindlist(within_res)
fwrite(within_pairs,"tables/HI_组内细胞共现_患者Spearman.csv")
delta <- within_res[[2]]$rho-within_res[[1]]$rho
blocks <- split(seq_len(nrow(pmeta)),pmeta$batch)
labels0 <- as.integer(pmeta$group)
ge <- valid <- integer(nrow(pairnames))
RhpcBLASctl::blas_set_num_threads(1)
signmat <- do.call(rbind,lapply(seq_len(ncol(freq)),function(j)sign(outer(freq[,j],freq[,j],"-"))))
totrank <- matrix(rowSums(signmat),nrow=nrow(freq))
z0 <- matrix(signmat %*% as.numeric(labels0==1),nrow=nrow(freq))
test_r1 <- cov2cor(crossprod(z0[labels0==1,]))
test_r2 <- cov2cor(crossprod((totrank-z0)[labels0==2,]))
stopifnot(max(abs((test_r2-test_r1)[pairidx]-delta))<1e-10)
for(b in seq_len(Bdiff)){
 lab <- labels0
 for(ix in blocks) lab[ix] <- labels0[ix[sample.int(length(ix))]]
 z1 <- matrix(signmat %*% as.numeric(lab==1),nrow=nrow(freq))
 S1 <- crossprod(z1[lab==1,])
 S2 <- crossprod((totrank-z1)[lab==2,])
 D1 <- sqrt(diag(S1))
 D2 <- sqrt(diag(S2))
 dperm <- (S2/tcrossprod(D2)-S1/tcrossprod(D1))[pairidx]
 valid <- valid+is.finite(dperm)
 ge <- ge+(is.finite(dperm) & abs(dperm)>=abs(delta)-1e-12)
}
stopifnot(all(valid>.99*Bdiff))
dtest <- cbind(copy(pairnames),data.table(rho_MPRplus=within_res[[1]]$rho,rho_NMPR=within_res[[2]]$rho,delta_NMPR_minus_MPRplus=delta,Bvalid=valid,p=(ge+1)/(valid+1)))
dtest[,q:=p.adjust(p,method="BH")]
RhpcBLASctl::blas_set_num_threads(6)
fwrite(dtest,"tables/HI_组间相关差_分层置换.csv")
print(dtest[order(p)][1:6])
stopifnot(nrow(dtest)==91L,nrow(within_pairs)==182L,nrow(roe_dt)==28L)

panels <- list(c("CD3D","TRAC","CD8A","GNLY","KLRD1","MS4A1","CD79A","MZB1","JCHAIN"),c("C1QA","CD68","FCN1","VCAN","CD1C","LILRA4","CSF3R","FCGR3B","TPSAB1"),c("VWF","PECAM1","CLDN5","TAGLN","RGS5","MYH11","DCN","LUM","COL1A1"),c("EPCAM","KRT8","KRT19","SFTPB","AGER","FOXJ1","MKI67","TOP2A","BIRC5"))

library(ggplot2)
grDevices::png(tempfile(fileext=".png"),width=210,height=297,units="mm",res=400,type="cairo",bg="white")
library(grid)
library(SeuratObject)
options(SCP_env_init=FALSE)
set.seed(seed)
gp <- c("MPR+"="#3283A6","NMPR"="#E37632")
ink <- "#000000"
ft <- "Arial"
plain <- theme_classic(base_size=9,base_family=ft)+theme(
 text=element_text(colour=ink,face="plain"),
 axis.text=element_text(colour=ink,size=8.1),axis.title=element_text(colour=ink,size=8.5),
 axis.line=element_line(linewidth=.32,colour="#566572"),axis.ticks=element_line(linewidth=.26,colour="#566572"),
 axis.ticks.length=unit(1,"mm"),legend.position="none",panel.grid.major.y=element_line(linewidth=.24,colour="#E3E9EC"),
 plot.title=element_text(size=9.6,hjust=.5,face="plain",margin=margin(b=2)),plot.subtitle=element_text(size=8,hjust=.5,margin=margin(b=2.5),color=ink),
 plot.title.position="panel",plot.margin=margin(1,3,1,2,unit="mm"))
clean <- plain+theme(axis.line=element_blank(),axis.ticks=element_blank(),panel.grid=element_blank(),axis.text.y=element_text(size=7.7),axis.text.x=element_text(size=7.5))
ts <- readRDS("cache/66例/tsne.rds")[atlas_keep,,drop=FALSE]
stopifnot(nrow(ts)==nrow(d),identical(colnames(X),d$cell))
rownames(ts) <- d$cell
colnames(ts) <- c("TSNE_1","TSNE_2")
d[, `:=`(TSNE1=ts[,1],TSNE2=ts[,2])]
fwrite(d[,.(cell,pid,cluster,type,group,batch,TSNE1,TSNE2)],"tables/TSNE及逐细胞注释.csv.gz")
srt <- CreateSeuratObject(counts=CreateAssayObject(data=X[intersect(c("CD3D","EPCAM","CD79A","LYZ","COL1A1","NKG7"),rownames(X)),],check.matrix=FALSE),project="LUAD",meta.data=data.frame(lineage=factor(d$type,levels=types),row.names=d$cell))
srt[["tsne"]] <- CreateDimReducObject(embeddings=ts,key="TSNE_",assay="RNA")
xr <- range(ts[,1])+c(-6.4,6.4)
yr <- range(ts[,2])+c(-1,1)
aspect <- diff(yr)/diff(xr)
set.seed(seed)
draw_order <- sample.int(nrow(d))
gset <- list(draw_order,draw_order[d$group[draw_order]=="MPR+"],draw_order[d$group[draw_order]=="NMPR"])
stopifnot(lengths(gset)[2]+lengths(gset)[3]==nrow(d),
          identical(sort(c(gset[[2]],gset[[3]])),seq_len(nrow(d))),all(is.finite(ts)))
summary_map <- d[,.(patients=uniqueN(pid),cells=.N,unique_barcodes=uniqueN(cell),tsne1_lower=min(TSNE1),tsne1_upper=max(TSNE1),tsne2_lower=min(TSNE2),tsne2_upper=max(TSNE2)),by=group]
stopifnot(all(summary_map$cells==summary_map$unique_barcodes))
fwrite(summary_map,"checks/tSNE分组与边界.csv")
tsnes <- list()
for(i in 1:3){
 pick <- d$cell[gset[[i]]]
 u0 <- SCP::CellDimPlot(srt=srt,cells=pick,group.by="lineage",reduction="tsne",theme_use="theme_blank",pt.size=if(i==1) 2.05 else 2.65,raster=TRUE,raster.dpi=c(1350,round(1350*aspect)),palcolor=unname(pal[types]),show_stat=FALSE,legend.position="none",aspect.ratio=aspect,combine=FALSE)[[1]]
 if(length(u0$layers)==3) u0$layers[[1]] <- NULL
 u0$scales$scales <- Filter(function(sc) !any(sc$aesthetics %in% c("fill","x","y")),u0$scales$scales)
 u0 <- u0+coord_fixed(xlim=xr,ylim=yr,expand=FALSE)+theme_void(base_family=ft)+theme(legend.position="none",aspect.ratio=aspect,plot.margin=margin(0,0,0,0))+labs(title=NULL,subtitle=NULL,x=NULL,y=NULL)
 built <- ggplot_build(u0)
 print(c(length(pick),nrow(built$data[[2]])))
 print(built$plot$scales$get_scales("colour")$map(types))
 stopifnot(nrow(built$data[[2]])==length(pick),all(toupper(built$plot$scales$get_scales("colour")$map(unique(d$type[gset[[i]]])))==toupper(unname(pal[unique(d$type[gset[[i]]])]))))
 stopifnot(isTRUE(all.equal(built$layout$panel_params[[1]]$x.range,xr,check.attributes=FALSE)),
           isTRUE(all.equal(built$layout$panel_params[[1]]$y.range,yr,check.attributes=FALSE)))
 tsnes[[i]] <- u0
}
A <- tsnes[[1]]
ax <- xr[1]+.087*diff(xr)
ay <- yr[1]+.077*diff(yr)
ad <- .135*diff(xr)
A <- A+annotate("segment",x=ax,y=ay,xend=ax+ad,yend=ay,linewidth=.32,arrow=grid::arrow(length=unit(1.15,"mm"),type="closed"),colour=ink)+
 annotate("segment",x=ax,y=ay,xend=ax,yend=ay+ad,linewidth=.32,arrow=grid::arrow(length=unit(1.15,"mm"),type="closed"),colour=ink)+
 annotate("text",x=ax+ad/2,y=ay-ad*.26,label="t-SNE 1",size=2.56,family=ft,colour=ink)+
 annotate("text",x=ax-ad*.26,y=ay+ad/2,label="t-SNE 2",size=2.56,family=ft,angle=90,colour=ink)
labs_ts <- data.frame(
 label=c("T cells","NK-like","B cells","Plasma","Macrophages","DCs","Neutrophils","Mast cells","Endothelial","Mural","Fibroblasts","Epithelial","Cycling"),
 tx=c(-13.9,-2.3,-11.9,-2.5,18.2,21.2,8.3,13.85,4.7,.0,19.4,18.5,.5),
 ty=c(5.4,-13.0,16.7,7.45,4.3,14.0,16.9,.1,-11.1,-17.3,-16,-9.0,-4.0),
 x=c(-12.6,-5.3,-8.5,.4,17.4,19.5,8.9,9.6,5.5,2.4,14.8,18.4,1.0),
 y=c(4.45,-13.0,16.7,6.5,5.2,13.7,16.0,.1,-10.2,-17.3,-16,-8.0,-3.15),
 xe=c(-10.6,-8,-3.8,3.1,16.3,16.1,10,7.8,6.5,5.35,11.9,18.2,2.1),
 ye=c(.8,-12.8,16.6,5.1,8.3,12.65,11.3,0,-7.4,-17.1,-16,-5.5,-1.45))
labs_ts$covered <- vapply(seq_len(nrow(labs_ts)),function(i){
 q <- which(d$type==labs_ts$label[i])
 any((ts[q,1]-labs_ts$xe[i])^2+(ts[q,2]-labs_ts$ye[i])^2<1.3^2)
},logical(1))
fwrite(labs_ts,"checks/tSNE标记位置.csv")
if(all(labs_ts$covered)){
 A <- A+geom_segment(data=labs_ts,aes(x=x,y=y,xend=xe,yend=ye),inherit.aes=FALSE,linewidth=.23,colour="#657384")+
  geom_text(data=labs_ts,aes(x=tx,y=ty,label=label),inherit.aes=FALSE,colour=ink,family=ft,size=2.65)
}else warning("重算后点云位置已变化，已自动隐藏引导线及标记，请依据新版调整。")
B <- tsnes[[2]]
C <- tsnes[[3]]
Ddata <- d[,.(n=.N),by=type]
Ddata[,label:=sprintf("%.1f",100*n/nrow(d))]
Ddata[,cnt:=format(n,big.mark=",",trim=TRUE)]
D <- ggplot(Ddata,aes(100*n/nrow(d),factor(type,levels=rev(types)),fill=type))+
 geom_col(width=.67)+geom_point(aes(x=-3.5,colour=type),shape=15,size=2.6)+scale_colour_manual(values=pal)+geom_text(aes(x=52,label=label),hjust=1,size=2.78,family=ft,colour=ink)+geom_text(aes(x=73,label=cnt),hjust=1,size=2.78,family=ft,colour=ink)+
 scale_fill_manual(values=pal)+scale_x_continuous(expand=expansion(mult=c(.035,.01)))+
 labs(x=NULL,y=NULL)+clean+theme(panel.grid.major.y=element_blank(),axis.text.x=element_blank(),axis.text.y=element_text(margin=margin(r=2),size=8.4))

type_mat <- sparse.model.matrix(~0+factor(d$type,levels=types))
type_n <- as.numeric(colSums(type_mat))
genes2 <- unique(unlist(panels))
stopifnot(all(genes2 %in% rownames(X)))
means <- log1p(sweep(as.matrix(expm1(X[genes2,])%*%type_mat),2,type_n,"/"))
perc <- 100*sweep(as.matrix((X[genes2,]>0)%*%type_mat),2,type_n,"/")
dot <- data.table(gene=rep(genes2,length(types)),type=rep(types,each=length(genes2)),mean=as.vector(means),z=as.vector(t(scale(t(means)))),pct=as.vector(perc))
fwrite(dot,"tables/注释气泡图数据.csv")
modules <- c("Lymphoid","Myeloid","Stromal & vascular","Epithelial & cycling")
dot[,module:=factor(rep(modules,lengths(panels))[match(gene,genes2)],levels=modules)]
dot[,gene:=factor(gene,levels=genes2)]
E <- ggplot(dot,aes(x=gene,y=factor(type,levels=rev(types))))+
 geom_point(aes(size=pct,fill=z,stroke=I(.23*sqrt(pct/100))),shape=21,colour="black")+scale_size_area(limits=c(0,100),max_size=2.97)+
 scale_fill_gradientn(colors=c("#D6E2EF","#B0C6DB","#3283A6","#885287","#AA3844","#780205"),limits=c(-1,3),oob=scales::squish)+
 facet_grid(.~module,scales="free_x",space="free_x")+
 labs(x=NULL,y=NULL)+clean+theme(axis.text.x=element_text(angle=56,hjust=1,vjust=1,size=8.15),panel.grid.major=element_line(colour="#E8EBEE",linewidth=.23),axis.text.y=element_text(size=7.455,margin=margin(r=1)),panel.spacing.x=unit(1.35,"mm"),strip.background=element_blank(),strip.text=element_text(colour="black",size=8.9,face="plain",margin=margin(2,0,2,0)),plot.margin=margin(0,2,0,0,"mm"))
ord <- comp[type=="Cycling"][order(group,pct,pid),pid]
comp[,patient:=factor(pid,levels=ord)]
comp[,type:=factor(type,levels=rev(types))]
comp[,source:=factor(batch,levels=c("B1","B2","RWC","IIT","BD"),labels=c("1","2","3","4","5"))]
pcols <- unique(comp[,.(pid,patient,group,study,batch,source)])[order(patient)]
pcols[,col_order:=.I]
pcols[,pos:=.I + 1.15*(as.integer(group)-1L)]
stopifnot(nrow(pcols)==66,!anyDuplicated(pcols$pid),identical(pcols$pid,ord),
  all(pcols$group[1:23]=="MPR+"),all(pcols$group[24:66]=="NMPR"))
fwrite(pcols[,.(col_order,pid,group,study,batch,source,pos)],"tables/F患者组成图排列.csv")
comp[,pos:=pcols$pos[match(pid,pcols$pid)]]

group_bounds <- pcols[,.(lo=min(pos)-.49,hi=max(pos)+.49,mid=(min(pos)+max(pos))/2,
                         lab=sprintf("%s  (n = %d)",as.character(group[1]),.N)),by=group]
stopifnot(nrow(group_bounds)==2,all(comp[,abs(sum(pct)-100)<1e-7,by=pos]$V1))
Fcomp <- ggplot(comp,aes(pos,pct,fill=type))+
 geom_col(width=.98,linewidth=0)+scale_fill_manual(values=pal)+
 geom_segment(data=group_bounds,aes(x=lo,xend=hi,colour=group),y=102.3,yend=102.3,inherit.aes=FALSE,linewidth=.65)+
 geom_text(data=group_bounds,aes(x=mid,label=lab),y=111.7,inherit.aes=FALSE,colour=ink,family=ft,size=3.46)+
 scale_colour_manual(values=gp)+scale_x_continuous(expand=c(0,0),breaks=pcols$pos,labels=pcols$pid)+
 scale_y_continuous(expand=c(0,0),limits=c(0,120),breaks=c(0,25,50,75,100))+
 annotate("segment",x=min(pcols$pos)-.49,xend=min(pcols$pos)-.49,y=0,yend=100,linewidth=.32,colour="#566572")+
 labs(x=NULL,y="Cells (%)")+plain+
 theme(panel.grid=element_blank(),axis.line.y=element_blank(),axis.ticks.x=element_blank(),axis.text.x=element_text(angle=90,hjust=1,vjust=.5,size=7.05,colour="black",margin=margin(t=2)),
  axis.title.x=element_text(margin=margin(t=3)),axis.title.y=element_text(hjust=.41),plot.margin=margin(0,2,1,2,"mm"))
bars <- as.data.table(ggplot_build(Fcomp)$data[[1]])
stopifnot(nrow(bars)==66*length(types),all(is.finite(bars$ymax)),uniqueN(bars$x)==66,
          all(abs((bars$xmax-bars$xmin)-.98)<1e-6),all(abs(bars[,max(ymax),by=x]$V1-100)<1e-6))

gpal <- c("#67ABCF","#FFFFFF","#EC926A")
rpal <- c("#4288B0","#FFFFFF","#CE5E64")
roe_dt[,cell_type:=factor(cell_type,levels=types)]
roe_dt[,group:=factor(group,levels=rev(grp))]
G <- ggplot(roe_dt,aes(cell_type,group,fill=RoE))+
 geom_tile(colour="white",linewidth=.34)+
 geom_text(aes(label=sprintf("%.2f",RoE)),colour=ink,size=3.12,family=ft)+
 scale_fill_gradient2(low=gpal[1],mid=gpal[2],high=gpal[3],midpoint=1,limits=c(.35,1.65),space="Lab")+
 scale_y_discrete(expand=c(0,0))+scale_x_discrete(expand=c(0,0))+
 labs(x=NULL,y=NULL)+clean+theme(panel.grid=element_blank(),axis.text.x=element_text(size=8.25,angle=34,hjust=1,vjust=1),
  axis.text.y=element_text(size=8.7,margin=margin(r=4)),plot.margin=margin(0,2,0,1,"mm"))
boxed <- copy(within_pairs[rho>0 & q<.05])
boxed[,both_groups:=.N==2,by=.(cell1,cell2)]
fwrite(boxed,"tables/HI_黑框正共现细胞对.csv")
pairplots <- list()
for(j in 1:2){
 w <- within_pairs[group==grp[j]]
 lower <- w[,.(x=cell1,y=cell2,rho,q)]
 upper <- w[,.(x=cell2,y=cell1,rho,q)]
 upper[,lab:=sub("^(-?)0[.]","\\1.",sprintf("%.2f",rho))]
 upper[abs(rho)<.005,lab:=".00"]
 diagset <- data.table(x=types,y=types)
 pairplots[[j]] <- ggplot()+
  geom_tile(data=lower,aes(x,y,fill=rho),colour="white",linewidth=.24)+
  geom_tile(data=upper,aes(x,y),fill="#FAFBFC",colour="#E5EAEC",linewidth=.17)+
  geom_tile(data=diagset,aes(x,y),fill="#E1E5E8",colour="white",linewidth=.18)+
  geom_tile(data=lower[rho>0 & q<.05],aes(x,y),fill=NA,colour="black",width=.96,height=.94,linewidth=.46,linejoin="mitre")+
  geom_text(data=upper,aes(x,y,label=lab),family=ft,size=2.37,colour=ink)+
  geom_text(data=lower[q<.05],aes(x,y),label="*",family=ft,size=4.05,colour=ink,vjust=.72)+
  scale_fill_gradient2(low=rpal[1],mid=rpal[2],high=rpal[3],midpoint=0,limits=c(-1,1),space="Lab")+
  scale_x_discrete(limits=types,expand=c(0,0))+scale_y_discrete(limits=rev(types),expand=c(0,0))+
  labs(x=NULL,y=NULL)+clean+theme(panel.grid=element_blank(),axis.text.x=element_text(angle=55,vjust=1,hjust=1,size=7.35,margin=margin(t=2)),
   axis.text.y=element_text(size=7.65,margin=margin(r=3)),plot.margin=margin(.2,1.25,0,1,"mm"))

 bb <- ggplot_build(pairplots[[j]])$data[[4]]
 stopifnot(nrow(bb)==boxed[group==grp[j],.N])
 plotted <- paste(types[as.integer(bb$x)],rev(types)[as.integer(bb$y)])
 stopifnot(setequal(plotted,boxed[group==grp[j],paste(cell1,cell2)]))
}
panel_titles <- c(paste0("LUAD after treatment  (",format(nrow(d),big.mark=",")," cells)"),"Cell composition","MPR+  (n = 23)","NMPR  (n = 43)","Lineage markers",
 "","Cell enrichment (Ro/e)","MPR+ co-occurrence  (n = 23)","NMPR co-occurrence  (n = 43)")
plots <- list(A,D,B,C,E,Fcomp,G,pairplots[[1]],pairplots[[2]])
names(plots) <- LETTERS[seq_along(plots)]
glist <- lapply(plots,ggplotGrob)
strip_base <- unname(pal[c("T cells","Macrophages","Endothelial","Epithelial")])
strip_cols <- vapply(strip_base,function(cc) grDevices::colorRampPalette(c("#FFFFFF",cc))(101)[29],character(1))
fwrite(data.table(module=modules,base=strip_base,tint=strip_cols),"tables/E标记基因分组色板.csv")
eg <- glist[["E"]]
sl <- eg$layout[grepl("^strip-t",eg$layout$name),]
sl <- sl[order(sl$l),]
stopifnot(nrow(sl)==4L)
for(k in 1:4){
 eg <- gtable::gtable_add_grob(eg,rectGrob(gp=gpar(fill=strip_cols[k],col=NA)),
   t=sl$t[k],l=sl$l[k],b=sl$b[k],r=sl$r[k],z=sl$z[k]-.5,clip="on",name=paste0("lineage-strip-",k))
}
glist[["E"]] <- eg
for(idx in c(5L,7L,8L,9L)){
 gg <- glist[[idx]]
 loc <- gg$layout[grepl("^panel($|-)",gg$layout$name),]
 stopifnot(nrow(loc)==if(idx==5L) 4L else 1L)
 glist[[idx]] <- gtable::gtable_add_grob(gg,grid::rectGrob(gp=gpar(fill=NA,col="black",lwd=.94,linejoin="mitre")),
  t=min(loc$t),l=min(loc$l),b=max(loc$b),r=max(loc$r),clip="off",z=Inf,name="black-frame")
}
black_text <- function(g){
 if(inherits(g,"text")){g$gp$col <- "#000000";g$gp$font <- 1L;g$gp$fontfamily <- "Arial"}
 if(length(g$grobs)) g$grobs <- lapply(g$grobs,black_text)
 if(length(g$children)) for(j in seq_along(g$children)) g$children[[j]] <- black_text(g$children[[j]])
 g
}
glist <- lapply(glist,black_text)
saveRDS(list(glist=glist,titles=panel_titles,pal=pal,gp=gp,types=types),"cache/66例/版式校对.rds",compress=FALSE)
dev.off()
preview <- "Figure1_66例_RoE与共现黑框版_待确认.png"
grDevices::png(preview,width=210,height=297,units="mm",res=400,type="cairo",bg="white")
grid.newpage()
pushViewport(viewport(x=0,y=1,width=unit(210,"mm"),height=unit(297,"mm"),just=c("left","top"),xscale=c(0,210),yscale=c(297,0)))
sizes <- rbind(
 c(2,1,81,75),c(83,1,79,75),c(162,1,46,38),c(162,38,46,75),
 c(2,76,206,136),
 c(2,137,206,181.5),
 c(2,182,206,213.5),
 c(2,214,102,290.0),c(106,214,102,290.0))
stopifnot(length(glist)==9,nrow(sizes)==length(glist),length(panel_titles)==length(glist))
for(i in seq_along(glist)){
 xx <- sizes[i,1]
 yy <- sizes[i,2]
 w <- sizes[i,3]
 top <- if(i==6) .35 else if(i==5) 7.6 else if(i %in% 3:4) 6.9 else 7.3
 h <- sizes[i,4]-yy-top
 gg <- glist[[i]]
 pi <- which(grepl("^panel",gg$layout$name))
 pw1 <- min(gg$layout$l[pi]);pw2 <- max(gg$layout$r[pi])
 lw <- convertWidth(sum(gg$widths[seq_len(pw1-1)]),"mm",valueOnly=TRUE)
 rw <- convertWidth(sum(gg$widths[(pw2+1):length(gg$widths)]),"mm",valueOnly=TRUE)
 xmid <- xx+(w+lw-rw)/2
 if(i %in% c(1,2,3,4,8,9,12)) xmid <- xx+w/2+2.8
 if(i==5) xmid <- 25
 if(i==7) xmid <- 37
 if(i==2) xmid <- xx+30
 grid.text(panel_titles[i],x=xmid,y=yy+3.8,default.units="native",just=c("center","center"),gp=gpar(fontfamily=ft,fontsize=if(i==1) 10.4 else 9.7,col=ink,fontface=1))
 pushViewport(viewport(x=unit(xx,"native"),y=unit(yy+top,"native"),width=unit(w,"mm"),height=unit(h,"mm"),just=c("left","top")))
 grid.draw(gg)
 popViewport()
 grid.text(LETTERS[i],x=xx+.6,y=yy+.1,default.units="native",just=c("left","top"),gp=gpar(fontfamily=ft,fontsize=18,fontface=1,col="#000000"))
}
keyfont <- gpar(fontfamily=ft,fontsize=8.1,col=ink)
grid.text(c("%","Cells"),x=c(141.7,156),y=4.8,default.units="native",gp=gpar(fontfamily=ft,fontsize=9.0,col=ink))
grid.text("Detected (%)",x=49,y=79.8,just="left",default.units="native",gp=keyfont)
for(k in 1:4){
 grid.circle(x=62+k*11,y=79.8,r=unit(sqrt(k/4)*1.17,"mm"),default.units="native",gp=gpar(fill="#52647A",col="black",lwd=.46))
 grid.text(as.character(k*25),x=64.5+k*11,y=79.8,just="left",default.units="native",gp=keyfont)
}
grid.text("Mean expression (z)",x=125,y=79.8,just="left",default.units="native",gp=keyfont)
grid.raster(as.raster(matrix(colorRampPalette(c("#D6E2EF","#B0C6DB","#3283A6","#885287","#AA3844","#780205"))(150),nrow=1)),x=181,y=79.8,width=unit(35,"mm"),height=unit(2.6,"mm"),default.units="native")
grid.text(c("−1","3"),x=c(160,202),y=79.8,default.units="native",gp=keyfont)
grid.text("Observed / expected",x=84,y=185.8,default.units="native",gp=keyfont)
grid.raster(as.raster(matrix(colorRampPalette(gpal,space="Lab")(201),nrow=1)),x=151,y=185.8,width=unit(78,"mm"),height=unit(3.4,"mm"),default.units="native")
grid.text(c("0.35","1.00","1.65"),x=c(107,151,195),y=185.8,default.units="native",gp=keyfont)
grid.text("Spearman ρ",x=20,y=293.1,default.units="native",gp=keyfont)
grid.raster(as.raster(matrix(colorRampPalette(rpal,space="Lab")(201),nrow=1)),x=72,y=293.1,width=unit(53,"mm"),height=unit(3.4,"mm"),default.units="native")
grid.text(c("−1","0","+1"),x=c(41,72,103),y=293.1,default.units="native",gp=keyfont)
grid.text("*  Within-group q < 0.05",x=130,y=293.1,default.units="native",gp=keyfont)
grid.rect(x=156,y=293.1,width=unit(4.4,"mm"),height=unit(3.1,"mm"),default.units="native",gp=gpar(col="black",fill="#EBA5A9",lwd=1.25))
grid.text("Positive ρ and q < 0.05",x=161,y=293.1,just="left",default.units="native",gp=keyfont)
popViewport()
dev.off()
writeLines(capture.output(list(R=R.version.string, packages=loadedNamespaces())),"checks/sessionInfo.txt")
