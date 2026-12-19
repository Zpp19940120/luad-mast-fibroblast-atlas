if (!nzchar(Sys.getenv("LUAD_ROOT"))) stop("Set LUAD_ROOT or use pipeline.py")
root <- Sys.getenv("S3_PROJECT",Sys.getenv("LUAD_ROOT"))
work <- file.path(root,"analysis/supplement/FigureS3/regulons")
work <- Sys.getenv("S3_WORK",file.path(work,"checks","定稿复现"))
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
db <- "inputs/OmniPath_CollecTRI.tsv"
b <- readRDS("计算/inputs.rds")
a <- readRDS("计算/调控子.rds")
z <- readRDS("计算/功能模块.rds")
q <- a$non[source=="FOSL1"]
stopifnot(nrow(q)==24L,!any(q$target%in%c(ec14,b$ecm,"TGFBR1","TGFBR2","TGFB1")))
gg <- setdiff(intersect(rownames(b$Es$M4),rownames(b$Es$Rec)),c(b$ecm,"TGFB1","TGFBR1","TGFBR2"))
for(k in c("Rec","M4")){
 v <- t(scale(t(b$Es[[k]][gg,])))
 w <- numeric(nrow(v));w[match(q$target,gg)] <- q$mor
 ref <- numeric(ncol(v))
 for(j in seq_len(ncol(v))){
  ref[j] <- summary(lm(v[,j]~w))$coefficients[2,3]
 }
 cat(k,"max difference in ULM score",max(abs(a$acts[[k]]["FOSL1",]-ref)),"\n")
 stopifnot(max(abs(a$acts[[k]]["FOSL1",]-ref))<1e-6)
}
d <- fread("tables/D_共同模块患者配对差值.csv")
g <- fread("tables/03_全部非循环基质模块基因.csv")
stopifnot(!any(g$gene%in%ec14),nrow(d)==42,g[module==d$module[1],.N]==22)
for(k in c("Rec","ADAM")){
 u <- fread(paste0("tables/C_",k,"_22成员逐例变化.csv"))
 vs <- colMeans(as.matrix(u[,-1]))
 p <- d[context==k]
 stopifnot(max(abs(vs[p$pid]-p$delta))<1e-8)
 print(data.table(context=k,n=nrow(p),up=sum(p$delta>0),median=median(p$delta),P=wilcox.test(p$high,p$low,paired=TRUE,exact=TRUE)$p.value))
}
print(dcast(d,pid~context,value.var="delta")[is.finite(Rec+ADAM),.(shared=.N,both=sum(Rec>0&ADAM>0))])
print(b$d[,.(n=.N,NF3=sum(F3n),Nm=sum(M4n)),study])
print(g[,.(n=.N),module])
