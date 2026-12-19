if (!nzchar(Sys.getenv("LUAD_ROOT"))) stop("Set LUAD_ROOT or use pipeline.py")
source("scripts/基础环境.R",encoding="UTF-8")
mg=fread('inputs/MGI.txt',select=c(1,3,4),quote="")
setnames(mg,c('key1','taxon','symbol'))
mg=unique(mg[taxon%in%c(9606,10090)])
mg=mg[,if(.N==2L && uniqueN(taxon)==2L).(gene=symbol[taxon==9606],mouse=symbol[taxon==10090]),by=key1]
mg=mg[!duplicated(gene)&!duplicated(gene,fromLast=TRUE)&!duplicated(mouse)&!duplicated(mouse,fromLast=TRUE)]
gi=fread(src('S4','C_小鼠原始注释.csv.gz'))[kind=='Gene Expression']
gi=gi[!duplicated(symbol)&!duplicated(symbol,fromLast=TRUE)]
mg[,ensembl:=gi$ensembl[match(mouse,gi$symbol)]]
put(mg,'A_同源映射.csv.gz')
h=fread('inputs/human_mouse_HGNC.txt',select=c("symbol","ensembl_gene_id","status"),quote="")
h=h[status=='Approved'&ensembl_gene_id!='']
h=h[!duplicated(ensembl_gene_id)&!duplicated(ensembl_gene_id,fromLast=TRUE)]
w=fread("inputs/GSE350639_raw_counts.txt.gz");mat=as.matrix(w[,-1]);rownames(mat)=w[[1]]
stopifnot(ncol(mat)==18,!anyDuplicated(w[[1]]),all(mat>=0),all(mat==round(mat)))
donor=factor(sub('_.*','',colnames(mat))); condition=factor(sub('.*_','',colnames(mat)),levels=c('Acute','Restim','Chronic'))
stopifnot(all(table(donor,condition)==1),nlevels(donor)==6)
design=model.matrix(~donor+condition)
colnames(design)[1]="Intercept"
y=DGEList(mat);ok=rowSums(cpm(y)>=1)>=6
y=calcNormFactors(y[ok,,keep.lib.sizes=FALSE])
v=voom(y,design,plot=FALSE)
fit=lmFit(v,design)
ctr=makeContrasts(CR=conditionChronic-conditionRestim,CA=conditionChronic,RA=conditionRestim,levels=design)
fit=eBayes(contrasts.fit(fit,ctr),robust=TRUE)
all=data.table(gene_id=rownames(fit))
all[,gene:=h$symbol[match(gene_id,h$ensembl_gene_id)]]
all[,mouse:=mg$mouse[match(gene,mg$gene)]]
for(j in c("CR","CA","RA")){
 all[[paste0(j,"_logFC")]]=fit$coefficients[,j]
 all[[paste0(j,"_t")]]=fit$t[,j]
 all[[paste0(j,"_P")]]=fit$p.value[,j]
 all[[paste0(j,"_BH")]]=p.adjust(fit$p.value[,j],"BH")
}
setDT(all)
path=readRDS(file.path(work,'Figure3/response/cache/全通路.rds'))
ifn=unique(unlist(path[grep('REACTOME_INTERFERON_ALPHA_BETA_SIGNALING|RESPONSE_TO_TYPE_I_INTERFERON|RESPONSE_TO_INTERFERON_(ALPHA|BETA)|^HALLMARK_INTERFERON_ALPHA_RESPONSE',names(path))],use.names=FALSE))
exclude=unique(c('ITGB1','ADAM12','VCAN','ISG15','GZMB','GZMK','CD3D','CD3E','TRAC','CD8A','CD8B','PDCD1','TIGIT','LAG3','HAVCR2','CTLA4','TCF7','TOX','CXCL13','XAF1',ifn))
put(data.table(gene=exclude,IFNI=exclude%in%ifn),"A_排除基因.csv")
all[,eligible:=!is.na(mouse)&!is.na(gene)&!gene%in%exclude&!grepl('^(MT-|RPL[0-9]|RPS[0-9])',gene)]
slist=list()
for(k in c("CR","RA")){
 a=all[eligible==TRUE&get(paste0(k,'_BH'))<.05]
 if(k=="CR")a=a[CR_logFC*CA_logFC>0]
 a[,tval:=get(paste0(k,"_t"))]
 a[,direction:=sign(tval)]
 a=a[order(-abs(tval),gene)]
 print(a[,.N,direction])
 a=a[,head(.SD,50),direction];a[,weight:=direction/.N,by=direction]
 a[,program:=k]
 slist[[k]]=a
}
sig=rbindlist(slist)
print(table(sig$program,sig$direction));print(length(intersect(slist$CR$gene,slist$RA$gene)))
stopifnot(nrow(sig)>0,!anyDuplicated(sig[,.(gene,program)]))
sig[,overlap:=.N==2,by=gene]
put(all,"A_GSE350639_全部供者配对转录差异.csv.gz");put(sig,"A_冻结的人源参考与原始权重.csv")
outmat(v$E,"A_GSE350639_供者标准化表达.csv.gz")
q=rbindlist(lapply(names(slist),function(k){
 z=slist[[k]];score=as.numeric(z$weight%*%v$E[z$gene_id,,drop=FALSE])
 data.table(sample=colnames(mat),donor,condition,program=k,score)
}))
put(q,"A_参考数据内各供者读数.csv");print(q[,.(n=.N,value=mean(score)),.(condition,program)])
