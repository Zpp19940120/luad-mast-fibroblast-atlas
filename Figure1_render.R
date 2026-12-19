if (!nzchar(Sys.getenv("LUAD_ROOT"))) stop("Set LUAD_ROOT or use pipeline.py")
root <- file.path(Sys.getenv("LUAD_ROOT"),"analysis/Figure1/reconstruction")
input <- file.path(Sys.getenv("LUAD_ROOT"),"inputs/sc")
options(SCP_env_init=FALSE,stringsAsFactors=FALSE)
library(Matrix)
library(data.table)
setDTthreads(2)
dir.create(root,recursive=TRUE,showWarnings=FALSE)
if(!file.exists("cache/66例/版式校对.rds")) setwd(root)
for (path in c("cache","tables","checks")) dir.create(path,showWarnings=FALSE)
seed <- 20261218L
set.seed(seed)

library(ggplot2)
library(grid)
a <- readRDS("cache/66例/版式校对.rds")
glist <- a$glist
panel_titles <- a$titles
ft <- "Arial"
ink <- "black"
gpal <- c("#67ABCF","#FFFFFF","#EC926A")
rpal <- c("#4288B0","#FFFFFF","#CE5E64")
out <- Sys.getenv("FIG1_OUTPUT","checks/交付准备")
dir.create(file.path(out,"单图"),recursive=TRUE,showWarnings=FALSE)
for(idx in 0:9){
sz <- rbind(c(210,297),c(82,76),c(81,76),c(47,39),c(47,39),c(210,62),c(210,47),c(210,34),c(105,85),c(105,85))[idx+1,]
path <- if(idx==0) file.path(out,"Figure1.pdf") else file.path(out,"单图",paste0("Figure1",LETTERS[idx],".pdf"))
cairo_pdf(path,width=sz[1]/25.4,height=sz[2]/25.4,bg="white",family="Arial",fallback_resolution=500)
grid.newpage()
pushViewport(viewport(x=0,y=1,width=unit(sz[1],"mm"),height=unit(sz[2],"mm"),just=c("left","top"),xscale=c(0,sz[1]),yscale=c(sz[2],0)))
sizes <- rbind(
 c(2,1,81,75),c(83,1,79,75),c(162,1,46,38),c(162,38,46,75),
 c(2,76,206,136),
 c(2,137,206,181.5),
 c(2,182,206,213.5),
 c(2,214,102,290.0),c(106,214,102,290.0))
stopifnot(length(glist)==9,nrow(sizes)==length(glist),length(panel_titles)==length(glist))
dx <- dy <- 0
if(idx>0){
 dx <- if(idx%in%5:7) 0 else 1.3-sizes[idx,1]
 dy <- 1-sizes[idx,2]
 sizes[,1] <- sizes[,1]+dx
 sizes[,c(2,4)] <- sizes[,c(2,4)]+dy
}
for(i in (if(idx==0) seq_along(glist) else idx)){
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
if(idx%in%c(0,2)) grid.text(c("%","Cells"),x=c(141.7,156)+dx,y=4.8+dy,default.units="native",gp=gpar(fontfamily=ft,fontsize=9.0,col=ink))
if(idx%in%c(0,5)){
grid.text("Detected (%)",x=49,y=79.8+dy,just="left",default.units="native",gp=keyfont)
for(k in 1:4){
 grid.circle(x=62+k*11,y=79.8+dy,r=unit(sqrt(k/4)*1.17,"mm"),default.units="native",gp=gpar(fill="#52647A",col="black",lwd=.46))
 grid.text(as.character(k*25),x=64.5+k*11,y=79.8+dy,just="left",default.units="native",gp=keyfont)
}
grid.text("Mean expression (z)",x=125,y=79.8+dy,just="left",default.units="native",gp=keyfont)
grid.raster(as.raster(matrix(colorRampPalette(c("#D6E2EF","#B0C6DB","#3283A6","#885287","#AA3844","#780205"))(150),nrow=1)),x=181,y=79.8+dy,width=unit(35,"mm"),height=unit(2.6,"mm"),default.units="native")
grid.text(c("−1","3"),x=c(160,202),y=79.8+dy,default.units="native",gp=keyfont)
}
if(idx%in%c(0,7)){
grid.text("Observed / expected",x=84,y=185.8+dy,default.units="native",gp=keyfont)
grid.raster(as.raster(matrix(colorRampPalette(gpal,space="Lab")(201),nrow=1)),x=151,y=185.8+dy,width=unit(78,"mm"),height=unit(3.4,"mm"),default.units="native")
grid.text(c("0.35","1.00","1.65"),x=c(107,151,195),y=185.8+dy,default.units="native",gp=keyfont)
}
if(idx==0){
grid.text("Spearman ρ",x=20,y=293.1,default.units="native",gp=keyfont)
grid.raster(as.raster(matrix(colorRampPalette(rpal,space="Lab")(201),nrow=1)),x=72,y=293.1,width=unit(53,"mm"),height=unit(3.4,"mm"),default.units="native")
grid.text(c("−1","0","+1"),x=c(41,72,103),y=293.1,default.units="native",gp=keyfont)
grid.text("*  Within-group q < 0.05",x=130,y=293.1,default.units="native",gp=keyfont)
grid.rect(x=156,y=293.1,width=unit(4.4,"mm"),height=unit(3.1,"mm"),default.units="native",gp=gpar(col="black",fill="#EBA5A9",lwd=1.25))
grid.text("Positive ρ and q < 0.05",x=161,y=293.1,just="left",default.units="native",gp=keyfont)
}
if(idx>=8){
 grid.text("Spearman ρ",x=12,y=79,default.units="native",gp=keyfont)
 grid.raster(as.raster(matrix(colorRampPalette(rpal,space="Lab")(201),nrow=1)),x=53,y=79,width=unit(48,"mm"),height=unit(2.6,"mm"),default.units="native")
 grid.text(c("−1","0","+1"),x=c(26,53,80),y=79,default.units="native",gp=keyfont)
 grid.text("*  Within-group q < 0.05          Black box: positive ρ and q < 0.05",x=52,y=83,default.units="native",gp=keyfont)
}
popViewport()
dev.off()
}
