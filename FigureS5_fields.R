if (!nzchar(Sys.getenv("LUAD_ROOT"))) stop("Set LUAD_ROOT or use pipeline.py")
library(data.table)
a <- readRDS('计算/patients.rds')
ct <- a$cc[,.(n=sum(n),both=min(n)),by=.(pid,clone)][order(-n,pid,clone)]
id <- ct$pid[1]; selected <- ct$clone[1]
b <- a$tt[pid==id & clone==selected]
fib <- a$f[pid==id & case==TRUE]
test <- unique(rbindlist(lapply(seq_len(nrow(b)),function(i)CJ(cx=30*round(b$x[i]/30)+(-5:5)*30,cy=30*round(b$y[i]/30)+(-4:4)*30))))
z <- vector('list',nrow(test))
for(i in seq_len(nrow(test))){
 u <- test$cx[i];v <- test$cy[i]
 chosen <- abs(b$x-u)<=165 & abs(b$y-v)<=120
 xs <- sum(chosen & b$area=="Stroma");xt <- sum(chosen & b$area=="Tumor")
 z[[i]] <- list(ns=xs,nt=xt,fib=sum(abs(fib$x-u)<=165 & abs(fib$y-v)<=120))
}
q <- cbind(test,rbindlist(z))
q[,both:=pmin(ns,nt)]
q[,total:=ns+nt]
q <- q[both>0 & fib>0][order(-both,-total,-fib,cx,cy)]
fwrite(q,"tables/C_局部视野候选.csv")
stopifnot(nrow(q)>0)
focus <- b[abs(x-q$cx[1])<=165 & abs(y-q$cy[1])<=120]
u <- mean(range(focus$x))
v <- mean(range(focus$y))
roi <- data.table(pid=id,clone=selected,cx=u,cy=c(v-60,v),width=c(660,330),height=c(480,240),tag=c('B','C'))
stopifnot(nrow(b[abs(x-u)<=165 & abs(y-v)<=120])==nrow(focus))
fwrite(focus[,.(pid,cell,x,y,area,clone)],'tables/C_显示的共享克隆细胞.csv')
fwrite(roi,"tables/BC_空间视野与克隆.csv")
print(ct[1:3]);print(q[1:6]);print(roi)
