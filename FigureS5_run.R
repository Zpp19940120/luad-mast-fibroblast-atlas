if (!nzchar(Sys.getenv("LUAD_ROOT"))) stop("Set LUAD_ROOT or use pipeline.py")
home <- normalizePath(Sys.getenv("S5_HOME",normalizePath(".",winslash="/")),winslash="/",mustWork=TRUE)
project <- normalizePath(Sys.getenv("S5_PROJECT",file.path(home,"../..")),winslash="/",mustWork=TRUE)
lab <- Sys.getenv("S5_WORK",file.path(project,"analysis","supplement","FigureS5","checks","正式复算"))
dir.create(lab,showWarnings=FALSE,recursive=TRUE)
lab <- normalizePath(lab,winslash="/",mustWork=TRUE)
py <- Sys.getenv("S5_PYTHON","python")
d <- file.path(home,"scripts")
stopifnot(home!=lab,file.exists(py),file.exists(file.path(project,'results/FigureS4/tables/CD_全量人鼠同源基因及固定权重.csv')))
Sys.setenv(S5_PROJECT=project,S5_LAYERS=file.path(lab,'计算'),S5_OUTPUT=file.path(lab,'plots'),PYTHONIOENCODING='utf-8')
invisible(setwd(lab))
options(warn=1)
for(filename in c('01_原始空间与配对标签.py','02_基质与克隆内分区比较.R','03_按跨区标签覆盖选视野.R','04_真实细胞轮廓.py','05_plots拼图与独立面板.R','06_独立checks.py')){
 message(filename)
 if(grepl('[.]py$',filename)){
    rc <- system2(py, c('-u',shQuote(file.path(d,filename))))
    stopifnot(rc==0)
 } else {
    source(file.path(d,filename),local=new.env(parent=globalenv()),encoding='UTF-8')
 }
 invisible(gc())
}
writeLines(capture.output(list(R=R.version.string, packages=loadedNamespaces())),"checks/R环境.txt")
