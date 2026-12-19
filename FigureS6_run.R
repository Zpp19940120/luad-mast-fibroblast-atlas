if (!nzchar(Sys.getenv("LUAD_ROOT"))) stop("Set LUAD_ROOT or use pipeline.py")
home=normalizePath(Sys.getenv('S6_HOME',normalizePath(".",winslash="/")),winslash="/",mustWork=TRUE)
proj=normalizePath(Sys.getenv("S6_PROJECT",file.path(home,"../..")),winslash="/",mustWork=TRUE)
lab=Sys.getenv("S6_WORK",file.path(proj,"analysis/supplement/FigureS6/stimulation/checks/用户复算"))
dir.create(lab,recursive=TRUE,showWarnings=FALSE)
lab=normalizePath(lab,winslash="/",mustWork=TRUE)
stopifnot(home!=lab)
invisible(setwd(lab))
Sys.setenv(PYTHONIOENCODING='utf-8',S6_PROJECT=proj,S6_OUTPUT=file.path(lab,"plots"))
for(dir in c('inputs','计算','plots','tables','checks','scripts'))dir.create(dir,showWarnings=FALSE)
sci=Sys.getenv("S6_PYTHON","python")
render=Sys.getenv("S6_RENDER_PYTHON","python")
d=file.path(home,'scripts')
copyfiles=function(path,where){stopifnot(all(file.copy(list.files(path,full.names=TRUE,recursive=FALSE,include.dirs=FALSE)[!dir.exists(list.files(path,full.names=TRUE,recursive=FALSE,include.dirs=FALSE))],where,overwrite=TRUE)))}
copyfiles(d,"scripts")
runpy=function(x,exe=sci,args=character()){stopifnot(system2(exe,c('-u',shQuote(file.path(lab,'scripts',x)),shQuote(args)))==0)}
runr=function(x){
 message(x)
 source(file.path("scripts",x),local=new.env(parent=globalenv()),encoding="UTF-8")
 invisible(gc())
}
stage=Sys.getenv('S6_STAGE','all')
stopifnot(stage%in%c("all","analysis","plot"))
if(stage=='plot')copyfiles(file.path(home,'tables'),"tables")
if(stage!="plot"){
 copyfiles(file.path(d,"inputs"),"inputs")
 runpy('00_新取人肺癌分选参照.py')
 if(stage=="all")runpy('01_GSE243013重提取.py')
 runr("00a_人源刺激参照.R")
 runr("00b_T1匹配和计数.R")
 runr("02_NSCLC患者内分选参照.R")
 for(i in 4:7){
  script=list.files("scripts",sprintf("^%02d_.*[.]R$",i))
  stopifnot(length(script)==1)
  runr(script)
 }
 runpy('09_独立检查.py')
 writeLines(capture.output(list(R=R.version.string, packages=loadedNamespaces())),"checks/R环境.txt")
}
runr('08_S6紧凑拼图.R')
