import os
from pathlib import Path
import gzip,os,csv,shutil,subprocess as sp,hashlib
q=Path(os.getenv("S6_GSE243013",os.path.join(os.environ["LUAD_ROOT"],"inputs/geo/GSE243013")))
root=Path(os.getenv("S6_PROJECT","../../../.."))
src=Path(os.getenv("S6_MTX",str(root/"analysis/supplement/FigureS2/inputs/GSE243013_NSCLC_immune_scRNA_counts.mtx.gz")))
gcc=os.getenv("S6_CXX","g++")
clin=list(csv.DictReader((root/"results/FigureS2/tables/CD_去重样本及临床记录.csv").open(encoding="utf-8-sig")))
ids={x['sample_id']:x['path_response'] for x in clin}
assert len(ids)==25 and all(x["histology"]=="LUAD" and x["match_main"]=="0" and x["match_external"]=="0" for x in clin)
base=Path("计算")
shutil.copyfile(q/"GSE243013_genes.csv.gz","inputs/GSE243013_genes.csv.gz")
with gzip.open(q/"GSE243013_barcodes.csv.gz","rt",encoding='utf-8-sig') as bf,gzip.open(q/"GSE243013_NSCLC_immune_scRNA_metadata.csv.gz","rt",encoding='utf-8-sig') as mf,(base/"index.tsv").open('w') as io,gzip.open("tables/GSE243013_CD8细胞清单.csv.gz","wt",encoding="utf-8",newline="") as out:
 w=csv.writer(out);w.writerow(["index","pid","cell","umi","genes","state","response"])
 next(bf);next(mf);num=0
 for idx,(b,t) in enumerate(zip(bf,mf),1):
  pid,c,_,ng,nc,_,_,_,cl,_=t.split(",",9)
  assert b.strip()==c
  if pid in ids and cl.startswith("CD8T_"):
   w.writerow([idx,pid,c,int(float(nc)),int(float(ng)),cl,ids[pid]])
   io.write(str(idx)+"\n");num+=1
 assert idx==1254749
print("metadata",num,flush=True)
shutil.copyfile("scripts/01_顺序读取公开矩阵.cpp",base/"read.cpp")
os.environ['PATH']=str(Path(gcc).parent)+os.pathsep+os.environ['PATH']
sp.run([gcc,'-O3','-static','-std=c++17','read.cpp','-o','read.exe','-lz'],cwd=base,check=True)
hash1=hashlib.sha256()
with src.open('rb') as f,sp.Popen([str((base/"read.exe").resolve())],cwd=base,stdin=sp.PIPE) as proc:
 while True:
  chunk=f.read(1024*1024*16)
  if not chunk:break
  hash1.update(chunk);proc.stdin.write(chunk)
 proc.stdin.close()
 rc=proc.wait()
assert rc==0 and hash1.hexdigest()=="c96d918548ed857ee69c1a1f1e40669d072c07ba6d7a757b6c6051386ee7968e",(rc,hash1.hexdigest())
Path("checks/外部原始矩阵checks.txt").write_text(str(num)+" CD8 cells\n"+hash1.hexdigest()+"\nGzip CRC and number of entries verified.\n",encoding="utf-8")
