from pathlib import Path
import os,shutil,subprocess as sp,hashlib,tempfile
home=Path(__file__).resolve().parent
calc=home/'计算'
src=Path(os.environ.get("GSE243013_MTX",str(home/'inputs/GSE243013_NSCLC_immune_scRNA_counts.mtx.gz')))
gcc=os.environ.get("S2_CXX","g++")
if not Path(gcc).is_file(): gcc="g++"
expected="c96d918548ed857ee69c1a1f1e40669d072c07ba6d7a757b6c6051386ee7968e"
assert src.stat().st_size==7123039063
with tempfile.TemporaryDirectory(dir=calc) as tmpdir:
 tmp=Path(tmpdir)
 shutil.copyfile(home/"02_提取外部计数.cpp",tmp/"readgeo.cpp")
 shutil.copyfile(calc/"外部Mast行号.tsv",tmp/"rows.tsv")
 sp.run([gcc,"-static","-O3","-std=c++17","readgeo.cpp","-o","readgeo.exe","-lz"],cwd=tmp,check=True)
 h=hashlib.sha256()
 with src.open('rb') as f,sp.Popen([str(tmp/"readgeo.exe")],stdin=sp.PIPE,cwd=tmp) as proc:
  while chunk:=f.read(16*1024**2):
   h.update(chunk)
   proc.stdin.write(chunk)
  proc.stdin.close()
  code=proc.wait()
 if code or h.hexdigest()!=expected: raise RuntimeError(f"计数提取或文件校验失败 {code}, {h.hexdigest()}")
 for name in ("rows.tsv","selected.tsv"):(tmp/name).replace(calc/name)
 (home/'checks'/'外部计数校验.txt').write_text(h.hexdigest()+'\n1254749 x 31831; 2010550708 nonzeros; full gzip CRC and EOF passed.\n')
print("OK",h.hexdigest())
