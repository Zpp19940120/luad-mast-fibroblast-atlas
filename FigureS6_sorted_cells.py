from pathlib import Path
import urllib.request as u,tarfile,gzip,hashlib,shutil
p=Path("inputs");p.mkdir(exist_ok=True)
url="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE99nnn/GSE99531/suppl/GSE99531_RAW.tar"
f=p/"GSE99531_RAW.tar"
if not f.is_file():
 tmp=p/"GSE99531_RAW.download"
 with u.urlopen(url,timeout=45) as r,tmp.open("wb") as w:
  print(r.headers.get("Content-Length"),flush=True)
  shutil.copyfileobj(r,w,length=1024*512)
  if r.headers.get("Content-Length"):assert tmp.stat().st_size==int(r.headers["Content-Length"])
 tmp.replace(f)
(p/"GSE99531").mkdir(exist_ok=True)
with tarfile.open(f) as tar:
 for item in tar:
  if item.isfile():
   nm=Path(item.name).name
   if not nm.startswith('GSM'):continue
   (p/'GSE99531'/nm).write_bytes(tar.extractfile(item).read())
print(len(list((p/"GSE99531").glob("GSM*"))))
if not (p/'GSE99531_样本说明.txt').is_file():
 ms=u.urlopen('https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE99531&targ=gsm&form=text&view=brief',timeout=40).read().decode()
 (p/"GSE99531_样本说明.txt").write_text(ms.replace("\r",""),encoding='utf-8')
(p/"人肺癌分选数据来源.tsv").write_text(url+"\t"+hashlib.sha256(f.read_bytes()).hexdigest(),encoding='utf-8')
