import concurrent.futures, hashlib, sys, time, urllib.request as http
from pathlib import Path
base=Path('inputs')
base.mkdir(exist_ok=True)
files=["GSE201nnn/GSE201506/suppl/GSE201506_Total_RNA_Control_TGF-beta1.xlsx","GSE278nnn/GSE278974/suppl/GSE278974_B16F10_counts_matrix.csv.gz","GSE60nnn/GSE60880/matrix/GSE60880_series_matrix.txt.gz","GSE296nnn/GSE296918/suppl/GSE296918_feature_reference.csv.gz"]+["GSE296nnn/GSE296918/suppl/GSE296918_SAM2441871"+n+"_filtered_feature_bc_matrix.h5" for n in ['7','8']]
u={Path(f).name:'https://ftp.ncbi.nlm.nih.gov/geo/series/'+f for f in files}
u.update({'GPL571.annot.gz':'https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL571/annot/GPL571.annot.gz','human_mouse_HGNC.txt':'https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt','MGI.txt':'https://www.informatics.jax.org/downloads/reports/HOM_MouseHumanSequence.rpt'})
def get(k):
 f=base/k; url=u[k]
 for attempt in range(3):
    try:
        if not f.exists():
            with http.urlopen(url,timeout=45) as r:
                tmp=f.with_suffix(f.suffix+'.download')
                with tmp.open('wb') as out:
                    while True:
                        b=r.read(1024*512)
                        if not b:break
                        out.write(b)
                if r.headers.get('Content-Length'):assert int(r.headers['Content-Length'])==tmp.stat().st_size
                assert tmp.stat().st_size>40
                tmp.replace(f)
        print(k,f.stat().st_size,flush=True)
        return [k,url,hashlib.sha256(f.read_bytes()).hexdigest()]
    except Exception as e:
        print(k,attempt,str(e),flush=True)
        time.sleep(1+attempt)
 return [k,url,'ERROR']
with concurrent.futures.ThreadPoolExecutor(5) as pool:
 res=list(pool.map(get,list(u)))
(base/'公开数据下载记录.tsv').write_text('\n'.join(['file\turl\tsha256']+['\t'.join(l) for l in res]),encoding='utf-8')
