import os
from pathlib import Path
from collections import Counter,defaultdict
import csv,gzip
here=Path(__file__).resolve().parent
d=Path(os.path.join(os.environ["LUAD_ROOT"],"inputs/geo"))
with (d/'肺腺癌免疫治疗样本.tsv').open(encoding="utf-8-sig") as f:meta=list(csv.DictReader(f,delimiter="\t"))
ids={r["sample_id"]:r["response_bin"] for r in meta if "GSE243013" in r["cohort"] and r["regimen_stratum"]=="anti_PD1_plus_chemo"}
excluded={r["sample_id"] for r in csv.DictReader((Path(os.environ["LUAD_ROOT"])/"results/Figure1/tables/排除记录.csv").open(encoding='utf-8-sig'))}
assert len(ids)==51 and len(excluded)==3
all40=set()
bar=defaultdict(dict)
for name in ["IIT","Real"]:
 with gzip.open(d/f"GSE241934/GSE241934_{name}_Meta.txt.gz","rt") as f:
  for row in csv.DictReader(f,delimiter="\t"):
   s=row['sampleID']
   if row['Histology']!='LUAD' or s in excluded:continue
   all40.add(s)
   bc=row["cellID"].split('_',1)[-1].split('-')[0]
   bar[bc][s]=(int(float(row['nCount_RNA'])),int(float(row['nFeature_RNA'])))
assert len(all40)==40,all40
allBC=Counter();mt=Counter();exact=Counter();samplecount=Counter()
with gzip.open(d/'GSE243013/GSE243013_NSCLC_immune_scRNA_metadata.csv.gz','rt',encoding='utf-8-sig') as f:
 next(f)
 for line in f:
  s,cell,genes,ng,n,rest=line.split(',',5)
  if s not in ids:continue
  samplecount[s]+=1
  bc=cell.replace(s+'-','').replace(s+'_','').split('-')[0]
  for other,(nc,nf) in bar.get(bc,{}).items():
   allBC[s,other]+=1
   if nc==int(float(n)):
    mt[s,other]+=1
    if nf==int(float(ng)):exact[s,other]+=1
out=[]
with (d/'肺腺癌患者细胞组成.tsv').open(encoding='utf-8-sig') as f:
 mast={r['sample_id']:int(r['n_cells']) for r in csv.DictReader(f,delimiter='\t') if '243013' in r['cohort'] and r['author_annotation']=='Mast cell'}
for s in sorted(ids):
 best=max(sorted(all40),key=lambda a:(exact[s,a],mt[s,a],allBC[s,a]))
 out.append([s,ids[s],samplecount[s],mast.get(s,0),int(s in all40),best,allBC[s,best],mt[s,best],exact[s,best],allBC[s,s],mt[s,s],exact[s,s]])
for r in out:
 r.append('排除·图1已纳入且大量细胞三项同值' if r[4] and r[11]>0 else ('排除·沿用原排除决定' if r[0] in excluded else '候选·待核对其余来源与表达矩阵'))
with (here/'队列去重预核对.csv').open('w',encoding='utf-8-sig',newline='') as f:
 w=csv.writer(f);w.writerow(['GSE243013','分组','免疫细胞数','肥大细胞数','编号与图1的GSE241934相同','匹配最多的GSE241934编号','条码重合','条码与UMI同值','条码与UMI及基因数同值','同编号条码数','同编号条码与UMI同值','同编号三项同值','预审状态']);w.writerows(out)
print('dup_id',sum(r[4] for r in out),len(out),'min-max match by label',[(i,min(r[i] for r in out if r[4]),max(r[i] for r in out if r[4])) for i in (9,10,11)])
print('without id',Counter(r[1] for r in out if not r[4] and r[0] not in excluded),Counter(r[1] for r in out if not r[4] and r[0] not in excluded and r[3]>=20))
print('exact matches',sum(r[8] for r in out if r[4]),sum(r[8] for r in out if not r[4]),'max shared barcode, diff sample',max(r[6] for r in out if not r[4]))
