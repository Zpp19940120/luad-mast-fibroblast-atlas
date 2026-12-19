import os
from pathlib import Path
from collections import Counter,defaultdict
import csv,gzip
here=Path(__file__).resolve().parent
q=Path(os.path.join(os.environ["LUAD_ROOT"],"inputs/geo/GSE243013"))
dd=list(csv.DictReader((here/'队列去重预核对.csv').open(encoding='utf-8-sig')))
ids={a['GSE243013']:a['分组'] for a in dd if a['预审状态'].startswith('候选')}
assert len(ids)==25
D=defaultdict(Counter); ix=defaultdict(list); tags=defaultdict(list)
n,diff=0,0
with gzip.open(q/'GSE243013_barcodes.csv.gz','rt',encoding='utf-8-sig') as bf,gzip.open(q/'GSE243013_NSCLC_immune_scRNA_metadata.csv.gz','rt',encoding='utf-8-sig') as mf,(here/'计算/外部Mast行号.tsv').open('w',encoding='utf-8',newline='') as out:
 next(bf);next(mf)
 for i,(bc,st) in enumerate(zip(bf,mf),1):
  s,cell,ng,ng2,nc,mt,pmt,mj,sub,rem=st.split(',',9)
  n+=1;diff+=int(bc.strip()!=cell)
  if s not in ids:continue
  D[s][sub]+=1
  if sub=='Mast cell':
   ix[s].append(i);out.write(f"{i}\t{s}\t{cell}\t{int(float(nc))}\t{int(float(ng2))}\n")
  if i%100==1:tags[s].append(i)
assert n==1254749 and diff==0
with (here/'tables/C_D_候选病例及原注释细胞数.csv').open('w',encoding='utf-8-sig',newline='') as f:
 w=csv.writer(f);w.writerow(['sid','group','Mast','T','Treg','CD8','Tex','TexCXCL13','TexLAYN','cells','minrow','maxrow'])
 for s in sorted(ids):
  a=D[s];cx=a['CD8T_Tex_CXCL13'];ly=a['CD8T_terminal_Tex_LAYN']
  w.writerow([s,'NMPR' if ids[s]=='NMPR' else 'MPR+',a['Mast cell'],sum(v for k,v in a.items() if k.startswith(('CD4T_','CD8T_','T_gdT'))),a['CD4T_Treg_FOXP3'],sum(v for k,v in a.items() if k.startswith('CD8T_')),cx+ly,cx,ly,sum(a.values()),min(ix[s] or [0]),max(ix[s] or [0])])
print(n,diff,[(s,len(v),min(v),max(v)) for s,v in sorted(ix.items(),key=lambda a:min(a[1]))])

with (here/'tables/CD_外部原作者免疫细胞分型与口径.csv').open('w',encoding='utf-8-sig',newline='') as f:
 w=csv.writer(f)
 w.writerow(['sid','sub_cell_type','n','T_denominator','Treg_FOXP3_numerator','Treg_broad_annotation','CD8_denominator','Tex_numerator','Mast_denominator'])
 for s in sorted(ids):
  for name,count in sorted(D[s].items()):
   w.writerow([s,name,count,int(name.startswith(('CD4T_','CD8T_','T_gdT'))),int(name=='CD4T_Treg_FOXP3'),int(name.startswith('CD4T_Treg_')),int(name.startswith('CD8T_')),int(name in ('CD8T_Tex_CXCL13','CD8T_terminal_Tex_LAYN')),int(name=='Mast cell')])
