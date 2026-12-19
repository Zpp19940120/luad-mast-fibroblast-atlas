from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import rankdata,friedmanchisquare
from scipy.sparse import csc_matrix
def load(f):return pd.read_csv(Path("tables",f))
def signed(x):
 z=np.asarray(x);z=z[np.abs(z)>1e-12]
 ranks=(rankdata(np.round(abs(z),10))*2).astype(int)
 tail=min(ranks[z>0].sum(),ranks[z<0].sum());hist=[1]+[0]*tail
 for r in ranks:
  for j in range(tail,r-1,-1):hist[j]+=hist[j-r]
 return min(1.,2*sum(hist)/2**len(z))
logs=[]
def test(label,x,p):
 y=signed(x);logs.append(f'{label}\t{len(x)}\t{(x>0).sum()}\t{np.median(x):.10f}\t{y:.12g}')
 assert abs(y-p)<1.e-8,(label,p,y)
a=load("AC_患者内独立特征配对差值.csv")
q=load("AC_各状态在主队列的配对差值检验.csv").query("population=='All'").set_index("score")
assert a.pairsT.sum()==9429 and len(a)==64
for k in ['CR','RA','PDhigh']:test('AC_'+k,a[k],q.loc[k,'p'])
b=load('B_分选细胞逐患者3种状态读数.csv').pivot(index='donor',columns='type',values='ITGB1')
bp=load('B_分选表型与持续刺激配对检验.csv').query("label=='ITGB1'").set_index('comparison')
for k in ['int','neg']:test('B_high-'+k,b.high-b[k],bp.loc['high-'+k,'p'])
m=load("GSE243013_CD8细胞清单.csv.gz")
genes=pd.read_csv("inputs/GSE243013_genes.csv.gz").geneSymbol.to_list()
def read(n):return np.fromfile('计算/'+n+'.bin',dtype='<i4')
r=csc_matrix((read("value"),read("gene"),read("ptr")),shape=(len(genes),len(m)))
assert (r.sum(axis=0).A1==m.umi).all() and (r.getnnz(axis=0)==m.genes).all()
m['pos']=r.getrow(genes.index("ITGB1")).toarray().ravel()>0
m=m.set_index('cell')
mt=load("D_Conventional_UMI配对记录.csv.gz")
assert len(mt)==11900 and len(set(mt.high).union(set(mt.low)))==23800
d=load("D_Conventional_外部逐患者估计.csv").set_index("pid")
for arm,col,hits in [('pos','high',True),('neg','low',False)]:
 z=m.loc[mt[col]]
 assert (z.pos==hits).all() and np.array_equal(mt.pid,z.pid) and not z.state.str.contains("MAIT|NK-like").any()
 ix=z.state.isin(["CD8T_terminal_Tex_LAYN","CD8T_Tex_CXCL13"])
 frac=100*ix.groupby(z.pid).mean().loc[d.index]
 assert np.allclose(frac,d['Tex_'+arm])
assert np.allclose(d.Tex,d.Tex_pos-d.Tex_neg) and np.allclose(d.Tex,d.CXCL13+d.terminal)
sts=load("D_全部预设外部状态及覆盖检验.csv").query("population=='All' and arm=='Conventional'").set_index('score')
for k in ['PDhigh','Tex','terminal','CXCL13','CR','RA']:test('D_'+k,d[k],sts.loc[k,'p'])
tri=load("E_深度匹配三元组_detected.csv.gz")
assert len(tri)==929 and tri.pid.nunique()==20 and len(set(tri.CXCL13)|set(tri.LAYN)|set(tri.Tem))==2787
for nm,expected in [('Tem','CD8T_Tem_'),('CXCL13','CD8T_Tex_CXCL13'),('LAYN','CD8T_terminal_Tex_LAYN')]:
 z=m.loc[tri[nm]]
 assert (z.state.str.startswith(expected)&z.pos).all() and np.array_equal(z.pid,tri.pid)
u=tri[['u1','u2','u3']];assert (u.max(axis=1)/u.min(axis=1)).max()<=1.10000001
e=load("E_三亚群逐患者转录读数.csv").query("status=='detected'").pivot(index='pid',columns='tier',values='CR')
e0=load("E_三亚群配对及Friedman检验.csv").query("status=='detected' and score=='CR'").set_index('contrast')
for x,y in [('LAYN','CXCL13'),('CXCL13','Tem'),('LAYN','Tem')]:test("E_"+x+'-'+y,e[x]-e[y],e0.loc[x+'-'+y,'p'])
f=friedmanchisquare(e.Tem,e.CXCL13,e.LAYN)
assert np.isclose(f.pvalue,e0.overall.iloc[0])
for k in ['CR','RA','PDhigh','PDnoncycling']:
 df=load('CD_全部独立特征与方向.csv')
 assert not set(df.gene)&{'ITGB1','PDCD1','LAG3','TIGIT','HAVCR2','GZMB','CXCL13','TOX'}
 assert not set(df.gene[df.program=='PDhigh'])&set(df.gene[df.program.isin(['CR','RA'])])
Path("checks/患者原始数据与方向复核.tsv").write_text("Panel\tn\tpositive\tmedian\tP\n"+"\n".join(logs),encoding="utf-8")
print("\n".join(logs));print("Matched cells and statistics verified",f)
