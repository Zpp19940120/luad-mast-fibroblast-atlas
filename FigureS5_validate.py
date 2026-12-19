from pathlib import Path
import numpy as np,pandas as pd,itertools,os
from scipy.spatial import cKDTree
from scipy.stats import rankdata
import fitz
root=Path('tables')
w=pd.read_csv(root/'00_来自S4的固定投影权重.csv')
q=pd.read_csv(root/'A_成纤维细胞基质计数.csv.gz').set_index('fid')
a=pd.read_csv(root/'A_同患者同分区深度匹配.csv')
assert len(a)==2725 and len(set(a.yes)|set(a.no))==len(a)*2
u=q.loc[a.yes];v=q.loc[a.no]
assert np.all((u.pid.values==v.pid.values)&(u.area.values==v.area.values))
assert (u.ADAM12>0).all() and (v.ADAM12==0).all() and np.max(abs(np.log(u.umi.values/v.umi.values)))<=np.log(1.1)+1e-8
both=pd.concat([u.assign(arm='Detected'),v.assign(arm='Undetected')])
count=both.groupby(['pid','arm'])[w.gene.tolist()+['umi']].sum()
expr=np.log2(count[w.gene].divide(count.umi,axis=0)*1e6+1)
proj=(expr-expr.mean()).divide(expr.std(),axis=1)@w.weight.values
ar=pd.read_csv(root/'A_患者基质评分及VCAN.csv').set_index(['pid','arm'])
assert np.max(abs(proj-ar.ECM))<1e-7
fb=pd.read_csv(root/'B_成纤维细胞空间坐标.csv.gz')
t=pd.read_csv(root/'BC_逐细胞位置表型及克隆编号.csv.gz')
for id,df in t.groupby('pid'):
    fi=fb[fb.pid==id]
    for sub,name in [(fi[fi.ADAM12>0],"dist"),(fi,"distFib")]:
        ds=cKDTree(sub[['x','y']].values).query(df[['x','y']].values)[0]
        assert np.max(abs(ds-df[name].values))<1e-7
x=t[t.isShared].copy()
assert (len(x),x.groupby(['pid','clone']).ngroups,x.pid.nunique())==(638,49,7)
assert all(x.groupby(['pid','clone']).area.nunique()==2)
summary=pd.read_csv(root/'ABC_患者级配对检验.csv')
deltas=[proj.unstack().Detected-proj.unstack().Undetected,ar.VCANlog.unstack().Detected-ar.VCANlog.unstack().Undetected]
for var,matched in [('dist',0),('dist',1),('tex',1),('distFib',0),('distFib',1)]:
    if matched:
        m=x.groupby(['pid','clone','area'])[var]
        z=(m.mean()*100 if var=='tex' else m.median()).unstack().groupby(level=0).mean()
    else:z=t.groupby(['pid','area'])[var].median().unstack().dropna()
    deltas.append(z.Tumor-z.Stroma)
for j,d in enumerate(deltas):
    y=d.values
    tr=rankdata(np.abs(y))
    vals=np.array(list(itertools.product([-1,1],repeat=len(y))))@tr
    pv=(np.abs(vals)>=abs(np.sign(y)@tr)-1e-10).mean()
    assert abs(pv-summary.iloc[j].p)<1e-9 and abs(np.median(y)-summary.iloc[j].paired)<1e-7
    print(j,len(y),round(np.median(y),5),pv)
roi=pd.read_csv(root/'BC_空间视野与克隆.csv')
c=pd.read_csv(root/'C_局部细胞与坐标.csv')
s=c[c.display.isin(['Stroma','Tumor'])]
assert len(s)==6 and s.clone.nunique()==1 and (s.display.value_counts()==3).all()
doc=fitz.open('plots/FigureS5.pdf')
page=doc[0]
spans=[s for b in page.get_text('dict')['blocks'] if b['type']==0 for l in b['lines'] for s in l['spans']]
assert all(s['color']==0 and 'Bold' not in s['font'] and 'Arial' in s['font'] for s in spans)
assert ''.join(s['text'] for s in spans if abs(s['size']-18)<.01)=='ABC'
from PIL import Image
for layer in ['B','C']:
    im=Image.open('计算/'+layer+'_空间多边形.png')
    assert im.width*8==im.height*11
rr=sorted([z['rect'] for z in page.get_drawings() if z['type']=='s' and z['rect'].width>150 and z['rect'].height>120],key=lambda x:x[1])
bb=[z['rect'] for z in page.get_drawings() if z['type']=='s' and 95<z['rect'].width<110 and 70<z['rect'].height<80][0]
assert abs((bb[0]-rr[0][0])/rr[0].width-.25)<.0001 and abs((bb[1]-rr[0][1])/rr[0].height-.375)<.0001
assert abs(bb.width/rr[0].width-.5)<.0001 and abs(bb.height/rr[0].height-.5)<.0001
px=page.get_pixmap(matrix=fitz.Matrix(6,6))
arr=np.frombuffer(px.samples,dtype=np.uint8).reshape(px.height,px.width,3)
for v in s.itertuples():
    px0=int((rr[1].x0+rr[1].width*(.5+(v.x-roi.cx[1])/roi.width[1]))*6)
    py0=int((rr[1].y0+rr[1].height*(.5+(v.y-roi.cy[1])/roi.height[1]))*6)
    col=np.array([15,139,136] if v.display=="Stroma" else [82,64,121])
    assert np.min(np.linalg.norm(arr[py0-6:py0+7,px0-6:px0+7].astype(float)-col,axis=2))<12
assert len(rr)==2
for i,b in enumerate(rr):
    wi=b[2]-b[0];hi=b[3]-b[1]
    assert abs(wi/hi-11/8)<0.0001
    bar=100 if i==0 else 50
    mark=[d['rect'].width for d in page.get_drawings() if d['width'] and d['width']>1.9 and d['rect'].height<.1 and abs(d['rect'].width/wi*roi.width[i]-bar)<.25]
    assert len(mark)>0
    print("scale",i,mark[0]/wi*roi.width[i])
print("Verified")
