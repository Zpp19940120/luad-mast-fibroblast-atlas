import os
from pathlib import Path
import numpy as np, pandas as pd, h5py, os
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.collections import PolyCollection
data=Path(os.getenv("S5_STEREO",os.path.join(os.environ["LUAD_ROOT"],"inputs/geo/GSE328481")))
roi=pd.read_csv('tables/BC_空间视野与克隆.csv')
inv=pd.read_csv('tables/00_原始细胞清点.csv').set_index('pid')
colors={'Other':'#E0E5EA','Cancer':'#F7DEA6','ADAM12':'#AA3844','Stroma':'#0F8B88','Tumor':'#524079'}
for row in roi.itertuples():
    file=inv.at[row.pid,'file']
    meta=pd.read_csv('计算/'+row.pid+'_all.csv.gz')
    with h5py.File(data/file,'r') as h:
        scale=float(np.array(h['uns/resolution']).squeeze())/1000
        offset=h['obsm/cell_border'][:]
        xy=h['obsm/spatial'][:]*scale
        assert np.all(xy==meta[['x','y']].values) and scale==0.5
    mask=offset[:,:,0]<32767
    assert np.array_equal(mask,offset[:,:,1]<32767)
    xmin,xmax=row.cx-row.width/2,row.cx+row.width/2
    ymin,ymax=row.cy-row.height/2,row.cy+row.height/2
    in_roi=np.ones(len(meta),bool)
    for dim,lo,hi in [(0,xmin,xmax),(1,ymin,ymax)]:
        temp=xy[:,dim,None]+offset[:,:,dim]*scale
        high=np.max(np.where(mask,temp,-np.inf),axis=1);low=np.min(np.where(mask,temp,np.inf),axis=1)
        in_roi &= (high>=lo)&(low<=hi)
    idx=np.flatnonzero(in_roi)
    cats=np.full(len(meta),'Other',dtype=object)
    cats[meta.lineage=='Cancer']='Cancer'
    cats[(meta.lineage=='Fib')&(meta.ADAM12>0)]='ADAM12'
    for area in ['Stroma','Tumor']:
        ok=(meta.lineage=='CD8')&(meta.area==area)
        if row.tag=='C':ok&=(meta.clone==row.clone)
        cats[ok]=area
    meta['display']=cats
    meta['centroid_inside']=meta.x.between(xmin,xmax)&meta.y.between(ymin,ymax)
    meta.loc[idx].to_csv('tables/'+row.tag+'_局部细胞与坐标.csv',index=False)
    fig=plt.figure(figsize=(2200/660,1600/660),dpi=660,facecolor='white')
    ax=fig.add_axes([0,0,1,1])
    ax.set_xlim(xmin,xmax);ax.set_ylim(ymax,ymin);ax.set_aspect('equal');ax.set_axis_off()
    for k,col in colors.items():
        sel=idx[cats[idx]==k]
        if not len(sel):continue
        polys=[xy[j]+offset[j,mask[j]]*scale for j in sel]
        color='white' if k in ['Other','Cancer'] else '#000000'
        ax.add_collection(PolyCollection(polys,facecolors=col,edgecolors=color,linewidths=0.105 if color=='white' else .32,closed=True))
    fig.savefig('计算/'+row.tag+'_空间多边形.png',dpi=660,bbox_inches=None,pad_inches=0)
    plt.close(fig)
    print(row.tag,meta.loc[in_roi & meta.centroid_inside,'display'].value_counts().to_dict())
pd.DataFrame(list(colors.items()),columns=['label','color']).to_csv('tables/BC_空间图颜色.csv',index=False)
