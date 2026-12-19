import os
"""GSE328481 的逐患者原始空间矩阵，作者组织分区、CD8 标注和 TCR αβ 分组。"""
from pathlib import Path
import numpy as np, pandas as pd, h5py, gc, re, os
from scipy.sparse import csr_matrix
root=Path(os.getenv("S5_PROJECT","../../.."))
data=Path(os.getenv("S5_STEREO",os.path.join(os.environ["LUAD_ROOT"],"inputs/geo/GSE328481")))
for folder in ['计算','tables','checks','预览']:Path(folder).mkdir(parents=True,exist_ok=True)
weight=pd.read_csv(root/"results/FigureS4/tables/CD_全量人鼠同源基因及固定权重.csv")
weight=weight[weight['included'].astype(str).str.upper()=='TRUE'].copy()
assert len(weight)==170 and abs(weight.weight.abs().sum()-1)<1e-7
weight[['gene','weight']].to_csv("tables/00_来自S4的固定投影权重.csv",index=False)
genes0=weight.gene.tolist()+['VCAN','ADAM12','COL11A1','CD8A','CD8B','CD3D','CD3E','TRAC','CD247','PDCD1','HAVCR2','TIGIT','LAG3','CTLA4','CXCL13','TCF7','TOX','GZMB','ITGB1','COL1A1']
genes=list(dict.fromkeys(genes0))
files=sorted(data.glob('GSM*_*.h5ad'))
assert len(files)==11
inv=[];coverage=[]
for k,f in enumerate(files,1):
    with h5py.File(f,'r') as h:
        assert f.name.startswith('GSM'+str(9684205+k))
        pid='LUAD_P'+str(k)
        um=float(np.array(h['uns/resolution']).squeeze())/1000.
        xy=h['obsm/spatial'][:].astype(float)
        assert um==0.5 and np.array_equal(xy[:,0],h['obs/x'][:]) and np.array_equal(xy[:,1],h['obs/y'][:])
        n=len(xy)
        c=pd.DataFrame(dict(pid=pid,cell=np.arange(1,n+1),x=xy[:,0]*um,y=xy[:,1]*um))
        for key,name in [('anno','anno'),('anno2','state'),('bin50 structural annotation','area'),('TRAcdr3aa','tra'),('TRBcdr3aa','trb')]:
            o=h['obs/'+key]
            assert o['codes'][:].min()>=-1
            c[name]=np.append(o['categories'].asstr()[:],'')[o['codes'][:]]
        fib=c.anno.eq("fibroblast");cd=c.state.str.startswith("CD8_")
        cancer=c.anno.eq("cancer_cell")
        c["lineage"]=np.select([fib,cd,cancer],['Fib','CD8','Cancer'],default='Other')
        ok=cd & c.tra.str.fullmatch("C[ACDEFGHIKLMNPQRSTVWY]{6,30}[FW]") & c.trb.str.fullmatch("C[ACDEFGHIKLMNPQRSTVWY]{6,30}[FW]")
        c["clone"]=0
        c.loc[ok,'clone']=pd.factorize(c.loc[ok,'tra']+'|'+c.loc[ok,'trb'],sort=True)[0]+1
        c.drop(columns=['tra','trb'],inplace=True)
        v=h['var'][h['var'].attrs['_index']].asstr()[:]
        g=h['X'];assert g.attrs['encoding-type']=='csr_matrix'
        X=csr_matrix((g['data'][:],g['indices'][:],g['indptr'][:]),shape=tuple(g.attrs['shape']))
        assert X.shape==(n,len(v)) and X.data.min()>=0 and (X.data==np.floor(X.data)).all()
        c['umi']=np.ravel(X.sum(1)).astype('int64')
        idx={s:np.flatnonzero(v==s) for s in genes}
        has=[s for s,j in idx.items() if len(j)>0]
        assert 'ADAM12' in has and 'VCAN' in has
        for s in genes:coverage.append([pid,s,len(idx[s])])
        y=X[:,np.concatenate([idx[s] for s in has])].tocsc()
        loc=0;vals={}
        for s in has:
            cols=len(idx[s]);vals[s]=np.ravel(y[:,loc:loc+cols].sum(axis=1)).astype(np.int32)
            loc+=cols
        sel=pd.DataFrame(vals)
        c['ADAM12']=sel.ADAM12
        c['VCAN']=sel.VCAN
        for lin,ii in [('Fib',fib),('CD8',cd)]:
            add=[s for s in has if s not in c and (s in weight.gene.to_list() if lin=='Fib' else s in genes0[170:])]
            if lin=='Fib' and 'COL11A1' in has:add+=['COL11A1']
            meta=pd.concat([c.loc[ii],sel.loc[ii,add]],axis=1)
            meta.to_csv('计算/'+pid+'_'+lin+'.csv.gz',index=False,compression='gzip')
        c.to_csv('计算/'+pid+'_all.csv.gz',index=False,compression='gzip')
        p=c[ok & c.area.isin(['Tumor','Stroma'])]
        narea=p.groupby('clone').area.nunique()
        pooled=p[p['clone'].isin(narea[narea==2].index)]
        result=[pid,f.name,n,int(fib.sum()),int((fib & (c.ADAM12>0)).sum()),int(cd.sum()),int(ok.sum()),int(pooled['clone'].nunique()),len(pooled),sum(s in has for s in genes0[:170]),int(sel.CD8A.sum()),int(sel.COL1A1.sum())]
        inv.append(result);print(result,flush=True)
        del X,y,c,sel,vals,meta
    gc.collect()
tbl=pd.DataFrame(inv,columns=['pid','file','cells','fib','fib_ADAM12','CD8','paired_CD8','shared_clones','shared_cells','nECM','CD8A','COL1A1'])
tbl.to_csv("tables/00_原始细胞清点.csv",index=False)
pd.DataFrame(coverage,columns=['pid','gene','features']).to_csv('tables/00_逐例基因覆盖.csv',index=False)
print(tbl.sum(numeric_only=True))
assert tbl.cells.sum()==1098740 and tbl.CD8A.sum()==11175 and tbl.COL1A1.sum()==352257
