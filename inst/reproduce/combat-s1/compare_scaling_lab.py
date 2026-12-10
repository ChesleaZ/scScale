from pathlib import Path
import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse,linalg
R=Path('/n/holylabs/rongma_lab/Lab/scaling_law')
W=R/'jingyuan/scscale_model_comparison_20261209';A=W/'inputs';A.mkdir(parents=True,exist_ok=True)
S=R/'jingyuan/combat_single_donor_mp_20261027/n4000'
a=ad.read_h5ad(R/'data/COMBAT_CITESeq/COMBAT-CITESeq-DATA.h5ad',backed='r')
cells=pd.read_csv(S/'analysis/cells.csv.gz',index_col=0).index.astype(str)
inds=pd.Index(a.obs_names.astype(str)).get_indexer(cells);assert len(inds)==4000 and np.all(inds>=0)
order=np.argsort(inds);raw=sparse.csr_matrix(a.layers['raw'][inds[order],:])[np.argsort(order)].tocsr();var=a.var.copy();a.file.close()
mask=var.feature_types.astype(str).eq('Gene Expression').to_numpy();rna=raw[:,mask].astype(np.int32)
yraw=raw[:,var.feature_types.astype(str).eq('Antibody Capture').to_numpy()].astype(np.int32)
genes=var.index.to_numpy()[mask];idx=pd.Index(genes).get_indexer(pd.read_csv(S/'analysis/genes.csv').gene);assert np.all(idx>=0)
def scaled(c,features=None):
 t=np.asarray(c.sum(1)).ravel();z=c.astype(float).multiply(np.divide(1e4,t,out=np.zeros(len(t)),where=t>0)[:,None]).tocsr();z.data=np.log1p(z.data)
 if features is not None:z=z[:,features]
 x=z.toarray();x-=x.mean(0);sd=x.std(0,ddof=1);sd[sd<1e-12]=1
 return x/sd

def basis(x):
 n,p=x.shape
 if p<n:
  v,u=linalg.eigh(x.T@x/n,subset_by_index=[p-10,p-1],check_finite=False)
  z=x@u[:,::-1]/np.sqrt(n*v[::-1])[None,:]
 else:
  v,z=linalg.eigh(x@x.T/n,subset_by_index=[n-10,n-1],check_finite=False);z=z[:,::-1]
 return z

def mi(zx,zy):
 sx=linalg.svdvals(zx.T@zy);return -.5*np.log1p(-np.clip(sx*sx,0,1-1e-12)).sum()
xf=scaled(rna,idx);yf=scaled(yraw)
# Match signs and component identities to the original fixed-reference calibration.
ref=np.load(S/'analysis/reference.npz');zx=xf@ref['directions']/np.sqrt(4000*ref['eigenvalues'][:10])[None,:]
zy=basis(yf);P=zx.T@zy
pd.DataFrame(P).to_csv(A/'overlap.csv',index=False)
rows=[]
rates=[.1,.2,.35,.5,.7,.85,1.]
for rate in rates:
 for rep in ([1] if rate==1 else [1,2,3]):
  seed=20261027+round(rate*1000)*10+rep
  c=rna.copy()
  if rate<1:
   c.data=np.random.default_rng(seed).binomial(c.data,rate).astype(np.int32);c.eliminate_zeros()
  x=scaled(c,idx);U=float(np.median(np.asarray(c.sum(1)).ravel()))
  rows.append(dict(axis='umi',n=4000,U=U,rho=rate,replicate=rep,seed=seed,I_empirical=mi(basis(x),zy)))
  print(rows[-1],flush=True)
for n in [250,500,1000,2000,3000,4000]:
 for rep in ([1] if n==4000 else [1,2,3]):
  seed=20261209+n*10+rep
  ii=np.arange(4000) if n==4000 else np.sort(np.random.default_rng(seed).choice(4000,n,replace=False))
  x=scaled(rna[ii],idx);y=scaled(yraw[ii]);U=float(np.median(np.asarray(rna[ii].sum(1)).ravel()))
  rows.append(dict(axis='cell',n=n,U=U,rho=1.,replicate=rep,seed=seed,I_empirical=mi(basis(x),basis(y))))
  print(rows[-1],flush=True)
pd.DataFrame(rows).to_csv(A/'observations.csv',index=False)
assert abs(rows[-1]['I_empirical']-mi(zx,zy))<1e-9
