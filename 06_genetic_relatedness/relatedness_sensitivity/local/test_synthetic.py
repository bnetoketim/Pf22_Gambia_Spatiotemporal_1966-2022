"""Deterministic unit checks for direct edge screening, PCA projection and matched-support FST."""
import numpy as np,pandas as pd,tempfile
from pathlib import Path
from refit_structure import pca,cancor,verify_assign,pair_fst,fst_compare,fmtfig,fst_delta_plot
from select_representatives import greedy,SCENARIOS
# A-B-C chain; A and C must not be automatically collapsed.
m=pd.DataFrame({'sample_id':['A','B','C','D'],'cell':['early','early','early','late'],'pruned_pure_callability':[1.,.99,.98,.97]})
e={('A','B'):(0,100,0,100),('B','C'):(1,100,1,100),('C','D'):(0,100,0,100)}
k,r=greedy(m,e,True,False);assert k=={'A','C','D'} and r=={'B':'A'}
k,r=greedy(m,e,False,False);assert k=={'A','C'} and r=={'B':'A','D':'C'}
# Known opposing fixed genotypes; FST=1, no missing imputation in FST.
x=np.array([[0,0],[0,0],[1,1],[1,1]],float);meta=pd.DataFrame({'group':pd.Categorical(['a','a','b','b'])});f=fst_compare(x,meta,np.ones(4,bool),'test');assert np.isclose(f.fst_full_common.iloc[0],1) and np.isclose(f.delta_fst.iloc[0],0)
# Exact PCA training projection matches eigensystem; compared against independent SVD.
rng=np.random.default_rng(123);x=rng.integers(0,2,size=(48,80)).astype('float32');x[1]=x[0];x[2,0]=np.nan;keep=np.ones(48,bool);s,v,valid=pca(x,keep);p=np.nanmean(x,axis=0);z=(x-p)/np.sqrt(p*(1-p));z[np.isnan(z)]=0;u,d,_=np.linalg.svd(z,full_matrices=False);assert min(cancor(s[:,:2],u[:,:2]))>.9999;assert np.allclose(v,d[:10]**2/sum(d**2)*100,rtol=1e-5)
# Known direct representative under both marker panels.
meta=pd.DataFrame({'sample_id':[f'S{i}' for i in range(48)],'group':pd.Categorical(['2019']*24+['2022']*24,categories=['2019','2022']),'region':['Western']*24+['Upper River']*24,'year_exact':[2019]*24+[2022]*24,'historical_group':['']*48});prune=np.arange(80)%2==0
assign=pd.DataFrame({'sample_id':meta.sample_id,'retained':[1,0]+[1]*46,'representative':['S0','S0']+list(meta.sample_id[2:]),'unpruned_discordant':0,'unpruned_joint':80,'LD02_discordant':0,'LD02_joint':40});keep=verify_assign(x,prune,meta,assign);assert keep.sum()==47
# Plot smoke test uses synthetic data only, outside the deliverable output tree.
with tempfile.TemporaryDirectory() as d:
    fdir=Path(d);refits={sc:(s,v,keep if sc!='full_panel' else np.ones(48,bool)) for sc in SCENARIOS};fmtfig(meta,s,v,refits,SCENARIOS,fdir,'contemporary');f=fst_compare(x,meta,keep,'within_cell_1pct');fst_delta_plot(f,fdir,['2019','2022']);assert len(list(fdir.glob('*.png')))==2 and len(list(fdir.glob('*.svg')))==2 and len(list(fdir.glob('*.pdf')))==2
print('PASS: direct-match chain, cross-cell retention, exact direct-pair validation, FST=1, PCA versus independent SVD, both plot types and three export formats.')
