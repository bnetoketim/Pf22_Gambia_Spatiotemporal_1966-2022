#!/usr/bin/env python3
"""Refit fixed-panel PCA and conditional Hudson FST on direct IBS sensitivity subsets.
Use actual Stage16 genotype export. No IBD claim, no alteration of original cohort.
"""
import argparse, itertools, json, tarfile, zipfile, shutil, hashlib
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from select_representatives import COHORTS,SCENARIOS,NAVY,BLUE,WINE,GREY,LIGHT,save,run,read
from stage16_reader import read_panel,group_stats

def pca(x,keep,components=10):
    # Fit frequencies and variance scaling in training subset only. Missing values imputed to training mean solely for PCA.
    tr=x[keep]; n=np.isfinite(tr).sum(axis=0); k=np.nansum(tr,axis=0,dtype=np.float64); p=np.divide(k,n,out=np.full(n.size,np.nan),where=n>0)
    valid=(n>=2)&(p>0)&(p<1); assert valid.sum()>=components and keep.sum()>components
    p=p[valid]; z=(x[:,valid].astype(np.float64)-p)/np.sqrt(p*(1-p)); z[np.isnan(z)]=0
    train=z[keep]; gram=train@train.T; vals,u=np.linalg.eigh(gram); idx=np.argsort(vals)[::-1][:components]; lam=vals[idx]; assert lam[-1]>0
    weights=(train.T@u[:,idx])/np.sqrt(lam); score=z@weights
    assert np.allclose(score[keep],u[:,idx]*np.sqrt(lam),atol=1e-5)
    return score,lam/np.trace(gram)*100,valid

def cancor(a,b):
    a=a-a.mean(0);b=b-b.mean(0)
    if min(np.linalg.matrix_rank(a),np.linalg.matrix_rank(b))<a.shape[1]: return np.full(a.shape[1],np.nan)
    q,_=np.linalg.qr(a);r,_=np.linalg.qr(b);return np.linalg.svd(q.T@r,compute_uv=False)

def verify_assign(x,prune,m,assign):
    ids={s:i for i,s in enumerate(m.sample_id)}; assert set(assign.sample_id)==set(ids) and assign.sample_id.is_unique
    keep=m.sample_id.isin(assign.loc[assign.retained==1,'sample_id']).to_numpy(); assert keep.sum()==assign.retained.sum()
    for row in assign[assign.retained==0].itertuples():
        a,b=ids[row.sample_id],ids[row.representative]; assert keep[b]
        for mat,ds,js in [(x, row.unpruned_discordant,row.unpruned_joint),(None,row.LD02_discordant,row.LD02_joint)]:
            g,h=(x[a],x[b]) if mat is not None else (x[a,prune],x[b,prune]); joint=np.isfinite(g)&np.isfinite(h); assert joint.sum()==int(js) and np.sum(g[joint]!=h[joint])==int(ds)
    return keep

def fmtfig(m,all_score,all_var,refits,scens,figdir,c):
    region_order=['Western','North Bank','Lower River','Central River','Upper River']; rcol=dict(zip(region_order,[NAVY,WINE,BLUE,GREY,LIGHT]))
    # Keep periods identifiable using colour and labels; never imply comparable axes across independent fits.
    fig,axes=plt.subplots(2,2,figsize=(12,9)); axes=axes.flat
    for ax,(s,(scores,var,keep)) in zip(axes,refits.items()):
        if c=='all_years':
            groups=np.where(m.year_exact<=2008,m.historical_group,'2014–2022'); order=['1966–1971 WCR','1984–1990 NBR','2001–2008 WCR','2014–2022']; pal=dict(zip(order,[WINE,NAVY,BLUE,LIGHT]))
        else: groups=m.region.to_numpy();order=region_order;pal=rcol
        # Plot training subset only, with separate projection table for all original retained isolates.
        for g in order[::-1]:
            mask=(groups==g)&keep
            if mask.any(): ax.scatter(scores[mask,0],scores[mask,1],s=13,c=pal[g],alpha=.75,linewidths=0,label=g)
        ax.set(title={'full_panel':'Full DP5','within_cell_exact':'Exact-match screen within cells','within_cell_1pct':'≤1% screen within cells','global_1pct':'Global ≤1% screen'}[s]+f' (n={keep.sum():,})',xlabel=f'PC1 ({var[0]:.2f}%)',ylabel=f'PC2 ({var[1]:.2f}%)')
    # axes.flat cannot be indexed after iteration; use original figure axes.
    handles,labels=fig.axes[0].get_legend_handles_labels();fig.legend(handles[::-1],labels[::-1],loc='lower center',ncol=min(5,len(labels)),frameon=False);fig.suptitle(c.replace('_',' ')+' | independently fitted PCA sensitivity',fontsize=14,y=.995);fig.tight_layout(rect=[0,.05,1,.97]);save(fig,figdir,'01_refit_PCA')

def fst_delta_plot(table,figdir,labels):
    a=table[table.scenario=='within_cell_1pct']; z=np.full((len(labels),len(labels)),np.nan); lookup={g:i for i,g in enumerate(labels)}
    for r in a.itertuples():
        i,j=lookup[r.group_1],lookup[r.group_2];z[i,j]=z[j,i]=r.delta_fst
    if not np.isfinite(z).any():return
    lim=max(.005,np.nanmax(np.abs(z)));fig,ax=plt.subplots(figsize=(max(7,.7*len(labels)),max(5,.6*len(labels))));cmap=LinearSegmentedColormap.from_list('stage16',[BLUE,'#FFFFFF',WINE]);im=ax.imshow(z,vmin=-lim,vmax=lim,cmap=cmap);ax.set_xticks(range(len(labels)),labels,rotation=55,ha='right');ax.set_yticks(range(len(labels)),labels)
    for i,j in itertools.product(range(len(labels)),repeat=2):
        if np.isfinite(z[i,j]):ax.text(j,i,f'{z[i,j]:+.3f}',ha='center',va='center',fontsize=7,color='white' if abs(z[i,j])>.65*lim else '#222222')
    ax.set_title('Change in conditional Hudson $F_{ST}$\nWithin-cell representative subset minus full DP5');fig.colorbar(im,ax=ax,label='Difference in $F_{ST}$');save(fig,figdir,'02_fst_sensitivity')

def pair_fst(x,a,b):
    def f(mask):
        d=x[mask]; n=np.isfinite(d).sum(0); k=np.nansum(d,axis=0,dtype=np.float64);p=np.divide(k,n,out=np.full(len(n),np.nan),where=n>0);h=np.divide(2*p*(1-p)*n,n-1,out=np.full(len(n),np.nan),where=n>=2);return n,p,h
    n,p,h=f(a);m,q,j=f(b);d=p*(1-q)+q*(1-p);u=d-(h+j)/2;valid=(n>=2)&(m>=2)&np.isfinite(u)&np.isfinite(d);return valid,u,d

def fst_compare(x,m,keep,scenario):
    labels=list(m.group.cat.categories) if isinstance(m.group.dtype,pd.CategoricalDtype) else list(dict.fromkeys(m.group));rows=[]
    for g,h in itertools.combinations(labels,2):
        ga=(m.group==g).to_numpy();gb=(m.group==h).to_numpy();v,u,d=pair_fst(x,ga,gb);w,a,b=pair_fst(x,ga&keep,gb&keep);shared=v&w
        ds=d[shared].sum();bs=b[shared].sum();base=u[shared].sum()/ds if ds>0 else np.nan;new=a[shared].sum()/bs if bs>0 else np.nan
        rows.append(dict(group_1=g,group_2=h,scenario=scenario,n_group1_full=int(ga.sum()),n_group2_full=int(gb.sum()),n_group1_retained=int((ga&keep).sum()),n_group2_retained=int((gb&keep).sum()),n_common_evaluable_sites=int(shared.sum()),n_common_sites_full_den_positive=int((shared&(d>0)).sum()),n_common_sites_subset_den_positive=int((shared&(b>0)).sum()),fst_full_common=base,fst_subset_common=new,delta_fst=new-base))
    return pd.DataFrame(rows)

def main():
    p=argparse.ArgumentParser();p.add_argument('genotype_export',type=Path);p.add_argument('stage16_review',type=Path);p.add_argument('--out',type=Path,required=True);a=p.parse_args();out=a.out.resolve();out.mkdir(exist_ok=False,parents=True)
    run(a.stage16_review,out/'representatives'); ass=pd.read_csv(out/'representatives/representative_assignments.tsv',sep='\t',dtype={'sample_id':str,'representative':str,'group':str,'cell':str},keep_default_na=False); results=[]
    with tarfile.open(a.genotype_export,'r:gz') as t, zipfile.ZipFile(a.stage16_review) as z:
        s=json.load(t.extractfile('STAGE16_EXPORT_STATUS.json'));assert s['status']=='COMPLETED_VALIDATED_EXPORT';stat=json.load(t.extractfile('STAGE15_STATUS.json'));assert stat['mode']=='DP5' and stat['n_computed']==4
        expected={r['cohort']:r for r in stat['cohorts']}
        for c in COHORTS:
            print('Refitting',c,flush=True);x,vars,m,prune=read_panel(t,c,expected[c]);old=read(z,c+'/sample_metadata_and_PCs.tsv').set_index('sample_id').loc[m.sample_id];assert np.allclose(m[['PC1','PC2']].to_numpy(),old[['PC1','PC2']].to_numpy()); assert np.array_equal(m.region.to_numpy(),old.region.to_numpy());assert np.array_equal(m.year_exact.to_numpy(),old.year_exact.to_numpy());assert np.array_equal(m.group.astype(str).to_numpy(),old.group.astype(str).to_numpy()); d=out/c;d.mkdir();figdir=d/'figures';figdir.mkdir();refits={};fst=[]
            for scenario in SCENARIOS:
                a1=ass[(ass.cohort==c)&(ass.scenario==scenario)];keep=verify_assign(x,prune,m,a1); scores,var,valid=pca(x[:,prune],keep);refits[scenario]=(scores,var,keep)
                if scenario=='full_panel': base=scores; cc=cancor(m[['PC1','PC2']].to_numpy(),base[:,:2]); assert cc.min()>.98, ('Stage15 leading subspace reproduction failed',c,cc)
                ccor=cancor(base[keep,:2],scores[keep,:2]);z1=m.copy();z1['training_retained']=keep.astype(int);z1=z1.drop(columns=[v for v in z1 if v.startswith('PC')]);
                for i in range(scores.shape[1]):z1[f'PC{i+1}']=scores[:,i]
                z1.to_csv(d/f'{scenario}_scores_all_projected.tsv',sep='\t',index=False);pd.DataFrame({'PC':np.arange(1,len(var)+1),'variance_explained_pct':var}).to_csv(d/f'{scenario}_variance.tsv',sep='\t',index=False)
                pd.DataFrame({'site':vars[prune],'polymorphic_training':valid.astype(int)}).to_csv(d/f'{scenario}_marker_status.tsv',sep='\t',index=False)
                # Independent refit, descriptive agreement; no claim of ancestry or IBD.
                results.append(dict(cohort=c,scenario=scenario,n_train=int(keep.sum()),n_markers=int(valid.sum()),pc1_pct=var[0],pc2_pct=var[1],baseline_subspace_c1=ccor[0],baseline_subspace_c2=ccor[1],stage15_full_c1=cc[0],stage15_full_c2=cc[1]))
                if scenario!='full_panel':fst.append(fst_compare(x,m,keep,scenario))
                else:
                    # Recompute baseline estimator and audit stage16 output against same panel.
                    _,f0=group_stats(x,vars,m,d,'full_panel'); ref=read(z,c+'/shared_unpruned_pairwise_fst.tsv'); j=f0.merge(ref,on=['group_1','group_2'],suffixes=('_new','_old'),validate='one_to_one');assert len(j)==len(f0)==len(ref) and np.allclose(j.hudson_fst_new,j.hudson_fst_old,atol=1e-7,equal_nan=True)
            fs=pd.concat(fst,ignore_index=True);fs.to_csv(d/'fst_sensitivity_common_support.tsv',sep='\t',index=False);fmtfig(m,base,refits['full_panel'][1],refits,SCENARIOS,figdir,c);fst_delta_plot(fs,figdir,list(m.group.cat.categories))
    pd.DataFrame(results).to_csv(out/'pca_refit_summary.tsv',sep='\t',index=False);(out/'STAGE17_STRUCTURE_STATUS.json').write_text(json.dumps(dict(status='COMPLETED_EXPLORATORY_RELATEDNESS_SENSITIVITY',source_unharmonized=True,source_batch_unresolved=True,genotype_export_sha256=hashlib.sha256(a.genotype_export.read_bytes()).hexdigest(),notes='The fixed shared SNP panels remain ascertained; direct dual-panel IBS screening is not IBD. All original results retained. FST comparisons on common evaluable sites per pair; no significance tests.'),indent=2));shutil.make_archive(str(out)+'_share','zip',root_dir=out);print('COMPLETE',str(out)+'_share.zip',flush=True)
if __name__=='__main__':main()
