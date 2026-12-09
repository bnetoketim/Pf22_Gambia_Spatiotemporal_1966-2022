#!/usr/bin/env python3
"""Conditional shared-SNP panel analysis. Pure haploid-coded genotypes; no IBD or per-base diversity inference."""
import argparse, csv, gzip, io, json, re, tarfile, itertools, math, sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
COHORTS=('all_years','2019_five_regions','2019_2022_matched','contemporary')
NAVY='#183B65'; BLUE='#6FA6CF'; WINE='#87354C'; GREY='#606B78'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'figure.facecolor':'white','axes.facecolor':'white','pdf.fonttype':42,'svg.fonttype':'none'})
def save(fig,out,name):
    for ext in ('png','pdf','svg'): fig.savefig(out/f'{name}.{ext}',dpi=400,bbox_inches='tight',facecolor='white')
    plt.close(fig)
def read_tsv(t,path): return pd.read_csv(t.extractfile(path),sep='\t',dtype={'sample_id':str,'group':str})
def read_text(t,path): return t.extractfile(path).read().decode()
def ids_from_text(t,path): return read_text(t,path).split()
def read_panel(t,c,expected):
    with gzip.GzipFile(fileobj=t.extractfile(c+'/shared.raw.gz')) as gz:
        df=pd.read_csv(gz,sep=r'\s+',dtype={'IID':str,'FID':str},low_memory=False)
    assert list(df.columns[:6])==['FID','IID','PAT','MAT','SEX','PHENOTYPE']
    ids=df.IID.to_numpy(); assert len(set(ids))==len(ids)==expected['n_retained']
    vars=[v.rsplit('_',1)[0] for v in df.columns[6:]]; assert len(set(vars))==len(vars)==expected['n_shared_sites']; assert set(vars)==set(ids_from_text(t,c+'/shared_sites.txt'))
    alleles=[v.rsplit('_',1)[1] for v in df.columns[6:]]
    x=df.iloc[:,6:].to_numpy(dtype=np.float32).copy(); assert np.isin(x[~np.isnan(x)],[0,2]).all()
    for j,(v,a) in enumerate(zip(vars,alleles)):
        ref,alt=v.split(':')[-2:]; assert a in (ref,alt)
        if a==ref: x[:,j]=2-x[:,j]
    x/=2 # one haploid observation per unambiguous genotype
    pcs=read_tsv(t,c+'/sample_PCs.tsv').set_index('sample_id'); assert pcs.index.is_unique and set(pcs.index)==set(ids)
    m=pcs.loc[ids].reset_index(); r=read_tsv(t,c+'/sample_retention.tsv'); assert r.sample_id.is_unique
    retained=r.loc[r.retained_at_last_screen==1].set_index('sample_id'); assert set(retained.index)==set(ids)
    m['group']=retained.loc[ids,'group'].to_numpy();
    order=list(expected.get('groups_retained',{}))
    if order:
        assert set(order)==set(m.group) and m.group.value_counts().to_dict()==expected['groups_retained']
        m['group']=pd.Categorical(m.group,categories=order,ordered=True)
    prune=set(ids_from_text(t,c+'/prune.prune.in')); assert len(prune)==expected['primary_pruned_sites'] and prune<=set(vars)
    return x,np.array(vars),m,np.array([v in prune for v in vars])
def pair_data(x):
    """Exact joint calls and mismatch counts via float32 dot products (integers <2^24)."""
    called=np.isfinite(x).astype(np.float32); alt=(x==1).astype(np.float32); ref=(x==0).astype(np.float32)
    joint=called@called.T; cross=alt@ref.T; mismatch=cross+cross.T
    min_joint=math.ceil(.8*x.shape[1]); valid=joint>=min_joint
    dist=np.divide(mismatch,joint,out=np.full_like(joint,np.nan),where=valid)
    np.fill_diagonal(dist,np.nan); return joint,mismatch,dist,min_joint
def nearest_stats(x,m,tag,out):
    joint,mis,dist,min_joint=pair_data(x); n=len(m); i,j=np.triu_indices(n,1); v=dist[i,j]; ok=np.isfinite(v); ids=m.sample_id.to_numpy(); groups=m.group.to_numpy()
    k=np.where(np.isfinite(dist),dist,np.inf).argmin(axis=1); best=dist[np.arange(n),k]; both=np.isfinite(best)
    nearest=pd.DataFrame({'sample_id':ids,'group':groups,'nearest_id':np.where(both,ids[k],''),'nearest_group':np.where(both,groups[k],''),'discordance':best,'joint_sites':np.where(both,joint[np.arange(n),k],np.nan),'n_tied_nearest':np.sum(dist==best[:,None],axis=1)})
    nearest.to_csv(out/f'{tag}_nearest.tsv',sep='\t',index=False)
    # High-identity screen only. Single-linkage components can chain, not proof of clones.
    selected=ok&(v<=.02); ii=i[selected]; jj=j[selected]
    pairs=pd.DataFrame({'sample_1':ids[ii],'sample_2':ids[jj],'group_1':groups[ii],'group_2':groups[jj],'joint_sites':joint[ii,jj].astype(int),'discordant_sites':mis[ii,jj].astype(int),'discordance':dist[ii,jj]}); pairs.to_csv(out/f'{tag}_near_pairs.tsv.gz',sep='\t',index=False,compression='gzip')
    parent=np.arange(n)
    def root(a):
        while parent[a]!=a: parent[a]=parent[parent[a]]; a=parent[a]
        return a
    for a,b in zip(ii[dist[ii,jj]<=.01],jj[dist[ii,jj]<=.01]):
        ra,rb=root(a),root(b); parent[rb]=ra
    roots=[root(a) for a in range(n)]; comps={}
    for a,r in enumerate(roots): comps.setdefault(r,[]).append(a)
    comp_rows=[]
    for members in comps.values():
        # deterministic representative for a possible later sensitivity, not a deletion rule
        order=sorted(members,key=lambda a:(-np.isfinite(x[a]).mean(),ids[a])); rep=order[0]
        sub=dist[np.ix_(members,members)]; finite=sub[np.isfinite(sub)]; maxd=float(finite.max()) if finite.size else None
        for a in members: comp_rows.append({'sample_id':ids[a],'component_id':ids[rep],'component_size':len(members),'representative_candidate':int(a==rep),'max_observed_within_component_discordance':maxd,'group':groups[a]})
    clusters=pd.DataFrame(comp_rows); clusters.to_csv(out/f'{tag}_components_1pct.tsv',sep='\t',index=False)
    # PC diagnostic: use exact recorded Stage 15 scores, not re-fit
    extremes=[]
    for pc in ('PC1','PC2'):
        for a in np.argsort(-np.abs(m[pc].to_numpy()),kind='stable')[:10]:
            extremes.append({'axis':pc,'sample_id':ids[a],'group':groups[a],'score':m[pc].iloc[a],'nearest_id':nearest.nearest_id.iloc[a],'nearest_discordance':best[a],'nearest_joint_sites':nearest.joint_sites.iloc[a],'ties':nearest.n_tied_nearest.iloc[a]})
    pd.DataFrame(extremes).to_csv(out/f'{tag}_PC_extreme_neighbours.tsv',sep='\t',index=False)
    hist,edges=np.histogram(v[ok],bins=np.linspace(0,1,101)); pd.DataFrame({'bin_left':edges[:-1],'bin_right':edges[1:],'pairs':hist}).to_csv(out/f'{tag}_discordance_hist.tsv',sep='\t',index=False)
    summ={'n_samples':n,'n_sites':x.shape[1],'min_joint_sites':min_joint,'n_possible_pairs':len(v),'n_eligible_pairs':int(ok.sum()),'median_discordance':float(np.nanmedian(v)) if ok.any() else None,'near_pairs_0_5pct':int(np.sum(ok&(v<=.005))),'near_pairs_1pct':int(np.sum(ok&(v<=.01))),'near_pairs_2pct':int(selected.sum()),'components_ge2':sum(len(a)>1 for a in comps.values()),'largest_component':max(map(len,comps.values()))}
    return summ,nearest,clusters,dist

def group_stats(x,vars,m,out,tag):
    """Ratio-of-sums Hudson FST from haploid pure calls. Conditional on selected SNPs."""
    labels=list(m.group.cat.categories) if isinstance(m.group.dtype,pd.CategoricalDtype) else list(dict.fromkeys(m.group)); chrom=np.array([v.split(':')[0] for v in vars]); counts={}; diversity=[]; records=[]
    for g in labels:
        a=x[m.group.to_numpy()==g]; n=np.isfinite(a).sum(axis=0); k=np.nansum(a,axis=0); p=np.divide(k,n,out=np.full(len(n),np.nan),where=n>0); valid=n>=2; h=np.divide(2*p*(1-p)*n,n-1,out=np.full(len(n),np.nan),where=valid); counts[g]=(n,p,h)
        diversity.append({'group':g,'n_samples':len(a),'n_sites_evaluable':int(valid.sum()),'mean_pairwise_difference_per_panel_SNP':float(np.nanmean(h)),'n_polymorphic_panel_SNPs':int(((k>0)&(k<n)).sum())})
    for g,h in itertools.combinations(labels,2):
        n,p,ha=counts[g]; qn,q,hb=counts[h]; valid=(n>=2)&(qn>=2)&np.isfinite(ha)&np.isfinite(hb); den=p*(1-q)+q*(1-p); num=den-(ha+hb)/2; valid&=np.isfinite(den)&(den>0)
        d=den[valid].sum(); u=num[valid].sum(); fst=float(u/d) if d>0 else np.nan
        # chromosome deletion sensitivity, not a formal independent-site CI
        loo=[]
        for ch in np.unique(chrom[valid]):
            keep=valid&(chrom!=ch); dd=den[keep].sum()
            if dd>0: loo.append(float(num[keep].sum()/dd))
        records.append({'group_1':g,'group_2':h,'n_informative_sites':int(valid.sum()),'n_chromosomes':len(np.unique(chrom[valid])),'numerator_sum':u,'denominator_sum':d,'hudson_fst':fst,'leave_chromosome_out_min':min(loo) if loo else np.nan,'leave_chromosome_out_max':max(loo) if loo else np.nan})
    a=pd.DataFrame(diversity); b=pd.DataFrame(records); a.to_csv(out/f'{tag}_panel_diversity.tsv',sep='\t',index=False); b.to_csv(out/f'{tag}_pairwise_fst.tsv',sep='\t',index=False); return a,b

def plots(m,nearest,clusters,dist,div,fst,figs,title):
    fig,ax=plt.subplots(figsize=(8,5)); v=dist[np.triu_indices(len(m),1)]; v=v[np.isfinite(v)]; ax.hist(v,bins=60,color=NAVY,edgecolor='white'); ax.axvline(.01,color=WINE,ls='--',lw=1); ax.set(xlabel='Discordant fraction of jointly called LD-pruned SNPs',ylabel='Isolate pairs',title=title+' | pairwise genetic distance'); ax.text(.99,.98,'Joint overlap ≥80% of panel\n1% screen (not an IBD threshold)',transform=ax.transAxes,ha='right',va='top',fontsize=9,color=GREY); save(fig,figs,'01_pairwise_discordance')
    fig,ax=plt.subplots(figsize=(8,6)); sc=ax.scatter(m.PC1,m.PC2,c=nearest.discordance,cmap=LinearSegmentedColormap.from_list('pair',[WINE,BLUE,NAVY]),s=15,alpha=.8,linewidths=0); fig.colorbar(sc,ax=ax,label='Nearest-neighbour discordance'); ax.set(xlabel='PC1 score (Stage 15)',ylabel='PC2 score (Stage 15)',title=title+' | genetic neighbours in PCA space'); save(fig,figs,'02_PCA_nearest_neighbour')
    fig,ax=plt.subplots(figsize=(8,6)); cm=clusters.set_index('sample_id').loc[m.sample_id]; multi=cm.component_size.to_numpy()>1; ax.scatter(m.PC1[~multi],m.PC2[~multi],s=12,c='#B5BDC6',alpha=.65,label='Singleton'); ax.scatter(m.PC1[multi],m.PC2[multi],s=20,c=WINE,alpha=.8,label='High-identity component'); ax.legend(frameon=False); ax.set(xlabel='PC1 score (Stage 15)',ylabel='PC2 score (Stage 15)',title=title+' | high-identity screen'); save(fig,figs,'03_PCA_high_identity')
    names=div.group.tolist(); z=np.full((len(names),len(names)),np.nan); lookup={g:i for i,g in enumerate(names)}
    for r in fst.itertuples():
        i,j=lookup[r.group_1],lookup[r.group_2]; z[i,j]=z[j,i]=r.hudson_fst
    lim=max(.005,float(np.nanmax(np.abs(z))) if np.isfinite(z).any() else .005); fig,ax=plt.subplots(figsize=(max(6,len(names)*.67),max(5,len(names)*.62))); im=ax.imshow(z,cmap=LinearSegmentedColormap.from_list('fst',[BLUE,'#FFFFFF',WINE]),vmin=-lim,vmax=lim); ax.set_xticks(range(len(names)),names,rotation=55,ha='right'); ax.set_yticks(range(len(names)),names); ax.set_title(title+' | conditional panel $F_{ST}$');
    for i,j in itertools.product(range(len(names)),repeat=2):
        if np.isfinite(z[i,j]): ax.text(j,i,f'{z[i,j]:.3f}',ha='center',va='center',fontsize=6 if len(names)>8 else 8,color='white' if abs(z[i,j])>.65*lim else '#222222')
    fig.colorbar(im,ax=ax,label='Hudson $F_{ST}$ (shared SNPs)'); save(fig,figs,'04_panel_fst')
    fig,ax=plt.subplots(figsize=(8,max(4,len(names)*.35+1))); ax.barh(names,div.mean_pairwise_difference_per_panel_SNP,color=NAVY); ax.invert_yaxis(); ax.set(xlabel='Mean pairwise difference per selected SNP (not per base)',title=title+' | conditional panel diversity'); save(fig,figs,'05_panel_diversity')

def main():
    p=argparse.ArgumentParser();p.add_argument('archive',type=Path);p.add_argument('--out',type=Path,default=Path('Stage16_DP5_review'));a=p.parse_args();out=a.out.resolve();out.mkdir(parents=True,exist_ok=False); summary=[]
    with tarfile.open(a.archive,'r:gz') as t:
        s=json.loads(read_text(t,'STAGE16_EXPORT_STATUS.json')); assert s['status']=='COMPLETED_VALIDATED_EXPORT'; e=json.loads(read_text(t,'STAGE15_STATUS.json')); assert e['mode']=='DP5'; expected={r['cohort']:r for r in e['cohorts']}
        for c in COHORTS:
            print('Analysing',c,flush=True); x,vars,m,prune=read_panel(t,c,expected[c]); d=out/c;d.mkdir();f=d/'figures';f.mkdir(); m.to_csv(d/'sample_metadata_and_PCs.tsv',sep='\t',index=False)
            # LD-pruned primary relatedness, unpruned sensitivity; FST and diversity on both.
            ps,nn,cc,dist=nearest_stats(x[:,prune],m,'LD02',d); us,_,_,_=nearest_stats(x,m,'shared_unpruned',d); dv,fs=group_stats(x,vars,m,d,'shared_unpruned'); group_stats(x[:,prune],vars[prune],m,d,'LD02'); plots(m,nn,cc,dist,dv,fs,f,c.replace('_',' ')); summary.extend([dict(cohort=c,panel='LD02',**ps),dict(cohort=c,panel='shared_unpruned',**us)])
    pd.DataFrame(summary).to_csv(out/'stage16_summary.tsv',sep='\t',index=False)
    (out/'STAGE16_STATUS.json').write_text(json.dumps({'status':'COMPLETED_CONDITIONAL_PANEL_ANALYSIS','n_cohorts':4,'python':sys.version,'numpy':np.__version__,'pandas':pd.__version__,'matplotlib':matplotlib.__version__,'caution':'Unresolved source batch; IBS discordance not IBD; FST/diversity conditional on cohort-specific filtered SNPs, not genome-wide estimates; no deletion or genotype imputation.'},indent=2))
    import shutil; z=shutil.make_archive(str(out)+'_share','zip',root_dir=out);print('COMPLETE',z,flush=True)
if __name__=='__main__': main()
