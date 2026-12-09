#!/usr/bin/env python3
"""Direct dual-panel IBS screening; deterministic sensitivity subsets, not clone identification."""
import argparse, hashlib, io, json, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
COHORTS=('all_years','2019_five_regions','2019_2022_matched','contemporary')
NAVY='#183B65'; BLUE='#6FA6CF'; WINE='#87354C'; GREY='#606B78'; LIGHT='#B5BDC6'
SCENARIOS=('full_panel','within_cell_exact','within_cell_1pct','global_1pct')
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'figure.facecolor':'white','axes.facecolor':'white','pdf.fonttype':42,'svg.fonttype':'none'})
def save(fig,out,name):
    for e in ('png','pdf','svg'): fig.savefig(out/f'{name}.{e}',dpi=300,bbox_inches='tight',facecolor='white')
    plt.close(fig)
def read(z,name):
    b=z.read(name); return pd.read_csv(io.BytesIO(b),sep='\t',compression='gzip' if name.endswith('.gz') else None,dtype={'sample_id':str,'sample_1':str,'sample_2':str,'group':str,'group_1':str,'group_2':str},keep_default_na=False)
def edge_set(d,ids,n_sites):
    assert set(d.sample_1)|set(d.sample_2) <= ids
    assert (d.sample_1!=d.sample_2).all() and (d.joint_sites>=np.ceil(.8*n_sites)).all()
    assert (d.joint_sites<=n_sites).all() and (d.discordant_sites>=0).all()
    assert np.allclose(d.discordance,d.discordant_sites/d.joint_sites,rtol=1e-5,atol=1e-8)
    pairs=[tuple(sorted((a,b))) for a,b in zip(d.sample_1,d.sample_2)]; assert len(set(pairs))==len(pairs)
    return {p:(int(k),int(n)) for p,k,n in zip(pairs,d.discordant_sites,d.joint_sites)}
def greedy(m,edges,within,exact):
    ids=set(m.sample_id); cell=m.set_index('sample_id').cell.to_dict(); adj={i:set() for i in ids}
    for (a,b),(d1,n1,d2,n2) in edges.items():
        if (d1==0 and d2==0 if exact else (100*d1<=n1 and 100*d2<=n2)) and (not within or cell[a]==cell[b]):
            adj[a].add(b); adj[b].add(a)
    chosen=set(); removed={}; order=m.sort_values(['pruned_pure_callability','sample_id'],ascending=[False,True]).sample_id
    for i in order:
        if i in removed: continue
        chosen.add(i)
        for j in sorted(adj[i]):
            if j not in chosen and j not in removed: removed[j]=i
    assert chosen|set(removed)==ids and not chosen&set(removed)
    assert all(not(adj[i]&chosen) for i in chosen)
    assert all(r in chosen and r in adj[i] for i,r in removed.items())
    if within: assert set(m.loc[m.sample_id.isin(chosen),'cell'])==set(m.cell)
    return chosen,removed

def run(archive,out):
    out.mkdir(parents=True,exist_ok=False); figs=out/'figures';figs.mkdir(); counts=[]; audits=[]; rows=[]; all_assign=[]
    with zipfile.ZipFile(archive) as z:
        status=json.loads(z.read('STAGE16_STATUS.json')); assert status['status']=='COMPLETED_CONDITIONAL_PANEL_ANALYSIS' and status['n_cohorts']==4
        summary=read(z,'stage16_summary.tsv')
        for c in COHORTS:
            m=read(z,c+'/sample_metadata_and_PCs.tsv'); ids=set(m.sample_id); assert len(ids)==len(m)
            m['cell']=np.where(m.year_exact<=2008,m.historical_group,m.year_exact.astype(str)+' | '+m.region)
            if c=='2019_five_regions': m['cell']=m.region
            assert all(m.cell.str.len()>0)
            ep={}
            for tag in ('LD02','shared_unpruned'):
                r=summary.loc[(summary.cohort==c)&(summary.panel==tag)].iloc[0]; assert r.n_samples==len(m)
                d=read(z,f'{c}/{tag}_near_pairs.tsv.gz'); ep[tag]=edge_set(d,ids,int(r.n_sites))
                assert len(d)==r.near_pairs_2pct
                assert sum(100*k<=n for k,n in ep[tag].values())==r.near_pairs_1pct
            e={p:(*ep['LD02'][p],*ep['shared_unpruned'][p]) for p in ep['LD02'].keys() & ep['shared_unpruned'].keys()}
            dual={p:v for p,v in e.items() if 100*v[0]<=v[1] and 100*v[2]<=v[3]}
            comp=read(z,f'{c}/shared_unpruned_components_1pct.tsv'); assert set(comp.sample_id)==ids
            larg=comp.loc[comp.component_size.idxmax()]; audits.append(dict(cohort=c,n_samples=len(m),dual_exact=sum(v[0]==v[2]==0 for v in dual.values()),dual_1pct=len(dual),dual_1pct_cross_cell=0,largest_unpruned_component=int(larg.component_size),largest_component_max_discordance=float(larg.max_observed_within_component_discordance)))
            cell=m.set_index('sample_id').cell.to_dict(); audits[-1]['dual_1pct_cross_cell']=sum(cell[a]!=cell[b] for a,b in dual)
            for scenario in SCENARIOS:
                kept,removed=(ids,{}) if scenario=='full_panel' else greedy(m,e,scenario.startswith('within'),scenario.endswith('exact'))
                counts.append(dict(cohort=c,scenario=scenario,n_initial=len(m),n_retained=len(kept),n_cells_initial=m.cell.nunique(),n_cells_retained=m.loc[m.sample_id.isin(kept),'cell'].nunique()))
                for cellname,grp in m.groupby('cell',sort=True):
                    rows.append(dict(cohort=c,scenario=scenario,cell=cellname,n_initial=len(grp),n_retained=grp.sample_id.isin(kept).sum()))
                for g in m.itertuples():
                    rep=removed.get(g.sample_id,g.sample_id); v=dual.get(tuple(sorted((rep,g.sample_id)))) if rep!=g.sample_id else None
                    all_assign.append(dict(cohort=c,scenario=scenario,sample_id=g.sample_id,group=g.group,cell=g.cell,retained=int(g.sample_id in kept),representative=rep,LD02_discordant=v[0] if v else '',LD02_joint=v[1] if v else '',unpruned_discordant=v[2] if v else '',unpruned_joint=v[3] if v else ''))
    a=pd.DataFrame(audits); n=pd.DataFrame(counts); g=pd.DataFrame(rows); k=pd.DataFrame(all_assign)
    for name,t in [('graph_audit',a),('retention_summary',n),('cell_retention',g),('representative_assignments',k)]: t.to_csv(out/f'{name}.tsv',sep='\t',index=False)
    fig,ax=plt.subplots(figsize=(10,5)); xx=np.arange(4); w=.19
    for i,s in enumerate(SCENARIOS):
        v=n[n.scenario==s].set_index('cohort').loc[list(COHORTS)]; y=100*v.n_retained/v.n_initial; bars=ax.bar(xx+(i-1.5)*w,y,w,color=[GREY,BLUE,NAVY,WINE][i],label=['Full DP5','Within-cell exact','Within-cell ≤1%','Global ≤1%'][i]); ax.bar_label(bars,labels=[f'{int(q):,}' for q in v.n_retained],fontsize=8,padding=2)
    ax.set_xticks(xx,['1966–2022','2019 spatial','2019–2022 matched','2014–2022']);ax.set(ylabel='Retained isolates (%)',ylim=(0,115),title='Direct high-identity sensitivity subsets'); ax.legend(frameon=False,ncol=4,loc='upper center'); save(fig,figs,'01_representative_retention')
    gg=g[(g.cohort=='all_years') & (g.scenario=='within_cell_1pct')].copy(); gg=gg.sort_values('cell'); fig,ax=plt.subplots(figsize=(9,max(5,.32*len(gg)))); y=np.arange(len(gg)); ax.barh(y,gg.n_initial,color=LIGHT,label='Full DP5');ax.barh(y,gg.n_retained,color=NAVY,label='Within-cell ≤1%');ax.set_yticks(y,gg.cell);ax.invert_yaxis();ax.set(xlabel='Isolates',title='Historical and contemporary sampling cells remain represented');ax.legend(frameon=False);save(fig,figs,'02_all_years_cell_retention')
    (out/'STATUS.json').write_text(json.dumps({'status':'REPRESENTATIVE_SUBSETS_COMPUTED','stage16_sha256':hashlib.sha256(Path(archive).read_bytes()).hexdigest(),'caution':'Dual-panel IBS, not IBD; direct greedy pruning only for sensitivity. No one-per-connected-component deletion.'},indent=2));print(n.to_string(index=False));print(a.to_string(index=False))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('archive',type=Path);p.add_argument('--out',type=Path,required=True);a=p.parse_args();run(a.archive,a.out)
