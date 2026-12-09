#!/usr/bin/env python3
"""Complementary all-year historical-stratum atlas; actual counts only."""
import argparse,json
from pathlib import Path
import numpy as np,pandas as pd
import matplotlib.pyplot as plt
from analyze_era import wilson
from select_representatives import NAVY,BLUE,WINE,GREY,LIGHT,save
p=argparse.ArgumentParser();p.add_argument('results',type=Path);a=p.parse_args();o=a.results
v=pd.read_csv(o/'site_catalogue_6320.tsv',sep='\t');q=pd.read_csv(o/'primary_eligible_sites.tsv',sep='\t');q=q.query("contrast=='legacy_era' and effect=='NON_SYNONYMOUS_CODING'").copy();q['abs_delta']=abs(q.delta_pp);s=q.sort_values(['gene_symbol','abs_delta','site_id'],ascending=[True,False,True]).drop_duplicates('gene_symbol');s.to_csv(o/'selected_historical_trajectory_sites.tsv',sep='\t',index=False)
keys=set(s.site_id)|set(v[(v.gene_id=='PF3D7_1343700')&v.amino_acid_change.isin(['K189T','E252Q'])].site_id);parts=[]
for chunk in pd.read_csv(o/'all22_group_counts.tsv.gz',sep='\t',chunksize=80000):parts.append(chunk[chunk.site_id.isin(keys)&chunk.subset.eq('full_study')]);
c=pd.concat(parts);groups=['1966–1971 Western','1984–1990 North Bank','2001–2008 Western']+[f'year_{y}' for y in [2014,2015,2016,2017,2018,2019,2020,2022]];year=[1968.5,1987,2004.5,2014,2015,2016,2017,2018,2019,2020,2022];position=np.arange(len(groups));colors=[NAVY,NAVY,BLUE]+[WINE]*8;genes=sorted(v.gene_symbol.unique())
# Historical strata are displayed categorically rather than pretending midpoint was an observed year.
fig,axs=plt.subplots(6,4,figsize=(16,17),sharex=True,sharey=True)
for ax,gene in zip(axs.flat,genes):
    r=s[s.gene_symbol==gene];ax.set_title(gene,fontsize=10)
    if r.empty:ax.text(.5,.5,'No eligible missense site',transform=ax.transAxes,ha='center',va='center',fontsize=8,color=GREY);continue
    r=r.iloc[0];d=c[(c.site_id==r.site_id)&(c.depth=='GT_DP5')].set_index('group').reindex(groups);n=d.n_ref_only+d.n_alt_only;k=d.n_alt_only;ph,lo,hi=wilson(k.to_numpy(),n.to_numpy());ax.set_title(f'{gene} · {r.amino_acid_change}',fontsize=10)
    for i in range(len(groups)):
        if not np.isfinite(ph[i]):continue
        adequate=n.iloc[i]>=10 and n.iloc[i]/d.n_sampled.iloc[i]>=.8;ax.errorbar(i,100*ph[i],yerr=[[100*max(0,ph[i]-lo[i])],[100*max(0,hi[i]-ph[i])]],color=colors[i],fmt='o',ms=3.5,mfc=colors[i] if adequate else 'white',lw=.8,capsize=1.5)
    ax.axvline(2.5,color=GREY,ls=':',lw=.7);ax.set_ylim(-3,103);ax.set_xlim(-.5,10.5);ax.set_xticks(position,['66–71','84–90','01–08','14','15','16','17','18','19','20','22']);ax.tick_params(axis='x',labelrotation=45,labelsize=8)
for ax in axs.flat[len(genes):]:ax.axis('off')
fig.supxlabel('Sampling stratum (first three: original historical strata; later: pooled collection year)');fig.supylabel('DP5 pure-ALT prevalence (%)');fig.suptitle('Historical and contemporary trajectories across 22 genes\nOne missense site per gene: largest absolute original-era contrast; no fit across sampling gaps\nOpen symbol = low effective callability or denominator; Wilson intervals are descriptive',fontsize=14);fig.tight_layout(rect=(0,.02,1,.94));save(fig,o/'figures','08_historical_stratum_trajectory_atlas')
# K13 exact site observation, two estimands displayed separately.
fig,axs=plt.subplots(2,2,figsize=(13,7),sharex=True);export=[]
for i,mut in enumerate(['K189T','E252Q']):
    ksite=v[(v.gene_id=='PF3D7_1343700')&v.amino_acid_change.eq(mut)].site_id.iloc[0]
    for j,(depth,incl) in enumerate([('GT_recorded',True),('GT_DP5',False)]):
        ax=axs[i,j];d=c[(c.site_id==ksite)&(c.depth==depth)].set_index('group').reindex(groups);num=d.n_alt_only+(d.n_mixed if incl else 0);den=d.n_ref_only+d.n_alt_only+(d.n_mixed if incl else 0);ph,lo,hi=wilson(num.to_numpy(),den.to_numpy())
        for ii in range(len(groups)):
            export.append(dict(marker=mut,depth=depth,estimand='inclusive' if incl else 'pure',stratum=groups[ii],n_sampled=d.n_sampled.iloc[ii],n_effective=den.iloc[ii],k=num.iloc[ii],p=ph[ii],lower=lo[ii],upper=hi[ii]))
            if not np.isfinite(ph[ii]):continue
            color=colors[ii];adequate=den.iloc[ii]>=10 and den.iloc[ii]/d.n_sampled.iloc[ii]>=.8;ax.errorbar(ii,100*ph[ii],yerr=[[100*max(0,ph[ii]-lo[ii])],[100*max(0,hi[ii]-ph[ii])]],fmt='o',color=color,mfc=color if adequate else 'white',ms=4,capsize=2,lw=.9);ax.annotate(f'{int(num.iloc[ii])}/{int(den.iloc[ii])}',(ii,100*ph[ii]),xytext=(0,10),textcoords='offset points',ha='center',fontsize=7)
        ax.axvline(2.5,color=GREY,ls=':',lw=.7);ax.set(title=mut+' · '+('recorded inclusive carriers' if incl else 'DP5 pure ALT'),ylabel='Observed prevalence (%)',xlim=(-.5,10.5));upper=105 if mut=='K189T' else max(8,100*np.nanmax(hi)*1.35);ax.set_ylim(-2 if mut=='K189T' else -.5,upper);ax.set_yticks(np.arange(0,upper,20 if mut=='K189T' else 5 if upper>=15 else 2));ax.set_xticks(position,['66–71 W','84–90 N','01–08 W','2014','2015','2016','2017','2018','2019','2020','2022']);ax.tick_params(axis='x',rotation=45,labelsize=8)
fig.suptitle('K13 represented mutations: K189T is not a validated/candidate resistance marker; E252Q is a WHO candidate\nCounts indicate ALT outcomes / effective called denominator; open symbols = low support',fontsize=12);fig.tight_layout(rect=(0,0,1,.92));save(fig,o/'figures','09_K13_observed_alleles')
pd.DataFrame(export).to_csv(o/'K13_historical_trajectory_counts.tsv',sep='\t',index=False)
status=json.loads((o/'STATUS.json').read_text());status['n_figures']=9;(o/'STATUS.json').write_text(json.dumps(status,indent=2))
