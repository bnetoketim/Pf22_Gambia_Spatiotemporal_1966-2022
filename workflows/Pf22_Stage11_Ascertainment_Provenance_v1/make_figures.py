#!/usr/bin/env python3
"""Reference manuscript-style ascertainment summaries (plotting only)."""
import csv,statistics
from collections import defaultdict
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.ticker as mtick

base=Path(__file__).resolve().parent
results=base/'reference_outputs'
def read(name):
    with (results/name).open(newline='') as f:
        return list(csv.DictReader(f,delimiter='\t'))
records=[r for r in read('01_all22_site_era_asymmetry.tsv') if r['scenario']=='GT_recorded']
records.sort(key=lambda r:float(r['sites_no_recent_calls'])/float(r['total_gene_sites']))
labels=[r['gene_symbol'] for r in records]
missing=[int(r['sites_no_recent_calls'])/int(r['total_gene_sites']) for r in records]
modern=[1-x for x in missing]
fig,ax=plt.subplots(figsize=(10,8.4))
fig.subplots_adjust(left=.20,right=.82,top=.87,bottom=.10)
fig.patch.set_facecolor('white')
ax.barh(labels,modern,color='#46677E',height=.72,label='At least one called GT in 2016–2022')
ax.barh(labels,missing,left=modern,color='#AB7B6A',height=.72,label='No called GT in 2016–2022')
ax.set_xlim(0,1.01)
for i,(r,m) in enumerate(zip(records,missing)):
    ax.text(1.015,i,f"{int(r['sites_no_recent_calls'])}/{int(r['total_gene_sites'])}",va='center',ha='left',fontsize=8,color='#4A4A4A')
ax.set_yticks(range(len(labels)),labels,fontsize=9)
ax.xaxis.set_major_formatter(mtick.PercentFormatter(xmax=1))
ax.grid(axis='x',alpha=.2);ax.set_axisbelow(True)
ax.set_xlabel('Fraction of gene-supported variant sites')
fig.suptitle('Modern-period variant-site genotype ascertainment across 22 genes',fontsize=13,y=.97)
fig.legend(loc='upper center',bbox_to_anchor=(.51,.935),ncol=2,frameon=False,fontsize=9)
ax.spines[['top','right','left']].set_visible(False)
fig.text(.19,.025,'Note: missing modern GT does not imply REF genotype or biological absence.',fontsize=8,color='#666666')
fig.savefig(results/'figure_01_all22_modern_era_site_missingness.png',dpi=220,bbox_inches='tight')
fig.savefig(results/'figure_01_all22_modern_era_site_missingness.pdf',bbox_inches='tight')
plt.close(fig)

rows=[r for r in read('02_all_samples_22gene_callability.tsv') if r['scenario']=='GT_recorded']
data=defaultdict(list)
for r in rows:data[int(r['year'])].append(float(r['call_fraction']))
years=sorted(data)
fig,ax=plt.subplots(figsize=(12,5.8))
fig.subplots_adjust(left=.10,right=.98,top=.89,bottom=.25)
fig.patch.set_facecolor('white')
positions=list(range(len(years)))
bp=ax.boxplot([data[y] for y in years],positions=positions,patch_artist=True,showfliers=False,widths=.62,
              medianprops={'color':'#262F37','linewidth':1.35},whiskerprops={'color':'#576875'},
              capprops={'color':'#576875'})
for p,y in zip(bp['boxes'],years):
    p.set_facecolor('#63849A' if y<2016 else '#A88473');p.set_edgecolor('#48535B');p.set_alpha(.86)
ax.axvline(next((i-.5 for i,y in enumerate(years) if y>=2016),len(years)),color='#6C737B',linestyle='--',alpha=.65,lw=1)
ax.set_xticks(positions,[str(y) for y in years],rotation=45,ha='right',fontsize=9)
ax.set_ylim(0,1.03);ax.yaxis.set_major_formatter(mtick.PercentFormatter(xmax=1))
ax.set_ylabel('Per-isolate fraction of 6,320 variant sites with a called GT')
ax.set_xlabel('Sample collection year')
ax.set_title('Sample-level genotype callability by collection year',loc='left',fontsize=13,pad=12)
ax.grid(axis='y',alpha=.18);ax.set_axisbelow(True)
ax.spines[['top','right']].set_visible(False)
for pos,y in zip(positions,years):
    ax.text(pos,.025,str(len(data[y])),fontsize=7,color='#555',ha='center',rotation=90)
fig.text(.10,.025,'Boxes: IQR and median; whiskers: 1.5×IQR. Baseline numbers: sample counts. Missing is not REF.',fontsize=8,color='#666')
fig.savefig(results/'figure_02_year_sample_level_GT_callability.png',dpi=220,bbox_inches='tight')
fig.savefig(results/'figure_02_year_sample_level_GT_callability.pdf',bbox_inches='tight')
plt.close(fig)
print('Created 2 PNG and 2 PDF figures')
