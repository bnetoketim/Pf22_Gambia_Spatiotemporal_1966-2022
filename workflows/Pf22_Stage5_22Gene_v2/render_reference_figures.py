#!/usr/bin/env python3
"""Optional Matplotlib preview renderer from actual 22-gene result tables.
Reproducible publication-style PNG/PDF figures (R launcher uses base graphics)."""
import csv,sys
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

root=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).parent/'reference_outputs'
def rows(n):
 with open(root/n,encoding='utf-8') as f:return list(csv.DictReader(f,delimiter='\t'))
# Use manifest order from gene summary: first occurrence / fixed profile
G=rows('gene_scenario_readiness_all22.tsv');C=rows('gene_consequence_study_ALT_seen_all22.tsv');Y=rows('gene_year_GT_completeness_all22.tsv');S=rows('sampling_year_region_all22.tsv')
selected=[r for r in G if r['scenario']=='GT_recorded']
symbols=[r['gene_symbol'] for r in selected]; gids=[r['gene_id'] for r in selected]
ids={g:i for i,g in enumerate(gids)}
colors=dict(navy='#2D465B',teal='#426F6B',clay='#A18069',slate='#697A84',ink='#24384B',grid='#E5EBE9')
plt.rcParams.update({'font.size':10,'font.family':'DejaVu Sans','axes.spines.top':False,'axes.spines.right':False,'axes.labelcolor':colors['ink'],'text.color':colors['ink'],'xtick.color':colors['slate'],'ytick.color':colors['ink'],'axes.titleweight':'bold','pdf.fonttype':42})
cmap=LinearSegmentedColormap.from_list('mature',['#EEF2F1','#C3D4D0','#7DA9A2','#477C79','#293F54'])

def save(fig,stem):
 fig.savefig(root/(stem+'.png'),dpi=190,bbox_inches='tight',facecolor='white',pad_inches=.25)
 fig.savefig(root/(stem+'.pdf'),bbox_inches='tight',facecolor='white',pad_inches=.25)
 plt.close(fig)

# 1 sampling
samyears=sorted(set(int(s['year']) for s in S)); regs=['Western','North Bank','Lower River','Upper River','Central River']
mat=np.zeros((len(regs),len(samyears)),dtype=int)
for r in S:mat[regs.index(r['region']),samyears.index(int(r['year']))]=int(r['n_samples'])
fig,ax=plt.subplots(figsize=(13,5.0))
fig.subplots_adjust(left=.17,right=.98,top=.88,bottom=.29)
col=mat.copy().astype(float);col[col==0]=np.nan
im=ax.imshow(np.sqrt(col),aspect='auto',cmap=cmap,vmin=0,vmax=np.sqrt(np.max(mat)))
ax.set_yticks(range(5),regs);ax.set_xticks(range(len(samyears)),samyears,rotation=55,ha='right')
ax.set_title('Isolates sampled by year and Gambian region',loc='left',pad=16)
for i in range(5):
 for j in range(len(samyears)):
  n=mat[i,j]
  if n:ax.text(j,i,str(n),ha='center',va='center',fontsize=8,color='white' if n>np.max(mat)*.34 else colors['ink'])
ax.set_xticks(np.arange(-.5,len(samyears),1),minor=True);ax.set_yticks(np.arange(-.5,len(regs),1),minor=True);ax.grid(which='minor',color='white',lw=1.4);ax.tick_params(which='minor',length=0)
fig.text(.17,.035,'Cell values denote isolates; blank cells have no sampled isolates. Year and geography are incompletely crossed.',fontsize=9,color=colors['slate'])
save(fig,'figure_01_sampling_year_region')
# 2 candidate % across 22
scen=['GT_recorded','GT_DP5','GT_DP10'];n=len(gids)
fig,ax=plt.subplots(figsize=(12,9.3)); y=np.arange(n)
for s,label,color,offset in [('GT_recorded','Recorded GT',colors['navy'],-.19),('GT_DP5','DP ≥5',colors['teal'],0),('GT_DP10','DP ≥10',colors['clay'],.19)]:
 lookup={r['gene_id']:r for r in G if r['scenario']==s}
 percs=[100*int(lookup[g]['n_both_eras_callrate90_and_ge5'])/int(lookup[g]['n_gene_sites']) for g in gids]
 ax.scatter(percs,y+offset,color=color,s=37,zorder=3,label=label)
for val in range(0,26,5):ax.axvline(val,color=colors['grid'],lw=.8,zorder=0)
ax.set_yticks(y,symbols);ax.invert_yaxis();ax.set_xlim(0,26);ax.set_xlabel('Percentage of gene-supported sites meeting BOTH exploratory criteria')
ax.set_title('Cross-era comparable candidates | all 22 genes',loc='left',pad=16)
ax.legend(loc='lower right',frameon=False,ncol=3,fontsize=9);ax.spines['left'].set_visible(False);ax.spines['bottom'].set_visible(False);ax.tick_params(axis='y',length=0)
fig.text(.16,.015,'Criteria: ≥90% callable in both diagnostic eras and ≥5 ALT carriers in the study. Diagnostic, not a final site filter.',fontsize=8.7,color=colors['slate'])
save(fig,'figure_02_candidate_comparability_all22')
# 3 gene-year callability
years=sorted(set(int(x['year']) for x in Y))
m=np.full((n,len(years)),np.nan)
for r in Y:
 if r['scenario']=='GT_recorded':m[ids[r['gene_id']],years.index(int(r['year']))]=float(r['aggregate_GT_completeness'])
assert np.isfinite(m).all()
fig,ax=plt.subplots(figsize=(14.4,9.2));im=ax.imshow(m,aspect='auto',cmap=cmap,vmin=0,vmax=1)
ax.set_yticks(range(n),symbols);ax.set_xticks(range(len(years)),years,rotation=55,ha='right')
ax.set_title('Genotype completeness across 22 genes and 18 sampled years',loc='left',pad=16)
ax.set_xticks(np.arange(-.5,len(years),1),minor=True);ax.set_yticks(np.arange(-.5,n,1),minor=True);ax.grid(which='minor',color='white',lw=.9);ax.tick_params(which='minor',length=0)
cbar=fig.colorbar(im,ax=ax,fraction=.022,pad=.02);cbar.set_label('Non-missing GT, by gene × year');cbar.set_ticks([0,.25,.5,.75,1]);cbar.set_ticklabels(['0%','25%','50%','75%','100%'])
fig.text(.09,.013,'Each value summarises sample × annotated-variant genotype observations; not read depth, coverage or ALT frequency.',fontsize=9,color=colors['slate'])
save(fig,'figure_03_gene_year_callability_all22')
# 4 consequences
con={g:[0,0,0] for g in gids}
for r in C:
 t=r['effect'].upper();i=0 if 'NON_SYNONYMOUS' in t else 1 if 'SYNONYMOUS' in t else 2
 con[r['gene_id']][i]+=int(r['n_sites'])
vals=np.array([con[g] for g in gids],dtype=float);vals=100*vals/vals.sum(axis=1)[:,None]
fig,ax=plt.subplots(figsize=(11.5,9.3));left=np.zeros(n)
for c,label,color in [(0,'Nonsynonymous',colors['navy']),(1,'Synonymous',colors['teal']),(2,'Other gene-supported',colors['clay'])]:
 ax.barh(y,vals[:,c],left=left,height=.7,color=color,edgecolor='white',lw=.2,label=label);left+=vals[:,c]
ax.set_yticks(y,symbols);ax.invert_yaxis();ax.set_xlim(0,100);ax.set_xticks(range(0,101,20),[f'{i}%' for i in range(0,101,20)]);ax.set_xlabel('Share of gene-annotated sites with ≥1 study ALT carrier')
ax.set_title('Consequences of study-observed variants | all 22 genes',loc='left',pad=16)
ax.legend(loc='lower center',bbox_to_anchor=(.50,-.13),ncol=3,frameon=False)
ax.grid(axis='x',color=colors['grid'],lw=.7);ax.set_axisbelow(True);ax.spines['bottom'].set_visible(False);ax.spines['left'].set_visible(False);ax.tick_params(axis='y',length=0)
fig.text(.12,.005,'Variant consequences are source annotations, not validated phenotype or resistance classifications.',fontsize=9,color=colors['slate'])
save(fig,'figure_04_variant_consequence_all22')
print('Rendered 4 all-gene figure pairs in',root)
