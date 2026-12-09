#!/usr/bin/env python3
"""Optional figures using matplotlib; outputs show QC and exploratory feasibility only."""
import argparse, csv, pathlib, math
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.ticker import MultipleLocator

def table(path):
 with open(path,newline='') as f:return list(csv.DictReader(f,delimiter='\t'))

def render(output):
 p=pathlib.Path(output).expanduser().resolve();p.mkdir(parents=True,exist_ok=True)
 sy=table(p/'02_all22_gene_year_ascertainment.tsv')
 sm=table(p/'05_22gene_model_synthesis.tsv')
 genes=sorted({r['gene_symbol'] for r in sy})
 years=sorted({int(r['year']) for r in sy})
 d={(r['gene_symbol'],int(r['year'])):100*float(r['pooled_site_sample_call_rate']) for r in sy if r['scenario']=='GT_recorded'}
 import numpy as np
 mat=np.array([[d[(g,y)] for y in years] for g in genes])
 bg='#FCFCFA';navy='#273C50';slate='#657381';teal='#286F73';copper='#A97855'
 cmap=LinearSegmentedColormap.from_list('pub_muted',['#EAE9E3','#CDD8D8','#97B5B5','#477E83','#214B57'],N=256)
 fig,ax=plt.subplots(figsize=(12.5,9));fig.patch.set_facecolor(bg);ax.set_facecolor(bg)
 im=ax.imshow(mat,aspect='auto',vmin=0,vmax=100,cmap=cmap,interpolation='nearest')
 ax.set_xticks(range(len(years)),[str(v) for v in years],rotation=55,ha='right',fontsize=8.5)
 ax.set_yticks(range(len(genes)),genes,fontsize=9)
 for j in range(len(years)+1):ax.axvline(j-.5,color=bg,linewidth=.8)
 for i in range(len(genes)+1):ax.axhline(i-.5,color=bg,linewidth=.8)
 ax.set_title('Recorded genotype completeness across all 22 nuclear targets',fontsize=14,color=navy,pad=17,loc='left',weight='semibold')
 ax.set_xlabel('Sampling year',color=slate)
 for spine in ax.spines.values():spine.set_visible(False)
 cb=fig.colorbar(im,ax=ax,fraction=.026,pad=.025);cb.set_label('Called GT observations (%)',color=slate,fontsize=9);cb.ax.tick_params(labelsize=8)
 fig.text(.12,.024,'Gene-year proportions aggregate recorded GT calls over all annotated sites; they do not measure sequencing coverage or resistance.',fontsize=8.2,color=slate)
 fig.subplots_adjust(left=.14,right=.89,top=.92,bottom=.15)
 fig.savefig(p/'figure_01_all22_gene_year_recorded_GT_callability.png',dpi=220,facecolor=bg);plt.close(fig)

 by={r['gene_symbol']:r for r in sm};names=sorted(by)
 import numpy as np
 attempted=np.array([int(by[g]['n_temporal_attempted']) for g in names]);fitted=np.array([int(by[g]['n_temporal_fitted']) for g in names]);stable=np.array([int(by[g]['n_both_stability_checks']) for g in names])
 pos=np.arange(len(names));fig,ax=plt.subplots(figsize=(11.2,9));fig.patch.set_facecolor(bg);ax.set_facecolor(bg)
 ht=.25
 ax.barh(pos+ht,attempted,height=ht,color='#AEB8BD',label='Attempted pilot models')
 ax.barh(pos,fitted,height=ht,color=teal,label='Fitted pilot models')
 ax.barh(pos-ht,stable,height=ht,color=copper,label='Passed both stringent hold-out checks')
 ax.set_yticks(pos,names);ax.invert_yaxis();ax.tick_params(axis='both',labelsize=9)
 for side in ax.spines.values():side.set_visible(False)
 ax.xaxis.set_major_locator(MultipleLocator(2))
 ax.grid(axis='x',color='#DDE1DF',linewidth=.8,alpha=.7);ax.set_axisbelow(True)
 ax.set_xlabel('Number of variants',color=slate)
 ax.set_title('Exploratory temporal model feasibility and omission sensitivity',fontsize=13.8,color=navy,pad=18,loc='left',weight='semibold')
 for i,n in enumerate(stable):
  if n>0:ax.text(n+.12,pos[i]-ht,str(n),va='center',fontsize=8,color=copper)
 ax.legend(loc='lower right',frameon=False,fontsize=9)
 fig.text(.12,.025,'Restricted 2014–2022 pilots only; not an evaluation of all 1966–2022 variants. These are not confirmed evolutionary associations.',fontsize=8,color=slate)
 fig.subplots_adjust(left=.17,right=.96,top=.92,bottom=.11)
 fig.savefig(p/'figure_02_all22_model_feasibility_and_stability.png',dpi=220,facecolor=bg);plt.close(fig)
 print('Figures generated:',p)

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--results',default=str(pathlib.Path.home()/'Documents/non_conventional_manuscript/plasmodium/Pf22_Stage9_Historical_Robustness_v1/results'))
 args=ap.parse_args();render(args.results)
