"""Figure for previously selected Stage12 DP5 PURE findings, descriptive not retested."""
import argparse
from pathlib import Path
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from select_representatives import NAVY,BLUE,WINE,GREY,LIGHT,save
p=argparse.ArgumentParser();p.add_argument('target_results',type=Path);a=p.parse_args();d=a.target_results
v=pd.read_csv(d/'stage12_temporal_signal_sensitivity.tsv',sep='\t');v=v.sort_values('full_study');y=np.arange(len(v));fig,ax=plt.subplots(figsize=(9,6.5));
for i,r in enumerate(v.itertuples()):
 ax.plot([100*r.full_panel,100*r.within_cell_1pct],[i,i],c=LIGHT,lw=1.6,zorder=1)
ax.scatter(v.full_study*100,y+0.14,c=BLUE,s=38,label='Original matched sample (n=877)',marker='s');ax.scatter(v.full_panel*100,y,c=NAVY,s=42,label='Full Stage15 DP5 cohort (n=826)');ok=v.eligible_within_cell_1pct==1
ax.scatter(v.within_cell_1pct[ok]*100,y[ok],c=WINE,s=42,label='Within-cell representative subset (n=571)');ax.scatter(v.within_cell_1pct[~ok]*100,y[~ok],facecolors='white',edgecolors=WINE,s=46,linewidth=1.4,label='Subset no longer meets screening criteria');ax.set_yticks(y,[f'{r.gene_symbol} {r.amino_acid_change}' for r in v.itertuples()]);ax.axvline(0,color=GREY,lw=.8);ax.set(xlabel='Region-standardized pure-ALT proportion change, 2022 − 2019 (percentage points)',title='Stage 12 exploratory temporal differences attenuate after high-identity screening');ax.legend(frameon=False,loc='upper center',bbox_to_anchor=(.5,-.10),ncol=2,fontsize=8);fig.text(.14,.015,'Prior BH-selected sites shown for follow-up; no significance tests recomputed.',color=GREY,fontsize=9);fig.subplots_adjust(bottom=.22);save(fig,d/'figures','03_matched_temporal_signal_sensitivity')
