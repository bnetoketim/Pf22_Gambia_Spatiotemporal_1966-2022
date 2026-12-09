from pathlib import Path
import pandas as pd, numpy as np, zipfile, argparse
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
p=argparse.ArgumentParser();p.add_argument('--project',type=Path,default=Path.home()/'Documents/non_conventional_manuscript/plasmodium');p.add_argument('--out',type=Path,required=True);a=p.parse_args();out=a.out; navy='#183B65';sky='#6FA6CF';wine='#87354C';grey='#606B78'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'svg.fonttype':'none'})
z=zipfile.ZipFile(a.project/'Pf22_Stage17_Relatedness_Integration_v1.zip');n=next(n for n in z.namelist() if n.endswith('/stage12_spatial_signal_sensitivity.tsv'));d=pd.read_csv(z.open(n),sep='\t').sort_values('full_study');d.to_csv(out/'tables/13_2019_spatial_signal_sensitivity.tsv',sep='\t',index=False)
fig,ax=plt.subplots(figsize=(9.0,6.1)); yy=np.arange(len(d));
for i,(_,r) in enumerate(d.iterrows()):
 ax.plot([r.full_study*100,r.within_cell_1pct*100],[i,i],color='#B5BDC6',lw=1,zorder=0);ax.scatter(r.full_study*100,i,color=navy,s=28,zorder=2);ax.scatter(r.within_cell_1pct*100,i,facecolors=wine if r.eligible_within_cell_1pct else 'white',edgecolors=wine,s=40,zorder=3)
ax.scatter([],[],color=navy,label='Full 2019 cohort');ax.scatter([],[],color=wine,label='Within-cell ≤1% representative subset');ax.scatter([],[],facecolors='white',edgecolors=wine,label='Subset no longer meets eligibility');ax.set_yticks(yy,[f'{g} {aa}' for g,aa in zip(d.gene_symbol,d.amino_acid_change)]);ax.set_xlabel('Maximum − minimum regional pure ALT prevalence (pp)');ax.set_title('2019 regional contrasts: sensitivity of exploratory signals',loc='left',color=navy,fontweight='bold');ax.legend(loc='lower right',fontsize=8,frameon=False);fig.text(.02,.01,'Previously flagged Stage 12 sites only. Regional ranges are descriptive; significance not recomputed in the reduced sample.',fontsize=8);fig.tight_layout(rect=(0,.045,1,1));
for ext in ['png','pdf','svg']:fig.savefig(out/'figures'/f'07_2019_spatial_signal_sensitivity.{ext}',dpi=300,bbox_inches='tight')
