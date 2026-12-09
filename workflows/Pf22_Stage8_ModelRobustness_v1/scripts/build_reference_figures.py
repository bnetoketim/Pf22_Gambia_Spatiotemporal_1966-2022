import pandas as pd, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
out=Path(__file__).resolve().parent.parent
refs=out/'reference_results'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.labelcolor':'#293C50','text.color':'#293C50','axes.spines.top':False,'axes.spines.right':False,'figure.facecolor':'white','axes.facecolor':'white','savefig.facecolor':'white'})
navy='#27445A'; clay='#B38169'; teal='#3B797C'; slate='#77838B'; light='#E3E8E8'
a=pd.read_csv(refs/'03_gene_panel_model_robustness_all22.tsv',sep='\t')
d=a[(a.scenario=='GT_recorded') & (a.genotype_definition=='PURE_GT')].copy()
d=d.sort_values('gene_symbol');labels=d.gene_symbol.to_list();y=np.arange(len(d))
fig,ax=plt.subplots(figsize=(12,10))
ax.barh(y,d.modern_fitted,color=navy,label='Model fitted',height=0.7)
ax.barh(y,d.modern_boundary_or_unfitted,left=d.modern_fitted,color=clay,label='Flagged or not fitted',height=0.7)
ax.set_yticks(y,labels);ax.invert_yaxis();ax.set_xlabel('Attempted 2014–2022 model sites');ax.set_title('Pilot model feasibility across 22 genes',loc='left',weight='bold',pad=16)
ax.grid(axis='x',color=light,alpha=.8);ax.set_axisbelow(True);ax.legend(frameon=False,loc='lower right');fig.tight_layout()
for ext in ('png','pdf'):fig.savefig(out/'figures'/f'figure_01_all22_pilot_model_feasibility.{ext}',dpi=190)
plt.close(fig)
fig,ax=plt.subplots(figsize=(12,10));w=.36
ax.barh(y+w/2,d.modern_all_year_leaveouts_ok,color=teal,height=w,label='All 8 leave-one-year refits accepted')
ax.barh(y-w/2,d.modern_fitted-d.modern_all_year_leaveouts_ok,color=clay,height=w,label='At least one leave-out flagged')
ax.set_yticks(y,labels);ax.invert_yaxis();ax.set_xlabel('Fitted primary models in each category');ax.set_title('Leave-one-year sensitivity across all 22 genes',loc='left',weight='bold',pad=16)
ax.grid(axis='x',color=light);ax.set_axisbelow(True);ax.legend(frameon=False,loc='lower right');fig.tight_layout()
for ext in ('png','pdf'):fig.savefig(out/'figures'/f'figure_02_all22_leave_one_year_refit_status.{ext}',dpi=190)
plt.close(fig)
