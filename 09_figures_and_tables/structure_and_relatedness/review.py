from pathlib import Path
import tarfile,zipfile,io,json,itertools
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import argparse
p=argparse.ArgumentParser();p.add_argument('--base',type=Path,default=Path('/Users/blessednseetoketim/Documents/non_conventional_manuscript/plasmodium/'));p.add_argument('--out',type=Path,default=Path(__file__).resolve().parent);a=p.parse_args();b=a.base;o=a.out;o.mkdir(exist_ok=True,parents=True)
cohorts=['all_years','2019_five_regions','2019_2022_matched','contemporary']; labels=['1966–2022','2019 · five regions','2019–2022 · matched','2014–2022'];navy='#183B65';blue='#6FA6CF';wine='#87354C';gray='#606B78'
plt.rcParams.update({'font.family':'DejaVu Sans','axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'svg.fonttype':'none','font.size':10,'figure.facecolor':'white','axes.facecolor':'white'})
def save(fig,name):
 for ext in ['png','pdf','svg']:fig.savefig(o/f'{name}.{ext}',dpi=300,bbox_inches='tight',facecolor='white')
 plt.close(fig)
def frame(t,p):return pd.read_csv(t.extractfile(p),sep='\t',dtype={'sample_id':str})
rows=[]; status=[]; figs=[]
with tarfile.open(b/'Pf22_Stage15_reports.tar.gz') as dp,tarfile.open(b/'Pf22_Stage15_recorded_LD_sensitivity_reports.tar.gz') as rec:
 for c,label in zip(cohorts,labels):
  panels={}
  for name,t,ld in [('DP5_LD02',dp,'LD02'),('recorded_LD02',rec,'LD02'),('recorded_LD01',rec,'LD01')]:
   s=json.load(t.extractfile(f'{c}/{ld}/pca_status.json')); r=frame(t,f'{c}/{ld}/sample_PCs.tsv').set_index('sample_id');assert r.index.is_unique and len(r)==s['n_samples']; assert len(s['chromosome_counts'])==14
   panels[name]=r; status.append(dict(cohort=c,panel=name,n_samples=len(r),n_pruned_sites=s['n_pruned_sites'],PC1_percent=s['PC1_PC2_percent_variance'][0],PC2_percent=s['PC1_PC2_percent_variance'][1]))
  for x,y in [('DP5_LD02','recorded_LD02'),('DP5_LD02','recorded_LD01'),('recorded_LD02','recorded_LD01')]:
   i=panels[x].index.intersection(panels[y].index); X=panels[x].loc[i,['PC1','PC2']].to_numpy();Y=panels[y].loc[i,['PC1','PC2']].to_numpy(); X-=X.mean(0);Y-=Y.mean(0); Q=np.linalg.qr(X)[0];R=np.linalg.qr(Y)[0];rho=np.linalg.svd(Q.T@R,compute_uv=False);rows.append(dict(cohort=c,comparison=f'{x} vs {y}',n_common=len(i),rho1=rho[0],rho2=rho[1]))
   if x=='DP5_LD02' and y=='recorded_LD02':
    U,_,V=np.linalg.svd(Y.T@X); rotated=Y@U@V; rotated*=np.linalg.norm(X)/np.linalg.norm(rotated); meta=panels[x].loc[i]; figs.append((label,X,rotated,meta))
res=pd.DataFrame(rows);res.to_csv(o/'PCA_subspace_concordance.tsv',sep='\t',index=False);pd.DataFrame(status).to_csv(o/'PCA_panel_sizes_and_variance.tsv',sep='\t',index=False)
fig,axs=plt.subplots(2,2,figsize=(11,7.5),constrained_layout=True)
for ax,(c,label) in zip(axs.flat,zip(cohorts,labels)):
 d=res[res.cohort==c]; xx=np.arange(3);ax.scatter(d.rho1,xx-.10,c=navy,label='Canonical correlation 1',s=42);ax.scatter(d.rho2,xx+.10,c=wine,label='Canonical correlation 2',s=42);ax.set_yticks(xx,['DP5 vs recorded (0.2)','DP5 vs recorded (0.1)','Recorded 0.2 vs 0.1']);ax.set(xlim=(0.9,1.002),title=label,xlabel='Correlation of PC1–PC2 subspaces');ax.invert_yaxis();ax.grid(axis='x',alpha=.2)
axs[0,0].legend(loc='lower left',bbox_to_anchor=(0,-.49),frameon=False,ncol=2,fontsize=8);fig.suptitle('Leading PCA subspaces remain similar under alternative masking and LD pruning',fontsize=14,fontweight='bold');save(fig,'01_PCA_sensitivity_subspace')
fig,axs=plt.subplots(2,4,figsize=(14,7),constrained_layout=True)
for j,(label,X,Y,m) in enumerate(figs):
 for k,(v,title) in enumerate([(X,'DP5 · LD 0.2'),(Y,'Recorded · LD 0.2 (aligned)')]):
  ax=axs[k,j]; hist=m.year_exact<=2008;ax.scatter(v[~hist,0],v[~hist,1],s=7,c=blue,alpha=.65,linewidths=0);ax.scatter(v[hist,0],v[hist,1],s=11,c=wine,alpha=.8,linewidths=0);ax.set_title(label+'\n'+title,fontsize=10); ax.set_xlabel('PC1 reference axis');ax.set_ylabel('PC2 reference axis'); lim=np.max(np.abs(np.vstack([X,Y])),axis=0)*1.08;ax.set_xlim(-lim[0],lim[0]);ax.set_ylim(-lim[1],lim[1])
fig.legend(handles=[plt.Line2D([],[],marker='o',ls='',color=wine,label='Historical (1966–2008)'),plt.Line2D([],[],marker='o',ls='',color=blue,label='Contemporary (2014–2022)')],loc='outside lower center',ncol=2,frameon=False);fig.suptitle('Matched-isolate PCA comparison (rotation and scale aligned for display only)',fontsize=14,fontweight='bold');save(fig,'02_PCA_sensitivity_aligned')
rows=[]; fst=[]
with zipfile.ZipFile(b/'Stage16_DP5_review.zip') as z:
 for c in cohorts[:3]:
  for tag in ['LD02','shared_unpruned']:
   def rd(n):return pd.read_csv(z.open(f'Stage16_DP5_review/{c}/{tag}_{n}'),sep='\t')
   pp=pd.read_csv(io.BytesIO(z.read(f'Stage16_DP5_review/{c}/{tag}_near_pairs.tsv.gz')),compression='gzip',sep='\t'); cc=rd('components_1pct.tsv'); e=rd('PC_extreme_neighbours.tsv');h=rd('discordance_hist.tsv');f=rd('pairwise_fst.tsv');f.insert(0,'panel',tag);f.insert(0,'cohort',c);fst.append(f)
   rows.append(dict(cohort=c,panel=tag,n_samples=len(cc),eligible_pairs=int(h.pairs.sum()),zero_discordant_pairs=int((pp.discordant_sites==0).sum()),near_1pct_pairs=int((pp.discordance<=.01).sum()),n_non_singletons=int((cc.component_size>1).sum()),largest_single_linkage_component=int(cc.component_size.max()),n_PC_extreme_entries=len(e),n_PC_extreme_entries_with_zero_discordant_neighbour=int((e.nearest_discordance==0).sum()),fst_min=f.hudson_fst.min(),fst_max=f.hudson_fst.max()))
pd.DataFrame(rows).to_csv(o/'Stage16_partial_observations.tsv',sep='\t',index=False);f=pd.concat(fst);f.to_csv(o/'Stage16_partial_fst.tsv',sep='\t',index=False)
# Same signed, zero-centred colour gradient as the completed Stage 16 figures.
# A single symmetric range allows comparison of colours across these three panels.
lim=max(.005,float(f.loc[f.panel=='shared_unpruned','hudson_fst'].abs().max()))
fig,axs=plt.subplots(1,3,figsize=(14,5.2),constrained_layout=True)
for ax,c,label in zip(axs,cohorts[:3],labels[:3]):
 d=f[(f.cohort==c)&(f.panel=='shared_unpruned')]; names=list(dict.fromkeys(list(d.group_1)+list(d.group_2))); ix={name:i for i,name in enumerate(names)};mat=np.full((len(names),len(names)),np.nan)
 for r in d.itertuples():i,j=ix[r.group_1],ix[r.group_2];mat[i,j]=mat[j,i]=r.hudson_fst
 im=ax.imshow(mat,vmin=-lim,vmax=lim,cmap=LinearSegmentedColormap.from_list('fst',[blue,'#FFFFFF',wine]));ax.set_xticks(range(len(names)),names,rotation=60,ha='right',fontsize=7);ax.set_yticks(range(len(names)),names,fontsize=7);ax.set_title(label)
 for i,j in itertools.product(range(len(names)),repeat=2):
  if np.isfinite(mat[i,j]):ax.text(j,i,f'{mat[i,j]:.03f}',ha='center',va='center',fontsize=6 if len(names)>8 else 8,color='white' if mat[i,j]>.65*lim else '#222222')
fig.colorbar(im,ax=axs,shrink=.7,label='Hudson $F_{ST}$ (selected SNPs)');fig.suptitle('Differentiation within cohort-specific shared SNP panels',fontweight='bold');save(fig,'03_conditional_fst_partial')
