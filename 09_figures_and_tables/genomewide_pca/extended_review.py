#!/usr/bin/env python3
import argparse, pathlib, tarfile, zipfile, json, io
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.colors import Normalize
from matplotlib.patches import Rectangle
P=pathlib.Path
ap=argparse.ArgumentParser();ap.add_argument('reports',type=P);ap.add_argument('stage15_package',type=P);ap.add_argument('--out',type=P,required=True);a=ap.parse_args();out=a.out;out.mkdir(exist_ok=True,parents=True)
figdir=out/'presentation_figures';figdir.mkdir(exist_ok=True)
tabdir=out/'tables';tabdir.mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#526273','axes.labelcolor':'#202D3D','text.color':'#202D3D','pdf.fonttype':42,'svg.fonttype':'none','figure.facecolor':'white','axes.facecolor':'white','axes.titleweight':'bold'})
R={'Western':'#193B65','North Bank':'#8E3455','Lower River':'#AE8055','Central River':'#6FAED6','Upper River':'#70648D'}
H={'Contemporary':'#B6BEC9','1966–1971 WCR':'#193B65','1984–1990 NBR':'#8E3455','2001–2008 WCR':'#6FAED6'}
C={'all_years':'1966–2022','contemporary':'2014–2022','2019_five_regions':'2019 • five regions','2019_2022_matched':'2019 and 2022 • matched regions'}
Z=zipfile.ZipFile(a.stage15_package);prefix='Pf22_Stage15_SharedSitePCA_v1/inputs/'
meta=pd.read_csv(Z.open(prefix+'metadata_1969.tsv'),sep='\t'); cross=pd.read_csv(Z.open(prefix+'Stage13_public_release_crosswalk.tsv'),sep='\t');assert meta.sample_id.is_unique and len(meta)==1969 and cross.sample_id.is_unique
T=tarfile.open(a.reports,'r:gz');read=lambda p:pd.read_csv(T.extractfile(p),sep='\t');j=lambda p:json.load(T.extractfile(p));lines=lambda p:T.extractfile(p).read().decode().splitlines()
S=j('STAGE15_STATUS.json'); assert S['n_computed']==4 and S['mode']=='DP5'; pc=['PC'+str(i) for i in range(1,11)];data={};summary=[];groups=[];corrs=[];leverage=[];assoc=[];checks=[];chroms=[]
for s in S['cohorts']:
 k=s['cohort'];p=k+'/LD02/';df=read(p+'sample_PCs.tsv');ev=read(p+'pca.eigenvec');v=read(p+'variance_explained.tsv');st=j(p+'pca_status.json');ret=read(k+'/sample_retention.tsv');ret['group']=ret.group.astype(str);prune=lines(p+'prune.prune.in');shared=lines(k+'/shared_sites.txt');qc=read(p+'pruned_sample_qc.smiss');assert df.sample_id.is_unique and ret.sample_id.is_unique and ev.IID.is_unique;assert len(df)==len(ev)==st['n_samples']==s['n_retained'];assert set(df.sample_id)==set(ret.loc[ret.retained_at_last_screen==1,'sample_id'])==set(ev.IID)==set(qc.IID);assert len(prune)==len(set(prune))==st['n_pruned_sites']==s['primary_pruned_sites'];assert len(shared)==len(set(shared))==s['n_shared_sites'] and set(prune)<=set(shared);assert len(st['chromosome_counts'])==14 and sum(st['chromosome_counts'].values())==len(prune);assert np.allclose(df.set_index('sample_id').loc[ev.IID,pc],ev[pc]);assert np.allclose(df.set_index('sample_id').loc[qc.IID,'pruned_pure_callability'],1-qc.F_MISS,atol=1e-7);assert np.allclose(v.percent_total_variance,100*v.eigenvalue/st['grm_trace']);assert np.allclose(v.eigenvalue,np.array(lines(p+'pca.eigenval'),float));assert np.allclose(df[pc].T@df[pc],np.eye(10),atol=1e-5)
 m=df.merge(meta[['sample_id','year_exact','region','historical_group','call']],on='sample_id',suffixes=('','_meta'),validate='one_to_one');assert all((m[f]==m[f+'_meta']).all() for f in ['year_exact','region','historical_group']);assert np.allclose(m.raw_GT_callability,m.call)
 df=df.merge(cross[['sample_id','Pf7_matched','Pf7_study','Pf8_matched','Pf8_study']],on='sample_id',validate='one_to_one');df['Pf8_study']=df.Pf8_study.fillna('Not matched to Pf8');df['Pf7_study']=df.Pf7_study.fillna('Not matched to Pf7');df['period']=np.where(df.historical_group=='Contemporary','2014–2022',df.historical_group)
 for g,n in s['groups_initial'].items():
  r=s['groups_retained'][g];assert len(ret[ret.group==g])==n and ret.loc[ret.group==g,'retained_at_last_screen'].sum()==r;groups.append([k,g,n,r,100*r/n])
 for c in pc:
  for metric in ['raw_GT_callability','pruned_pure_callability']:
   r=df[c].corr(df[metric]);corrs.append([k,c,metric,r]);reported=read(p+'PC_callability_correlations.tsv');rr=reported.loc[(reported.PC==c)&(reported.metric==metric),'pearson_r'].iloc[0];assert abs(r-rr)<1e-7
  vals=df[c]**2;lv=vals.nlargest(10).sum()/vals.sum();leverage.append([k,c,lv]);
  for g in ['year_exact','region','historical_group','Pf7_study','Pf8_study']:
   denom=((df[c]-df[c].mean())**2).sum();eta=sum(len(sub)*(sub[c].mean()-df[c].mean())**2 for _,sub in df.groupby(g))/denom;assoc.append([k,c,g,eta])
 for ch,n in st['chromosome_counts'].items():chroms.append([k,ch,n])
 summary.append([k,s['n_initial'],len(df),len(shared),len(prune),*v.percent_total_variance.iloc[:2],df.pruned_pure_callability.median(),df.pruned_pure_callability.min(),df.PC1.corr(df.pruned_pure_callability),df.PC2.corr(df.pruned_pure_callability),*(next(x[2] for x in leverage if x[:2]==[k,c]) for c in ['PC1','PC2'])]);checks.append(k+': sample IDs, metadata, retention, marker sets, all 14 chromosomes, eigenscores, orthonormality, callability, eigenvalues and variance arithmetic PASS')
 data[k]=(df,v.set_index('PC').percent_total_variance,st);df.to_csv(tabdir/(k+'_scores_with_release_proxies.tsv'),sep='\t',index=False)
for name,rows,cols in [('summary',summary,['cohort','n_initial','n_retained','n_shared','n_pruned','PC1_percent','PC2_percent','median_pruned_callability','min_pruned_callability','PC1_r_pruned','PC2_r_pruned','top10_PC1_squared_fraction','top10_PC2_squared_fraction']),('retention',groups,['cohort','group','initial','retained','retained_percent']),('correlations',corrs,['cohort','PC','metric','r']),('score_concentration',leverage,['cohort','PC','top10_squared_score_fraction']),('group_associations',assoc,['cohort','PC','group_variable','eta_squared_descriptive']),('chromosome_counts',chroms,['cohort','chromosome','pruned_sites'])]:pd.DataFrame(rows,columns=cols).to_csv(tabdir/(name+'.tsv'),sep='\t',index=False)
(out/'validation.txt').write_text('\n'.join(checks)+'\nPrimary DP5 / LD r² 0.2 only. No independent LD sensitivity in the supplied report archive.\nGRM binary not supplied; trace and PCA values reconciled arithmetically, not recomputed from genotypes.\n')
def save(fig,name):
 for ext in ['png','pdf','svg']:fig.savefig(figdir/f'{name}.{ext}',dpi=350,bbox_inches='tight',facecolor='white')
 plt.close(fig)
def scatter(ax,k,g,colors,xx='PC1',yy='PC2',legend=True):
 df,v,st=data[k]
 for grp,col in colors.items():
  d=df[df[g]==grp];
  if len(d):ax.scatter(d[xx],d[yy],s=13 if grp=='Contemporary' else 19,c=col,alpha=.5 if grp=='Contemporary' else .76,edgecolors='none',label=f'{grp} (n={len(d):,})')
 ax.set(xlabel=f'{xx} ({v[xx]:.2f}%)',ylabel=f'{yy} ({v[yy]:.2f}%)');ax.axhline(0,c='#E1E5EA',lw=.6,zorder=0);ax.axvline(0,c='#E1E5EA',lw=.6,zorder=0)
 if legend:ax.legend(frameon=False,fontsize=8,loc='best',markerscale=1.3)
def zoom(ax,k):
 df,_,_=data[k]; lim=[np.quantile(df[c],[.05,.95]) for c in ['PC1','PC2']];ax.set_xlim(lim[0]);ax.set_ylim(lim[1]);inside=df.PC1.between(*lim[0])&df.PC2.between(*lim[1]);return int(inside.sum()),len(df)
for k,g,colors in [('all_years','historical_group',H),('2019_five_regions','region',R),('2019_2022_matched','year_exact',{2019:'#193B65',2022:'#8E3455'}),('contemporary','region',R)]:
 df,v,st=data[k];fig,axs=plt.subplots(1,2,figsize=(12.4,5.1),layout='constrained');scatter(axs[0],k,g,colors);scatter(axs[1],k,g,colors,legend=False);n,total=zoom(axs[1],k);axs[0].set_title('a  Full score range',loc='left');axs[1].set_title(f'b  Central view ({n:,}/{total:,} visible)',loc='left');fig.suptitle(f'{C[k]} | {len(df):,} isolates · {st["n_pruned_sites"]:,} LD-pruned background SNPs',fontweight='bold',fontsize=15);fig.text(.5,-.025,'Same PCA coordinates in both panels; central view uses marginal 5th–95th percentiles. No isolates removed or PCA refitted.',ha='center',fontsize=9);save(fig,k+'_full_and_central')
fig,axs=plt.subplots(2,2,figsize=(12.5,9.2),layout='constrained');spec=[('all_years','historical_group',H),('contemporary','region',R),('2019_five_regions','region',R),('2019_2022_matched','year_exact',{2019:'#193B65',2022:'#8E3455'})]
for i,(ax,(k,g,col)) in enumerate(zip(axs.flat,spec)):
 df,v,s=data[k];scatter(ax,k,g,col);ax.set_title(f'{chr(97+i)}  {C[k]}\n{len(df):,} isolates · {s["n_pruned_sites"]:,} SNPs',loc='left',fontsize=12)
fig.suptitle('Background genome-wide population structure',fontweight='bold',fontsize=17);save(fig,'00_four_cohort_PCA')
fig,axs=plt.subplots(1,2,figsize=(11.5,4.4),layout='constrained');order=list(C);l=pd.DataFrame(leverage,columns=['cohort','PC','top10']);x=np.arange(len(order));
for i,c in enumerate(['PC1','PC2']):axs[0].bar(x+(i-.5)*.32,[100*l.loc[(l.cohort==k)&(l.PC==c),'top10'].iloc[0] for k in order],.32,label=c,color=['#193B65','#8E3455'][i]);
axs[0].set_xticks(x,['All years','Contemporary','2019 spatial','2019/22 matched'],rotation=20,ha='right');axs[0].set_ylabel('Top ten isolates / squared PC scores (%)');axs[0].set_ylim(0,105);axs[0].legend(frameon=False);axs[0].set_title('a  Concentration of leading axes',loc='left')
for i,k in enumerate(order):
 df,_,_=data[k];axs[1].boxplot(df.pruned_pure_callability*100,positions=[i],widths=.52,showfliers=True,patch_artist=True,boxprops={'facecolor':'#D9E6F2','edgecolor':'#193B65'},medianprops={'color':'#8E3455','linewidth':1.7},flierprops={'marker':'.','markersize':2,'markeredgecolor':'#6B7785'})
axs[1].set_xticks(x,['All years','Contemporary','2019 spatial','2019/22 matched'],rotation=20,ha='right');axs[1].set_ylabel('Pruned pure-genotype callability (%)');axs[1].set_title('b  Final panel completeness',loc='left');fig.suptitle('Technical diagnostics: good completeness does not rule out extreme-score clusters',fontsize=14,fontweight='bold');save(fig,'05_score_concentration_callability')
# Matched year and region split: same axes for each region, no new PCA.
k='2019_2022_matched';df,v,st=data[k];fig,axs=plt.subplots(1,3,figsize=(12.8,4.7),sharex=True,sharey=True,layout='constrained');
for ax,region in zip(axs,['Western','Central River','Upper River']):
 ax.scatter(df.PC1,df.PC2,c='#C3CAD2',s=10,alpha=.23,edgecolors='none');
 for yr,col in [(2019,'#193B65'),(2022,'#8E3455')]:
  sub=df[(df.region==region)&(df.year_exact==yr)];ax.scatter(sub.PC1,sub.PC2,c=col,s=18,alpha=.8,edgecolors='none',label=f'{yr} (n={len(sub)})')
 ax.set_title(region,loc='left');ax.set_xlabel(f'PC1 ({v.PC1:.2f}%)');ax.legend(frameon=False,fontsize=9)
axs[0].set_ylabel(f'PC2 ({v.PC2:.2f}%)');fig.suptitle('Matched regions, 2019 and 2022 | common PCA axes',fontweight='bold',fontsize=16);save(fig,'06_matched_regions_facets')
print('\n'.join(checks));print('Generated',len(list(figdir.glob('*.png'))),'additional figures')
