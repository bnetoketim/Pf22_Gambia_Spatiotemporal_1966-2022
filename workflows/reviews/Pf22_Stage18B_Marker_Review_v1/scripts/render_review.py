from pathlib import Path
import argparse, csv, gzip, hashlib, json, math, zipfile, shutil, sys
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.lines import Line2D
from collections import Counter
NAVY='#183B65';BLUE='#6FA6CF';WINE='#87354C';GREY='#606B78';LIGHT='#B5BDC6';WHITE='#FFFFFF';DARK='#222222'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.labelcolor':DARK,'text.color':DARK,'axes.edgecolor':GREY,'pdf.fonttype':42,'svg.fonttype':'none','figure.facecolor':WHITE,'savefig.facecolor':WHITE})

def ci(k,n):
 if not n:return (np.nan,np.nan,np.nan)
 p=k/n; z=1.95996398454; a=(p+z*z/(2*n))/(1+z*z/n); b=z*math.sqrt(p*(1-p)/n+z*z/(4*n*n))/(1+z*z/n);return p,max(0,a-b),min(1,a+b)

def save(fig,path):
 for ext in ('png','pdf','svg'):fig.savefig(path.with_suffix('.'+ext),dpi=300,bbox_inches='tight',pad_inches=.16)
 plt.close(fig)

def main():
 p=argparse.ArgumentParser();p.add_argument('source',type=Path);p.add_argument('stage18_zip',type=Path);p.add_argument('--out',type=Path,required=True);a=p.parse_args();o=a.out;o.mkdir(parents=True,exist_ok=False);f=o/'figures';f.mkdir();t=o/'tables';t.mkdir();src=a.source
 c=pd.read_csv(src/'exact_marker_counts.tsv',sep='\t');r=pd.read_csv(src/'exact_marker_representation.tsv',sep='\t');k13=pd.read_csv(src/'K13_codon_representation.tsv',sep='\t');assert len(c)==2480 and len(r)==13 and len(k13)==22
 assert (c[['n_ref','n_alt','n_mixed','n_missing']].sum(axis=1)==c.n_sampled).all()
 assert (c.k==c.n_alt+np.where(c.outcome=='inclusive',c.n_mixed,0)).all()
 assert (c.n_effective==c.n_ref+c.n_alt+np.where(c.outcome=='inclusive',c.n_mixed,0)).all()
 assert np.allclose(c.prevalence,c.k/c.n_effective,equal_nan=True)
 assert (c.adequate_support==((c.n_effective>=10)&(c.effective_callability>=.8)).astype(int)).all()
 def write(d,name):d.to_csv(t/name,sep='\t',index=False,na_rep='NA')
 for name in ('exact_marker_counts.tsv','exact_marker_representation.tsv','K13_codon_representation.tsv'):shutil.copy2(src/name,t/name)
 z=zipfile.ZipFile(a.stage18_zip);prefix='Pf22_Stage18_TreatmentEra_v1/'
 meta=pd.read_csv(z.open(prefix+'inputs/metadata_linked_1969.tsv'),sep='\t',dtype={'sample_id':str});assert meta.sample_id.is_unique and len(meta)==1969
 catalogue=pd.read_csv(z.open(prefix+'results/site_catalogue_6320.tsv'),sep='\t');cat=catalogue.set_index('site_id');
 for rr in r[r.gene=='K-13'].itertuples():assert cat.loc[f'{rr.chrom}:{rr.pos}:{rr.ref}:{rr.alt}','amino_acid_change']==rr.marker
 ids=None;records={}
 with gzip.open(src/'markers.vcf.gz','rt') as g:
  for line in g:
   if line.startswith('##'):continue
   pp=line.rstrip().split('\t')
   if line.startswith('#CHROM'):ids=pp[9:];continue
   assert len(pp)==1978 and pp[6]=='PASS';key=(pp[0],int(pp[1]),pp[3],pp[4]);assert key not in records;records[key]=(pp[8].split(':'),pp[9:])
 assert len(ids)==len(set(ids))==1969 and set(ids)==set(meta.sample_id) and len(records)==95
 meta=meta.set_index('sample_id').loc[ids].reset_index();meta['period']=np.select([meta.year_exact<2008,meta.year_exact==2008],['strict_pre_ACT','transition_2008'],default='ACT_era');regions=['Central River','Lower River','North Bank','Upper River','Western'];assert set(meta.region)==set(regions)
 group_rows=[];cons=[]
 for rr in r.itertuples():
  key=(rr.chrom,rr.pos,rr.ref,rr.alt)
  if key not in records:continue
  fmt,values=records[key];gt=[];depth=[]
  for x in values:
   vals=dict(zip(fmt,x.split(':')));gt.append({'0/0':0,'1/1':1,'0/1':2,'1/0':2}.get(vals.get('GT','.').replace('|','/'),-1));dp=vals.get('DP','.');depth.append(int(dp) if dp.isdigit() else -1)
  gt=np.array(gt);depth=np.array(depth)
  for dp in (0,5):
   g=gt.copy();g[(depth<dp)&(dp>0)]=-1
   for period,region,year in [(p,rg,None) for p in ('strict_pre_ACT','transition_2008','ACT_era') for rg in regions]+[('year_region',rg,int(y)) for y,rg in meta[['year_exact','region']].drop_duplicates().itertuples(index=False,name=None)]:
    mask=(meta.region==region)&((meta.period==period) if year is None else (meta.year_exact==year));n=int(mask.sum());x=g[mask];nr,na,nm,nn=[int(np.sum(x==i)) for i in (0,1,2,-1)]; assert nr+na+nm+nn==n
    for outcome in ('pure','inclusive'):
     kk=na+(nm if outcome=='inclusive' else 0);den=nr+na+(nm if outcome=='inclusive' else 0);pr,lo,hi=ci(kk,den);q=den/n if n else np.nan
     group_rows.append(dict(gene=rr.gene,marker=rr.marker,depth=dp,outcome=outcome,period=period,region=region,year=year,n_sampled=n,n_ref=nr,n_alt=na,n_mixed=nm,n_missing=nn,k=kk,n_effective=den,prevalence=pr,wilson95_low=lo,wilson95_high=hi,effective_callability=q,adequate_support=int(den>=10 and q>=.8)))
  if rr.gene=='K-13':cons.append(dict(marker=rr.marker,site_id=f'{rr.chrom}:{rr.pos}:{rr.ref}:{rr.alt}',annotation_in_target_catalogue=cat.loc[f'{rr.chrom}:{rr.pos}:{rr.ref}:{rr.alt}','amino_acid_change'],ref_calls=int((gt==0).sum()),alt_calls=int((gt==1).sum()),mixed_calls=int((gt==2).sum()),missing_calls=int((gt==-1).sum())))
 regional=pd.DataFrame(group_rows);write(regional,'marker_region_year_counts.tsv');write(pd.DataFrame(cons),'K13_exact_annotation_and_GT_check.tsv')
 # exact regional reconciliation, group denominators and allele states
 primary=c[(c.depth==5)&(c.outcome=='pure')&(c.subset=='full_study')].copy();periods=['strict_pre_ACT','transition_2008','ACT_era']; labels=['1966–2001','2008','2014–2022']; colors=[NAVY,BLUE,WINE]
 check=regional[regional.period.isin(periods)].groupby(['marker','depth','outcome','period'])[['n_sampled','n_ref','n_alt','n_mixed','n_missing','k','n_effective']].sum().reset_index().rename(columns={'period':'group'})
 compare=check.merge(c[(c.subset=='full_study')&c.group.isin(periods)],on=['marker','depth','outcome','group'],suffixes=('_a','_b'),validate='one_to_one');assert len(compare)==120
 for col in ['n_sampled','n_ref','n_alt','n_mixed','n_missing','k','n_effective']:assert (compare[col+'_a']==compare[col+'_b']).all()
 write(primary[primary.group.isin(periods+['historical_through_2008','western_historical','western_strict_pre','western_ACT'])],'primary_period_counts.tsv')
 contrasts=[]
 for (marker,depth,outcome,subset),d in c.groupby(['marker','depth','outcome','subset']):
  d=d.set_index('group')
  for name,u,v in [('legacy','historical_through_2008','ACT_era'),('strict','strict_pre_ACT','ACT_era'),('western_legacy','western_historical','western_ACT'),('western_strict','western_strict_pre','western_ACT'),('western_2008_vs_ACT','transition_2008','western_ACT'),('western_pre_vs_2008','western_strict_pre','transition_2008')]:
   x,y=d.loc[u],d.loc[v];contrasts.append(dict(gene=x.gene,marker=marker,depth=depth,outcome=outcome,subset=subset,contrast=name,earlier_k=x.k,earlier_n=x.n_effective,later_k=y.k,later_n=y.n_effective,earlier_p=x.prevalence,later_p=y.prevalence,delta_pp=100*(y.prevalence-x.prevalence),adequate_support=int(x.adequate_support and y.adequate_support)))
 contrasts=pd.DataFrame(contrasts);write(contrasts,'marker_era_contrasts_all_scenarios.tsv')
 markers=r[r.status=='exact_record_present'].marker.tolist();gene=dict(zip(r.marker,r.gene));conventional=[m for m in markers if gene[m]!='K-13'];
 # Fig 1: 2x4 conventional marker era points, with denominators and low-callability open
 fig,axs=plt.subplots(2,4,figsize=(12,6.2),sharey=True);fig.subplots_adjust(hspace=.65,wspace=.22,top=.86,bottom=.14)
 for ax,m in zip(axs.flat,conventional):
  d=primary[primary.marker==m].set_index('group').loc[periods]
  for i,row in enumerate(d.itertuples()):
   ax.errorbar(i,100*row.prevalence,yerr=[[100*max(0,row.prevalence-row.wilson95_low)],[100*max(0,row.wilson95_high-row.prevalence)]],fmt='o',color=colors[i],mfc=colors[i] if row.adequate_support else WHITE,mec=colors[i],capsize=3,ms=6,zorder=3)
   ax.text(i,-.22,f'{row.k}/{row.n_effective}',transform=ax.get_xaxis_transform(),ha='center',fontsize=8,color=GREY,clip_on=False)
  ax.set_title(f'{gene[m]} {m}',fontweight='bold',color=NAVY);ax.set(ylim=(-3,105),xlim=(-.45,2.45),xticks=range(3),xticklabels=['Pre','2008','ACT']);ax.grid(axis='y',alpha=.2);ax.tick_params(axis='x',length=0)
 for ax in axs[:,0]:ax.set_ylabel('Pure ALT prevalence (%)')
 fig.suptitle('Conventional resistance-associated SNPs across treatment periods',fontsize=15,fontweight='bold',color=NAVY);fig.text(.5,.02,'DP ≥5; pointwise Wilson 95% intervals. Labels: ALT / pure-called isolates. Open symbol: insufficient denominator support.',ha='center',fontsize=9);save(fig,f/'10_conventional_marker_era_prevalence')
 # Fig 2: historical actual year + region context pooled per year, no interpolation
 fig,axs=plt.subplots(3,3,figsize=(13,8),sharex=True,sharey=True);fig.subplots_adjust(hspace=.45,wspace=.28,top=.88,bottom=.12)
 for ax,m in zip(axs.flat,conventional+['K189T']):
  d=primary[(primary.marker==m)&primary.group.str.match(r'^year_\d+$')].copy();d['year']=d.group.str[5:].astype(int)
  ax.set_title(f'{gene[m]} {m}',fontweight='bold',color=NAVY);ax.axvspan(2004,2008,color=BLUE,alpha=.13);ax.axvspan(2009,2013,color=LIGHT,alpha=.15);ax.axvline(2008,color=GREY,ls=':',lw=.8)
  for row in d.itertuples():
   col=NAVY if row.year<2008 else BLUE if row.year==2008 else WINE
   if row.n_effective:ax.errorbar(row.year,100*row.prevalence,yerr=[[100*max(0,row.prevalence-row.wilson95_low)],[100*max(0,row.wilson95_high-row.prevalence)]],fmt='o',color=col,mfc=col if row.adequate_support else WHITE,mec=col,ms=3.5,capsize=1.5,lw=.8)
  ax.set(ylim=(-3,105),xlim=(1964,2024),xticks=[1966,1984,2001,2008,2022]);ax.tick_params(axis='x',labelrotation=45);ax.grid(axis='y',alpha=.18)
 for ax in axs[:,0]:ax.set_ylabel('Pure ALT (%)')
 fig.suptitle('Observed sampling-year trajectories',fontsize=15,fontweight='bold',color=NAVY);fig.text(.5,.025,'No fitted trend or interpolation; unequal sample sizes and geography. Open points: n <10 or effective callability <80%.',ha='center');save(fig,f/'11_marker_year_trajectories')
 # Fig 3: matched Western contrast and relatedness screen with support markings
 d=contrasts[(contrasts.depth==5)&(contrasts.outcome=='pure')&(contrasts.contrast=='western_strict')];scenarios=['full_study','full_panel','within_cell_exact','within_cell_1pct'];fig,ax=plt.subplots(figsize=(9,5.8));ys=np.arange(len(markers)); offsets=np.linspace(-.24,.24,4)
 for i,(s,col) in enumerate(zip(scenarios,[NAVY,GREY,BLUE,WINE])):
  dd=d[d.subset==s].set_index('marker').loc[markers];valid=dd.adequate_support.astype(bool);y=ys+offsets[i];ax.scatter(dd.delta_pp[valid],y[valid],s=32,c=col,zorder=3,label=['Full study','PCA panel','Exact screen','≤1% screen'][i]);ax.scatter(dd.delta_pp[~valid],y[~valid],s=32,facecolors=WHITE,edgecolors=col,zorder=3)
 ax.axvline(0,color=GREY,lw=.8);ax.set(yticks=ys,yticklabels=[f'{gene[m]} {m}' for m in markers],xlabel='ACT era minus strict pre-ACT prevalence (percentage points)');ax.invert_yaxis();ax.grid(axis='x',alpha=.2);ax.legend(frameon=False,ncol=2,loc='upper center',bbox_to_anchor=(.5,-.14));ax.set_title('Western region: relatedness-sensitive marker contrasts',fontweight='bold',fontsize=13,color=NAVY);fig.text(.5,-.01,'Open points indicate inadequate support; selected representative subsets are sensitivity analyses, not corrected prevalence.',ha='center',fontsize=8);save(fig,f/'12_western_marker_relatedness_sensitivity')
 # Fig 4: representation matrix, not prevalence; exact marker categories
 fig,ax=plt.subplots(figsize=(9,6));ax.axis('off');ax.set_title('K13 marker representation in recovered PASS SNP records',loc='left',fontsize=14,fontweight='bold',color=NAVY,pad=16)
 for i,row in enumerate(k13.itertuples()):
  col=i//11; y=1-(i%11)*.072; x=.02+col*.51;present=row.n_genomewide_records>0;ax.scatter(x,y,s=75,marker='s',c=WINE if present else LIGHT,transform=ax.transAxes,clip_on=False);ax.text(x+.035,y,row.marker,transform=ax.transAxes,va='center',fontweight='bold');ax.text(x+.16,y,'Record present' if present else 'Not represented',transform=ax.transAxes,va='center',fontsize=8,color=GREY)
 ax.text(.02,.14,'14 validated marker entries: none represented',transform=ax.transAxes,fontweight='bold',color=NAVY);ax.text(.02,.085,'E252Q: exact candidate record present; no ALT detected. K189T: exact record present.',transform=ax.transAxes,fontsize=9);ax.text(.02,.035,'Grey ≠ wild type; record absence is not a genotype or a coverage estimate.',transform=ax.transAxes,fontsize=9,color=GREY);save(fig,f/'13_K13_record_representation')
 # Fig 5: ACT region marker prevalence, no support grey; coherent sequential for prevalence (not divergence)
 d=regional[(regional.period=='ACT_era')&(regional.depth==5)&(regional.outcome=='pure')];mat=d.pivot(index='marker',columns='region',values='prevalence').reindex(index=markers,columns=regions)*100;sup=d.pivot(index='marker',columns='region',values='adequate_support').reindex(index=markers,columns=regions);cmap=LinearSegmentedColormap.from_list('prevalence',[WHITE,WINE]);cmap.set_bad('#E1E5E9');fig,ax=plt.subplots(figsize=(8.2,6.2));img=ax.imshow(mat.where(sup==1),cmap=cmap,vmin=0,vmax=100,aspect='auto')
 for i,m in enumerate(markers):
  for j,rg in enumerate(regions):
   rr=d[(d.marker==m)&(d.region==rg)].iloc[0];ax.text(j,i,f'{rr.prevalence*100:.0f}%\n{rr.k}/{rr.n_effective}' if rr.adequate_support else f'—\n{rr.n_effective}/{rr.n_sampled}',ha='center',va='center',fontsize=8,color=WHITE if rr.adequate_support and rr.prevalence>.65 else DARK)
 ax.set(xticks=range(len(regions)),xticklabels=regions,yticks=range(len(markers)),yticklabels=[f'{gene[m]} {m}' for m in markers]);ax.tick_params(length=0);ax.set_title('ACT-era marker prevalence by region',color=NAVY,fontweight='bold',fontsize=14,pad=14);fig.colorbar(img,ax=ax,shrink=.75,label='Pure ALT prevalence (%)');fig.text(.5,.015,'Grey: insufficient effective denominator (called / sampled shown). Other cells: ALT / pure-called.',ha='center',fontsize=8);save(fig,f/'14_ACT_era_region_prevalence')
 # nuanced K13 exact data and 95% intervals; use separate y scales
 fig,axs=plt.subplots(1,2,figsize=(9,3.7));fig.subplots_adjust(wspace=.38,bottom=.22,top=.8)
 for ax,m in zip(axs,['E252Q','K189T']):
  d=primary[primary.marker==m].set_index('group').loc[periods]
  for i,row in enumerate(d.itertuples()):
   ax.errorbar(i,100*row.prevalence,yerr=[[100*max(0,row.prevalence-row.wilson95_low)],[100*max(0,row.wilson95_high-row.prevalence)]],fmt='o',color=colors[i],mfc=colors[i] if row.adequate_support else WHITE,capsize=4,ms=6);ax.text(i,-.2,f'{row.k}/{row.n_effective}',transform=ax.get_xaxis_transform(),ha='center',fontsize=8)
  ax.set(xticks=range(3),xticklabels=['Pre-ACT','2008','ACT era'],xlim=(-.45,2.45),ylim=(-.2,6) if m=='E252Q' else (-3,100),ylabel='Pure ALT prevalence (%)');ax.set_title(m+(' · WHO candidate' if m=='E252Q' else ' · not validated/candidate'),fontweight='bold',color=NAVY,fontsize=10);ax.grid(axis='y',alpha=.2)
 fig.suptitle('K13 exact-marker observations',fontweight='bold',color=NAVY,fontsize=14);fig.text(.5,.015,'Different y-axis scales; intervals are pointwise Wilson 95%. No estimate for unrepresented codons.',ha='center',fontsize=8);save(fig,f/'15_K13_exact_marker_prevalence')
 # Verify K13 counts against the original 22-gene results on common groups.
 original=pd.read_csv(z.open(prefix+'results/all22_group_counts.tsv.gz'),sep='\t',compression='gzip')
 smap={'Pf3D7_13_v3:1726244:C:G':'E252Q','Pf3D7_13_v3:1726432:T:G':'K189T'}
 original=original[original.site_id.isin(smap)].copy();original['marker']=original.site_id.map(smap);original['depth']=original.depth.map({'GT_recorded':0,'GT_DP5':5})
 common=c[(c.gene=='K-13')&(c.outcome=='pure')].merge(original,on=['marker','subset','group','depth'],suffixes=('_b','_a'),validate='one_to_one');assert len(common)==248
 for x,y in [('n_sampled_b','n_sampled_a'),('n_ref','n_ref_only'),('n_alt','n_alt_only'),('n_mixed_b','n_mixed_a'),('n_missing','n_missing_or_excluded')]:assert (common[x]==common[y]).all()
 write(common[['marker','subset','group','depth','site_id','n_sampled_b','n_sampled_a','n_ref','n_ref_only','n_alt','n_alt_only','n_mixed_b','n_mixed_a','n_missing','n_missing_or_excluded']],'K13_cross_source_count_check.tsv')
 info={'status':'COMPLETED_STAGE18B_CONDITIONAL_MARKER_ANALYSIS','n_samples':len(ids),'n_export_records':len(records),'n_exact_marker_rows':len(c),'regional_count_reconciliations':len(compare)*7,'figures':6,'K13_cross_source_count_rows':len(common),'K13_cross_source_scalar_checks':len(common)*5,'scope':'Exact SNP calls only; no all-sites coverage, full haplotype, CNV, or causal selection inference','software':{'python':sys.version.split()[0],'numpy':np.__version__,'pandas':pd.__version__,'matplotlib':matplotlib.__version__}}
 (o/'STATUS.json').write_text(json.dumps(info,indent=2)); print(info)
if __name__=='__main__':main()
