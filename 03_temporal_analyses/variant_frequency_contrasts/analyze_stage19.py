from pathlib import Path
import zipfile, pandas as pd, numpy as np
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
import argparse
P=argparse.ArgumentParser();P.add_argument('--project',type=Path,default=Path.home()/'Documents/non_conventional_manuscript/plasmodium');P.add_argument('--out',type=Path,required=True);a=P.parse_args();root=a.project;out=a.out
for x in ['tables','figures']: (out/x).mkdir(parents=True,exist_ok=True)
T=out/'tables'; F=out/'figures'; navy='#183B65';sky='#6FA6CF';wine='#87354C';grey='#606B78';light='#B5BDC6'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'svg.fonttype':'none','figure.facecolor':'white','axes.facecolor':'white','text.color':'#222222','axes.labelcolor':'#222222'})
def read(z,s):
 n=next(n for n in z.namelist() if n.endswith('/'+s)); return pd.read_csv(z.open(n),sep='\t',compression='gzip' if s.endswith('.gz') else None,low_memory=False)
def save(d,n):d.to_csv(T/n,sep='\t',index=False)
def figsave(fig,n):
 for ext in ['png','pdf','svg']:fig.savefig(F/(n+'.'+ext),dpi=300,bbox_inches='tight')
 plt.close(fig)
z=zipfile.ZipFile(root/'Pf22_Stage18_TreatmentEra_v1.zip');d=read(z,'all22_era_contrasts.tsv.gz');cat=read(z,'site_catalogue_6320.tsv');den=read(z,'sample_denominators.tsv'); assert cat.site_id.is_unique and len(cat)==6320
miss='NON_SYNONYMOUS_CODING'; syn='SYNONYMOUS_CODING'; contrasts=['legacy_era','strict_era','western_legacy','western_strict']; ns={'legacy_era':(322,1647),'strict_era':(244,1647),'western_legacy':(169,643),'western_strict':(91,643)}
# Tests over complete eligible missense family per contrast, not only post-only discovery subset.
base=d[(d.depth=='GT_DP5')&(d.outcome=='pure')&(d.subset=='full_study')&d.contrast.isin(contrasts)].copy();base=base.merge(cat[['site_id','gene_id','chrom','pos','ref','alt']],on='site_id',validate='many_to_one');results=[];summ=[]; matched=[]
for c in contrasts:
 b=base[base.contrast==c].copy(); m=b[(b.effect==miss)&b.eligible].copy();m['fisher_p']=[fisher_exact([[int(k0),int(n0-k0)],[int(k1),int(n1-k1)]])[1] for k0,n0,k1,n1 in zip(m.k_earlier,m.n_earlier,m.k_later,m.n_later)];m['BH_q']=multipletests(m.fisher_p,method='fdr_bh')[1];m['test_family_n']=len(m);m['historical_zero_cp95_upper']=np.where(m.k_earlier==0,1-np.power(.05,1/m.n_earlier),np.nan);m['zero_if_later_rate'] = np.power(1-m.p_later,m.n_earlier)
 # zero diagnostic only meaningful when earlier k=0; independent-sampling heuristic
 m.loc[m.k_earlier!=0,'zero_if_later_rate']=np.nan
 for depth,outcome,tag in [('GT_recorded','inclusive','recorded_carrier'),('GT_DP5','inclusive','DP5_carrier')]:
  x=d[(d.contrast==c)&(d.subset=='full_study')&(d.depth==depth)&(d.outcome==outcome)][['site_id','k_earlier','n_earlier','k_later','n_later','adequate_support']];m=m.merge(x.rename(columns={k:f'{tag}_{k}' for k in x.columns if k!='site_id'}),on='site_id',validate='one_to_one')
 for sub in ['full_panel','within_cell_exact','within_cell_1pct']:
  x=d[(d.contrast==c)&(d.subset==sub)&(d.depth=='GT_DP5')&(d.outcome=='pure')][['site_id','k_earlier','n_earlier','k_later','n_later','delta_pp','adequate_support','eligible']];m=m.merge(x.rename(columns={k:f'{sub}_{k}' for k in x.columns if k!='site_id'}),on='site_id',validate='one_to_one')
 m['later_only_pure']=(m.k_earlier==0)&(m.k_later>=5);m['later_only_supported']=m.later_only_pure&(m.recorded_carrier_k_earlier==0)&m.recorded_carrier_adequate_support&m.DP5_carrier_adequate_support
 m['screen_direction_agrees']=m.within_cell_1pct_adequate_support&(np.sign(m.delta_pp)==np.sign(m.within_cell_1pct_delta_pp));m['screen_later_only_supported']=m.within_cell_1pct_adequate_support&(m.within_cell_1pct_k_earlier==0)&(m.within_cell_1pct_k_later>=5)
 results.append(m);summ.append(dict(contrast=c,tested_missense=len(m),BH_lt_005=int((m.BH_q<.05).sum()),pure_later_only=int(m.later_only_pure.sum()),supported_later_only=int(m.later_only_supported.sum()),supported_later_only_BH_lt_005=int((m.later_only_supported&(m.BH_q<.05)).sum()),supported_later_only_screen_direction=int((m.later_only_supported&m.screen_direction_agrees).sum()),supported_later_only_screen_detection=int((m.later_only_supported&m.screen_later_only_supported).sum())))
 # matched synonym comparator, prespecified deterministic same gene, pooled MAF within .02, effective callability by era within .10; with replacement, descriptive only.
 n0,n1=ns[c]
 b=b[b.eligible & b.effect.isin([miss,syn])].copy();freq=(b.k_earlier+b.k_later)/(b.n_earlier+b.n_later);b['maf']=np.minimum(freq,1-freq);b['c0']=b.n_earlier/n0;b['c1']=b.n_later/n1
 for _,r in b[b.effect==miss].iterrows():
  s=b[(b.effect==syn)&(b.gene_id==r.gene_id)&((b.maf-r.maf).abs()<=.02)&((b.c0-r.c0).abs()<=.10)&((b.c1-r.c1).abs()<=.10)].copy()
  if s.empty:continue
  s['distance']=(s.maf-r.maf).abs()/.02+(s.c0-r.c0).abs()/.10+(s.c1-r.c1).abs()/.10;v=s.sort_values(['distance','site_id']).iloc[0];matched.append(dict(contrast=c,gene_symbol=r.gene_symbol,missense_site=r.site_id,synonymous_site=v.site_id,missense_maf=r.maf,synonymous_maf=v.maf,missense_c0=r.c0,synonymous_c0=v.c0,missense_c1=r.c1,synonymous_c1=v.c1,missense_delta_pp=r.delta_pp,synonymous_delta_pp=v.delta_pp))
r=pd.concat(results,ignore_index=True);s=pd.DataFrame(summ);save(r,'01_all_eligible_missense_exact_tests.tsv');save(s,'02_screen_summary.tsv');m=pd.DataFrame(matched);save(m,'03_synonymous_matched_pairs.tsv');ms=m.groupby('contrast').agg(matched_missense=('missense_site','size'),unique_synonymous=('synonymous_site','nunique'),median_abs_missense=('missense_delta_pp',lambda x:abs(x).median()),median_abs_synonymous=('synonymous_delta_pp',lambda x:abs(x).median())).reset_index();save(ms,'04_synonymous_comparison_summary.tsv')
# Complete original Figure 3C label audit (gene name + AA only; old coordinate keys unavailable; do not imply exact allele continuity).
old='ATP4:L475I ATP4:S20R ATP4:S28G ATP6:V4I ATP6:Y40F Coronin:A263S DGK1:S78G GCH-1:E149D GCH-1:E38K GCH-1:K116I MDR2:I794M MDR2:K188N MFS1_(MDT):I381M MRP1:S1144A MRP2:C351Y MRP2:N1976S MRP2:N676I MRP2:S293N NHE:I991L NHE:N1183K NHE:N894D PI4KB:E252A PI4KB:K184T PX1:E1023G PX1:K281Q PX1:T736K UBP-1:D431N UBP-1:F2928Y UBP-1:K1686E UBP-1:N714S UBP-1:S1103L tetQ:V257A'.split();old25='UBP-1:I2790M ATP6:D443N MDR7_(ABCB7):H6Y PX1:L1570V ATP4:N504S NFS1:N24H UBP-1:M2256T UBP-1:N719S AP2-MU:L204F UBP-1:N489D MDR2:N245S UBP-1:M1150I MRP2:S796A ATP4:D1116G NHE:N146S NFS1:S44C AP2-MU:K199T MRP2:S734N PANK1:Y470H ATP4:G1128R MRP2:H1048Y MRP2:K1842I ATP4:Q1081K UBP-1:R2238K MDR2:F423Y'.split()
print(cat.gene_symbol.unique());
def reconcile(labels,outname):
 rows=[]
 for item in labels:
  g,aa=item.replace('_',' ').split(':');q=cat[(cat.gene_symbol==g)&(cat.amino_acid_change==aa)]
  row=dict(old_gene=g,old_AA=aa,n_current_label_matches=len(q),label_match_status='unique_label_match_not_coordinate_verified' if len(q)==1 else ('not_found' if q.empty else 'ambiguous'))
  if len(q)==1:
   key=q.site_id.iloc[0]; row['site_id']=key
   for c in contrasts:
    x=base[(base.site_id==key)&(base.contrast==c)].iloc[0]; y=r[(r.site_id==key)&(r.contrast==c)];
    for col in ['k_earlier','n_earlier','k_later','n_later','delta_pp','adequate_support','eligible']:row[c+'_'+col]=x[col]
    if len(y):
     for col in ['BH_q','later_only_supported','screen_direction_agrees','within_cell_1pct_delta_pp']:row[c+'_'+col]=y.iloc[0][col]
  rows.append(row)
 t=pd.DataFrame(rows);save(t,outname);return t
old_a=reconcile(old,'05_legacy_Fig3C_label_reconciliation.tsv');old_b=reconcile(old25,'06_legacy_Table1_label_reconciliation.tsv')
# Regional prevalence for supported post-only discoveries, all years in ACT era. Restrict displayed zero to supported denominators; explicitly mark inadequate cells.
sel=r[(r.contrast=='legacy_era')&r.later_only_supported].copy().sort_values(['gene_symbol','amino_acid_change','site_id']);save(sel,'07_later_only_supported_catalogue.tsv')
z5=zipfile.ZipFile(root/'Pf22_Stage5_v2_results.zip');reg=read(z5,'all22_site_year_region_carrier_descriptive.tsv.gz');reg=reg[(reg.scenario=='GT_DP5')&(reg.year>=2014)].copy();reg['site_id']=reg.chrom+':'+reg.pos.astype(str)+':'+reg.ref+':'+reg.alt
rg=reg[reg.site_id.isin(sel.site_id)].groupby(['site_id','region'],as_index=False)[['n_samples','n_ref_only','n_alt_only','n_mixed','n_missing_or_excluded']].sum();rg['n']=rg.n_ref_only+rg.n_alt_only;rg['k']=rg.n_alt_only;rg['p']=rg.k/rg.n.replace(0,np.nan);rg['supported']=(rg.n>=10)&(rg.n/rg.n_samples>=.8);rg=rg.merge(sel[['site_id','gene_symbol','amino_acid_change','BH_q']],on='site_id',validate='many_to_one');save(rg,'08_later_only_ACT_region_counts.tsv');
# check totals against Stage18
chk=rg.groupby('site_id')[['n','k']].sum().join(sel.set_index('site_id')[['n_later','k_later']]);assert (chk.n==chk.n_later).all() and (chk.k==chk.k_later).all()
regions=['Western','North Bank','Lower River','Central River','Upper River']; cmap=LinearSegmentedColormap.from_list('prevalence',['#FFFFFF',wine]); vmax=max(.05,rg.loc[rg.supported,'p'].max());norm=Normalize(0,vmax)
# all candidates atlas, page splits preserve readable labels. count annotated alongside dots;
for page,start in enumerate(range(0,len(sel),24),1):
 sub=sel.iloc[start:start+24];fig,ax=plt.subplots(figsize=(10,max(4,1.8+len(sub)*.36)));ax.set_xlim(-.5,4.85);ax.set_ylim(len(sub)-.45,-.55);ax.set_xticks(range(5),regions);ax.xaxis.tick_top();ax.set_yticks(range(len(sub)),[f'{g} {aa}' for g,aa in zip(sub.gene_symbol,sub.amino_acid_change)]);ax.spines[['left','bottom']].set_visible(False);ax.tick_params(length=0);ax.grid(False)
 for i,(_,v) in enumerate(sub.iterrows()):
  if i%2==0:ax.axhspan(i-.5,i+.5,color='#F4F5F7',zorder=0)
  for j,region in enumerate(regions):
   x=rg[(rg.site_id==v.site_id)&(rg.region==region)].iloc[0]
   if not x.supported:ax.scatter(j-.13,i,marker='x',s=30,color=grey);ax.text(j+.02,i,f'{x.k}/{x.n}',va='center',fontsize=7,color=grey)
   else:
    ax.scatter(j-.13,i,s=12+min(250,5*x.k),facecolor=cmap(norm(x.p)),edgecolor=navy,linewidth=.6);ax.text(j+.02,i,f'{x.k}/{x.n}',va='center',fontsize=7)
 fig.suptitle(f'ACT-era regional distribution of later-only detected missense SNPs ({page})',x=.02,ha='left',fontsize=12,fontweight='bold',color=navy);fig.text(.02,.012,'DP≥5 pure calls; k/n shown. Bubble area increases with ALT counts; × = <80% effective callability or n<10.\nEarlier recorded inclusive carriers = 0; both pooled era denominators meet support. Not evidence of de novo emergence.',fontsize=8);fig.colorbar(plt.cm.ScalarMappable(norm=norm,cmap=cmap),ax=ax,fraction=.028,pad=.02,label='Pure ALT fraction');fig.subplots_adjust(top=.86,bottom=.14,left=.24);figsave(fig,f'01_later_only_regional_bubbles_{page:02d}')
# prevalence contrast scatter (nominal per-site CI in tables; plot descriptive strength only).
fig,axs=plt.subplots(1,2,figsize=(10,4.1),sharex=True,sharey=True)
for ax,c in zip(axs,['legacy_era','western_strict']):
 q=r[r.contrast==c];ax.scatter(q.p_earlier*100,q.p_later*100,color=light,s=18,alpha=.75,label='Other eligible missense');f=q[q.BH_q<.05];ax.scatter(f.p_earlier*100,f.p_later*100,color=wine,s=24,alpha=.9,label='BH q<0.05');p=q[q.later_only_supported];ax.scatter(p.p_earlier*100,p.p_later*100,facecolors='none',edgecolors=navy,s=36,label='Later-only detected');ax.plot([0,100],[0,100],ls='--',color=grey,lw=.8);ax.set_title(('Historical through 2008 vs ACT era' if c=='legacy_era' else 'Western, strict pre-ACT vs ACT era')+f'\n{len(q)} eligible missense SNPs',loc='left',fontsize=10);ax.set_xlabel('Earlier pure ALT (%)');ax.set_xlim(-3,103);ax.set_ylim(-3,103)
axs[0].set_ylabel('Later pure ALT (%)');axs[1].legend(loc='lower right',fontsize=7,frameon=False);fig.text(.02,.01,'Exploratory Fisher tests; BH across all eligible missense SNPs per contrast. Unadjusted for shared ancestry or source batch.',fontsize=8);fig.tight_layout(rect=(0,.045,1,1));figsave(fig,'02_era_missense_contrasts')
fig,ax=plt.subplots(figsize=(8,4));cs=contrasts;pos=np.arange(len(cs));ax.bar(pos-.18,ms.set_index('contrast').reindex(cs).median_abs_missense,.34,label='Missense',color=wine);ax.bar(pos+.18,ms.set_index('contrast').reindex(cs).median_abs_synonymous,.34,label='Matched synonymous',color=sky);ax.set_xticks(pos,['Legacy pooled','Strict pooled','Western legacy','Western strict']);ax.set_ylabel('Median absolute prevalence difference (pp)');ax.legend(frameon=False);ax.set_title('Descriptive matched synonymous comparison',loc='left',color=navy,fontweight='bold');fig.text(.02,.015,'Same gene; pooled MAF and era callability matched with replacement. Not a selection test; linkage and shared isolates remain.',fontsize=8);fig.tight_layout(rect=(0,.05,1,1));figsave(fig,'03_matched_synonymous_comparison')
print(s.to_string(index=False));print(ms.to_string(index=False));print('Old labels',old_a.label_match_status.value_counts().to_dict(),old_b.label_match_status.value_counts().to_dict());print('Top supported later-only',sel.sort_values('delta_pp',ascending=False)[['gene_symbol','amino_acid_change','k_earlier','n_earlier','k_later','n_later','BH_q','zero_if_later_rate','screen_direction_agrees']].head(12).to_string(index=False));print('Strict Western top signals',r[(r.contrast=='western_strict')&(r.BH_q<.05)].sort_values('BH_q')[['gene_symbol','amino_acid_change','k_earlier','n_earlier','k_later','n_later','BH_q','within_cell_1pct_delta_pp','screen_direction_agrees']].head(15).to_string(index=False))
# A compact replacement for old Table 1: union of variants with exploratory q<.05 across the four declared comparison families.
keys=r.loc[r.BH_q<.05,'site_id'].unique();short=base[base.site_id.isin(keys)].copy();short=short.merge(r[['site_id','contrast','fisher_p','BH_q','within_cell_1pct_delta_pp','screen_direction_agrees','later_only_supported']],on=['site_id','contrast'],how='left',validate='one_to_one');save(short,'09_variant_interest_shortlist_all_contrasts.tsv')
# Show original historical strata and pooled contemporary cohort side by side. Explicitly categorical, not fitted lines.
g=read(z,'all22_group_counts.tsv.gz');groups=['1966–1971 Western','1984–1990 North Bank','2001–2008 Western','ACT_era'];labels=['1966–71\nWest Coast','1984–90\nNorth Bank','2001–08\nWest Coast','2014–22\nAll regions'];choices=[('MFS1 (MDT)','I381M'),('PI4KB','H24L'),('MRP2','D1956N'),('MRP1','F1390I')];chosen=[]
from statsmodels.stats.proportion import proportion_confint
fig,axs=plt.subplots(2,2,figsize=(10.5,7.2));
for ax,(gene,aa) in zip(axs.ravel(),choices):
 key=cat.loc[(cat.gene_symbol==gene)&(cat.amino_acid_change==aa),'site_id'];assert len(key)==1;key=key.iloc[0];q=g[(g.site_id==key)&(g.subset=='full_study')&(g.depth=='GT_DP5')&g.group.isin(groups)].set_index('group').reindex(groups).reset_index();q['n']=q.n_ref_only+q.n_alt_only;q['k']=q.n_alt_only;q['p']=q.k/q.n;q['supported']=(q.n>=10)&(q.n/q.n_sampled>=.8);q['gene_symbol']=gene;q['amino_acid_change']=aa;lo,hi=proportion_confint(q.k,q.n,alpha=.05,method='wilson');q['lo']=lo;q['hi']=hi;chosen.append(q)
 for i,x in q.iterrows():
  col=navy if i<3 else wine;col=col if x.supported else grey
  if x.n>0:ax.errorbar(i,x.p*100,yerr=[[max(0,(x.p-x.lo)*100)],[max(0,(x.hi-x.p)*100)]],fmt='o',mfc=col if x.supported else 'white',mec=col,ecolor=col,capsize=3,ms=6);ax.annotate(f'{int(x.k)}/{int(x.n)}',(i,x.hi*100),xytext=(0,5),textcoords='offset points',ha='center',fontsize=8,color=col)
 ax.set_xticks(range(4),labels,fontsize=8);ax.set_xlim(-.45,3.45);ax.set_ylim(0,min(110,max(8,float(q.hi.max())*100*1.20+1)));ax.set_title(f'{gene} {aa}',loc='left',fontweight='bold',color=navy);ax.set_ylabel('Pure ALT (%)');ax.axvspan(2.5,3.45,color='#F8F0F2',zorder=-2)
fig.suptitle('Selected variant prevalence across the original historical strata and ACT era',x=.025,ha='left',fontweight='bold',color=navy,fontsize=13);fig.text(.025,.012,'DP≥5 pure genotypes; nominal 95% Wilson intervals and ALT/called counts. Categorical sampling groups, not continuous time.\nOpen marker = inadequate support. Examples selected from exploratory contrast results, not validated resistance mutations.',fontsize=8);fig.tight_layout(rect=(0,.055,1,.94));figsave(fig,'04_selected_historical_strata');save(pd.concat(chosen),'10_selected_historical_stratum_counts.tsv')
meta=read(z,'metadata_linked_1969.tsv');assert len(meta)==1969 and meta.sample_id.is_unique;meta['era']=np.where(meta.year_exact<2008,'1966–2001',np.where(meta.year_exact==2008,'2008','2014–2022'));t=pd.crosstab(meta.region,meta.era).reindex(index=regions,columns=['1966–2001','2008','2014–2022'],fill_value=0);save(t.reset_index(),'11_region_era_sample_counts.tsv')
# Calendar-year counts use grouped bars (stacked regions) with true gaps.
yr=pd.crosstab(meta.year_exact,meta.region).reindex(index=range(1966,2023),columns=regions,fill_value=0);fig,ax=plt.subplots(figsize=(11,4.2));bottom=np.zeros(len(yr));colors=[navy,sky,grey,wine,light]
for reg,col in zip(regions,colors):ax.bar(yr.index,yr[reg],bottom=bottom,width=.83,label=reg,color=col);bottom+=yr[reg].to_numpy()
ax.axvline(2008,color=wine,ls='--',lw=1);ax.annotate('2008: AL implementation',(2008,470),xytext=(-8,0),textcoords='offset points',ha='right',color=wine,fontsize=9);ax.set_xlim(1964.5,2023.5);ax.set_ylabel('Isolates sampled');ax.set_xlabel('Calendar year');ax.legend(ncol=3,frameon=False,loc='upper left');ax.set_title('Study sampling across The Gambia, 1966–2022 (n=1,969)',loc='left',color=navy,fontweight='bold');fig.tight_layout();figsave(fig,'05_sampling_year_region')
global5=read(z5,'all22_site_global_carrier_descriptive.tsv.gz');global5=global5[global5.scenario=='GT_recorded'];assert len(global5)==6320;global5['gene']=global5.gene_symbol;counts=global5.groupby('gene').agg(gene_supported=('gene','size'),observed_ALT=('n_alt_carrier',lambda x:(x>0).sum()),observed_ALT_5=('n_alt_carrier',lambda x:(x>=5).sum())).reset_index().sort_values('gene_supported',ascending=False);save(counts,'12_all22_variant_landscape.tsv');fig,ax=plt.subplots(figsize=(9.8,5));xx=np.arange(len(counts));ax.bar(xx-.24,counts.gene_supported,.24,color=light,label='Gene-supported records');ax.bar(xx,counts.observed_ALT,.24,color=sky,label='≥1 recorded ALT carrier');ax.bar(xx+.24,counts.observed_ALT_5,.24,color=wine,label='≥5 recorded ALT carriers');ax.set_xticks(xx,counts.gene,rotation=55,ha='right',fontsize=8);ax.set_ylabel('Distinct SNP records');ax.set_title('Variant representation across 22 candidate genes',loc='left',fontweight='bold',color=navy);ax.legend(frameon=False);fig.text(.02,.012,'Recorded GT; inclusive carrier = pure ALT or mixed GT. Catalogue representation is not whole-gene callability.',fontsize=8);fig.tight_layout(rect=(0,.04,1,1));figsave(fig,'06_all22_variant_landscape')
