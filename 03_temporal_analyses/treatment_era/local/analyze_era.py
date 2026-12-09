#!/usr/bin/env python3
"""Policy-period descriptive analysis, not individual drug exposure or causal inference."""
import argparse,gzip,json,zipfile,re
from pathlib import Path
import pandas as pd,numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap,TwoSlopeNorm
from integrate_target_prevalence import scan,table,KEY
from select_representatives import NAVY,BLUE,WINE,GREY,LIGHT,save
ROOT=Path(__file__).resolve().parents[1]
VALIDATED='F446I N458Y C469Y M476I Y493H G533S R539T I543T P553L R561H P574L C580Y R622I A675V'.split();CANDIDATE='E252Q P441L C469F N537I G538V V568G'.split()
CONTRASTS={'legacy_era':('historical_through_2008','ACT_era'),'strict_era':('strict_pre_ACT','ACT_era'),'western_legacy':('western_historical','western_ACT'),'western_strict':('western_strict_pre','western_ACT'),'western_transition_vs_ACT':('transition_2008','western_ACT'),'western_pre_vs_transition':('western_strict_pre','transition_2008')}
SUBS=['full_study','full_panel','within_cell_exact','within_cell_1pct']
CAT=['both_detected','earlier_only_detected','later_only_detected','neither_detected','insufficient_support']
def wilson(k,n):
    p=np.divide(k,n,out=np.full(np.shape(k),np.nan),where=n>0);nn=np.where(n>0,n,np.nan);z=1.95996398454;a=(p+z*z/(2*nn))/(1+z*z/nn);b=z*np.sqrt(p*(1-p)/nn+z*z/(4*nn**2))/(1+z*z/nn);return p,np.maximum(0,a-b),np.minimum(1,a+b)
def write(d,p):d.to_csv(p,sep='\t',index=False,float_format='%.8g')
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--project',type=Path,required=True);ap.add_argument('--out',type=Path,required=True);a=ap.parse_args();base=a.project;out=a.out;out.mkdir(parents=True,exist_ok=False);fig=out/'figures';fig.mkdir()
    with zipfile.ZipFile(base/'Pf22_Stage5_v2_results.zip') as z:s5=table(z,'all22_site_global_carrier_descriptive.tsv.gz')
    with zipfile.ZipFile(base/'Pf22_Stage1_QC_results.zip') as z:meta=table(z,'metadata_linked_1969.tsv')
    v,m,mats=scan(base/'Pf22_results_v2.zip',s5,meta);v=v.reset_index(drop=True);v['site_id']=v[KEY].astype(str).agg(':'.join,axis=1);write(v,out/'site_catalogue_6320.tsv');print('Validated 37,920 genotype-state counts',flush=True)
    yr=m.year_exact.to_numpy();west=m.region.eq('Western').to_numpy();h=yr<=2008;pre=yr<2008;post=yr>=2014;tr=yr==2008
    g={'historical_through_2008':h,'strict_pre_ACT':pre,'ACT_era':post,'western_historical':west&h,'western_strict_pre':west&pre,'western_ACT':west&post,'transition_2008':tr,'1966–1971 Western':west&(yr<=1971),'1984–1990 North Bank':m.region.eq('North Bank').to_numpy()&h,'2001–2008 Western':west&(yr>=2001)&h};g.update({f'year_{y}':yr==y for y in sorted(set(yr))});g.update({f'western_year_{y}':west&(yr==y) for y in sorted(set(yr[west]))});assert [g[k].sum() for k in list(g)[:7]]==[322,244,1647,169,91,643,78]
    ass=pd.read_csv(ROOT/'inputs/representative_assignments.tsv',sep='\t',dtype={'sample_id':str});ass=ass[ass.cohort.eq('all_years')];assert set(ass.sample_id)<=set(m.sample_id);keeps={'full_study':np.ones(len(m),bool)}
    for sub in SUBS[1:]:
        ids=ass.loc[ass.scenario.eq(sub)&ass.retained.eq(1),'sample_id'];assert ids.is_unique;keeps[sub]=m.sample_id.isin(ids).to_numpy();assert keeps[sub].sum()==len(ids)
    cache={};denoms=[];gene_groups=v.groupby('gene_symbol').indices
    with gzip.open(out/'all22_group_counts.tsv.gz','wt',encoding='utf8',compresslevel=3) as f:
        first=True
        for sub,keep in keeps.items():
            for name,mask in g.items():
                if sub!='full_study' and name.startswith(('year_','western_year_')):continue
                mask=mask&keep;n=int(mask.sum());denoms.append((sub,name,n))
                for depth,mat in mats.items():
                    b=mat[:,mask];r,k,mix=[(b==i).sum(1) for i in (1,2,3)];cache[sub,name,depth]=(n,r,k,mix)
                    pd.DataFrame({'site_id':v.site_id,'subset':sub,'group':name,'depth':depth,'n_sampled':n,'n_ref_only':r,'n_alt_only':k,'n_mixed':mix,'n_missing_or_excluded':n-r-k-mix}).to_csv(f,sep='\t',index=False,header=first);first=False
    write(pd.DataFrame(denoms,columns=['subset','group','n_sampled']),out/'sample_denominators.tsv');print('Group counts complete',flush=True)
    summary=[];gs=[];primary={};sensitivity={}
    with gzip.open(out/'all22_era_contrasts.tsv.gz','wt',encoding='utf8',compresslevel=3) as ff:
        first=True
        for name,(g1,g2) in CONTRASTS.items():
            for depth in mats:
                for outcome in ['pure','inclusive']:
                    for sub in SUBS:
                        aa,bb=[cache[sub,gg,depth] for gg in (g1,g2)];nn=[];kk=[];fr=[];lo=[];hi=[];rates=[]
                        for n,r,k,mix in (aa,bb):
                            den=r+k+(mix if outcome=='inclusive' else 0);num=k+(mix if outcome=='inclusive' else 0);p,l,u=wilson(num,den);nn.append(den);kk.append(num);fr.append(p);lo.append(l);hi.append(u);rates.append(den/n if n else np.zeros(len(v)))
                        n1,n2=nn;k1,k2=kk;p1,p2=fr;rate=np.minimum(*rates);support=(rate>=.8)&(np.minimum(n1,n2)>=10);variable=(k1+k2>=5)&(n1+n2-k1-k2>=5);ok=support&variable;strict=(rate>=.9)&(np.minimum(n1,n2)>=10)&variable;delta=100*(p2-p1)
                        det=np.select([~support,(k1>0)&(k2>0),(k1>0)&(k2==0),(k1==0)&(k2>0)],['insufficient_support','both_detected','earlier_only_detected','later_only_detected'],default='neither_detected')
                        t=v[['site_id','gene_symbol','effect','amino_acid_change']].copy().assign(contrast=name,depth=depth,outcome=outcome,subset=sub,n_earlier=n1,k_earlier=k1,p_earlier=p1,earlier_lo=lo[0],earlier_hi=hi[0],n_later=n2,k_later=k2,p_later=p2,later_lo=lo[1],later_hi=hi[1],delta_pp=delta,min_effective_callability=rate,adequate_support=support,eligible=ok,eligible90=strict,detection=det)
                        t.to_csv(ff,sep='\t',index=False,header=first,float_format='%.7g');first=False
                        for gene,ix in gene_groups.items():
                            q=ix[ok[ix]];gs.append(dict(contrast=name,depth=depth,outcome=outcome,subset=sub,gene=gene,n_sites=len(ix),n_adequate=int(support[ix].sum()),n_eligible=len(q),n_eligible90=int(strict[ix].sum()),median_delta_pp=np.median(delta[q]) if len(q) else np.nan,**{x:int((det[ix]==x).sum()) for x in CAT}))
                        summary.append(dict(contrast=name,depth=depth,outcome=outcome,subset=sub,n_earlier=aa[0],n_later=bb[0],n_adequate=int(support.sum()),n_eligible=int(ok.sum()),n_eligible90=int(strict.sum()),n_missense_eligible=int((ok&v.effect.eq('NON_SYNONYMOUS_CODING')).sum()),**{x:int((det==x).sum()) for x in CAT}))
                        if depth=='GT_DP5' and outcome=='pure':
                            sensitivity[name,sub]=t
                            if sub=='full_study':primary[name]=t
    s=pd.DataFrame(summary);genesum=pd.DataFrame(gs);write(s,out/'contrast_summary.tsv');write(genesum,out/'gene_summary.tsv');write(pd.concat([t[t.eligible] for t in primary.values()]),out/'primary_eligible_sites.tsv');print(s.query("depth=='GT_DP5' and outcome=='pure' and subset=='full_study'").to_string(index=False),flush=True)
    sens=[]
    def compare(name,label,a,b):
        ok=a.eligible&b.eligible;d=b.delta_pp-a.delta_pp;sens.append(dict(contrast=name,comparison=label,n_common=int(ok.sum()),median_abs_shift_pp=float(abs(d[ok]).median()),n_shift_ge5pp=int((ok&(abs(d)>=5)).sum())))
    for name in CONTRASTS:
        for sub in SUBS[1:]:
            ref='full_study' if sub=='full_panel' else 'full_panel';compare(name,ref+' vs '+sub,sensitivity[name,ref],sensitivity[name,sub])
    for aa,bb in [('legacy_era','strict_era'),('western_legacy','western_strict')]:compare(aa,'including vs excluding 2008',primary[aa],primary[bb])
    write(pd.DataFrame(sens),out/'sensitivity_common_support.tsv')
    # figures
    f,ax=plt.subplots(figsize=(11,4.2));years=sorted(set(yr));ax.bar(years,[int(((yr==y)&pre).sum()) for y in years],color=NAVY,width=.8,label='Pre-implementation samples');ax.bar(years,[int(((yr==y)&post).sum()) for y in years],color=WINE,width=.8,label='Established ACT era');ax.bar([2008],[int(tr.sum())],color=BLUE,width=.8,label='2008 implementation year');ax.axvspan(2008.5,2013.5,color=LIGHT,alpha=.22);ax.axvline(2008,color=GREY,ls='--');ax.text(2011,400,'No samples\n2009–2013',ha='center',fontsize=9);ax.set(xlabel='Collection year',ylabel='Isolates',title='Sampling through antimalarial treatment-policy periods');ax.legend(frameon=False,loc='upper left');save(f,fig,'01_sampling_policy_timeline')
    f,axs=plt.subplots(2,2,figsize=(9,8),sharex=True,sharey=True)
    for ax,name in zip(axs.flat,list(CONTRASTS)[:4]):
        q=primary[name].query('eligible');ax.scatter(q.p_earlier*100,q.p_later*100,c=NAVY,alpha=.55,s=17,linewidths=0);ax.plot([0,100],[0,100],color=GREY,ls='--',lw=.9);ax.set(title=f'{name.replace("_"," ").title()}\n{len(q)} eligible sites',xlabel='Earlier prevalence (%)',ylabel='Later prevalence (%)',xlim=(-3,103),ylim=(-3,103))
    f.suptitle('Observed DP5 pure-ALT prevalence across policy periods');f.tight_layout();save(f,fig,'02_era_prevalence_scatter')
    cmap=LinearSegmentedColormap.from_list('Pf22',[BLUE,'#FFFFFF',WINE]);cmap.set_bad(LIGHT);q=genesum.query("depth=='GT_DP5' and outcome=='pure' and subset=='full_study'");genes=sorted(v.gene_symbol.unique());z=q.pivot(index='gene',columns='contrast',values='median_delta_pp').reindex(index=genes,columns=list(CONTRASTS));n=q.pivot(index='gene',columns='contrast',values='n_eligible').reindex_like(z);mx=max(1,np.nanmax(abs(z.to_numpy())));f,ax=plt.subplots(figsize=(11,9));im=ax.imshow(z,cmap=cmap,norm=TwoSlopeNorm(vmin=-mx,vcenter=0,vmax=mx),aspect='auto');ax.set_yticks(range(len(genes)),genes);ax.set_xticks(range(6),['Legacy','Strict','Western legacy','Western strict','2008 → W ACT','W pre → 2008'],rotation=30,ha='right')
    for i in range(len(genes)):
        for j in range(6):
            val=z.iat[i,j];ax.text(j,i,f'{val:.1f}\n(n={int(n.iat[i,j])})' if np.isfinite(val) else '—',ha='center',va='center',fontsize=7,color='white' if np.isfinite(val) and val>.7*mx else '#222222')
    f.colorbar(im,ax=ax,label='Median later − earlier prevalence (pp)');ax.set_title('All 22 genes: median change across eligible sites\nEach position weighted equally; grey = no eligible site');save(f,fig,'03_all22_era_contrast_heatmap')
    f,axs=plt.subplots(1,2,figsize=(13,8),sharey=True)
    for ax,name in zip(axs,['legacy_era','western_strict']):
        u=q[q.contrast.eq(name)].set_index('gene').reindex(genes);left=np.zeros(len(genes))
        for col,color,label in zip(CAT[:4],[NAVY,BLUE,WINE,LIGHT],['Both','Earlier only','Later only','Neither']):
            xx=u[col].to_numpy();ax.barh(genes,xx,left=left,color=color,label=label);left+=xx
        ax.set(title=name.replace('_',' ').title(),xlabel='Sites meeting effective-callability criterion')
    axs[0].invert_yaxis();axs[1].legend(frameon=False);f.suptitle('Observed detection patterns (not biological absence)');f.tight_layout();save(f,fig,'04_all22_detection_patterns')
    f,axs=plt.subplots(1,3,figsize=(13,4.5))
    for ax,name in zip(axs,['legacy_era','strict_era','western_strict']):
        x=sensitivity[name,'full_panel'];y=sensitivity[name,'within_cell_1pct'];ok=x.eligible&y.eligible;xx=x.delta_pp[ok];yy=y.delta_pp[ok];lim=max(5,np.max(abs(np.r_[xx,yy])) if len(xx) else 0)*1.06;ax.scatter(xx,yy,s=14,c=NAVY,alpha=.6);ax.plot([-lim,lim],[-lim,lim],ls='--',color=GREY);ax.set(xlim=(-lim,lim),ylim=(-lim,lim),title=f'{name.replace("_"," ")}\n{int(ok.sum())} common sites',xlabel='Full DP5 PCA panel (pp)',ylabel='Representative subset (pp)');ax.axhline(0,color=LIGHT,lw=.7);ax.axvline(0,color=LIGHT,lw=.7)
    f.tight_layout();save(f,fig,'05_relatedness_sensitivity')
    elig=primary['western_strict'].query("eligible and effect=='NON_SYNONYMOUS_CODING'").copy();elig['abs_delta']=abs(elig.delta_pp);sel=elig.sort_values(['gene_symbol','abs_delta','site_id'],ascending=[True,False,True]).drop_duplicates('gene_symbol');write(sel,out/'selected_trajectory_sites.tsv');f,axs=plt.subplots(6,4,figsize=(15,17),sharex=True,sharey=True);index=v.set_index('site_id').index
    for ax,gene in zip(axs.flat,genes):
        ss=sel[sel.gene_symbol==gene];ax.set_title(gene,fontsize=10)
        if ss.empty:ax.text(.5,.5,'No eligible missense site',ha='center',va='center',transform=ax.transAxes,color=GREY,fontsize=8);continue
        row=ss.iloc[0];i=index.get_loc(row.site_id);ax.set_title(f'{gene} · {row.amino_acid_change}',fontsize=10)
        for y in sorted(set(yr[west])):
            n0,r,k,mix=cache['full_study',f'western_year_{y}','GT_DP5'];den=r[i]+k[i]
            if den==0:continue
            p,l,u=wilson(k,r+k);color=BLUE if y==2008 else NAVY if y<2008 else WINE;adequate=den>=10 and den/n0>=.8;ax.errorbar(y,p[i]*100,yerr=[[100*max(0,p[i]-l[i])],[100*max(0,u[i]-p[i])]],fmt='o',ms=3,color=color,mfc=color if adequate else 'white',capsize=1.7,lw=.7)
        ax.axvline(2008,color=GREY,ls=':',lw=.6);ax.set_ylim(-4,104);ax.set_xticks([1970,1990,2010,2022]);ax.tick_params(axis='x',labelrotation=35,labelsize=8)
    for ax in axs.flat[len(genes):]:ax.axis('off')
    f.supxlabel('Collection year (Western region only)');f.supylabel('DP5 pure-ALT prevalence (%)');f.suptitle('Observed trajectories: one eligible missense site per gene\nLargest absolute strict Western contrast; open symbols = low support; descriptive Wilson intervals');f.tight_layout(rect=(0,.02,1,.96));save(f,fig,'06_all22_western_trajectories')
    k=v[v.gene_id=='PF3D7_1343700'];kr=[]
    with zipfile.ZipFile(base/'Pf22_results_v2.zip') as zz:whole=table(zz,'Pf22_variant_catalog_study_QC.tsv')
    for mut,cls in [(x,'validated') for x in VALIDATED]+[(x,'candidate') for x in CANDIDATE]+[('K189T','not_validated_or_candidate'),('A578S','not_associated_with_resistance_WHO')]:
        match=k[k.amino_acid_change.eq(mut)];cod=int(re.search(r'\d+',mut).group());end=1726997-3*(cod-1);pos=whole[(whole.chrom=='Pf3D7_13_v3')&whole.pos.between(end-2,end)];kr.append(dict(marker=mut,WHO_2026_class=cls,codon=cod,codon_start=end-2,codon_end=end,annotated_exact_records=len(match),all_target_records_at_codon=len(pos),annotated_sites=';'.join(match.site_id),status='exact_annotation_present' if len(match) else 'not_assessed_exact_allele'))
    ka=pd.DataFrame(kr);write(ka,out/'K13_WHO_marker_representation.tsv');write(pd.concat([t[t.gene_symbol=='K-13'] for t in primary.values()]),out/'K13_era_all_sites.tsv');f,ax=plt.subplots(figsize=(11,3.6));cod=k.amino_acid_change.str.extract(r'(\d+)')[0].astype(float);ax.scatter(cod,np.zeros(len(cod)),color=NAVY,s=12)
    for cls,color,level in [('validated',WINE,1),('candidate',BLUE,.55)]:
        q1=ka[ka.WHO_2026_class==cls];ax.scatter(q1.codon,[level]*len(q1),marker='|',s=160,color=color)
    ax.set(xlim=(0,740),ylim=(-.25,1.3),xlabel='K13 amino-acid position',title='K13 marker representation: absence of a record is not a negative genotype');ax.set_yticks([0,.55,1],['Target records','WHO candidate','WHO validated']);ax.axvspan(349,726,color=LIGHT,alpha=.22);save(f,fig,'07_K13_marker_representation')
    status=dict(status='COMPLETED_DESCRIPTIVE_ERA_ANALYSIS',n_source_sites=8011,n_gene_supported_sites=len(v),n_genes=v.gene_id.nunique(),n_samples=len(m),stage5_state_count_checks=37920,n_WHO_validated_exact_records=int(ka.query("WHO_2026_class=='validated'").annotated_exact_records.sum()),n_WHO_candidate_exact_records=int(ka.query("WHO_2026_class=='candidate'").annotated_exact_records.sum()),n_figures=7,marker_HPC_check='PENDING',notes='80% effective denominator per group with >=10 calls; polymorphic screen >=5 alternate and >=5 reference across groups; 90% sensitivity. Wilson intervals descriptive; ignore dependence. No causal selection inference.');(out/'STATUS.json').write_text(json.dumps(status,indent=2));print(status,flush=True)
if __name__=='__main__':main()
