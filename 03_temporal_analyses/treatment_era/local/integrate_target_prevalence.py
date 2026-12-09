#!/usr/bin/env python3
"""Full 22-gene prevalence sensitivity using actual linked stage16 representative IDs."""
import argparse, gzip, io, json, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from select_representatives import NAVY,BLUE,WINE,GREY,LIGHT,save
KEY=['chrom','pos','ref','alt']; META=['gene_id','gene_symbol',*KEY,'effect','amino_acid_change','protein_change']; MODES=('GT_recorded','GT_DP5'); SUBS=('full_study','full_panel','within_cell_exact','within_cell_1pct')
def member(z,name):
    hits=[n for n in z.namelist() if n.endswith('/'+name) or n==name]; assert len(hits)==1,(name,hits);return hits[0]
def table(z,name):
    return pd.read_csv(io.BytesIO(z.read(member(z,name))),sep='\t',compression='gzip' if name.endswith('.gz') else None)
def scan(vcfzip,stage5,metadata):
    v=stage5[stage5.scenario=='GT_recorded'].reset_index(drop=True);assert len(v)==6320 and v.gene_id.nunique()==22 and not v.duplicated(KEY).any();lookup={tuple(r):i for i,r in enumerate(v[KEY].itertuples(index=False,name=None))}
    code={'0/0':1,'0|0':1,'1/1':2,'1|1':2,'0/1':3,'1/0':3,'0|1':3,'1|0':3,'.':0,'./.':0,'.|.':0};seen=set();x=np.zeros((6320,1969),np.uint8);dp=x.copy();nrec=0
    with zipfile.ZipFile(vcfzip) as z,gzip.GzipFile(fileobj=z.open(member(z,'Pf22_TARGETS_1969.vcf.gz'))) as f,io.TextIOWrapper(f,encoding='utf-8') as stream:
        for line in stream:
            if line.startswith('##'):continue
            if line.startswith('#CHROM'):
                ids=line.rstrip('\n\r').split('\t')[9:];assert len(set(ids))==len(ids)==1969 and set(ids)==set(metadata.sample_id);continue
            p=line.rstrip('\n\r').split('\t');nrec+=1;assert len(p)==1978;j=lookup.get((p[0],int(p[1]),p[3],p[4]))
            if j is None:continue
            assert j not in seen;seen.add(j);fmt=p[8].split(':');gi=fmt.index('GT');di=fmt.index('DP')
            for i,cell in enumerate(p[9:]):
                vals=cell.split(':');g=code[vals[gi] if gi<len(vals) else '.'];x[j,i]=g
                if g and di<len(vals) and vals[di]!='.':
                    try: depth=float(vals[di])
                    except ValueError:depth=-1
                    if depth>=5:dp[j,i]=g
    assert len(seen)==6320 and nrec==8011
    for mode,mat in zip(MODES,(x,dp)):
        check=stage5[stage5.scenario==mode].set_index(KEY).loc[pd.MultiIndex.from_frame(v[KEY])]
        for g,col in ((1,'n_ref_only'),(2,'n_alt_only'),(3,'n_mixed')):assert np.array_equal((mat==g).sum(1),check[col].to_numpy()),(mode,col)
    return v[META],metadata.set_index('sample_id').loc[ids].reset_index(),dict(zip(MODES,(x,dp)))
def main():
    p=argparse.ArgumentParser();p.add_argument('target_zip',type=Path);p.add_argument('stage5_zip',type=Path);p.add_argument('metadata_zip',type=Path);p.add_argument('assignments',type=Path);p.add_argument('--out',type=Path,required=True);a=p.parse_args();out=a.out;out.mkdir(parents=True,exist_ok=False);figs=out/'figures';figs.mkdir()
    with zipfile.ZipFile(a.stage5_zip) as z:stage5=table(z,'all22_site_global_carrier_descriptive.tsv.gz')
    with zipfile.ZipFile(a.metadata_zip) as z:meta=table(z,'metadata_linked_1969.tsv')
    v,m,mats=scan(a.target_zip,stage5,meta);print('All 37,920 Stage5 genotype-count checks passed',flush=True);ass=pd.read_csv(a.assignments,sep='\t',dtype={'sample_id':str});assert set(ass.sample_id)<=set(m.sample_id)
    yr=m.year_exact.to_numpy();reg=m.region.to_numpy();hist=['1966–1971 WCR','1984–1990 NBR','2001–2008 WCR'];hm=[(yr>=1966)&(yr<=1971)&(reg=='Western'),(yr>=1984)&(yr<=1990)&(reg=='North Bank'),(yr>=2001)&(yr<=2008)&(reg=='Western')];assert [x.sum() for x in hm]==[55,153,114] and (yr<=2008).sum()==322
    regions=('Central River','Upper River','Western');gm={'all_years':{**dict(zip(hist,hm)),**{str(y):yr==y for y in sorted(set(yr[yr>=2014]))},'historical pooled':yr<=2008,'contemporary pooled':yr>=2014},'2019_2022_matched':{f'{y} {r}':(yr==y)&(reg==r) for y in (2019,2022) for r in regions},'2019_five_regions':{r:(yr==2019)&(reg==r) for r in ('Central River','Lower River','North Bank','Upper River','Western')}}
    assert sum(g.sum() for g in gm['2019_2022_matched'].values())==877
    cache={};denoms=[]; nw=0
    with gzip.open(out/'all22_stratum_counts.tsv.gz','wt',encoding='utf8',compresslevel=5) as f:
        for c,groups in gm.items():
            for s in SUBS:
                keep=np.ones(len(m),bool) if s=='full_study' else m.sample_id.isin(ass[(ass.cohort==c)&(ass.scenario==s)&(ass.retained==1)].sample_id).to_numpy()
                if s!='full_study':assert keep.sum()==len(ass[(ass.cohort==c)&(ass.scenario==s)&(ass.retained==1)])
                for g,mask in groups.items():
                    mask=mask&keep;n=int(mask.sum());assert n>0;denoms.append(dict(cohort=c,subset=s,group=g,n_samples=n))
                    for mode,mat in mats.items():
                        b=mat[:,mask];r,k,mix=[(b==i).sum(1) for i in (1,2,3)];called=r+k+mix;den=called if mode=='GT_recorded' else r+k;num=k+mix if mode=='GT_recorded' else k;freq=np.divide(num,den,out=np.full(len(den),np.nan),where=den>0);rate=called/n;cache[c,s,g,mode]=(num,den,freq,rate)
                        t=v[['gene_symbol',*KEY]].copy();t['cohort']=c;t['subset']=s;t['group']=g;t['genotype_mode']=mode;t['n_sampled']=n;t['n_ref_only']=r;t['n_alt_only']=k;t['n_mixed']=mix;t['n_effective']=den;t['n_outcome']=num;t['proportion']=freq;t['GT_callability']=rate;t.to_csv(f,sep='\t',index=False,header=nw==0,float_format='%.8g');nw+=len(t)
    pd.DataFrame(denoms).to_csv(out/'sample_denominators.tsv',sep='\t',index=False)
    contrasts=[('historical_vs_contemporary','all_years',['historical pooled'],['contemporary pooled'],[1]),('WCR_early_vs_late_historical','all_years',[hist[0]],[hist[2]],[1]),('matched_2019_2022','2019_2022_matched',[f'2019 {r}' for r in regions],[f'2022 {r}' for r in regions],np.array([112,484,281])/877)];rows=[];summary=[];fig,axes=plt.subplots(1,3,figsize=(14,4.7));gene=None
    for ci,(name,c,g1,g2,w) in enumerate(contrasts):
        for mode in MODES:
            effects={};elig={}
            for s in SUBS:
                num,den,freq,rate=[np.array(x).T for x in zip(*(cache[c,s,g,mode] for g in g1+g2))];p1=freq[:,:len(w)]@w;p2=freq[:,len(w):]@w;d=p2-p1;ok=(rate.min(1)>=.8)&(den.min(1)>=10)&(num.sum(1)>=5)&((den-num).sum(1)>=5);effects[s]=d;elig[s]=ok;t=v.copy();t['contrast']=name;t['genotype_mode']=mode;t['subset']=s;t['earlier_proportion']=p1;t['later_proportion']=p2;t['delta_later_minus_earlier']=d;t['eligible_descriptive_screen']=ok.astype(int);t['min_GT_rate']=rate.min(1);t['min_effective_n']=den.min(1);rows.append(t)
            common=elig['full_study']&elig['full_panel']&elig['within_cell_1pct'];d=effects['within_cell_1pct']-effects['full_panel'];summary.append(dict(contrast=name,genotype_mode=mode,full_study_eligible=int(elig['full_study'].sum()),full_panel_eligible=int(elig['full_panel'].sum()),within_cell_1pct_eligible=int(elig['within_cell_1pct'].sum()),common_eligible=int(common.sum()),median_abs_delta_shift=float(np.median(abs(d[common]))) if common.any() else np.nan,sites_shift_ge5pp=int((common&(abs(d)>=.05)).sum())))
            if ci==0 and mode=='GT_recorded':
                gene=v[['gene_symbol']].copy();gene['common']=common;gene['shift_ge5pp']=common&(abs(d)>=.05);gene['abs_shift']=np.where(common,abs(d),np.nan);gene=gene.groupby('gene_symbol',sort=True).agg(n_common_sites=('common','sum'),n_shift_ge5pp=('shift_ge5pp','sum'),median_abs_shift=('abs_shift','median')).reset_index()
            if mode=='GT_DP5':
                ax=axes[ci];x=100*effects['full_panel'][common];y=100*effects['within_cell_1pct'][common];lim=max(5,np.max(np.abs(np.r_[x,y])) if len(x) else 0);ax.scatter(x,y,c=NAVY,s=13,alpha=.65,linewidths=0);ax.plot([-lim,lim],[-lim,lim],color=GREY,ls='--',lw=1);ax.set(xlim=(-lim*1.05,lim*1.05),ylim=(-lim*1.05,lim*1.05),title=['Historical vs contemporary','West Coast: early vs late historical','2019 vs 2022 matched'][ci]+f'\nCommon eligible sites: {len(x)}',xlabel='Full DP5 cohort (pp)',ylabel='Representative subset (pp)');ax.axhline(0,color=LIGHT,lw=.7);ax.axvline(0,color=LIGHT,lw=.7)
    fig.suptitle('Sensitivity of observed variant-prevalence differences to high-identity screening',fontsize=14);fig.tight_layout();save(fig,figs,'01_temporal_contrast_sensitivity');pd.concat(rows).to_csv(out/'all22_contrast_sensitivity.tsv.gz',sep='\t',index=False,compression='gzip',float_format='%.8g');pd.DataFrame(summary).to_csv(out/'contrast_summary.tsv',sep='\t',index=False);gene.to_csv(out/'all22_historical_gene_summary.tsv',sep='\t',index=False)
    fig,ax=plt.subplots(figsize=(8,8));y=np.arange(len(gene));ax.barh(y,gene.n_common_sites,color=BLUE,label='Common eligible sites');ax.barh(y,gene.n_shift_ge5pp,color=WINE,label='Contrast shift ≥5 percentage points');ax.set_yticks(y,gene.gene_symbol);ax.invert_yaxis();ax.set(xlabel='Variant sites',title='Historical–contemporary contrast sensitivity across 22 genes\nRecorded-GT inclusive carrier prevalence');ax.legend(frameon=False);save(fig,figs,'02_all22_historical_sensitivity');(out/'TARGET_STATUS.json').write_text(json.dumps(dict(status='COMPLETED_DESCRIPTIVE_TARGET_SENSITIVITY',n_source_sites=8011,n_gene_supported_sites=6320,n_genes=22,n_samples=1969,n_stratum_rows=nw,stage5_state_count_checks=6320*2*3,notes='No causal inference or new significance tests. Original full-cohort results primary. GT_recorded inclusive carrier proportions and GT_DP5 pure proportions distinct. Exploratory screen: 80% GT completeness, >=10 effective per stratum, >=5 ALT and REF total.'),indent=2));print(pd.DataFrame(summary).to_string(index=False))
if __name__=='__main__':main()
