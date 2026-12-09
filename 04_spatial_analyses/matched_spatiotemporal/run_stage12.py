#!/usr/bin/env python3
"""Exploratory Stage12: provenance-unresolved modern matched-region comparison, all 22 genes.
All 6320 gene-annotated site records retained, even when no statistical test is possible.
"""
import argparse,hashlib
from pathlib import Path
import numpy as np
import pandas as pd

REG3=['Central River','Upper River','Western']
REG5=['Central River','Lower River','North Bank','Upper River','Western']
SC=['GT_recorded','GT_DP5','GT_DP10']
SITE=['gene_id','gene_symbol','chrom','pos','ref','alt','effect','amino_acid_change','protein_change']
NMC=9999

def seed(*v):return int.from_bytes(hashlib.sha256('|'.join(map(str,v)).encode()).digest()[:8],'big')
def bh(arr):
    a=np.array(arr,float);order=np.argsort(a);out=np.empty_like(a)
    val=a[order]*len(a)/np.arange(1,len(a)+1);out[order]=np.minimum(1,np.minimum.accumulate(val[::-1])[::-1]);return out

def ttest(a22,n22,a19,n19,sd):
    n=n22+n19;m=a22+a19
    e=sum(n22*m/n);v=sum(n22*n19*m*(n-m)/(n*n*(n-1)))
    if v==0:return np.nan,np.nan
    st=(sum(a22)-e)**2/v
    rg=np.random.default_rng(sd);x=np.zeros(NMC,dtype=float)
    for nj,mj,k in zip(n,m,n22):x+=rg.hypergeometric(int(mj),int(nj-mj),int(k),size=NMC)
    return st,(1+np.count_nonzero((x-e)**2/v>=st-1e-10))/(NMC+1)

def stest(a,n,sd):
    N=int(n.sum());A=int(a.sum());p=A/N
    if not 0<p<1:return np.nan,np.nan
    obs=np.sum((a-n*p)**2/(n*p*(1-p)))
    rg=np.random.default_rng(sd)
    vals=rg.multivariate_hypergeometric(n.astype(int),A,size=NMC)
    stats=((vals-n*p)**2/(n*p*(1-p))).sum(axis=1)
    return obs,(1+np.count_nonzero(stats>=obs-1e-10))/(NMC+1)

def calc(df,output,figdir):
    output.mkdir(exist_ok=True,parents=True);figdir.mkdir(exist_ok=True,parents=True)
    for c in SITE: df[c]=df[c].fillna('').astype(str)
    if len(df)!=151680 or df.gene_id.nunique()!=22 or df.scenario.nunique()!=3:raise ValueError('Input shape/genes/scenarios do not match Stage5')
    if not (df.n_ref_only+df.n_alt_only+df.n_mixed==df.n_called).all():raise ValueError('GT category count mismatch')
    if not (df.n_samples-df.n_called==df.n_missing_or_excluded).all():raise ValueError('GT denominator mismatch')
    cols=[(2019,r) for r in REG5]+[(2022,r) for r in REG3]
    df=df.assign(site_scenario_id=pd.factorize(pd.MultiIndex.from_frame(df[SITE+['scenario']]))[0])
    catalog=df.drop_duplicates('site_scenario_id')[['site_scenario_id']+SITE+['scenario']].sort_values('site_scenario_id').set_index('site_scenario_id')
    nsites=len(catalog)
    if nsites!=18960:raise ValueError('Expected 18960 gene-site-scenario keys')
    def matrix(column):
        t=df.pivot(index='site_scenario_id',columns=['year','region'],values=column).reindex(index=catalog.index,columns=cols)
        if t.isna().any().any():raise ValueError('Missing year-region cell for '+column)
        return t.to_numpy(dtype=int)
    nsamp=matrix('n_samples');ncalled=matrix('n_called');nref=matrix('n_ref_only');nalt=matrix('n_alt_only');nmixed=matrix('n_mixed');npure=nref+nalt
    if not (nref+nalt+nmixed==ncalled).all():raise ValueError('Matrix reconciliation failed')
    # idx: c19, c22, u19, u22, w19, w22
    idx6=np.array([0,5,3,6,4,7],dtype=int);idx5=np.arange(5,dtype=int)
    call6=ncalled[:,idx6]/nsamp[:,idx6];call5=ncalled[:,idx5]/nsamp[:,idx5]
    cat=catalog.reset_index(drop=True)
    register=cat.copy()
    register['min_six_cell_GT_rate']=call6.min(axis=1)
    register['min_2019_five_region_GT_rate']=call5.min(axis=1)
    register['min_six_cell_called']=ncalled[:,idx6].min(axis=1)
    register['min_2019_five_region_called']=ncalled[:,idx5].min(axis=1)
    register['sum_six_cell_ALT_only']=nalt[:,idx6].sum(axis=1)
    register['sum_six_cell_mixed']=nmixed[:,idx6].sum(axis=1)
    register['sum_six_cell_REF_only']=nref[:,idx6].sum(axis=1)
    register['six_cells_GT_rate_gte80']= (call6.min(axis=1)>=.8).astype(int)
    register['2019_five_regions_GT_rate_gte80']= (call5.min(axis=1)>=.8).astype(int)
    register['source_mapping']='UNRESOLVED'
    weights=np.array([112,484,281],float)/877
    temporal=[];spatial=[]
    for mode in ['PURE','CARRIER']:
        den=npure if mode=='PURE' else ncalled
        alt=nalt if mode=='PURE' else nalt+nmixed
        n6=den[:,idx6];a6=alt[:,idx6]
        n5=den[:,idx5];a5=alt[:,idx5]
        terr=(call6.min(axis=1)>=.8)&(n6.min(axis=1)>=10)&(a6.sum(axis=1)>=5)&((n6-a6).sum(axis=1)>=5)
        serr=(call5.min(axis=1)>=.8)&(n5.min(axis=1)>=10)&(a5.sum(axis=1)>=5)&((n5-a5).sum(axis=1)>=5)
        register['eligible_temporal_'+mode]=terr.astype(int)
        register['eligible_spatial2019_'+mode]=serr.astype(int)
        register['temporal_'+mode+'_reason']=np.select([call6.min(axis=1)<.8,n6.min(axis=1)<10,a6.sum(axis=1)<5,(n6-a6).sum(axis=1)<5],['CALLABILITY_LT80','EFFECTIVE_DENOM_LT10','ALT_LT5','REF_LT5'],default='ELIGIBLE')
        register['spatial2019_'+mode+'_reason']=np.select([call5.min(axis=1)<.8,n5.min(axis=1)<10,a5.sum(axis=1)<5,(n5-a5).sum(axis=1)<5],['CALLABILITY_LT80','EFFECTIVE_DENOM_LT10','ALT_LT5','REF_LT5'],default='ELIGIBLE')
        # Temporal paired region-year cells; sum-counts retain three region strata.
        n19=n6[:,::2];n22=n6[:,1::2];a19=a6[:,::2];a22=a6[:,1::2]
        f19=np.divide(a19,n19,out=np.full_like(a19,np.nan,dtype=float),where=n19!=0)
        f22=np.divide(a22,n22,out=np.full_like(a22,np.nan,dtype=float),where=n22!=0)
        p19=np.sum(f19*weights,axis=1);p22=np.sum(f22*weights,axis=1)
        se=np.sqrt(np.sum(weights**2 * (np.divide(f19*(1-f19),n19,out=np.full_like(f19,np.nan),where=n19!=0) + np.divide(f22*(1-f22),n22,out=np.full_like(f22,np.nan),where=n22!=0)),axis=1))
        with np.errstate(divide='ignore',invalid='ignore'):
            up=np.sum(a22*(n19-a19)/(n19+n22),axis=1); down=np.sum((n22-a22)*a19/(n19+n22),axis=1)
            mh=np.divide(up,down,out=np.full(len(up),np.nan),where=down>0)
        tt=cat.copy();tt['mode']=mode;tt['eligible']=terr.astype(int);tt['reason']=register['temporal_'+mode+'_reason']
        tt['n_ALT_total']=a6.sum(axis=1);tt['n_REF_total']=(n6-a6).sum(axis=1)
        tt['min_GT_call_rate']=call6.min(axis=1);tt['min_effective_cell_n']=n6.min(axis=1)
        tt['n_2019']=n19.sum(axis=1);tt['n_2022']=n22.sum(axis=1);tt['ALT_2019']=a19.sum(axis=1);tt['ALT_2022']=a22.sum(axis=1)
        tt['region_standardized_proportion_2019']=p19;tt['region_standardized_proportion_2022']=p22
        tt['weighted_difference_2022_minus_2019']=p22-p19
        tt['approx_unclustered_CI_low']=p22-p19-1.96*se;tt['approx_unclustered_CI_high']=p22-p19+1.96*se
        tt['mantel_haenszel_OR']=mh;tt['conditional_statistic']=np.nan;tt['mc_p']=np.nan
        ss=cat.copy();ss['mode']=mode;ss['eligible']=serr.astype(int)
        ss['n_ALT_total']=a5.sum(axis=1);ss['n_REF_total']=(n5-a5).sum(axis=1)
        ss['min_GT_call_rate']=call5.min(axis=1);ss['min_effective_cell_n']=n5.min(axis=1)
        ss['n_2019']=n5.sum(axis=1)
        ff=np.divide(a5,n5,out=np.full_like(a5,np.nan,dtype=float),where=n5!=0)
        ss['proportion_min_region']=np.min(np.where(np.isnan(ff),np.inf,ff),axis=1);ss['proportion_min_region']=ss['proportion_min_region'].replace(np.inf,np.nan)
        ss['proportion_max_region']=np.max(np.where(np.isnan(ff),-np.inf,ff),axis=1);ss['proportion_max_region']=ss['proportion_max_region'].replace(-np.inf,np.nan)
        ss['proportion_range']=ss['proportion_max_region']-ss['proportion_min_region']
        ss['conditional_statistic']=np.nan;ss['mc_p']=np.nan
        print('Mode',mode,'temporal eligible',int(terr.sum()),'spatial eligible',int(serr.sum()),flush=True)
        for i in np.flatnonzero(terr):
            v=cat.iloc[i]; stat,p=ttest(a22[i],n22[i],a19[i],n19[i],seed(v.gene_id,v.chrom,v.pos,v.ref,v.alt,v.scenario,mode,'TEMP'))
            tt.at[i,'conditional_statistic']=stat;tt.at[i,'mc_p']=p
        for i in np.flatnonzero(serr):
            v=cat.iloc[i];stat,p=stest(a5[i],n5[i],seed(v.gene_id,v.chrom,v.pos,v.ref,v.alt,v.scenario,mode,'SPACE'))
            ss.at[i,'conditional_statistic']=stat;ss.at[i,'mc_p']=p
        temporal.append(tt);spatial.append(ss)
    temporal=pd.concat(temporal,ignore_index=True);spatial=pd.concat(spatial,ignore_index=True)
    for test in [temporal,spatial]:
        test['mc_q_BH_family']=np.nan
        for (sc,mode),g in test[test.eligible==1].groupby(['scenario','mode']):
            test.loc[g.index,'mc_q_BH_family']=bh(g.mc_p)
    summaries=[]
    for (g,sym,scenario),g0 in register.groupby(['gene_id','gene_symbol','scenario'],sort=True):
        t=temporal[(temporal.gene_id==g)&(temporal.scenario==scenario)&(temporal['mode']=='PURE')]
        sp=spatial[(spatial.gene_id==g)&(spatial.scenario==scenario)&(spatial['mode']=='PURE')]
        summaries.append(dict(gene_id=g,gene_symbol=sym,scenario=scenario,annotated_sites=len(g0),
            six_cells_GT_ge80=int(g0.six_cells_GT_rate_gte80.sum()),five_regions_2019_GT_ge80=int(g0['2019_five_regions_GT_rate_gte80'].sum()),
            temporal_pure_eligible=int(t.eligible.sum()),spatial2019_pure_eligible=int(sp.eligible.sum()),
            temporal_pure_q_lt05=int((t.mc_q_BH_family<.05).sum()),spatial2019_pure_q_lt05=int((sp.mc_q_BH_family<.05).sum())))
    genes=pd.DataFrame(summaries)
    # complete source strata in minimal non-identifying table
    df[SITE+['scenario','year','region','n_samples','n_called','n_ref_only','n_alt_only','n_mixed','n_alt_carrier']].to_csv(output/'05_2019_2022_strata_all22.tsv.gz',sep='\t',compression={'method':'gzip','compresslevel':6},index=False)
    outputs=[(register,'01_all22_site_comparability_registry.tsv'),(temporal,'02_matched_2019_2022_conditional_temporal_tests.tsv'),(spatial,'03_2019_five_region_conditional_tests.tsv'),(genes,'04_gene_summary_all22.tsv')]
    for data,fn in outputs:data.to_csv(output/fn,sep='\t',index=False,na_rep='')
    temporal[temporal.gene_symbol.eq('K-13')].to_csv(output/'06_K13_all_variant_temporal_sensitivity.tsv',sep='\t',index=False,na_rep='')
    report=['Stage12 matched comparison (EXPLORATORY; PROVENANCE UNRESOLVED)',
            '22 nuclear genes, 6320 gene-ID-supported sites, 3 depth scenarios, 2 genotype interpretations.',
            'Within-year spatial test: 2019, all 5 regions, n=582 isolates.',
            'Temporal test: matched regions Central River, Upper River, Western in 2019 (n=538) versus 2022 (n=339).',
            '2019 samples from Lower River and North Bank remain in five-region spatial descriptions, not included in temporal contrast.',
            'Eligibility trial: per-cell recorded GT call fraction >=0.80; per-cell outcome denominator >=10; total ALT>=5 and REF>=5.',
            'PURE excludes mixed from denominator; CARRIER includes mixed as ALT carrier. Neither estimates haploid allele frequencies.',
            f'{NMC} reproducibly-seeded conditional Monte Carlo draws per eligible test; BH within each analysis/scenario/mode among eligible tests.',
            '2019 vs 2022: conditional 2x2x3 hypergeometric CMH score (within-region margins fixed).',
            '2019 spatial: conditional 2x5 hypergeometric chi-squared statistic (region sizes and total ALT fixed).',
            'Risk differences are standardized to pooled 2019+2022 region sample counts: 112:484:281.',
            'Approximate risk-difference CI ignores population structure / study-level dependencies; do not treat as confirmatory.',
            'No per-isolate upstream callset release assigned; genotype ascertainment is unresolved.',
            'No population structure, LD, clone multiplicity, sample sequencing batch or relatedness corrections.',
            'This is not evidence of selection, historical gene diversity, resistance, or a cause of genetic change.',
            'Every gene and site is retained in the site-level registry, regardless of test eligibility.',
            '']
    for sc in SC:
        for mode in ['PURE','CARRIER']:
            t=temporal[(temporal.scenario==sc)&(temporal['mode']==mode)]
            s=spatial[(spatial.scenario==sc)&(spatial['mode']==mode)]
            report.append(f'{sc} {mode}: temporal eligible {int(t.eligible.sum())}; q<0.05 {int((t.mc_q_BH_family<.05).sum())}; spatial eligible {int(s.eligible.sum())}; q<0.05 {int((s.mc_q_BH_family<.05).sum())}.')
    (output/'STAGE12_REPORT.txt').write_text('\n'.join(report)+'\n')
    print('\n'.join(report[-6:]),flush=True)
    makefig(genes,figdir)
    return register,temporal,spatial,genes

def makefig(g,folder):
    import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'pdf.fonttype':42,'savefig.dpi':200})
    order=g[g.scenario=='GT_DP5'].sort_values(['temporal_pure_eligible','gene_symbol'],ascending=[True,True]).gene_symbol.tolist()
    palette={'GT_recorded':'#3E697A','GT_DP5':'#87746F','GT_DP10':'#9DA49E'}
    for field,description,name in [
        ('temporal_pure_eligible','2019–2022 same three regions','figure_01_matched_temporal_22genes'),
        ('spatial2019_pure_eligible','2019 across five regions','figure_02_2019_spatial_22genes')]:
        p=g.pivot(index='gene_symbol',columns='scenario',values=field)
        fig,ax=plt.subplots(figsize=(10,8.7));y=np.arange(22);w=.25
        for j,sc in enumerate(SC):ax.barh(y+(j-1)*w,p.loc[order,sc],height=w,color=palette[sc],label=sc)
        ax.set_yticks(y,order);ax.set_title('22-gene provisional model readiness | '+description,loc='left',pad=16,fontsize=11)
        ax.set_xlabel('Sites eligible under callability and information screens')
        ax.grid(axis='x',alpha=.16);ax.set_axisbelow(True);ax.spines[['right','top']].set_visible(False);ax.legend(ncol=3,frameon=False)
        fig.text(.18,.02,'Zero eligible is not gene exclusion; tested sites remain exploratory.',fontsize=8,color='#555')
        fig.subplots_adjust(left=.18,right=.97,top=.92,bottom=.11)
        for ex in ['png','pdf']:fig.savefig(folder/f'{name}.{ex}',bbox_inches='tight')
        plt.close(fig)
    idx=g.set_index(['gene_symbol','scenario'])
    m=np.array([[100*idx.loc[(sym,sc),fld]/idx.loc[(sym,sc),'annotated_sites'] for fld in ['six_cells_GT_ge80','five_regions_2019_GT_ge80'] for sc in SC] for sym in order])
    fig,ax=plt.subplots(figsize=(11,8.7));from matplotlib.colors import LinearSegmentedColormap
    muted=LinearSegmentedColormap.from_list('muted_panel',['#2C4055','#526D76','#9C9A89','#D3C6AA'])
    im=ax.imshow(m,aspect='auto',cmap=muted,vmin=0,vmax=100)
    ax.set_yticks(range(22),order);ax.set_xticks(range(6),['Six cells\nGT','Six cells\nDP ≥5','Six cells\nDP ≥10','2019 five regions\nGT','2019 five regions\nDP ≥5','2019 five regions\nDP ≥10'])
    ax.tick_params(axis='x',labelsize=8)
    ax.set_title('22 genes | share of site catalogue passing callability-only screens',loc='left',fontsize=11,pad=13)
    ax.axvline(2.5,color='white',linewidth=2)
    for (i,j),v in np.ndenumerate(m):ax.text(j,i,f'{v:.0f}',ha='center',va='center',fontsize=7,color='white' if v<45 else '#212121')
    cb=fig.colorbar(im,ax=ax,fraction=.035,pad=.02);cb.set_label('% site catalogue')
    fig.subplots_adjust(left=.18,right=.94,top=.92,bottom=.13)
    for ex in ['png','pdf']:fig.savefig(folder/f'figure_03_22genes_comparability_heatmap.{ex}',bbox_inches='tight')
    plt.close(fig)

def main():
    a=argparse.ArgumentParser();a.add_argument('--input');a.add_argument('--output');a.add_argument('--draws',type=int,default=9999)
    args=a.parse_args();global NMC;NMC=args.draws
    root=Path(__file__).resolve().parent
    data=pd.read_csv(args.input or root/'inputs/2019_2022_all22_year_region_strata.tsv.gz',sep='\t')
    calc(data,Path(args.output or root/'results'),root/'figures')
if __name__=='__main__':main()
