#!/usr/bin/env python3
"""Pf22 Stage 9: 22-gene historical carrier descriptions + exploratory model robustness synthesis.
Standard-library only; reads previously generated Stage 5, Stage 7, and Stage 8 tables.
No resistance or selection classification; no change to master VCF.
"""
import argparse, csv, gzip, math, os, pathlib, collections, hashlib, sys

ROOT_DEFAULT = pathlib.Path.home()/'Documents'/'non_conventional_manuscript'/'plasmodium'
Z = 1.959963984540054

def read_table(path):
    with (gzip.open(path,'rt',newline='') if str(path).endswith('.gz') else open(path,'r',newline='')) as f:
        yield from csv.DictReader(f,delimiter='\t')

def write_table(path,headers,rows):
    op = gzip.open if str(path).endswith('.gz') else open
    with op(path,'wt',newline='') as f:
        w=csv.DictWriter(f,fieldnames=headers,delimiter='\t',extrasaction='ignore',lineterminator='\n')
        w.writeheader()
        for r in rows:w.writerow(r)

def wilson(x,n):
    if not n:return ('','')
    p=x/n; d=1+Z*Z/n; c=(p+Z*Z/(2*n))/d
    h=Z*math.sqrt(p*(1-p)/n+Z*Z/(4*n*n))/d
    return (f'{max(0,c-h):.8g}',f'{min(1,c+h):.8g}')

def num(x,default=float('nan')):
    try:return float(x)
    except (ValueError,TypeError):return default

def as_int(x):return int(float(x))

def flag(x):return str(x).upper() in ('TRUE','YES','1')

def vkey(r):return tuple(r[x] for x in ('gene_id','chrom','pos','ref','alt'))

# Regularized incomplete beta by numerical continued fractions, Numerical Recipes method.
def _betacf(a,b,x):
    qab=a+b; qap=a+1; qam=a-1; c=1.0; d=1.0-qab*x/qap
    if abs(d)<1e-300:d=1e-300
    d=1/d; h=d
    for m in range(1,250):
        m2=2*m
        aa=m*(b-m)*x/((qam+m2)*(a+m2))
        d=1+aa*d; d=d if abs(d)>1e-300 else 1e-300
        c=1+aa/c; c=c if abs(c)>1e-300 else 1e-300
        d=1/d; h*=d*c
        aa=-(a+m)*(qab+m)*x/((a+m2)*(qap+m2))
        d=1+aa*d; d=d if abs(d)>1e-300 else 1e-300
        c=1+aa/c; c=c if abs(c)>1e-300 else 1e-300
        d=1/d; delta=d*c; h*=delta
        if abs(delta-1)<1e-13:break
    return h

def betainc(a,b,x):
    if x<=0:return 0.0
    if x>=1:return 1.0
    bt=math.exp(math.lgamma(a+b)-math.lgamma(a)-math.lgamma(b)+a*math.log(x)+b*math.log1p(-x))
    if x<(a+1)/(a+b+2):return bt*_betacf(a,b,x)/a
    return 1-bt*_betacf(b,a,1-x)/b

def t_sf(x,df):
    # P(T_df>=abs(x)) for nonnegative x
    x=abs(x); return max(0,min(0.5,0.5*betainc(df/2,0.5,df/(df+x*x))))

def t_ppf_975(df):
    lo,hi=0.0,1000.0
    for _ in range(80):
        m=(lo+hi)/2
        if t_sf(m,df)>0.025:lo=m
        else:hi=m
    return (lo+hi)/2

def bh(pvals):
    n=len(pvals); out=[None]*n; last=1.0
    for rank,i in reversed(list(enumerate(sorted(range(n),key=lambda i:pvals[i]),start=1))):
        last=min(last,pvals[i]*n/rank)
        out[i]=last
    return out

def sha256(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for b in iter(lambda:f.read(1<<20),b''):h.update(b)
    return h.hexdigest()

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--root',default=str(ROOT_DEFAULT),help='manuscript plasmodium base directory')
    ap.add_argument('--out',default=None,help='results output directory')
    args=ap.parse_args()
    root=pathlib.Path(args.root).expanduser().resolve()
    out=pathlib.Path(args.out).expanduser().resolve() if args.out else root/'Pf22_Stage9_Historical_Robustness_v1'/'results'
    out.mkdir(parents=True,exist_ok=True)
    s5=root/'Pf22_Stage5_22Gene_v2'/'results'
    s7=root/'Pf22_Stage7_AnalysisDesign_v1'/'results'
    s8=root/'Pf22_Stage8_ModelRobustness_v1'/'results'
    fannual=s5/'all22_site_annual_carrier_descriptive.tsv.gz'
    fglobal=s5/'all22_site_global_carrier_descriptive.tsv.gz'
    fmodel=s7/'06_pilot_2014_2022_adjusted_temporal_models.tsv'
    fstab=s8/'02_per_variant_leaveout_stability.tsv'
    frefit=s8/'01_leave_one_year_region_model_refits.tsv'
    for file in (fannual,fglobal,fmodel,fstab,frefit):
        if not file.is_file():raise SystemExit('MISSING required file: '+str(file))
    # All genes represented: roster and sample count from Stage 5 site files.
    gene_nsites=collections.Counter(); gene_symbol={};
    for r in read_table(fglobal):
        if r['scenario']=='GT_recorded':
            gene_nsites[r['gene_id']]+=1; gene_symbol[r['gene_id']]=r['gene_symbol']
    assert len(gene_nsites)==22 and sum(gene_nsites.values())==6320,(len(gene_nsites),sum(gene_nsites.values()))

    # Historical prevalence, exact denominators from Stage 5, no extrapolation of missing GT.
    ann_rows=[]; summary=collections.defaultdict(lambda:collections.Counter()); unique_gene_year=set()
    h=['gene_id','gene_symbol','chrom','pos','ref','alt','effect','amino_acid_change','protein_change','scenario','year','region',
       'n_samples','n_called','n_ref_only','n_alt_only','n_mixed','n_alt_carrier','n_pure_called','GT_call_rate',
       'pure_ALT_fraction','pure_ALT_Wilson95_low','pure_ALT_Wilson95_high',
       'inclusive_carrier_fraction','inclusive_Wilson95_low','inclusive_Wilson95_high','small_n_pure_lt10','callability_below_90pct','interpretation_flag']
    nrows=0
    out1=out/'01_all22_annual_variant_carrier_intervals.tsv.gz'
    with gzip.open(out1,'wt',newline='') as fo:
        writer=csv.DictWriter(fo,fieldnames=h,delimiter='\t',lineterminator='\n',extrasaction='ignore');writer.writeheader()
        for r in read_table(fannual):
            nrows+=1
            nc=as_int(r['n_called']); ns=as_int(r['n_samples']); nr=as_int(r['n_ref_only']); na=as_int(r['n_alt_only']); nm=as_int(r['n_mixed'])
            assert nc==nr+na+nm and 0<=nc<=ns,(r,nc,nr,na,nm,ns)
            pure=nr+na; inclusive=na+nm
            lo1,hi1=wilson(na,pure);lo2,hi2=wilson(inclusive,nc)
            key=(r['gene_id'],r['gene_symbol'],r['year'],r['scenario'])
            counter=summary[key];counter['n_sites']+=1;counter['n_samples_per_site_sum']+=ns;counter['n_called_sum']+=nc
            counter['n_pure_sum']+=pure;counter['alt_seen_pure_sites']+=int(na>0);counter['alt_seen_inclusive_sites']+=int(inclusive>0);counter['sites_called']+=int(nc>0)
            counter['sites_90pct_callability']+=int(ns>0 and nc/ns>=0.9)
            o=dict(r);o.update(GT_call_rate=f'{nc/ns:.8g}' if ns else '', pure_ALT_fraction=f'{na/pure:.8g}' if pure else '',
                pure_ALT_Wilson95_low=lo1,pure_ALT_Wilson95_high=hi1,
                inclusive_carrier_fraction=f'{inclusive/nc:.8g}' if nc else '',inclusive_Wilson95_low=lo2,inclusive_Wilson95_high=hi2,
                small_n_pure_lt10=int(pure<10),callability_below_90pct=int(ns>0 and nc/ns<0.9),
                interpretation_flag='NO_GENOTYPES' if nc==0 else ('SMALL_DENOM' if pure<10 else ('LOW_CALLABILITY' if nc/ns<0.9 else 'DESCRIPTIVE')))
            writer.writerow(o)
    assert nrows==6320*18*3,nrows
    # Gene-by-year diagnostics: reference metadata year denominators repeated across all gene sites.
    headers=['gene_id','gene_symbol','year','scenario','n_gene_sites','n_isolates_in_year','sites_with_any_called_GT',
             'sites_with_pure_ALT_seen','sites_with_inclusive_ALT_carrier_seen','sites_with_at_least_90pct_called',
             'pooled_site_sample_call_rate','important_note']
    gene_year=[]
    for key,v in sorted(summary.items(),key=lambda kv:(kv[0][1],int(kv[0][2]),kv[0][3])):
        gid,gname,year,scenario=key;nsite=v['n_sites'];assert nsite==gene_nsites[gid]
        assert v['n_samples_per_site_sum']%nsite==0
        gene_year.append(dict(gene_id=gid,gene_symbol=gname,year=year,scenario=scenario,
           n_gene_sites=nsite,n_isolates_in_year=v['n_samples_per_site_sum']//nsite,
           sites_with_any_called_GT=v['sites_called'],sites_with_pure_ALT_seen=v['alt_seen_pure_sites'],
           sites_with_inclusive_ALT_carrier_seen=v['alt_seen_inclusive_sites'],sites_with_at_least_90pct_called=v['sites_90pct_callability'],
           pooled_site_sample_call_rate=f"{v['n_called_sum']/v['n_samples_per_site_sum']:.8g}",
           important_note='NOT an estimate of population genetic diversity or resistance prevalence'))
    assert len(gene_year)==22*18*3,len(gene_year)
    write_table(out/'02_all22_gene_year_ascertainment.tsv',headers,gene_year)

    # Validate model source and stability outputs; do not treat successful refits as causality.
    stab=collections.defaultdict(dict)
    for r in read_table(fstab):
        key=vkey(r);typ=r['omitted_type'];assert typ in ('YEAR','REGION')
        assert typ not in stab[key];stab[key][typ]=r
    assert len(stab)==92 and all(len(x)==2 for x in stab.values())
    refcount=collections.Counter(r['refit_status'] for r in read_table(frefit))
    assert sum(refcount.values())==1012 and refcount['REFIT_OK']==897,refcount
    mrows=[]
    for r in read_table(fmodel):
        if r['scenario']=='GT_recorded' and r['genotype_definition']=='PURE_GT' and r['model_family']=='MODERN':mrows.append(r)
    assert len(mrows)==113,len(mrows)
    old_qs=[];results=[]
    for r in mrows:
        key=vkey(r);st=stab.get(key,{})
        fitted=r['status']=='PILOT_MODEL_FITTED'
        if fitted:
            assert len(st)==2,(key,st)
        else:assert not st,(key,st)
        b=num(r['beta_per_decade']);se=num(r['se_beta']);d=num(r['pearson_dispersion']);ns=num(r['n_model_strata']);nr=num(r['n_model_regions']);
        df=int(ns-nr-1) if math.isfinite(ns) and math.isfinite(nr) else -1
        p='';ci_lo='';ci_hi='';phi='';q='';t_stat='';seadj=''
        if fitted and math.isfinite(b) and math.isfinite(se) and se>0 and math.isfinite(d) and df>=1:
            phi=max(1.0,d);seadj=se*math.sqrt(phi);t_stat=b/seadj;p=2*t_sf(t_stat,df)
            crit=t_ppf_975(df);ci_lo=math.exp(max(-700,b-crit*seadj));ci_hi=math.exp(min(700,b+crit*seadj))
            p=min(1,max(0,p))
        year=st.get('YEAR',{});reg=st.get('REGION',{})
        stable_year=(fitted and flag(year.get('all_refits_successful')) and flag(year.get('direction_consistent_when_fitted')) and flag(year.get('effect_within_twofold_log_OR')))
        stable_reg=(fitted and flag(reg.get('all_refits_successful')) and flag(reg.get('direction_consistent_when_fitted')) and flag(reg.get('effect_within_twofold_log_OR')))
        item={**r,'quasi_phi_floor1':f'{phi:.7g}' if phi!='' else '',
              'quasi_residual_df_approx':df if fitted else '',
              'quasi_SE_scaled':f'{seadj:.8g}' if seadj!='' else '',
              'quasi_t_statistic':f'{t_stat:.8g}' if t_stat!='' else '',
              'quasi_Wald_t_p_EXPLORATORY':f'{p:.10g}' if p!='' else '',
              'quasi_Wald_OR95_low':f'{ci_lo:.8g}' if ci_lo!='' else '',
              'quasi_Wald_OR95_high':f'{ci_hi:.8g}' if ci_hi!='' else '',
              'year_leaveouts_all_ok':str(flag(year.get('all_refits_successful'))).upper() if fitted else '',
              'year_leaveouts_direction_consistent':str(flag(year.get('direction_consistent_when_fitted'))).upper() if fitted else '',
              'year_leaveouts_effect_within_twofold':str(flag(year.get('effect_within_twofold_log_OR'))).upper() if fitted else '',
              'region_leaveouts_all_ok':str(flag(reg.get('all_refits_successful'))).upper() if fitted else '',
              'region_leaveouts_direction_consistent':str(flag(reg.get('direction_consistent_when_fitted'))).upper() if fitted else '',
              'region_leaveouts_effect_within_twofold':str(flag(reg.get('effect_within_twofold_log_OR'))).upper() if fitted else '',
              'year_stability_triple_check':str(stable_year).upper(),
              'region_stability_triple_check':str(stable_reg).upper(),
              'both_holdout_triple_checks':str(stable_year and stable_reg).upper(),
              'resistance_evidence_label':'NOT_CURATED','selection_inference':'NOT_ESTABLISHED',
              '_p_num':p}
        results.append(item)
    pvals=[x['_p_num'] if x['_p_num']!='' else 1.0 for x in results]
    qvals=bh(pvals)
    for r,q in zip(results,qvals):
        r['quasi_BH_q_113_attempted_EXPLORATORY']=f'{q:.10g}' if r['_p_num']!='' else ''
    outcols=[x for x in results[0].keys() if not x.startswith('_')]
    write_table(out/'03_all22_temporal_pilot_quasiWald_and_leaveout.tsv',outcols,results)
    write_table(out/'04_K13_pilot_quasiWald_uncurated.tsv',outcols,[r for r in results if r['gene_symbol']=='K-13'])
    gene_counts=collections.defaultdict(collections.Counter)
    for r in results:
        c=gene_counts[(r['gene_id'],r['gene_symbol'])]
        c['attempted']+=1
        if r['status']=='PILOT_MODEL_FITTED':
            c['fitted']+=1
            c['overdisp_gt2']+=int(num(r['pearson_dispersion'])>2)
            c['year_trip']+=int(r['year_stability_triple_check']=='TRUE')
            c['region_trip']+=int(r['region_stability_triple_check']=='TRUE')
            c['both_trip']+=int(r['both_holdout_triple_checks']=='TRUE')
            c['quasi_p_lt_005']+=int(num(r['quasi_Wald_t_p_EXPLORATORY'])<0.05)
            c['quasi_q_lt_005']+=int(num(r['quasi_BH_q_113_attempted_EXPLORATORY'])<0.05)
    hgene=['gene_id','gene_symbol','n_gene_sites','n_temporal_attempted','n_temporal_fitted','n_fitted_dispersion_above_2',
           'n_all_year_refit_and_direction_and_magnitude_stable','n_all_region_refit_and_direction_and_magnitude_stable',
           'n_both_stability_checks','n_quasiWald_p_below_005_EXPLORATORY','n_quasiBH_q_below_005_EXPLORATORY',
           'interpretation']
    geneout=[]
    for gid,gname in sorted(gene_symbol.items(),key=lambda r:r[1]):
        c=gene_counts[(gid,gname)]
        geneout.append(dict(gene_id=gid,gene_symbol=gname,n_gene_sites=gene_nsites[gid],
            n_temporal_attempted=c['attempted'],n_temporal_fitted=c['fitted'],n_fitted_dispersion_above_2=c['overdisp_gt2'],
            n_all_year_refit_and_direction_and_magnitude_stable=c['year_trip'],
            n_all_region_refit_and_direction_and_magnitude_stable=c['region_trip'],n_both_stability_checks=c['both_trip'],
            n_quasiWald_p_below_005_EXPLORATORY=c['quasi_p_lt_005'],n_quasiBH_q_below_005_EXPLORATORY=c['quasi_q_lt_005'],
            interpretation='Exploratory statistical evidence only; no gene/variant classified as resistance or selection'))
    write_table(out/'05_22gene_model_synthesis.tsv',hgene,geneout)
    n_quasi=sum(x['quasi_BH_q_113_attempted_EXPLORATORY']!='' and num(x['quasi_BH_q_113_attempted_EXPLORATORY'])<0.05 for x in results)
    n_both=sum(x['both_holdout_triple_checks']=='TRUE' for x in results)
    report=[
      'PF22 STAGE 9 — HISTORICAL DESCRIPTION AND MODEL SENSITIVITY (EXPLORATORY)',
      'Input: established Stage 5 v2 annual descriptive table, Stage 7 pilot results, Stage 8 robustness summaries',
      'Source master VCF and genotype calls: NOT MODIFIED',
      f'Gene targets: {len(gene_nsites)}',f'Gene-ID supported sites: {sum(gene_nsites.values())}',
      f'Annual variant x year x scenario rows: {nrows}',
      f'Gene x year x scenario rows: {len(gene_year)}',
      f'Modern GT_recorded/PURE_GT models attempted: {len(results)}',
      f'Modern GT_recorded/PURE_GT fitted: {sum(x["status"]=="PILOT_MODEL_FITTED" for x in results)}',
      'Source Stage 8 refits: 1012; OK 897; LOW_INFORMATION 78; BOUNDARY_OR_CONVERGENCE_RISK 37',
      f'Fitted models passing all YEAR and REGION triple stability checks: {n_both}',
      f'Exploratory quasi-Wald q<0.05 among 113 attempted: {n_quasi}',
      'Quasi-Wald approach: Stage7 beta and SE multiplied by sqrt(max(Pearson dispersion,1)); two-sided Student t approximation',
      'Approximate residual degrees of freedom = number of fitted year-region strata - (number of represented regions + 1).',
      'Exploratory BH includes all 113 attempted primary sites; non-fitted models contribute p=1 to the correction.',
      'Quasi-Wald does not refit site effects, correct sequencing batch/population structure, or prove robust evolutionary selection.',
      'Pure ALT prevalence = ALT-only/(ALT-only+REF-only); mixed GT omitted. Inclusive carrier proportion is sensitivity, NOT allele frequency.',
      'Wilson 95% intervals are descriptive binomial intervals and do NOT account for clustering, non-independent linked sites or technical bias.',
      'No ALT in recorded genotypes is not evidence of universally callable reference genotypes.',
      'Gene-year variation in count of observed polymorphic sites is affected by callability and sample size; not directly genetic diversity.',
      'K13 resistance evidence NOT CURATED. No resistance-validated label assigned; no causal/evolutionary claims.',
      'No single QC threshold adopted; Stage9 does not freeze final variant eligibility.',
      '', 'Input SHA256 checksums:'
    ]
    for f in (fannual,fglobal,fmodel,fstab,frefit):report.append(f'{f.name}: {sha256(f)}')
    (out/'STAGE9_REPORT.txt').write_text('\n'.join(report)+'\n')
    print('\n'.join(report[:19]));print('SUCCESS:',out)

if __name__=='__main__':main()
