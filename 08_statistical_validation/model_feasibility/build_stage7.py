#!/usr/bin/env python3
"""PF22 Stage7: 22-gene full-register and provisional model-design audit.
Reads unmodified Stage5 v2 and Stage6 outputs. Python 3 standard library only.
Never changes the master VCF. No association p-values or resistance status inferred.
"""
import argparse, collections, csv, datetime, gzip, hashlib, os, pathlib, sys

SCENARIOS = ('GT_recorded','GT_DP5','GT_DP10')
MODERN_START, MODERN_END = 2014, 2022
HEADERS = ('gene_id','gene_symbol','chrom','pos','ref','alt','effect','amino_acid_change','protein_change')

def write_tsv(path, header, rows):
    with open(path,'w',newline='',encoding='utf-8') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(header);w.writerows(rows)

def iter_tsv(path):
    op=gzip.open if str(path).endswith('.gz') else open
    with op(path,'rt',encoding='utf-8',newline='') as f:
        yield from csv.DictReader(f,delimiter='\t')

def key(r):return (r['gene_id'],r['chrom'],str(r['pos']),r['ref'],r['alt'],r['scenario'])

def i(r,c): return int(r[c])

def hash_file(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for chunk in iter(lambda:f.read(1024*1024),b''):h.update(chunk)
    return h.hexdigest()

def main():
    a=argparse.ArgumentParser()
    a.add_argument('--root',default=os.path.expanduser('~/Documents/non_conventional_manuscript/plasmodium'))
    a.add_argument('--outdir',default=None)
    opt=a.parse_args();root=pathlib.Path(opt.root).expanduser().resolve()
    out=pathlib.Path(opt.outdir).expanduser().resolve() if opt.outdir else root/'Pf22_Stage7_AnalysisDesign_v1'/'results'
    out.mkdir(exist_ok=True,parents=True)
    p6=root/'Pf22_Stage6_PanelReadiness_v1'/'results'/'Pf22_site_readiness_all22.tsv'
    p5=root/'Pf22_Stage5_22Gene_v2'/'results'/'all22_site_year_region_carrier_descriptive.tsv.gz'
    pg=root/'Pf22_Stage6_PanelReadiness_v1'/'results'/'Pf22_gene_readiness_all22.tsv'
    pr=root/'Pf22_results_v2'/'Pf22_study_samples_1969.txt'
    for p in (p6,p5,pg,pr):
        if not p.is_file():sys.exit('Missing input file: '+str(p))
    check=collections.defaultdict(lambda: {'samples':0,'pure':0,'alt':0,'ref':0,'mixed':0,'called':0,'years':set(), 'regions':collections.defaultdict(set), 'regions19':set(), 'r19':{}, 'called19':0, 'n19':0,'alt19':0,'ref19':0})
    ready={key(r):r for r in iter_tsv(p6)}
    if len(ready)!=18960: raise ValueError('Unexpected unique 22-gene site x scenario rows: '+str(len(ready)))
    n_yr_rows=0; site_nstrata=collections.Counter();yearreg=set();input_bad=0
    for r in iter_tsv(p5):
        k=key(r);n_yr_rows+=1
        if k not in ready:raise ValueError('Unmatched variant key in Stage5: '+str(k))
        if r['period']!='year_region':raise ValueError('Unexpected Stage5 period')
        nr=i(r,'n_ref_only');na=i(r,'n_alt_only');nm=i(r,'n_mixed');nc=i(r,'n_called');n=i(r,'n_samples');mis=i(r,'n_missing_or_excluded')
        if nr+na+nm!=nc or nc+mis!=n or na+nm!=i(r,'n_alt_carrier'):input_bad+=1
        site_nstrata[k]+=1;yr=int(r['year']);rg=r['region'];yearreg.add((yr,rg))
        if MODERN_START<=yr<=MODERN_END:
            d=check[k];d['samples']+=n;d['pure']+=nr+na;d['alt']+=na;d['ref']+=nr;d['mixed']+=nm;d['called']+=nc
            if nr+na>=10:
                d['years'].add(yr);d['regions'][rg].add(yr)
            if yr==2019:
                d['n19']+=n;d['called19']+=nc;d['alt19']+=na;d['ref19']+=nr
                d['r19'][rg]=(nr+na,na,nr)
    if input_bad:raise ValueError(f'{input_bad} Stage5 rows fail genotype count reconciliation')
    if n_yr_rows!=6320*3*33:raise ValueError(f'Expected 625680 year-region rows, got {n_yr_rows}')
    if min(site_nstrata.values())!=33 or max(site_nstrata.values())!=33:raise ValueError('Incomplete site-stratum grid')
    if len(yearreg)!=33:raise ValueError('Unexpected number of year x region strata')

    register=[];selected=set();selected19=set();summary=collections.defaultdict(lambda:collections.Counter())
    catc=collections.Counter();gene_names={}
    for k,r in sorted(ready.items()):
        d=check[k];sc=k[-1]; gene=r['gene_symbol'];gene_names[r['gene_id']]=gene
        comparable=r['descriptive_QC_category']=='TWO_ERA_90PCT_AND_GE5_ALT'
        model_regs=sorted(rg for rg,years in d['regions'].items() if len(years)>=2)
        model_eligible=(d['samples']>0 and d['called']/d['samples']>=.70 and len(d['years'])>=3 and len(model_regs)>=2 and d['pure']>=100 and d['alt']>=10 and d['ref']>=10)
        s19=[rg for rg,vals in d['r19'].items() if vals[0]>=10]
        het2019=(len(s19)>=3 and d['alt19']>=10 and d['ref19']>=10 and d['n19']>0 and d['called19']/d['n19']>=.70)
        if model_eligible:selected.add(k)
        if het2019:selected19.add(k)
        grp=(r['gene_id'],gene,sc);summary[grp]['sites']+=1
        if comparable:summary[grp]['cross_era_comparable']+=1
        if model_eligible:summary[grp]['model_feasible_modern']+=1
        if het2019:summary[grp]['2019_region_feasible']+=1
        if model_eligible and not comparable:summary[grp]['modern_not_cross_era']+=1
        if comparable and not model_eligible:summary[grp]['cross_era_not_model_feasible']+=1
        catc[(sc,r['descriptive_QC_category'])]+=1
        register.append([*[r[x] for x in HEADERS], sc,r['n_called'],r['n_alt_carrier'],r['n_mixed'],r['callrate_early'],r['callrate_recent'],r['descriptive_QC_category'],
          d['samples'],d['called'],d['pure'],d['alt'],d['ref'],d['mixed'],f"{d['called']/d['samples']:.6f}" if d['samples'] else '',
          len(d['years']),len(model_regs),','.join(model_regs),'YES' if model_eligible else 'NO','YES' if het2019 else 'NO',
          'YES' if comparable else 'NO','NOT_FINAL','NOT_CURATED'])
    header=[*HEADERS,'scenario','n_called_whole_cohort','n_ALT_carriers_whole_cohort','n_mixed_whole_cohort','GT_call_rate_pre2016','GT_call_rate_2016plus','existing_Stage6_QC_category',
          'n_2014_2022_samples','n_2014_2022_called','n_2014_2022_pure_called','n_2014_2022_ALT_only','n_2014_2022_REF_only','n_2014_2022_mixed','GT_call_rate_2014_2022',
          'n_modern_years_with_ge10_pure_calls','n_repeat_regions','repeat_regions','provisional_2014_2022_region_adjusted_model_gate','provisional_2019_regional_heterogeneity_gate',
          'exploratory_cross_era_comparable','final_model_eligibility','resistance_evidence_status']
    write_tsv(out/'01_full_22gene_analysis_register.tsv',header,register)
    genes=sorted(set((k[0],r['gene_symbol']) for k,r in ready.items()))
    summary_rows=[]
    for gid,gene in genes:
        for sc in SCENARIOS:
            d=summary[(gid,gene,sc)]
            summary_rows.append((gid,gene,sc,d['sites'],d['cross_era_comparable'],d['model_feasible_modern'],d['modern_not_cross_era'],d['cross_era_not_model_feasible'],d['2019_region_feasible']))
    write_tsv(out/'02_gene_model_feasibility_all22.tsv',('gene_id','gene_symbol','scenario','n_sites','n_cross_era_90pct_ge5','n_modern_region_adjusted_gate','n_modern_only_not_crossera','n_crossera_not_modern_gate','n_2019_region_gate'),summary_rows)
    # Write proposed model input only for feasible variants. For adjusted trend, include repeated regions only.
    model_cols=[*HEADERS,'scenario','year','region','n_samples','n_called','n_ref_only','n_alt_only','n_mixed','n_alt_carrier','n_pure_called','modern_region_repeat_valid','model_type']
    trendpath=out/'03_model_strata_modern_2014_2022.tsv';r19path=out/'04_model_strata_2019_region.tsv'
    with open(trendpath,'w',newline='',encoding='utf-8') as fo,open(r19path,'w',newline='',encoding='utf-8') as f19:
        w=csv.writer(fo,delimiter='\t',lineterminator='\n');w19=csv.writer(f19,delimiter='\t',lineterminator='\n')
        w.writerow(model_cols);w19.writerow(model_cols)
        trend_rows=0;region_rows=0
        for r in iter_tsv(p5):
            k=key(r);yr=int(r['year']); rg=r['region'];nr=i(r,'n_ref_only');na=i(r,'n_alt_only');nm=i(r,'n_mixed')
            d=check[k]; repeated=rg in d['regions'] and len(d['regions'][rg])>=2
            row=[*[r[x] for x in HEADERS],r['scenario'],yr,rg,r['n_samples'],r['n_called'],nr,na,nm,r['n_alt_carrier'],nr+na,'YES' if repeated else 'NO', '']
            if k in selected and MODERN_START<=yr<=MODERN_END and repeated and nr+na>0:
                row[-1]='MODERN_REGION_ADJUSTED';w.writerow(row);trend_rows+=1
            if k in selected19 and yr==2019 and nr+na>=10:
                row[-1]='SINGLE_YEAR_2019_REGION';w19.writerow(row);region_rows+=1
    write_tsv(out/'05_input_checksums.tsv',('file','sha256','bytes'),[(str(p.relative_to(root)),hash_file(p),p.stat().st_size) for p in (p5,p6,pg,pr)])
    rep=[
        'PF22 STAGE 7 — PROVISIONAL 22-GENE ANALYSIS DESIGN / MODEL FEASIBILITY',
        'UTC: '+datetime.datetime.now(datetime.timezone.utc).isoformat(),
        'Read-only sources: Stage 5 v2, Stage 6, 1,969-sample roster; master VCF NOT modified',
        f'Genes: {len(genes)}; gene-supported sites: {len(ready)//3}; site x scenario rows: {len(ready)}',
        f'Stage5 year-region rows verified: {n_yr_rows}; observed year-region cells: {len(yearreg)}',
        f'Provisional modern model strata rows: {trend_rows}; 2019 regional rows: {region_rows}',
        '', 'The analysis register retains ALL 6,320 sites for each of three scenarios.',
        'The 2016 era split is DIAGNOSTIC only. No final variant exclusion rule adopted.',
        'Modern pilot = collection years 2014-2022, NOT the full 1966-2022 historical period.',
        'Historical samples remain in descriptive tables; regional and temporal confounding remains a limitation.',
        'Feasibility gate (NOT final SNP eligibility): modern 2014-22 recorded GT callrate >=70%;',
        '  >=3 distinct years with >=10 pure calls; >=2 regions each with >=10 pure calls in >=2 years;',
        '  >=100 modern pure (0/0 or 1/1) calls; >=10 pure ALT calls AND >=10 pure REF calls.',
        'Region-adjusted pilot model input restricts to regions measured across >=2 years with >=10 pure calls.',
        '2019 pilot regional gate: >=3 regions with >=10 pure calls; >=10 pure ALT and REF;',
        '  GT completeness >=70% within 2019. For same-year contrasts only.',
        'Primary pilot response: pure ALT vs pure REF. Mixed 0/1 calls excluded (reported separately).',
        'Secondary sensitivity: ALT carrier (ALT-only + mixed) vs REF-only, all called GT.',
        'GT_DP5 and GT_DP10 are sensitivity runs; no DP/GQ threshold treated as validated accuracy guarantee.',
        'No GQ and RGQ harmonisation imposed. No final AF or molecular resistance labels inferred.',
        'PX1 E1023G absent, not assigned 0/0. CYTB excluded according to nuclear 22-gene scope.',
        'Analytical p-values from a subsequent model run are exploratory, not confirmation of selection.',
    ]
    for sc in SCENARIOS:
        sub=[r for r in summary_rows if r[2]==sc]
        rep.append(f'{sc}: cross-era comparable {sum(z[4] for z in sub)}; 2014-22 provisional model variants {sum(z[5] for z in sub)}; 2019 region variants {sum(z[8] for z in sub)}')
    (out/'STAGE7_DESIGN_REPORT.txt').write_text('\n'.join(rep)+'\n',encoding='utf-8')
    print('\n'.join(rep)); print('SUCCESS:',out)

if __name__=='__main__':main()
