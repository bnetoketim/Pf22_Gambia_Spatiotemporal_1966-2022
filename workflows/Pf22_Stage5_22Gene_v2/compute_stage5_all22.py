#!/usr/bin/env python3
"""Pf22 Stage 5 v2: equal-scope descriptive GT + DP sensitivity for ALL 22 genes.

Reads the original study-only VCF (read-only), Stage 1 metadata, and Stage 4
site-scenario evidence. Outputs all 6,320 target-gene-annotated sites and
ALL year-region strata, including sites with <5 alternate carriers.

No allele frequencies in haploid genomes, resistance validation, historical
exclusion, differential test, or genotype recoding are claimed. Python stdlib.
"""
import argparse, csv, gzip, hashlib, math, sys
from collections import Counter, defaultdict
from pathlib import Path
from array import array

SCENARIOS=('GT_recorded','GT_DP5','GT_DP10')
FREQ_FIELDS=['n_samples','n_called','n_missing_or_excluded','n_ref_only','n_alt_only','n_mixed',
             'n_alt_carrier','gt_call_rate','alt_carrier_fraction_including_mixed',
             'carrier_wilson95_low','carrier_wilson95_high',
             'pure_alt_fraction_excluding_mixed','n_pure_called','flag_samples_lt10','flag_called_lt10']
SITE_FIELDS=['gene_id','gene_symbol','chrom','pos','ref','alt','effect','amino_acid_change','protein_change',
             'scenario','period','year','region']+FREQ_FIELDS
KEY_FIELDS=('chrom','pos','ref','alt')


def rows_tsv(p):
    opener=gzip.open if str(p).endswith('.gz') else open
    with opener(p,'rt',encoding='utf-8-sig',newline='') as f:
        yield from csv.DictReader(f,delimiter='\t')


def writer(path,fields):
    path.parent.mkdir(parents=True,exist_ok=True)
    opener=gzip.open if str(path).endswith('.gz') else open
    f=opener(path,'wt',encoding='utf-8',newline='') if opener is open else opener(path,'wt',encoding='utf-8',newline='',compresslevel=5)
    w=csv.DictWriter(f,fieldnames=fields,delimiter='\t',lineterminator='\n',extrasaction='ignore')
    w.writeheader()
    return f,w


def write_rows(path,fields,rs):
    f,w=writer(path,fields)
    with f:
        for r in rs:w.writerow(r)


def key(r):return tuple(str(r[k]) for k in KEY_FIELDS)


def sha256(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    return h.hexdigest()


def ann_values(info, gene_id):
    d={}
    for t in info.split(';'):
        if '=' in t:
            a,b=t.split('=',1)
            if a in ('SNPEFF_AMINO_ACID_CHANGE','ANN','SNPEFF_EFFECT'):d[a]=b
    proteins=[]
    for ann in d.get('ANN','').split(','):
        fields=ann.split('|')
        if len(fields)>10 and fields[4]==gene_id and fields[10] and fields[10] not in proteins:
            proteins.append(fields[10])
    return d.get('SNPEFF_AMINO_ACID_CHANGE',''),','.join(proteins)


def wilson(x,n):
    if not n:return ('','')
    z=1.959963984540054
    p=x/n;d=1+z*z/n;mid=(p+z*z/(2*n))/d
    hw=z*math.sqrt(p*(1-p)/n+z*z/(4*n*n))/d
    return (round(max(0,mid-hw),6),round(min(1,mid+hw),6))


def rowfreq(v,n):
    called,ref,alt,mixed,car=v
    if called!=ref+alt+mixed or car!=alt+mixed or called>n:
        raise ValueError('Genotype-class count imbalance '+str((v,n)))
    low,high=wilson(car,called)
    pure=ref+alt
    return dict(n_samples=n,n_called=called,n_missing_or_excluded=n-called,
                n_ref_only=ref,n_alt_only=alt,n_mixed=mixed,n_alt_carrier=car,
                gt_call_rate=round(called/n,6) if n else '',
                alt_carrier_fraction_including_mixed=round(car/called,6) if called else '',
                carrier_wilson95_low=low,carrier_wilson95_high=high,
                pure_alt_fraction_excluding_mixed=round(alt/pure,6) if pure else '',
                n_pure_called=pure,flag_samples_lt10=int(n<10),flag_called_lt10=int(called<10))


def sum_vectors(vectors):
    ret=[0]*5
    for v in vectors:
        for j in range(5):ret[j]+=v[j]
    return ret


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for a in ('vcf','metadata','targets','stage4-sites','stage4-candidate-strata','stage4-genes','outdir'):
        p.add_argument('--'+a,required=True)
    args=p.parse_args();out=Path(args.outdir);out.mkdir(parents=True,exist_ok=True)
    paths={x.replace('-','_'):Path(getattr(args,x.replace('-','_'))) for x in ('vcf','metadata','targets','stage4-sites','stage4-candidate-strata','stage4-genes')}
    for name,pp in paths.items():
        if not pp.is_file():raise FileNotFoundError(f'{name}: {pp}')
    targets=list(rows_tsv(paths['targets']))
    if len(targets)!=22 or len({r['gene_id'] for r in targets})!=22:
        raise ValueError('Expected exactly 22 unique nuclear genes in manifest')
    genes={r['gene_id']:r for r in targets}
    gene_order=list(genes)
    order_num={g:i for i,g in enumerate(gene_order)}
    metadata={}
    strata=Counter();years=Counter();regions=Counter();eras=Counter()
    for r in rows_tsv(paths['metadata']):
        sid=r['sample_id'].strip();year=r['year_exact'].strip();reg=r['region'].strip()
        if not sid or sid in metadata or len(year)!=4 or not year.isdigit() or not reg:
            raise ValueError('Duplicate/invalid metadata record')
        era='pre2016' if int(year)<2016 else '2016plus'
        metadata[sid]=(year,reg,era)
        strata[year,reg]+=1;years[year]+=1;regions[reg]+=1;eras[era]+=1
    if len(metadata)!=1969 or eras!=Counter({'pre2016':765,'2016plus':1204}) or len(strata)!=33:
        raise ValueError('Unexpected metadata/sample era/stratum counts')
    ordered_strata=sorted(strata,key=lambda x:(int(x[0]),x[1]));idx={k:i for i,k in enumerate(ordered_strata)}
    ordered_years=sorted(years,key=int)
    observed_year_regions=defaultdict(set)
    for y,r in ordered_strata:observed_year_regions[y].add(r)
    sample_order=None
    site_by_key={}
    for r in rows_tsv(paths['stage4_sites']):
        k=key(r);sc=r['scenario'];gid=r['gene_id']
        if sc not in SCENARIOS or gid not in genes or r['gene_symbol']!=genes[gid]['symbol']:
            raise ValueError('Stage 4 site gene mismatch')
        if (k,sc) in site_by_key:raise ValueError('Duplicate site/scenario '+str((k,sc)))
        site_by_key[k,sc]=r
    site_keys={k for k,sc in site_by_key}
    if len(site_keys)!=6320 or len(site_by_key)!=18960:
        raise ValueError('Expected 6320 gene-supported unique variant records and 3 scenarios each')
    candidate_strata={}
    for r in rows_tsv(paths['stage4_candidate_strata']):
        t=(key(r),r['year'],r['region'],r['scenario'])
        if t in candidate_strata:raise ValueError('Duplicate Stage4 candidate/year/region row')
        candidate_strata[t]=r
    if len(candidate_strata)!=535*33*3:
        raise ValueError('Unexpected Stage4 stratum records')
    expected_genes={}
    for r in rows_tsv(paths['stage4_genes']):
        expected_genes[r['gene_id'],r['scenario']]=r
    if len(expected_genes)!=66:raise ValueError('Expected 22 x 3 Stage4 gene summaries')

    # NOTE: vectors are [called, ref-only, alt-only, mixed, ALT carrier]; three
    # scenarios per year-region stratum. Site arrays are discarded after writing.
    raw_gt={'0/0':1,'0|0':1,'1/1':2,'1|1':2,'0/1':3,'1/0':3,'0|1':3,'1|0':3}
    all_site_fields=SITE_FIELDS+['flag_era_coverage_problem','flag_potential_small_denom']
    site_files={
        'stratum':out/'all22_site_year_region_carrier_descriptive.tsv.gz',
        'annual':out/'all22_site_annual_carrier_descriptive.tsv.gz',
        'era':out/'all22_site_era_carrier_descriptive.tsv.gz',
        'global':out/'all22_site_global_carrier_descriptive.tsv.gz',
    }
    writers={};handles=[]
    for typ,path in site_files.items():
        f,w=writer(path,all_site_fields);handles.append(f);writers[typ]=w
    # Per gene/sample per scenario called, mixed observation matrices, plus
    # aggregate per gene/time-and-region scenario [called, ref, alt, mixed, car].
    gene_calls={g:[array('I',[0])*1969 for _ in SCENARIOS] for g in gene_order}
    gene_mixed={g:[array('I',[0])*1969 for _ in SCENARIOS] for g in gene_order}
    gene_strata=defaultdict(lambda:[0]*5)
    gene_effect=Counter()
    site_per_gene=Counter()
    audits=[];scanned=0;matched=set();cross_checks=0;candidate_validated=0
    curation=[];nonzero_carriers=Counter();all22_sites=[]
    sample_strata=[]

    def emit(which,desc,v,n,flag_era=0):
        fr=rowfreq(v,n)
        writers[which].writerow({**desc,**fr,'flag_era_coverage_problem':flag_era,
                                  'flag_potential_small_denom':int(n<10 or fr['n_called']<10)})

    try:
      with gzip.open(paths['vcf'],'rt',encoding='utf8') as f:
        for line in f:
            if line.startswith('##'):continue
            if line.startswith('#CHROM'):
                sample_order=line.rstrip('\n\r').split('\t')[9:]
                if len(sample_order)!=1969 or len(set(sample_order))!=1969 or set(sample_order)!=set(metadata):
                    raise ValueError('VCF sample roster mismatch')
                sample_strata=[idx[metadata[s][:2]] for s in sample_order]
                sample_era=[metadata[s][2] for s in sample_order]
                continue
            if line.startswith('#'):continue
            if sample_order is None:raise ValueError('Missing #CHROM header')
            scanned+=1
            parts=line.rstrip('\r\n').split('\t')
            if len(parts)!=9+1969:raise ValueError(f'Incorrect VCF field count at record {scanned}')
            k=(parts[0],parts[1],parts[3],parts[4])
            if k not in site_keys:continue
            if k in matched:raise ValueError('Duplicate VCF variant key')
            matched.add(k)
            r=site_by_key[k,'GT_recorded'];gid=r['gene_id'];symbol=r['gene_symbol'];effect=r['effect']
            site_per_gene[gid]+=1;gene_effect[gid,effect]+=1
            aa,protein=ann_values(parts[7],gid)
            fmt=parts[8].split(':')
            if 'GT' not in fmt or 'DP' not in fmt:raise ValueError('Expected GT and DP FORMAT')
            gtpos=fmt.index('GT');dppos=fmt.index('DP')
            S=[[0]*5 for _ in range(33*3)]
            sample_gp=gene_calls[gid];sample_mp=gene_mixed[gid]
            for i,cell in enumerate(parts[9:]):
                vals=cell.split(':');gt=vals[gtpos] if gtpos<len(vals) else '.'
                cat=raw_gt.get(gt)
                if cat is None:
                    if gt not in ('.','./.','.|.'):
                        raise ValueError(f'Unrecognised genotype {gt!r} at {k}, {sample_order[i]}')
                    continue
                try:depth=float(vals[dppos]) if dppos<len(vals) and vals[dppos]!='.' else -1.0
                except ValueError:depth=-1.0
                if depth<0:nvalid=1
                elif depth>=10:nvalid=3
                elif depth>=5:nvalid=2
                else:nvalid=1
                jj=sample_strata[i]*3
                for s in range(nvalid):
                    v=S[jj+s]
                    v[0]+=1;v[cat]+=1
                    if cat!=1:v[4]+=1
                    sample_gp[s][i]+=1
                    if cat==3:sample_mp[s][i]+=1
            # Strict independence check: both-era counts across all 6320 x 3.
            strata_aggs={}
            for s,sc in enumerate(SCENARIOS):
                a=sum_vectors(S[3*j+s] for j,(y,reg) in enumerate(ordered_strata) if int(y)<2016)
                b=sum_vectors(S[3*j+s] for j,(y,reg) in enumerate(ordered_strata) if int(y)>=2016)
                stage4=site_by_key[k,sc]
                for z,prefix in ((a,'pre2016'),(b,'2016plus')):
                    if (z[0]!=int(stage4['called_'+prefix]) or
                        z[4]!=int(stage4['alt_carrier_'+prefix]) or
                        z[3]!=int(stage4['mixed_'+prefix])):
                        raise ValueError(f'Stage4 era count discrepancy at {k} {sc} {prefix}')
                    cross_checks+=3
                strata_aggs[sc]=(a,b)
            for j,(y,reg) in enumerate(ordered_strata):
                n=strata[y,reg]
                for s,sc in enumerate(SCENARIOS):
                    v=S[j*3+s]
                    gene_vec=gene_strata[(gid,y,reg,sc)]
                    for q in range(5):gene_vec[q]+=v[q]
                    old=candidate_strata.get((k,y,reg,sc))
                    if old is not None:
                        if (v[0]!=int(old['n_called']) or v[1]!=int(old['n_ref_only']) or
                            v[2]!=int(old['n_alt_only']) or v[3]!=int(old['n_mixed']) or
                            v[4]!=int(old['n_alt_carrier'])):
                            raise ValueError(f'Stage4 stratum discrepancy {k} {y} {reg} {sc}')
                        candidate_validated+=1
                    desc=dict(gene_id=gid,gene_symbol=symbol,chrom=k[0],pos=k[1],ref=k[2],alt=k[3],
                              effect=effect,amino_acid_change=aa,protein_change=protein,
                              scenario=sc,period='year_region',year=y,region=reg)
                    emit('stratum',desc,v,n,int(strata_aggs[sc][1][0]==0))
            # Annual and era aggregates by site: stratum counts retained in denominators.
            for s,sc in enumerate(SCENARIOS):
                for y in ordered_years:
                    v=sum_vectors(S[3*j+s] for j,(yy,reg) in enumerate(ordered_strata) if yy==y)
                    desc=dict(gene_id=gid,gene_symbol=symbol,chrom=k[0],pos=k[1],ref=k[2],alt=k[3],
                              effect=effect,amino_acid_change=aa,protein_change=protein,
                              scenario=sc,period='annual_unadjusted',year=y,region='ALL_REGIONS')
                    emit('annual',desc,v,years[y],int(strata_aggs[sc][1][0]==0))
                for era,vec in (('pre2016',strata_aggs[sc][0]),('2016plus',strata_aggs[sc][1])):
                    desc=dict(gene_id=gid,gene_symbol=symbol,chrom=k[0],pos=k[1],ref=k[2],alt=k[3],
                              effect=effect,amino_acid_change=aa,protein_change=protein,
                              scenario=sc,period=era,year='ALL',region='ALL_REGIONS')
                    emit('era',desc,vec,eras[era],int(strata_aggs[sc][1][0]==0))
                v=sum_vectors(strata_aggs[sc]);desc=dict(gene_id=gid,gene_symbol=symbol,chrom=k[0],pos=k[1],ref=k[2],alt=k[3],
                          effect=effect,amino_acid_change=aa,protein_change=protein,
                          scenario=sc,period='whole_cohort',year='ALL',region='ALL_REGIONS')
                emit('global',desc,v,1969,int(strata_aggs[sc][1][0]==0))
                if sc=='GT_recorded':
                    nonzero_carriers[gid]+=int(v[4]>0)
                    all22_sites.append({**desc,'n_called':v[0], 'n_alt_carrier':v[4], 'n_mixed':v[3],
                                        'call_rate_pre2016':round(strata_aggs[sc][0][0]/eras['pre2016'],6),
                                        'call_rate_2016plus':round(strata_aggs[sc][1][0]/eras['2016plus'],6),
                                        'flag_absent_recent_calls':int(strata_aggs[sc][1][0]==0),
                                        'candidate_90pct_both_eras_5_carriers':int(site_by_key[k,sc]['candidate_both90_ge5']),
                                        'resistance_evidence_status':'NOT_ASSESSED_NEEDS_CURATED_VARIANT_LEVEL_SOURCE'})
    finally:
        for h in handles:h.close()
    if scanned!=8011 or len(matched)!=6320 or candidate_validated!=535*33*3 or len(all22_sites)!=6320:
        raise ValueError(f'VCF/Stage4 reconciliation mismatch: {(scanned,len(matched),candidate_validated,len(all22_sites))}')
    if site_per_gene!={g:int(expected_genes[g,'GT_recorded']['n_gene_sites']) for g in gene_order}:
        raise ValueError('Gene site counts differ from Stage4')
    # All 22 genes, 3 scenarios, no PX1/NFS1-special main analysis.
    gene_rows=[]
    for gid in gene_order:
        for sc in SCENARIOS:
            cur=[site_by_key[k,sc] for k in site_keys if site_by_key[k,sc]['gene_id']==gid]
            xp=expected_genes[gid,sc];N=len(cur)
            raw={a:sum(int(r[a]) for r in cur) for a in ('candidate_altcarriers_ge5','callability_both90','candidate_both90_ge5')}
            n_recent0=sum(int(r['called_2016plus'])==0 for r in cur)
            if (N!=int(xp['n_gene_sites']) or raw['candidate_altcarriers_ge5']!=int(xp['n_ge5_carriers']) or
               raw['callability_both90']!=int(xp['n_both90']) or
               raw['candidate_both90_ge5']!=int(xp['n_ge5_both90']) or
               n_recent0!=int(xp['n_zero_recent_calls'])):
                raise ValueError('Gene/scenario summary discrepancy '+str((gid,sc)))
            called_pre=sum(int(r['called_pre2016']) for r in cur)
            called_post=sum(int(r['called_2016plus']) for r in cur)
            gene_rows.append(dict(gene_id=gid,gene_symbol=genes[gid]['symbol'],chrom=genes[gid]['chrom'],
                scenario=sc,n_gene_sites=N,n_sites_altcarriers_ge1=(nonzero_carriers[gid] if sc=='GT_recorded' else sum(int(r['alt_carrier_total'])>0 for r in cur)),
                n_sites_altcarriers_ge5=raw['candidate_altcarriers_ge5'],n_both_eras_callrate90=raw['callability_both90'],
                n_both_eras_callrate90_and_ge5=raw['candidate_both90_ge5'],n_zero_called_recent=n_recent0,
                aggregate_pre2016_GT_call_rate=round(called_pre/(N*765),6),
                aggregate_2016plus_GT_call_rate=round(called_post/(N*1204),6),
                pct_site_both90=round(100*raw['callability_both90']/N,3),
                pct_site_both90_ge5=round(100*raw['candidate_both90_ge5']/N,3),
                important_note='Thresholds are sensitivity checks, not final model inclusion rules'))
    write_rows(out/'gene_scenario_readiness_all22.tsv',list(gene_rows[0]),gene_rows)
    # One row for every gene and every effect class observed, including 0 counts.
    effects=sorted({e for g,e in gene_effect})
    effect_rows=[dict(gene_id=gid,gene_symbol=genes[gid]['symbol'],effect=e,n_sites=gene_effect[gid,e],
                      pct_gene_supported_sites=round(100*gene_effect[gid,e]/site_per_gene[gid],4))
                 for gid in gene_order for e in effects]
    write_rows(out/'gene_consequence_breakdown_all22.tsv',list(effect_rows[0]),effect_rows)
    # In addition, classify only sites with at least one observed cohort ALT carrier.
    # This avoids implying that a source-VCF site is polymorphic within the 1,969-study cohort.
    cohort_effect=Counter((r['gene_id'],r['effect']) for r in all22_sites if r['n_alt_carrier']>0)
    cohort_rows=[dict(gene_id=gid,gene_symbol=genes[gid]['symbol'],effect=e,
                      n_sites=cohort_effect[gid,e],
                      pct_gene_ALT_seen_sites=round(100*cohort_effect[gid,e]/nonzero_carriers[gid],4) if nonzero_carriers[gid] else '')
                 for gid in gene_order for e in effects]
    write_rows(out/'gene_consequence_study_ALT_seen_all22.tsv',list(cohort_rows[0]),cohort_rows)
    # Per-gene annual and observed-year-region callability, not interpreted as infection prevalence.
    geoy=[];geostr=[]
    for gid in gene_order:
        ns=site_per_gene[gid]
        for sc in SCENARIOS:
            for y in ordered_years:
                v=sum_vectors(gene_strata[(gid,yy,rr,sc)] for yy,rr in ordered_strata if yy==y)
                geoy.append(dict(gene_id=gid,gene_symbol=genes[gid]['symbol'],year=y,
                    scenario=sc,n_samples=years[y],n_gene_sites=ns,n_genotype_observations=ns*years[y],
                    n_called=v[0],n_ref_only=v[1],n_alt_only=v[2],n_mixed=v[3],n_alt_carrier=v[4],
                    aggregate_GT_completeness=round(v[0]/(ns*years[y]),6)))
            for y,rr in ordered_strata:
                v=gene_strata[(gid,y,rr,sc)];n=strata[y,rr]
                geostr.append(dict(gene_id=gid,gene_symbol=genes[gid]['symbol'],year=y,region=rr,
                    scenario=sc,n_samples=n,n_gene_sites=ns,n_genotype_observations=ns*n,
                    n_called=v[0],n_ref_only=v[1],n_alt_only=v[2],n_mixed=v[3],n_alt_carrier=v[4],
                    aggregate_GT_completeness=round(v[0]/(ns*n),6),
                    flag_sample_n_lt10=int(n<10)))
    write_rows(out/'gene_year_GT_completeness_all22.tsv',list(geoy[0]),geoy)
    write_rows(out/'gene_year_region_GT_completeness_all22.tsv',list(geostr[0]),geostr)
    sample_gene=[]
    for gid in gene_order:
        for ix,sid in enumerate(sample_order):
            y,rr,era=metadata[sid];N=site_per_gene[gid]
            row=dict(sample_id=sid,year=y,region=rr,era=era,gene_id=gid,gene_symbol=genes[gid]['symbol'],n_gene_sites=N)
            for s,sc in enumerate(SCENARIOS):
                n=gene_calls[gid][s][ix]
                row[sc+'_called']=n;row[sc+'_call_rate']=round(n/N,6)
                row[sc+'_mixed']=gene_mixed[gid][s][ix]
            sample_gene.append(row)
    write_rows(out/'sample_gene_GT_callability_all22.tsv.gz',list(sample_gene[0]),sample_gene)
    # Uniform variant-level curation queue (no automatic clinical/resistance assertions).
    all22_sites.sort(key=lambda r:(order_num[r['gene_id']],int(r['pos']),r['ref'],r['alt']))
    write_rows(out/'all22_gene_variant_annotation_review.tsv.gz',list(all22_sites[0]),all22_sites)
    curation=[r for r in all22_sites if r['n_alt_carrier']>0 and
          any(t in r['effect'].upper() for t in ('NON_SYNONYMOUS','STOP_GAINED','STOP_LOST','START_LOST','SPLICE'))]
    write_rows(out/'all22_protein_altering_candidate_review.tsv',list(all22_sites[0]),curation)
    k13=[r for r in all22_sites if r['gene_id']=='PF3D7_1343700']
    write_rows(out/'K13_all_annotated_variants_QC.tsv',list(all22_sites[0]),k13)
    sampling=[]
    for (y,rr),n in [(k,strata[k]) for k in ordered_strata]:
        sampling.append(dict(year=y,region=rr,n_samples=n,n_total_in_year=years[y],
                             n_regions_sampled_that_year=len(observed_year_regions[y]),
                             flag_year_region_n_lt10=int(n<10)))
    write_rows(out/'sampling_year_region_all22.tsv',list(sampling[0]),sampling)
    integrity=[]
    for k,pp in paths.items():
        integrity.append(dict(source=k,path=str(pp),bytes=pp.stat().st_size,sha256=sha256(pp)))
    write_rows(out/'input_file_sha256.tsv',list(integrity[0]),integrity)
    n_by={sc:sum(int(r['n_both_eras_callrate90_and_ge5']) for r in gene_rows if r['scenario']==sc) for sc in SCENARIOS}
    assert n_by=={'GT_recorded':298,'GT_DP5':241,'GT_DP10':171},n_by
    txt=[
        'PF22 STAGE 5 v2 — COMPREHENSIVE, BALANCED 22-NUCLEAR-GENE ASSESSMENT',
        'Replaces PX1/NFS1-focused Stage 5 v1; does not modify input VCF, metadata or Stage4.',
        'Source VCF records: '+str(scanned)+'; annotated target-gene variants: '+str(len(matched)),
        'Target genes represented: '+str(len(site_per_gene))+'; study isolates: '+str(len(metadata)),
        'Sampled years: '+str(len(years))+'; observed year-region groups: '+str(len(strata)),
        'All annotated sites are included for descriptive analysis, even if total ALT carriers <5.',
        'SNP with no study ALT carrier is NOT assumed callable or reference for missing samples.',
        'Gene attribution follows Stage4 stable gene-ID annotation; interval-only intergenic records not included.',
        'Validation: all 6320 sites x 3 scenarios x 2 eras match Stage4 called, ALT-carrier, mixed counts.',
        'Validation: all 535 Stage4 candidate sites x 33 strata x 3 scenarios match category counts.',
        'Validation: all 22 gene x 3 scenario summaries match Stage4.',
        'Stage4 per-site count fields compared: '+str(cross_checks)+'; candidate stratum records checked: '+str(candidate_validated),
        'ANALYTICAL LABELS:',
        '  GT_recorded = nonmissing GT; GT_DP5/GT_DP10 require per-genotype depth >=5/10.',
        '  Pure REF=0/0 or 0|0, pure ALT=1/1 or 1|1; mixed=0/1 (and phased equivalents).',
        '  Inclusive ALT-carrier fraction = (pure ALT+mixed) / called genotypes.',
        '  Pure ALT sensitivity = pure ALT / (pure REF + pure ALT); mixed excluded.',
        '  These are NOT validated haploid alternate-allele frequencies or minor-allele frequencies.',
        '  Wilson confidence intervals are conditional on observed callable genotypes only.',
        '  Aggregated genotype counts over sites are repeated sample-site observations, NOT independent individuals.',
        '  Year and region distributions are confounded; unadjusted annual estimates mix geography.',
        '  DP scenarios and cross-era >=90% & >=5 ALT are exploratory diagnostics, NOT final thresholds.',
        '  No GQ/RGQ equivalence, no resistance pathogenicity classification, no hypothesis tests.',
        '  K13 included equally in all 22-gene tables and additionally in an auditable variant list.',
        '  K13 gene association alone does NOT validate the resistance role of each mutation.',
        '  PX1 E1023G absent and never coded 0/0; CYTB excluded from agreed nuclear scope.',
        'CROSS-ERA SENSITIVITY TOTALS (>=90% callable in each era AND >=5 ALT carriers):',
        '  '+', '.join(f'{sc}: {n_by[sc]}' for sc in SCENARIOS),
        'OUTPUT ROW COUNTS:',
        f'  site-year-region all scenarios: {len(matched)*len(strata)*3}',
        f'  site-annual all scenarios: {len(matched)*len(years)*3}',
        f'  site-era all scenarios: {len(matched)*2*3}',
        f'  site-global all scenarios: {len(matched)*3}',
        f'  sample-gene: {1969*22}',
        f'  gene-year: {22*len(years)*3}',
        f'  gene-year-region: {22*len(strata)*3}',
        f'  all-variant annotation audit: {len(all22_sites)}; K13: {len(k13)}',
        'Stage 5 v1 PX1/NFS1 outputs remain supplementary checks, not principal analysis.',
    ]
    (out/'STAGE5_V2_ALL22_REPORT.txt').write_text('\n'.join(txt)+'\n',encoding='utf-8')
    print('\n'.join(txt))

if __name__=='__main__':
    try:main()
    except Exception as e:
        print('STAGE 5 v2 ERROR:',str(e),file=sys.stderr)
        raise
