#!/usr/bin/env python3
"""Pf22 Stage 4: non-destructive depth sensitivity & genotype-class prevalence.

All statistics describe GT observations in a 1969-sample selected-site VCF.
No site is removed; no missing GT is interpreted as reference; heterozygotes
are described as mixed, not as confirmed clonal haploid allele counts.
Python >=3.8, standard library only.
"""
import argparse,csv,gzip,hashlib,sys
from collections import Counter,defaultdict
from pathlib import Path

KEY=('chrom','pos','ref','alt')
SCENARIOS=('GT_recorded','GT_DP5','GT_DP10')
METRICS=('called','ref_only','alt_only','mixed','alt_carrier','dp_unknown_raw')

def read_tsv(path):
    with open(path,encoding='utf-8-sig',newline='') as f:
        yield from csv.DictReader(f,delimiter='\t')
def output(path,columns,items):
    path.parent.mkdir(parents=True,exist_ok=True)
    op = gzip.open if str(path).endswith('.gz') else open
    with op(path,'wt',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=columns,delimiter='\t',extrasaction='ignore',lineterminator='\n')
        w.writeheader()
        for row in items:w.writerow(row)
def key(r):return tuple(str(r[x]) for x in KEY)
def gt_class(v):
    if not v or '.' in v: return None
    alleles=v.replace('|','/').split('/')
    if not alleles or any(x not in ('0','1') for x in alleles):
        raise ValueError('Unexpected GT: '+repr(v))
    s=set(alleles)
    return 'ref_only' if s=={'0'} else 'alt_only' if s=={'1'} else 'mixed'
def depth(v):
    if not v or v=='.':return None
    try:
        z=float(v)
        return z if z>=0 and z!=float('inf') else None
    except ValueError:return None

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for nm in ('vcf','metadata','stage3-sites','stage3-era','outdir'):
        ap.add_argument('--'+nm,required=True)
    a=ap.parse_args();out=Path(a.outdir);out.mkdir(parents=True,exist_ok=True)
    sites={}; candidates=set()
    for r in read_tsv(a.stage3_sites):
        k=key(r)
        if k in sites:raise ValueError('Duplicate Stage3 key '+str(k))
        sites[k]=r
        if int(r['exploratory_ge5_alt']): candidates.add(k)
    if len(sites)!=6320 or len(candidates)!=535:raise ValueError('Wrong Stage3 source size')
    stage3={}
    for r in read_tsv(a.stage3_era):
        k=key(r); era=r['era']; t=(k,era)
        if t in stage3:raise ValueError('Duplicate Stage3 era key')
        stage3[t]=r
    if len(stage3)!=1070:raise ValueError('Wrong Stage3 candidate-era size')
    metadata={};sample_per_era=Counter();stratum_n=Counter()
    for r in read_tsv(a.metadata):
        sid=r['sample_id'].strip();yr=r['year_exact'].strip();region=r['region'].strip()
        if sid in metadata or not sid or len(yr)!=4 or not yr.isdigit() or not region:
            raise ValueError('Malformed or duplicate metadata row '+repr(r))
        era='2016plus' if int(yr)>=2016 else 'pre2016'
        metadata[sid]=(era,yr,region)
        sample_per_era[era]+=1;stratum_n[(yr,region)]+=1
    if len(metadata)!=1969 or sample_per_era!=Counter({'pre2016':765,'2016plus':1204}):
        raise ValueError('Unexpected metadata sample numbers')
    strat_order=sorted(stratum_n,key=lambda x:(int(x[0]),x[1]))
    if len(strat_order)!=33:raise ValueError('Unexpected observed year-region strata')

    # Scan once, using compact integer arrays instead of nested Counter writes
    # for each of ~12.4m genotype cells. This is Mac-friendly and low-memory.
    site_counts={};candidate_y={}
    sample_counts=[[0]*6 for _ in range(1969)]  # called per 3 scenarios, mixed per 3
    nrows=0;header_ids=None;matched=set()
    GT_INDEX={'0/0':1,'0|0':1,'1/1':2,'1|1':2,'0/1':3,'1/0':3,'0|1':3,'1|0':3}
    # Per site, array cells: called, ref, alt, mixed, ALT carriers, absent DP for raw.
    def to_counter(vec):
        return Counter(dict(zip(METRICS,vec)))
    with gzip.open(a.vcf,'rt',encoding='utf8') as f:
        for line in f:
            if line.startswith('##'):continue
            if line.startswith('#CHROM'):
                header_ids=line.rstrip('\n\r').split('\t')[9:]
                if len(header_ids)!=1969 or len(set(header_ids))!=1969 or set(header_ids)!=set(metadata):
                    raise ValueError('VCF sample IDs do not match metadata exactly')
                era_idx=[0 if metadata[sid][0]=='pre2016' else 1 for sid in header_ids]
                stratum_index={st:i for i,st in enumerate(strat_order)}
                yrreg_idx=[stratum_index[(metadata[sid][1],metadata[sid][2])] for sid in header_ids]
                continue
            if line.startswith('#'):continue
            if header_ids is None:raise ValueError('Missing VCF header')
            nrows+=1
            parts=line.rstrip('\n\r').split('\t')
            if len(parts)!=9+len(header_ids):raise ValueError('Wrong VCF field count')
            k=(parts[0],parts[1],parts[3],parts[4])
            if k not in sites:continue
            matched.add(k)
            fmt=parts[8].split(':')
            if 'GT' not in fmt or 'DP' not in fmt:raise ValueError('Missing FORMAT GT or DP at '+str(k))
            g=fmt.index('GT');d=fmt.index('DP')
            era_matrix=[[0]*6 for _ in range(6)]
            use_y=k in candidates
            yr_matrix=[[0]*6 for _ in range(99)] if use_y else None
            for i,cell in enumerate(parts[9:]):
                vals=cell.split(':')
                genotype=vals[g] if g<len(vals) else '.'
                idx=GT_INDEX.get(genotype)
                if idx is None:
                    if genotype not in ('./.','.|.','.'):raise ValueError('Unexpected genotype '+genotype)
                    continue
                try:dp=float(vals[d]) if d<len(vals) and vals[d]!='.' else -1
                except ValueError:dp=-1
                if dp<0: nvalid=1
                elif dp>=10:nvalid=3
                elif dp>=5:nvalid=2
                else:nvalid=1
                j=era_idx[i]*3
                z=sample_counts[i]
                yj=yrreg_idx[i]*3 if use_y else None
                for si in range(nvalid):
                    c=era_matrix[j+si]
                    c[0]+=1;c[idx]+=1
                    if idx!=1:c[4]+=1
                    z[si]+=1
                    if idx==3:z[si+3]+=1
                    if use_y:
                        cy=yr_matrix[yj+si]
                        cy[0]+=1;cy[idx]+=1
                        if idx!=1:cy[4]+=1
                if dp<0:era_matrix[j][5]+=1
            site_counts[k]={(era,sc):to_counter(era_matrix[ei*3+si])
                for ei,era in enumerate(('pre2016','2016plus'))
                for si,sc in enumerate(SCENARIOS)}
            if use_y:
                candidate_y[k]={(yr,reg,sc):to_counter(yr_matrix[qi*3+si])
                    for qi,(yr,reg) in enumerate(strat_order)
                    for si,sc in enumerate(SCENARIOS)}
    if nrows!=8011 or len(matched)!=6320 or len(site_counts)!=6320 or len(candidate_y)!=535:
        raise ValueError('Unexpected VCF/site audit counts '+str((nrows,len(matched),len(candidate_y))))

    # Independence check against the Stage 3 output, site-by-site and era-by-era.
    discrepancies=[]
    for k in candidates:
        for era in ('pre2016','2016plus'):
            c=site_counts[k][era,'GT_recorded'];q=stage3[k,era]
            for col,stage3_col in [('called','n_called'),('ref_only','n_ref_only'),('alt_only','n_alt_only'),('mixed','n_mixed'),('alt_carrier','n_alt_carrier')]:
                if c[col]!=int(q[stage3_col]):
                    discrepancies.append((k,era,col,c[col],q[stage3_col]))
            if site_counts[k][era,'GT_DP10']['called']!=int(q['n_called_dp10']):
                discrepancies.append((k,era,'DP10_called',site_counts[k][era,'GT_DP10']['called'],q['n_called_dp10']))
    if discrepancies:
        output(out/'stage3_validation_discrepancies.tsv', ['key','era','metric','observed','stage3'],[dict(zip(['key','era','metric','observed','stage3'],x)) for x in discrepancies]);raise ValueError('Discrepancies vs Stage3: '+str(len(discrepancies)))

    # Build a cohort-comparable retention rule per sensitivity scenario.
    site_scen_rows=[];gene_summary=defaultdict(Counter);scenario_summary=defaultdict(Counter)
    for k,r in sorted(sites.items()):
        for scen in SCENARIOS:
            x=site_counts[k]['pre2016',scen];y=site_counts[k]['2016plus',scen]
            denom0=sample_per_era['pre2016'];denom1=sample_per_era['2016plus']
            n_alt=x['alt_carrier']+y['alt_carrier']
            rate0=x['called']/denom0;rate1=y['called']/denom1
            both90=(rate0>=.9 and rate1>=.9)
            ge5=n_alt>=5
            z={'chrom':k[0],'pos':k[1],'ref':k[2],'alt':k[3],
               'gene_id':r['gene_id'],'gene_symbol':r['gene_symbol'],'effect':r['effect'],'scenario':scen,
               'called_pre2016':x['called'],'called_2016plus':y['called'],
               'call_rate_pre2016':round(rate0,6),'call_rate_2016plus':round(rate1,6),
               'alt_carrier_pre2016':x['alt_carrier'],'alt_carrier_2016plus':y['alt_carrier'],
               'mixed_pre2016':x['mixed'],'mixed_2016plus':y['mixed'],
               'alt_carrier_total':n_alt,'candidate_altcarriers_ge5':int(ge5),
               'callability_both90':int(both90), 'candidate_both90_ge5':int(ge5 and both90)}
            site_scen_rows.append(z)
            for agg in (gene_summary[(r['gene_id'],r['gene_symbol'],scen)],scenario_summary[scen]):
                agg['n_gene_sites']+=1
                agg['n_ge5_carriers']+=int(ge5)
                agg['n_both90']+=int(both90)
                agg['n_ge5_both90']+=int(ge5 and both90)
                agg['n_zero_recent_calls']+=int(y['called']==0)

    assert scenario_summary['GT_recorded']['n_both90']==3793
    assert scenario_summary['GT_recorded']['n_ge5_both90']==298
    assert scenario_summary['GT_recorded']['n_zero_recent_calls']==2330
    assert scenario_summary['GT_recorded']['n_ge5_carriers']==535
    # Detailed descriptive GT and DP-sensitivity strata for exploratory carrier sites.
    def candidate_rows():
        for k in sorted(candidates):
            r=sites[k]
            for yr,reg in strat_order:
                n=stratum_n[yr,reg]
                for scen in SCENARIOS:
                    z=candidate_y[k][yr,reg,scen];nc=z['called'];nm=z['mixed'];purenc=z['ref_only']+z['alt_only']
                    yield dict(chrom=k[0],pos=k[1],ref=k[2],alt=k[3],gene_id=r['gene_id'],gene_symbol=r['gene_symbol'],effect=r['effect'],
                      year=yr,region=reg,scenario=scen,n_samples=n,n_called=nc,n_missing_or_excluded=n-nc,
                      n_ref_only=z['ref_only'],n_alt_only=z['alt_only'],n_mixed=nm,n_alt_carrier=z['alt_carrier'],
                      GT_call_rate=round(nc/n,6),
                      ALT_carrier_prevalence_inc_mixed=round(z['alt_carrier']/nc,6) if nc else '',
                      ALT_only_prevalence_excl_mixed=round(z['alt_only']/purenc,6) if purenc else '',
                      low_denominator_lt10=int(nc<10),small_stratum_lt10=int(n<10))
    cand_cols=['chrom','pos','ref','alt','gene_id','gene_symbol','effect','year','region','scenario','n_samples','n_called','n_missing_or_excluded',
       'n_ref_only','n_alt_only','n_mixed','n_alt_carrier','GT_call_rate','ALT_carrier_prevalence_inc_mixed',
       'ALT_only_prevalence_excl_mixed','low_denominator_lt10','small_stratum_lt10']
    output(out/'candidate_site_year_region_descriptive.tsv.gz',cand_cols,candidate_rows())
    output(out/'site_scenario_comparability.tsv.gz',list(site_scen_rows[0]),site_scen_rows)
    gl=[]
    for (gid,name,sc),z in sorted(gene_summary.items()):gl.append(dict(gene_id=gid,gene_symbol=name,scenario=sc,**z))
    output(out/'gene_scenario_comparability.tsv', ['gene_id','gene_symbol','scenario','n_gene_sites','n_ge5_carriers','n_both90','n_ge5_both90','n_zero_recent_calls'],gl)
    output(out/'scenario_overview.tsv',['scenario','n_gene_sites','n_ge5_carriers','n_both90','n_ge5_both90','n_zero_recent_calls'],[
        dict(scenario=sc,**scenario_summary[sc]) for sc in SCENARIOS])
    spl=[]
    for i,sid in enumerate(header_ids):
        era,yr,reg=metadata[sid];x=sample_counts[i];row=dict(sample_id=sid,year=yr,region=reg,era=era,n_gene_sites=6320)
        for sc in SCENARIOS:
            j=SCENARIOS.index(sc)
            row[sc+'_called']=x[j]
            row[sc+'_call_rate']=round(x[j]/6320,6)
            row[sc+'_mixed']=x[j+3]
        spl.append(row)
    output(out/'sample_depth_support_1969.tsv',list(spl[0]),spl)
    stats=[]
    stats.append('PF22 STAGE 4: NON-DESTRUCTIVE DEPTH / CARRIER-SENSITIVITY AUDIT')
    stats.append(f'Original VCF: {a.vcf} (READ ONLY)')
    stats.append('Study isolates: 1969; nuclear target genes: 22; VCF records: 8011; gene-ID-supported records: 6320')
    stats.append('Stage3 candidate sites: 535 (>=5 ALT carriers BEFORE DP filtering).')
    stats.append('Stage3 validation: all 535 candidate site x two-era GT categories and DP10 counts match EXACTLY.')
    stats.append('Diagnostic cohorts: pre2016 n=765; 2016plus n=1204; observed year-region cells=33.')
    stats.append('DP filters are per-genotype checks; GT missing remains missing. No GQ/RGQ equivalence assumed.')
    stats.append('The numerical 90% both-era and five-carrier rules are EXPLORATORY sensitivity conditions, NOT final site eligibility.')
    stats.append('Carrier prevalence denominator is the number of called genotypes passing the relevant DP scenario.')
    stats.append('Mixed 0/1 GT is a carrier for inclusive prevalence; exclusion sensitivity uses only pure ALT and REF calls.')
    stats.append('Neither calculation is a validated haploid allele frequency or minor-allele frequency.')
    stats.append('Per-year/region cells with fewer than 10 included calls are flagged. No significance tests are performed.')
    stats.append('Site annotated gene ID was inherited from verified Stage3 table. No target gene annotation was guessed.')
    stats.append('Unresolved PX1 E1023G is absent and not treated as reference. CYTB excluded.')
    stats.append('SENSITIVITY TOTALS (all 6,320 gene-supported variant sites):')
    for sc in SCENARIOS:
        c=scenario_summary[sc]
        stats.append(f"  {sc}: >=5 ALT carriers {c['n_ge5_carriers']:,}; >=90% callable both eras {c['n_both90']:,}; both conditions {c['n_ge5_both90']:,}; 0 calls 2016+ {c['n_zero_recent_calls']:,}")
    stats.append('Do not interpret DP losses as technical evidence that the selected quality threshold is optimal.')
    (out/'STAGE4_DIAGNOSTIC_REPORT.txt').write_text('\n'.join(stats)+'\n')
    print('\n'.join(stats))

if __name__=='__main__':
    try:main()
    except Exception as exc:
        print('STAGE4 ERROR:',exc,file=sys.stderr)
        sys.exit(1)
