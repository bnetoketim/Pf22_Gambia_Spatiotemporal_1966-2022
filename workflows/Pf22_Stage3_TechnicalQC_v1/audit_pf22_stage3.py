#!/usr/bin/env python3
"""Stage 3: candidate-site genotype-quality / ascertainment diagnostics.
Non-destructive and threshold-sensitivity-only: NO variant exclusion, AF or trend inference.
Python 3 stdlib. Cites prior Stage1+2 data using exact four-column variant keys.
"""
import argparse,csv,gzip,sys
from collections import Counter,defaultdict
from pathlib import Path

SITE_COLS = ['chrom','pos','ref','alt']
GENE_SYMBOLS = {'PF3D7_0104300':'UBP-1','PF3D7_0106300':'ATP6','PF3D7_0112200':'MRP1','PF3D7_0302200':'CLAG3.2','PF3D7_0312500':'MFR3',
'PF3D7_0509800':'PI4KB','PF3D7_0516500':'MFS1 (MDT)','PF3D7_0720700':'PX1','PF3D7_0727200':'NFS1','PF3D7_0930500':'DGK1',
'PF3D7_1209900':'MDR7 (ABCB7)','PF3D7_1211900':'ATP4','PF3D7_1218300':'AP2-MU','PF3D7_1224000':'GCH-1',
'PF3D7_1229100':'MRP2','PF3D7_1235400':'tetQ','PF3D7_1251200':'Coronin','PF3D7_1303500':'NHE',
'PF3D7_1343700':'K-13','PF3D7_1408000':'PM-2','PF3D7_1420600':'PANK1','PF3D7_1447900':'MDR2'}

FIELDS=['n_total','n_called','n_missing','n_ref_only','n_alt_only','n_mixed', 'n_alt_carrier','n_called_dp_recorded','n_called_dp5','n_called_dp10','n_called_dp20',
        'n_ref_rgq_recorded','n_ref_rgq20','n_ref_gq_recorded','n_ref_gq20','n_alt_gq_recorded','n_alt_gq20','n_alt_rgq_recorded','n_alt_rgq20',
        'n_mixed_gq_recorded','n_mixed_gq20','n_mixed_ad_recorded','n_ref_dp10_rgq20','n_alt_dp10_gq20','n_mixed_dp10_gq20']

def rows(path):
    with open(path,encoding='utf-8-sig',newline='') as f:
        yield from csv.DictReader(f,delimiter='\t')
def write(path,fields,items):
    with open(path,'w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields,delimiter='\t',extrasaction='ignore');w.writeheader()
        for v in items:w.writerow(v)
def key(r):return tuple(r[x] for x in SITE_COLS)
def category(gt):
    if not gt or gt in ('.','./.','.|.') or '.' in gt:return 'missing'
    alleles=gt.replace('|','/').split('/')
    if not all(x.isdigit() for x in alleles):return 'missing'
    vals=set(int(v) for v in alleles)
    if vals=={0}:return 'ref'
    if vals=={1}:return 'alt'
    if vals=={0,1}:return 'mixed'
    raise ValueError('Unexpected multiallelic GT '+gt)
def number(s):
    try:return float(s) if s not in ('','.','NA') else None
    except (ValueError,TypeError):return None

def main():
    pa=argparse.ArgumentParser(description=__doc__)
    pa.add_argument('--vcf',required=True)
    pa.add_argument('--metadata',required=True)
    pa.add_argument('--stage2-era',required=True)
    pa.add_argument('--stage2-technical',required=True)
    pa.add_argument('--outdir',required=True)
    a=pa.parse_args();out=Path(a.outdir);out.mkdir(parents=True,exist_ok=True)
    meta={}
    for r in rows(a.metadata):
        sid=r['sample_id'].strip();year=r['year_exact'].strip();region=r['region'].strip()
        if not sid or sid in meta or len(year)!=4 or not year.isdigit() or not region:raise ValueError('Bad metadata row: '+repr(r))
        meta[sid]=(year,region,'2016plus' if int(year)>=2016 else 'pre2016')
    if len(meta)!=1969:raise ValueError('Expected 1969 unique metadata isolates, got '+str(len(meta)))
    site2={}
    for r in rows(a.stage2_era):
        k=key(r)
        if k in site2:raise ValueError('Duplicate Stage 2 site: '+str(k))
        site2[k]=r
    tech2={}
    for r in rows(a.stage2_technical):
        k=key(r)
        if k in tech2:raise ValueError('Duplicate Stage 2 tech site: '+str(k))
        tech2[k]=r
    if len(site2)!=6320 or len(tech2)!=535:raise ValueError('Stage2 expected 6,320 gene sites and 535 candidate sites')
    if not set(tech2).issubset(site2):raise ValueError('Stage2 candidate sites not subset gene sites')
    year_region_n=Counter((m[0],m[1]) for m in meta.values())
    era_n=Counter(m[2] for m in meta.values())
    # one counter per site-by-era and one per site-by-observed year+region
    st_era=defaultdict(Counter);st_yr=defaultdict(Counter)
    seen=set();vcf_n=0;sampleids=None
    with gzip.open(a.vcf,'rt',encoding='utf-8') as f:
        for line in f:
            if line.startswith('##'):continue
            if line.startswith('#CHROM'):
                sampleids=line.rstrip('\n\r').split('\t')[9:]
                if len(sampleids)!=1969 or len(set(sampleids))!=1969 or set(sampleids)!=set(meta):raise ValueError('VCF sample IDs differ from metadata')
                samplemeta=[meta[s] for s in sampleids]
                continue
            if line.startswith('#'):continue
            if sampleids is None:raise ValueError('Missing VCF header')
            vcf_n+=1
            flds=line.rstrip('\n\r').split('\t')
            if len(flds)!=1978:raise ValueError('VCF record column mismatch at record '+str(vcf_n))
            k=(flds[0],flds[1],flds[3],flds[4])
            if k not in tech2:continue
            if k in seen:raise ValueError('Repeated candidate site '+str(k))
            seen.add(k)
            fmts=flds[8].split(':');idx={v:i for i,v in enumerate(fmts)}
            if 'GT' not in idx:raise ValueError('No GT in '+str(k))
            def get(vals,name):
                i=idx.get(name)
                return vals[i] if i is not None and i<len(vals) else '.'
            for i,cell in enumerate(flds[9:]):
                parts=cell.split(':');gt=category(get(parts,'GT'));year,region,era=samplemeta[i]
                c1=st_era[k,era];c2=st_yr[k,year,region]
                for ct in (c1,c2):
                    ct['n_total']+=1
                    if gt=='missing':
                        ct['n_missing']+=1;continue
                    ct['n_called']+=1;ct['n_'+{'ref':'ref_only','alt':'alt_only','mixed':'mixed'}[gt]]+=1
                    if gt in ('alt','mixed'):ct['n_alt_carrier']+=1
                if gt=='missing':continue
                dp=number(get(parts,'DP'));gq=number(get(parts,'GQ'));rgq=number(get(parts,'RGQ'))
                ad=get(parts,'AD').split(',');ad_ok=len(ad)>=2 and all(number(x) is not None for x in ad[:2])
                for ct in (c1,c2):
                    if dp is not None:
                        ct['n_called_dp_recorded']+=1
                        for threshold in (5,10,20):ct['n_called_dp'+str(threshold)]+=int(dp>=threshold)
                    if gt=='ref':
                        ct['n_ref_rgq_recorded']+=int(rgq is not None)
                        ct['n_ref_rgq20']+=int(rgq is not None and rgq>=20)
                        ct['n_ref_gq_recorded']+=int(gq is not None)
                        ct['n_ref_gq20']+=int(gq is not None and gq>=20)
                        ct['n_ref_dp10_rgq20']+=int(dp is not None and dp>=10 and rgq is not None and rgq>=20)
                    elif gt=='alt':
                        ct['n_alt_gq_recorded']+=int(gq is not None)
                        ct['n_alt_gq20']+=int(gq is not None and gq>=20)
                        ct['n_alt_rgq_recorded']+=int(rgq is not None)
                        ct['n_alt_rgq20']+=int(rgq is not None and rgq>=20)
                        ct['n_alt_dp10_gq20']+=int(dp is not None and dp>=10 and gq is not None and gq>=20)
                    else:
                        ct['n_mixed_gq_recorded']+=int(gq is not None)
                        ct['n_mixed_gq20']+=int(gq is not None and gq>=20)
                        ct['n_mixed_ad_recorded']+=int(ad_ok)
                        ct['n_mixed_dp10_gq20']+=int(dp is not None and dp>=10 and gq is not None and gq>=20)
    if vcf_n!=8011 or len(seen)!=535:raise ValueError(f'Unexpected records: scanned {vcf_n}, candidates {len(seen)}')
    # Verify all candidate genotype tallies exactly against prior Stage 2 aggregate by era
    for k,prior in tech2.items():
        p=st_era[k,'pre2016'];q=st_era[k,'2016plus'];x=site2[k]
        for suffix,cnt in (('pre2016',p),('2016plus',q)):
            for metric,col in [('n_called','called_'),('n_alt_carrier','alt_carrier_'),('n_mixed','mixed_')]:
                if cnt[metric]!=int(x[col+suffix]):raise ValueError(f'Stage2 GT audit mismatch {k} {suffix} {metric}')
        for col,stat in [('n_called','n_called'),('n_mixed','n_mixed'),('n_alt_carrier','n_alt_carrier'),
                         ('called_DP_recorded','n_called_dp_recorded'),('called_DP_ge10','n_called_dp10'),
                         ('called_GQ_recorded',None),('called_RGQ_recorded',None),('mixed_AD_recorded','n_mixed_ad_recorded')]:
            calc=p[stat]+q[stat] if stat else (p['n_ref_gq_recorded']+p['n_alt_gq_recorded']+p['n_mixed_gq_recorded']+q['n_ref_gq_recorded']+q['n_alt_gq_recorded']+q['n_mixed_gq_recorded'] if col=='called_GQ_recorded' else p['n_ref_rgq_recorded']+p['n_alt_rgq_recorded']+q['n_ref_rgq_recorded']+q['n_alt_rgq_recorded'])
            if calc!=int(prior[col]):raise ValueError(f'Stage2 technical mismatch {k} {col}: {calc} != {prior[col]}')
    base=SITE_COLS+['gene_id','gene_symbol','effect']
    ratecols=['GT_call_rate','DP10_among_called','DP10_GQ20_among_alt_only','DP10_RGQ20_among_ref_only']
    def enriched(k,c):
        v=site2[k]
        x=dict(zip(SITE_COLS,k));x.update(gene_id=v['gene_id'],gene_symbol=GENE_SYMBOLS.get(v['gene_id'],v['gene_id']),effect=v['effect'])
        x.update({fld:c[fld] for fld in FIELDS})
        x['GT_call_rate']=round(c['n_called']/c['n_total'],6) if c['n_total'] else ''
        x['DP10_among_called']=round(c['n_called_dp10']/c['n_called'],6) if c['n_called'] else ''
        x['DP10_GQ20_among_alt_only']=round(c['n_alt_dp10_gq20']/c['n_alt_only'],6) if c['n_alt_only'] else ''
        x['DP10_RGQ20_among_ref_only']=round(c['n_ref_dp10_rgq20']/c['n_ref_only'],6) if c['n_ref_only'] else ''
        return x
    e=[]; y=[]
    for k in sorted(tech2):
        for era in ('pre2016','2016plus'):
            c=st_era[k,era]
            if c['n_total']!=era_n[era]:raise ValueError('Wrong per-era cohort size')
            z=enriched(k,c);z['era']=era;e.append(z)
        for (yr,reg),n in sorted(year_region_n.items()):
            c=st_yr[k,yr,reg]
            if c['n_total']!=n:raise ValueError('Wrong per-year-region sample count')
            z=enriched(k,c);z.update(year=yr,region=reg);y.append(z)
    write(out/'candidate_site_era_genotype_quality.tsv',base+['era']+FIELDS+ratecols,e)
    write(out/'candidate_site_year_region_genotype_quality.tsv',base+['year','region']+FIELDS+ratecols,y)
    # aggregate genotypes across candidate-site observations (not distinct samples)
    era_agg=[]
    for era in ('pre2016','2016plus'):
        c=Counter()
        for k in tech2:c.update(st_era[k,era])
        x=dict(era=era,n_samples=era_n[era],n_candidate_sites=len(tech2),n_site_sample_observations=c['n_total'])
        x.update({z:c[z] for z in FIELDS});x['GT_call_rate']=round(c['n_called']/c['n_total'],6)
        era_agg.append(x)
    write(out/'candidate_era_technical_aggregate.tsv',['era','n_samples','n_candidate_sites','n_site_sample_observations']+FIELDS+['GT_call_rate'],era_agg)
    # explicit comparability/eligibility is a diagnostic, not final inclusion rule
    s=[]
    for k in sorted(site2):
        r=site2[k]
        p=float(r['call_rate_pre2016']);q=float(r['call_rate_2016plus'])
        nalt=int(r['total_alt_carrier'])
        if int(r['called_2016plus'])==0:cl='NO_2016plus_GT'
        elif q<.8 or p<.8:cl='SHARED_LOW_GT_COVERAGE'
        elif p<.9 or q<.9:cl='SHARED_80_90PCT'
        elif p<.95 or q<.95:cl='SHARED_90_95PCT'
        else:cl='SHARED_GE95PCT'
        x=dict(zip(SITE_COLS,k));x.update(gene_id=r['gene_id'],gene_symbol=GENE_SYMBOLS.get(r['gene_id'],r['gene_id']),effect=r['effect'],
          n_pre2016=r['n_pre2016'],n_2016plus=r['n_2016plus'],GT_rate_pre2016=p,GT_rate_2016plus=q,
          alt_carrier_pre2016=r['alt_carrier_pre2016'],alt_carrier_2016plus=r['alt_carrier_2016plus'],
          mixed_pre2016=r['mixed_pre2016'],mixed_2016plus=r['mixed_2016plus'], total_alt_carrier=nalt,
          ascertainment_class=cl,
          exploratory_ge5_alt=int(nalt>=5),exploratory_both_90=int(p>=.9 and q>=.9),
          exploratory_ge5_alt_both90=int(nalt>=5 and p>=.9 and q>=.9))
        s.append(x)
    write(out/'all_gene_sites_ascertainment_classes.tsv',list(s[0]),s)
    gene=[]
    for gid in sorted(set(r['gene_id'] for r in s)):
        ss=[x for x in s if x['gene_id']==gid]
        d=dict(gene_id=gid,gene_symbol=GENE_SYMBOLS.get(gid,gid),n_annotated_sites=len(ss),
          n_ge5_alt=sum(x['exploratory_ge5_alt'] for x in ss),n_both90=sum(x['exploratory_both_90'] for x in ss),
          n_ge5alt_both90=sum(x['exploratory_ge5_alt_both90'] for x in ss),
          n_no_2016plus_GT=sum(x['ascertainment_class']=='NO_2016plus_GT' for x in ss),
          n_ge5alt_no_2016plus_GT=sum(x['ascertainment_class']=='NO_2016plus_GT' and x['exploratory_ge5_alt'] for x in ss))
        d['pct_ge5_alt_sites_both90']=round(100*d['n_ge5alt_both90']/d['n_ge5_alt'],2) if d['n_ge5_alt'] else 0
        gene.append(d)
    write(out/'gene_ascertainment_decision_support.tsv',list(gene[0]),gene)
    # expected Stage2 validation totals
    if sum(x['n_both90'] for x in gene)!=3793 or sum(x['n_ge5alt_both90'] for x in gene)!=298 or sum(x['n_no_2016plus_GT'] for x in gene)!=2330:
        raise ValueError('Stage2 reference comparability totals do not reproduce')
    summary=[
     'PF22 STAGE 3: TECHNICAL QC / ASCERTAINMENT DECISION SUPPORT',
     'The original 8011-record, 1969-sample VCF was not changed.',
     'Stage3 candidate-site audit: 535 gene-annotated sites with >=5 ALT-carrier genotypes, assessed across 1969 samples.',
     'Independent genotype tallies and DP/GQ/RGQ counts agree EXACTLY with Stage2 inputs.',
     'Nuclear genes: 22; year x region strata: '+str(len(year_region_n)),
     'Gene-annotated sites with zero 2016+ genotype calls: 2330 / 6320.',
     'Gene-annotated sites with >=90% GT call rate in each diagnostic era: 3793 / 6320.',
     'Gene-annotated sites with >=5 ALT carriers and >=90% GT call rate both eras: 298.',
     'No cutoff is an adopted final inclusion rule, and no missing GT is treated as reference.',
     'GQ and RGQ are reported separately. Ref GT RGQ and ALT GT GQ have distinct interpretations.',
     'DP>=10 and GQ/RGQ>=20 are exploratory technical checks; NOT definitive parasite haploid QC.',
     'ALT-carrier counts include mixed 0/1. Pure ALT, pure REF and MIXED categories are kept separately.',
     'This is not a clinical resistance prediction; it does not compute AF/MAF or infer temporal trends.',
     'CYTB is excluded from scope and absent PX1 E1023G is not coded reference.',
     '',
     'Aggregates by era (count over candidate site-by-sample observations):'
    ]
    for x in era_agg:
        summary.append(f"  {x['era']}: GT-called {x['n_called']:,}/{x['n_total']:,} ({x['GT_call_rate']:.1%}); "
                       f"GT pure ALT {x['n_alt_only']:,}; mixed {x['n_mixed']:,}; DP>=10 {x['n_called_dp10']:,}; "
                       f"pure ALT DP>=10,GQ>=20 {x['n_alt_dp10_gq20']:,}; pure REF DP>=10,RGQ>=20 {x['n_ref_dp10_rgq20']:,}.")
    (out/'STAGE3_DIAGNOSTIC_REPORT.txt').write_text('\n'.join(summary)+'\n',encoding='utf8')
    print('\n'.join(summary))
if __name__=='__main__':
    try:main()
    except Exception as exc:
        print('STAGE3 ERROR: '+str(exc),file=sys.stderr);sys.exit(1)
