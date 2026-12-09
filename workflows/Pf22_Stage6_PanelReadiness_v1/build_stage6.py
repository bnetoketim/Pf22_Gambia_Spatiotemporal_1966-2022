#!/usr/bin/env python3
"""Pf22 Stage 6: all-gene descriptive analysis feasibility, no site exclusion or significance tests.
Only Python standard library. Uses Stage 5 v2 tables; never modifies master VCF.
"""
import argparse,csv,gzip,os,collections,hashlib,sys
from pathlib import Path

SCENARIOS=('GT_recorded','GT_DP5','GT_DP10')
KEY=('gene_id','chrom','pos','ref','alt')
NUM=('n_called','n_ref_only','n_alt_only','n_mixed','n_alt_carrier','n_samples','n_missing_or_excluded')

def readtab(path):
    op=gzip.open if str(path).endswith('.gz') else open
    with op(path,'rt',encoding='utf-8',newline='') as h:
        yield from csv.DictReader(h,delimiter='\t')

def outtab(path,rows,columns):
    with open(path,'w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,delimiter='\t',fieldnames=columns,extrasaction='ignore'); w.writeheader();w.writerows(rows)

def sitekey(r): return tuple(r[x] for x in KEY)
def idscenario(r): return (*sitekey(r),r['scenario'])
def intval(r,key): return int(float(r[key] or 0))
def numval(r,key):
    try: return float(r[key])
    except (ValueError,TypeError): return None

def yes(x): return 'YES' if x else 'NO'

def sha256(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for block in iter(lambda:f.read(1024*1024),b''):h.update(block)
    return h.hexdigest()

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--root',required=True);ap.add_argument('--out',required=True);args=ap.parse_args()
    root=Path(args.root).expanduser().resolve(); inp=root/'Pf22_Stage5_22Gene_v2'/'results';out=Path(args.out).expanduser().resolve();out.mkdir(parents=True,exist_ok=True)
    names={
      'globals':'all22_site_global_carrier_descriptive.tsv.gz',
      'era':'all22_site_era_carrier_descriptive.tsv.gz',
      'annual':'all22_site_annual_carrier_descriptive.tsv.gz',
      'strata':'all22_site_year_region_carrier_descriptive.tsv.gz',
      'gene':'gene_scenario_readiness_all22.tsv',
      'metadata':'sampling_year_region_all22.tsv',
      'anno':'all22_gene_variant_annotation_review.tsv.gz',
      'k13':'K13_all_annotated_variants_QC.tsv',
    }
    for v in names.values():
        if not (inp/v).is_file():raise SystemExit('Required Stage5 v2 result not found: '+str(inp/v))
    print('Stage6: reading Stage5 v2 global and era counts...',flush=True)
    glob={};allgenes=set();
    for r in readtab(inp/names['globals']):
        k=idscenario(r)
        if k in glob:raise ValueError('Duplicate site x scenario global key')
        for n in NUM:
            r[n]=intval(r,n)
        if r['n_called']+r['n_missing_or_excluded'] != r['n_samples']:
            raise ValueError(f'Genotypes do not sum to samples at site {k}')
        if r['n_ref_only']+r['n_alt_only']+r['n_mixed']!=r['n_called']:
            raise ValueError(f'GT categories do not sum to called at {k}')
        if r['n_alt_only']+r['n_mixed']!=r['n_alt_carrier']:
            raise ValueError(f'ALT carrier categories mismatch at {k}')
        glob[k]=r;allgenes.add((r['gene_id'],r['gene_symbol']))
    if len(glob)!=6320*3 or len(allgenes)!=22:raise ValueError('Global panel must have 6320*3 variant rows and 22 gene IDs')
    era=collections.defaultdict(dict)
    for r in readtab(inp/names['era']):
        k=idscenario(r); label=r['period']
        if label in era[k]:raise ValueError(f'Duplicate era label {k} {label}')
        era[k][label]=r
    era_labels=set.intersection(*(set(x.keys()) for x in era.values()))
    print('Era labels:',sorted(era_labels),flush=True)
    if len(era_labels)!=2:raise ValueError('Expected two diagnostic eras')
    # The source cohort diagnostic eras are 765 before 2016, 1204 in 2016+.
    # Explicitly orient eras using their observed cohort size.
    exemplar=era[next(iter(era))]
    esort=sorted(era_labels,key=lambda z:intval(exemplar[z],'n_samples'))
    if len(era)!=len(glob) or any(len(v)!=2 for v in era.values()):raise ValueError('Incomplete era cross-join')
    print('Eras oriented:',esort,flush=True)

    # Useful model-design flags based on observed year-region overlaps. No model fitting here.
    diag=collections.defaultdict(lambda:{'cells10':0,'yrs':set(),'regs':set(),'alt_yrs':set(),'alt_regs':set(),'cells_two_regions_years':collections.defaultdict(set)})
    ss=collections.Counter();annual_count=collections.defaultdict(lambda:collections.Counter())
    for r in readtab(inp/names['metadata']):
        ss[(r['year'],r['region'])]=int(r['n_samples'])
    if sum(ss.values())!=1969 or len(ss)!=33:raise ValueError('Unexpected year-region metadata distribution')
    print('Stage6: streaming all-site year-region table...',flush=True)
    for r in readtab(inp/names['strata']):
        k=idscenario(r)
        if k not in glob:raise ValueError('Stratum site not present in global')
        if intval(r,'n_samples')!=ss[(r['year'],r['region'])]:raise ValueError('Stratum sample denominator inconsistent with metadata')
        for v in ('n_called','n_alt_carrier','n_ref_only','n_alt_only','n_mixed'):
            annual_count[k][v]+=intval(r,v)
        rec=diag[k]; nc=intval(r,'n_called');ac=intval(r,'n_alt_carrier')
        if nc>=10:
            rec['cells10']+=1;rec['yrs'].add(r['year']);rec['regs'].add(r['region']);rec['cells_two_regions_years'][r['year']].add(r['region'])
        if ac>0:
            rec['alt_yrs'].add(r['year']);rec['alt_regs'].add(r['region'])
    for k,r in glob.items():
        for v in ('n_called','n_alt_carrier','n_ref_only','n_alt_only','n_mixed'):
            if annual_count[k][v]!=r[v]:raise ValueError(f'Year-region totals disagree with global for {k} {v}')
    # All sites get one row per scenario.
    outrows=[];summ=collections.Counter(); genesum=collections.defaultdict(lambda:collections.Counter())
    for k,r in glob.items():
        a,b=[era[k][z] for z in esort]; na,nb=[intval(x,'n_samples') for x in (a,b)]
        if (na,nb)!=(765,1204):raise ValueError(f'Unexpected era sample counts {k}: {(na,nb)}')
        cra=round(intval(a,'n_called')/na,6); crb=round(intval(b,'n_called')/nb,6)
        if intval(a,'n_called')+intval(b,'n_called')!=r['n_called']:
            raise ValueError(f'Era totals do not agree with global for {k}')
        ac=r['n_alt_carrier'];both90=cra>=0.90 and crb>=0.90
        if intval(a,'n_called')==0 or intval(b,'n_called')==0: cat='ZERO_CALLS_IN_ONE_ERA'
        elif both90 and ac>=5:cat='TWO_ERA_90PCT_AND_GE5_ALT'
        elif both90 and ac>0:cat='TWO_ERA_90PCT_RARE_ALT'
        elif both90 and ac==0:cat='TWO_ERA_90PCT_NO_ALT_OBSERVED'
        else:cat='UNEQUAL_OR_LOW_ERA_CALLABILITY'
        m=diag[k]
        z={w:r[w] for w in ('gene_id','gene_symbol','chrom','pos','ref','alt','effect','amino_acid_change','protein_change','scenario')}
        z.update(n_samples=r['n_samples'],n_called=r['n_called'],n_alt_only=r['n_alt_only'],n_mixed=r['n_mixed'],n_alt_carrier=ac,n_missing_or_excluded=intval(r,'n_missing_or_excluded'),
        callrate_early=cra,callrate_recent=crb,altcarriers_early=intval(a,'n_alt_carrier'),altcarriers_recent=intval(b,'n_alt_carrier'),
        both_eras_90pct=yes(both90),both_eras_90pct_ge5_alt=yes(both90 and ac>=5),descriptive_QC_category=cat,
        n_year_region_cells_called_ge10=m['cells10'],n_years_with_called_ge10=len(m['yrs']),n_regions_with_called_ge10=len(m['regs']),
        n_years_with_alt_carrier=len(m['alt_yrs']),n_regions_with_alt_carrier=len(m['alt_regs']),
        n_years_with_two_regions_called_ge10=sum(len(s)>=2 for s in m['cells_two_regions_years'].values()),
        warning='NOT A FINAL EXCLUSION OR DRUG RESISTANCE CLASSIFICATION')
        outrows.append(z)
        genesum[(r['gene_id'],r['gene_symbol'],r['scenario'])]['sites']+=1
        genesum[(r['gene_id'],r['gene_symbol'],r['scenario'])][cat]+=1
        genesum[(r['gene_id'],r['gene_symbol'],r['scenario'])]['alt_seen']+=(ac>=1)
        genesum[(r['gene_id'],r['gene_symbol'],r['scenario'])]['alt_ge5']+=(ac>=5)
        summ[(r['scenario'],cat)]+=1
    outrows.sort(key=lambda r:(r['gene_id'],int(r['pos']),r['ref'],r['alt'],SCENARIOS.index(r['scenario'])))
    cols=list(outrows[0].keys());outtab(out/'Pf22_site_readiness_all22.tsv',outrows,cols)
    gr=[]
    for (gid,gn,sce),counts in sorted(genesum.items()):
        gr.append(dict(gene_id=gid,gene_symbol=gn,scenario=sce,n_gene_sites=counts['sites'],n_alt_seen=counts['alt_seen'],n_alt_ge5=counts['alt_ge5'],
         n_twoera90_ge5=counts['TWO_ERA_90PCT_AND_GE5_ALT'],n_twoera90_rare=counts['TWO_ERA_90PCT_RARE_ALT'],
         n_twoera90_no_alt=counts['TWO_ERA_90PCT_NO_ALT_OBSERVED'],n_zero_call_one_era=counts['ZERO_CALLS_IN_ONE_ERA'],
         n_unequal_low_callability=counts['UNEQUAL_OR_LOW_ERA_CALLABILITY']))
    outtab(out/'Pf22_gene_readiness_all22.tsv',gr,list(gr[0].keys()))
    # Per-gene leading cohort ALT-carrier variants: descriptive only, balanced top 10 per gene.
    top=[]
    for geneid,genename in sorted(allgenes):
        vals=[r for r in outrows if r['gene_id']==geneid and r['scenario']=='GT_recorded' and r['n_alt_carrier']>0]
        vals.sort(key=lambda r:(-r['n_alt_carrier'],int(r['pos']),r['ref'],r['alt']))
        for rank,row in enumerate(vals[:10],1):
            top.append({**row,'within_gene_descriptive_rank':rank})
    outtab(out/'Pf22_top10_variants_per_gene_DESCRIPTIVE.tsv',top,list(top[0].keys()))
    # Consistent 22-gene evidence annotation queue; NO assignment of clinical resistance to mutation by its gene alone.
    anno=[]
    for r in readtab(inp/names['anno']):
        if r['scenario']!='GT_recorded':raise ValueError('Annotation file should have recorded-GT only')
        anno.append({'gene_id':r['gene_id'],'gene_symbol':r['gene_symbol'],'chrom':r['chrom'],'pos':r['pos'],'ref':r['ref'],'alt':r['alt'],
        'effect':r['effect'],'amino_acid_change':r['amino_acid_change'],'protein_change':r['protein_change'],
        'n_called':r['n_called'],'n_alt_carrier':r['n_alt_carrier'],'n_mixed':r['n_mixed'],
        'drug_resistance_evidence_status':'NOT_CURATED','evidence_source_doi_or_url':'',
        'drug_or_compound':'','quality_review_status':'PENDING','notes':'WHO marker status requires mutation-level evidence; do not infer from gene association'})
    if len(anno)!=6320:raise ValueError('Annotation list needs 6320 rows')
    outtab(out/'Pf22_variant_evidence_curation_queue_all22.tsv',anno,list(anno[0].keys()))
    # Compact matched-strata design matrix.
    small=[]
    for (yr,reg),n in sorted(ss.items(),key=lambda x:(int(x[0][0]),x[0][1])):
        small.append(dict(year=yr,region=reg,n_samples=n,year_region_has_ge10_samples=yes(n>=10),
          year_has_2plus_regions=sum(z[0]==yr for z in ss)>=2))
    outtab(out/'Pf22_sampling_design_strata.tsv',small,list(small[0].keys()))
    report=['PF22 STAGE 6 — 22-GENE READINESS / STATISTICAL FEASIBILITY AUDIT',
    'No genotypes altered; no variant filtered; no statistical hypothesis tests performed.',
    'Source Stage5 v2 output: '+str(inp),'Study isolates: 1969; nuclear genes: 22; annotated target-gene sites: 6320',
    'Global site x scenario rows: '+str(len(outrows)),'Metadata year-region strata: '+str(len(ss)),
    'Year-region-to-global genotype count discrepancies: 0','Diagnostic era split: '+esort[0]+' (n=765) versus '+esort[1]+' (n=1204)',
    'READINESS CRITERIA ARE EXPLORATORY, NOT FINAL SNP ELIGIBILITY RULES',
    'Two-era 90pct means >=90 percent called GT in each era for that depth scenario.',
    '>=5 ALT carriers are distinct sample calls across the full cohort; mixed GT counts as carrier.',
    'No reliable haploid AF can be inferred by treating 0/1 as a single haploid genotype.',
    'No WHO resistance marker labels have been assigned. Evidence queue covers all 22 genes.',
    'No genotype GQ/RGQ equivalent threshold has been imposed.',
    'Temporal sampling is region-confounded; the output does not demonstrate selection or resistance.',
    'Source QCs may reflect underlying batch differences; calls absent in an era are not REF.',
    'PX1 E1023G remains absent and is not imputed. CYTB is outside the agreed 22 nuclear-gene scope.',
    '', 'EXPLORATORY SITE COUNT SUMMARIES:']
    for sc in SCENARIOS:
        report.append(sc)
        for cat in ['TWO_ERA_90PCT_AND_GE5_ALT','TWO_ERA_90PCT_RARE_ALT','TWO_ERA_90PCT_NO_ALT_OBSERVED','ZERO_CALLS_IN_ONE_ERA','UNEQUAL_OR_LOW_ERA_CALLABILITY']:
            report.append(f'  {cat}: {summ[(sc,cat)]}')
    report.extend(['','FINAL DELIVERABLES:','  Pf22_site_readiness_all22.tsv','  Pf22_gene_readiness_all22.tsv',
                   '  Pf22_top10_variants_per_gene_DESCRIPTIVE.tsv','  Pf22_variant_evidence_curation_queue_all22.tsv',
                   '  Pf22_sampling_design_strata.tsv',
                   '', 'SOURCE CHECKSUMS:'])
    for v in names.values():
        report.append(f'  {v} : {sha256(inp/v)}')
    with open(out/'STAGE6_READINESS_REPORT.txt','w') as h:h.write('\n'.join(report)+'\n')
    print('\n'.join(report[:8]+report[report.index('EXPLORATORY SITE COUNT SUMMARIES:'):]),flush=True)
    print('SUCCESS:',out)

if __name__=='__main__':main()
