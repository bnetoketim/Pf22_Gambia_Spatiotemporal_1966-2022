#!/usr/bin/env python3
"""Stage 11: 22-gene provenance-aware missing-genotype audit. Standard library only.

Reads source VCF (never writes to it), Stage 1 metadata, Stage 5 sample-gene QC,
and Stage 6 site readiness. No mutation reclassification or genotype imputation.
"""
import argparse,csv,gzip,re,statistics,collections,datetime,sys
from pathlib import Path
SCENARIOS=('GT_recorded','GT_DP5','GT_DP10')

def tsv(path):
    op=gzip.open if str(path).endswith('.gz') else open
    with op(path,'rt',newline='',encoding='utf-8-sig') as f:yield from csv.DictReader(f,delimiter='\t')
def out_tsv(p,headers,rows):
    p.parent.mkdir(parents=True,exist_ok=True)
    with p.open('w',newline='',encoding='utf-8') as f:
        w=csv.writer(f,delimiter='\t');w.writerow(headers);w.writerows(rows)
def percentile(seq,p):
    a=sorted(seq)
    if not a:return None
    v=(len(a)-1)*p;lo=int(v);hi=min(lo+1,len(a)-1)
    return a[lo]+(a[hi]-a[lo])*(v-lo)
def fmt(x):return f'{x:.6f}' if x is not None else ''
def get_attr(line,name):
    m=re.search(r'\b'+re.escape(name)+r'="([^"]*)"',line)
    return m.group(1) if m else ''

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--root',default='.',help='project manuscript root directory')
    ap.add_argument('--vcf',default='Pf22_results_v2/Pf22_TARGETS_1969.vcf.gz')
    ap.add_argument('--metadata',default='Pf22_Stage1_QC_Metadata_v1/results/metadata_linked_1969.tsv')
    ap.add_argument('--sample-gene',default='Pf22_Stage5_22Gene_v2/results/sample_gene_GT_callability_all22.tsv.gz')
    ap.add_argument('--site-readiness',default='Pf22_Stage6_PanelReadiness_v1/results/Pf22_site_readiness_all22.tsv')
    ap.add_argument('--outdir',default='Pf22_Stage11_Ascertainment_Provenance_v1/results')
    a=ap.parse_args();base=Path(a.root).expanduser().resolve()
    def loc(path):return (base/path).resolve()
    vcf,metapath,sgpath,srpath,out=(loc(getattr(a,x)) for x in ('vcf','metadata','sample_gene','site_readiness','outdir'))
    for p in (vcf,metapath,sgpath,srpath):
        if not p.is_file():raise SystemExit('Required existing input not found: '+str(p))
    out.mkdir(parents=True,exist_ok=True)
    metadata={}
    for r in tsv(metapath):
        sid=r['sample_id'];year=int(r['year_exact']);region=r['region'];era='pre2016' if year<2016 else '2016plus'
        if sid in metadata:raise ValueError('Duplicate metadata sample ID: '+sid)
        metadata[sid]=(year,region,era)
    if len(metadata)!=1969:raise ValueError(f'Expected 1969 metadata samples; got {len(metadata)}')
    # Stage 5 sample-gene data is used to independently validate total raw GT counts.
    gene_symbols={}; gene_sites={};sample_counts=collections.Counter();sample_mixed=collections.Counter()
    per_year_gene=collections.defaultdict(list)
    per_sample_totals=collections.Counter()
    n_sg_rows=0
    for r in tsv(sgpath):
        n_sg_rows+=1;sid=r['sample_id'];gid=r['gene_id'];sym=r['gene_symbol']
        if sid not in metadata:raise ValueError('Stage5 roster mismatch')
        gene_symbols[gid]=sym;sites=int(r['n_gene_sites'])
        if gid in gene_sites and gene_sites[gid]!=sites:raise ValueError('Gene sites discrepancy')
        gene_sites[gid]=sites
        for sc in SCENARIOS:
            n=int(r[sc+'_called']);sample_counts[(sid,gid,sc)]=n;sample_mixed[(sid,gid,sc)]=int(r[sc+'_mixed'])
            if sc=='GT_recorded':per_year_gene[(metadata[sid][0],gid)].append(n/sites)
            per_sample_totals[(sid,sc)]+=n
    if n_sg_rows!=1969*22 or len(gene_sites)!=22 or sum(gene_sites.values())!=6320:
        raise ValueError(f'Unexpected Stage5 sample-gene shape: {n_sg_rows} rows {len(gene_sites)} genes {sum(gene_sites.values())} sites')
    site_meta={};site_scenario={};gene_era_summary=collections.defaultdict(collections.Counter)
    for r in tsv(srpath):
        sc=r['scenario'];key=(r['chrom'],r['pos'],r['ref'],r['alt']);gid=r['gene_id']
        if gid not in gene_sites or sc not in SCENARIOS:raise ValueError('Stage6 unknown gene/scenario')
        if key in site_meta and site_meta[key]!=gid:raise ValueError('Variant annotated to >1 gene')
        site_meta[key]=gid
        if (key,sc) in site_scenario:raise ValueError('Duplicate readiness site scenario')
        site_scenario[key,sc]=r
        cnt=gene_era_summary[(gid,sc)]
        early=float(r['callrate_early']);recent=float(r['callrate_recent']);cnt['total']+=1
        cnt['no_early']+=int(early==0);cnt['no_recent']+=int(recent==0)
        cnt['both_eras_any']+=int(early>0 and recent>0)
        cnt['only_early']+=int(early>0 and recent==0)
        cnt['only_recent']+=int(early==0 and recent>0)
        cnt['neither_era']+=int(early==0 and recent==0)
        cnt['both_eras_90']+=int(early>=0.9 and recent>=0.9)
        cnt['both_eras_90_and_ge5alt']+=int(early>=0.9 and recent>=0.9 and int(r['n_alt_carrier'])>=5)
        cnt['low_early_lt50']+=int(early<.5);cnt['low_recent_lt50']+=int(recent<.5)
    if len(site_meta)!=6320 or len(site_scenario)!=6320*3:raise ValueError('Stage6 site register mismatch')
    ge_headers=['gene_id','gene_symbol','scenario','total_gene_sites','sites_no_early_calls','sites_no_recent_calls','sites_only_early','sites_only_recent','sites_neither_era','sites_with_both_eras_calls','sites_90pct_callable_in_both_eras','sites_90pct_both_and_5plus_ALT','sites_lt50pct_callable_early','sites_lt50pct_callable_recent']
    ge_rows=[]
    for gid,sym in sorted(gene_symbols.items(),key=lambda x:x[1].lower()):
        for sc in SCENARIOS:
            c=gene_era_summary[gid,sc]
            ge_rows.append([gid,sym,sc,c['total'],c['no_early'],c['no_recent'],c['only_early'],c['only_recent'],c['neither_era'],c['both_eras_any'],c['both_eras_90'],c['both_eras_90_and_ge5alt'],c['low_early_lt50'],c['low_recent_lt50']])
            if c['total']!=gene_sites[gid]:raise ValueError('Per-gene site number mismatch')
    out_tsv(out/'01_all22_site_era_asymmetry.tsv',ge_headers,ge_rows)
    # All sample level call rates by collection year, not conflated with site-level callability.
    per_sample=[];cohorts=collections.defaultdict(list)
    for sid,(year,region,era) in sorted(metadata.items()):
        for sc in SCENARIOS:
            n=per_sample_totals[sid,sc]
            rate=n/6320
            per_sample.append([sid,year,region,era,sc,n,6320,fmt(rate)])
            cohorts[(year,region,era,sc)].append(rate)
    out_tsv(out/'02_all_samples_22gene_callability.tsv',
        ['sample_id','year','region','era','scenario','n_called_site_genotypes','n_gene_supported_sites','call_fraction'],per_sample)
    co_rows=[]
    for (year,region,era,sc),l in sorted(cohorts.items()):
        co_rows.append([year,region,era,sc,len(l),fmt(statistics.mean(l)),fmt(statistics.median(l)),fmt(percentile(l,.25)),fmt(percentile(l,.75)),fmt(min(l)),fmt(max(l))])
    out_tsv(out/'03_year_region_sample_callability.tsv',
        ['year','region','era','scenario','n_samples','mean_sample_call_fraction','median_sample_call_fraction','p25','p75','min','max'],co_rows)
    gy_rows=[]
    for (year,gid),l in sorted(per_year_gene.items()):
        gy_rows.append([year,gid,gene_symbols[gid],gene_sites[gid],len(l),fmt(statistics.mean(l)),fmt(statistics.median(l)),fmt(percentile(l,.25)),fmt(percentile(l,.75))])
    out_tsv(out/'04_all22_gene_year_sample_callability.tsv',
            ['year','gene_id','gene_symbol','gene_sites','n_samples','mean_site_call_fraction_per_sample','median','p25','p75'],gy_rows)
    # Trace source commands without assuming that header presence yields per-sample callset membership.
    source_rows=[];commands=[];headers=[];v_sample_ids=[]
    # On the same scan, classify missing GT cell presentations by era/gene and verify GT totals.
    cell_era=collections.defaultdict(lambda:collections.Counter())
    cell_gene=collections.defaultdict(lambda:collections.Counter())
    called_sg=collections.Counter();mixed_sg=collections.Counter()
    scanned=0; matched=0
    with gzip.open(vcf,'rt',encoding='utf-8') as f:
        for line in f:
            if line.startswith('##'):
                headers.append(line.rstrip('\n'))
                if line.startswith('##bcftools_') and 'Command=' in line:
                    k,cmd=line.rstrip('\n').split('=',1)
                    commands.append((k.removeprefix('##'),cmd))
                elif line.startswith('##GATKCommandLine'):
                    m=re.match(r'##GATKCommandLine(?:\.[^=]+)?=<ID=([^,>]+)',line)
                    commands.append(('GATKCommandLine',m.group(1) if m else 'GATK action'))
                continue
            if line.startswith('#CHROM'):
                v_sample_ids=line.rstrip('\n').split('\t')[9:]
                if len(v_sample_ids)!=1969 or len(set(v_sample_ids))!=1969 or set(v_sample_ids)!=set(metadata):
                    raise ValueError('VCF sample roster does not match Stage1 metadata')
                eras=[metadata[x][2] for x in v_sample_ids]
                continue
            if line.startswith('#'):continue
            scanned+=1
            parts=line.rstrip('\n').split('\t')
            key=(parts[0],parts[1],parts[3],parts[4])
            if key not in site_meta:continue
            matched+=1;gid=site_meta[key];fs=parts[8].split(':')
            if 'GT' not in fs or 'DP' not in fs:raise ValueError('Missing GT or DP FORMAT in supported variant')
            gi=fs.index('GT');di=fs.index('DP')
            for j,c in enumerate(parts[9:]):
                vals=c.split(':');gt=vals[gi] if gi<len(vals) else '.'
                dp=vals[di] if di<len(vals) else '.'
                era=eras[j];sid=v_sample_ids[j]
                stat=cell_era[era];genestat=cell_gene[(gid,era)]
                for cnt in (stat,genestat):
                    cnt['all']+=1
                if gt in ('.','./.','.|.'):
                    for cnt in (stat,genestat):
                        cnt['missing']+=1
                        if dp in ('','.'):cnt['missing_without_DP']+=1
                        else:cnt['missing_with_DP']+=1
                elif gt in ('0/0','0|0','1/1','1|1','0/1','0|1','1/0','1|0'):
                    called_sg[(sid,gid)]+=1
                    if gt in ('0/1','1/0','0|1','1|0'):mixed_sg[(sid,gid)]+=1
                    for cnt in (stat,genestat):
                        cnt['called']+=1
                        if dp in ('','.'):cnt['called_without_DP']+=1
                        else:cnt['called_with_DP']+=1
                else:raise ValueError('Unexpected GT '+gt+' at '+str(key))
    if scanned!=8011 or matched!=6320:raise ValueError(f'Expected 8011 scanned and 6320 gene-supported, observed {scanned},{matched}')
    fail=[]
    for (sid,gid),n in called_sg.items():
        if sample_counts[(sid,gid,'GT_recorded')]!=n:fail.append((sid,gid,n,sample_counts[sid,gid,'GT_recorded']))
    if fail:raise ValueError('Stage5 raw call mismatch: '+str(fail[:2]))
    for (sid,gid),n in mixed_sg.items():
        if sample_mixed[(sid,gid,'GT_recorded')]!=n:raise ValueError('Stage5 raw mixed GT mismatch')
    # Include zero-called entries in validation as well.
    if sum(called_sg.values())!=sum(n for (sid,gid,sc),n in sample_counts.items() if sc=='GT_recorded'):
        raise ValueError('Stage5 complete GT total mismatch')
    for label,cc in [('whole_era_'+k,v) for k,v in sorted(cell_era.items())]:
        source_rows.append([label,'ALL','ALL',*([cc.get(k,0) for k in ('all','called','missing','missing_without_DP','missing_with_DP','called_without_DP','called_with_DP')])])
    for (gid,era),cc in sorted(cell_gene.items()):
        source_rows.append(['gene_era',gid,era,*([cc.get(k,0) for k in ('all','called','missing','missing_without_DP','missing_with_DP','called_without_DP','called_with_DP')])])
    out_tsv(out/'05_VCF_missing_GT_and_DP_characterization.tsv',
        ['group','gene_id','era','total_genotype_cells','called_GT','missing_GT','missing_GT_without_DP','missing_GT_with_DP','called_GT_without_DP','called_GT_with_DP'],source_rows)
    cmdrows=[]
    for idx,(typ,command) in enumerate(commands,1):
        # command is long; keep excerpt but full audit is in original VCF header
        releases='; '.join(sorted(set(re.findall(r'Pf\.\d+\.\d+\.\d+|Pf7_\d+\.\d+',command))))
        studyids='; '.join(sorted(set(re.findall(r'(?:^|[/ ])(1[012]\d\d)[/-]',command))))
        cmdrows.append([idx,typ,releases,studyids,len(command),command[:350]])
    out_tsv(out/'06_header_pipeline_command_inventory.tsv',
        ['header_order','type','named_Pf_release_paths','named_source_study_ids','command_length','command_excerpt'],cmdrows)
    out_tsv(out/'07_sample_provenance_mapping_required.tsv',
        ['sample_id','collection_year','region','source_study_or_release','sequencing_platform','callset_pipeline','status'],
        ([sid,year,region,'','','','UNRESOLVED_FROM_COMBINED_VCF_HEADER'] for sid,(year,region,era) in sorted(metadata.items())))
    ge_r=gene_era_summary
    rec_no_recent=sum(ge_r[(gid,'GT_recorded')]['no_recent'] for gid in gene_symbols)
    rec_only_early=sum(ge_r[(gid,'GT_recorded')]['only_early'] for gid in gene_symbols)
    r=[]
    r.append('# Stage 11 — missing genotype and provenance report')
    r.append(f'Created UTC: {datetime.datetime.now(datetime.timezone.utc).isoformat()}')
    r.append(f'VCF source variant records: {scanned:,}; target-gene-ID-supported: {matched:,}')
    r.append(f'Isolates: {len(metadata):,}; target genes: {len(gene_sites)}; target-gene sites: {sum(gene_sites.values()):,}')
    r.append(f'Sites with no >=2016 recorded GT calls: {rec_no_recent:,}')
    r.append(f'Sites with pre-2016 calls but no >=2016 calls: {rec_only_early:,}')
    for era in ('pre2016','2016plus'):
        c=cell_era[era];r.append(f'{era}: GT cells {c["all"]:,}, called {c["called"]:,}, missing {c["missing"]:,}; missing GT with missing DP {c["missing_without_DP"]:,}, with recorded DP {c["missing_with_DP"]:,}; called GT with missing DP {c["called_without_DP"]:,}')
    r.append(f'VCF header processing commands inventoried: {len(cmdrows)}')
    r.append('Stage5 independent raw called-GT and mixed-GT validation: PASS')
    r+=['','CRITICAL INTERPRETIVE BOUNDARIES:',
        '- VCF header exposes upstream command history; it DOES NOT provide a confirmed sample-to-release mapping.',
        '- Missing GT (./.) is not reference genotype, and missing DP is not necessarily zero coverage.',
        '- A difference in release provenance is plausible; causal attribution of missingness requires original source-callset linkage.',
        '- No variant is newly excluded and no marker is labelled resistant by this audit.',
        '- Values are based on variant-site GT cells, not whole-gene genomic coverage or whole-genome callability.',
        '- Do not regard the combined callset as a neutral representation of the same ascertainment process across years.',
        '- Sampling imbalance and nonindependence must still be evaluated before final population genetic or evolutionary models.']
    (out/'STAGE11_REPORT.md').write_text('\n'.join(r)+'\n')
    print('\n'.join(r))
if __name__=='__main__':main()
