#!/usr/bin/env python3
"""Single-pass study-sample genotype extraction from the full, original VCF.

READ-ONLY source. Output is a distinct, site-ascertained derivative—not a
harmonized callset and not inherently neutral or population-structure-ready.
"""
import argparse,collections,csv,datetime,gzip,hashlib,io,json,re,shutil,subprocess,sys,time
from pathlib import Path

CHROM={str(i):f'Pf3D7_{i:02d}_v3' for i in range(1,15)}
CHROM.update({f'chr{i}':f'Pf3D7_{i:02d}_v3' for i in range(1,15)})
CHROM.update({f'Pf3D7_{i:02d}_v3':f'Pf3D7_{i:02d}_v3' for i in range(1,15)})

def normgt(s):
    s=s.replace('|','/')
    if s in ('0','0/0'):return '0/0'
    if s in ('1','1/1'):return '1/1'
    if s in ('0/1','1/0'):return '0/1'
    return './.'
def cleanfield(s):return s if s.isdigit() else '.'
def sha(gts):return hashlib.sha256(('\t'.join(gts)+'\n').encode()).hexdigest()
def open_src(path):return gzip.open(path,'rt') if path.suffix=='.gz' else open(path,'r')
def savetab(path,fields,rows):
    with open(path,'w',newline='') as f:
        w=csv.writer(f,delimiter='\t');w.writerow(fields);w.writerows(rows)

class BGZFWriter:
    def __init__(self,path,test_gzip):
        self.path=path;self.test_gzip=test_gzip;self.proc=None;self.base=None
        if test_gzip:
            self.stream=gzip.open(path,'wt',compresslevel=2)
        else:
            if shutil.which('bgzip') is None:raise SystemExit('bgzip is required for production. Load htslib/bcftools module on HPC.')
            self.base=open(path,'wb')
            self.proc=subprocess.Popen(['bgzip','-c'],stdin=subprocess.PIPE,stdout=self.base,stderr=subprocess.PIPE)
            self.stream=io.TextIOWrapper(self.proc.stdin,encoding='utf-8')
    def write(self,line):self.stream.write(line)
    def close(self):
        self.stream.close()
        if self.proc:
            err=self.proc.stderr.read().decode(errors='replace');ret=self.proc.wait()
            self.base.close()
            if ret:raise RuntimeError(f'bgzip exited {ret}: {err[-1500:]}')

def main():
    a=argparse.ArgumentParser()
    a.add_argument('--source',required=True);a.add_argument('--roster',required=True)
    a.add_argument('--sentinels',required=True);a.add_argument('--outdir',required=True)
    a.add_argument('--min-retained-sites',type=int,default=50000)
    a.add_argument('--min-sites-per-chromosome',type=int,default=1000)
    a.add_argument('--max-source-records',type=int,default=None,help='SMOKE TEST ONLY: stop before EOF')
    a.add_argument('--test-gzip-no-index',action='store_true',help='SMOKE TEST ONLY; does not produce an indexed BGZF file')
    args=a.parse_args()
    source=Path(args.source).expanduser().resolve();out=Path(args.outdir).resolve();out.mkdir(parents=True,exist_ok=True)
    if not source.is_file():raise SystemExit('Missing source VCF: '+str(source))
    if not args.test_gzip_no_index and shutil.which('tabix') is None:
        raise SystemExit('tabix is required before a production extraction starts; load htslib module.')
    roster=[s.strip() for s in open(args.roster) if s.strip()]
    if len(roster)!=1969 or len(set(roster))!=1969:raise SystemExit('Require exactly 1969 unique study IDs')
    sentinel={};genes=collections.defaultdict(set)
    with open(args.sentinels,newline='') as f:
        for x in csv.DictReader(f,delimiter='\t'):
            sentinel.setdefault(x['variant_key'],[]).append(x)
            genes[x['gene_id']].add(x['variant_key'])
    if len(genes)!=22:raise SystemExit(f'Expected sentinels across 22 genes, found {len(genes)}')
    statusfile=out/'STAGE14_HPC_EXTRACTION_STATUS.json'
    statusfile.write_text(json.dumps({'status':'RUNNING_OR_INCOMPLETE','source':str(source)},indent=2)+'\n')
    basename='Pf22_Stage14_study1969_nuclear_PASS_biallelic_SNP_GT_DP_GQ.vcf.gz'
    part=out/(basename+'.partial')
    result=out/basename
    if result.exists():raise SystemExit('Final output exists; refusing to overwrite: '+str(result))
    if part.exists():raise SystemExit('Incomplete .partial output exists; inspect before rerun: '+str(part))
    audit_counts=collections.Counter();bychr=collections.Counter()
    per_sample={x:[0]*7 for x in roster} # called_ref,called_alt,mixed,missing,dp_seen,gq_seen,unrecognized
    sample_stats=[per_sample[x] for x in roster]
    matches=[];seen_sentinel=set();source_samplecount=None
    chrom_lengths={};last_pos=None;seen_keys_at_position=set()
    source_complete=True
    writer=BGZFWriter(part,args.test_gzip_no_index)
    try:
        with open_src(source) as f:
            meta=[];sample_indexes=None;ntotal=0
            for line in f:
                if line.startswith('##'):
                    if line.startswith('##contig='):
                        match=re.search(r'ID=([^,>]+).*?length=(\d+)',line)
                        if match:
                            can=CHROM.get(match.group(1));
                            if can:chrom_lengths[can]=int(match.group(2))
                    continue
                if line.startswith('#CHROM'):
                    orig=line.rstrip('\n').split('\t')[9:]
                    source_samplecount=len(orig)
                    idx={s:i for i,s in enumerate(orig)}
                    absent=[x for x in roster if x not in idx]
                    if len(orig)!=len(idx) or absent:raise ValueError(f'Duplicate source IDs or missing roster IDs: {absent[:6]}')
                    sample_indexes=[idx[x]+9 for x in roster]
                    writer.write('##fileformat=VCFv4.2\n')
                    writer.write('##source=Pf22_Stage14_full_parent_study_derivative\n')
                    writer.write('##Pf22Stage14Treatment=Retains_PASS_biallelic_ACGT_nuclear_SNPs;_GT_canonicalized_unphased;_DP_GQ_preserved_if_recorded;_no_imputation\n')
                    for i in range(1,15):
                        chrom=f'Pf3D7_{i:02d}_v3';ln=chrom_lengths.get(chrom)
                        writer.write(f'##contig=<ID={chrom}'+(f',length={ln}' if ln else '')+'>\n')
                    writer.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Canonical diploid-coded representation of original GT: 0/0 pure REF, 1/1 pure ALT, 0/1 mixed; unrecognized becomes missing">\n')
                    writer.write('##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Original FORMAT/DP when present; missing otherwise">\n')
                    writer.write('##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Original FORMAT/GQ when present; missing otherwise">\n')
                    writer.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'+'\t'.join(roster)+'\n')
                    break
                raise ValueError('Invalid VCF preamble')
            if sample_indexes is None:raise ValueError('No #CHROM VCF header')
            for line in f:
                if not line.strip():continue
                if line.startswith('#'):raise ValueError('Unexpected VCF header within genotype records')
                ntotal+=1;audit_counts['source_records_read']+=1
                if args.max_source_records is not None and ntotal>args.max_source_records:
                    source_complete=False
                    audit_counts['source_records_read']-=1
                    break
                # split only needed base data early
                x=line.rstrip('\r\n').split('\t',9)
                if len(x)<10:raise ValueError(f'Incomplete VCF record at input record {ntotal}')
                chrom=CHROM.get(x[0]);
                if not chrom:
                    audit_counts['non_nuclear_or_unknown_contig']+=1;continue
                if x[6]!='PASS':audit_counts['non_PASS_filter']+=1;continue
                if len(x[3])!=1 or len(x[4])!=1 or x[3] not in 'ACGT' or x[4] not in 'ACGT' or x[3]==x[4]:
                    audit_counts['not_biallelic_SNP_ACGT']+=1;continue
                pos=int(x[1]);chri=int(chrom.split('_')[1]);cur=(chri,pos)
                if last_pos is not None and cur<last_pos:
                    raise ValueError(f'Input not sorted at {chrom}:{pos}; previous retained was {last_pos}')
                # x[-1] contains FORMAT and individual genotypes? .split(maxsplit=9) gives x[8]=FORMAT and x[9]=rest
                gtcols=x[9].split('\t')
                if len(gtcols)!=source_samplecount:
                    raise ValueError(f'Column count mismatch at {chrom}:{pos}: expected {source_samplecount}, found {len(gtcols)}')
                variant_key=f'{chrom}:{pos}:{x[3]}:{x[4]}'
                if cur!=last_pos:seen_keys_at_position=set()
                if variant_key in seen_keys_at_position:
                    audit_counts['duplicate_variant_key_same_position']+=1;continue
                seen_keys_at_position.add(variant_key)
                last_pos=cur
                ffields=x[8].split(':');fi={c:i for i,c in enumerate(ffields)}
                if 'GT' not in fi: audit_counts['no_FORMAT_GT']+=1;continue
                gtix=fi['GT'];dpix=fi.get('DP');gqix=fi.get('GQ')
                formatted=[];gts=[];counts=collections.Counter()
                for j,src_idx in enumerate(sample_indexes):
                    parts=gtcols[src_idx-9].split(':')
                    raw_gt=(parts[gtix] if gtix<len(parts) else '.')
                    gt=normgt(raw_gt)
                    dp=cleanfield(parts[dpix]) if dpix is not None and dpix<len(parts) else '.'
                    gq=cleanfield(parts[gqix]) if gqix is not None and gqix<len(parts) else '.'
                    formatted.append(gt+':'+dp+':'+gq)
                    gts.append(gt);counts[gt]+=1
                    st=sample_stats[j]
                    if gt=='0/0':st[0]+=1
                    elif gt=='1/1':st[1]+=1
                    elif gt=='0/1':st[2]+=1
                    else:
                        st[3]+=1
                        if raw_gt not in ('.','./.','.|.'):st[6]+=1
                    if dp!='.':st[4]+=1
                    if gq!='.':st[5]+=1
                if variant_key in sentinel:
                    digest=sha(gts)
                    for e in sentinel[variant_key]:
                        ok=(digest==e['sha256_normalized_GT_1969'])
                        matches.append((e['gene_id'],e['gene_symbol'],variant_key,'PASS' if ok else 'FAIL',digest,e['sha256_normalized_GT_1969']))
                    seen_sentinel.add(variant_key)
                writer.write('\t'.join([chrom,str(pos),variant_key,x[3],x[4],x[5],'PASS','.','GT:DP:GQ']+formatted)+'\n')
                audit_counts['retained_PASS_biallelic_nuclear_sites']+=1
                audit_counts['pure_ref_cells']+=counts['0/0'];audit_counts['pure_alt_cells']+=counts['1/1']
                audit_counts['mixed_cells']+=counts['0/1'];audit_counts['missing_cells']+=counts['./.']
                bychr[chrom]+=1
        writer.close()
    except Exception as exc:
        try:writer.close()
        except Exception:pass
        statusfile.write_text(json.dumps({'status':'FAILED_INCOMPLETE','error':str(exc),'partial':str(part)},indent=2)+'\n')
        raise
    missing_sentinels=sorted(set(sentinel)-seen_sentinel)
    bad_sentinels=[r for r in matches if r[3]=='FAIL']
    pass_criteria={'source_stream_reached_EOF':source_complete,
      'min_total_retained_sites':audit_counts['retained_PASS_biallelic_nuclear_sites']>=args.min_retained_sites,
      '14_nuclear_chromosomes_have_SNPs':len(bychr)==14,
      'each_nuclear_chromosome_meets_site_gate':all(bychr.get(f'Pf3D7_{i:02d}_v3',0)>=args.min_sites_per_chromosome for i in range(1,15)),
      'all_22genes_sentinels_found':len(missing_sentinels)==0,
      'all_22genes_sentinel_GT_hashes_match':len(bad_sentinels)==0,
      '1969_sample_columns_exact':source_samplecount is not None and len(roster)==1969}
    # Full QC records are saved, including any missing sentinels, even on failure.
    for key in missing_sentinels:
        for e in sentinel[key]:matches.append((e['gene_id'],e['gene_symbol'],key,'MISSING','',''))
    savetab(out/'02_22gene_sentinel_concordance.tsv',
        ['gene_id','gene_symbol','variant_key','status','computed_GT_sha256','expected_GT_sha256'],matches)
    savetab(out/'03_genomewide_SNPs_per_chromosome.tsv',['chromosome','n_retained_PASS_biallelic_SNP_sites'],
        [(f'Pf3D7_{i:02d}_v3',bychr.get(f'Pf3D7_{i:02d}_v3',0)) for i in range(1,15)])
    savetab(out/'04_sample_GT_missingness_mixedness.tsv',
        ['sample_id','pure_ref','pure_alt','mixed','missing','format_DP_recorded','format_GQ_recorded','unrecognized_or_partial_GT_masked','n_sites'],
        [(sid,*sample_stats[i],audit_counts['retained_PASS_biallelic_nuclear_sites']) for i,sid in enumerate(roster)])
    manifest={'generated_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),
        'source':str(source),'source_file_bytes':source.stat().st_size,'source_samples':source_samplecount,
        'study_samples':len(roster),'source_read_to_EOF':source_complete,
        'is_globally_harmonized':False,'is_final_neutral_LD_pruned_panel':False,
        'sample_provenance_reconciled':False,'variants_written':audit_counts['retained_PASS_biallelic_nuclear_sites'],
        'records_and_genotype_counts':dict(audit_counts),'per_chromosome_retained':dict(bychr),
        'n_sentinel_site_keys':len(sentinel),'n_sentinel_matches':len(seen_sentinel),
        'n_missing_sentinel_site_keys':len(missing_sentinels),'n_sentinel_hash_mismatches':len(bad_sentinels),
        'pass_criteria':pass_criteria, 'ready_for_downstream_structure_QC':all(pass_criteria.values())}
    (out/'05_HPC_EXTRACTION_QC_REPORT.json').write_text(json.dumps(manifest,indent=2)+'\n')
    if not manifest['ready_for_downstream_structure_QC']:
        statusfile.write_text(json.dumps({'status':'NOT_VALIDATED','reason':'One or more QC gates failed','pass_criteria':pass_criteria},indent=2)+'\n')
        print(json.dumps(manifest,indent=2))
        print('STOP: provisional gzip retained with .partial suffix; do not treat as final.',file=sys.stderr)
        return 2
    if not args.test_gzip_no_index:
        if shutil.which('tabix') is None:raise SystemExit('tabix not available. BGZF is complete but cannot finalize index.')
        # index the .partial file only if it has a .gz filename extension: rename after validation.
        result_tmp=out/(basename.replace('.vcf.gz','.partial.vcf.gz'))
        part.rename(result_tmp)
        p=subprocess.run(['tabix','-f','-p','vcf',str(result_tmp)],capture_output=True,text=True)
        if p.returncode:
            statusfile.write_text(json.dumps({'status':'INDEX_FAILED','error':p.stderr},indent=2)+'\n')
            raise SystemExit('tabix failed: '+p.stderr)
        result_tmp.rename(result)
        result_tmp.with_suffix(result_tmp.suffix+'.tbi').rename(result.with_suffix(result.suffix+'.tbi'))
    else:
        result=out/(basename.replace('.vcf.gz','.TEST_ONLY.gzip.gz'))
        part.rename(result)
    statusfile.write_text(json.dumps({'status':'COMPLETED_VALIDATED' if not args.test_gzip_no_index else 'TEST_ONLY_VALIDATED',
         'result_file':str(result),'warning':'Not a globally harmonized callset; source batch still unresolved.'},indent=2)+'\n')
    print(json.dumps(manifest,indent=2));return 0
if __name__=='__main__':sys.exit(main())
