#!/usr/bin/env python3
"""Read-only Mac readiness audit and compact source-concordance sentinels.
Requires only Python standard library. Does not access the Internet.
"""
import argparse,csv,gzip,hashlib,json,re,collections,datetime,io,zipfile,sys
from pathlib import Path

CHROMS={str(i):f'Pf3D7_{i:02d}_v3' for i in range(1,15)}
CHROMS.update({f'chr{i}':f'Pf3D7_{i:02d}_v3' for i in range(1,15)})
CHROMS.update({f'Pf3D7_{i:02d}_v3':f'Pf3D7_{i:02d}_v3' for i in range(1,15)})

def open_any(path):
    if str(path).endswith('.gz'): return gzip.open(path,'rt')
    return open(path,'r')
def read_table(path):
    with open(path,newline='') as f:return list(csv.DictReader(f,delimiter='\t'))
def table(path,headers,rows):
    path.parent.mkdir(parents=True,exist_ok=True)
    with open(path,'w',newline='') as f:
        w=csv.writer(f,delimiter='\t');w.writerow(headers);w.writerows(rows)
def cg(gt):
    gt=gt.replace('|','/')
    if gt in ('0','0/0'): return '0/0'
    if gt in ('1','1/1'): return '1/1'
    if gt in ('0/1','1/0'): return '0/1'
    return './.'
def fingerprint(gts):return hashlib.sha256(('\t'.join(gts)+'\n').encode()).hexdigest()

def main():
    p=argparse.ArgumentParser();p.add_argument('--root',default='/Users/blessednseetoketim/Documents/non_conventional_manuscript/plasmodium/')
    p.add_argument('--package',default=None);p.add_argument('--outdir',default=None);a=p.parse_args()
    root=Path(a.root).expanduser().resolve()
    package=Path(a.package).resolve() if a.package else root/'Pf22_Stage14_GenomewideRecovery_v1'
    outputs=Path(a.outdir).resolve() if a.outdir else package/'results_mac'
    outputs.mkdir(parents=True,exist_ok=True)
    roster_path=package/'inputs/study_samples_1969.txt'
    gene_path=package/'inputs/Pf22_target_intervals.tsv'
    cwpath=package/'inputs/Stage13_public_release_crosswalk.tsv'
    vcf=root/'Pf22_results_v2/Pf22_TARGETS_1969.vcf.gz'
    roster=[x.strip() for x in roster_path.read_text().splitlines() if x.strip()]
    assert len(roster)==1969 and len(set(roster))==1969,'Study roster corrupted'
    genes=read_table(gene_path)
    assert len(genes)==22 and len({x['gene_id'] for x in genes})==22,'22-gene interval table corrupted'
    cw=read_table(cwpath)
    assert len(cw)==1969 and len({x['sample_id'] for x in cw})==1969 and set(roster)=={x['sample_id'] for x in cw},'Stage13 crosswalk inconsistent with roster'
    by_year=collections.defaultdict(lambda:[0,0,0])
    for row in cw:
        y=row['year_exact'];v=by_year[y];v[0]+=1
        v[1]+=int(row['Pf7_matched']=='YES');v[2]+=int(row['Pf8_matched']=='YES')
    table(outputs/'01_public_release_match_by_year.tsv',['collection_year','n_study','n_pf7_metadata_matches','n_pf8_metadata_matches'],[(y,*v) for y,v in sorted(by_year.items())])
    report={'created_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'scope':'source-data readiness only',
            'study_samples':len(roster),'candidate_genes':len(genes),'pf7_metadata_matches':sum(x['Pf7_matched']=='YES' for x in cw),
            'pf8_metadata_matches':sum(x['Pf8_matched']=='YES' for x in cw),
            'year2022_study_n':by_year['2022'][0],'year2022_pf8_metadata_matches':by_year['2022'][2],
            'targeted_vcf_exists':vcf.is_file(),'original_full_genome_parent_on_mac_not_assumed':True}
    # interval masks for future PCA. 0-based half-open BED; no 'neutral SNP' claim.
    chrom_lengths={}
    if vcf.is_file():
        with gzip.open(vcf,'rt') as f:
            for ln in f:
                if ln.startswith('##contig='):
                    m=re.search(r'ID=([^,>]+).*?length=(\d+)',ln)
                    if m:chrom_lengths[m.group(1)]=int(m.group(2))
                if ln.startswith('#CHROM'):
                    actual=ln.rstrip('\n').split('\t')[9:]
                    if actual!=roster:raise SystemExit('Target VCF header study sample order does not match 1969 roster')
                    break
        report['targeted_vcf_header_order_exact']=True
    for padding in [0,5000,10000,20000]:
        mask=[]
        for g in genes:
            chrom=CHROMS.get(g['chrom']);assert chrom
            start=max(0,int(g['start'])-1-padding)
            end=int(g['end'])+padding
            if chrom_lengths:end=min(end,chrom_lengths[chrom])
            mask.append((chrom,start,end))
        mask.sort(key=lambda x:(int(x[0].split('_')[1]),x[1]))
        merged=[]
        for chrom,start,end in mask:
            if merged and merged[-1][0]==chrom and start<=merged[-1][2]:merged[-1]=(chrom,merged[-1][1],max(end,merged[-1][2]))
            else:merged.append((chrom,start,end))
        table(package/f'inputs/Pf22_gene_mask_plus{padding}bp.bed',['#chrom','start0','end1'],merged) # BED header ignored by some tools; later stage uses no-header version
        with open(package/f'inputs/Pf22_gene_mask_plus{padding}bp.noheader.bed','w') as f:
            for c,s,e in merged:f.write(f'{c}\t{s}\t{e}\n')
    # Sentinel site fingerprints based on 22 gene intervals: >0 ALT observations preferred.
    sentinel=[]
    if vcf.is_file():
        candidates=collections.defaultdict(list)
        spans={g['gene_id']:(CHROMS[g['chrom']],int(g['start']),int(g['end']),g['symbol']) for g in genes}
        with gzip.open(vcf,'rt') as f:
            for ln in f:
                if ln.startswith('#'):continue
                cols=ln.rstrip('\n').split('\t')
                if len(cols)!=9+len(roster):continue
                chrom=CHROMS.get(cols[0]); alt=cols[4]
                if not chrom or cols[6]!='PASS' or len(cols[3])!=1 or len(alt)!=1 or cols[3] not in 'ACGT' or alt not in 'ACGT':continue
                pos=int(cols[1]);fmt=cols[8].split(':')
                if 'GT' not in fmt:continue
                ix=fmt.index('GT');gts=[cg((s.split(':')[ix] if len(s.split(':'))>ix else '.')) for s in cols[9:]]
                counts=collections.Counter(gts)
                if counts['1/1']==0:continue
                # Prefer mixed calls limited, high call completeness, across multiple samples.
                rank=(counts['0/0']+counts['1/1'],min(counts['1/1'],counts['0/0']))
                key=f'{chrom}:{pos}:{cols[3]}:{alt}'
                for gid,(ch,a1,b1,symbol) in spans.items():
                    if ch==chrom and a1<=pos<=b1:
                        candidates[gid].append((rank,key,chrom,pos,cols[3],alt,fingerprint(gts),counts['0/0'],counts['1/1'],counts['0/1'],counts['./.'],symbol))
        for g in genes:
            entries=sorted(candidates[g['gene_id']],key=lambda x:(-x[0][0],-x[0][1],x[3]))[:3]
            for _,key,chrom,pos,ref,alt,digest,nr,na,nm,nmiss,symbol in entries:
                sentinel.append((g['gene_id'],symbol,key,chrom,pos,ref,alt,digest,nr,na,nm,nmiss))
        report['targeted_genes_with_sentinel_sites']=len({r[0] for r in sentinel})
    columns=['gene_id','gene_symbol','variant_key','chrom','pos','ref','alt','sha256_normalized_GT_1969','pure_ref','pure_alt','mixed','missing']
    table(package/'inputs/Pf22_22gene_GT_sentinels.tsv',columns,sentinel)
    report['n_sentinel_gene_site_entries']=len(sentinel)
    (outputs/'STAGE14_MAC_READINESS.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))
    return 0
if __name__=='__main__':sys.exit(main())
