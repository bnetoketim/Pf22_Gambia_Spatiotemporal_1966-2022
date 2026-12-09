#!/usr/bin/env python3
"""Read-only, sparse-seek PX1/NFS1 interval probe and study-only extraction.
For a PLAIN-TEXT, coordinate-sorted, potentially truncated VCF (no extra libraries).
Never reads the entire parent VCF and never writes to it.
"""
import argparse, csv, datetime, gzip, os, re, sys, time
from pathlib import Path

TARGETS = [
    ('PX1','PF3D7_0720700',889883,899213),
    ('NFS1','PF3D7_0727200',1156175,1158838),
]
CHROM = 'Pf3D7_07_v3'

def chrom_rank(chrom):
    c=chrom.strip()
    m=re.fullmatch(r'(?:chr)?0*([1-9]|1[0-4])',c,re.I)
    if m: return int(m.group(1))
    m=re.fullmatch(r'Pf3D7_0?([1-9]|1[0-4])_v3',c,re.I)
    if m: return int(m.group(1))
    if c in ('Pf3D7_API_v3','Pf_M76611','M76611'):
        return 15 if c == 'Pf3D7_API_v3' else 16
    return None

def key_for_line(raw):
    if raw.startswith(b'#'): return None
    cols=raw.split(b'\t',3)
    if len(cols)<3: return None
    try: chrom=cols[0].decode('ascii'); pos=int(cols[1]); rank=chrom_rank(chrom)
    except (UnicodeError,ValueError): return None
    if rank is None: return None
    return (rank,pos,chrom)

def next_record(f,offset,size):
    if offset>0:
        f.seek(offset-1)
        previous=f.read(1)
    else: previous=b'\n'
    f.seek(offset)
    if previous!=b'\n': f.readline() # ignore fragment of line spanning this byte position
    while True:
        place=f.tell()
        line=f.readline()
        if not line or not line.endswith(b'\n'): return None
        k=key_for_line(line)
        if k is not None: return (place,k,line)
        if line.startswith(b'#'): continue
        raise RuntimeError('Unrecognised chromosome/position at byte %d: %r'%(place,line[:150]))

def read_header(f):
    f.seek(0)
    meta=[]; header=None
    while True:
        line=f.readline()
        if not line: break
        if line.startswith(b'##'): meta.append(line); continue
        if line.startswith(b'#CHROM\t'):
            header=line
            break
        raise RuntimeError('Malformed VCF: unexpected text before #CHROM')
    if header is None: raise RuntimeError('No #CHROM sample header found')
    samples=header.rstrip(b'\r\n').split(b'\t')[9:]
    samples=[s.decode('utf-8') for s in samples]
    if len(samples)!=len(set(samples)): raise RuntimeError('VCF has duplicated sample IDs')
    return meta,header,samples,f.tell()

def last_complete_record(f,size):
    window=min(size,4*1024*1024)
    f.seek(size-window)
    if size>window: f.readline()
    last=None; had_incomplete=False
    while True:
        pos=f.tell()
        line=f.readline()
        if not line: break
        if not line.endswith(b'\n'):
            had_incomplete=True
            break
        k=key_for_line(line)
        if k is not None: last=(pos,k)
    return last,had_incomplete

def record_sample(f,size,n=31):
    sample=[]
    for i in range(n):
        point=(size-1)*i//(n-1)
        rec=next_record(f,point,size)
        if rec: sample.append((point,rec[0],rec[1]))
    return sample

def sparse_lower_seek(f,size,target):
    # Requires monotone chromosome order and position; tolerate 1MiB bin residual.
    lo,hi=0,size
    while hi-lo>1024*1024:
        mid=(lo+hi)//2
        rec=next_record(f,mid,size)
        if rec is None or rec[1][:2]>=target: hi=mid
        else: lo=mid+1
    return lo

def parse_info(info):
    return {p.split('=',1)[0]:p.split('=',1)[1] if '=' in p else '' for p in info.split(';') if p}

def read_roster(path):
    xs=[x.strip() for x in Path(path).read_text().splitlines() if x.strip()]
    if len(xs)!=len(set(xs)): raise RuntimeError('Roster contains duplicate IDs')
    return xs

def append_report(path,lines):
    with open(path,'a') as w:
        for s in lines: w.write(str(s)+'\n')

def probe(path,folder,roster):
    size=os.stat(path).st_size
    with open(path,'rb') as f:
        if f.read(2)==b'\x1f\x8b': raise RuntimeError('Input is gzip/BGZF: sparse byte seeking requires an UNCOMPRESSED plain-text VCF')
        f.seek(0)
        if not f.read(18).startswith(b'##fileformat=VCF'): raise RuntimeError('File is not plain-text VCF')
        meta,header,samples,data_start=read_header(f)
        first=next_record(f,data_start,size)
        last,incomplete=last_complete_record(f,size)
        sampled=record_sample(f,size)
    if not first or not last: raise RuntimeError('Could not find valid completed variant records')
    keys=[t[2][:2] for t in sampled]
    monotone=all(a<=b for a,b in zip(keys,keys[1:]))
    # A sampled ordering check is strong evidence but not a formal whole-file verification.
    all_samples=set(samples)
    roster_ids=read_roster(roster)
    matched=[s for s in samples if s in set(roster_ids)]
    missing=[s for s in roster_ids if s not in all_samples]
    px1_complete=bool(monotone and last[1][:2]>(7,899213))
    nfs1_complete=bool(monotone and last[1][:2]>(7,1158838))
    verified_complete=bool(px1_complete and nfs1_complete)
    report=[
        'PARTIAL VCF: SPARSE LOCAL PROBE',
        'Run time: '+datetime.datetime.now().isoformat(timespec='seconds'),
        'Original file (READ ONLY): '+str(path),
        'File bytes at probe: '+str(size),
        'Encoding: plain VCF (NOT gzip-compressed)',
        'VCF samples: '+str(len(samples)),
        'Study sample IDs in roster: '+str(len(roster_ids)),
        'Study sample IDs matched: '+str(len(matched)),
        'Study sample IDs missing: '+str(len(missing)),
        'First variant: %s:%d (byte %d)'%(first[1][2],first[1][1],first[0]),
        'Last COMPLETE variant: %s:%d (byte %d)'%(last[1][2],last[1][1],last[0]),
        'Trailing unfinished line present: '+str(incomplete),
        'Sparse-position samples: '+str(len(sampled)),
        'Sparse chromosome/position ordering nondecreasing: '+str(monotone),
        'PX1 (chr7 889883-899213): completeness from sorted partial prefix: '+str(px1_complete),
        'NFS1 (chr7 1156175-1158838): completeness from sorted partial prefix: '+str(nfs1_complete),
        'BOTH targets complete in transferred prefix: '+str(verified_complete),
        'IMPORTANT: interval-complete refers to whether the downloaded prefix extends beyond both intervals; it does NOT prove no variants were omitted upstream, read coverage, or genotype callability.',
        'IMPORTANT: a sparse ordering check is not a full-file validation. Extraction also checks order of read records.',
        'To proceed with gene extraction: rerun with the extract command if completeness is TRUE.',
    ]
    folder.mkdir(parents=True,exist_ok=True)
    (folder/'LOCAL_PX1_NFS1_STATUS.txt').write_text('\n'.join(report)+'\n')
    with open(folder/'SPARSE_POSITION_CHECK.tsv','w',newline='') as out:
        w=csv.writer(out,delimiter='\t');w.writerow(['byte_probe','next_full_record_byte','chrom','pos'])
        for p,off,k in sampled:w.writerow([p,off,k[2],k[1]])
    (folder/'missing_study_ids.txt').write_text(('\n'.join(missing)+'\n') if missing else '')
    for s in report: print(s)
    return {'meta':meta,'header':header,'samples':samples,'matched':matched,'missing':missing,'size':size,'full':verified_complete,'px1_full':px1_complete,'nfs1_full':nfs1_complete,'sorted':monotone,'last':last,'incomplete':incomplete}

def make_header(meta,header,study_ids):
    # Only chromosome 7 selected; preserve original metadata and normalize body to declared contig.
    out=[]
    found=any(b'##contig=<ID='+CHROM.encode()+b',' in m or b'##contig=<ID='+CHROM.encode()+b'>' in m for m in meta)
    out.extend(meta)
    if not found: out.append(('##contig=<ID='+CHROM+'>\n').encode('ascii'))
    base=header.rstrip(b'\r\n').split(b'\t')[:9]
    out.append(b'\t'.join(base+[s.encode('utf-8') for s in study_ids])+b'\n')
    return out

def genotype_metrics(fields):
    fmt=fields[8].split(':')
    if 'GT' not in fmt: return {'called':0,'alt_carrier':0,'mixed':0,'not_called':len(fields)-9,'haploid':0,'diploid':0}
    idx=fmt.index('GT'); total=len(fields)-9
    called=carrier=mixed=haploid=diploid=0
    for x in fields[9:]:
        gt=x.split(':',idx+1)[idx] if len(x.split(':',idx+1))>idx else '.'
        allele=re.split(r'[/|]',gt)
        if not allele or any(a=='.' or not a.isdigit() for a in allele): continue
        called+=1
        vals=[int(a) for a in allele]
        if any(v>0 for v in vals): carrier+=1
        if len(set(vals))>1: mixed+=1
        if len(vals)==1: haploid+=1
        if len(vals)==2: diploid+=1
    return {'called':called,'alt_carrier':carrier,'mixed':mixed,'not_called':total-called,'haploid':haploid,'diploid':diploid}

def extract(path,folder,roster,appendix,allow_partial=False):
    state=probe(path,folder,roster)
    if not state['sorted']:
        raise RuntimeError('Sparse checks indicate unexpected chromosome ordering; cannot safely use binary search. Do NOT treat absence as gene absence. Use the full HPC sequential extraction instead.')
    if not state['full'] and not allow_partial:
        raise RuntimeError('Partial VCF does not prove both intervals complete. No study VCF created. Use HPC complete parent file or --allow-partial for explicitly INCOMPLETE exploratory data.')
    samples=state['samples']; selected=state['matched']; samples_set=set(selected)
    sample_offsets=[i+9 for i,s in enumerate(samples) if s in samples_set]
    expected_n=len(selected)
    writer_path=folder/'PX1_NFS1_study_samples.vcf.gz'
    catalog_path=folder/'variant_catalog_study_QC.tsv'
    seen={}; variant_counts={'PX1':0,'NFS1':0}; effects={}; ids_seen={'PX1':0,'NFS1':0}
    out_rows=[]
    parent_size=state['size']; processed=0
    with open(path,'rb') as f, gzip.open(writer_path,'wb',compresslevel=5) as out:
        for line in make_header(state['meta'],state['header'],selected):out.write(line)
        for gene,gid,start,end in TARGETS:
            # 20kb upstream lookback captures short indel boundary overlaps.
            offset=sparse_lower_seek(f,parent_size,(7,max(1,start-20000)))
            if offset>0:
                f.seek(offset-1)
                prev=f.read(1)
            else: prev=b'\n'
            f.seek(offset)
            if prev!=b'\n':f.readline()
            previous_key=None
            while True:
                pos=f.tell()
                line=f.readline()
                if not line or not line.endswith(b'\n'):break
                k=key_for_line(line)
                if k is None:continue
                if previous_key is not None and k[:2]<previous_key:
                    raise RuntimeError('Nonmonotone record order near byte %d; cannot certify extraction. Stop and investigate.'%pos)
                previous_key=k[:2]
                chrom_rank_num,coordinate,rawchrom=k
                if (chrom_rank_num,coordinate)<(7,start-20000): continue
                if chrom_rank_num>7 or (chrom_rank_num==7 and coordinate>end): break
                if chrom_rank_num!=7: continue
                cols=line.rstrip(b'\r\n').split(b'\t')
                if len(cols)<10:raise RuntimeError('Invalid record at byte %d'%pos)
                info=cols[7].decode('utf-8','replace')
                info_map=parse_info(info)
                ref=cols[3].decode('ascii','replace')
                rec_end=max(coordinate+len(ref)-1,int(info_map['END']) if 'END' in info_map and info_map['END'].isdigit() else coordinate)
                if coordinate>end or rec_end<start:continue
                fullkey=(rawchrom,coordinate,ref,cols[4].decode('ascii','replace'))
                if fullkey in seen:continue
                seen[fullkey]=True
                # Original INFO AC/AF/AN are untouched and refer to the source callset.
                subset=cols[:9]+[cols[i] for i in sample_offsets]
                subset[0]=CHROM.encode()
                if len(subset)!=9+expected_n: raise RuntimeError('Malformed sample column count at %s:%d'%(rawchrom,coordinate))
                out.write(b'\t'.join(subset)+b'\n')
                variant_counts[gene]+=1
                if gid in info:ids_seen[gene]+=1
                fmtcols=[x.decode('utf-8','replace') for x in subset[8:]]
                metrics=genotype_metrics([None]*8+fmtcols)
                impact=info_map.get('SNPEFF_IMPACT','')
                effect=info_map.get('SNPEFF_EFFECT','')
                effects[(gene,effect)]=effects.get((gene,effect),0)+1
                out_rows.append([gene,CHROM,rawchrom,coordinate,ref,cols[4].decode('ascii','replace'),cols[6].decode('ascii','replace'),info_map.get('SNPEFF_GENE_NAME',''),effect,impact,info_map.get('SNPEFF_AMINO_ACID_CHANGE',''),metrics['called'],metrics['not_called'],metrics['alt_carrier'],metrics['mixed'],metrics['haploid'],metrics['diploid']])
                processed+=1
    with open(catalog_path,'w',newline='') as out:
        w=csv.writer(out,delimiter='\t'); w.writerow(['Target','CHROM_normalized','CHROM_source','POS','REF','ALT','FILTER','SNPEFF_GENE_NAME','SNPEFF_EFFECT','SNPEFF_IMPACT','AA_change','Called_GT_study','Missing_GT_study','ALT_carrier_study','Mixed_GT_study','Haploid_GT_study','Diploid_GT_study']);w.writerows(out_rows)
    recovered={}
    for rec in out_rows:
        for alt in rec[5].split(','):
            recovered[(rec[0],rec[3],rec[4],alt)]=rec
    appendix_n=appendix_hit=retained_n=retained_hit=0
    with open(appendix,newline='') as src,open(folder/'appendix_allele_recovery.tsv','w',newline='') as dst:
        rd=csv.DictReader(src,delimiter='\t')
        wr=csv.writer(dst,delimiter='\t')
        wr.writerow(['Gene','CHROM','POS','REF','ALT','Retained_for_model','Present_parent_excerpt','Effect','Study_called_GT','Study_ALT_carriers'])
        for row in rd:
            gene=row.get('gene',''); pos=int(row.get('position_1based'))
            ref=row.get('ref','');alt=row.get('alt',''); retained=row.get('retained_for_model','no').lower()=='yes'
            value=recovered.get((gene,pos,ref,alt))
            appendix_n+=1; appendix_hit+=value is not None
            retained_n+=retained; retained_hit+=int(value is not None) if retained else 0
            wr.writerow([gene,CHROM,pos,ref,alt,str(retained).lower(),str(value is not None).lower(),value[8] if value else '',value[11] if value else '',value[13] if value else ''])
    lines=[
        '', 'PX1/NFS1 COHORT-SUBSET EXTRACTION RESULTS',
        'Original plain VCF: '+str(path),
        'Result completeness: '+('INTERVALS SPANNED BY DOWNLOADED PREFIX' if state['full'] else 'INCOMPLETE SOURCE, EXPLORATORY ONLY'),
        'Output study sample columns: '+str(expected_n),
        'PX1 records: '+str(variant_counts['PX1']),
        'NFS1 records: '+str(variant_counts['NFS1']),
        'PX1 rows with requested gene ID in INFO: '+str(ids_seen['PX1']),
        'NFS1 rows with requested gene ID in INFO: '+str(ids_seen['NFS1']),
        'Appendix alleles (exact REF/ALT): %d / %d'%(appendix_hit,appendix_n),
        'Appendix retained alleles: %d / %d'%(retained_hit,retained_n),
        'VCF output is ordinary GZIP, not BGZF. Recompress with bgzip on HPC before indexing.',
        'INFO AC, AN, AF, DP, MLEAC and MLEAF remain source-wide and MUST NOT be interpreted as 1969-sample statistics.',
        'ALT-carrier metrics are count of individual genotype calls with at least one ALT allele, not haploid alternate-allele counts.',
        'Absent VCF record is NOT equivalent to zero ALT allele frequency or callable reference genotypes.',
        'Genotype agreement with Martha/Fadel datasets is NOT established by this extraction.',
        'Gene interval records are selected by POS or overlap within a 20kb upstream lookback; extraordinary structural variants spanning >20kb from upstream may be missed.',
    ]
    for (gene,eff),n in sorted(effects.items()): lines.append('EFFECT %s %s = %s'%(gene,eff,n))
    append_report(folder/'LOCAL_PX1_NFS1_STATUS.txt',lines)
    for l in lines:print(l)
    print('OUTPUTS:',writer_path,catalog_path,folder/'appendix_allele_recovery.tsv',sep='\n  ')

def main():
    p=argparse.ArgumentParser(description='Sparse local partial-VCF probe and PX1/NFS1 extraction (plain-text VCF only)')
    p.add_argument('mode',choices=['probe','extract'])
    p.add_argument('vcf',help='Full path to partially downloaded .vcf file, NO compression')
    here=Path(__file__).resolve().parent
    p.add_argument('--roster',default=str(here/'study_samples.txt'))
    p.add_argument('--appendix',default=str(here/'appendix_sites.tsv'))
    p.add_argument('--out',default=None)
    p.add_argument('--allow-partial',action='store_true',help='Allow exploratory incomplete extraction; never call it complete')
    args=p.parse_args()
    path=Path(args.vcf).expanduser()
    if not path.is_file(): p.error('VCF does not exist: '+str(path))
    if args.out: out=Path(args.out).expanduser()
    else: out=path.parent/('PX1_NFS1_local_'+args.mode+'_'+datetime.datetime.now().strftime('%Y%m%d_%H%M%S'))
    if args.mode=='probe':probe(path,out,args.roster)
    else:extract(path,out,args.roster,args.appendix,args.allow_partial)
    print('\nLOCAL RESULT FOLDER:',out)

if __name__=='__main__':
    try:main()
    except Exception as err:
        print('ERROR:',str(err),file=sys.stderr)
        sys.exit(2)
