#!/usr/bin/env python3
"""Inspect a potentially 120GB full-parent VCF without scanning it or modifying it."""
import argparse,collections,datetime,gzip,hashlib,json,re,os
from pathlib import Path

def fopen(path):return gzip.open(path,'rt') if str(path).endswith('.gz') else open(path,'r')
def main():
    p=argparse.ArgumentParser();p.add_argument('--source',required=True);p.add_argument('--roster',required=True);p.add_argument('--outdir',required=True);p.add_argument('--record-probe',type=int,default=1000);p.add_argument('--minimum-source-bytes',type=int,default=0)
    a=p.parse_args();src=Path(a.source).expanduser().resolve();out=Path(a.outdir);out.mkdir(parents=True,exist_ok=True)
    if not src.exists():raise SystemExit('SOURCE NOT FOUND: '+str(src))
    roster=[x.strip() for x in open(a.roster) if x.strip()];assert len(roster)==1969 and len(roster)==len(set(roster))
    declared=set();header=[];columns=None;examples=collections.Counter();formats=collections.Counter();filters=collections.Counter();n=0
    with fopen(src) as f:
        for line in f:
            if line.startswith('##'):
                header.append(line)
                if line.startswith('##contig='):
                    m=re.search(r'ID=([^,>]+)',line)
                    if m:declared.add(m.group(1))
                continue
            if line.startswith('#CHROM'):
                header.append(line);columns=line.rstrip('\n').split('\t')[9:];break
            raise SystemExit('Invalid VCF preamble')
        if columns is None:raise SystemExit('No #CHROM line')
        for line in f:
            if line.startswith('#'):continue
            x=line.rstrip('\n').split('\t',9)
            if len(x)<9:raise SystemExit('Invalid VCF variant record during probe')
            examples[x[0]]+=1;filters[x[6]]+=1;formats[x[8]]+=1;n+=1
            if n>=a.record_probe:break
    present=set(columns);missing=[v for v in roster if v not in present];doubles=len(columns)-len(present)
    tail_sanity='NOT_CHECKED_COMPRESSED_SOURCE'
    if src.suffix=='.vcf':
        with open(src,'rb') as t:
            size=src.stat().st_size
            t.seek(max(0,size-2*1024*1024));last=t.read()
            trailing_newline=last.endswith(b'\n')
            lines=[x for x in last.splitlines() if x and not x.startswith(b'#')]
            if lines:
                lastline=lines[-1]
                tailcols=lastline.count(b'\t')+1
                expected=len(columns)+9
                tail_sanity={'last_record_column_count':tailcols,'expected_columns':expected,
                    'last_line_newline_present':trailing_newline,
                    'last_record_chrom':lastline.split(b'\t',1)[0].decode('ascii',errors='replace'),
                    'appears_complete_line':tailcols==expected and trailing_newline}
            else:tail_sanity={'appears_complete_line':False}
    minimum_size_ok=src.stat().st_size>=a.minimum_source_bytes
    report=dict(source=str(src),bytes=src.stat().st_size,utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
        source_sample_count=len(columns),duplicate_source_sample_ids=doubles,study_sample_ids_requested=len(roster),
        study_ids_exact_match_count=len(roster)-len(missing),missing_study_ids=missing[:30],
        samples_not_in_study=len(present-set(roster)),n_declared_contigs=len(declared),
        contigs_declared=sorted(declared),probe_records=n,probe_chrom_labels=dict(examples),
        probe_filter=dict(filters),probe_format=dict(formats.most_common(10)),
        header_sha256=hashlib.sha256(''.join(header).encode()).hexdigest(),
        minimum_source_bytes_requirement=a.minimum_source_bytes,minimum_source_size_gate_passed=minimum_size_ok,
        tail_record_sanity=tail_sanity,
        full_vcf_read_for_completion=False,source_last_line_not_verified=True,
        can_advance=(len(missing)==0 and doubles==0 and len(columns)>=1969 and minimum_size_ok and (tail_sanity=='NOT_CHECKED_COMPRESSED_SOURCE' or tail_sanity.get('appears_complete_line',False))))
    (out/'01_HPC_SOURCE_PREFLIGHT.json').write_text(json.dumps(report,indent=2)+'\n')
    (out/'01_HPC_SOURCE_HEADER.txt').write_text(''.join(header))
    print(json.dumps(report,indent=2))
    if not report['can_advance']:raise SystemExit('STOP: source preflight gate failed; inspect report; possible incomplete download')
if __name__=='__main__':main()
