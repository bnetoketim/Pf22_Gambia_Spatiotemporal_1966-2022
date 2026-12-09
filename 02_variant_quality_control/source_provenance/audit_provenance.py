#!/usr/bin/env python3
import argparse,csv,gzip,hashlib,collections,datetime,re
from pathlib import Path
try:
    import openpyxl
except ImportError:
    openpyxl=None

def out_tsv(path,header,rows):
    with open(path,'w',newline='') as f:
        w=csv.writer(f,delimiter='\t'); w.writerow(header);w.writerows(rows)
def s(v): return '' if v is None else str(v).strip()
def main():
    a=argparse.ArgumentParser()
    a.add_argument('--root',default='.')
    a.add_argument('--metadata',default='metadata.xlsx')
    a.add_argument('--out',default='Pf22_Stage10_Provenance_Audit_v1/results')
    args=a.parse_args()
    base=Path(args.root).expanduser().resolve()
    out=(base/args.out);out.mkdir(parents=True,exist_ok=True)
    vcf=base/'Pf22_results_v2/Pf22_TARGETS_1969.vcf.gz'
    meta=base/args.metadata
    if not vcf.is_file(): raise SystemExit(f'Missing VCF: {vcf}')
    headers=[];samples=[];format_defs=[];info_defs=[];contigs=[]
    with gzip.open(vcf,'rt') as f:
        for line in f:
            if line.startswith('##'):
                headers.append(line.rstrip('\n'))
                if line.startswith('##FORMAT='):format_defs.append(line.rstrip('\n'))
                if line.startswith('##INFO='):info_defs.append(line.rstrip('\n'))
                if line.startswith('##contig='):contigs.append(line.rstrip('\n'))
            elif line.startswith('#CHROM'):
                samples=line.rstrip('\n').split('\t')[9:];break
            else: raise SystemExit('Unexpected VCF header')
    with open(out/'01_VCF_header_provenance.txt','w') as f:
        f.write('\n'.join(headers)+'\n')
    with open(out/'02_VCF_FORMAT_fields.txt','w') as f:f.write('\n'.join(format_defs)+'\n')
    with open(out/'03_VCF_contigs.txt','w') as f:f.write('\n'.join(contigs)+'\n')
    summary=[f'Generated UTC: {datetime.datetime.now(datetime.timezone.utc).isoformat()}',
             f'VCF: {vcf}',f'VCF samples: {len(samples)}',
             f'VCF size bytes: {vcf.stat().st_size}',
             f'Metadata: {meta}',f'Metadata exists: {meta.exists()}']
    if meta.exists():
        if not openpyxl: raise SystemExit('Metadata exists but openpyxl is missing. Run: python3 -m pip install --user openpyxl')
        wb=openpyxl.load_workbook(meta,read_only=True,data_only=True)
        summary.append('Metadata sheets: '+', '.join(wb.sheetnames))
        for sheet in wb:
            it=sheet.iter_rows(values_only=True)
            hdr=[s(x) for x in next(it)]
            out_tsv(out/f'04_metadata_columns_{re.sub("[^A-Za-z0-9_-]","_",sheet.title)}.tsv',
                    ['column','nonmissing','distinct_nonmissing','example_values'],
                    [(name,0,0,'') for name in hdr]) # replaced below
            counts=[collections.Counter() for _ in hdr]
            n=0
            for row in it:
                n+=1
                for i in range(len(hdr)):
                    val=s(row[i]) if i<len(row) else ''
                    if val:counts[i][val]+=1
            rows=[]
            for i,name in enumerate(hdr):
                c=counts[i]; examples=' | '.join(k[:45] for k,_ in c.most_common(4))
                rows.append((name,sum(c.values()),len(c),examples))
            out_tsv(out/f'04_metadata_columns_{re.sub("[^A-Za-z0-9_-]","_",sheet.title)}.tsv',
                    ['column','nonmissing','distinct_nonmissing','example_values'],rows)
            summary.append(f'Sheet {sheet.title}: {n} data rows, {len(hdr)} columns')
            idcols=[i for i,h in enumerate(hdr) if h.lower() in ('sample','sample_id','sampleid')]
            if idcols:
                idx=idcols[0]; ids=set(counts[idx])
                summary.append(f'  VCF IDs matched in {hdr[idx]}: {len(ids.intersection(samples))}/{len(samples)}')
            else:summary.append('  No exact known sample-ID header; review metadata columns')
            # Preserve metadata values only as frequency counts, never inferred batches.
            for i,name in enumerate(hdr):
                if re.search(r'year|region|batch|platform|sequenc|library|center|centre|coverage|pipeline|call|study|source|run|date',name,re.I):
                    c=counts[i]
                    if len(c)<=100:
                        out_tsv(out/f'05_distribution_{re.sub("[^A-Za-z0-9_-]","_",sheet.title)}_{i+1}.tsv',
                                [name,'n'],sorted(c.items(),key=lambda x:x[0]))
                    summary.append(f'  Candidate provenance field {name}: {len(c)} distinct values')
    else:
        summary.append('Metadata not available; no metadata/provenance conclusion possible.')
    summary += ['',
        'INTERPRETATION: VCF header provenance is not proof of sequencing platform or per-sample batch.',
        'A field name or absence of a field is not proof of missingness mechanism.',
        'Do not alter source VCF or freeze inferential filters based on this inventory.',
        'Next: obtain original sample-level sequencing/calling batch records and source callset documentation.']
    (out/'STAGE10_PROVENANCE_AUDIT_REPORT.txt').write_text('\n'.join(summary)+'\n')
    print('\n'.join(summary))
if __name__=='__main__':main()
