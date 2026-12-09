#!/usr/bin/env python3
"""Pf22 Stage 1: audit a 1,969-sample VCF without loading a genotype matrix.
Requires Python 3 standard library only. Original files are never modified.
"""
import argparse
import csv
import gzip
import hashlib
import os
import re
from array import array
from collections import Counter, defaultdict
from pathlib import Path


def read_table(path):
    with open(path, encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def write_tsv(path, fields, rows):
    with open(path, 'w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter='\t', extrasaction='ignore')
        w.writeheader()
        for row in rows:
            w.writerow(row)


def classified_gt(sample_field):
    """Strict full-call classification; any missing allele is missing."""
    gt = sample_field.split(':', 1)[0]
    if not gt or gt == '.':
        return 0  # missing
    v = re.split(r'[/|]', gt)
    if any(a in ('', '.') or not a.isdigit() for a in v):
        return 0
    ns = [int(a) for a in v]
    if all(a == 0 for a in ns):
        return 1  # reference-only
    if all(a > 0 for a in ns):
        return 2  # alternate-only, not necessarily haploid dosage
    return 3  # mixed ref/alternate (0/1 etc.)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--vcf', required=True)
    ap.add_argument('--roster', required=True)
    ap.add_argument('--catalog', required=True)
    ap.add_argument('--targets', required=True)
    ap.add_argument('--outdir', required=True)
    a = ap.parse_args()
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    with open(a.roster, encoding='utf-8-sig') as f:
        expected = [x.strip() for x in f if x.strip()]
    if len(expected) != 1969 or len(set(expected)) != 1969:
        raise SystemExit(f'ERROR: roster has {len(expected)} sample IDs and {len(set(expected))} unique; expected 1969 unique')
    catalog = read_table(a.catalog)
    if len(catalog) != 8011:
        raise SystemExit(f'ERROR: catalogue contains {len(catalog)} variants, expected 8011')
    c_by_key = {}
    for r in catalog:
        key = (r['chrom'], r['pos'], r['ref'], r['alt'])
        if key in c_by_key:
            raise SystemExit(f'ERROR: duplicated site in catalogue: {key}')
        c_by_key[key] = r
    genes = read_table(a.targets)
    if len(genes) != 22 or len(set(g['gene_id'] for g in genes)) != 22:
        raise SystemExit(f'ERROR: expected 22 unique genes, got {len(genes)}')
    gene_symbols = {g['gene_id']:g['symbol'] for g in genes}
    fields = ['sample_id','n_variants_total','n_called','n_missing','n_reference_only','n_alternate_only','n_mixed','n_nonref_carrier','call_rate','mixed_fraction_of_called']
    sample_arrays = {key:array('I', [0])*len(expected) for key in ('missing','ref','alt','mixed')}
    gene_arrays = {g:{k:array('I', [0])*len(expected) for k in ('called','mixed')} for g in gene_symbols}
    gene_totals = Counter()
    rows_site = []
    mismatches = []
    seen = set()
    effect_count = Counter()
    unmatched_cat = []
    n_sites = 0
    n_genes_supported = 0
    prev_chrpos = None
    genome_order = {f'Pf3D7_{i:02d}_v3':i for i in range(1,15)}
    op = gzip.open if str(a.vcf).endswith('.gz') else open
    with op(a.vcf, 'rt', encoding='utf-8', errors='replace', newline='') as f:
        for line in f:
            if line.startswith('##'):
                continue
            if line.startswith('#CHROM'):
                header = line.rstrip('\r\n').split('\t')
                observed = header[9:]
                if observed != expected:
                    missing = set(expected)-set(observed)
                    additional = set(observed)-set(expected)
                    raise SystemExit(f'ERROR: VCF sample headers differ from roster. Missing={len(missing)} extra={len(additional)} same_order={observed==expected}')
                break
        else:
            raise SystemExit('ERROR: no VCF #CHROM header found')
        if len(header) != 1978:
            raise SystemExit(f'ERROR: header has {len(header)} columns; expected 1978')
        for line in f:
            if not line or line.startswith('#'):
                continue
            fs = line.rstrip('\r\n').split('\t')
            if len(fs) != len(header):
                raise SystemExit(f'ERROR: site row {n_sites+1} has {len(fs)} columns; expected {len(header)}')
            chrom, pos, variant_id, ref, alt, qual, filt, info = fs[:8]
            key = chrom, pos, ref, alt
            if key in seen:
                raise SystemExit(f'ERROR: duplicate VCF variant {key}')
            seen.add(key)
            try:
                this_rank = (genome_order[chrom], int(pos))
            except KeyError:
                raise SystemExit(f'ERROR: unexpected chrom {chrom}')
            if prev_chrpos is not None and this_rank < prev_chrpos:
                raise SystemExit(f'ERROR: VCF out of chrom/pos order at {key}')
            prev_chrpos = this_rank
            if key not in c_by_key:
                unmatched_cat.append(key)
                raise SystemExit(f'ERROR: VCF site not in provided catalogue: {key}')
            if filt != 'PASS':
                raise SystemExit(f'ERROR: non-PASS variant {key}: {filt}')
            c = c_by_key[key]
            n_sites += 1
            effect_count[c.get('INFO_SNPEFF_EFFECT','')] += 1
            gset = set(c.get('target_ID_supported_in_INFO','').split(';')) & set(gene_symbols)
            if gset: n_genes_supported += 1
            for g in gset:
                gene_totals[g] += 1
            cnt = [0,0,0,0]
            for idx, val in enumerate(fs[9:]):
                cls = classified_gt(val)
                cnt[cls] += 1
                if cls == 0: sample_arrays['missing'][idx] += 1
                elif cls == 1: sample_arrays['ref'][idx] += 1
                elif cls == 2: sample_arrays['alt'][idx] += 1
                else: sample_arrays['mixed'][idx] += 1
                if cls:
                    for g in gset: gene_arrays[g]['called'][idx] += 1
                if cls == 3:
                    for g in gset: gene_arrays[g]['mixed'][idx] += 1
            nmissing,nref,nalt,nmixed = cnt
            ncalled = nref+nalt+nmixed
            for measure, actual in (('n_called_GT', ncalled),('n_missing_GT',nmissing),('n_ref_only_GT',nref),('n_nonref_carrier_GT',nalt+nmixed),('n_mixed_GT',nmixed)):
                if int(c[measure]) != actual:
                    mismatches.append((key,measure,int(c[measure]),actual))
            rows_site.append({'chrom':chrom,'pos':pos,'ref':ref,'alt':alt,'effect':c['INFO_SNPEFF_EFFECT'],
                'target_gene_ids':c['target_gene_ids'],'target_ID_supported_in_INFO':c['target_ID_supported_in_INFO'],
                'n_called':ncalled,'n_missing':nmissing,'n_reference_only':nref,'n_alternate_only':nalt,
                'n_mixed':nmixed,'n_alt_carrier':nalt+nmixed,'call_rate':f'{ncalled/len(expected):.6f}'})
    if n_sites != 8011 or seen != set(c_by_key):
        raise SystemExit(f'ERROR: {n_sites} variants in VCF vs 8011 expected; missing from VCF={len(set(c_by_key)-seen)}')
    write_tsv(out/'variant_qc_verified.tsv', ['chrom','pos','ref','alt','effect','target_gene_ids','target_ID_supported_in_INFO','n_called','n_missing','n_reference_only','n_alternate_only','n_mixed','n_alt_carrier','call_rate'], rows_site)
    sample_rows = []
    for i,s in enumerate(expected):
        nm = sample_arrays['missing'][i]; nr = sample_arrays['ref'][i]; na=sample_arrays['alt'][i]; nx=sample_arrays['mixed'][i]
        called=nr+na+nx
        sample_rows.append({'sample_id':s,'n_variants_total':n_sites,'n_called':called,'n_missing':nm,
            'n_reference_only':nr,'n_alternate_only':na,'n_mixed':nx,'n_nonref_carrier':na+nx,
            'call_rate':f'{called/n_sites:.6f}', 'mixed_fraction_of_called':f'{nx/called:.6f}' if called else ''})
    write_tsv(out/'sample_qc_1969.tsv',fields,sample_rows)
    per_gene=[]
    for g in genes:
        gene=g['gene_id']; total=gene_totals[gene]
        for i,s in enumerate(expected):
            called=gene_arrays[gene]['called'][i]; mixed=gene_arrays[gene]['mixed'][i]
            per_gene.append({'sample_id':s,'gene_id':gene,'symbol':g['symbol'], 'n_gene_annotated_sites':total,
                'n_called':called,'n_missing':total-called,'n_mixed':mixed,
                'call_rate':f'{called/total:.6f}' if total else ''})
    write_tsv(out/'gene_sample_qc_annotated_sites.tsv', ['sample_id','gene_id','symbol','n_gene_annotated_sites','n_called','n_missing','n_mixed','call_rate'], per_gene)
    sensitivity=[]
    for minimum_rate in (0.5,0.8,0.9,0.95,0.99):
        for minimum_carrier in (1,5,10):
            selected=[r for r in rows_site if float(r['call_rate'])>=minimum_rate and r['n_alt_carrier']>=minimum_carrier]
            selected_genic=[r for r in selected if r['target_ID_supported_in_INFO']]
            sensitivity.append({'min_call_rate':minimum_rate,'min_alt_carriers':minimum_carrier,
                'n_interval_records':len(selected),'n_gene_ID_supported_records':len(selected_genic)})
    write_tsv(out/'exploratory_filter_sensitivity.tsv',['min_call_rate','min_alt_carriers','n_interval_records','n_gene_ID_supported_records'],sensitivity)
    errfields=['chrom','pos','ref','alt','metric','catalog_value','recomputed_value']
    write_tsv(out/'catalog_discrepancies.tsv', errfields, ({'chrom':k[0],'pos':k[1],'ref':k[2],'alt':k[3],'metric':m,'catalog_value':v,'recomputed_value':z} for k,m,v,z in mismatches))
    report=["PF22 STAGE 1 - INDEPENDENT VCF GENOTYPE QC",f'VCF: {a.vcf}',f'VCF file bytes: {os.path.getsize(a.vcf)}',
        f'VCF sample columns: {len(expected)}; exact sample roster order: YES',f'Variant records: {n_sites}',
        f'Gene-ID supported records: {n_genes_supported}',f'Catalogue discrepancies: {len(mismatches)}',
        f'Sites with >=1 ALT carrier: {sum(r["n_alt_carrier"]>=1 for r in rows_site)}',
        f'Sites with >=5 ALT carriers: {sum(r["n_alt_carrier"]>=5 for r in rows_site)}',
        f'Sites >=95% called: {sum(float(r["call_rate"])>=.95 for r in rows_site)}',
        'This is QC before per-genotype DP/GQ decisions, not final SNP eligibility.',
        'GT=0/1 is MIXED; ALT carriers are sample counts, not haploid allele counts.',
        'No MAF/AF estimates are computed here. Source-wide INFO AC/AF not used.',
        'Only target-gene-ID supported sites enter the gene-specific per-sample QC.',
        'Missing PX1 E1023G is not coded reference.',
    ]
    (out/'VCF_STAGE1_QC_REPORT.txt').write_text('\n'.join(report)+'\n',encoding='utf-8')
    print('\n'.join(report))
    if mismatches:
        raise SystemExit('ERROR: QC catalogue disagreements found; see catalog_discrepancies.tsv')

if __name__ == '__main__':
    main()
