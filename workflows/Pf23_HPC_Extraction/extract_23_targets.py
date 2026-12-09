#!/usr/bin/env python3
"""Stream a large plain-text P. falciparum VCF once into a study-subset 23-target VCF.

No third-party Python packages. Requires bgzip + tabix OR bcftools for final BGZF/index.
Reads the parent VCF without modifying it. Handles numeric chromosome labels.
"""
import argparse
import collections
import csv
import datetime
import hashlib
import gzip
import os
from pathlib import Path
import re
import shutil
import statistics
import subprocess
import sys

RE_NUM = re.compile(r'^(?:chr)?0*([1-9]|1[0-4])$', re.IGNORECASE)
RE_REF = re.compile(r'^Pf3D7_0?([1-9]|1[0-4])_v3$', re.IGNORECASE)
RE_END = re.compile(rb'(?:^|;)END=(\d+)(?:;|$)')
SOURCE_WIDE_INFO = {b'AC', b'AN', b'AF', b'DP', b'MLEAC', b'MLEAF'}
MITO = 'Pf_M76611'


def canonical_chrom(raw):
    c = raw.strip()
    m = RE_NUM.fullmatch(c) or RE_REF.fullmatch(c)
    if m:
        return f'Pf3D7_{int(m.group(1)):02d}_v3'
    if c.lower() in ('pf_m76611', 'pf3d7_mit_v3', 'mit', 'm76611', 'chrmit'):
        return MITO
    if c.upper() == 'PF3D7_API_V3' or c.upper() == 'API':
        return 'Pf3D7_API_v3'
    return c


def chrom_rank(chrom):
    c = canonical_chrom(chrom)
    m = RE_REF.fullmatch(c)
    if m:
        return int(m.group(1))
    if c == 'Pf3D7_API_v3':
        return 15
    if c == MITO:
        return 16
    return None


def sha256_small(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for piece in iter(lambda: f.read(1 << 20), b''):
            h.update(piece)
    return h.hexdigest()


def load_targets(path):
    genes = []
    with open(path, encoding='utf-8-sig', newline='') as f:
        reader = csv.DictReader(f, delimiter='\t')
        expected = {'gene_id', 'symbol', 'chrom', 'start', 'end', 'strand'}
        if not expected.issubset(reader.fieldnames or []):
            raise ValueError('Target TSV must have columns: ' + ', '.join(sorted(expected)))
        for row in reader:
            if not row.get('gene_id'):
                continue
            gene = dict(row)
            gene['start'] = int(row['start'])
            gene['end'] = int(row['end'])
            gene['chrom'] = canonical_chrom(row['chrom'])
            if gene['start'] < 1 or gene['start'] > gene['end']:
                raise ValueError('Invalid target interval: ' + str(row))
            genes.append(gene)
    ids = [g['gene_id'] for g in genes]
    if len(genes) != 23 or len(set(ids)) != 23:
        raise ValueError('Expected exactly 23 UNIQUE target gene IDs; found ' + str(len(genes)))
    if sum(g['chrom'] == MITO for g in genes) != 1 or 'PF3D7_MIT02300' not in ids:
        raise ValueError('Expected exactly one mitochondrial gene: PF3D7_MIT02300')
    by_chrom = collections.defaultdict(list)
    for gene in genes:
        by_chrom[gene['chrom']].append(gene)
    return genes, by_chrom


def read_appendix(path):
    if not path:
        return []
    rows = []
    with open(path, encoding='utf-8-sig', newline='') as f:
        reader = csv.DictReader(f, delimiter='\t')
        expected = {'gene', 'chrom', 'position_1based', 'ref', 'alt', 'retained_for_model'}
        if not expected.issubset(reader.fieldnames or []):
            raise ValueError('Appendix table missing expected columns')
        for row in reader:
            if not row.get('position_1based'):
                continue
            row['_key'] = (canonical_chrom(row['chrom']), int(row['position_1based']),
                           row['ref'].encode(), row['alt'].encode())
            rows.append(row)
    return rows


def load_roster(path):
    ids = [x.strip() for x in Path(path).read_text(encoding='utf-8-sig').splitlines() if x.strip()]
    if len(ids) != len(set(ids)):
        raise ValueError('Duplicate IDs in study roster')
    if len(ids) != 1969:
        raise ValueError(f'Expected 1,969 study IDs, found {len(ids)}. Check sample manifest.')
    return ids


def header_and_samples(handle):
    meta = []
    while True:
        raw = handle.readline()
        if not raw:
            raise ValueError('No VCF #CHROM line found')
        if raw.startswith(b'##'):
            meta.append(raw)
        elif raw.startswith(b'#CHROM\t'):
            fields = raw.rstrip(b'\r\n').split(b'\t')
            if fields[:9] != [b'#CHROM', b'POS', b'ID', b'REF', b'ALT', b'QUAL', b'FILTER', b'INFO', b'FORMAT']:
                raise ValueError('Unexpected VCF column header')
            samples = [s.decode('utf-8') for s in fields[9:]]
            if len(samples) != len(set(samples)):
                raise ValueError('Source contains duplicate sample IDs')
            return meta, samples
        else:
            raise ValueError('Unexpected line before VCF #CHROM header: ' + repr(raw[:60]))


def gt_tally(sample_fields, format_field):
    fmt = format_field.split(b':')
    if b'GT' not in fmt:
        return (0, len(sample_fields), 0, 0, 0)
    gi = fmt.index(b'GT')
    called = missing = ref_only = carriers = mixed = 0
    for sample in sample_fields:
        pieces = sample.split(b':', gi + 1)
        value = pieces[gi] if len(pieces) > gi else b'.'
        alleles = re.split(rb'[\/|]', value)
        if not alleles or any(x in (b'', b'.') or not x.isdigit() for x in alleles):
            missing += 1
            continue
        called += 1
        is_alt = any(int(x) != 0 for x in alleles)
        if is_alt:
            carriers += 1
        else:
            ref_only += 1
        if len(set(alleles)) > 1:
            mixed += 1
    return called, missing, ref_only, carriers, mixed


def cleaned_info(info):
    if info == b'.':
        return info
    fields = [p for p in info.split(b';') if p.split(b'=', 1)[0] not in SOURCE_WIDE_INFO]
    return b';'.join(fields) if fields else b'.'


def overlap(chrom, pos, ref, info, genes_by_chrom):
    genes = genes_by_chrom.get(chrom, ())
    if not genes:
        return []
    max_end = max(g['end'] for g in genes)
    if pos > max_end:
        return []
    record_end = pos + max(1, len(ref)) - 1
    m = RE_END.search(info)
    if m:
        record_end = max(record_end, int(m.group(1)))
    return [g for g in genes if pos <= g['end'] and record_end >= g['start']]


def write_tsv(path, header, rows):
    with open(path, 'w', encoding='utf-8', newline='') as f:
        w = csv.writer(f, delimiter='\t')
        w.writerow(header)
        w.writerows(rows)


def run_command(cmd, stdout=None):
    print('Executing:', ' '.join(map(str, cmd)), flush=True)
    subprocess.run(cmd, check=True, stdout=stdout)


def require_tools(allow_gzip_fallback=False):
    use_htslib = shutil.which('bgzip') and shutil.which('tabix')
    use_bcftools = shutil.which('bcftools')
    if not (use_htslib or use_bcftools):
        if allow_gzip_fallback:
            print('WARNING: bgzip/tabix and bcftools unavailable; using ordinary gzip fallback WITHOUT index.', flush=True)
            return 'gzip-unindexed'
        raise RuntimeError('To produce an indexed VCF, load bgzip + tabix or bcftools BEFORE the extraction.\n'
                           'Alternatively provide --allow-gzip-fallback to create a non-indexed gzip VCF.')
    return 'bgzip' if use_htslib else 'bcftools'


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--vcf', required=True, help='COMPLETE, uncompressed, plain parent VCF on HPC')
    ap.add_argument('--targets', required=True, help='23_target_intervals.tsv in the package')
    ap.add_argument('--samples', required=True, help='study_samples_1969.txt in the package')
    ap.add_argument('--outdir', required=True, help='New results folder (never overwrite existing VCF)')
    ap.add_argument('--appendix', help='Optional previous 120 PX1/NFS1 allele list for independent presence audit')
    ap.add_argument('--mode', choices=['preflight', 'extract'], default='extract')
    ap.add_argument('--test-plain-output', action='store_true', help='TESTING ONLY: write uncompressed VCF; skip bgzip and index')
    ap.add_argument('--allow-gzip-fallback', action='store_true', help='If indexing software is absent, write ordinary gzip .vcf.gz without .tbi index')
    args = ap.parse_args()

    vcf = Path(args.vcf).expanduser().resolve()
    targets = Path(args.targets).expanduser().resolve()
    roster_path = Path(args.samples).expanduser().resolve()
    outdir = Path(args.outdir).expanduser().resolve()
    genes, by_chrom = load_targets(targets)
    roster = load_roster(roster_path)
    appendix = read_appendix(args.appendix)
    if not vcf.is_file():
        raise FileNotFoundError('Parent VCF not found: ' + str(vcf))
    with vcf.open('rb') as f:
        prefix = f.read(24)
        if prefix.startswith(b'\x1f\x8b'):
            raise RuntimeError('Source is gzip/BGZF, but this pipeline expects the uncompressed parent VCF.')
        if not prefix.startswith(b'##fileformat=VCF'):
            raise RuntimeError('Not a plain text VCF (missing ##fileformat=VCF header).')
        f.seek(0)
        meta, samples = header_and_samples(f)
        orig_index = {name: ix for ix, name in enumerate(samples)}
        missing = [sid for sid in roster if sid not in orig_index]
        if missing:
            raise RuntimeError('Study sample IDs missing from parent: ' + ','.join(missing[:20]))
        sample_indices = [9 + orig_index[sid] for sid in roster]
        print(f'MODE={args.mode}; parent samples={len(samples)}; study roster={len(roster)}; targets={len(genes)}', flush=True)
        print(f'Parent VCF: {vcf} ({vcf.stat().st_size:,} bytes)', flush=True)
        hdr_chroms = [m.decode('utf-8', errors='replace').split('ID=', 1)[1].split(',', 1)[0].split('>', 1)[0]
                      for m in meta if m.startswith(b'##contig=<') and b'ID=' in m]
        print('Declared reference contigs:', ', '.join(hdr_chroms), flush=True)
        if args.mode == 'preflight':
            print('PREFLIGHT PASSED. Source header and all 1,969 sample IDs validated. No full scan performed.')
            return
        if not args.test_plain_output:
            backend = require_tools(allow_gzip_fallback=args.allow_gzip_fallback)
        else:
            backend = 'none (test only)'
        outdir.mkdir(parents=True, exist_ok=True)
        plain = outdir / 'Pf23_TARGETS_1969.vcf'
        bgzf = outdir / 'Pf23_TARGETS_1969.vcf.gz'
        if plain.exists() or bgzf.exists():
            raise FileExistsError(f'Output exists; use a NEW --outdir to avoid overwriting results: {outdir}')
        print('Compression backend:', backend, flush=True)
        discovered_contigs = set(hdr_chroms)
        # The output uses Pf_M76611 for the mitochondrial contig. Include declaration if necessary.
        extra_contig = b'##contig=<ID=Pf_M76611,length=5967>\n' if MITO not in discovered_contigs else None
        counts = collections.Counter()
        ann_counts = collections.Counter()
        observed_source_contigs = collections.Counter()
        chrom_raw_names = collections.defaultdict(set)
        raw_contig_maxpos = {}
        call_rates = collections.defaultdict(list)
        saw_mito_annotation = 0
        rows_scanned = 0
        extracted = 0
        prev_rank = -1
        prev_pos = -1
        duplicate_sites = 0
        seen_sites = set()
        seen_alleles = set()
        last_chrom = ''
        last_pos = 0
        catalog_path = outdir / 'Pf23_variant_catalog_study_QC.tsv'
        with plain.open('wb', buffering=4 * 1024 * 1024) as fout, \
             catalog_path.open('w', encoding='utf-8', newline='') as audit:
            cw = csv.writer(audit, delimiter='\t')
            cw.writerow(['chrom', 'pos', 'ref', 'alt', 'filter', 'target_gene_ids', 'target_symbols',
                         'INFO_SNPEFF_EFFECT', 'INFO_SNPEFF_GENE_NAME', 'n_called_GT', 'n_missing_GT',
                         'n_ref_only_GT', 'n_nonref_carrier_GT', 'n_mixed_GT', 'call_rate', 'target_ID_supported_in_INFO'])
            for line in meta:
                fout.write(line if line.endswith(b'\n') else line + b'\n')
            if extra_contig:
                fout.write(extra_contig)
            fout.write(b'##Pf23StudySubset=1969 metadata-matched samples; all target interval variants; source-wide INFO AC,AF,AN,DP,MLEAC,MLEAF removed\n')
            fout.write(b'##Pf23MitoCaveat=Pf3D7_MIT_v3 coordinates mapped provisionally to Pf_M76611; verify CYTB annotation and REF against reference genome\n')
            fout.write(b'\t'.join([b'#CHROM', b'POS', b'ID', b'REF', b'ALT', b'QUAL', b'FILTER', b'INFO', b'FORMAT'] +
                                  [s.encode('utf-8') for s in roster]) + b'\n')
            for raw in f:
                if not raw:
                    continue
                if not raw.endswith(b'\n'):
                    raise RuntimeError('Parent VCF ends with incomplete/non-newline-terminated record. Extraction not certified.')
                if raw.startswith(b'#'):
                    raise RuntimeError('Unexpected header line in VCF body')
                # The maximum split avoids parsing ~4,469 sample columns on off-target rows.
                cells = raw.split(b'\t', 8)
                if len(cells) < 9:
                    raise RuntimeError(f'Malformed VCF row at scanned record {rows_scanned+1}')
                try:
                    original_chrom = cells[0].decode('ascii')
                    chrom = canonical_chrom(original_chrom)
                    pos = int(cells[1])
                except (ValueError, UnicodeError) as exc:
                    raise RuntimeError('Invalid CHROM/POS at record ' + str(rows_scanned+1)) from exc
                rows_scanned += 1
                observed_source_contigs[chrom] += 1
                chrom_raw_names[chrom].add(original_chrom)
                raw_contig_maxpos[chrom] = max(raw_contig_maxpos.get(chrom, 0), pos)
                last_chrom, last_pos = original_chrom, pos
                rank = chrom_rank(chrom)
                if rank is not None:
                    if rank < prev_rank or (rank == prev_rank and pos < prev_pos):
                        raise RuntimeError(f'Source not coordinate-sorted after normalisation: {chrom}:{pos}; previous rank/pos={prev_rank}:{prev_pos}')
                    prev_rank, prev_pos = rank, pos
                matched_genes = overlap(chrom, pos, cells[3], cells[7], by_chrom)
                if not matched_genes:
                    if rows_scanned % 200000 == 0:
                        print(f'Scanned {rows_scanned:,} parent records; recovered {extracted:,} target records; latest {original_chrom}:{pos}', flush=True)
                    continue
                fields = raw.rstrip(b'\r\n').split(b'\t')
                if len(fields) != 9 + len(samples):
                    raise RuntimeError(f'Unexpected sample-column count at {chrom}:{pos}; found {len(fields)-9}; expected {len(samples)}')
                key = (chrom, pos, fields[3], fields[4])
                if key in seen_sites:
                    duplicate_sites += 1
                seen_sites.add(key)
                for one_alt in fields[4].split(b','):
                    seen_alleles.add((chrom, pos, fields[3], one_alt))
                new_info = cleaned_info(fields[7])
                fmt = fields[8]
                study_gt = [fields[ix] for ix in sample_indices]
                called, missed, refonly, carriers, mixed = gt_tally(study_gt, fmt)
                if called + missed != 1969:
                    raise AssertionError('GT tally does not sum to 1969')
                fout.write(b'\t'.join([chrom.encode('ascii')] + fields[1:7] + [new_info, fmt] + study_gt) + b'\n')
                ann_text = fields[7].decode('utf-8', errors='replace')
                info = {}
                for token in ann_text.split(';'):
                    k, _, v = token.partition('=')
                    if k in ('SNPEFF_EFFECT', 'SNPEFF_GENE_NAME', 'SNPEFF_TRANSCRIPT_ID', 'ANN'):
                        info[k] = v
                matched_ids = [g['gene_id'] for g in matched_genes]
                supported_ids = [g['gene_id'] for g in matched_genes if g['gene_id'] in ann_text]
                if chrom == MITO and 'PF3D7_MIT02300' in ann_text:
                    saw_mito_annotation += 1
                effect = info.get('SNPEFF_EFFECT', '')
                cr = round(called/1969, 6)
                cw.writerow([chrom, pos, fields[3].decode(), fields[4].decode(), fields[6].decode(),
                             ','.join(matched_ids), ','.join(g['symbol'] for g in matched_genes),
                             effect, info.get('SNPEFF_GENE_NAME', ''), called, missed, refonly,
                             carriers, mixed, f'{cr:.6f}', ','.join(supported_ids)])
                extracted += 1
                for g in matched_genes:
                    counts[g['gene_id']] += 1
                    if g['gene_id'] in ann_text:
                        ann_counts[g['gene_id']] += 1
                    call_rates[g['gene_id']].append(cr)
        if duplicate_sites:
            raise RuntimeError(f'{duplicate_sites} duplicated CHROM/POS/REF/ALT variant records detected; examine source before indexing')
        gene_rows = []
        for gene in genes:
            gid = gene['gene_id']
            rates = call_rates.get(gid, [])
            gene_rows.append([gid, gene['symbol'], gene['chrom'], gene['start'], gene['end'],
                              gene['strand'], counts[gid], ann_counts[gid],
                              f'{statistics.median(rates):.5f}' if rates else 'NA',
                              'YES' if observed_source_contigs[gene['chrom']] else 'NO'])
        write_tsv(outdir / 'Pf23_gene_coverage.tsv',
                  ['gene_id', 'symbol', 'chrom', 'start', 'end', 'strand', 'interval_variant_records',
                   'records_with_gene_id_in_INFO', 'median_variant_GT_call_rate', 'parent_has_variant_records_on_contig'], gene_rows)
        if appendix:
            appendix_rows = []
            for a in appendix:
                status = ('EXACT_RECORD' if a['_key'] in seen_sites
                          else 'PRESENT_ALT_IN_MULTIALLELIC' if a['_key'] in seen_alleles
                          else 'ABSENT_RECORD')
                appendix_rows.append([a['gene'], a['chrom'], a['position_1based'], a['ref'],
                                      a['alt'], a['retained_for_model'], status])
            write_tsv(outdir / 'Pf23_appendix_allele_presence.tsv',
                      ['gene', 'chrom', 'position_1based', 'ref', 'alt', 'retained_for_model', 'result'], appendix_rows)
        rawrows = []
        for canon in sorted(observed_source_contigs, key=lambda c: (chrom_rank(c) or 99, c)):
            rawrows.append([canon, ','.join(sorted(chrom_raw_names[canon])), observed_source_contigs[canon], raw_contig_maxpos[canon]])
        write_tsv(outdir / 'Pf23_source_contig_audit.tsv',
                  ['normalised_contig', 'original_CHROM_labels', 'source_record_count', 'max_observed_POS'], rawrows)
        all_target_chroms = set(g['chrom'] for g in genes)
        unseen_target_chroms = sorted(all_target_chroms.difference(observed_source_contigs))
        missing_gene_rows = [g['symbol'] for g in genes if not counts[g['gene_id']]]
        report_lines = [
            '23-TARGET SINGLE-CALLSET EXTRACTION / COHORT AUDIT',
            f'Run UTC: {datetime.datetime.now(datetime.timezone.utc).isoformat()}',
            f'Source parent VCF (READ ONLY): {vcf}',
            f'Source bytes: {vcf.stat().st_size}',
            'Source sha256: NOT computed (avoid a second scan of 120 GB)',
            f'Targets file sha256: {sha256_small(targets)}',
            f'Study roster sha256: {sha256_small(roster_path)}',
            f'Source samples: {len(samples)}',
            f'Study roster samples retained: {len(roster)} (all exact matches)',
            f'Source records scanned: {rows_scanned}',
            f'Distinct selected target variant records: {extracted}',
            f'Last source record: {last_chrom}:{last_pos}',
            f'Unseen target contigs in parent body: {",".join(unseen_target_chroms) if unseen_target_chroms else "NONE"}',
            f'Targets with zero overlapping variant records: {",".join(missing_gene_rows) if missing_gene_rows else "NONE"}',
            f'CYTB records with stable ID PF3D7_MIT02300 in INFO: {saw_mito_annotation}',
            'TARGET RECORD COVERAGE FLAG: ' + (
                'MANUAL REVIEW REQUIRED (some target contigs or intervals lack VCF records, or CYTB annotation not confirmed)'
                if unseen_target_chroms or missing_gene_rows or not saw_mito_annotation else
                'ALL 23 TARGET INTERVALS HAVE VCF RECORDS (not a callable-reference or completeness-of-variant-discovery guarantee)'),
            (f'Previously documented Appendix alleles present: {sum(a["_key"] in seen_alleles for a in appendix)} / {len(appendix)}'
             if appendix else 'Appendix allele audit: not supplied'),
            (f'Previously retained Appendix alleles present: {sum(a["_key"] in seen_alleles and a["retained_for_model"].strip().lower()=="yes" for a in appendix)} / {sum(a["retained_for_model"].strip().lower()=="yes" for a in appendix)}'
             if appendix else 'Retained-allele audit: not supplied'),
            'MITOCHONDRIAL CAVEAT: Target list supplied Pf3D7_MIT_v3:3492-4622; parent contig name is usually Pf_M76611.',
            'The two contig names were provisionally treated as aliases, NOT proven sequence-identical by this pipeline.',
            'Verify CYTB annotation and compare REF alleles to the actual HPC parent reference before biological interpretation.',
            'FORMAT GT is preserved exactly. Non-reference carrier is a sample count, NOT a haploid allele count.',
            'Source-wide INFO AC,AN,AF,DP,MLEAC,MLEAF were removed from cohort subset records.',
            'No site absence proves zero allele frequency or universal callable reference genotypes.',
            'This output covers parent VCF records in target intervals; it does not recover variants previously filtered upstream.',
            f'Final data compression method: {backend}',
        ]
        final_path = plain
        if not args.test_plain_output:
            if backend == 'gzip-unindexed':
                with plain.open('rb') as src, gzip.open(bgzf, 'wb', compresslevel=6) as dest:
                    shutil.copyfileobj(src, dest, length=2 * 1024 * 1024)
                report_lines.append('WARNING: Output is ordinary gzip, NOT BGZF; .tbi index NOT created. Recompress with bgzip and index before indexed access.')
            elif backend == 'bgzip':
                with bgzf.open('wb') as dest:
                    run_command(['bgzip', '-c', str(plain)], stdout=dest)
                run_command(['tabix', '-f', '-p', 'vcf', str(bgzf)])
            else:
                run_command(['bcftools', 'view', '-Oz', '-o', str(bgzf), str(plain)])
                run_command(['bcftools', 'index', '-f', '-t', str(bgzf)])
            plain.unlink()
            final_path = bgzf
        report_lines += [f'Output indexed: {"NO (ordinary gzip fallback)" if backend == "gzip-unindexed" else ("YES" if not args.test_plain_output else "NO (test plain output)")}', f'Output VCF: {final_path}', f'Output VCF bytes: {final_path.stat().st_size}',
                         f'Output VCF sha256: {sha256_small(final_path)}']
        report_path = outdir / 'Pf23_EXTRACTION_REPORT.txt'
        report_path.write_text('\n'.join(report_lines) + '\n', encoding='utf-8')
        print('\n'.join(report_lines), flush=True)
        print(f'\nSUCCESS: files are in {outdir}', flush=True)


if __name__ == '__main__':
    try:
        main()
    except Exception as e:
        print('ERROR:', e, file=sys.stderr)
        sys.exit(1)
