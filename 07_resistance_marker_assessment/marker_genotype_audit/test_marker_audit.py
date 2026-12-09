#!/usr/bin/env python3
"""Test on actual target K13 records; no source-HPC results are fabricated."""
import csv,gzip,io,sys,tempfile,zipfile
from pathlib import Path
from audit_markers import run,read_tsv
root=Path(__file__).resolve().parents[1];target_zip=Path(sys.argv[1])
with tempfile.TemporaryDirectory() as td:
    out=Path(td);test=out/'fixture.vcf.gz'
    with zipfile.ZipFile(target_zip) as z,gzip.GzipFile(fileobj=z.open('Pf22_results_v2/Pf22_TARGETS_1969.vcf.gz')) as g,io.TextIOWrapper(g) as f,gzip.open(test,'wt') as o:
        for line in f:
            if line.startswith('#'):o.write(line);continue
            p=line.split('\t',8)
            if (p[0],p[1],p[3],p[4]) in [('Pf3D7_13_v3','1726244','C','G'),('Pf3D7_13_v3','1726432','T','G')]:o.write(line)
    run(test,out,root/'inputs');aud=read_tsv(out/'exact_marker_representation.tsv');assert sum(r['status']=='exact_record_present' for r in aud)==2
    rows=read_tsv(out/'exact_marker_counts.tsv');expected={(r['amino_acid_change'],r['contrast']):r for r in read_tsv(root/'results/K13_era_all_sites.tsv') if r['amino_acid_change'] in ('E252Q','K189T')}
    for mut in ('E252Q','K189T'):
        for gp,era,side in [('historical_through_2008','legacy_era','earlier'),('ACT_era','legacy_era','later'),('strict_pre_ACT','strict_era','earlier'),('western_strict_pre','western_strict','earlier'),('western_ACT','western_strict','later')]:
            r=next(r for r in rows if r['marker']==mut and r['depth']=='5' and r['outcome']=='pure' and r['subset']=='full_study' and r['group']==gp);t=expected[(mut,era)];assert (int(r['k']),int(r['n_effective']))==(int(t['k_'+side]),int(t['n_'+side])),(r,t)
    assert all(r['marker'] in ('E252Q','K189T') for r in rows);print('PASS: actual K13 fixture, 10 prevalence-count pairs agree with Stage18; 11 unrepresented comparator alleles do not acquire false zero counts.')
