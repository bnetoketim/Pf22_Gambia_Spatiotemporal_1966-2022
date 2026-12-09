#!/usr/bin/env python3
"""Read-only Stage 15 DP5 genotype export; no scientific inference on HPC."""
import argparse, csv, gzip, json, shutil, subprocess, tarfile
from pathlib import Path
from datetime import datetime, timezone
COHORTS=('all_years','2019_five_regions','2019_2022_matched','contemporary')
def main():
    p=argparse.ArgumentParser(); p.add_argument('--threads',type=int,default=4); p.add_argument('--source',type=Path,default=Path('/mnt/nas2/BEtoketim/plasmodium/Pf22_Stage15_SharedSitePCA_v1/results_DP5')); p.add_argument('--out',type=Path,default=Path('results_export')); a=p.parse_args(); src=a.source.resolve(); out=a.out.resolve()
    status=json.loads((src/'STAGE15_STATUS.json').read_text()); assert status['mode']=='DP5' and status['status']=='COMPLETED_EXPLORATORY' and status['n_computed']==4
    expected={d['cohort']:d for d in status['cohorts']}; assert set(expected)==set(COHORTS)
    for suffix in ('.pgen','.pvar','.psam'): assert (src/('background'+suffix)).is_file()
    out.mkdir(parents=True,exist_ok=False)
    (out/'runtime.txt').write_text(subprocess.check_output(['plink2','--version'],text=True)+subprocess.check_output(['python3','--version'],text=True))
    shutil.copy2(src/'STAGE15_STATUS.json',out/'STAGE15_STATUS.json')
    for cohort in COHORTS:
        c=src/cohort; d=out/cohort; d.mkdir(); e=expected[cohort]
        for f in ('shared_sites.txt','sample_retention.tsv','cohort_status.json','retained.keep'): shutil.copy2(c/f,d/f)
        for f in ('sample_PCs.tsv','prune.prune.in','pca_status.json','variance_explained.tsv'): shutil.copy2(c/'LD02'/f,d/f)
        cmd=['plink2','--pfile',str(src/'background'),'--chr-set','14','--threads',str(a.threads),'--memory','10000','--keep',str(c/'retained.keep'),'--extract',str(c/'shared_sites.txt'),'--export','A','--out',str(d/'shared')]
        print(' '.join(cmd),flush=True); subprocess.run(cmd,check=True)
        raw=d/'shared.raw'; sites=set((d/'shared_sites.txt').read_text().split()); samples=set();
        with raw.open() as f:
            header=f.readline().split(); assert header[:6]==['FID','IID','PAT','MAT','SEX','PHENOTYPE']; markers=[h.rsplit('_',1)[0] for h in header[6:]]; assert len(markers)==len(sites)==e['n_shared_sites'] and set(markers)==sites
            for line in f:
                row=line.split(); assert len(row)==len(header) and row[1] not in samples; samples.add(row[1]); assert set(row[6:])<= {'0','2','NA'}, 'Unexpected mixed or non-hardcall dosage'
        with (d/'sample_PCs.tsv').open() as f: ids={r['sample_id'] for r in csv.DictReader(f,delimiter='\t')}
        assert samples==ids and len(samples)==e['n_retained']
        with raw.open('rb') as f,gzip.open(d/'shared.raw.gz','wb',compresslevel=6) as z: shutil.copyfileobj(f,z)
        raw.unlink(); print(cohort, 'validated',len(samples),'samples',len(markers),'sites',flush=True)
    (out/'STAGE16_EXPORT_STATUS.json').write_text(json.dumps({'status':'COMPLETED_VALIDATED_EXPORT','utc':datetime.now(timezone.utc).isoformat(),'cohorts':list(COHORTS),'source':str(src),'interpretation':'Export only; relatedness and differentiation not yet computed.'},indent=2))
    archive=out/'Pf22_Stage16_DP5_genotype_export.tar.gz'
    with tarfile.open(archive,'w:gz') as t:
        for f in sorted(out.iterdir()):
            if f!=archive: t.add(f,arcname=f.name)
    print('COMPLETE',archive,flush=True)
if __name__=='__main__': main()
