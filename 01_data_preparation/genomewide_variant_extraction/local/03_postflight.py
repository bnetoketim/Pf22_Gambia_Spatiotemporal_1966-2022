#!/usr/bin/env python3
"""Local postflight QC: join full-genome genotype availability to year/region.
Requires a completed HPC 04_sample_GT_missingness_mixedness.tsv. No phasing,
PCA, IBD, source assignment, or genotype harmonization is performed here.
"""
import argparse,csv,collections,math,json,datetime
from pathlib import Path

def load(p):
    with open(p,newline='') as f:return list(csv.DictReader(f,delimiter='\t'))
def save(p,keys,rows):
    p.parent.mkdir(parents=True,exist_ok=True)
    with open(p,'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=keys,delimiter='\t');w.writeheader();w.writerows(rows)
def main():
    p=argparse.ArgumentParser();p.add_argument('--package',required=True);p.add_argument('--qc-table',default=None);p.add_argument('--outdir',default=None)
    args=p.parse_args();base=Path(args.package).expanduser().resolve()
    qcp=Path(args.qc_table) if args.qc_table else base/'results_hpc/04_sample_GT_missingness_mixedness.tsv'
    out=Path(args.outdir) if args.outdir else base/'results_mac_postflight';out.mkdir(parents=True,exist_ok=True)
    if not qcp.exists():raise SystemExit('Copy the HPC QC files to results_hpc before running postflight: '+str(qcp))
    raw=load(qcp);cw=load(base/'inputs/Stage13_public_release_crosswalk.tsv');byid={x['sample_id']:x for x in cw}
    if len(raw)!=1969 or {x['sample_id'] for x in raw}!=set(byid):raise SystemExit('1969 sample QC IDs do not reconcile with study crosswalk')
    per=[];group=collections.defaultdict(list)
    for x in raw:
        m=byid[x['sample_id']];total=int(x['n_sites']);ref=int(x['pure_ref']);alt=int(x['pure_alt']);mix=int(x['mixed']);miss=int(x['missing'])
        if total<1 or ref+alt+mix+miss!=total:raise ValueError(f"Sample QC count mismatch: {x['sample_id']}")
        row={'sample_id':x['sample_id'],'year_exact':m['year_exact'],'region':m['region'],
             'Pf7_matched':m['Pf7_matched'],'Pf8_matched':m['Pf8_matched'],
             'n_retained_snp_sites':total,'pure_gt_call_rate':(ref+alt)/total,
             'inclusive_gt_call_rate':(ref+alt+mix)/total,'mixed_gt_fraction':mix/total,
             'missing_gt_fraction':miss/total,'dp_recorded_fraction':int(x['format_DP_recorded'])/total,
             'gq_recorded_fraction':int(x['format_GQ_recorded'])/total}
        per.append(row);group[(m['year_exact'],m['region'])].append(row)
    keys=list(per[0]);save(out/'06_sample_genomewide_GT_QC_with_metadata.tsv',keys,per)
    agg=[]
    for (year,region),rr in sorted(group.items()):
        v={'year_exact':year,'region':region,'n_samples':len(rr)}
        for k in ['pure_gt_call_rate','inclusive_gt_call_rate','mixed_gt_fraction','missing_gt_fraction','dp_recorded_fraction','gq_recorded_fraction']:
            v['mean_'+k]=sum(r[k] for r in rr)/len(rr)
        agg.append(v)
    save(out/'07_year_region_genomewide_GT_QC.tsv',list(agg[0]),agg)
    yearrows=[]
    for year in sorted({r['year_exact'] for r in per}):
        rr=[r for r in per if r['year_exact']==year]
        yearrows.append({'year_exact':year,'n_samples':len(rr),
            'mean_pure_gt_call_rate':sum(r['pure_gt_call_rate'] for r in rr)/len(rr),
            'mean_mixed_gt_fraction':sum(r['mixed_gt_fraction'] for r in rr)/len(rr),
            'mean_dp_recorded_fraction':sum(r['dp_recorded_fraction'] for r in rr)/len(rr)})
    save(out/'08_year_genomewide_GT_QC.tsv',list(yearrows[0]),yearrows)
    (out/'STAGE14_POSTFLIGHT_NOTE.txt').write_text(
        f'Input QC: {qcp}\nSample rows: {len(per)}\nGroup cells: {len(agg)}\n'
        'Source merged parent callset is not independently batch harmonized.\n'
        'Mixed GT is not a diploid heterozygosity proxy and is not clonality classification.\n'
        'No missing genotype was converted to a reference call.\n')
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'svg.fonttype':'none'})
        fig,ax=plt.subplots(figsize=(11,4.9));xs=[int(x['year_exact']) for x in yearrows]
        ys=[x['mean_pure_gt_call_rate'] for x in yearrows]
        ax.plot(xs,ys,'o-',color='#284a59',lw=1.7,ms=5)
        ax.set(xlabel='Year of collection',ylabel='Mean fraction of biallelic SNPs with pure GT',ylim=(0,1.02))
        ax.set_title('Genome-wide callability diagnostic by collection year',loc='left',fontweight='bold')
        ax.grid(axis='y',alpha=.22)
        for x,y,r in zip(xs,ys,yearrows):
            if r['n_samples']<20:ax.annotate(f"n={r['n_samples']}",(x,y),xytext=(0,9),textcoords='offset points',ha='center',fontsize=7)
        fig.text(.1,.02,'Source-derived SNP panel; genotype batches remain unresolved. Not evidence of ancestry or evolution.',fontsize=8,color='#4d5862')
        fig.tight_layout(rect=[0,.05,1,1])
        for ext in ['png','svg']:fig.savefig(out/f'09_genomewide_GT_callability_by_year.{ext}',dpi=360,bbox_inches='tight')
        plt.close(fig)
    except ImportError:
        print('Matplotlib absent; tabular outputs completed; figure omitted.')
    print(f'Postflight OK: {len(per)} samples, {len(agg)} year-region cells. Results: {out}')
if __name__=='__main__':main()
