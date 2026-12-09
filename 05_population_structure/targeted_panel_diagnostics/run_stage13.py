#!/usr/bin/env python3
"""Stage 13: 22-gene-panel diagnostic PCA, sample-source ID crosswalk and genome-wide inventory.

WARNING: PCA here is a targeted-panel *diagnostic*, never a genome-wide ancestry estimate.
Inputs never modified. Designed for the Pf22 SPATIOTEMPORAL Mac directory.
"""
import argparse, collections, csv, gzip, hashlib, math, re, shutil, subprocess, sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

STAGE=Path(__file__).resolve().parent
DEFAULT_ROOT=Path('/Users/blessednseetoketim/Documents/non_conventional_manuscript/plasmodium/')
PALETTE={'Central River':'#286b65','Upper River':'#bc8b48','Western':'#4d6382','Lower River':'#8b698b','North Bank':'#8a958c'}


def save_tsv(df,path):
    df.to_csv(path,sep='\t',index=False,na_rep='')


def add_report(lines,text=''):
    lines.append(str(text)); print(text,flush=True)


def load_index():
    ix=pd.read_csv(STAGE/'inputs/site_index_stage12.tsv',sep='\t',dtype={'chrom':str,'ref':str,'alt':str})
    assert len(ix)==6320, f'Expected 6320 Stage 12 gene-annotated sites, found {len(ix)}'
    keys=list(zip(ix.chrom,ix.pos.astype(int),ix.ref,ix.alt))
    assert len(keys)==len(set(keys)), 'Duplicate site IDs in source site register'
    return ix,dict(zip(keys,range(len(keys))))


def load_metadata(p):
    m=pd.read_csv(p,sep='\t',dtype=str,keep_default_na=False)
    for col in ('sample_id','year_exact','region'):
        if col not in m:raise ValueError(f'Missing metadata column {col}: {p}')
    assert m.sample_id.is_unique, 'Duplicated study metadata IDs'
    assert len(m)==1969, f'Expected 1969 metadata rows, found {len(m)}'
    return m


def get_vcf_header(path):
    opener=gzip.open if str(path).lower().endswith(('.gz','.bgz','.bgzf')) else open
    with opener(path,'rt') as f:
        for i,line in enumerate(f):
            if line.startswith('#CHROM'):
                return line.rstrip('\r\n').split('\t')[9:]
            if i>50000:raise ValueError(f'VCF header >50000 lines: {path}')
    raise ValueError(f'VCF sample header not found: {path}')


def genotype_value(raw,gt_idx,dp_idx):
    fields=raw.split(':')
    if gt_idx>=len(fields):return -1
    gt=fields[gt_idx]
    if gt in ('0/0','0|0','0'): code=0
    elif gt in ('1/1','1|1','1'):code=1
    elif gt in ('0/1','1/0','0|1','1|0'):code=2
    else:return -1
    if dp_idx>=len(fields):return -1
    dp=fields[dp_idx]
    try:
        if dp=='.' or int(dp)<5:return -1
    except (ValueError,TypeError):return -1
    return code


def extract_target_genotypes(vcf, ixmap, m, nsites):
    all_samples=get_vcf_header(vcf)
    if len(all_samples)!=1969 or set(all_samples)!=set(m.sample_id):
        raise ValueError('VCF sample IDs do not exactly match 1969 Stage1 metadata IDs')
    m=m.set_index('sample_id').loc[all_samples].reset_index()
    keep_mask=((m.year_exact=='2019')|(m.year_exact=='2022'))
    selected=np.flatnonzero(keep_mask.to_numpy())
    ms=m.iloc[selected].reset_index(drop=True)
    genotype=np.full((nsites,len(selected)),-1,dtype=np.int8)
    seen=np.zeros(nsites,dtype=np.int8)
    opener=gzip.open if str(vcf).endswith('.gz') else open
    n_records=0
    with opener(vcf,'rt') as f:
        for line in f:
            if line.startswith('#'):continue
            vals=line.rstrip('\n').split('\t')
            n_records+=1
            key=(vals[0],int(vals[1]),vals[3],vals[4])
            j=ixmap.get(key)
            if j is None:continue
            if seen[j]:raise ValueError(f'Duplicate VCF site for index {key}')
            seen[j]=1
            fmt=vals[8].split(':')
            if 'GT' not in fmt or 'DP' not in fmt: continue
            gi,di=fmt.index('GT'),fmt.index('DP')
            # Pure haploid-compatible GTs are binary; mixed codes are 2, not imputed to ALT.
            gt=[genotype_value(vals[9+k],gi,di) for k in selected]
            genotype[j,:]=gt
    if np.count_nonzero(seen)!=nsites:
        raise ValueError(f'VCF and Stage12 site index disagree: {seen.sum()}/{nsites} present')
    return m,ms,genotype,n_records


def dataset_summary(ix,ms,G,out):
    # All gene-supported sites are retained regardless of downstream PCA eligibility.
    counts=pd.DataFrame({'sample_id':ms.sample_id,'year':ms.year_exact,'region':ms.region,
        'dp5_pure_called':np.count_nonzero((G==0)|(G==1),axis=0),
        'dp5_mixed_called':np.count_nonzero(G==2,axis=0),
        'dp5_missing':np.count_nonzero(G==-1,axis=0)})
    counts['n_gene_supported_sites']=G.shape[0]
    counts['dp5_gt_call_rate']=(counts.dp5_pure_called+counts.dp5_mixed_called)/G.shape[0]
    counts['dp5_pure_call_rate']=counts.dp5_pure_called/G.shape[0]
    save_tsv(counts,out/'01_sample_22gene_DP5_QC_2019_2022.tsv')
    gr=(counts.groupby(['year','region'],sort=True)
      .agg(n_samples=('sample_id','size'),median_DP5_GT_call_rate=('dp5_gt_call_rate','median'),
           mean_DP5_GT_call_rate=('dp5_gt_call_rate','mean'),
           median_DP5_pure_call_rate=('dp5_pure_call_rate','median'),
           mean_DP5_mixed_count=('dp5_mixed_called','mean')).reset_index())
    save_tsv(gr,out/'02_year_region_22gene_panel_DP5_QC.tsv')
    geneidx=ix.groupby(['gene_id','gene_symbol'],sort=False).indices
    rows=[]
    for (id,symbol),indices in geneidx.items():
        sub=G[indices,:]
        for (year,region),group in ms.groupby(['year_exact','region']):
            sm=sub[:,group.index.to_numpy()]
            rows.append([id,symbol,year,region,len(group),len(indices),int(np.count_nonzero(sm==0)),
                         int(np.count_nonzero(sm==1)),int(np.count_nonzero(sm==2)),int(np.count_nonzero(sm==-1))])
    geneout=pd.DataFrame(rows,columns=['gene_id','gene_symbol','year','region','n_samples','n_gene_annotated_sites','n_pure_REF_cells','n_pure_ALT_cells','n_mixed_cells','n_missing_cells'])
    geneout['dp5_GT_call_rate']=(geneout.n_pure_REF_cells+geneout.n_pure_ALT_cells+geneout.n_mixed_cells)/(geneout.n_samples*geneout.n_gene_annotated_sites)
    save_tsv(geneout,out/'03_all22_gene_year_region_DP5_QC.tsv')
    return counts,gr,geneout


def select_pca_sites(ix,G,ms,mode):
    if mode=='2019_five_regions':
        mask=(ms.year_exact=='2019').to_numpy()
        source_eligible='stage12_dp5_spatial2019_pure_eligible'
        grouping=ms.loc[mask,'region'].astype(str)
    else:
        common=['Central River','Upper River','Western']
        mask=(ms.year_exact.isin(['2019','2022']) & ms.region.isin(common)).to_numpy()
        source_eligible='stage12_dp5_temporal_pure_eligible'
        grouping=(ms.loc[mask,'year_exact'].astype(str)+' | '+ms.loc[mask,'region'].astype(str))
    samples=ms.loc[mask].copy().reset_index(drop=True)
    A=G[:,mask]
    eligible=(ix[source_eligible].astype(int).to_numpy()==1)
    snp=np.array([len(x)==1 and len(y)==1 and x in 'ACGT' and y in 'ACGT' for x,y in zip(ix.ref,ix.alt)])
    idx=np.flatnonzero(eligible & snp)
    raw=A[idx,:]
    keep=[]; info=[]
    for n,r in enumerate(raw):
        pure=(r==0)|(r==1)
        call_by_group=[float(np.mean(pure[grouping.to_numpy()==g])) for g in sorted(grouping.unique())]
        ref=int(np.count_nonzero(r==0));alt=int(np.count_nonzero(r==1))
        accept=min(call_by_group)>=0.80 and ref>=5 and alt>=5
        if accept:keep.append(n)
        info.append([int(idx[n]),int(accept),ref,alt,min(call_by_group)])
    siteinfo=pd.DataFrame(info,columns=['site_index','eligible_for_panel_PCA','n_pure_REF','n_pure_ALT','min_group_DP5_pure_GT_rate'])
    if len(info):
        meta=ix.iloc[siteinfo.site_index.to_numpy()].reset_index(drop=True)
        siteinfo=pd.concat([meta[['gene_id','gene_symbol','chrom','pos','ref','alt']],siteinfo.drop(columns='site_index')],axis=1)
    return samples,raw[keep,:],idx[np.array(keep,dtype=int)],siteinfo


def pca_coords(array,sub_samples,out,prefix,thinned=False):
    if array.shape[0]<15:
        return None,f'{prefix}: insufficient informative SNPs (<15) for diagnostic PCA'
    frac=np.mean((array==0)|(array==1),axis=0)
    ok=frac>=0.80
    if ok.sum()<30:return None,f'{prefix}: <30 samples passed >=80% pure-GT completeness'
    data=array[:,ok].astype(float)
    data[data>1]=np.nan
    samples=sub_samples.iloc[np.flatnonzero(ok)].copy().reset_index(drop=True)
    means=np.nanmean(data,axis=1)
    if not np.all(np.isfinite(means)):
        return None,f'{prefix}: all missing at some sites'
    data=np.where(np.isfinite(data),data,means[:,None])
    sd=np.std(data,axis=1,ddof=1)
    good=sd>1e-9
    data=(data[good,:]-data[good,:].mean(axis=1)[:,None])/sd[good,None]
    # Standardized site-by-sample matrix: SVD of samples x sites.
    if data.shape[0]<10:return None,f'{prefix}: <10 variable sites after filtering'
    from numpy.linalg import svd
    U,S,VT=svd(data.T,full_matrices=False)
    pc=U[:,:2]*S[:2]
    frac_var=(S[:2]**2)/(S**2).sum()
    result=samples[['sample_id','year_exact','region']].rename(columns={'year_exact':'year'}).copy()
    result['PC1']=pc[:,0];result['PC2']=pc[:,1];result['panel_site_pure_call_rate']=frac[ok]
    result['model']='PANEL_ONLY_DIAGNOSTIC_NOT_GENOMEWIDE_STRUCTURE'
    save_tsv(result,out/f'{prefix}_sample_PCs.tsv')
    plt.figure(figsize=(7.4,5.4))
    ax=plt.gca()
    for (year,region),gr in result.groupby(['year','region']):
        ax.scatter(gr.PC1,gr.PC2,s=16,alpha=.65,color=PALETTE.get(region,'#777'),
                marker='o' if year=='2019' else '^',label=f'{year} · {region}',linewidths=0)
    ax.set_xlabel(f'Targeted-panel PC1 ({frac_var[0]*100:.1f}% of panel variance)')
    ax.set_ylabel(f'Targeted-panel PC2 ({frac_var[1]*100:.1f}%)')
    ax.set_title('Diagnostic targeted-panel PCA — NOT ancestry inference',loc='left',fontsize=11)
    ax.grid(alpha=.12)
    ax.legend(fontsize=7.5,frameon=False,loc='best',ncol=2)
    plt.tight_layout()
    for ext in ('png','pdf'):plt.savefig(out/f'{prefix}_panel_PCA.{ext}',dpi=230,bbox_inches='tight')
    plt.close()
    corr=np.corrcoef(result.PC1,result.panel_site_pure_call_rate)[0,1] if np.std(result.panel_site_pure_call_rate)>1e-12 else float('nan')
    return {'analysis':prefix,'n_sites_variable':int(data.shape[0]),'n_samples':len(result),
            'pc1_variance_fraction':float(frac_var[0]),'pc2_variance_fraction':float(frac_var[1]),
            'pc1_call_rate_corr':float(corr),'n_regions':result.region.nunique()},None


def physical_thin(ix,idx,min_gap=5000):
    order=sorted(idx,key=lambda i:(ix.chrom.iloc[i],int(ix.pos.iloc[i])))
    kept=[];last={}
    for i in order:
        chrom=ix.chrom.iloc[i];pos=int(ix.pos.iloc[i])
        if chrom in last and pos-last[chrom]<min_gap:continue
        kept.append(i);last[chrom]=pos
    return kept


def diagnose_pca(ix,ms,G,out):
    notes=[];rows=[]
    for mode in ('2019_five_regions','2019_2022_three_matched_regions'):
        sub,raw,idx,info=select_pca_sites(ix,G,ms,mode)
        save_tsv(info,out/f'04_{mode}_site_eligibility.tsv')
        notes.append(f'{mode}: {len(sub)} samples, {len(info)} Stage12 eligible biallelic SNPs, {len(idx)} satisfy DP5 pure-GT ≥80% in every analysis stratum and ≥5 REF/ALT calls.')
        result,err=pca_coords(raw,sub,out,f'05_{mode}')
        if err:notes.append(err)
        else:rows.append(result)
        # Physical-distance thinning is a sensitivity check, not LD independence.
        thin=physical_thin(ix,idx,5000)
        notes.append(f'{mode}: distance ≥5kb diagnostic thinning retains {len(thin)} SNPs; this does NOT constitute empirical LD pruning.')
        if len(thin)>=15:
            index_to_matrix={int(x):j for j,x in enumerate(idx)}
            thinraw=raw[[index_to_matrix[i] for i in thin],:]
            result,err=pca_coords(thinraw,sub,out,f'06_{mode}_5kb_thinned')
            if err:notes.append(err)
            else:rows.append(result)
    save_tsv(pd.DataFrame(rows,columns=['analysis','n_sites_variable','n_samples','pc1_variance_fraction','pc2_variance_fraction','pc1_call_rate_corr','n_regions']),out/'07_panel_PCA_diagnostic_summary.tsv')
    return notes,rows


def plot_pc_call_rate(out):
    prefix='05_2019_2022_three_matched_regions'
    path=out/f'{prefix}_sample_PCs.tsv'
    if not path.exists():return
    df=pd.read_csv(path,sep='\t')
    corr=np.corrcoef(df.PC1,df.panel_site_pure_call_rate)[0,1]
    fig,ax=plt.subplots(figsize=(7.2,4.6))
    for (year,region),gr in df.groupby(['year','region']):
        ax.scatter(gr.panel_site_pure_call_rate,gr.PC1,alpha=.45,s=15,
                   color=PALETTE.get(region,'#777'),marker='o' if str(year)=='2019' else '^',
                   label=f'{year} · {region}',linewidth=0)
    ax.set_xlabel('Pure-GT completeness at PCA sites (DP ≥5)')
    ax.set_ylabel('Targeted-panel PC1 (arbitrary sign)')
    ax.set_title(f'PC1–callability dependence | |r| = {abs(corr):.2f}',loc='left')
    ax.grid(alpha=.15)
    ax.legend(ncol=2,frameon=False,fontsize=7.6)
    fig.tight_layout()
    for ext in ('png','pdf'):
        fig.savefig(out/f'figure_03_PCA_callability_confounding.{ext}',dpi=230)
    plt.close(fig)


def plot_qc(gr,out):
    gr=gr.copy();gr['group']=gr.year+' · '+gr.region
    order=gr.sort_values(['year','region'])
    fig,ax=plt.subplots(figsize=(9,4.7))
    ax.bar(np.arange(len(order)),order.mean_DP5_GT_call_rate.astype(float),color=[PALETTE.get(r,'#777') for r in order.region])
    ax.set_xticks(np.arange(len(order)),order.group,rotation=45,ha='right',fontsize=8)
    ax.set_ylim(0,1.04);ax.set_ylabel('Mean called GT fraction (DP ≥5)')
    ax.set_title('22-gene variant-site callability across sampled regions',loc='left')
    ax.grid(axis='y',alpha=.18)
    for i,row in enumerate(order.itertuples()):ax.text(i,row.mean_DP5_GT_call_rate+.02,f'n={row.n_samples}',ha='center',fontsize=7)
    fig.tight_layout()
    for ext in ('png','pdf'):fig.savefig(out/f'figure_01_all22_2019_2022_sample_callability.{ext}',dpi=230)
    plt.close(fig)


def read_metadata_table(path):
    path=Path(path)
    if not path.exists():return None
    try:df=pd.read_csv(path,sep='\t',dtype=str,keep_default_na=False)
    except Exception as e:raise RuntimeError(f'Cannot read public metadata file {path}: {e}')
    columns={c.lower().strip().replace(' ','_'):c for c in df.columns}
    sample_col=next((columns[k] for k in ['sample','sample_id','sampleid','sample_name'] if k in columns),None)
    if sample_col is None:
        raise ValueError(f'No unambiguous sample ID column in {path}; available columns: {list(df.columns)[:20]}')
    df['__match_sample_id']=df[sample_col].astype(str).str.strip()
    df=df[df['__match_sample_id']!=''].copy()
    if df['__match_sample_id'].duplicated().any():
        raise ValueError(f'Duplicate sample IDs in public table {path}; manual resolution needed')
    return df


def crosswalk_public(m, pf7, pf8, out):
    keep_columns={'study':['Study','study','partner_study'],
                  'qc_pass':['QC pass','qc_pass','pass'],
                  'year':['Year','year','year_of_collection'],
                  'country':['Country','country'],
                  'sequencing_type':['Sample type','sample_type'],
                  'whole_genome_callable_pct':['% callable','percent_callable'],
                  'release':['release']}
    joined=m[['sample_id','year_exact','region']].copy()
    note=[]
    for label,path in (('Pf7',pf7),('Pf8',pf8)):
        if path is None or not Path(path).exists():
            joined[f'{label}_matched']=pd.NA
            note.append(f'{label} metadata NOT PROVIDED; no inference about sample membership possible')
            continue
        try:
            public=read_metadata_table(path)
        except Exception as error:
            joined[f'{label}_matched']=pd.NA
            note.append(f'{label} metadata unreadable or ambiguous ({error}); treated as NOT CHECKED, not NO MATCH')
            continue
        cols={c.lower().strip().replace(' ','_'):c for c in public.columns}
        reduced=pd.DataFrame({'sample_id':public['__match_sample_id']})
        for outname,candidates in keep_columns.items():
            src=next((public_name for c in candidates if (public_name:=cols.get(c.lower().replace(' ','_'))) is not None),None)
            if src is not None:reduced[f'{label}_{outname}']=public[src].values
        reduced[f'{label}_matched']='YES'
        joined=joined.merge(reduced,on='sample_id',how='left',validate='one_to_one')
        joined[f'{label}_matched']=joined[f'{label}_matched'].fillna('NO')
        note.append(f'{label} public sample provenance loaded: {len(public)} records; overlap {sum(joined[f"{label}_matched"]=="YES")}/1969')
    save_tsv(joined,out/'08_Pf7_Pf8_public_metadata_sample_crosswalk.tsv')
    counts=joined.groupby(['year_exact','region'],sort=True).agg(n_study=('sample_id','size'),
       n_pf7_matched=('Pf7_matched',lambda v:(v=='YES').sum()),
       n_pf8_matched=('Pf8_matched',lambda v:(v=='YES').sum())).reset_index()
    save_tsv(counts,out/'09_Pf7_Pf8_match_counts_by_year_region.tsv')
    return note


def inspect_other_sources(vcfs,study_ids,out):
    rows=[]
    for name in vcfs:
        p=Path(name).expanduser()
        if not p.exists():
            rows.append([str(p),'NOT_FOUND','','','','',''])
            continue
        if p.suffix.lower()=='.bcf':
            if not shutil.which('bcftools'):
                rows.append([str(p),'BCF_REQUIRES_BCFTOOLS',p.stat().st_size,'','','',''])
                continue
            r=subprocess.run(['bcftools','query','-l',str(p)],capture_output=True,text=True)
            if r.returncode!=0:
                rows.append([str(p),'BCF_READ_ERROR',p.stat().st_size,'','','',r.stderr[:150]])
                continue
            ids=r.stdout.splitlines()
        else:
            try:ids=get_vcf_header(p)
            except Exception as e:
                rows.append([str(p),'VCF_HEADER_READ_ERROR',p.stat().st_size,'','','',str(e)[:150]]);continue
        rows.append([str(p),'HEADER_READ_ONLY_NOT_FULL_FILE_VERIFIED',p.stat().st_size,len(ids),len(set(ids)&study_ids),
                     len(ids)-len(set(ids)),'Genomic breadth, reference build, completeness and per-sample provenance NOT verified'])
    df=pd.DataFrame(rows,columns=['path','status','file_size_bytes','n_sample_columns','n_exact_study_ID_matches','n_duplicate_sample_columns','caveat'])
    save_tsv(df,out/'10_optional_genomewide_source_header_inventory.tsv')
    return df


def main():
    ap=argparse.ArgumentParser(description='Pf22 Stage13: genome-wide source inventory and targeted panel diagnostic PCA')
    ap.add_argument('--root',type=Path,default=DEFAULT_ROOT,help='Base project directory')
    ap.add_argument('--vcf',type=Path,default=None)
    ap.add_argument('--metadata',type=Path,default=None)
    ap.add_argument('--pf7-metadata',type=Path,default=None,help='Optional public Pf7_samples.txt')
    ap.add_argument('--pf8-metadata',type=Path,default=None,help='Optional public Pf8_samples.txt')
    ap.add_argument('--candidate-vcf',action='append',default=[],help='Optional full genome-wide .vcf, .vcf.gz or .bcf; can repeat; headers only')
    ap.add_argument('--output',type=Path,default=STAGE/'results')
    args=ap.parse_args()
    root=args.root.expanduser();vcf=args.vcf or root/'Pf22_results_v2/Pf22_TARGETS_1969.vcf.gz'
    meta=args.metadata or root/'Pf22_Stage1_QC_Metadata_v1/results/metadata_linked_1969.tsv'
    pf7=args.pf7_metadata or STAGE/'public_metadata/Pf7_samples.txt'
    pf8=args.pf8_metadata or STAGE/'public_metadata/Pf8_samples.txt'
    out=args.output.expanduser();out.mkdir(parents=True,exist_ok=True)
    if not vcf.exists():raise SystemExit(f'Missing target VCF: {vcf}. Provide the authorised candidate-gene VCF in the configured execution workspace.')
    if not meta.exists():raise SystemExit(f'Missing Stage1 metadata: {meta}. Re-extract Pf22_Stage1_QC_results.zip.')
    report=[]
    add_report(report,'STAGE 13 — SOURCE MAPPING AND TARGETED-PANEL STRUCTURE READINESS')
    add_report(report,'WARNING: 22 resistance candidate genes are NOT genome-wide neutral SNPs.')
    add_report(report,f'Working directory: {root}')
    add_report(report,f'Original VCF: {vcf}')
    ix,ixmap=load_index();m=load_metadata(meta)
    allm,ms,G,nvcf=extract_target_genotypes(vcf,ixmap,m,len(ix))
    add_report(report,f'Study IDs: {len(allm)}, 22-gene sites: {len(ix)}, target VCF records: {nvcf}')
    add_report(report,f'Modern diagnostic samples (2019 and 2022): {len(ms)}; gene symbols: {ix.gene_symbol.nunique()}')
    counts,gr,genes=dataset_summary(ix,ms,G,out)
    add_report(report,'2019/2022 sample and all-22-gene year-region DP5 QC computed.')
    plot_qc(gr,out)
    pnotes,presult=diagnose_pca(ix,ms,G,out)
    plot_pc_call_rate(out)
    for s in pnotes:add_report(report,s)
    for x in presult:
        add_report(report,f'  PCA {x["analysis"]}: {x["n_samples"]} samples x {x["n_sites_variable"]} variable sites; PC1 {x["pc1_variance_fraction"]*100:.1f}% / PC2 {x["pc2_variance_fraction"]*100:.1f}% panel variance; PC1 vs call rate corr {x["pc1_call_rate_corr"]:.3f}')
    for s in crosswalk_public(allm,pf7,pf8,out):add_report(report,s)
    if not args.candidate_vcf:
        add_report(report,'No genome-wide genotype file provided; cannot establish genome-wide PCA/IBD/LD/kinship.')
    inv=inspect_other_sources(args.candidate_vcf,set(allm.sample_id),out)
    add_report(report,f'Optional genome-wide source header inventory: {len(inv)} candidates.')
    add_report(report,'PCA figures are only diagnostic visualization of a deliberately selected, clinically relevant 22-gene panel.')
    add_report(report,'Full-genome structure adjustment, genome-wide IBD, LD decay, selection scans and ancestry inference NOT performed.')
    add_report(report,'Pf7 and Pf8 metadata ID overlap is evidence of public release listing; it does NOT prove the merged call originated from that release.')
    add_report(report,'Historical and modern VCF missingness may reflect multiple mechanisms. Do not fill missing genotypes as 0/0.')
    add_report(report,'NEXT: obtain Pf7/Pf8 metadata, verify overlapping IDs and original source callsets, find harmonized neutral genome-wide SNPs.')
    (out/'STAGE13_REPORT.txt').write_text('\n'.join(report)+'\n')
    print('Stage13 outputs:',out)

if __name__=='__main__':main()
