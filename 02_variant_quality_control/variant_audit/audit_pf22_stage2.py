#!/usr/bin/env python3
"""Pf22 Stage 2 diagnostic: site-by-year genotype availability and candidate-site DP/GQ audit.
Python 3 standard library only. No calls are filtered and no allele frequencies are calculated.
"""
import argparse,csv,gzip,sys
from collections import Counter,defaultdict
from pathlib import Path

def read_tsv(path):
    with open(path,newline='',encoding='utf-8-sig') as f:yield from csv.DictReader(f,delimiter='\t')

def write_tsv(path,cols,rows):
    with open(path,'w',newline='',encoding='utf8') as f:
        w=csv.writer(f,delimiter='\t');w.writerow(cols)
        for r in rows:w.writerow([r.get(c,'') for c in cols])

def gt_category(g):
    if g in ('0/0','0|0','0'):return 0
    if g in ('1/1','1|1','1'):return 1
    if g in ('0/1','1/0','0|1','1|0'):return 2
    if g in ('./.','.|.','.',''):return -1
    v=g.replace('|','/').split('/')
    if any(not x.isdigit() for x in v):return -1
    z=set(map(int,v))
    if z=={0}:return 0
    if 0 not in z:return 1
    return 2

def num(v):
    if not v or v=='.':return None
    try:return float(v)
    except ValueError:return None

def main():
    p=argparse.ArgumentParser();
    for k in ('vcf','metadata','catalogue','sample-qc','outdir'):p.add_argument('--'+k,required=True)
    a=p.parse_args();out=Path(a.outdir);out.mkdir(parents=True,exist_ok=True)
    meta={}
    for r in read_tsv(a.metadata):
        sid=r['sample_id'];year=r['year_exact'];region=r['region']
        if not sid or sid in meta or len(year)!=4 or not year.isdigit() or not region:
            raise ValueError('Metadata ID/Year/region invalid: '+sid)
        meta[sid]=(year,region)
    if len(meta)!=1969:raise ValueError('Expected 1969 metadata rows')
    cat={}
    for r in read_tsv(a.catalogue):
        k=(r['chrom'],r['pos'],r['ref'],r['alt'])
        if k in cat:raise ValueError('Duplicate catalogue key '+str(k))
        cat[k]=r
    if len(cat)!=8011:raise ValueError('Expected 8011 catalogue rows')
    old={r['sample_id']:r for r in read_tsv(a.sample_qc)}
    if set(old)!=set(meta):raise ValueError('Stage1 sample QC IDs differ from metadata')
    sites=[];tech=[];seen=set();samples=[];ys=[];es=[];y_ix=[];e_ix=[]
    with gzip.open(a.vcf,'rt',encoding='utf8') as f:
        for line in f:
            if line.startswith('##'):continue
            if line.startswith('#CHROM'):
                samples=line.rstrip('\r\n').split('\t')[9:]
                if len(samples)!=1969 or set(samples)!=set(meta) or len(set(samples))!=1969:
                    raise ValueError('VCF study roster does not match metadata exactly')
                ys=sorted({meta[s][0] for s in samples},key=int)
                yearid={yr:i for i,yr in enumerate(ys)}
                yi=[yearid[meta[s][0]] for s in samples]
                era=[int(meta[s][0])>=2016 for s in samples]
                year_n=Counter(yi);era_n=Counter(era)
                continue
            if line.startswith('#'):continue
            if not samples:raise ValueError('VCF sample header missing')
            row=line.rstrip('\r\n').split('\t')
            if len(row)!=1978:raise ValueError('VCF column count not 1978')
            key=(row[0],row[1],row[3],row[4]);r=cat.get(key)
            if not r:raise ValueError('VCF key not in Stage1 catalogue '+str(key))
            if key in seen:raise ValueError('Repeated VCF variant '+str(key))
            seen.add(key)
            gene=r['target_ID_supported_in_INFO'].strip()
            if not gene:continue
            yc=[0]*len(ys);ya=[0]*len(ys);ym=[0]*len(ys)
            ec=[0,0];ea=[0,0];em=[0,0]
            # Decoding GT only is efficient, and isolates the temporal comparability question.
            for i,cell in enumerate(row[9:]):
                cls=gt_category(cell.split(':',1)[0]);z=yi[i];e=int(era[i])
                if cls>=0:
                    yc[z]+=1;ec[e]+=1
                    if cls>=1:ya[z]+=1;ea[e]+=1
                    if cls==2:ym[z]+=1;em[e]+=1
            if sum(yc)!=int(r['n_called']) or sum(ya)!=int(r['n_alt_carrier']) or sum(ym)!=int(r['n_mixed']):
                raise ValueError('Stage1 site genotype summary mismatch '+str(key))
            npre=era_n[0];npost=era_n[1]
            sites.append(dict(chrom=key[0],pos=key[1],ref=key[2],alt=key[3],gene_id=gene,effect=r['effect'],
                n_pre2016=npre,called_pre2016=ec[0],call_rate_pre2016=round(ec[0]/npre,6),alt_carrier_pre2016=ea[0],
                n_2016plus=npost,called_2016plus=ec[1],call_rate_2016plus=round(ec[1]/npost,6),alt_carrier_2016plus=ea[1],
                mixed_pre2016=em[0],mixed_2016plus=em[1],
                passes_both_80=int(ec[0]/npre>=.80 and ec[1]/npost>=.80),
                passes_both_90=int(ec[0]/npre>=.90 and ec[1]/npost>=.90),
                passes_both_95=int(ec[0]/npre>=.95 and ec[1]/npost>=.95),
                total_alt_carrier=ea[0]+ea[1]))
            for idx,yr in enumerate(ys):
                y_ix.append((key[0],key[1],key[2],key[3],gene,r['effect'],yr,year_n[idx],yc[idx],
                             year_n[idx]-yc[idx],ya[idx],ym[idx],round(yc[idx]/year_n[idx],6)))
            if int(r['n_alt_carrier'])>=5:
                fk=row[8].split(':');ind={v:i for i,v in enumerate(fk)}
                # Inspect DP/GQ/RGQ only on polymorphic candidate sites; preserve missing as missing.
                dprec=dp10=gqrec=gq20=rgqrec=rgq20=admixed=0
                for cell in row[9:]:
                    x=cell.split(':');get=lambda k:x[ind[k]] if k in ind and ind[k]<len(x) else '.'
                    cls=gt_category(get('GT'))
                    if cls<0:continue
                    dp=num(get('DP'));gq=num(get('GQ'));rgq=num(get('RGQ'))
                    if dp is not None:
                        dprec+=1;dp10+=int(dp>=10)
                    if gq is not None:gqrec+=1;gq20+=int(gq>=20)
                    if rgq is not None:rgqrec+=1;rgq20+=int(rgq>=20)
                    if cls==2:
                        ad=get('AD').split(',')
                        admixed+=int(len(ad)>=2 and all(num(x) is not None for x in ad))
                tech.append(dict(chrom=key[0],pos=key[1],ref=key[2],alt=key[3],gene_id=gene,effect=r['effect'],
                                 n_called=int(r['n_called']),n_mixed=int(r['n_mixed']),n_alt_carrier=int(r['n_alt_carrier']),
                                 called_DP_recorded=dprec,called_DP_ge10=dp10,called_GQ_recorded=gqrec,
                                 called_GQ_ge20=gq20,called_RGQ_recorded=rgqrec,called_RGQ_ge20=rgq20,
                                 mixed_AD_recorded=admixed))
    if len(seen)!=8011:raise ValueError(f'Missing VCF records compared with Stage1 catalogue: {len(seen)}')
    if len(sites)!=6320:raise ValueError(f'Gene-supported count unexpectedly changed: {len(sites)}')
    es_cols=['chrom','pos','ref','alt','gene_id','effect','n_pre2016','called_pre2016','call_rate_pre2016',
        'alt_carrier_pre2016','n_2016plus','called_2016plus','call_rate_2016plus','alt_carrier_2016plus',
        'mixed_pre2016','mixed_2016plus','passes_both_80','passes_both_90','passes_both_95','total_alt_carrier']
    write_tsv(out/'gene_site_era_sensitivity.tsv',es_cols,sites)
    yc_cols=['chrom','pos','ref','alt','gene_id','effect','year','n_samples','n_called','n_missing','n_alt_carrier','n_mixed','GT_call_rate']
    with gzip.open(out/'gene_site_year_callability.tsv.gz','wt',newline='',encoding='utf8') as f:
        w=csv.writer(f,delimiter='\t');w.writerow(yc_cols);w.writerows(y_ix)
    tc=['chrom','pos','ref','alt','gene_id','effect','n_called','n_mixed','n_alt_carrier','called_DP_recorded',
        'called_DP_ge10','called_GQ_recorded','called_GQ_ge20','called_RGQ_recorded','called_RGQ_ge20','mixed_AD_recorded']
    write_tsv(out/'polymorphic_candidate_technical_QC.tsv',tc,tech)
    genes=sorted(set(r['gene_id'] for r in sites))
    summary=[]
    for gene in genes:
        x=[r for r in sites if r['gene_id']==gene]
        summary.append(dict(gene_id=gene,n_gene_sites=len(x),n_ge5_alt=sum(r['total_alt_carrier']>=5 for r in x),
            both_eras_80=sum(r['passes_both_80'] for r in x),
            both_eras_90=sum(r['passes_both_90'] for r in x),
            both_eras_95=sum(r['passes_both_95'] for r in x),
            both_eras_90_ge5_alt=sum(r['passes_both_90'] and r['total_alt_carrier']>=5 for r in x)))
    sc=['gene_id','n_gene_sites','n_ge5_alt','both_eras_80','both_eras_90','both_eras_95','both_eras_90_ge5_alt']
    write_tsv(out/'gene_era_sensitivity_summary.tsv',sc,summary)
    ncomp=sum(r['passes_both_90'] for r in sites)
    ncomp5=sum(r['passes_both_90'] and r['total_alt_carrier']>=5 for r in sites)
    report=['PF22 STAGE 2: DIAGNOSTIC SITE-BY-TIME GENOTYPE ASCERTAINMENT AUDIT',
      'Original VCF is read-only; no filters are imposed and no genotypes are recoded.',
      f'Validated VCF sites: {len(seen)}; study sample IDs: {len(samples)}; gene-ID-supported sites: {len(sites)}',
      f'Year strata: {len(ys)}; pre-2016 cohort: {era_n[0]}; 2016+ cohort: {era_n[1]}',
      f'Gene-ID supported sites with >=80% called in both eras: {sum(r["passes_both_80"] for r in sites)}',
      f'Gene-ID supported sites with >=90% called in both eras: {ncomp}',
      f'Gene-ID supported sites with >=95% called in both eras: {sum(r["passes_both_95"] for r in sites)}',
      f'Gene-ID supported sites with >=90% called in both eras AND >=5 ALT-carrier calls overall: {ncomp5}',
      f'Gene-ID supported sites >=5 ALT-carrier calls tested for DP/GQ/RGQ: {len(tech)}',
      'IMPORTANT: 2016 is a DIAGNOSTIC cut point motivated by observed call-rate shifts, not a prospective study phase.',
      'The 90%/5-carrier statistics are illustrative sensitivity checks, not final eligibility rules.',
      'ALT carriers count sample calls; diploid-coded 0/1 remains MIXED, not converted to a haploid allele.',
      'GQ and RGQ are distinct fields and are reported separately. GQ missing does not imply poor genotype quality.',
      'Site absence and ./.,0/. calls are not classified reference. Source-wide INFO AF/AC not used.',
      'Missing PX1 E1023G is not reconstructed or imputed. CYTB is outside scope.',
      'No final allele frequency, time trend, region effect or population structure is inferred by this diagnostic.']
    (out/'STAGE2_DIAGNOSTIC_REPORT.txt').write_text('\n'.join(report)+'\n')
    print('\n'.join(report))

if __name__=='__main__':
    try:main()
    except Exception as e:
        print('STAGE2 ERROR:',e,file=sys.stderr);sys.exit(1)
