#!/usr/bin/env python3
"""Read exact REF/ALT records only; missing marker record is never a reference call."""
import csv,gzip,sys,json,math
from pathlib import Path
from collections import Counter

def read_tsv(path):
    with open(path,encoding='utf8') as f:return list(csv.DictReader(f,delimiter='\t'))
def write_tsv(path,rows,fields):
    with open(path,'w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields,delimiter='\t');w.writeheader();w.writerows(rows)
def ci(k,n):
    if not n:return ('','','')
    p=k/n;z=1.95996398454;c=(p+z*z/(2*n))/(1+z*z/n);r=z*math.sqrt(p*(1-p)/n+z*z/(4*n*n))/(1+z*z/n);return (p,max(0,c-r),min(1,c+r))
def state(cell,fmt,minimum):
    d=dict(zip(fmt,cell.split(':')));gt=d.get('GT','.').replace('|','/');x={'0/0':'ref','1/1':'alt','0/1':'mixed','1/0':'mixed'}.get(gt,'missing')
    if minimum:
        try:dp=int(d.get('DP','.'))
        except ValueError:dp=-1
        if dp<minimum:x='missing'
    return x

def run(vcf,out,inputs):
    meta=read_tsv(inputs/'metadata_linked_1969.tsv');m={r['sample_id']:r for r in meta};assert len(m)==len(meta)==1969
    assignments=read_tsv(inputs/'representative_assignments.tsv');subsets={'full_study':set(m)}
    for sub in ('full_panel','within_cell_exact','within_cell_1pct'):
        selected=[r['sample_id'] for r in assignments if r['cohort']=='all_years' and r['scenario']==sub and r['retained']=='1'];assert len(selected)==len(set(selected)) and set(selected)<=set(m);subsets[sub]=set(selected)
    exact=read_tsv(inputs/'exact_markers.tsv');ka=read_tsv(inputs/'K13_WHO_marker_representation.tsv');records={};bypos={};ids=None
    with gzip.open(vcf,'rt',encoding='utf8') as f:
        for line in f:
            if line.startswith('##'):continue
            p=line.rstrip('\n\r').split('\t')
            if line.startswith('#CHROM'):
                ids=p[9:];assert len(ids)==len(set(ids))==1969 and set(ids)==set(m);continue
            assert ids is not None and len(p)==1978 and p[6]=='PASS' and p[3] in 'ACGT' and p[4] in 'ACGT' and len(p[3])==len(p[4])==1
            key=(p[0],int(p[1]),p[3],p[4]);assert key not in records;records[key]=(p[8].split(':'),p[9:]);bypos.setdefault(key[:2],[]).append(key)
    assert ids is not None
    def group(r):
        y=int(r['year_exact']);w=r['region']=='Western';out=[f'year_{y}'];
        if y<=2008:out+=['historical_through_2008']
        if y<2008:out+=['strict_pre_ACT']
        if y>=2014:out+=['ACT_era']
        if w:
            out+=[f'western_year_{y}']
            if y<=2008:out+=['western_historical']
            if y<2008:out+=['western_strict_pre']
            if y>=2014:out+=['western_ACT']
        if y==2008:out+=['transition_2008']
        return out
    groups={}
    for i,s in enumerate(ids):
        for g in group(m[s]):groups.setdefault(g,[]).append(i)
    assert [len(groups[g]) for g in ('historical_through_2008','strict_pre_ACT','ACT_era','western_historical','western_strict_pre','western_ACT','transition_2008')]==[322,244,1647,169,91,643,78]
    rows=[];audit=[]
    for r in exact:
        key=(r['chrom'],int(r['pos']),r['ref'],r['alt']);found=key in records;other=[f'{k[2]}>{k[3]}' for k in bypos.get(key[:2],[]) if k!=key];audit.append(dict(**r,status='exact_record_present' if found else 'expected_allele_record_not_represented',other_alleles_at_position=';'.join(other)))
        if not found:continue
        fmt,gt=records[key]
        for depth in (0,5):
            states=[state(x,fmt,depth) for x in gt]
            for sub,ss in subsets.items():
                for g,ii in groups.items():
                    if sub!='full_study' and ('year_' in g):continue
                    c=Counter(states[i] for i in ii if ids[i] in ss);n=sum(c.values());
                    for outcome in ('pure','inclusive'):
                        k=c['alt']+(c['mixed'] if outcome=='inclusive' else 0);den=c['ref']+c['alt']+(c['mixed'] if outcome=='inclusive' else 0);p,l,u=ci(k,den);rows.append(dict(gene=r['gene'],marker=r['marker'],chrom=r['chrom'],pos=r['pos'],ref=r['ref'],alt=r['alt'],depth=depth,outcome=outcome,subset=sub,group=g,n_sampled=n,n_ref=c['ref'],n_alt=c['alt'],n_mixed=c['mixed'],n_missing=c['missing'],k=k,n_effective=den,prevalence=p,wilson95_low=l,wilson95_high=u,effective_callability=den/n if n else '',adequate_support=int(n>0 and den>=10 and den/n>=.8)))
    write_tsv(out/'exact_marker_representation.tsv',audit,list(exact[0])+['status','other_alleles_at_position'])
    fields=['gene','marker','chrom','pos','ref','alt','depth','outcome','subset','group','n_sampled','n_ref','n_alt','n_mixed','n_missing','k','n_effective','prevalence','wilson95_low','wilson95_high','effective_callability','adequate_support'];write_tsv(out/'exact_marker_counts.tsv',rows,fields)
    kr=[]
    for r in ka:
        st,en=int(r['codon_start']),int(r['codon_end']);rr=[k for k in records if k[0]=='Pf3D7_13_v3' and st<=k[1]<=en];kr.append(dict(marker=r['marker'],WHO_2026_class=r['WHO_2026_class'],codon=r['codon'],codon_start=st,codon_end=en,n_genomewide_records=len(rr),record_keys=';'.join(':'.join(map(str,k)) for k in rr),status='overlapping_SNP_record_requires_exact_AA_check' if rr else 'codon_not_represented_in_PASS_biallelic_SNP_export'))
    write_tsv(out/'K13_codon_representation.tsv',kr,list(kr[0]));(out/'STAGE18_MARKER_STATUS.json').write_text(json.dumps(dict(status='COMPLETED_MARKER_RECORD_AUDIT',n_samples=len(ids),n_export_records=len(records),n_exact_expected=len(exact),n_exact_present=sum(r['status']=='exact_record_present' for r in audit),n_k13_codons_checked=len(ka),n_k13_WHO_validated_codons_with_records=sum(r['WHO_2026_class']=='validated' and r['n_genomewide_records']>0 for r in kr),limitations='No absent VCF record interpreted as wild type. New K13 record annotations must be checked against verified 3D7 CDS. No copy number or full haplotype inference.'),indent=2))
if __name__=='__main__':run(Path(sys.argv[1]),Path(sys.argv[2]),Path(sys.argv[3]))
