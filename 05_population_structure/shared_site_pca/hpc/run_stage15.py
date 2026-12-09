#!/usr/bin/env python3
"""Shared-callability-first exploratory genome-wide PCA, Python 3.9 stdlib.
No source modifications; explicit group-level QC; no forced PCA of failed cohorts.
"""
import argparse, collections, csv, datetime, json, math, os, pathlib, random, shlex, struct, subprocess, sys, tarfile
P=pathlib.Path
ROOT=P(__file__).resolve().parent.parent
INPUT=ROOT/'inputs'
SOURCE=P('/mnt/nas2/BEtoketim/plasmodium/Pf22_Stage14_GenomewideRecovery_v1/results_hpc/Pf22_Stage14_study1969_nuclear_PASS_biallelic_SNP_GT_DP_GQ.vcf.gz')

def readtab(path):
    with open(path,encoding='utf-8',newline='') as f:
        return list(csv.DictReader(f,delimiter='\t'))

def whitespace(path):
    with open(path) as f:
        hd=f.readline().lstrip('#').split()
        return [dict(zip(hd,line.split())) for line in f if line.strip()]

def write_tsv(path, rows, cols):
    with open(path,'w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=cols,delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)

def dump(path,obj):
    path.write_text(json.dumps(obj,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')

def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()

def log(msg):print(now(),msg,flush=True)

def call(cmd,**kwargs):
    cmd=list(map(str,cmd));log(shlex.join(cmd));return subprocess.run(cmd,check=True,**kwargs)

def capture(cmd):return call(cmd,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True).stdout

def pipe(commands):
    procs=[]
    try:
        for i,c in enumerate(commands):
            c=list(map(str,c));log(shlex.join(c));p=subprocess.Popen(c,stdin=procs[-1].stdout if procs else None,stdout=subprocess.PIPE if i<len(commands)-1 else None)
            if procs:procs[-1].stdout.close()
            procs.append(p)
        rc=[p.wait() for p in procs]
        if any(rc):raise RuntimeError('BCFtools pipeline exit codes: '+str(rc))
    finally:
        for p in procs:
            if p.poll() is None:p.terminate();p.wait()

def count_file(path):
    with open(path) as f:return sum(1 for l in f if l.strip())

def write_keep(path,ids):
    with open(path,'w') as f:
        for s in ids:f.write(s+'\t'+s+'\n')

def make_groups(meta,name):
    groups=collections.defaultdict(list)
    for r in meta:
        y=int(r['year_exact']);g=r['region'];s=r['sample_id']
        if name=='all_years':key=r['historical_group'] if y<=2008 else str(y)
        elif name=='contemporary':
            if y<2014:continue
            key=str(y)
        elif name=='2019_five_regions':
            if y!=2019:continue
            key=g
        elif name=='2019_2022_matched':
            if y not in (2019,2022) or g not in ('Western','Central River','Upper River'):continue
            key=str(y)+' '+g
        else:raise ValueError(name)
        groups[key].append(s)
    return dict(sorted(groups.items()))

class CohortUnavailable(Exception):pass

class Run:
    def __init__(self,args):
        self.args=args;self.out=ROOT/('results_'+args.mode);self.out.mkdir(exist_ok=False)
        self.status=self.out/'STAGE15_STATUS.json';self.base=self.out/'background'
        self.meta=readtab(INPUT/'metadata_1969.tsv');self.byid={r['sample_id']:r for r in self.meta}
        if len(self.meta)!=1969 or len(self.byid)!=1969:raise ValueError('Metadata ID count not 1969 unique')
        self.trace=[]
    def plink(self,opts,out,allow_empty=False):
        cmd=['plink2','--pfile',self.base,'--chr-set','14','--threads',self.args.threads,'--memory','20000']+list(opts)+['--out',out]
        try:call(cmd)
        except subprocess.CalledProcessError:
            f=P(str(out)+'.log');t=f.read_text(errors='replace').lower() if f.exists() else ''
            if allow_empty and any(s in t for s in ['no variants remaining','no variants loaded','no variants pass','no variants survived']):raise CohortUnavailable('No SNPs after '+str(out))
            raise
    def preflight(self):
        vers={}
        for cmd in [['bcftools','--version'],['bgzip','--version'],['tabix','--version'],['plink2','--version'],['python3','--version']]:vers[cmd[0]]=capture(cmd).strip()
        dump(self.out/'software_versions.json',vers)
        st=json.loads((self.args.source.parent/'STAGE14_HPC_EXTRACTION_STATUS.json').read_text())
        if st['status']!='COMPLETED_VALIDATED' or P(st['result_file'])!=self.args.source:raise RuntimeError('Stage14 validation status or path disagrees')
        if not P(str(self.args.source)+'.tbi').is_file():raise RuntimeError('Stage14 Tabix index missing')
        ids=capture(['bcftools','query','-l',self.args.source]).splitlines()
        roster=(INPUT/'study_samples_1969.txt').read_text().splitlines()
        if ids!=roster or set(ids)!=set(self.byid):raise RuntimeError('Stage14 roster, metadata, or VCF sample order disagrees')
        # Verify actual installed plugin semantics before the large source is streamed.
        toy=self.out/'plugin_test.vcf'
        toy.write_text('##fileformat=VCFv4.2\n##contig=<ID=Pf3D7_01_v3,length=1000>\n##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n##FORMAT=<ID=DP,Number=1,Type=Integer,Description="DP">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\tD\tE\tF\nPf3D7_01_v3\t10\ttest\tA\tC\t.\tPASS\t.\tGT:DP\t0/0:10\t1/1:5\t0/1:20\t0/0:4\t1/1:.\t./.:20\n')
        toyout=self.out/'plugin_test_masked.vcf'
        expr='GT="het" | FMT/DP<5 | FMT/DP="."' if self.args.mode=='DP5' else 'GT="het"'
        call(['bcftools','+setGT',toy,'-Ov','-o',toyout,'--','-t','q','-n','.','-i',expr])
        found=capture(['bcftools','query','-f','[%GT\t]\n',toyout]).split()
        expected=['0/0','1/1','./.','./.','./.','./.'] if self.args.mode=='DP5' else ['0/0','1/1','./.','0/0','1/1','./.']
        if found!=expected:raise RuntimeError('Plugin masking test failed: '+repr(found))
        dump(self.out/'masking_test.json',{'mode':self.args.mode,'expression':expr,'expected':expected,'observed':found,'pass':True})
        # Exercise the installed PLINK build, actual flags and output field names on a synthetic dataset.
        self.plink_smoke()
        return expr
    def plink_smoke(self):
        toy=self.out/'plink_test.vcf';rng=random.Random(2215);samples=[f'T{i:02d}' for i in range(60)]
        with toy.open('w') as f:
            f.write('##fileformat=VCFv4.2\n')
            for ch in range(1,15):f.write(f'##contig=<ID={ch},length=1000000>\n')
            f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n')
            f.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'+'\t'.join(samples)+'\n')
            for ch in range(1,15):
                for k in range(24):
                    pos=1000+3000*k;gts=['1/1' if rng.random()<.25 else '0/0' for _ in samples];gts[-1]='./.' if k==0 else gts[-1]
                    f.write('\t'.join([str(ch),str(pos),f'Pf3D7_{ch:02d}_v3:{pos}:A:C','A','C','.','PASS','.','GT']+gts)+'\n')
        stem=self.out/'plink_test';base=['plink2','--chr-set','14','--threads','2','--memory','1000']
        call(base+['--vcf',toy,'--double-id','--make-pgen','--out',stem]);p=base+['--pfile',stem]
        kp=self.out/'plink_test.keep';write_keep(kp,samples)
        call(p+['--keep',kp,'--geno','0.1','--maf','0.02','--write-snplist','--out',stem])
        snps=P(str(stem)+'.snplist')
        call(p+['--keep',kp,'--extract',snps,'--missing','sample-only','--out',stem])
        rows=whitespace(P(str(stem)+'.smiss'))
        if len(rows)!=60 or 'F_MISS' not in rows[0] or 'IID' not in rows[0]:raise RuntimeError('Unexpected PLINK sample missingness output')
        call(p+['--keep',kp,'--extract',snps,'--indep-pairwise','100kb','1','0.2','--out',stem])
        pruned=P(str(stem)+'.prune.in')
        call(p+['--keep',kp,'--extract',pruned,'--pca','10','meanimpute','--out',stem])
        call(p+['--keep',kp,'--extract',pruned,'--make-rel','square','bin','meanimpute','--out',stem])
        if len(whitespace(P(str(stem)+'.eigenvec')))!=60 or P(str(stem)+'.rel.bin').stat().st_size!=60*60*8:raise RuntimeError('PLINK PCA/GRM smoke output failed')
        dump(self.out/'plink_smoke_status.json',{'status':'PASS','synthetic_samples':60,'synthetic_sites':336,'note':'Checks syntax and expected outputs; not biological validation.'})
    def prepare(self,expr):
        bcf=self.out/'background.bcf'
        pipe([['bcftools','view','-T','^'+str(INPUT/'Pf22_gene_mask_plus10000bp.noheader.bed'),'-Ou',self.args.source],['bcftools','+setGT','-Ou','-','--','-t','q','-n','.','-i',expr],['bcftools','annotate','--rename-chrs',INPUT/'chromosome_map.tsv','-Ob','-o',bcf,'--threads',self.args.threads,'-']])
        call(['plink2','--bcf',bcf,'--double-id','--chr-set','14','--threads',self.args.threads,'--memory','20000','--make-pgen','--out',self.base])
        pvar=P(str(self.base)+'.pvar');seen=set();positions=collections.defaultdict(list);n=0
        with open(pvar) as f:
            for line in f:
                if line.startswith('#'):continue
                ch,pos,vid,ref,alt,*_=line.split();n+=1
                if vid in seen:raise RuntimeError('Duplicate variant ID '+vid)
                seen.add(vid);positions[(ch,pos)].append(vid)
        # Exclude every record at multi-record positions; preserve unambiguous biallelic loci.
        exclude=self.out/'multirecord_position_exclude.txt';dup=[v for vs in positions.values() if len(vs)>1 for v in vs]
        exclude.write_text(''.join(v+'\n' for v in dup))
        dump(self.out/'background_import.json',{'source':str(self.args.source),'mode':self.args.mode,'site_count':n,'multirecord_position_records_excluded':len(dup),'n_samples':1969,'mask':'22 genes plus 10 kb flank; no verified genome-wide accessibility mask yet'})
        return exclude if dup else None
    def marker_screen(self,groups,keep,prior,exclude,folder,label):
        # MAF across cohort, never within each subgroup. Group-specific filtering is callability ONLY.
        stem=folder/(label+'_overall');opts=['--keep',keep,'--geno',format(1-self.args.site_call,'.6f'),'--maf','0.02','--write-snplist']
        if prior:opts+=['--extract',prior]
        elif exclude:opts+=['--exclude',exclude]
        self.plink(opts,stem,allow_empty=True);cur=P(str(stem)+'.snplist')
        self.trace.append({'cohort':folder.name,'step':label+'_overall','group':'all','sample_n':count_file(keep),'sites':count_file(cur)})
        for i,(g,ids) in enumerate(groups.items()):
            if not cur.is_file() or not count_file(cur):raise CohortUnavailable('No shared SNPs after '+g)
            kp=folder/(label+'_group_'+str(i)+'.keep');write_keep(kp,ids)
            stem=folder/(label+'_group_'+str(i));self.plink(['--keep',kp,'--extract',cur,'--geno',format(1-self.args.site_call,'.6f'),'--write-snplist'],stem,allow_empty=True)
            cur=P(str(stem)+'.snplist');self.trace.append({'cohort':folder.name,'step':label+'_group','group':g,'sample_n':len(ids),'sites':count_file(cur)})
        if count_file(cur)<self.args.min_sites:raise CohortUnavailable(f'Only {count_file(cur)} jointly callable eligible SNPs')
        return cur
    def analyze(self,name,exclude):
        folder=self.out/name;folder.mkdir();groups=make_groups(self.meta,name);ids=[s for v in groups.values() for s in v];original=set(ids)
        keep=folder/'initial.keep';write_keep(keep,ids)
        status={'cohort':name,'mode':self.args.mode,'n_initial':len(ids),'groups_initial':{g:len(v) for g,v in groups.items()},'status':'RUNNING'};dump(folder/'cohort_status.json',status)
        retained=set(ids);cur=None
        try:
            if len(groups)<2 or any(len(v)<10 for v in groups.values()):raise CohortUnavailable('Fewer than 10 samples in one required cohort')
            for iteration in range(1,5):
                current={g:[s for s in v if s in retained] for g,v in groups.items()}
                for g,v in current.items():
                    if len(v)<10 or len(v)<0.5*len(groups[g]):raise CohortUnavailable('Insufficient retained group support: '+g)
                keep=folder/f'iter{iteration}.keep';write_keep(keep,[s for s in ids if s in retained])
                cur=self.marker_screen(current,keep,cur,exclude,folder,f'iter{iteration}')
                stem=folder/f'iter{iteration}_sample_qc'
                self.plink(['--keep',keep,'--extract',cur,'--missing','sample-only'],stem)
                rows=whitespace(P(str(stem)+'.smiss'));kept={r['IID'] for r in rows if float(r['F_MISS'])<=0.10+1e-10}
                if len(rows)!=len(retained) or not kept<=retained:raise RuntimeError('Unexpected sample missingness report')
                if kept==retained:break
                retained=kept
            else:raise CohortUnavailable('Shared marker/sample screening did not stabilize within four passes')
            # Save all eligible unpruned markers; then independently perform LD pruning by cohort.
            final=folder/'shared_sites.txt';final.write_bytes(cur.read_bytes());write_keep(folder/'retained.keep',[s for s in ids if s in retained])
            status.update({'n_retained':len(retained),'n_shared_sites':count_file(final),'groups_retained':{g:sum(s in retained for s in v) for g,v in groups.items()}})
            for r2 in ([0.2,0.1] if self.args.ld_sensitivity else [0.2]):
                sub=folder/('LD02' if r2==0.2 else 'LD01');sub.mkdir();stem=sub/'prune'
                self.plink(['--keep',folder/'retained.keep','--extract',final,'--indep-pairwise','100kb','1',str(r2)],stem)
                pruned=P(str(stem)+'.prune.in');npruned=count_file(pruned)
                chr_counts=collections.Counter(v.split(':')[0] for v in pruned.read_text().splitlines())
                pstat={'n_samples':len(retained),'n_pruned_sites':npruned,'chromosome_counts':dict(chr_counts),'r2':r2,'window_kb':100}
                if npruned<self.args.min_sites or len(chr_counts)<10:
                    pstat['status']='INSUFFICIENT_LD_PANEL';dump(sub/'pca_status.json',pstat);continue
                opts=['--keep',folder/'retained.keep','--extract',pruned]
                self.plink(opts+['--missing','sample-only'],sub/'pruned_sample_qc')
                # Exact PLINK2 PCA, with mean imputation after strict callability filters.
                self.plink(opts+['--pca','10','meanimpute'],sub/'pca')
                self.plink(opts+['--make-rel','square','bin','meanimpute'],sub/'grm')
                b=sub/'grm.rel.bin';n=len(retained)
                if b.stat().st_size!=8*n*n:raise RuntimeError('Unexpected square GRM dimensions')
                with b.open('rb') as f:
                    trace=0.
                    for i in range(n):f.seek(8*(i*n+i));trace+=struct.unpack('<d',f.read(8))[0]
                eig=[float(x) for x in (sub/'pca.eigenval').read_text().split()]
                if not math.isfinite(trace) or trace<=0 or sum(eig)>trace*(1+1e-5):raise RuntimeError('Eigenspectrum/GRM trace mismatch')
                # Validate leading eigenvalues against the corresponding GRM and reported eigenvectors.
                ev=whitespace(sub/'pca.eigenvec');qc=whitespace(sub/'pruned_sample_qc.smiss');qm={r['IID']:float(r['F_MISS']) for r in qc}
                if {r['IID'] for r in ev}!=retained or set(qm)!=retained:raise RuntimeError('PCA sample set mismatch')
                pc_cols=[f'PC{i+1}' for i in range(len(eig))]
                def corr(a,b):
                    am=sum(a)/len(a);bm=sum(b)/len(b);aa=[v-am for v in a];bb=[v-bm for v in b];den=math.sqrt(sum(v*v for v in aa)*sum(v*v for v in bb));return sum(x*y for x,y in zip(aa,bb))/den if den else None
                rows=[]
                for r in ev:
                    s=r['IID'];m=self.byid[s];rows.append({'sample_id':s,'year_exact':m['year_exact'],'region':m['region'],'historical_group':m['historical_group'],'raw_GT_callability':m['call'],'pruned_pure_callability':1-qm[s],**{c:r[c] for c in pc_cols}})
                write_tsv(sub/'sample_PCs.tsv',rows,['sample_id','year_exact','region','historical_group','raw_GT_callability','pruned_pure_callability']+pc_cols)
                ve=[100*x/trace for x in eig];write_tsv(sub/'variance_explained.tsv',[{'PC':c,'eigenvalue':x,'percent_total_variance':v} for c,x,v in zip(pc_cols,eig,ve)],['PC','eigenvalue','percent_total_variance'])
                corrs=[]
                for c in pc_cols:
                    for metric in ['raw_GT_callability','pruned_pure_callability']:
                        z=corr([float(r[c]) for r in rows],[float(r[metric]) for r in rows]);corrs.append({'PC':c,'metric':metric,'pearson_r':z if z is not None else 'NA'})
                write_tsv(sub/'PC_callability_correlations.tsv',corrs,['PC','metric','pearson_r'])
                pstat.update({'status':'PCA_COMPUTED_EXPLORATORY','grm_trace':trace,'PC1_PC2_percent_variance':ve[:2],'max_pruned_missingness':max(qm.values()),'caution':'PCA requires review of cohort retention, marker distribution, callability, source-batch and sensitivity before biological interpretation or use as covariates.'});dump(sub/'pca_status.json',pstat)
            s0=json.loads((folder/'LD02'/'pca_status.json').read_text());status['status']=s0['status'];status['primary_pruned_sites']=s0['n_pruned_sites']
        except CohortUnavailable as e:
            status.update({'status':'INSUFFICIENT_SUPPORT','reason':str(e),'n_retained_at_stop':len(retained)})
            log('SKIP '+name+': '+str(e))
        finally:
            write_tsv(folder/'sample_retention.tsv',[{'sample_id':s,'group':g,'retained_at_last_screen':int(s in retained)} for g,v in groups.items() for s in v],['sample_id','group','retained_at_last_screen'])
            dump(folder/'cohort_status.json',status)
            write_tsv(self.out/'screening_counts.tsv',self.trace,['cohort','step','group','sample_n','sites'])
        return status
    def archive(self):
        archive=self.out/'Pf22_Stage15_reports.tar.gz'
        # Compact outputs only. Do not include PGEN, BCF, GRM binaries or enormous intermediate marker lists.
        names={'shared_sites.txt','sample_PCs.tsv','variance_explained.tsv','PC_callability_correlations.tsv','prune.prune.in','pruned_sample_qc.smiss','sample_retention.tsv','screening_counts.tsv'}
        with tarfile.open(archive,'w:gz') as t:
            for p in sorted(self.out.rglob('*')):
                if p.is_file() and (p.name in names or p.suffix in ('.json','.eigenvec','.eigenval','.log')):t.add(p,arcname=str(p.relative_to(self.out)))
    def run(self):
        summary=[];dump(self.status,{'status':'RUNNING','utc':now(),'mode':self.args.mode})
        try:
            expr=self.preflight();ex=self.prepare(expr)
            for name in self.args.cohorts:summary.append(self.analyze(name,ex))
            n_ok=sum(x['status']=='PCA_COMPUTED_EXPLORATORY' for x in summary)
            dump(self.status,{'status':'COMPLETED_EXPLORATORY' if n_ok else 'COMPLETED_NO_ELIGIBLE_PCA','mode':self.args.mode,'cohorts':summary,'n_computed':n_ok,'not_globally_harmonized':True,'source_batch_unresolved':True,'utc':now()})
        except Exception as e:
            dump(self.status,{'status':'FAILED_OR_INCOMPLETE','error':repr(e),'cohorts_completed':summary,'utc':now()});raise
        finally:self.archive()

def main():
    a=argparse.ArgumentParser();a.add_argument('--mode',choices=['DP5','recorded'],default='DP5');a.add_argument('--threads',type=int,default=4);a.add_argument('--source',type=P,default=SOURCE);a.add_argument('--site-call',type=float,default=.9);a.add_argument('--min-sites',type=int,default=200);a.add_argument('--ld-sensitivity',action='store_true');a.add_argument('--cohorts',nargs='+',choices=['all_years','contemporary','2019_five_regions','2019_2022_matched'],default=['all_years','2019_five_regions','2019_2022_matched','contemporary']);args=a.parse_args()
    if not 0.8<=args.site_call<=1 or args.min_sites<50:raise ValueError('Invalid exploratory site support settings')
    Run(args).run()
if __name__=='__main__':main()
