import sys, tempfile, pathlib, tarfile, json, gzip, numpy as np, pandas as pd, importlib.util
p=pathlib.Path(__file__).resolve().parent/'analyze_stage16.py'; s=importlib.util.spec_from_file_location('s16',p); m=importlib.util.module_from_spec(s);s.loader.exec_module(m)
# direct exact comparisons, including missing calls and orientation
x=np.array([[0,0,1,1,0],[0,0,1,1,0],[1,1,0,0,1],[0,np.nan,1,1,0],[np.nan,np.nan,1,1,0]],dtype=np.float32)
j,mis,d,threshold=m.pair_data(x);assert threshold==4 and d[0,1]==0 and d[0,2]==1 and d[0,3]==0 and np.isnan(d[0,4]); assert j[0,3]==4
with tempfile.TemporaryDirectory() as td:
    root=pathlib.Path(td); src=root/'source';src.mkdir(); statuses=[]; rng=np.random.default_rng(27)
    for c in m.COHORTS:
        d=src/c;d.mkdir();ids=[f'S{i:03d}' for i in range(12)]; vars=[f'Pf3D7_{(i%14)+1:02d}_v3:{1000+i}:A:C' for i in range(40)]; x=rng.integers(0,2,(12,40)).astype(float); x[1]=x[0]; x[2,4]=np.nan
        data=pd.DataFrame({f'{v}_A':2-2*x[:,j] for j,v in enumerate(vars)}); pre=pd.DataFrame({'FID':ids,'IID':ids,'PAT':0,'MAT':0,'SEX':0,'PHENOTYPE':-9}); pd.concat([pre,data],axis=1).to_csv(d/'shared.raw.gz',sep=' ',index=False,na_rep='NA',float_format='%.0f',compression='gzip')
        pd.DataFrame({'sample_id':ids,'year_exact':2019,'region':['Western']*6+['North Bank']*6,'PC1':rng.normal(size=12),'PC2':rng.normal(size=12)}).to_csv(d/'sample_PCs.tsv',sep='\t',index=False)
        pd.DataFrame({'sample_id':ids,'group':['group A']*6+['group B']*6,'retained_at_last_screen':1}).to_csv(d/'sample_retention.tsv',sep='\t',index=False)
        (d/'shared_sites.txt').write_text('\n'.join(vars)+'\n');(d/'prune.prune.in').write_text('\n'.join(vars[::2])+'\n'); statuses.append({'cohort':c,'n_retained':12,'n_shared_sites':40,'primary_pruned_sites':20})
    (src/'STAGE16_EXPORT_STATUS.json').write_text(json.dumps({'status':'COMPLETED_VALIDATED_EXPORT'}));(src/'STAGE15_STATUS.json').write_text(json.dumps({'mode':'DP5','cohorts':statuses})); ar=root/'toy.tar.gz'
    with tarfile.open(ar,'w:gz') as t:
        for f in src.iterdir():t.add(f,arcname=f.name)
    sys.argv=[str(p),str(ar),'--out',str(root/'review')];m.main(); out=root/'review'; r=pd.read_csv(out/'stage16_summary.tsv',sep='\t');assert len(r)==8 and (r.near_pairs_1pct>=1).all();assert len(list(out.glob('*/figures/*.png')))==20; print('Synthetic check: 4 cohorts, 20 figures, 8 summary rows, duplicate pair recovered; archive created.')
    # known two-populations FST=1 on fixed opposing alleles, within-group diversity=0.
    test=np.array([[0,0],[0,0],[1,1],[1,1]],dtype=float); meta=pd.DataFrame({'group':['a','a','b','b']}); div,fst=m.group_stats(test,np.array(['1:1:A:C','2:2:A:C']),meta,out,'test'); assert np.allclose(div.mean_pairwise_difference_per_panel_SNP,0) and np.allclose(fst.hudson_fst,1)
