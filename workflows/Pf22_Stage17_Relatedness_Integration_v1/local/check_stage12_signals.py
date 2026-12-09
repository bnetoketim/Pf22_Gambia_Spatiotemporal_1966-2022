#!/usr/bin/env python3
"""Reconcile Stage12 DP5 pure contrasts against new independent genotype counts; descriptive sensitivity only."""
import argparse,zipfile
from pathlib import Path
import numpy as np,pandas as pd
from integrate_target_prevalence import table,KEY

def main():
 p=argparse.ArgumentParser();p.add_argument('stage12',type=Path);p.add_argument('target_results',type=Path);a=p.parse_args();d=a.target_results
 with zipfile.ZipFile(a.stage12) as z:
  temporal=table(z,'02_matched_2019_2022_conditional_temporal_tests.tsv');spatial=table(z,'03_2019_five_region_conditional_tests.tsv')
 temporal=temporal[(temporal.scenario=='GT_DP5')&(temporal['mode']=='PURE')].set_index(KEY);spatial=spatial[(spatial.scenario=='GT_DP5')&(spatial['mode']=='PURE')].set_index(KEY)
 t=pd.read_csv(d/'all22_contrast_sensitivity.tsv.gz',sep='\t');t=t[(t.contrast=='matched_2019_2022')&(t.genotype_mode=='GT_DP5')];piv=t.pivot(index=KEY,columns='subset',values='delta_later_minus_earlier');elig=t.pivot(index=KEY,columns='subset',values='eligible_descriptive_screen');old=temporal.loc[piv.index];assert np.array_equal(old.eligible,elig.full_study);assert np.allclose(old.weighted_difference_2022_minus_2019,piv.full_study,atol=1e-7,equal_nan=True);assert old.eligible.sum()==110
 sig=old[(old.eligible==1)&(old.mc_q_BH_family<.05)];assert len(sig)==10
 cols=['gene_symbol','amino_acid_change','mc_q_BH_family'];out=sig[cols].join(piv).join(elig.add_prefix('eligible_'));out.to_csv(d/'stage12_temporal_signal_sensitivity.tsv',sep='\t');
 # All five-region DP5 pure stratum counts; denominator based on called pure GT and actual group n.
 a1=pd.read_csv(d/'all22_stratum_counts.tsv.gz',sep='\t',dtype={'group':str});a1=a1[(a1.cohort=='2019_five_regions')&(a1.genotype_mode=='GT_DP5')];rows=[]
 for subset,b in a1.groupby('subset'):
  q=b.pivot(index=KEY,columns='group',values='proportion');n=b.pivot(index=KEY,columns='group',values='n_effective');k=b.pivot(index=KEY,columns='group',values='n_outcome');rate=b.pivot(index=KEY,columns='group',values='GT_callability');ok=(rate.min(axis=1)>=.8)&(n.min(axis=1)>=10)&(k.sum(axis=1)>=5)&((n-k).sum(axis=1)>=5);r=(q.max(axis=1)-q.min(axis=1)).where(q.notna().all(axis=1));rows.append(pd.DataFrame({'subset':subset,'range':r,'eligible':ok.astype(int)}).reset_index())
 x=pd.concat(rows);piv=x.pivot(index=KEY,columns='subset',values='range');elig=x.pivot(index=KEY,columns='subset',values='eligible');old=spatial.loc[piv.index];assert np.array_equal(old.eligible,elig.full_study);assert np.allclose(old.proportion_range[elig.full_study==1],piv.full_study[elig.full_study==1],atol=1e-7,equal_nan=True);assert old.eligible.sum()==90;sig=old[(old.eligible==1)&(old.mc_q_BH_family<.05)];assert len(sig)==16;sig[cols].join(piv).join(elig.add_prefix('eligible_')).to_csv(d/'stage12_spatial_signal_sensitivity.tsv',sep='\t');x.to_csv(d/'all22_2019_spatial_range_sensitivity.tsv.gz',sep='\t',index=False,compression='gzip');print('PASS: Stage12 DP5 pure baseline eligibility checks on all 6,320 sites per comparison; temporal effects all sites and spatial range on the 90 fully eligible sites. Ten temporal and sixteen spatial exploratory signals tabulated, not retested.')
if __name__=='__main__':main()
