#!/usr/bin/env python3
"""Independent Stage7 pilot-model robustness audit; Python packages needed only for reference generation.
Client execution uses corresponding base-R script.
"""
import argparse
from pathlib import Path
import pandas as pd, numpy as np, warnings, math
import statsmodels.api as sm

KEY=['gene_id','gene_symbol','chrom','pos','ref','alt','scenario']

def safe_fit(d, kind, hold, definition):
    a='n_alt_only' if definition=='PURE_GT' else 'n_alt_carrier'
    b='n_ref_only'
    x=d[d[a]+d[b]>0].copy()
    yrs=x.year.nunique(); regs=x.region.nunique()
    totalalt=int(x[a].sum());totalref=int(x[b].sum())
    meta={'n_years_after_holdout':int(yrs),'n_regions_after_holdout':int(regs),'n_alt_after_holdout':totalalt,'n_ref_after_holdout':totalref,'n_strata_after_holdout':len(x)}
    if yrs < 3 or regs < 2 or totalalt < 10 or totalref < 10 or len(x)<6:
        return {**meta,'refit_status':'LOW_INFORMATION','log_or_per_decade':np.nan,'or_per_decade':np.nan,'pearson_dispersion':np.nan,'fitted_prob_near_boundary':np.nan}
    X=pd.get_dummies(x.region, prefix='region', dtype=float)
    X=X.drop(columns=[sorted(X.columns)[-1]])
    X['year_per_decade']=(x.year.astype(float)-2014.)/10.
    X=sm.add_constant(X)
    with warnings.catch_warnings(record=True) as logs:
        warnings.simplefilter('always')
        try:
            out=sm.GLM(x[[a,b]].to_numpy(dtype=float),X, family=sm.families.Binomial()).fit(maxiter=30,disp=0)
            slope=float(out.params['year_per_decade']);fitprob=np.asarray(out.fittedvalues)
            dispersion=float(sum(out.resid_pearson**2)/out.df_resid) if out.df_resid>0 else np.nan
            boundary=bool((fitprob<1e-5).any() or (fitprob>1-1e-5).any() or np.any(np.abs(out.params)>15))
            problematic=bool(not out.converged or not np.isfinite(slope) or boundary)
            return {**meta,'refit_status':'BOUNDARY_OR_CONVERGENCE_RISK' if problematic else 'REFIT_OK',
                    'log_or_per_decade':slope if not problematic else np.nan,
                    'or_per_decade':float(np.exp(slope)) if not problematic and abs(slope)<600 else np.nan,
                    'pearson_dispersion':dispersion if not problematic else np.nan,
                    'fitted_prob_near_boundary':boundary}
        except Exception as e:
            return {**meta,'refit_status':'MODEL_ERROR','log_or_per_decade':np.nan,'or_per_decade':np.nan,'pearson_dispersion':np.nan,'fitted_prob_near_boundary':np.nan}

def main(root,out):
    out.mkdir(parents=True,exist_ok=True)
    m=pd.read_csv(root/'06_pilot_2014_2022_adjusted_temporal_models.tsv', sep='\t');r=pd.read_csv(root/'07_pilot_2019_regional_heterogeneity.tsv',sep='\t')
    strata=pd.read_csv(root/'03_model_strata_modern_2014_2022.tsv',sep='\t')
    reg=pd.read_csv(root/'01_full_22gene_analysis_register.tsv',sep='\t')
    feas=pd.read_csv(root/'02_gene_model_feasibility_all22.tsv',sep='\t')
    fits=m[(m.status=='PILOT_MODEL_FITTED') & (m.scenario=='GT_recorded') & (m.genotype_definition=='PURE_GT')].copy()
    strata_lookup={k:g for k,g in strata.groupby(KEY,sort=False,dropna=False)}
    rows=[];check=[]
    for i,model in enumerate(fits.itertuples(index=False),1):
        key=tuple(getattr(model,k) for k in KEY)
        d=strata_lookup.get(key)
        if d is None:raise Exception('No strata '+str(key))
        full=safe_fit(d,'FULL','ALL',model.genotype_definition)
        target=np.log(model.odds_ratio_per_decade)
        if full['refit_status']!='REFIT_OK' or abs(full['log_or_per_decade']-target)>0.001:
            check.append({'gene_symbol':model.gene_symbol,'pos':model.pos,'scenario':model.scenario,'genotype_definition':model.genotype_definition,'reported_or':model.odds_ratio_per_decade,'computed_or':full['or_per_decade'],'status':full['refit_status']})
        for hold_kind in ('YEAR','REGION'):
            distinct=sorted(d.year.unique()) if hold_kind=='YEAR' else sorted(d.region.unique())
            for hold_value in distinct:
                sub=d[d.year!=hold_value] if hold_kind=='YEAR' else d[d.region!=hold_value]
                val=safe_fit(sub,hold_kind,hold_value,model.genotype_definition)
                rows.append({k:getattr(model,k) for k in KEY} | {'genotype_definition':model.genotype_definition,'source_status':model.status,'source_or':model.odds_ratio_per_decade,'source_q':model.exploratory_BH_q,'source_pearson_dispersion':model.pearson_dispersion,'omitted_type':hold_kind,'omitted_value':hold_value}|val)
    loo=pd.DataFrame(rows)
    loo.to_csv(out/'01_leave_one_year_region_model_refits.tsv',sep='\t',index=False)
    status=loo.groupby(['gene_id','gene_symbol','chrom','pos','ref','alt','scenario','genotype_definition','omitted_type']).agg(n_holdouts=('refit_status','size'),n_robust_refits=('refit_status',lambda x:int((x=='REFIT_OK').sum())),n_boundary=('refit_status',lambda x:int((x=='BOUNDARY_OR_CONVERGENCE_RISK').sum())),n_low_information=('refit_status',lambda x:int((x=='LOW_INFORMATION').sum()))).reset_index()
    fitvals=loo[loo.refit_status=='REFIT_OK'].copy()
    fitvals['same_direction']=np.sign(fitvals.log_or_per_decade)==np.sign(np.log(fitvals.source_or))
    fitvals['effect_shift_2x']=abs(fitvals.log_or_per_decade-np.log(fitvals.source_or))>np.log(2)
    agg=fitvals.groupby(['gene_id','gene_symbol','chrom','pos','ref','alt','scenario','genotype_definition','omitted_type'],dropna=False).agg(n_same_direction=('same_direction','sum'),n_large_effect_shift=('effect_shift_2x','sum'),min_OR=('or_per_decade','min'),max_OR=('or_per_decade','max')).reset_index()
    stability=status.merge(agg,how='left',on=['gene_id','gene_symbol','chrom','pos','ref','alt','scenario','genotype_definition','omitted_type'])
    stability['all_refits_successful']=stability.n_robust_refits.eq(stability.n_holdouts)
    stability['direction_consistent_when_fitted']=stability.n_same_direction.eq(stability.n_robust_refits)
    stability['effect_within_twofold_log_OR']=stability.n_large_effect_shift.eq(0)
    stability.to_csv(out/'02_per_variant_leaveout_stability.tsv',sep='\t',index=False)
    records=[]
    all_genes=feas[feas.scenario=='GT_recorded'][['gene_id','gene_symbol','n_sites']].drop_duplicates()
    for g in all_genes.itertuples(index=False):
      for sc in ('GT_recorded','GT_DP5','GT_DP10'):
        for typ in ('PURE_GT','INCLUSIVE_ALT_CARRIER'):
          x=m[(m.gene_id==g.gene_id)&(m.scenario==sc)&(m.genotype_definition==typ)]
          y=r[(r.gene_id==g.gene_id)&(r.scenario==sc)&(r.genotype_definition==typ)]
          w=stability[(stability.gene_id==g.gene_id)&(stability.scenario==sc)&(stability.genotype_definition==typ)]
          wy=w[w.omitted_type=='YEAR']
          records.append({'gene_id':g.gene_id,'gene_symbol':g.gene_symbol,'n_gene_sites':g.n_sites,'scenario':sc,'genotype_definition':typ,
                          'modern_attempted':len(x),'modern_fitted':int((x.status=='PILOT_MODEL_FITTED').sum()),'modern_boundary_or_unfitted':int((x.status!='PILOT_MODEL_FITTED').sum()),
                          'modern_q_lt_005_exploratory':int((x.exploratory_BH_q<.05).sum()),
                          'modern_fitted_dispersion_gt2':int(((x.pearson_dispersion>2)&(x.status=='PILOT_MODEL_FITTED')).sum()),
                          'modern_all_year_leaveouts_ok':int((wy.all_refits_successful).sum()),
                          'modern_year_leaveouts_direction_consistent':int((wy.direction_consistent_when_fitted & wy.all_refits_successful).sum()),
                          'regional_2019_attempted':len(y),'regional_2019_fitted':int((y.status=='PILOT_MODEL_FITTED').sum()),'regional_2019_boundary_or_unfitted':int((y.status!='PILOT_MODEL_FITTED').sum()),
                          'regional_2019_q_lt_005_exploratory':int((y.exploratory_BH_q<.05).sum())})
    gen=pd.DataFrame(records)
    gen.to_csv(out/'03_gene_panel_model_robustness_all22.tsv',sep='\t',index=False)
    k13=m[m.gene_symbol.str.upper().isin(['K-13','K13'])].copy().sort_values(['pos','scenario','genotype_definition'])
    k13.to_csv(out/'04_K13_pilot_effects_uncurated.tsv',sep='\t',index=False)
    c=pd.DataFrame(check)
    if not c.empty:c.to_csv(out/'SOURCE_MODEL_REPRODUCTION_WARNINGS.tsv',sep='\t',index=False)
    with (out/'STAGE8_AUDIT_REPORT.txt').open('w') as fh:
      fh.write('PF22 STAGE 8 — PROVISIONAL PILOT-MODEL ROBUSTNESS AUDIT\n')
      fh.write('No final model eligibility, drug resistance, or selection evidence is inferred.\n')
      fh.write('All 22 nuclear targets in panel; all 6,320 annotated sites in retained source register.\n')
      fh.write(f'Temporal pilot across scenarios: {len(m)} attempts; primary recorded GT/pure genotype pilot fitted: {len(fits)} (other scenarios not refitted).\n')
      fh.write(f'2019 regional attempts: {len(r)}, fitted {(r.status=="PILOT_MODEL_FITTED").sum()}, flagged {(r.status!="PILOT_MODEL_FITTED").sum()}.\n')
      fh.write(f'Model re-fit comparison discrepancies: {len(check)} (see warnings file if >0).\n')
      fh.write(f'Leave-one-year/region fits attempted: {len(loo)}\n')
      fh.write('Refit status counts: '+str(loo.refit_status.value_counts().to_dict())+'\n')
      fh.write(f'Primary recorded-GT pure-genotype fitted model rows with Pearson dispersion >2: {(fits.pearson_dispersion>2).sum()} / {len(fits)}.\n')
      fh.write('Exploratory BH q-values are not evidence of selection. No claim of resistance made.\n')
      fh.write('Leave-out model instability is diagnostic. No multiple-testing correction across sensitivity models here.\n')
      fh.write('Equal treatment: all 22 genes in 03_gene_panel_model_robustness_all22.tsv, including those with zero fitted models.\n')
    return gen,loo,stability,check

if __name__=='__main__':
  ap=argparse.ArgumentParser();ap.add_argument('--stage7-results',type=Path,required=True);ap.add_argument('--outdir',type=Path,required=True);args=ap.parse_args()
  gen,loo,s,check=main(args.stage7_results,args.outdir);print('Done',len(loo),'refits;',len(check),'mismatches; gene rows:',len(gen))
