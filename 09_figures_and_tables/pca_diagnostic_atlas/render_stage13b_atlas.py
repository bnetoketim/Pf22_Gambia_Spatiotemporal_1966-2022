#!/usr/bin/env python3
"""Render publication-quality *technical* PCA diagnostics from Stage 13 results.

No fresh PCA or SNP filtering is performed here; plots reuse the exact Stage 13
PC scores and label them with metadata. Never treat these PCs as ancestry PCs.
"""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable

REGIONS=['Central River','Lower River','North Bank','Upper River','Western']
REGION_COLOR={
 'Central River':'#447276',
 'Lower River':'#AC8563',
 'North Bank':'#897292',
 'Upper River':'#536D93',
 'Western':'#9E6262'
}
YEAR_COLOR={2019:'#476E8D',2022:'#A66C5A'}
YEAR_MARKER={2019:'o',2022:'^'}
TEXT='#24323A'
GREY='#7D8B93'

plt.rcParams.update({
 'font.family':'DejaVu Sans', 'font.size':9.0,
 'axes.titlesize':11, 'axes.labelsize':10,
 'axes.spines.top':False, 'axes.spines.right':False,
 'axes.edgecolor':'#C5CCD0', 'axes.labelcolor':TEXT, 'text.color':TEXT,
 'xtick.color':TEXT, 'ytick.color':TEXT,
 'grid.color':'#E3E8EB','grid.alpha':0.7,
 'figure.facecolor':'white', 'savefig.facecolor':'white',
 'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none'
})

def grouped_r2(x,categories):
    vals=np.asarray(x,dtype=float)
    mn=float(vals.mean());ss=float(((vals-mn)**2).sum())
    if ss==0:return float('nan')
    z=np.asarray(categories)
    return sum((z==g).sum()*(vals[z==g].mean()-mn)**2 for g in np.unique(z)) /ss

class Atlas:
    def __init__(self,source,output):
        self.src=Path(source);self.out=Path(output)
        for ext in ('png','pdf','svg'): (self.out/'figures'/ext).mkdir(parents=True,exist_ok=True)
        (self.out/'tables').mkdir(parents=True,exist_ok=True)
        self.manifest=[]
    def load(self,code):
        sub=code+'_sample_PCs.tsv';p=self.src/sub
        if not p.exists(): raise FileNotFoundError(f'Missing Stage 13 PCs: {p}')
        df=pd.read_csv(p,sep='\t')
        need={'sample_id','PC1','PC2','year','region','panel_site_pure_call_rate'}
        if not need.issubset(df.columns): raise ValueError(f'Wrong Stage13 columns in {sub}: {need-set(df.columns)}')
        df['year']=df['year'].astype(int)
        return df
    def finish(self,fig,name,desc,scope,n,nsites,**kw):
        fig.text(.5,.007,'TECHNICAL DIAGNOSTIC • 22 selected candidate genes • not genome-wide ancestry inference',
                 ha='center',va='bottom',fontsize=7,color=GREY)
        fig.savefig(self.out/'figures'/'png'/(name+'.png'),dpi=400,bbox_inches='tight',pad_inches=.12)
        fig.savefig(self.out/'figures'/'pdf'/(name+'.pdf'),bbox_inches='tight',pad_inches=.12)
        fig.savefig(self.out/'figures'/'svg'/(name+'.svg'),bbox_inches='tight',pad_inches=.12)
        plt.close(fig)
        self.manifest.append(dict(name=name,scope=scope,n_samples=n,n_variable_sites=nsites,
                                  method='RECOLOUR_EXISTING_STAGE13_PCS',status='DIAGNOSTIC_NOT_ANCESTRY',
                                  description=desc,**kw))
    def axes(self,ax,title,model,show_legend=True):
        ax.axhline(0,color='#CBD3D7',lw=.7,zorder=0); ax.axvline(0,color='#CBD3D7',lw=.7,zorder=0)
        ax.set_xlabel(f'PC1 ({model[0]*100:.1f}% of selected-panel variance)')
        ax.set_ylabel(f'PC2 ({model[1]*100:.1f}% of selected-panel variance)')
        ax.set_title(title,loc='left',fontweight='bold',pad=11)
        ax.grid(lw=.6,zorder=0)
    def scatter(self,ax,d,colourby,alpha=.62,small=False):
        if colourby=='year':
            for y in sorted(d.year.unique()):
                a=d[d.year==y]
                ax.scatter(a.PC1,a.PC2,marker=YEAR_MARKER.get(y,'o'),s=22 if small else 29,
                           color=YEAR_COLOR.get(y,'#4D6068'),alpha=alpha,edgecolor='none',label=f'{y} (n={len(a)})',rasterized=False)
        elif colourby=='region':
            for r in REGIONS:
                a=d[d.region==r]
                if a.empty:continue
                ax.scatter(a.PC1,a.PC2,s=23 if small else 27,color=REGION_COLOR[r],
                           alpha=alpha,edgecolor='none',label=f'{r} (n={len(a)})',rasterized=False)
        elif colourby=='year_region':
            for r in REGIONS:
                for y in sorted(d.year.unique()):
                    a=d[(d.region==r)&(d.year==y)]
                    if a.empty:continue
                    ax.scatter(a.PC1,a.PC2,s=29 if not small else 23,
                               color=REGION_COLOR[r],marker=YEAR_MARKER.get(y,'o'),
                               alpha=alpha,edgecolor='none',label=f'{r} · {y} (n={len(a)})')
        elif colourby=='callability':
            q=ax.scatter(d.PC1,d.PC2,c=d.panel_site_pure_call_rate,cmap='cividis',
                         norm=Normalize(vmin=0.7,vmax=1),s=24,alpha=.8,edgecolor='none')
            cb=ax.figure.colorbar(q,ax=ax,shrink=.77,pad=.02)
            cb.set_label('Pure-GT call rate among selected panel sites')
        return ax
    def single(self,code,filename,title,mode,var):
        d=self.load(code)
        fig,ax=plt.subplots(figsize=(7.7,5.45))
        self.scatter(ax,d,mode)
        self.axes(ax,f'{title}\n{len(d)} isolates · {var} candidate-gene sites',
                  varstats[code])
        if mode!='callability':
            ax.legend(loc='center left',bbox_to_anchor=(1.02,.5),frameon=False,
                      fontsize=8.3,markerscale=1.3)
            fig.subplots_adjust(right=.73)
        else:fig.subplots_adjust(right=.85)
        self.finish(fig,filename,f'Existing Stage 13 PC1/PC2 scores, shaded by {mode}',code,len(d),var)
    def facets(self,code,filename,title,mode,var):
        d=self.load(code)
        groups=sorted(d.year.unique()) if mode=='year' else [r for r in REGIONS if r in set(d.region)]
        n=len(groups); ncols=2 if n==2 else 3
        nrows=int(np.ceil(n/ncols))
        fig,axes=plt.subplots(nrows,ncols,figsize=(ncols*4.2,nrows*3.6),squeeze=False,sharex=True,sharey=True)
        xmin,xmax=d.PC1.min(),d.PC1.max(); ymin,ymax=d.PC2.min(),d.PC2.max()
        mx=max(.2,(xmax-xmin)*.06);my=max(.2,(ymax-ymin)*.06)
        for idx,ax in enumerate(axes.flat):
            if idx>=n: ax.axis('off');continue
            g=groups[idx]
            a=d[d.year==g] if mode=='year' else d[d.region==g]
            if mode=='year': self.scatter(ax,a,'region',alpha=.75,small=True)
            else:self.scatter(ax,a,'year' if len(d.year.unique())>1 else 'region',alpha=.75,small=True)
            ax.set_xlim(xmin-mx,xmax+mx);ax.set_ylim(ymin-my,ymax+my)
            self.axes(ax,f'{g} · n={len(a)}',varstats[code])
        fig.suptitle(f'{title} — stratified by {mode}\nFacets share PCA axes and are not separately fitted PCAs',
                     x=.08,y=.99,ha='left',fontweight='bold',fontsize=12)
        fig.subplots_adjust(left=.09,right=.97,bottom=.09,top=.86,wspace=.26,hspace=.32)
        self.finish(fig,filename,f'Facet views of same PC fit separated by {mode}',code,len(d),var)
    def call_corr(self,code,filename,title,var):
        d=self.load(code); r=d[['PC1','panel_site_pure_call_rate']].corr().iloc[0,1]
        fig,ax=plt.subplots(figsize=(7.6,5.1))
        for y in sorted(d.year.unique()):
            a=d[d.year==y]
            ax.scatter(a.PC1,a.panel_site_pure_call_rate,s=24,alpha=.52,
                       c=YEAR_COLOR.get(y,'#444'),marker=YEAR_MARKER.get(y,'o'),edgecolor='none',label=f'{y} (n={len(a)})')
        ax.set_xlabel('PC1 score');ax.set_ylabel('Pure-GT call rate among selected panel sites')
        ax.set_title(f'{title}: PC1 tracks panel genotype completeness\nPearson r = {r:+.3f} · not an ancestry interpretation',loc='left',fontweight='bold')
        ax.grid(lw=.6)
        ax.legend(frameon=False,loc='best') if len(d.year.unique())>1 else None
        self.finish(fig,filename,f'PC1 versus panel-site genotype completeness (r={r:+.3f})',code,len(d),var)
    def hist_overlap(self):
        cross=pd.read_csv(self.src/'08_Pf7_Pf8_public_metadata_sample_crosswalk.tsv',sep='\t',dtype={'year_exact':int})
        cross['matched']=np.select([(cross.Pf8_matched=='YES'),(cross.Pf7_matched=='YES')],['Pf8-listed','Pf7-listed only'],default='Neither')
        # Pf7 is a strict subset of Pf8 matches for the current uploaded results.
        total=cross.groupby('year_exact').size().rename('n_total')
        both=((cross.Pf7_matched=='YES')&(cross.Pf8_matched=='YES')).sum()
        label_counts=pd.DataFrame({'variable':['n_study','n_pf7_matched','n_pf8_matched','n_both','n_neither'],
                 'value':[len(cross),(cross.Pf7_matched=='YES').sum(),(cross.Pf8_matched=='YES').sum(),both,((cross.Pf7_matched=='NO')&(cross.Pf8_matched=='NO')).sum()]})
        label_counts.to_csv(self.out/'tables'/'01_source_crosswalk_overview.tsv',sep='\t',index=False)
        by=cross.groupby(['year_exact','matched']).size().unstack(fill_value=0).reindex(columns=['Pf8-listed','Pf7-listed only','Neither'],fill_value=0)
        by.to_csv(self.out/'tables'/'02_crosswalk_coverage_by_year.tsv',sep='\t')
        yrs=by.index.to_numpy()
        fig,ax=plt.subplots(figsize=(12,5.3))
        bottom=np.zeros(len(yrs))
        for label,c in [('Pf8-listed','#4D708B'),('Pf7-listed only','#86A4A4'),('Neither','#B78269')]:
            v=by[label].to_numpy()
            ax.bar(range(len(yrs)),v,bottom=bottom,label=label,color=c,width=.72)
            bottom+=v
        ax.set_xticks(range(len(yrs)),[str(x) for x in yrs],rotation=45,ha='right')
        ax.set_ylabel('Number of study isolates');ax.set_xlabel('Collection year')
        ax.set_title('Public-release sample IDs do not cover all study years\nPf7 and Pf8 listing is not proof of genotype-call provenance',loc='left',fontweight='bold')
        ax.legend(frameon=False,ncol=3,loc='upper right')
        ax.grid(axis='y',lw=.5)
        self.finish(fig,'17_public_release_sample_coverage_by_year',
                    'Exact sample-ID overlap with Pf7/Pf8 metadata, by collection year',
                    'FULL_STUDY_SOURCE_METADATA',len(cross),None)
        d=cross[cross.year_exact.isin([2019,2022])].copy()
        cnt=d.groupby(['year_exact','region','matched']).size().unstack(fill_value=0).reindex(columns=by.columns,fill_value=0)
        cnt.to_csv(self.out/'tables'/'03_2019_2022_source_crosswalk_by_region.tsv',sep='\t')
        items=cnt.reset_index(); labels=[f'{r} · {yr}' for yr,r in zip(items.year_exact,items.region)]
        fig,ax=plt.subplots(figsize=(9.3,5.25)); bottom=np.zeros(len(items))
        for label,c in [('Pf8-listed','#4D708B'),('Pf7-listed only','#86A4A4'),('Neither','#B78269')]:
            v=items[label].to_numpy()
            ax.barh(range(len(items)),v,left=bottom,label=label,color=c,height=.68)
            bottom+=v
        ax.set_yticks(range(len(items)),labels);ax.invert_yaxis();ax.set_xlabel('Number of study isolates')
        ax.set_title('Genome-wide source-release coverage gaps in 2019 and 2022',loc='left',fontweight='bold')
        ax.legend(frameon=False,loc='lower right',fontsize=8)
        ax.grid(axis='x',lw=.5)
        self.finish(fig,'18_public_release_2019_2022_by_region',
                    'Exact sample-ID overlap by year and region',
                    'FULL_STUDY_SOURCE_METADATA',len(d),None)
    def gene_coverage(self):
        d=pd.read_csv(self.src/'03_all22_gene_year_region_DP5_QC.tsv',sep='\t')
        d['called']=d['n_pure_REF_cells']+d['n_pure_ALT_cells']+d['n_mixed_cells']
        d['expected']=d['n_samples']*d['n_gene_annotated_sites']
        t=d.groupby(['gene_symbol','year'],as_index=False)[['called','expected']].sum()
        t['called_rate']=t.called/t.expected
        piv=t.pivot(index='gene_symbol',columns='year',values='called_rate')
        order=d[['gene_id','gene_symbol']].drop_duplicates().sort_values('gene_id').gene_symbol.tolist()
        piv=piv.reindex(index=order)
        piv.to_csv(self.out/'tables'/'04_gene_year_dp5_GT_callability.tsv',sep='\t')
        fig,ax=plt.subplots(figsize=(6.9,8.1))
        im=ax.imshow(piv.to_numpy(),vmin=0,vmax=1,cmap='cividis',aspect='auto')
        ax.set_yticks(range(len(piv.index)),piv.index)
        ax.set_xticks(range(len(piv.columns)),[str(i) for i in piv.columns])
        for i in range(len(piv)):
            for j in range(len(piv.columns)):
                v=float(piv.iloc[i,j]);ax.text(j,i,f'{100*v:.0f}%',ha='center',va='center',color='white' if v<.4 else TEXT,fontsize=8)
        fig.colorbar(im,ax=ax,pad=.03,shrink=.78,label='Proportion of gene-site genotype cells called at DP ≥5')
        ax.set_title('All 22 genes: 2019 versus 2022 DP ≥5 callability\nYear-only view; geographic composition differs',loc='left',fontweight='bold',pad=10)
        fig.subplots_adjust(left=.19,right=.86,top=.91,bottom=.055)
        self.finish(fig,'19_all22_gene_year_DP5_callability',
                    'Gene-by-year technical completeness; not PCA',
                    'ALL22_GENE_YEAR_QC',921,6320)
    def historical_gene_year(self,stage5_path):
        p=Path(stage5_path)
        if not p.exists():
            print(f'SKIP full 1966–2022 gene-year callability (Stage 5 table not found: {p})')
            return
        tab=pd.read_csv(p,sep='\t')
        need={'gene_symbol','gene_id','year','scenario','n_samples','n_called','n_genotype_observations'}
        if not need.issubset(tab.columns): raise ValueError(f'Stage 5 gene-year columns missing: {need-set(tab.columns)}')
        order=tab[['gene_id','gene_symbol']].drop_duplicates().sort_values('gene_id').gene_symbol.tolist()
        for scenario,serial in [('GT_recorded','21'),('GT_DP5','22')]:
            one=tab[tab.scenario==scenario].copy()
            if one.empty:continue
            one['completeness']=one['n_called']/one['n_genotype_observations']
            pivot=one.pivot(index='gene_symbol',columns='year',values='completeness').reindex(index=order)
            if pivot.shape[0]!=22:raise ValueError('Expected 22 genes from Stage 5')
            pivot.to_csv(self.out/'tables'/f'06_all22_{scenario}_full_historical_year_completeness.tsv',sep='\t')
            ns=one.groupby('year').n_samples.max().reindex(pivot.columns)
            fig,ax=plt.subplots(figsize=(13.2,8.7))
            im=ax.imshow(pivot.to_numpy(),vmin=0,vmax=1,aspect='auto',cmap='cividis')
            ax.set_yticks(range(len(pivot.index)),pivot.index,fontsize=8.8)
            ax.set_xticks(range(len(pivot.columns)),[f'{y}\nn={int(ns.loc[y])}' for y in pivot.columns],fontsize=7.7)
            ax.tick_params(axis='x',rotation=60)
            cbar=fig.colorbar(im,ax=ax,shrink=.78,pad=.018)
            cbar.set_label('Proportion of gene-site genotype cells called')
            ax.set_xlabel('Collection year (n=sampled isolates)',labelpad=9)
            ax.set_title(f'All 22 genes × all 18 collection years, {"recorded GT" if scenario=="GT_recorded" else "DP ≥5"}\nTechnical genotype availability, not a PCA or biological trajectory',loc='left',fontweight='bold',pad=15)
            ax.set_xticks(np.arange(-.5,len(pivot.columns),1),minor=True)
            ax.set_yticks(np.arange(-.5,len(pivot.index),1),minor=True)
            ax.grid(which='minor',color='white',linewidth=.18,alpha=.6)
            ax.tick_params(which='minor',bottom=False,left=False)
            fig.subplots_adjust(left=.11,right=.92,bottom=.19,top=.87)
            self.finish(fig,f'{serial}_all22_1966_2022_{scenario}_callability',
                        f'Historical year-only 22-gene QC heatmap for {scenario} (not PCA)',
                        'ALL22_FULL_HISTORICAL_YEAR_QC',1969,6320)

    def stats(self):
        rows=[]
        for code,n_sites in CODES.items():
            d=self.load(code)
            d['year_region']=d.year.astype(str)+' · '+d.region
            for pc in ('PC1','PC2'):
                x=d[pc].to_numpy()
                rows.append(dict(model=code,n_samples=len(d),n_variable_sites=n_sites,PC=pc,
                    r_callability=np.corrcoef(x,d.panel_site_pure_call_rate.to_numpy())[0,1],
                    r2_year=grouped_r2(x,d.year) if len(d.year.unique())>1 else np.nan,
                    r2_region=grouped_r2(x,d.region),
                    r2_year_region=grouped_r2(x,d.year_region),
                    note='DESCRIPTIVE_ONLY_NO_ASSOCIATION_TEST'))
        s=pd.DataFrame(rows)
        s.to_csv(self.out/'tables'/'05_PC_exploratory_metadata_association_diagnostics.tsv',sep='\t',index=False)
        t=s[s.PC=='PC1']; lab=['2019 / all regions','2019+2022 / matched regions','2019 / 5kb-thinned','2019+2022 / 5kb-thinned']
        t=t.set_index('model').loc[list(CODES)]
        fig,ax=plt.subplots(figsize=(9.5,5.4))
        y=np.arange(len(t));h=.22
        for i,(name,col) in enumerate([('|r| with callability','#A76D60'),('R² region','#4B708B'),('R² year','#6C917E')]):
            vals=(t.r_callability.abs() if i==0 else t.r2_region if i==1 else t.r2_year).fillna(0).values
            ax.barh(y+(i-1)*h,vals,height=h,color=col,label=name)
        ax.set_yticks(y,lab);ax.invert_yaxis();ax.set_xlim(0,1.02)
        ax.set_xlabel('Exploratory diagnostic (correlation magnitude or group R²)')
        ax.set_title('PC1 is strongly associated with callability across all panel fits\nMetrics are descriptive; no p-values or ancestry conclusions',loc='left',fontweight='bold')
        ax.legend(frameon=False,loc='lower right'); ax.grid(axis='x',lw=.5)
        self.finish(fig,'20_pc1_callability_vs_metadata_diagnostics',
                    'Call-rate association compared with descriptive year/region separation',
                    'PANEL_QC_SYNTHESIS',None,None)
    def write_manifest(self):
        pd.DataFrame(self.manifest).to_csv(self.out/'FIGURE_MANIFEST.tsv',sep='\t',index=False)
        print(f'Generated {len(self.manifest)} figures, each in PDF / SVG / 400-dpi PNG.')

# Values are from the user-provided Stage13 report, not recomputed eigenvalues.
varstats={
 '05_2019_five_regions':(.06305933599838696,.030185708546902026),
 '05_2019_2022_three_matched_regions':(.05983223706202719,.032372050177573296),
 '06_2019_five_regions_5kb_thinned':(.0981367738796479,.06871951399812146),
 '06_2019_2022_three_matched_regions_5kb_thinned':(.0877004663650998,.07494750813906903),
}
CODES={
 '05_2019_five_regions':84,
 '05_2019_2022_three_matched_regions':108,
 '06_2019_five_regions_5kb_thinned':20,
 '06_2019_2022_three_matched_regions_5kb_thinned':21,
}

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--root',default='/Users/blessednseetoketim/Documents/non_conventional_manuscript/plasmodium/')
    p.add_argument('--source',default=None)
    p.add_argument('--output',default=None)
    p.add_argument('--stage5-table',default=None,help='Optional all-22-gene historical-year table')
    a=p.parse_args()
    root=Path(a.root).expanduser()
    src=Path(a.source) if a.source else root/'Pf22_Stage13_StructureReadiness_v1/results'
    out=Path(a.output) if a.output else root/'Pf22_Stage13b_PCA_DiagnosticAtlas_v1/results'
    atlas=Atlas(src,out)
    mat='05_2019_2022_three_matched_regions';th='06_2019_2022_three_matched_regions_5kb_thinned';one='05_2019_five_regions';oneth='06_2019_five_regions_5kb_thinned'
    atlas.single(mat,'01_matched_year_only','2019 versus 2022 · year-only colouring','year',108)
    atlas.single(mat,'02_matched_region_only','2019 + 2022 · region-only colouring','region',108)
    atlas.single(mat,'03_matched_year_region_joint','2019 + 2022 · joint year and region','year_region',108)
    atlas.facets(mat,'04_matched_year_facets','2019 + 2022 matched-cohort PCA','year',108)
    atlas.facets(mat,'05_matched_region_facets','2019 + 2022 matched-cohort PCA','region',108)
    atlas.single(mat,'06_matched_callability_gradient','2019 + 2022 · genotype completeness overlay','callability',108)
    atlas.call_corr(mat,'07_matched_pc1_vs_callability','2019 + 2022',108)
    atlas.single(th,'08_matched_5kb_thinned_year_only','2019 versus 2022 · 5 kb thinned','year',21)
    atlas.single(th,'09_matched_5kb_thinned_region_only','2019 + 2022 · 5 kb thinned','region',21)
    atlas.single(th,'10_matched_5kb_thinned_joint','2019 + 2022 · 5 kb thinned','year_region',21)
    atlas.call_corr(th,'11_matched_5kb_thinned_pc1_vs_callability','2019 + 2022, 5 kb thinned',21)
    atlas.single(one,'12_2019_five_region_only','2019 five-region cohort','region',84)
    atlas.facets(one,'13_2019_region_facets','2019 five-region cohort','region',84)
    atlas.call_corr(one,'14_2019_pc1_vs_callability','2019 five-region cohort',84)
    atlas.single(oneth,'15_2019_5kb_thinned_region_only','2019 · 5 kb thinned','region',20)
    atlas.call_corr(oneth,'16_2019_5kb_thinned_pc1_vs_callability','2019, 5 kb thinned',20)
    atlas.hist_overlap()
    atlas.gene_coverage()
    stage5=Path(a.stage5_table) if a.stage5_table else root/'Pf22_Stage5_22Gene_v2/results/gene_year_GT_completeness_all22.tsv'
    atlas.historical_gene_year(stage5)
    atlas.stats()
    atlas.write_manifest()
if __name__=='__main__':main()
