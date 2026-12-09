#!/usr/bin/env python3
"""Mac-side PCA atlas from Stage15 compact reports. Does not use the VCF."""
import argparse, io, json, pathlib, tarfile
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
P=pathlib.Path
REGIONS={'Western':'#213D65','North Bank':'#963B58','Lower River':'#BA855A','Central River':'#77A5CA','Upper River':'#655687'}
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#435467','axes.labelcolor':'#172C49','text.color':'#172C49','pdf.fonttype':42,'svg.fonttype':'none','figure.facecolor':'white','axes.facecolor':'white'})

def save(fig,d,name):
    for ext in ['png','pdf','svg']:fig.savefig(d/f'{name}.{ext}',dpi=350,bbox_inches='tight',facecolor='white')
    plt.close(fig)

def main():
    a=argparse.ArgumentParser();a.add_argument('archive',type=P);a.add_argument('--out',type=P,default=P('Stage15_PCA_atlas'));args=a.parse_args();args.out.mkdir(parents=True,exist_ok=True)
    with tarfile.open(args.archive,'r:gz') as t:
        names=t.getnames()
        def read(n):return pd.read_csv(t.extractfile(n),sep='\t')
        for member in [n for n in names if n.endswith('/sample_PCs.tsv')]:
            prefix=member.rsplit('/',1)[0];df=read(member);ve=read(prefix+'/variance_explained.tsv').set_index('PC')['percent_total_variance'];pstat=json.load(t.extractfile(prefix+'/pca_status.json'));out=args.out/prefix;out.mkdir(parents=True,exist_ok=True)
            n=len(df);m=pstat['n_pruned_sites'];cohort=prefix.split('/')[0].replace('_',' ');lab=lambda pc: f'{pc} ({ve[pc]:.2f}% of total variance)';years=sorted(df.year_exact.unique());yrmin,yrmax=min(years),max(years);norm=plt.Normalize(yrmin,yrmax if yrmax>yrmin else yrmin+1)
            title=f'{cohort} | {n:,} isolates; {m:,} LD-pruned SNPs'
            for xx,yy in [('PC1','PC2'),('PC2','PC3')]:
                fig,ax=plt.subplots(figsize=(8.4,5.5),layout='constrained')
                sc=ax.scatter(df[xx],df[yy],c=df.year_exact,norm=norm,cmap='Blues',s=17,alpha=.72,edgecolor='#233951',linewidths=.18)
                if len(years)>1:fig.colorbar(sc,ax=ax,label='Collection year',shrink=.8)
                else:ax.text(.02,.98,f'All samples: {yrmin}',transform=ax.transAxes,va='top')
                ax.set(xlabel=lab(xx),ylabel=lab(yy));ax.set_title(title+'\nYear only',loc='left',fontweight='bold');save(fig,out,f'{xx}_{yy}_year')
                fig,ax=plt.subplots(figsize=(8.4,5.5),layout='constrained')
                for reg,color in REGIONS.items():
                    s=df[df.region==reg]
                    if len(s):ax.scatter(s[xx],s[yy],color=color,s=17,alpha=.67,linewidths=0,label=f'{reg} (n={len(s)})')
                ax.legend(frameon=False,loc='best',fontsize=8);ax.set(xlabel=lab(xx),ylabel=lab(yy));ax.set_title(title+'\nRegion only',loc='left',fontweight='bold');save(fig,out,f'{xx}_{yy}_region')
            # Year-region display: actual year is the fill; region is represented by marker shape.
            fig,ax=plt.subplots(figsize=(9,5.8),layout='constrained');markers=['o','s','^','D','v'];sc=None
            for (reg,color),mark in zip(REGIONS.items(),markers):
                s=df[df.region==reg]
                if len(s):sc=ax.scatter(s.PC1,s.PC2,c=s.year_exact,norm=norm,cmap='Blues',marker=mark,s=24,alpha=.78,edgecolor=color,linewidths=.55,label=f'{reg} (n={len(s)})')
            if len(years)>1 and sc is not None:fig.colorbar(sc,ax=ax,label='Collection year',shrink=.8)
            ax.legend(frameon=False,fontsize=8,loc='best');ax.set(xlabel=lab('PC1'),ylabel=lab('PC2'));ax.set_title(title+'\nYear and region',loc='left',fontweight='bold');save(fig,out,'PC1_PC2_year_region')
            regs=[r for r in REGIONS if (df.region==r).any()];fig,axs=plt.subplots(1,len(regs),figsize=(max(8,3.3*len(regs)),3.5),sharex=True,sharey=True,layout='constrained',squeeze=False)
            for ax,r in zip(axs[0],regs):
                s=df[df.region==r];ax.scatter(df.PC1,df.PC2,color='#C4CCD6',s=8,alpha=.12,linewidths=0);sc=ax.scatter(s.PC1,s.PC2,c=s.year_exact,norm=norm,cmap='Blues',s=19,edgecolor='#233951',linewidths=.2);ax.set_title(f'{r}\nn={len(s)}');ax.set_xlabel(lab('PC1'))
            axs[0,0].set_ylabel(lab('PC2'));fig.suptitle(title+' | regional facets',fontweight='bold');
            if len(years)>1:fig.colorbar(sc,ax=list(axs[0]),label='Collection year',shrink=.7)
            save(fig,out,'PC1_PC2_regional_facets')
            # Three original historical sampling strata remain individually identifiable.
            if (df.historical_group!='Contemporary').any():
                fig,ax=plt.subplots(figsize=(8.4,5.5),layout='constrained');cols={'1966–1971 WCR':'#213D65','1984–1990 NBR':'#963B58','2001–2008 WCR':'#6D9CC9','Contemporary':'#B8C0CC'}
                for g in ['Contemporary','1966–1971 WCR','1984–1990 NBR','2001–2008 WCR']:
                    s=df[df.historical_group==g]
                    if len(s):ax.scatter(s.PC1,s.PC2,s=12 if g=='Contemporary' else 25,c=cols[g],alpha=.45 if g=='Contemporary' else .8,label=f'{g} (n={len(s)})',linewidths=0)
                ax.set(xlabel=lab('PC1'),ylabel=lab('PC2'));ax.legend(frameon=False,fontsize=8);ax.set_title(title+'\nHistorical sampling strata',loc='left',fontweight='bold');save(fig,out,'PC1_PC2_historical_strata')
            fig,axs=plt.subplots(1,2,figsize=(10,4.6),layout='constrained')
            for ax,c,labx in zip(axs,['raw_GT_callability','pruned_pure_callability'],['Raw Stage 14 callability (%)','Pruned pure-genotype callability (%)']):
                ax.scatter(df[c]*100,df.PC1,s=13,color='#375F89',alpha=.55,linewidths=0);r=df[c].corr(df.PC1);ax.set(xlabel=labx,ylabel=lab('PC1'));ax.set_title('Pearson r = '+(f'{r:.3f}' if np.isfinite(r) else 'undefined'),loc='left')
            fig.suptitle(title+' | callability diagnostics',fontweight='bold');save(fig,out,'PC1_callability_diagnostics')
            fig,ax=plt.subplots(figsize=(7,4.3),layout='constrained');ax.bar(ve.index,ve.values,color='#375F89');ax.set_ylabel('Percent of total variance');ax.set_title(title+'\nScree plot',loc='left',fontweight='bold');save(fig,out,'scree')
            df.to_csv(out/'sample_PCs.tsv',sep='\t',index=False);print('Generated atlas:',out)
        print('Read status:',json.load(t.extractfile('STAGE15_STATUS.json'))['status'])
if __name__=='__main__':main()
