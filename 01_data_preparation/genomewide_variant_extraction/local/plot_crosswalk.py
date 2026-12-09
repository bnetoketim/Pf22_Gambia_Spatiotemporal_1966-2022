#!/usr/bin/env python3
"""Crosswalk coverage figure: public-release matching, not callset provenance."""
import csv,argparse
from pathlib import Path

def main():
    p=argparse.ArgumentParser();p.add_argument('--table',required=True);p.add_argument('--outprefix',required=True);a=p.parse_args()
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    with open(a.table) as f:r=list(csv.DictReader(f,delimiter='\t'))
    r.sort(key=lambda x:int(x['collection_year']))
    years=[x['collection_year'] for x in r]
    a0=[int(x['n_study']) for x in r];b0=[int(x['n_pf7_metadata_matches']) for x in r];c0=[int(x['n_pf8_metadata_matches']) for x in r]
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'svg.fonttype':'none'})
    fig,ax=plt.subplots(figsize=(11,4.7))
    positions=list(range(len(years)))
    ax.bar(positions,a0,width=.78,color='#d8dfdf',label='All study isolates')
    ax.bar([p-.15 for p in positions],c0,width=.29,color='#397177',label='Pf8 metadata ID match')
    ax.bar([p+.15 for p in positions],b0,width=.29,color='#9e7855',label='Pf7 metadata ID match')
    ax.set_xticks(positions,years,rotation=45,ha='right')
    ax.set(ylabel='Number of sample IDs',xlabel='Collection year')
    ax.set_title('Study sample overlap with public MalariaGEN release metadata',loc='left',fontweight='bold')
    ax.legend(frameon=False,ncol=3,loc='upper left');ax.spines[['top','right']].set_visible(False)
    ax.grid(axis='y',alpha=.18)
    idx=years.index('2022')
    ax.annotate('No Pf8 matches in 2022',xy=(idx,a0[idx]*.35),xytext=(idx-4,max(a0)*.8),
       arrowprops=dict(arrowstyle='-',color='#6a6060',lw=.8),fontsize=9,color='#554b4b')
    fig.text(.08,.02,'Exact metadata-ID matches; not evidence that the merged genotypes originated from Pf7/Pf8.',fontsize=8,color='#566268')
    fig.tight_layout(rect=[0,.05,1,1])
    for typ in ['png','svg']:fig.savefig(a.outprefix+'.'+typ,dpi=360,bbox_inches='tight')
    plt.close(fig)
if __name__=='__main__':main()
