"""Static scientific comparison with paired locus-bootstrap intervals."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from common import config,panels

def main():
    p=argparse.ArgumentParser();p.add_argument('--report-dir',type=Path,required=True);a=p.parse_args()
    data=pd.read_csv(a.report_dir/'performance.csv');order=panels()
    labels=['In-sample']+[f'{int(p.split("_")[1]):,}' for p in order[1:]]
    names={'RSS':'SuSiE-RSS','IW':'SuSiE-IW','CARMA':'CARMA','CARMA_SuSiE':'CARMA → SuSiE'}
    colors=['#D55E00','#0072B2','#009E73','#8C6BB1'];markers=['o','s','^','D']
    fig,axes=plt.subplots(1,3,figsize=(12,3.7))
    for ax,metric,title in zip(axes,['mean_cs','coverage','power'],['Number of credible sets','Credible-set coverage','Causal-variant power']):
        for k,method in enumerate(config()['methods']):
            g=data[data.method.eq(method)].set_index('panel').reindex(order)
            y=g[metric].to_numpy();lo=g[metric+'_lo'].to_numpy();hi=g[metric+'_hi'].to_numpy()
            x=np.arange(len(order))+(k-1.5)*.07
            ax.errorbar(x,y,yerr=np.maximum(0,np.array([y-lo,hi-y])),color=colors[k],marker=markers[k],
                markersize=4,linewidth=1,capsize=2,label=names[method])
        ax.set_title(title,fontsize=11);ax.set_xticks(range(len(order)),labels,rotation=35,ha='right')
        ax.set_xlabel('LD reference sample size');ax.grid(axis='y',alpha=.2)
        if metric=='coverage':ax.axhline(.95,color='gray',linestyle=':',linewidth=1)
        if metric!='mean_cs':ax.set_ylim(-.03,1.04)
    handles,legend=axes[0].get_legend_handles_labels();fig.legend(handles,legend,loc='lower center',ncol=4,frameon=False)
    fig.tight_layout(rect=(0,.12,1,1))
    for ext in ['png','pdf']:fig.savefig(a.report_dir/f'CARMA-reference-mismatch.{ext}',dpi=180,bbox_inches='tight')
    plt.close(fig)

if __name__=='__main__':main()
