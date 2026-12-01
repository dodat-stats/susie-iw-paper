"""Experiment 2 performance and native RSparsePro fallback; no refitting."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import PercentFormatter

METHODS=['RSS','IW','RSparsePro','RSparsePro relaxed']
LABELS=['SuSiE-RSS','SuSiE-IW','RSparsePro','Relaxed RSparsePro']
COLORS=['#D55E00','#0072B2','#8C6BB1','#009E73']
MARKERS=['s','o','D','s']

def render(out,cfg):
 out=Path(out);panels=['in_sample']+[f'ref_{n}' for n in cfg['simulation']['reference_sizes']]
 fits=pd.read_csv(out/'all_fits.csv');f=fits[fits.design.eq('unrestricted') & fits.method.isin(METHODS[2:])].copy()
 assert f.scored.eq(True).all() and not f.duplicated(['region','draw','panel','method']).any()
 assert f.fallback_single_effect.isin([True,False]).all()
 assert (f.fallback_single_effect==(f.model_L==1)).all()
 regions=np.sort(f.region.unique());n=len(regions);draws=cfg['simulation']['n_draws']
 assert n==cfg['simulation']['n_regions']
 weights=np.random.default_rng(cfg['reporting']['bootstrap_seed']).multinomial(n,np.full(n,1/n),size=cfg['reporting']['bootstrap_replicates'])
 rows=[];boot={}
 for panel in panels:
  for method in METHODS[2:]:
   g=f[(f.panel==panel)&(f.method==method)]
   assert len(g)==n*draws and (g.groupby('region').size()==draws).all()
   counts=g.groupby('region').fallback_single_effect.sum().reindex(regions).to_numpy(dtype=float)
   b=np.sum(weights*counts[None,:],axis=1)/(n*draws);boot[(panel,method)]=b
   lo,hi=np.quantile(b,[.025,.975])
   rows.append(dict(panel=panel,method=method,n_fits=len(g),n_fallback=int(counts.sum()),rate=counts.sum()/len(g),lower=lo,upper=hi))
 summary=pd.DataFrame(rows);summary.to_csv(out/'fallback_frequency.csv',index=False)
 differences=[]
 for panel in panels:
  g=summary[summary.panel==panel].set_index('method');b=boot[(panel,METHODS[2])]-boot[(panel,METHODS[3])]
  lo,hi=np.quantile(b,[.025,.975]);differences.append(dict(panel=panel,default_minus_relaxed=g.loc[METHODS[2],'rate']-g.loc[METHODS[3],'rate'],lower=lo,upper=hi))
 pd.DataFrame(differences).to_csv(out/'fallback_paired_difference.csv',index=False)
 agg=pd.read_csv(out/'performance.csv')
 plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.titlesize':11,'axes.linewidth':.6,'axes.edgecolor':'#666666','xtick.major.width':.6,'ytick.major.width':.6,'pdf.fonttype':42,'ps.fonttype':42})
 fig,axes=plt.subplots(2,2,figsize=(10.2,7.7));fig.subplots_adjust(left=.085,right=.98,top=.94,bottom=.25,wspace=.25,hspace=.58)
 handles=[];x=np.arange(len(panels));labels=['In-sample']+[f'{n/1000:g}k' if n>=1000 else str(n) for n in cfg['simulation']['reference_sizes']]
 for j,(metric,title) in enumerate([('mean_cs','Number of reported CSs'),('coverage','Coverage'),('power','Power'),('fallback','Single-effect fallback')]):
  ax=axes.flat[j];ax.spines[['top','right']].set_visible(False);ax.grid(axis='y',color='#e6eaf0',lw=.6);ax.set_axisbelow(True)
  for k,(method,color,marker) in enumerate(zip(METHODS,COLORS,MARKERS)):
   if metric=='fallback':
    if k<2:continue
    g=summary[summary.method==method].set_index('panel').loc[panels];y=g.rate;lo=g.lower;hi=g.upper
   else:
    g=agg[(agg.design=='unrestricted')&(agg.method==method)].set_index('panel').loc[panels];y=g[metric];lo=g[metric+'_lo'];hi=g[metric+'_hi']
   ax.errorbar(x,y,yerr=np.vstack([y-lo,hi-y]).clip(min=0),color=color,fmt='none',elinewidth=.8,capsize=2,alpha=.7)
   line,=ax.plot(x,y,color=color,marker=marker,ms=5,mfc='white' if k in [1,3] else color,lw=1.6,label=LABELS[k])
   if j==0:handles.append(line)
   if method=='RSS' and metric!='fallback':ax.axhline(y.iloc[0],color='#444444',ls='--',lw=.9)
  if metric=='coverage':ax.axhline(.95,color='#777777',ls=':',lw=1)
  ax.set_xticks(x,labels,rotation=25,ha='right');ax.set_xlabel(r'Reference size, $N_0$',labelpad=5);ax.set_title(title,pad=10)
  ax.text(-.14,1.06,'ABCD'[j],transform=ax.transAxes,fontweight='bold',fontsize=13)
  if metric in ['coverage','power']:
   ax.set_ylim(0,1.035);ax.set_yticks(np.arange(0,1.01,.25));ax.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
  elif metric=='fallback':
   upper=max(.3,np.ceil(summary.upper.max()*10)/10);ax.set_ylim(-.008,upper+.008);ax.set_yticks(np.arange(0,upper+.001,.1));ax.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
  else:ax.set_ylim(0,10);ax.set_yticks(np.arange(0,11,2))
 fig.legend(handles=handles,loc='lower center',bbox_to_anchor=(.5,.065),ncol=4,frameon=False,fontsize=9,columnspacing=1.5,handletextpad=.5)
 ref=[Line2D([],[],color='#444444',ls='--',lw=.9,label='SuSiE-RSS (in-sample LD; A-C)'),Line2D([],[],color='#777777',ls=':',lw=1,label='95% target (B)')]
 fig.legend(handles=ref,loc='lower center',bbox_to_anchor=(.5,.025),ncol=2,frameon=False,fontsize=9)
 for ext in ['pdf','png']:fig.savefig(out/f'RSparsePro-reference-mismatch.{ext}',dpi=220,facecolor='white')
 plt.close(fig)
 return summary

if __name__=='__main__':
 import argparse,json
 p=argparse.ArgumentParser();p.add_argument('--report-dir',required=True,type=Path);a=p.parse_args()
 print(render(a.report_dir,json.loads((a.report_dir/'config.json').read_text())).to_string(index=False))
