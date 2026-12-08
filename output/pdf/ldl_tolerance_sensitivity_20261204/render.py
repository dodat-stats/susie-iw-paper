from pathlib import Path
import shutil
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

OUT=Path(__file__).resolve().parent
PROJECT=OUT.parents[2]
d=pd.read_csv(OUT/'rows.tsv',sep='\t')
tr=pd.read_csv(OUT/'traces.tsv',sep='\t')
s=pd.read_csv(OUT/'summaries.tsv',sep='\t')
plt.rcParams.update({'font.family':'Arial','font.size':15,'axes.titlesize':16,
                     'pdf.fonttype':42,'ps.fonttype':42,'axes.spines.top':True,
                     'axes.spines.right':True})
cscols=['#1C86EE','#008B00','#6A3D9A','#FF7F00','#FFD700']
startcols=['#0072B2','#D55E00','#009E73','#CC79A7']
starts=[100,1000,5000,10000]
ids=['chr19:11091630:G:T','chr19:11120527:G:A','chr19:11131631:G:C',
     'chr19:11105941:G:A','chr19:11052925:G:T']
fig=plt.figure(figsize=(16,13.2))
gs=fig.add_gridspec(3,6,left=.065,right=.985,bottom=.105,top=.94,hspace=.48,wspace=.80,
                   height_ratios=[1,1,1.05])
axs=np.array([[fig.add_subplot(gs[r,2*c:2*c+2]) for c in range(3)] for r in range(2)])
elbo_axes=[fig.add_subplot(gs[2,:3]),fig.add_subplot(gs[2,3:])]
# Match the original LDLR case figure: L2 blue, L3 green, L1 purple,
# L4 orange, L5 gold. Keep this mapping in its tighter-tolerance panel.
component_colors={'LDLR-SMARCA4':dict(zip([2,3,1,4,5],cscols)),
                  'LPA':dict(zip([1,2,3,4,5],cscols))}

def points(ax,g,scale=1):
    ax.scatter(g['index'],g.PIP,s=7*scale,color='#222222',zorder=3,linewidths=0)
    for cs,j in g.dropna(subset=['cs']).groupby('cs'):
        ax.scatter(j['index'],j.PIP,s=60*scale,facecolors='none',
                   edgecolors=component_colors[g.locus.iloc[0]][int(cs)],lw=1.9,zorder=4)

for r,locus in enumerate(['LDLR-SMARCA4','LPA']):
    for c,method in enumerate(['RSS','IW_original','IW_tight']):
        ax=axs[r,c];g=d[(d.locus==locus)&(d.method==method)]
        ncs=int(s[(s.locus==locus)&(s.method==method)].n_cs.iloc[0])
        name=['RSS',r'IW; tol = $10^{-4}$',r'IW; tol = $10^{-8}$'][c]
        ax.set_title(f'{"A" if r==0 else "B"}{c+1}  {name}; {ncs} CS',loc='left',weight='bold',pad=10)
        ax.set(xlim=(-.04*g['index'].max(),g['index'].max()*1.04),ylim=(-.04,1.06),xlabel='Variant index',ylabel='PIP')
        ax.set_yticks([0,.2,.4,.6,.8,1]);ax.grid(color='.9',ls=':',zorder=0)
        points(ax,g)
        fifth=g[g.rss_fifth]
        if r==0:
            # Same A-D identities as the existing case-study figure; E is rs1122608.
            hits=g.set_index('variant_id').loc[ids]
            ax.scatter(hits['index'],hits.PIP,color='#C62828',s=21,zorder=6)
            ax.plot(hits['index'],np.full(len(hits),-.025),'|',color='#C62828',alpha=.65,ms=6,clip_on=False)
            # Use the case-study figure's sides, PIP ordering and label spacing.
            hits=hits.assign(letter=list('ABCDE'),side=['left','left','right','right','left'])
            span=g['index'].max()-g['index'].min()
            for side in ['left','right']:
                labels=hits[hits.side==side].copy()
                labels['height']=labels.PIP.round(4)
                labels=labels.sort_values(['height','letter'],ascending=[False,True])
                ly=np.clip(labels.PIP.to_numpy(),.15,.85)
                for k in range(1,len(ly)):
                    ly[k]=min(ly[k],ly[k-1]-.18)
                ly[-1]=max(.15,ly[-1])
                for k in range(len(ly)-2,-1,-1):
                    ly[k]=max(ly[k],ly[k+1]+.18)
                anchor=g['index'].min()+span*(.30 if side=='left' else .67)
                label_x=anchor+span*(-.015 if side=='left' else .015)
                for (_,h),y in zip(labels.iterrows(),ly):
                    ax.plot([h['index'],anchor],[h.PIP,y],color='.25',lw=.7,zorder=5)
                    ax.text(label_x,y,h.letter,fontsize=13,color='#1A1A1A',weight='bold',
                            ha='right' if side=='left' else 'left',va='center',zorder=7)
            ax.scatter(hits['index'],hits.PIP,color='#C62828',s=21,zorder=6)
            # Show the diffuse fifth set at a readable vertical scale.
            ins=ax.inset_axes([.54,.12,.43,.23])
            xlo,xhi=fifth['index'].min()-12,fifth['index'].max()+12
            z=g[g['index'].between(xlo,xhi)]
            points(ins,z,.7);e=hits.loc[ids[-1]]
            ins.scatter([e['index']],[e.PIP],color='#C62828',s=10,zorder=6)
            ins.set(xlim=(xlo,xhi),ylim=(-.004,.115),yticks=[0,.1])
            ins.tick_params(labelsize=10,length=2);ins.set_title('Fifth-set region',fontsize=10,pad=2)
            ins.patch.set_facecolor('white')
    ax=elbo_axes[r]
    ax.set_title(f'{"A" if r==0 else "B"}4  {locus}; IW ELBO',loc='left',weight='bold',pad=10)
    tight=tr[(tr.locus==locus)&(tr.method=='IW_tight')]
    old=tr[(tr.locus==locus)&(tr.method=='IW_original')]
    best=tight.groupby('start').tail(1).elbo.max()
    xmax=tight.iteration.max()
    ymin=(tight.elbo-best).min()
    ax.set(xlim=(0,xmax*1.05),ylim=(ymin*1.05,abs(ymin)*.04),xlabel='Iteration',ylabel='ELBO - best final ELBO')
    ax.grid(color='.9',ls=':');ax.axhline(0,color='.65',ls=':',lw=.7)
    ins=ax.inset_axes([.30,.16,.66,.50])
    ins.set(xlim=(0,xmax*1.04),ylim=(-2.7,.12),yticks=[-2,-1,0])
    ins.tick_params(labelsize=11,length=2);ins.set_title('Near convergence',fontsize=12,pad=3)
    ins.grid(color='.92',ls=':')
    if r==0:
        ax.set_xticks([0,4,8,12,16]);ins.set_xticks([0,4,8,12,16])
    for k,(start,col) in enumerate(zip(starts,startcols)):
        z=tight[tight.start==start];o=old[old.start==start].iloc[-1]
        for target in [ax,ins]:
            target.plot(z.iteration,z.elbo-best,color=col,lw=1.6,ls=['-','--','-.',':'][k])
            target.scatter([o.iteration],[o.elbo-best],marker='o',facecolors='white',edgecolors=col,s=32,lw=1.5,zorder=8)
            end=z.iloc[-1];target.scatter([end.iteration],[end.elbo-best],marker='D',color=col,s=20,zorder=7)
    fig.text(.065,axs[r,0].get_position().y1+.031,locus,fontsize=18,weight='bold')

handles=[Line2D([],[],color=col,ls=ls,label=f'{start:,}')
         for start,col,ls in zip(starts,startcols,['-','--','-.',':'])]
handles += [Line2D([],[],color='.25',marker='o',mfc='white',ls='',label='Original stop'),
            Line2D([],[],color='.25',marker='D',ls='',label='Tighter stop')]
fig.legend(handles=handles,loc='lower center',bbox_to_anchor=(.52,.012),ncol=6,frameon=False,
           title=r'ELBO curves: initial $\eta_0$',fontsize=13,title_fontsize=14)
for ext in ['pdf','png']:
    fig.savefig(OUT/f'LDLR-LPA-tolerance-sensitivity.{ext}',dpi=180)
(PROJECT/'tex/figures').mkdir(parents=True,exist_ok=True)
shutil.copy2(OUT/'LDLR-LPA-tolerance-sensitivity.pdf',PROJECT/'tex/figures/LDLR-LPA-tolerance-sensitivity.pdf')
print('Saved figure and copied vector PDF to tex/figures.')
