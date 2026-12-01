"""Small aggregate exports only. Never export genotypes, participants or LD."""
import argparse, gzip, json, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import pipeline as q
import source_data as s
from ld_core import atomic_json

def summarize(make_zip=False):
    c=q.config();root=q.HERE/'reports';root.mkdir(exist_ok=True)
    summaries=[];silver=[];stability=[];expected=len(list(q.jobs(c)))*3;exports=[]
    for locus in c['loci']:
        source=s.Source(c,q.role_for(c,locus));meta,variants,assoc=source.input(locus)
        p=len(variants);ldir=root/'plot_data'/locus;ldir.mkdir(parents=True,exist_ok=True)
        cols=[x for x in ['variant_id','chromosome','position','ref','alt'] if x in variants]
        variants[cols].to_csv(ldir/'variants.tsv',sep='\t',index=False)
        pd.DataFrame(dict(variant_id=variants.variant_id,v=assoc.v,z=np.sqrt(meta['n_gwas'])*assoc.v,
            neg_log10_p=assoc.neg_log10_p if 'neg_log10_p' in assoc else np.nan)).to_csv(ldir/'associations.tsv',sep='\t',index=False)
        baseline=q.HERE/'results'/locus/'in_sample'/'RSS'
        alpha=None
        if (baseline/'silver_alpha.tsv.gz').exists():
            alpha=pd.read_csv(baseline/'silver_alpha.tsv.gz',sep='\t').iloc[:,1:].to_numpy(float)
            if alpha.shape[1]!=p:raise ValueError('Silver alpha SNP count differs')
            import shutil
            shutil.copy2(baseline/'silver_alpha.tsv.gz',ldir/'silver_alpha.tsv.gz')
        Lstar=0 if alpha is None else len(alpha)
        arrays={};csrows=[];keys=[]
        for loc,rep,n in q.jobs(c):
            if loc!=locus:continue
            key=s.case_key(loc,rep,n)
            for method in q.METHODS:
                folder=q.HERE/'results'/key/method
                if not (folder/'complete.json').exists():continue
                row=q.check_fit(c,folder,method,restore=False)
                # No protected paths, sample hashes, individual IDs or error/log text in exports.
                public={k:v for k,v in row.items() if k not in ['signature','error','warnings']}
                public['has_warning']=bool(row.get('warnings'));public['has_error']=bool(row.get('error'))
                summaries.append(public)
                if row['status']=='error':continue
                pip=pd.read_csv(folder/'pip.tsv.gz',sep='\t');indices=pip.study_variant_index.to_numpy(int)
                if pip.variant_id.tolist()!=variants.variant_id.iloc[indices].tolist():raise ValueError('PIP alignment failed')
                a=np.full(p,np.nan);a[indices]=pip.PIP;arrays[(rep,n,method)]=a
                sets=pd.read_csv(folder/'cs_members.tsv',sep='\t')
                for record in sets.to_dict('records'):
                    csrows.append(dict(locus=locus,replication=rep,n_reference=n if rep else meta['n_gwas'],method=method,**record))
                if Lstar:
                    groups=[g.study_variant_index.to_numpy(int) for _,g in sets.groupby('CS',sort=False)]
                    cov=sum(1-np.prod(1-alpha[:,g].sum(axis=1)) for g in groups)
                    union=np.unique(np.concatenate(groups)) if groups else np.array([],dtype=int)
                    power=alpha[:,union].sum()
                    silver.append(dict(locus=locus,replication=rep,n_reference=n if rep else meta['n_gwas'],method=method,
                        status=row['status'],L_star=Lstar,n_cs=len(groups),coverage_numerator=cov,coverage_denominator=len(groups),
                        power_numerator=power,power_denominator=Lstar,
                        coverage=cov/len(groups) if groups else np.nan,power=power/Lstar))
        # One shared SNP set across every available method/size/replication and all baselines.
        complete=all((rep,n,m) in arrays for rep in range(1,c['replications']+1) for n in c['reference_sizes'] for m in q.METHODS)
        common=np.logical_and.reduce([np.isfinite(a) for a in arrays.values()]) if arrays else np.zeros(p,bool)
        if complete and common.any():
            for n in c['reference_sizes']:
                for method in q.METHODS:
                    A=np.column_stack([arrays[(b,n,method)][common] for b in range(1,c['replications']+1)])
                    variance=np.var(A,axis=1,ddof=1)
                    pd.DataFrame(dict(variant_id=variants.variant_id[common],mean_PIP=A.mean(axis=1),variance=variance)).to_csv(ldir/f'variance_{n}_{method}.tsv.gz',sep='\t',index=False,compression='gzip')
                    for b in range(1,c['replications']+1):
                        own=arrays.get((0,0,method));rss=arrays.get((0,0,'RSS'))
                        stability.append(dict(locus=locus,n_reference=n,method=method,replication=b,p_common=int(common.sum()),
                            variance_sum=variance.sum(),variance_mean=variance.mean(),variance_denominator=c['replications']-1,
                            rmse_own=np.sqrt(np.mean((A[:,b-1]-own[common])**2)) if own is not None else np.nan,
                            rmse_rss=np.sqrt(np.mean((A[:,b-1]-rss[common])**2)) if rss is not None else np.nan))
        for key,a in arrays.items():
            rep,n,method=key;col=f'rep{rep:03d}_n{n}_{method}'
            keys.append((col,a))
        df=pd.DataFrame({'variant_id':variants.variant_id,**dict(keys)})
        df.to_csv(ldir/'pips.tsv.gz',sep='\t',index=False,compression='gzip')
        pd.DataFrame(csrows,columns=['locus','replication','n_reference','method','CS','variant_id','study_variant_index','PIP']).to_csv(ldir/'credible_sets.tsv.gz',sep='\t',index=False,compression='gzip')
        atomic_json(ldir/'metadata.json',dict(locus=locus,N=meta['n_gwas'],p=p,L_star=Lstar,
            replications=c['replications'],reference_sizes=c['reference_sizes'],methods=q.METHODS,
            complete_reference_PIPs=complete,p_common=int(common.sum()),missing_PIPs='NA; never zero-filled',score='sqrt(N)*v'))
    table=pd.DataFrame(summaries)
    table.to_csv(root/'fit_summary.tsv',sep='\t',index=False)
    pd.DataFrame(silver).to_csv(root/'silver_metrics.tsv',sep='\t',index=False)
    pd.DataFrame(stability).to_csv(root/'stability.tsv',sep='\t',index=False)
    if len(table):
        table.groupby(['locus','panel','n_reference','method'],dropna=False).agg(fits=('status','size'),
            mean_CS=('n_cs','mean'),min_CS=('n_cs','min'),max_CS=('n_cs','max')).reset_index().to_csv(root/'CS_summary.tsv',sep='\t',index=False)
    valid=int(table.status.isin(['converged','nonconverged']).sum()) if len(table) else 0
    converged=int((table.status=='converged').sum()) if len(table) else 0
    completion=dict(expected_fits=expected,recorded_fits=len(table),valid_fits=valid,converged_fits=converged,
        nonconverged_fits=valid-converged,complete=valid==expected,all_converged=converged==expected,
        policy='Valid nonconverged fits retained, matching simulation; errors/missing fits explicitly incomplete')
    atomic_json(root/'completion.json',completion)
    st=q.target(c)
    for name in ['fit_summary.tsv','silver_metrics.tsv','stability.tsv','CS_summary.tsv','completion.json']:
        if (root/name).exists():st.put('reports/'+name,(root/name).read_bytes())
    if make_zip:
        # Explicitly allow only these aggregate tables. Fitted objects remain inside AoU.
        sets={'summary':[root/n for n in ['fit_summary.tsv','silver_metrics.tsv','stability.tsv','CS_summary.tsv','completion.json']],
              'plot_data':list((root/'plot_data').rglob('*.tsv'))+list((root/'plot_data').rglob('*.tsv.gz'))+list((root/'plot_data').rglob('metadata.json'))+
                  [root/'fit_summary.tsv',root/'completion.json',q.HERE/'plot_results.R',q.HERE/'inspect_results.ipynb']}
        for label,paths in sets.items():
            dest=q.HERE/(c['settings']['bundle_name']+'_'+label+'.zip');tmp=dest.with_suffix('.zip.partial')
            with zipfile.ZipFile(tmp,'w',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
                for path in paths:
                    if path.exists():z.write(path,str(path.relative_to(root)) if path.is_relative_to(root) else path.name)
            tmp.replace(dest);st.blob('exports/'+dest.name).upload_from_filename(str(dest))
            q.say(f'{dest.name}: {dest.stat().st_size/1e6:.2f} MB; saved inside AoU, no automatic download')
    print(json.dumps(completion),flush=True)
    return completion
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--zip',action='store_true');args=ap.parse_args();summarize(args.zip)
