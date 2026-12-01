"""One isolated RSparsePro fit; atomic output commit followed by protected backup."""
import argparse
import json
import logging
import shutil
import time
import common as q
import numpy as np
import pandas as pd
from ld_core import atomic_json,file_sha
from native_fit import fit_native
from prepare_case import prepare

def run(c,locus,rep,n):
    if q.code_hashes()!=c['code']:
        raise ValueError('Frozen scientific code changed during the run; preserve this output and use a new run')
    key=q.case_key(locus,rep,n);folder=q.HERE/'results'/key
    saved=q.restore_case(c,key)
    if saved is not None:
        # Recheck source identities on resume, independently of our own checkpoint.
        source=q.Source(c,q.source_role(rep,n));meta,_,_=source.input(locus)
        panel=json.loads((folder/'panel.json').read_text())
        if rep:
            original,_=source.panel(locus,rep,n)
            if original['identity']!=panel['identity'] or original['ld_sha256']!=panel['ld_sha256']:raise ValueError('Original panel changed after checkpoint')
        else:
            if source.manifest(locus)['matrices']['in_sample_adjusted']['sha256']!=panel['saved_adjusted_matrix_sha256']:raise ValueError('Original adjusted LD changed')
        q.publish_case(c,key);cleanup(key)
        print(key+': verified completed fit; no LD rebuild or refit',flush=True);return saved
    panel,v,a,keep,binary=prepare(c,locus,rep,n)
    # APOE has the same saved adjusted matrix in the two contexts in the usual run.
    # If that is verified, copy its earlier posterior; otherwise fit the second saved matrix.
    prior=q.HERE/'results'/q.case_key(locus,0,0)
    copied=False
    if n==-1 and (prior/'complete.json').exists():
        q.verify_complete(prior,c);old=json.loads((prior/'panel.json').read_text())
        if old['ld_sha256']==panel['ld_sha256'] and old['input_sha256']==panel['input_sha256']:
            for name in ['pip.tsv.gz','cs_members.tsv','posterior.npz','tuning_trace.json','algorithm.log']:
                shutil.copyfile(prior/name,folder/name)
            summary=json.loads((prior/'summary.json').read_text());summary.update(source_role='apoe',reused_from_case=q.case_key(locus,0,0))
            copied=True
    if not copied:
        R=np.fromfile(binary,dtype='<f8').reshape(len(keep),len(keep))
        if not np.isfinite(R).all() or not np.allclose(R,R.T,atol=1e-10,rtol=0) or not np.allclose(np.diag(R),1,atol=1e-8) or np.max(abs(R))>1+1e-8:
            raise ValueError('Invalid correlation matrix')
        logging.basicConfig(filename=folder/'algorithm.log',filemode='w',level=logging.INFO,force=True)
        start=time.monotonic();result=fit_native(a.t.to_numpy(float)[keep],R,c['experiment']['parameters'])
        elapsed=time.monotonic()-start
        full=v.copy();full['eligible']=False;full.loc[keep,'eligible']=True
        full['Z_input']=a.t.to_numpy(float)
        for name,value in [('PIP',result['pip']),('PIP_unrounded',result['pip_unrounded']),('z_estimated',result['ztilde'])]:
            full[name]=np.nan;full.loc[keep,name]=value
        full['cs_native']=pd.Series(pd.NA,index=full.index,dtype='Int64');full.loc[keep,'cs_native']=0
        rows=[]
        for effect,members in result['eff'].items():
            full.loc[keep[members],'cs_native']=int(effect)+1
            minr=float(np.min(abs(R[np.ix_(members,members)])))
            for j in members:rows.append(dict(CS=int(effect)+1,variant_id=v.variant_id.iloc[keep[j]],
                variant_index=int(keep[j])+1,PIP=float(result['pip'][j]),PIP_unrounded=float(result['pip_unrounded'][j]),min_abs_r=minr))
        full.to_csv(folder/'pip.tsv.gz',sep='\t',index=False)
        pd.DataFrame(rows,columns=['CS','variant_id','variant_index','PIP','PIP_unrounded','min_abs_r']).to_csv(folder/'cs_members.tsv',sep='\t',index=False)
        np.savez_compressed(folder/'posterior.npz',variant_ids=v.variant_id.iloc[keep].to_numpy(str),
            gamma=result['gamma'],beta_mu=result['beta_mu'],ztilde=result['ztilde_unrounded'])
        atomic_json(folder/'tuning_trace.json',result['trace'])
        summary=dict(locus=locus,replication=rep,n_reference=n if rep else panel['n_gwas'],
            panel_type=panel['reference_ld'],source_role=panel['source_role'],method='RSparsePro',
            status='converged' if result['converged'] else 'nonconverged',
            n_gwas=panel['n_gwas'],p_full=len(v),p_retained=len(keep),n_cs=len(result['eff']),
            single_effect_fallback=result['single_effect_fallback'],final_vare=result['final_vare'],
            n_iter=result['trace'][-1]['iterations'],n_iter_total=sum(t['iterations'] for t in result['trace']),
            n_attempts=len(result['trace']),elapsed_seconds=elapsed,eps=c['experiment']['parameters']['eps'],
            sample_sha256=panel['identity'].get('sample_sha256'),ld_sha256=panel['ld_sha256'],
            pip_definition='native max-component assignment, rounded to 4 decimals; unrounded also saved',
            z_input='saved full-cohort marginal t=beta/SE used as asymptotic z',versions=c['versions'])
        logging.shutdown()
    atomic_json(folder/'summary.json',summary)
    files=['pip.tsv.gz','cs_members.tsv','posterior.npz','tuning_trace.json','summary.json','panel.json','algorithm.log']
    atomic_json(folder/'complete.json',dict(signature=q.output_signature(c,panel),files={f:file_sha(folder/f) for f in files}))
    q.publish_case(c,key)
    cleanup(key)
    print(json.dumps(summary,indent=2),flush=True)
    return summary

def cleanup(key):
    work=q.HERE/'work'/key
    for name in ['ld.bin','ld.bin.partial','in_sample_adjusted.tsv.gz','in_sample_adjusted.tsv.gz.partial']:
        (work/name).unlink(missing_ok=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('locus');p.add_argument('replication',type=int);p.add_argument('n_reference',type=int)
    a=p.parse_args();run(q.config(),a.locus,a.replication,a.n_reference)
