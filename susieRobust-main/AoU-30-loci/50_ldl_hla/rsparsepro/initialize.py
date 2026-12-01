"""Freeze source directories and audit every requested original reference panel."""
import argparse
import json
from pathlib import Path
import sys
import numpy as np
import pandas as pd
import scipy
import common as q
from ld_core import atomic_json, file_sha

def discover(parent,role,explicit=None):
    expected='ldl_hla64_refrep10_tol1e4_v1' if role=='many' else 'ldl_refrep30_tol1e4_v2'
    paths=[Path(explicit).expanduser().resolve()] if explicit else list(parent.glob('*'))
    matches=[]
    for path in paths:
        f=path/'config.json'
        if not f.exists():continue
        c=json.loads(f.read_text());e=c.get('experiment',{})
        if e.get('fit_run_id')==expected:matches.append(path.resolve())
    if len(matches)!=1:
        raise ValueError(f'Expected one completed {role} source ({expected}); found {len(matches)}. Use --{role}-source PATH.')
    return matches[0]

def initialize(many=None,apoe=None):
    e=json.loads((q.HERE/'experiment.json').read_text())
    if e['many_replications']!=10 or e['apoe_replications']!=0 or e['reference_sizes']!=[5000,1500,500]:
        raise ValueError('This bundle is specifically the HLA-only ten-draw paired experiment')
    versions=dict(python='.'.join(map(str,sys.version_info[:3])),numpy=np.__version__,pandas=pd.__version__,scipy=scipy.__version__)
    path=q.HERE/'config.json'
    if path.exists():
        c=json.loads(path.read_text())
        if c['experiment']!=e or c['code']!=q.code_hashes() or c['versions']!=versions:
            raise ValueError('Frozen settings/code/Python packages changed. Preserve this run; use a new bundle/run suffix.')
        for role,explicit in [('many',many)]:
            if explicit and Path(explicit).resolve()!=Path(c['sources'][role]['directory']):raise ValueError('Source path changed')
            q.Source(c,role)
        return c
    sources={}
    for role,explicit in [('many',many)]:
        directory=discover(q.HERE.parent,role,explicit)
        sc=json.loads((directory/'config.json').read_text());se=sc['experiment']
        if (se['reference_sizes']!=e['reference_sizes'] or se['master_seed']!=e['master_seed']
                or se['call_rate_min']!=e['call_rate_min'] or se['reference_ld']!='raw'):
            raise ValueError('Original sample/QC settings differ')
        if role=='many' and (set(se['loci'])!=set(e['loci']) or se['replications']!=10):raise ValueError('Expected HLA-only ten-draw source')
        if role=='apoe' and ('APOE_LDL' not in se['loci'] or se['replications']!=30):raise ValueError('Expected original APOE / thirty-draw source')
        sources[role]=dict(directory=str(directory),config=sc,config_sha256=file_sha(directory/'config.json'))
    output=dict(sources['many']['config']['output_config'])
    output['run_id']+=e['run_suffix']
    c=dict(experiment=e,sources=sources,output_config=output,code=q.code_hashes(),versions=versions)
    atomic_json(path,c)
    return c

def preflight(c):
    target=q.target(c)
    target.put('specification.json',q.encoded(c),frozen=True)
    (q.HERE/'run_root.txt').write_text(target.root+'\n')
    audit=[];source_rows=[]
    for role in ['many']:
        source=q.Source(c,role)
        loci=c['experiment']['loci'] if role=='many' else ['APOE_LDL']
        B=10 if role=='many' else 30
        ready=[];issues={}
        for locus in loci:
            before_audit=len(audit);before_rows=len(source_rows)
            try:
                meta,v,a=source.input(locus)
                source.manifest(locus)
                # Verify/export original baseline metadata, but do not recompute LD.
                baseline=q.frame(source.read('inputs/'+locus+'/baseline_summary.tsv'))
                if set(baseline.method)!= {'RSS','IW'} or not (baseline.status=='converged').all():raise ValueError('Original baselines incomplete')
                for rep in range(1,B+1):
                    for n in c['experiment']['reference_sizes']:
                        panel,_=source.panel(locus,rep,n)
                        if role=='apoe' and rep<=10:
                            other,_=q.Source(c,'many').panel(locus,rep,n);q.compare_panels(panel,other)
                        audit.append(dict(experiment=role,locus=locus,replication=rep,n_reference=n,
                            sample_sha256=panel['identity']['sample_sha256'],ld_sha256=panel['ld_sha256'],
                            p_retained=panel['p_retained'],variants_sha256=meta['variants_sha256'],
                            associations_sha256=meta['associations_sha256']))
                        for method in ['RSS','IW']:
                            row=json.loads(source.artifact(locus,rep,n,method,'summary.json'))
                            row.update(experiment=role,locus=locus,replication=rep,n_reference=n,method=method)
                            source_rows.append(row)
                # Preserve small baseline/association inputs in the protected output run.
                for file in (q.HERE/'inputs'/role/locus).iterdir():
                    target.put('inputs/'+role+'/'+locus+'/'+file.name,file.read_bytes(),frozen=True)
                print(f'{role}: {locus}: verified {B} original nested draws and both original methods',flush=True)
                ready.append(locus)
            except Exception as error:
                del audit[before_audit:];del source_rows[before_rows:]
                issues[locus]=str(error)
                print(locus+': RSparsePro not prepared: '+str(error),flush=True)
        atomic_json(q.HERE/'preparation_issues.json',issues)
    q.atomic_bytes(q.HERE/'source_pairing_audit.tsv',pd.DataFrame(audit,columns=['experiment','locus','replication','n_reference','sample_sha256','ld_sha256','p_retained','variants_sha256','associations_sha256']).to_csv(sep='\t',index=False).encode())
    q.atomic_bytes(q.HERE/'source_fit_summary.tsv',pd.DataFrame(source_rows) .reindex(columns=list(dict.fromkeys(['experiment','locus','replication','n_reference','method','status','n_cs']+[k for row in source_rows for k in row]))).to_csv(sep='\t',index=False).encode())
    target.put('source_pairing_audit.tsv',(q.HERE/'source_pairing_audit.tsv').read_bytes())
    target.put('source_fit_summary.tsv',(q.HERE/'source_fit_summary.tsv').read_bytes())
    atomic_json(q.HERE/'preflight_complete.json',dict(ready_loci=ready,issues=issues,code=c['code'],reference_panels=30,unique_reference_panels=30,
        apoe_overlap_panels_verified=0,sources={k:v['config_sha256'] for k,v in c['sources'].items()}))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--many-source');p.add_argument('--apoe-source');p.add_argument('--preflight',action='store_true')
    a=p.parse_args();c=initialize(a.many_source,a.apoe_source)
    if a.preflight:preflight(c)
    print('Sources frozen; outputs use a separate protected run.',flush=True)
