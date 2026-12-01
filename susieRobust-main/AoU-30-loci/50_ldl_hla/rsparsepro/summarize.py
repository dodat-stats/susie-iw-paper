"""Partial-safe CS tables and portable APOE PIPs; no participant data in exports."""
import gzip
import json
from pathlib import Path
import shutil
import zipfile
import common as q
import numpy as np
import pandas as pd
from ld_core import atomic_json,file_sha

def write(x,path):
    path.parent.mkdir(parents=True,exist_ok=True)
    x.to_csv(path,sep='\t',index=False)

def checked_pip(path,variants):
    x=pd.read_csv(path,sep='\t',float_precision='round_trip')
    if x.variant_id.tolist()!=variants.variant_id.tolist():raise ValueError('PIP alignment differs: '+str(path))
    for col in ['PIP','PIP_unrounded']:
        if col in x and not x[col].dropna().between(0,1).all():raise ValueError('Invalid PIP')
    return x

def archive(path,entries):
    temp=path.with_name(path.name+'.partial')
    with zipfile.ZipFile(temp,'w',compression=zipfile.ZIP_DEFLATED) as z:
        for source,name in entries:
            if source.is_file():z.write(source,name)
    with zipfile.ZipFile(temp) as z:
        if z.testzip() is not None:raise ValueError('Export ZIP CRC failed')
    temp.replace(path)

def summarize(c):
    out=q.HERE/'reports';out.mkdir(exist_ok=True)
    rows=[]
    for locus,rep,n in q.schedule(c):
        key=q.case_key(locus,rep,n);folder=q.HERE/'results'/key
        saved=q.verify_complete(folder,c) if (folder/'complete.json').exists() else None
        if saved is None:
            saved=dict(locus=locus,replication=rep,n_reference=n,method='RSparsePro',status='missing_or_failed',
                panel_type='raw' if rep else 'in_sample_adjusted',source_role=q.source_role(rep,n))
        rows.append(dict(saved,case_key=key))
    fits=pd.DataFrame(rows)
    if 'n_cs' not in fits:fits['n_cs']=np.nan
    write(fits,out/'fit_summary.tsv')
    source=pd.read_csv(q.HERE/'source_fit_summary.tsv',sep='\t')
    write(source,out/'source_fit_summary.tsv')
    shutil.copyfile(q.HERE/'source_pairing_audit.tsv',out/'pairing_audit.tsv')
    baseline_rows=[]
    for role,loci in [('many',c['experiment']['loci'])]:
        for locus in loci:
            path=q.HERE/'inputs'/role/locus/'baseline_summary.tsv'
            if not path.exists():continue
            b=pd.read_csv(path,sep='\t')
            for _,row in b.iterrows():baseline_rows.append(dict(row,experiment=role,locus=locus))
    base=pd.DataFrame(baseline_rows)
    rbase=fits[fits.replication==0].copy();rbase['experiment']=rbase.source_role
    base=pd.concat([base,rbase],ignore_index=True);write(base,out/'baseline_summary.tsv')
    ref=fits[fits.replication>0].copy();ref['experiment']='many'
    ref=ref[ref.replication<=10]
    allref=pd.concat([source[source.experiment=='many'],ref],ignore_index=True)
    long=[];wide=[]
    for locus in c['experiment']['loci']:
        row=dict(locus=locus)
        for method in ['RSS','IW','RSparsePro']:
            bb=base[(base.experiment=='many')&(base.locus==locus)&(base.method==method)]
            row['in_sample_'+method]=float(bb.iloc[0].n_cs) if len(bb)==1 and bb.iloc[0].status=='converged' else np.nan
        for n in c['experiment']['reference_sizes']:
            for method in ['RSS','IW','RSparsePro']:
                ff=allref[(allref.locus==locus)&(allref.n_reference==n)&(allref.method==method)]
                ok=ff[(ff.status=='converged')&ff.n_cs.notna()]
                complete=len(ok)==10 and set(ok.replication)==set(range(1,11))
                mean=ok.n_cs.mean() if complete else np.nan
                row[f'n{n}_{method}']=mean
                long.append(dict(locus=locus,n_reference=n,method=method,replications_planned=10,
                    converged_replications=len(ok),mean_cs=mean,sd_cs=ok.n_cs.std(ddof=1) if complete else np.nan,
                    min_cs=ok.n_cs.min() if complete else np.nan,max_cs=ok.n_cs.max() if complete else np.nan,
                    n_at_10=int((ok.n_cs==10).sum()),all_ten_converged=complete))
        wide.append(row)
    wide=pd.DataFrame(wide)
    # Preserve the manuscript order, with CETP first in the one-CS group.
    order={l:i for i,l in enumerate(c['experiment']['loci'])}
    def rank(row):
        b=row.in_sample_RSS
        return (0 if b>1 else 1 if b==1 else 2, -2 if row.locus=='CETP_LDL' else -1 if row.locus=='HMGCR_LDL' else order[row.locus])
    idx=sorted(range(len(wide)),key=lambda i:rank(wide.iloc[i]));wide=wide.iloc[idx]
    write(wide,out/'section23_CS_table.tsv');write(pd.DataFrame(long),out/'section23_CS_summary_long.tsv')
    expected_ref=sum(rep>0 for _,rep,_ in q.schedule(c));expected_base=len(q.schedule(c))-expected_ref
    complete=dict(expected_unique_reference_fits=expected_ref,expected_baseline_contexts=expected_base,
        converged_reference_fits=int(((fits.replication>0)&(fits.status=='converged')).sum()),
        converged_baseline_contexts=int(((fits.replication==0)&(fits.status=='converged')).sum()),
        completed_cases=int(fits.status.isin(['converged','nonconverged']).sum()),
        section23_complete=bool(not wide.drop(columns='locus').isna().any().any()),
        apoe_reference_complete=None)
    complete['complete']=complete['converged_reference_fits']==expected_ref and complete['converged_baseline_contexts']==expected_base
    atomic_json(out/'completion.json',complete)
    # APOE is not part of this two-locus extension.
    for name in ['REPORTS_README.txt','inspect_results_R.ipynb','plot_helpers.R','provenance.json','experiment.json']:
        if (q.HERE/name).exists():shutil.copyfile(q.HERE/name,out/name)
    summary_names=['fit_summary.tsv','source_fit_summary.tsv','baseline_summary.tsv','pairing_audit.tsv',
        'section23_CS_table.tsv','section23_CS_summary_long.tsv','completion.json','APOE_metrics_status.json',
        'APOE_variance.tsv','APOE_distances.tsv','REPORTS_README.txt','provenance.json','experiment.json']
    archive(q.HERE/'ldl_rsparsepro_summary.zip',[(out/n,n) for n in summary_names])
    all_entries=[(out/n,n) for n in summary_names]
    for locus,rep,n in q.schedule(c):
        key=q.case_key(locus,rep,n);folder=q.HERE/'results'/key
        if not (folder/'complete.json').exists():continue
        for name in ['pip.tsv.gz','cs_members.tsv','summary.json','tuning_trace.json']:
            all_entries.append((folder/name,'results/'+key+'/'+name))
    archive(q.HERE/'ldl_rsparsepro_all_plot_data.zip',all_entries)
    t=q.target(c)
    for name in ['ldl_rsparsepro_summary.zip','ldl_rsparsepro_all_plot_data.zip']:
        b=t.blob('exports/'+name);b.upload_from_filename(str(q.HERE/name));b.reload()
    t.put('exports/completion.json',q.encoded(complete))
    print(json.dumps(complete,indent=2),flush=True)
    print('Exports saved beside run_batch.py and backed up under exports/ in the protected run.',flush=True)

if __name__=='__main__':summarize(q.config())
