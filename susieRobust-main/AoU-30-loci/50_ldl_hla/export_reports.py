"""Package small reports only; LD, genotypes and participant IDs stay in AoU."""
import hashlib,json,os,subprocess,sys,zipfile
from pathlib import Path
import pandas as pd
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE/'insample'))
import prepare_real_data as p

def read_table(path):return pd.read_csv(path,sep='\t') if path.exists() else pd.DataFrame()
def archive(path,entries):
    tmp=path.with_name(path.name+'.partial');seen=set()
    with zipfile.ZipFile(tmp,'w',compression=zipfile.ZIP_DEFLATED) as z:
        for file,name in entries:
            if file.is_file() and name not in seen:z.write(file,name);seen.add(name)
    with zipfile.ZipFile(tmp) as z:
        if z.testzip():raise ValueError('ZIP integrity failed')
    tmp.replace(path)

def summarize_counts(fits,loci):
    rows=[]
    for locus in loci:
        for n in [0,5000,1500,500]:
            for method in ['RSS','IW','RSparsePro']:
                x=fits[(fits.locus==locus)&(fits.n_reference==n)&(fits.method==method)]
                expected=1 if n==0 else 10
                ok=x[(x.status=='converged')&x.n_cs.notna()]
                complete=len(x)==expected and len(ok)==expected and set(x.replication)==({0} if n==0 else set(range(1,11)))
                rows.append(dict(locus=locus,n_reference=n,method=method,expected_fits=expected,
                    converged_fits=len(ok),complete=complete,mean_cs=ok.n_cs.mean() if complete else float('nan'),
                    min_cs=ok.n_cs.min() if complete else float('nan'),max_cs=ok.n_cs.max() if complete else float('nan')))
    return pd.DataFrame(rows)

def main():
    out=HERE/'reports';out.mkdir(exist_ok=True);loci=[x['id'] for x in json.loads((HERE/'loci.json').read_text())]
    export_status={}
    for locus in loci:
        with (out/(locus+'_baseline_export.log')).open('w') as log:
            try:code=subprocess.run(['Rscript','export_baseline.R',locus],cwd=HERE/'insample',stdout=log,stderr=subprocess.STDOUT,timeout=21600).returncode
            except subprocess.TimeoutExpired:code=124
        export_status[locus]='complete' if code==0 else 'failed'
    subprocess.run(['Rscript','combine_baselines.R'],cwd=HERE/'insample',check=True,timeout=120)
    baseline=read_table(HERE/'insample/fits/ldl_hla64_insample_tol1e4_v1/batch_summary.tsv')
    if len(baseline):baseline['replication']=0;baseline['n_reference']=0
    ref=read_table(HERE/'pilot/reports/fit_summary.tsv')
    rp=read_table(HERE/'rsparsepro/reports/fit_summary.tsv')
    if len(rp):rp.loc[rp.replication==0,'n_reference']=0
    fits=pd.concat([x for x in [baseline,ref,rp] if len(x)],ignore_index=True) if any(len(x) for x in [baseline,ref,rp]) else pd.DataFrame()
    for name in ['locus','method','replication','n_reference','status','n_cs']:
        if name not in fits:fits[name]=pd.Series(dtype='object')
    if fits.duplicated(['locus','method','replication','n_reference']).any():raise ValueError('Duplicate fits in reports')
    fits.to_csv(out/'fit_summary.tsv',sep='\t',index=False)
    counts=summarize_counts(fits,loci);counts.to_csv(out/'CS_summary.tsv',sep='\t',index=False)
    pv=[read_table(HERE/'insample/baseline_exports'/l/'regional_pve.tsv') for l in loci if export_status[l]=='complete']
    pd.concat(pv,ignore_index=True).to_csv(out/'regional_pve.tsv',sep='\t',index=False) if pv else (out/'regional_pve.tsv').write_text('locus\tstatus\n')
    pairing=read_table(out/'original_draw_pairing.tsv')
    rp_pairing=read_table(HERE/'rsparsepro/source_pairing_audit.tsv')
    manifest=dict(expected_baseline_fits=3,expected_reference_fits=90,expected_total_fits=93,
        recorded_fits=len(fits),converged_fits=int((fits.status=='converged').sum()),
        original_nested_draws_verified=len(pairing),rsparsepro_reference_LD_hashes_verified=len(rp_pairing),
        baseline_exports=export_status,complete=bool(len(fits)==93 and counts.complete.all() and len(pairing)==30 and len(rp_pairing)==30 and all(x=='complete' for x in export_status.values())))
    (out/'completion.json').write_text(json.dumps(manifest,indent=2)+'\n')
    locations={phase:json.loads((HERE/phase/'config.json').read_text()).get('output_config',json.loads((HERE/phase/'config.json').read_text()))['run_id'] for phase in ['screen','insample','pilot','rsparsepro']}
    (out/'run_locations.json').write_text(json.dumps(locations,indent=2)+'\n')
    extension=json.loads((HERE/'extension.json').read_text())
    old_store=p.Store(extension['source_many_config']['source_output_config'])
    new_store=p.Store(json.loads((HERE/'insample/config.json').read_text())['output_config'])
    index=[]
    for source,ids,group in [(new_store,loci,'HLA_extension')]:
        for locus in ids:
            rel='loci/'+locus+'/complete.json';raw=source.get(rel,optional=True)
            m=json.loads(raw) if raw else {}
            index.append(dict(locus=locus,group=group,manifest_uri=source.root+'/'+rel,
                manifest_present=raw is not None,manifest_sha256=hashlib.sha256(raw).hexdigest() if raw else '',
                adjusted_LD_uri=m.get('matrices',{}).get('in_sample_adjusted',{}).get('uri','')))
    pd.DataFrame(index).to_csv(out/'hla_insample_locations.tsv',sep='\t',index=False)
    entries=[(out/n,n) for n in ['fit_summary.tsv','CS_summary.tsv','regional_pve.tsv','completion.json','original_draw_pairing.tsv','run_locations.json','hla_insample_locations.tsv']]
    entries.extend([(HERE/'loci.json','loci.json'),(HERE/'locus_manifest.tsv','locus_manifest.tsv'),(HERE/'README.md','README.md')])
    entries.extend((HERE/phase/'batch_status.tsv',phase+'/batch_status.tsv') for phase in ['screen','insample','pilot','rsparsepro'])
    summary=HERE/'ldl_hla64_summary.zip';archive(summary,entries)
    plot_entries=list(entries)+[(out/'ldl_hla64_silver_reference.rds','ldl_hla64_silver_reference.rds')]
    # Report data contains associations/PIPs/CSs and hashes, but no individual IDs.
    for phase in ['pilot','rsparsepro']:
        report=HERE/phase/'reports'
        for file in report.rglob('*'):
            if file.is_file():plot_entries.append((file,phase+'/reports/'+str(file.relative_to(report))))
    for file in (HERE/'insample/fits/ldl_hla64_insample_tol1e4_v1').rglob('*'):
        if file.is_file() and file.suffix in ['.tsv','.pdf','.json']:plot_entries.append((file,'insample/'+str(file.relative_to(HERE/'insample/fits/ldl_hla64_insample_tol1e4_v1'))))
    for locus in loci:
        for file in (HERE/'rsparsepro/results'/locus).rglob('*'):
            if file.name in ['pip.tsv.gz','cs_members.tsv','summary.json','tuning_trace.json']:plot_entries.append((file,'rsparsepro/results/'+str(file.relative_to(HERE/'rsparsepro/results'))))
        for file in (HERE/'insample/baseline_exports'/locus).glob('*'):
            if file.is_file() and export_status[locus]=='complete':plot_entries.append((file,'baseline/'+locus+'/'+file.name))
    plots=HERE/'ldl_hla64_plot_data.zip';archive(plots,plot_entries)
    target=p.Store(json.loads((HERE/'insample/config.json').read_text())['output_config'])
    for f in [summary,plots]:
        blob=target.blob('exports/'+f.name);blob.upload_from_filename(str(f))
    target.put('exports/completion.json',p.encoded(manifest))
    size=[dict(file=f.name,bytes=f.stat().st_size,MB=f.stat().st_size/1e6,sha256=hashlib.sha256(f.read_bytes()).hexdigest()) for f in [summary,plots]]
    (out/'download_sizes.json').write_text(json.dumps(size,indent=2)+'\n')
    print(json.dumps(manifest,indent=2));print(json.dumps(size,indent=2))
    print('ZIPs created inside AoU only. No automatic download.',flush=True)
    return int(not manifest['complete'])
if __name__=='__main__':sys.exit(main())
