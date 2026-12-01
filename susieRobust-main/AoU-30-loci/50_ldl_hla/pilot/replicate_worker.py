#!/usr/bin/env python3
"""Protected data access and transient raw LD preparation. No new Hail session."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
    os.environ[key]='2'
import argparse
import gzip
import io
import json
from pathlib import Path
import time
import zipfile
import numpy as np
import pandas as pd
import prepare_real_data as p
from ld_core import Bed, atomic_json, file_sha
from reference_core import draw_indices, read_samples, raw_reference

HERE=Path(__file__).resolve().parent
ARTIFACTS=('fit.rds','pip.tsv.gz','cs_members.tsv','summary.json')
SCIENCE_FILES=('replicate_worker.py','reference_core.py','ld_core.py','prepare_real_data.py',
               'fit_models.R','fit_one.R','analysis_config.R','experiment.json')


def say(s):print(time.strftime('%H:%M:%S'),s,flush=True)
def config():return json.loads((HERE/'config.json').read_text())
def store(c):return p.Store(c['output_config'])
def frame(b):return pd.read_csv(io.BytesIO(b),sep='\t',float_precision='round_trip')
def panel_key(locus,rep,n):return f'{locus}/rep{rep:03d}/n{n}'
def result_dir(key):return HERE/'results'/key
def work_dir(key):return HERE/'work'/key


def atomic_bytes(path,data):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    tmp=path.with_suffix(path.suffix+'.partial');tmp.write_bytes(data);tmp.replace(path)


def blob_for(s,uri):
    if not uri.startswith(s.root+'/'):raise ValueError('Object outside this protected run')
    return s.blob(uri[len(s.root)+1:])


def download(s,meta,path):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    if path.exists() and file_sha(path)==meta['sha256']:return path
    tmp=path.with_suffix(path.suffix+'.partial')
    blob_for(s,meta['uri']).download_to_filename(str(tmp),
        if_generation_match=int(meta['generation']) if 'generation' in meta else None)
    if file_sha(tmp)!=meta['sha256']:raise ValueError('Downloaded checksum mismatch')
    tmp.replace(path);return path


def upload(s,rel,path):
    b=s.blob(rel);b.upload_from_filename(str(path));b.reload()
    return dict(uri=s.root+'/'+rel,sha256=file_sha(path),generation=str(b.generation),size=int(b.size))


def preflight(c,target):
    e=c['experiment'];source=p.Store(c['source_output_config']);cohort=p.Store(c['cohort_config'])
    specification=dict(experiment=e,source_output_config=c['source_output_config'],cohort_config=c['cohort_config'],
        output_config=c['output_config'],code_sha256={f:file_sha(HERE/f) for f in SCIENCE_FILES})
    spec_bytes=p.encoded(specification);run_signature=p.digest(spec_bytes)
    target.put('specification.json',spec_bytes,frozen=True)
    pm=json.loads(cohort.get('participants_complete.json'))['traits']['ldl']
    sf=pd.read_csv(io.BytesIO(cohort.checked(pm['sample'])),sep='\t',usecols=['research_id'],dtype=str)
    if sf.research_id.duplicated().any() or len(sf)!=pm['n_samples'] or len(sf)<max(e['reference_sizes']):
        raise ValueError('Invalid frozen participant universe')
    ids=sorted(sf.research_id.tolist())
    canonical=p.encoded(ids);cohort_sha=p.digest(canonical)
    target.put('_samples/canonical_ids.json',canonical,frozen=True)
    atomic_bytes(HERE/'protected-cache'/'canonical_ids.json',canonical)
    plan=[]
    for rep in range(1,e['replications']+1):
        indices=draw_indices(len(ids),max(e['reference_sizes']),e['master_seed'],rep)
        sampled=[ids[i] for i in indices]
        text='rank\ts\n'+''.join(f'{rank}\t{s}\n' for rank,s in enumerate(sampled,1))
        data=gzip.compress(text.encode(),mtime=0)
        target.put(f'_samples/rep{rep:03d}.tsv.gz',data,frozen=True)
        atomic_bytes(HERE/'protected-cache'/f'rep{rep:03d}.tsv.gz',data)
        plan.append(dict(replication=rep,master_seed=e['master_seed'],seed_sequence=f"{e['master_seed']},{rep}",
            algorithm='NumPy PCG64; choice without replacement',cohort_sha256=cohort_sha,
            sample5000_sha256=p.digest(('\n'.join(sampled)+'\n').encode())))
    atomic_bytes(HERE/'results'/'sample_plan.tsv',p.frame_bytes(pd.DataFrame(plan)))
    target.put('results/sample_plan.tsv',(HERE/'results'/'sample_plan.tsv').read_bytes(),frozen=True)
    local_paths={}
    issues={};ready=[]
    for locus in e['loci']:
        try:
            m=json.loads(source.get('loci/'+locus+'/complete.json'))
            export=json.loads(source.get('_genotypes/'+locus+'/complete.json'))
            if m['identity']!=export['identity'] or set(m['matrices'])!={'in_sample_adjusted'}:
                raise ValueError('Source genotype and in-sample analysis identities differ')
            if (m['n_samples']!=len(ids) or m['identity']['sample_sha256']!=pm['sample']['sha256']
                    or m['identity']['basis_sha256']!=pm['basis']['sha256'] or m['sample_size_convention']!='N'):
                raise ValueError('Source GWAS cohort differs')
            vb,ab=source.checked(m['variants']),source.checked(m['associations']);v,a=frame(vb),frame(ab)
            if (v.variant_id.duplicated().any() or v.variant_id.tolist()!=a.variant_id.tolist()
                    or len(v)!=m['n_variants'] or not e['minimum_variants']<=len(v)<=e['maximum_variants']
                    or not (a.n==len(ids)).all() or not np.isfinite(a.v).all() or (abs(a.v)>=1).any()):
                raise ValueError('Invalid or misaligned frozen association inputs')
            if (m['identity']['variants_sha256']!=m['variants']['sha256'] or
                    m['identity']['associations_sha256']!=m['associations']['sha256']):
                raise ValueError('Source metadata checksum mismatch')
            inp=HERE/'inputs'/locus;inp.mkdir(parents=True,exist_ok=True)
            meta=dict(locus=m['locus'],n_gwas=len(ids),p=len(v),run_signature=run_signature,
                source_identity=m['identity'],variants_sha256=m['variants']['sha256'],
                associations_sha256=m['associations']['sha256'],cohort_sha256=cohort_sha)
            for name,data in [('variants.tsv',vb),('associations.tsv',ab),('meta.json',p.encoded(meta))]:
                target.put('inputs/'+locus+'/'+name,data,frozen=True);atomic_bytes(inp/name,data)
            # Existing files are read only. If absent, restore from the original protected bucket.
            old=Path(c['source_directory'])/'protected-cache'/locus/'genotypes'
            local_ok=all(Path(str(old)+'.'+ext).is_file() and file_sha(str(old)+'.'+ext)==fm['sha256']
                         for ext,fm in export['files'].items())
            prefix=old if local_ok else HERE/'protected-cache'/locus/'genotypes'
            if not local_ok:
                for ext,fm in export['files'].items():download(source,fm,str(prefix)+'.'+ext)
            Bed(prefix,v,ids)
            local_paths[locus]=str(prefix)
            # Optional full-cohort PIPs define a fixed, pre-subsampling signal stratum.
            baseline=source.get(f"fits/{c.get('baseline_fit_run_id','ldl_hla64_insample_tol1e4_v1')}/{locus}/pip.tsv",optional=True)
            baseline_summary=source.get(f"fits/{c.get('baseline_fit_run_id','ldl_hla64_insample_tol1e4_v1')}/{locus}/summary.tsv",optional=True)
            valid_methods=[]
            if baseline_summary:
                baseline_status=frame(baseline_summary)
                valid_methods=baseline_status.loc[baseline_status.status=='converged','method'].tolist()
                target.put('inputs/'+locus+'/baseline_summary.tsv',baseline_summary)
                atomic_bytes(inp/'baseline_summary.tsv',baseline_summary)
            if baseline:
                b=frame(baseline)
                if b.variant_id.tolist()!=v.variant_id.tolist():raise ValueError('In-sample baseline PIPs are misaligned')
                for method in ('RSS','IW'):
                    column='in_sample_adjusted_'+method
                    if method not in valid_methods and column in b:b[column]=np.nan
                baseline=p.frame_bytes(b)
                # Baselines are reporting inputs, not pilot-fitting inputs; allow a
                # failed baseline to be completed on a later resumable invocation.
                target.put('inputs/'+locus+'/baseline_pip.tsv',baseline)
                atomic_bytes(inp/'baseline_pip.tsv',baseline)
            baseline_cs=source.get(f"fits/{c.get('baseline_fit_run_id','ldl_hla64_insample_tol1e4_v1')}/{locus}/cs_members.tsv",optional=True)
            if baseline_cs:
                members=frame(baseline_cs)
                if not set(members.variant_id)<=set(v.variant_id):raise ValueError('Unknown baseline CS variant')
                if 'method' in members:members=members[members.method.isin(valid_methods)]
                baseline_cs=p.frame_bytes(members)
                target.put('inputs/'+locus+'/baseline_cs.tsv',baseline_cs)
                atomic_bytes(inp/'baseline_cs.tsv',baseline_cs)
            say(f'{locus}: reused {len(v)} variants and verified full-cohort BED; no new Hail extraction')
            ready.append(locus)
        except Exception as error:
            issues[locus]=str(error);say(locus+': NOT PREPARED: '+str(error))
    atomic_json(HERE/'preparation_issues.json',issues)
    atomic_json(HERE/'genotype_paths.json',local_paths)
    (HERE/'run_root.txt').write_text(target.root+'\n')
    atomic_json(HERE/'preflight.json',dict(run_signature=run_signature,cohort_sha256=cohort_sha,ready_loci=ready,issues=issues))
    say(f"Frozen {e['replications']} nested draws; samples shared across loci and methods")


def source_panel(c,locus,rep,n):
    e=c['experiment']
    if locus not in e['loci'] or not 1<=rep<=e['replications'] or n not in e['reference_sizes']:
        raise ValueError('Unknown analysis key')
    inp=HERE/'inputs'/locus
    meta=json.loads((inp/'meta.json').read_text())
    for name,key in [('variants.tsv','variants_sha256'),('associations.tsv','associations_sha256')]:
        if file_sha(inp/name)!=meta[key]:raise ValueError('Frozen local input checksum mismatch')
    v=frame((inp/'variants.tsv').read_bytes())
    sample=pd.read_csv(HERE/'protected-cache'/f'rep{rep:03d}.tsv.gz',sep='\t',dtype={'s':str})
    if sample.s.duplicated().any() or sample['rank'].tolist()!=list(range(1,len(sample)+1)):
        raise ValueError('Invalid nested sample draw')
    chosen=sample.s.tolist()[:n]
    if len(chosen)!=n:raise ValueError('Reference sample size differs')
    identity=dict(run_signature=meta['run_signature'],locus=locus,replication=rep,n_reference=n,
        sample_sha256=p.digest(('\n'.join(chosen)+'\n').encode()),
        variants_sha256=meta['variants_sha256'],associations_sha256=meta['associations_sha256'])
    return meta,v,chosen,identity


def restore_fit(target,key,method,identity):
    raw=target.get('results/'+key+'/'+method+'/complete.json',optional=True)
    if not raw:return None
    m=json.loads(raw)
    if m['identity']!=identity or m['method']!=method:raise ValueError('Fit checkpoint identity differs')
    for name,fm in m['files'].items():download(target,fm,result_dir(key)/method/name)
    atomic_json(result_dir(key)/method/'complete.json',m)
    return m


def prepare_panel(c,target,locus,rep,n):
    meta,v,chosen,identity=source_panel(c,locus,rep,n);key=panel_key(locus,rep,n)
    dest=result_dir(key);dest.mkdir(parents=True,exist_ok=True)
    prior={method:restore_fit(target,key,method,identity) for method in ('RSS','IW')}
    # A pair already saved can be summarized and plotted without regenerating its LD.
    if all(m and m['status'] in ('converged','nonconverged') for m in prior.values()):
        for name in ('panel.json','reference_qc.tsv.gz'):
            raw=target.get('results/'+key+'/'+name);atomic_bytes(dest/name,raw)
        saved=json.loads((dest/'panel.json').read_text())
        if saved['identity']!=identity:raise ValueError('Panel identity differs')
        say(key+': both saved fits restored; LD calculation skipped');return
    ids=json.loads((HERE/'protected-cache'/'canonical_ids.json').read_text())
    prefix=json.loads((HERE/'genotype_paths.json').read_text())[locus]
    bed=Bed(prefix,v,ids);lookup={s:i for i,s in enumerate(bed.ids)}
    indices=[lookup[s] for s in chosen]
    say(f'{key}: raw LD from {n} participants; no covariate projection')
    start=time.monotonic();g=read_samples(bed,indices)
    r,qc=raw_reference(g,c['experiment']['call_rate_min']);del g
    keep=np.flatnonzero(qc['keep'])
    audit=pd.DataFrame(dict(variant_id=v.variant_id,retained=qc['keep'],called=qc['called'],
                            reference_af=qc['reference_af'],exclusion_reason=qc['reason']))
    qc_bytes=gzip.compress(p.frame_bytes(audit),mtime=0)
    atomic_bytes(dest/'reference_qc.tsv.gz',qc_bytes)
    work=work_dir(key);work.mkdir(parents=True,exist_ok=True);binary=work/'ld.bin'
    temporary=work/'ld.bin.partial';r.astype('<f8',copy=False).tofile(temporary);temporary.replace(binary)
    panel=dict(identity=identity,locus=locus,replication=rep,n_reference=n,n_gwas=meta['n_gwas'],
        p_full=len(v),p_retained=len(keep),retained_indices_1based=(keep+1).tolist(),
        qc_sha256=p.digest(qc_bytes),ld_sha256=file_sha(binary),
        ld_bytes=binary.stat().st_size,ld_format='float64 little-endian row-major',
        ld_seconds=time.monotonic()-start,reference_ld='raw',reference_gwas_overlap=n)
    panel['fit_signature']=p.digest(p.encoded(dict(identity=identity,ld_sha256=panel['ld_sha256'],keep=panel['retained_indices_1based'])))
    for old in prior.values():
        if old and old['status']!='error' and old['fit_signature']!=panel['fit_signature']:
            raise ValueError('Regenerated LD/checkpoint differs; preserve results and inspect environment')
    # These compact metadata are retained; the LD binary is never uploaded.
    target.put('results/'+key+'/reference_qc.tsv.gz',qc_bytes,frozen=True)
    atomic_json(dest/'panel.json',panel)
    target.put('results/'+key+'/panel.json',p.encoded(panel))
    say(f'{key}: {len(keep)}/{len(v)} SNPs retained; LD {panel["ld_seconds"]:.1f} seconds')


def publish_fit(c,target,locus,rep,n,method):
    _,v,_,identity=source_panel(c,locus,rep,n);key=panel_key(locus,rep,n);folder=result_dir(key)/method
    panel=json.loads((result_dir(key)/'panel.json').read_text())
    summary=json.loads((folder/'summary.json').read_text())
    if summary['fit_signature']!=panel['fit_signature'] or summary['method']!=method or summary['locus']!=locus:
        raise ValueError('Fit output identity differs')
    pip=pd.read_csv(folder/'pip.tsv.gz',sep='\t')
    if pip.variant_id.tolist()!=v.variant_id.tolist() or len(pip)!=panel['p_full']:
        raise ValueError('PIP vector is not aligned to the complete frozen SNP universe')
    eligible=np.zeros(len(v),dtype=bool);eligible[np.array(panel['retained_indices_1based'],dtype=int)-1]=True
    if not np.array_equal(pip.eligible.astype(bool),eligible):raise ValueError('PIP eligibility differs from reference QC')
    if summary['status'] in ('converged','nonconverged'):
        values=pip.PIP.to_numpy()
        if (not np.isfinite(values[eligible]).all() or (values[eligible]<0).any() or
                (values[eligible]>1).any() or not np.isnan(values[~eligible]).all()):
            raise ValueError('Invalid PIP values or excluded-variant encoding')
    files={name:upload(target,'results/'+key+'/'+method+'/'+name,folder/name) for name in ARTIFACTS}
    manifest=dict(identity=identity,fit_signature=panel['fit_signature'],method=method,status=summary['status'],files=files)
    target.put('results/'+key+'/'+method+'/complete.json',p.encoded(manifest))
    # Verify committed artifacts before allowing the transient LD to be discarded.
    for fm in files.values():target.checked(fm)
    atomic_json(folder/'complete.json',manifest)
    say(key+'/'+method+': PIPs, CSs and compact model committed to protected bucket')


def finish_panel(c,target,locus,rep,n):
    _,_,_,identity=source_panel(c,locus,rep,n);key=panel_key(locus,rep,n)
    records={method:restore_fit(target,key,method,identity) for method in ('RSS','IW')}
    if all(m and m['status'] in ('converged','nonconverged') for m in records.values()):
        if records['RSS']['fit_signature']!=records['IW']['fit_signature']:
            raise ValueError('Methods used different LD/input identities')
        target.put('results/'+key+'/complete.json',p.encoded(dict(identity=identity,
            status='complete',methods={k:v['status'] for k,v in records.items()})),frozen=True)
    # Incomplete pairs can be retried using the frozen draw and original BED.
    # Only this bundle's generated, regenerable LD scratch is removed.
    for name in ('ld.bin','ld.bin.partial'):(work_dir(key)/name).unlink(missing_ok=True)
    say(key+': transient LD discarded; saved results retained')


def publish_reports(c,target):
    # Report-only files contain no sample IDs, genotypes or LD matrices.
    roots=[HERE/'reports',HERE/'results'/'sample_plan.tsv']
    if (HERE/'batch_status.tsv').exists():roots.append(HERE/'batch_status.tsv')
    for root in roots:
        for path in (sorted(root.rglob('*')) if root.is_dir() else [root]):
            if path.is_file() and path.suffix!='.partial':upload(target,str(path.relative_to(HERE)),path)
    archive=HERE/'ldl_hla64_rss_iw_reports.zip';temporary=HERE/'ldl_hla64_rss_iw_reports.zip.partial'
    with zipfile.ZipFile(temporary,'w',compression=zipfile.ZIP_DEFLATED) as z:
        for path in sorted((HERE/'reports').rglob('*')):
            if path.is_file() and path.suffix!='.partial':z.write(path,str(path.relative_to(HERE)))
    with zipfile.ZipFile(temporary) as z:
        if z.testzip() is not None:raise ValueError('Report ZIP integrity check failed')
    temporary.replace(archive);upload(target,'exports/'+archive.name,archive)
    say('Reports uploaded; individual-level sample draws remain outside the reports folder')


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('command',choices=['preflight','panel','publish-fit','finish','publish-reports'])
    ap.add_argument('--locus');ap.add_argument('--rep',type=int);ap.add_argument('--n',type=int)
    ap.add_argument('--method',choices=['RSS','IW']);a=ap.parse_args();c=config();target=store(c)
    if a.command=='preflight':preflight(c,target)
    elif a.command=='publish-reports':publish_reports(c,target)
    else:
        if a.locus is None or a.rep is None or a.n is None:ap.error('--locus, --rep and --n required')
        if a.command=='panel':prepare_panel(c,target,a.locus,a.rep,a.n)
        elif a.command=='publish-fit':
            if not a.method:ap.error('--method required')
            publish_fit(c,target,a.locus,a.rep,a.n,a.method)
        else:finish_panel(c,target,a.locus,a.rep,a.n)


if __name__=='__main__':main()
