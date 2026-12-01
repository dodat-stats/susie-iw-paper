#!/usr/bin/env python3
"""One isolated preparation step. All protected inputs and outputs stay in the workspace."""
import os
for name in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ[name] = '2'
import argparse
import io
import json
from pathlib import Path
import sys
import time
import uuid
import numpy as np
import pandas as pd
import prepare_real_data as p
from ld_core import Bed, align_basis, moments, accumulate, normalize, file_sha, atomic_json

HERE = Path(__file__).resolve().parent
LOCI = ('HLA_LDL',)
VERSION = 'adjusted-insample-plink-v1'


def say(message):
    print(time.strftime('%H:%M:%S'), message, flush=True)


def receipt():
    path = os.environ.get('AOU_STEP_RECEIPT')
    if path:
        atomic_json(path, {'status': 'complete', 'token': os.environ['AOU_BATCH_WORKER_TOKEN']})


def config():
    return json.loads((HERE / 'config.json').read_text())


def stores(c):
    return p.Store(c['batch_config']), p.Store(c['cohort_config']), p.Store(c['output_config'])


def frame(payload):
    return pd.read_csv(io.BytesIO(payload), sep='\t', float_precision='round_trip')


def source_inputs(c, batch, cohort_store, locus):
    payload = batch.get('loci/' + locus + '/complete.json')
    m = json.loads(payload)
    expected = next(x for x in c['batch_config']['loci'] if x['id'] == locus)
    if m['locus'] != expected or m['sample_size_convention'] != 'N':
        raise ValueError('Source locus or sample-size convention changed')
    vb, ab = batch.checked(m['variants']), batch.checked(m['associations'])
    v, a = frame(vb), frame(ab)
    if v.variant_id.duplicated().any() or v.variant_id.tolist() != a.variant_id.tolist() or len(v) != m['n_variants']:
        raise ValueError('Frozen variants/associations are misaligned')
    keys = v.chromosome.astype(str) + ':' + v.position.astype(str) + ':' + v.ref + ':' + v.alt
    if keys.tolist() != v.variant_id.tolist() or not np.isfinite(a.v).all():
        raise ValueError('Invalid allele keys or association values')
    pm = json.loads(cohort_store.get('participants_complete.json'))['traits']['ldl']
    if (m['n_samples'], m['covariate_rank']) != (pm['n_samples'], pm['covariate_rank']):
        raise ValueError('Screening and frozen GWAS cohorts differ')
    if not (a.n == pm['n_samples']).all():
        raise ValueError('Saved association sample sizes differ from frozen cohort')
    if not 11 <= len(v) <= 15000 or pm['n_samples'] > 500000:
        raise ValueError('Outside 64-GB HLA memory bounds; no automatic thinning')
    identity = {'version': VERSION, 'source_manifest_sha256': p.digest(payload),
                'basis_sha256': pm['basis']['sha256'], 'sample_sha256': pm['sample']['sha256'],
                'variants_sha256': m['variants']['sha256'], 'associations_sha256': m['associations']['sha256'],
                'n_samples': pm['n_samples'], 'n_variants': len(v),
                'code_sha256': {name: file_sha(HERE / name) for name in ('ld_core.py', 'insample_worker.py', 'prepare_real_data.py', 'hail_compat.py')}}
    return m, pm, v, a, vb, ab, identity


def verify_identity(saved, identity):
    if saved['identity'] != identity:
        raise ValueError('Checkpoint identity differs; preserve old output and use a new run directory')


def blob_for(store, uri):
    if not uri.startswith(store.root + '/'):
        raise ValueError('File is outside this protected output run')
    return store.blob(uri[len(store.root) + 1:])


def download(store, meta, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists() and file_sha(path) == meta['sha256']:
        return path
    tmp = path.with_suffix(path.suffix + '.partial')
    blob = blob_for(store, meta['uri'])
    blob.download_to_filename(str(tmp), if_generation_match=int(meta['generation']) if 'generation' in meta else None)
    if file_sha(tmp) != meta['sha256']:
        raise ValueError('Downloaded checkpoint checksum mismatch')
    tmp.replace(path)
    return path


def upload_file(store, rel, path):
    blob = store.blob(rel)
    blob.upload_from_filename(str(path))
    blob.reload()
    return dict(uri=store.root + '/' + rel, sha256=file_sha(path), generation=str(blob.generation), size=int(blob.size))


def basis_frame(store, pm):
    use = ['s', 'y_unit'] + [f'q{i}' for i in range(pm['covariate_rank'])]
    b = pd.read_csv(io.BytesIO(store.checked(pm['basis'])), sep='\t', usecols=use,
                    dtype={'s': str}, float_precision='round_trip')
    sample = pd.read_csv(io.BytesIO(store.checked(pm['sample'])), sep='\t', usecols=['research_id'], dtype=str)
    if sample.research_id.duplicated().any() or set(sample.research_id) != set(b.s) or len(b) != pm['n_samples']:
        raise ValueError('Frozen participant file differs from covariate basis')
    return b


def freeze(c, batch, cohort_store, target):
    # Local folder paths may change when resuming on a replacement VM.
    specification = {'config': {k:v for k,v in c.items() if k not in ('source_batch_directory','source_insample_directory')}, 'code_sha256': {x: file_sha(HERE/x) for x in (
        'insample_worker.py', 'ld_core.py', 'prepare_real_data.py', 'hail_compat.py',
        'fit_models.R', 'analysis_config.R', 'run_models.R', 'report.R')}}
    target.put('specification.json', p.encoded(specification), frozen=True)
    pm=json.loads(cohort_store.get('participants_complete.json'))['traits']['ldl']
    for locus in LOCI:
        if batch.get('loci/'+locus+'/complete.json',optional=True) is None:
            say(locus+': screening not prepared; will remain an explicit failed locus')
            continue
        m, pm, v, a, vb, ab, identity = source_inputs(c, batch, cohort_store, locus)
        if not np.isfinite(a.v).all() or (abs(a.v) >= 1).any():
            raise ValueError('Invalid saved marginal correlations')
        # Freeze exact input bytes. Do not rewrite or rerun the original GWAS.
        target.put('inputs/' + locus + '/variants.tsv', vb, frozen=True)
        target.put('inputs/' + locus + '/associations.tsv', ab, frozen=True)
        target.put('inputs/' + locus + '/identity.json', p.encoded(identity), frozen=True)
    b = basis_frame(cohort_store, pm)
    align_basis(b, b.s.tolist(), pm['covariate_rank'])
    (HERE/'run_root.txt').write_text(target.root + '\n')
    say('Verified available screening loci, frozen phenotype, covariates and participant IDs')


def reuse_previous(c, batch, cohort_store, target, locus):
    """Copy verified scientific outputs from the original run, without recomputation."""
    prior = c.get('reuse_output_config')
    if not prior or locus not in [x['id'] for x in prior['loci']]:
        return False
    source = p.Store(prior)
    old = json.loads(source.get('loci/'+locus+'/complete.json'))
    exported = json.loads(source.get('_genotypes/'+locus+'/complete.json'))
    m, pm, v, a, vb, ab, identity = source_inputs(c,batch,cohort_store,locus)
    science = lambda x: {k:value for k,value in x.items() if k!='code_sha256'}
    if old['identity'] != exported['identity'] or science(old['identity']) != science(identity):
        raise ValueError('Previous LD/genotype scientific identity differs; refusing reuse')
    if old['locus'] != m['locus'] or old['sample_size_convention'] != 'N':
        raise ValueError('Previous LD locus or sample size convention differs')
    if source.checked(old['variants']) != vb or source.checked(old['associations']) != ab:
        raise ValueError('Previous LD variant order or associations differ')
    if set(old['matrices']) != {'in_sample_adjusted'} or set(exported['files']) != {'bed','bim','fam'}:
        raise ValueError('Previous run lacks the required adjusted LD/genotype outputs')
    matrix = old['matrices']['in_sample_adjusted']
    if matrix['shape'] != [len(v)]*2 or matrix['n_samples'] != pm['n_samples']:
        raise ValueError('Previous LD dimensions differ')
    validation = source.checked(old['validation'])
    cache = HERE/'protected-cache'/locus
    cache.mkdir(parents=True,exist_ok=True)
    provenance = dict(source_root=source.root,source_identity=old['identity'],
                      action='checksum-verified copy; LD not recomputed')
    say(locus+': copying verified adjusted LD and full-cohort genotype checkpoint from original run')
    # Stable destinations and checksums make interrupted copies safely repeatable.
    def copy_one(meta,rel,path):
        download(source,meta,path)
        candidate=target.blob(rel)
        if candidate.exists():
            # Never accept mere presence as proof of a complete previous upload.
            check=path.with_suffix(path.suffix+'.verify')
            candidate.download_to_filename(str(check))
            valid=file_sha(check)==meta['sha256'];check.unlink()
            if valid:
                candidate.reload()
                return dict(uri=target.root+'/'+rel,sha256=meta['sha256'],
                            generation=str(candidate.generation),size=int(candidate.size))
        return upload_file(target,rel,path)
    files={ext:copy_one(meta,'_genotypes/'+locus+'/reused/genotypes.'+ext,cache/('genotypes.'+ext))
           for ext,meta in exported['files'].items()}
    target.put('_genotypes/'+locus+'/complete.json',p.encoded(dict(
        identity=identity,files=files,hail_version=exported.get('hail_version'),reused_from=provenance)))
    root='loci/'+locus
    new_matrix=copy_one(matrix,root+'/in_sample_adjusted.tsv.gz',cache/'in_sample_adjusted.tsv.gz')
    new_matrix.update(shape=matrix['shape'],n_samples=matrix['n_samples'])
    out=dict(old)
    out.update(identity=identity,reused_from=provenance,
               variants=target.put(root+'/variants.tsv',vb,frozen=True),
               associations=target.put(root+'/associations.tsv',ab,frozen=True),
               validation=target.put(root+'/validation.json',validation,frozen=True),
               matrices={'in_sample_adjusted':new_matrix})
    target.put(root+'/complete.json',p.encoded(out),frozen=True)
    verify_finished(target,locus,identity)
    say(locus+': previous adjusted LD reused successfully')
    return True


def export_genotypes(c, batch, cohort_store, target, locus):
    m, pm, v, a, vb, ab, identity = source_inputs(c, batch, cohort_store, locus)
    if target.get('loci/' + locus + '/complete.json', optional=True):
        verify_finished(target, locus, identity)
        say('Adjusted LD already complete; no Hail session required')
        receipt()
        return
    if reuse_previous(c, batch, cohort_store, target, locus):
        receipt()
        return
    rel = '_genotypes/' + locus + '/complete.json'
    saved = target.get(rel, optional=True)
    cache = HERE/'protected-cache'/locus
    cache.mkdir(parents=True, exist_ok=True)
    if saved:
        saved = json.loads(saved)
        verify_identity(saved, identity)
        for ext, meta in saved['files'].items():
            download(target, meta, cache/('genotypes.' + ext))
        say('Reusing verified full-cohort genotype checkpoint')
        receipt()
        return
    # A new prefix for each attempted export: never mix partly written BED/BIM/FAM files.
    prefix = '_genotypes/' + locus + '/' + uuid.uuid4().hex + '/genotypes'
    with p.hail_session(target) as hl:
        mt = hl.read_matrix_table(c['batch_config']['genotype_uri'])
        if mt.locus.dtype.reference_genome.name != 'GRCh38' or list(mt.col_key.dtype.fields) != ['s']:
            raise ValueError('Expected GRCh38 MatrixTable keyed by sample s')
        if not {'GT','FT'} <= set(mt.entry.dtype.fields) or 'filters' not in mt.row.dtype.fields:
            raise ValueError('Required AoU QC fields missing')
        loc = m['locus']; half = c['batch_config']['half_window_bp']
        interval = hl.parse_locus_interval(f"{loc['chrom']}:{loc['anchor']-half}-{loc['anchor']+half+1}", reference_genome='GRCh38')
        mt = hl.filter_intervals(mt, [interval])
        # Read only IDs into Hail. Q and phenotype are reused locally after this JVM exits.
        ids = hl.import_table(pm['basis']['uri'], key='s', types={'s': hl.tstr}).select()
        mt = mt.filter_cols(hl.is_defined(ids[mt.s]))
        wanted = hl.Table.parallelize([hl.Struct(
            locus=hl.Locus(str(x.chromosome), int(x.position), reference_genome='GRCh38'),
            alleles=[str(x.ref),str(x.alt)], variant_id=str(x.variant_id)) for x in v.itertuples(index=False)], key=['locus','alleles'])
        mt = mt.annotate_rows(_wanted=wanted[mt.row_key])
        mt = mt.filter_rows(hl.is_defined(mt._wanted) & hl.or_else(hl.len(mt.filters)==0, False))
        # BED supports unphased diploid hard calls; phase is irrelevant to additive dosage.
        dosage = hl.or_missing(p.entry_qc(mt, hl), mt.GT.n_alt_alleles())
        mt = mt.select_entries(GT=hl.unphased_diploid_gt_index_call(dosage)).unfilter_entries()
        mt = mt.annotate_rows(variant_id=mt._wanted.variant_id).select_rows('variant_id')
        mt = mt.select_cols()
        nr, nc = mt.count()
        if (nr,nc) != (len(v),pm['n_samples']):
            raise ValueError('Frozen genotype sample/variant count differs')
        say(f'{locus}: exporting {nr} SNPs x {nc} participants once, with unchanged entry QC')
        hl.export_plink(mt, target.root + '/' + prefix, call=mt.GT, ind_id=mt.s, varid=mt.variant_id)
        files = {}
        for ext in ('bed','bim','fam'):
            blob = target.blob(prefix + '.' + ext); blob.reload()
            path = cache/('genotypes.' + ext)
            tmp = path.with_suffix(path.suffix + '.partial')
            blob.download_to_filename(str(tmp), if_generation_match=blob.generation)
            tmp.replace(path)
            files[ext] = dict(uri=target.root+'/'+prefix+'.'+ext, generation=str(blob.generation),
                              size=int(blob.size), sha256=file_sha(path))
        b = basis_frame(cohort_store, pm)
        Bed(cache/'genotypes', v, b.s.tolist())
        target.put(rel, p.encoded({'identity':identity, 'files':files, 'hail_version':hl.__version__}), frozen=True)
        say('Full-cohort checkpoint committed before Hail shutdown')
        receipt()  # Supervisor may end only this worker if Hail cleanup hangs.


def verify_finished(target, locus, identity):
    m = json.loads(target.get('loci/'+locus+'/complete.json'))
    verify_identity(m, identity)
    if set(m['matrices']) != {'in_sample_adjusted'}:
        raise ValueError('Unexpected matrix output')
    for key in ('variants','associations'):
        target.checked(m[key])
    meta = m['matrices']['in_sample_adjusted']
    if meta['shape'] != [identity['n_variants']]*2 or meta['n_samples'] != identity['n_samples']:
        raise ValueError('Adjusted LD dimensions differ')
    download(target, meta, HERE/'protected-cache'/locus/'in_sample_adjusted.tsv.gz')
    return m


def calculate(c, batch, cohort_store, target, locus):
    m, pm, v, a, vb, ab, identity = source_inputs(c,batch,cohort_store,locus)
    marker = 'loci/'+locus+'/complete.json'
    if target.get(marker, optional=True):
        verify_finished(target,locus,identity)
        say('Reusing checksum-verified completed adjusted LD')
        return
    cache = HERE/'protected-cache'/locus; cache.mkdir(parents=True,exist_ok=True)
    export = json.loads(target.get('_genotypes/'+locus+'/complete.json'))
    verify_identity(export,identity)
    for ext,meta in export['files'].items():
        download(target,meta,cache/('genotypes.'+ext))
    b = basis_frame(cohort_store,pm)
    bed = Bed(cache/'genotypes',v,b.s.tolist())
    q,y = align_basis(b,bed.ids,pm['covariate_rank']); del b
    n,pcount = bed.n,bed.p
    chunk = c['sample_chunk_size']
    estimate = (8*(5*pcount*pcount + 3*pcount*chunk + 2*n*pm['covariate_rank'] + 64*n))/1024**3
    if estimate > 16:
        raise ValueError(f'Preparation exceeds 16-GiB estimate ({estimate:.2f}); no automatic resource change')
    say(f'{locus}: bounded NumPy workspace estimate {estimate:.2f} GiB; Spark has exited')
    stats = moments(bed,q,y,a,v,progress=say)
    del y
    say(f"All {pcount} saved associations reproduced; max |delta v|={float(stats['max_v_error']):.3g}")
    checkpoint_rel = '_checkpoints/'+locus+'/complete.json'
    local_marker = cache/'progress.json'
    candidates=[]
    for raw in (local_marker.read_bytes() if local_marker.exists() else None, target.get(checkpoint_rel,optional=True)):
        if raw:
            saved=json.loads(raw); verify_identity(saved,identity); candidates.append(saved)
    gram=None; next_sample=0
    # Immutable checkpoint filenames ensure an interrupted write cannot invalidate the old marker.
    for saved in sorted(candidates,key=lambda x:x['next_sample'],reverse=True):
        path=cache/saved['filename']
        if not path.exists() or file_sha(path)!=saved['sha256']:
            if 'cloud' not in saved:continue
            download(target,saved['cloud'],path)
        gram=np.load(path,allow_pickle=False); next_sample=saved['next_sample']
        say(f'Resuming adjusted LD after participant {next_sample}/{n}')
        break
    completed_chunks=0; last=time.monotonic(); times=[]
    def checkpoint(end,current):
        nonlocal completed_chunks,last
        completed_chunks+=1
        filename=f'adjusted_gram_{end}.npy'; path=cache/filename
        tmp=path.with_suffix('.partial')
        with tmp.open('wb') as f:np.save(f,current,allow_pickle=False)
        tmp.replace(path)
        state={'identity':identity,'next_sample':end,'filename':filename,'sha256':file_sha(path)}
        # Commit locally every chunk and to the protected bucket every four chunks.
        if completed_chunks % c['cloud_checkpoint_every'] == 0 or end==n:
            state['cloud']=upload_file(target,'_checkpoints/'+locus+'/'+filename,path)
            target.put(checkpoint_rel,p.encoded(state))
        atomic_json(local_marker,state)
        for old in cache.glob('adjusted_gram_*.npy'):
            if old.name!=filename:old.unlink()
        elapsed=time.monotonic()-last;times.append(elapsed);last=time.monotonic()
        remaining=((n-end+chunk-1)//chunk)*float(np.median(times))
        say(f'Chunk including checkpoint: {elapsed:.1f} s; estimated remaining LD chunks {remaining/60:.1f} min (excludes fits/output)')
    gram=accumulate(bed,q,stats,chunk_size=chunk,gram=gram,next_sample=next_sample,checkpoint=checkpoint,progress=say)
    say('All participant chunks complete; validating and normalizing adjusted LD (including smallest eigenvalue)')
    adjusted,audit=normalize(gram,stats['residual_ss'])
    audit.update(max_association_v_error=float(stats['max_v_error']),max_allele_frequency_error=float(stats['max_af_error']),
                 n_samples=n,n_variants=pcount,covariate_rank=pm['covariate_rank'],
                 minimum_called_count=int(stats['called'].min()),computed_matrix='covariate_adjusted_only')
    root='loci/'+locus
    say('Saving adjusted LD to the protected bucket; this includes text compression and upload')
    matrix=p.save_matrix(target,root+'/in_sample_adjusted.tsv.gz',adjusted,n)
    out={'identity':identity,'locus':m['locus'],'n_samples':n,'n_variants':pcount,
         'covariate_rank':pm['covariate_rank'],'sample_size_convention':'N',
         'variants':target.put(root+'/variants.tsv',vb,frozen=True),
         'associations':target.put(root+'/associations.tsv',ab,frozen=True),
         'matrices':{'in_sample_adjusted':matrix},'source_screen_root':batch.root,
         'covariates':'exact frozen orthonormal basis used in GWAS',
         'genotype_imputation':'same per-variant full-cohort called mean as original GWAS',
         'validation':target.put(root+'/validation.json',p.encoded(audit),frozen=True)}
    target.put(marker,p.encoded(out),frozen=True)
    verify_finished(target,locus,identity)
    say(locus+' adjusted in-sample LD COMPLETE and saved in protected bucket')


def smoke(c,target):
    """Exercise this cluster's Hail BED export/entry restoration before real extraction."""
    marker='_checks/hail_plink.json'
    expected={'version':VERSION,'hail_compat_sha256':file_sha(HERE/'hail_compat.py')}
    old=target.get(marker,optional=True)
    if old and json.loads(old)==expected:
        say('Reusing passed Hail/PLINK compatibility check');receipt();return
    cache=HERE/'protected-cache'/'synthetic-check';cache.mkdir(parents=True,exist_ok=True)
    with p.hail_session(target) as hl:
        mt=hl.utils.range_matrix_table(3,9,n_partitions=2)
        mt=mt.key_rows_by(locus=hl.locus('chr1',mt.row_idx+1,reference_genome='GRCh38'),alleles=['A','C'])
        mt=mt.key_cols_by(s=hl.str(mt.col_idx))
        mt=mt.annotate_entries(GT=hl.unphased_diploid_gt_index_call((mt.row_idx+mt.col_idx)%3))
        mt=mt.filter_entries(~((mt.row_idx==1)&(mt.col_idx==2))).unfilter_entries()
        mt=mt.annotate_rows(variant_id=hl.str(mt.row_idx))
        prefix=target.root+'/_checks/'+uuid.uuid4().hex+'/synthetic'
        hl.export_plink(mt,prefix,call=mt.GT,ind_id=mt.s,varid=mt.variant_id)
        for ext in ('bed','bim','fam'):
            blob_for(target,prefix+'.'+ext).download_to_filename(str(cache/('synthetic.'+ext)))
        v=pd.DataFrame({'variant_id':['0','1','2'],'chromosome':['chr1']*3,'position':[1,2,3], 'ref':['A']*3,'alt':['C']*3})
        bed=Bed(cache/'synthetic',v,[str(i) for i in range(9)])
        want=(np.arange(3)[:,None]+np.array(bed.ids,dtype=int)[None,:])%3
        want=want.astype(float); want[1,bed.ids.index('2')]=np.nan
        if not np.allclose(bed.read(np.arange(3)),want,equal_nan=True):
            raise ValueError('Hail BED export/decoder/missing-cell compatibility check failed')
        target.put(marker,p.encoded(expected),frozen=True)
        say('PASS: live Hail export, allele orientation, sample order and missing-cell decoding')
        receipt()


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('command',choices=['preflight','smoke','export','ld','verify','fetch','push','exists'])
    ap.add_argument('--locus',choices=LOCI);ap.add_argument('--uri');ap.add_argument('--path');ap.add_argument('--rel')
    args=ap.parse_args();c=config();batch,cohort_store,target=stores(c)
    if args.command=='fetch':
        Path(args.path).write_bytes(blob_for(target,args.uri).download_as_bytes());return
    if args.command=='push':
        if not args.rel or not args.rel.startswith('fits/'):raise ValueError('Uploads restricted to this run fits/')
        upload_file(target,args.rel,args.path);return
    if args.command=='exists':print('yes' if target.blob(args.rel).exists() else 'no');return
    (HERE/'run_root.txt').write_text(target.root+'\n')
    if args.command=='preflight':freeze(c,batch,cohort_store,target)
    elif args.command=='smoke':smoke(c,target)
    else:
        if not args.locus:ap.error('--locus is required')
        if args.command=='export':export_genotypes(c,batch,cohort_store,target,args.locus)
        elif args.command=='ld':calculate(c,batch,cohort_store,target,args.locus)
        else:
            *_,identity=source_inputs(c,batch,cohort_store,args.locus)
            verify_finished(target,args.locus,identity)
    receipt()


if __name__=='__main__':main()
