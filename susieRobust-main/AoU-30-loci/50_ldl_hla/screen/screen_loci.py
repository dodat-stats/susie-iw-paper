#!/usr/bin/env python3
"""LDL screening: adjusted marginal associations + raw LD from 5,000/500 people.

No full-cohort LD is computed. Run in the protected workspace's Hail interpreter.
"""
import os
for _name in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
    os.environ[_name]='2'
import argparse
import contextlib
import copy
import fcntl
import gzip
import io
import json
from pathlib import Path
import re
import sys
import time
import subprocess
import prepare_real_data as p

HERE=Path(__file__).resolve().parent
SIZES=(5000,500)
LABELS=[f'aou_n{n}_raw' for n in SIZES]


@contextlib.contextmanager
def timed(message):
    start=time.monotonic()
    print(time.strftime('%H:%M:%S'),message,'START',flush=True)
    yield
    print(time.strftime('%H:%M:%S'),message,'DONE',f'({time.monotonic()-start:.1f} s)',flush=True)


def init(source_path):
    # Accept the completed single-locus screen directory, preserving its original cohort config.
    source_dir=Path(source_path).resolve()
    sc=p.config(source_dir/'source_config.json')
    old=json.loads((source_dir/'config.json').read_text())
    for key in ('genotype_uri','aux_root','seed','traits','ldl_statin_policy','half_window_bp',
                'maf_min','call_rate_min','bucket_uri','resource_id'):
        if old[key]!=sc[key]:raise ValueError('Source screen/cohort differ: '+key)
    c=copy.deepcopy(sc)
    c.update(run_id=sc['run_id']+'_hla64_screen_v1',reference_sizes=[500,5000],
             max_variants=15000,max_driver_matrix_gib=16,screening_qc_only=True,
             reuse_completed_associations=False,
             loci=json.loads((HERE/'loci.json').read_text()))
    for name,value in [('source_config.json',sc),('config.json',c)]:
        path=HERE/name;data=p.encoded(value)
        if path.exists() and path.read_bytes()!=data:
            raise RuntimeError(name+' already differs; keep it or use a new directory/run ID')
    for name,value in [('source_config.json',sc),('config.json',c)]:
        (HERE/name).write_bytes(p.encoded(value))
    runtime={'source_screen_directory':str(source_dir),'sort1_benchmark_run_id':old['run_id']}
    (HERE/'runtime_config.json').write_bytes(p.encoded(runtime))
    print('Created two-locus screening config from your working cohort:',c['run_id'])


def config():
    c=json.loads((HERE/'config.json').read_text());sc=p.config(HERE/'source_config.json')
    if not re.fullmatch(r'[A-Za-z0-9_-]+',c['run_id']) or c['run_id']==sc['run_id']:
        raise ValueError('Use a valid, distinct screening run_id')
    if c['reference_sizes']!=[500,5000] or c['sample_size_convention']!='N':
        raise ValueError('This screen uses only nested 500/5,000 panels and the N convention')
    for key in ('genotype_uri','aux_root','seed','ldl_statin_policy','traits','bucket_uri','resource_id',
                'maf_min','call_rate_min','half_window_bp'):
        if c[key]!=sc[key]:raise ValueError('Frozen cohort/QC setting changed: '+key)
    if not 11<=c['max_variants']<=15000 or not 0<c['max_driver_matrix_gib']<=16 or c['block_size']!=2048:
        raise ValueError('Keep the 64-GB HLA bounds: <=15,000 SNPs, <=16-GiB preparation estimate, block size 2048')
    ids=[]
    for locus in c['loci']:
        if (not re.fullmatch(r'[A-Za-z0-9_-]+',locus['id']) or locus['trait']!='ldl'
                or not re.fullmatch(r'chr(?:[1-9]|1[0-9]|2[0-2])',locus['chrom'])
                or not isinstance(locus['anchor'],int) or locus['anchor']<=c['half_window_bp']):
            raise ValueError('Expected an autosomal LDL locus with a valid ID/GRCh38 anchor')
        ids.append(locus['id'])
    if len(ids)!=len(set(ids)):raise ValueError('Duplicate locus IDs')
    for i,a in enumerate(c['loci']):
        for b in c['loci'][i+1:]:
            if a['chrom']==b['chrom'] and abs(a['anchor']-b['anchor'])<=2*c['half_window_bp']:
                raise ValueError('Overlapping screening windows: '+a['id']+' / '+b['id'])
    return c,sc


def read_frame(payload):
    return p.pd.read_csv(io.BytesIO(payload),sep='\t',float_precision='round_trip')


def validate_rows(v,a):
    if v.empty or v.variant_id.duplicated().any() or v.variant_id.tolist()!=a.variant_id.tolist():
        raise RuntimeError('Empty/duplicate/misaligned variant tables')
    expected=v.chromosome.astype(str)+':'+v.position.astype(str)+':'+v.ref+':'+v.alt
    if expected.tolist()!=v.variant_id.tolist():raise RuntimeError('Variant allele keys differ')
    if not p.np.isfinite(a.v).all() or (abs(a.v)>=1).any():raise RuntimeError('Invalid marginal correlations')


def load_cohort(source,target):
    pm=json.loads(source.get('participants_complete.json'))
    cohort=pm['traits']['ldl']
    with timed('Verify frozen phenotype/covariates and nested reference IDs'):
        sample=p.pd.read_csv(io.BytesIO(source.checked(cohort['sample'])),sep='\t',
                             dtype={'research_id':str},usecols=['research_id','ref_rank'])
        source.checked(cohort['basis'])
    if sample.research_id.duplicated().any() or len(sample)!=cohort['n_samples']:
        raise RuntimeError('Frozen cohort count/IDs differ')
    ref=sample.loc[sample.ref_rank>0]
    if sorted(ref.ref_rank.tolist())!=list(range(1,5001)):
        raise RuntimeError('Reference ranks must be exactly 1..5000')
    ranks=dict(zip(ref.research_id,ref.ref_rank.astype(int)))
    target.put('provenance/participants_complete.json',p.encoded(pm),frozen=True)
    return cohort,ranks


def association_from_moments(ss,projection,xy,n,k):
    """Exact covariate-adjusted partial correlations; y has unit residual norm."""
    ss=p.np.asarray(ss,float);projection=p.np.asarray(projection,float);xy=p.np.asarray(xy,float)
    if projection.shape!=(len(ss),k) or xy.shape!=ss.shape or n<=k+1:
        raise ValueError('Invalid regression dimensions/degrees of freedom')
    if not all(p.np.isfinite(x).all() for x in (ss,projection,xy)):
        raise RuntimeError('Nonfinite marginal sufficient statistics')
    residual_ss=ss-p.np.einsum('ij,ij->i',projection,projection)
    keep=(ss>0)&(residual_ss>1e-8*ss)
    v=xy[keep]/p.np.sqrt(residual_ss[keep])
    if not p.np.isfinite(v).all() or (abs(v)>=1).any():
        raise RuntimeError('Degenerate marginal association')
    df=n-k-1;t=v*p.np.sqrt(df/(1-v*v))
    return keep,p.pd.DataFrame({'v':v,'t':t,'p_value':2*p.stats.t.sf(abs(t),df),
        'neg_log10_p':-(p.np.log(2)+p.stats.t.logsf(abs(t),df))/p.np.log(10),
        'beta_standardized':v,'se_standardized':p.np.sqrt((1-v*v)/df),'n':n})


def get_gwas(c,source,target,cohort,locus):
    root='_gwas/'+locus['id'];marker=root+'/complete.json'
    saved=target.get(marker,optional=True)
    if saved:
        m=json.loads(saved);v=read_frame(target.checked(m['variants']));a=read_frame(target.checked(m['associations']))
        validate_rows(v,a);print('Reusing saved marginal associations.',flush=True);return m,v,a
    old=source.get('loci/'+locus['id']+'/complete.json',optional=True) if c['reuse_completed_associations'] else None
    if old:
        m=json.loads(old)
        if m['locus']!=locus or m['n_samples']!=cohort['n_samples'] or m['covariate_rank']!=cohort['covariate_rank']:
            raise RuntimeError('Completed source locus/cohort differs')
        vbytes=source.checked(m['variants']);abytes=source.checked(m['associations'])
        v=read_frame(vbytes);a=read_frame(abytes);validate_rows(v,a)
        provenance={'kind':'reused_completed_original_associations','source_run':source.root,
                    'source_manifest_sha256':p.digest(old),
                    'variant_universe':'retained original universe, including its original reference QC'}
        print('Reusing completed original GWAS; no full-cohort genotype processing.',flush=True)
    else:
        with p.hail_session(target) as hl:
            with timed(locus['id']+' marginal associations (no full-cohort LD)'):
                mt=hl.read_matrix_table(c['genotype_uri'])
                check_schema(mt,hl)
                mt=region(mt,hl,c,locus)
                k=cohort['covariate_rank'];n=cohort['n_samples']
                ht=hl.import_table(cohort['basis']['uri'],key='s',types={
                    's':hl.tstr,'y_unit':hl.tfloat64,**{f'q{i}':hl.tfloat64 for i in range(k)}})
                ht=ht.select('y_unit',*[f'q{i}' for i in range(k)])
                mt=mt.annotate_cols(_sample=ht[mt.s]);mt=mt.filter_cols(hl.is_defined(mt._sample))
                if mt.count_cols()!=n:raise RuntimeError('GWAS sample count differs')
                mt=mt.filter_rows((hl.len(mt.alleles)==2)&hl.is_snp(mt.alleles[0],mt.alleles[1])
                                  &hl.or_else(hl.len(mt.filters)==0,False))
                mt=mt.select_entries(GT=hl.or_missing(p.entry_qc(mt,hl),mt.GT)).unfilter_entries()
                mt=mt.annotate_rows(_mom=hl.agg.stats(hl.float64(mt.GT.n_alt_alleles())))
                af=mt._mom.mean/2
                mt=mt.filter_rows(hl.or_else((mt._mom.n>=c['call_rate_min']*n)&(mt._mom.stdev>1e-8)
                                   &(af>=c['maf_min'])&(af<=1-c['maf_min']),False))
                centered=hl.or_else(hl.float64(mt.GT.n_alt_alleles()),mt._mom.mean)-mt._mom.mean
                mt=mt.annotate_rows(
                    _proj=hl.agg.array_sum(hl.array([mt._sample[f'q{i}']*centered for i in range(k)])),
                    _xy=hl.agg.sum(centered*mt._sample.y_unit))
                rows=mt.rows().select('_mom','_proj','_xy')
                # Save small per-SNP results once, breaking the source-genotype lineage.
                rows=rows.checkpoint(target.root+'/'+root+'/moments.ht',overwrite=True)
                count=rows.count()
                if not 11<=count<=c['max_variants']:
                    raise RuntimeError(f'{count} SNPs outside screening bounds; no automatic thinning')
                values=rows.collect()
                ss=[x._mom.stdev**2*x._mom.n for x in values]
                keep,a=association_from_moments(ss,[x._proj for x in values],[x._xy for x in values],n,k)
                values=[x for x,ok in zip(values,keep) if ok]
                v=p.pd.DataFrame([{'variant_id':f'{x.locus.contig}:{x.locus.position}:{x.alleles[0]}:{x.alleles[1]}',
                    'chromosome':x.locus.contig,'position':x.locus.position,'ref':x.alleles[0],'alt':x.alleles[1],
                    'gwas_af':x._mom.mean/2} for x in values])
                a.insert(0,'variant_id',v.variant_id.to_numpy());validate_rows(v,a)
                vbytes=p.frame_bytes(v);abytes=p.frame_bytes(a)
                provenance={'kind':'per_variant_moments_and_covariate_projection',
                            'hail_version':hl.__version__,'moments_table':target.root+'/'+root+'/moments.ht'}
                # Commit before Hail shutdown, so a cleanup failure cannot lose this step.
                return publish_gwas(c,target,cohort,locus,v,a,vbytes,abytes,provenance)
    return publish_gwas(c,target,cohort,locus,v,a,vbytes,abytes,provenance)


def publish_gwas(c,target,cohort,locus,v,a,vbytes,abytes,provenance):
    root='_gwas/'+locus['id'];marker=root+'/complete.json'
    if not 11<=len(v)<=c['max_variants']:raise RuntimeError('Unexpected GWAS SNP count')
    m={'locus':locus,'n_samples':cohort['n_samples'],'covariate_rank':cohort['covariate_rank'],
       'n_variants':len(v),'sample_size_convention':'N','provenance':provenance,
       'variants':target.put(root+'/variants.tsv',vbytes,frozen=True),
       'associations':target.put(root+'/associations.tsv',abytes,frozen=True)}
    target.put(marker,p.encoded(m),frozen=True)
    receipt()
    return m,v,a


def check_schema(mt,hl):
    if mt.locus.dtype.reference_genome.name!='GRCh38' or list(mt.col_key.dtype.fields)!=['s']:
        raise RuntimeError('Expected GRCh38 genotypes keyed by sample s')
    if not {'GT','FT'}<=set(mt.entry.dtype.fields) or 'filters' not in mt.row.dtype.fields:
        raise RuntimeError('Required AoU genotype QC fields missing')


def region(mt,hl,c,locus):
    start=locus['anchor']-c['half_window_bp'];end=locus['anchor']+c['half_window_bp']+1
    return hl.filter_intervals(mt,[hl.parse_locus_interval(f"{locus['chrom']}:{start}-{end}",reference_genome='GRCh38')])


def align_genotypes(g,row_order,col_ranks,pcount):
    if g.shape!=(pcount,5000) or sorted(row_order)!=list(range(pcount)) or sorted(col_ranks)!=list(range(1,5001)):
        raise RuntimeError('Reference genotype rows/sample ranks differ')
    g=g[p.np.ix_(p.np.argsort(row_order),p.np.argsort(col_ranks))]
    if p.np.isinf(g).any() or not p.np.isin(g[p.np.isfinite(g)],[0.,1.,2.]).all():
        raise RuntimeError('Unexpected genotype values')
    return g


def collect_reference(c,target,locus,v,ranks,checkpoint=None):
    with p.hail_session(target) as hl:
        from hail.linalg import BlockMatrix
        with timed(locus['id']+' extract 5,000 raw reference genotypes once'):
            mt=hl.read_matrix_table(c['genotype_uri']);check_schema(mt,hl)
            mt=region(mt,hl,c,locus)
            mt=mt.annotate_cols(_rank=hl.literal(ranks).get(mt.s))
            mt=mt.filter_cols(hl.is_defined(mt._rank))
            order=hl.Table.parallelize([hl.Struct(
                locus=hl.Locus(str(x.chromosome),int(x.position),reference_genome='GRCh38'),
                alleles=[str(x.ref),str(x.alt)],order=i) for i,x in enumerate(v.itertuples(index=False))],
                key=['locus','alleles'])
            mt=mt.annotate_rows(_order=order[mt.row_key].order)
            mt=mt.filter_rows(hl.is_defined(mt._order)&hl.or_else(hl.len(mt.filters)==0,False))
            mt=mt.select_entries(GT=hl.or_missing(p.entry_qc(mt,hl),mt.GT)).unfilter_entries()
            # cols() can sort by sample key; retain the actual entry-column order explicitly.
            mt=mt.select_rows('_order').select_cols('_rank').add_col_index('_col_order')
            cols=sorted(mt.cols().select('_rank','_col_order').collect(),key=lambda x:x._col_order)
            col_ranks=[int(x._rank) for x in cols]
            row_order=[int(x._order) for x in mt.rows().select('_order').collect()]
            if sorted(row_order)!=list(range(len(v))) or sorted(col_ranks)!=list(range(1,5001)):
                raise RuntimeError('Missing/duplicate exact reference SNPs or participants')
            # Preserve missingness; impute independently within each nested panel in NumPy.
            mt=mt.annotate_entries(_g=hl.or_else(hl.float64(mt.GT.n_alt_alleles()),float('nan')))
            rel=f"_scratch/{locus['id']}/reference.bm";target.clean_bm(rel)
            try:
                BlockMatrix.write_from_entry_expr(mt._g,target.root+'/'+rel,overwrite=True,block_size=c['block_size'])
                g=BlockMatrix.read(target.root+'/'+rel).to_numpy()
            finally:
                first_error=sys.exc_info()[0] is not None
                try:target.clean_bm(rel)
                except Exception as error:
                    if not first_error:raise
                    print('Reference scratch cleanup also failed:',error,file=sys.stderr,flush=True)
        g=align_genotypes(g,row_order,col_ranks,len(v))
        if checkpoint is not None:checkpoint(g)
        return g


def reference_qc(g,n,call_rate):
    x=g[:,:n];called=p.np.isfinite(x);counts=called.sum(axis=1)
    means=p.np.divide(p.np.nansum(x,axis=1),counts,out=p.np.zeros(len(x)),where=counts>0)
    centered=p.np.where(called,x-means[:,None],0.)
    ss=p.np.einsum('ij,ij->i',centered,centered)
    sd=p.np.sqrt(p.np.divide(ss,counts,out=p.np.zeros(len(x)),where=counts>0))
    good=(counts>=n*call_rate)&(sd>1e-8)
    return good,counts,means,ss


def raw_ld(g,n):
    """Mean imputation and Pearson correlation within this panel; no covariates."""
    good,counts,means,ss=reference_qc(g,n,0.)
    if not good.all():raise RuntimeError('Monomorphic/all-missing reference variant')
    x=g[:,:n].copy();x-=means[:,None]
    x[p.np.isnan(x)]=0.;x/=p.np.sqrt(ss)[:,None]
    r=x@x.T
    return (r+r.T)/2


def matrix_bytes(payload,count):
    r=p.np.loadtxt(io.BytesIO(gzip.decompress(payload)),delimiter='\t',ndmin=2)
    if (r.shape!=(count,count) or not p.np.isfinite(r).all()
        or not p.np.allclose(r,r.T,rtol=0,atol=1e-7)
        or not p.np.allclose(p.np.diag(r),1,rtol=0,atol=1e-6) or p.np.max(abs(r))>1+1e-6):
        raise RuntimeError('Invalid raw LD matrix')
    return r


def verify_complete(store,m):
    v=read_frame(store.checked(m['variants']));a=read_frame(store.checked(m['associations']))
    validate_rows(v,a)
    if len(v)!=m['n_variants'] or (not m.get('screening_qc_only',False) and set(m['matrices'])!=set(LABELS)):raise RuntimeError('Unexpected screen outputs')
    if m.get('screening_qc_only',False):
        if m['matrices']:raise RuntimeError('QC-only screen unexpectedly includes LD')
        return v,a
    for label,n in zip(LABELS,SIZES):
        meta=m['matrices'][label]
        if meta['n_samples']!=n or meta['shape']!=[len(v),len(v)]:raise RuntimeError('Wrong LD metadata')
        matrix_bytes(store.checked(meta),len(v))
    return v,a


def finish_screen(c,target,locus,m,v,a,g):
    if g.shape!=(len(v),5000):raise RuntimeError('Reference genotype shape differs')
    audit=v[['variant_id']].copy();keep=p.np.ones(len(v),dtype=bool)
    for n in SIZES:
        good,counts,means,ss=reference_qc(g,n,c['call_rate_min'])
        audit[f'n{n}_called']=counts;audit[f'n{n}_alt_frequency']=means/2
        audit[f'n{n}_pass']=good;keep&=good
    audit['retained']=keep
    if keep.sum()<11:raise RuntimeError('Too few variants shared by both panels')
    root='loci/'+locus['id']
    vv=v.loc[keep].reset_index(drop=True);aa=a.loc[keep].reset_index(drop=True);g=g[keep]
    matrices={}
    for n in ([] if c.get('screening_qc_only',False) else SIZES):
        with timed(f"{locus['id']} local NumPy raw LD N={n}"):
            r=raw_ld(g,n)
            matrices[f'aou_n{n}_raw']=p.save_matrix(target,root+f'/aou_n{n}_raw.tsv.gz',r,n)
            del r
    out={**m,'screening_qc_only':c.get('screening_qc_only',False),'n_variants':len(vv),'n_before_reference_qc':len(v),
         'variants':target.put(root+'/variants.tsv',p.frame_bytes(vv),frozen=True),
         'associations':target.put(root+'/associations.tsv',p.frame_bytes(aa),frozen=True),
         'matrices':matrices,'reference_ld':'raw_genotype_correlation',
         'reference_gwas_overlap':{f'aou_n{n}_raw':n for n in SIZES},
         'anchor_present':bool(vv.position.eq(locus['anchor']).any()),
         'reference_qc_audit':target.put(root+'/reference_qc.tsv',p.frame_bytes(audit),frozen=True),
         'purpose':'locus_screening_without_full_cohort_LD',
         'phenotype':'reused frozen residual INT followed by covariate reprojection',
         'genotype_imputation':'per_variant_mean_within_each_reference_panel'}
    verify_complete(target,out)
    target.put(root+'/complete.json',p.encoded(out),frozen=True)
    print('COMPLETE:',locus['id'],len(vv),'SNPs;',len(v)-len(vv),'removed by reference QC;',
          'anchor present:',out['anchor_present'],flush=True)
    return out


def prepare(c,source,target,locus):
    # Each Hail initialization is in a different OS process/JVM.
    for phase in ('gwas','reference','ld'):
        subprocess.run([sys.executable,str(HERE/'screen_loci.py'),phase,'--locus',locus['id']],check=True)


def cache_paths(locus):
    root=HERE/'genotype-cache'/locus['id']
    return root/'reference.npy',root/'complete.json'


def cache_identity(c,m):
    return {'run_id':c['run_id'],'locus':m['locus'],
            'variants_sha256':m['variants']['sha256'],
            'associations_sha256':m['associations']['sha256'],'n_samples':m['n_samples']}


def file_sha(path):
    import hashlib
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for chunk in iter(lambda:f.read(1024*1024),b''):h.update(chunk)
    return h.hexdigest()


def save_genotypes(c,m,locus,g):
    path,marker=cache_paths(locus);path.parent.mkdir(parents=True,exist_ok=True)
    partial=path.with_suffix('.partial')
    with open(partial,'wb') as f:p.np.save(f,g,allow_pickle=False)
    partial.replace(path)
    meta={**cache_identity(c,m),'shape':list(g.shape),'sha256':file_sha(path)}
    temporary=marker.with_suffix('.partial');temporary.write_bytes(p.encoded(meta));temporary.replace(marker)
    print('Reference genotypes checkpointed locally before Hail shutdown.',flush=True)
    receipt()


def load_genotypes(c,m,locus):
    path,marker=cache_paths(locus)
    if not marker.exists():return None
    meta=json.loads(marker.read_text())
    if any(meta.get(k)!=v for k,v in cache_identity(c,m).items()):
        raise RuntimeError('Reference cache identity differs')
    if not path.exists() or file_sha(path)!=meta['sha256']:raise RuntimeError('Reference cache checksum mismatch')
    g=p.np.load(path,allow_pickle=False)
    if list(g.shape)!=meta['shape'] or g.shape!=(m['n_variants'],5000):
        raise RuntimeError('Reference cache dimensions differ')
    return g


def run_phase(phase,c,source,target,locus):
    marker=target.get('loci/'+locus['id']+'/complete.json',optional=True)
    if marker:
        if phase=='ld':
            verify_complete(target,json.loads(marker))
            for path in cache_paths(locus):path.unlink(missing_ok=True)
        print('Reusing completed screening data.',flush=True);return
    if phase=='gwas':
        cohort,_=load_cohort(source,target)
        get_gwas(c,source,target,cohort,locus);return
    # Never fall back to a GWAS calculation in the reference worker.
    payload=target.get('_gwas/'+locus['id']+'/complete.json',optional=True)
    if payload is None:raise RuntimeError('Marginal associations must finish before '+phase)
    m=json.loads(payload);v=read_frame(target.checked(m['variants']));a=read_frame(target.checked(m['associations']))
    validate_rows(v,a)
    # Allow copies during collection/local correlation without collecting the full GWAS matrix.
    estimate=8*(4*len(v)*5000+8*len(v)**2)/1024**3
    if estimate>c['max_driver_matrix_gib']:raise RuntimeError('Reference preparation exceeds memory estimate')
    g=load_genotypes(c,m,locus)
    if phase=='reference':
        if g is not None:print('Reusing verified reference genotype checkpoint.',flush=True);return
        cohort,ranks=load_cohort(source,target)
        collect_reference(c,target,locus,v,ranks,checkpoint=lambda g:save_genotypes(c,m,locus,g))
        return
    if g is None:raise RuntimeError('Reference genotype checkpoint is missing; run reference first')
    # NumPy executes in another process, after the Hail worker has exited.
    finish_screen(c,target,locus,m,v,a,g)
    for path in cache_paths(locus):path.unlink(missing_ok=True)


def freeze(c,sc,target):
    names=['screen_loci.py','prepare_real_data.py','hail_compat.py','run_screening.py',
           'worker_runner.py','runner_config.json','loci.json','locus_manifest.tsv']
    target.put('screen_specification.json',p.encoded({'config':c,'source_config':sc,
        'code_sha256':{n:p.digest((HERE/n).read_bytes()) for n in names}}),frozen=True)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('command',choices=['init','prepare','gwas','reference','ld','freeze','cohort-check','status','fetch','push','exists'])
    ap.add_argument('--source-screen');ap.add_argument('--locus',default='PCSK9_LDL')
    ap.add_argument('--uri');ap.add_argument('--path');ap.add_argument('--rel')
    args=ap.parse_args()
    if args.command=='init':
        if not args.source_screen:ap.error('init requires --source-screen ../ldl_fast_screen')
        init(args.source_screen);return
    c,sc=config();target=p.Store(c)
    if args.command=='fetch':
        if not args.uri or not args.uri.startswith(target.root+'/'):raise ValueError('Fetch must stay in screening run')
        Path(args.path).write_bytes(target.get(args.uri[len(target.root)+1:]));return
    if args.command=='push':
        if not args.rel or not args.rel.startswith('fits/'):raise ValueError('Uploads limited to screening fits/')
        target.put(args.rel,Path(args.path).read_bytes());return
    if args.command=='exists':print('yes' if target.blob(args.rel).exists() else 'no');return
    (HERE/'run_root.txt').write_text(target.root+'\n')
    if args.command=='freeze':freeze(c,sc,target);return
    if args.command=='cohort-check':
        load_cohort(p.Store(sc),target);print('PASS: original frozen cohort and nested references');return
    if args.command=='status':
        for locus in c['loci']:
            print(locus['id'],'complete' if target.get('loci/'+locus['id']+'/complete.json',optional=True) else 'pending')
        print(target.root);return
    matches=[locus for locus in c['loci'] if locus['id']==args.locus]
    if len(matches)!=1:raise ValueError('Choose one locus ID from config.json')
    source=p.Store(sc)
    if source.root==target.root:raise RuntimeError('Source and screen must be separate runs')
    if args.command=='prepare':prepare(c,source,target,matches[0]);return
    with open(HERE/'.screen.lock','w') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        freeze(c,sc,target)
        run_phase(args.command,c,source,target,matches[0])
    print('Screening run root:',target.root)


def receipt():
    path=os.environ.get('AOU_STEP_RECEIPT')
    if path:
        from worker_runner import atomic_json
        atomic_json(Path(path),dict(status='complete',token=os.environ['AOU_BATCH_WORKER_TOKEN']))

if __name__=='__main__':
    main()
    receipt()
