#!/usr/bin/env python3
"""AoU observed-trait pilot. Run in a fresh Python process on a Hail Spark app.
Only region-level matrices are collected; participant-level genotypes stay in Hail.
"""
import argparse
import contextlib
import csv
import gzip
import hashlib
import io
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile
import sys
import importlib

DEPENDENCY_ERRORS = {}
try:
    import numpy as np
except ImportError as error:
    DEPENDENCY_ERRORS['numpy'] = str(error)
try:
    import pandas as pd
except ImportError as error:
    DEPENDENCY_ERRORS['pandas'] = str(error)
try:
    from scipy import stats
except ImportError as error:
    DEPENDENCY_ERRORS['scipy'] = str(error)

HERE = Path(__file__).resolve().parent
PCS = [f'PC{i}' for i in range(1, 11)]
COVS = ['intercept', 'sex_at_birth_male', 'age', 'age_squared'] + PCS
DEFAULTS = {
    'run_id': 'ldl_sort1_16gb_v1', 'bucket_uri': None,
    'resource_id': None, 'cdr_dataset': None,
    'genotype_uri': 'gs://vwb-aou-datasets-controlled/v9/wgs/short_read/snpindel/acaf_threshold/splitMT/hail.mt',
    'aux_root': 'gs://vwb-aou-datasets-controlled/v9/wgs/short_read/snpindel/aux',
    'seed': 20261104, 'reference_sizes': [500, 2000, 5000], 'sample_size_convention': 'N',
    'maf_min': 0.01, 'call_rate_min': 0.98, 'max_variants': 5000,
    'max_driver_matrix_gib': 2, 'block_size': 2048, 'partitions': 8,
    'maximum_query_bytes': 500 * 1024**3,
    'ldl_statin_policy': 'observed',
    'loci': [
        {'id': 'SORT1_LDL', 'trait': 'ldl', 'chrom': 'chr1', 'anchor': 109274968, 'rsid': 'rs12740374'},
        {'id': 'PCSK9_LDL', 'trait': 'ldl', 'chrom': 'chr1', 'anchor': 55038977, 'rsid': 'rs2479409'},
        {'id': 'LDLR_LDL', 'trait': 'ldl', 'chrom': 'chr19', 'anchor': 11091630, 'rsid': 'rs6511720'}],
    'half_window_bp': 500000,
    'traits': {
        'ldl': {'loinc': ['13457-7', '18262-6', '2089-1', '22748-8', '39469-2'], 'bounds': [10, 500],
                'units': {'mg/dl': 1, 'mmol/l': 38.67}, 'unit': 'mg/dL'}}}



def digest(data):
    return hashlib.sha256(data).hexdigest()


def encoded(value):
    return (json.dumps(value, sort_keys=True, indent=2, allow_nan=False) + '\n').encode()


def config(path):
    c = json.loads(Path(path).read_text())
    if not re.fullmatch(r'[A-Za-z0-9_-]+', c['run_id']):
        raise ValueError('Invalid run_id')
    if c['reference_sizes'] != [500, 2000, 5000] or c['sample_size_convention'] != 'N':
        raise ValueError('This implementation freezes nested 500/2,000/5,000 panels and N convention')
    if c['ldl_statin_policy'] not in ('observed', 'divide_by_0.7_on_exposed_measurement_dates'):
        raise ValueError('Unsupported LDL medication policy')
    if c['block_size'] != 2048:
        raise ValueError('Use block_size=2048, the production size validated on the AoU cluster')
    return c


class Store:
    def __init__(self, c):
        from google.cloud import storage
        from google.api_core.exceptions import NotFound
        self.NotFound = NotFound
        self.project = os.environ.get('GOOGLE_CLOUD_PROJECT') or os.environ.get('GOOGLE_PROJECT')
        if not self.project:
            self.project = subprocess.check_output(['gcloud', 'config', 'get-value', 'project'], text=True).strip()
        if not self.project or self.project == '(unset)':
            raise RuntimeError('No billing project in this app')
        bucket = c.get('bucket_uri') or os.environ.get('WORKSPACE_BUCKET')
        if not bucket and c.get('resource_id'):
            out = subprocess.check_output(['wb', 'resource', 'resolve', '--id=' + c['resource_id']], text=True)
            candidates = set(re.findall(r'gs://[A-Za-z0-9._-]+', out))
            if len(candidates) == 1:
                bucket = candidates.pop()
        if not bucket or not re.fullmatch(r'gs://[A-Za-z0-9._-]+', bucket):
            raise ValueError('Set bucket_uri to this workspace protected bucket, or set resource_id to its bucket resource')
        self.client = storage.Client(project=self.project)
        self.bucket = self.client.bucket(bucket[5:])
        self.prefix = 'real-data-reference-ld/' + c['run_id']
        self.root = bucket + '/' + self.prefix

    def blob(self, rel):
        if rel.startswith('/') or '..' in rel.split('/'):
            raise ValueError('Unsafe relative path')
        return self.bucket.blob(self.prefix + '/' + rel)

    def get(self, rel, optional=False):
        try:
            return self.blob(rel).download_as_bytes()
        except self.NotFound:
            if optional:
                return None
            raise

    def put(self, rel, payload, frozen=False):
        if frozen:
            old = self.get(rel, optional=True)
            if old is not None:
                if old != payload:
                    raise RuntimeError('Frozen output differs: ' + rel + '; use a new run_id')
                return {'uri': self.root + '/' + rel, 'sha256': digest(payload)}
        self.blob(rel).upload_from_string(payload, if_generation_match=0 if frozen else None)
        return {'uri': self.root + '/' + rel, 'sha256': digest(payload)}

    def external(self, uri):
        bucket, key = uri[5:].split('/', 1)
        blob = self.client.bucket(bucket, user_project=self.project).blob(key)
        blob.reload()
        data = blob.download_as_bytes(if_generation_match=blob.generation)
        return data, {'uri': uri, 'generation': str(blob.generation), 'sha256': digest(data)}

    def checked(self, meta):
        if not meta['uri'].startswith(self.root + '/'):
            raise ValueError('Input outside run')
        b = self.get(meta['uri'][len(self.root)+1:])
        if digest(b) != meta['sha256']:
            raise RuntimeError('Input checksum mismatch')
        return b

    def clean_bm(self, rel):
        if not re.fullmatch(r'_scratch/[A-Za-z0-9_-]+/(gwas|reference)\.bm', rel):
            raise ValueError('Refusing cleanup outside known BlockMatrix scratch')
        prefix = self.prefix + '/' + rel + '/'
        objects = list(self.client.list_blobs(self.bucket.name, prefix=prefix, max_results=20001))
        if len(objects) > 20000:
            raise RuntimeError('Unexpected scratch object count')
        for obj in objects:
            obj.delete(if_generation_match=obj.generation)


def frame_bytes(f):
    return f.to_csv(sep='\t', index=False, float_format='%.17g').encode()


def basis(c):
    c = np.asarray(c, float)
    if not np.isfinite(c).all():
        raise ValueError('Nonfinite covariates')
    # Center/scale non-intercept columns before SVD to avoid age^2 conditioning.
    z = c.copy()
    for j in range(1, z.shape[1]):
        z[:, j] -= z[:, j].mean()
        sd = np.linalg.norm(z[:, j])
        if sd > 0:
            z[:, j] /= sd
    z[:, 0] /= np.linalg.norm(z[:, 0])
    u, s, _ = np.linalg.svd(z, full_matrices=False)
    rank = int(np.sum(s > s[0] * max(z.shape) * np.finfo(float).eps))
    if rank != c.shape[1]:
        raise ValueError('Rank-deficient covariates; review cohort before fitting')
    return u[:, :rank]


def transform_y(y, q):
    y = np.asarray(y, float)
    r = y - q @ (q.T @ y)
    y = stats.norm.ppf((stats.rankdata(r, method='average') - .5) / len(r))
    y -= q @ (q.T @ y)
    ss = float(y @ y)
    if ss <= 1e-12:
        raise ValueError('Phenotype has no residual variance')
    return y / np.sqrt(ss)


def adjusted(raw, projection, xy):
    a = raw - projection @ projection.T
    d = np.diag(a)
    keep = d > 1e-8
    d = d[keep]
    r = a[np.ix_(keep, keep)] / np.sqrt(np.outer(d, d))
    return keep, (r+r.T)/2, np.asarray(xy)[keep] / np.sqrt(d)


def references(ids, seed):
    ordered = np.array(sorted(map(str, ids)))
    if len(set(ordered)) != len(ordered) or len(ordered) < 5001:
        raise ValueError('Need unique IDs and more than 5,000 eligible participants')
    return np.random.default_rng(seed).permutation(ordered)[:5000].tolist()


def phenotype_sql(cdr, settings, trait, birth, medication_policy='observed'):
    # Only validated identifiers and controlled vocabulary values enter SQL.
    codes = ','.join("'"+x+"'" for x in settings['loinc'])
    units = dict(settings['units'])
    # AoU's ALP unit concept 8645 is UCUM [U]/L. Support existing config files
    # created before this spelling was included in the defaults.
    if trait == 'alp':
        units.setdefault('[u]/l', 1)
    unit_case = 'CASE unit_key ' + ' '.join(f"WHEN '{k}' THEN {v}" for k,v in units.items()) + ' END'
    statin_cte = """statins AS (
      SELECT DISTINCT ca.descendant_concept_id AS drug_concept_id
      FROM `{cdr}.concept` ingredient JOIN `{cdr}.concept_ancestor` ca
      ON ingredient.concept_id=ca.ancestor_concept_id
      WHERE ingredient.vocabulary_id='RxNorm' AND ingredient.concept_class_id='Ingredient'
      AND LOWER(ingredient.concept_name) IN
      ('atorvastatin','simvastatin','rosuvastatin','pravastatin','lovastatin','fluvastatin','pitavastatin')),
    """.format(cdr=cdr) if trait == 'ldl' else ''
    exposed = f"""EXISTS(SELECT 1 FROM `{cdr}.drug_exposure` d JOIN statins s USING(drug_concept_id)
      WHERE d.person_id=m.person_id AND m.measurement_date BETWEEN d.drug_exposure_start_date
      AND COALESCE(d.drug_exposure_end_date,d.drug_exposure_start_date))""" if trait == 'ldl' else 'FALSE'
    correction = 'value/IF(exposed,0.7,1.0)' if medication_policy != 'observed' else 'value'
    lo, hi = settings['bounds']
    return f"""WITH {statin_cte}
    source_concepts AS (SELECT concept_id,standard_concept FROM `{cdr}.concept`
      WHERE vocabulary_id='LOINC' AND concept_code IN ({codes})),
    concepts AS (
      SELECT concept_id FROM source_concepts WHERE standard_concept='S'
      UNION DISTINCT SELECT r.concept_id_2 FROM source_concepts s
      JOIN `{cdr}.concept_relationship` r ON r.concept_id_1=s.concept_id
      WHERE r.relationship_id='Maps to' AND r.invalid_reason IS NULL),
    raw AS (
      SELECT CAST(m.person_id AS STRING) research_id,m.measurement_date,
      SAFE_CAST(m.value_as_number AS FLOAT64) raw_value,
      CASE p.sex_at_birth_concept_id WHEN 45878463 THEN 0.0 WHEN 45880669 THEN 1.0 END sex_at_birth_male,
      DATE_DIFF(m.measurement_date,{birth},DAY)/365.25 age,
      REGEXP_REPLACE(LOWER(REPLACE(REPLACE(CASE WHEN COALESCE(m.unit_concept_id,0)=0
        THEN COALESCE(m.unit_source_value,'') ELSE COALESCE(u.concept_code,'') END,'µ','u'),'μ','u')),r'\\s+','') unit_key,
      COALESCE(u.vocabulary_id,'') unit_vocabulary, {exposed} exposed
      FROM `{cdr}.measurement` m JOIN `{cdr}.person` p USING(person_id)
      LEFT JOIN `{cdr}.concept` u ON u.concept_id=m.unit_concept_id
      WHERE m.measurement_concept_id IN (SELECT concept_id FROM concepts)
      AND COALESCE(m.operator_concept_id,0) IN (0,4172703)),
    converted AS (SELECT *,raw_value*({unit_case}) value FROM raw),
    valid AS (SELECT *,{correction} corrected_value FROM converted
      WHERE age BETWEEN 18 AND 120 AND sex_at_birth_male IS NOT NULL
      AND measurement_date IS NOT NULL AND value BETWEEN {lo} AND {hi}
      AND NOT IS_NAN(value) AND NOT IS_INF(value)),
    unique_values AS (SELECT DISTINCT research_id,measurement_date,corrected_value,age,sex_at_birth_male FROM valid),
    daily AS (SELECT DISTINCT research_id,measurement_date,age,sex_at_birth_male,
      PERCENTILE_CONT(corrected_value,0.5) OVER(PARTITION BY research_id,measurement_date) daily_value
      FROM unique_values),
    samples AS (SELECT DISTINCT research_id,sex_at_birth_male,
      PERCENTILE_CONT(daily_value,0.5) OVER(PARTITION BY research_id) phenotype,
      PERCENTILE_CONT(age,0.5) OVER(PARTITION BY research_id) age,
      COUNT(*) OVER(PARTITION BY research_id) n_measurement_days FROM daily)
    SELECT TO_JSON_STRING(s) record,'sample' row_type FROM samples s
    UNION ALL SELECT TO_JSON_STRING(STRUCT(unit_key,unit_vocabulary,COUNT(*) AS n_records,
      COUNTIF(value BETWEEN {lo} AND {hi}) AS n_in_value_bounds,COUNTIF(exposed) AS n_statin_exposed)),'unit_audit'
      FROM converted GROUP BY unit_key,unit_vocabulary"""


def prepare(c, store):
    old = store.get('participants_complete.json', optional=True)
    if old:
        done = json.loads(old)
        for item in done['traits'].values():
            store.checked(item['sample']); store.checked(item['basis'])
        print('Reusing frozen phenotypes and nested reference lists', flush=True)
        return done
    from google.cloud import bigquery
    cdr = c.get('cdr_dataset') or os.environ.get('WORKSPACE_CDR')
    if not cdr:
        raise ValueError('Set WORKSPACE_CDR or configure cdr_dataset before preparing the cohort')
    cdr = cdr.replace(':','.',1)
    if not re.fullmatch(r'[A-Za-z0-9_-]+\.[A-Za-z0-9_]+', cdr):
        raise ValueError('Invalid CDR dataset')
    bq = bigquery.Client(project=store.project)
    fields = {f.name for f in bq.get_table(cdr+'.person').schema}
    if 'birth_datetime' in fields:
        birth = 'SAFE_CAST(p.birth_datetime AS DATE)'
        if 'year_of_birth' in fields:
            birth = "COALESCE(SAFE_CAST(p.birth_datetime AS DATE),SAFE_CAST(CONCAT(CAST(p.year_of_birth AS STRING),'-07-01') AS DATE))"
    elif 'year_of_birth' in fields:
        birth = "SAFE_CAST(CONCAT(CAST(p.year_of_birth AS STRING),'-07-01') AS DATE)"
    else:
        raise RuntimeError('No supported birth field')
    sources = {}
    def read(rel, column):
        b,m = store.external(c['aux_root']+'/'+rel); sources[rel]=m
        f = pd.read_csv(io.BytesIO(b),sep='\t',dtype={column:'string'})
        return f.rename(columns={column:'research_id'})
    pca = read('pca/EUR/AoU_v9_EUR_training_pca.tsv','s')
    ancestry = read('ancestry/ancestry_preds.tsv','research_id')
    flags = read('qc/flagged_samples.tsv','s')
    related = read('relatedness/relatedness_flagged_samples.tsv','sample_id')
    if pca.research_id.duplicated().any() or ancestry.research_id.duplicated().any():
        raise RuntimeError('Duplicate sample metadata IDs')
    excluded = set(flags.research_id.dropna()) | set(related.research_id.dropna())
    eur = set(ancestry.loc[ancestry.ancestry_pred.str.lower().eq('eur'),'research_id'])-excluded
    pca = pca.loc[pca.research_id.isin(eur),['research_id']+PCS]
    records = {}
    for index,trait in enumerate(sorted(set(x['trait'] for x in c['loci']))):
        sql = phenotype_sql(cdr,c['traits'][trait],trait,birth,c['ldl_statin_policy'])
        job = bq.query(sql,location=bq.get_dataset(cdr).location,
            job_config=bigquery.QueryJobConfig(maximum_bytes_billed=c['maximum_query_bytes']))
        result = list(job.result())
        sample = pd.DataFrame([json.loads(r['record']) for r in result if r['row_type']=='sample'])
        audit = [json.loads(r['record']) for r in result if r['row_type']=='unit_audit']
        if sample.empty:
            raise RuntimeError('No phenotype records for '+trait+'; unit audit: '+json.dumps(audit)+
                '; run python3 diagnose_phenotypes.py --trait '+trait+' before extracting loci')
        sample['research_id'] = sample.research_id.astype('string')
        if sample.research_id.duplicated().any():
            raise RuntimeError('Duplicate phenotype participants')
        sample = sample.merge(pca,on='research_id',validate='one_to_one').sort_values('research_id').reset_index(drop=True)
        sample['intercept']=1.;sample['age_squared']=sample.age**2
        sample = sample.loc[np.isfinite(sample[COVS+['phenotype']].to_numpy(float)).all(axis=1)].reset_index(drop=True)
        ref = references(sample.research_id,c['seed']+index)
        rank = {s:i+1 for i,s in enumerate(ref)}
        sample['ref_rank'] = sample.research_id.map(rank).fillna(0).astype(int)
        q=basis(sample[COVS].to_numpy(float));y=transform_y(sample.phenotype,q)
        h = pd.DataFrame(q,columns=[f'q{i}' for i in range(q.shape[1])])
        h.insert(0,'s',sample.research_id.to_numpy());h['y_unit']=y;h['ref_rank']=sample.ref_rank
        # Orthonormal covariate basis fitted separately in each nested panel.
        # Zero outside the panel; these rows are never used in that panel's LD.
        for n in c['reference_sizes']:
            mask=(sample.ref_rank>0)&(sample.ref_rank<=n)
            qr=basis(sample.loc[mask,COVS].to_numpy(float))
            for j in range(qr.shape[1]):
                h[f'r{n}_q{j}']=0.0
                h.loc[mask,f'r{n}_q{j}']=qr[:,j]
        sm=store.put(f'participants/{trait}.tsv',frame_bytes(sample),frozen=True)
        bm=store.put(f'participants/{trait}_basis.tsv',frame_bytes(h),frozen=True)
        records[trait]={'sample':sm,'basis':bm,'n_samples':len(sample),'covariate_rank':q.shape[1],
          'query_sha256':digest(sql.encode()),'query_job_id':job.job_id,'unit_audit':audit,
          'ldl_policy':c['ldl_statin_policy'] if trait=='ldl' else None}
        print(trait,': eligible N =',len(sample),'; references overlap GWAS by design',flush=True)
    done={'traits':records,'sources':sources,'cdr_dataset':cdr,'birth_expression':birth,
          'phenotype':'daily median then across-day median; residual INT followed by reprojection',
          'covariates':COVS,'reference_ld':'covariate_adjusted_within_panel','sample_size_convention':'N'}
    store.put('participants_complete.json',encoded(done),frozen=True)
    return done


def entry_qc(mt, hl):
    if 'FT' not in mt.entry.dtype.fields:
        raise RuntimeError('AoU FT annotation missing; inspect schema')
    ft=mt.FT
    if ft.dtype==hl.tstr:
        ok=hl.is_missing(ft)|(ft=='PASS')|(ft=='.')
    elif ft.dtype==hl.tset(hl.tstr):
        ok=hl.is_missing(ft)|(hl.len(ft)==0)|(ft==hl.set(['PASS']))|(ft==hl.set(['.']))
    else:
        raise RuntimeError('Unsupported FT annotation')
    return hl.or_else(ok & mt.GT.is_diploid(),False)


def doctor():
    """Read-only imports; never installs into the managed Hail interpreter."""
    errors = dict(DEPENDENCY_ERRORS)
    for name in ('hail', 'google.cloud.bigquery', 'google.cloud.storage'):
        try:
            mod = importlib.import_module(name)
            print(name, getattr(mod, '__version__', 'available'), flush=True)
        except ImportError as error:
            errors[name] = str(error)
    print('Python:', sys.executable, flush=True)
    print('JAVA_HOME:', os.environ.get('JAVA_HOME', '(unset)'), flush=True)
    print('PYSPARK_SUBMIT_ARGS:', os.environ.get('PYSPARK_SUBMIT_ARGS', '(unset)'), flush=True)
    subprocess.run(['java', '-version'], check=True)
    if errors:
        raise RuntimeError('Missing/broken imports: ' + repr(errors) +
            '. Do not upgrade the Spark environment; use its working Hail interpreter and inspect these errors.')
    print('PASS: dependency imports. Run hail-check to exercise the actual Spark/Java backend.', flush=True)


def init_hail(store):
    import hail as hl
    from hail.utils.java import Env
    if Env._hc is not None:
        raise RuntimeError('Use a fresh terminal Python process; another Hail context is initialized')
    # Version/source-gated fix for checkpoint directories created by Hail internals.
    from hail_compat import install
    install()
    hl.init(backend='spark',master='yarn',app_name=os.environ.get('AOU_HAIL_APP_NAME','aou-ldl-batch-screen'),
        spark_conf={'spark.hadoop.fs.gs.io.buffersize.write':'1048576'},
        tmp_dir=store.root+'/_hail_tmp',log=os.environ.get('AOU_HAIL_LOG','/tmp/aou-ldl-batch-hail.log'),
        gcs_requester_pays_configuration=store.project)
    sc = hl.spark_context()
    jvm = sc._jvm
    print('Hail:', hl.__version__, '; backend Java:', jvm.java.lang.System.getProperty('java.version'),
          '; heap GiB:', round(jvm.java.lang.Runtime.getRuntime().maxMemory()/1024**3,2), flush=True)
    print('Basic Hail computation:', hl.eval(1+1), flush=True)
    return hl


@contextlib.contextmanager
def hail_session(store):
    hl = init_hail(store)
    try:
        yield hl
    except BaseException:
        # A dead Java backend can also fail during shutdown. Preserve the first traceback.
        try:
            hl.stop()
        except Exception as error:
            print('Hail shutdown also failed:', error, file=sys.stderr, flush=True)
        raise
    else:
        hl.stop()


def standardized_entries(mt, hl):
    """Restore structural holes before mean imputation; filtered cells become centered zero.

    Recompute called-only moments separately in each cohort. Restoring entries is
    essential: annotate_entries alone never visits structurally filtered cells.
    """
    mt = mt.unfilter_entries()
    x = hl.float64(mt.GT.n_alt_alleles())
    mt = mt.annotate_rows(_mom=hl.agg.stats(x))
    x = hl.float64(mt.GT.n_alt_alleles())
    return mt.annotate_entries(_z=(hl.or_else(x,mt._mom.mean)-mt._mom.mean)
        /hl.sqrt(mt._mom.stdev**2*mt._mom.n))


def assert_dense(mt, hl, n, p):
    audit = mt.aggregate_entries(hl.struct(
        n_entries=hl.agg.count(),
        n_bad=hl.agg.count_where(~hl.or_else(hl.abs(mt._z)<float('inf'),False))))
    if audit.n_entries != n*p or audit.n_bad:
        raise RuntimeError('Dense genotype diagnostic failed: missing/filtered/nonfinite standardized cells')


def live_hail_check(c, store):
    """Actual entry writer + distributed LD round trip across production block boundary."""
    with hail_session(store) as hl:
        from hail.context import TemporaryDirectory
        from hail.linalg import BlockMatrix
        block = c['block_size']
        for n in (4, block+3):
            mt=hl.utils.range_matrix_table(3,n,n_partitions=1)
            values=hl.literal([[0,1,2,None],[2,1,0,1],[0,0,1,2]],hl.tarray(hl.tarray(hl.tint32)))
            mt=mt.annotate_entries(GT=hl.unphased_diploid_gt_index_call(values[mt.row_idx][mt.col_idx%4]))
            mt=mt.filter_entries(~((mt.row_idx==1)&(mt.col_idx==0)))
            mt=mt.annotate_entries(GT=hl.or_missing(~((mt.row_idx==2)&(mt.col_idx==2)),mt.GT))
            mt=standardized_entries(mt,hl)
            if n==4:
                persisted=mt.persist()
                try:
                    if persisted.count_rows()!=3:
                        raise RuntimeError('Synthetic persistence check failed')
                finally:
                    persisted.unpersist()
                print('PASS: Hail persistence and recursive directory cleanup',flush=True)
            assert_dense(mt,hl,n,3)
            a=np.tile(np.array([[0,1,2,np.nan],[2,1,0,1],[0,0,1,2]],float),(1,(n+3)//4))[:,:n].copy()
            a[1,0]=np.nan;a[2,2]=np.nan
            mean=np.nanmean(a,axis=1,keepdims=True)
            filled=np.where(np.isnan(a),mean,a)
            expected=(filled-mean)/np.linalg.norm(filled-mean,axis=1,keepdims=True)
            with TemporaryDirectory(prefix='real_data_entry_check_',ensure_exists=True) as tmp:
                uri=tmp+'/synthetic.bm'
                BlockMatrix.write_from_entry_expr(mt._z,uri,block_size=block)
                b=BlockMatrix.read(uri)
                np.testing.assert_allclose(b.to_numpy(),expected,rtol=1e-10,atol=1e-10)
                np.testing.assert_allclose((b@b.T).to_numpy(),np.corrcoef(filled),rtol=1e-10,atol=1e-10)
            print(f'PASS: 3 x {n} imputation, dense entry writing and distributed LD; block_size={block}',flush=True)
    print('PASS: production Hail entry/LD checks, including a block boundary.',flush=True)


def raw_matrix(mt, hl, n, c, store, job, role):
    from hail.linalg import BlockMatrix
    mt=standardized_entries(mt,hl)
    p=mt.count_rows()
    assert_dense(mt,hl,n,p)
    rel=f'_scratch/{job}/{role}.bm'
    store.clean_bm(rel)
    try:
        uri=store.root+'/'+rel
        BlockMatrix.write_from_entry_expr(mt._z,uri,overwrite=True,block_size=c['block_size'])
        a=BlockMatrix.read(uri)
        if a.shape[1]!=n:
            raise RuntimeError('Sample count mismatch')
        raw=(a@a.T).to_numpy()
        return raw,mt
    finally:
        first_error = sys.exc_info()[0] is not None
        try:
            store.clean_bm(rel)
        except Exception as error:
            if not first_error:
                raise
            print('BlockMatrix cleanup also failed:',error,file=sys.stderr,flush=True)


def qc(mt, hl, n, c, maf=False):
    mt=mt.annotate_rows(_qc=hl.agg.stats(hl.float64(mt.GT.n_alt_alleles())))
    ok=(mt._qc.n>=c['call_rate_min']*n)&(mt._qc.stdev>1e-8)
    if maf:
        af=mt._qc.mean/2;ok &= (af>=c['maf_min'])&(af<=1-c['maf_min'])
    return mt.filter_rows(hl.or_else(ok,False))


def save_matrix(store, rel, r, n):
    if not np.isfinite(r).all() or np.max(abs(r-r.T))>1e-7 or np.max(abs(np.diag(r)-1))>1e-6 or np.max(abs(r))>1+1e-6:
        raise RuntimeError('LD numerical validation failed')
    with tempfile.TemporaryFile() as f:
        with gzip.GzipFile(fileobj=f,mode='wb',mtime=0) as gz:
            # Stream rows instead of materializing a full matrix-sized text string.
            for row in r:
                gz.write(('\t'.join(format(x,'.17g') for x in row)+'\n').encode())
        f.seek(0);info=store.put(rel,f.read())
    return dict(info,n_samples=n,shape=list(r.shape))


def extract(c, store, participants, only=None):
    if only and not set(only)<=set(x['id'] for x in c['loci']):
        raise ValueError('Unknown locus ID')
    with hail_session(store) as hl:
        aou=hl.read_matrix_table(c['genotype_uri'])
        if aou.locus.dtype.reference_genome.name!='GRCh38':
            raise RuntimeError('AoU build must be GRCh38')
        for locus in c['loci']:
            if only and locus['id'] not in only:
                continue
            job=locus['id'];root='loci/'+job
            print(job,': checking/extracting region',flush=True)
            old=store.get(root+'/complete.json',optional=True)
            if old:
                m=json.loads(old)
                for key in ['variants','associations']:
                    store.checked(m[key])
                for v in m['matrices'].values():
                    store.checked(v)
                print(job,'reusing verified completed extraction',flush=True);continue
            pm=participants['traits'][locus['trait']];N=pm['n_samples'];k=pm['covariate_rank']
            store.checked(pm['basis'])
            ht=hl.import_table(pm['basis']['uri'],key='s',types={'s':hl.tstr,'ref_rank':hl.tint32,
                'y_unit':hl.tfloat64,**{f'q{i}':hl.tfloat64 for i in range(k)},
                **{f'r{n}_q{i}':hl.tfloat64 for n in c['reference_sizes'] for i in range(k)}})
            start=locus['anchor']-c['half_window_bp'];end=locus['anchor']+c['half_window_bp']+1
            interval=hl.parse_locus_interval(f"{locus['chrom']}:{start}-{end}",reference_genome='GRCh38')
            g=hl.filter_intervals(aou,[interval])
            g=g.filter_cols(hl.is_defined(ht[g.s]));g=g.annotate_cols(_sample=ht[g.s])
            if g.count_cols()!=N:
                raise RuntimeError('Frozen GWAS samples missing from AoU genotypes')
            g=g.filter_rows((hl.len(g.alleles)==2)&hl.is_snp(g.alleles[0],g.alleles[1])&hl.or_else(hl.len(g.filters)==0,False))
            g=g.select_entries(GT=hl.or_missing(entry_qc(g,hl),g.GT))
            # Refuse duplicate allele keys instead of silently misaligning variants.
            keys=g.rows().select().collect()
            if len(set((str(x.locus),tuple(x.alleles)) for x in keys))!=len(keys):
                raise RuntimeError('Duplicate variant keys')
            g=qc(g,hl,N,c,maf=True)
            aou_count=g.count_rows()
            if aou_count>c['max_variants'] or aou_count<11:
                raise RuntimeError('AoU variant count outside 16-GB pilot bounds: '+str(aou_count)+'; no SNPs were thinned. Inspect the count before changing the memory budget or region.')
            # Common variant universe across the GWAS and all three nested panels.
            for n in c['reference_sizes']:
                ref=g.filter_cols((g._sample.ref_rank>0)&(g._sample.ref_rank<=n))
                if ref.count_cols()!=n:
                    raise RuntimeError('Reference panel is not the requested size')
                good=qc(ref,hl,n,c).rows().select()
                g=g.filter_rows(hl.is_defined(good[g.row_key]))
            # Freeze row order before any matrix calculation.
            g=g.repartition(c['partitions'],shuffle=True).add_row_index('_index')
            p=g.count_rows()
            if p<11:
                raise RuntimeError('Too few variants survive reference QC')
            if 8*8*p*p/1024**3>c['max_driver_matrix_gib']:
                raise RuntimeError('Preparation matrix estimate exceeds 2-GiB default budget; inspect variant count before changing resources. No automatic thinning or resizing.')
            print(job,':',p,'AoU variants; computing in-sample LD',flush=True)
            raw,z=raw_matrix(g,hl,N,c,store,job,'gwas')
            z=z.annotate_rows(_proj=hl.agg.array_sum(hl.array([z._sample[f'q{i}']*z._z for i in range(k)])),
                             _xy=hl.agg.sum(z._z*z._sample.y_unit))
            rows=sorted(z.rows().collect(),key=lambda r:r._index)
            if [r._index for r in rows]!=list(range(p)):
                raise RuntimeError('Variant ordering failed')
            proj=np.asarray([r._proj for r in rows]);xy=np.asarray([r._xy for r in rows])
            keep,adjusted_r,v=adjusted(raw,proj,xy)
            selected=np.flatnonzero(keep)
            if len(selected)<11:
                raise RuntimeError('Too few variants after covariate projection')
            g=g.filter_rows(hl.literal(set(selected.tolist())).contains(g._index))
            rows=[rows[i] for i in selected];raw=raw[np.ix_(keep,keep)]
            af=np.array([r._mom.mean/2 for r in rows]) if '_mom' in rows[0] else np.array([r._qc.mean/2 for r in rows])
            variants=pd.DataFrame([{'variant_id':f'{r.locus.contig}:{r.locus.position}:{r.alleles[0]}:{r.alleles[1]}',
              'chromosome':r.locus.contig,'position':r.locus.position,'ref':r.alleles[0],'alt':r.alleles[1],
              'gwas_af':float(a)} for r,a in zip(rows,af)])
            associations=variants[['variant_id']].copy();associations['v']=v
            associations['t']=v*np.sqrt((N-k-1)/np.maximum(1-v*v,1e-15))
            associations['p_value']=2*stats.t.sf(abs(associations.t),df=N-k-1)
            associations['neg_log10_p']=- (np.log(2)+stats.t.logsf(abs(associations.t),df=N-k-1))/np.log(10)
            associations['beta_standardized']=v
            associations['se_standardized']=np.sqrt(np.maximum(1-v*v,0)/(N-k-1))
            associations['n']=N
            # Direct Hail OLS check: raw phenotype here is the transformed, projected y scaled by sqrt(N).
            check=z.filter_rows(hl.literal(set(selected.tolist())).contains(z._index))
            # Restrict to deterministic first, middle and last retained variants.
            check_ids={int(selected[0]),int(selected[len(selected)//2]),int(selected[-1])}
            check=check.filter_rows(hl.literal(check_ids).contains(check._index))
            result=hl.linear_regression_rows(y=check._sample.y_unit*np.sqrt(N),x=check.GT.n_alt_alleles(),
                covariates=[check._sample[f'q{i}'] for i in range(k)],pass_through=[check._index]).collect()
            # Missing GTs: Hail and our summaries both use per-variant mean imputation.
            tmap={int(i):float(tv) for i,tv in zip(selected,associations.t)}
            if len(result)!=len(check_ids) or any(not np.isclose(float(r.t_stat),tmap[int(r._index)],rtol=1e-5,atol=1e-7) for r in result):
                raise RuntimeError('Independent Hail regression t-statistic check failed')
            # All reference matrices use exactly this ordered SNP universe.
            matrices={
              'in_sample_adjusted':save_matrix(store,root+'/in_sample_adjusted.tsv.gz',adjusted_r,N),
              'in_sample_raw':save_matrix(store,root+'/in_sample_raw.tsv.gz',raw,N)}
            del adjusted_r,raw,proj
            expected_order=[r._index for r in rows]
            for n in reversed(c['reference_sizes']):
                label=f'aou_n{n}_adjusted'
                print(job,': computing',label,flush=True)
                ref=g.filter_cols((g._sample.ref_rank>0)&(g._sample.ref_rank<=n))
                matrix,rz=raw_matrix(ref,hl,n,c,store,job,'reference')
                rz=rz.annotate_rows(_refproj=hl.agg.array_sum(
                    hl.array([rz._sample[f'r{n}_q{i}']*rz._z for i in range(k)])))
                rr=rz.rows().collect()
                order_values=[r._index for r in rr]
                if sorted(order_values)!=expected_order:
                    raise RuntimeError('Reference variant-order check failed')
                permutation=np.argsort(order_values)
                matrix=matrix[np.ix_(permutation,permutation)]
                projection=np.asarray([rr[i]._refproj for i in permutation])
                good,r_adj,_=adjusted(matrix,projection,np.zeros(len(rows)))
                if not good.all():
                    raise RuntimeError('A reference variant has zero residual variance; review QC with a new run_id')
                matrices[label]=save_matrix(store,root+'/'+label+'.tsv.gz',r_adj,n)
                del matrix,r_adj,projection
            vm=store.put(root+'/variants.tsv',frame_bytes(variants));am=store.put(root+'/associations.tsv',frame_bytes(associations))
            meta={'locus':locus,'n_samples':N,'covariate_rank':k,'n_variants':len(rows),
              'n_before_reference_qc':aou_count,'sample_size_convention':'N',
              'reference_ld':'covariate_adjusted_within_panel',
              'reference_gwas_overlap':{f'aou_n{n}_adjusted':n for n in c['reference_sizes']},
              'variants':vm,'associations':am,'matrices':matrices,
              'regression_check':'Hail OLS t agrees on first/middle/last retained variants',
              'hail_version':hl.__version__,'anchor_present':any(variants.position.eq(locus['anchor']))}
            store.put(root+'/complete.json',encoded(meta),frozen=True)
            print(job,': complete;',len(rows),'variants; anchor present:',meta['anchor_present'],flush=True)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('command',choices=['init','preflight','prepare','extract','all','status','fetch','push','exists','doctor','hail-check'])
    ap.add_argument('--config',default=str(HERE/'config.json'))
    ap.add_argument('--locus',action='append');ap.add_argument('--uri');ap.add_argument('--path');ap.add_argument('--rel')
    a=ap.parse_args()
    if a.command=='init':
        p=Path(a.config)
        if p.exists():
            raise FileExistsError('Config already exists; edit it rather than overwrite')
        p.write_bytes(encoded(DEFAULTS));print('Created',p);return
    if a.command=='doctor':
        doctor();return
    if DEPENDENCY_ERRORS:
        raise RuntimeError('Missing numerical imports: '+repr(DEPENDENCY_ERRORS)+'; run doctor, do not upgrade the Spark environment')
    c=config(a.config);s=Store(c)
    if a.command=='exists':
        print('yes' if s.blob(a.rel).exists() else 'no');return
    if a.command=='fetch':
        if not a.uri or not a.uri.startswith(s.root+'/'):
            raise ValueError('Fetch requires an input URI in this run')
        Path(a.path).write_bytes(s.get(a.uri[len(s.root)+1:]));return
    if a.command=='push':
        s.put(a.rel,Path(a.path).read_bytes());return
    if a.command=='status':
        (HERE/'run_root.txt').write_text(s.root+'\n')
        for l in c['loci']:
            done=s.get('loci/'+l['id']+'/complete.json',optional=True)
            print(l['id'], 'extracted' if done else 'pending')
        print('Run root:',s.root);return
    # Start each locus in a fresh process so a long-lived/dead JVM cannot carry over.
    if a.command in ('extract','all') and (not a.locus or len(a.locus)>1):
        if a.command=='all':
            subprocess.run([sys.executable,str(HERE/'prepare_real_data.py'),'prepare','--config',a.config],check=True)
        for lid in a.locus or ['SORT1_LDL']:
            subprocess.run([sys.executable,str(HERE/'prepare_real_data.py'),'extract','--config',a.config,'--locus',lid],check=True)
        return
    import fcntl
    with open(HERE/'.preparation.lock','w') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        specification={'config':c,'code_sha256':digest(Path(__file__).read_bytes()),
                       'hail_compat_sha256':digest((HERE/'hail_compat.py').read_bytes())}
        s.put('specification.json',encoded(specification),frozen=True)
        (HERE/'run_root.txt').write_text(s.root+'\n')
        if a.command=='hail-check':
            live_hail_check(c,s);return
        if a.command=='preflight':
            with hail_session(s) as hl:
                mt=hl.read_matrix_table(c['genotype_uri']);print('AoU genome:',mt.locus.dtype.reference_genome.name)
                print('AoU entry schema:',mt.entry.dtype)
                if mt.locus.dtype.reference_genome.name!='GRCh38' or list(mt.col_key.dtype.fields)!=['s']:
                    raise RuntimeError('Unexpected AoU genome build or column key')
                if not {'GT','FT'}<=set(mt.entry.dtype.fields) or 'filters' not in mt.row.dtype.fields:
                    raise RuntimeError('Required QC fields missing')
                for rel in ['pca/EUR/AoU_v9_EUR_training_pca.tsv','ancestry/ancestry_preds.tsv',
                            'qc/flagged_samples.tsv','relatedness/relatedness_flagged_samples.tsv']:
                    _, info=s.external(c['aux_root']+'/'+rel)
                    print('Accessible metadata:',rel)
            print('Preflight passed; no phenotype query or regional extraction run.');return
        if a.command in ['prepare','all']:
            p=prepare(c,s)
        else:
            completed=s.get('participants_complete.json',optional=True)
            if completed is None:
                raise RuntimeError('Phenotype preparation has not completed for this run. Run prepare successfully before extract.')
            p=json.loads(completed)
        if a.command in ['extract','all']:
            extract(c,s,p,a.locus)
        print('Run root:',s.root)


if __name__=='__main__':
    main()
