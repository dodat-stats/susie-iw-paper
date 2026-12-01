import gzip, io, json
from pathlib import Path
import numpy as np
import pandas as pd
import prepare_real_data as p
from ld_core import file_sha, atomic_json, Bed
from reference_core import draw_indices
HERE=Path(__file__).resolve().parent
def encoded(x):return p.encoded(x)
def frame(b):return pd.read_csv(io.BytesIO(b),sep='\t',float_precision='round_trip')
def atomic_bytes(path,data):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    temp=path.with_name(path.name+'.partial');temp.write_bytes(data);temp.replace(path)
def frozen(path,data):
    path=Path(path)
    if path.exists() and path.read_bytes()!=data:raise ValueError('Frozen input changed: '+str(path))
    atomic_bytes(path,data)
def case_key(locus,rep,n):return f'{locus}/rep{rep:03d}/n{n}' if rep else f'{locus}/in_sample'
class Source:
    def __init__(self,c,role):
        self.maximum_variants=c['maximum_variants']
        self.role=role;self.directory=Path(c['sources'][role]['directory'])
        self.c=c['sources'][role]['config'];self._stores={}
        if file_sha(self.directory/'config.json') != c['sources'][role]['config_sha256']:
            raise ValueError('Original configuration changed: '+role)
    def store(self,which='output_config'):
        if which not in self._stores:self._stores[which]=p.Store(self.c[which])
        return self._stores[which]
    def read(self,rel):
        f=self.directory/rel
        if f.is_file():return f.read_bytes()
        # The original 30-draw bundle did not copy baseline_summary.tsv into
        # its inputs. Retrieve the actual Section 2.4 baseline from its saved
        # in-sample run, never substitute the later Section 2.3 baseline.
        if rel.startswith('inputs/') and rel.split('/')[-1].startswith('baseline_'):
            locus=rel.split('/')[1];name=rel.split('/')[-1]
            filename={'baseline_summary.tsv':'summary.tsv','baseline_pip.tsv':'pip.tsv','baseline_cs.tsv':'cs_members.tsv'}[name]
            run=self.c.get('baseline_fit_run_id','ldl_insample3_v1' if self.role=='apoe' else 'ldl_insample18_tol1e4_v1')
            return self.store('source_output_config').get('fits/'+run+'/'+locus+'/'+filename)
        cloud=rel
        if rel.startswith('protected-cache/'):
            cloud='_samples/'+rel.split('/',1)[1]
        data=self.store().get(cloud)
        atomic_bytes(f,data)
        return data
    def json(self,rel):return json.loads(self.read(rel))
    def input(self,locus):
        meta=self.json('inputs/'+locus+'/meta.json')
        out=HERE/'inputs'/self.role/locus
        for name,key in [('variants.tsv','variants_sha256'),('associations.tsv','associations_sha256')]:
            data=self.read('inputs/'+locus+'/'+name)
            if p.digest(data)!=meta[key]:raise ValueError('Original input checksum differs: '+name)
            frozen(out/name,data)
        frozen(out/'meta.json',encoded(meta))
        v=frame((out/'variants.tsv').read_bytes());a=frame((out/'associations.tsv').read_bytes())
        if v.variant_id.duplicated().any() or v.variant_id.tolist()!=a.variant_id.tolist():
            raise ValueError('Variant order/alleles differ')
        if not (a.n==meta['n_gwas']).all() or not np.isfinite(a.t).all():
            raise ValueError('Invalid original GWAS statistics')
        if {'beta_standardized','se_standardized'}<=set(a):
            if not np.allclose(a.t,a.beta_standardized/a.se_standardized,rtol=1e-7,atol=1e-9):
                raise ValueError('Saved full-cohort t disagrees with beta/SE')
        if len(v)!=meta['p']:raise ValueError('Variant count changed')
        if not 11<=len(v)<=self.maximum_variants:raise ValueError('Outside configured SNP bound')
        if not np.isfinite(a.v).all() or (abs(a.v)>=1).any():raise ValueError('Invalid correlation input')
        return meta,v,a
    def ids(self):
        ids=self.json('protected-cache/canonical_ids.json')
        if ids!=sorted(ids) or len(ids)!=len(set(ids)):raise ValueError('Invalid canonical sample ordering')
        return ids
    def panel(self,locus,rep,n):
        meta=self.json('inputs/'+locus+'/meta.json')
        # IDs are strings even if they look numeric; avoid float formatting.
        sample=pd.read_csv(io.BytesIO(gzip.decompress(self.read(f'protected-cache/rep{rep:03d}.tsv.gz'))),sep='\t',dtype={'s':str})
        ids=self.ids();e=self.c['experiment']
        if len(ids)!=meta['n_gwas'] or p.digest(encoded(ids))!=meta['cohort_sha256']:
            raise ValueError('Frozen cohort identity differs')
        draw=draw_indices(len(ids),5000,e['master_seed'],rep)
        expected=[ids[i] for i in draw]
        if sample['rank'].tolist()!=list(range(1,5001)) or sample.s.tolist()!=expected:
            raise ValueError('Saved replication differs from the original seed/draw')
        chosen=expected[:n]
        identity=dict(run_signature=meta['run_signature'],locus=locus,replication=rep,n_reference=n,
            sample_sha256=p.digest(('\n'.join(chosen)+'\n').encode()),
            variants_sha256=meta['variants_sha256'],associations_sha256=meta['associations_sha256'])
        panel=self.json('results/'+case_key(locus,rep,n)+'/panel.json')
        if panel['identity']!=identity or panel['reference_ld']!='raw' or panel['n_gwas']!=len(ids):
            raise ValueError('Original panel identity does not match the saved draw')
        return panel,chosen
    def artifact(self,locus,rep,n,method,name):
        rel='results/'+case_key(locus,rep,n)+'/'+method
        m=self.json(rel+'/complete.json')['files'][name]
        local=self.directory/rel/name
        data=local.read_bytes() if local.exists() else self.store().checked(m)
        if p.digest(data)!=m['sha256']:raise ValueError('Original fit artifact checksum differs')
        return data
    def manifest(self,locus):
        cache=HERE/'protected-cache'/self.role/locus/'locus_manifest.json'
        if not cache.exists():atomic_bytes(cache,self.store('source_output_config').get('loci/'+locus+'/complete.json'))
        m=json.loads(cache.read_text());meta=self.json('inputs/'+locus+'/meta.json')
        if m['identity']!=meta['source_identity'] or m['variants']['sha256']!=meta['variants_sha256'] or m['associations']['sha256']!=meta['associations_sha256']:
            raise ValueError('Saved in-sample LD is from different GWAS inputs')
        if m['n_samples']!=meta['n_gwas'] or set(m['matrices'])!={'in_sample_adjusted'}:
            raise ValueError('Expected matching covariate-adjusted in-sample LD')
        return m
    def genotypes(self,locus,v):
        cache=HERE/'protected-cache'/self.role/locus;cache.mkdir(parents=True,exist_ok=True)
        ep=cache/'genotype_manifest.json'
        if not ep.exists():atomic_bytes(ep,self.store('source_output_config').get('_genotypes/'+locus+'/complete.json'))
        m=json.loads(ep.read_text())
        if m['identity']!=self.manifest(locus)['identity']:raise ValueError('Genotype export identity differs')
        if set(m['files'])!={'bed','bim','fam'}:raise ValueError('Incomplete genotype export')
        paths=self.directory/'genotype_paths.json'
        prefix=Path(json.loads(paths.read_text())[locus]) if paths.exists() else cache/'genotypes'
        if not prefix.is_absolute():prefix=self.directory/prefix
        if not all(Path(str(prefix)+'.'+ext).exists() for ext in m['files']):
            prefix=cache/'genotypes'
            for ext,fm in m['files'].items(): download(self.store('source_output_config'),fm,Path(str(prefix)+'.'+ext))
        receipt=cache/'bed_verified.json';stamp={ext:dict(path=str(Path(str(prefix)+'.'+ext).resolve()),
            size=Path(str(prefix)+'.'+ext).stat().st_size,mtime=Path(str(prefix)+'.'+ext).stat().st_mtime_ns,
            sha256=fm['sha256']) for ext,fm in m['files'].items()}
        if not receipt.exists() or json.loads(receipt.read_text())!=stamp:
            for ext,fm in m['files'].items():
                if file_sha(str(prefix)+'.'+ext)!=fm['sha256']:raise ValueError('Source BED/BIM/FAM checksum differs')
            atomic_json(receipt,stamp)
        return Bed(prefix,v,self.ids())

def download(store,m,path):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    if path.exists() and file_sha(path)==m['sha256']:return path
    if not m['uri'].startswith(store.root+'/'):raise ValueError('Artifact is outside expected protected run')
    tmp=path.with_name(path.name+'.partial')
    store.blob(m['uri'][len(store.root)+1:]).download_to_filename(str(tmp),
        if_generation_match=int(m['generation']) if 'generation' in m else None)
    if file_sha(tmp)!=m['sha256']:raise ValueError('Downloaded artifact checksum differs')
    tmp.replace(path);return path
