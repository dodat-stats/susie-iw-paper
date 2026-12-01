"""Shared state, stable seeds, manifests, and short blocking metadata locks."""
import contextlib,fcntl,hashlib,json,os,pathlib,time,importlib.metadata
from functools import lru_cache
BASE=pathlib.Path(__file__).resolve().parent

def sha(path):
    h=hashlib.sha256()
    with (path.open('rb') if hasattr(path,'open') else open(path,'rb')) as f:
        for chunk in iter(lambda:f.read(1024*1024),b''):h.update(chunk)
    return h.hexdigest()

def read(path):return json.loads(path.read_text() if hasattr(path,'read_text') else pathlib.Path(path).read_text())
def atomic_json(path,value):
    p=pathlib.Path(path);p.parent.mkdir(parents=True,exist_ok=True)
    tmp=p.with_name(p.name+f'.{os.getpid()}.partial');tmp.write_text(json.dumps(value,indent=2,allow_nan=False)+'\n');os.replace(tmp,p)

def config():
    return _config(os.environ.get('RCC_EXPERIMENT','reference_size'))

@lru_cache(maxsize=2)
def _config(experiment):
    # Each worker has an immutable configuration; avoid millions of shared-FS reads.
    c=read(BASE/'config.json');s=c['simulation'];f=c['fitting']
    if experiment not in c['experiments']:raise ValueError('Unknown RCC_EXPERIMENT')
    if not c['run_id'] or '/' in c['run_id'] or '..' in c['run_id']:raise ValueError('Unsafe run_id')
    assert s['n_gwas']>0 and s['n_reference']>=20
    assert s['n_regions']==s['n_loci_per_length']*len(s['sequence_lengths'])
    assert s['min_variants']>f['L_max']
    assert len(set(s['L_true']))==len(s['L_true']) and all(1<=x<=f['L_max'] for x in s['L_true'])
    assert all(0<h<1 for h in s['h2'])
    assert c['methods']==['RSS','IW','CARMA','CARMA_SuSiE']
    assert c['design_version']=='carma_s21_v9'
    assert c['designs']==[{'design':'unrestricted','L_true':3}]
    assert abs(c['carma']['tau']-3.84146/(s['n_gwas']*c['carma_prior_calibration']['pve_upper_bound']))<1e-12
    assert s['causal_configuration']=='independent_per_locus_design_L_h2_and_draw'
    assert s['independent_h2_draws'] is True
    assert len(set(s['h2']))==len(s['h2'])
    assert s['n_individuals']==s['n_gwas']+s['n_reference']
    assert max(s['reference_sizes'])==s['n_reference']
    assert s['reference_sizes']==sorted(set(s['reference_sizes']),reverse=True)
    assert min(s['reference_sizes'])>=20
    assert s['divergence_times']==sorted(set(s['divergence_times']))
    assert 0<min(s['divergence_times'])<=max(s['divergence_times'])<2040
    assert c['storage']['ld_retention']=='node_local_only' and c['storage']['audit_region_ids']==[]
    c['experiment']=experiment;c['run_id']+='_'+experiment
    return c

def work():
    p=pathlib.Path(os.environ.get('RCC_RESULTS_ROOT',str(BASE/'results'))).resolve()/config()['run_id'];p.mkdir(parents=True,exist_ok=True);return p

@contextlib.contextmanager
def lock(path,wait=False):
    p=pathlib.Path(path);p.parent.mkdir(parents=True,exist_ok=True)
    with p.open('a+') as f:
        try:fcntl.flock(f,fcntl.LOCK_EX|(0 if wait else fcntl.LOCK_NB))
        except BlockingIOError:raise RuntimeError(f'An active process holds {p}; do not remove live locks')
        yield

def seed(key):
    return int.from_bytes(hashlib.sha256(f"{config()['seed']}:{config()['experiment']}:{key}".encode()).digest()[:8],'little')%2147483646+1

def environment():
    import platform
    return {'python':platform.python_version(),'packages':{x:importlib.metadata.version(x) for x in ['numpy','scipy','pandas','matplotlib','msprime','tskit','stdpopsim']}}

def freeze(check_environment=True):
    c=config();root=work();science={k:v for k,v in c.items() if k!='execution'}
    # Pin the code that generates, fits, checkpoints, and evaluates scientific outcomes.
    names=['common.py','causal_sampling.py','figures.py','generate.py','snp_filtering.py','reference_demography.py','divergence_demography.py','fit.py','fit.R','carma.R','locus.py','report.py','analysis.py','runtime_summary.py','storage.py','requirements.txt','r_environment.R']
    files={n:sha(BASE/n) for n in names}
    for p in sorted((BASE/'packages').rglob('*')):
        if p.is_file() and '__pycache__' not in p.parts and 'build' not in p.parts:files[str(p.relative_to(BASE))]=sha(p)
    envdir=BASE/'.environment'
    for p in sorted(envdir.glob('*.json')):files[str(p.relative_to(BASE))]=sha(p)
    if check_environment:
        if not (envdir/'python.json').exists() or not (envdir/'r.json').exists():raise RuntimeError('Run setup.sh first')
        if read(envdir/'python.json')!=environment():raise RuntimeError('Python environment changed; restore the recorded environment')
    spec={'configuration':science,'files':files}
    with lock(root/'spec.lock',wait=True):
        p=root/'specification.json'
        if p.exists():
            if read(p)!=spec:raise RuntimeError('Scientific code/configuration/environment changed: choose a new run_id')
        else:atomic_json(p,spec)
    return root

def commit(folder,names,**extra):
    d=pathlib.Path(folder)
    atomic_json(d/'complete.json',{'files':{n:sha(d/n) for n in names},**extra})

def verify(folder,hashes=True):
    d=folder if hasattr(folder,'read_text') else pathlib.Path(folder);m=d/'complete.json'
    if not m.exists():return None
    obj=read(m)
    for n,h in obj['files'].items():
        p=d/n
        if not p.is_file() or (hashes and sha(p)!=h):raise RuntimeError(f'Checksum/missing file: {p}')
    return obj

def progress(folder,phase,**kw):
    atomic_json(pathlib.Path(folder)/'progress.json',{'phase':phase,'utc':time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),'pid':os.getpid(),**kw})
    print(phase,kw,flush=True)

def region_spec(region):
    s=config()['simulation']
    if not 1<=region<=s['n_regions']:raise ValueError('Region out of range')
    length=s['sequence_lengths'][(region-1)%len(s['sequence_lengths'])]
    return {'experiment':config()['experiment'],'region':region,'sequence_length':length,'length_mb':length/1e6,
            'locus_replicate':(region-1)//len(s['sequence_lengths'])+1}

def task_map():
    s=config()['simulation']
    return [task_spec(i) for i in range(1,s['n_regions']*s['n_draws']*len(config()['designs'])+1)]

def task_spec(task):
    s=config()['simulation']; designs=config()['designs']; nD=len(designs); per=s['n_draws']*nD
    if not 1<=task<=s['n_regions']*per: raise ValueError('Task out of range')
    region=(task-1)//per+1; local=(task-1)%per
    d=designs[local%nD]
    return {'task':task,**region_spec(region),'draw':local//nD+1,**d,
            'si_experiment':1 if d['design']!='unrestricted' else 2}

def association_seeds(t,h):
    """Independent per locus/L/h2/draw; shared across LD conditions and methods.

    Key on the heritability value, not its position, so reordering the grid
    does not change the association dataset.
    """
    if h not in config()['simulation']['h2']:raise ValueError('Unknown heritability')
    prefix=f"region/{t['region']}/design/{t['design']}/L/{t['L_true']}/h2/{format(h,'.10g')}/draw/{t['draw']}"
    return seed(prefix+'/architecture'), seed(prefix+'/noise')

def region_dir(region):
    # A live locus job redirects all LD access to node-local scratch.
    scratch=os.environ.get('RCC_REGION_SCRATCH')
    if scratch:
        if os.environ.get('RCC_REGION_ID')!=str(region):raise RuntimeError('Scratch locus identity mismatch')
        return pathlib.Path(scratch)
    return region_summary_dir(region)

def region_summary_dir(region):return work()/'regions'/f'region_{region:03d}' 
def task_dir(task):
    scratch=os.environ.get('RCC_TASK_SCRATCH')
    if not scratch:raise RuntimeError('Fit directories exist only inside an active node-local scratch task')
    if os.environ.get('RCC_ARCHIVE_TASK')!=str(task):raise RuntimeError('Scratch task identity mismatch')
    return pathlib.Path(scratch)

def hlabel(h):return 'h2_'+format(h,'.10g').replace('.','p')
def panels(task=None):
    if task is not None and task['design']!='unrestricted': return ['in_sample']
    c=config();s=c['simulation']
    return ['in_sample']+([f'ref_{x}' for x in s['reference_sizes']] if c['experiment']=='reference_size' else [f'B_{x}' for x in s['divergence_times']])

def panel_time(panel):
    return -1 if panel=='in_sample' else 0 if panel=='matched' else int(panel.split('_')[1])

def methods_for(panel):
    return config()['methods']

def attempts_per_task(task):
    return len(config()['simulation']['h2'])*sum(len(methods_for(p)) for p in panels(task))
