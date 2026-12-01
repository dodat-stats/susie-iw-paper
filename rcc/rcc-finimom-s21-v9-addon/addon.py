"""Read the frozen CARMA experiment; write only independent FiniMOM outputs."""
import hashlib, json, os, sys, zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent
OUTPUT = Path(os.environ.get('FINIMOM_RESULTS', ROOT/'results')).resolve()
SETTINGS = json.loads((ROOT/'config.json').read_text())

def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for b in iter(lambda: f.read(1024*1024), b''): h.update(b)
    return h.hexdigest()

def read(path): return json.loads(Path(path).read_text())

def write(path, obj):
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name+f'.{os.getpid()}.partial')
    tmp.write_text(json.dumps(obj, indent=2, allow_nan=False)+'\n')
    os.replace(tmp, path)

def connect(base):
    base = Path(base).resolve()
    if not (base/'common.py').is_file(): raise RuntimeError('Original CARMA bundle is missing')
    os.environ['RCC_EXPERIMENT'] = 'reference_size'
    sys.path.insert(0, str(base))
    import common
    if common.BASE != base: raise RuntimeError('Wrong original module imported')
    if common.config()['run_id'] != SETTINGS['base_run_id']: raise RuntimeError('Wrong base experiment')
    # Never create a replacement original experiment or replace its frozen manifest.
    if not (common.work()/'specification.json').is_file(): raise RuntimeError('Original results/specification missing')
    common.freeze()
    return common

def freeze(common):
    names = ['addon.py','run_locus.py','worker.R','fit_finimom.R','config.json',
             'summarize.py','setup.R','verify.py','job.sh','activate.sh','submit.py']
    names += [str(p.relative_to(ROOT)) for p in sorted((ROOT/'packages').glob('*'))]
    env = ROOT/'.environment/r.json'
    if not env.exists(): raise RuntimeError('Run add-on setup first')
    spec = dict(base_specification_sha256=digest(common.work()/'specification.json'),
                files={n:digest(ROOT/n) for n in names}, r_environment=read(env))
    OUTPUT.mkdir(parents=True, exist_ok=True)
    with common.lock(OUTPUT/'spec.lock', wait=True):
        p = OUTPUT/'specification.json'
        if p.exists() and read(p) != spec: raise RuntimeError('Add-on changed; use a new FINIMOM_RESULTS directory')
        if not p.exists(): write(p, spec)
    return digest(OUTPUT/'specification.json')

def result_path(task, panel): return OUTPUT/'fits'/f'task_{task:04d}_{panel}.zip'

def read_result(path, binding=None):
    path = Path(path)
    checksum = path.with_suffix('.sha256')
    if not checksum.exists() or digest(path) != checksum.read_text().strip():
        raise RuntimeError('Fit checksum mismatch: '+str(path))
    with zipfile.ZipFile(path) as z:
        evaluation = json.loads(z.read('evaluation.json'))
        if binding is not None and evaluation['binding'] != binding: raise RuntimeError('Fit belongs to another specification')
    return evaluation

def save_result(folder, task, panel):
    target = result_path(task, panel); target.parent.mkdir(parents=True, exist_ok=True)
    temp = target.with_suffix('.zip.partial')
    with zipfile.ZipFile(temp, 'w', zipfile.ZIP_DEFLATED, compresslevel=3) as z:
        for p in sorted(Path(folder).iterdir()):
            if p.is_file(): z.write(p, p.name)
    # Checkpoint is complete only when both the ZIP and digest exist.
    sha = digest(temp); os.replace(temp, target)
    cp = target.with_suffix('.sha256'); part = cp.with_suffix('.sha256.partial')
    part.write_text(sha+'\n'); os.replace(part, cp)

def completed(task, panel, binding):
    p = result_path(task, panel)
    if not p.exists() or not p.with_suffix('.sha256').exists(): return False
    e = read_result(p, binding)
    if e['row']['task'] != task or e['row']['panel'] != panel: raise RuntimeError('Fit identity mismatch')
    return True

def score(summary, sets, pip, R, panel_truth, full_truth):
    """Study-indexed scoring with the full original causal denominator."""
    import numpy as np
    truth = set(full_truth.loc[full_truth.causal == 1, 'variant_index'].astype(int))
    indices = panel_truth.study_variant_index.to_numpy(dtype=int)
    if len(truth) != summary['L_true']: raise ValueError('Wrong full causal denominator')
    if len(pip) != len(indices) or not np.isfinite(pip).all() or np.any((pip<0)|(pip>1)):
        raise ValueError('Invalid PIPs')
    details = []
    for cs in sets:
        if not cs or len(set(cs)) != len(cs) or any(type(i) is not int or not 0 <= i < len(indices) for i in cs):
            raise ValueError('Invalid native credible set')
        ids = indices[cs].tolist()
        purity = float(np.abs(R[np.ix_(cs, cs)]).min())
        details.append(dict(variant_indices=ids, panel_indices=cs, purity=purity,
                            causal_indices=sorted(set(ids)&truth), retained_purity05=purity>=.5))
    row = dict(summary, scored=True, n_causal_total=len(truth), n_causal_available=len(truth&set(indices)),
               n_causal_missing=len(truth-set(indices)), n_cs_native=len(sets))
    for prefix, chosen in [('',details), ('purity05_', [d for d in details if d['retained_purity05']])]:
        hits = set().union(*(set(d['causal_indices']) for d in chosen))
        row.update({prefix+'n_cs':len(chosen), prefix+'covered_cs':sum(bool(d['causal_indices']) for d in chosen),
                    prefix+'covered_causal':len(hits)})
    return row, details
