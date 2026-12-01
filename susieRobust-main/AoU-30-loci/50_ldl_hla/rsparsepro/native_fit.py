"""One saved APOE draw, native RSparsePro fitting, resumable small outputs."""
import os
for key in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ[key] = '2'
import hashlib
import importlib.util
import json
import logging
from pathlib import Path
import subprocess
import sys
import time
import numpy as np
import pandas as pd
import scipy

HERE = Path(__file__).resolve().parent

def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()

def atomic_json(path, obj):
    path = Path(path)
    tmp = path.with_name(path.name + '.partial')
    tmp.write_text(json.dumps(obj, indent=2, allow_nan=False) + '\n')
    tmp.replace(path)

def upstream_module():
    path = HERE / 'vendor' / 'rsparsepro_ld.py'
    if sha(path) != '6480474383858f1033f788cac2e82adf288d4261456bf14df1fd5e30389e5ea8':
        raise ValueError('Pinned RSparsePro source checksum differs')
    spec = importlib.util.spec_from_file_location('native_rsparsepro', path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module

def fit_native(z, R, parameters):
    """Instrument, but do not change, native adaptive training and linear algebra."""
    upstream = upstream_module()
    original = upstream.RSparsePro
    trace, final = [], []
    class Counter(logging.Handler):
        def __init__(self):
            super().__init__(); self.count = 0
        def emit(self, record):
            if record.getMessage().startswith('Iteration-->'):
                self.count += 1
    counter = Counter()
    logger = logging.getLogger()
    old_level = logger.level
    logger.setLevel(logging.INFO)
    logger.addHandler(counter)
    class Tracked(original):
        def __init__(self, P, K, R, vare):
            print(f'RSparsePro attempt {len(trace)+1}: K={K}, variance={vare:.6g}', flush=True)
            super().__init__(P, K, R, vare)
        def train(self, bhat, R, maxite, eps, ubound):
            start, ticks = time.monotonic(), counter.count
            converged = super().train(bhat, R, maxite, eps, ubound)
            trace.append(dict(K=int(self.k), vare=float(self.vare),
                              converged=bool(converged), iterations=counter.count-ticks,
                              seconds=time.monotonic()-start))
            final[:] = [self]
            print(f'  converged={converged}; iterations={counter.count-ticks}', flush=True)
            return converged
        def get_effect(self, cthres):
            result = super().get_effect(cthres)
            trace[-1]['n_cs_native'] = len(result[0])
            return result
    upstream.RSparsePro = Tracked
    try:
        eff, eff_gamma, eff_mu, pip, ztilde = upstream.adaptive_train(z, R, **parameters)
    finally:
        upstream.RSparsePro = original
        logger.removeHandler(counter)
        logger.setLevel(old_level)
    model = final[0]
    if not np.isfinite(model.gamma).all() or not np.isfinite(pip).all():
        raise ValueError('Nonfinite native posterior')
    return dict(eff=eff, pip=pip, ztilde=ztilde, gamma=model.gamma,
                beta_mu=model.beta_mu, ztilde_unrounded=model.tilde_b,
                pip_unrounded=np.max(model.gamma, axis=1), trace=trace,
                converged=trace[-1]['converged'],
                single_effect_fallback=parameters['K'] > 1 and model.k == 1,
                final_vare=float(model.vare))

