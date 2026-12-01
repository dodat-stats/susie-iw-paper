"""Audit v9 resampling, deterministic seeds and the actual task truth writer."""
import os, sys, tempfile, copy
from pathlib import Path
from unittest.mock import patch
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import numpy as np
import pandas as pd
import fit
from common import association_seeds, task_map, config, seed, atomic_json, commit, hlabel, read

p = 40
R = .85 ** abs(np.arange(p)[:, None] - np.arange(p))
ev, U = np.linalg.eigh(R)
all_seeds = []
for exp in ['reference_size', 'divergence']:
    os.environ['RCC_EXPERIMENT'] = exp
    tasks = task_map()
    hs = config()['simulation']['h2']
    pairs = [association_seeds(t, h) for t in tasks for h in hs]
    architectures, noises = zip(*pairs)
    assert len(set(architectures)) == len(set(noises)) == 1800
    assert not set(architectures) & set(noises)
    all_seeds.extend(architectures + noises)
    # Seeds depend on the h2 value, not the order in which its fits run.
    for t in tasks:
        forward = {h: association_seeds(t, h) for h in hs}
        reverse = {h: association_seeds(t, h) for h in reversed(hs)}
        assert forward == reverse
        for h, (a, n) in forward.items():
            prefix = f"region/{t['region']}/L/{t['L_true']}/h2/{format(h, '.10g')}/draw/{t['draw']}"
            assert (a, n) == (seed(prefix+'/architecture'), seed(prefix+'/noise'))
    for L in config()['simulation']['L_true']:
        directions, noise_vectors = [], []
        for t in [t for t in tasks if t['region'] == 1 and t['L_true'] == L]:
            for H in hs:
                arch, noise = association_seeds(t, H)
                x = fit.simulate_associations(R, ev, U, L, H, arch, noise)
                again = fit.simulate_associations(R, ev, U, L, H, arch, noise)
                for k in ['causal', 'direction', 'noise', 'beta', 'v']:
                    np.testing.assert_array_equal(x[k], again[k])
                q = np.einsum('i,ij,j->', x['beta'], R, x['beta'], optimize=False)
                assert np.isclose(q/(1+q), H) and len(x['causal']) == L
                np.testing.assert_allclose(x['Z'], np.sqrt(200000)*x['v'])
                np.testing.assert_allclose(x['v'], np.einsum('ij,j->i', R, x['beta'], optimize=False) + x['noise'])
                directions.append(x['direction'].tobytes())
                noise_vectors.append(x['noise'].tobytes())
        assert len(set(directions)) == len(set(noise_vectors)) == 15
        # Coincidentally overlapping causal SNPs are allowed, never rejected.
    # Exercise simulate_task, not just its helper: moving seeds outside the h2
    # loop or persisting the old paired-h2 metadata must fail this check.
    with tempfile.TemporaryDirectory(prefix='v9-truth-test-') as tmp:
        root = Path(tmp); region = root/'region'; region.mkdir()
        atomic_json(region/'metadata.json', {'p': p, 'N': 200000})
        R.astype('<f8').tofile(region/'in_sample.bin')
        np.savez(region/'spectrum.npz', values=ev, vectors=U)
        pd.DataFrame({'variant_id': [f'v{i}' for i in range(p)]}).to_csv(region/'variants.tsv', sep='\t', index=False)
        commit(region, ['metadata.json', 'in_sample.bin', 'spectrum.npz', 'variants.tsv'])
        with patch.object(fit, 'region_dir', return_value=region), patch.object(fit, 'task_dir', return_value=root/'task'):
            truth = fit.simulate_task(1)
            meta = read(truth/'metadata.json')
            assert meta['independent_across_h2'] is True
            assert meta['fixed_architecture_across_draws'] is False
            assert meta['paired_across_LD_and_methods'] is True
            for d in meta['draws']:
                h = d['h2']; arch, noise = association_seeds(tasks[0], h)
                assert (d['architecture_seed'], d['noise_seed']) == (arch, noise)
                expected = fit.simulate_associations(R, ev, U, tasks[0]['L_true'], h, arch, noise)
                tab = pd.read_csv(truth/(hlabel(h)+'.tsv'), sep='\t')
                np.testing.assert_allclose(tab.v, expected['v'], rtol=1e-12, atol=1e-15)
                with np.load(truth/(hlabel(h)+'_base.npz')) as base:
                    for k in ['causal', 'direction', 'noise', 'normal_effects']:
                        np.testing.assert_array_equal(base[k], expected[k])
            # Regeneration in a reversed h2 loop must produce identical files.
            reverse_config = copy.deepcopy(config()); reverse_config['simulation']['h2'].reverse()
            with patch.object(fit, 'task_dir', return_value=root/'reversed'), patch.object(fit, 'config', return_value=reverse_config):
                reversed_truth = fit.simulate_task(1)
            for h in hs:
                assert (truth/(hlabel(h)+'.tsv')).read_bytes() == (reversed_truth/(hlabel(h)+'.tsv')).read_bytes()
            assert fit.simulate_task(1) == truth  # completed truth is reused
assert len(all_seeds) == len(set(all_seeds)) == 7200
noise = np.array([fit.simulate_associations(R, ev, U, 3, .005, 123, 10000+i)['noise'][:3] for i in range(3000)])
np.testing.assert_allclose(np.cov(noise.T)*200000, R[:3, :3], atol=.08)
print('PASS: 1,800 independent h2-specific architectures/noise vectors per experiment; 7,200 distinct seeds; actual truth writer, h2-order invariance, deterministic reconstruction, exact H/(1-H), sqrt(N)*v, and empirical covariance R/N.')
