"""Read-only access to the completed v9 experiment; never refit its methods."""
import argparse
import os
from functools import lru_cache
from pathlib import Path
from common import BASE, config, read, sha, task_spec, task_map, environment, atomic_json
from storage import TaskArchive


def source_bundle():
    location = BASE / 'source_location.json'
    value = os.environ.get('RCC_SOURCE_BUNDLE')
    if not value and location.exists():
        value = read(location)['bundle']
    return Path(value or BASE / config()['source_default_bundle']).resolve()


def source_root():
    c = config()
    return source_bundle() / 'results' / (c['source_run_id'] + '_' + c['experiment'])


@lru_cache(maxsize=4)
def _validate(experiment, bundle, check_environment):
    c = config()
    assert c['experiment'] == experiment
    parent = Path(bundle)
    root = source_root()
    original = read(BASE / 'provenance' / f'v9_{experiment}_specification.json')
    saved = read(root / 'specification.json')
    if saved != original:
        raise RuntimeError('Source specification differs from the completed v9 run downloaded for this add-on')
    actual = read(parent / 'config.json')
    actual = {k: v for k, v in actual.items() if k != 'execution'}
    actual['experiment'] = experiment
    actual['run_id'] += '_' + experiment
    if actual != saved['configuration']:
        raise RuntimeError('Source configuration was modified after the v9 run')
    for key in ['seed', 'simulation', 'fitting', 'experiments']:
        if c[key] != saved['configuration'][key]:
            raise RuntimeError('Add-on changed the original simulation/RSS contract: ' + key)
    # Verify installed source code, pinned packages, and saved environment metadata.
    for name, digest in saved['files'].items():
        path = parent / name
        if not path.is_file() or sha(path) != digest:
            raise RuntimeError('Source code/environment checksum mismatch: ' + name)
    for name in ['generate.py', 'reference_demography.py', 'divergence_demography.py', 'snp_filtering.py', 'requirements.txt']:
        if sha(BASE / name) != saved['files'][name]:
            raise RuntimeError('LD generator changed: ' + name)
    if sha(BASE / 'v9_fit.R') != saved['files']['fit.R']:
        raise RuntimeError('Archived v9 RSS implementation changed')
    if check_environment and read(parent / '.environment/python.json') != environment():
        raise RuntimeError('Activate the ORIGINAL v9 Python environment; do not upgrade its dependencies')
    return {'bundle': str(parent), 'results': str(root),
            'specification_sha256': sha(root / 'specification.json'),
            'simulation_identity_verified': True}


def validate_source(check_environment=True):
    return _validate(config()['experiment'], str(source_bundle()), check_environment)


class SourceArchive(TaskArchive):
    """Only inherited reading/verification and scratch restoration are exposed."""
    def __init__(self, task):
        self.task = int(task)
        self.identity = task_spec(self.task)
        self.root = source_root() / 'archives'
        self.stem = self.root / f'task_{self.task:04d}'
        self.pack = self.stem.with_suffix('.pack')
        self.index_path = self.stem.with_suffix('.json')
        self.lock_path = self.stem.with_suffix('.lock')
        self.binding = sha(source_root() / 'specification.json')
        if not self.index_path.exists():
            raise RuntimeError('Missing ORIGINAL task archive: ' + str(self.index_path))
        self.refresh()
        if not self.index.get('complete') or not self.has('truth'):
            raise RuntimeError('Original task is incomplete: ' + str(task))

    def writer(self):
        raise RuntimeError('Source archives are read-only')

    def put(self, *args, **kwargs):
        raise RuntimeError('Source archives are read-only')


def preflight():
    result = {}
    for exp in config()['experiments']:
        os.environ['RCC_EXPERIMENT'] = exp
        identity = validate_source()
        tasks = task_map()
        for t in tasks:
            SourceArchive(t['task'])  # Index-only; no posterior scanning.
        for region in range(1, config()['simulation']['n_regions'] + 1):
            folder = source_root() / 'regions' / f'region_{region:03d}'
            for name in ['ld_fingerprint.json', 'panel_indices.json', 'variants.tsv']:
                if not (folder / name).is_file():
                    raise RuntimeError('Missing original LD reproducibility record: ' + str(folder / name))
        result[exp] = {**identity, 'complete_original_task_archives': len(tasks)}
    return result


if __name__ == '__main__':
    import json
    parser = argparse.ArgumentParser()
    parser.add_argument('--parent', type=Path)
    parser.add_argument('--locate-only', action='store_true')
    args = parser.parse_args()
    if args.parent:
        p = args.parent.resolve()
        if not (p / 'config.json').exists():
            raise SystemExit('Not a v9 bundle: ' + str(p))
        existing = BASE / 'source_location.json'
        if existing.exists() and read(existing)['bundle'] != str(p) and (BASE / 'results').exists():
            raise SystemExit('Do not change the source location after starting this add-on')
        atomic_json(existing, {'bundle': str(p)})
    if args.locate_only:
        print(source_bundle())
    else:
        print(json.dumps(preflight(), indent=2))
