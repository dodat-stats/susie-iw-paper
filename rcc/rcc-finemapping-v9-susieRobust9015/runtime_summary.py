"""Summarize saved v9 method timings and iterations from JSON indexes only.

No archives, LD, locks, or scientific configuration are modified. Tables are
written to a separate runtime_preview directory, using a fixed set of filenames.
"""
import argparse
from datetime import datetime, timezone
import json
import math
import os
from pathlib import Path

import pandas as pd


def collect(bundle, results_root, experiment, cfg):
    root = results_root / (cfg['run_id'] + '_' + experiment)
    s = cfg['simulation']
    n_tasks = s['n_regions'] * s['n_draws'] * len(s['L_true'])
    rows = []
    n_indexes = 0
    for task in range(1, n_tasks + 1):
        path = root / 'archives' / f'task_{task:04d}.json'
        if not path.exists():
            continue
        index = json.loads(path.read_text())  # Writers atomically replace indexes.
        if index.get('schema') != 'append_pack_v1':
            raise ValueError(f'Unexpected index schema: {path}')
        identity = index['identity']
        if identity['task'] != task or identity['experiment'] != experiment:
            raise ValueError(f'Unexpected task identity: {path}')
        n_indexes += 1
        for key, record in index['records'].items():
            if key.startswith('fits/'):
                rows.append({**identity, **record['metadata'], 'task': task})
    n_panels = 1 + len(s['reference_sizes'] if experiment == 'reference_size'
                       else s['divergence_times'])
    expected = n_tasks * len(s['h2']) * n_panels * len(cfg['methods'])
    return root, pd.DataFrame(rows), n_indexes, expected


def summarize(frame, groups):
    rows = []
    for keys, g in frame.groupby(groups, dropna=False, sort=True):
        if not isinstance(keys, tuple):
            keys = (keys,)
        seconds = pd.to_numeric(g.elapsed_seconds, errors='coerce')
        seconds = seconds.where(seconds.map(lambda x: math.isfinite(x) and x >= 0))
        valid = seconds.dropna()
        selected = iteration_counts(g, 'niter')
        total = iteration_counts(g, 'total_iw_iterations').where(
            g.method.isin(['IW', 'IW100']), selected)
        total = total.where(~g.method.eq('RSparsePro'), iteration_counts(g, 'total_rsparsepro_iterations'))
        iterations = total.dropna()
        selected_valid = selected.dropna()
        n_conv = int(g.status.eq('converged').sum())
        n_nonconv = int(g.status.eq('nonconverged').sum())
        rows.append({
            **dict(zip(groups, keys)),
            'n_saved': len(g), 'n_loci': g.region.nunique(), 'n_timed': len(valid),
            'n_converged': n_conv, 'n_nonconverged': n_nonconv,
            'nonconverged_pct': 100 * n_nonconv / (n_conv + n_nonconv)
            if n_conv + n_nonconv else float('nan'),
            'n_errors': int(g.status.eq('error').sum()),
            'nonconverged_time_fraction': seconds[g.status.eq('nonconverged')].sum()/valid.sum() if valid.sum()>0 else float('nan'),
            'mean_seconds': valid.mean(), 'median_seconds': valid.median(),
            'q25_seconds': valid.quantile(.25), 'q75_seconds': valid.quantile(.75),
            'p90_seconds': valid.quantile(.9), 'max_seconds': valid.max(),
            'total_fitting_hours': valid.sum() / 3600 if len(valid) else float('nan'),
            'n_iteration_counts': len(iterations),
            'n_missing_iteration_counts': len(g) - len(iterations),
            'total_iterations': iterations.sum(min_count=1),
            'mean_iterations': iterations.mean(), 'median_iterations': iterations.median(),
            'q25_iterations': iterations.quantile(.25), 'q75_iterations': iterations.quantile(.75),
            'p90_iterations': iterations.quantile(.9), 'max_iterations': iterations.max(),
            'n_selected_iteration_counts': len(selected_valid),
            'median_selected_iterations': selected_valid.median(),
            'max_selected_iterations': selected_valid.max(),
        })
    return pd.DataFrame(rows)


def iteration_counts(frame, column):
    values = pd.to_numeric(frame.get(column, pd.Series(index=frame.index, dtype=float)),
                           errors='coerce')
    return values.where(values.map(lambda x: math.isfinite(x) and x >= 0 and x == int(x)))


def matched(frame, methods):
    keys = ['task', 'h2', 'panel']
    if frame.duplicated(keys + ['method']).any():
        raise ValueError('Duplicate saved method identities')
    expected = set(methods)
    if not set(frame.method) <= expected:
        raise ValueError('Unexpected method in saved results')
    eligible = frame.groupby(keys).method.agg(lambda x: set(x) == expected)
    eligible = eligible[eligible].reset_index()[keys]
    return frame.merge(eligible, on=keys, how='inner', validate='many_to_one')


def atomic_csv(frame, path):
    temporary = path.with_name(path.name + f'.{os.getpid()}.partial')
    frame.to_csv(temporary, index=False)
    os.replace(temporary, path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bundle', type=Path, default=Path(__file__).resolve().parent)
    parser.add_argument('--experiment', choices=['reference_size', 'divergence', 'both'],
                        default='both')
    parser.add_argument('--results-root', type=Path)
    args = parser.parse_args()
    bundle = args.bundle.resolve()
    cfg = json.loads((bundle / 'config.json').read_text())
    results_root = args.results_root or Path(os.environ.get('RCC_RESULTS_ROOT',
                                                           str(bundle / 'results')))
    experiments = ['reference_size', 'divergence'] if args.experiment == 'both' else [args.experiment]
    for experiment in experiments:
        started = datetime.now(timezone.utc).isoformat()
        root, df, n_indexes, expected = collect(bundle, results_root, experiment, cfg)
        print(f'\n{experiment}: {len(df):,}/{expected:,} saved method attempts; '
              f'{n_indexes} JSON indexes read.', flush=True)
        if df.empty:
            print('No saved fits yet.'); continue
        out = root / 'runtime_preview'
        out.mkdir(parents=True, exist_ok=True)
        cohorts = {'all_saved': df, 'all_methods_saved': matched(df, cfg['methods'])}
        for filename, groups in [
            ('runtime_by_method.csv', ['method']),
            ('runtime_by_length.csv', ['length_mb', 'method']),
            ('runtime_by_mismatch.csv', ['panel', 'method']),
            ('runtime_by_setting.csv', ['length_mb', 'h2', 'L_true', 'panel', 'method']),
            ('runtime_by_region.csv', ['region', 'length_mb', 'method']),
        ]:
            tables = [summarize(frame, groups).assign(cohort=cohort)
                      for cohort, frame in cohorts.items() if not frame.empty]
            table = pd.concat(tables, ignore_index=True)
            atomic_csv(table, out / filename)
            if filename == 'runtime_by_method.csv':
                columns = ['method', 'n_saved', 'n_nonconverged', 'n_errors',
                           'mean_seconds', 'median_seconds', 'q25_seconds',
                           'q75_seconds', 'p90_seconds', 'max_seconds', 'total_fitting_hours']
                for cohort in cohorts:
                    print(f'\n{cohort} (seconds per saved method attempt):', flush=True)
                    print(table.loc[table.cohort.eq(cohort), columns].to_string(
                        index=False, float_format=lambda x: f'{x:.2f}'))
                    iteration_columns = [
                        'method', 'n_iteration_counts', 'n_missing_iteration_counts',
                        'total_iterations', 'mean_iterations', 'median_iterations',
                        'q25_iterations', 'q75_iterations', 'p90_iterations', 'max_iterations',
                        'median_selected_iterations',
                    ]
                    print(f'\n{cohort} (recorded outer iterations):', flush=True)
                    print(table.loc[table.cohort.eq(cohort), iteration_columns].to_string(
                        index=False, na_rep='NA', float_format=lambda x: f'{x:.2f}'))
        notes = {
            'experiment': experiment, 'read_started_utc': started,
            'read_finished_utc': datetime.now(timezone.utc).isoformat(),
            'expected_attempts': expected, 'saved_attempts': len(df),
            'json_indexes_read': n_indexes,
            'matched_datasets': len(cohorts['all_methods_saved']) // len(cfg['methods']),
            'notes': [
                'Only committed method records are included; active/uncheckpointed or timed-out partial fits are absent.',
                'Each index is an atomic snapshot; the collection is not a single instant across all tasks.',
                'all_methods_saved compares the same task/h2/panel with every configured method saved, including errors and nonconvergence.',
                'Both cohorts can underrepresent slow unfinished datasets during an active run.',
                'Times are saved method-level elapsed times, not total Slurm walltime. Totals sum across jobs.',
                'IW time includes all starts, shared eigendecomposition and fallback. R timings exclude input loading, process startup and checkpoint writing.',
                'All method timers cover model fitting and native CS construction, excluding input loading/output writing. RSparsePro includes every native tuning attempt.',
                'LD simulation, archive writing, and work lost in interrupted fits are not included in these totals.',
                'total_iterations sums recorded outer iterations across saved fits. For IW/IW100 each fit contributes total_iw_iterations (sum across all starts); RSS contributes niter.',
                'IW counts include nonconverged starts with recorded counts, but exclude inner parameter-optimizer steps, SER fallback iterations, and failed starts with no saved count.',
                'median_selected_iterations refers to the chosen IW core before SER fallback, or to the RSS fit itself.',
                'RSparsePro total_iterations sums all native training attempts, including fallback; selected counts describe the final attempt. Iterations are counted without changing its update equations.',
                'n_iteration_counts gives the denominator for iteration summaries; n_missing_iteration_counts includes errors or missing diagnostics. Iteration cost differs across methods.',
            ],
        }
        path = out / 'snapshot.json'
        temporary = path.with_name(path.name + f'.{os.getpid()}.partial')
        temporary.write_text(json.dumps(notes, indent=2) + '\n')
        os.replace(temporary, path)
        print('Saved five CSV summaries and snapshot.json in:', out, flush=True)
    print('\nIW = multiple-start SuSiE-IW; IW100 = single start at eta0=100.')
    print('IW iteration counts sum all starts, excluding SER fallback and inner optimizer steps; selected counts describe the chosen core.')
    print('RSS counts use niter; RSparsePro totals include every native training attempt.')
    print('Provisional: unfinished fits are absent. No .pack archives or LD were opened.')


if __name__ == '__main__':
    main()
