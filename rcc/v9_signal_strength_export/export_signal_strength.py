#!/usr/bin/env python3
"""Read v9 archived association vectors and export max |z| without refitting.

Standard library only. Reads indexed truth records and small panel-index maps;
never scans fitted posteriors, extracts archives, loads LD, or changes a run.
Outputs one ZIP and its checksum. z = sqrt(N) * v is the simulated Gaussian
score, not a marginal Wald statistic.
"""
import argparse
import csv
import hashlib
import io
import json
import math
import os
from pathlib import Path
import time
import zipfile
from collections import defaultdict


def digest(data):
    return hashlib.sha256(data).hexdigest()


def read_json(path):
    return json.loads(path.read_text())


def require(ok, message):
    if not ok:
        raise ValueError(message)


def percentile(values, q):
    x = sorted(values)
    pos = (len(x) - 1) * q
    lo, hi = int(math.floor(pos)), int(math.ceil(pos))
    return x[lo] + (pos - lo) * (x[hi] - x[lo])


def checked_member(z, manifest, name):
    data = z.read(name)
    require(digest(data) == manifest['files'][name], 'Member checksum mismatch: ' + name)
    return data


def truth_record(archive_dir, task, binding):
    stem = archive_dir / ('task_%04d' % task)
    index = read_json(stem.with_suffix('.json'))
    require(index['schema'] == 'append_pack_v1', 'Unexpected archive format')
    require(index['binding'] == binding, 'Archive/specification mismatch')
    require(index['identity']['task'] == task, 'Task identity mismatch')
    require('truth' in index['records'], 'Missing archived truth for task %d' % task)
    record = index['records']['truth']
    offset, length = record['offset'], record['length']
    require(offset >= 0 and length > 0 and offset + length <= index['committed_bytes'],
            'Invalid truth record bounds')
    with stem.with_suffix('.pack').open('rb') as f:
        f.seek(offset)
        payload = f.read(length)
    require(len(payload) == length and digest(payload) == record['sha256'],
            'Truth record checksum mismatch: task %d' % task)
    return index['identity'], payload


def load_maps(root, region, panel_names):
    folder = root / 'regions' / ('region_%03d' % region)
    data = (folder / 'panel_indices.json').read_bytes()
    complete = read_json(folder / 'complete.json')
    require(digest(data) == complete['files']['panel_indices.json'], 'Panel-map checksum mismatch')
    maps = json.loads(data)
    require(set(maps) == set(panel_names), 'Unexpected LD panel names')
    for panel, indices in maps.items():
        require(indices and all(isinstance(i, int) and i >= 0 for i in indices),
                'Invalid SNP indices: ' + panel)
        require(len(indices) == len(set(indices)), 'Duplicated SNP index: ' + panel)
    return maps, digest(data)


def metrics(zvalues, ids, causal):
    top = max(ids, key=lambda j: abs(zvalues[j]))
    causal_values = [abs(zvalues[j]) for j in ids if j in causal]
    return dict(p=len(ids), max_abs_z=abs(zvalues[top]), top_variant_index=top,
                top_z=zvalues[top], top_is_causal=top in causal,
                n_causal_available=len(causal_values),
                max_abs_z_causal=max(causal_values) if causal_values else None,
                min_abs_z_causal=min(causal_values) if causal_values else None)


def csv_bytes(rows):
    require(bool(rows), 'No rows to export')
    out = io.StringIO(newline='')
    writer = csv.DictWriter(out, fieldnames=list(rows[0]))
    writer.writeheader()
    writer.writerows(rows)
    return out.getvalue().encode()


def summarize(rows):
    groups = defaultdict(list)
    for r in rows:
        for L in ['all', str(r['L_true'])]:
            groups[(r['experiment'], r['h2'], L)].append(r['max_abs_z'])
    output = []
    for (exp, h, L), values in sorted(groups.items()):
        output.append(dict(experiment=exp, h2=h, L_true=L, n_datasets=len(values),
            minimum=min(values), q25=percentile(values, .25), median=percentile(values, .5),
            q75=percentile(values, .75), q90=percentile(values, .9),
            q95=percentile(values, .95), maximum=max(values), mean=sum(values)/len(values)))
    return output


def export(bundle, output, results_root=None):
    bundle = bundle.resolve()
    config_bytes = (bundle / 'config.json').read_bytes()
    c = json.loads(config_bytes)
    require(c['design_version'] == 'v9', 'This exporter is for v9')
    cfg = c['simulation']
    n_tasks = cfg['n_regions'] * cfg['n_draws'] * len(cfg['L_true'])
    root_results = results_root.resolve() if results_root else bundle / 'results'
    dataset_rows, panel_rows, provenance = [], [], []
    bytes_read = 0
    started = time.monotonic()
    for exp in c['experiments']:
        root = root_results / (c['run_id'] + '_' + exp)
        spec_bytes = (root / 'specification.json').read_bytes()
        spec = json.loads(spec_bytes)
        require(spec['configuration']['simulation'] == cfg, 'Frozen simulation config differs')
        require(spec['configuration']['seed'] == c['seed'], 'Frozen seed differs')
        require(spec['configuration']['experiment'] == exp, 'Frozen experiment differs')
        binding = digest(spec_bytes)
        panel_names = ['in_sample'] + (
            ['ref_%s' % n for n in cfg['reference_sizes']] if exp == 'reference_size'
            else ['B_%s' % t for t in cfg['divergence_times']])
        maps_cache = {}
        print('%s: reading %d small truth records; no fitted-posterior extraction.' % (exp, n_tasks), flush=True)
        for task in range(1, n_tasks + 1):
            identity, payload = truth_record(root / 'archives', task, binding)
            bytes_read += len(payload)
            region = identity['region']
            require(identity['experiment'] == exp, 'Experiment mismatch in archive')
            nL = len(cfg['L_true'])
            require(region == (task-1)//(nL*cfg['n_draws'])+1 and
                    identity['draw'] == ((task-1)%(nL*cfg['n_draws']))//nL+1 and
                    identity['L_true'] == cfg['L_true'][(task-1)%nL], 'Archive task layout mismatch')
            if region not in maps_cache:
                maps_cache[region] = load_maps(root, region, panel_names)
            maps, maps_sha = maps_cache[region]
            with zipfile.ZipFile(io.BytesIO(payload)) as z:
                manifest = json.loads(z.read('complete.json'))
                metadata = json.loads(checked_member(z, manifest, 'metadata.json'))
                for key, value in identity.items():
                    require(metadata[key] == value, 'Truth identity mismatch: ' + key)
                require(metadata['N'] == cfg['n_gwas'], 'Sample-size mismatch')
                for h in cfg['h2']:
                    name = 'h2_' + format(h, '.10g').replace('.', 'p') + '.tsv'
                    data = checked_member(z, manifest, name)
                    table = list(csv.DictReader(io.StringIO(data.decode()), delimiter='\t'))
                    ids = [int(r['variant_index']) for r in table]
                    require(ids == list(range(len(table))) and len(ids) == metadata['p'],
                            'Study SNP indexing mismatch')
                    require(maps['in_sample'] == ids, 'In-sample map differs from study universe')
                    causal = {int(r['variant_index']) for r in table if int(r['causal']) == 1}
                    require(len(causal) == identity['L_true'], 'Causal count mismatch')
                    zvalues = [float(r['Z']) for r in table]
                    require(all(math.isfinite(x) for x in zvalues), 'Nonfinite association')
                    require(all(math.isclose(float(r['Z']), math.sqrt(metadata['N'])*float(r['v']),
                                             rel_tol=1e-12, abs_tol=1e-10) for r in table),
                            'Stored Z is inconsistent with sqrt(N)*v')
                    base = dict(identity, h2=h, N=metadata['N'])
                    full = dict(base, **metrics(zvalues, ids, causal))
                    full.update(top_RSID=table[full['top_variant_index']]['RSID'],
                                causal_z_json=json.dumps([zvalues[j] for j in sorted(causal)]),
                                truth_tsv_sha256=digest(data))
                    dataset_rows.append(full)
                    for panel in panel_names:
                        indices = maps[panel]
                        require(max(indices) < len(ids), 'Panel index outside study universe')
                        m = metrics(zvalues, indices, causal)
                        row = dict(base, panel=panel, **m)
                        row.update(study_max_abs_z=full['max_abs_z'],
                                   peak_changed_by_filtering=m['top_variant_index'] != full['top_variant_index'])
                        panel_rows.append(row)
            if task % 50 == 0 or task == n_tasks:
                print('%s: %d/%d task records; %.1f seconds elapsed.' %
                      (exp, task, n_tasks, time.monotonic()-started), flush=True)
        provenance.append(dict(experiment=exp, specification_sha256=binding,
            task_records=n_tasks, map_sha256={str(k):v[1] for k,v in maps_cache.items()}))
    expected = len(c['experiments']) * n_tasks * len(cfg['h2'])
    require(len(dataset_rows) == expected, 'Incomplete association export')
    summary = summarize(dataset_rows)
    audit = dict(run_id=c['run_id'], config_sha256=digest(config_bytes), experiments=provenance,
        n_association_datasets=len(dataset_rows), n_panel_rows=len(panel_rows),
        truth_record_bytes_read=bytes_read, elapsed_seconds=time.monotonic()-started,
        z_definition='sqrt(N)*v; Gaussian score, not marginal Wald z',
        study_max='Maximum across all study-eligible SNPs; each association counted once, not once per panel or method',
        panel_max='Maximum restricted to the SNPs supplied to each panel; filtering can change it',
        pairing='Full association vector is shared across LD panels and methods within a task/h2',
        summary='Empirical quantiles across association datasets; all L pooled and separate L strata',
        join_keys=['experiment','task','h2'], panel_join_keys=['experiment','task','h2','panel'])
    contents = {'dataset_max_z.csv':csv_bytes(dataset_rows), 'panel_max_z.csv':csv_bytes(panel_rows),
                'summary_max_z.csv':csv_bytes(summary),
                'audit.json':(json.dumps(audit,indent=2)+'\n').encode()}
    output = output.resolve()
    output.parent.mkdir(parents=True, exist_ok=True)
    temporary = output.with_name(output.name+'.partial')
    with zipfile.ZipFile(temporary, 'w', zipfile.ZIP_DEFLATED) as z:
        for name, data in contents.items():
            z.writestr(name, data)
    os.replace(str(temporary), str(output))
    Path(str(output)+'.sha256').write_text('%s  %s\n' % (digest(output.read_bytes()), output.name))
    print('\nStudy-wide max |z| (all L pooled):', flush=True)
    for r in summary:
        if r['L_true'] == 'all':
            print('%s h2=%g%%: median %.2f, IQR %.2f–%.2f; n=%d' %
                  (r['experiment'],100*r['h2'],r['median'],r['q25'],r['q75'],r['n_datasets']))
    print('Exported:', output, '(%d association datasets; %.2f MiB compressed)' %
          (len(dataset_rows), output.stat().st_size/2**20), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bundle', type=Path, required=True)
    parser.add_argument('--output', type=Path, default=Path('v9_signal_strength.zip'))
    parser.add_argument('--results-root', type=Path, help='Optional parent containing run_id_experiment directories')
    args = parser.parse_args()
    export(args.bundle, args.output, args.results_root)
