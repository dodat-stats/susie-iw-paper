#!/usr/bin/env python3
"""Build the standalone LDLR thirty-draw refit, preserving the APOE fit workers."""
import hashlib
import json
import os
import shutil
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
PRIOR = HERE.parent / '54_ldl_simulation_matched'
NAME = 'ldl_ldlr30_sim_matched'

def main():
    bucket = os.environ['WORKSPACE_BUCKET'].rstrip('/')
    dest = HERE / 'bundle' / NAME
    if dest.exists():
        raise FileExistsError(f"Bundle directory already exists: {dest}")
    shutil.copytree(PRIOR / 'template', dest,
                    ignore=shutil.ignore_patterns('__pycache__', '*.pyc', 'environment.json', 'logs'))
    (dest / 'start_regular_queue.sh').unlink()
    for f in (HERE / 'overrides').iterdir():
        if f.is_file():
            shutil.copy2(f, dest / f.name)
    settings = dict(
        bundle_name=NAME, run_id=NAME + '_v9_20261201_v1',
        bucket_uri=bucket,
        loci=['LDLR_SMARCA4_LDL'], replications=30, maximum_variants=5000,
        sources={'case_studies': {'run_id':
            'ldl_sort1_16gb_v1_batch18_v1_insample18_tol1e4_v1_case_studies30_tol1e4_v1'}},
        locus_sources={'LDLR_SMARCA4_LDL': 'case_studies'})
    (dest / 'settings.json').write_text(json.dumps(settings, indent=2) + '\n')
    # Add the summary data to the plot ZIP so the notebook is self-contained.
    p = dest / 'reports.py'
    text = p.read_text()
    text = text.replace("[root/'fit_summary.tsv',root/'completion.json',q.HERE/'plot_results.R',q.HERE/'inspect_results.ipynb']",
        "[root/'fit_summary.tsv',root/'stability.tsv',root/'completion.json',q.HERE/'plot_results.R',q.HERE/'inspect_results.ipynb']")
    assert "root/'stability.tsv',root/'completion.json'" in text
    p.write_text(text)
    # Package checks before any expensive work; this also protects against a bad upload.
    critical = ['fit_one.R', 'fit_rp.py', 'simulation_fit.R', 'simulation_config.json',
                'native_fit.py', 'reference_core.py', 'source_data.py', 'pipeline.py',
                'ld_core.py', 'setup_R.R', 'environment.R']
    for name in critical:
        assert (dest / name).read_bytes() == (PRIOR / 'template' / name).read_bytes(), name
    (dest / 'APOE_MATCHING.json').write_text(json.dumps({
        'reference': '54_ldl_simulation_matched/template (completed APOE/APOB pipeline)',
        'unchanged_files': {n: hashlib.sha256((dest/n).read_bytes()).hexdigest() for n in critical},
        'replications': 30, 'expected_fits': 273,
        'changes': ['LDLR source/run selection', 'fresh-app Python setup and launcher status',
                    'notebook/plot helpers', 'include stability table in plot export']}, indent=2)+'\n')
    shutil.copy2(HERE / 'README.md', dest / 'README.md')
    files = {str(p.relative_to(dest)): hashlib.sha256(p.read_bytes()).hexdigest()
             for p in sorted(dest.rglob('*')) if p.is_file()}
    (dest / 'BUNDLE_MANIFEST.json').write_text(json.dumps(files, indent=2)+'\n')
    archive = HERE / (NAME + '.zip')
    with zipfile.ZipFile(archive, 'w', zipfile.ZIP_DEFLATED, compresslevel=6) as z:
        for p in sorted(dest.rglob('*')):
            if p.is_file():
                z.write(p, str(p.relative_to(dest.parent)))
    with zipfile.ZipFile(archive) as z:
        assert z.testzip() is None
    archive.with_suffix('.zip.sha256').write_text(hashlib.sha256(archive.read_bytes()).hexdigest()+'  '+archive.name+'\n')
    print(archive, archive.stat().st_size)

if __name__ == '__main__':
    main()
