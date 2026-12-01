#!/usr/bin/env python3
"""Build four self-contained, code-only upload bundles."""
import hashlib,json,os,shutil,zipfile
from pathlib import Path
HERE=Path(__file__).resolve().parent
BASE=HERE.parent
BUCKET=os.environ['WORKSPACE_BUCKET'].rstrip('/')
MANY='ldl_sort1_16gb_v1_batch18_v1_insample18_tol1e4_v1_refrep10_tol1e4_v1'
SOURCES={
    'many':dict(run_id=MANY,sha256='a8b60ef535644bbd0ea4b3b44bcca0aab538d5bf699ce9876fd0c1fa8c7aacfc'),
    'sort1':dict(run_id='ldl_sort1_16gb_v1_last2_insample_tol1e4_v1_last2_refrep10_tol1e4_v1'),
    'apoe':dict(run_id='ldl_sort1_16gb_v1_batch18_v1_insample3_v1_refrep30_tol1e4_v2'),
    'apob':dict(run_id='ldl_sort1_16gb_v1_batch18_v1_insample18_tol1e4_v1_case_studies30_tol1e4_v1'),
    'hla':dict(run_id='ldl_sort1_16gb_v1_hla64_insample_tol1e4_v1_hla64_refrep10_tol1e4_v1')}
LOCI=['APOE_LDL', 'PCSK9_LDL', 'LDLR_SMARCA4_LDL', 'APOB_LDL', 'ABCG8_LDL', 'HMGCR_LDL', 'TIMD4_LDL', 'MIR148A_LDL', 'TRIB1_LDL', 'CETP_LDL', 'ABO_LDL', 'FADS1_FADS2_LDL', 'SH2B3_LDL', 'MARC1_LDL', 'PCSK2_LDL', 'UBXN2B_LDL', 'CHR9P21_LDL', 'LPA_LDL', 'SORT1_LDL']
DESIGNS=[('ldl19_sim_matched',LOCI,10,{l:('sort1' if l=='SORT1_LDL' else 'many') for l in LOCI}),
 ('ldl_apoe30_sim_matched',['APOE_LDL'],30,{'APOE_LDL':'apoe'}),
 ('ldl_apob30_sim_matched',['APOB_LDL'],30,{'APOB_LDL':'apob'}),
 ('ldl_hla_sim_matched',['HLA_LDL'],10,{'HLA_LDL':'hla'})]

def notebook(locus):
    cells=[dict(cell_type='markdown',metadata={},source=['# Simulation-matched LDL fits\n','Preview any saved replication; no fitting occurs in this notebook. Missing PIPs remain NA.']),
      dict(cell_type='code',metadata={},execution_count=None,outputs=[],source=[
        'source("plot_results.R")\n',
        '# In the bundle use root="reports"; after extracting the plot ZIP use root=".".\n',
        'root <- if (dir.exists("reports/plot_data")) "reports" else "."\n',
        f'locus <- "{locus}"\n','replication <- 1L\n','d <- read_locus(root, locus)\n',
        'options(repr.plot.width=18, repr.plot.height=11, repr.plot.res=130)\n','plot_locus(d, replication)']),
      dict(cell_type='code',metadata={},execution_count=None,outputs=[],source=[
        '# Optional: save only when satisfied with the preview.\n',
        '# pdf(paste0(locus, "_rep", replication, ".pdf"), width=18, height=11)\n',
        '# plot_locus(d, replication)\n','# dev.off()']),
      dict(cell_type='code',metadata={},execution_count=None,outputs=[],source=[
        '# All PIP vectors are aligned to the full locus; NA means unavailable in that fit.\n',
        'P <- d$pips[, grep("_n5000_RSS$", names(d$pips)), drop=FALSE]\n',
        'keep <- rowSums(is.finite(as.matrix(P))) == ncol(P)\n',
        'per_snp_variance <- apply(P[keep,,drop=FALSE], 1, var)\n',
        'head(per_snp_variance)'])]
    return dict(cells=cells,metadata=dict(kernelspec=dict(display_name='R',language='R',name='ir'),language_info=dict(name='R')),nbformat=4,nbformat_minor=5)

def readme(name,loci,B):
    hla=name=='ldl_hla_sim_matched';count=len(loci)*(1+3*B)*3
    return f'''# {name}: RSS, IW and RSparsePro with v9 simulation fitting settings

## Launch once inside the same protected AoU workspace

Machine: **{'n2-standard-16 (64 GB RAM)' if hla else 'n2-standard-4 (16 GB RAM)'}**, 500 GB disk. Memory is required on the master/notebook VM;
worker-node memory is not pooled for these Python/R fits. Hail/Spark apps work,
but this bundle starts no Hail session and launches no Spark job.

```bash
cd ~/workspace
unzip {name}.zip
cd {name}
bash start.sh
```

The saved source configurations are recovered from the existing protected bucket.
No old local directories or config.json need to be uploaded. Do not copy an old
config into this bundle. Setup reuses dependencies where possible and installs
the pinned simulation packages into a separate user library; the old library is
not modified. On a fresh app installation may take several minutes. It installs
cmake if missing, which addresses the earlier RcppParallel setup error.

For the **three regular-machine bundles together**, unzip all three into the same
directory and run only:

```bash
bash ldl19_sim_matched/start_regular_queue.sh
```

The queue runs 19 loci, then APOE, then APOB, sequentially. Never launch start.sh
as well while the queue runs. Each bundle refits its own baselines and reference
fits; overlapping first ten APOE/APOB fits are deliberately recomputed under the
same deterministic seeds, not imported from an older fitting regime.

## Scientific settings

- Loci: {', '.join(loci)}.
- {B} original replications at 5,000 > 1,500 > 500; {count} fits including fresh
  adjusted in-sample baselines for every method.
- Same frozen phenotype, covariates, associations, variant IDs, mean imputation,
  raw reference LD and participant lists as the earlier experiment.
- Original draws: PCG64 SeedSequence([20261106, b]); no redraws. Saved lists,
  SNP masks and reconstructed reference-LD SHA256 values must match originals.
- Shared score convention: **z = sqrt(N) * v**, N=121469, for RSparsePro;
  RSS/IW receive the corresponding original sufficient statistics/correlations.
  No beta/SE inputs, no normal-quantile conversion, no reference-N rescaling.
- RSS: susieR 0.16.6; max_iter=100; absolute ELBO tol=1e-4; residual variance=1;
  XtX=N*R, Xty=N*v, yty=N, n=N; standardize=FALSE; no added ridge;
  prior variance estimated using optim, initial scaled prior variance=.2.
- IW: susieRobust 0.0.0.9015, commit 70136c0; max_iter=200 per initialization;
  tol=1e-4; eta0 starts [100,1000,5000,10000]; eta0 bounds [1,1e8];
  lambda bounds [1e-5,.2]; three optimizer starts; SER fallback enabled;
  partition_ser=FALSE. The actual fit_model function is copied unchanged from v9.
- Lmax=10; 95% SuSiE CSs; minimum absolute correlation=.5 against supplied LD.
- RSparsePro upstream commit 5990896; native v9 defaults and native CS rules;
  no extra SuSiE purity filter. Native rounded and unrounded PIPs are saved.
- Valid **nonconverged** fits remain in reports, as in simulation, with explicit
  flags. The iteration budget is NOT silently enlarged. `complete` means all
  planned fits produced valid outputs; `all_converged` is a separate field.
- This matches **fitting settings**, not simulation sample sizes/phenotypes:
  real-data N, panel sizes, observed traits and overlap remain as before.

## Saved information and restart

One preparation process, then one model process at a time. The controller does
not retain the dense matrix in memory. Reference LD is recreated only when a
fit is missing, then removed. Saved adjusted in-sample LD remains unchanged.

Each completed fit is checksummed and checkpointed to a **new protected run**.
Sources and previous fits are read-only. Resume with the same start command;
valid nonconverged outputs are not repeatedly refitted. Error/missing outputs
are retried. If source identities, hashes, package versions or settings differ,
the bundle stops rather than silently mixing experiments.

```bash
python3 pipeline.py status
tail -n 40 batch.log
tail -f batch.log
# When using the three-bundle queue, its overview is one directory above:
tail -f ../ldl_matched_queue.log
# Graceful stop at the next fit boundary (app must remain running until then):
python3 pipeline.py stop
```

Closing the terminal is safe; stopping the app interrupts computation. Keep the
app running and do not run another analysis. The launcher reports a heartbeat
every minute and writes detailed logs under logs/. Credentials/network or a
global environment failure can still require inspection; no overnight run can
guarantee completion despite external failures.

## Reports and figures

- reports/fit_summary.tsv: CS counts, convergence, iterations, eta0, lambda,
  RP mismatch variance/fallback, timings and warning indicators.
- reports/silver_metrics.tsv: numerators/denominators and per-fit coverage/power
  against the **new in-sample RSS posterior**. Loci with no retained baseline
  effects have undefined silver metrics and remain in descriptive summaries.
- reports/stability.tsv: summed/mean per-SNP sample variance (denominator B-1),
  RMSE to each method's own baseline and to in-sample RSS, on a common SNP set.
  Includes valid nonconverged fits, with their flags in fit_summary.tsv.
- Compact R fitted objects (including alpha/moments/traces), full-precision PIPs,
  CS membership and RP posterior arrays remain under results/ inside AoU.
- inspect_results.ipynb previews 3 methods x 4 LD conditions. Choose replication;
  its final plotting cell can save a PDF. plot_data stores aligned PIP vectors
  with NA for excluded variants, CS membership, association scores and the full
  alpha rows for retained in-sample RSS effects (not truncated to their CSs).

At completion (or manually using `python3 reports.py --zip`), the bundle creates:

```text
{name}_summary.zip
{name}_plot_data.zip
```

Check sizes with `ls -lh *_summary.zip *_plot_data.zip` before downloading.
Exports contain aggregate statistical results only: no participant identifiers,
genotype matrices, LD matrices, original configurations, protected paths or logs.
Nothing is downloaded to your personal computer automatically. Cloud checkpoints
are available at the protected location written to run_root.txt.

Source science and archive checksums are listed in BUNDLE_MANIFEST.json and
packages/provenance.json. Local validation is described in VALIDATION.md.
'''

def main():
    out=HERE/'bundles';out.mkdir(exist_ok=True)
    for name,loci,B,roles in DESIGNS:
        dest=out/name
        if dest.exists():raise FileExistsError(f"Bundle already exists: {dest}")
        shutil.copytree(HERE/'template',dest,ignore=shutil.ignore_patterns('__pycache__','*.pyc','environment.json','install-logs','logs'))
        e=dict(bundle_name=name,run_id=name+'_v9_20261121_v1',bucket_uri=BUCKET,loci=loci,replications=B,
               maximum_variants=15000 if name=='ldl_hla_sim_matched' else 5000,
               sources={r:SOURCES[r] for r in sorted(set(roles.values()))},locus_sources=roles)
        (dest/'settings.json').write_text(json.dumps(e,indent=2)+'\n')
        (dest/'README.md').write_text(readme(name,loci,B))
        (dest/'inspect_results.ipynb').write_text(json.dumps(notebook(loci[0]),indent=2)+'\n')
        if (HERE/'VALIDATION.md').exists():shutil.copy2(HERE/'VALIDATION.md',dest/'VALIDATION.md')
        files={str(p.relative_to(dest)):hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(dest.rglob('*')) if p.is_file()}
        (dest/'BUNDLE_MANIFEST.json').write_text(json.dumps(files,indent=2)+'\n')
        archive=out/(name+'.zip')
        with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
            for p in sorted(dest.rglob('*')):
                if p.is_file():z.write(p,str(p.relative_to(out)))
        with zipfile.ZipFile(archive) as z:
            assert z.testzip() is None
        digest=hashlib.sha256(archive.read_bytes()).hexdigest()
        archive.with_suffix('.zip.sha256').write_text(digest+'  '+archive.name+'\n')
        print(archive,archive.stat().st_size)
if __name__=='__main__':main()
