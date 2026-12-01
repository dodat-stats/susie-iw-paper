"""DENTIST-S SNP filtering and independent SLALOM locus flags, before filtering."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent / 'packages/qc/vendor/slalom'))
from slalom import abf, dentist_s
from common import atomic_json, config


def analyze(v, R, N, r2_cutoff=.6, p_cutoff=4., W=.04, eligibility=.1):
    v = np.asarray(v, dtype=float)
    if R.shape != (len(v), len(v)) or not np.isfinite(v).all() or not np.isfinite(R).all():
        raise ValueError('Nonfinite or mismatched QC inputs')
    _, pip = abf(v, np.full(len(v), 1 / np.sqrt(N)), W=W)
    lead = int(np.argmax(pip))
    r = R[:, lead]
    statistic, nlogp = dentist_s(np.sqrt(N) * v, r, lead)
    # Preserve the pinned implementation's exact-LD handling. Undefined tests
    # do not remove a SNP, and are counted explicitly rather than hidden.
    removed = (r*r > r2_cutoff) & (nlogp > p_cutoff)
    eligible = bool(pip.max() > eligibility)
    diagnostic = {
        'lead_variant_index': lead, 'max_abf_pip': float(pip.max()),
        'slalom_eligible': eligible, 'slalom_any_outlier': bool(removed.any()),
        'slalom_suspicious': bool(removed.any()) if eligible else None,
        'n_outliers': int(removed.sum()),
        'n_nonlead_undefined_tests': int(np.isnan(np.delete(statistic, lead)).sum()),
        'variant_filter_applied_regardless_of_locus_eligibility': True,
        'whole_locus_rejection_applied': False,
    }
    rows = np.column_stack((np.arange(1, len(v)+1), np.arange(len(v)) == lead,
                            r, pip, statistic, nlogp, removed))
    return rows, diagnostic


def main():
    vfile, rfile, p, N, output = sys.argv[1:]
    p, N = int(p), int(N)
    v = np.fromfile(vfile, dtype='<f8')
    R = np.fromfile(rfile, dtype='<f8').reshape(p, p)
    q = config()['qc']
    rows, diagnostic = analyze(v, R, N, q['slalom_r2_threshold'],
        q['slalom_minus_log10_p_threshold'], q['slalom_abf_prior_variance'],
        q['slalom_locus_max_pip_min'])
    np.savetxt(output, rows, delimiter='\t', comments='',
        header='index\tlead\tr\tabf_pip\tstatistic\tminus_log10_p\tremoved',
        fmt=['%d','%d','%.17g','%.17g','%.17g','%.17g','%d'])
    atomic_json(Path(output).with_suffix('.locus.json'), diagnostic)


if __name__ == '__main__':
    main()
