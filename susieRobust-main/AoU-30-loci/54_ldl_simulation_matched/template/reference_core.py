"""Deterministic nested draws and raw, panel-centered LD; no covariate adjustment."""
import numpy as np


def draw_indices(n, size, seed, replication):
    if not 1 <= size <= n or replication < 1:
        raise ValueError('Invalid subsample dimensions')
    rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence([seed, replication])))
    return rng.choice(n, size=size, replace=False)


def read_samples(bed, sample_indices, row_chunk=128):
    """Decode selected participants directly from variant-major BED bytes."""
    cols = np.asarray(sample_indices, dtype=int)
    if len(np.unique(cols)) != len(cols) or (cols < 0).any() or (cols >= bed.n).any():
        raise ValueError('Invalid or duplicate sample indices')
    x = np.empty((bed.p, len(cols)), dtype=float)
    for start in range(0, bed.p, row_chunk):
        end = min(start + row_chunk, bed.p)
        rows = np.arange(start, end)
        packed = bed.data[bed.order[rows, None], (cols // 4)[None, :]]
        codes = (packed >> (2 * (cols % 4))[None, :]) & 3
        values = np.array([2., np.nan, 1., 0.])[codes]
        flip = ~bed.a1_is_alt[rows]
        values[flip] = 2 - values[flip]
        x[start:end] = values
    return x


def raw_reference(g, call_rate_min=.98):
    """Keep QC failures explicit, impute with this panel's mean, and return its LD."""
    if g.ndim != 2 or g.shape[1] < 2 or np.isinf(g).any():
        raise ValueError('Invalid genotype matrix')
    n = g.shape[1]
    count = np.isfinite(g).sum(axis=1)
    mean = np.divide(np.nansum(g, axis=1), count, out=np.zeros(len(g)), where=count > 0)
    x = g - mean[:, None]
    np.nan_to_num(x, copy=False, nan=0.)
    ss = np.einsum('ij,ij->i', x, x)
    sd = np.sqrt(np.divide(ss, count, out=np.zeros(len(g)), where=count > 0))
    keep = (count >= n * call_rate_min) & (sd > 1e-8)
    reason = np.full(len(g), '', dtype=object)
    reason[count < n * call_rate_min] = 'low_call_rate'
    reason[sd <= 1e-8] = 'monomorphic_or_all_missing'
    x = x[keep]
    x /= np.sqrt(ss[keep])[:, None]
    r = x @ x.T
    r = (r + r.T) / 2
    if len(r):
        np.fill_diagonal(r, 1.)
        if not np.isfinite(r).all() or np.max(abs(r)) > 1 + 1e-8:
            raise ValueError('Invalid raw LD')
    return r, dict(keep=keep, called=count, reference_af=mean/2, reason=reason)
