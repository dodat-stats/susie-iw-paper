"""Bounded-memory, float64 adjusted LD from PLINK1 hard calls; no raw LD output."""
import hashlib
import json
from pathlib import Path
import numpy as np
import pandas as pd


def file_sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(4 * 1024**2), b''):
            h.update(chunk)
    return h.hexdigest()


def atomic_json(path, value):
    path = Path(path)
    tmp = path.with_suffix(path.suffix + '.partial')
    tmp.write_text(json.dumps(value, sort_keys=True, indent=2, allow_nan=False) + '\n')
    tmp.replace(path)


class Bed:
    """Decode explicit BIM alleles, then restore the frozen screening SNP order."""
    def __init__(self, prefix, variants, sample_ids):
        prefix = str(prefix)
        bim = pd.read_csv(prefix + '.bim', sep=r'\s+', header=None, dtype=str)
        fam = pd.read_csv(prefix + '.fam', sep=r'\s+', header=None, dtype=str)
        if bim.shape[1] != 6 or fam.shape[1] != 6:
            raise ValueError('Invalid BIM/FAM columns')
        self.ids = fam[1].tolist()
        self.n, self.p = len(fam), len(bim)
        if len(set(self.ids)) != self.n or set(self.ids) != set(sample_ids) or len(sample_ids) != self.n:
            raise ValueError('PLINK participants differ from frozen GWAS cohort')
        expected = variants.variant_id.tolist()
        if len(set(bim[1])) != self.p or set(bim[1]) != set(expected) or len(expected) != self.p:
            raise ValueError('PLINK variants differ from frozen screening universe')
        lookup = dict(zip(bim[1], range(self.p)))
        self.order = np.array([lookup[x] for x in expected])
        self.a1_is_alt = np.zeros(self.p, dtype=bool)
        for i, x in enumerate(variants.itertuples(index=False)):
            row = bim.iloc[self.order[i]]
            if str(row[0]).removeprefix('chr') != str(x.chromosome).removeprefix('chr') or int(row[3]) != int(x.position):
                raise ValueError('BIM position mismatch')
            if (row[4], row[5]) == (x.alt, x.ref):
                self.a1_is_alt[i] = True
            elif (row[4], row[5]) != (x.ref, x.alt):
                raise ValueError('BIM allele mismatch; no ambiguous strand flipping')
        self.stride = (self.n + 3) // 4
        path = Path(prefix + '.bed')
        with path.open('rb') as f:
            if f.read(3) != b'\x6c\x1b\x01':
                raise ValueError('Expected variant-major PLINK1 BED')
        if path.stat().st_size != 3 + self.p * self.stride:
            raise ValueError('Truncated or unexpected BED size')
        self.data = np.memmap(path, dtype=np.uint8, mode='r', offset=3, shape=(self.p, self.stride))

    def read(self, rows, start=0, end=None):
        rows = np.asarray(rows, dtype=int)
        end = self.n if end is None else end
        if not 0 <= start < end <= self.n:
            raise ValueError('Invalid sample slice')
        lo, hi = start // 4, (end + 3) // 4
        packed = self.data[self.order[rows], lo:hi]
        codes = ((packed[..., None] >> np.array([0, 2, 4, 6], dtype=np.uint8)) & 3).reshape(len(rows), -1)
        x = np.array([2., np.nan, 1., 0.])[codes[:, start - 4*lo:end - 4*lo]]
        flip = ~self.a1_is_alt[rows]
        x[flip] = 2 - x[flip]
        return x


def align_basis(frame, ids, k):
    if frame.s.duplicated().any() or set(frame.s) != set(ids) or len(frame) != len(ids):
        raise ValueError('Frozen basis/sample IDs differ')
    b = frame.set_index('s').loc[ids]
    q = b[[f'q{i}' for i in range(k)]].to_numpy(dtype=float)
    y = b.y_unit.to_numpy(dtype=float)
    if not np.isfinite(q).all() or not np.isfinite(y).all():
        raise ValueError('Nonfinite frozen phenotype or covariates')
    if not np.allclose(q.T @ q, np.eye(k), atol=1e-8, rtol=0):
        raise ValueError('Frozen covariate basis is not orthonormal')
    if np.max(abs(q.T @ y)) > 1e-8 or abs(y @ y - 1) > 1e-8:
        raise ValueError('Frozen phenotype is not projected/unit normalized')
    # Confirm that the covariate space includes an intercept.
    ones = np.ones(len(ids))
    if np.max(abs(q @ (q.T @ ones) - ones)) > 1e-7:
        raise ValueError('Frozen covariate basis lacks an intercept')
    return q, y


def moments(bed, q, y, associations, variants, row_chunk=32, progress=print):
    means = np.empty(bed.p)
    projection = np.empty((bed.p, q.shape[1]))
    ss = np.empty(bed.p)
    xy = np.empty(bed.p)
    called = np.empty(bed.p, dtype=int)
    for start in range(0, bed.p, row_chunk):
        end = min(start + row_chunk, bed.p)
        x = bed.read(np.arange(start, end))
        good = np.isfinite(x)
        count = good.sum(axis=1)
        if (count == 0).any():
            raise ValueError('No called genotypes for a frozen variant')
        mu = np.nansum(x, axis=1) / count
        x -= mu[:, None]
        x[~good] = 0  # Exactly the original full-cohort mean imputation.
        means[start:end] = mu
        projection[start:end] = x @ q
        ss[start:end] = np.einsum('ij,ij->i', x, x)
        xy[start:end] = x @ y
        called[start:end] = count
        if start == 0 or end == bed.p or start % (row_chunk * 8) == 0:
            progress(f'Association/allele validation: {end}/{bed.p} variants')
    rss = ss - np.einsum('ij,ij->i', projection, projection)
    if (rss <= 1e-8 * ss).any() or not np.isfinite(rss).all():
        raise ValueError('Degenerate covariate-adjusted genotype; frozen SNP set cannot be changed')
    v = xy / np.sqrt(rss)
    v_error = float(np.max(abs(v - associations.v.to_numpy())))
    af_error = float(np.max(abs(means / 2 - variants.gwas_af.to_numpy())))
    if v_error > 2e-7 or af_error > 2e-9:
        raise ValueError(f'Reused GWAS mismatch: max |delta v|={v_error}, max |delta AF|={af_error}')
    return dict(means=means, projection=projection, residual_ss=rss, v=v, called=called,
                max_v_error=np.array(v_error), max_af_error=np.array(af_error))


def accumulate(bed, q, stats, chunk_size=8192, gram=None, next_sample=0, checkpoint=None, progress=print):
    """Accumulate only residualized cross-products; every saved chunk is resumable."""
    gram = np.zeros((bed.p, bed.p), dtype=float) if gram is None else gram
    if (gram.shape != (bed.p, bed.p) or not np.isfinite(gram).all() or not 0 <= next_sample <= bed.n
            or not isinstance(chunk_size, int) or chunk_size < 1):
        raise ValueError('Invalid adjusted-Gram checkpoint')
    rows = np.arange(bed.p)
    for start in range(next_sample, bed.n, chunk_size):
        end = min(start + chunk_size, bed.n)
        x = bed.read(rows, start, end)
        np.subtract(x, stats['means'][:, None], out=x)
        np.nan_to_num(x, copy=False, nan=0.)
        x -= stats['projection'] @ q[start:end].T
        gram += x @ x.T
        del x
        if checkpoint is not None:
            checkpoint(end, gram)
        progress(f'Adjusted LD: {end}/{bed.n} participants ({100*end/bed.n:.1f}%) checkpointed')
    return gram


def normalize(gram, residual_ss):
    d = np.diag(gram).copy()
    diag_error = float(np.max(abs(d - residual_ss) / residual_ss))
    if diag_error > 1e-7 or (d <= 0).any():
        raise ValueError('Adjusted LD diagonal disagrees with validated GWAS moments')
    sd = np.sqrt(d)
    gram /= sd[:, None]
    gram /= sd[None, :]
    if not np.isfinite(gram).all() or np.max(abs(gram - gram.T)) > 1e-9 or np.max(abs(gram)) > 1 + 1e-8:
        raise ValueError('Adjusted correlation numerical validation failed')
    gram = (gram + gram.T) / 2
    np.fill_diagonal(gram, 1.)
    # Roundoff is permitted; materially negative eigenvalues are not repaired.
    from scipy.linalg import eigh
    minimum = float(eigh(gram, eigvals_only=True, subset_by_index=[0, 0], check_finite=False)[0])
    if minimum < -1e-7:
        raise ValueError('Adjusted LD is not positive semidefinite')
    return gram, dict(max_diagonal_relative_error=diag_error, minimum_eigenvalue=minimum)
