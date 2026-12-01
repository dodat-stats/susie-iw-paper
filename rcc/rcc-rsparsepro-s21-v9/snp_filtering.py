"""Study-only ascertainment and explicit panel-to-study SNP index maps."""
import numpy as np
import pandas as pd


def variable_columns(G):
    return np.ptp(G, axis=0) > 0


def select_study_genotypes(ts, groups, maf_min):
    study = groups['study'].ravel()
    candidates = []
    for tree in ts.trees(tracked_samples=study):
        for site in tree.sites():
            if len(site.mutations) != 1:
                continue
            mutation = site.mutations[0]
            if mutation.derived_state == site.ancestral_state:
                continue
            f = tree.num_tracked_samples(mutation.node) / len(study)
            if min(f, 1-f) >= maf_min:
                candidates.append(site.id)
    reduced = ts.delete_sites(np.setdiff1d(np.arange(ts.num_sites), candidates))
    nodes = np.concatenate(list(groups.values())).ravel()
    G = np.empty((len(nodes)//2, len(candidates)), dtype=np.int8)
    records = []
    for j, v in enumerate(reduced.variants(samples=nodes, isolated_as_missing=False)):
        if len(v.alleles) != 2 or (v.genotypes < 0).any():
            raise ValueError('Incomplete biallelic genotype')
        G[:, j] = v.genotypes.reshape(-1, 2).sum(axis=1)
        records.append(dict(position=v.site.position, reference=v.alleles[0], alternate=v.alleles[1]))
    keep = variable_columns(G[:len(groups['study'])])
    variants = pd.DataFrame(records, columns=['position', 'reference', 'alternate']).loc[keep].reset_index(drop=True)
    variants.insert(0, 'variant_index', np.arange(len(variants)))
    variants['variant_id'] = ['sim:'+str(x) for x in variants.position]
    panels, start = {}, 0
    for label, g in groups.items():
        panels[label] = G[start:start+len(g), keep]
        start += len(g)
    audit = dict(n_study_common_candidates=len(candidates), n_study_snps=int(keep.sum()),
                 n_study_zero_variance_removed=int((~keep).sum()), thinning_applied=False,
                 ascertainment='study_MAF_and_study_genotype_variance_only')
    return panels, variants, audit


def panel_indices(genotypes):
    """Every value indexes the full study SNP universe, never an intersection."""
    return {('in_sample' if label == 'study' else label): np.flatnonzero(variable_columns(G))
            for label, G in genotypes.items()}


def validate_indices(indices, p_study):
    a = np.asarray(indices, dtype=int)
    if a.ndim != 1 or (a < 0).any() or (a >= p_study).any() or (np.diff(a) <= 0).any():
        raise ValueError('Invalid panel-to-study SNP index map')
    return a


def subset_truth(full, indices):
    """Keep associations unchanged, including effects of omitted causals."""
    indices = validate_indices(indices, len(full))
    if not np.array_equal(full.variant_index, np.arange(len(full))):
        raise ValueError('Full truth must use contiguous study SNP indices')
    tab = full.iloc[indices].copy().reset_index(drop=True)
    tab.rename(columns={'variant_index': 'study_variant_index'}, inplace=True)
    tab.insert(0, 'variant_index', np.arange(len(tab)))
    return tab
