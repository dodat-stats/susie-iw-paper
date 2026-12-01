"""Joint genealogy, study-only ascertainment, and panel-specific LD in scratch."""
import argparse
import os
import time
import numpy as np
import pandas as pd
import msprime
import tskit
from common import (config, freeze, lock, progress, commit, verify, atomic_json,
                    seed, region_dir, sha, region_spec, read)
from snp_filtering import select_study_genotypes, panel_indices


def correlation(G, block):
    p = G.shape[1]
    sums, cross = np.zeros(p), np.zeros((p, p))
    for start in range(0, len(G), block):
        x = G[start:start+block].astype(float)
        sums += x.sum(axis=0)
        cross += np.dot(x.T, x)
    cross -= np.outer(sums, sums)/len(G)
    norm = np.sqrt(cross.diagonal())
    if not (norm > 0).all():
        raise ValueError('Zero-variance genotype survived panel filtering')
    R = cross/norm[:, None]/norm[None, :]
    R = (R+R.T)/2
    if not np.isfinite(R).all():
        raise ValueError('Nonfinite genotype correlation')
    np.fill_diagonal(R, 1.)
    return R


def generate_region(region):
    if not os.environ.get("RCC_REGION_SCRATCH"):
        raise RuntimeError("Generate LD only via locus.py in node-local scratch")
    freeze()
    c = config(); cfg = {**c['simulation'], **region_spec(region)}
    out = region_dir(region); out.mkdir(parents=True, exist_ok=True)
    with lock(out/'generate.lock'):
        if verify(out):
            print('Verified existing region; skipping.'); return
        start = time.monotonic()
        if c['experiment'] == 'reference_size':
            import reference_demography as demography
            dem = demography.make_demography()
            samples = {'EUR': cfg['n_individuals']}
        else:
            import divergence_demography as demography
            dem = demography.make_demography(cfg['divergence_times'], cfg['branch_design'])
            demography.audit_demography(dem, cfg['divergence_times'], cfg['branch_design'])
            samples = {'EUR': cfg['n_gwas'], **{f'B_{T}': cfg['n_reference'] for T in cfg['divergence_times']}}
        assert all(n <= dem[name].initial_size for name, n in samples.items())
        atomic_json(out/'demography.json', dem.asdict())
        (out/'demography.txt').write_text(str(dem.debug()))
        temp = out/'_temporary'; temp.mkdir(exist_ok=True); treepath = temp/'region.trees'
        if (out/'tree_checkpoint.json').exists():
            if sha(treepath) != read(out/'tree_checkpoint.json')['sha256']:
                raise RuntimeError('Tree checksum failed')
            ts = tskit.load(treepath)
        else:
            progress(out, 'simulating_joint_ancestry', n_gwas=cfg['n_gwas'], n_reference=cfg['n_reference'])
            ts = msprime.sim_ancestry(samples=samples, ploidy=2, demography=dem,
                sequence_length=cfg['sequence_length'], recombination_rate=cfg['recombination_rate'],
                model=[msprime.DiscreteTimeWrightFisher(duration=cfg['dtwf_generations']), msprime.StandardCoalescent()],
                random_seed=seed(f'region/{region}/ancestry'))
            ts = msprime.sim_mutations(ts, rate=cfg['mutation_rate'], model=msprime.JC69(),
                                      random_seed=seed(f'region/{region}/mutations'))
            ts.dump(str(treepath)+'.partial'); os.replace(str(treepath)+'.partial', treepath)
            atomic_json(out/'tree_checkpoint.json', {'sha256': sha(treepath)})
        args = [ts, cfg['n_gwas'], cfg['n_reference']]
        if c['experiment'] == 'divergence':
            args.append(cfg['divergence_times'])
        groups = demography.groups_from_ts(*args, seed(f'region/{region}/split'))
        progress(out, 'extracting_study_eligible_SNPs', n_sites=ts.num_sites)
        G, variants, audit = select_study_genotypes(ts, groups, cfg['maf_min'])
        if c['experiment'] == 'reference_size':
            pool = G.pop('reference_pool')
            G.update({f'ref_{n}': pool[:n] for n in cfg['reference_sizes']})
        p = len(variants); maps = panel_indices(G)
        audit.update(fixed_counts={label: p-len(a) for label, a in maps.items()},
                     n_shared_snps=len(set.intersection(*(set(a.tolist()) for a in maps.values()))),
                     panel_variant_counts={label: len(a) for label, a in maps.items()},
                     global_intersection_used=False)
        atomic_json(out/'snp_audit.json', audit)
        if p < cfg['min_variants'] or min(map(len, maps.values())) < cfg['min_variants']:
            raise RuntimeError('Too few study/panel SNPs; see snp_audit.json. No redraw.')
        names = ['tree_checkpoint.json', 'demography.json', 'demography.txt', 'snp_audit.json']
        metrics = []; Rstudy = None
        for original_label, genotypes in G.items():
            label = 'in_sample' if original_label == 'study' else original_label
            indices = maps[label]; q = len(indices)
            variants['frequency_'+label] = genotypes.mean(axis=0)/2
            variants['available_'+label] = np.isin(np.arange(p), indices)
            progress(out, 'computing_panel_LD', panel=label, n=len(genotypes), p=q, p_study=p)
            R = correlation(genotypes[:, indices], cfg['individual_block_size'])
            if label == 'in_sample':
                values, vectors = np.linalg.eigh(R); ev = values.copy()
                clip = float(np.linalg.norm(np.minimum(values, 0))); values = np.maximum(values, 0)
                R = np.dot(vectors*values, vectors.T); R = (R+R.T)/2
                if np.max(abs(R.diagonal()-1)) > 1e-8:
                    raise RuntimeError('PSD correction changed scale')
                Rstudy = R.copy()
                np.savez(out/'spectrum.npz', values=values, vectors=vectors)
                atomic_json(out/'spectrum.json', {'negative_eigenvalues_clipped': int((ev<0).sum()), 'clip_frobenius': clip})
                names += ['spectrum.npz', 'spectrum.json']
            else:
                ev = np.linalg.eigvalsh(R)
            if ev[0] < -1e-8*max(1, ev[-1]):
                raise RuntimeError('Materially indefinite LD')
            name = label+'.bin'; R.astype('<f8').tofile(out/name); names.append(name)
            study_subset = Rstudy[np.ix_(indices, indices)]
            metrics.append({**region_spec(region), 'panel': label,
                'N0': -1 if label == 'in_sample' else len(genotypes),
                'T': -1 if label == 'in_sample' else int(label.split('_')[1]) if label.startswith('B_') else 0,
                'n': len(genotypes), 'p': q, 'p_study': p, 'n_missing_snps': p-q,
                'fraction_snps_retained': q/p, 'min_eigenvalue': float(ev[0]),
                'relative_frobenius_distance': float(np.linalg.norm(R-study_subset)/np.linalg.norm(study_subset))})
        atomic_json(out/'panel_indices.json', {label: a.tolist() for label, a in maps.items()})
        variants.to_csv(out/'variants.tsv', sep='\t', index=False)
        pd.DataFrame(metrics).to_csv(out/'ld_diagnostics.csv', index=False)
        names += ['panel_indices.json', 'variants.tsv', 'ld_diagnostics.csv']
        atomic_json(out/'metadata.json', {**region_spec(region), 'N': cfg['n_gwas'], 'N0': cfg['n_reference'],
            'p': p, 'labels': list(maps), 'gwas_reference_disjoint': True,
            'nested_reference_panels': c['experiment'] == 'reference_size',
            'joint_reference_branches': c['experiment'] == 'divergence',
            'reference_sizes': cfg['reference_sizes'], 'n_sample_nodes': ts.num_samples,
            'num_sites': ts.num_sites, 'elapsed_seconds': time.monotonic()-start, **audit})
        names.append('metadata.json')
        if cfg['retain_tree_sequence']:
            names.append('_temporary/region.trees')
        commit(out, names, region=region); verify(out)
        if not cfg['retain_tree_sequence']:
            treepath.unlink()
        progress(out, 'LD_complete', p=p, panel_variant_counts=audit['panel_variant_counts'])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(); parser.add_argument('--region', type=int, required=True)
    generate_region(parser.parse_args().region)
