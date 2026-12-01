"""Single EUR sample under the catalog model, randomly split into study/pool."""
import numpy as np
import stdpopsim

def make_demography():
    # Same unmodified catalog demography as the manuscript reference-size run.
    dem = stdpopsim.get_species('HomSap').get_demographic_model('OutOfAfrica_2T12').model.copy()
    dem.validate()
    return dem

def groups_from_ts(ts, n_gwas, n_reference, seed):
    pop = next(p.id for p in ts.populations() if p.metadata['name']=='EUR')
    nodes=ts.samples(population=pop);ids=ts.nodes_individual[nodes]
    order=np.argsort(ids,kind='stable');nodes,ids=nodes[order],ids[order]
    assert np.all(ids>=0) and np.array_equal(ids[::2],ids[1::2])
    assert len(np.unique(ids))==len(ids)//2==n_gwas+n_reference
    pairs=nodes.reshape(-1,2)
    pairs=pairs[np.random.default_rng(seed).permutation(len(pairs))]
    groups={'study':pairs[n_reference:], 'reference_pool':pairs[:n_reference]}
    assert len(np.unique(pairs))==ts.num_samples==2*(n_gwas+n_reference)
    return groups
