"""EUR-like shared-growth reference branches; migration removed."""
import numpy as np
import msprime,stdpopsim

def make_demography(times, branch='shared_growth'):
    if not times or list(times) != sorted(set(times)) or min(times) <= 0 or max(times) >= 2040:
        raise ValueError('Use sorted distinct split times strictly between 0 and 2040')
    if branch not in ('shared_growth', 'small_constant'):
        raise ValueError('Unknown reference-branch design')
    source = stdpopsim.get_species('HomSap').get_demographic_model('OutOfAfrica_2T12')
    dem = source.model.copy()
    dem.migration_matrix[:] = 0
    dem.events = [e for e in dem.events if not isinstance(e, msprime.MigrationRateChange)]
    eur = dem['EUR']
    # Freeze this list before adding branch events. Only EUR-specific parameter
    # changes are copied; the old EUR -> AFR merger remains on the trunk.
    changes = [e for e in dem.events if isinstance(e, msprime.PopulationParametersChange)
               and e.population in ('EUR', eur.id)]
    for T in times:
        name = f'B_{T}'
        dem.add_population(name=name,
                           initial_size=eur.initial_size if branch == 'shared_growth' else 10000,
                           growth_rate=eur.growth_rate if branch == 'shared_growth' else 0)
        if branch == 'shared_growth':
            for e in changes:
                if e.time < T:
                    dem.add_population_parameters_change(time=e.time, population=name,
                        initial_size=e.initial_size, growth_rate=e.growth_rate)
        dem.add_population_split(time=T, derived=[name], ancestral='EUR')
    # EUR is a sampled continuing lineage, not an inactive ancestor awaiting a split.
    dem['EUR'].initially_active = True
    dem['EUR'].default_sampling_time = 0
    dem.sort_events()
    dem.validate()
    return dem


def audit_demography(dem, times, branch):
    epochs = dem.debug().epochs
    for epoch in epochs:
        eur = next(p for p in epoch.populations if p.name == 'EUR')
        for T in times:
            b = next(p for p in epoch.populations if p.name == f'B_{T}')
            if epoch.start_time < T:
                assert b.active and eur.active
                if branch == 'shared_growth':
                    assert np.isclose(b.start_size, eur.start_size)
                    assert np.isclose(b.growth_rate, eur.growth_rate)
                else:
                    assert b.start_size == 10000 and b.growth_rate == 0
            else:
                assert not b.active
    assert not np.any(dem.migration_matrix)
    assert not any(isinstance(e, msprime.MigrationRateChange) for e in dem.events)


def groups_from_ts(ts, n_gwas, n_reference, times, seed):
    def pairs(name):
        pop = next(p.id for p in ts.populations() if p.metadata['name'] == name)
        nodes = ts.samples(population=pop)
        ids = ts.nodes_individual[nodes]
        order = np.argsort(ids, kind='stable')
        nodes, ids = nodes[order], ids[order]
        assert np.all(ids >= 0) and np.array_equal(ids[::2], ids[1::2])
        assert len(np.unique(ids)) == len(ids)//2
        return nodes.reshape(-1, 2)
    a = pairs('EUR')
    a = a[np.random.default_rng(seed).permutation(len(a))]
    assert len(a)==n_gwas
    groups = {'study': a}
    groups.update({f'B_{T}': pairs(f'B_{T}') for T in times})
    assert groups['study'].shape == (n_gwas, 2)
    assert all(g.shape == (n_reference, 2) for k, g in groups.items() if k != 'study')
    nodes = np.concatenate(list(groups.values())).ravel()
    assert len(np.unique(nodes)) == len(nodes) == ts.num_samples
    return groups

