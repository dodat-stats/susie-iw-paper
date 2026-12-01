import numpy as np

def qualifies(R,idx,design):
    if design=='unrestricted':return True
    v=np.abs(R[np.ix_(idx,idx)])[np.triu_indices(len(idx),1)]
    if design=='low':return bool(np.all(v<.2))
    if design=='correlated':return bool(np.any(v>.2) and np.all(v<.5))
    raise ValueError(design)

def feasible_example(R,L,design):
    # Exact existence check on exhaustion; never replace the requested distribution.
    A=np.abs(R);upper=.2 if design=='low' else .5
    edges=(A<upper);np.fill_diagonal(edges,False)
    anchors=edges if design=='low' else edges&(A>.2)
    for i in range(len(R)):
        for j in np.flatnonzero(anchors[i,i+1:])+i+1:
            if L==2:return [int(i),int(j)]
            common=np.flatnonzero(edges[i]&edges[j])
            if len(common):return [int(i),int(j),int(common[0])]
    return None

def sample_causals(R,L,rng,design,max_attempts=100000):
    for attempt in range(1,max_attempts+1):
        idx=np.sort(rng.choice(len(R),L,replace=False))
        if qualifies(R,idx,design):return idx,attempt
    example=feasible_example(R,L,design)
    raise RuntimeError(f'Causal sampling exhausted {max_attempts} draws; feasible_example={example}; no threshold relaxation or locus substitution')
