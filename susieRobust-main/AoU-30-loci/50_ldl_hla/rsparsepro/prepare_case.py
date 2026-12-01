"""Rebuild one exact raw reference LD, or load an existing adjusted in-sample LD."""
import gzip
import json
import time
import numpy as np
import pandas as pd
import common as q
from ld_core import file_sha, atomic_json
from reference_core import read_samples, raw_reference

def prepare(c,locus,rep,n):
    key=q.case_key(locus,rep,n);role=q.source_role(rep,n);source=q.Source(c,role)
    meta,v,a=source.input(locus);folder=q.HERE/'results'/key;folder.mkdir(parents=True,exist_ok=True)
    work=q.HERE/'work'/key;work.mkdir(parents=True,exist_ok=True)
    start=time.monotonic()
    if rep:
        original,chosen=source.panel(locus,rep,n)
        if locus=='APOE_LDL' and rep<=10:q.compare_panels(original,q.Source(c,'apoe').panel(locus,rep,n)[0])
        # A previously prepared transient binary can be reused after exact checksum validation.
        binary=work/'ld.bin'
        if binary.exists() and file_sha(binary)==original['ld_sha256']:
            keep=np.array(original['retained_indices_1based'])-1
            R=None
        else:
            bed=source.genotypes(locus,v);lookup={s:i for i,s in enumerate(bed.ids)}
            g=read_samples(bed,[lookup[s] for s in chosen]);R,qc=raw_reference(g,c['experiment']['call_rate_min']);del g
            keep=np.flatnonzero(qc['keep'])
            if (keep+1).tolist()!=original['retained_indices_1based']:
                raise ValueError('Reconstructed SNP QC differs from the original RSS/IW fit; no redraw allowed')
            temp=work/'ld.bin.partial';R.astype('<f8',copy=False).tofile(temp)
            if file_sha(temp)!=original['ld_sha256']:
                temp.unlink();raise ValueError('Reconstructed LD is not byte-identical to original RSS/IW LD; no fit was run')
            temp.replace(binary)
        if len(keep)<11:raise ValueError('Too few retained variants')
        panel=dict(original)
        panel['original_fit_signature']=panel.pop('fit_signature',None)
    else:
        manifest=source.manifest(locus);fm=manifest['matrices']['in_sample_adjusted']
        path=q.download(source.store('source_output_config'),fm,work/'in_sample_adjusted.tsv.gz')
        with gzip.open(path,'rt') as f:R=np.loadtxt(f)
        if R.shape!=(len(v),len(v)):raise ValueError('Saved adjusted LD dimensions differ')
        binary=work/'ld.bin';temp=work/'ld.bin.partial';R.astype('<f8',copy=False).tofile(temp);temp.replace(binary)
        keep=np.arange(len(v))
        panel=dict(identity=dict(locus=locus,source_identity=meta['source_identity'],
            variants_sha256=meta['variants_sha256'],associations_sha256=meta['associations_sha256']),
            locus=locus,replication=0,n_reference=meta['n_gwas'],n_gwas=meta['n_gwas'],
            p_full=len(v),p_retained=len(v),retained_indices_1based=(keep+1).tolist(),
            ld_sha256=file_sha(binary),saved_adjusted_matrix_sha256=fm['sha256'],reference_ld='in_sample_adjusted')
    panel.update(source_role=role,input_sha256={name:file_sha(q.HERE/'inputs'/role/locus/name)
        for name in ['variants.tsv','associations.tsv']},preparation_seconds=time.monotonic()-start)
    atomic_json(folder/'panel.json',panel)
    print(f'{key}: verified {len(keep)}/{len(v)} SNPs; '+('exact original raw LD hash' if rep else 'saved covariate-adjusted LD'),flush=True)
    return panel,v,a,keep,binary
