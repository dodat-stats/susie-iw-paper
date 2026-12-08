"""Synthetic archive integration test; no simulated LD or model fitting."""
import contextlib
import csv
import io
import json
import math
from pathlib import Path
import tempfile
import zipfile
from export_signal_strength import digest, export


def write_json(path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj))


def fixture(bundle):
    c = dict(design_version='v9', run_id='fixture', seed=20261103,
        experiments=['reference_size','divergence'], simulation=dict(
            n_regions=1,n_draws=1,L_true=[1,2],h2=[.001,.005,.01],
            n_gwas=200000,reference_sizes=[250],divergence_times=[200]))
    write_json(bundle/'config.json',c)
    for exp in c['experiments']:
        root=bundle/'results'/('fixture_'+exp)
        spec=dict(configuration=dict(simulation=c['simulation'],seed=c['seed'],experiment=exp))
        write_json(root/'specification.json',spec)
        binding=digest((root/'specification.json').read_bytes())
        folder=root/'regions/region_001'
        maps={'in_sample':[0,1,2],('ref_250' if exp=='reference_size' else 'B_200'):[0,1]}
        write_json(folder/'panel_indices.json',maps)
        write_json(folder/'complete.json',{'files':{'panel_indices.json':digest((folder/'panel_indices.json').read_bytes())}})
        for task,L in [(1,1),(2,2)]:
            identity=dict(task=task,experiment=exp,region=1,sequence_length=1000000,
                          length_mb=1.,locus_replicate=1,draw=1,L_true=L)
            members={'metadata.json':json.dumps(dict(identity,N=200000,p=3)).encode()}
            for h in c['simulation']['h2']:
                text=io.StringIO(newline='')
                w=csv.writer(text,delimiter='\t')
                w.writerow(['variant_index','RSID','causal','beta','v','Z'])
                for j,z in enumerate([1.,10.,-20.]):
                    w.writerow([j,'snp%d'%j,int(j<L),0,z/math.sqrt(200000),z])
                name='h2_'+format(h,'.10g').replace('.','p')+'.tsv'
                members[name]=text.getvalue().encode()
            manifest={'files':{k:digest(v) for k,v in members.items()}}
            members['complete.json']=json.dumps(manifest).encode()
            buffer=io.BytesIO()
            with zipfile.ZipFile(buffer,'w',zipfile.ZIP_DEFLATED) as z:
                for k,v in members.items():z.writestr(k,v)
            payload=buffer.getvalue();offset=53
            path=root/'archives'/('task_%04d.pack'%task)
            path.parent.mkdir(parents=True,exist_ok=True)
            path.write_bytes(b'P'*offset+payload+b'uncommitted trailing data')
            record=dict(offset=offset,length=len(payload),sha256=digest(payload))
            index=dict(schema='append_pack_v1',identity=identity,binding=binding,
                       committed_bytes=offset+len(payload),records={'truth':record})
            write_json(path.with_suffix('.json'),index)


def main():
    with tempfile.TemporaryDirectory() as temp:
        base=Path(temp);bundle=base/'bundle'
        fixture(bundle)
        out=base/'summary.zip'
        with contextlib.redirect_stdout(io.StringIO()):export(bundle,out)
        with zipfile.ZipFile(out) as z:
            assert set(z.namelist())=={'dataset_max_z.csv','panel_max_z.csv','summary_max_z.csv','audit.json'}
            rows=list(csv.DictReader(io.StringIO(z.read('dataset_max_z.csv').decode())))
            assert len(rows)==12 and all(float(r['max_abs_z'])==20 for r in rows)
            assert all(float(r['max_abs_z_causal'])==(1 if int(r['L_true'])==1 else 10) for r in rows)
            panels=list(csv.DictReader(io.StringIO(z.read('panel_max_z.csv').decode())))
            assert len(panels)==24
            assert all(float(r['max_abs_z'])==(20 if r['panel']=='in_sample' else 10) for r in panels)
            assert all(r['peak_changed_by_filtering']==str(r['panel']!='in_sample') for r in panels)
            summary=list(csv.DictReader(io.StringIO(z.read('summary_max_z.csv').decode())))
            assert len(summary)==18 and all(float(r['median'])==20 for r in summary)
        assert Path(str(out)+'.sha256').read_text().split()[0]==digest(out.read_bytes())
        # Refuse corrupt archived records rather than silently exporting new numbers.
        idx=bundle/'results/fixture_reference_size/archives/task_0001.json'
        bad=json.loads(idx.read_text());bad['records']['truth']['sha256']='bad'
        write_json(idx,bad)
        try:
            with contextlib.redirect_stdout(io.StringIO()):export(bundle,base/'bad.zip')
        except ValueError as exc:
            assert 'checksum mismatch' in str(exc)
        else:
            raise AssertionError('Corrupted record was not rejected')
        assert not (base/'bad.zip').exists()
    print('PASS: indexed archive reads, exact maxima, causal statistics, panel filtering, quantiles, checksums, and corruption rejection.')


if __name__=='__main__':main()
