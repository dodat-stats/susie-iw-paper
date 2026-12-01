import sys,tempfile,json
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from unittest.mock import patch
import storage,source_data,locus
from common import atomic_json,commit,sha,read

with tempfile.TemporaryDirectory() as tmp:
    root=Path(tmp);parent=root/'parent';parent.mkdir()
    atomic_json(parent/'specification.json',{'fixture':'read-only original'})
    truth=root/'truth';truth.mkdir();(truth/'v.tsv').write_text('v\n0.12345678901234567\n')
    commit(truth,['v.tsv'])
    with patch.object(storage,'work',lambda:parent):
        a=storage.TaskArchive(1)
        with a.writer():a.put('truth',truth,{'status':'complete'})
        idx=read(a.index_path);idx['complete']=True;atomic_json(a.index_path,idx)
    before={str(p):sha(p) for p in parent.rglob('*') if p.is_file()}
    with patch.object(source_data,'source_root',lambda:parent):
        source=source_data.SourceArchive(1)
        restored=source.restore('truth',root/'restored')
        assert sha(restored/'v.tsv')==sha(truth/'v.tsv')
        for call in [lambda:source.writer(),lambda:source.put('new',truth)]:
            try:call()
            except RuntimeError as exc:assert 'read-only' in str(exc)
            else:raise AssertionError('Source mutation accepted')
        ld=root/'scratch';ld.mkdir();out=root/'new'/'region_001';out.mkdir(parents=True)
        for name in locus.SUMMARY_FILES:(ld/name).write_text('{}\n')
        (ld/'in_sample.bin').write_bytes(b'original dense matrix')
        (ld/'spectrum.npz').write_bytes(b'original spectrum')
        original=parent/'regions'/'region_001';original.mkdir(parents=True)
        identity={'matrix_sha256':{'in_sample.bin':sha(ld/'in_sample.bin'),'spectrum.npz':sha(ld/'spectrum.npz')},
                  'variants_sha256':sha(ld/'variants.tsv'),'panel_indices_sha256':sha(ld/'panel_indices.json')}
        atomic_json(original/'ld_fingerprint.json',identity)
        locus.retain_summaries(ld,out)
        assert read(out/'source_LD_verified.json')['exact_match']
        assert not list(out.glob('*.bin')) and not list(out.glob('*.npz'))
        (ld/'in_sample.bin').write_bytes(b'different LD')
        try:locus.retain_summaries(ld,out)
        except RuntimeError as exc:assert 'ORIGINAL' in str(exc)
        else:raise AssertionError('Different regenerated dataset accepted')
    assert all(sha(Path(p))==h for p,h in before.items())
print('PASS: exact original truth restoration; read-only source archives; fingerprint mismatch fails before fitting; no persistent LD/eigen files; source files unchanged.')
