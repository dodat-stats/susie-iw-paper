"""Crash boundaries, corruption, immutable outcomes, leases and record restoration."""
import sys,tempfile,json,os,subprocess,argparse
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import storage
from common import atomic_json,commit,verify
parser=argparse.ArgumentParser();parser.add_argument('--shared-parent',type=Path);args=parser.parse_args()
if args.shared_parent:args.shared_parent.mkdir(parents=True,exist_ok=True)
temporary=tempfile.TemporaryDirectory(prefix='compact-archive-test-',dir=args.shared_parent)
root=Path(temporary.name);atomic_json(root/'specification.json',{'test':'storage'})
storage.work=lambda:root
one=root/'one';one.mkdir();(one/'data.txt').write_text('first checkpoint');commit(one,['data.txt'])
two=root/'two';two.mkdir();(two/'data.txt').write_text('second checkpoint');commit(two,['data.txt'])
s=storage.TaskArchive(1)
with s.writer():
    assert s.put('truth',one,{'status':'complete'})
    assert not s.put('truth',two,{'status':'error'}) # saved terminal outcome cannot be replaced
    before=s.index['committed_bytes']
    original=storage.durable_json
    def fail_before_index(*args):raise InterruptedError('injected interruption after pack fsync, before index commit')
    storage.durable_json=fail_before_index
    try:s.put('fits/example',two,{'status':'nonconverged'})
    except InterruptedError:pass
    else:raise AssertionError('Fault did not fire')
    finally:storage.durable_json=original
    assert s.pack.stat().st_size>before
# A fresh reader still sees only the committed snapshot; a fresh writer truncates tail.
s=storage.TaskArchive(1);assert s.has('truth') and not s.has('fits/example')
with s.writer():
    assert s.pack.stat().st_size==before
    assert s.put('fits/example',two,{'status':'nonconverged'})
    # Concurrent writer must fail without touching the first writer's lease.
    command='import sys;sys.path.insert(0,sys.argv[1]);import storage;from pathlib import Path;storage.work=lambda:Path(sys.argv[2]);a=storage.TaskArchive(1);a.writer().__enter__()'
    r=subprocess.run([sys.executable,'-c',command,str(Path(storage.__file__).parent),str(root)],capture_output=True,text=True)
    assert r.returncode!=0 and 'active process holds' in r.stderr
s=storage.TaskArchive(1);assert s.index['records']['fits/example']['metadata']['status']=='nonconverged'
assert s.audit()==2
restored=s.restore('truth',root/'restored');assert verify(restored) and (restored/'data.txt').read_text()=='first checkpoint'
assert len(list(s.root.glob('*')))==3 # two records, still only pack/index/lock
# Corruption is detected; there is no silent retry or unindexed-data promotion.
with s.pack.open('r+b') as f:
    f.seek(20);original=f.read(1);f.seek(20);f.write(bytes([original[0]^1]))
try:
    with s.record('truth'):pass
except RuntimeError as e:assert 'checksum' in str(e)
else:raise AssertionError('Corruption went undetected')
with s.pack.open('r+b') as f:f.seek(20);f.write(original)
assert s.audit()==2
# A stale/missing helper lease cannot append anything.
try:s.put('stale',two)
except RuntimeError as e:assert 'lease' in str(e)
else:raise AssertionError('Missing lease accepted')
assert not storage.safe_member('../escape') and not storage.safe_member('/absolute')
print('PASS: atomic commit recovery, unindexed-tail truncation, immutable error/nonconvergence outcomes, concurrent-writer rejection, checksum corruption detection, restore, stale leases, safe paths; exactly3 persistent files/task.')

temporary.cleanup()
