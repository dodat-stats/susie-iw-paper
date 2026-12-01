"""Verify pinned source archives and the package version used in v9."""
import hashlib,json,tarfile
from pathlib import Path
base=Path(__file__).resolve().parents[1]
p=json.loads((base/'packages/provenance.json').read_text());c=json.loads((base/'config.json').read_text())
for name,digest in p['archives'].items():
 assert hashlib.sha256((base/'packages'/name).read_bytes()).hexdigest()==digest
assert c['fitting']['susieRobust_version']=='0.0.0.9015'
assert c['fitting']['susieRobust_commit']==p['susieRobust_commit']=='70136c0c21485c105a350f27711be67df6d075d6'
assert c['fitting']['susieR_commit']==p['susieR']['commit']
with tarfile.open(base/'packages/susieRobust_0.0.0.9015.tar.gz') as t:
 s=t.extractfile('susieRobust/R/susie-iw.R').read().decode()
 assert 'max_iter = 200L' in s
print('PASS: pinned susieR/susieRobust archive checksums and IW default of 200.')
