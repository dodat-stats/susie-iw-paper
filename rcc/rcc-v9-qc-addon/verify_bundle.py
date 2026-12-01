"""Verify upload contents without importing scientific dependencies."""
from pathlib import Path
import hashlib,json
root=Path(__file__).resolve().parent
manifest=json.loads((root/'BUNDLE_MANIFEST.json').read_text())
for name,digest in manifest['sha256'].items():
    if hashlib.sha256((root/name).read_bytes()).hexdigest()!=digest:raise SystemExit('Checksum mismatch: '+name)
print('Verified',len(manifest['sha256']),'bundled files.')
