"""Verify the shipped source/configuration before setup or submission."""
import hashlib,json
from pathlib import Path
root=Path(__file__).resolve().parent
def verify():
    manifest=json.loads((root/'bundle_manifest.json').read_text())
    for name,digest in manifest['files'].items():
        if hashlib.sha256((root/name).read_bytes()).hexdigest()!=digest:
            raise RuntimeError('Bundle checksum mismatch: '+name)
    print('Verified',len(manifest['files']),'bundle files')
if __name__=='__main__': verify()
