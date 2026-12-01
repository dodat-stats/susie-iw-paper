"""A generated matplotlib cache must not become scientific provenance."""
import sys,tempfile
from pathlib import Path
from unittest.mock import patch
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import common
with tempfile.TemporaryDirectory() as tmp:
    root=Path(tmp);(root/'provenance').mkdir();(root/'tests').mkdir()
    (root/'fit.R').write_text('scientific code\n');(root/'config.json').write_text('{}')
    out=root/'results';out.mkdir()
    with patch.object(common,'BASE',root),patch.object(common,'work',return_value=out), \
         patch.object(common,'config',return_value={'run_id':'test','execution':{}}), \
         patch('source_data.validate_source',return_value={'verified':True}):
        common.freeze();before=common.read(out/'specification.json')
        (root/'.mpl-cache').mkdir();(root/'.mpl-cache/fontlist-v390.json').write_text('{}')
        common.freeze();assert before==common.read(out/'specification.json')
        (root/'fit.R').write_text('changed scientific code\n')
        try:common.freeze()
        except RuntimeError as e:assert 'Scientific code' in str(e)
        else:raise AssertionError('Scientific edits must invalidate the frozen run')
print('PASS: generated caches do not invalidate provenance; scientific edits do.')
