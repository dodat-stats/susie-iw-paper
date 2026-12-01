"""Exercise startup with an unusable login Python and a module-loaded Python."""
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
import tempfile

BASE = Path(__file__).resolve().parents[1]

with tempfile.TemporaryDirectory(prefix='qc-setup-') as tmp:
    root = Path(tmp).resolve()
    addon = root / 'addon'
    parent = root / 'original v9'
    old_bin, new_bin = root / 'login-bin', root / 'module-bin'
    for directory in [addon, parent / '.venv/bin', parent / '.environment', old_bin, new_bin]:
        directory.mkdir(parents=True)
    for name in ['setup.sh', 'source_data.py', 'common.py', 'storage.py', 'config.json']:
        shutil.copy2(BASE / name, addon / name)
    (parent / 'config.json').write_text('{}\n')
    (parent / '.environment/r.json').write_text('{}\n')
    (parent / '.venv/bin/activate').write_text(
        'export VIRTUAL_ENV=' + shlex.quote(str(parent / '.venv')) + '\n'
    )
    cfg = json.loads((addon / 'config.json').read_text())
    cfg['source_default_bundle'] = str(parent)
    (addon / 'config.json').write_text(json.dumps(cfg))
    for name in ['python', 'python3']:
        script = old_bin / name
        script.write_text('#!/bin/bash\necho LOGIN_PYTHON_USED >&2\nexit 91\n')
        script.chmod(0o755)
        script = new_bin / name
        script.write_text(
            '#!/bin/bash\n'
            'if [[ "$1" == verify_bundle.py ]]; then exit 0; fi\n'
            'if [[ "$1" == source_data.py && "$#" == 1 ]]; then\n'
            '  test "$VIRTUAL_ENV" = "$RCC_SOURCE_BUNDLE/.venv" || exit 92\n'
            '  echo REACHED_ORIGINAL_ENVIRONMENT_VALIDATION; exit 73\n'
            'fi\n'
            'exec ' + shlex.quote(sys.executable) + ' "$@"\n'
        )
        script.chmod(0o755)

    env = {k: v for k, v in os.environ.items()
           if not k.startswith('RCC_') and not k.startswith('BASH_FUNC_')
           and k not in ['VIRTUAL_ENV', 'PYTHONPATH', 'BASH_ENV', 'ENV']}
    env.update(PATH=str(old_bin) + ':/usr/bin:/bin',
               TEST_MODULE_BIN=str(new_bin), PYTHONDONTWRITEBYTECODE='1')
    module_function = '''
module() {
    [[ "$1" == load ]] || return 90
    if [[ "$2" == python/3.11.9 ]]; then
        export PATH="$TEST_MODULE_BIN:$PATH"
    elif [[ "$2" != R/4.3.1 ]]; then return 90; fi
}
export -f module
'''
    # Explicit-parent setup used to invoke the login Python before module load.
    for args in [shlex.quote(str(parent)), '']:
        result = subprocess.run(['/bin/bash', '-c', module_function + 'bash setup.sh ' + args],
                                cwd=addon, env=env, text=True, capture_output=True)
        assert result.returncode == 73, (result.stdout, result.stderr)
        assert 'REACHED_ORIGINAL_ENVIRONMENT_VALIDATION' in result.stdout
        assert 'LOGIN_PYTHON_USED' not in result.stderr
    assert json.loads((addon / 'source_location.json').read_text())['bundle'] == str(parent)

    # Later login shells and Slurm jobs source the same activation function.
    result = subprocess.run(['/bin/bash', '-c', module_function + '''
source setup.sh --activate && python -c 'import os; assert os.environ["VIRTUAL_ENV"] == os.environ["RCC_SOURCE_BUNDLE"] + "/.venv"; print("ACTIVATED")'
'''], cwd=addon, env=env, text=True, capture_output=True)
    assert result.returncode == 0 and 'ACTIVATED' in result.stdout, result.stderr

    # A failed module load must stop before any Python runs.
    result = subprocess.run(['/bin/bash', '-c', '''
module() { return 42; }; export -f module
bash setup.sh ''' + shlex.quote(str(parent))],
                            cwd=addon, env=env, text=True, capture_output=True)
    assert result.returncode == 42 and 'LOGIN_PYTHON_USED' not in result.stderr

print('PASS: fresh-login setup (explicit/default parent), sourced activation, paths with spaces, and module-load failure; no login Python used.')
