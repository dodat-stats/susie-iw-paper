"""Regress the GCC math.h/Rmath.h include-order failure without a Linux host.

Default: minimal header fixture. --gcc-math-header PATH instead tests the actual
GCC compatibility header, with stub cmath declarations. This is an include-order
test, not a replacement for building the package with GCC/R on RCC.
"""
import argparse
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--gcc-math-header', type=Path)
parser.add_argument('--output', type=Path)
args = parser.parse_args()
compiler = shutil.which('clang++') or shutil.which('g++')
if compiler is None:
    raise SystemExit('A C++ compiler is required')

header = (args.gcc_math_header.read_text() if args.gcc_math_header else '''
#ifndef _GLIBCXX_MATH_H
#define _GLIBCXX_MATH_H 1
#include <cmath>
using std::beta;
#endif
''')
declarations = sorted(set(re.findall(r'using std::(\w+);', header)))
assert 'beta' in declarations
outcomes = {}
with tempfile.TemporaryDirectory(prefix='v6-math-header-') as folder:
    root = Path(folder)
    (root/'math.h').write_text(header)
    # These stubs isolate macro expansion and header guards from library ABI.
    (root/'cmath').write_text(
        '#pragma once\n#define _GLIBCXX_USE_STD_SPEC_FUNCS 1\nnamespace std {\n'
        + '\n'.join('void ' + name + '();' for name in declarations) + '\n}\n')
    (root/'Rmath.h').write_text(
        '#pragma once\n#include <cmath>\n#define beta Rf_beta\nvoid beta();\n')
    source = root/'case.cpp'
    source.write_text('#include <Rmath.h>\n#include <math.h>\nvoid check() { beta(); }\n')
    for preload in (None, 'cmath', 'math.h'):
        command = [compiler, '-std=c++17', '-fsyntax-only', '-I', str(root)]
        if preload:
            command += ['-include', preload]
        command += [str(source)]
        result = subprocess.run(command, text=True, capture_output=True)
        label = preload or 'none'
        outcomes[label] = {
            'returncode': result.returncode,
            'diagnostic': result.stderr.replace(str(root), '<temporary-directory>')}
        if preload == 'math.h':
            assert result.returncode == 0, result.stderr
        else:
            assert result.returncode != 0 and 'Rf_beta' in result.stderr, result.stderr

report = {
    'scope': 'Header include-order regression; cmath declarations are stubs.',
    'header': 'GCC 8.5.0 math.h' if args.gcc_math_header else 'minimal fixture',
    'header_sha256': hashlib.sha256(header.encode()).hexdigest(),
    'compiler': subprocess.check_output([compiler, '--version'], text=True).splitlines()[0],
    'outcomes': outcomes,
}
if args.output:
    args.output.write_text(json.dumps(report, indent=2) + '\n')
print('PASS: no preload and cmath reproduce the Rf_beta error; math.h compiles.')
