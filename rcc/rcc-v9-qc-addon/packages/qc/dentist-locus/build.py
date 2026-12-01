#!/usr/bin/env python3
"""Compile the pinned whole-locus DENTIST adapter on the destination computer."""
from pathlib import Path
import hashlib
import json
import os
import platform
import shlex
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
DEPS = ROOT.parent
PIN = '2fefddb1bbee19896a30bf56229603561ea1dba8'


def r_include(package):
    path = subprocess.check_output(['Rscript', '--vanilla', '-e',
        f'cat(system.file("include", package="{package}"))'], text=True).strip()
    if not path or not Path(path).is_dir():
        raise SystemExit(f'Install the R package {package} first (setup/install.R).')
    return Path(path)


def main():
    vendor = DEPS / 'vendor/DENTIST'
    if (vendor/'UPSTREAM_COMMIT').read_text().strip() != PIN:
        raise SystemExit('Unexpected DENTIST source revision')
    build = ROOT/'build'
    src = build/'DENTIST'
    shutil.copytree(vendor, src, dirs_exist_ok=True)
    datatype = src/'main/dataTypeDef.h'
    datatype.write_text(datatype.read_text().replace('#include <mkl.h>', '// Use Eigen native kernels; no MKL dependency.'))
    bfile = src/'main/bfileOperations.cpp'
    bfile.write_text(bfile.read_text().replace('(size_t) (pow( 2 , (sizeof(dataType) * 8) ))',
                                             '(size_t(1) << (sizeof(dataType) * 8))'))
    # These two compilation changes do not alter the numerical algorithm.
    mac = platform.system() == 'Darwin'
    compiler = shlex.split(os.environ.get('CXX', 'clang++' if mac else 'g++'))
    prefix = Path(os.environ.get('DENTIST_OPENMP_PREFIX',os.environ.get('CONDA_PREFIX',sys.prefix)))
    flags = ['-O3','-std=c++14','-DUSEDOUBLE','-Dfseeko64=fseeko',
        '-DNDEBUG','-DEIGEN_NO_DEBUG','-Wno-deprecated-declarations']
    link = ['-lz']
    if mac:
        if not (prefix/'include/omp.h').exists():
            raise SystemExit('Activate the conda environment with llvm-openmp, or set DENTIST_OPENMP_PREFIX.')
        flags += ['-Xpreprocessor','-fopenmp','-Wno-non-pod-varargs','-I'+str(prefix/'include')]
        link += ['-L'+str(prefix/'lib'),'-Wl,-rpath,'+str(prefix/'lib'),'-lomp']
    else:
        flags += ['-fopenmp']
        link += ['-fopenmp']
    flags += ['-I'+str(p) for p in [r_include('BH'),r_include('RcppEigen'),src,src/'main',src/'main/stats']]
    sources = [ROOT/'dentist-locus.cpp', *[src/name for name in [
        'main/bfileOperations.cpp','main/storage.cpp','main/fastIO.cpp',
        'main/getGeno.cpp','main/inversion.cpp','main/stats/dcdflib.cpp']]]
    objects = []
    for source in sources:
        obj = build/(source.stem+'.o')
        print('Compiling',source.name,flush=True)
        subprocess.run([*compiler,*flags,'-c',str(source),'-o',str(obj)],check=True)
        objects.append(str(obj))
    (ROOT/'bin').mkdir(exist_ok=True)
    binary = ROOT/'bin/dentist-locus'
    subprocess.run([*compiler,*objects,*link,'-o',str(binary)],check=True)
    if mac:
        # The R-project libomp archive embeds /usr/local/lib as its install
        # name. Keep a private installation private; do not require sudo.
        subprocess.run(['install_name_tool','-change','/usr/local/lib/libomp.dylib',
                        str(prefix/'lib/libomp.dylib'),str(binary)],check=True)
    provenance = dict(upstream_commit=PIN,flags=flags,link_flags=link,
        compiler=subprocess.check_output([*compiler,'--version'],text=True),
        sha256={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest()
          for p in [ROOT/'dentist-locus.cpp',ROOT/'dentist-locus.R',Path(__file__).resolve(),
                    src/'invoker.h',src/'main/inversion.cpp',src/'main/storage.cpp',binary]})
    (ROOT/'build-manifest.json').write_text(json.dumps(provenance,indent=2)+'\n')
    print('Built',binary)

if __name__=='__main__':
    main()
