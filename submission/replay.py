#!/usr/bin/env python3
"""Offline replay for the torus audit. Writes no files. Python 3.9+."""
import argparse
import hashlib
import os
from pathlib import Path
import subprocess
import sys

ROOT=Path(__file__).resolve().parent
B='inputs/bosonic_v0/cylinder/'
F='inputs/fermionic_v1/cylinder/'
A='inputs/fermionic_v1/cylinder_zero_mode/'

def manifest(name):
    path=ROOT/name
    count=0
    for line in path.read_text(encoding='utf-8').splitlines():
        expected,rel=line.split('  ',1)
        file=path.parent/rel
        if hashlib.sha256(file.read_bytes()).hexdigest()!=expected:
            raise RuntimeError('Checksum mismatch for '+rel)
        count+=1
    print(name, count, 'files verified', flush=True)

def run(name,*args,record=None):
    path=ROOT/name
    print('\n>>>',name,*args,flush=True)
    r=subprocess.run([sys.executable,'-B','-E',path.name,*args],
                     cwd=path.parent,stdout=subprocess.PIPE)
    sys.stdout.buffer.write(r.stdout)
    sys.stdout.flush()
    r.check_returncode()
    if record:
        raw=(ROOT/record).read_bytes()
        if raw.replace(b'\r\n',b'\n')!=r.stdout.replace(b'\r\n',b'\n'):
            raise RuntimeError('Output differs from '+record+' (check Python version and line endings)')
        print('Output matches',record,flush=True)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('mode',nargs='?',default='exact',
        choices=['hashes','torus','inputs','exact','diagnostics','all'])
    mode=ap.parse_args().mode
    if sys.version_info<(3,9) or not __debug__:
        sys.exit('Use Python 3.9+ with assertions enabled.')
    print('Python',sys.version.split()[0],flush=True)
    if mode=='hashes':
        manifest('SHA256SUMS')
    for folder in (B,F,A):
        manifest(folder+'SOURCE_SHA256SUMS')
    if mode in ('torus','exact','all'):
        print('\nExact torus arithmetic and finite counts')
        run('checks/verify_torus.py')
        run('checks/check_rows.py')
        run('checks/check_counts.py')
    if mode in ('inputs','exact','all'):
        print('\nUpstream finite checks for the two cylinder inputs')
        run(F+'independent/tables.py')
        run(F+'independent/quartet_rows.py',record=F+'independent/quartet_rows.log')
        run(F+'verify.py',record=F+'verification.txt')
        run(A+'verify.py')
        run(B+'verify.py',record=B+'verification.txt')
    if mode in ('diagnostics','all'):
        # Avoid OpenMP shared-memory requirements in restricted runtimes.
        # These settings affect only this replay and its child processes.
        for name in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
            os.environ[name]='1'
        os.environ['MKL_THREADING_LAYER']='SEQUENTIAL'
        print('\nDiagnostics only. No uniform conclusion follows from these tests.',flush=True)
        from importlib.metadata import version
        print('NumPy',version('numpy'),'SciPy',version('scipy'))
        run('checks/check_transfer.py')
        run('checks/check_star.py')
        run('inputs/brief_probe.py')
        run('checks/verify_torus.py','--diagnostic')
        run(F+'independent/new_audit.py','../fermion_cylinder.tex','148')
    print('\nCompleted',mode,flush=True)

if __name__=='__main__':
    main()
