"""Offline reproduction of the Laughlin torus submission and audit."""
import argparse
from hashlib import sha256
import os
import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parent


def check_snapshots():
    root = ROOT
    entries = (root / 'SNAPSHOTS.sha256').read_text(encoding='utf-8').splitlines()
    for line in entries:
        expected, name = line.split('  ', 1)
        path = root / name
        if not path.is_file() or sha256(path.read_bytes()).hexdigest() != expected:
            raise SystemExit(f'Missing or modified snapshot file: {name}')
    print(f'Checked {len(entries)} files against the two original snapshots.')


def run(*args, cwd=ROOT):
    print('\n>>>', *args, flush=True)
    subprocess.run(args, cwd=cwd, check=True)


def check(program, *args):
    run(sys.executable, '-B', program, *args)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode', nargs='?', default='core', choices=(
        'hashes', 'core', 'independent', 'diagnostics', 'all', 'pdf'))
    mode = parser.parse_args().mode
    if sys.version_info < (3, 9) or not __debug__:
        raise SystemExit('Use Python 3.9 or later with assertions enabled.')
    for var in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS',
                'VECLIB_MAXIMUM_THREADS'):
        os.environ[var] = '1'
    os.environ['MKL_THREADING_LAYER'] = 'SEQUENTIAL'
    check_snapshots()
    check('submission/replay.py', 'hashes')
    if mode in ('core', 'all'):
        check('submission/replay.py', 'exact')
        check('review/threshold.py')
        check('review/cylinder_reserves.py')
    if mode in ('independent', 'all'):
        check('review/spectator_check.py')
    if mode in ('diagnostics', 'all'):
        check('submission/replay.py', 'diagnostics')
        check('review/cylinder_fields.py', 'submission/inputs/fermionic_v1/cylinder')
        check('review/fusion_check.py')
        check('review/landau_test.py')
    if mode == 'pdf':
        (ROOT / 'build').mkdir(exist_ok=True)
        for _ in range(2):
            run('pdflatex', '-no-shell-escape', '-halt-on-error',
                '-interaction=nonstopmode', '-output-directory=../build',
                'audit.tex', cwd=ROOT / 'review')
        print('Rebuilt build/audit.pdf')
    print('\nCompleted', mode)


if __name__ == '__main__':
    main()
