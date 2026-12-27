"""Verify v29 reference files, rerun the manuscript code, and compare outputs."""
import argparse
import csv
import hashlib
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
REF = ROOT / 'numerics'
PLOTS = ['placement.pdf', 'trajectories.pdf', 'caps.pdf', 'selection.pdf']
CSVS = ['placement.csv', 'trajectories.csv', 'caps.csv', 'selection.csv',
        'returns.csv', 'one_marker_selection.csv']


def verify_sources():
    files = []
    for line in (ROOT / 'SHA256SUMS').read_text(encoding='ascii').splitlines():
        checksum, path = line.split('  ', 1)
        src = ROOT / path
        if src.parent != REF or src.is_symlink() or not src.is_file():
            raise ValueError(f'Missing or invalid reference file: {path}')
        if hashlib.sha256(src.read_bytes()).hexdigest() != checksum:
            raise ValueError(f'Checksum mismatch: {path}')
        files.append(src)
    if len(set(files)) != 30 or len(files) != 30:
        raise ValueError('Expected the 30 v29 files')
    print('Verified SHA-256 for all 30 v29 files.', flush=True)
    return files


def compare_csv(ref, out, strict):
    def read_csv(file):
        with file.open(newline='', encoding='utf-8') as f:
            return list(csv.reader(f))
    old, new = read_csv(ref), read_csv(out)
    if not old or not new or old[0] != new[0] or len(old) != len(new):
        raise ValueError(f'Header or row count differs: {ref.name}')
    for i, (a, b) in enumerate(zip(old[1:], new[1:]), 2):
        if len(a) != len(old[0]) or len(b) != len(a):
            raise ValueError(f'Column count differs: {ref.name} row {i}')
        for key, x, y in zip(old[0], a, b):
            x, y = float(x), float(y)
            if not (math.isfinite(x) and math.isfinite(y)
                    and math.isclose(x, y, rel_tol=1e-9, abs_tol=1e-9)):
                raise ValueError(f'{ref.name} row {i}, {key}: {x} vs {y}')
    same = ref.read_bytes() == out.read_bytes()
    if strict and not same:
        raise ValueError(f'Nonidentical bytes: {ref.name}')
    label = 'identical bytes' if same else 'within numeric tolerances'
    print(f'{ref.name}: {len(new)-1} rows, {label}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check-only', action='store_true', help='Check the reference files and stop.')
    parser.add_argument('--strict', action='store_true', help='Require byte-identical CSVs and Poisson values.')
    args = parser.parse_args()
    files = verify_sources()
    if args.check_only:
        return
    if sys.flags.optimize or os.environ.get('PYTHONOPTIMIZE', '') not in ('', '0'):
        raise ValueError('Run with Python assertions enabled.')
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        for f in files:
            if f.name not in CSVS + ['poisson-values.txt']:
                shutil.copyfile(f, work / f.name)
        subprocess.run([sys.executable, 'reproduce.py'], cwd=work, check=True,
                       env=dict(os.environ, PYTHONDONTWRITEBYTECODE='1'))
        for name in CSVS:
            compare_csv(REF/name, work/name, args.strict)
        ref, out = REF/'poisson-values.txt', work/'poisson-values.txt'
        if ref.read_text().splitlines() != out.read_text().splitlines() or (
                args.strict and ref.read_bytes() != out.read_bytes()):
            raise ValueError('Different Poisson values')
        for name in PLOTS:
            data = (work/name).read_bytes()
            if not data.startswith(b'%PDF-') or not data.rstrip().endswith(b'%%EOF'):
                raise ValueError(f'Invalid plot file: {name}')
        dest = ROOT / 'build'
        dest.mkdir(exist_ok=True)
        for name in CSVS + ['poisson-values.txt'] + PLOTS:
            shutil.copyfile(work/name, dest/name)
        print('Passed. Six tables, Poisson values and four plots are in build/.')


if __name__ == '__main__':
    main()
