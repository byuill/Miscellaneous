"""Zip a long run in pieces under GitHub's 100 MB limit: python pack_big.py RUN NAME OUT"""
import re, sys, zipfile
from pathlib import Path
run, name, out = Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3])
def pack(tag, files):
    f = out / f'{name}-{tag}.zip'
    with zipfile.ZipFile(f, 'w', zipfile.ZIP_DEFLATED, compresslevel=6) as z:
        for p in files: z.write(p, f'{name}/{p.relative_to(run)}')
    print(f.name, round(f.stat().st_size / 1e6, 1), 'MB')
setup = [p for d in ('system', 'constant') for p in (run / d).rglob('*') if p.is_file() and 'polyMesh' not in p.parts] + list(run.glob('*.json')) + list((run / 'vessel').glob('*.dat'))
M = sorted((run / 'vessel/maps').glob('*.bin')); n = max(1, -(-len(M) // 200)); pack('setup-and-ship-log', sorted(setup))
for i in range(n): pack(f'maps-{i + 1}of{n}', M[i::n])
last = max((p.name for p in (run / 'processor0').iterdir() if re.fullmatch(r'[\d.]+', p.name)), key=float); g = run / 'vessel' / f'ground-{last}.bin'
for q in sorted(run.glob('processor*')): pack(f'last-3d-{q.name}', sorted(p for d in ('constant', last) for p in (q / d).rglob('*') if p.is_file()) + [g])
