"""Zip one run: its setup, ship log and maps, and apart from that the mesh with the last full 3D snapshot."""
import sys, re, zipfile
from pathlib import Path
run, name = Path(sys.argv[1]), sys.argv[2]; out = Path('/tmp/pack')
def pack(f, files):
    with zipfile.ZipFile(f, 'w', zipfile.ZIP_DEFLATED, compresslevel=6) as z:
        for p in files: z.write(p, f'{name}/{p.relative_to(run)}')
    print(f.name, round(f.stat().st_size / 1e6, 1), 'MB')
setup = [p for d in ('system', 'constant') for p in (run / d).rglob('*') if p.is_file() and 'polyMesh' not in p.parts] + [p for p in run.glob('*.json')]
pack(out / f'{name}-maps.zip', sorted(setup + [p for p in (run / 'vessel').rglob('*') if p.is_file()]))
last = max((p.name for p in (run / 'processor0').iterdir() if re.fullmatch(r'[\d.]+', p.name)), key=float)
pack(out / f'{name}-last-3d.zip', sorted(p for q in run.glob('processor*') for d in ('constant', last) for p in (q / d).rglob('*') if p.is_file()))
