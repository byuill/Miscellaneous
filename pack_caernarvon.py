"""Zip a Caernarvon run: everything small, the end state in full, and the film frames thinned to one every two days at half precision."""
import sys, json, zipfile, io
from pathlib import Path
import numpy as np
sys.path.insert(0, '/home/claude/miscellaneous/Crevasse-1927')
import splay
run, name = Path(sys.argv[1]), sys.argv[2]; out = Path('/tmp/pack') / f'{name}.zip'
with zipfile.ZipFile(out, 'w', zipfile.ZIP_DEFLATED, compresslevel=6) as z:
    for p in sorted(run.iterdir()):
        if p.is_file() and p.name not in ('out.frames', 'out.state'): z.write(p, f'{name}/{p.name}')
    if (run / 'out.frames').exists() and len(sys.argv) > 3:
        step, last = float(sys.argv[3]), -1e9
        for f in splay.frames(run):
            if f['day'] - last < step - 1e-6: continue
            last = f['day']; b = io.BytesIO(); m = np.asarray(f['mud']); np.save(b, np.stack([f['h'], f['u'], f['v'], m if m.ndim == 2 else m.sum(0)]).astype('f2')); z.writestr(f'{name}/every-{step:g}-days/day-{last:07.2f}.npy', b.getvalue())
print(out.name, round(out.stat().st_size / 1e6, 1), 'MB')
