"""Junior crevasse in OpenFOAM: a river, a levee with a hole in it, and a vessel trying to fill the hole.

python junior.py build FOLDER            mesh and a start with still land water, for the open gap
python junior.py run FOLDER --end 120    run it (two cores)
python junior.py try FOLDER NAME --from OPEN   start one closing attempt from a finished open run

Needs OpenFOAM v1912 and the library in freeVessel (wmake libso freeVessel).
"""
import argparse
import json
import re
import shutil
import subprocess
from pathlib import Path

import numpy as np

import scene as S

HERE = Path(__file__).resolve().parent
KN = 1e3

# Sizes in metres. Inspector: Design 1022 ("Hog Island A"), 390 ft by 54 ft by 32 ft; light, as she was empty and bound for sea (guess).
# Barge: lower Mississippi government barge, 230 x 45 x 11 ft. Tug: a typical harbour tug of the day (guess).
SHIP = dict(length=118.9, beam=16.5, depth=9.75, bow=22., stern=26., bilge=1.8, rake=3., light=3.5, block=.74)
BARGE = dict(length=70.1, beam=13.7, depth=3.35, bow=7., stern=7., bilge=.6, rake=3., light=2.4, block=.9)
TUG = dict(length=26., beam=6.6, depth=3.9, bow=8., stern=7., bilge=1.1, rake=1.2, light=2.7, block=.55)

# goal and start: x, y, heading in degrees (0 points downstream, 180 upstream, -90 at the land). push and ahead in newtons, turn in newton metres.
TRIES = {
    'open': dict(vessel=SHIP, present=False, end=150),
    'inspector': dict(vessel=SHIP, title='The Inspector, as it happened', start=(-3., 56., -90.), goal=(-3., 52., -90.), push=[(0, 0)], turn=[(0, 0)], ahead=[(0, 400 * KN), (60, 400 * KN), (62, 0)], hold=8., end=260),
    'swung': dict(vessel=SHIP, title='The Inspector, with banks that give way', start=(-3., 56., -90.), goal=(-3., 52., -90.), push=[(0, 0)], turn=[(0, 0)], ahead=[(0, 400 * KN), (40, 400 * KN), (42, 0)], hold=8., soil=(1.5e4, .08), end=260),
    'dug': dict(vessel=SHIP, title='The Inspector in ground that washes away', start=(0., 43., -90.), goal=(0., 43., -90.), push=[(0, 0)], turn=[(0, 0)], ahead=[(0, 400 * KN), (68, 400 * KN), (70, 0)], hold=12., gap=(-64, 64), end=390),
    'bare': dict(vessel=SHIP, present=False, gap=(-64, 64), end=390),
    'scuttled': dict(vessel=SHIP, title='The ship laid across the gap, then sunk', start=(8., 42., 180.), goal=[(0, (8., 16., 180.))], push=[(0, 300 * KN)], turn=[(0, 8e6)], ahead=[(0, 0)], sink=[(110, 3.5), (170, 9.)], end=260),
    'barge': dict(vessel=BARGE, title='A river barge, then sunk', start=(2., 40., 180.), goal=[(0, (2., 8., 180.))], push=[(0, 120 * KN)], turn=[(0, 2e6)], ahead=[(0, 0)], sink=[(100, 2.4), (150, 6.5)], end=220),
    'tug': dict(vessel=TUG, title='A harbor tug', bob=.8, start=(-30., 46., 20.), goal=[(0, (0., 14., 180.))], push=[(0, 60 * KN)], turn=[(0, 3e5)], ahead=[(0, 0)], end=120),
}

HEAD = 'FoamFile {{ version 2.0; format ascii; class {}; object {}; }}\n'
LAND_P, AIR, WATER, G = S.LAND_WATER, 1.2, 1000., 9.81


def put(folder, name, text, kind='dictionary'):
    f = Path(folder) / name; f.parent.mkdir(parents=True, exist_ok=True); f.write_text(HEAD.format(kind, f.name) + text)


def sh(folder, *cmd, log=None):
    with open(Path(folder) / (log or f'log.{cmd[0]}'), 'w') as f:
        r = subprocess.run(cmd, cwd=folder, stdout=f, stderr=subprocess.STDOUT)
    if r.returncode: raise SystemExit(f'{" ".join(map(str, cmd))} failed, see {f.name}')


GROUNDS = {'hole': S.height, 'notch': S.notch}


def mesh(folder, cell, mobile=None, deep=-11.5, oval=(66., 42., -8.)):
    """mobile: name of the starting ground that may wash away. The mesh then reaches down to the floor and the soil fills its cells."""
    (x0, y0), (x1, y1), z1 = S.LOW, S.HIGH, 3.5; nx = round((x1 - x0) / cell); ny0, ny1 = round(-y0 / cell), round(y1 / cell); y1 = ny1 * cell if abs(ny1 * cell - y1) < 1.5 else y1; nz = round((z1 - min(-15.5, deep - 1.6)) / (.4 * cell)); z0 = z1 - .4 * cell * nz
    v = ' '.join(f'({x} {y} {z})' for z in (z0, z1) for y in (y0, 0, y1) for x in (x0, x1)); i = lambda a, b, c: c * 6 + b * 2 + a
    hexa = lambda b, n: f'hex ({i(0, b, 0)} {i(1, b, 0)} {i(1, b + 1, 0)} {i(0, b + 1, 0)} {i(0, b, 1)} {i(1, b, 1)} {i(1, b + 1, 1)} {i(0, b + 1, 1)}) ({nx} {n} {nz}) simpleGrading (1 1 1)'
    q = lambda *c: '(' + ' '.join(str(i(*k)) for k in c) + ')'; patch = lambda n, *f: f'{n} {{ type patch; faces ({" ".join(f)}); }}'; side = lambda a, b: q((a, b, 0), (a, b, 1), (a, b + 1, 1), (a, b + 1, 0)); flat = lambda b, c: q((0, b, c), (1, b, c), (1, b + 1, c), (0, b + 1, c))
    put(folder, 'system/blockMeshDict', f'''scale 1; vertices ({v}); blocks ({hexa(0, ny0)} {hexa(1, ny1)}); edges (); mergePatchPairs ();
boundary ({patch('upRiver', side(0, 1))} {patch('upLand', side(0, 0))} {patch('down', side(1, 0), side(1, 1))} {patch('landSide', q((0, 0, 0), (1, 0, 0), (1, 0, 1), (0, 0, 1)))}
{patch('riverSide', q((0, 2, 0), (0, 2, 1), (1, 2, 1), (1, 2, 0)))} {patch('top', flat(0, 1), flat(1, 1))} {patch('deep', flat(0, 0), flat(1, 0))});''')
    (Path(folder) / 'constant/triSurface').mkdir(parents=True, exist_ok=True); ground = GROUNDS[mobile or 'hole']; under = (lambda x, y: S.floor(x, y, ground, deep, oval)) if mobile else ground; S.stl(Path(folder) / 'constant/triSurface/ground.stl', height=under); S.grid(Path(folder) / 'constant/ground.dat', height=ground); near = f'({-oval[0] - 2} {oval[2] - oval[1] - 1} {max(deep + 1.8, -12.5)}); max ({oval[0] + 6} {oval[2] + oval[1] + 1} 1.6)' if mobile else '(-46 -42 -7.2); max (136 36 1.6)'
    if mobile: S.grid(Path(folder) / 'constant/floor.dat', height=under)
    put(folder, 'system/snappyHexMeshDict', '''castellatedMesh true; snap true; addLayers false;
geometry { ground.stl { type triSurfaceMesh; name ground; } near { type searchableBox; min NEAR; } }
castellatedMeshControls { maxLocalCells 2000000; maxGlobalCells 3000000; minRefinementCells 0; nCellsBetweenLevels 2; features (); refinementSurfaces { ground { level (0 0); patchInfo { type wall; } } }
 resolveFeatureAngle 60; refinementRegions { near { mode inside; levels ((1e15 1)); } } locationInMesh (3.13 60.37 1.07); allowFreeStandingZoneFaces true; }
snapControls { nSmoothPatch 3; tolerance 2.0; nSolveIter 40; nRelaxIter 5; nFeatureSnapIter 0; }
addLayersControls { relativeSizes true; layers {} expansionRatio 1; finalLayerThickness .3; minThickness .1; nGrow 0; featureAngle 60; nRelaxIter 3; nSmoothSurfaceNormals 1; nSmoothNormals 3; nSmoothThickness 10; maxFaceThicknessRatio .5; maxThicknessToMedialRatio .3; minMedianAxisAngle 90; nBufferCellsNoExtrude 0; nLayerIter 50; }
meshQualityControls { maxNonOrtho 65; maxBoundarySkewness 20; maxInternalSkewness 4; maxConcave 80; minVol 1e-13; minTetQuality -1e30; minArea -1; minTwist .02; minDeterminant .001; minFaceWeight .05; minVolRatio .01; minTriangleTwist -1; nSmoothScale 4; errorReduction .75; }
writeFlags (); mergeTolerance 1e-6;'''.replace('NEAR', near))


def numbers(text):
    return np.array(text.replace('(', ' ').replace(')', ' ').split(), float)


def centres(folder):
    """Cell centres and the face centres of each patch, from the mesh files."""
    d = Path(folder) / 'constant/polyMesh'; body = lambda n: re.search(r'\n\d+\s*\n\((.*)\)', (d / n).read_text(), re.S).group(1)
    P = numbers(body('points')).reshape(-1, 3); own = numbers(body('owner')).astype(int); nei = numbers(body('neighbour')).astype(int); raw = re.findall(r'(\d+)\(([^)]*)\)', body('faces')); k = np.array([int(a) for a, _ in raw]); v = np.array(' '.join(b for _, b in raw).split(), int); at = np.concatenate([[0], np.cumsum(k)[:-1]])
    F = np.add.reduceat(P[v], at) / k[:, None]; n = max(own.max(), nei.max()) + 1; box = np.full((2, n, 3), 1e9); box[1] *= -1
    for who, f in ((own, slice(None)), (nei, slice(0, len(nei)))):
        face = np.repeat(np.arange(len(k)), k); keep = face < len(who); np.minimum.at(box[0], who[face[keep]], P[v[keep]]); np.maximum.at(box[1], who[face[keep]], P[v[keep]])
    b = re.findall(r'\n    (\w+)\n    \{.*?nFaces\s+(\d+);.*?startFace\s+(\d+);', (d / 'boundary').read_text(), re.S); return box.mean(0), {a: F[int(s):int(s) + int(m)] for a, m, s in b}


def field(a):
    return f'nonuniform List<{"scalar" if a.ndim == 1 else "vector"}> {len(a)}\n(\n' + '\n'.join((f'{v:.6g}' for v in a) if a.ndim == 1 else (f'({u:.5g} {v:.5g} {w:.5g})' for u, v, w in a)) + '\n)'


def start(folder, ground=S.height):
    """Still water on the land, a flowing river, and the levee line between them."""
    inside, patch = centres(folder)
    land = lambda p: p[:, 1] < S.line(p[:, 0]); level = lambda p: np.where(land(p), S.LAND_WATER, S.RIVER); thick = .4
    wet = lambda p: np.clip((level(p) - p[:, 2]) / thick + .5, 0, 1)
    def speed(p):
        h = ground(p[:, 0], p[:, 1]); d = np.maximum(-h, .05); up = np.clip((p[:, 2] - h) / d, 0, 1); u = np.where(land(p), 0, 2.2 * np.minimum(d / 14, 1) ** .6 * 1.14 * up ** (1 / 7)) * (wet(p) > .5); return np.stack([u, 0 * u, 0 * u], 1)
    pressure = lambda p: np.where(wet(p) > .5, WATER, AIR) * G * level(p)
    rest = lambda p: np.where(wet(p) > .5, WATER * G * (level(p) - p[:, 2]), 0)       # pressure of still water; water coming in pays for its speed
    def write(name, kind, dims, internal, **b): put(folder, f'0/{name}', f'dimensions {dims}; internalField {internal};\nboundaryField {{\n' + '\n'.join(f'{k} {{ {v} }}' for k, v in b.items()) + '\n}', kind)
    ends = ('down', 'landSide'); same = 'type zeroGradient;'
    write('alpha.water', 'volScalarField', '[0 0 0 0 0 0 0]', field(wet(inside)), ground=same, riverSide=same, upLand=same, deep=same, top='type inletOutlet; inletValue uniform 0; value uniform 0;', upRiver=f'type fixedValue; value {field(wet(patch["upRiver"]))};', **{k: f'type inletOutlet; inletValue {field(wet(patch[k]))}; value {field(wet(patch[k]))};' for k in ends})
    write('U', 'volVectorField', '[0 1 -1 0 0 0 0]', field(speed(inside)), ground='type fixedValue; value uniform (0 0 0);', riverSide='type slip;', upLand='type slip;', deep='type slip;', top='type pressureInletOutletVelocity; value uniform (0 0 0);', upRiver=f'type fixedValue; value {field(speed(patch["upRiver"]))};', **{k: 'type pressureInletOutletVelocity; value uniform (0 0 0);' for k in ends})
    flux = 'type fixedFluxPressure; value uniform 0;'
    write('p_rgh', 'volScalarField', '[1 -1 -2 0 0 0 0]', field(pressure(inside)), ground=flux, riverSide=flux, upLand=flux, deep=flux, upRiver=flux, top='type totalPressure; p0 uniform 0; value uniform 0;', **{k: f'type prghTotalPressure; p0 {field(rest(patch[k]))}; value {field(pressure(patch[k]))};' for k in ends})
    write('nut', 'volScalarField', '[0 2 -1 0 0 0 0]', 'uniform 1e-3', ground='type nutUSpaldingWallFunction; value uniform 0;', **{k: 'type calculated; value uniform 0;' for k in ('riverSide', 'upLand', 'deep', 'upRiver', 'top', *ends)})


def series(v, kind='scalar'):
    """A value, or (time, value) pairs, as an OpenFOAM table."""
    w = lambda a: f'({" ".join(map(str, a))})' if kind == 'vector' else str(a)
    if not (isinstance(v, list)): v = [(0, v)]
    return 'table (' + ' '.join(f'({t} {w(a)})' for t, a in [*v, (1e6, v[-1][1])]) + ')'


# Erosion: mm an hour per pascal (4.55 is the middle value for silt in the Corps table), how much faster the ground changes than in reality,
# the stress below which nothing moves (Pa), the steepest bank that stands (rise over run), and when it may begin (s)
WEAR = dict(erodibility=4.55, speedUp=540., threshold=5., steepest=1., erodeFrom=70.)


def vessel(folder, name, t0=0., smear=.9, wear=None, every=1, grid=1.25):
    """The fvOptions file: the vessel, its plan, and a cap on stray air jets."""
    c = TRIES[name]; v = c['vessel']; later = lambda s: [(t + t0, a) for t, a in s] if isinstance(s, list) else s; mass = WATER * v['length'] * v['beam'] * v['light'] * v['block']; on = c.get('present', True)
    extra = '' if wear is None else f' floor "{Path(folder).resolve()}/constant/floor.dat"; ' + ' '.join(f'{k} {v};' for k, v in {**WEAR, **wear}.items())
    put(folder, 'constant/fvOptions', f'''vessel
{{ type freeVessel; active yes; selectionMode all; present {'true' if on else 'false'}; length {v['length']}; beam {v['beam']}; depth {v['depth']}; bow {v['bow']}; stern {v['stern']}; bilge {v['bilge']}; rake {v['rake']};
  mass {mass:.0f}; smear {smear}; release {t0 + c.get('hold', 0.)}; start ({' '.join(map(str, c.get('start', (0, 0, 0))))}); ground "{Path(folder).resolve()}/constant/ground.dat"; sinkSpeed {c.get('bob', .1)}; followWater {'true' if 'bob' in c else 'false'}; stiffness {c.get('soil', (1.5e5, .35))[0]}; friction {c.get('soil', (1.5e5, .35))[1]};
  draft {series(later([(0, v['light'])] + [s for s in c.get('sink', [])]))}; push {series(later(c.get('push', 0.)))}; turn {series(later(c.get('turn', 0.)))}; ahead {series(later(c.get('ahead', 0.)))};
  goal {series(later(c.get('goal', (0, 0, 0))), 'vector')}; gapY -9; gapLow {c.get('gap', (-40, 24))[0]}; gapHigh {c.get('gap', (-40, 24))[1]}; gapThick 2.5; mapEvery {every}; mapCell {grid};{extra} }}''')


def control(folder, end, dt=.02, keep=30., begin='latestTime', courant=1., form='binary'):
    """Time steps. The films and the numbers come from the vessel library, which saves its own maps."""
    put(folder, 'system/controlDict', f'''application interFoam; startFrom {begin}; startTime 0; stopAt endTime; endTime {end}; deltaT {dt}; writeControl adjustableRunTime; writeInterval {keep}; purgeWrite 2; writeFormat {form}; writePrecision 8; timeFormat general; timePrecision 7; runTimeModifiable no;
adjustTimeStep yes; maxCo {courant}; maxAlphaCo {courant}; maxDeltaT .25; libs ("libfreeVessel.so");''')


def numerics(folder):
    put(folder, 'system/fvSchemes', '''ddtSchemes { default Euler; } gradSchemes { default Gauss linear; limited cellLimited Gauss linear 1; }
divSchemes { default none; div(rhoPhi,U) Gauss linearUpwindV limited; div(phi,alpha) Gauss vanLeer; div(phirb,alpha) Gauss linear; div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear limited corrected .5; } interpolationSchemes { default linear; } snGradSchemes { default limited corrected .5; } wallDist { method meshWave; }''')
    put(folder, 'system/fvSolution', '''solvers { "alpha.water.*" { nAlphaCorr 1; nAlphaSubCycles 2; cAlpha 1; MULESCorr yes; nLimiterIter 3; solver smoothSolver; smoother symGaussSeidel; tolerance 1e-7; relTol 0; }
"pcorr.*" { solver PCG; preconditioner DIC; tolerance 1e-4; relTol .01; } p_rgh { solver GAMG; smoother DIC; tolerance 1e-4; relTol .02; minIter 1; nCellsInCoarsestLevel 50; } p_rghFinal { $p_rgh; tolerance 1e-5; relTol .005; }
"U.*" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-6; relTol .05; } }
PIMPLE { momentumPredictor yes; nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; } relaxationFactors { equations { ".*" 1; } }''')
    put(folder, 'system/decomposeParDict', 'numberOfSubdomains 2; method simple; simpleCoeffs { n (2 1 1); delta 0.001; }')
    put(folder, 'constant/transportProperties', 'phases (water air); water { transportModel Newtonian; nu 1.1e-6; rho 1000; } air { transportModel Newtonian; nu 1.5e-5; rho 1.2; } sigma 0.07;')
    put(folder, 'constant/turbulenceProperties', 'simulationType LES; LES { LESModel Smagorinsky; turbulence on; printCoeffs off; delta cubeRootVol; cubeRootVolCoeffs { deltaCoeff 1; } SmagorinskyCoeffs { Ck .094; Ce 1.048; } }')
    put(folder, 'constant/g', 'dimensions [0 1 -2 0 0 0 0]; value (0 0 -9.81);', 'uniformDimensionedVectorField')


def build(folder, cell=2.5, mobile=None, name='open', wear=None, deep=-11.5, oval=(66., 42., -8.), every=1):
    folder = Path(folder); shutil.rmtree(folder, ignore_errors=True); folder.mkdir(parents=True); numerics(folder); control(folder, 1, begin='startTime', form='ascii'); mesh(folder, cell, mobile, deep, oval)
    sh(folder, 'blockMesh'); sh(folder, 'snappyHexMesh', '-overwrite'); sh(folder, 'checkMesh'); (folder / '0').mkdir(exist_ok=True); start(folder, GROUNDS[mobile or 'hole']); vessel(folder, name, smear=.36 * cell, wear=({} if wear is None else wear) if mobile else None, every=every, grid=cell / 2); (folder / 'try.json').write_text(json.dumps(dict(name=name, begin=0., end=TRIES[name]['end'], mobile=mobile, wear=wear))); (folder / 'cell.json').write_text(json.dumps(dict(cell=cell, deep=deep, oval=oval)))
    print(re.findall(r'cells:\s+\d+', (folder / 'log.checkMesh').read_text()), re.findall(r'(Mesh OK|Failed \d+)', (folder / 'log.checkMesh').read_text()))


def run(folder, end, **k):
    folder = Path(folder); control(folder, end, **k)
    if not (folder / 'processor0').exists(): sh(folder, 'decomposePar', '-force')
    sh(folder, 'mpirun', '--allow-run-as-root', '-np', '2', 'interFoam', '-parallel', log=f'log.run{len(list(folder.glob("log.run*")))}')


def attempt(folder, name, source):
    """A new case that begins where the open-gap run ended, with a vessel in it."""
    folder, source = Path(folder), Path(source); shutil.rmtree(folder, ignore_errors=True); folder.mkdir(parents=True); last = max((p.name for p in (source / 'processor0').iterdir() if re.fullmatch(r'[\d.]+', p.name) and float(p.name) > 0), key=float)
    for d in ('system', 'constant', 'cell.json'): (shutil.copytree if (source / d).is_dir() else shutil.copy)(source / d, folder / d)
    for n in ('processor0', 'processor1'):
        shutil.copytree(source / n / 'constant', folder / n / 'constant'); shutil.copytree(source / n / last, folder / n / last); (folder / n / last / 'uniform/vesselState').unlink(missing_ok=True)
    cell = json.loads((folder / 'cell.json').read_text())['cell']; vessel(folder, name, float(last), smear=.36 * cell); (folder / 'try.json').write_text(json.dumps(dict(name=name, begin=float(last), end=float(last) + TRIES[name]['end']))); print(name, 'from', last)


if __name__ == '__main__':
    p = argparse.ArgumentParser(); p.add_argument('what', choices=('build', 'run', 'try')); p.add_argument('folder'); p.add_argument('name', nargs='?'); p.add_argument('--end', type=float); p.add_argument('--cell', type=float, default=2.5); p.add_argument('--from', dest='source'); p.add_argument('--courant', type=float, default=1.); p.add_argument('--mobile', choices=tuple(GROUNDS), help='let this starting ground wash away'); p.add_argument('--wear', type=json.loads, help='changes to WEAR, as JSON'); p.add_argument('--deep', type=float, default=-11.5, help='how far down the ground may wash, m'); p.add_argument('--oval', type=float, nargs=3, default=(66., 42., -8.), help='half width, half length and middle y of the ground that may wash'); p.add_argument('--every', type=float, default=1, help='seconds between maps'); a = p.parse_args()
    if a.what == 'build': build(a.folder, a.cell, a.mobile, a.name or 'open', a.wear, a.deep, a.oval, a.every)
    elif a.what == 'try': attempt(a.folder, a.name, a.source)
    else: run(a.folder, a.end or json.loads((Path(a.folder) / 'try.json').read_text())['end'], courant=a.courant)
