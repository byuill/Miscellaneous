# Run output for the 1927 crevasse models

This branch holds results only. The code and guides are on the branch `crevasse-1927`. The two share no history, so do not merge them.

## Junior (OpenFOAM v1912, `interFoam` with the `freeVessel` library)

| File | What was run |
|---|---|
| `junior-open` | The 100 ft gap, no vessel |
| `junior-inspector` | Ship bow in, firm banks that do not wash away |
| `junior-swung` | Same, soft banks (the one in the slides) |
| `junior-scuttled` | Ship laid side on, then sunk |
| `junior-barge` | River barge, then sunk |
| `junior-tug` | Harbor tug |
| `junior-bare` | Ground that washes away, 66 ft starting hole, no ship |
| `washing-ship` | Same ground and hole, with the *Inspector* bow in |
| `washing-ship-long-fine` | Finer grid, erosion sped up 270 times, deeper floor, run until she came to rest (960 s). **Use this one.** The coarser `washing-ship` runs wrongly block the water on her upstream side |
| `washing-no-ship-fine` | The same fine run with no ship, to 540 s. Use with `washing-ship-long-fine` |
| `washing-ship-fine-540x` | Fine grid with the old speed-up, to 260 s, to tell the effect of the grid from that of the speed |
| `lodged-ship-stress` | Ship in the 105 ft gap, ground held still, for bank stress |
| `washing-ship-double-speed` | The same again with erosion sped up 1080 times and not 540, as a check |

Long runs come in pieces (`setup-and-ship-log`, `maps-1of3` ..., `last-3d-processor0` and `1`): unzip them all in one place. `*-maps.zip` has the case setup, the ship's log and one map a second. `*-last-3d.zip` has the mesh and the last full 3D flow, split over two processors; unzip both into one folder to carry a run on (`python junior.py run FOLDER --end SECONDS`). Full 3D flow at earlier times was not kept.

- **Ship log** `vessel/vessel-*.dat`: plain text, the first line names the columns. Metres, seconds, newtons, degrees.
- **Maps** `vessel/maps/<second>.bin`: read with `view.load(file)` in `Junior-Crevasse/view.py`. Water height, surface speed x and y, speed near the bed x and y. Runs where the ground can change also have ground height and bed stress (hundreds of pascals).

## Caernarvon (`Crevasse-1927/splay.py`, `fine.py`, `futures.py`)

| File | What was run |
|---|---|
| `caernarvon-100m.zip` | 80 days of 1927 on 100 m squares |
| `caernarvon-20m.zip` | 80 days of 1927 on 20 m squares |
| `caernarvon-2011-*.zip` | 1927 to 2011: breach left alone, closed, kept open |

Unzipped folders open with `splay.result(folder)` or `fine.result(folder)`. `every-2-days/day-*.npy` are film frames thinned from twice a day, at half precision: water depth, speed x and y, new mud (kg/m2).

## Films and slides, Rip rap

`Films-and-slides/` has the full-size films and the PowerPoint. Of the erosion films, use the two ending in `-long`; `junior-scour.mp4` and `junior-scour-no-ship.mp4` are from the older, coarser grid. Google Drive holds smaller copies of the films and a PDF of the slides.
`Rip-rap/riprap-last-3d.zip` has the mesh and last 3D state (0.72 s) of the rip rap patch (OpenFOAM with moving rocks). Its setup and the path of every rock are in Drive.

`pack_junior.py` and `pack_caernarvon.py` made these files.
