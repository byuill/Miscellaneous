# River and crevasses: water level against levee height

A fast model of the lowermost Mississippi, from the Gulf to Red River Landing (302 miles). Put crevasses anywhere, in any number and size, and see the water surface along the whole river. One case takes about a second.

![Summary](figures/crevasse-location.png)

## What it says

For a flood of 1,500,000 ft³/s with the spillways shut, on today's riverbed:

- **For New Orleans, any crevasse upriver works the same** if it takes the same water. Taking 250,000 ft³/s lowers the city by 2.0 ft from mile 104 or from mile 222.
- **Downriver, the benefit fades.** The same water taken at Caernarvon (mile 81) lowers the city about 1.5 ft; at mile 50, 0.8 ft.
- **Upriver crevasses protect more levee.** With that water taken at mile 50, 47 miles of river have under 2 ft of room below the levee top. From mile 200 it is 5 miles. With nothing open it is 62.
- **Many small ones beat one big one**, for the same total width, if they are far apart. Eight gaps of 250 m take 578,000 ft³/s; one of 2,000 m takes 296,000. The land behind a wide gap backs the water up.
- **Spacing matters.** Four gaps half a mile apart take 7% more than one big one. At 10 miles apart they take 61% more.
- **The river partly fights back.** After a crevasse the slower river becomes less efficient, and loses about 40% of the lowering a fixed riverbed would give.

## How it works

| Part | Where it comes from |
|---|---|
| River course and miles | U.S. Army Corps of Engineers waterway network and mile markers |
| Riverbed and levee tops | NOAA NCEI 1/9 arc-second topobathy grid (about 3 m, NAVD88), cut into 2,489 cross sections 200 m apart |
| Water surface | Steady flow, energy equation, Manning friction, solved from the Gulf up (the same method as HEC-RAS steady flow). The river is clipped at the levees |
| Bends | The outside bank stands higher, by about speed² x width / (g x bend radius): up to about 1 ft |
| Crevasse flow | The smaller of a free weir and what the land behind lets through. The second was fitted to 2D runs of `../Crevasse-1927/fine.py` at Caernarvon |
| Outlets near the mouth | Together 45% of the flow (Allison et al. 2012). Its split between outlets is partly assumed |

Friction was tuned on ordinary high water from 2015 to 2022 at 14 gauges (`tune.py`). It falls as the flow grows, as the gauges show.

## Tests

- **Ordinary high water:** typical miss 0.5 ft over 14 gauges. This is the tuning data.
- **Bonnet Carré openings.** The clogging effect was set on 2011 and 2016. On three others the typical miss between miles 49 and 173 was 0.4 ft (2018), 0.4 ft (2019) and 0.7 ft (2020). With a fixed riverbed, misses were 0.9, 0.9 and 0.4 ft.
- **2D check** (`check2d.py`): in a straight 30 km reach with a third of the flow leaving through one gap, the 1D level stays within 1.4 cm of the 2D average. The bank right at the gap is 11 cm lower; 500 m upstream the difference is gone.
- `tests/`: water is conserved, a plain channel matches the exact answer, and the web page gives the same levels as the Python.

## Limits

- **Steady only.** No flood wave, and no first hours after a break.
- **Crevasses keep the size you give them.** They do not erode or heal. Use `../Crevasse-1927` for that.
- **The land behind never fills up**, and the 2D runs behind the crevasse law covered gaps of 300 to 2,000 m with about 3 m of water above the land. Large gaps far upriver go beyond that, so they probably take too much.
- **Above about 1,400,000 ft³/s it goes beyond any flood it was checked on.**
- **The cause of the clogging is not proven.** Gauges show the river standing about 1 ft higher than usual for its flow during openings. Settling sand and rougher riverbed dunes are the likely reason. Use `clog=0` for a fixed riverbed.
- **Levees.** Tops are smoothed over about 2 miles. At New Orleans (miles 89 to 104, east bank) thin floodwalls are missing from the grid, so a straight line is assumed. Near mile 211, west bank, the grid reads about 5 ft lower than its neighbors; that may be a real low spot or an error. Above mile 229 bluffs break the lines, so no levee is compared.
- **This is today's river, not 1927's.** No survey of the 1927 levees was found.
- 65 cross sections with doubtful shapes (islands, gaps in the grid) were replaced with a neighbor's.

**What this means for "Was the dynamite needed?"** That page scales the breach's effect to the 3.5 ft the Corps reports for the 1937 spillway opening. The modern openings lowered New Orleans by about 1.5 ft for a similar flow. If the 1927 river behaved like today's, the breach did less than that page says, and the city would have crested lower without it. That page has not been redone.

## Run it

```
python river.py --flow 1500000 --crevasse 81.5:1070 --crevasse 128:600:west     mile : width in m : side
python sweeps.py          the comparisons above, data/sweeps.json
python figure.py          the figure
python tune.py            tune and test again, 3 minutes
python check2d.py         the 2D check
python -m pytest tests
```

From Python:

```python
from river import River, CFS, FT
R = River()
r = R.solve(1.5e6 * CFS, [[], [(81.5, 1000.)], [(70 + 10 * k, 250.) for k in range(8)]])     # three cases at once: (mile, width m, side)
r['level']      # m, one row per section, one column per case
west, east = R.banks(r)      # level at each bank; compare with R.west and R.east, the levee tops
```

`page/` is the interactive version. `build/` holds the scripts that made `data/river.npz` and `data/gauges.csv`, in order, as they were run; they use `/tmp/river` as a work folder.

## Sources

- NOAA NCEI topobathy elevation mosaic: https://gis.ngdc.noaa.gov/arcgis/rest/services/DEM_mosaics/DEM_all/ImageServer
- Corps river mile markers and waterway network: https://services7.arcgis.com/n1YM8pTrFmm7L4hs/arcgis/rest/services
- Corps gauge levels and Baton Rouge flows, as gathered by Wu et al. (2025), Science Advances, https://doi.org/10.1126/sciadv.adv7637, https://github.com/ChenliangWuGeo/Lowermost-Mississippi-River-bank-erodibility-and-stage-variability. No license is stated there. Only medians are stored here.
- USGS flow at Baton Rouge (07374000) and Belle Chasse (07374525)
- Spillway openings and flows: Kroes, USGS, https://www.stateofthecoast.org/wp-content/uploads/2025/06/2025_Session-25_Dan-kroes.pdf
- Outlets near the mouth: Allison et al., https://corpslakes.erdc.dren.mil/partners/cesu/pdfs/SedimentBudgetManscriptMainText_LCAfinalversion.pdf
