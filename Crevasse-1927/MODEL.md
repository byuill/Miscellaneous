# Blast to splay: a model of the 1927 Caernarvon crevasse

**Next:** [what if nobody had closed it?](FUTURES.md)

The model starts with the first charge on April 29, 1927 and runs for 80 days. Water breaks through the levee, the opening grows, and mud spreads over the marsh. The result is checked against the cores of Day et al. (2016).

![result](figures/splay-1927.png)

## Does it match?

| | Model | 1927 |
|---|---|---|
| Mud left behind | 1.8 × 10¹⁰ kg | 1.5 × 10¹⁰ kg from the cores (worked out here); 2.7 × 10¹⁰ published |
| Area with more than 2 cm | 180 km² | about 130 km² |
| Highest flow | 7,800 m³/s, day 16 | 9,260 m³/s, day 19 |
| Water let through | 3.3 × 10¹⁰ m³ | 3.2 × 10¹⁰ m³ (the record in Tulane's files) |
| Final width | 1.2 km | 1 to 2 km, depending on the source |
| Core by core | typical miss 8 cm, match (correlation) 0.75 | 27 cores, 0 to 42 cm |

**What it gets right:** the total, the area, the thinning with distance, and the rise and fall of the flow.

**What it does not get right yet:**

- **Single cores.** The settings were chosen from 42 test runs using all the cores. When only half the cores were used to choose, the other half were missed by 11 cm, no better than guessing the average (10 cm).
- **One core carries much of the match.** Without the 42 cm core the correlation falls from 0.75 to 0.47.
- **The middle and east.** The model leaves 1 to 6 cm where several cores near Lake Lery have 10 to 18 cm.
- **Close to the breach.** Two-thirds of the model's mud lies within 4 km of the breach, about half a metre thick. There are only two cores there, so that part is hardly tested.
- **The thickest spot.** The model puts 60 cm where the thickest core has 42.

**Which flow record?** Day et al. give 7,800 m³/s on average over 108 days, more than twice the water in Tulane's record. Run with that, the same settings leave 3.9 × 10¹⁰ kg, over twice what the cores hold. The settings were tuned to the smaller record, so this is a hint in its favour, not proof.

**Changed on December 31, 2026.** Two errors near the breach were fixed: sand was carried too weakly there, and water crossed the opening too slowly. The flow now follows the record better, above all after day 40. The cores are matched slightly less well (typical miss 8 cm, was 7), because the settings were not tuned again.

## How it works

- **Ground:** the 1927 marsh, lakes, canals and levees from Tulane's open model (Khalifa, 2024, CC BY 4.0), averaged onto 100 m squares. The breach was moved about 1.5 km to where the map in Day et al. and the town's coordinates put it.
- **Water:** 2D depth-averaged flow that keeps momentum, with wetting and drying. Marsh plants slow the water but shelter the mud below.
- **Mud:** sand, silt, clumped clay and loose clay. Each settles at its own speed and is picked up when the water pushes hard enough. The old marsh soil can erode too.
- **Breach:** the river level comes from the 1927 New Orleans gauge, times 0.8 for the drop down to Caernarvon. The opening starts at 305 m, is widened by blasting from day 2 to day 10, and then by the water. The flow is worked out, not given.
- **Speed-up:** bed changes run ten times faster than the water, and the river record is squeezed to match. The full run takes about 15 minutes on two cores.

## What was read off the paper's figures

The paper has no table of cores. `cores.py` holds the values read from its plots, and `data/cores.csv` the result.

- The thickness of each core is firm. **Its place on the map is a best match by distance**, because the two figures are not labelled alike. The typical misfit is 0.3 km.
- The scale bar on their map looks about 1.5 times too long. Lake Lery, the Bonnet Carré Spillway and the 2 km breach all fit the corrected scale.
- Their plotted distances do not start at the levee. They fit a point about 2.9 km south-east of it.
- Adding up the cores with their own measured densities gives 1.5 × 10¹⁰ kg. The published 2.7 × 10¹⁰ kg goes with the density of the heaviest mud for the whole area. This is worth raising with the authors before using it in a talk.
- The paper gives the New Orleans peak as "21 ft (6.9 m)". 21 ft is 6.4 m, and their own graph shows 6.4 m.

## Settings chosen by tuning

River mud 0.80 kg/m³; silt 34% settling at 0.8 mm/s; clumped clay 20%; marsh drag (Manning n) 0.081; push needed to lift mud 0.19 N/m². Different mixes did almost as well, so do not read these as measurements.

## Checks

`python -m pytest tests` runs ten: a dam break against the exact answer, steady flow against Manning's formula, mud settling along a channel, mud staying or lifting with the push of the water, no mud lost over a day or over years, the core readings against the paper's own fitted line, and wrong settings refused.

## Run it

```bash
python splay.py run results --breach --set frame=0.5      # about 15 minutes; needs gcc
python figures.py results                                  # the figure above
python film.py results film.mp4                            # the animation; needs ffmpeg
python splay.py run quick --breach --set cell=200 speedup=20      # rough version, 2 to 3 minutes
```

`python make_ground.py FOLDER` rebuilds the ground from Tulane's files.

## Next steps that would help most

1. The real core positions and thicknesses from the authors.
2. The Corps discharge record for 1924–1930, to settle 80 or 108 days.
3. Mud that packs down under its own weight, and trees that trap it.
