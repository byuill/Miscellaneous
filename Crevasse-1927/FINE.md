# The breach, close up

The 1927 Caernarvon run again, on 20 m cells instead of 100 m, to see the shape of the crevasse and its splay.

![Before and after](figures/close-up-1927.png)

## What it shows

- **Channels appear by themselves.** At 2 to 2.5 km from the breach the model has 8 or 9 channels, typically 115 to 120 m wide and 0.8 to 1 m deep (1.8 m at most). The 100 m run has none.
- **They were mostly built up, not cut down.** Mud ridges grow between the fast threads of water. On the cut in the figure, no channel floor lies below the old marsh; most sit on up to 0.6 m of new mud.
- **The breach settles at about 1.1 km wide.** The middle of the blasted gap is about 1.5 m above sea level at the end, and the deepest spot is 0.5 m below. Scour behind the levee reaches 2.2 m, over about 4 hectares where it passes half a metre. The study of the cores says no scour hole was evident.
- **The old canal steers the mud.** Ridges line it, with small side channels breaking out to the east.

## How it compares

| | 100 m | 50 m | 20 m | 1927 |
|---|---|---|---|---|
| Water through the breach (10¹⁰ m³) | 3.35 | 3.16 | 3.44 | 3.24 |
| Highest flow (m³/s) | 7,760 | 7,430 | 7,850 | 9,260 |
| Typical miss at the 20 cores in the window (cm) | 8.9 | 8.8 | 9.0 | |
| Correlation with those cores | 0.75 | 0.77 | 0.74 | |
| The same, without the 42 cm core | 0.39 | 0.42 | 0.38 | |
| Channels at 2.5 km | 0 | 7 | 9 | not known |
| Typical channel width at 2.5 km (m) | | 125 | 120 | not known |

**Finer cells give shape, not a better match.** The cores are fitted no better than before. Without the thickest core, the typical miss (8.2 cm) is larger than it would be for guessing the average everywhere (7.0 cm).

**The fan is solid; the place of each channel is chance.** Going from 50 m to 20 m cells keeps the channels in the same places (pattern match 0.96 to 0.97, where 1 is perfect). Starting from different random bumps (`seed=7`, 50 m cells) moves them (match -0.07 to 0.15), while the fan keeps its size and place and has a similar number of channels: 8 against 6 at 2 km, and 8 against 7 at 2.5 km. They were narrower at 2.5 km, about 70 m against 125 m.

## How it works

- The window is 16 x 10 km: 400,000 cells. The 100 m run supplies the water level around its edges, twice a day.
- The river, the levee and the blasting are cells in the mesh. The levee (6 m crest, 75 m wide) is lowered to 2.5 m over 305 m on day 0, growing to 1 km between days 2 and 10. After that, water does the rest.
- Flow through the breach comes from the mesh. The 100 m run used a weir formula.
- Levee and high ground are clay; the marsh is peat. Banks higher than 1.5 m cave in where water runs past at more than 1.5 m/s. Plants are torn out where more than 15 cm of soil is gone.
- The starting ground is read straight from Tulane's grid, which has a point every 45 to 95 m here. The marsh gets random bumps (about 5 cm) and uneven plants (about 15%).

## Limits

- **No map or core was found that shows these channels**, so they are a prediction. Read them as the kind of pattern to expect, not as a map.
- The strength of the levee clay was chosen on 50 m cells to suit the flow record (4.5 N/m²). It is not measured. Softer clay (3 N/m², twice the wearing rate) gave a peak near 11,000 m³/s and deep fingers through the high ground.
- The bed changes are sped up 10 times, as in the 100 m run.
- The flow is averaged over depth, so a plunge pool at the breach cannot form.
- The 1927 ground is smoother than 20 m cells can hold, and the crest height, levee width and random bumps are assumptions.
- One spot in a narrow canal, 6 km south of the breach, scours 10 m down to the limit of the model. Ignore it.
- The fine window does not feed back into the 100 m run.

## Run it

```
python splay.py run parent --breach --set frame=0.5
python fine.py run close-up --parent parent --set cell=20 frame=0.5 save=1 tulane=FOLDER
python fine_figure.py close-up parent
python fine_film.py close-up parent close-up.mp4
```

`FOLDER` holds Tulane's unzipped files (Khalifa 2024, CC BY 4.0, doi 10.5281/zenodo.12639858). On two cores the 20 m run takes about an hour and a half, and the 50 m run a few minutes. If it stops, start the same command again: it carries on from the last save point.

The solver is now about four times faster than when the other pages were written, with the same answers.
