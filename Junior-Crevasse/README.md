# Could a vessel have plugged the Junior crevasse?

An illustrative OpenFOAM model of the 1927 levee break at Junior, Louisiana (river mile 55), with different vessels trying to fill the hole.

On April 23, 1927 the steamship *Inspector* lost control and put her bow through the levee. The pilot tried to hold her there as a plug. The current swung her stern around and the hole got bigger.

| Vessel | Water still getting through |
|---|---|
| None | 100% |
| Harbor tug, swept through and stranded | 73% |
| River barge, afloat, then sunk | 70%, then 37% |
| *Inspector*, bow in, banks give way (firm banks: 62%) | 60% |
| Ship laid side on, afloat, then sunk | 27%, then 16% |

The flow is the average over the last 40 seconds of each run, except where it says otherwise.

**What the model says**

- **The gap does the steering.** A 230 ft barge was pulled in by one end and twisted out of the tugs' hands. An 85 ft tug was carried through the gap in about 35 seconds, against her own engine.
- **Longer than the gap is what counts.** Only the 390 ft ship, laid side on, rested against both banks.
- **Side on beats bow in.** Bow in, as the pilot tried, the ship left most of the flow running past her. Side on and still afloat she stopped about three quarters of it.
- **Nothing sealed it.** Even sunk, water still ran over the shallow shelf between ship and levee and around the ends. That is where rock, sandbags and piles would have to go.

## What is real and what is guessed

| | Value | Where from |
|---|---|---|
| *Inspector* | 390 ft between perpendiculars, 54 ft beam, 32 ft depth | Emergency Fleet Corporation Design 1022, shipscribe.com; she was ex *Red Jacket*, built 1919, a molasses tanker |
| Her draft | 11.5 ft | Guess: light, since she was bound for sea and the photos show a lot of hull out of the water |
| Width of the gap | 32 m (about 100 ft) at the water line | Estimate: scaled by eye from the ship in Library of Congress photo LC-USZ62-75840, roughly 90 to 130 ft |
| Bend in the levee, trees, where the ship lies | | The same photo and LC-USZ62-75839 |
| Drop from river to flooded land | 1.5 m (5 ft) | Guess, checked only against the look of the rapids |
| Depth of the scour hole | 6 m (20 ft) below the river | Guess. Nothing was found on its depth |
| River speed | 2.2 m/s in mid-channel | The 1927 river model in `../Crevasse-1927` gives 1.9 to 2.5 m/s on average at mile 55 |
| Barge | 230 x 45 x 11 ft | Steel barges built for the lower Mississippi around 1920 |
| Tug | 85 x 22 ft, 6 tons of push | Guess at a typical harbor tug of the day |
| Tugs handling ship or barge | 30 tons and 12 tons of push | Guess |

No record of the width, depth or flow of the real crevasse was found. Treat the percentages as a comparison between vessels, not as a history.

## When the ground washes away

![Ground washed out with and without the ship](scour.png)

A second set of runs lets the levee and the ground wear down. The ship sits bow in, in a 20 m (66 ft) slot just wider than she is, and the same slot is run without her.

| Hours, if the levee is silt | Gap with the ship | Gap, no ship | Flow with the ship | Flow, no ship |
|---|---|---|---|---|
| 0 | 20.5 m (67 ft) | 20.5 m | under 10 m3/s | 180 m3/s |
| 14 | 23.5 m (77 ft) | 30.5 m (100 ft) | 35 m3/s | 540 m3/s |
| 27 | 30.5 m (100 ft) | 45 m (148 ft) | 155 m3/s | 840 m3/s |
| 46 | 48 m (157 ft) | not run | 405 m3/s | not run |

- **First she was a plug.** For the first hours little water got past and little soil moved.
- **Then she aimed the water.** It cut a trench between her bow and the downstream end of the levee. By 38 hours that end had gone back 16.5 m and the upstream end 4.5 m. With no ship the two ends went back about equally (13 and 11.5 m at 27 hours).
- **Then the gap outgrew her.** Near 38 hours she lost her hold and began to swing stern around, as the real ship did. She was still swinging when the run stopped.

**How it works.** Soil fills the cells below the ground line, and water is held still there. Each quarter second the ground drops at `erodibility x (bed stress - 5 Pa)`, slopes steeper than 1:1 slump, and the cells are refilled. Bed stress comes from the speed of the water near the ground and a roughness of 1 cm. Middle erodibilities are from Table 2 of Moree (2023): silty sand 27.7, silt 4.55, silty clay 1.57, lean clay 0.63 (mm/h)/Pa.

**Read the hours loosely.** Erosion is sped up 540 times to fit days into minutes. Wear goes with erodibility times time, so lean clay takes about 7 times as long as silt (the last row becomes 14 days) and silty sand about a sixth. What soil this levee was made of was not found.

**Checks**

| | Model | Compared with |
|---|---|---|
| Stress on the river bed | 17.5 Pa | 17.8 Pa by hand |
| Soil lost, from the maps | 12,657 m3 | 12,671 m3 in the running total |
| Flow through the 32 m gap with the new ground, not eroding | 378 m3/s | 421 m3/s with the old ground |
| Gap at 47 hours with erosion sped up 1080 times | 41 m | 49 m at 540 times |

The last line matters. At double speed the order of events is the same, but it runs behind by about a fifth, because the ship and the water have less time to respond. At true speed it would probably run somewhat ahead of the table.

**Limits**

- Erosion only. Washed soil vanishes, so there is no sandbar on the land side and no soil filling the hole again.
- The ground cannot drop below 11.5 m under the river. The deepest spot got there after about 45 hours with the ship and 20 hours without.
- The starting slot, its depth and the soil are guesses, and the soil is the same everywhere. Real levees have sod, roots and sand layers.
- Her hull does not plough the soil or press it down.
- The river level and the water on the land stay fixed.

**Stress on the banks, ground held still**

![Stress on the ground with and without the ship](bank-stress.png)

Same 32 m (105 ft) gap, ship free to move, averaged over 30 seconds (80 to 110 s with the ship, 50 to 80 s without):

| | No ship | With the ship |
|---|---|---|
| Flow | 349 m3/s | 189 m3/s |
| Floor of the gap, mean | 103 Pa | 107 Pa |
| Upstream end of the levee, mean (top 5%) | 10 (33) Pa | 22 (104) Pa |
| Downstream end of the levee, mean (top 5%) | 34 (97) Pa | 15 (46) Pa |

She cuts the flow nearly in half but the water under and beside her still scours the floor just as hard. In this wider gap she swung 44 degrees past square to the levee, with her bow by the upstream end, and that is the end that gets the extra stress. In the 66 ft slot she was held closer to square, 12 to 19 degrees past it until about 34 hours, with the open water on her downstream side, and the downstream end took it. So which bank suffers depends on how she lies.

## How it works

- **Water:** `interFoam` (OpenFOAM v1912), water and air in three dimensions, with large eddies resolved. 188,000 cells, 2.5 m wide in the river and 1.25 m wide by 0.5 m tall around the gap.
- **Vessel:** a small added library, `freeVessel`. Cells inside the hull are driven at the hull's speed, and the push this takes is the water's force on her. That force, the ground and the tugs then move and turn her.
- **Ground:** she runs aground on the same terrain the water sees. `inspector` has firm banks. In `swung` the mud gives way ten times more easily, standing in for banks that wash out.
- **Sinking:** her draft is increased on a schedule until the bed holds her. This is sped up: really flooding a ship takes much longer than a minute.

## Checks

**Grid.** The flow through the open gap depends on the grid, so use the shares and not the flow:

| Cells | Open gap, 70 to 80 s | Ship side on, afloat, 40 to 70 s after she arrives | Same, last 30 s afloat | Sunk |
|---|---|---|---|---|
| 82,000 | 303 m3/s | 27% | 22% | 15% |
| 188,000 (used for the films) | 421 m3/s | 33% | 27% | 16% |
| 446,000 | 493 m3/s | 31% | not run | not run |

The ship follows the same path on all three, to within about half a metre and one degree. The open flow was still rising with a finer grid (504 m3/s at 80 to 90 s), so the true figure for this gap is probably above 500 m3/s.

**Photo.** In `swung` the ship comes to rest 35 degrees past square to the levee (heading -125), which looks much like the photo of April 24, 1927. The camera spot was picked by eye, and the soft banks are a choice. With firm banks she jams at 19 degrees (heading -109).

**Forces.** With the wedged ship at rest, the push of the water and the push of the ground balance, and the force no longer flickers. An earlier version of the coupling wobbled every 2.4 seconds; that was numerical and is fixed.

## Limits

- **The ground does not erode** in the vessel runs in the first table. The real hole kept growing, and a sunken hull can be undermined. See *When the ground washes away*.
- Vessels move on the flat and up and down, but do not roll or trim.
- Gaps narrower than about two cells (2.5 m) are blocked or leak too much. The last few percent of leakage is not reliable.
- The force on a *sunken* hull is not reported: pockets of water trapped under it make it jump about. Forces while afloat are steady.
- The river level and the water on the land are fixed. In reality the fields filled up.

## Run it

```bash
wmake libso freeVessel                                  # needs OpenFOAM v1912
python junior.py build runs/open && python junior.py run runs/open --end 140
python junior.py try runs/barge barge --from runs/open && python junior.py run runs/barge
python view.py runs/barge look.png 3                    # quick look
python film.py runs/barge barge.mp4 --full 420          # film (needs pyvista and ffmpeg)
python junior.py build runs/dug dug --mobile notch && python junior.py run runs/dug --end 390   # ground washes away, ship bow in
python junior.py build runs/bare bare --mobile notch && python junior.py run runs/bare --end 260 # the same, no ship
python scour.py runs/dug look.png 3                     # quick look and numbers
python scour_film.py runs/dug scour.mp4                 # film
python scour_figure.py runs/dug runs/bare scour.png     # the figure above
python report.py runs                                   # results.json
```

On two cores a run takes 15 to 20 minutes. Vessels are set up in `TRIES` in `junior.py`: size, start, where the tugs steer, how hard they push, and when she is flooded.

## Sources

- Historical Marker Database, [Junior Crevasse](https://www.hmdb.org/m.asp?m=114920); Rivergator, [mile 55](https://rivergator.org/v2-mile-55-0-55-rbd-junior-crevasse-2/)
- Library of Congress, [from the air, April 24, 1927](https://www.loc.gov/item/2002695918) and [ship partially blocking the break](https://www.loc.gov/item/2002695920)
- [Design 1022](https://shipscribe.com/mckellar/pix/1022.html) and [SS Comol Cuba](https://en.wikipedia.org/wiki/SS_Comol_Cuba), the *Inspector*'s later name
- *Marine Review* on the [230 ft Mississippi barges](https://images.maritimehistoryofthegreatlakes.ca/125050/page/12)
- Moree (2023), USACE, erodibility of soils, SEDHYD 2023 conference, paper 65, Table 2
