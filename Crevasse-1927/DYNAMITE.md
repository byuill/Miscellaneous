# Was the dynamite needed?

On April 29, 1927, engineers began blasting open the levee at Caernarvon to protect New Orleans. About 10,000 people lost their homes or livelihoods. Most modern accounts say it was unnecessary, because levees upriver broke and the river at New Orleans never got back to its April high.

![answer](figures/dynamite.png)

## Answer: a close call, probably just under the levee standard

**Without the breach, the river at New Orleans would have crested at about 23.4 ft in mid-May (22.5 to 24.3).** That is about 2 ft above anything the city had seen. It is probably just under the 24 ft standard its levees were meant to meet.

| New Orleans, mid-May 1927 | Level |
|---|---|
| As it was, breach open | 20.5 ft |
| Without the breach: river model | 23.4 ft (22.5 to 24.3) |
| Without the breach: scaled from the Donaldsonville gauge | 22.8 to 23.2 ft |
| Highest before 1927 (1922) | 21.3 ft |
| Levee standard: 3 ft above 1912 | 24.0 ft |

- The model gives about a 1 in 6 chance of passing the standard.
- The old record would have been passed for about four weeks, from early May to the end of May.

**Changed on January 1, 2027.** This page first said 24.1 ft and close to even odds. That version treated the riverbed as fixed, then scaled the result to the Corps' figure for 1937. Gauges show that the river below an opening gets less efficient, so it drops less than a fixed bed would. That is now included.

## The usual argument has a hole in it

"The river never got back to its April high" is true. But the second crest passed **while the breach was wide open**, taking about 250,000 ft³/s. The low level at the city is partly the dynamite's own doing.

Upriver, the same crest set records at Baton Rouge (47.28 ft) and Donaldsonville (36.01 ft) around May 15. That was after the breaks at Cabin Teele (May 3) and Bayou des Glaises (May 12–13). So those breaks had not taken the top off the flood. By this model the river carried about 11% more water in mid-May than at the April crest.

## What this does not settle

- **Nobody in April could be sure which levees would fail.** This looks at what the river did, not at what people knew.
- **The levees might have been higher, lower or weaker than the standard.** No 1927 survey of them was found. Levees also fail from seepage below the top, and crews could add sandbags.
- **Levees upriver might have gone first.** Without the breach, Donaldsonville would have stood about half a foot above the standard. A break there could have relieved the city, or flooded it from behind, as in 1849.
- **Whether it was right is a different question.** So is how the people of St. Bernard and Plaquemines were treated and paid. A water level cannot answer either.

## How it works

The river from Red River Landing to the Gulf is cut into 1 km slices. Flow, depth and friction set the slope of the water. Width, depth and friction are not known well for 1927, so 60,000 versions are tried. Each counts according to how well it matches floods with nothing open: 1912, 1916 and 1929.

**The slowed river.** Below an opening, friction rises as the flow there falls. That stands in for sand settling and rougher bed dunes; it is not a full moving-bed model. Its strength was drawn from none at all to what the 2011 to 2020 spillway openings show (`../River-Crevasses`), and kept by how well New Orleans comes out in 1927, 1937 and 1945.

| How the river reacts below an opening | 1927 crest it gives, breach open (gauge: 20.5) | The breach lowered the city by |
|---|---|---|
| Fixed riverbed | 20.3 ft | 3.6 ft |
| **Set by 1927, 1937 and 1945 (used here)** | **20.8 ft** | **2.7 ft (1.9 to 3.7)** |
| Set by 1937 and 1945 only | 21.0 ft | 2.5 ft |
| As in 2011 to 2020 | 22.3 ft | 0.7 ft |

**Today's river does not fit 1927.** With the modern behavior the city would have stood near 22.3 ft with the breach open, almost 2 ft above the gauge. Why the older river reacted less is not known.

## Fit to crests with water let out

These floods helped set the strength of the effect, so they are not independent tests.

| Flood | Model | Gauge |
|---|---|---|
| 1927, breach open | 20.8 ft (20.2 to 21.4) | 20.5 |
| 1937, spillway open | 19.3 ft (19.0 to 19.6) | 19.3 |
| 1945, spillway at 200,000 ft³/s | 19.9 ft (19.6 to 20.2) | 19.8 |
| 1945, spillway at its maximum, 318,000 ft³/s | 19.0 ft (18.5 to 19.5) | 19.8 |

The model puts the 1937 spillway's effect at 2.9 ft (2.0 to 3.5); the Corps says 3.5. How the Corps got its figure was not found. **1945 is still unsure:** no record of the spillway's flow on the day of the crest was found, so anything from 200,000 to 318,000 ft³/s is allowed.

## Other cautions

- The breach flow is the Corps record as used in Tulane's model. One reading (3,000 m³/s on May 16, between 7,200 and 7,600) looks wrong. Half the versions use it and half leave it out.
- Crests are treated as steady. That is fair for a flood that stayed high for weeks.
- The daily 1927 gauge was read off a graph in Day et al. (2016). Crests are from the National Weather Service.
- The crevasse at Junior, open from April 23, changes the answer by about 0.02 ft.
- The May 18 crest is 20.5 ft in the Weather Service table. Another account gives 20.7 ft on May 15.

## Run it

```bash
python dynamite.py                                # 2 minutes: the numbers, dynamite.json
python dynamite_film.py figure                    # the figure above
python dynamite_film.py film dynamite.mp4         # the animation; needs ffmpeg
```

## Sources

- Crests and dates: National Weather Service, https://www.weather.gov/lix/ms_flood_history
- Levee standard: New Orleans District, https://www.mvn.usace.army.mil/Missions/Mississippi-River-Flood-Control/Past-Floods-Lower-Mississippi/
- 1937 spillway effect and flows: Bonnet Carré Spillway Master Plan, https://www.mvn.usace.army.mil/Portals/56/docs/Recreation/BCS/Docs/Master%20Plan_2010.pdf
- "Unnecessary": ILIT report, chapter 4, https://biotech.law.lsu.edu/katrina/ILIT/report/CH_4.pdf, and 64 Parishes, https://64parishes.org/entry/great-flood-of-1927
- Cabin Teele: https://www.louisianafolklife.org/LT/Articles_Essays/DeltaDepression.html

**Worth finding:** the 1927 levee heights (Orleans Levee Board), and the Weather Bureau's own report (Monthly Weather Review Supplement 29).
