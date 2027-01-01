# Was the dynamite needed?

On April 29, 1927, engineers began blasting open the levee at Caernarvon to protect New Orleans. About 10,000 people lost their homes or livelihoods. Most modern accounts say it was unnecessary, because levees upriver broke and the river at New Orleans never got back to its April high.

![answer](figures/dynamite.png)

## Answer: a very close call

**Without the breach, the river at New Orleans would have crested at about 23 to 24 ft in mid-May.** That is 2 to 3 ft above anything the city had seen, and right at the 24 ft standard its levees were meant to meet.

| New Orleans, mid-May 1927 | Level |
|---|---|
| As it was, breach open | 20.5 ft |
| Without the breach: river model | 24.1 ft (23.0 to 25.2) |
| Without the breach: scaled from the Donaldsonville gauge | 23.0 to 23.5 ft |
| Highest before 1927 (1922) | 21.3 ft |
| Levee standard: 3 ft above 1912 | 24.0 ft |

- The model gives close to even odds of passing the standard. The gauge method puts it just below.
- The old record would have been passed for about a month, from early May to early June.

## The usual argument has a hole in it

"The river never got back to its April high" is true. But the second crest passed **while the breach was wide open**, taking about 250,000 ft³/s. The low level at the city is partly the dynamite's own doing.

Upriver, the same crest set records at Baton Rouge (47.28 ft) and Donaldsonville (36.01 ft) around May 15. That was after the breaks at Cabin Teele (May 3) and Bayou des Glaises (May 12–13). So those breaks had not taken the top off the flood. By this model the river carried about 12% more water in mid-May than at the April crest.

## What this does not settle

- **Nobody in April could be sure which levees would fail.** This looks at what the river did, not at what people knew.
- **The levees might have been higher, lower or weaker than the standard.** No 1927 survey of them was found. Levees also fail from seepage below the top, and crews could add sandbags.
- **Levees upriver might have gone first.** Without the breach, Donaldsonville would have stood about 1 ft above the standard. A break there could have relieved the city, or flooded it from behind, as in 1849.
- **Whether it was right is a different question.** So is how the people of St. Bernard and Plaquemines were treated and paid. A water level cannot answer either.

## How it works

The river from Red River Landing to the Gulf is cut into 1 km slices. Flow, depth and friction set the slope of the water. Width, depth and friction are not known well for 1927, so 60,000 versions are tried. Each counts according to how well it matches floods with nothing open: 1912, 1916 and 1929. The size of the breach's effect is then scaled to match the 3.5 ft the Corps reports for the 1937 spillway opening.

## Tests on crests it was not tuned to

Given only the crests upriver and the water taken out, it predicts New Orleans:

| Flood | Predicted | Gauge |
|---|---|---|
| 1927, breach open | 20.3 ft (19.5 to 20.9) | 20.5 |
| 1937, spillway open | 18.9 ft (18.4 to 19.2) | 19.3 |
| 1945, spillway at 200,000 ft³/s | 19.5 ft (19.0 to 19.8) | 19.8 |
| 1945, spillway at its maximum, 318,000 ft³/s | 18.3 ft (17.8 to 18.7) | 19.8 |

Before scaling, it put the 1937 spillway's effect at 3.7 ft; the Corps says 3.5. **1945 is unresolved:** it matches only if the spillway was well below its maximum on the day of the crest, and no record of that day was found.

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
