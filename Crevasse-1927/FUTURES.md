# The crevasse nobody closed: 1927 to 2011

What if the 1927 breach at Caernarvon had been left open? This runs the "Blast to splay" model on through 84 years of the real river record.

![three futures](figures/futures.png)

## Answer

**Left alone, the breach shuts itself by 1930.** The first flood builds a fan of sand and mud 2 to 3 m high in front of the levee, and later floods can hardly climb over it. It does not take the river.

| In 2011 | Closed in 1927 | Left alone | Kept open by dredging |
|---|---|---|---|
| Highest flow after 1930 | none | 1,500 m³/s, in 1993 | 3,000 m³/s, in 1973 |
| Mud held in the upper basin | 2.2 × 10¹⁰ kg | 4.3 × 10¹⁰ kg | 14.3 × 10¹⁰ kg |
| Average ground, upper basin | 17 cm below the sea | 10 cm below | 16 cm above |
| Dredged from the mouth | none | none | 7.3 × 10¹⁰ kg |

- Leaving it alone is worth only about 7 cm of ground height by 2011.
- Keeping it open is worth about 33 cm. But for every 2 kg the upper basin keeps, 1 kg has to be dredged from the mouth, and the ground still sinks in quiet years.
- Big river years do most of the work: 1945, 1973 and 1993 show as steps.

"Kept open" means a 400 m wide, 5 m deep channel to Lake Lery, with its first 1.5 km dredged clear. It is a different design from the 1927 breach, closer to a modern diversion.

## How sure is the healing?

Settings were changed one at a time. The breach is shut by 1930 in all eight runs.

| Change | Highest flow in 1928 | 1929 | 1930 |
|---|---|---|---|
| None | 1,399 | 347 | 0 |
| Slow part sped up 50 times, not 100 | 1,408 | 436 | 0 |
| 100 m cells, not 200 m | 1,421 | 227 | 0 |
| Half the sand | 1,713 | 368 | 0 |
| Smoother marsh | 1,682 | 421 | 0 |
| Slower filling of the opening | 1,520 | 541 | 0 |
| Opening free to cut 5 m deeper | 1,364 | 293 | 0 |
| The same, and softer soil | 1,581 | 622 | 0 |

(m³/s)

Earlier versions of the code also tried dug channels with no dredging: 5 m deep to Lake Lery, 5 m deep to the bay, and 10 m deep to the bay. All were shut, or nearly, by 1937.

**A reason for doubt:** real crevasses at Bonnet Carré broke open again and again between 1849 and 1882. The model has no new levee breaks, and its square cells are wider than most young channels, so it probably leans towards healing.

## What was added to the 1927 model

| Process | Value | Where it comes from |
|---|---|---|
| River height, yearly average | 1927 to 2011 | read off Figure 1a of Day et al. (2016) |
| Seasons | high in April, low in October | assumed typical shape |
| River flow for a given height | 1.25 million ft³/s at 17 ft | New Orleans District rule for Bonnet Carré |
| River falls as the breach takes water; lower river shoals | sand balance over 130 km | simplified from `Crevasse-Model` |
| Opening narrows towards 5.4 × √flow, then fills | | width rule from `Crevasse-Model` |
| Ground sinks against the sea | 10 mm a year | figure used for Breton Sound marsh |
| Peat growth | up to 7 mm a year, less on high ground | assumed |
| Plants | grow in over 2 years; die in fast or deep water | assumed |
| New mud presses the peat down | 30% of its thickness, over 10 years | assumed |
| River mud after the Missouri dams | half, from 1965 | assumed |

## Limits

- This is an experiment, not a forecast, and nothing after 1927 has been checked against measurements.
- No storms, waves, tides, salt or canals dug later. Those drove much of the real land loss.
- **Do not quote land area from these runs.** The 1927 marsh starts almost flat, so nearly all of it crosses sea level at once. Ground height is the fair measure.
- Dead-straight channels in the pictures follow the square grid. They are not real shapes.
- Water cannot drain back into the river through the breach.

## Run it

```bash
python splay.py run closed --set years=1 cell=200 speedup=100 days=30600 frame=91 close=80
python splay.py run alone  --set years=1 cell=200 speedup=100 days=30600 frame=91
python splay.py run kept   --set years=1 cell=200 speedup=100 days=30600 frame=91 cut=5 floor=-5 deepest=-5 first=400 blasted=400 widen=0 deepen=0 keep=1500
python futures.py figure closed alone kept
python futures.py film closed alone kept three-futures.mp4
```

The first two take about 10 minutes each, and the last about 40.
