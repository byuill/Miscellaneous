# The 1927 crevasses below New Orleans: which model should we build?

**Option 1, "Blast to splay", is now built: see [MODEL.md](MODEL.md). Option 2, "The crevasse nobody closed", is in [FUTURES.md](FUTURES.md). "Was the dynamite needed?" is in [DYNAMITE.md](DYNAMITE.md). The breach on 20 m cells is in [FINE.md](FINE.md).** The rest of this page is the research that led to it, kept as written, with corrections marked.

| File | What it holds |
|---|---|
| [`MODEL.md`](MODEL.md) | the model, how it compares with the cores, how to run it |
| [`FUTURES.md`](FUTURES.md), `futures.py` | 1927 to 2011: closed, left alone, kept open |
| [`DYNAMITE.md`](DYNAMITE.md), `dynamite.py`, `dynamite_film.py` | river levels with and without the breach |
| [`FINE.md`](FINE.md), `fine.py`, `fine_figure.py`, `fine_film.py` | the breach close up, on 20 m cells |
| `splay.py`, `splay.c` | the model |
| `cores.py`, `figures.py`, `film.py`, `make_ground.py` | core readings, figure, animation, 1927 ground |
| `data/` | 1927 ground, river level and cores |
| `README.md` | the options and a recommendation |
| `facts-1927.csv` | dates, flows, widths and deposits, with sources and conflicts |
| `screening.py`, `screening.json` | quick checks on the published numbers |
| `figures/settling.png` | thickness if mud only settled, against the cores |
| `references.md` | papers, photos, data and open models |

## Recommendation

**Build "Blast to splay": Caernarvon from the first charge to the finished mud sheet (option 1).** It has the best evidence to check against, it films well, and one part of it looks unmodelled: how the opening itself grew.

**Then keep it running (option 2)**, to ask what would be there today if nobody had closed it. That reuses the same model and links to `Crevasse-Model` in this repository.

## What is already known

- Caernarvon was opened with dynamite from April 29, 1927. It took ten days and 39 tons.
- It carried 7,800 m³/s on average and 9,254 m³/s at the peak (Day et al. 2016).
- Cores show a clay layer 2–42 cm thick over about 130 km².
- At Junior, at river mile 55, a steamship hit the levee on April 23.
- **Caernarvon has already been modelled.** Khalifa et al. (2025, Tulane) reproduced the deposit with Delft3D. They also found that a flood of the same size would build a splay about 70% smaller now, because the river carries less mud. Their model files are listed as open (CC BY 4.0, 9.4 MB).

A new model should therefore add something and use theirs as a check. From the parts of the paper read here, theirs feeds in a measured flow at the breach. It has no plant growth and no settling of the mud under its own weight. Confirm this in the full text before saying so in a talk.

## Options

| | Simulation | What the audience sees | New? | Can it be checked? | Effort |
|---|---|---|---|---|---|
| **1** | **Blast to splay.** 2D water, sand, silt and clay; the opening widens and deepens from the first charge | Levee opens, water crosses the marsh, mud sheet grows day by day | Growth of the opening; sand near the breach | Best: cores, area, mass, flow, Tulane's model | Medium |
| **2** | **The crevasse nobody closed.** Option 1 run on for decades | Three futures: it heals, builds a splay, or takes the river | Yes for 1927, as far as found | Weak: compare with West Bay, Bayou Brant, Neptune Pass | Medium, after 1 |
| **3** | **Three breaks, one river.** River level with Junior, Caernarvon and the upriver breaks switched on and off | River level at New Orleans with and without the dynamite | A clear "was it needed?" answer | Good if the 1927 gauge records can be had | Small to medium |
| **4** | **Junior against Caernarvon.** A ship strike and a planned blast side by side | Two breaches growing at once | Yes, as far as found | Poor: photos, but no width or flow found yet | Medium |
| **5** | **Splay laboratory.** Hundreds of small runs changing mud, sand, plants and basin depth | A wall of small splays and a map of what makes each kind | Partly: see Nienhuis et al. 2018 | Against published splays | Small with pyDeltaRCM; its rules suit deltas better than a dynamited levee |
| **6** | **1927 flood today** | Then and now, side by side | No: Tulane did this | Against their result | Cite it, do not rebuild |

A **virtual core** goes with any of these: click a point and see the layers the model left there, next to the real core.

## What the quick calculations say

1. **The published numbers fit together.** Mean flow over 108 days gives the published 7.3 × 10¹⁰ m³. Deposit over load gives 56–75% trapped, against 55–75% published. Average thickness comes to 22 cm.
2. **The width matters.** Sources say both 1 km and 2 km. The mean flow needs about 2.8 m of water above the breach floor if it was 1 km wide, or 1.7 m if it was 2 km wide (free flow assumed).
3. **Dynamite probably made most of the opening.** A Dutch dike formula gives only about 80–600 m after 108 days with no blasting. But Bonnet Carré reached 7,000 ft in 1849 with no dynamite reported, so that formula may not suit the Mississippi. This is a good question for the talk.
4. **Settling alone does not explain the cores.** If mud only settled as the water spread, it would be metres thick beside the breach and about 12 cm thick at 7 km. The thickest core is 42 cm. The paper's text puts it about 7 km out, but its plot shows 3.5 km. *Correction: Figure 3c also shows thickness falling steadily with distance, so the settling curve is less wrong than it first looked.* Fast water probably carried mud past the breach, so the model has to pick mud up as well as drop it. The mud mix in this calculation is assumed.

![settling](figures/settling.png)

## Plan for option 1

| Step | Work | Check |
|---|---|---|
| 1 | Ground in 1927: river, levee, marsh, lakes and swamp fringe, from old USGS maps or Tulane's open files | Compare with the 1892 map |
| 2 | 2D water on a 25 km square with 50 m cells | Dam-break and steady-flow answers |
| 3 | Sand, silt, clumped clay, loose clay; picked up and dropped; mud settles under its own weight | Settling test; mass kept |
| 4 | Opening: 1,000 ft at first, more over ten days, then erosion | Flow of 7,080–9,254 m³/s; final width 1–2 km |
| 5 | Run 108 days, and 80 days | 130 km², 2.74 × 10¹⁰ kg, 2–42 cm, 23 cores |
| 6 | Compare with Tulane's result | Same input, both maps |
| 7 | Animation, virtual cores, figures for slides | |

Run time is an estimate: about 9 hours a run on this kind of two-core machine, or 1 hour with bed change sped up ten times.

## Gaps and cautions

- Width (1 or 2 km) and duration (80 or 108 days) disagree between sources. Run both.
- The 1927 ground is the weakest input. Marsh height changes where thin water goes.
- No core table was found. The values were read off the plots in Day et al. (`cores.py`).
- Nothing has been found yet on Junior's width, flow or deposit. The 1927 weather report (Monthly Weather Review Supplement 29) and Corps flow records for 1924–1930 are the places to look.
- About 10,000 people were moved out of St. Bernard and Plaquemines before the blasting. A talk that shows this as an animation should say so.
