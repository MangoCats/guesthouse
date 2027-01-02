# Ground water at the drainfield: simulation, 1871 to now

Made by `python groundwater/gen_groundwater.py`. Depths are inches below today's ground. "36"" is what the trenches need as drawn on X-4. Middle value first, then the range that holds 80% of the answers.

## Results, 1991 to 2026

| | Your readings alone | Readings + Albany soil map (21") | Readings + Sapelo soil map (12") |
|---|---|---|---|
| **Wet-season high of a normal year: held 30 days running** | 41" (36 to 57) | 33" (26 to 38) | 18" (17 to 19) |
| Held 14 days running | 38" (32 to 54) | 30" (20 to 36) | 15" (14 to 17) |
| Average of the wettest 30 days | 37" (30 to 54) | 28" (19 to 34) | 13" (12 to 16) |
| Held 30 days in the wettest year of ten | 36" (29 to 41) | 31" (21 to 36) | 16" (16 to 17) |
| **Chance that the wet-season high is above 36"** | **10%** | **76%** | **100%** |
| The same, if 14 days count | 32% | 92% | 100% |
| Days a year above 36" | 25 (9 to 92) | 135 (54 to 218) | 260 (206 to 327) |
| Days a year within 6" of the surface | 0 (0 to 1) | 0 (0 to 3) | 5 (0 to 11) |
| Typical gap between model and readings | 4" | 9" | 23" |

The Sapelo column rests on few parameter sets (17 different ones): almost nothing that is that wet agrees with the readings.

"Wet-season high" as the State uses it: the highest saturated level in most years, lasting several weeks; soil tables leave out what lasts under 30 days. Rule and sources: [RULES.md](../RULES.md).

![this autumn](recent.png)

![every year](years.png)

![months](months.png)

## The two rules, as this model sees them

| | 12" down | 24" down | 36" down | 48" down |
|---|---|---|---|---|
| Rise per inch of rain that reaches the water | 11.0" (4.6 to 43.2) | 4.9" (3.6 to 8.7) | 4.4" (3.4 to 7.2) | 4.2" (3.3 to 6.7) |

| Fall per day without rain | 20" to 28" down | 32" to 40" down |
|---|---|---|
| December and January | 0.57" (0.27 to 1.13) | 0.24" (0.10 to 0.50) |
| May to July | 1.10" (0.64 to 1.88) | 0.51" (0.23 to 0.95) |

## How far to trust it

**Against real wells.** Tuned on the first years of each, then run on without looking:

| Well | Days not seen | Typical error | Lean | Days above 35": model, real |
|---|---|---|---|---|
| Osceola forest | 381 | 14" | 8" too wet | 91%, 62% |
| Barberville | 2,430 | 22" | 4" too wet | 43%, 46% |
| Mascotte | 15,950 | 14" | 5" too wet | 53%, 44% |

![wells](wells.png)

**Eleven days of readings, tried where the answer is known.** 15 windows like the owner's were cut from those wells and the model was fitted to nine readings each. The real share of days above 35" lay inside the forecast range 12 times of 15; the middle forecast was off by 16 percentage points on average. The error allowance (`WIDEN` in run.py) was set so that this comes out near 80%. The three wells also shaped the starting ranges, so this test is a little kind to the model.

## What is not in it

- The septic water itself: it raises the water under the trenches above what is shown here.
- The roof, the raised ground and any trees taken down.
- The ground is taken as level with the bore hole; nobody has measured it yet.
- Summer storms at the site itself: before October 2018 the rain is from gauges 7 to 24 miles away.
- The official wet-season level: the soil evaluator reads that from marks in the soil, not from a simulation.
