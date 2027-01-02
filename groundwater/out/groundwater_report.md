# Ground water at the drainfield: simulation, 1871 to now

Made by `python groundwater/gen_groundwater.py`. Depths are inches below today's ground. "35"" is what the trenches need as drawn on X-4. Middle value first, then the range that holds 80% of the answers.

## Results, 1991 to 2026

| | Your readings alone | Readings + Albany soil map (21") | Readings + Sapelo soil map (12") |
|---|---|---|---|
| Water in the wettest 30 days of a normal year | 37" (30 to 54) | 29" (24 to 35) | 14" (12 to 19) |
| The same, in the wettest year of ten | 29" (21 to 35) | 25" (18 to 32) | 11" (7 to 13) |
| Days a year above 35" | 20 (8 to 74) | 87 (26 to 160) | 208 (144 to 321) |
| Years in ten with 30 days averaging above 35" | 4 (1 to 9) | 9 (5 to 10) | 9 (9 to 10) |
| Chance that a normal year goes above 35" for 30 days | 36% | 90% | 100% |
| Days a year within 6" of the surface | 0 (0 to 1) | 0 (0 to 3) | 5 (1 to 11) |
| Typical gap between model and readings | 4" | 8" | 23" |

The Sapelo column rests on few parameter sets (49 different ones): almost nothing that is that wet agrees with the readings.

![this autumn](recent.png)

![every year](years.png)

![months](months.png)

## The two rules, as this model sees them

| | 12" down | 24" down | 36" down | 48" down |
|---|---|---|---|---|
| Rise per inch of rain that reaches the water | 11.0" (4.6 to 43.2) | 4.9" (3.6 to 8.7) | 4.4" (3.4 to 7.2) | 4.2" (3.3 to 6.7) |

| Fall per day without rain | 20" to 28" down | 32" to 40" down |
|---|---|---|
| December and January | 0.77" (0.37 to 1.44) | 0.28" (0.13 to 0.57) |
| May to July | 1.39" (0.80 to 2.30) | 0.60" (0.31 to 1.09) |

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
