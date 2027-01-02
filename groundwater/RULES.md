# What the drainfield's height has to clear

Looked up 2027-01-02. Florida Administrative Code 62-6 (text posted by the Health Department, June 2025), Florida Statutes 381.0065 with the 2026 changes (Ch. 2026-62). Neither change of 2026 found here touches the 24".

## The short answer

It is not a flood level. It is the **ground water in the wettest season of a normal year**: the trench floor has to be at least 24" above it (62-6.006(2)).

| Event | Does it set the drainfield's height? |
|---|---|
| Wet-season water, most years | **Yes: 24" below the trench floor** |
| 2-year flood | Yes: the lot there may not flood more often than once in two years; fill has to bring it above that flood (62-6.006(6)) |
| 10-year flood | Only in the floodways of the Suwannee and Aucilla rivers (381.0065(4)(s)). Elsewhere the evaluator writes it on the form |
| 100-year flood | Not for the drainfield. It counts for the floor of the house (FBC-R R322) |
| 500-year flood | No |

## How often, how long

**The septic rule gives no number of days and no number of years.** It says "wettest season": the time of year when the water "can normally be expected to be at its highest elevation" (62-6.002(59)). Guidance fills that in:

| Source | How often | How long |
|---|---|---|
| Health Department, training for evaluators, 2015 | "in most years" | "normally persists for several weeks"; soil tables leave out what lasts under 30 days |
| State soil guide (DEP) | - | "a significant period (more than a few weeks)" |
| St. Johns River Water Management District, rule 40C-42 (stormwater, not septic) | "a year with normal rainfall" | - |

So a working reading, ours and not the law's: **the level that the water reaches and holds for about 30 days in more than half of all years.** A peak of a few days after a storm does not count. `run.py` measures it that way (`held`).

## Who decides, and by what

The evaluator, from the soil more than from a water reading (62-6.006(2)): USDA soil maps, soil color and mottling, tight layers, plants, and a visit that weighs the season, past weather and recent rain. A simulation is not on that list. It can back up a case, and so can dated readings.

## At this lot

- **Flood:** FEMA Zone X, minimal hazard: outside the 100-year and the 500-year flood. The nearest 100-year zone is about 420 ft away, its level 10 ft NAVD88; the ground here is at about 24 ft.
- **Soil map:** the drainfield is drawn on Sapelo fine sand, wet-season high typically 12" (6" to 18"), but only 20 to 45 ft from the line to Albany fine sand, 21" (12" to 30"). No county soil map is that exact. The bore hole showed no dark layer, which Sapelo normally has: more like Albany.
- **Simulation:** see [the report](out/groundwater_report.md).

Places were worked out on this computer from maps of the whole neighborhood: parcels (City of Jacksonville), soil (USDA SSURGO), flood zones (FEMA NFHL). County lot lines can be some feet off.

## Sources

- [62-6 F.A.C.](https://pasco.floridahealth.gov/wp-content/uploads/sites/53/2025/06/62-6.pdf): .002(25), (58), (59); .004(3)(d); .006(2), (5), (6)
- [Florida Statutes 381.0065](https://www.flsenate.gov/laws/statutes/2025/381.0065), (4)(s); [Ch. 2026-62, HB 589](https://www.flsenate.gov/Session/Bill/2026/589)
- [Health Department, soil training slides, 2015](https://api.sambuz.com/doc/note-pdf-document-68099) (a copy on another site)
- [DEP, Soil and Water Relationships of Florida's Ecological Communities](https://floridadep.gov/sites/default/files/soil-and-water.pdf), Estimating Seasonal High Saturation
- [Seereeram, Estimating the Seasonal High Water Table](https://www.devoeng.com/workshops/PONDS_Workshop_SJRWMD_Seasonal_High_Water_Table/PONDS_Workshop_SJRWMD_Seasonal_High_Water_Table.pdf), which quotes 40C-42
