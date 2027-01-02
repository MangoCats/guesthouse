# Ground water simulation

How high does the water stand at the drainfield of the guest house, and how often is it above the 35" that gravity trenches need? A daily water balance, run on every day of rain since 1871.

`python groundwater/gen_groundwater.py` does everything in about two minutes and writes `out/groundwater_report.md` with its charts. Results: see that report. It needs numpy and matplotlib.

## After a new bore hole reading

Add a line to `READINGS` in `data.py`, then run with `--refresh` (it fetches the rain again; NOAA is a day or two behind).

## Keep the project in step

`facts.py` holds the current figures on soil and water; the designs in `cmu-e/` and `cmu2/` repeat them. When a new run changes a figure: change `facts.py`, run `python -m pytest groundwater -q` (by itself: other folders have modules of the same names), and correct each file that the test names.
`cmu/` is frozen and keeps its older figures.

[RULES.md](RULES.md): what Florida asks for, how often and how long the water has to stand at a level for it to count, and the flood zone.

## How it works

| file | what |
|---|---|
| `data.py` | rain and temperature (NOAA), three test wells (USGS), the readings |
| `model.py` | the water balance: dry soil fills first, the rest takes days to arrive, the rise per inch depends on the depth, evaporation fades with depth, drainage grows with height |
| `wells.py` | tunes the model on the first years of each test well and runs on through the years it has not seen |
| `check.py` | tries the method where the answer is known: fits nine readings from 11 days of a test well, forecasts the whole record |
| `run.py` | fits the model to the bore hole, alone and with what the soil map says for each of two soils; runs the fits from 1871 |
| `report.py` | charts and report |

Every answer comes from many parameter sets, not one. Evaporation is held to what was measured on Florida pine flatwoods, 27" to 42" a year.

The "Albany" and "Sapelo" runs add the soil map's figure to the readings: the line between those two soils runs 20 to 45 ft from the drainfield. Best estimate: readings and Albany, because the bore hole shows no dark layer.

Rain: the volunteer gauge at Fruit Cove (2 miles, since October 2018), then NAS Jacksonville (1945), Jacksonville airport (1938), downtown (1871 to 1956). NAS and the airport are scaled to Fruit Cove's total.

**Left out on purpose:** the USGS well at Vineland. It is on a tree farm, and from 1972 on its level jumps about daily, as if watered. The model does badly there.

It is not a soil evaluation: the evaluator's wet-season level decides.
