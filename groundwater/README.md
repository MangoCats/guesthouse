# Ground water simulation

How high does the water stand at the drainfield of the guest house, and how often is it above the 35" that gravity trenches need? A daily water balance, run on every day of rain since 1871.

`python groundwater/gen_groundwater.py` does everything in about two minutes and writes `out/groundwater_report.md` with its charts. Results: see that report. It needs numpy and matplotlib.

## After a new bore hole reading

Add a line to `READINGS` in `data.py`, then run with `--refresh` (it fetches the rain again; NOAA is a day or two behind).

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

Rain: the volunteer gauge at Fruit Cove (2 miles, since October 2018), then NAS Jacksonville (1945), Jacksonville airport (1938), downtown (1871 to 1956). NAS and the airport are scaled to Fruit Cove's total.

**Left out on purpose:** the USGS well at Vineland. It is on a tree farm, and from 1972 on its level jumps about daily, as if watered. The model does badly there.

It is not a soil evaluation: the evaluator's wet-season level decides.
