# ADU Project

Designs of a small guest house (ADU). The repository has two parts that share no code:

| Part | Folders | Read first |
|---|---|---|
| **CMU designs** (concrete block; the current work) and the ground water study | `cmu2/`, `cmu-e/`, `cmu-e-porch/`, `cmu/`, `groundwater/` | the `README.md` in the folder |
| **Curved-wall house** (the older design, with its interactive editor) | everything else: `app/`, `shared/`, `floorplan/`, `walls/`, `span/`, `survey/`, `roof/`, `site/`, `scad/`, `blend/`, `plumbing/`, `elevations/`, `tests/`, `opts/`, `gen_all.py` ... | [CURVED.md](CURVED.md), always before changing any of it; [HOWTO.md](HOWTO.md) for step-by-step tasks |

The one file both parts read is the boundary survey, `site/site_survey.pdf`. Keep it so: no CMU file imports or reads from the curved part, and the other way round. `test_areas.py` checks that.
[GENERATORS.md](GENERATORS.md) lists every generator with its outputs.

## Workflow

Work on one part never tests or builds the other. `check.py` sees which files changed since an area (`cmu`, `cmu2`, `cmu-e`, `cmu-e-porch`, `groundwater`, `curved`) last passed or was last built, and runs only that:

1. `python check.py` runs the tests that the change needs, in parallel. All have to pass.
2. Commit. The summary shall be 25 words or less, and shall not include "Co-Authored-By: Claude".
3. `python check.py --build` runs the generators of the areas whose files changed. A change to notes (`*.md`) alone builds nothing.

Do this after each successful completed request. `python check.py --status` says what would run; `python check.py cmu2` runs one area whether it changed or not. Do not run `gen_all.py` or `tests/` for CMU work.

## CMU designs

- **Change only the design you were asked to change.** Commit by explicit path, never `git commit -a` or `git add` of a whole CMU folder: private working papers lie beside the files.
- Each folder is complete in itself, and some modules have the same names: never test two folders in one pytest run (`check.py` keeps them apart).
- `cmu2/` (CMU2): the cost-down version; it started as a copy of `cmu/` on 2026-12-25. `gen_cmu2.py` writes the sheet set, report and points to `cmu2/out/` and rebuilds the 3D model (if Blender is installed).
- `cmu-e/` (CMU-E): a separate design, gable roof on trusses, vaulted living room. `gen_cmue.py` writes PDFs, report, points and the 3D model. Its documents, sheets, code comments and file names stand alone: they must not mention the other designs or its own history; a test checks that.
- `cmu-e-porch/`: a separate study with its own copy of the files (main roof over the porch). Change it only when asked. Its generator is `study.py`; it has no tests.
- `cmu/`: the first CMU design. `gen_cmu.py` builds only `cmu_set_ansic.pdf`, `cmu_report.md`, `cmu_points.csv` and `cmu_overlay_a200_letter.pdf`.
- `gen_cmu.py --all` and `gen_cmu2.py --all` also write the standalone drawings: only when asked for.
- `groundwater/`: ground water at the drainfield, 1871 to now. Its `facts.py` is the one source of soil and water figures; a test compares the designs with it.
