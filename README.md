# ADU

Designs of a small guest house. Two parts that share no code:

- **CMU designs** (concrete block, the current work): `cmu2/`, `cmu-e/` and others, with the ground water study in
  `groundwater/`. Start with the `README.md` in each folder.
- **Curved-wall house** (the older design): outline geometry, floorplan SVG generation and an interactive editor.
  The rest of this page is about it.

## Setup

Requires Python 3.12+.

```
pip install -e .
```

This installs the `shared` and `floorplan` packages in editable mode so all scripts can import them.

To also install test dependencies:

```
pip install -e ".[test]"
```

The `survey/adjust_pentagon.py` script requires numpy and scipy:

```
pip install -e ".[adjust]"
```

## Usage

Regenerate all output files (SVG/PDF/PNG/3D):

```
python gen_all.py
```

This reads the database (`app/adu.db`) — the authoritative source for all
building geometry — and runs each generator (in-process where a handler
exists, subprocess otherwise; see `GENERATORS.md`). It captures `git
describe` once before generating, so all title blocks show the same version
even though writing the first SVG dirties the working tree.

Individual scripts can also be run standalone (they fall back to a live `git describe` and use the seed `floorplan/` modules rather than the DB):

```
python survey/gen_path_svg.py        # → survey/path_area.svg
python floorplan/gen_floorplan.py    # → floorplan/floorplan.svg
python walls/gen_walls.py            # → walls/walls.svg, walls/all_walls.svg
python span/gen_span.py              # → span/span.svg
python span/gen_span_minmax.py       # → span/span_minmax.svg
python span/gen_span_min.py          # → span/span_min.svg
```

## Interactive Editor

Start the interactive ADU Editor:

```
python run_app.py
```

This starts the Flask server on `127.0.0.1:5000` and opens the app in your default browser. Use `--port <PORT>` to change the port or `--no-browser` to start without opening a browser.

## Tests

```
python check.py
```

This runs the tests of the parts that changed since they last passed (`python check.py all` runs everything);
after the commit, `python check.py --build` runs their generators. Plain `pytest` runs the tests of the curved-wall
house only.

## Project Structure

```
shared/              Common types, geometry, survey computation, SVG utilities
floorplan/           Building design: geometry, layout, constants, SVG renderer (seed source)
walls/               Outer wall construction detail drawing
span/                N-S span measurement and rotation analysis
survey/              Survey scripts and data
roof/                Roof outline generation
site/                Site plan (building on survey parcel PDF)
scad/                OpenSCAD 3D models, glTF export, line drawings
blend/               Blender 3D model generation (see blend/README.md)
plumbing/            Plumbing plan generation
app/                 Interactive Flask editor + SQLite database (authoritative)
tests/               Unit tests
```

See `CURVED.md` for detailed file descriptions, dependency graph, and naming
conventions; `GENERATORS.md` for the generator/output inventory; and
`app/ARCHITECTURE.md` for the editor internals.
