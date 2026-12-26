# HOWTO: the Blender model of the CMU2 ADU

`out/cmu2_adu.blend` is a 3D model generated from the design in `design.py`.
Nobody draws it by hand: change the design, run one command, and the model is
rebuilt to match.

## Regenerate the model

From the repo root:

1. Edit `cmu2/design.py` as for any design change.
2. Rebuild:

   ```
   python cmu2/gen_blend.py
   ```

   It takes a few seconds and ends with a line like
   `242 objects, 1119 blocks, ... all solids closed`.
3. If the .blend is already open in Blender, use **File > Revert** to load the
   new version.

`gen_cmu2.py` (the drawing set) does **not** rebuild the model, so run both
after a design change. The .blend is not tracked in git: a fresh clone has
none until you run the command.

**Don't edit `cmu2_adu.blend`.** Every run replaces it. To keep your own
lighting, cameras or edits, save a copy under another name.

### Options

| command | result |
|---|---|
| `python cmu2/gen_blend.py` | `cmu2/out/cmu2_adu.blend` |
| `... --render` | also a PNG from each of the seven cameras, `cmu2/out/cmu2_adu_<camera>.png` (about 15 seconds in all) |
| `... --doors 0` | interior doors closed; any angle works, the default is 90. Outside doors are always closed. |

### Requirements

- Blender: the newest version under `C:\Program Files\Blender Foundation` is
  used. Set `BLENDER_EXE` to use another. Built and tested with 5.1.
- PyMuPDF, as for the drawings.

## Find your way around the file

- 1 Blender unit = 1 foot. z = 0 is the finished floor, +Y is plan north, and
  the origin is the SW block corner, as in `design.py` (which is in inches).
- **Collections** 01 to 12 group the parts: foundation, masonry, cast
  concrete, envelope finishes, notch beam, roof, partitions, windows and
  doors, fixtures and furniture, equipment, site, and *12 Later, water heater ducts*:
  not built for first occupancy (CMU2-4), so it is off in every view layer. To see it, tick
  its box in the Outliner.
- **View layers** (top right of the window): *Complete*, *Structure only*
  (bare block and concrete, no roof) and *Interior (roof off)*.
- Objects are named after the design ids: `CMU W`, `Tie beam E`,
  `Window W3-MB frame`, `P-KIT-S studs`. Many also carry facts from the design
  under Object Properties > Custom Properties.
- Each hinged door is its own object with its origin on the hinge: rotate it
  about Z to swing it.

## How it works

```
design.py ──→ cmu2_model.Model ──→ blend_model.py ──→ gen_blend.py ──→ cmu2_adu.blend
              + drawing code      solids, in inches   headless Blender
```

1. **`blend_model.py`** (plain Python, no Blender) turns the design into a
   list of closed solids. It asks the same code that makes the drawings:
   block courses, lintels, stepped block tops and the roof plane from
   `cmu2_model.py`; the roof outline from `gen_cmu2.py`; door swings and fixture
   positions from `gen_furnish.py`; window types, the shower floor and outdoor
   units from `gen_sheets.py`; the parcel from `gen_site.py`.
2. **`gen_blend.py`** passes the list to Blender running without a window.
   Blender makes the objects, cuts the round holes (window RW1 and the pipe
   and vent sleeves), adds materials, light, cameras and view layers, and
   saves.
3. **Checks:** Blender reports any solid that is open or inside out, any round
   hole that was not cut and any slab or roof layer with the wrong volume.
   The command then stops with `bad geometry in the .blend` and lists them.
   The file has already been saved by then, so don't use it until a run
   finishes clean.

## What follows the design, and what doesn't

**Updates by itself:** wall lengths and corners, block layout, openings,
lintels, tie beam, roof slope and layers, partitions, doors, foundation and grade, shower,
fixture positions and the building's place on the parcel.

**Set in the model code**, because the design doesn't record it:

| to change | edit |
|---|---|
| interior door height, window frame size, mini-split height, outdoor unit height | `ASSUMED` in `blend_model.py` |
| ERV and its rails | `ERV_HANG` in `design.py` (also draws the M-101 detail) |
| shape and height of furniture and appliances | `fixture_solids` in `blend_model.py` |
| colours and finishes | `MATERIALS` in `gen_blend.py` |
| cameras | `cams` in `manifest`, `gen_blend.py` |
| view layers | `LAYERS` in `gen_blend.py` |

If the design later fixes one of the assumed values, read it from there and
delete the assumption.

**Simplified or left out:** blocks are solid (no cells, grout or rebar);
partitions are a solid core with plywood skins (no studs, plates or headers).
There are no pipes, ducts, wiring, line sets, light coves, range hood, trees
or X-3 screen wall. Don't take quantities for those from the model.

## Add something new

- **Another opening, partition or wall run:** nothing to do here. A new window
  also needs its row in `gen_sheets.WINDOWS`, as the schedule does.
- **A new kind of fixture:** add its form to `fixture_solids`: a list of
  `(material, plan outline, bottom, top)` in the fixture's own frame, x across
  and y out from its back. Kinds with no solid go in `NOT_SOLID`.
- **A new kind of building part:** write a function like `roof` or `equipment`
  that calls `sc.add(name, collection, material, mesh)`, and call it from
  `build`. Names must be unique, and the material must be in `MATERIALS`.

Then run the 3D tests (closed solids, wall volume, roof heights, a design edit
that must move the model, and a real Blender build):

```
python -m pytest cmu2/test_cmu2.py -q -k blend
```

## If it fails

| message | cause |
|---|---|
| `Blender not found` | install Blender or set `BLENDER_EXE` |
| `no 3D form for fixture kind '...'` | a new `kind` in `FIXTURES`: see above |
| `KeyError` naming a window | no row in `gen_sheets.WINDOWS` |
| `duplicate object names` | two parts were given the same name |
| `bad geometry in the .blend` | the listed parts are open, inside out or uncut: usually an opening that runs past the end of its wall or into another. Check the last design edit, and any `WARNING:` lines above it |
| `Blender failed` | Blender's own error follows |
