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

   It takes about 10 seconds and ends with a line like
   `463 objects, 1253 blocks, ... all solids closed`.
3. If the .blend is already open in Blender, use **File > Revert** to load the
   new version.

**`gen_cmu2.py` (the drawing set) rebuilds the model too,** at the same time as the PDFs, so after a design
change that one command is enough. Without Blender it says so and makes the PDFs; `--no-model` leaves the model
as it is. It does not make the pictures: run `--render` or `--photo` for those. The .blend is not tracked in git: a fresh clone has
none until you run the command.

**Don't edit `cmu2_adu.blend`.** Every run replaces it. To keep your own
lighting, cameras or edits, save a copy under another name.

### Options

| command | result |
|---|---|
| `python cmu2/gen_blend.py` | `cmu2/out/cmu2_adu.blend` |
| `... --render` | also a PNG from each of the seven cameras, `cmu2/out/cmu2_adu_<camera>.png` (about 15 seconds in all) |
| `... --photo` | also photo-like renderings from the nine eye-level cameras, `cmu2/out/cmu2_adu_photo_<view>.png`; minutes each, see below |
| `... --photo Living Bedroom --size 640` | only these views, small: a quick test |
| `... --doors 0` | interior doors closed; any angle works. Without it: 90 in the file and the overviews, closed in the photos. Outside doors are always closed. |

## Photo renderings

`--photo` takes the rooms and the outside as a camera would: textured finishes,
daylight, the yard behind the windows. It uses Cycles on the processor.

- **Views:** Living; Living, high windows; Living, plywood wall; Kitchen; Bedroom; Office; Entry;
  Notch; East side. Put a name with spaces in quotes. They are `VIEWS` in `blend_look.py`: eye, a point straight
  ahead, lens, exposure, white balance. The cameras are level, so walls stay upright.
- **Size and quality:** `--size` is the width in pixels, `--samples` the light samples. Try a view at
  `--size 640 --samples 24` first (about 15 seconds each).
- **Try a color:** `--color limewash=#8C483A`, as often as needed, with any name in `MATERIALS`. It writes
  `cmu2_adu_trial.blend` and `cmu2_adu_trial_photo_...`, so the real model stays as designed.
- **In Blender:** open the .blend and press F12 for the first view. For another, select its `Photo: ...` camera, press Ctrl+Numpad 0,
  and copy its *exposure* and *white balance* (Object Properties > Custom Properties) to Render Properties > Color Management.

## Walkthrough film

`python cmu2/blend_tour_full.py --fresh` renders the walk through the house, 1280 x 720 at 15 frames a second, to
`cmu2/out/tour/cmu2_walkthrough_full_720p.mp4` (needs ffmpeg; not tracked in git). Run `gen_cmu2.py` first.

- **Time:** about 4 hours; `--plan` tells the number of frames. It runs at low priority. After a break, run it again **without** `--fresh`: it goes on where it stopped.
- **Model:** it copies the model when it starts, so you can rebuild the set in the meantime.
- **Path:** `HERO` has the 15 stops, `build_timeline` the way between them. The camera uses the door openings only, and D1 opens for it; a test checks both.

**True to the design:** every wall, opening, block and joint, cove, soffit, ceiling slope, door, fixture position and overall size.

**Not from the design:**
- **Colors** are read from the makers' photos or assumed, and a screen is not a sample. Order the cards (A-602).
- **Species and sheets:** the plywood is drawn as a light veneer in 4 x 8 sheets, upright, from each wall's start (`SHEET`).
- **Shapes** of furniture, handles, door casings (`CASING`) and the range hood (`HOOD`): plain stand-ins.
- **The yard** (`13 Scenery, not surveyed`): the fences follow the S and W lines; the cedar is at its taped place; the spread of the bamboo
  and the other trees are invented. The main house is not there.
- **Light:** one sun, from plan SW and 55 degrees up, not a date or hour. Soft light is added inside each window (`WINDOW`), as a long exposure would
  gather. Don't judge daylight, glare or shade from these pictures.

### Requirements

- Blender: the newest version under `C:\Program Files\Blender Foundation` is
  used. Set `BLENDER_EXE` to use another. Built and tested with 5.1.
- PyMuPDF, as for the drawings.

## Find your way around the file

- 1 Blender unit = 1 foot. z = 0 is the finished floor, +Y is plan north, and
  the origin is the SW block corner, as in `design.py` (which is in inches).
- **Collections** 01 to 13 group the parts: foundation, masonry, cast
  concrete, envelope finishes, notch beam, roof, partitions, windows and
  doors, fixtures and furniture, equipment, site, and *12 Later, water heater ducts*:
  not built for first occupancy (CMU2-4), so it is off in every view layer. To see it, tick
  its box in the Outliner. *13 Scenery, not surveyed* is on only in *Photo*.
- **View layers** (top right of the window): *Complete*, *Structure only*
  (bare block and concrete, no roof), *Interior (roof off)* and *Photo* (everything, with the yard).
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
   **`blend_finish.py`** (plain Python too) adds what shows close up: paint on every block and
   joint as laid, coves and soffits from `gen_coves.py` (A-105), plywood joints, casings, furniture.
2. **`gen_blend.py`** passes the list to Blender running without a window.
   Blender makes the objects, cuts the round holes (window RW1 and the pipe
   and vent sleeves), adds materials, light, cameras and view layers, and
   saves. **`blend_look.py`** gives it the textures (computed, no image files), the sky, the yard and the photo cameras.
3. **Checks:** Blender reports any solid that is open or inside out, any round
   hole that was not cut and any slab or roof layer with the wrong volume.
   The command then stops with `bad geometry in the .blend` and lists them.
   The file has already been saved by then, so don't use it until a run
   finishes clean.

## What follows the design, and what doesn't

**Updates by itself:** wall lengths and corners, block layout, openings,
lintels, tie beam, roof slope and layers, partitions, doors and their heights, foundation and grade, shower,
window frame depth, indoor and outdoor heat pump units, emergency disconnect, hose bibbs, kitchen counter and sink heights,
fixture positions and the building's place on the parcel.

**Set in the model code**, because the design doesn't record it:

| to change | edit |
|---|---|
| width of the window frames' face, roof seam width, roof edge metal | `ASSUMED` in `blend_model.py` |
| ERV and its rails | `ERV_HANG` in `design.py` (also draws the M-101 detail) |
| shape and height of furniture and appliances | `fixture_solids` in `blend_model.py` |
| furniture in the round: sofa, chairs, beds | `furniture` in `blend_finish.py` |
| colours | `MATERIALS` in `gen_blend.py` |
| textures | `textures` in `blend_look.py` |
| photo views, sun, sky, yard | `VIEWS`, `SUN`, `SKY`, `scenery` in `blend_look.py` |
| cameras | `cams` in `manifest`, `gen_blend.py` |
| view layers | `LAYERS` in `gen_blend.py` |

**One source:** a size that a drawing shows or states belongs in `design.py`, once, and both the drawings and the model read it
there. If the design later fixes one of the assumed values, move it there and delete the assumption
(`test_3d_model_and_drawings_share_one_source`).

**Simplified or left out:** blocks are solid (no cells, grout or rebar);
partitions are a solid core with plywood skins (no studs, plates or headers).
There are no pipes, ducts, wiring, line sets, lights, outlets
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
