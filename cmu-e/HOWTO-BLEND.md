# The 3D model, the pictures and the walk-through

```
python cmu-e/gen_blend.py                    # out/cmue_adu.blend
python cmu-e/gen_blend.py --render           # also nine overview pictures: from above, each side, the bare structure, the rooms with the roof off
python cmu-e/gen_blend.py --photo            # also the photo views, minutes each
python cmu-e/gen_blend.py --photo Kitchen Entry --size 640 --samples 24        # these only, small: a test
python cmu-e/gen_blend.py --doors 0          # inside doors shut
python cmu-e/gen_blend.py --color limewash=#8C483A     # try a color; written apart as cmue_adu_trial
python cmu-e/tour.py --stills [01 05 ...]    # the walk-through's stops, and out/tour/index.html
python cmu-e/tour.py --plan                  # how long the film is
python cmu-e/tour.py --film                  # the film
```

Blender is found in its usual folder, or set `BLENDER_EXE`. No window opens. **Don't edit the .blend by hand:** the next run replaces it.

## How it works

1. `scene.py` builds the house as closed solids in plain Python, from the same `design.py`, `model.py` and `services.py` as the sheets: every block of
   every course, beams and pours, foam, trusses, stud walls and plywood, doors, windows, fixtures, furniture, equipment, outlets and lights. Furniture shapes are in `pieces.py`.
2. `gen_blend.py` hands them to Blender, which checks that each solid is closed and the right way out, then adds the materials, the sun and sky, the yard and the
   cameras of `look.py`, and saves.
3. `tour.py` opens the finished model and moves one camera.

Units in Blender: 1 = 1 foot, z = 0 at the finished floor, +Y = plan north. The parts are sorted into numbered collections: 01 foundation, 02 masonry,
03 poured concrete, 04 finishes on the walls, 05 roof framing, 06 inside walls, 07 windows and doors, 08 fixtures and furniture, 09 equipment, 10 site,
11 scenery, 12 roof covering and soffits, 13 ceilings. The view layers "Structure only" and "Interior (roof off)" switch some of them off.

## What it does not show

- What may come after move-in (X-5 to X-9). The house stands as it is on that day, with the owner's furniture and machines in it, the washed stone under the eaves and the landing at the porch.
- Reinforcing bars, pipes, wires, ducts in the attic, insulation, steel ties and truss plates. They are on the S, P, E and M sheets.
- The yard is scenery: fences, bamboo and grass by eye. The two cedars, the red maple and the tallow stand where they were taped, at the sizes in [notes/trees.md](notes/trees.md).
- Colors come from the makers' pictures. A screen is not a sample: A-602 asks for real ones.
- Some light is added inside the windows and at the lamps of the laundry, baths and closet, as a photographer's long exposure would gather it. `WINDOW` and `LAMP` in `look.py` set how much.

## The film

- `STOPS` in `tour.py` are the 15 stops: where the eye is, where it looks, lens, exposure. `WALK` is the way between them and the seconds each part takes.
- The camera goes only where a person can: through the door openings, round the furniture, at least 5" from everything. `check_path()` proves it, and a test runs it.
  The entry door and the laundry's kitchen door move for the camera; the other inside doors stand open.
- 1280 x 720, 15 frames a second. Every moving frame is computed; expect several hours. It runs at low priority. Stop it any time and give the same command again:
  finished frames are kept. After a change of the path or the house, start with `--fresh`; the film before it stays as `cmue_walkthrough_720p_last.mp4`.
- The film works from its own copy of the model, so the house can be rebuilt meanwhile.

## Changing it

- A size or position: `design.py`, never here.
- A new thing in the house: a function in `scene.py` that calls `sc.add(name, collection, material, solids...)`; names are unique. A piece of furniture: `pieces.py`.
- A material: `MATERIALS` in `look.py`, with its texture in `textures()`.
- A photo view: `VIEWS` in `look.py`. Test small first.
