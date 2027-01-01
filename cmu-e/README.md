# CMU-E: a one-story ADU in concrete block

A detached one-bedroom house of 930 SF at 11910 Hood Landing Rd., Jacksonville, FL 32258: living room and kitchen under a
vaulted ceiling, office, bedroom, master bath with a curbless shower, half bath, laundry. Block walls with foam and synthetic
stucco outside, square corners only, a gable roof on wood trusses, slab on grade, all-electric.

Everything is made from one file of sizes, [design.py](design.py): the plan set, the report, the 3D model, the pictures and the
walk-through film. Change a number there, run one command, and all of them follow.

**Status: a first complete pass, not for construction.** Nothing is signed or sealed. The engineer of record, the truss maker,
the septic contractor and the City still have to do their parts. What is open: [NOTES.md](NOTES.md).

## What to look at

| for | file |
|---|---|
| **The plan set**, 43 sheets, 22 x 17 (ANSI C) | `out/cmue_set_ansic.pdf` |
| The same set in the three PDFs the City takes | `out/cmue_architectural_ansic.pdf`, `cmue_structural_ansic.pdf`, `cmue_site_ansic.pdf` |
| Reference sheets X-1 to X-9: furniture and views, corner tapes, room to turn, gravity septic; from X-5 on: what may come after move-in | `out/cmue_reference_ansic.pdf` |
| Areas, walls, openings, trees, drain levels in tables | [out/cmue_report.md](out/cmue_report.md) |
| Corner points for the surveyor | [out/cmue_points.csv](out/cmue_points.csv) |
| 3D model | `out/cmue_adu.blend` |
| Overview pictures and photos | `out/cmue_adu_*.png` |
| Walk-through: 15 stops, page and film | `out/tour/index.html`, `out/tour/cmue_walkthrough_720p.mp4` |

PDFs, pictures, the 3D model and the film are not in git: the commands below make them again.

Start with G-001 (cover), A-101 (floor plan) and A-301 (wall and roof section). The sheet index is on G-001. Sheets are true to
scale on 22 x 17 paper; on 11 x 17 they come out at 64.7%, so use the scale bars.

## Commands

```
python cmu-e/gen_cmue.py                     # everything but pictures and film
python cmu-e/gen_cmue.py --no-model          # the PDFs, report and points only (about half a minute)
python cmu-e/gen_cmue.py --png FOLDER A-101 S-201      # only pictures of these sheets, to look at a change
python cmu-e/gen_blend.py --render           # the 3D model and a quick picture from each side
python cmu-e/gen_blend.py --photo            # photo-like pictures
python cmu-e/tour.py --stills                # the walk-through's 15 stops and its page
python cmu-e/tour.py --film                  # the film: hours, can be stopped and gone on with
python -m pytest cmu-e/test_cmue.py -q       # the checks: run them after every change
```

It needs Python with PyMuPDF and Pillow; Blender 5 for the model and pictures; ffmpeg for the film. The site sheets also read the boundary survey
`site/site_survey.pdf` of this repository, the one file from outside this folder.

## How it is built

| file | what |
|---|---|
| `design.py` | **The house**: every size, position, product, tree and trench. The only file to edit for a change of design |
| `model.py` | Geometry worked out from it: wall lines, block courses, bars, beam steps, trusses, room areas, roots, checks |
| `services.py` | Pipes, ducts, sleeves, outlets, lights, equipment, drain levels, and the check that no hole meets a bar or a pour |
| `sheet.py`, `plan.py`, `book.py` | The sheet with its title strip; drawing tools; the list and order of sheets |
| `links.py` | The products' web pages: what a click in the PDFs opens |
| `general.py`, `siteplan.py`, `struct_.py`, `arch.py`, `elev.py`, `details.py`, `inside.py`, `plumbing.py`, `mech.py`, `elec.py` | The sheets, by trade |
| `later.py` | Sheets X-5 to X-9: what may come after move-in |
| `gen_cmue.py` | Writes `out/` |
| `scene.py`, `pieces.py`, `solids.py` | The house as solids, as it stands at move-in; furniture and fixtures; the shapes they are made of |
| `look.py`, `gen_blend.py` | Materials, light, yard, cameras; the Blender side. See [HOWTO-BLEND.md](HOWTO-BLEND.md) |
| `tour.py` | The walk-through |
| `test_cmue.py` | The checks |

**Axes.** Inches. x = plan east, y = plan north, z = up from the finished floor. The origin K1 is the outside corner of the block at the SW.
True north is about 41 degrees clockwise of plan north.

**Walls** are named by the side they face: W, N, E, S for the main rectangle, B (north) and R (east) for the nook. Positions along a wall run clockwise,
seen from above, from its first corner. Stud walls are P-MID, P-BED and so on (A-104).

**The 8" module.** Every block wall is a whole number of 8" modules and every opening starts and ends on one, so no block is cut but the sill course
under W1, for the granite. Keep it that way: the tests fail otherwise.

**At move-in, and after it.** The 43 sheets for permit and bid show what is there at move-in and name nothing that may come after it: that is on X-5 to X-9. What is
built now to make it possible, such as blocking in the bath walls or an open bay under the counter, is in the contract and due at move-in: the twelve provisions of G-003.
The 3D model, the pictures and the film show the house at move-in. The tests check all of it.

**What the checks prove:** floor area and setbacks; the module; no two stacked joints; bars at 48" at most and beside openings; beam depth; the bedroom's
escape window; room in front of and beside the bath fixtures; roots; the raised ground beside the walls; septic distances and levels; no hole through a bar or pour; no words over words on
any sheet; smallest print; every sheet and detail that is named exists; no sheet for permit or bid names what comes after move-in; the 3D model closed and in agreement with the plan; the film's camera going
only through door openings.

## Notes

[NOTES.md](NOTES.md) says why the house is as it is and what is still open. By subject: [code and permit](notes/code-permit.md),
[structure](notes/structure.md), [envelope](notes/envelope.md), [site and septic](notes/site-septic.md), [trees](notes/trees.md),
[plumbing](notes/plumbing.md), [mechanical](notes/mechanical.md), [electrical](notes/electrical.md), [interiors](notes/interiors.md).
