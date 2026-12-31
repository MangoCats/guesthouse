# CMU2 design: editable model

**CMU2 is the cost-down version of the CMU design.** It started on 2026-12-25 as an exact copy of
`cmu/` (commit 6479bd8) and is a separate design from then on, with its own model, drawings, notes
and change log. In these files "CMU2" is the design; "CMU" by itself is concrete block, or the
design in `cmu/` where a note says so.

- **Every cost-down change goes here, never in `cmu/`:** cheaper materials, items put off, items the
  owner supplies or builds. One row each in [COST-DOWN.md](COST-DOWN.md), under its CMU2-n number.
- **Roof and energy code:** R-20 rafter roof for now (CMU2-7). G-003 and
  [notes/code-permit.md](notes/code-permit.md) say how the energy code is to be met, and give the R-39 roof
  if that fails.
- **What differs from CMU:** `git diff --no-index cmu/design.py cmu2/design.py`
- **The two sets share their sheet numbers.** The project line, "CMU2 ADU PDQ: COST-DOWN", and the
  FILE box tell the sheets apart. Don't mix them.
- **Test the two folders in separate pytest runs.** Some modules have the same names in both.

A plan model of the CMU / cast-in-place exterior wall, first transcribed from
`11910 Hood Landing Rd. - IFP - 11.29.2026.pdf` (sheets A100 p10 and A200 p12)
and changed a good deal since. It draws every 8" block
interval so you can see where the coursing works and where it doesn't.

**About those IFP drawings:** they are mostly copied from other projects. Beyond the
rough floor plan, nothing in them reflects this design. They are not signed, not sealed
and not approved by anyone. The set in `out/` replaces them.

All CMU2 work stays in this folder. Nothing here imports from, or writes to, `cmu/` or
the rest of the repo (the legacy curved-wall DB / generators). The one file read from
outside it is the boundary survey, `site/site_survey.pdf`.

## Files

`gen_cmu2.py` writes only `cmu2_set_ansic.pdf`, the three PDFs cut from it,
`cmu2_reference_ansic.pdf` (the X sheets), `cmu2_report.md`,
`cmu2_points.csv`, `cmu2_overlay_a200_letter.pdf` (a separate sheet, not in
the set) and the 3D model `cmu2_adu.blend`. Every other `out/` file below is a standalone drawing the set
does not use, written only by `gen_cmu2.py --all`.

| file | what |
|---|---|
| `design.py` | **The editable design.** Exterior chain, openings, wall items, partitions, rooms. Units are inches. |
| `cmu2_model.py` | Chain-walk geometry, closure solver, block-course layout engine |
| `gen_cmu2.py` | Renders `out/` from `design.py` |
| `test_cmu2.py` | Engine tests plus a check that the design still matches the PDF linework |
| `NOTES.md` | Design notes index: owner decisions, open items, and pointers to the topic files |
| `notes/*.md` | Topic notes: code/permit, site/septic, structure, envelope, plumbing, mechanical, electrical, interiors |
| `CHANGELOG.md` | Change notes: each request and its model status, by round |
| `COST-DOWN.md` | **The cost-down changes, one row each** (CMU2-2 on): what changed, what is only put off, what is built ready for later. No prices |
| `out/cmu2_plan_c1.svg` / `.pdf` | Plan with course-1 (odd course) block joints |
| `out/cmu2_plan_c2.svg` / `.pdf` | Same, course 2 (even courses): flip between the two to see the bond |
| `out/cmu2_plan_c1_letter.pdf` / `cmu2_plan_c2_letter.pdf` | The same plans on letter landscape: the plan, cropped to its content and at a true 1:1 aspect, fills the height inside 1/2" margins (about 1:58); title, north arrow, 5' scale bar, legend and floor area in the column on the right. The full-size PDFs and `cmu2_report.md` keep the tables. |
| `out/cmu2_plan_rooms_letter.pdf` | Letter-landscape **room dimensions** plan (course 1 block layout). Same layout as the c1 letter sheet, minus the module rulers, footing outline, stake points, window labels and the removed-wall markup. Changes are drawn normally (no magenta, no Δ). Room labels and dimension values are double size. Clear room dimensions in green, block face / partition face to face, along each room's axes (`Room.axis`, `Room.dims`; the bedroom and closet run at 30°). Doorways count as wall. |
| `out/cmu2_plan_furnished_letter.pdf` | Letter-landscape **furnished** plan (`gen_furnish.py`): the rooms view without room dimensions, plus the appliances, plumbing fixtures, furniture, mini-split heads and interior door swings. Data: `design.FIXTURES`, `DOOR_SWINGS`, `FURNISHED_LABELS`. |
| `out/cmu2_overlay_a200_letter.pdf` | Letter-landscape **overlay**: the rooms view with IFP A200 (dimensioned floor plan, p12) redrawn over it in red at the same scale (`gen_overlay.py`). A200's vector linework and text at 1/2" = 1'-0" (3 pt / in), registered at the SW exterior block corner, plan north up. Needs the (untracked) IFP PDF in `cmu2/`; skipped without it. |
| `out/cmu2_sheet_template_ansic.pdf` | The **standard ANSI C (22 x 17) landscape sheet** (`titleblock.py`), blank: bold border, 1" binding / 1/2" margins, 16.000" x 16.000" drawing area, 4.50" MangoCats title strip (wordmark, project, notes, revisions, drawn / checked / date / scale / version / file, sheet title, drawing no. and sheet). Prints on 11x17 at 64.7% with all text >= 8 pt there (>= 12.36 pt on the C sheet); black linework and text, colour only in the black-outlined wordmark letters; no filled backgrounds. |
| `out/cmu2_set_ansic.pdf` | **The ANSI C drawing set**, one PDF, a page per sheet in `gen_sheets.SHEETS` order (`titleblock.write_set`). That list, printed on G-001, is the sheet index. **G** general: cover, work by the owner, energy code (`gen_general.py`). **C-101** site plan on the boundary survey, parcel 1"=40', ADU 1"=10' (`gen_site.py`). **C-102** trees by the owner's tapes (`gen_trees.py`). **S** structural, all first passes for the EOR: notes and questions (S-001), foundation plan with the entry and notch slabs, slab steel, roof framing, wall steel, details (`gen_struct.py`, `titleblock.py`). **A** architectural: floor plan, masonry plan, roof, doors, coves and soffits (A-105), elevations (A-201, A-202), wall section, exterior details (A-302), baths, laundry, walls with every trade (A-403), shower, window and door schedule, finish schedule (A-602) (`titleblock.py`, `gen_coves.py`, `gen_elev.py`, `gen_section.py`, `gen_laundry.py`, `gen_general.py`). **P, M, E**: water, drains, shower pipes, everything under the slab with positions and levels (P-104, `gen_under.py`); ERV, mini-splits, water heater; power, lighting, alarms and data (`gen_sheets.py`, `gen_hpwh.py`). Every scale is one of a triangular scale's edges (`titleblock.ARCH_SCALES`, `SITE_SCALES`, `MECH_SCALES`; read it on the 22 x 17 print); every plan is at 1/4" = 1'-0". Each subject is on one sheet and the others point to it (sheet review, 2026-12-27). Strip notes that don't fit are placed in the drawing area; the build fails if any would be dropped. Text >= 8 pt printed on 11x17 (the survey base on C-101 is an image). |
| `out/cmu2_reference_ansic.pdf` | **The reference sheets**, not part of the set or its numbering ("Reference" in the SHEET box; `titleblock.write_reference`, `gen_sheets.SUPPLEMENTS`): X-1 furnished plan with the sightlines from the master bath window into the bedroom, X-2 corner-stake tape distances, X-3 notch south elevation with a potential future screen wall (`gen_notch.py`), X-4 A-101 with the furniture of X-1, faded room dimensions and the 5'-0" and 3'-0" clearance circles, and the projects put off: X-5 roof water pipe to the bamboo grove (`gen_site.write_later_drain`), X-6 heat pump water heater and its ducts (`gen_hpwh.py`), X-7 LED strips (`gen_sheets.write_lighting`), X-8 panel sound seal, window motors and closet doors (`gen_later.py`); X-9 the gravity septic layout proposed to the septic designer, X-10 its alternate with the tank at the office wall and the house moved (`gen_septic.py`). |
| `out/cmu2_architectural_ansic.pdf`, `cmu2_structural_ansic.pdf`, `cmu2_site_ansic.pdf` | The set cut the way the City takes it (`titleblock.write_parts`, `gen_sheets.PARTS`): G, A, P, M, E; S; C. The same pages with the same sheet numbers. Only the structural one has to be sealed ([notes/code-permit.md](notes/code-permit.md), last section) |
| `out/cmu2_report.md` | Floor areas, run / opening schedules, cut and CIP-fill summary, stake-out table |
| `out/cmu2_points.csv` | Stake-out key points (exterior block face) |
| `gen_stakes.py` | Corner-stake sheet generator (also run by `gen_cmu2.py --all`) |
| `pdf_asdrawn.py` | The as-drawn PDF footprint, used only for "moved vs PDF" comparisons |
| `out/cmu2_stakes.svg` / `.pdf` | **Corner-stake sheet**, 11x17 at 3/16" = 1'-0": the 9 requested corners as exact intersections of the extended wall faces (`CORNER_STAKES` in `design.py`), at the EIFS face, with a full corner-to-corner tape-distance table and the movement vs. the PDF |
| `out/cmu2_tape_distances.pdf` | The corner-to-corner tape-distance table on its own (8.5x11 landscape) |
| `gen_struct.py` | First-pass structural sheets: S-001 notes, S-102 slab steel, S-301 / S-302 wall steel and keep-out zones, S-501 / S-502 details. Guesses for the EOR to confirm. The bars follow the openings, sleeves and electrical boxes |
| `gen_options.py`, `options_draw.py` | Layout study ([notes/layout-options.md](notes/layout-options.md)), not part of the design: writes `out/cmu2_layout_options.pdf`. `gen_cmu2.py` does not run it |
| `gen_section.py` | A-301 wall section (slab, block wall, tie beam, roof edge) |
| `gen_laundry.py` | A-402 laundry: plan, elevation, dryer duct section and W wall blocks, clearance table |
| `gen_shower.py` | P-103: the master bath shower's lines, the hose bibb/rinse station's line and its shutoff (CMU2-35); run alone, it prints every clearance |
| `gen_data.py` | Data cables to the eaves, J8 to J15 (CMU2-31): their rafter bays, holes, clearances and lengths; the detail and the cable table on E-103 |
| `gen_elev.py` | Elevation sheet generator (also run by `gen_cmu2.py --all`; the set uses its drawing code) |
| `blend_model.py`, `gen_blend.py` | **3D model**: `blend_model.py` turns the design into solids (plain Python), `gen_blend.py` has headless Blender write `out/cmu2_adu.blend` (see [HOWTO-BLEND.md](HOWTO-BLEND.md)) |
| `blend_tour_full.py` | The walkthrough film through the 3D model, `out/tour/` ([HOWTO-BLEND.md](HOWTO-BLEND.md)); `blend_tour.py`, `blend_tour_video.py`: its stills and an older short film |
| `blend_finish.py`, `blend_look.py` | The 3D model close up: paint on every block and joint, coves, casings, furniture; textures, daylight, yard and cameras for photo-like renderings (`gen_blend.py --photo`) |
| `gen_roof.py` | Roof plan generator (also run by `gen_cmu2.py --all`; the set uses its drawing code) |
| `out/cmu2_elevations.svg` / `.pdf` | **Exterior elevations**, 11x17 at 3/16" = 1'-0": N / S / E / W projected views with the stepped block tops, the CIP tie beam, rafter roof and standing seam on the roof outline, top-of-roof / lowest-underside dimensions, running-bond joints, openings, high windows and precast lintels (red where they cut into the minimum tie beam), plus the office east wall (OE) seen from the notch at 1/4" = 1'-0" |
| `out/cmu2_elev_north_letter.pdf` / `_south_` / `_east_` / `_west_` | One **letter-landscape elevation** per projected view (`draw_elev_letter`): the view, with its roof-height dims and overall EIFS-face and eave-to-eave dims, scaled uniformly to fill the space inside 1/2" margins right of an information column (about 1:63 to 1:70). The column holds the title, scale and scale bar, heights from FF, roof build-up, overall dims, walls and openings seen (RO, sill, head, lintel), and the legend; no titles on the drawing itself. |
| `out/cmu2_roof.svg` / `.pdf` | **Roof plan**, 11x17 at 1/4" = 1'-0": roof edge over the walls below, edge / overall / overhang dimensions, sharp eave corners R1-R6 with coordinates and heights, roof area |

```
python cmu2/gen_cmu2.py                 # out/: the set, cmu2_report.md, cmu2_points.csv, A200 overlay, 3D model
python cmu2/gen_cmu2.py --no-model      # the same without the 3D model
python cmu2/gen_cmu2.py --all           # also the standalone drawings (not in the set)
python cmu2/gen_blend.py                # the 3D model alone (needs Blender); --render: PNG views; --photo: photo-like
python -m pytest cmu2/test_cmu2.py -q   # not collected by the root pytest config
```

## How the model works

**Exterior chain** (`CHAIN`): the exterior *block face* walked clockwise from
the SW block corner, in the same style as the F-series chain walk. Elements:

- `Line(id, length)` is CMU unless `mat='CIP'`.
- `Arc(id, r, sweep, 'R'|'L')` is always CIP. `r` is the **exterior-face**
  radius; the interior face is `r - 8` (convex, `'R'`) or `r + 8` (concave, `'L'`).
- `Corner(id, 'R'|'L')` is a square block corner.

Tangency is automatic. The two Lines whose length is `SOLVE` (currently the
east wall `E` and the south-east wall `S2`) are solved so the outline closes.
Change any other length and those two absorb it.

**Openings** are placed by offset along a run's exterior face, from its
`start`, its `end`, or its `center`. Runs go clockwise: W runs S→N, N runs W→E,
E runs NW→SE, and so on (see the comment block in `design.py`).
Doors take `hand='RH'|'LH'` (read standing outside, facing the wall: RH means
the hinges are on your right), `swing='in'|'out'` and a `leaf` width. An
outswing leaf is drawn at the outside of the EIFS and an inswing leaf at the
interior block face.

**Block layout rules** (nominal 8" module, 8x8x16 + 8x8x8):

- A run that *ends* at a corner passes through in course 1. The run that
  *starts* there passes through in course 2. This gives running bond at every
  corner. A `Corner(..., flip=True)` reverses that at one corner: C_N2 is
  flipped so NT and OE lay whole blocks corner to corner; C_NW and C_NB are
  flipped so WR, N and NB have their C1 / C2 layouts swapped.
- A piece cut off by an opening starts with a full or half block so that its
  joints continue the course laid unbroken (running bond through the opening
  band).
- Openings split a run into pieces. Each piece is laid from a corner if it has
  one, else from a jamb.
- Where a piece meets a CIP curve, the block stops at the last whole 8" module
  and the remainder is poured with the curve. This shows in tan and is
  reported as **CIP fill**. Where a piece ends at a jamb or a corner, any
  off-module remainder becomes an orange **CUT** block.
- Blue ticks outside each run mark 8" intervals measured from its corner end.

Interior wood partitions are plain centerline polylines in plan coordinates
and are **not** linked to the chain. Move them by hand if you move an exterior
wall.

**Precast lintels** (`LINTEL_*` in `design.py`): every window and door in a
block run gets an 8x8 precast lintel. The lintel bears 8" on the jamb block at
the opening's `head` (80" = 10 courses) and fills the 11th course.

- **Window lintels are flush**, so the rough opening tops out at 80".
- **Door lintels** (D1, D2) have a 2-1/2" recess in the underside over the
  opening. The frame head tucks into it, giving 82-1/2": the rough opening a
  6'-8" prehung door needs.
- Openings separated by a pier narrower than two bearings would share one
  lintel. None do now: W1 moved 8" west, leaving a 16" pier between W1 and D1,
  so their lintels butt on it with 8" bearing each.

The plan draws lintels as dashed blue boxes (L#), and both the panel and
`out/cmu2_report.md` list them. Current findings:

- Every lintel bears 8" on block at both ends, and every lintel end lands on the 8" module measured from its run's
  corner end. The lintel course needs no cut block.

## Elevations, roof plane and tie beam

`ROOF_SLOPE`, `S_WALL_CMU`, `S_WALL_TIE`, `TIE_MIN`, `ROOF_LAYERS`,
`ROOF_SEAM`, `ROOF_OVERHANG` and `ROOF_STRAIGHT` are in `design.py`. All
heights are taken at the exterior block face.

- The roof is a 2:12 monoslope rising to plan north (A300: low eave south,
  high eave north; A400's "2:12 fall to west" label contradicts its own
  drawing).
- **Roof** (CMU2-7), bottom to top: 5/8" gypsum, 2x10 rafters, 19/32" plywood
  (10-1/2"), with standard standing-seam metal on top (drawn as 1-1/2" seams).
  5-1/2" of open-cell foam (R-20) under the plywood. The ceiling's face is the
  tie-beam top plane; the rafters sit on a plate 5/8" above it.
- **Roof edge** (`gen_cmu2.roof_outline`): 12" past the EIFS face, with two
  exceptions:
  - N: a straight edge 12" beyond B, running straight across N from the W
    rake (over the WH alcove's NW corner) to its corner with the E eave.
  - S: the S-wall eave runs straight east until it meets the BD eave line,
    so the notch is roofed over.

  The roof edge is dash-dot on the plans.
- A cast-in-place tie beam caps every block wall, and its top is the roof
  bearing plane. On the S (office south) wall it sits on 6'-8" of block
  (10 courses) and is **15.8375" deep** (14 11/16" + 0.15" + 1"). It was
  deepened from 12" so L1 / L8 clear, raised 0.15" so the beam over the
  W3-MB head (L7) meets the 12" minimum, then raised 1" more (2026-12-19).
  Its top is 7'-11 13/16" (95.84") at the S wall's exterior block face.
- That plane runs from 7'-6 7/16" at the A6 corner (the lowest point) to
  13'-1 3/16" at B.
- Everywhere else the block stops at the highest whole course that leaves at
  least 12" (`TIE_MIN`) of beam, stepping at 8" module joints
  (`Model.cmu_top`).
- **High windows** (`Opening.high`, from the "Elevation with high windows"
  sheet): 2'-0" squares HW1-HW3, evenly spaced on 48" centers
  on N, plus the 24" round RW1 on
  B. Each head sits at the top of the block, so the tie beam is its lintel:
  HW1-3 at 9'-4" to 11'-4", RW1 at 10'-0" to 12'-0".
- **High windows on the block module.** The square windows' jambs sit on the
  8" module: N at 8/32, 56/80 and 104/128, all from the
  run start. The courses they pass through break at them with whole and
  half blocks only, in both bonds (`Model.course_pieces`). A jamb off the
  module raises a warning. The elevations draw the running-bond head joints
  course by course: the bond runs on below sills and above lintels.
- **Lintel clearance under the 12" minimum beam:**
  - L1 (office west window) and L8 (D2, office east door): +1.17". Both
    tops are at 7'-4", 32" north of the S face.
  - All the other precast lintels clear.
- **L7 is the tie beam** (`TIE_LINTEL`; `Model.beam_lintels`). The master
  bath window W3-MB has no precast lintel: the beam drops to its 6'-8" head.
  It keeps the number L7, so D2's lintel stays L8.
  - Over the head the beam is 12.00" deep at the S jamb and 15.33" at the
    N jamb (12" minimum). Before the 0.15" raise it was 11.85". The model
    warns if it drops under the minimum.
- **Roof heights** (green dimensions on the elevations, from FF):
  - Top of roof (top of the standing seam at the N edge): 14'-3 1/2"
    (`ROOF_LAYERS`).
  - Lowest underside of the roof (the S2 / BD eave corner over A6):
    7'-3 5/8".
- **Roof plan** (`out/cmu2_roof.*`, 1/4" = 1'-0", view from above):
  - The roof edge with edge lengths, overall size (41'-5 15/16" x
    35'-9 7/8"), and overhangs from the EIFS face.
  - No rounded eaves (`ROOF_SHARP`): every eave corner is sharp, as the
    walls below it are.
  - Corners R1-R6, with dx / dy from `C_SE` (the stake reference), roof
    underside and top-of-roof heights.
  - Plan area 1143.6 SF (1159.4 SF on the slope).
  - Standing seams are drawn with the slope at 16" o.c. (illustrative).

## 3D model (Blender)

`out/cmu2_adu.blend` is a 3D model of the whole design, generated from
`design.py`. `python cmu2/gen_cmu2.py` rebuilds it with the PDFs (needs Blender);
`python cmu2/gen_blend.py` makes the model alone, and its pictures. Don't
edit the .blend: the next run replaces it.

**[HOWTO-BLEND.md](HOWTO-BLEND.md)** explains regenerating it, how it works,
what it assumes or leaves out, and how to add parts.

## Exterior envelope and floor area

The outside finish is EIFS (CMU2-6): `INSUL_T` (1.5") EPS foam and `EIFS_T` (0.5", allowed for
glue, base coat, meshes and finish) wrap the whole exterior block face and are cut through at
openings. `EIFS_HI` is the top of the heavy mesh, 6'-0" above grade. Floor
area is computed exactly: the outline is offset to each face, with the arcs
treated as true circular segments.

| measured to | area |
|---|---|
| **outside of EIFS (total)** | **931.3 SF** |
| exterior block face | 907.0 SF |
| inside block face | 816.3 SF |

These are the values at this commit. `out/cmu2_report.md` always has the
current ones. Check: the same calculation on the as-drawn PDF footprint gives
892.3 SF, against 892.5 SF from the PDF's own linework polygon and the cover
sheet's "approximately 892 SF".

## What the model shows right now

Current values (2026-12-20 review). `out/cmu2_report.md` is regenerated
with every build and is the authority for every number; this section is a
summary.

- **Areas:** 931.3 SF to outside of EIFS, 907.0 SF to the exterior block
  face, 816.3 SF inside the block (7-5/8" real block).
- **Runs** (exterior block face): W 30'-8", WN 4'-8", N 12'-0", B 7'-4", E 28'-0",
  S2 16'-8", BD 8'-0", NE 4'-0", NT 5'-4 3/8", OE 7'-4", S 11'-3 5/8";
  WR and NB are 3'-4" square block returns. E and S2 are solved for
  closure.
- **Corners:** no curves (branch HPWH). The WH alcove and the NE bump's W corner are
  square block. B / E (A5) is a **sharp cast-in-place corner** with 5 7/8" legs, and
  both master bath corners are **sharp cast-in-place corners**: A6 (S), with
  poured legs of 8 3/8" (S2C) and 6 13/16" (BDC), and A7 (N), with 5 1/8"
  (BDN) and 4 7/8" (NEC).
- **Head joints:** 3/8" everywhere. Runs between two square corners keep
  their nominal block counts; OE moved 3/8" west so S and NT come out exact.
- **No sawn block.** Every opening lands on the 8" module from its block
  corner; sills of 24 / 40 / 48" and heads of 80" are whole courses.
- **D1 entry:** a 4'-0" masonry opening with poured jambs (2" W, 1-1/2" E,
  hinge side) for a 44-1/2" RO and a 3'-6" door. The pier between W1 and D1
  is one **18" poured pier** (the old 16" block pier plus the 2" west jamb
  pour). Lintel L4 has the 2-1/2" door recess.
- **Openings:** the actual masonry opening is nominal + 3/8" at block jambs
  (+3/16" where one jamb is a corner block); A-601 and the elevations give
  the actual sizes.
- **Forming:** plain plywood; no radius forms on this branch.

## Change log

The change notes table (each request and its model status) is in [CHANGELOG.md](CHANGELOG.md).

## Stake-out caveats

The coordinates are for the **exterior block face**. The EIFS face is 2"
outside it, and the slab edge is flush with it. dx/dy are in the
*sheet* axes (dx = plan east along the office south wall, dy = plan north
along the west wall), not true north. Tie them to the site from the A050 site
plan or a survey before setting stakes. **The footprint differs from the PDF
on purpose;** [CHANGELOG.md](CHANGELOG.md) lists every move. Point numbers
(K#) are assigned in chain order, so they shift when points are added.

## PDF discrepancies found while transcribing

Geometry was taken from the vector linework. A100 and A200 agree with each
other within ±0.05", but some A100 dimension strings don't match:

1. NE bump: A100 says 3'-10 3/4" + 4'-0 1/2"; the linework is a 3'-10 1/16"
   flat, which matches A200's dimension. The A100 extension lines are ~1¼" off.
2. West wall: A100's 28'-6 1/4" / 2'-1 3/4" put the bulb tangent 1¾" below
   the linework (28'-8" = 43 modules). The 30'-8" overall agrees with the linework.
3. Master-bath curves: A100 says R1'-7 3/4". The linework is R1'-8" exterior,
   consistent with A200's R1'-0" interior.
4. A100's dimensions to the north-wall openings and to the E-wall windows
   match the linework.

## Not yet modeled / next steps

- Engineering. Bars, anchors and straps are drawn as first guesses on the S sheets
  (`gen_struct.py`), for the EOR to confirm; the Blender model has none of them.
- Control joints in the block walls and in the slab.
- Interior door heights and hardware, room finishes.
- Masonry-opening vs. nominal: the model uses nominal 8" (actual openings are
  typically +3/8").
