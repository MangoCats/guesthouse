# CMU design: editable model

A plan model of the CMU / cast-in-place exterior wall, transcribed from
`11910 Hood Landing Rd. - IFP - 11.29.2026.pdf` (sheets A100 p10 and A200 p12)
with the edits from `changeNotes.txt` applied. It draws every 8" block
interval so you can see where the coursing works and where it doesn't.

All CMU work stays in this folder. Nothing here imports from, or writes to,
the rest of the repo (the legacy curved-wall DB / generators).

## Files

`gen_cmu.py` writes only `cmu_set_ansic.pdf`, `cmu_report.md`,
`cmu_points.csv` and `cmu_overlay_a200_letter.pdf` (a separate sheet, not in
the set). Every other `out/` file below is a standalone drawing the set
does not use, written only by `gen_cmu.py --all`.

| file | what |
|---|---|
| `design.py` | **The editable design.** Exterior chain, openings, wall items, partitions, rooms. Units are inches. |
| `cmu_model.py` | Chain-walk geometry, closure solver, block-course layout engine |
| `gen_cmu.py` | Renders `out/` from `design.py` |
| `test_cmu.py` | Engine tests plus a check that the design still matches the PDF linework |
| `NOTES.md` | Design notes index: owner decisions, open items, and pointers to the topic files |
| `notes/*.md` | Topic notes: code/permit, site/septic, structure, envelope, plumbing, mechanical, electrical, interiors |
| `CHANGELOG.md` | Change notes: each request and its model status, by round |
| `out/cmu_plan_c1.svg` / `.pdf` | Plan with course-1 (odd course) block joints |
| `out/cmu_plan_c2.svg` / `.pdf` | Same, course 2 (even courses): flip between the two to see the bond |
| `out/cmu_plan_c1_letter.pdf` / `cmu_plan_c2_letter.pdf` | The same plans on letter landscape: the plan, cropped to its content and at a true 1:1 aspect, fills the height inside 1/2" margins (about 1:58); title, north arrow, 5' scale bar, legend and floor area in the column on the right. The full-size PDFs and `cmu_report.md` keep the tables. |
| `out/cmu_plan_rooms_letter.pdf` | Letter-landscape **room dimensions** plan (course 1 block layout). Same layout as the c1 letter sheet, minus the module rulers, footing outline, stake points, window labels and the removed-wall markup. Changes are drawn normally (no magenta, no Δ). Room labels and dimension values are double size. Clear room dimensions in green, block face / partition face to face, along each room's axes (`Room.axis`, `Room.dims`; the bedroom and closet run at 30°). Doorways count as wall. |
| `out/cmu_plan_furnished_letter.pdf` | Letter-landscape **furnished** plan (`gen_furnish.py`): the rooms view without room dimensions, plus the appliances, plumbing fixtures, furniture, mini-split heads and interior door swings. Data: `design.FIXTURES`, `DOOR_SWINGS`, `FURNISHED_LABELS`. |
| `out/cmu_overlay_a200_letter.pdf` | Letter-landscape **overlay**: the rooms view with IFP A200 (dimensioned floor plan, p12) redrawn over it in red at the same scale (`gen_overlay.py`). A200's vector linework and text at 1/2" = 1'-0" (3 pt / in), registered at the SW exterior block corner, plan north up. Needs the (untracked) IFP PDF in `cmu/`; skipped without it. |
| `out/cmu_sheet_template_ansic.pdf` | The **standard ANSI C (22 x 17) landscape sheet** (`titleblock.py`), blank: bold border, 1" binding / 1/2" margins, 16.000" x 16.000" drawing area, 4.50" MangoCats title strip (wordmark, project, notes, revisions, drawn / checked / date / scale / version / file, sheet title, drawing no. and sheet). Prints on 11x17 at 64.7% with all text >= 8 pt there (>= 12.36 pt on the C sheet); black linework and text, colour only in the black-outlined wordmark letters; no filled backgrounds. |
| `out/cmu_set_ansic.pdf` | **The ANSI C drawing set**, one PDF, a page per sheet in `gen_sheets.SHEETS` order (`titleblock.write_set`, new sheets in `gen_sheets.py`, the site plan in `gen_site.py`): **G-001** cover (project data, code basis FBC 9th Ed. 2026 / NEC 2023 / FFPC 9th, design criteria, general notes incl. the voluntary-accessibility note, sheet index, key plan at 1:72 with a 10' bar); **C-101** site plan on the boundary survey (parcel 1"=40', ADU 1"=10'; S2 stucco 11.5' from the 216.73' line, 25.5' from the 275.08' line; OSTDS zone in the SW corner, design by others); **S-101** foundation plan: 24" footing and the 16" x 12" thickened-slab footing under the bearing walls P-KIT-S / P-LV-BR; **S-201** roof framing: Innova 10-1/4" panel spec, bearing lines, clear spans, planned aluminum notch beam (S sheets are first passes for the EOR); **A-101** rooms-dimension plan (1:36; finish-face dimensions); **A-102** masonry plan, course 2; **A-103** roof plan; **A-201** all four elevations at 1:72; **A-202..A-205** one view each at 1:36; **A-401** grab-bar blocking elevations (1:24); **A-501** curbless shower, polished concrete over a PVC liner; **A-601** window + door schedule (direct-to-masonry impact units); **P-101** water supply routed high in the frame walls, hot-water recirculation loop ending at the master bath lav; **P-102** drain, waste + vent: 3" building drain, VTRs in frame walls, AAVs, cleanouts, DFU schedule, stack diagram; **M-101** ERV ducting; **M-102** three mini-split systems (ODUs on E), line sets in the living / kitchen coves, condensate; **E-101** power, GFCI / AFCI, split (half-switched) receptacles, panel schedule; **E-102** lighting: LED cove strips 1'-0" below the ceiling, frame-wall fixtures, switching; **E-103** wall-mounted smoke / CO alarms and the data service. Plan sheets are centred on their inked extent. Numbered n OF 22 (the G-001 index lists only these); then X-1 furnished plan with the sightlines from the master bath window into the bedroom, X-2 corner-stake tape distances, X-3 notch south elevation with a potential future screen wall (`gen_notch.py`) and X-4 A-101 with the appliances and fixtures, faded room dimensions and the 5'-0" shower clearance circle ("Reference") outside the numbering. Strip notes that don't fit are placed in the drawing area; the build fails if any would be dropped. Text >= 8 pt printed on 11x17 (the survey base on C-101 is an image). |
| `out/cmu_report.md` | Floor areas, run / opening schedules, cut and CIP-fill summary, stake-out table |
| `out/cmu_points.csv` | Stake-out key points (exterior block face) |
| `gen_stakes.py` | Corner-stake sheet generator (also run by `gen_cmu.py --all`) |
| `pdf_asdrawn.py` | The as-drawn PDF footprint, used only for "moved vs PDF" comparisons |
| `out/cmu_stakes.svg` / `.pdf` | **Corner-stake sheet**, 11x17 at 3/16" = 1'-0": the 9 requested corners as exact intersections of the extended wall faces (`CORNER_STAKES` in `design.py`), at the stucco face, with a full corner-to-corner tape-distance table and the movement vs. the PDF |
| `out/cmu_tape_distances.pdf` | The corner-to-corner tape-distance table on its own (8.5x11 landscape) |
| `gen_elev.py` | Elevation sheet generator (also run by `gen_cmu.py --all`; the set uses its drawing code) |
| `blend_model.py`, `gen_blend.py` | **3D model**: `blend_model.py` turns the design into solids (plain Python), `gen_blend.py` has headless Blender write `out/cmu_adu.blend` (see "3D model" below) |
| `gen_roof.py` | Roof plan generator (also run by `gen_cmu.py --all`; the set uses its drawing code) |
| `out/cmu_elevations.svg` / `.pdf` | **Exterior elevations**, 11x17 at 3/16" = 1'-0": N / S / E / W projected views with the stepped block tops, the CIP tie beam, roof panel and standing seam on the roof outline, top-of-roof / lowest-panel-underside dimensions, running-bond joints, openings, high windows and precast lintels (red where they cut into the minimum tie beam), plus the office east wall (OE) seen from the notch at 1/4" = 1'-0" |
| `out/cmu_elev_north_letter.pdf` / `_south_` / `_east_` / `_west_` | One **letter-landscape elevation** per projected view (`draw_elev_letter`): the view, with its roof-height dims and overall stucco-face and eave-to-eave dims, scaled uniformly to fill the space inside 1/2" margins right of an information column (about 1:63 to 1:70). The column holds the title, scale and scale bar, heights from FF, roof build-up, overall dims, walls and openings seen (RO, sill, head, lintel), and the legend; no titles on the drawing itself. |
| `out/cmu_roof.svg` / `.pdf` | **Roof plan**, 11x17 at 1/4" = 1'-0": roof edge over the walls below, edge / overall / overhang dimensions, sharp eave corners R1-R6 with coordinates and heights, roof area |

```
python cmu/gen_cmu.py                 # out/: the set, cmu_report.md, cmu_points.csv, A200 overlay
python cmu/gen_cmu.py --all           # also the standalone drawings (not in the set)
python cmu/gen_blend.py               # out/cmu_adu.blend (needs Blender); --render: PNG views
python -m pytest cmu/test_cmu.py -q   # not collected by the root pytest config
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
outswing leaf is drawn at the outside of the stucco and an inswing leaf at the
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
`out/cmu_report.md` list them. Current findings:

- Every lintel bears 8" on block at both ends, and every lintel end lands on the 8" module measured from its run's
  corner end. E's 3/16" off-module remainder sits at the A5 curve as CIP
  fill, so the lintel course needs no cut block.

## Elevations, roof plane and tie beam

`ROOF_SLOPE`, `S_WALL_CMU`, `S_WALL_TIE`, `TIE_MIN`, `ROOF_LAYERS`,
`ROOF_SEAM`, `ROOF_OVERHANG` and `ROOF_STRAIGHT` are in `design.py`. All
heights are taken at the exterior block face.

- The roof is a 2:12 monoslope rising to plan north (A300: low eave south,
  high eave north; A400's "2:12 fall to west" label contradicts its own
  drawing).
- **Roof panel**, bottom to top: 1/2" MgO board, 6" foam, 1/2" plywood
  (7"), with standard standing-seam metal on top (drawn as 1-1/2" seams).
  It bears on the tie-beam top plane.
- **Roof edge** (`gen_cmu.roof_outline`): 12" past the stucco face, with two
  exceptions:
  - N: a straight edge 12" beyond B, running straight across N from the W
    rake (a square NW corner over the A1 bulb) to K9.
  - S: the S-wall eave runs straight east until it meets the BD eave line,
    so the notch is roofed over.

  The roof edge is dash-dot on the plans.
- A cast-in-place tie beam caps every block wall, and its top is the roof
  bearing plane. On the S (office south) wall it sits on 6'-8" of block
  (10 courses) and is **15.8375" deep** (14 11/16" + 0.15" + 1"). It was
  deepened from 12" so L1 / L8 clear, raised 0.15" so the beam over the
  W3-MB head (L7) meets the 12" minimum, then raised 1" more (2026-12-19).
  Its top is 7'-11 13/16" (95.84") at the S wall's exterior block face.
- That plane runs from 7'-7 5/16" at the A6 curve (the lowest point) to
  13'-1 3/16" at B.
- Everywhere else the block stops at the highest whole course that leaves at
  least 12" (`TIE_MIN`) of beam, stepping at 8" module joints
  (`Model.cmu_top`).
- **High windows** (`Opening.high`, from the "Elevation with high windows"
  sheet): 2'-0" squares HW1-HW3, evenly spaced on 48" centers and centered
  on N, and HW4 on W at the kitchen's north end, plus the 24" round RW1 on
  B. Each head sits at the top of the block, so the tie beam is its lintel:
  HW1-3 at 9'-4" to 11'-4", HW4 at 8'-8" to 10'-8", RW1 at 10'-0" to 12'-0".
- **High windows on the block module.** The square windows' jambs sit on the
  8" module: N at 16/40, 64/88 and 112/136, and W at 280/304, all from the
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
  - Top of roof (top of the standing seam at the N edge): 14'-3 1/4"
    (10-1/4" Innova panel, `ROOF_LAYERS`).
  - Lowest underside of the roof panel (the S2 / BD eave corner over A6):
    7'-3 5/8".
- **Roof plan** (`out/cmu_roof.*`, 1/4" = 1'-0", view from above):
  - The roof edge with edge lengths, overall size (41'-5 15/16" x
    35'-9 7/8"), and overhangs from the stucco face.
  - No rounded eaves (`ROOF_SHARP`): over the curved walls A5 and A6 the
    straight edges run on to a sharp corner.
  - Corners R1-R6, with dx / dy from `C_SE` (the stake reference), panel
    underside and top-of-roof heights.
  - Plan area 1143.6 SF (1159.4 SF on the slope).
  - Standing seams are drawn with the slope at 16" o.c. (illustrative).

## 3D model (Blender)

`python cmu/gen_blend.py` rebuilds `out/cmu_adu.blend` from `design.py`; no
modelling is done by hand, so re-run it after a design edit (and don't edit
the .blend: the next run replaces it). It is not part of `gen_cmu.py`. The
.blend is not tracked in git. Blender comes from `$BLENDER_EXE` or the newest
one installed.

- **From the same code as the drawings:** every block of every course
  (`Model.course_pieces`), mortar, lintels, stepped tie beam, poured curves /
  corners / jambs, foam, stucco, skim coat, roof layers and outline, notch
  beam, footings, slab, shower fall, partitions, doors, windows (mullions per
  A-601), fixtures, outdoor units, parcel.
- **Scene:** 1 unit = 1 foot (imperial), z = 0 at FF, +Y plan north, origin at
  the SW block corner. Eleven numbered collections; view layers *Complete*,
  *Structure only* and *Interior (roof off)*; seven cameras. Interior doors
  are open 90 deg (`--doors DEG`) and every leaf turns about its hinge.
- **Assumed:** heights the design does not record are in
  `blend_model.ASSUMED` (footing depth, interior door heads, window frame
  size, mini-split and ERV heights, landings, roof edge metal). Furniture and
  appliance heights are typical (`fixture_solids`).
- **Simplified:** blocks are solid (no cells, grout or rebar); partitions are
  a solid stud core with plywood skins (no studs, plates or headers).
- **Not modelled:** pipes, ducts, wiring, line sets, light coves, the range
  hood, trees, the X-3 screen wall.
- **Checks:** the build fails if any solid is open or inside out, or a round
  opening is not cut; `test_cmu.py` also balances the wall volume.
- A new `FIXTURES` kind needs a form in `fixture_solids` (the build says so).

## Exterior envelope and floor area

`INSUL_T` (1.5") rigid insulation and `STUCCO_T` (0.5") stucco wrap the whole
exterior block face, curves included, and are cut through at openings. Floor
area is computed exactly: the outline is offset to each face, with the arcs
treated as true circular segments.

| measured to | area |
|---|---|
| **outside of stucco (total)** | **920.6 SF** |
| exterior block face | 896.9 SF |
| inside block face | 803.5 SF |

These are the values at this commit. `out/cmu_report.md` always has the
current ones. Check: the same calculation on the as-drawn PDF footprint gives
892.3 SF, against 892.5 SF from the PDF's own linework polygon and the cover
sheet's "approximately 892 SF".

## What the model shows right now

Current values (2026-12-20 review). `out/cmu_report.md` is regenerated
with every build and is the authority for every number; this section is a
summary.

- **Areas:** 925.8 SF to outside of stucco, 902.0 SF to the exterior block
  face, 812.8 SF inside the block (7-5/8" real block).
- **Runs** (exterior block face): W 28'-8", N 12'-8", B 4'-8", E 27'-4",
  S2 16'-8", BD 8'-0", NE 4'-0", NT 5'-4 3/8", OE 7'-4", S 11'-3 5/8";
  WR and NB are 1'-4" square block returns. E and S2 are solved for
  closure.
- **Corners:** A1, A4 and A5 are R24 (outside) cast-in-place curves.
  Both master bath corners are **sharp cast-in-place corners**: A6 (S), with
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
- **Forming:** Sonotube vs braced radius forms for the curves is still open
  (NOTES.md, owner decisions).

## Change log

The change notes table (each request and its model status) is in [CHANGELOG.md](CHANGELOG.md).

## Stake-out caveats

The coordinates are for the **exterior block face**. The stucco face is 2"
outside it, and the footing edge is 8" outside it (A100: 8-1/4" to the actual 7-5/8" block). dx/dy are in the
*sheet* axes (dx = plan east along the office south wall, dy = plan north
along the west wall), not true north. Tie them to the site from the A050 site
plan or a survey before setting stakes. **The footprint differs from the PDF
on purpose:** everything east of the half bath is 4" further east (NT 6'-0",
B +4"), the notch's north wall is 2" further north (7'-4" office wall), and
the curve at the WH bulb / north wall is now a square corner. Point numbers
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

- Vertical side, still open: the roof overhang (12" assumed), the step-down
  at the doors, beam / lintel reinforcement and load sizing, how the CIP
  curves meet the tie beam.
- Grouted / reinforced cells (A100 rebar dots), control joints.
- Interior doors, casework and fixtures (only the exterior doors D1 and D2 are modeled).
- Masonry-opening vs. nominal: the model uses nominal 8" (actual openings are
  typically +3/8").
