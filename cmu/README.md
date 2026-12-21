# CMU design: editable model

A plan model of the CMU / cast-in-place exterior wall, transcribed from
`11910 Hood Landing Rd. - IFP - 11.29.2026.pdf` (sheets A100 p10 and A200 p12)
with the edits from `changeNotes.txt` applied. It draws every 8" block
interval so you can see where the coursing works and where it doesn't.

All CMU work stays in this folder. Nothing here imports from, or writes to,
the rest of the repo (the legacy curved-wall DB / generators).

## Files

| file | what |
|---|---|
| `design.py` | **The editable design.** Exterior chain, openings, wall items, partitions, rooms. Units are inches. |
| `cmu_model.py` | Chain-walk geometry, closure solver, block-course layout engine |
| `gen_cmu.py` | Renders `out/` from `design.py` |
| `test_cmu.py` | Engine tests plus a check that the design still matches the PDF linework |
| `out/cmu_plan_c1.svg` / `.pdf` | Plan with course-1 (odd course) block joints |
| `out/cmu_plan_c2.svg` / `.pdf` | Same, course 2 (even courses): flip between the two to see the bond |
| `out/cmu_plan_c1_letter.pdf` / `cmu_plan_c2_letter.pdf` | The same plans on letter landscape: the plan, cropped to its content and at a true 1:1 aspect, fills the height inside 1/2" margins (about 1:58); title, north arrow, 5' scale bar, legend and floor area in the column on the right. The full-size PDFs and `cmu_report.md` keep the tables. |
| `out/cmu_plan_rooms_letter.pdf` | Letter-landscape **room dimensions** plan (course 1 block layout). Same layout as the c1 letter sheet, minus the module rulers, footing outline, stake points, window labels and the removed-wall markup. Changes are drawn normally (no magenta, no Δ). Room labels and dimension values are double size. Clear room dimensions in green, block face / partition face to face, along each room's axes (`Room.axis`, `Room.dims`; the bedroom and closet run at 30°). Doorways count as wall. |
| `out/cmu_plan_furnished_letter.pdf` | Letter-landscape **furnished** plan (`gen_furnish.py`): the rooms view without room dimensions, plus the appliances, plumbing fixtures, furniture, mini-split heads and interior door swings of IFP A700 (finish plan, p16), refitted to this design's rooms. Data: `design.FIXTURES`, `DOOR_SWINGS`, `FURNISHED_LABELS`. |
| `out/cmu_overlay_a200_letter.pdf` | Letter-landscape **overlay**: the rooms view with IFP A200 (dimensioned floor plan, p12) redrawn over it in red at the same scale (`gen_overlay.py`). A200's vector linework and text at 1/2" = 1'-0" (3 pt / in), registered at the SW exterior block corner, plan north up. Needs the (untracked) IFP PDF in `cmu/`; skipped without it. |
| `out/cmu_sheet_template_ansic.pdf` | The **standard ANSI C (22 x 17) landscape sheet** (`titleblock.py`), blank: bold border, 1" binding / 1/2" margins, 16.000" x 16.000" drawing area, 4.50" MangoCats title strip (wordmark, project, notes, revisions, drawn / checked / date / scale / version / file, sheet title, drawing no. and sheet). Prints on 11x17 at 64.7% with all text >= 8 pt there (>= 12.36 pt on the C sheet); black linework and text, colour only in the black-outlined wordmark letters; no filled backgrounds. |
| `out/cmu_set_ansic.pdf` | **The ANSI C drawing set**, one PDF, a page per sheet in `gen_sheets.SHEETS` order (`titleblock.write_set`, new sheets in `gen_sheets.py`, the site plan in `gen_site.py`): **G-001** cover (project data, code basis FBC 9th Ed. 2026 / NEC 2023 / FFPC 9th, design criteria, general notes incl. the voluntary-accessibility note, sheet index, key plan at 1:72 with a 10' bar); **C-101** site plan on the boundary survey (parcel 1"=40', ADU 1"=10'; S2 stucco 11.5' from the 216.73' line, 25.5' from the 275.08' line; OSTDS zone in the SW corner, design by others); **S-101** foundation plan: 24" footing and the 16" x 12" thickened-slab footing under the bearing walls P-KIT-S / P-LV-BR; **S-201** roof framing: Innova 10-1/4" panel spec, bearing lines, clear spans, planned aluminum notch beam (S sheets are first passes for the EOR); **A-101** rooms-dimension plan (1:36; finish-face dimensions); **A-102** masonry plan, course 2; **A-103** roof plan; **A-201** all four elevations at 1:72; **A-202..A-205** one view each at 1:36; **A-401** grab-bar blocking elevations (1:24); **A-501** curbless shower, polished concrete over a PVC liner; **A-601** window + door schedule (direct-to-masonry impact units); **P-101** water supply routed high in the frame walls, hot-water recirculation loop ending at the master bath lav; **P-102** drain, waste + vent: 3" building drain, VTRs in frame walls, AAVs, cleanouts, DFU schedule, stack diagram; **M-101** ERV ducting; **M-102** three mini-split systems (ODUs on E), line sets in the living / kitchen coves, condensate; **E-101** power, GFCI / AFCI, split (half-switched) receptacles, panel schedule; **E-102** lighting: LED cove strips 1'-0" below the ceiling, frame-wall fixtures, switching; **E-103** wall-mounted smoke / CO alarms and the data service. Plan sheets are centred on their inked extent. Numbered n OF 22 (the G-001 index lists only these); then X-1 furnished plan, X-2 corner-stake tape distances and X-3 notch south elevation with a potential future screen wall (`gen_notch.py`) ("Reference") outside the numbering. Strip notes that don't fit are placed in the drawing area; the build fails if any would be dropped. Text >= 8 pt printed on 11x17 (the survey base on C-101 is an image). |
| `out/cmu_report.md` | Floor areas, run / opening schedules, cut and CIP-fill summary, stake-out table |
| `out/cmu_points.csv` | Stake-out key points (exterior block face) |
| `gen_stakes.py` | Corner-stake sheet generator (also run by `gen_cmu.py`) |
| `pdf_asdrawn.py` | The as-drawn PDF footprint, used only for "moved vs PDF" comparisons |
| `out/cmu_stakes.svg` / `.pdf` | **Corner-stake sheet**, 11x17 at 3/16" = 1'-0": the 9 requested corners as exact intersections of the extended wall faces (`CORNER_STAKES` in `design.py`), at the stucco face, with a full corner-to-corner tape-distance table and the movement vs. the PDF |
| `out/cmu_tape_distances.pdf` | The corner-to-corner tape-distance table on its own (8.5x11 landscape) |
| `gen_elev.py` | Elevation sheet generator (also run by `gen_cmu.py`) |
| `gen_roof.py` | Roof plan generator (also run by `gen_cmu.py`) |
| `out/cmu_elevations.svg` / `.pdf` | **Exterior elevations**, 11x17 at 3/16" = 1'-0": N / S / E / W projected views with the stepped block tops, the CIP tie beam, roof panel and standing seam on the roof outline, top-of-roof / lowest-panel-underside dimensions, running-bond joints, openings, high windows and precast lintels (red where they cut into the minimum tie beam), plus the office east wall (OE) seen from the notch at 1/4" = 1'-0" |
| `out/cmu_elev_north_letter.pdf` / `_south_` / `_east_` / `_west_` | One **letter-landscape elevation** per projected view (`draw_elev_letter`): the view, with its roof-height dims and overall stucco-face and eave-to-eave dims, scaled uniformly to fill the space inside 1/2" margins right of an information column (about 1:63 to 1:70). The column holds the title, scale and scale bar, heights from FF, roof build-up, overall dims, walls and openings seen (RO, sill, head, lintel), and the legend; no titles on the drawing itself. |
| `out/cmu_roof.svg` / `.pdf` | **Roof plan**, 11x17 at 1/4" = 1'-0": roof edge over the walls below, edge / overall / overhang dimensions, sharp eave corners R1-R6 with coordinates and heights, roof area |

```
python cmu/gen_cmu.py                 # regenerate out/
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
  - Over the head the beam is 13.00" deep at the S jamb and 16.33" at the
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

- **Areas:** 925.7 SF to outside of stucco, 901.9 SF to the exterior block
  face, 812.8 SF inside the block (7-5/8" real block).
- **Runs** (exterior block face): W 28'-8", N 12'-8", B 4'-8", E 27'-4",
  S2 16'-8", BD 7'-4", NE 3'-5 3/8", NT 5'-4 3/8", OE 7'-4", S 11'-3 5/8";
  WR and NB are 1'-4" square block returns. E and S2 are solved for
  closure.
- **Corners:** A1, A4, A5 and A7 are R24 (outside) cast-in-place curves.
  A6, the master bath S corner, is a **sharp cast-in-place corner**: S2
  and BD each run 8" of block further into it, with two 8 3/8" poured legs
  (S2C, BDC).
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
  (NOTES.md).

## Change notes → model status

| note | status |
|---|---|
| Office east block wall 7'-2" → 7'-4"; half-bath shelf 1'-4" → 1'-2" | **applied** (`OE`, notch walls and the partitions that meet them move 2" N) |
| Bedroom E window 6'-9" → 6'-8" from S block face | **applied** (`W2-BR`) |
| Living E window spacing 8'-0½" → 7'-4" | **applied** (`W2-LV`) |
| Office windows 2'-8" RO at 3'-4" from S face (both) | **applied** (`W3-OW`; the east one is now door `D2-OE`) |
| Office east window → 30" door, RH outswing | **applied** (`D2-OE`: same 2'-8" RO and position, hinges on the north jamb, opens into the notch) |
| Master bath window 2'-8" RO, same offset from S curve | **applied** (`W3-MB`) |
| Kitchen window 3'-4" RO at 11'-4" from office window | **applied** (`W3-K`) |
| W3 heights: kitchen 48–80, office W 24–80, master bath 40–80 | **applied** (sill / head) |
| W1 sill 40" AFF; 24"-deep counter @ 42", 2" inside interior face | **applied** (`W1`, `CTR`) |
| Both W2 sills 24" AFF | **applied** |
| 24" round fixed window centered in the 3'-10 1/16" CIP flat, high | **applied** in plan (`RW1`); height TBD, waiting on the ceiling height |
| 3.5" wall behind kitchen → exposed pipes / conduit | **applied** (shown as REMOVED) |
| ERV 38x15 on closet S wall, 12" from closet E end; inlet E wall; exhaust half-bath S wall | **applied** (`ERV`, `ERV-IN`, `ERV-OUT`); exhaust since moved to the midpoint of S2 (closet south wall); duct size TBD |
| WH enclosure 3.5" wall: square end against CIP? | **resolved**: the bulb-to-north-wall curve became a square block return, so the wall ends square |
| (follow-up) NT 5'-8" → 6'-0", extra 4" in half bath + CIP flat | **applied** (`NT`, `B`, east partitions +4") |
| (follow-up) Replace K3-K5 curve with a right-angle block wall | **applied** (`WR`, `C_NW`; `N` 12'-2") |
| (follow-up) Replace K5-K7 curve with a N-S block wall, move A4 west, extend the flat | **applied** (`C_NB`, `NB` 1'-4"; `A4` 16" west; `B` 5'-3 3/4") |
| (follow-up) Windows: flush lintels, RO head 80"; W1 8" west (16" pier to D1), K4 fixed | **applied** (`W1`, `CTR`; doors keep the 2-1/2" recess) |
| (follow-up) B 5'-3 3/4" CIP → 5'-4" CMU, K9-K13 shift with it | **applied** (`B`; round window detailed at its elevation) |
| (follow-up) NE (K18-K19) → 4'-0", K19 fixed, bath wall makes up the difference | **applied** (`NE`, `A6`, `BD`, `A7` R15; ext. shower stays put relative to K19) |
| (follow-up) BD → 6'-0" exactly, keep A6 R20 / A7 R15 | **applied**: E / S2 close the outline, SE corner moves 8.05" along E; closet partitions follow S2 |
| (follow-up) Add 8" of block south of the master bath window | **applied** (`W3-MB` 8" from the A6 curve, `BD` 6'-8"; SE corner back out 7.56" along E) |
| (follow-up) E +0.28" so the K11 cast piece becomes a half block; BD takes the sliver at K15 | **applied** (`BD` 6'-8 5/16", `E` 27'-4" on module, SE corner out 0.28" along E; closet partitions follow S2) |
| (follow-up) D1 to 4'-0" blocks with poured jamb columns, 44.5" RO, 3.5" hinge-side pour; B 5'-4" → 4'-8" to compensate, round window centered | **applied** (`D1` 4'-2" masonry; `N` 12'-10"; `B` 4'-8"; K9 eastward unchanged) |
| (follow-up) D1 2" west so all the pour is on the east side; insulation across the pour | **applied** (`D1` cast 0 + 5.5"; envelope cut only at the RO) |
| (follow-up) N → 12'-8" (D1 a true 4'-0"); keep B, BD, NT, OE, S, W, E; take up the slack in the A6 / A7 angles and the CIP straights by K13-K15 | **applied** (K5-K12 2" W; `A6` 69.07° / `A7` 50.93°; `S2` exactly 16'-0"; BD sliver 0.32" at K15; D1 cast 3.5"; partitions follow E / S2) |
| (follow-up) Master bath / bedroom wall 1.5" into the bath; closet wall and doors symmetric | **applied** (`P-MB-N` diagonal leg and its door shift 1.5" SW; `P-CLO` 1.5" longer, doors centered with 11.5" each end; they had been 1.5" off-center) |
| (follow-up) Elevations with the high windows; is there 2:12 rise to clear L8 with a 12" beam on 6'-8" of S-wall block? | `out/cmu_elevations.*`; **no**: L8 and L1 were 2-2/3" short |
| (follow-up) Deepen the S-wall beam; roof panel 1/2" MgO + 6" foam + 1/2" plywood + standing seam; 12" overhang, straight across N 12" beyond B, straight over to BD on S; heights at the exterior block face | **applied** (`S_WALL_TIE` 14 11/16": L1 / L8 +0.02", L7 still -9.0"; `ROOF_LAYERS`; `roof_outline`) |
| (follow-up) L7: tie beam serves as lintel; dimension the highest roof and the lowest panel underside; roof plan drawing with dimensions | **applied** (`TIE_LINTEL`: beam 11.85-15.21" over the W3-MB head, 0.15" under the 12" min. at the S jamb, flagged; elevation dims 13'-10 7/8" / 7'-3 7/8"; `out/cmu_roof.*`) |
| (follow-up) Move the bedroom / closet wall so the closet is 2'-4" deep | **applied** (`P-CLO` 0.56" toward S2, square to itself; ends stay on the E and bath walls, length and doors unchanged; bedroom 11'-8 7/8" deep) |
| (follow-up) Bedroom 11'-9" deep, laundry 10'-0" wide, half bath 7'-6" wide, 3'-0" from the half bath / living wall to the half bath / master bath wall | **applied** (`P-LV-BR` 0.1175" toward the living room, start slid back along its line, `P-KIT-S` end follows, door unmoved along the wall; `P-HALL-E` 1/2" W with `P-OFF-N` end; `P-HB-E` 1 1/2" W; `P-MB-N` north leg 4 1/2" N, corner slides along the unchanged diagonal, door unmoved; master bath now 5'-11 15/16" x 7'-11 7/8", turning circle runs 1'-1 3/8" into the bath W wall) |
| (follow-up) Living N-S dimension from the inside of B to the living side of the half bath wall | **applied** (new `Room.d_at` places a room's across-axis dimension at a fixed coordinate; living line at x = 226.25, over the half bath E wall: 17'-4") |
| (follow-up) Remove the 13'-0" closet dimension; master bath width parallel to S2 from the middle of A7 to the bath wall opposite | **applied** (closet shows depth only; `EXTRA_DIMS` accepts an arc start (`arc='A7'`, interior face at mid-arc): 5'-2 13/16" to the bath / closet wall; master bath label moved to clear it, N-S line kept at x = 250 (7'-11 7/8"); room-dimension text slides along its line clear of extra-dimension lines) |
| (follow-up) Remove the turning circle; master bath / half bath N-S wall flush with the inside of NE; master bath depth parallel to E from the middle of the bath N wall to the inside of S2 | **applied** (`TEMP_CIRCLES` emptied; `P-MB-N` stub 1/2" E to x = 213.25, door unmoved; `EXTRA_DIMS` accepts a partition-face start (`part=`) and a run interior face end (`to='S2'`): 11'-4 1/2"; extra dims break around room labels, all dimension text slides clear of other dimension lines) |
| (follow-up) Half bath / living wall extended to the living / bedroom wall (living faces meet), bedroom wall shortened to the same point; B-middle to living / bedroom wall dim; office and kitchen N-S dims in line with laundry; half bath N-S dim to the laundry side; master bath N wall to half bath / living wall dim | **applied** (`P-KIT-S` end 231.442, `P-LV-BR` start slid 2.797" along its line, door unmoved; `EXTRA_DIMS` clear-span type (`span=`, `heading=`): 16'-4 1/8" and 3'-0"; `DIM_X_W` = 93.89 for office / laundry / kitchen; half bath at x = 137) |
| (follow-up) B-middle dimension parallel to the E wall | **applied** (`EXTRA_DIMS` run-face-middle start (`run='B'`): middle of B inside face parallel to E to the living face of the living / bedroom wall, 14'-1 7/8") |
| (follow-up) Bedroom 11'-9" and closet 2'-4" dims in line with the living 14'-1 7/8" dim; LIVING, BEDROOM, CLOSET labels clear of dimension lines and ERV items | **applied** (`DIM_30_E` = the B-middle line's coordinate along 30 deg, used as `d_at`; new `Room.w_at` keeps the living 28'-8 1/2" and bedroom 13'-0" lines in place; new `Room.rot` runs the CLOSET label along the closet, which is too shallow for a level label; labels at (256, 290), (309.1, 131.3), (340.7, 21.9)) |
| (follow-up) Move the S and BD wall labels out so the S-aligned roof edge draws cleanly | **applied** (`RUN_LABEL_SHIFT` S 6", BD 16"; the S roof edge was missing in the PDFs because PyMuPDF drops a dashed polygon's closing side: plan roof edge now drawn as a closed polyline) |
| (follow-up) Fix K1-K13 and K20-K22; K18 / K19 and the master bath / half bath walls 8" west, half bath 7'-6" E-W kept; A7 outside radius 24": what change in BD? | **applied**: with A6 kept (BD at its old angle, 140.9 deg), **BD lengthens 6'-8 5/16" -> 7'-2 5/16" (+6.02")** to put the R24 A7 tangent on the new NE line (x 200). NE 4'-0" -> 3'-1 1/4" (5.2" CIP at the A7 end), NT 6'-0" -> 5'-4" (8 modules), BD CIP at K15 0.32" -> 6.33"; E / S2 unchanged (27'-4" / 16'-0"). `P-MB-N` stub 8" W to x 205.25 (bath face flush with the NE inside face, x 208), N leg 8" longer, bath / bedroom leg and its door unmoved; half bath 7'-6" unchanged. Ext. shower now 3" from the NE north end. Master bath width from A7 5'-5 9/16", depth 11'-6 1/2", window to wall 3'-2 13/16"; L7 beam 12.63-15.99" (was 12.00-15.36"). Shower / trench now from x 208; lav centred on BD's 40" pier; BD run label 1" further out. |
| (follow-up) A6 outside radius 24"; trim so BD and NE are exactly 6'-8" and 3'-4" | Both together can't hold with K1-K13, K19 and the NE line fixed (one free value left: the A6 / A7 split; both exact would need the NE line 1.10" east). **Chosen: BD exact.** A6 R20 -> R24, A6 sweep 69.068 -> 68.616 deg (A7 51.384), **BD 6'-8"** (10 modules, no CIP at K15), **NE 3'-5 3/8"** (1.34" CIP at the A7 end). K14-K18 move (K18 y 50.78 -> 46.66); K1-K13, K19-K22, E / S2 unchanged. Master bath width from A7 5'-7 5/8", window to wall 3'-4 5/16". L7 beam 12.00-15.33" (11.999" at the shallow jamb: the tie-beam check now allows 1/64"). |
| (follow-up) Put the 5' turning circle back, tangent to the master bath N and E walls, on the rooms view | **applied** (`TEMP_CIRCLES`: 5'-0" circle tangent to the bath faces of `P-MB-N`'s N leg and diagonal leg, centre (232.65, 75.00); it runs 5 3/8" into the bath W wall (NE inside face). Rooms view and the A200 overlay built on it only.) |
| (follow-up) On CMU plan C1 and C2, dimension the angles of A5, A6 and A7 | **applied** (`ANGLE_DIMS`: radial extension lines through each arc's two tangent points, dashed back to the centre, a dimension arc with ticks 22" (A5, A6) / 9" (A7, inside the notch) past the block face; label `A5 R24  60.00°`, `A6 R24  68.62°`, `A7 R24  51.38°` replaces the plain `Ax R24` label on those sheets. Course sheets now print at about 1:61 (was 1:58).) |
| (follow-up) Furnished plan: replace the kitchen table with a 44" round table and 4 chairs instead of 3 | **applied** (island 72 x 42 + 3 stools -> 44" round table at the island centre (117, 233), 4 chairs 18 x 20 facing it, at NE / NW / SW / SE (rotated 45 deg from N / E / S / W), seat fronts 4" under the top; KITCHEN label moved north of the table; FROM A700 note updated) |
| (follow-up) Bedroom / living door: still opens into the bedroom, handedness reversed | **applied** (`DOOR_SWINGS` P-LV-BR hinge 0 -> 1: hinged on the east jamb, swings west; the open leaf parks against the bed side, 2" off) |
| (follow-up) To-scale overlay of the rooms view and A200 (p12) | **applied** (`out/cmu_overlay_a200_letter.pdf`, `gen_overlay.py`: A200 linework + text in red over the rooms view, 3 pt / in, SW block corner common, W 344" / S 136" faces coincide) |
| (follow-up) All drawings: N wall low window W1 6'-0" → 5'-4", 8" more wall on its west side | **applied** (`W1` 1'-4" - 6'-8" along N, east jamb and the 16" pier to D1 unchanged; the pass-through counter `CTR` follows; lintel L3 6'-8"; N course 1 now 3 full, 0 half) |
| (follow-up) Copy A700's grey rectangle off the end of the daybed (electrical panel working clearance) | **applied** (`clearance` fixture: 30" W x 36" D grey hatch on the living face of `P-LV-BR`, 38.3-68.3" along it, against the daybed's west end; in the key) |
| (follow-up) Remove the three overhead lights over the kitchen island | **applied** (pendant fixtures removed; key and A700 note updated) |
| (follow-up) Living chair / ottoman → IKEA HAVBERG swivel easy chair and footstool; swap washer and dryer; office door hinged east, opening into the laundry | **applied** (`CHAIR_W` x `CHAIR_D` 26" x 39", `CHAIR_SEAT` 25 1/4" x 21 1/4", `FOOTSTOOL` 25 1/4" sq (US listing; its 28 1/4" figure is the carton); chair back kept at y 353.5, footstool 3" in front, the pair 6" E (x 266.7) for 12 1/4" to the sofa front; dryer on the W wall, washer on `P-HALL-E`; `P-OFF-N` door hinge on its east jamb (x 86.5), swing north into the laundry, leaf clear of the washer by 14 1/2"; LAUNDRY label vertical between them) |
| (follow-up) Sofa slightly forward and within 8" of the north interior walls | **applied** (2" forward (toward E), then 11 9/16" along its length to the NW: NW end 8" from the N / NB inside corner (208, 320), the nearest north wall point; centre (227.05, 273.77); back corner 2 3/4" east of the open D1 leaf, 12 5/8" to the ottoman, 12 1/4" to the lamp base) |
| (follow-up) Living loveseat → IKEA Stockholm sofa dimensions, facing square to the E wall | **applied** (`SOFA_W` x `SOFA_D` 83 1/8" x 34 5/8", `SOFA_SEAT` 62 1/4" x 23 1/4" (arms 10 7/16", back 11 3/8"), 3 seat cushions; front heading 30 deg, long side parallel to E, centred (231.1, 262.75): back corner 6 3/4" east of the open D1 leaf, 14 5/8" to the ottoman, clear of the lamp and the daybed; LIVING label to (300, 268)) |
| (follow-up) Living bed → Twin XL daybed | **applied** (`DAYBED_W` x `DAYBED_D` 85" x 42" typical frame overall: 38 x 80 mattress, 3" back rail on the wall, 2 1/2" arms, 1" front rail; east arm 1/2" off the E wall face, pillow at the east end) |
| (follow-up) Bed 2" from the door | **applied** (bed west side 2" east of the bedroom door's east jamb: 43.3" along `P-LV-BR`, 3" past the open leaf; 25 1/2" to the E wall face) |
| (follow-up) Master bath shower drain: 3" wide trench unit 3" south of the N wall | **applied** (shower `trench`: y 99-102, 3" off the N wall bath face (y 105), from the NE face (x 216) to the bath / bedroom wall face, 2'-11 11/16" long at its north edge; `gen_furnish.trench_box`) |
| (follow-up) Remove the bedroom ceiling fan and nightstands; king bed at frame overall size like the Lark Manor Citronelle sleigh bed (Wayfair) | **applied** (`KING_BED_W` x `KING_BED_L` frame overall with headboard / footboard, 76 x 80 mattress, centred between the door swing and the E wall face; the Wayfair page could not be read: placeholder 85" x 94" = Lark Manor's Ashyla king sleigh; 47" foot to closet front, 17" to the open closet leaves; the 13 3/4" each side once noted here was wrong: about 44" on the west (door) side, about 25" on the east) |
| (follow-up) Centre the bedroom / living mini-split heads on the bedroom door | **applied** (both centred 22.8" along `P-LV-BR`, the door centre; the 46" heads run 0.2" past the wall's west end) |
| (follow-up) Bedroom mini-split head with its east end over the east side of the bedroom door; living head at the same place on the other side of the wall | **applied** (both `ms` fixtures centred 18.3" along `P-LV-BR`: east ends on the door's east jamb at 41.3"; the 46" heads run 4.7" past the wall's west end) |
| (follow-up) Letter floorplan with no room dimensions, with the appliances, doors and fixtures of A700 (p16) | **applied** (`out/cmu_plan_furnished_letter.pdf`, `gen_furnish.py`; kitchen as A700 (same 14'-0"); master bath reworked for this smaller bath: curbless shower N end, lav on BD, toilet on S2 15" off the wall, barn door; bed moved east clear of the bedroom door swing; `draw_plan_body(rooms=False)`) |
| (follow-up) Four letter-landscape elevation PDFs (N, S, E, W) filling the sheet inside 1/2" margins; dims and information on the left, drawing not crowded with titles | **applied** (`out/cmu_elev_<view>_letter.pdf`, `gen_elev.draw_elev_letter` / `write_letters`; CIP curved-wall facets now stroked in their fill so no seams show between them) |
| (follow-up) Move the master bath / bedroom + closet wall so the bedroom / closet are 13'-0" wide | **applied** (`P-MB-N` diagonal leg 1.54" toward the bath, square to itself; `P-CLO` extends to it, doors re-centered; master bath 5'-11 15/16" across at its label; window-to-wall dim 3'-0 11/16") |
| (follow-up) Rooms view: dimension from the master bath window RO SE corner, parallel to S2, to the bath side of the bath / closet wall | **applied** (`EXTRA_DIMS`: from the SE jamb at the interior block face, 3'-2 1/4") |
| (follow-up) WH / kitchen, laundry / office, laundry + half bath / kitchen + living walls 1/2" S; master bath N wall 4" S | **applied** (`P-WH` 321.75, `P-OFF-N` 106.75, `P-KIT-S` 149.25, `P-MB-N` N leg 103.25; `P-HALL-E` / `P-HB-E` follow; the diagonal walls stay on their lines, their doors in place) |
| (follow-up) Rooms view: changes drawn normally (no magenta / Δ); room labels and dimension values double size | **applied** (`Svg.marks`; across-room lines through or beside the label, values past the line end when they don't fit) |
| (follow-up) New c1 letter view without rulers, footing, K points, window text, removed wall; with room dimension lines | **applied** (`out/cmu_plan_rooms_letter.pdf`; `draw_plan_body(clean=True)`, `room_dims`) |
| (follow-up) Block-end lines uneven; make them all the same weight | **applied** (plan pieces filled without outlines; every block / CIP / curve end line drawn once at `JOINT_W`, faces drawn separately) |
| (follow-up) c1 / c2 PDFs on letter landscape, 1/2" margins, plan at 1:1 aspect filling the space, title / legend in the right-hand space | **applied** (`out/cmu_plan_c1_letter.pdf`, `out/cmu_plan_c2_letter.pdf`; `draw_plan_letter`) |
| (follow-up) Raise the tie-beam top 0.15" on S (and everywhere) for the W3-MB shortfall | **applied** (`S_WALL_TIE` 14.8375"; L7 beam 12.00-15.36"; L1 / L8 +0.17"; high-window heads unchanged; roof 13'-11" top, 7'-2 7/8" lowest underside) |
| (follow-up) Roof round corners linear (sharp angles) | **applied** (`ROOF_SHARP`: A5 and A6 eaves now sharp corners; corners R1-R6; lowest panel underside 7'-2 11/16" at the S2 / BD corner) |
| (follow-up) High square windows horizontally on CMU intervals | **checked**: HW1-4 jambs already on the 8" module (no cut blocks in either bond); now enforced by a model check, with head joints drawn in the elevations |
| (follow-up) A5 radius 20" → 24" | **applied**; the east wall line is unchanged, so E is 2.31" shorter and the SE corner doesn't move |
| Can bath radiused corners reduce block sawing? | answered above (CIP fill / tune `BD`) |
| Stake-out corner coordinates from one reference | `out/cmu_points.csv`, relative to `C_SE` (the bedroom SE corner) |
| Roof panels, 750 SF / variance #6962, ADA note, general conditions, HVAC/ERV scope, casework → movable tables, RCP beams / mini-splits / fans, open shelving, tag schedule, head heights, ceiling height, step-down | not plan-geometry; for the architect / specs |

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

| (follow-up) Standard 11x17 landscape border / title block with MangoCats branding; no text under 8 pt printed; works in black and white; white backgrounds | **applied** (`titleblock.py`: `new_sheet`, `place_svg` (fits a drawing, floors its text at 8 pt), `notes_block`, `min_font_pt` checker; wordmark redrawn as vector letters in the website's colours with black outlines, website mango and kitten images in `brand/`; Verdana (the website's face) for text; `out/cmu_sheet_template_11x17.pdf`, `out/cmu_rooms_11x17.pdf`) |
| (follow-up) Remove the 1-8 / A-D zone border, keep the bold outline; widen the title block so the drawing area is 12.000" wide | **applied** (`titleblock.py`: zone band and labels gone, bold 1.6 pt border only; title strip 2.75" -> 3.50", drawing area 12.000" x 10.000") |
| (follow-up) WH / kitchen wall 2x6 (5 1/2" thick) | **applied** (`P-WH` 2x4 -> 2x6, centreline 321.75 -> 322.75 so its kitchen face stays on the N wall inside face (y 320); WH depth to the inside of the A1 bulb 3'-0 1/2" -> 2'-10 1/2"; kitchen 14'-0" and living 17'-4" unchanged) |
| (follow-up) Sheet layout to ANSI C (17x22), text still >= 8 pt printed on 11x17 | **applied** (`titleblock.py`: 22 x 17 landscape page; title strip laid out in 11x17 print points and placed at 17/11, 5.50" wide; drawing area 15.000" x 16.000"; `min_font_pt` reports sizes as printed on 11x17; `place_svg` floors drawing text at 8 pt printed; outputs renamed `cmu_sheet_template_ansic.pdf`, `cmu_rooms_ansic.pdf`) |
| (follow-up) Shrink the title block by 1" for a 16 x 16" drawing area | **applied** (`titleblock.py` `DRAW_W` 15" -> 16": title strip 5.50" -> 4.50", drawing area 16.000" x 16.000") |
| (follow-up) Shrink the REV column 5%, centre the revision letters beneath it | **applied** (`titleblock.py`: REV column 24 -> 22.8 pt (11x17 print points), letters centred under the REV heading) |
| (follow-up) DATE column sized so the widest date (NNNN-NN-NN, N the widest numeral) has the same right margin as the left | **applied** (`titleblock.py`: DATE column = 3 pt + width of the widest date + 3 pt = 53.95 pt (was 64), 11x17 print points; Verdana numerals are all 5.09 pt wide at 8 pt; DESCRIPTION column takes the gain) |
| (follow-up) Standard ANSI C sheets for the 5 elevations (4 individual + 1 composite) | **applied** (`gen_elev.write_ansic`: A-200 composite at 1:72 (stacked; 1:64 does not fit 16"), A-201..A-204 at 1:36; per-view information factored into `elev_sections` (letter sheets unchanged); `titleblock.py`: notes flow into columns and return what does not fit, `place_svg(k=...)` for a fixed scale, `scale_bar` / `scale_text` helpers, fonts subset on save (~1.6 MB -> ~0.28 MB a sheet); the elevation L7 CHECK flag now uses the model's 1/64" tie-beam tolerance) |
| (follow-up) A-203: right-hand window jambs and lintel ends missing; block lines at the corner off the corner line | **fixed** (all elevations: `Sheet.poly` strokes a separate closed polyline, since the PDF conversion dropped a stroked polygon's closing side (window / lintel / wall-outline right edges); `cells()` now starts at the stucco face, so the 2" stucco wrap at a run's start gets the tie-beam band and course lines instead of a bare sliver at the corner) |
| (follow-up) Remove the 5'-0" turning circle illustration (temporarily) | **applied** `TEMP_CIRCLES = []`; the definition is kept as `MB_TURNING_CIRCLE` in `design.py`, restore by assigning it back |
| (follow-up) Notched lintels over the doors drawn with a notched outline, not a plain rectangle | **applied** `gen_elev.lintel_outline`: the lintel underside steps up 2-1/2" across each notched (door) RO; L4 over D1 and L8 over D2-OE, on every elevation sheet and the OE detail |
| (follow-up) Door lintel notch: full block opening, not the door RO | **applied** the notch spans the masonry opening between equal 8" bearings (stock piece): L4 over D1 notch 48" (was the 44-1/2" RO, off-centre), the 3-1/2" east jamb pour runs up into it to 82-1/2"; L8 over D2-OE unchanged (its RO is the full 32" opening) |
| (follow-up) Elevations: 24" "blocks" beside openings at run ends | **fixed** `gen_elev.joint_holes`: the lintel bearing (8" past each jamb) hid head joints from sill to lintel top; it now hides them only in the lintel course, so the half-block joint beside W1, D1, D2-OE, W2-LV/BR, W3-OW/K is drawn; RW1 no longer blanks joints around its ellipse |
| (follow-up) South elevation: long blocks at both corners | **fixed** `gen_elev.course_joints`: only joints between blocks were drawn, not a course's first / last block end; at a corner the course that starts 8" in (past the perpendicular wall's block, seen end-on) now shows that joint, on every elevation |
| (follow-up) Bond repeats a course north of W3-MB | **fixed** `_layout_piece(split=True)`: a piece cut off by an opening starts with a full or half block so its joints continue the course laid unbroken (was: full in bond 1, half in bond 2 wherever the piece started), so the sill / head courses no longer stack joints at W3-MB, HW1-4 or above D2-OE; course counts change on E (C1 10/3/0, C2 10/2/0) and OE (C2 2/3/0); OE keeps one stacked joint 8" from its N corner (88" = 5-1/2 blocks between alternating corners) |
| (follow-up) Reverse the corner at C_N2; door-to-window run: one opening hosts the 8" block in C1, the other in C2 | **applied** `Corner('C_N2', flip=True)`: NT 4/0/0 C1, 5/0/0 C2 (no half block as the C_N2 corner unit); OE 6 / 5 whole blocks corner to corner (its stacked joint 8" from the N corner is gone), 3/2/0 and 3/0/0; D2-OE to W3-OW then has one half per course: beside the door in C1, beside the window in C2 |
| (follow-up) ANSI C sheets as pages of a single PDF | **applied** `out/cmu_set_ansic.pdf` (A-101, A-200, A-201..A-204; sheet n OF 6) replaces `cmu_rooms_ansic.pdf`, `cmu_elevations_ansic.pdf` and the four `cmu_elev_*_ansic.pdf`, which `gen_cmu.py` now deletes from `out/`; the blank format stays separate as `cmu_sheet_template_ansic.pdf` |
| (follow-up) A-102, sheet 2 of 7: block layout course 2 + foundation footing | **applied** `titleblock.write_course2_sheet`; `draw_plan_body(roof=, footing=, erv=, op_labels=, footing_dims=)` switches; `draw_footing_dims`: typical width across W (8" / 8" / 8", 24" footing), overall outside-to-outside 40'-3 11/16" E-W, 34'-3 1/4" N-S; footing 24" W x 12" D per the IFP foundation notes; elevations renumbered 3..7 OF 7 |
| (follow-up) A-102: no lintel tags, W1 counter or ext. shower labels; partitions 25% opaque; arc labels clear of the footing and dimension lines | **applied** `draw_plan_body(lintel_tags=False, item_text=False, partition_opacity=0.25, arc_label_out={A4, A5, A7: 16})` on A-102 (those three labels move 16" further out, A7 into the open notch; A1 / A6 stay put) |
| (follow-up) Interior walls: fill the empty wedge where the bedroom / living wall meets the half bath / living wall; A-102 without the W1 counter outline | **applied** `partition_joins` / `draw_partition_joins`: partitions meeting end to end at an angle get the wedge outside the bend filled, their faces extended to where they intersect (P-KIT-S east end x P-LV-BR), on every plan view; `draw_plan_body(drop_items=('W1 counter',))` on A-102 |
| (follow-up) A-102: fill the bedroom / half bath wall junction with the wall colour | **applied** faded partitions (`partition_opacity < 1`) are drawn in one flat tone, the colour the outlined wall gives at that opacity over white (#dcdcdc at 25%), and the end-to-end join wedge uses the same tone, so walls and joins read as one; per-element SVG opacity had left the wedge near-white |
| (follow-up) A-102 interior walls truly 75% transparent, footing outline visible through them | **applied** `partition_polys`: faded partitions are one nonzero-filled path (segment bands, bend mitres, end-to-end join wedges, all CCW) at opacity 0.25, drawn over the footing outline, so overlaps paint once (one even tone, joins included) and the footing shows through |
| (follow-up) DRAWN credit "Claude Opus 5.5" | **applied** `titleblock.DRAWN_BY`, used by every ANSI C sheet (A-101, A-102, A-200..A-204); the blank template keeps its "initials" placeholder |
| (follow-up) Second east elevation cut at mid NT (OE south to the roof edge) on A-200 and A-203 | **applied** `gen_elev.notch_section_body`: OE seen from the east, NT cut at its mid length (stucco, insulation, block courses, tie beam), roof section from the S edge to the cut, OE stucco face and overhang dims, U/S panel at the S edge and T.O. roof at NT; A-200 under the notes / legend at 1:72, A-203 below the main east view at 1:36 |
| (follow-up) Roof plan sheet in the ANSI C series | **applied** A-103 ROOF PLAN, sheet 3 of 8 (elevations now 4..8): `gen_roof.draw(m, body_only=True)` placed at 1:36 with a north arrow and 10' scale bar; roof notes, corners R1..R6 (dx, dy from the stake reference; U/S panel / T.O. roof) and legend in the title strip. The 11x17 `out/cmu_roof.pdf` is unchanged |
| (follow-up) Standardize on 1:36 or 1:72; A-102 outside dimensions tighter so 1:36 works | **applied** ANSI C plan sheets A-101, A-102, A-103 placed at a fixed 1:36 (`titleblock.PLAN_K`, scale field `1:36 on ANSI C`) instead of fit-to-area (A-101 was 1:33); elevations already 1:72 (A-200) / 1:36 (A-201..A-204). A-102 overall footing dimensions 30" outside the footing (was 60"), so the drawing fits 16" at 1:36 |
| (follow-up) 10' scale bars as the standard on the ANSI C pages | **applied** A-101 and A-102 scale bars 10' (were 5'); A-103's bar moved under its north arrow like the other plans; the elevations already had 10' bars; `titleblock.scale_bar` defaults to 10' |
| (follow-up) Southwest elevation at the notch on A-200 and A-204: square to BD, cut at the NE / NT outside corner to the south edge of the visible roof | **applied** `gen_elev.sw_notch_body`: viewer on BD's outward normal (looking NE), the full elevation clipped (`clip_x`) between a vertical cut plane through the NE / NT stucco corner (edge-on: dash-dot cut line, CUT) and the roof's southmost corner (S2 / BD eave); BD stucco face 6'-8" and BD eave dims, T.O. roof at the cut and U/S panel at the S2 / BD eave. A-200 under the east notch view (1:72); A-204 below the west elevation (1:36), its walls / openings seen beside the notch view (A-203 likewise); A-204 omits the legend (same as the other A-20x sheets) |
| (follow-up) Southwest elevation at the notch sees S2 all the way to its corner with E | **applied** the view's right end is the roof's E / S2 eave corner (was the S2 / BD eave corner), so S2 shows to C_SE; dims BD stucco face, BD eave, S2 16'-2" stucco face (oblique) on staggered rows; subtitle on two lines |
| (follow-up) A-200: FF of the east / east-notch and west / southwest-notch elevations level; 10' scale bar between the south and east elevations | **applied** each notch view is placed so its FF lands on the page y of its main view's FF (`A200_FF` records both); the stack leaves a 30" gap after the south view for the scale bar |
| (follow-up) N wall only: swap the C1 / C2 block course layouts | **applied** `flip=True` at C_NW and C_NB: N is now C1 1 full / 4 half (runs through at both corners), C2 3 full / 0 half. WR and NB (CIP arcs at their other ends) swap with N, as asked; no other run changes |
| (follow-up) A-201..A-204: openings seen as a table | **applied** `gen_elev.opening_rows` + `titleblock.table_block`: ruled table OPENING / WALL / TYPE / RO W x H / SILL / HEAD / LINTEL, left to right as seen, above the legend / walls seen; the letter and 11x17 sheets keep the text list. Notch-view titles reserve their measured width (narrower), so the table fits beside the A-204 notch view |
| (follow-up) CMU PLAN FURNISHED sheet at the end of the ANSI C set, "Supplement 1" instead of n OF N | **applied** `titleblock.write_furnished_sheet`: A-104, the furnished plan body at 1:36 with north arrow and 10' scale bar; KEY / DOORS / FROM A700 (`gen_furnish.KEY_LINES`, `doors_list`, `A700_LINES`) in the strip, any overflow bottom right of the drawing area; SHEET box sized so no word breaks |
| (follow-up) A-104: no wall names / block counts, lintel, corner (arc) or door labels; all CMU and CIP pieces the full-block colour | **applied** `draw_plan_body(run_labels=False, arc_labels=False, one_fill=C_FULL, op_labels=False, lintel_tags=False)` via `draw_furnished_body(plain=True)`; the letter furnished sheet keeps its labels |
| (follow-up) A-104: W1 counter's west edge missing | **applied** the PDF conversion drops a stroked `<polygon>`'s closing side; `gen_cmu.Svg.poly` now draws the fill as a polygon and the outline as a closed polyline, so every plan outline (W1 counter, lintel boxes, items) is complete on all plan sheets |
| (follow-up) Supplement 2: tape distances table and labelled outline on the ANSI C set | **applied** `titleblock.write_tape_sheet` (A-105, "Supplement 2"): the corner-to-corner table (gen_stakes points) spans the drawing area 1/2" in from top / left / right, bold = adjacent corners; the stake outline with ST labels and extended-face leaders at 1:60 in the space below, with a 10' scale bar; STAKES / NOTES in the strip |
| (follow-up) A-105 scale 1:60 | **applied** `titleblock.TAPE_SCALE = 60`: the stake outline at a fixed 1:60 (was fit, about 1:56), centred under the table; SCALE box `1:60 on ANSI C` |
| (follow-up) Project name CMU ADU PDQ | **applied** `titleblock.DEFAULTS['project']`: PROJECT box on every ANSI C sheet and the blank template reads "CMU ADU PDQ" (address line unchanged) |
| (follow-up) Rooms plan: align the BEDROOM 13'-0" dimension with the MASTER BATH 5'-7 5/8" dimension | **applied** — bedroom width line moved onto the master bath width line (`DIM_30_N` in design.py); test checks they stay collinear |
| (follow-up) Elevations: ERV inlet / exhaust penetrations in the top course under the tie beam; dryer vent (course 2) and range vent (course 10) centred behind the appliances | **applied** — `Opening.course` / `Model.pen_z`; DRYER-VENT and RANGE-VENT 6" on W (size TBD); plain circles on every elevation, unlabelled circles on the plans (A-102 omits all penetrations) |
| (follow-up) Furnished plan: sofa back midpoint at the middle of the line between the open D1 and half bath leaves, same rotation | **applied** — `SOFA_BACK` (196, 233); the open D1 leaf tip lands 5/8" inside the sofa's NW end; 10 5/16" to the panel clearance |
| (follow-up) Furnished plan: slide the sofa 2.5" SE along its length | **applied** — `SOFA_SLIDE`; open D1 leaf now clears the sofa's NW end by 1 7/8"; 7 13/16" to the panel clearance |
| (follow-up) A-104: dashed continuation of the D1 swing arc a further 45 deg (wide opening) | **applied** — `WIDE_SWINGS` in design.py, `door_swing()` in gen_cmu.py; finer dashes than the 90 deg arc. Found that MuPDF's SVG reader ignores stroke-dasharray, so every dashed line on the SVG-built sheets had printed solid: new `svgdash.undash()` expands dashes before every SVG to PDF conversion |
| (follow-up) A-104: continue the half bath door swing arc a further 45 deg too | **applied** — `WIDE_SWINGS` takes (partition, door) keys for interior doors; `part_door_swing()` in gen_furnish.py |
| (follow-up) Furnished plan: sofa 6" back from the E wall and a further 3" SE along its length | **applied** — `SOFA_SLIDE` 5.5, `SOFA_BACKOFF` 6; clear of both 135 deg door arcs; 4 13/16" to the panel clearance, 23 13/16" to the nearest kitchen chair |
| (follow-up) A-103: CORNERS as a columnar table, no U/S panel column | **applied** — ruled table (corner, dx, dy, top of roof) in the title strip; eave pairs listed under it (an EAVES column does not fit the strip at 8 pt); `notes_block` accepts ('table', cols, rows) items |
| (follow-up) A-103: label C_SE; ANSI C set: no scale ratio labels in the drawing area | **applied** — C_SE crosshair + label on A-103 (R4 tag moved outside the roof, between the dimension extension lines); `scale_bar` draws no ratio label; SCALE blocks unchanged |
| (follow-up) D1: same 44.5" RO, 2" of the jamb pour moved to the west side; hinge at the east pour's face | **applied** — cast (2, 1.5); `door_swing()` hinges exterior doors at the rough-opening jamb (D2-OE has no pours, unchanged) |
| (2026-12-19) Cover sheet citing the code edition | **applied** — G-001: FBC 9th Ed. (2026) for applications on or after 2026-12-31 (8th Ed. if filed earlier), NEC 2023, FFPC 9th, ASCE 7-22; ADA / 36 CFR 1191 wording replaced by "private single-family ADU, accessibility features voluntary" |
| (2026-12-19) Footing under the bedroom / living and kitchen / laundry + half bath walls as bearing walls | **applied** — `BEARING_WALLS` (P-KIT-S, P-LV-BR): 16" x 12" thickened slab, 2-#5, L-bars into the perimeter footing (A-102; EOR to confirm) |
| (2026-12-19) ERV exhaust to the first block centre that clears the separation | **applied** — ERV-OUT at S2 s = 120 (10'-2 3/16" plan distance from ERV-IN, >= 10'-0" M1504.3) |
| (2026-12-19) Interior finishes: 1/4" skim on concrete, 1/2" plywood on studs; WH wall plywood flush with the N stucco face | **applied** — `INT_SKIM`, `PLY_T`, `Model.t_in`; partitions drawn with plywood skins; room dimensions finish face to finish face; P-WH at 323.0 |
| (2026-12-19) Pier W1 / D1: 18" poured pier, same ROs, D1's 2" west pour consolidated | **applied** — `Opening.pier`; D1 cast (2, 1.5), pier (16, 0): block stops at the pier; `Model.cip_s` |
| (2026-12-19) Tie beam top up about 1" | **applied** — `S_WALL_TIE` 15.8375"; roof 14'-3 1/4" top, 7'-3 5/8" lowest underside |
| (2026-12-19) Master bath toilet 18" from the bath / closet wall, 1" clear of the curve | **applied** — `MB_TOILET_S` 188, `MB_TOILET_GAP` 2-1/16" off the S2 finish face (14" rough-in); see NOTES.md |
| (2026-12-19) Window table, ERV ducting, MEP first pass, curbless shower, grab-bar blocking sheets | **applied** — A-601, M-101, M-102, E-101, A-501, A-502 (`gen_sheets.py`) |
| (2026-12-19) Notes: fire access, WH access panel, lintels TBD, curved forming TBD, office quiet space; Q&A | `NOTES.md` |
| (2026-12-19, 2) E-101 / M-101 decluttered | **applied** — duct, grille and receptacle tags as leader callouts / circuit numbers; W-wall tags outside the wall; `callout()`, `receptacle(toff=)` |
| (2026-12-19, 2) Lighting: up-light LED strips 9'-0" AFF on the kitchen W and living E walls; bedroom strip on P-LV-BR 1'-0" below the ceiling | **applied** — new sheet E-102 (`strip_runs`, cove details, ceiling-clearance table); the kitchen strip breaks at HW4; the bedroom cove box doubles as the line-set chase and stops at the bedroom head |
| (2026-12-19, 2) Cover: rotated MB / BEDROOM / CLOSET labels, true scale + 10' bar | **applied** — key plan 1:72 on ANSI C (`KEY_RATIO`, `KEY_LABELS`) |
| (2026-12-19, 2) Shower sloping flush with the barn door opening | **applied** — `SHOWER_END` on the bath face at the barn door N jamb; slab recess = shower area (A-501, all plans) |
| (2026-12-19, 2) Interior floors polished concrete (no tile), shower included | **applied** — A-501 rebuilt: 2" topping over a PVC liner in a pre-sloped recess, 3" strip N of the trench pitched 1/8" to the grate; G-001 note 6 |
| (2026-12-19, 2) Windows: W2-LV one fixed lite; W1 OXXO (centre sashes meet, no mullion); HW1-HW4 motorized awnings | **applied** — A-601 types, remarks and unit elevations |
| (2026-12-19, 2) Three mini-split systems, ODUs on the E wall NW from W2-BR | **applied** — M-102 (`odus`, `ls_routes`): ODU-1 6" from the W2-BR NW jamb, 12" apart; condensate: office to the washer box, living / bedroom via an air gap to the shower trap-primer tap |
| (2026-12-19, 2) Six kitchen counter GFCI on three 20 A circuits | **applied** — E-101 `KITCHEN_COUNTER` (K-A / K-B / K-C = circuits 2 / 4 / 6); panel 30 spaces |
| (2026-12-19, 2) Half bath / master bath wall 1" north | **applied** — `MB_Y` 108.75; bath / bedroom leg keeps its line, the barn door keeps its place (`MB_CORNER`, `MB_DOOR`) |
| (2026-12-19, 2) Removable SS work table in front of the WH wall; range vent raised as needed | **applied** — counter y 184.5-283.5 + `worktable` 30" x 36"; RANGE-VENT s 236-242, course 16 (tie-beam sleeve): 3'-0" from W3-K and HW4, both operable |
| (2026-12-19, 2) Grab bars: no 42" side bar, shorter bar | **applied** — A-502: 24" side bars (MB on the bath / closet wall 12"-36" from S2; HB); swing-up dropped |
| (2026-12-19, 2) FF 5"-7" above grade, landings ~4" below FF at 1/4":12 (IFP S100 note 7 ignored) | **applied** — G-001 project data; NOTES.md |
| (2026-12-19, 3) E-101: plan + panel schedules centred top to bottom | **applied** — `plan_ink` / `place_ink` place plans by their inked extent (all MEP plans); bedroom / office circuit rows merged so the 120 V table fits |
| (2026-12-19, 3) S/CO text overflowed its circle | **applied** — `alarm_r`: circle sized to its tag at 8 pt |
| (2026-12-19, 3) Office: alarm toward the door, W-wall receptacle to the laundry wall, one SE-corner receptacle, two circuits | **applied** — office head moved to the E end of P-OFF-N (`OFFICE_HEAD_S` 90; it was over the door, inside the alarm's 36"); alarm just W of the door; receptacles 28 / 30, one of each on P-OFF-N and on S; OE receptacle dropped |
| (2026-12-19, 3) Bedroom: alarm off the receptacle; drop the N-corner CMU receptacle; E-corner receptacle to the closet wall; two circuits | **applied** — alarm at P-LV-BR s 95; receptacles 18 / 25 on P-LV-BR, 18 on P-CLO (s 5, no door move needed), 25 on the bath wall |
| (2026-12-19, 3) M-102 centred left to right | **applied** — via `place_ink` |
| (2026-12-19, 3) E-102: kitchen / living strips 1'-0" below the ceiling; no ceiling lights, fixtures on frame walls | **applied** — `STRIP_DROP` for every strip; kitchen strip gap at the hood sleeve (runs on over HW4); `WALL_LIGHTS`; pendant dropped; MB vanity on CMU left as owner option; exterior door lights stay on the CMU |
| (2026-12-19, 3) Half bath door: RO east end at the front of an elongated toilet | **applied** — `HB_DOOR` from `TOILET_D` 28 and `DOOR_RO_EXTRA` 1-1/2"; laundry-wall cabinet 64" so the casing clears |
| (2026-12-19, 3) Elevations A-200..A-204: window types as A-601 | **applied** — `gen_sheets.window_glyph` shared by A-601 and `gen_elev.draw_facet`; legend line |
| (2026-12-19, 3) A-501 section: slope the slab bottom at the recess edge | **applied** — `BOTTOM_SET`; 45 deg rise keeps 4" min. (the stair step left a 2" neck) |
| (2026-12-19, 3) Plumbing sheet: cold / hot runs, recirculating hot loop to the MB sink | **applied** — new P-101 (`plumb_lines`, fixture supply schedule, loop schematic) |
| (2026-12-19, 3) FF 6"+ above grade | **applied** — G-001; NOTES.md |
| (2026-12-19, 3) Questions: MB step-down, sloped liner under polished concrete, sheet ordering | **answered** — NOTES.md |
| (2026-12-19, 4) E-102: `$j $k` to the other side of the barn door opening | **applied** — S side of the opening on the bath face (the N side is the shower end); `Lj` moved 1 ft S |
| (2026-12-19, 4) Cold supply enters underground at the closet / master bath wall and S2 | **applied** — P-101: service under the S2 footing, riser + main shutoff in the leg's last stud bay (closet access panel); MB toilet + HB-2 off the riser; cold main runs to the WH inlet |
| (2026-12-19, 4) Electric service from a trench at the bedroom / living wall and E | **applied** — E-101: conduit under the footing, under the slab beside the P-LV-BR footing, up into the panel bay (`elec_service`); outdoor-disconnect question in NOTES.md |
| (2026-12-19, 4) Questions: piping and line sets in the frame walls; real CMU sizes | **answered** — NOTES.md (hybrid piping; line sets stay in line-hide / cove / soffits; corner runs 8n − 3/8", MO 8n + 3/8", 7-5/8" walls: interior +3/8" per block face, +4.3 SF) |
| (2026-12-20) Model the real 7-5/8" block | **applied** — `WALL_T` 7.625 (exterior face held, 8" module kept); `Unit.b0/b1` actual bodies, joints centred on the grid, corner faces exact (`Model._bodies`); `Model.mo_s` actual masonry openings (block jambs nominal + 3/8"), `ro_s` / A-601 from them; partitions re-derived from `W_IN` / `N_IN` / `NT_IN` / `NE_IN` / `DT`; report: head joints + MO actual; footing 8-3/16" each side; rooms +3/8" per block face (NOTES.md table) |
| (2026-12-20, 2) Renumber: A-502 → A-401, A-200..A-204 → A-201..A-205, footing → S-101, roof panel spec → S-201, A-104 / A-105 → X-1 / X-2; add a C-101 site plan | **applied** — `SHEETS` / `SUPPLEMENTS`; `titleblock.write_foundation_sheet` (S-101), `write_roof_framing_sheet` (S-201), A-102 course 2 only; `gen_site.py` C-101 on `site/site_survey.pdf`: S2 stucco 11.5' from the 216.73' line, 25.5' from the 275.08' line (~19.1' to the residence) |
| (2026-12-20, 2) S-101 footing dims inside, plan centred | **applied** — composite 8-3/16 + 7-5/8 + 8-3/16 label inside the room; `_place_plan_centred` |
| (2026-12-20, 2) P-101 lines in the frame walls, over the door heads; cove routing question | **applied** — H / R / C high in P-WH, P-KIT-W, P-KIT-S, P-HB-E, P-MB-N; under-slab leg only to the MB lav / ext. shower; answer in NOTES.md |
| (2026-12-20, 2) E-102: Lc → strip a on P-KIT-S; strip b along the living face of P-LV-BR | **applied** — `strip_runs` KITCHEN S / LIVING LV, `STRIP_SIDE`, `STRIP_SWITCH`; Lc removed |
| (2026-12-20, 2) M-102: line sets in the living-side cove; LS-3 via the kitchen cove and P-HALL-E | **applied** — `LS_RISER_S` 134; `ls_routes` |
| (2026-12-20, 2) E-101: disconnect at the primary residence, ODU-shift option; ODU height question | **applied** — SERVICE notes; answers in NOTES.md |
| (2026-12-20, 3) A-501: slope along the bath / bedroom wall? | **answered** — keep the fall to the N-wall trench (NOTES.md) |
| (2026-12-20, 3) P-101 lines in the LED cove boxes where possible, else frame walls | **applied** — trunk via P-KIT-W past the hood sleeve, the kitchen W cove and the P-KIT-S cove (`PIPE_COVE`, gold halo), then P-HB-E / P-MB-N; under-slab leg to the MB lav only |
| (2026-12-20, 3) M-101: supply along the bedroom E wall to the living area; dampers; bedroom supply at the N end, none on the closet wall | **applied** — `erv_routes` `ebr` (5"), S-2 / S-3, D-1..D-3; closet-wall branch removed |
| (2026-12-20, 3) P-HALL-E laundry / office face flush with the office E finish; half bath 7'-6" | **applied** — `HALL_X`, `HB_W`, `HB_E_X` in design.py; half bath door follows the toilet |
| (2026-12-20, 4) A-501: one plane falling along the bath / bedroom wall to the N trench (trench grate falls W); edge square off the barn door jamb | **applied** — `gf.shower_edge` / `shower_ring`, `SHOWER_PITCH` 5/16"/ft, outlet at the W end, section 2 along the fall, contours |
| (2026-12-20, 5) Move the office east wall 3/8" W so the S and NT head joints are all exactly 3/8" | **applied** — `OE_X` (S 11'-3 5/8", NT 5'-4 3/8"); corner runs off the module by one joint keep their nominal block count (`cmu_model._layout_piece`); K20 / K21 3/8" W; office and laundry 9'-11 7/8" |
| (2026-12-20, 6) Data line D to the residence: conduit 12" E of the water, enclosure DE in the bedroom notch, J1 / J2 on P-HB-E, J3 under S-1; future solar link; pull tape | **applied** — `data_service` / `draw_data` (E-101), D marker (C-101), stub (P-101), SLEEVES note (S-101); NOTES.md |
| (2026-12-20, 6) X-3: notch S elevation, future screen wall and centred 36" screen door under the aluminum beam | **applied** — new `gen_notch.py`; reference sheet X-3 |
| (2026-12-20, 7) X-3: elevation 1:18, key plan 1:36, 10' scale bars on both; W fixed screen 2'-0" | **applied** — `ELEV_SCALE`, `SCREEN_W_SIDE` (E panel 3'-2 1/8") |
| (2026-12-20, 6) Closet 2'-4", bedroom 11'-8" deep and 13'-0" wide (walls moved, not rotated) | **applied** — `CLO_SHIFT`, `BR_W_SHIFT`, `LV_P0` in design.py |
| (2026-12-20, 6) A6 radius replaced by a sharp CIP corner; S2 and BD +8" each | **applied** — `A6_CIP` legs (S2C / BDC, `C_A6`); S2 16'-8", BD 7'-4"; mitred CIP drawing; roof edges merged |
| (2026-12-20, 6) MB toilet at a normal offset from the flat S2 face | **applied** — 12" rough-in (`MB_TOILET_GAP` 1") |
| (2026-12-20, 6) Shower edge rotated 15 degrees about the jamb, fall square to it; pros / cons | **applied** — `edge_rot` 0.5 (`gf.shower_edge`); grate 1" to 1-5/16"; NOTES.md table |
| (2026-12-20, 6) HB-1 in the WH room; one kitchen H / C drop S of W3-K with flex; FS-1-1818-24R sink | **applied** — `hb1_s`, `kdrop`, `sink1`; DW / sink / range re-spaced, hood jog 2'-6" |
| (2026-12-20, 6) Office head back over the office door; heads-over-doors note | **applied** — `OFFICE_HEAD_S`; office alarm on the W block wall (`OFFICE_ALARM_S`) |
| (2026-12-20, 6) Half bath door hinged W (sink side), into the kitchen | **applied** — `DOOR_SWINGS` hinge 0 |
| (2026-12-20, 6) Bedroom E-wall cove for the ERV supply + strip e | **applied** — `ERV_COVE_D` x `ERV_COVE_H` (10" x 9"), E-102 cove detail, M-101 S-2 in the cove |
| (2026-12-20, 8) Permit set self-contained: S-101 building layout table (block face, K-numbers from K22, interior angles, arc centres); C-101 staking note without X-2 | **applied** — `titleblock.layout_points`; X sheets stay at the end of the PDF, not referenced from permit sheets |
| (2026-12-20, 9) G-001: X-1..X-3 rows out of the sheet index | **applied** — `write_cover` lists `SHEETS` only; the X sheets stay at the end of the PDF |
| (2026-12-20, 9) New E-103: smoke / CO alarms + data, out of E-101 | **applied** — `write_alarms_data`; ALARMS note corrected (office alarm on the W block wall, why); data references on C-101 / S-101 / P-101 now E-103 |
| (2026-12-20, 9) Half bath LED cove (strip m) on P-KIT-S, switch $m beside $i; J2-J3 cable through it | **applied** — `strip_runs` HALF BATH, `HB_COVE_OFF`, `data_service` office route |
| (2026-12-20, 9) Laundry: Lh centred over the kitchen door + a second over the office door, both $h | **applied** — `WALL_LIGHTS` (`LAUNDRY_DOOR_C`) |
| (2026-12-20, 9) Office: Lf out; $f / $n switch half of 30 (N wall) / 28 (S wall). Bedroom: $p / $q switch half of 18 (closet) / 25 (living wall); 25 off the bath wall onto the bedroom face of P-HB-E | **applied** — `SWITCHED_RECEPT`, `receptacle(half=)`, `HB_REC_S` |
| (2026-12-20, 10) Office head drawn 34" centred on the door; office smoke alarm onto the frame wall (P-OFF-N W end, 36" from the head) | **applied** — `OFFICE_HEAD_W`, `OFFICE_ALARM_S` computed, `ALARM_DIA`; receptacle 28 on P-OFF-N s 10 -> 18 |
| (2026-12-20, 11) Rec 25 6" N of P-HB-E's S end; rec 30/f on the laundry wall at the S-wall 30's offset from the office E wall; rec 28 back to s 10; $g into the $f $n gang | **applied** — `HB_REC_S`, `OFF_REC30_S`; alarm/receptacle overlap test dropped (different sheets) |
| (2026-12-20, 11) Closet: Ll -> down-firing LED strip l under a 6" x 3/4" ceiling ledge, 4" off the wall | **applied** — `strip_runs` CLOSET, `CLO_LEDGE_W/T`, `STRIP_BELOW`; E-102 CLOSET LEDGE detail |
| (2026-12-20, 11) M-101: S-3 supply run on through the living E-wall cove (strip b) to the living NE corner | **applied** — `erv_routes` (`ERV_S3_END_S`, `ERV_S3_S`, `ERV_D3_N`); living cove outline; strip b at the cove front edge |
| (2026-12-20, 12) Review findings: A-102 joints, A-101 legend + actual MO labels (D2-OE), elevation A6 wording, A-501 step-down 1/2" rec., E-101 rec 25 note, S-201 rev, X-1 kitchen, X-3 / C-101 source line, G-001 date caveat, notes keep short paragraphs whole, version marks uncommitted builds | **applied** — see NOTES "Review findings addressed"; README "What the model shows right now" refreshed |
| (2026-12-20, 12) P-HB-E stud-bay elevation on E-103 (DE, rec 25, J1 J2, 3-gang, H/R/C, condensate, toilet drop, conduit, air gap) | **applied** — `hbe_items`, `hbe_elev`; test `test_dec20_12_hbe_stud_bays_fit` |
| (2026-12-20, 13) Master bath step at the barn door settled: 3/8", 1:2 bevel | **applied** — `MB_STEP`, `MB_BEVEL`; A-501 detail 5, plan 1 callout, option (c), bath FF datum in section key 1 and the notes |
| (2026-12-20, 14) P-HB-E: J1 J2 + rec 25 at 5'-0" AFF, DE above in the N bay; label along the 2:12 line; dim labels left; H / R insulated | **applied** — `HBE_DEV_Z`, `HBE_DE_Z`, `DATA_ENC_S` 25, `DATA_STUB_S`, `Det.dim(at='start')`; 2x6 depth assessed (NOTES) |
| (2026-12-20, 15) Data option 1: router on a 4'-6" shelf; J1 J2 on the middle stud (S side), rec 25 on the S stud (N side), both 5'-0"; 12" x 12" x 4" pull box at 16" AFF replaces DE | **applied** — `DATA_PB_W/D`, `HBE_PB_Z`, `HBE_SHELF_*`, `DATA_JACK_S` 15, `HB_REC_S` 2.5; test `test_dec20_15_data_option1` |
| (2026-12-20, 16) Receptacle 25 on P-HB-E made a 4-gang (four duplexes) | **applied** — `HB_REC_W/D`, `RECEPT_KIND`, receptacle kind '4g' ("25 4G" on E-101); E-101 note and legend |
| (2026-12-20, 17) All office receptacles 4-gang | **applied** — `RECEPT_KIND` covers `OFFICE_RECEPT`; E-101 office note (split = top half of each duplex; S-wall masonry boxes) |
| (2026-12-20, 18) Septic tank and drainfield in the SW corner on C-101 | **applied** — `gen_site.py` `SEPTIC_*`, `septic_facts`; 900 gal tank, six 3' trenches (188 SF), 5' setbacks; area table and notes; alternative layout in NOTES |
| (2026-12-20, 19) Septic redesigned: trenches parallel to the 275.08' line, ATU tank | **applied** — `SEPTIC_ROWS` / `SEPTIC_TANK_ST` in the W-line frame (`septic_frame`, `Placement.inv`); Jet J-500CF in AA Precast 16-065-J05-C4; 3 trenches, 202.5 SF; tank sizes and setbacks researched (NOTES) |
| (2026-12-20, 20) Septic: nested L trenches, conventional 900 gal tank; 2nd and 3rd S legs 2' short for tree roots | **applied** — `SEPTIC_LS`, `septic_frame` (S and W line frames), `_l_poly`; first S leg 20'; 261 SF; tank 13-094-52D-C4 |
| (2026-12-20, 21) Drain, waste + vent plan | **applied** — new P-102 (`dwv_routes`, `dwv_facts`, `write_dwv`): 3" building drain to the C-101 cleanout, V1-V3 2" VTRs in frame walls, AAVs at the kitchen sink and MB lav, HB toilet wet vented by the shower arm, CO-1..3, DFU schedule, stack diagram; A-501 and P-101 notes point to it |
| (2026-12-20, 22) C-101: show an OSTDS zone, design by others | **applied** — `ostds_zone` / `zone_facts` / `_zone_draw` replace the tank and trench layout (about 450 SF, 5' setbacks, hatched); area table now drainfield / 1.5x open ground; notes on the cedar and water-line setbacks; nested-L concept kept in NOTES.md as superseded |
| (2026-12-20, 23) Wet-season water table, preliminary | **notes only** — NOTES.md septic section: SSURGO Albany fine sand, typical 21" (12"-30") below grade; filled drainfield and pump likely; evaluator's borings govern |
| (2026-12-20, 24) ATU + drip alternative, preliminary | **notes only** — NOTES.md septic section: ATU with an engineer-designed drip field (188 SF, 2' setbacks, low mound) compared with filled trenches, PBTS, owner obligations |
