# Structure: block, corners, roof

Real 7-5/8" block, the office east wall move, the A6 and A7 corners, first-pass steel and keep-out zones, the rafter roof.

Part of the CMU2 ADU notes; index, owner decisions and open items: [../NOTES.md](../NOTES.md). Each section is tagged with the round it came from. Sections later replaced are under History at the end.

## Contents
- "Real" CMU sizes: corners, openings, wall thickness
- Office east wall 3/8" west (2026-12-20)
- A6: sharp cast-in-place corner instead of the R24 arc
- 2026-12-24: master bath window W3-MB moved 8" S
- 2026-12-24: A7 also a sharp cast-in-place corner, BD 8'-0"
- 2026-12-24: notch beam in concrete, not aluminum
- 2026-12-24: monolithic slab, the only foundation in the set
- 2026-12-25: first-pass steel and keep-out zones (S-001, S-102, S-301 to S-502)
- 2026-12-25: tops of the inside walls, beam bars, beam seat, trap pit
- 2026-12-25: R-20 rafter roof (CMU2-7)
- 2026-12-29: no beam over the entry (CMU2-33)
- Sources for the S sheets
- History: the insulated roof panels (replaced by CMU2-7)

## "Real" CMU sizes: corners, openings, wall thickness
*From: Answers to the 2026-12-19 questions (round 4)*
**Now modelled (2026-12-20):** `WALL_T` = 7.625, actual block bodies on the
8" module. This replaces the round-4 estimate, which had one error: not
every corner-to-corner run is short.

**How the model lays real block:**
- The exterior block face is still the stake line; nothing on X-2 (was A-105) moves.
  The runs, the openings and the 8" courses stay on the module.
- Each unit is its 8" / 16" slot less one 3/8" joint. The joints are centred
  on the grid (the modular convention), so a block-jambed masonry opening is
  nominal + 3/8" and a block pier nominal − 3/8".
- At a square corner the face is exact:
  - a convex (outside) corner's block is flush with the exterior face;
  - at a concave (inside) corner the through block is flush with the other
    wall's inside face, and the stopping block sits one joint short of it.
  - The ±3/16" goes into that piece's head joints toward a jamb or the
    other corner. Toward a pour, the blocks just shift and the pour takes it.
- `cmu2_report.md` lists every run's head joints and every opening's actual
  masonry opening.

**1. Corner-to-corner runs.**
- **S** (convex to convex, 11'-4"): its 7 head joints per course open
  +3/64" each (3/8" in all). The run is 3/8" "short" in block, as estimated.
- **NT** (concave to concave, 5'-4"): its joints close −1/8" (course 1, 3
  joints) or −3/32" (course 2, 4 joints). That leaves 1/4"–9/32" joints,
  inside TMS 602 (min 1/8"). Between two inside corners the run is 3/8"
  *long* in block, not short.
- **N** (concave to concave) is split by W1 / D1; D1's poured pier and jamb
  pours take its 3/8".
- **OE** (concave to convex) comes out even.
- S's +3/8" and NT's −3/8" cancel E-W across the notch, so nothing has to
  move. Moving OE 3/8" W (NT 5'-4 3/8", S 11'-3 5/8") would make every joint
  in both exactly 3/8" if the mason prefers. That is a 3/8" stake change at
  the two OE corners. **Done 2026-12-20; see "Office east wall 3/8" west" below.**

**2. Masonry openings** (cmu2_report.md, "MO actual"):
- Nominal + 3/8": W3-OW, W3-K, W2-BR, W2-LV, W3-MB, HW2.
- Nominal + 3/16" (one jamb block right at a corner): D2-OE, HW1, HW3.
- Nominal: W1 (corner side + D1 pier), D1 (poured), RW1 (round).
- A-601 (rough opening and unit sizes) now follows these, so direct-mounted
  units are ordered 3/8" wider than at 8". Heights are unchanged in the
  model. A lintel bedded on the jamb blocks adds about 3/8" in the field;
  check the shim allowance.

**3. Walls 7-5/8" thick.**
- Every inside block face is 3/8" further out. Room dimensions on A-101
  (finish to finish):

  | dimension | was (8" wall) | now |
  |---|---|---|
  | Office E-W | 9'-11 1/2" | 10'-0 1/4" |
  | Office N-S | 7'-11 1/4" | 7'-11 5/8" |
  | Laundry E-W | 9'-11 1/4" | 9'-11 5/8" |
  | Half bath N-S | 4'-1 3/4" | 4'-2 1/8" |
  | Kitchen N-S | 13'-11 1/4" | 13'-11 5/8" |
  | Living E-W / N-S | 28'-7 15/16" / 17'-3 1/4" | 28'-8 3/4" / 17'-3 5/8" |
  | Bedroom (30 deg) | 12'-11 1/4" | 12'-11 5/8" |
  | Closet depth | 2'-3 1/4" | 2'-3 5/8" |
  | WH E-W | 2'-7 1/2" | 2'-8 1/4" |
  | MB window jamb to closet wall | 3'-3 5/8" | 3'-3 7/8" |
  | MB width / depth | 5'-6 7/8" / 11'-6 7/8" | 5'-7 1/4" / 11'-7 5/16" |
  | Living (B to half bath wall) | 14'-1 1/8" | 14'-1 7/16" |

  Partition-to-partition dimensions do not change (half bath E-W 7'-5",
  bedroom 11'-8", laundry 3'-0").
- Interior area: 808.5 → 812.8 SF. The footprint (925.5 / 901.8 SF) and the
  RA-26-01 area do not change.
- Partitions that end on a block face now end on the real face: P-OFF-N,
  P-KIT-S and P-WH at x 7-5/8"; P-HALL-E and the master bath stub at the NT
  face; P-LV-BR, P-CLO and the bath / closet leg run 3/8" further to the E
  and S2 faces.
  - The master bath stub and the shower edge stay flush with the NE skim
    face. The WH wall's plywood stays flush with the N skim face.
  - The laundry doors and the bath doors keep their places on the ground;
    the closet doors are re-centred.
- Arcs are modelled 7-5/8" thick too (inner radius R − 7-5/8"). Form them
  that way so there is no step at the block joints.
- The slab edge is flush with the exterior block face (S-101; until 2026-12-24 a
  24" strip footing centred under the wall).

## Office east wall 3/8" west (2026-12-20)
**Applied (owner: yes).**
- **What moved:** the office east wall (OE) exterior face moved from x 11'-4"
  to 11'-3 5/8" (`OE_X` in design.py). OE itself is unchanged at 7'-4".
- **Runs:** NT 5'-4" -> 5'-4 3/8"; S 11'-4" -> 11'-3 5/8". Every head joint
  in both, in both courses, is now exactly 3/8". S had been spreading +3/8"
  (about 3/64" per joint, open) and NT -3/8" (1/4"-9/32" joints).
- **Model:** a corner-to-corner run within one joint of the 8" module keeps
  its nominal block count; its far corner face takes the difference
  (`_layout_piece` / `_bodies` in cmu2_model.py). No run has a head-joint
  spread any more.
- **Stakes:** only K20 (notch NW inside corner) and K21 (office SE corner),
  now K17 and K18, move, 3/8" west. Every other corner and the E / S2 closure are unchanged.
- **Rooms:**
  - The office E-W and laundry E-W go from 10'-0 1/4" to 9'-11 7/8".
  - The laundry / half bath wall (P-HALL-E) follows the office face, so it
    stays flush. The half bath keeps 7'-6", so the half bath / bedroom wall
    (P-HB-E) and the half bath door also move 3/8" west.
- **Areas:** interior 812.8 -> 812.6 SF (812.8 SF again since the sharp A6
  corner); exterior block face 901.8 -> 901.5 SF. The footprint shrinks by about 0.2 SF, still inside RA-26-01.

## A6: sharp cast-in-place corner instead of the R24 arc
*From: 2026-12-20 (6): data line, notch screen wall, wall moves, sharp A6 corner, shower edge, kitchen*
**Applied.**
- **Block:** S2 and BD each run one more 8" module into the corner: S2 is
  16'-8" and BD is 7'-4" (8'-0" since 2026-12-24, below).
- **Corner:** a poured, sharp corner with legs 0'-8 3/8" each side
  (BD's is 6 13/16" since 2026-12-24) joins
  them (labelled on A-101 / A-102 / S-101). The interior angle is about 111
  degrees.
  - Form it with plywood and chamfer strip, or leave it sharp under the
    stucco.
  - Lap the bond-beam steel through the corner and grout the two end cells
    with it.
- **Footprint:** about +0.4 SF (925.7 SF to stucco), still within RA-26-01.
- **Other effects:**
  - The roof keeps six eave corners.
  - The ERV exhaust hood keeps its position on the ground.
  - The W3-MB window and the corner stake (K13 then, K10 now: on the S2 face 8"
    past the old tangent) are updated.

## 2026-12-24: master bath window W3-MB moved 8" S
*From: owner, 2026-12-24*
- One module toward the S corner (toilet wall). The N pier on BD is now 48",
  the S pier is one 8" half block (same in both courses) beside the cast S
  corner: EOR to confirm the grouted, reinforced jamb there.
- L7 (the tie beam over the head) is 12.17" deep at the S jamb and 15.50" at
  the N, against the 12" minimum. The window cannot go farther S without
  raising the roof plane or lowering the head.
- Every BD course is still whole and half blocks, no cuts.
- Pier and L7 numbers here are superseded by the next section.

## 2026-12-24: A7 also a sharp cast-in-place corner, BD 8'-0"
*From: owner, 2026-12-24*
**Applied.** The R24 curve between BD and NE is replaced by a sharp poured
corner. Neither wall line moves.
- **Block:** BD 7'-4" -> 8'-0", NE 3'-5 3/8" -> 4'-0", whole and half blocks,
  no cuts, no poured fill in NE. A full 16" more on BD does not fit: the
  sharp corner is only 11 9/16" past BD's old end.
- **BD's block sits 1 9/16" nearer the toilet corner** (`BD_SHIFT`, half of
  the inside face poured there). That opens the A7 corner. Poured legs,
  outside face, and clear distance between block ends:

| Corner | Legs | Outside | Middle | Inside |
|---|---|---|---|---|
| A6 (toilet), 111.4 degrees | 8 3/8" / 6 13/16" | 12.9" | 8.6" | 4.3" |
| A7 (BD / NE), 128.6 degrees | 5 1/8" / 4 7/8" | 9.4" | 6.1" | 2.8" |

- **Pour:** tight at the inside of A7. Small-aggregate, flowable mix, well
  consolidated. EOR to confirm the corner bars, cover and bond-beam lap.
- **Inside corners stay sharp.** Two bevelled plywood strips form them. A
  radius within the pour could only be about 2" to 2 1/2", and more means
  plaster build-up over the block. A 3/4" to 1" cove strip, or a cove in the
  skim coat, is a cheap option if easier cleaning is wanted. Mesh the skim
  coat over the block / concrete joints.
- **Window W3-MB** stays one half block from the S corner, so it moves
  1 9/16" S with the block. The N pier is 56".
- **L7 is 12.00" deep at the S jamb**, 15.33" at the N: exactly the 12"
  minimum. The owner accepts it; the fallback, if anyone objects, is to raise
  the whole roof plane 1/4".
- The lav first stayed where it was in plan, then moved 2 9/16" toward the
  window: centred on the 16" block N of the window's 8" jamb block (A-101).
  Footprint about +0.1 SF (925.8 SF to stucco).

## 2026-12-24: notch beam in concrete, not aluminum
*From: owner, 2026-12-24*
**Applied** (branch HPWH). `design.NOTCH_BEAM`, `gen_cmu2.notch_beam`.
- **Section:** 7-5/8" wide (8" nominal), 12" deep at its S face, about 13-1/2"
  at its N face (level underside under a 2:12 top), flush with the office S
  block face.
- **Span:** 8'-7 9/16", office SE block corner to the BD block face. Poured
  with the tie beams.
- **Heights:** concrete underside 6'-11 13/16" AFF; stuccoed soffit 6'-11 5/16"
  AFF, 7'-6 1/16" above the notch slab there (6 3/4" below FF).
- **Why concrete over aluminum:** solid header for a future screen wall, its
  weight offsets much of the uplift, closes the tie beam across the notch, no
  isolation or end pockets.
- **Why 12", not flush with the block tops (about 16"):** the owner wants the
  headroom and the air circulation.
- **EOR:** bars, ties into the tie beams, uplift anchors. The BD end bears about
  5" from the W3-MB north jamb.

## 2026-12-24: monolithic slab, the only foundation in the set
*From: owner, 2026-12-24*
**Applied** (`design.EDGE_W`, `EDGE_D`, `FF_GRADE`; S-101 detail
`titleblock._slab_edge_detail`). It replaces the 24" x 12" strip footing + stem
on every sheet and in the Blender model. The set details no other option; S-101
says the EOR may propose another foundation if this one is not structurally
sound. Rough numbers for discussion, not engineering.
- **Edge:** 16" wide, 22" deep from the finished floor, floor 9" above grade on
  every sheet (owner, 2026-12-28; 8" before), so 13" below grade; 12" is the least (FBC-R R403.1.4). The edge was not made deeper: the
  whole building went up 1". Outside face flush with the block.
- **Inside face vertical,** not sloped: the under-slab pipes run 3" clear of it
  (`FTG_CLEAR`). A sloped face would put concrete around them. The usual detail slopes about 45 deg (owner asked, 2026-12-28):
  loose sand holds that slope and the crack-prone inside corner is softer. S-101 has the vertical face formed where the sand will not stand.
  **Since 2026-12-28 (owner) S-101 allows a slope,** 45 deg at most, where no pipe or box-out lies within 21" of the face (18" of slope
  plus the 3"). The bottom stays 16" wide. Dashed in the detail; EOR to confirm.
- **Building drain conflict:** the 3" drain is about 20" below FF at the S wall,
  so it crosses the bottom of the 22" edge at the bars. S-101 asks the EOR to
  approve a deeper edge there.
- **Why it works at 2:12:** floor height decides it, not roof slope. A stem
  wall makes sense from about 16" above grade.
  That is practice, not code: chapter 4 of FBC-R names no height (what could be read of it, 2026-12-28). The code's limit is the fill under
  the slab, 24" of clean sand unless approved (R506.2.1). For X-9 to drain by gravity at the 35" seen in the bore hole, the floor
  would go up another 6-1/2", to 15-1/2" above today's grade: right at the change-over, unless the yard goes up with it.
- **Bearing:** about 1,140 lb/ft at the B wall needs about 12" of width at a
  presumptive 1,500 psf. The block sits at the outside of the edge, so the
  load is eccentric: EOR.
- **Uplift:** about 125-215 lb/ft net against about 545 lb/ft of dead load
  (0.6D) at the N wall. The light interior bearing line needs its own tie-down.
- **Soil:** bore hole near the SW property corner (location approximate, not mapped
  yet), not under the building: dark gray
  rooty topsoil, 8-16" (owner), over light damp fine sand. Strip the topsoil;
  dig test holes at the corners, the middle and the S side facing the dead oak
  (notes/trees.md).
- **Water:** 42-43" below grade on 2026-12-21 / 22, about 38" on 12-25, 36-1/2" on
  12-26, 36" on 12-27 and about 35" from 12-28 to 12-30 and 35-1/2" on 1-1, after 1.27" of rain on 12-24 and 0.2" on 12-27 (notes/site-septic.md); not a wet-season high. Best
  estimate of that high (2027-01-02): about 33", likely 26" to 38". The soil survey gives 21" typical for Albany
  soil and 12" for Sapelo; the line between the two runs about 30 ft E of the house's middle. At 12" the edge would stand in water in the wet
  season: borings govern, and dig in a dry spell.
- **Flood:** FEMA Zone X, no base flood elevation (looked up 2027-01-02; the surveyor confirms).
- **Open:** borings, and the master bath sink drain at the edge.
  The shower recess is on S-101 and the sleeves on S-102 since 2026-12-25.

## 2026-12-25: first-pass steel and keep-out zones (S-001, S-102, S-301 to S-502)
*From: owner, 2026-12-25*
**Drawn as guesses for the EOR to confirm, change or replace** (`gen_struct.py`).
Nobody has engineered this structure yet. S-001 has the design values, the
materials, the bar table with an empty column for the EOR, and the open questions.
- **Wall bars** (`wall_bars`): one #5 in a grouted cell at every corner, wall end
  and jamb, then 48" apart at most. Never in a cell that a sleeve passes; behind a
  box only where no other cell will do. The bars follow the openings, sleeves and
  boxes: move one of those and the sheets move the bars.
- **Slab edge and tie beam:** four #5 each. #4 L-bars at 24" tie the edge into the
  TOP of the slab: the wall stands on the outer half of the edge and tries to roll
  it outward.
- **Keep-out zones:** KO1 to KO9 in the foundation (S-102), KO10 to KO22 in the walls
  (S-301, S-302). (The bath fan's sleeve went with CMU2-26, the shower pipe's, KO23, with CMU2-35.) One list, numbered by the script. Each entry says what the steel
  does there, or how far the hole should move.
- **Where it is tight:**
  - KO1, the 3" drain under the S wall: at 1/8" per ft (since 2026-12-27) the pipe passes over the bottom
    bars, 2" clear. At 1/4" per ft the edge had to go 6" deeper for 2'-0".
  - KO6, the kitchen drain through the bearing footing (notes/plumbing.md: running
    it outside the slab instead).
  - Eight of the fourteen wall holes land on a block web. Moves of 3/4" to 4" fix them.
  - RW1: two wall bars have to run through its poured panel.
  - The W1 / D1 pier: three bars, so the boxes in it are 2-1/2" deep at most.
  - One 2x10 block over BD, between rafters 13 and 14, is cut 8-1/4" x 3-1/2" for the later bath fan's duct (CMU2-26, S-201, question 18).
  - The rafters need wood to sit on: S-502 lets a 1-1/2" treated plate into the tie beam.
- **Checked, and only roughly:** the pier, the uplift on the bearing wall, the bending
  of the slab at the edge. The rest is usual practice for one-story reinforced
  block, not a calculation.
- **Open:** control joints in the block (W is 30'-8" long, E 28'-0") are on no sheet;
  how wires reach the boxes in the block; the three poured corners are tight for
  bars and laps.

## 2026-12-25: tops of the inside walls, beam bars, beam seat, trap pit
*From: owner, 2026-12-25*
- **Inside walls that do not carry the roof** (all but P-KIT-S and P-LV-BR) stop 3/4" short
  of a head plate screwed up into the rafters or 2x10 blocks: S-502 detail 7. The gap was set for the
  panels, which sagged about 1/2" at mid-span under full load; rafters sag too. A wall built tight to them would become a support with only the
  4" slab under it.
  - Mineral wool in the gap, acoustical sealant on backer rod along both faces. The
    plywood laps the head plate and keeps the wall upright, but is not fastened to it.
  - WoodWorks gives no fixed gap for wood framing: the engineer sets it from the expected
    movement, 1/2" to 1" being common
    ([Detailing Non-bearing Wood Partition Walls](https://www.woodworks.org/resources/detailing-non-bearing-wood-partition-walls-below-floor-or-roof-framing/)).
    It says nothing about sound: the EOR confirms the gap.
  - Coves, soffits and ledges are fastened to walls only. The closet's LED ledge moved 3/4"
    down for this (E-102).
- **Top bars of the tie beam** are 3.9" under the ceiling plane on every sheet: 1-1/2" plate,
  1-1/2" cover, the tie. S-301 and S-302 had them at 2-1/2", which left 3/4" of cover.
- **The E wall is a bearing wall:** it carries the ends of rafters 19 to 28. S-201 says so.
- **Notch beam on BD:** the two meet at an angle, so at the inside face about a tenth of the
  seat (9 of 93 sq in) is over the W3-MB window. Question 14 for the EOR on S-001.
- **Shower trap pit:** the outlet is 2" farther E, 14-3/4" from the trench's W end, so the 12" pit
  clears the thickened slab edge (it overlapped it by 1-3/8").

## 2026-12-25: R-20 rafter roof (CMU2-7)
*From: owner, 2026-12-25. Replaces the insulated panels (History, below)*

| From inside | |
|---|---|
| Ceiling | 5/8" gypsum, also the 15-minute barrier over the foam (FBC-R R316.4) |
| Rafters | 2x10 Southern Pine No. 2, 16" apart |
| Insulation | 5-1/2" open-cell foam on the underside of the plywood, R-20; unvented (FBC-R R806.5) |
| Deck | 19/32" plywood, nailed as the roof's diaphragm |
| Covering | Underlayment, standing seam metal: bare Galvalume (CMU2-16, [envelope.md](envelope.md)) |

- **The ceiling plane did not move.** The rafters stand on a plate 5/8" higher than the panels did, so the
  gypsum's face is where the panel's face was. No wall, duct or cove changed. The roof top rose 1/4".
- **Spans:** at most 17'-4 3/8" N of the bearing wall and 16'-8 1/16" S of it. The Southern Pine table allows
  18'-9", for gravity loads only. Wind uplift may govern: EOR.
- **Every rafter is two pieces that lap on the bearing wall**, nailed side by side. No board is over 20'
  (S-201 lists them). The laps also tie the two halves of the roof together.
- **The roof is light:** about 10 psf with the ceiling (S-001), so uplift governs the ties.
- **Ties:** one at both ends of every rafter (S-502 details 1 and 2). The bearing wall's tie-downs are under every
  third rafter (S-102).
- **Lookouts:** 2x10 at 24" carry the W edge and the E corner past the last rafters.
- **R-39 fallback, same rafters:** R-30 batts tight to the plywood and a 2" insulated nail base (R-9.2) over it. FBC-R Table
  R806.5 asks for at least R-5 above the deck here. The roof top rises 2" more. The metal roof's approval has to
  cover a nail base, and the EOR sizes its long screws. S-502 detail 3 shows both roofs.
- **What it gives up:** about 140 kWh a year (roughly $20) against R-39, by our estimate.
- **Open for the EOR:** rafters under wind load, ties, diaphragm nailing, lookouts, the overhang at the E corner.

Energy code: [code-permit.md](code-permit.md), "energy code with the R-20 roof". Span table:
[Southern Pine, maximum spans](https://www.southernpine.com/wp-content/uploads/2023/09/202_SP_MAXspans_0917L.pdf);
nail base, one example: [PAC-CLAD](https://www.pac-clad.com/products/insulation/roof/pac-shield-nail-base/).

## 2026-12-29: no beam over the entry (CMU2-33)

**Owner's decision, engineer to agree** (S-001, question 6). `gen_struct.entry_tails`.

- **Why it was there:** the foam roof panels. Their maker published nothing on cantilevers, another maker stopped at 4'-0", and
  the overhang is 4'-6". The rafters took over on 2026-12-25 (CMU2-7) and the beam stayed by habit.
- **Now:** rafters 4 to 12 are one piece from the bearing wall over wall N to the roof edge. Tail 4'-6" past the block, clear span
  behind it 14'-6". Wall N, its tie beam and lintels carry what the beam shared with them.
- **Rough check, not a design:** bending in the tail 234 to 494 psi under wind uplift (130 mph, exposure B to 140 mph, C) and 227 psi
  with people and the roof's weight. A No. 2 Southern Pine 2x10 is good for about 1,470 psi in wind. So the wood is not the
  question. The ties are: the tail lifts hardest at wall N, and lifts the edge more than a 1'-0" eave does.
- **What else the beam did:** it joined walls WN and B at the top. The tie beam still goes round by WR, N and NB. Question 8 on S-001
  asks how the wind along that side is carried.
- **Looks:** the soffit runs clear from wall N to the edge, with nothing hanging in front of the high windows.
- **If the engineer wants it back:** `git show 1404f6c:cmu2/design.py`, `ENTRY_BEAM`.

## Sources for the S sheets
Read 2026-12-25. They back the starting values; the EOR's own references govern.
- **Roof panels (History):** [Innova plywood panel](https://innovapanel.com/plywood-sip-panel/)
  (4' wide, up to 24' long), [course handout](https://innovapanel.com/wp-content/uploads/2011/07/IEBS0701-W_Handout.pdf)
  (MgO board up to 10' long, splines), [design article, December 2026](https://innovapanel.com/wp-content/uploads/2026/12/Understanding-the-Structural-Design-Philosophy-of-InnovaPanel-Load-Bearing-SIPs.docx)
  (panels on a ridge beam, straps).
- **SIP design and joints:** [SIPA engineering design guide](https://epsbuildings.com/wp-content/uploads/2024/06/SIP-Engineering-Design-Guide-July2019.pdf)
  (sections 8.3, 8.4.4), [SIPA installation guide, FL28131](https://floridabuilding.org/upload/PR_Instl_Docs/FL28131_R1_II_SIPA%20Structural%20Insulated%20Panel%20Installation%20Guidelines%20v2.pdf),
  [Insulspan installation guide](https://www.insulspan.com/wp-content/uploads/2019/02/InsulspanInstallationGuide.pdf)
  (end joints supported), [Murus manual](https://murus.com/wp-content/uploads/2021/10/eps-manual-2-19.pdf)
  (the opposite view).
- **Panel spans, for comparison only (History):** [FL30056 roof evaluation, 2026 code](https://www.floridabuilding.org/upload/PR_Tech_Docs/FL30056_R4_AE_SIPA060523-71r4%20SIP%20Roof%20Evaluation%20Report.pdf):
  OSB faces, not MgO. A 10-1/4" panel at 18' carries 36 psf at L/240, at 20' 29 psf;
  with I-joist splines 51 and 46.
- **Reinforced block:** [CMHA TEK 05-11](https://www.cmha.org/resource/tek-05-11/) (bars at corners,
  jambs and wall ends, laps), [TEK 12-04D](https://www.cmha.org/resource/tek-12-04d/) (cover),
  [FBC-R chapter 6, 2023](https://up.codes/viewer/florida/fl-residential-code-2023/chapter/6/wall-construction)
  (grout, joint reinforcement, lifts, lintel bearing).

## History: the insulated roof panels (replaced by CMU2-7)
The design up to 2026-12-25, and still the one in `cmu/`. S-201 and S-502 no longer show it.

### Innova roof panels: are the span and spline data enough?
*From: Answers to the 2026-12-19 questions*
No. Innova's site (innovapanel.com, plywood SIP page) lists the build-ups:

- 12 mm MgO interior face;
- EPS Type II core (1.35 pcf, about R-4.0 per inch);
- 1/2" CDX top, nominal 6-1/2" to 12-1/4".

It also cites Florida Product Approval FL 16979. It publishes **no roof span
or load tables and no spline capacities**. With the bearing walls added, the
longest clear span (panels running N-S) is **about 17'-7"**, from the
P-KIT-S / P-LV-BR bearing line to the N wall face over the kitchen and
living. Spans elsewhere are 14' to 17'. Wind uplift at 130+ mph Vult also
governs the panel-to-tie-beam connections. **Now (S-201):** 17'-4 3/8" N of the
bearing line, 16'-8 1/16" S of it.

Options, roughly in order of preference:

1. **Ask Innova for project engineering**: stamped shop drawings with spans,
   spline type and spacing, and fasteners and uplift connectors to the tie
   beam. This is the normal route for SIP roofs, and the EOR reviews it.
2. **Stronger splines** at the 4 ft joints: double 2x or LVL, or an I-joist
   spline (the panel becomes a stressed skin over joists at 4 ft). Steel
   tube splines are another option. Surface (plywood strip) splines add no
   bending strength.
3. **A thicker panel**: 12-1/4" if Innova offers it in this build-up. It
   gains both stiffness and R-value.
4. **A mid-span beam** perpendicular to the panels (glulam or steel), on
   posts or pockets in the CMU. It cuts the 17'-7" span to about 9'.
5. **The notch beam** (CIP concrete since 2026-12-24; section at the end of
   this file). It carries the panel ends over the notch.

**Specified on S-201 (was A-103):** the Innova 10-1/4" panel (12 mm MgO + 9-1/4" EPS II
+ 1/2" CDX). That is about R-38 / U-0.028 with lumber splines, and it meets
the FBC-Energy 9th Ed. climate zone 2 ceiling requirement (R-38 / U-0.030).
The 10-1/4" passes energy on its own. Span adequacy is confirmed only by
option 1.

### Do the Innova MgO faces have a documented 15-minute thermal barrier?
*From: Answers to the 2026-12-19 questions*
Not that I could find. R316.4 requires foam plastic to be separated from the
interior by an approved 15-minute thermal barrier. That means 1/2" gypsum
board, or a material tested to NFPA 275. MgO board is noncombustible and
many MgO boards pass NFPA 275. Innova publishes no NFPA 275 report or
listing for this panel, and FL 16979's scope must be checked. Two ways out:

- get Innova's NFPA 275 test or an evaluation report (ICC-ES or similar)
  naming the MgO face as the thermal barrier;
- add 1/2" gypsum board (or a listed MgO or cement board) under the panels.

S-201 notes this.

### 2026-12-25: roof panel joints on the bearing wall
*From: owner, 2026-12-25: panels cut to size at the factory, 20' at most; every end
joint on the bearing wall, not staggered*
**A normal way to build it. Nothing found against it.** S-201 lists the panels, S-502
details 2 and 3 draw the joints.
- **For:**
  - The SIP design guide says the published diaphragm strengths come from tests with
    the panel joints aligned in both directions, so a stagger is not needed for that.
  - Makers ask for the opposite of a mid-span joint: every end joint supported, both
    ends nailed, sealed and taped. The published reports ask for 1-1/2" of bearing;
    each end has 2-3/4" here, so the joint may miss the wall's middle by 1-1/4".
  - Innova describes its own roofs that way at a ridge: panels bear on the beam, with
    engineered straps and anchors.
  - Two short panels are easier to ship and set than one of 33' or more. They also pull
    up less on the bearing wall: a panel running over it lifts it with 1.25 times the
    load of one span, two panels ending on it with 1.0.
- **Against, or to watch:**
  - Each panel spans once. It bends more at mid-span and sags about 2.4 times as much
    as one that runs on over the wall. One maker (Murus) does not recommend single
    spans and staggers its seams.
  - Panel faces may not splice the edge members of the roof diaphragm: steel straps run
    across the joint (S-502 detail 2).
  - It is one unbroken joint, about 35' from roof edge to roof edge with one bend: tape on
    the plate before the panels go down, foam in it, tape over it.
- **Lengths:** two S halves are over 20': strip 8 (21'-7 1/2") and 9 (21'-6"). Innova's web
  page offers up to 24'. Ask Innova and the freight company.
- **Widths (owner, same day): laid out from the E corner.** Strips 3 to 11 are a full 4'-0",
  strips 1 and 2 at the W edge share the rest, 2'-9" each. This replaces two earlier
  layouts: a plain 4 ft grid from the W left the E corner panel as a 2'-2" sliver outside
  the walls, and swapping strips 10 and 11 still left a small loose triangle in strip 9.
  - Every panel piece now has its middle over its supports. The smallest is the N
    half of strip 9, 16.4 SF, with its middle 3" inside.
  - The joints miss the living wall cove, and only two
    come down over a door of the bearing walls (laundry, bedroom).
  - Premier SIPS, another maker, asks at a corner that hangs out both ways for a panel at
    least twice as wide as its overhang past the side wall
    ([bulletin R-2](https://sips.premierbuildingsystems.com/hubfs/Premier%20SIPS/Content%20Resources/Technical%20Docs/Technical%20Bulletins/TechR-2_SIPS+Roofs+Cantliever+Conditions_7-22.pdf)).
    About 19" past the block here, so 38": 2'-2" fails, 4'-0" passes.
    **Its second rule is not met:** the back span has to be at least twice the overhang
    along the panel. Along the W side joint of panel 11 the overhang is 28", so 56". The two walls
    are about 43" apart there (55" center to center). No layout of the joints changes that.
  - Innova publishes 4 ft wide panels and no rule for narrower ones or for corners. The
    narrow cut, the corner's fastening and its uplift are for Innova and the EOR.
- **Seen, not drawn:** over the bedroom the bearing wall and S2 are parallel, 30 degrees
  off the panels. Panels turned square to them would span about 14'-5", have square
  ends and stay under 20'. But the bath / bedroom wall (barn door) would then have to
  carry roof, on its own footing.
