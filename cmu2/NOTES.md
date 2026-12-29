# CMU2 ADU: design notes, open decisions and answers

These notes go with the ANSI C set (`out/cmu2_set_ansic.pdf`). Section numbers in
brackets refer to the FBC-Residential 9th Edition (2026) unless marked
otherwise. "EOR" means the engineer of record.

**CMU2 is the cost-down version of the CMU design.** It started as a copy of `cmu/` on
2026-12-25. Decisions and dates up to then were made for CMU and hold here until a CMU2
decision changes them.

**The IFP 11.29.2026 reference set** (A0xx, S5xx and the rest) is mostly copied from
other projects. Beyond the rough floor plan, nothing in it reflects this design. It is
not signed, not sealed and not approved by anyone. Take no size, note or detail from it.
Where it disagrees with this folder, this folder governs.

## Topic files

The notes are split by topic. Read this index first, then the one topic file a question needs.

| File | Covers |
|---|---|
| [notes/code-permit.md](notes/code-permit.md) | Code editions, wind, floor height and flood, sheet set order and numbering, the permit set without the X sheets, review findings, termite treatment, the energy code with the R-20 roof. |
| [notes/site-septic.md](notes/site-septic.md) | C-101 placement, the OSTDS zone, water table, bore hole readings and photos, alternatives, tanks and setbacks. |
| [notes/structure.md](notes/structure.md) | Real 7-5/8" block, the office east wall move, the A6 corner, first-pass steel and keep-out zones, the rafter roof (CMU2-7); the roof panels it replaced, under History. |
| [notes/envelope.md](notes/envelope.md) | The EIFS outside finish (CMU2-6), direct-mounted windows, bucks vs direct mounting, the N high wall, window types, the notch screen wall. |
| [notes/plumbing.md](notes/plumbing.md) | Water service, supply and recirculation routing, kitchen sink, drain/waste/vent, kitchen drain outside the slab, condensate, curbless shower, step-down, sloped liner. |
| [notes/mechanical.md](notes/mechanical.md) | ERV location, hanging and ducts, range hood, mini-split systems, line sets, ODU and head sizes, supply routing, coves, water heater (electric now, heat pump later), its ducts and sound seal. |
| [notes/electrical.md](notes/electrical.md) | Service and disconnect, receptacles and circuits, switches, lighting strips, smoke/CO alarms, data line and P-HB-E, solar battery location. |
| [notes/interiors.md](notes/interiors.md) | Master bath toilet, king bed, W1 granite counter, half bath door, interior wall moves. |
| [notes/trees.md](notes/trees.md) | Trees near the ADU: species, trunk size (dbh) and field tape distances to the property lines and the stakes. |

The change log (what was asked and what changed, by round) is in [CHANGELOG.md](CHANGELOG.md).

## Owner decisions and design intent

### Outside finish: EIFS, not cement stucco (CMU2-6)
**2026-12-25, owner:** EIFS (synthetic stucco) on 1-1/2" standard EPS foam, with ultra-high-impact mesh
from the bottom edge to 6 ft above grade. It replaces 1/2" cement stucco on lath over the same foam. The
skin is still 2" thick, so "stucco face" and "to stucco" in older notes are the same line as the EIFS face
now. Why, the spec and what is open: [notes/envelope.md](notes/envelope.md).
**2026-12-26, owner:** finish color to match James Alexander Limewash "Marinia", one even color, no mottled look.

### Fire department access
Fire department access for the ADU is the same as for the primary residence:
the same driveway, address approach and hydrant. No separate fire lane is
proposed. The ADU will carry its own visible address marker (unit
designation per the COJ addressing office).

The only measurable check that applies is the 150 ft hose-lay rule, FFPC 9th
Ed. (NFPA 1) 18.2.3.2.2. Every part of the ADU's exterior wall should be
within 150 ft of the driveway along a walkable route. Confirm that on the
site plan. If it fails, the AHJ may ask for an extension or a turnaround.

### HPWH option 1: square alcove (branch HPWH only)
2026-12-24 (72). The alcove's R24 curve is now square block, 8" wider to the E:
4'-8" x 3'-4" outside; inside 3'-4 1/4" wide x 2'-9 1/2" deep behind P-WH. Its N
face stays at y 368. Windows, doors, vents and fixtures did not move; N is 12'-0"
and starts at x 56 (`N_X0`), so the pier W of W1 is 8" instead of 16" (EOR: L3's
W bearing is that 8" beside the corner). WN is between two outside corners and
takes up 3/8": 1/2" head joints. Area 930.0 SF to stucco (was 925.8; RA-26-01 max
950). Stake points: K1-K4 are the alcove; the old K4-K22 are now K3-K21.
The heater drawn is still the 22" placeholder. For a ducted 80 gal unit (LG
APHWC801L, 22-7/8" square, exhaust at the back) the alcove is still under LG's
listed clearances: ~47" wide and ~43" deep.
Intake under the B ceiling (owner): to move air across the room, so the cold
exhaust near the refrigerator does not short-cut back to the intake.

### NE bump: square and sharp corners (branch HPWH only)
2026-12-24 (73). NB / B (90 degrees, was the A4 R24 curve) is a square block corner:
NB 3'-4", B 7'-4". B / E (120 degrees, was the A5 R24 curve) is a sharp poured corner,
5 7/8" legs outside, like A6 / A7; B and E (28'-0") each take 8" more block. No wall
line moved, no cut block or stacked joint. 931.3 SF to stucco. **No curved walls are
left on this branch.**
- The pour is 10 1/8" wide outside, 6 5/16" at mid-wall and 2 1/2" inside between
  the block ends, about as tight as A7: small aggregate, EOR to confirm bars and lap.
- RW1 stayed put then; since moved 8" W (76, below).
- The living E-wall cove and light strip stayed put; they stop about 11" short of the
  new inside corner.
- Stake points are K1-K19: K5 is the square corner, K7 the sharp one; the old K11-K21
  are now K9-K19.
- **Closed 2026-12-25:** the living receptacles on B and E were 14'-4" apart, NEC 210.52(A)
  allows 12'-0". They are 11'-4" apart now (notes/electrical.md).

### Entry beam; WN and B 8" north tried and reverted (branch HPWH only)
2026-12-24 (74) moved WN and B 8" N to y 376; **(78) moved them back to y 368**, so the
numbers in the two sections above hold again (931.3 SF to stucco). To bring the move back:
commit 0f55bb6. It gave the alcove 8" more depth.
- **Heater depth now:** 32-5/8" from the alcove's back finish to the 30" working space kept
  clear of the range. A 24" GE GeoSpring 50 could have up to 8-5/8"
  behind it (7-5/8" as drawn, 80); GE asks for 7". An 8" duct elbow does not fit behind it: the exhaust has to
  turn up or over the top. Check against GE's duct kit before choosing.
- **The roof over the entry recess** without a beam cantilevers 4'-6" past the N wall's
  block, 12'-0" wide between WR and NB. (Reasoned for the roof panels, before CMU2-7; the
  rafters bear on the beam too.) Innova publishes no cantilever data. Another
  maker's bulletin (Premier SIPS R-2, OSB faces) stops at 4'-0" on plain block splines, and
  allows 6'-0" with I-joist or double 2x splines at 4'-0" and a back span of twice the
  overhang (10-1/4" panel: 91 psf). Uplift is the worst case: it puts the MgO face in
  tension. So the beam stays.
- **Entry beam** (75, `ENTRY_BEAM`; S-201, A-201, Blender): the CIP tie beam
  carried straight across, WR to NB, in line with WN and B: 7 5/8" x 13 3/16" at its N
  face (11 7/8" at the S), 12'-0" clear, underside 12'-0" AFF, level with the block tops
  of WN and B and 8" over the high windows. 1'-2" of roof past it. Pour it with the
  tie beam. **EOR:** size, bars (top bars lapped into WN and B), uplift anchors.
  Finish as modelled: foam + EIFS on the N face; EIFS coats only, no foam, on the soffit and back.
- RW1 is on the block module nearest the middle of B (76): 2'-8" from the square corner to
  its W edge, centre 2 15/16" W of the middle of the outside face, 4 9/16" W inside.

### Water heater: plain electric now, heat pump later
**2026-12-25 (CMU2-2 to CMU2-5), owner:** first occupancy gets a plain electric heater, which the owner
already has. No ducts and no sound seal are installed. The alcove, the cove, two covered openings over
the P-WH header, the circuit, the pan and a capped condensate line are built ready for a heat pump
heater. List: [COST-DOWN.md](COST-DOWN.md); reasons and open items: notes/mechanical.md.

### Roof: R-20 rafters for now (CMU2-7)
**2026-12-25, owner:** 2x10 rafters 16" apart under the standing seam metal, with R-20 foam under the
plywood and a 5/8" gypsum ceiling, instead of insulated roof panels.
- **Energy code, intended:** FBC-EC R402.1 Exception 3, which accepts R-20 if four conditions hold. The hard one
  is a blower door test below 3 ACH50. Plus 10 credits, from the heat pumps.
- **If that fails:** R-39 on the same rafters, R-30 batts and a 2" insulated nail base. Decide before the
  metal goes on.
- G-003 states both; S-201 has the roof's layers. Reasons: notes/code-permit.md (energy), notes/structure.md (rafters);
  list: [COST-DOWN.md](COST-DOWN.md).

### Roof metal: bare Galvalume (CMU2-16)
**2026-12-26, owner:** the standing seam roof, its drip edge and trim are bare Galvalume with a clear acrylic coat, no paint
(A-103). What it must not touch, the warranty question and the energy credits: notes/envelope.md.

### Eaves: metal fascia, painted soffit
**2026-12-26, owner:** Galvalume fascia over the whole face of the 2x10 at the roof edge; fiber cement soffit, primed and
painted to match the EIFS ("Marinia"); all by the contractor (A-103). Why: notes/envelope.md.

### Gutter on the low roof edges (CMU2-18)
**2026-12-26, owner:** a gutter along S, BD and S2, all draining to the BD / S2 corner, with an "aggressive" slope: 1/8" per ft on
the level S edge (A-302); BD and S2 follow their sloping edges. One outlet there, 4" round PVC with an adapter
under the fascia (owner; A-302 detail 5). **2026-12-27, owner (CMU2-21):** the pipe runs E along S2 under the eave, in front of the
ERV exhaust hood (detail 4), and comes down at the S2 / E corner, for now with a foot turned E onto a splash
block (CMU2-20). The buried pipe to the bamboo grove is put off: X-5, its strip kept clear on C-101. The numbers: notes/envelope.md.

### Inside plywood and wood finish: by the owner (CMU2-8)
**2026-12-25, owner:** the owner supplies and puts up the 1/2" plywood on the inside stud walls and does the
finish on all inside wood. The contractor keeps the shower walls, the water heater panel, the coves and soffits, the
trim and the paint on everything that is not wood. G-002 says so; the order of work and the
certificate of occupancy: notes/interiors.md.

### Limewash on the bare block (CMU2-12)
**2026-12-26, owner:** James Alexander limewash, Montagna Rossa, straight on the raw block inside. No skim coat. The finish
face is the block, so rooms are 1/4" bigger at each block wall. The barrier under the EIFS is now the wall's air
seal: notes/interiors.md.

### Shower tile, and white limewash up high (CMU2-23)
**2026-12-27, owner:** 12 x 24 tile, stacked, to the last course under the overhead pipe; backer board on the frame only, tile straight on
the leveled block, to keep 2" of width. Ceiling and block above the coves: limewash in Ghiaccio. All plywood: one matte clear finish, above the coves too.
**Master bath, later the same day:** no limewash. Bath paint matched to Montagna Rossa on the bare block and to Ghiaccio on the ceiling and above the tile.
The wall over the barn door and beside the toilet is plywood, to the ceiling: notes/interiors.md.

### Surface boxes on the block (CMU2-9, CMU2-11)
**2026-12-25, owner:** seven outlets on block walls are surface boxes with surface conduit (SM on E-101): the W wall
counter and corner table, dishwasher, range, living room E wall and both on the office S wall. The refrigerator's
is on the frame wall beside it. The other boxes on block walls stay set in the wall: notes/electrical.md.
**2026-12-26, owner (CMU2-11):** they are Legrand Wiremold 700 raceway and boxes, white. Only the range keeps a
steel box and conduit, painted to match: its wire is too big for the raceway.
**2026-12-28, owner (CMU2-25):** the W counter's, the corner table's and the living room's are flush boxes again, each fed by conduit in its
own block cell from a hole behind the cove. The outside outlet on E is fed the same way and moved over ODU-2: notes/electrical.md.

### High windows: hand cranks now, motors later (CMU2-10)
**2026-12-26, owner:** HW1 to HW3 are cranked by hand with a long pole. Motors are wanted in the future and are not in the
contract. The contractor installs only the cable and boxes for them (E-102); the motors are on X-8: notes/envelope.md.

### LATER: GE 50 water heater and its ducts (branch HPWH only)
2026-12-24 (79). X-6 (M-103 has what is built now), `gen_hpwh.py`, `design.WH` / `WH_DUCT`. GE Profile GeoSpring
PH50S10BPY (now `design.WH_LATER`), 24" x 68-1/4", centred in the alcove: 8-3/8" each side, 7-7/8" behind (GE: 7"),
its front 35-1/8" from the range (81). **GE's page says this model is no longer made**:
confirm stock or pick its replacement before anything is built around it.
- **Intake:** 10" round, up off GE's hood, over the P-WH header, E along the N wall, 1"
  over the high windows and 1/2" under the ceiling, open end at NB (x 200).
- **Exhaust:** a round 10" elbow does not fit behind the heater, so a shallow removable
  boot, an 18 x 5 riser, 9 x 10-1/2 past the intake riser, a taper in P-WH, then 11-1/2 x 8
  (each at least the area of 10" round) in an 18 x 11 cove on the kitchen W wall. It falls
  2:12 with the roof and clears the range vent sleeve by 3/8". Since 2026-12-25 (139) it ends in
  a 30 x 8 grille in the cove's front, centre 9'-0 7/16" AFF, blowing E across the room; before, in a slot
  behind the refrigerator (why: notes/mechanical.md).
- **Duct limit:** GE allows 216 ft of equivalent 10" rigid duct for both ducts together
  (8": 68 ft). Estimate about 164 ft; the boot, the elbows and the turn out to the grille are
  the biggest losses, the straight run to NB costs only its own length.
  GE gives no airflow or fitting losses. HVAC contractor to verify.
- Strip a sits on the cove's front edge and stops 12" short of P-WH. The water lines are
  in the cove, on the wall behind the duct (139). Wrap the exhaust: the air is cold.
- **Purpose of the long run** (owner, 2026-12-25): it stirs the air of the kitchen / living
  room and keeps the noise in the alcove. The P-WH panel is now a sound seal: two layers,
  gaskets, two pieces (X-8, X-6, notes/mechanical.md).
- **Open:** GE to accept the boot in the 7" rear clearance; hood and rear outlet heights
  (scaled from GE's drawings).

### Water heater access
The water heater is reached through a removable panel in the wall between
the WH enclosure and the kitchen (P-WH). The panel is one 1/2" plywood
sheet, about 35 lb (CMU2-5; the later sound seal makes it two pieces of about 45 lb), screwed,
not glued or caulked, to the framing. Ordinary tools take it off. This is
acceptable under M1305.1 because the panel is not "permanent construction".

That section also asks for three things, and the kitchen makes all three tight:

- the opening must be large enough to remove the heater (24" diameter);
- a level 30" x 30" working space in front of the controls;
- no other appliance or construction in the way.

**Drawn 2026-12-24 (71): a 30" opening (A-601 detail), AHJ to accept.** With the kitchen as the owner laid it
out on 2026-12-24 (81), 26-3/4" is left between the range and the WH wall. The range
does not count as movable: FBC-P 502.5 (9th Ed.) wants access without removing
"other appliances", with no exception for ones on a cord (FBC-R M1305.1: same
rule in the model code; Florida text to be checked). But the 30" x 30" is
measured in front of the heater's control side, not from the wall. The heater's
front is 36-5/8" from the range (35-1/8" with the GE 50), so the space fits if it may run through the
wall. The opening is 37-3/4" clear (30-3/4" on main) and 7'-0" high, to the floor, no sill plate,
controls facing the kitchen. Each side has a 2x6 flat on the bare block
(5-1/2" along it, 1-1/2" proud), set 1/2" back so the panel's face is flush with the N wall's
finish. Skin on the kitchen side only, above the header too; everything behind the panel is
unfinished: bare CMU, no skim coat (83). The pipes cross above
the header. The disconnect moved off P-WH to a flush box in the WR block wall
(near the corner: mason / EOR to pick a cell with no bar). That leaves 5-1/8" spare
before the range. The work table is centred in the 26-3/4", 1-3/8" clear at each side.

Otherwise as settled 2026-12-19 (2): the last piece of the W run, in front of the
WH wall, is a freestanding stainless work table: since 2026-12-24 (81) the Regency
600TSSB2424S, 24" x 24", top at 34" (its adjustable feet may add 1-5/16" to 2-3/4",
the maker's FAQ says), 4" backsplash, undershelf. The range stops at y 293.375. To service the heater, lift the table
out, then unscrew the panel. The table is movable furniture, not permanent construction. The inspector may want to see that it is
not fastened down.

A second Regency table (Dec 25), 600TSSB2460S, 60" x 24", stands under W1, centred on the
window, its back on the N wall (`SST60`). It fits under the W1 counter only with its feet
turned in: the counter's underside is 40-1/2" up (granite on
stainless bars, CMU2-13, A-302); the
backsplash top is 38", plus 1-5/16" to 2-3/4" for the feet.

The drain pan drains outdoors through the W wall; the condensate line beside it is capped until
there is a heat pump heater (CMU2-2). The T&P ends
over the pan (P-102). A heat-pump water heater needs a large air volume or ducting. A
resistance heater does not.

### Recessed door lintels: to be decided
D1 (L4) and D2 (L8) use lintels with a 2-1/2" recess over the rough opening.
There are two ways to build them:

- **Special-order precast** (e.g. a Florida precast maker's recessed U-lintel).
  Fast, with a known capacity from the maker's load table. Long lead time and
  a minimum order.
- **Cast in place:** a bond-beam or U-block course with a formed recess,
  continuous with the tie beam. No lead time and continuous with the tie
  beam, but it needs shoring and formwork, and the EOR must detail the
  reinforcing and the recess.

Decision pending. Either way, the EOR confirms bearing (8" minimum each end)
and depth under the tie beam.

### Curved concrete walls: forming method to be decided
**Main branch only:** branch HPWH has no curves left (A1, A4: square block; A5: sharp
cast-in-place corner).
The R24 curves (A1, A4, A5) are drawn as cast in place. Both master bath
corners (A6, 2026-12-20 (6); A7, 2026-12-24) are now sharp cast-in-place
corners, formed with plain plywood. Two ways to form the curves:

- **Sonotube halves or quarters** (48" outer / 32" inner tubes, concentric).
  Cheap and stock. The thin walls need bracing and spacers, and each pour
  height is limited.
- **Braced radius forms:** plywood ribs and bent plyform, or rented radius
  forms. Truer and stiffer, so taller pours work. More labor or rental cost.

Decision pending. Both pair with the block straights at the same module.

### The office is a quiet space
The office is meant as a quiet room, not a through route. Its only interior
door opens from the laundry. D2 opens to the notch. Nobody needs to pass
through it to reach another room. That is why it has no turning space or
pull-side clearance like a main route. The 2026-12-19 review raised this as
an accessibility gap; the owner accepts it.

### High N wall stays block
The N wall stays CMU up to the tie beam, as drawn, with the tie beam as the
head of HW1–HW3. The steel-stud pony wall discussed below is not pursued.

### Interior floors: polished concrete
Every interior floor is the slab itself, polished and sealed, with no tile.
That includes the curbless shower (A-501): a 2" concrete topping over a PVC
liner in a pre-sloped slab recess, polished to match. Plan for it:

- control-joint layout on the plans before the pour;
- slab protection through construction;
- no curing compound that blocks the densifier.

### Decided 2026-12-25 (after the plan review)
- **Roof panels**, cut at the factory with all end joints on the bearing wall: replaced by the
  rafter roof the same day (CMU2-7). The rafters lap on that wall.
- **Structural sheets** with best guesses and keep-out zones for the EOR (S-001 to S-502).
- **Drainfield:** nothing is settled until an independent certified evaluation (C-101).
- **Living room smoke alarm** on the short NB wall (E-103, notes/electrical.md).
- **Shower recess and termite treatment** are on the foundation plan (S-101).

### Finished floor height
The finished floor (FF) is **9" above the adjacent finished
grade** (owner, 2026-12-28; 8" from 2026-12-24, before that "at least 6""). Poured
4" slabs fill the entry alcove (D1) and the notch (D2): 5" below FF at the back wall,
falling N and S at 1/4" per ft (2% minimum, R401.3) to 1' past the roof edge, their open outer edges thickened to 12"
(owner, 2026-12-26, CMU2-19; `design.DOOR_SLAB_*`, notes/code-permit.md; pavers before). IFP S100 note 7 (16"–24") does not
apply. Details are in the answer further down.

---

## Open items (for the EOR)

No architect: the owner goes straight to the EOR (2026-12-26; [code-permit](notes/code-permit.md), last section).
Updated 2026-12-26. Grouped by trade; each item names the sheet that carries it.

**Structure and envelope**
- **Every bar, size and anchor on the S sheets is a guess** until the EOR confirms it.
  S-001 lists the open questions, S-102, S-301 and S-302 the keep-out zones.
- Control joints in the block walls and in the slab: on no sheet yet.
- Vult, exposure, debris region; window and door DPs (A-601). W1's approval under
  the 2026 code; W2-LV fixed-lite approval at the DP.
- Rafter roof (S-201, S-502): the EOR sizes the ties at both ends of every rafter, the plywood
  nailing, the lookouts and the rafters under wind load.
- **Energy route for the R-20 roof** (G-003, CMU2-7): a rater confirms R402.1 Exception 3 and the 10
  credits before the permit; blower door below 3 ACH50. Fallback: R-39, before the metal goes on.
- Notch beam (S-201, X-3): CIP, 7-5/8" x 12" at its S face; EOR to size bars,
  uplift anchors and the ties into the tie beams. Its BD end bears about 5" from
  the W3-MB north jamb.
- Bearing-wall thickened slab and headers (S-101); monolithic slab edge per the
  EOR and geotech (presumptive 1,500 psf; wet-season water table by borings).
  Nine pipes and conduits touch the edge or the bearing footing (S-102, KO1 to KO9). The
  3" building drain goes through the edge at the S wall between its top and bottom bars: it falls
  1/8" per ft since 2026-12-27, so the edge is not deepened. The kitchen drain crosses the bearing
  footing, 4" deeper there: detail 5 on S-501 (notes/plumbing.md).
- P-LV-BR framed opening for the 5" SA at the E wall (header, EOR); line
  sets inboard of the duct at that corner (M-101).
- Recessed lintels: precast or cast in place. Curved-wall forming. (Both
  "to be decided" above.)
- Sharp CIP corners at A5, A6 and A7: forming, corner bars, bond-beam lap (EOR).
  The blocks are only 2 3/4" apart at the inside of A7 (S-101).
- L7, the tie beam over W3-MB, is 12.00" deep at the S jamb: exactly the 12"
  minimum, no tolerance. The owner accepts it (2026-12-24). If anyone
  objects, raise the whole roof plane 1/4" (`S_WALL_TIE` in design.py). The S jamb
  pier is one half block per course: EOR to confirm it (S-201, A-201).
- Windows and doors: order to the A-601 MO / RO columns (actual masonry
  openings; field-measure before ordering). CIP arcs and pours formed 7-5/8".

**Site and septic**
- Site plan (C-101) is on the old survey: a current survey locating the
  staked ADU corners, the FEMA flood zone / FIRM panel (a flood zone
  could override the FF 9" above grade), drainfield and septic setbacks (FDOH)
  and impervious area are still needed.
- Septic (C-101): design in flux, by others (DOH-Duval permit). Likely
  high-capacity chambers, e.g. ADS / Infiltrator Quick4 Plus High Capacity,
  Infiltrator Low Profile or Prinsco chambers, which DOH product approvals
  credit with more absorption area than they occupy. Still needed: soil /
  seasonal high water evaluation, neighbours' wells within 75', confirm no
  JEA sewer, and the cedar's protection zone. The cedar is taped (25.1" DBH,
  trunk 6'-5" from the W line and 42'-10" from the S line: about 17'
  outside the install zone); its dripline is not measured yet. All trees: C-102 (notes/trees.md,
  notes/site-septic.md).
- Septic area, by the owner's stakes D1 to D6 (2026-12-28): install zone 414 SF, expansion area
  201 SF E of D3-D5 and the arc D5-D6 round a palm, to where it narrows to 3'. Building placed by tapes from its corner stakes (2026-12-28): 12'-10" from the S line, 23.8' from the W line. Open: tape ST9 to the W fence, an extra trench along S2 (2" too narrow now),
  and where the roof water goes then (notes/site-septic.md).
- Proposed gravity layout, X-9 (2026-12-28): four equal chamber trenches, 274 SF of 250 needed, 25'-6" from the big cedar's middle.
- Alternate, X-10 (2026-12-28), not decided: tank at the office's S wall, low chambers under a 2" mound, 265 SF; needs the house 2'-0" E and 6" N, and water at 36" or deeper.
  Needs the wet-season water at 41-1/2" or deeper, and the owner's yes to building in the expansion area (notes/site-septic.md).
- Keep, E of the boundary stakes: the palm and a mature bird habitat bush (owner, 2026-12-28). The bush is not taped; it may move L4 or the tank of X-9.
- Bore hole, SW corner: water 42-43" below grade on 12-21 / 22, about 36" on 12-27 after
  1.27" of rain on 12-24, about 35" on 12-28 after 0.2" more. Not the wet-season high, but already too high for a
  field wholly in the ground (notes/site-septic.md). Keep taking daily readings.

**Plumbing**
- **EOR to approve:** the master bath sink's pipes rise inside its pedestal
  (S-101, P-101, P-102). The 2" drain crosses the BD slab edge square,
  sleeved, and rises 3.4" off the wall, about 4-1/2" inside the slab edge's
  inside face. The supply risers, 8-1/2" off the wall, just clear that edge.
- Plumber to confirm the trap, tee, 2" drain and three 1/2" risers fit the
  pedestal's 4-1/2" channel.
- The sink's supply lines cross the 3" building drain under the slab: plumber
  to set the depths.
- Overhead shower pipe (P-101, P-103, A-401): 3" 304 stainless tube at
  7'-8" AFF (raised 8" with its head, owner, 2026-12-25), 4'-5-5/8" long, head midway; the head's
  underside is at 7'-4" (6'-8" before).
  It is not meant for hanging, but someone may, and it has to survive that (owner, 2026-12-25).
  EOR: design it and both ends for about 300 lb, more if they swing: solid blocking in the
  frame wall; at NE a 4" sleeve cast in the tie beam, 4-3/4" (centre) from the notch's inside
  corner and 3/4" clear of the notch N wall's EIFS. NE's last half block in course 12 is left
  out and the beam steps down to 7'-4" there (`BEAM_DROPS`); the beam's bars do not move and pass
  4-3/4" over the sleeve, 2" of concrete is under it (S-302, question 15 on S-001).
  First pass, EOR to replace it: 300 lb still at midspan bends the tube to 5.4 ksi, against 30 ksi yield; swinging is
  two to three times that. The ends decide, not the tube. 304 because coated steel would rust at the first scratch.
  No LED strip on it since CMU2-14 (owner, 2026-12-26): the wall light Wk is the shower's only light (E-102).
  Framer: the cold trunk crosses that stud bay at 7'-11", 1/2" over the tube, so the pipe's 2x10
  stays on the bath side of it. The barn door's track (A-104, `BARN`) is on the bedroom side,
  its centre 7'-2 1/8" AFF: the cold crosses the studs below its lags (6'-2") and
  rises only in the pipe's own bay. Its lags go into studs and the header only, never into a bay. Plumber: two lines in it (mixed, plus the cold for the outdoor
  rinse station; 1/2" foam, R-3, on the mixed line, the cold bare; P-103 detail 6), no joints inside, sloped out, indoor stops and a
  drain-down; backflow protection on the hand shower.
- Hose bibb/rinse station's shutoff (P-103, owner 2026-12-24; cold only since 2026-12-27, CMU2-22): 44" AFF
  behind an 8" x 8" access door in the bedroom face, in the 13" the open
  barn door leaves bare. Plumber: a stop-and-drain valve, tagged; lay the bay
  out with the grab-bar blocking behind it (the hand shower is now S of the
  shower valve, owner, 2026-12-24). Framer: keep
  that stud bay clear, and the next one S, which the overhead pipe now shares
  with the shower valve (stud layout assumed).
- Catch box under that shutoff (P-103, owner 2026-12-24): 3/4" drain, sloped
  out, to a flat outlet 1/4" proud of the shower tile, 28" AFF: just under the
  grab bar (its lower end is at 36") and the 30"-40" blocking, in line with
  the trench grate. Plumber / AHJ: accept the shower as the receptor (FBC-P
  ch. 8 neither names nor bars it) and check the sections against the 9th Ed.
  Framer: 1-1/4" hole if the full-height corner blocking runs past it.
  Waterproofer: collar in the wall membrane, sealant at the tile. Reasons:
  notes/plumbing.md.
- Refrigerator (owner, 2026-12-24): LG LRDCS2603S, 32-3/4" wide, 1" to the
  counter, 6-1/2" to the kitchen S wall, 2" behind (LG's minimum), 69-7/8" to the top hinge. It ships hinged on
  the right: have the door reversed to the left (S) hinge. LG's
  clearance is 4-1/4" with the handle (2" for the door edge alone), but for 90 deg
  only. At 6-1/2" (81) the door opens about 94 deg with 1/2" left at the handle; it
  would touch at about 95 (worked out from LG's sizes, LG gives no figure past 90).
  Its door and D4 cannot both be open.
- Rest of the kitchen W wall (owner, 2026-12-24), S to N, 1" between: DW under a
  30" x 28" counter; Advance Tabco FS-1-1818-24R sink (45" x 24", rim 37" AFF);
  IKEA ÖRMINGE 005.910.93 induction range (81: 23-5/8" x 23-5/8", 120/240 V, 9.8 kW,
  40 A minimum, wired in with a 6 ft whip at most, anti-tip bracket); Regency 24" x 24"
  table. To check in IKEA's installation instructions (not read): clearances to the
  table, sink and wall, the depth with the handle (2" assumed) and with the door open,
  and where the wiring box goes. The table's top (34") is lower than the range's (35-7/8"
  or more). The maker of
  the sink lists +/- 1/2" on its length: measure it before setting the range.
- HW4 (high window, W wall) dropped and W3-K moved 16" N, over the sink (81: the sink's
  centre is now 2-1/4" N of the window's, the nearest 8" block step)
  (owner, 2026-12-24). The range vent now goes straight out
  behind the range, in block (notes/mechanical.md).
- Hose bibb/rinse station (owner, 2026-12-27, CMU2-22): a standard hose bibb with a vacuum breaker, 4'-0" above the notch slab, 23-1/4" S
  of the pipe. HB-1 and HB-2: 4'-0" above grade. The space under the 30" counter stays open (CMU2-24). Reasons: notes/plumbing.md, last section.
- The sink is modelled from the maker's dimensioned photo; check the parts
  scaled off it (rim curve, bowl, hole positions) against the sink itself
  before rough-in. Its two optional wall-mount holes are at about 30-1/2" AFF
  (course 4): the one over the pedestal lands on a head joint there.
- Water service (P-101): source and size at the main house (1" drawn);
  confirm street pressure (PRV if > 80 psi). The S2 slab edge sleeve is drawn
  (S-101).
- P-102: plumber and City to accept the wet vent (FBC-P 912) and the two sinks'
  combination drain and vent (915), and the City the vent's end past the roof's W
  edge; EOR to approve its 3" sleeve in the W tie beam; sewer size / tank
  inlet depth with the septic designer. The shower trap is off the slab
  edge; check its depth against the 45-degree bearing plane of the edge, 22"
  below FF (S-101, FBC-P 307.5).
- Curbless shower (A-501): plumbing inspector / AHJ to accept the sloped PVC
  liner under the polished topping, the curbless 2" turn-up, and the sealed
  concrete as the "nonabsorbent" shower floor (R307.2).
- Condensate to the shower trap-primer tap: COJ plumbing acceptance (M-102,
  A-501).
- P-HALL-E stud bays (A-403): plumber / HVAC to confirm V3 beside the washer
  box (4-1/2" left for its 2-3/8" OD), the bare 4" S-1 duct in its 6-3/8"
  bay, and the LS-3 / Cat 6 bores passing V3.

**Mechanical**
- Manual J / S for the three mini-splits; check LS-3 (~48 ft) against the
  maker's maximum length (M-102).
- ERV: basis of design Panasonic FV-11ES1 (M-101); confirm or substitute,
  and balance at commissioning. The ducts are drawn round this unit's ports; another unit
  means a new layout. Tight spots in the closet for the HVAC contractor (notes/mechanical.md).
- Range vent: 6" sleeve in block behind the range, 1" N of its centre, 9'-8" AFF, 3' from
  W3-K (A-201, A-202). Hood, fan and duct size to be chosen.

**Electrical and data**
- Electric: drawn with the feeder disconnect at the primary residence (the
  ADU main breaker is the building disconnect). If COJ wants an outside
  disconnect on the ADU, shift the ODUs ~3 ft NW to clear its working space
  at the P-LV-BR / E entry. Coordinate the conduit sweep, line-set sleeve and
  slab edge.
- Office smoke alarm assumes an office head <= 34" wide: re-check with the
  chosen unit (E-103).
- Data conduits to the eaves (E-103, CMU2-31): EOR on the holes (S-001, question 19); electrician on ENT in the soffit and
  the ground for the surge protectors. All before the roof foam.
- Data conduit (E-103): JEA interconnection path for the future non-export
  solar link; surge protection or fiber between the buildings.
- Solar battery, if one is added (branch HPWH, not drawn): best option so far is outside on
  the south wall (S2), between the E corner and the ERV exhaust; not in the water heater
  alcove. Reserve the wall and a conduit to the panel before the slab pour; COJ to confirm
  the setback, EOR the anchorage (notes/electrical.md).
- Boxes in the block walls: the electrician confirms the wire paths (WIRE column on S-301, S-302), and the ones in
  front of a bar (tables on S-301 and S-302). Decide before the slab pour.
- The outdoor units' disconnects are drawn behind the units, out of reach: move them into
  the gaps between units. Their wall holes move with them (KO16, KO17, KO19).

**Sheets still to come**
- The G-002 product approval list and energy forms.

Closed 2026-12-24: panel leg balance (bedroom B is now circuit 27,
notes/electrical.md); the P-HALL-E crowding check (drawn on M-102).
