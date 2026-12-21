# CMU ADU: design notes, open decisions and answers

These notes go with the ANSI C set (`out/cmu_set_ansic.pdf`). Section numbers in
brackets refer to the FBC-Residential 9th Edition (2026) unless marked
otherwise. "EOR" means the engineer of record. The IFP 11.29.2026 reference
set (A0xx, S5xx and the rest) is boilerplate from other jobs. Where it
disagrees with this folder, this folder governs.

## Owner decisions and design intent

### Fire department access
Fire department access for the ADU is the same as for the primary residence:
the same driveway, address approach and hydrant. No separate fire lane is
proposed. The ADU will carry its own visible address marker (unit
designation per the COJ addressing office).

The only measurable check that applies is the 150 ft hose-lay rule, FFPC 9th
Ed. (NFPA 1) 18.2.3.2.2. Every part of the ADU's exterior wall should be
within 150 ft of the driveway along a walkable route. Confirm that on the
site plan. If it fails, the AHJ may ask for an extension or a turnaround.

### Water heater access
The water heater is reached through a removable panel in the wall between
the WH enclosure and the kitchen (P-WH). The panel is the plywood skin,
screwed (not glued) to the studs. Ordinary tools take it off. This is
acceptable under M1305.1 because the panel is not "permanent construction".

That section also asks for three things, and the current kitchen layout
blocks all three:

- the opening must be large enough to remove the heater (22" diameter
  drawn: a clear panel about 24" wide, floor to the heater's top);
- a level 30" x 30" working space in front of the controls;
- no other appliance or construction in the way.

**Resolved (2026-12-19, 2).** The last 36" of the W counter, in front of the
WH wall, is a freestanding stainless work table: 30" deep x 36" wide, with an
undershelf and a 4" backsplash (for example Regency Spec Line 600TSSB3036S).
The fixed counter stops at y 283.5. To service the heater, lift the table
out, then unscrew the panel. That leaves the full 32" wall and a 30" x 36"
clear floor in front of it. The table is movable furniture, not permanent
construction, so M1305.1 is met. The inspector may want to see that it is
not fastened down. HW4's motorized awning sits above the table.

Also route the T&P discharge and a drain pan (P2801.6) out of the bulb. A
heat-pump water heater needs a large air volume or ducting. A resistance
heater does not.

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
The R24 curves (A1, A4, A5, A7) are drawn as cast in place. A6 is now a
sharp cast-in-place corner (2026-12-20 (6)), formed with plain plywood. Two
ways to form the curves:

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

### Finished floor height
The finished floor (FF) is **at least 6" above the adjacent finished
grade** (revised from 5"–7"). Paved landings outside D1 and D2 sit about 4"
below FF and slope away at 1/4" per ft. IFP S100 note 7 (16"–24") does not
apply. Details are in the answer further down.

---

## Answers to the 2026-12-19 questions

### Innova roof panels: are the span and spline data enough?
No. Innova's site (innovapanel.com, plywood SIP page) lists the build-ups:

- 12 mm MgO interior face;
- EPS Type II core (1.35 pcf, about R-4.0 per inch);
- 1/2" CDX top, nominal 6-1/2" to 12-1/4".

It also cites Florida Product Approval FL 16979. It publishes **no roof span
or load tables and no spline capacities**. With the bearing walls added, the
longest clear span (panels running N-S) is **about 17'-7"**, from the
P-KIT-S / P-LV-BR bearing line to the N wall face over the kitchen and
living. Spans elsewhere are 14' to 17'. Wind uplift at 130+ mph Vult also
governs the panel-to-tie-beam connections.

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
5. **The aluminum notch beam** (planned, not yet drawn). About 10" deep,
   across the notch from the office S wall face due E to the master bath
   (BD) wall face. It carries the panel ends over the notch. Size it with
   Innova / the EOR. Detail its bearing on both CMU faces, and isolate the
   aluminum from concrete and steel (coating or gasket) against galvanic and
   alkali attack.

**Specified on S-201 (was A-103):** the Innova 10-1/4" panel (12 mm MgO + 9-1/4" EPS II
+ 1/2" CDX). That is about R-38 / U-0.028 with lumber splines, and it meets
the FBC-Energy 9th Ed. climate zone 2 ceiling requirement (R-38 / U-0.030).
The 10-1/4" passes energy on its own. Span adequacy is confirmed only by
option 1.

### Do the Innova MgO faces have a documented 15-minute thermal barrier?
Not that I could find. R316.4 requires foam plastic to be separated from the
interior by an approved 15-minute thermal barrier. That means 1/2" gypsum
board, or a material tested to NFPA 275. MgO board is noncombustible and
many MgO boards pass NFPA 275. Innova publishes no NFPA 275 report or
listing for this panel, and FL 16979's scope must be checked. Two ways out:

- get Innova's NFPA 275 test or an evaluation report (ICC-ES or similar)
  naming the MgO face as the thermal barrier;
- add 1/2" gypsum board (or a listed MgO or cement board) under the panels.

S-201 notes this.

### Range hood vent placement (resolved 2026-12-19, 2)
The first conflict was the vent at W s 258–264, course 10: 10" from the
operable W3-K. Then HW4, directly above the range, became an operable
(motorized) awning. FBC-R M1504.3 wants 3 ft from both.

Between W3-K (s ≤ 248, head 80") and HW4 (s ≥ 280, sill 104") there are only
32" of wall, so no vent height at s 258–264 can clear both. **As drawn now:**
the vent sits at **s 236–242, course 16 (120"–128" AFF)**:

- 38" from HW4's S jamb;
- 41" above W3-K's head.

The block tops out at 120" there, so the vent is a 6" sleeve cast in the tie
beam (EOR to approve the sleeve). The hood duct rises behind the range and
jogs 22" S to the sleeve, behind the 9'-0" cove ledge (E-102).

Alternatives if the sleeve is not wanted:

- a listed ductless hood plus ERV kitchen exhaust (M1503.1 exception);
- a roof jack (needs an Innova detail);
- making HW4 fixed again, then the vent can go at s 258–264, course 15.

### ERV exhaust location (done)
ERV-OUT moved to S2 s = 120, the first block-cell centre on S2 that clears
10'-0" from ERV-IN on E (M1504.3). The plan distance is 10'-2 3/16". It is
labelled on M-101.

### Direct-mounted windows with exterior foam and stucco: any issues?
Yes, but manageable. The set assumes flangeless impact units (Pella Impervia
or equal) set with the frame flush to the **exterior block face**. The
1-1/2" foam and 1/2" stucco then form a 2" deep reveal around each unit.
Points to detail:

- **Water at the reveal:** use a sloped sill (pan or mortar wash) with
  liquid-applied flashing over the block opening before setting. The foam /
  stucco sill return slopes out, and the stucco needs a drip at the sill.
- **Joint:** stucco casing bead 1/4" off the frame, backer rod and sealant.
  Never stucco tight to the frame.
- **Anchors:** through the frame into grouted cells or the CIP pours, per the
  product approval's masonry anchor schedule (embedment, edge distance,
  spacing). No anchor passes through the foam. The approval must cover a
  masonry substrate without bucks. FL26584 (Impervia 2.0 Impact Direct Set)
  and FL35284 (fixed / casement) are the documents to check.
- **Thermal bridge:** the block jamb bypasses the foam at every opening. It
  is small in climate zone 2. A thin foam return on the reveal is fine where
  the frame depth allows.
- **Tolerance:** the ROs must be true to about ±1/4". Field-measure before
  ordering.

### S500 detail 6 (wood bucks) vs direct-to-masonry: costs and merits

| | Wood bucks (S500-6 style) | Direct to masonry (as drawn) |
|---|---|---|
| Material / labor | PT bucks + Tapcons + a second sealant joint: roughly an extra $75–150 and 1–2 labor hours per opening | Anchors only. Masons must hold RO tolerance |
| Products | Flanged units allowed (cheaper, more choice) | Block-frame (flangeless) units with a masonry-substrate approval |
| Water | Two joints (block–buck, buck–frame), more paths | One frame-to-masonry joint |
| Durability | Wood in the wall (rot, termites) | No wood |
| Structure | Buck anchorage becomes part of the wind load path and needs engineering | Load path per the window's approval only |
| Tolerance | Bucks absorb rough openings | Rough openings must be accurate |

Fiberglass prehung doors: many impact door approvals list a 1x PT buck as
the required substrate. Check each door approval. If it requires a buck, use
a buck at the doors only. Overall, direct-to-masonry is usually cheaper and
more durable when the block work is accurate. That is the basis on A-601.

### High N wall: steel-stud, cement-board "pony wall" for HW1–HW3?
Pros:
- No lintels or block cutting around HW1–HW3, whose jambs land on lintels
  today.
- Lighter, faster, with easy wiring and insulation in the cavity.
- Standard window installation in a framed opening.

Cons:
- The N wall is the **high bearing wall** for the roof panels. The pony wall
  becomes a bearing and shear element at the highest wind exposure. It needs
  engineered studs (e.g. 600S162-54 or heavier), a continuous top track
  anchored for panel uplift, and hold-downs into a bond beam at its base.
- The tie beam would sit below the pony wall instead of at the roof, so the
  roof-to-masonry tie becomes indirect.
- Two substrates: the stucco needs a control joint at the CMU / framing line,
  where cracks are likely, and different lath and attachment.
- Steel studs bridge heat unless sheathed with continuous foam.
- The impact window approvals must cover the steel-framed substrate.
- Cost is roughly a wash. The extra engineering and connectors offset the
  saved block.

Net: feasible, but the EOR must redesign the N wall load path. Keeping the
block with the tie beam as the window head (as drawn) is structurally
simpler.

### Master bath toilet clearance
**Current (2026-12-20 review):** A6 is now a sharp corner, so the BD wall
beside the toilet is straight. The toilet sits at a normal 12" rough-in
from the S2 finish face, centred 18" from the bath / closet wall. From the
centreline to the BD finish face it is **15.0" at the tank back**, rising to
**18" at 9" forward**, so the 15" side clearance is met everywhere. A-101
now gives 3'-3 1/2" (W3-MB S jamb), and A-401 shows the barn door opening
ending 3'-7 5/16" from S2. The rest of this section is **superseded**: it
was computed with the old A6 curve and a 2-1/16" tank gap.

*Superseded:* with the toilet centred 18" from the master bath / closet wall's finish face
(`MB_TOILET_S` = 188 along S2), the tank back must sit **2-1/16" off the
flat S2 finish face** to keep 1" clear of the curved A6 / BD side.

The bath / closet wall is **parallel** to the toilet axis, perpendicular to
S2. Earlier A-502 (now A-401) text said it ran 30° off the axis; that was wrong and is
corrected.

**Clearance from the centreline to the curved wall**, measured from the S2
finish face:

| Forward of the tank back | From the S2 face | To the curved wall |
|---|---|---|
| 0 (tank back) | 2-1/16" | 11-9/16" |
| 1" | 3-1/16" | 13-1/8" |
| 2" | 4-1/16" | 14-3/8" |
| **3"** | 5-1/16" | **15-7/16"** |
| 5" | 7-1/16" | 17-1/16" |
| 9" | 11-1/16" | 19" |
| 15-3/8" (W3-MB jamb) | 17-7/16" | **21-5/8"** |
| 28" (bowl front) | 30-1/16" | 26-1/2" |

**The A-101 3'-3 5/8" dimension and the "15" from about 3" forward" claim
are both correct.** They measure different points.

- The 3'-3 5/8" runs from W3-MB's S jamb (the interior corner of the
  window, on BD) parallel to S2 to the bath / closet wall face. That jamb
  is 17-7/16" in front of the S2 face, about 15-3/8" in front of the tank
  back. There the centreline-to-wall distance is 39-5/8" − 18" = 21-5/8".
- The 15" figure is measured **3" forward of the back of the tank**, where
  the curve is 15-7/16" from the centreline.

Does that address the concerns?

- **Sides:** FBC-P 405.3.1 asks for 15" from the centreline to a side wall.
  The bowl and seat zone clear it from 3" forward of the tank back. Only the
  tank's back corner is closer (11-9/16"). Most inspectors measure at the
  bowl. Getting a full 15" at the tank back needs about a 4-1/2" gap. The
  other side is 18" (the bath / closet wall).
- **Front:** 48.6" to the lav (21" required).
- **Rough-in:** 12" + 2-1/16" means a 14" rough-in toilet, a 12" toilet on a
  2" furred ledge, or an offset flange.
- **Grab bars (2026-12-19, 2):** no 42" side bar. It is not wanted, and the
  barn door opening ends 3'-6 15/16" from S2. A **24" side bar** on the bath
  / closet wall, 12"–36" from S2, fits clear of the opening. A rear bar on
  S2 is optional. The half bath gets a 24" side bar too (A-401).

### Wind speed for 11910 Hood Landing Rd (32258)
The **120 mph** figure matches the FBC 2007 Duval County wind map
(floridabuilding.org), whose 120 mph line runs through Jacksonville. That map
used the older ASCE 7-05 *basic* wind speed. The current code (FBC 9th /
ASCE 7-22) uses the *ultimate* speed Vult, which is a higher number for the
same site. The IFP S100 lists 130–140 mph Vult. I could not get the exact
site value: the ASCE Hazard Tool and the UF / FBC WindSpeed lookup are
interactive. **The EOR should pull Vult (Risk Category II) for the address**
and state it with the exposure category on S100 / G-001.

- "120 mph impact rated" is not how windows are rated. Each opening needs a
  **design pressure (DP)** from the EOR's component-and-cladding pressures,
  plus large-missile impact if the site is in a wind-borne debris region.
  Check that the units' approvals cover that DP. Impact glazing is specified
  regardless (A-601).
- The wind-borne debris region (within 1 mile of the coastal mean high water
  line where Vult ≥ 130 mph, or anywhere Vult ≥ 140 mph) is the EOR's call
  for a St. Johns River site.

### Curbless shower: how far from the barn door is "safe"?
No code sets a distance. Water stays in through spray direction, floor slope
and, optionally, a glass panel. A common rule of thumb for an open shower is
5 ft or more from the spray to any opening or water-sensitive finish, with
the floor sloping to the drain the whole way.

As of 2026-12-19 (2), the shower edge (the start of the slope) meets the
bath / bedroom wall **flush with the barn door's N jamb**, and the door hangs
on the bedroom side. Do these (A-501):

- (a) put the showerhead or hand shower on the N frame wall (P-MB-N), aimed
  S, away from the door (P-101: the NE wall is block);
- (b) add a 34"–36" fixed glass panel on the shower edge;
- (c) slope the polished bath floor 1/8"/ft back to the shower, with a 1/4"
  beveled threshold at the barn door.

(b) and (c) together is the reliable combination.

### W1 counter of solid 8/4 mahogany with marine varnish
Workable, with care:

- **Movement:** a 24"+ wide slab of 8/4 mahogany moves about 1/8"–1/4" across
  the grain between Florida's wet and dry seasons. Fix it at one line (the
  window sill / wall line) with slotted fasteners elsewhere. Never trap it
  in the masonry RO.
- **Through-wall:** a single slab spanning inside to outside sees two climates.
  Cupping and checks start at the wall line. Two pieces, one inside and one
  outside, butted at the window frame with a sealant joint and the outer
  piece sloped about 1/4" per foot, are more durable and easier to replace.
- **Finish:** marine spar varnish (or an epoxy sealer with a UV-stable
  varnish) on all six faces, end grain flooded. The exterior part, even
  under partial cover facing north, needs a light sand and recoat every
  12–24 months. The interior part lasts many years.
- **Water:** cut a drip kerf under the exterior edge. Seal the sill
  interface with flashing under the counter and the window sill pan.
- **Species:** genuine (Honduran) mahogany is scarce and CITES-listed. Sapele
  or khaya are the usual substitutes, similar but with more interlocked
  grain.

### Mini-split condensate into the interior drain stacks?
Practical, with conditions. FBC-M 307.2 allows condensate into the sanitary
system only by an **indirect connection** (air gap or air break into a trapped
and vented receptor) or another method allowed by FBC-P 314. A direct, trapped
connection to a stack is a problem. In heating season (no condensate) the
trap dries out and lets sewer gas back to the head.

Good options here:

- the office head down the P-OFF-N wall to a **combination washer box with
  a condensate port**;
- the living / bedroom heads down the 2x6 P-LV-BR wall to the half bath lav
  tailpiece (where the AHJ allows it);
- either one through a waterless trap valve.

Keep 1/8" per foot fall all the way. Do not use a condensate pump unless the
fall cannot be had. Pumps are noisy, a problem in a quiet office.

**As drawn now (M-102):**

- Office head: to the washer box condensate port.
- Living and bedroom heads: to an air gap in an access box on the half bath
  face of the master bath N wall, then to the shower trap's primer tap
  (answer below).

### Hanging the ERV from the closet roof, access panel hinged at the rear
Feasible, with these cautions:

- **Support:** hang from the panel splines (lumber at the 4 ft joints) with
  rated threaded-rod hangers and vibration isolators. The 12 mm MgO face holds
  screws poorly: never hang from the MgO alone. A wall shelf bracket on S2
  (grouted cells) is the simpler alternative.
- **Height:** S2 is the low side. The panel underside over the closet is
  8'-0" to 9'-1", about 8'-3" at the ERV location (near ERV-OUT). A
  10"–12" unit plus hangers leaves about 7'-0" underneath. That clears a rod
  at 66"–72" but takes the space above a top shelf at 84". Keep that run's
  shelf low, or leave it out.
- **Access:** a bottom panel hinged at the rear edge (S2 side) drops toward
  the wall. The technician stands in the open closet front and sees the
  filters and core. Check the unit's own access side (filters often slide
  out of one end) and keep its required service clearance (typically 24"–30")
  in front of that side. Filter changes are every 3–6 months.
- **Other:** a receptacle within reach (E-101 circuit 24). Fit a condensate
  drain if the chosen unit needs one (HRVs do, most ERVs do not). Duct OA
  and EA with insulated, vapor-retarded flex or rigid duct (M-101).

### Floor height: 16"–24" (IFP) replaced by 6" min.
The 16"–24" came only from **IFP S100 general note 7**, which is not to be
relied on. The owner's target is **FF at least 6" above finished grade**
(first 5"–7", raised to 6"+ on 2026-12-19), with
paved surfaces outside the doors about 4" below FF, sloping away at 1/4"
per ft. That works if these are met:

- **Termites and foam (FBC-R R318.4).** All of Florida is a "very heavy"
  termite area, so the exterior EPS must stop at least 6" above exposed
  earth. With grade 6" or more below FF, the foam and its weep screed can
  stop at floor level everywhere. Below the foam, a cementitious finish
  (under 5/8") goes directly on the slab edge. Keep the termite inspection
  gap visible.
- **Stucco weep screed (R703.7.2.1):** 4" above earth, 2" above paving. Both
  are met at FF − 1" with grade at FF − 6" or lower and paving at FF − 4".
- **Drainage (R401.3):** soil falls 6" in the first 10 ft. Paving within
  10 ft slopes at least 2% away; 1/4" per ft is 2.1%.
- **Door landings.** D1 (the required egress door) swings in, so a landing
  up to 7-3/4" below the threshold is allowed (R311.3.1 exception). D2 is
  not the required egress door, so 7-3/4" is allowed (R311.3.2). A 4" drop
  passes at both. It also keeps wind-driven rain out, at the cost of one
  step at each door.
- **Flood zone.** Still check the FEMA FIRM panel. If the site is in a
  mapped flood zone, BFE + 1 ft governs over the 6" (R322).

### King bed: what said 13 3/4" each side?
A stale figure in `README.md`, from an earlier bed position. It was not
measured from the current plan. In the current furnished plan (X-1, was A-104), the
corridor on the west (door) side is **about 44"**, which meets a 36"
route. The east side is about 25". The 36" bedroom door does line up with a
36" route down one side of the bed. README corrected.

---

## Answers to the 2026-12-19 follow-up questions

### W2-LV as one fixed impact lite (6'-0" x 4'-8" RO): feasible?
Yes. A 71-1/2" x 55-1/2" unit is about 28 SF of glass. That is well within
what impact-rated fixed (direct-set) windows are approved for. Many Florida
product approvals for fixed impact units run to 6 ft x 8 ft or more. Large
fixed lites also tend to carry high design pressures, because no sash or
meeting rail weakens them.

- **The rating to check is the DP, not "120 mph".** The EOR's components-
  and-cladding pressure for a wall zone on a one-story house at 130–140 mph
  is likely around DP 40–50. Confirm that the chosen approval (Pella
  Impervia fixed, or equal) lists this size at that DP **and** a direct-to-
  masonry installation.
- **Weight and handling:** laminated impact IG at this size runs about
  250–300 lb with the frame. Set it with a glass lifter or three people.
- **Glass:** laminated outer lite (large-missile), low-e, tempered or heat-
  strengthened per the approval. Safety glazing applies anyway because the
  sill is under 18" above the floor and the lite is over 9 SF (R308.4.3);
  laminated glass qualifies.
- **Lead time and cost:** a single big fixed lite is usually cheaper than a
  mulled casement / fixed / casement unit. Replacement after damage means
  one large lite.

### W1 as fixed / slide / slide / fixed (OXXO), meeting in the middle with no bar?
Possible, with caveats:

- **"No central bar":** OXXO has no fixed centre mullion. The two sliding
  sashes meet and latch at an **interlock**. When closed, their two meeting
  stiles still read as one vertical member, about 2"–3" wide in impact
  frames. When open, the centre is fully clear.
- **Clear opening:** the two centre sashes slide behind the fixed ones, so
  about half the width opens. At 64" overall each panel is about 16" wide,
  giving about 28"–30" clear, minus frames.
- **Availability:** impact-rated OXXO is common in sliding glass *doors*. In
  impact *windows*, most lines offer XO / OX / XOX only. Check whether
  Impervia, or an equal (PGT, CGI, ES), has an OXXO window approval at 64" x
  40" at the needed DP. Small, narrow panels may be below a line's minimum
  size.
- **Alternatives:**
  - XOX (two end sashes slide toward the middle; the centre is fixed);
  - a single XO with a 32" opening;
  - an impact-rated folding window system that opens fully (check
    availability and approvals).

  For a pass-through counter, XO or XOX is the most available impact option.
- **Counter:** the sill track sits on the counter, which runs through. Keep
  the sill pan and weeps clear of the mahogany.

A-601 now lists W1 as OXXO, with this check noted.

### HW1–HW4 as motorized awnings
Done on A-601. Things this changes:

- **Operable now,** so they count as "openings" for exhaust terminations.
  That forced the range vent move above. The ERV terminations on E / S2 are
  far from them.
- **Power and controls:** a low-voltage operator per unit, a keypad by D1
  (E-102 "HW"), and a rain sensor that closes them. Circuit 24 (E-101).
- **Approvals:** the awning approval must cover impact and DP at 24" x 24",
  direct to masonry, with the operator fitted.
- **Ventilation:** high operable windows on the N wall plus the low E / W
  windows give useful stack ventilation in mild weather.

### Living / bedroom mini-split condensate into the shower trench
**Practical, and worthwhile here, done indirectly.** As drawn (M-102), the
condensate runs from both heads in P-LV-BR to its W end, then down P-HB-E to
an **air-gap fitting in an access box** on the half bath face of the master
bath N wall. From there a 1/2" line in a sleeve under the slab reaches the
**trap-primer tap** of the shower's 2" P-trap (A-501). The air gap makes it
an indirect connection (FBC-M 307.2), and the trap stays primed.

- **The real benefit:** a guest ADU may stand empty for weeks, and a trench
  drain trap that dries out lets sewer gas in. Cooling runs most of the year
  in Jacksonville, so the heads make condensate even with nobody showering.
- **Limits:**
  - heat pumps make no condensate in heating mode, so in winter the trap
    relies on use (or a primer valve);
  - the sleeve and tap must be set before the slab pour;
  - the air-gap box must stay accessible;
  - insulate the cold condensate line inside the walls so it does not sweat.
- **Not recommended:** discharging visibly onto the shower floor. It
  stains, grows slime at the outlet, and needs a membrane penetration at
  floor level.
- **Fallback:** the half bath lav tailpiece, about the same distance. Confirm
  with COJ plumbing review: trap-primer connections fed by condensate are
  accepted by some jurisdictions and not others.

### Smoke / CO alarms high on the interior frame walls instead of the ceiling?
**Mostly yes.** NFPA 72 allows wall mounting with the top of the alarm 4"
to 12" below the ceiling. The catch is the roof: a 2:12 ceiling is "sloped"
(more than 1 in 8), and on a sloped ceiling the alarm belongs **within 36"
of the high side**.

- **Bedroom:** the frame wall P-LV-BR is its high side. Wall-mounted at s
  95, between the two living-wall receptacles, 47" past the head's edge:
  **OK.**
- **Office:** the frame wall P-OFF-N is its high side. The 34" head is
  centred over the office door; the alarm is on the office face at the W
  end, its edge 36" from the head's edge (2026-12-20 (10)): **OK.**
- **Living:** its frame walls (P-LV-BR, P-HB-E) are on the **low** side, so
  a frame-wall mount does not meet the sloped-ceiling rule. **Put it on the
  N block wall,** high, near the NE corner, about 14 ft from the bedroom door
  (21 ft max). Use a box cast in the tie beam or cored, or surface raceway.
  Or use the ceiling within 36" of the N wall.
- **All locations:**
  - at least 36" from the mini-split heads and supply registers;
  - photoelectric alarms at least 6 ft from the range (R314.3.3);
  - hardwired, interconnected, battery backup (R314).

  E-101 shows all three on walls.
- **Why walls help:** no boxes cut into the SIP's MgO face, and no wiring
  chases in the panels.

### A-501: should the 3" strip N of the trench slope into the drain?
Yes. A flat strip between the wall and the grate holds a film of water
against the wall and the membrane lap. Pitch it 1/8" over its 3" (the
1/2"-per-ft maximum) down to the grate; A-501 section 2 now shows this.
Even better is a wall-flange trench set tight to the N wall: the strip
disappears and the liner turns up behind the flange. Worth pricing with the
drain choice.

### Three mini-split systems with the ODUs on the E wall
Done on M-102:

- **Units:** ODU-1 (bedroom) starts 6" NW of the W2-BR NW jamb, then ODU-2
  (living) and ODU-3 (office), each 32" long with 12" between them. ODU-3
  sits under W2-LV, which is fixed.
- **Height:** unit tops are about 25" above grade, below the open casement
  sashes (about 30") and the W2-LV sill.
- **Line sets:** in exterior line-hide behind the units to a riser by the
  P-LV-BR junction, then through a sleeve at 8'-4" AFF into the bedroom cove
  box (the LED ledge, E-102).
  - LS-1 is about 22 ft and LS-2 about 26 ft.
  - **LS-3 to the office is about 47 ft** (to the office head centred over
    the office door, M-102). That is near the limit of many 9k units (50–65 ft).
    Check the chosen model. An ODU on the S or OE wall would cut it to
    about 15 ft if that becomes an issue.
- **Power:** three 240 V circuits, a disconnect at each unit, and one
  service GFCI between ODU-2 and ODU-1.

### Kitchen: six counter-level GFCI receptacles on three 20 A circuits
Done on E-101. The receptacles are:

- W counter, S of the sink;
- over the SS table;
- both ends of the W1 counter;
- two on the laundry-wall cabinet.

Circuits K-A, K-B and K-C (2 / 4 / 6) carry two receptacles each, and
neighbours are on different circuits. The panel is 30 spaces (28 used
after the office / bedroom split, 27 and 29 spare), 125 A assumed.

### Lighting
Done on E-102 (revised 2026-12-19):

- **Every LED strip 1'-0" below the ceiling,** following the 2:12 roof:
  kitchen W wall (9'-1" to 11'-5" AFF), living E wall (11'-10" to 10'-2"),
  and the bedroom face of P-LV-BR (9'-5" to 10'-1"). Aluminum channel on a
  7" cove ledge (block walls) or the line-set cove box (bedroom).
  *(Superseded 2026-12-20: strip a also runs the kitchen face of P-KIT-S, strip
  b the living face of P-LV-BR, and the line-set cove box is on the living
  side. See the 2026-12-20 answers.)*
  - The kitchen strip has one gap, 2" each side of the range-hood sleeve
    (the strip would cross the duct at about 10'-3"). It runs on over HW4,
    2-1/2" to 6-1/2" above its head, the ledge anchored to the tie beam.
  - The bedroom strip stops short of the bedroom mini-split head.
- **No ceiling fixtures:** nothing cuts the SIP's MgO face. Every fixture is
  on an interior frame wall: Lc over the laundry-wall cabinet (replaced by
  strip a on 2026-12-20; the kitchen table pendant is dropped), Lf office, Lh laundry, Vi half bath vanity, Lj
  master bath (bath wall), Wk wet-rated over the shower trench on the
  shower's N frame wall, Ll closet (over the mullion).
- **Exceptions:** the code-required lights at D1 and D2 (Xd, Xg) are on
  the CMU outside, on mounting blocks through the foam / stucco. The master
  bath lav sits on the CMU pier; any mirror light there is plug-in or an
  owner option (a box cored in the block).

## Answers to the 2026-12-19 questions (round 3)

### Office smoke alarm closer to the door?
**Superseded (2026-12-20 (10)):** the office head is back over the door,
drawn 34" wide, and the alarm is on the office face of P-OFF-N at its W
end, 36" from the head. See "Office smoke alarm off the frame wall: the code
reason". The history below is kept for the record.

There was one reason not to: the office mini-split head sat **directly over
the door** (P-OFF-N s 37–83). NFPA 72 keeps smoke alarms at least 36" from
forced-air supply and return openings, measured to the nearest edge, and a
ductless head is both. Moving the alarm toward the door moved it toward the
head; even the old spot was only about 17" from the head's edge.

Fixed on E-101 / M-102: the office head moved to the **E end** of P-OFF-N
(s 67–113, 6" off the half bath wall), and the alarm now sits **just W of
the door**, 36"+ from the head's edge. The W end stays clear for the T-1
transfer grille (M-101). LS-3 got shorter (about 48 ft).

### Master bath: minimum step down at a level lip under the barn door
**Settled (owner, 2026-12-20): 3/8", with a 1:2 bevel (3/4" run).** It is
drawn as A-501 detail 5. The bath floor is 3/8" below the bedroom at the
bath face of the door opening; the floor inside the opening stays at the
bedroom level, under the barn door. The bath floor is level along the door
line and falls 1/8"/ft to the shower edge, and A-501's shower depths are
measured from that bath FF. A 3/8" beveled change is within ADA 303.3. The
reasoning below is kept for the record.

Incidental spray reaches the doorway as droplets and a thin film, roughly
1/16"–1/8" deep before it runs. A lip only has to be taller than that film.

- **1/4" is the reasonable minimum.** It holds back incidental spray and
  drips, and it is the most ADA allows as a plain vertical edge (ADA 303.2).
- **1/2" with a 1:2 bevel is the better choice:** twice the margin, and
  still within ADA 303.3 (beveled, up to 1/2"). Anything taller is a step
  (trip hazard; a ramp if accessibility is ever wanted).
- **The lip is level along the door line; the bath floor still falls** 1/8"
  per ft toward the shower, so water that gets past the shower edge runs
  away from the lip, not along it.
- A lip does not contain a flood from a blocked drain. The trench, its trap
  primer and the slope do that job.
- In polished concrete, form the lip in the pour (screed rail at the door
  line) and protect the edge: a stainless or aluminum transition profile
  set in the pour resists chipping better than a polished arris.

### A-501: slope the slab bottom instead of the stair step?
**Yes, done on A-501 section 2.** The stair step under the recess edge was
worse than it looked: the slab's re-entrant top corner (the recess step)
sat right over the bottom's outside corner, leaving a **2" neck** of
concrete there, the place a crack starts. The section now holds the recess
depth for 2-3/16" past the edge line, then rises at 45 deg to the normal 4"
bottom. That keeps 4" minimum around the corner, is easy to shape in the
fill (a sloped cut, not a vertical one that sloughs), and the vapor
retarder lies over it without a sharp fold to tear.

### The sloped liner under polished concrete: pros, cons, regulation
**What it is:** the slab recess is pre-sloped, a PVC liner goes on it, and
a 2"+ concrete topping is placed and polished over the liner. Water that
soaks through the topping runs on the liner to the drain's weep holes.

**Pros**

- One continuous polished-concrete floor, the look the owner wants, with
  no tile or grout.
- Real waterproofing below the finish, which the polished slab alone does
  not give.
- No curb; the liner and slope do the containment.

**Cons**

- **The topping is an unbonded overlay.** It needs 2" minimum (2-1/2"–3"
  is safer), fiber or mesh, and careful curing; it can curl and crack.
- **It will not match the main slab.** A thin topping polishes to a
  different aggregate exposure and color. Plan it as a deliberate contrast,
  or test panels first.
- **Slip resistance.** A high polish is slick when wet. Hone the shower
  floor (do not polish it to a gloss) and use a slip-resistant sealer;
  target a wet DCOF of 0.42+ (ANSI A326.3).
- **Concrete is porous even when sealed.** Water sits on the liner; weep
  holes must stay open (pea gravel or a weep protector at the drain). Reseal
  every year or two.
- **Repair is destructive:** a liner leak means breaking out the topping.

**Regulation**

- FBC-P 417.5.2 requires a lined floor under a built-in-place shower (only
  prefabricated receptors are exempt), with listed liner materials (PVC,
  CPE or a listed liquid membrane), sloped 1/4" per ft to the weep holes,
  and turned up 2" above the finished threshold. A curbless shower has no
  threshold: the turn-up at the edge is an **alternate method the plumbing
  inspector has to accept** (FBC 104.11).
- The liner gets its own inspection and a 24 h flood test before the
  topping goes on. Schedule it.
- FBC-R R307.2 wants nonabsorbent shower floors. Sealed polished concrete
  is arguably that, but it is the inspector's call. Have the sealer's data
  sheet ready.
- The trench drain must be designed for a liner (a clamping ring or a
  bonding flange with weep holes); a plain topping drain is not acceptable.
- **Alternative:** a bonded liquid membrane (ANSI A118.10) on the pre-slope
  under a bonded topping. It is thinner and fixes the overlay, but the
  topping must then be bonded and the membrane listed for it. Ask the drain
  and membrane makers for a system.

### Elevation window types (A-201 to A-205, then A-200 to A-204)
Fixed. The elevations now draw each window as A-601 does: twin casement
W2-BR with both sashes hinged outboard, fixed single-lite W2-LV, W1 as
fixed / slide / slide / fixed with arrows, awning marks on HW1–HW4 and W3-K,
casements at W3-OW and W3-MB. The legend explains the marks.

### Half bath door
Moved 5-3/4" west: the east end of its rough opening (opening + 3/4") now
lines up with the front of the 28" elongated toilet. The laundry-wall
cabinet is shortened to 64" so the door casing clears it.

### P-101: water supply and hot-water recirculation
New sheet. The 3/4" hot trunk runs under the slab from the water heater
past the kitchen sink (DW off its hot stop), the washer box and half bath
lav (back to back in one stud bay), the shower valve (and the optional
exterior shower), and ends at the master bath lav. A 1/2" dedicated return
runs back to a pump and check valve at the water heater (loop about 85 ft).
Demand activation (buttons at the kitchen sink and master bath lav) meets
FBC-EC R403.5.1.1 and uses the least energy. All runs are under the slab in
continuous lengths; risers come up in frame walls or under casework. The
shower valve moved to the shower's N frame wall (P-MB-N), aimed S, away
from the barn door, because the NE wall is block.

### Sheet set ordering and missing sheets
*(Applied 2026-12-20: the renumbering below is done, and C-101, S-101 and
S-201 exist. See the 2026-12-20 answers.)*

**Ordering.** The set follows the US National CAD Standard order: G, then
(missing) C and S, then A, P, M, E. Within A, the NCS series are A-1 plans,
A-2 elevations, A-3 sections, A-4 enlarged plans / interior elevations,
A-5 details, A-6 schedules. Notes:

- A-502 (grab-bar blocking, bath wall elevations) is an A-4 sheet; A-501
  (shower) fits A-5. Renumber A-502 to A-401.
- A-200 (all four elevations) duplicates A-201–A-204; fine as a key sheet,
  but A-200 is not a usual number. Use A-201 for it and shift, or drop it.
- The footing content on A-102 and the roof panel specification on A-103
  are structural. They belong on S sheets sealed by the EOR.
- The supplements A-104 (furnished plan) and A-105 (stake distances) sit
  out of sequence. Move them to an unnumbered reference section (X-1, X-2)
  or leave them out of the permit set; stake distances belong with the site
  plan or survey.

**Sheets a COJ residential permit / bid package normally also has:**

- **Site plan** (C-101 or A-001), from the survey: property lines,
  setbacks, the main house and distance between buildings, utilities (water,
  sewer or septic, electric feeder route), driveway and fire access,
  impervious area, flood zone and FIRM panel, grading and drainage arrows.
- **General notes / design criteria** (G-002): the wind design data FBC
  requires on the drawings (Vult, risk category, exposure, enclosure,
  components-and-cladding pressures), termite protection (R318), and the
  **product approval list** (Florida Product Approval numbers for windows,
  doors, roof panels, roofing, stucco and foam).
- **Structural** (S-001 notes, S-101 foundation plan, S-201 roof framing /
  panel layout with the aluminum notch beam, S-501 details: footings,
  bearing wall, lintels, tie beam, vertical reinforcing, uplift
  connections), sealed.
- **Building / wall section** (A-301): slab, footing, CMU, foam, stucco,
  tie beam, panel connection and overhang in one cut. Plan reviewers expect
  at least one.
- **Plumbing DWV riser / isometric**: done as P-102 (plan + stack diagram).
- **Electrical riser and load calculation** (on E-101 or E-001).
- **Energy compliance** (FBC-EC Form R405 or prescriptive R402) and Manual
  J / S / D: submittals rather than sheets.
- An interior door and room finish schedule (the bid package needs it more
  than the permit).

**A suggested order:** G-001 cover, G-002 notes / criteria / approvals,
C-101 site plan, S-001 to S-501, A-101 floor plan, A-102 masonry courses,
A-103 roof plan, A-201 to A-205 elevations, A-301 wall section, A-401
enlarged baths, A-501 details, A-601 schedules, P-101 / P-201, M-101 /
M-102, E-101 / E-102, then the reference sheets.

## Answers to the 2026-12-19 questions (round 4)

### Water service location
The cold supply now enters underground at the closet / master bath wall
(P-MB-N, bath / bedroom leg) where it meets S2 (P-101):

- It runs under the S2 footing in a sleeve and rises in that wall's last
  stud bay, which faces the closet.
- The main shutoff (and a PRV if street pressure is over 80 psi) sits behind
  a screwed plywood access panel on the closet side.
- The master bath toilet and the S2 hose bibb tee off right at the riser.
  The cold main then runs under the master bath to join the trunk corridor
  and ends at the water heater's cold inlet. Its stop and expansion tank
  stay at the heater.

### Supply and recirculation piping inside the frame walls?
It works for part of the route. A **hybrid** is the practical answer.

**Code limits on boring studs (FBC-R R602.6):**
- Bearing walls (P-KIT-S, P-LV-BR, 2x6): holes up to 40% of the stud depth,
  2-3/16". Up to 60% (3-5/16") in doubled studs, no more than two
  successive doubled studs.
- Non-bearing 2x6 walls (P-MB-N, P-HB-E, P-HALL-E, P-OFF-N): up to 60%,
  3-5/16".
- The 2x4 closet wall (P-CLO): 2-1/8" maximum, so it is not a good pipe
  wall.
- Every hole stays 5/8" from the stud face. A steel shield plate is needed
  where pipe is closer than 1-1/4" to the face (FBC-R P2603.2.1).
- Top plates cut more than 50% need a 16 ga strap (R602.6.1).

**What fits:** insulated 3/4" PEX (R-3 required on the hot and the return)
is about 1-7/8" OD. That is one pipe per hole even in a bearing stud, so
hot, return and cold take three holes per stud at staggered heights. That
is allowed; keep the holes in a line so the pipes pull straight.

**For it:**
- No joints under the slab, and there's less pipe to sleeve under the
  bearing-wall footings.
- The plywood wall skins are screwed, so any run can be reached without
  demolition. That is a real advantage over drywall.
- The runs are shorter, and the walls are conditioned space, so no freeze
  concern.

**Against it:**
- **Door openings break every wall.** P-KIT-S (bearing) has two doors
  (laundry, half bath). Pipes cannot pass through a bearing header, so each
  door means either an over-header crossing or a short loop under the slab.
  - Over the header: possible only if the EOR sizes a shallow header with
    room below the top plates. It makes high points that trap air in the
    recirc loop, so a purge or air vent is needed.
  - Under the slab: a continuous PEX U in a sleeve, the simpler and quieter
    choice.
- **Many fixtures sit on CMU walls:** the kitchen sink, DW, ice maker and
  water heater (W / N block), the master bath lav (BD pier) and the master
  bath toilet (S2). They still need floor stubs or runs exposed inside the
  casework.
- **The half bath's S wall is block (the notch).** The only frame path from
  the laundry to the master bath is P-KIT-S to P-HB-E, across the bearing
  half bath door header.
- Water hammer and flow noise carry more through wood studs than through a
  slab. Use isolating clamps.
- A leak in a wall stays hidden longer. Put expansion fittings (PEX-A) only
  at the fixtures, never in a closed bay.

**Recommended:**
- Keep the long trunk WH - kitchen - laundry under the slab (P-101 as
  drawn).
- Run in the walls where frame walls connect without a door:
  - service riser up the closet / bath leg;
  - shower valve feed along leg 1;
  - half bath toilet in P-HB-E;
  - washer box and half bath lav in P-HALL-E.
- Where a frame-wall run meets a door, drop under the slab in a sleeve
  rather than crossing a bearing header.

### Refrigerant line sets inside the frame walls?
Through a few studs, yes. As the main route, no.

**Size of each system's bundle:**
- Two insulated copper lines, roughly 1/4" + 3/8" (9k) or 1/4" + 1/2"
  (12k), each about 1-1/4" to 1-5/8" OD.
- Plus a 5/8" to 3/4" condensate line and a 14/4 control cable.

In a bearing 2x6 stud that takes two or three holes per system. Three
systems need six to nine holes per stud, in walls that already carry
power, low-voltage and (if chosen) water.

**Problems:**
- Soft copper with factory insulation has to be fed straight through a line
  of holes. That's practical over a few studs and very hard over 15–20 ft
  without kinking or tearing the insulation.
- No flare joints in a closed wall: braze, or use a continuous line set.
- The condensate needs a steady 1/8"–1/4" per ft of fall through every stud.
- P-LV-BR, the obvious wall, is now the electric service and panel wall too.
- **LS-3** (office, about 47 ft) would cross both bearing door headers in
  P-KIT-S. That's not practical in the wall.

**Recommended:** keep what M-102 shows:
- exterior line-hide to the sleeve at 8'-4" AFF;
- the cove box along P-LV-BR (it doubles as the LED ledge; moved to the
  living side on 2026-12-20, with LS-3 continuing in the kitchen cove on
  P-KIT-S and down P-HALL-E);
- soffits or chases for the horizontal runs;
- short vertical drops inside a wall only at each head.

If LS-3 stays awkward, moving ODU-3 to the OE or S wall cuts it to about
15 ft and keeps it out of the interior walls. Under-slab line sets in a
sleeve are possible but not recommended: water in the sleeve soaks the
insulation, and a leak can't be reached.

### E-102 master bath switches
`$j $k` moved to the S side of the barn door opening on the bath face. The
N side is the shower's end of the wall. `Lj` moved 1 ft further S to stay
clear of it.

### Electric service at the bedroom / living wall and the E wall (E-101)
Shown on E-101: underground trench to the P-LV-BR / E junction, conduit
under the footing, then under the slab beside (not inside) the P-LV-BR
thickened footing to directly below the panel, sweeping up into the
panel's stud bay.

- **Why under the slab rather than through the wall:**
  - Conductors under at least 2" of concrete below the building count as
    outside the building (NEC 230.6). The panel can then be about 8 ft
    from the entry without arguing "nearest the point of entrance".
  - Six bearing studs are not bored for a 1-1/4"–1-1/2" conduit or a large
    SER cable.
- **Outdoor emergency disconnect:** NEC 2023 calls for one outdoors at a
  one-family dwelling (230.85 for a service, 225.41 for a feeder). Confirm
  with COJ how they apply it to a feeder-supplied ADU. If one is needed:
  - The obvious spot, the E wall at the junction, is behind ODU-1, which
    would sit in the disconnect's 30" x 36" working space (NEC 110.26).
  - **Options:** move ODU-2 and ODU-3 NW about 18" to open a 30" bay at
    the junction for the disconnect and the service GFCI; or put the
    disconnect at the main house end, if COJ accepts that.
  - Inside, the panel then becomes a subpanel: neutral and ground separate.
- **A crowded corner:** the line-set riser and sleeve (E s 160), the ODU-1
  disconnect and the condensate drop are all within about 2 ft of the
  junction. Lay out the conduit sweep, the line-set sleeve and the footing
  sleeve together on the S sheets.

### "Real" CMU sizes: corners, openings, wall thickness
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
- `cmu_report.md` lists every run's head joints and every opening's actual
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

**2. Masonry openings** (cmu_report.md, "MO actual"):
- Nominal + 3/8": W3-OW, W3-K, W2-BR, W2-LV, W3-MB, HW2, HW4.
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
- The 24" footing stays centred under the wall: 8-3/16" each side (S-101).
## Answers to the 2026-12-20 questions

### Sheet renumbering (applied)
The set is now 20 numbered sheets plus two reference sheets:

| Was | Now |
|---|---|
| A-102 footing | **S-101** foundation plan (footing, bearing-wall footing) |
| A-103 roof panel spec | **S-201** roof framing (panel spec, bearing lines, spans, notch beam) |
| A-102 | A-102 masonry plan, course 2, without the footing |
| A-200 / A-201..A-204 | **A-201** key elevations / A-202..A-205 |
| A-502 | **A-401** enlarged baths (grab-bar blocking) |
| A-104 / A-105 | **X-1** furnished plan / **X-2** stake tape distances ("Reference", outside n OF N) |
| (new) | **C-101** site plan |

Order: G-001, C-101, S-101, S-201, A-101, A-102, A-103, A-201..A-205,
A-401, A-501, A-601, P-101, M-101, M-102, E-101, E-102, then X-1, X-2. The S
sheets are first passes for the EOR to complete and seal.

### C-101 site plan
Drawn on the boundary survey (`site/site_survey.pdf`, the base the RA-26-01
plan used): the whole parcel at 1" = 40' and the ADU at 1" = 10'.
- **S2's stucco face is parallel to the 216.73' (south) line, 11.5' from
  it.** The building then slides along that line until its nearest stucco
  point is **25.5' from the 275.08' (west) line**, the same offsets as the
  RA plan.
- The nearest point is then **about 19.1' from the residence corner** (the
  RA plan showed 18.6' for the earlier outline).
- Overall stucco extents and the water (W) and electric (E) entry points
  are marked, along with the ODUs on the E wall.
- **Still needed for the permit:** a current survey with the ADU staked, the
  flood zone and FIRM panel, the drainfield and septic setbacks (FDOH; the RA
  plan's "new drainfield" location isn't carried over), and the impervious
  area.

### P-101: supply lines in the frame walls
*(Superseded later on 2026-12-20: the lines now ride the LED cove boxes
where a cove runs. See "2026-12-20 questions (2)".)*

Drawn as asked. Hot, return and cold run side by side in the 2x6 cripple
space above the door headers:
- WH, then P-WH;
- down the kitchen W furring (P-KIT-W);
- E along P-KIT-S, over the laundry and half bath doors;
- down P-HB-E;
- W along P-MB-N leg 1, past the shower valve.

The cold also runs from the service riser at S2 up the bath / closet leg,
over the barn door, to the same corner. Each fixture gets a one-bay drop.
Only the master bath lav (on the CMU pier) and the exterior shower are fed
under the slab, by one continuous leg. That leg is shaded grey on the sheet.

What it takes:
- Bored holes per FBC-R R602.6: 40% of a bearing stud (P-KIT-S is bearing,
  2.2" in a 2x6) and 60% in non-bearing walls. Stagger the holes and keep
  them 5/8" from the edges. Steel plates wherever a pipe is within 1-1/4" of
  a face.
- PEX-A pulls through a line of holes easily, unlike copper line sets.

**Could the lines run high in the LED cove box and drop where needed?**
Partly, and it's a good idea where a cove exists:
- **Where it works:** along the kitchen face of P-KIT-S (strip a) and the
  living face of P-LV-BR (strip b). Those two runs cover the kitchen, the
  laundry / half bath (one drop down P-HALL-E) and the corner where P-HB-E
  heads to the bath. No studs are bored along the run, and everything stays
  reachable.
- **Where it doesn't:** the kitchen W wall's cove is on the block. The sink
  drop has to come down the P-KIT-W furring, which it already does. The
  bath leg (P-HB-E and P-MB-N) has no cove, so those runs stay in the walls
  as drawn.
- **Single hot drop with a recirculating loop:** fine. The loop stays high,
  and each fixture gets one hot drop of about 7–8 ft. A drop that length in
  1/2" PEX holds about 0.08 gal, so the wait for hot water is a second or
  two.
- **Cautions:**
  - Air collects at the high points. Put an air vent or purge tee at the
    top of the loop so the recirculation pump doesn't air-lock.
  - Insulate the cold line too. Florida summer humidity condenses on it
    above an LED driver.
  - Keep water and the LED / driver in separate compartments of the box, and
    keep fittings out of the box.
  - The cove box gets about 2" deeper where it carries both the line sets
    and the pipes (P-KIT-S E part and P-LV-BR).

### E-101: service disconnect
- **Drawn for now:** the feeder's disconnect is at the primary residence,
  at its service equipment, which includes the outdoor emergency disconnect
  NEC 230.85 requires for a dwelling service. The ADU panel's main breaker
  is the building disconnect, inside, at the point of entry (NEC 225.31 /
  225.32).
- **Option:** if COJ wants an outside disconnect on the ADU (for example a
  separate service, or a local amendment), it goes at the U/G entry where
  P-LV-BR meets the E wall. That spot is behind ODU-1. Shifting ODU-1..3
  about 3 ft NW clears the 30" wide x 36" deep working space (110.26).

### Typical ODU height (6,000–12,000 BTU single-zone)
- **9k and 12k units:** most single-zone outdoor units at this size are
  about **21–22" tall, 31–33" wide and 11–12" deep**. The Mitsubishi
  MUZ-GS12NA is about 21-5/8" x 31-1/2" x 11-1/4", about 79 lb. Fujitsu and
  Daikin 9k / 12k units are similar.
- **6k units:** single-zone 6k outdoor units are uncommon. Mitsubishi's 6k
  wall head is multi-zone only, and its smallest single-zone ODU is the 9k
  in the same ~21-5/8" cabinet. Plan on the 9k cabinet even for the office.
- On a 3–4" pad, or a 12" stand, the top is about 25–34" above grade. M-102
  assumes ~25" (below the casement sashes and the W2-LV sill). Check the
  chosen model's submittal.

### E-102 strips
- Lc is gone. **Strip a** now continues along the whole kitchen face of
  P-KIT-S, 1'-0" below the ceiling (18'-5 15/16"), on the same 3-way switch
  as the kitchen W strip.
- **Strip b** now continues along the whole living face of P-LV-BR, also
  1'-0" below the ceiling (12'-8 7/8"), to the corner where it meets strip
  a. It stays on b's switch.
- The strips cross over the door heads. The living-side cove box carries
  the line sets.

### M-102 line sets
- All three line sets enter through the sleeve just N of the P-LV-BR / E
  junction (riser at E s = 134"). They rise in the corner into the
  **living-side** cove box with strip b.
- **LS-1** passes through P-LV-BR at the back-to-back heads to the bedroom
  head. **LS-2** drops to the living head.
- **LS-3** continues W in the kitchen cove on P-KIT-S (strip a) to the
  laundry / half bath wall P-HALL-E. It runs down that 4' wall, in its 2x6
  bays or a small chase on the laundry face, then through P-OFF-N to the
  office head, centred over the office door (2026-12-20 (10)).
- Nothing crosses a ceiling. Lengths are about 23 / 23 / 47 ft.

## Answers to the 2026-12-20 questions (2)

### A-501: slope the shower floor along the bath / bedroom wall instead of plan north?
*Superseded 2026-12-20: I misread the question; see "A-501: one plane falling along the bath / bedroom wall" below. The trench stays at the N wall.*

**Recommendation (withdrawn): no, keep the fall toward the trench at the N wall.**
- **The door end would be the low end.** A trench along the bath / bedroom
  wall would run from the N wall down to the barn door's N jamb. The floor's
  low line, where water collects and travels, would end at the door
  opening.
- **Today the jamb is the high point.** The curbless edge meets the wall at
  the jamb at FF, and water there runs north, away from the door.
- **The curbless edge would sit beside the trench.** The diagonal edge runs
  from the jamb back toward the west wall. With the fall toward the wall,
  that edge would no longer be on the uphill side. Its east end would sit
  right beside the trench, so the shortest, steepest run would be at the
  door.
- **The spray already falls on the trench.** The showerhead and hand shower
  are on the N frame wall, aimed south over the trench.
- **The cost of the current layout is a warped floor.** The fall is about
  0.30"/ft at the west wall and 0.43"/ft at the jamb (both within 1/4" to
  1/2"/ft). That's normal with a linear drain and an angled edge: screed
  from the trench to the edge line.

A trench along the bath / bedroom wall only makes sense if the entry or door
is at the wall's far (north) end.

### P-101: lines in the LED cove boxes where possible
Redrawn. The trunk now runs:
1. WH, then P-WH.
2. Down the kitchen W furring P-KIT-W, in the wall, past the range-hood
   sleeve. The cove has its gap there.
3. Out into the **kitchen W cove** south of the sleeve.
4. Around the corner into the **P-KIT-S kitchen cove**, over the laundry and
   half bath doors.
5. Through P-KIT-S and down P-HB-E (frame wall).
6. West in P-MB-N leg 1 past the shower valve.
7. Under the slab only for the master bath lav and the exterior shower.

The cold comes the same way from the service riser: up the bath / closet
leg, over the barn door, then P-HB-E. The drops go to:
- the sink, DW and ice maker, down the P-KIT-W furring;
- the washer and half bath lav, through P-KIT-S into P-HALL-E.

The cove pieces have a gold halo on P-101.

Notes for the cove:
- The kitchen W wall's "cove" is a 7" ledge. It needs a fascia, or a box
  like P-KIT-S, to hide the pipes.
- Keep the water in its own compartment, with no fittings inside the box.
- Insulate the cold line.
- Fit an air vent at the loop's high point.
- The P-KIT-S cove also carries LS-3 east of P-HALL-E, so the box there is
  about 2" deeper.
- The living cove (P-LV-BR) carries no water because no fixture is on it.

### M-101: supply to the living area along the bedroom E wall
The closet-wall bedroom register is gone. A **5" supply branch** leaves a
wye at the ERV. It crosses the closet inboard of the unit, passes through
P-CLO, and runs north along the bedroom E wall in a soffit over the W2-BR
head (bottom 7'-6" min.). Along the way:
- **S-2** feeds the bedroom at its **north end**, about 20" south of
  P-LV-BR.
- The duct then turns along P-LV-BR and passes through it about 16" from
  the E wall. **S-3** feeds the living area there, below the line-set cove
  box.

Balancing dampers:
- **D-1** on the office main;
- **D-2** at the S-2 tap;
- **D-3** on the living run.

Start at about 13 / 13 / 14 cfm (office / bedroom / living) of the 40 cfm
continuous, and set them at commissioning. Where the branch crosses the OA
duct at the closet corner, both sit in the closet soffit, one above the
other.

### Wall moves
- **Laundry / half bath wall (P-HALL-E):** moved 5/8" east. Its laundry /
  office face is now flush with the office E wall's skim-coat face (x
  128-1/8"). The laundry was then 10'-0 1/4", the same as the office; it is
  9'-11 7/8" since the office east wall moved 3/8" west.
- **Half bath / bedroom wall (P-HB-E):** moved 1-5/8" east (centre x
  227-7/8"), so the **half bath is 7'-6" finish to finish**. The half bath
  door still ends at the front of the elongated toilet, so it moved 1-5/8"
  east too.

---

## A-501: one plane falling along the bath / bedroom wall (2026-12-20)
**Superseded** by the 15° shower edge (2026-12-20 (6), "Shower edge rotated
15°"). Kept for the comparison.
- **Edge line.** The edge runs square to the bath / bedroom wall from the
  barn door's N jamb, across to the block finish face. Square off the jamb,
  that line lands on the SW (BD) wall about 3" past the A7 curve, not on the
  notch (NE) wall, so the shower area now takes in the curved corner. The
  lav's front NW corner overhangs the edge by about 1". It's wall-hung, so
  that's no conflict.
- **Floor.** One flat plane, falling 5/16"/ft parallel to the bath / bedroom
  wall. That's 1/16" above the 1/4" code minimum, for finishing tolerance.
  The edge line is the FF 0 contour.
- **Trench.** It stays 3" off the N wall. The plane crosses it at an angle:
  the run from the edge is about 41" at the E end and about 62-1/2" at the
  W end. So the grate falls west, from 1-1/16" below FF at the E end to
  1-5/8" at the W end. The outlet moves to the W (low) end; the 3" strip N
  of the trench still falls 1/8" to the grate.
- **Section 2** now cuts through the outlet parallel to the wall, so it
  shows the true fall. The plan shows contours at -1/2" and -1".

### Compared with the previous layout (angled edge, fall due north)
| | Previous: warped floor, fall N | Now: one plane, fall along the wall |
|---|---|---|
| Forming / finishing | warped: pitch varies 0.30-0.43"/ft; harder to screed and polish | flat plane, one pitch; screed rails square to the wall; easiest to polish |
| At the barn door | edge met the wall at the jamb; the steepest fall (0.43"/ft) was right at the door | the whole door opening is outside the shower; the floor falls away from the jamb along the wall |
| Edge line | angled, close to the wall at the jamb | straight and square to the wall: a simpler sawcut / sealant joint |
| Shower area | smaller (south edge about 4'-7" from the N wall face) | larger: takes in the curved SW corner, to about 6'-1" from the N wall face at the SW corner; more recess and topping |
| Trench | level grate, outlet mid-length | grate falls 9/16" over its 43" (the body is set sloped); outlet at the W end; the W end is lowest |
| Depth | grate 1-1/4" below FF | grate 1-1/16" to 1-5/8" below FF: about 3/8" deeper at the W end (deeper recess there) |
| Water along the walls | ran N along both walls | water on the W side meets the NE wall and runs N along it to the trench's W end: membrane lap and corner detailing matter more there |
| Lav | clear of the shower | front corner about 1" over the edge (wall-hung: OK); splash from the lav lands on shower floor, harmless |

## Office east wall 3/8" west (2026-12-20)
**Applied (owner: yes).**
- **What moved:** the office east wall (OE) exterior face moved from x 11'-4"
  to 11'-3 5/8" (`OE_X` in design.py). OE itself is unchanged at 7'-4".
- **Runs:** NT 5'-4" -> 5'-4 3/8"; S 11'-4" -> 11'-3 5/8". Every head joint
  in both, in both courses, is now exactly 3/8". S had been spreading +3/8"
  (about 3/64" per joint, open) and NT -3/8" (1/4"-9/32" joints).
- **Model:** a corner-to-corner run within one joint of the 8" module keeps
  its nominal block count; its far corner face takes the difference
  (`_layout_piece` / `_bodies` in cmu_model.py). No run has a head-joint
  spread any more.
- **Stakes:** only K20 (notch NW inside corner) and K21 (office SE corner)
  move, 3/8" west. Every other corner and the E / S2 closure are unchanged.
- **Rooms:**
  - The office E-W and laundry E-W go from 10'-0 1/4" to 9'-11 7/8".
  - The laundry / half bath wall (P-HALL-E) follows the office face, so it
    stays flush. The half bath keeps 7'-6", so the half bath / bedroom wall
    (P-HB-E) and the half bath door also move 3/8" west.
- **Areas:** interior 812.8 -> 812.6 SF (812.8 SF again since the sharp A6
  corner); exterior block face 901.8 -> 901.5 SF. The footprint shrinks by about 0.2 SF, still inside RA-26-01.

## 2026-12-20 (6): data line, notch screen wall, wall moves, sharp A6 corner, shower edge, kitchen

### Data service (D): hardwired link to the primary residence
**Applied** on C-101 (D marker and legend), E-101 (conduit, enclosure DE,
jacks J1-J3), P-101 (the stub beside the water entry) and S-101 (sleeve note).
- **Route.** An underground conduit runs from the residence and enters
  under the S2 footing **12" east of the water riser**, on the closet side
  of the bath / bedroom wall. That wall is square to S2, so the conduit runs
  straight under the slab, 12" off the wall's centreline, for about 14 ft.
  At the bedroom notch it turns west and stubs up into the data enclosure
  DE, in the first stud bay of the half bath / bedroom wall (P-HB-E). It
  stays east of the wall, so it is clear of the shower recess and the
  master bath drains.
- **Conduit.** 1-1/2" Sch 40 PVC (1-1/4" is the minimum), 18" cover, long
  sweeps (24"+ radius), at most 360 degrees of bends between DE and the
  residence end. A 1-1/2" conduit holds the first Cat 6 cable, the future
  solar link and two more cables of similar size at a fill that still
  pulls easily. Keep it in its own conduit, away from the power feeder
  (NEC 800.133), about 12" from the electric trench, and 12" from the water
  line as drawn.
- **Pull tape.** A footage-marked pull tape (mule tape) stays in the conduit
  at all times, tied off at both ends. Every new cable is pulled in with a
  fresh tape behind it, so a tape is always left in. A steel fish tape is
  not left in conduits: it rusts and is costly. A tape does the same job.
- **Now.**
  - One outdoor / wet-location-rated Cat 6 cable (underground conduit is a
    wet location, NEC 300.5(B)) from the residence to jack **J1** in DE.
  - A second Cat 6 from **J2** in DE to **J3**, the office jack on the
    office face of P-HALL-E under the ERV supply S-1. It runs up P-HB-E,
    across the half bath soffit with the ERV supply, and down P-HALL-E,
    about 10 ft plus the drops.
  - The switch / WiFi router sits on a shelf on or beside DE and patches J1
    and J2.
  - DE is a 14" plastic structured-media enclosure. Plastic lets WiFi
    through; a metal can blocks it. It has a receptacle on circuit 25
    inside.
  - Keep the shelf under 8" deep: the bedroom door parks in the notch when
    it is open. Fit a door stop.
  - "Cat 6e" is a marketing name, not a TIA category: specify Cat 6, or
    Cat 6A for 10 Gb.
- **Lightning and ground potential.** A copper data cable between two
  buildings can carry surges. Put an Ethernet surge protector, bonded to
  each building's grounding electrode system, at each end. Alternatively,
  pull a fiber pair with media converters, which avoids the issue.
- **Future solar link.** The ADU is fed as a feeder from the residence
  (E-101), so ADU-roof PV already serves the residence's loads before
  anything reaches JEA. Preventing back-feed is an export-limiting /
  non-export control: a current sensor at the residence's service sends a
  signal to the ADU inverter(s), a listed Power Control System (NEC 705.13).
  The data conduit carries that signal cable or network link.
  - JEA's interconnection rules still apply to any grid-parallel inverter,
    including non-export systems. Confirm the application path with JEA
    before buying equipment.
  - Power conductors never share this conduit.
- **Spare.** Room for two more cables of the same size.

### X-3: south elevation of the notch, future screen wall (reference)
**Applied** (new sheet X-3, `gen_notch.py`).
- **Beam** (`titleblock.notch_beam`, also on S-201):
  - Aluminum, about 10" deep (EOR to size), 4" in from the S block face.
  - 8'-7 5/16" from the office SE block corner to the BD block face; it
    bears in the walls.
  - Top = the roof bearing plane, 8'-0 1/2" AFF; underside 7'-2 1/2" AFF,
    which is 7'-6 1/2" above the notch landing (4" below FF).
  - The 12" roof eave hides the top 3" of the beam in elevation.
- **Clear width** between the stucco faces at the beam line: 8'-2 1/8".
- **Screen door:** 36" x 6'-8". The W fixed screen panel is **2'-0"** (W
  stucco face, the visible beam end, to the door); the E fixed panel is
  **3'-2 1/8"** (owner, 2026-12-20 (7); first drawn centred, 2'-7 1/16" each
  side).
- **Scales:** elevation 1:18, key plan 1:36, a 10' scale bar for each.
- **Above the door:** the head-to-beam transom is 10 1/2".
- **Frame:** posts scribed to the angled BD face, a 2'-0" kick rail and kick
  panel, and screen transom.
- **Permit:** this is a potential future addition, outside the permit scope.
  If built, it is its own permit (FBC-B 2002.4 screen enclosures; wind loads
  per ASCE 7 at the site Vult).

### Interior wall moves (A-101 and every plan)
**Applied.** Walls moved without rotating:
- **Closet / bedroom wall (P-CLO):** moved 3/8" toward the living room, so
  the closet is 2'-4" deep.
- **Bedroom / living wall (P-LV-BR):** moved 3/8" toward the living room, so
  the bedroom stays 11'-8" deep. The living room is 28'-8 3/4" x 17'-3 5/8".
- **Bedroom / master bath wall (the bath / bedroom leg of P-MB-N):** moved
  3/8" into the bath, so the bedroom is **13'-0"** wide. The barn door,
  closet front and closet doors follow.
- **Master bath toilet:** set back to a normal **12" rough-in** from the
  finished flat S2 face, with the tank about 1" off the wall
  (`MB_TOILET_GAP`).

### A6: sharp cast-in-place corner instead of the R24 arc
**Applied.**
- **Block:** S2 and BD each run one more 8" module into the corner: S2 is
  16'-8" and BD is 7'-4".
- **Corner:** a poured, sharp corner with legs 0'-8 3/8" each side joins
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
  - The W3-MB window and the corner stake (K13, now on the S2 face 8" past
    the old tangent) are updated.

### A-501: shower edge rotated 15 degrees, with the fall square to it
**Applied** to A-501 and every plan that shows the shower (X-1 and the
P / M / E plans).
- **Rotation:** the edge pivots on its point at the barn door's N jamb (the
  bath face of the bath / bedroom wall). It turns clockwise by half of the
  turn that would make it plan E-W: from square to the wall (30 degrees off
  E-W) to **15 degrees off E-W**.
- **Where it lands:** the W end now meets the **flat NE wall**, 5/8" above
  the start of the A7 curve. Before, it met BD about 3" past the curve.
- **Fall:** one plane, 5/16"/ft, **square to the new edge**, heading 15
  degrees W of plan N (before, parallel to the wall).
- **Trench:** it stays put; its grate now falls W from **1"** below FF at
  the E end to **1-5/16"** at the W end, 5/16" over 43" (before, 9/16"). The
  outlet stays at the W end.
- **Shower depth** from the N wall face at the W side is 4'-10" (before
  6'-1"). Along the bath / bedroom wall it is unchanged, because the pivot
  is at the jamb.

| | Previous: edge square to the wall, fall along it | Now: edge 15 degrees off E-W, fall square to it |
|---|---|---|
| Where the W end lands | on BD past the A7 curve: the sloped floor and the membrane turn-up wrapped the curved corner | on the flat NE wall: a straight wall-to-edge junction; the curved corner stays flat, dry floor at FF 0 |
| Sloped area / recess | larger (to 6'-1" at the W side) | smaller (to 4'-10"): less recess, topping and membrane; more flat floor by the toilet and lav |
| Depth | grate 1-1/16" to 1-5/8" | grate 1" to 1-5/16": about 5/16" shallower at the W end, an easier 4" minimum slab under the recess |
| Trench body | set sloped 9/16" over 43" | 5/16" over 43": closer to level, easier on drains that limit body slope |
| Lav | front corner about 1" over the edge | clear of the shower; splash toward the lav lands on flat floor (no drainage there), so aim the head N-S |
| At the jamb | square corner (90 degrees): simple sawcut and edge strip | 75-degree acute corner on the shower side: fit the metal edge strip; an unprotected acute corner chips more easily |
| Layout | screed rails parallel to the wall | screed rails at 15 degrees to the walls: one more layout line |
| Fall at the door wall | parallel to the wall | about 15 degrees into the wall: water near the wall runs along it to the trench. The wall N of the jamb is solid, and the door opening stays upslope, outside the shower |
| Membrane | turn-up around the curve | turn-up ends at the NE / A7 tangent: detail the termination at the tangent |

On balance the new orientation is simpler to build and shallower. The cost
is a smaller wet area and the acute corner at the jamb.

### P-101: HB-1 and the kitchen drop
**Applied.**
- **HB-1** is at W s 27'-8", the middle of the first full 8" module whose
  inside face is entirely north of the WH wall's WH-room face. It is fed
  inside the WH room.
- **Kitchen:** one H and one C drop just S of W3-K (s 17'-0"). Flex
  connectors run along the wall to the sink, the DW (H) and the ice maker
  (C). The three separate drops are gone.

### Kitchen sink: Advance Tabco FS-1-1818-24R
**Applied** (`sink1` in gen_furnish / design.py):
- **Unit:** 45" x 24", one 18 x 18 x 14 bowl at the S (left) end, 24" right
  drainboard, 8-1/2" backsplash, 8" faucet centres, 1-1/2" basket drain, on
  its own legs (43" to the top of the splash).
- **Layout** (W wall s): DW 15'-4 1/2" to 17'-4 1/2", sink 17'-4 1/2" to
  21'-1 1/2" (under W3-K), range 21'-1 1/2" to 23'-7 1/2". The range moved
  7 1/2" N, so the hood duct jogs 2'-6" S to the existing range-vent
  sleeve.
- **Rim height:** the maker doesn't state the bowl rim height. Check it
  against the counter and the window sill.

### M-102: why the office head moved, and back over the door
- **Why it moved:** the head had moved off the office door centre (to s
  7'-6") in the earlier round only to make room for the smoke alarm by the
  door. There was no other reason.
- **Now:** it is **back over the office door centre**, and the office smoke
  alarm went high on the W block wall instead: within 36" of the ceiling's
  high side, at least 36" from the head.
- **Why over doors:** heads are centred over doors on purpose. Filters and
  service are reached from a clear floor, never over furniture, and the
  door wall rarely gets tall furniture.

### Half bath door
Hinged on the W (sink) side, still swinging into the kitchen. The wider
swing it needed is dropped, so only D1 keeps one.

### M-101 / E-102: bedroom E-wall cove
A larger cove, 10" deep x 9" tall with its top 1' below the ceiling, runs
along the bedroom E wall between the living and closet walls. It carries
the 5" insulated ERV supply (S-2 in its front face) and a continuation of
strip **e**, switched with e. See the E-102 cove details.

## Permit set without the X sheets (2026-12-20)

The X sheets (X-1 furnished plan, X-2 stake tape distances, X-3 notch screen
wall) stay at the end of the set PDF for now; a truncated PDF without them
will be made for submission / bid. No permit sheet refers to them.

- **Why the layout moved to S-101:** no permit sheet gave the wall angles,
  so the non-square walls (E, S2, BD) were not fixed by the A-101 / S-101
  dimensions alone. X-2's tape table was the only place the outline closed
  in numbers.
- **S-101 building layout table:** exterior block-face points by their
  K-numbers (as in `out/cmu_points.csv`), E / N on plan axes from K22, the
  office SW block corner. Corners carry interior angles, arcs their centre
  and radius (R 2'-0" at the block face). Tangent points that sit square
  off an arc centre along a plan axis are left out (K1, K3, K6, K8, K9,
  K18), as are the CIP leg joints K13 / K15 (the plan notes the 8 3/8"
  legs). K12-K14 is the S2 face, set parallel to the south property line.
  Red K marks on the plan locate each listed point.
- **C-101:** BASE now asks for a current boundary survey showing the
  proposed ADU, as the permit requires. PLACEMENT says a Florida-licensed
  surveyor stakes the block-face corners from the S-101 table after permit,
  checks the diagonals, and a form-board survey confirms setbacks before the
  footing pour.
- **X-2** is a field aid: still stucco-face stakes ST1-ST9, with a note that
  the permit layout is the S-101 table. This settles review item 5's
  reference face for the permit set (block face); ST vs K naming remains
  only between X-2 and the permit sheets.

## Electrical round (2026-12-20, 9)

- **G-001:** the sheet index lists the 21 numbered sheets only.
- **E-103 (new): alarms + data,** moved off E-101. E-101 is now power only
  (title "ELECTRICAL: POWER").
- **Half bath cove (strip m):** on the half bath face of P-KIT-S, top 1'-0"
  below the ceiling, from the half bath / laundry wall to the half bath /
  bedroom wall (7'-4"). Switch $m beside $i (Vi and $i unchanged). The
  J2-J3 data cable runs up P-HB-E from DE, W along this cove, then down the
  half bath / laundry wall to J3.
- **Laundry:** Lh centred over the kitchen door (laundry face of P-KIT-S)
  and a second Lh centred over the office door (laundry face of P-OFF-N),
  both on $h.
- **Office:** Lf removed. $f switches half of receptacle 30 (N wall) and a
  new $n beside it switches half of 28 (S wall). NEC 210.70(A)(1) Exception
  No. 1 allows a switched receptacle in place of the lighting outlet in a
  habitable room (not kitchens or baths), so the office still complies.
- **Bedroom:** $p and $q join $e on P-HB-E: $p switches half of 18 (closet
  front), $q half of 25 (living wall). The other circuit-25 receptacle moved
  from the bath / bedroom wall to the bedroom face of P-HB-E (s 30, under
  the switches, N of the data jacks).
- **Split receptacle symbol:** half filled; tag = circuit / switch (30/f).

### Why office circuit B is 30, not 27
No code reason; it was numbered when the office was split. In a split-phase
panel each row of two spaces alternates bus legs (1-2 leg A, 3-4 leg B, ...):
28 is on leg B (row 14), 30 on leg A (row 15), so the office's two circuits
are on opposite legs. 27 would share row 14 with 28 (same leg). The bedroom
pair is not split that way: 18 (row 9) and 25 (row 13) are both leg A;
renumbering bedroom B to 27 (leg B) would match the office. Leg balancing is
the electrician's call; this is a first-pass schedule.

### Office smoke alarm off the frame wall: the code reason
NFPA 72 (adopted through FBC-R R314.3) 29.11.3.4(4): a smoke alarm is not to
be within an approximately 36" horizontal path of a supply register of a
forced-air heating or cooling system, nor in its direct airflow. Both the
office mini-split head (centred over the office door, mid P-OFF-N) and the
ERV supply S-1 (office NE corner, on the half bath / laundry wall) count.
On P-OFF-N there is no point 36" from the head that is also 36" from S-1:
the E end is within inches of S-1, and the W end is within 36" of the head
(with the 46" head drawn; with a ~31" head only the last ~9" at the W block
corner would clear). The W block wall at s 88 is 36"+ from both and still
within 36" of the ceiling's high side, so the alarm stays there; the E-101
"frame walls" wording that contradicted the drawing is corrected on E-103.

**Superseded (2026-12-20, 10):** the office head is now drawn 34" wide
(typical 9k heads are 31"-33"; owner), centred on the office door. That
leaves room at P-OFF-N's W end: the office alarm is now on the office face
of the laundry wall, centred 4-5/8" from the W block face (its W edge about
1-5/8" off the skim coat), its E edge exactly 36" from the head's W edge.
(Receptacle 28 briefly moved to s 18 to stay clear of the alarm; it is back
at s 10, since alarms and receptacles are now on different sheets.) If the
chosen office head is wider than 34", re-check this spot.

### Typical head widths (wall-mounted, single zone)
| Size | Example | Width |
|---|---|---|
| 9k | Mitsubishi MSZ-GS09NA | 31-7/16" |
| 9k | Fujitsu ASU9RLF1 | 33-1/16" |
| 12k | Mitsubishi MSZ-GS12NA | 31-7/16" (same cabinet as the 9k) |
| 12k | Fujitsu ASU12RLF1 | about 33" (same cabinet as the 9k) |
| 18k | Mitsubishi MSZ-GS18NA | 36-5/16" |
| 18k | Fujitsu ASU18RLF / RLXFW | 39-1/4" |

The living and bedroom heads are still drawn 46".

## 2026-12-20 (11): outlets, switches, closet strip, living supply

- **Receptacle 25 (bedroom):** on the bedroom face of P-HB-E, 6" N of the
  wall's S end. That is inside the data enclosure DE's stud bay
  (s 1-5/8 to 15-7/8): mount DE above the receptacle box, or put the box in
  DE's bottom, as the electrician prefers.
- **Receptacle 30/f (office):** on the laundry wall at the same offset W of
  the office E wall finish as the other 30 on the S wall (22-1/8").
  Receptacle 28 is back at s 10 (alarms are now on E-103, receptacles on
  E-101).
- **$g** (exterior light Xg at D2-OE) joins the office gang: $f $n $g on
  P-OFF-N by the laundry door.
- **Closet strip l (replaces Ll):** a down-firing LED strip across the
  closet face of P-CLO, under a 6" x 3/4" ledge flush with the ceiling, the
  strip 4" off the wall, on $l. NEC 410.16(C)(2): an enclosed (diffused)
  channel at least 6" from the storage space; the storage space stops at
  the highest rod or shelf (or 6 ft), well below the ceiling. E-102 has a
  CLOSET LEDGE detail and an LED STRIPS row.
- **S-3 living supply (M-101):** the 5" branch no longer turns W along the
  bedroom face of P-LV-BR. It runs straight on N along the E wall, through
  P-LV-BR at the E wall, in a living E-wall cove (same 10" x 9" section as
  the bedroom's, strip b on its front edge), to S-3 in the cove face at the
  living room's NE corner (12" from the A5 tangent, above W2-LV). D-3 is 8"
  N of the S-2 tap. The cove bottom stays above 9'-6" AFF, clear of
  W2-LV's 6'-8" head.
  - The pass through P-LV-BR is a framed opening in the bearing wall:
    header per the EOR.
  - The line sets rise into the P-LV-BR cove box at the same corner: run
    them inboard of the duct (field coordination).

## Review findings addressed (2026-12-20 (12))
- **Sheets:**
  - A-102 says every head joint is 3/8" (S and NT included).
  - A-101: the legend says finish face to finish face. Opening labels give
    the actual masonry opening, as A-601 does, and D2 is named D2-OE.
  - Elevations: the low tie-beam point is the sharp S2 / BD (CIP) corner,
    not the A6 curve.
  - A-501 option (c): a beveled step down at the barn door. Settled since
    at 3/8" (see the step-down section).
  - E-101: receptacle 25 on the half bath wall sits below DE and powers the
    router.
  - S-201 revision text shortened; X-1 kitchen depth is computed (13'-11
    5/8"); X-3 and C-101 name their own generator.
  - G-001: the 9th Edition date is 2026-12-31 per the FBC, but some
    jurisdictions announce 2027-01-01. Confirm with COJ.
  - Notes: a paragraph of 4 lines or fewer is never split across the notes
    column and the overflow box (S-101 SLEEVES).
- **P-HB-E stud bays (E-103):** a new elevation of the 34" half bath /
  bedroom wall from the bedroom (rearranged in (14), below). Everything
  fit its two bays:
  - bay 1: DE (14-1/4" in the 14-1/2" bay, 24"-45-1/2" AFF), receptacle 25
    below it, the data conduit into the DE bottom, the condensate drop behind
    DE (3-5/8" + 1.05" in 5-1/2") to an air gap box low on the half bath
    face;
  - bay 2: J1 J2 at 16" AFF, the $e $p $q 3-gang at 48", and the half bath
    toilet cold drop behind the 3-gang (3-1/2" + 5/8").
  - H, R and C cross high through 1" bored holes, well under the 60% limit
    for a non-bearing 2x6. A test checks the fit.
- **VERSION:** a build from uncommitted edits shows `+` after the commit id;
  the set is rebuilt after each commit so the issued PDF names its commit.
- **NOTES / README:** the toilet clearance, the earlier shower plane, the
  alarm and office head answers, LS-3 (about 47 ft), curved forming (no A6)
  and the old room / strip values are updated or marked superseded.

## 2026-12-20 (14): P-HB-E rearranged, wall depth
**Applied** on the E-103 elevation and plan:
- The J1 J2 plate and receptacle 25 are at **5'-0" AFF** (centres).
- The data enclosure DE moved to the **N stud bay** (bay 2, 15" wide),
  5'-4" to 7'-1 1/2" AFF, above the plate. The conduit rises at the N side
  of that bay (`DATA_STUB_S`), 0.7" clear of the $e $p $q gang, into the DE
  bottom. Receptacle 25 (bay 1) feeds the duplex in DE through the middle
  stud.
- "Panel underside" now runs along the 2:12 line; the 14-1/2" and 2'-10"
  labels sit left of their dimension lines.
- The hot and recirc lines are drawn insulated: R-3 is required on
  recirculating hot water piping (FBC-Energy R403.5.3), which makes them
  about 1-7/8" and 1-5/8" OD. That applies along the whole P-101 loop, not
  just here.

### Is a 2x6 deep enough here, or 2x8 (7-1/4")?
**2x6 is enough as drawn.**
- Deepest stacks: DE 3-5/8" + the 5/8" toilet cold drop behind it =
  4-1/4" of 5-1/2"; the 3-gang 3-1/2" + the drop = 4-1/8".
- Bores through the middle stud: H 2", R 1-3/4", C 1", condensate 1-1/4".
  All are under the 3.3" limit (60% of 5-1/2", non-bearing stud, FBC-R
  R602.6) and leave 1-3/4" or more to each face, so no nail plates are
  needed at the bores. Keep them about 1-1/2" apart vertically (drawn at
  102", 98-1/2", 95" and 92").
- The half bath toilet's vent: none in this wall. It is wet vented by the
  shower arm (V2 in P-MB-N, P-102).
- 2x8 would add 1-3/4" to the wall (8-1/4" finished). The half bath is held
  at 7'-6", so the bedroom would lose it, and the door jambs need
  extensions. Nothing in the wall needs it. It would only be worth it if a
  3" stack had to share a bay with DE, or for an enclosure deeper than 4".

## 2026-12-20 (15): data option 1, router on a shelf
**Applied** (owner: option 1). The recessed data enclosure DE is gone; it
was never sized for a router (most are 6-8" deep, and a metal can blocks
WiFi).
- **Router / switch** sits on a wall shelf in the bedroom notch, patched
  into J1 (residence) and J2 (office), powered from receptacle 25.
- **J1 J2 plate:** 5'-0" AFF, box on the S side of the middle stud of the
  half bath / bedroom wall.
- **Receptacle 25:** 5'-0" AFF, box on the N side of the S end stud. Made a
  **4-gang** (four duplexes) in (16): about 7-1/2" wide x 3-1/2" deep, s
  1-1/2" to 9" from the S end, still clear of the J1 J2 plate. The
  condensate drop passes behind it (3-1/2" box + 1.05" pipe in 5-1/2"). One
  20 A circuit (25) feeds all eight outlets, enough for a router, switch,
  modem and chargers; E-101 tags it "25 4G".
- **Pull box PB:** 12" x 12" x 4", screw cover, recessed in the N stud bay,
  centred 16" AFF. 12" is 8 x the 1-1/2" conduit (the straight-pull rule),
  so future cables, such as the solar link, pull without a tight bend. The
  conduit rises into its bottom; the J1 cable leaves through the middle stud
  to the plate. The toilet cold drop passes behind it (4" + 5/8").
- **J2-J3 cable** now starts at the J2 jack and rises in the S bay to the
  half bath cove.
- **Shelf:** top 4'-6" AFF, half way between the plate bottoms (4-1/2"
  plates on the 5'-0" boxes: 57-3/4") and the 3-gang plate top (50-1/4").
  About 16-1/2" long x 10" deep, on brackets screwed into the S end stud and
  the middle stud. Shown dashed on the E-103 plan and in the elevation.
- That leaves about 3-3/4" between the shelf and the plate bottoms: room
  for a flat router and its patch cords; a router with upright antennas
  stands in front of the plate.

## 2026-12-20 (17): office receptacles 4-gang
**Applied.** All four office receptacles (28 and 30, one of each on the
laundry wall and on the S block wall) are 4-gang, four duplexes each; E-101
tags them "4G".
- On the split ones (30/f, 28/n) the top half of each duplex is on the
  switch, so half the outlets still follow $f / $n.
- The two on the S wall are 4-gang masonry boxes, set as the block is laid.
  A 4-gang box (about 7-1/2" wide) spans a web, so the mason cuts the face
  shell and web there and grouts around the box.
- Load: 16 duplexes on the two office circuits is fine for desk use.

## Drain, waste and vent (P-102, 2026-12-20 (21))

A first-pass DWV plan for the plumber and plan reviewer. Sizes and DFU are
from FBC-P 709.1 / 710.1 (private fixtures); final layout is the plumber's.

- **One 3" building drain**, about 40 ft from the master bath toilet
  to the S wall, at 1/4"/ft (10.1" fall; invert about 10" below FF at the
  upstream end, about 20" at the S wall). 1/8"/ft is allowed for 3" (704.1)
  if the septic tank inlet needs the sewer shallower.
  - Route: from V1 NW beside BD (MB toilet, MB lav), N under the shower
    (clear of the NE footing by 8"), W under the half bath and laundry
    17" S of the P-KIT-S thickened footing, S under the office 8" clear of
    the W footing, out under the S wall 2'-0" E of the SW corner: the C-101
    cleanout and building sewer, unchanged.
  - The kitchen branch (2") runs S along the same line from the sink.
- **Vents: three 2" VTRs, all in frame walls, nothing in the CMU.**
  - V1, P-MB-N (bath/bedroom wall), one stud bay N of the service riser:
    the MB toilet. It is 4.3' from W3-MB (operable casement), so FBC-P 903.5
    needs it 3' above that window's head: it terminates 12" above the roof
    (6" would leave it about 7" short).
  - V2, P-MB-N at the shower: the shower trap arm (about 8"). The half bath
    toilet joins the shower arm downstream of V2: a horizontal wet vent
    serving two bathroom groups (912). This is how the half bath toilet is
    vented; nothing goes in the crowded half bath / bedroom wall (P-HB-E).
  - V3, P-HALL-E: washer standpipe and half bath lav, back to back on one
    common vent (908).
- **AAVs (ASSE 1051, FBC-P 918)** where no frame wall works:
  - Kitchen sink: a roof vent above the kitchen W wall would be within 10'
    of HW4 (operable awning) and not 3' above it. AAV-K sits in a louvred
    wall box in the P-KIT-W furring under the sink, 4" above the trap arm.
    The DW drains through an air gap fitting (802.1.6) to the sink tailpiece.
  - Master bath lav on the CMU pier: AAV-MB on the trap arm under the lav.
    If a visible AAV is unwanted, a small vanity or trap cover hides it.
  - Both need to stay accessible; at least one VTR exists (918).
- **Cleanouts (708)**: CO-1 two-way to grade outside the S wall (the
  drain / sewer junction, also on C-101); CO-2 flush floor cleanout in the
  laundry on a wye in the main, clear of the dryer; CO-3 flush floor cleanout
  in the master bath on dry floor in front of the lav (none in the sloped
  shower floor). No two are more than 40 ft apart along the drain.
- **Indirect waste**: WH pan and T&P 3/4" through the W wall to daylight,
  6-24" above grade (504.6, 504.7); mini-split condensate as on M-102
  (office head to the washer box port; living and bedroom heads to the
  air-gap box, then the shower trap primer).
- **Checks before the pour**: 10 ft head or 5 psi air test (312), sleeves
  through the S wall footing (S-101), termite treatment at penetrations, and
  pipe kept out of the footings' bearing planes (307.5). The shower trap sits
  at the NE / NT footing corner: set it above the footing or have the EOR
  step the footing there.
- **Open**: the plumber may prefer a second VTR over AAV-K (a vent rising
  at or S of y = 150" in P-KIT-W clears HW4, but the 1-1/2" trap arm would
  be about 6' long in a 2x4 furring wall). Building sewer size and inlet
  depth per the septic designer (4" assumed).

## Septic system (OSTDS), SW corner (C-101)

### As drawn now (2026-12-20 (22)): OSTDS zone, design by others
C-101 shows only a hatched **OSTDS zone**: the ground 5' or more inside the
216.73' S line and the 275.08' W line, 5' or more from the footing
(62-6.005(2)), west of the W wall line and south of the SW corner line.
About 450 SF (`gen_site.ostds_zone`, `zone_facts`). The septic tank,
distribution box and drainfield are designed and permitted by others
(DOH-Duval) after the soil and wet-season water table evaluation. The
building sewer runs from CO-1 (P-102) to the zone edge.
- The zone holds the drainfield, its 1.5x unobstructed ground
  (62-6.005(4): contiguous to the drainfield and in addition to the
  setbacks) and the tank. Sand, conventional: 250 / 375 SF, fits;
  moderately limited soil conventional 308 / 462 SF does not; with an ATU
  or PBTS it does (C-101 table).
- Why a zone, not a layout: the nested L trenches below are 47.5', 31.4'
  and 8.1' long, against 62-6.014(5)(i) ("as near as practical, the same
  length"); and an existing cedar (79" circumference, 25" DBH) appears to
  stand about 5' inside the W line near the SW corner line, within 6-14'
  of the drawn trenches and tank. Conclusions on the drainfield are on hold
  until the tree and the building corners are surveyed.

### Wet-season water table: preliminary estimate (2026-12-20, public data)
Not a soil evaluation. From the USDA soil survey (SSURGO, via Soil Data
Access) at the geocoded address (30.1555 N, 81.5990 W); the house, the SW
corner and the ground around them are all in one map unit.
- **Map unit 2, Albany fine sand, 0-5% slopes.** Albany 86%: somewhat poorly
  drained, hydrologic group A/D. Wet-season high water table **typically 21"
  (53 cm) below natural grade, range 12"-30" (30-76 cm)**, listed wet January
  to October.
- Layers: 0-50" fine sand (about 95% sand, very permeable; Table III sand,
  0.80 gpd/SF trench); 50-63" fine sandy loam; below 63" sandy clay loam.
- Minor soils (14%): Mascotte, Sapelo, Pelham (poorly drained, water table
  near the surface) and Blanton (better drained). A poorly drained pocket
  under the drainfield would put the water table near the surface.
- Ground: USGS 3DEP about 24.9 ft NAVD88 at the house, 25.0 ft at the SW
  corner; flat.

With 24" required between the drainfield bottom and the wet-season water
table:

| Water table | Drainfield bottom | Top of system (12" stone + 6" cover) |
|---|---|---|
| 30" (best) | 6" below grade | about 12" above grade |
| **21" (typical)** | **3" above grade** | **about 21-24" above grade** |
| 12" (worst) | 12" above grade | about 30"+ above grade |

- At the typical value the drainfield is a **filled system** about 2 ft high.
  The fill's shoulder and side slopes widen the footprint well beyond the
  trenches; whether that fits the SW corner's setbacks (and what it does to
  the cedar's roots) is for the septic designer.
- **A pump is likely.** With FF only 6-7" above grade the building drain
  leaves below grade and the tank outlet is about 15-17" below grade, under a
  raised drainfield: a pump tank with an alarm. With a pump, a longer pipe
  from the tank to the drainfield costs little extra.
- Alternatives to ask about: a higher floor (also helps any flood-zone
  requirement), or an approved system permitted with less separation.
- The permit value comes from the soil evaluator's borings at the drainfield
  site (redoximorphic features), and may fall anywhere in or outside this
  range.

### Alternative: ATU with a drip field (2026-12-20, preliminary)
Rule references are 62-6 F.A.C. (10/04/2024 text). Working hypothesis until
the cedar, the corners and the soil borings are surveyed; the septic designer
(an engineer, for drip) chooses.
- **Train, from the house:** ATU tank near the SW building corner (single
  precast tank: settling, aeration with a small blower, clarifier; e.g. Jet
  J-500CF, 5'-0" x 10'-0 3/8", 1,167 gal; ADU minimum 400 gpd treatment,
  62-6.012 Table IV; tank still 5' from property lines and the footing) ->
  visual + audible alarm and a 4" sampling port (62-6.012(2)) -> pump chamber
  (in the ATU tank or separate) with disc filter, timed dosing and automatic
  line flushing -> drip field.
- **Drip field (62-6.009(5)):** engineer-designed; lines 2' apart, emitters
  2' apart, 6-12" cover, continuous loop, air-release valve at the high
  point. Area as for an ATU: **188 SF** in sand (25% off 250, 62-6.012(2)(h)),
  counted to 1' beyond the outer lines; about 9 lines x 20 ft.
  **Setbacks 2' from property lines and foundations**, measured from the
  emitter lines: the zone within the owner's limits grows from about 450 to
  about 618 SF.
- **Water table:** the 24" separation is measured from the emitter. Water
  table 30": emitters 6" below grade, in-ground, fill 18" past the lines.
  **21" (typical): emitters 3" above grade, a low mound about 10-12" high**
  (18" shoulder past the outer lines, then 2:1), about 400-450 SF overall,
  fits. 12": mound about 18-20" high.
- **Compared with a filled trench system:** trench bottoms need the 24", so
  fill is about 2 ft high with a 4' shoulder past the trenches and slopes
  (62-6.009(3)(f)): about 900-1,000 SF overall even with the ATU's 188 SF of
  trench. Does not fit. An ATU with trenches or a bed has the same problem.
- **PBTS** (e.g. a recirculating media filter): higher treatment, 30-40%
  reductions, engineer and operating permit; worth it if nitrogen limits
  apply. **Nitrogen-reducing media layers** only where a nutrient BMAP
  requires them; the designer confirms whether this part of the Lower St.
  Johns basin does (the permit application must say so).
- **Owner obligations:** biennial operating permit, a maintenance contract
  with an approved entity, inspections (no occupancy without them; a few
  hundred dollars a year); power for the blower and pump (about 1-3 kWh/day,
  its own circuit; no treatment in an outage). Installed cost typically about
  1.5-2.5x a conventional system.
- **Cedar:** drip lines are shallow and narrow, often plowed in; they bend
  around roots and cut far fewer than trenches. A mound over roots still
  harms them, so the shallow, low-fill case is best for the tree.
- **S2 tank idea:** the 5'-wide ATU tank needs the house about 15' from the
  S line (15'-6" if measured to the footing); the pump line to the drip field
  can be any length.

### Earlier concept (superseded on C-101): nested L trenches, 900 gal tank
- **Design flow:** 200 gpd (62-6.008 Table I: 2 bedrooms counting the office,
  or 751-1,200 SF; the footprint is 925.7 SF to stucco).
- **Tank:** 900 gal precast, two compartments, 54" x 84" top exterior, 61.5"
  liquid depth (DEP HS20 list tank 13-094-52D-C4, the smallest listed
  900 gal tank), or equal. It sits at the north end of the inner L, 1'-9"
  clear of the trenches, inlet toward the building's SW corner, outlet to a
  distribution box.
- **Drainfield:** three nested L-shaped trenches, 3'-0" wide with 2'-0"
  between them (62-6.014). Each L has one leg parallel to the 216.73' S line
  and one parallel to the 275.08' W line, 5', 10' and 15' inside both
  (the property corner is 77 deg, so each L turns about 103 deg).
  - First (outer) L: S leg 20' from the 5'/5' setback corner, as you set it;
    this leg runs about 5'-2" east of the W wall line extended, well clear
    of the building (about 18' from the footing).
  - Second and third L: S legs stop 2' short of the first (18') to keep
    clear of the roots of the existing trees.
  - W legs run north to the building's SW corner line, the inner one to 1'-9"
    short of the tank.
  - **261 SF of trench bottom.**
- **Setbacks drawn:** 5.0' to the 216.73' S line, 5.0' to the 275.08' W line,
  5.6' to the footing.
- **Sizing:** 261 SF meets the 250 SF conventional requirement in slightly
  limited (sand) soil, so no treatment unit is needed there. In moderately
  limited soil (308 SF) it falls short: an ATU (the Jet J-500CF tank, 5'-0" x
  10'-0", in place of the septic tank) with a PBTS credit would then be
  needed (215 SF at 30%).

  | Soil | conventional | ATU 25% | PBTS 30% | PBTS 40% |
  |---|---|---|---|---|
  | slightly limited (sand, 0.80 gpd/SF) | 250 | 187.5 | 175 | 150 |
  | moderately limited (0.65 gpd/SF) | 308 | n/a | 215 | 185 |

- **Bent trenches:** 62-6.014 requires a level trench bottom, a level header
  and a distribution box with level outlets; I found nothing that forbids a
  trench with a bend. The septic designer and DOH-Duval decide. The
  fallback, two straight legs each fed from the distribution box, gives the
  same area less the shared corner square.

### Layouts compared
| Layout | Tank | Trench bottom |
|---|---|---|
| six E-W trenches (first pass) | 5'-4" x 9'-6" | 188 SF |
| three trenches along the W line | ATU 5'-0" x 10'-0" | 202.5 SF |
| three trenches along the W line | 900 gal 4'-6" x 7'-0" | 222 SF |
| nested L, legs ending at the W wall line | 900 gal 4'-6" x 7'-0" | about 259 SF |
| **nested L, first S leg 20', others 18' (drawn)** | **900 gal 4'-6" x 7'-0"** | **261 SF** |

### Commonly available tank sizes
From DEP's HS20 concrete tank list (10/9/2026), exterior width x length:
900 gal tanks 54"x84" (13-094-52, Medley), 66"x96" (13-045-31), 70"x97";
1,050 gal tanks 60"x108", 66"x110", 70"x103", 66"x114", 66"x123". AA Precast
in Jacksonville lists 48"x136" tanks (905 gal at 32" liquid, 1,101 gal at 40")
and, on DEP's ATU list (9/24/2026), a 60"x120-3/8" 1,167 gal tank housing the
Jet J-500CF ATU (NSF 245). DEP posts only the HS20 and ATU lists online; the
full approved-tank list was not available. 62-6.013 sets no length-to-width
ratio, only a liquid depth of 40" to 84".

### Setbacks (62-6.005, effective 6/8/2026)
- 5' from property lines (tank and drainfield alike); the exceptions are
  lines on utility easements without underground utilities, and recorded
  shared-system easements. Effluent lines of Sch 40 PVC: 2'.
- 5' from building foundations and pool walls; nothing under buildings, and
  no drainfield under sidewalks, decks or patios.
- Private potable well 75'; public wells 100' / 200'; non-potable well 50'.
  The survey's 1-1/4" well (on the 216.73' line, 29.2' from the SE corner)
  is about 187' away. **Neighbours' wells within 75' of the drainfield
  would block this location; check both adjoining lots.**
- Potable water lines 10' (or sleeved / Sch 40), never within 24"; lines
  within 5' not below the absorption surface. Storm sewer 10' (5' min).
- Surface water 75'; swale, retention and dry-ditch design high water 15';
  groundwater interceptor drains 15'.
- Unobstructed area at least 1.5 times the required absorption area,
  contiguous, in addition to the setbacks; soil between trenches counts.
  The corner holds about 450 SF less the tank (about 400 SF), against 281 SF
  for the ATU-credit area.
- Lot flow: 1,500 gpd/acre with a private well (1,830 gpd for 1.22 ac),
  2,500 with public water; the residence plus 200 gpd for the ADU must fit.
- Duval adds no different property-line distance that I found; the permit
  is through DOH-Duval / FDEP.

### Before design
Soil evaluation for texture (loading rate) and the seasonal high water
table; trench bottom 24" min above it. If the water table is high, a mound
or filled system needs 4' shoulders and will not fit here. Confirm JEA
central sewer is not available (F.S. 381.00655).

## Open items (for the EOR / architect)

- Vult, exposure, debris region; window and door DPs (A-601). W1 OXXO impact
  approval at its size; W2-LV fixed-lite approval at the DP.
- Innova roof engineering: spans, splines, uplift; the aluminum notch beam
  (S-201, X-3: EOR to size it and its bearing pockets).
- Thermal barrier under the MgO face (NFPA 275 listing or gypsum).
- Bearing-wall thickened slab and headers (S-101); footing and stem per the
  geotech (presumptive 1,500 psf).
- Range-vent sleeve in the tie beam (EOR).
- Septic: survey the cedar W of the building (trunk, DBH, dripline) and the
  staked corners before any drainfield layout; soil / seasonal high water evaluation, neighbours' wells within 75',
  JEA sewer availability, bent-trench acceptance, OSTDS design and DOH-Duval
  permit (C-101).
- Recessed lintels: precast or cast in place. Curved-wall forming.
- FEMA FIRM check (flood zone could override FF 6" min.).
- Curbless shower liner detail: AHJ acceptance (A-501).
- Condensate to the shower trap-primer tap: COJ plumbing acceptance.
- Manual J / S for the three mini-splits; check LS-3 (~47 ft) against the
  maker's maximum length. ERV model selection and balancing.
- Sloped liner under the polished topping: plumbing inspector to accept the
  liner method, the curbless 2" turn-up, and the sealed concrete as the
  "nonabsorbent" shower floor (R307.2).
- P-101: water service source and size from the main house.
- P-102: plumber to confirm AAV-K vs a second VTR, the shower trap at the
  NE / NT footing corner (EOR), and the sewer size / tank inlet depth with
  the septic designer.
- Panel leg balance: bedroom B on 25 shares leg A with 18 (consider 27).
- Office smoke alarm assumes an office head <= 34" wide: re-check with the
  chosen unit.
- P-LV-BR framed opening for the 5" SA at the E wall (header, EOR); line
  sets inboard of the duct at that corner.
- Bedroom receptacle 25 shares DE's stud bay: box below the enclosure.
- Water service: sleeve under the S2 footing at the closet / bath wall;
  confirm street pressure (PRV if > 80 psi).
- Electric: drawn with the feeder disconnect at the primary residence (the
  ADU main breaker is the building disconnect). If COJ wants an outside
  disconnect on the ADU, shift the ODUs ~3 ft NW to clear its working space
  at the P-LV-BR / E entry. Coordinate the conduit sweep, line-set sleeve and
  footing.
- Real CMU (modelled 2026-12-20): CIP arcs and pours formed 7-5/8"; window
  orders to the actual masonry openings (cmu_report.md).
- Site plan (C-101) is on the old survey: a current survey with the ADU
  staked, flood zone / FIRM panel, drainfield and septic setbacks (FDOH) and
  impervious area are still needed. Wall section (A-301), S-001 notes and
  S-501 details, the G-002 product approval list and energy forms are still
  to come.
- Data conduit (E-101): JEA interconnection path for the future non-export
  solar link; surge protection or fiber between the buildings.
- Sharp CIP corner at A6: forming and bond-beam lap (EOR).
