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

**Conflict.** The W-wall counter (24" deep) runs right up to P-WH and covers
24" of the wall's 32" width (x 8 to 32). The only clear strip left is 8"
(x 32 to 40), so the counter sits in front of the panel. Fix options:

- stop the counter 30" short of P-WH;
- make the last 30" a removable or rolling base cabinet;
- add a second, full-height panel from the bulb side.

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
The R24 / R16 curves (A1, A4, A5, A6, A7) are drawn as cast in place. Two
ways to form them:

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

**Specified on A-103:** the Innova 10-1/4" panel (12 mm MgO + 9-1/4" EPS II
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

A-103 notes this.

### Range hood vent placement
**Current conflict.** RANGE-VENT sits at W s 258–264, course 10 (72"–80"
AFF). That is 10" from the operable W3-K awning jamb (s 248, head 80").
M1504.3 asks for 3 ft from operable openings. HW4 above is fixed, so it does
not count.

Options:

1. **Raise the vent** to a high course, about 116" AFF (s 258–264). That puts
   it about 37" diagonally from W3-K's head corner. The hood duct rises in a
   chase above the hood. This is the simplest compliant change and keeps the
   range where it is.
2. **Slide the range north** so the vent's near edge is at s ≥ 284 (range
   centre about 287"). That leaves about 22" of counter between the range and
   P-WH. The vent can stay low (it sits below the fixed HW4).
3. **Make W3-K fixed.** The 3 ft rule then no longer applies, but the sink
   window loses its ventilation.
4. **A listed ductless (recirculating) hood** (M1503.1 exception) plus kitchen
   exhaust of 25 cfm continuous from the ERV (M1505.4.4). No wall vent at
   all. Pick up the ERV exhaust away from the range: grease fouls ERV cores.
5. **A roof jack through the SIP.** Possible, but it penetrates the panel and
   the roof covering. Needs an Innova detail. Least preferred.

Recommendation: 1, or 4 if a ducted hood is not wanted.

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
With the toilet centred 18" from the master bath / closet wall's finish face
(`MB_TOILET_S` = 188 along S2), the tank back must sit **2-1/16" off the
flat S2 finish face** to keep 1" clear of the curved A6 / BD side.

Does that address the concerns?

- **Sides:** FBC-P 405.3.1 asks for 15" from the centreline to any side
  obstruction. The curve is 11.8" from the centreline at the tank back,
  17.2" at 5" forward, and 19" or more from 9" forward. The bowl and seat
  zone clear 15" from about 3" forward. Only the tank corner sits closer.
  Most inspectors measure at the bowl. Getting a full 15" at the tank back
  needs about a 4-1/2" gap.
- **Front:** 48.6" to the lav (21" required). The other side is 18" to the
  wall (15" required).
- **Rough-in:** 12" + 2-1/16" means a 14" rough-in toilet, a 12" toilet on a
  2" furred ledge, or an offset flange.
- **Grab bars:** the bath / closet wall runs 30° off the toilet axis, and
  the barn door opening ends 43" from S2. A 42" side bar (12" to 54" from
  the rear wall) does not fit. Use a swing-up bar on S2 (A-502). This is
  voluntary.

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
and (optionally) a glass panel. A common rule of thumb for an open shower is
5 ft or more from the spray to any opening or water-sensitive finish, with
the floor sloping to the drain the whole way. Here the shower edge ends
**about 3" from the barn door's N jamb**, and the door hangs on the bedroom
side. Do these (A-501):

- (a) aim the showerhead or hand shower on the NE wall E-W, away from the door;
- (b) add a 34"–36" fixed glass panel on the shower edge;
- (c) slope the whole bath floor 1/8"/ft to the shower, with the membrane
  carried to a 1/4" beveled threshold at the barn door.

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
- **Other:** a receptacle within reach (E-101 circuit 18). Fit a condensate
  drain if the chosen unit needs one (HRVs do, most ERVs do not). Duct OA
  and EA with insulated, vapor-retarded flex or rigid duct (M-101).

### What says the floor sits 16"–24" above grade, and why would you want that?
Only **IFP S100 general note 7**, part of the reference set that is not to be
relied on. Nothing in the ANSI C set fixes the floor height above grade
(the elevations measure from FF). Reasons a designer might want it:

1. **Flood zone:** Hood Landing Rd is near the St. Johns River. If the FEMA
   FIRM shows a flood zone (AE / X-shaded), FF must be at BFE + 1 ft
   (R322). Check the FIRM panel first; this alone can set the floor height.
2. **Drainage:** grade must fall 6" in the first 10 ft (R401.3), and the
   stucco weep screed must be 4" above soil or 2" above paving
   (R703.7.2.1).
3. **Termites:** Florida requires an inspection gap and treated soil (R318).
   A raised slab edge keeps the gap visible.

The cost is two to three steps at D1 and D2 (7-3/4" max risers, landings per
R311.3), or a 16–24 ft ramp at 1:12. That works against the curbless and
low-threshold intent. Recommendation: set FF from the FIRM and survey
(likely 8"–12" above finished grade) and record it on G-001 and the
elevations.

### King bed: what said 13 3/4" each side?
A stale figure in `README.md`, from an earlier bed position. It was not
measured from the current plan. In the current furnished plan (A-104), the
corridor on the west (door) side is **about 44"**, which meets a 36"
route. The east side is about 25". The 36" bedroom door does line up with a
36" route down one side of the bed. README corrected.

---

## Open items (for the EOR / architect)

- Vult, exposure, debris region; window and door DPs (A-601).
- Innova roof engineering: spans, splines, uplift; the aluminum notch beam
  (not yet drawn).
- Thermal barrier under the MgO face (NFPA 275 listing or gypsum).
- Bearing-wall thickened slab and headers (A-102); footing and stem per the
  geotech (presumptive 1,500 psf).
- Range vent option (above). WH access vs the W counter (above).
- Recessed lintels: precast or cast in place. Curved-wall forming.
- FF elevation from the FIRM and survey.
- Lighting and switching (E-101, next pass); Manual J / S for the
  mini-split; ERV model selection and balancing.
