# Code, permitting and the sheet set

Code editions, wind, floor height and flood, sheet set order and numbering, the permit set without the X sheets, review findings.

Part of the CMU2 ADU notes; index, owner decisions and open items: [../NOTES.md](../NOTES.md). Each section is tagged with the round it came from. Sections later replaced are under History at the end.

## Contents
- Wind speed for 11910 Hood Landing Rd (32258)
- Floor height: 16"–24" (IFP) replaced by 6" min.
- Sheet set ordering and missing sheets
- Sheet renumbering (applied)
- Permit set without the X sheets (2026-12-20)
- Review findings addressed (2026-12-20 (12))
- 2026-12-25: termite treatment on S-101
- 2026-12-25: section numbers brought to the 9th Edition
- 2026-12-25: energy code with the R-20 roof (CMU2-7)
- 2026-12-26: no architect, straight to the engineer
- 2026-12-27: airport noise zone, why the City asks
- Only the 9th Edition on the sheets (2026-12-28)

## Wind speed for 11910 Hood Landing Rd (32258)
*From: Answers to the 2026-12-19 questions*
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

## Floor height: 16"–24" (IFP) replaced by 6" min.
*From: Answers to the 2026-12-19 questions*
The 16"–24" came only from **IFP S100 general note 7**, which is not to be
relied on. The owner's target is **FF at least 6" above finished grade**
(first 5"–7", raised to 6"+ on 2026-12-19), with
paved surfaces outside the doors about 4" below FF, sloping away at 1/4"
per ft. That works if these are met:

- **Termites and foam (FBC-R R318.8).** All of Florida is a "very heavy"
  termite area, so the exterior EPS must stop at least 6" above exposed
  earth. With grade 6" or more below FF, the foam and its weep screed can
  stop at floor level everywhere. Below the foam, a cementitious finish
  (under 5/8") goes directly on the slab edge. Keep the termite inspection
  gap visible.
- **EIFS starter track (CMU2-6; was a stucco weep screed, R703.7.2.1: 4" above earth, 2" above paving).**
  Check the maker's own minimums too. Both
  are met at FF − 1" with grade at FF − 6" or lower and paving at FF − 4".
- **Drainage (R401.3):** soil falls 6" in the first 10 ft. Paving within
  10 ft slopes at least 2% away; 1/4" per ft is 2.1%.
- **Door landings.** D1 (the required egress door) swings in, so a landing
  up to 7-3/4" below the threshold is allowed (R311.3.1 exception). D2 is
  not the required egress door, so 7-3/4" is allowed (R311.3.2). A 4" drop
  passes at both. It also keeps wind-driven rain out, at the cost of one
  step at each door.
- **Now 8" (owner, 2026-12-24):** FF is 8" above finished grade on every sheet
  (`design.FF_GRADE`), with the monolithic slab. The foam still stops 6" above
  grade.
- **Now 9" (owner, 2026-12-28).** Everything that hangs on the house went up 1" with it; what is measured from the ground stayed
  (hose bibbs, emergency disconnect, foam stop, heat pumps).
- **Entry and notch slabs (owner, 2026-12-26, CMU2-19; concrete pavers before):** poured, 4" thick, in the entry alcove
  (66 SF) and the notch (67 SF). 5" below FF at the back wall, falling 1/4" per ft to 1' past the roof edge: N at the
  entry door and W1, S in the notch (`gen_cmu2.door_slabs`).
  - **Open outer edges** thickened against washout (owner): 12" deep and 12" wide at the bottom, the usual trench for a patio slab,
    with a 45 degree inside face and (2) #5 bars, bent round the corners, 3" from the soil (owner). It runs 12" on past each wall corner, beside the house. In the notch the BD wall ends it on
    the E. Along the back and side walls the slab stays 4": the house's own 22" edge is there.
  - **Outer edge:** alcove 6-3/8" below FF, notch 7-3/8", so 2-5/8" and 1-5/8" above grade (FF 9" up, 2026-12-28): hold the finished grade there.
  - **Slope (owner, 2026-12-26): the minimum R401.3 requires,** cited on the sheets. [FBC-R R401.3
    (2023)](https://up.codes/viewer/florida/fl-residential-code-2023/chapter/4/foundations): impervious surfaces within 10 ft of the
    foundation slope at least 2% away from the building (the sentence sits in its exception for lots without room for 6" of fall in
    10 ft). R311.3 lets a landing slope 1/4" per ft at most. 1/4" per ft is 2.1% and meets both, with almost no room either way: form
    and check it with a level. The Building Commission's list of changes for the 9th edition does not mention R401.3.
  - **Step at the doors:** 5" plus the threshold, under the 7-3/4" allowed (above).
  - **EIFS** stops 2" below FF, 3" above the slab at the back wall: more than the stucco rule's 2" (R703.7.2.1). Check the EIFS
    maker's minimum.
  - **Termite inspection:** 3" of the house slab's edge shows above the slabs at the back wall, not 6". R318.7 asks for 4" above
    patios and entries (exception 3), and for masonry walls lets the paving come up to the inside floor where the soil under it is
    treated (exception 4). S-101 has that soil treated: ask the AHJ and the termite contractor to accept it.
  - **Own pour,** on a trip the concrete crew makes anyway (after the house slab, or with the shower floor), never tied to the house
    slab: a 1/2" rubber strip between them, sealed on top. No foam in the soil (R318.8), and no wood fiber, which feeds termites.
  - **Joints** sawn from the notch's inside corner and across the middle of the alcove. Bars and wire: EOR to confirm.
- **Flood zone.** Zone X by the FEMA map (looked up 2027-01-02): outside the 100-year and the 500-year flood, so the 8" governs,
  not BFE + 1 ft (R322). The nearest 100-year zone is about 420 ft away, at 10 ft NAVD88; the ground here is at about 24 ft. The surveyor confirms it.

## Sheet set ordering and missing sheets
*From: Answers to the 2026-12-19 questions (round 3)*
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
- **General notes / design criteria** (G-002, still to come): the wind design data FBC
  requires on the drawings (Vult, risk category, exposure, enclosure,
  components-and-cladding pressures), termite protection (R318), and the
  **product approval list** (Florida Product Approval numbers for windows,
  doors, roofing and the EIFS).
- **Structural** (S-001 notes, S-101 foundation plan, S-201 roof framing /
  panel layout with the concrete notch beam, S-501 details: footings,
  bearing wall, lintels, tie beam, vertical reinforcing, uplift
  connections), sealed. **First passes of all of them are in the set since
  2026-12-25** (S-001, S-102, S-301, S-302, S-501, S-502 added, `gen_struct.py`):
  guesses for the EOR, not engineered, not sealed (notes/structure.md).
- **Building / wall section**: done as A-301 (2026-12-24, `gen_section.py`): slab, footing, CMU, EIFS,
  tie beam, panel connection and overhang in one cut. Plan reviewers expect
  at least one.
- **Plumbing DWV riser / isometric**: done as P-102 (plan + stack diagram).
- **Electrical riser and load calculation** (on E-101 or E-001).
- **Energy compliance** (FBC-EC, prescriptive R402 intended; tighter from December 31, 2026: last section
  of this file) and Manual
  J / S / D: submittals rather than sheets.
- An interior door and room finish schedule (the bid package needs it more
  than the permit).

**A suggested order:** G-001 cover, G-002 notes / criteria / approvals,
C-101 site plan, S-001 to S-501, A-101 floor plan, A-102 masonry courses,
A-103 roof plan, A-201 and A-202 elevations, A-301 wall section, A-302 exterior details, A-401
enlarged baths, A-501 details, A-601 schedules, P-101 / P-201, M-101 /
M-102, E-101 / E-102, then the reference sheets.

## Sheet renumbering (applied)
*From: Answers to the 2026-12-20 questions*
The set is now 36 numbered sheets plus eight reference sheets (it was 20 + 2
when this renumbering was applied; P-102, P-103, E-103, M-103, A-301, X-3 to X-8 six S sheets and
the sheets of the 2026-12-27 review came later):

| Was | Now |
|---|---|
| A-102 footing | **S-101** foundation plan (monolithic slab, bearing-wall footing) |
| A-103 roof panel spec | **S-201** roof framing (rafters since CMU2-7, bearing lines, spans, notch beam) |
| A-102 | A-102 masonry plan, course 2, without the footing |
| A-200 / A-201..A-204 | **A-201** N, S / **A-202** E, W, notch |
| A-502 | **A-401** enlarged baths (grab-bar blocking) |
| A-104 / A-105 | **X-1** furnished plan / **X-2** stake tape distances ("Reference", outside n OF N) |
| (new) | **C-101** site plan |

Order: G-001, G-002, G-003, G-004, C-101, S-001, S-101, S-102, S-201, S-301, S-302, S-501, S-502,
A-101, A-102, A-103, A-104, A-105, A-106, A-201, A-202, A-301, A-302, A-303, A-401, A-402, A-403, A-404, A-501, A-601, A-602, A-603, P-101, P-102,
P-103, M-101, M-102, M-103, E-101, E-102, E-103, and in their own PDF X-1 to X-10 (X-9: the septic layout proposed to its designer; X-10: its alternate). X-5 to X-8 are the projects put off until after
occupancy; the permit sheets show only what is built now, or kept ready, and do not name them. The S
sheets are first passes for the EOR to complete and seal.

## Permit set without the X sheets (2026-12-20)

The X sheets (X-1 furnished plan, X-2 stake tape distances, X-3 notch screen
wall, X-4 A-101 with the 5'-0" shower and 3'-0" half bath clearance circles) stayed at the end of the set PDF at first. Since
2026-12-26 (owner) all eight are in a PDF of their own, `out/cmu2_reference_ansic.pdf`, and the set is the 33 permit
sheets only. No permit sheet refers to them, the G-001 index included.

- **Why the layout moved to S-101:** no permit sheet gave the wall angles,
  so the non-square walls (E, S2, BD) were not fixed by the A-101 / S-101
  dimensions alone. X-2's tape table was the only place the outline closed
  in numbers.
- **S-101 building layout table:** exterior block-face points by their
  K-numbers (as in `out/cmu2_points.csv`), E / N on plan axes from K19 (K22 when
  this was written), the office SW block corner. Corners carry interior angles.
  The joints between block and poured corners are left out (K6, K8, K10, K12, K13,
  K15; the plan notes the legs). K9-K11 is the S2 face, set parallel to the south
  property line.
  Red K marks on the plan locate each listed point.
- **C-101:** BASE now asks for a current boundary survey showing the
  proposed ADU, as the permit requires. PLACEMENT says a Florida-licensed
  surveyor stakes the block-face corners from the S-101 table after permit,
  checks the diagonals, and a form-board survey confirms setbacks before the
  footing pour.
- **X-2** is a field aid: still EIFS-face stakes ST1-ST9, with a note that
  the permit layout is the S-101 table. This settles review item 5's
  reference face for the permit set (block face); ST vs K naming remains
  only between X-2 and the permit sheets.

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
    *(A 4-gang since 2026-12-25, same depth: $3b joined.)*
  - H, R and C cross high through 1" bored holes, well under the 60% limit
    for a non-bearing 2x6. A test checks the fit.
- **VERSION:** a build from uncommitted edits shows `+` after the commit id;
  the set is rebuilt after each commit so the issued PDF names its commit.
- **NOTES / README:** the toilet clearance, the earlier shower plane, the
  alarm and office head answers, LS-3 (about 47 ft then, 48 now), curved forming (no A6)
  and the old room / strip values are updated or marked superseded.

## 2026-12-25: termite treatment on S-101
*From: owner, 2026-12-25*
**Applied** as a note box on S-101 (FBC-R R318). The method on the sheet is soil treatment
by a licensed pest control firm. That is a first pick, open to change: it is the ordinary
method, and it also covers the soil under the entry and notch slabs. What the crews have to respect:
- **Order:** dig, compact, treat, then the vapor retarder, then steel and concrete. Soil
  moved or rained on after treatment is treated again. Nothing may be driven through
  the retarder.
- **Box-outs** (shower trench, trap pit): permanent plastic or metal forms, so nobody
  digs in treated soil later.
- **Pipes through the slab floor:** thin sleeves, 0.010" at most, clamped (R318.2). The
  "two sizes up" sleeves are for the slab edge and the footing only.
- **After final grading:** a barrier down the outside of the edge. The soil under the entry and notch
  slabs is treated just before they are poured. No foam within 6" of the soil (R318.8). Condensate and
  roof water end 1' or more from the wall (R318.5).
- **Paper:** the firm's certificate of compliance goes to the building department.
- **A bait system instead** needs a signed contract before the pour (R318.1.7).
- **Sources** (read 2026-12-25; 2023 text, no change listed for 2026):
  [R318](https://www.charlottecountyfl.gov/core/fileparse.php/363/urlt/termite-protection-florida-building-code-residential.pdf),
  [Tampa's guide with a sample certificate](https://www.tampa.gov/sites/default/files/document/2024/technical_guide_residential_termite_protection_requirements.pdf),
  [workshop slides with usual rates](https://www.woodworks.org/wp-content/uploads/presentation_files-OITermite-Prevention-Control_FL-Workshops_May-2019.pdf).

## 2026-12-25: section numbers brought to the 9th Edition
*From: plan review, 2026-12-25*
| Subject | Was cited as | Now |
|---|---|---|
| Shower and its liner (A-501) | FBC-P 417.4, 417.5.2 | FBC-P 421 |
| Shower valve (A-501) | FBC-P 424.3 | FBC-P 412 |
| Common vent (P-102, M-102) | FBC-P 908 | FBC-P 911 |
| Ventilation rates (M-101) | FBC-R M1505.4.3, M1505.4.4 | FBC-R M1507.3, M1507.4 |
| Exhaust openings (M-101) | FBC-R M1504.3 | FBC-R M1506 |
| Smoke alarms near the range (E-103) | 6 ft | 10 ft, 6 ft as an exception (R314.3.1) |

Compared with the contents pages of the new books:
[Residential](https://shop.iccsafe.org/media/wysiwyg/material/5610L26-TOC.pdf),
[Plumbing](https://shop.iccsafe.org/media/wysiwyg/material/5621L26-TOC.pdf), and the State's
[analysis of changes](https://www.floridabuilding.org/fbc/thecode/2026_Code_Development/Analysis_Code_Changes/Analysis_of_changes_9th_Edition-2026-FBC-Residential.pdf).

## 2026-12-25: energy code with the R-20 roof (CMU2-7)
*From: owner, 2026-12-25*
The FBC Energy Conservation code, 9th Ed. (2026), governs permit applications from December 31, 2026. The site is in
climate zone 2, where the usual ceiling minimum is R-38 (U-0.030). G-003 carries the short form of this section (until 2026-12-27, S-201).

**Intended: the prescriptive route (R401.2 item 1), with R402.1 Exception 3.** The exception comes from Florida
Statute 553.9065. It accepts R-20 air-tight foam in an unvented rafter roof if **all four** hold:

| # | Condition | How this design meets it | Still at risk |
|---|---|---|---|
| 1 | Blower door below 3 ACH50 | Block walls, an air and water barrier on their outside (A-301; the inside is bare block since CMU2-12), foam under the whole deck and out to the blocks, gaskets and sealant (A-601) | **Yes.** Only the test at the end proves it. The usual limit is 7. |
| 2 | Balanced, positive-input or hybrid whole-house ventilation | The ERV, tested and balanced (M-101) | Little |
| 3 | Insulation under the deck, rafters covered by R-3 or by a finished ceiling | 5/8" gypsum under every rafter | Little |
| 4 | All heating, cooling and ventilation equipment and ducts inside the insulated shell | Ductless heads, the ERV and all its ducts are indoors (M-101, M-102) | Outdoor units: standard for heat pumps, but the rater confirms |

**10 credits from at least two measures (R407).** Planned: 13.

| Measure | Credits, zone 2 | Needs |
|---|---|---|
| Heat pumps, at least 16.5 SEER2 and 8.2 HSPF2 | 9 | Stated on M-102; check on the units ordered |
| Ductless system indoors | 4 | As drawn |
| *Spare:* reflective roof metal, aged SRI at least 50 on 90% of the roof | 5 | White or light paint. The bare Galvalume chosen on 2026-12-26 (CMU2-16) probably misses it: about 40 by our estimate |
| *Spare:* heat pump water heater, UEF at least 3.0 | 6 | The later change (CMU2-2) |
| *Spare:* thermostat that answers the utility's signals; whole-house lighting control; better windows | 1 each | |

**These values are from the State's draft form, marked "for testing only", not from the code's own table.** The
rater has to confirm them, and that the two heat pump measures may both be counted.

**The plain electric water heater does not stand in the way here.** It earns no credits, and none are needed from
it. An earlier note called it the risk. That is true only on the calculation route below. It still has to meet the
minimum: UEF 0.93 for a 50 gallon tank. Read it off the label of the heater already bought.

**Other prescriptive limits**

| Part | Limit | Design |
|---|---|---|
| Block wall, insulated outside | R-4 | R-5.7 (1-1/2" EPS) |
| Windows and glass doors | U-0.40, impact-rated U-0.65; SHGC 0.25 on average | Stated on A-601; no window ordered yet |
| Space heating | No electric resistance heat | No heat strips (M-102) |
| New in 2026 | Airflow test of the ventilation, control of the bath exhaust, programmable thermostat, off switch for the hot water loop | For the contractor |

**If that fails: the R-39 roof.** Same rafters, R-30 batts and a 2" insulated nail base (R-9.2) over the plywood.
R-39.2 meets R-38 with no exception, so 3 ACH50 drops back to 7. The 10 credits are still needed. Use it if:
- the rater or the building department refuses the exception, or
- the first blower door test, before the gypsum, stays well above 3 ACH50.

**Order of work**
1. Before the permit: the rater confirms the route and the credits, or R-39 goes into the permit set.
2. Roof deck on, underlayment as the temporary roof, foam in, windows in: first blower door test, before the
   gypsum **and before the metal roof**. This is the last point to choose R-39 at its normal cost: the foam would come
   out for the batts, so choose earlier if there is doubt.
3. At the end: the test that counts. If it fails, seal and test again.
4. Last resort after that: 3-3/4" of closed-cell foam under the R-20, from inside, about R-44. The ceiling has to
   come down for it.

**Not intended: the calculation route (R405).** The house may use at most 0.85 of the reference energy (it was 0.95).
There, R-20 and the plain water heater both count against it. Not calculated.

**Sources** (read 2026-12-25; the 2026 code text itself was not found free to read, so section numbers and
wording come from the State's papers and the 2023 code):
[State overview](https://www.floridabuilding.org/fbc/thecode/2026_Code_Development/2026_DBPR_Energy_Code_Changes_Overview.pdf),
[State's list of changes](https://www.floridabuilding.org/fbc/thecode/2026_Code_Development/Analysis_Code_Changes/Analysis_of_changes_9th_Edition-2026_FBC-Energy-Residential.pdf),
[draft R402 form with the credits](https://www.floridabuilding.org/fbc/commission/FBC_0926/Energy_TAC/EnergyGauge-USA-Prescriptive_R402_RValue_Report.pdf),
[Statute 553.9065](https://flsenate.gov/Laws/Statutes/2025/0553.9065),
[FBC-EC 2023, chapter 4](https://up.codes/viewer/florida/fl-energy-conservation-code-2023/chapter/RE_4/re-residential-energy-efficiency),
[FBC-R 2023, R806.5](https://up.codes/viewer/florida/fl-residential-code-2023/chapter/8/roof-ceiling-construction).

## 2026-12-26: no architect, straight to the engineer

**Owner, 2026-12-26:** no architect. The owner hires a structural engineer (the EOR) directly, work goes on in this
set, and a draftsman may clean it up.

- **Allowed.** No architect's license is needed for plans of "any one-family or two-family residence building" or a
  domestic outbuilding that belongs to one, "regardless of cost" (F.S. 481.229(1)(b)).
- **What has to be sealed.** The City's "New Building - 1 & 2 Family Checklist" (April 21, 2026): the structural plans
  "shall be digitally signed and sealed". The architectural plans only "if the drawings are prepared by a design
  professional". Each goes in as one PDF of its own.
- **The EOR has to make or approve the engineering decisions** (responsible charge, F.A.C. 61G15-18.011). The S sheets
  here are only a starting point for that design, not something to stamp.
- **Electrical, plumbing, HVAC:** the licensed contractor who installs a system may design it, up to 600 A, under 250
  fixture units, 15 tons and $125,000 per system (F.S. 471.003(2)(h)). To confirm: that the City takes the E, P and M
  sheets of this set on that basis.
- **Done for the checklist, 2026-12-26:** G-001 has a building code summary (`gen_sheets.code_summary`), and
  `titleblock.write_parts` cuts the set into architectural (G, A, P, M, E), structural (S) and site (C-101) PDFs.
  S-001 is the structural one's first page: index, design values, and rows for the component and cladding pressures.
  - Group R-3 (FBC-B 310.5). Occupant load: 200 SF each (Table 1004.5) of the floor inside the outside walls (gross
    floor area, chapter 2). Construction type V-B, because of the wood roof: my reading, the City may ask.
  - Floor live load 40 psf, sleeping rooms 30 (FBC-R Table R301.5).
  - Volume: the inside floor up to the sloped ceiling. The energy rater needs it for the blower door test too.
  - Lighting: every fixed fixture, at least 45 lm/W, or lamps of 65 (FBC-EC R404.1). Also on E-102.
  - All read in the 2023 codes. The 2026 text may number them differently.
- **On the checklist, still missing:** wind speed, exposure and the pressures themselves (EOR); a sheathing fastener
  schedule (EOR); on the site plan, the driveway and drainage before and after; Manual S and Manual D
  with Manual J; the product approval sheets.
- **Order:** engineer first, draftsman last. The set is made by scripts and exists only as PDF, so after a redraw in
  CAD every change would have to be made twice.

**Sources** (read 2026-12-26):
[F.S. 481.229](http://www.leg.state.fl.us/statutes/index.cfm?App_mode=Display_Statute&URL=0400-0499/0481/Sections/0481.229.html),
[F.S. 471.003](http://www.leg.state.fl.us/statutes/index.cfm?App_mode=Display_Statute&URL=0400-0499/0471/Sections/0471.003.html),
[F.A.C. 61G15-18.011](https://www.law.cornell.edu/regulations/florida/Fla-Admin-Code-Ann-R-61G15-18-011),
[City checklists](https://www.jacksonville.gov/departments/public-works/building-inspection-division/checklists,-forms-and-documents);
FBC 2023 on up.codes: [B chapter 2](https://up.codes/viewer/florida/fl-building-code-2023/chapter/2/definitions),
[B chapter 3](https://up.codes/viewer/florida/fl-building-code-2023/chapter/3/occupancy-classification-and-use),
[B chapter 10](https://up.codes/viewer/florida/fl-building-code-2023/chapter/10/means-of-egress),
[R chapter 3](https://up.codes/viewer/florida/fl-residential-code-2023/chapter/3/building-planning),
[EC R404](https://up.codes/viewer/florida/fl-energy-conservation-code-2023/chapter/RE_4/re-residential-energy-efficiency).

## 2026-12-27: airport noise zone, why the City asks
*From: owner, 2026-12-27: what does it matter? The City's checklist asks for it.*
It is a zoning overlay drawn on a map, from the Navy's and the airport authority's noise figures. It does not measure what is heard on the lot.
Jacksonville's zoning code, Part 10, for a house near a military field:

| Zone | Noise, day-night average | What it asks |
|---|---|---|
| Airport Notice Zone | 60 to 64.99 dB; also some land by height and accident zones | A signed, recorded acknowledgement before the permit |
| Noise Zone B | 65 to 74.99 dB | That, and a house that keeps out 30 dB |
| Noise Zone A | 75 dB and up | That, 35 dB, limits on new houses |

- **If the lot is in none of them, nothing follows.** If in the Notice Zone: one form. Only A or B would touch the walls, windows and doors.
- **Probably none:** lots in a noise zone carry the suffix "P10" on their zoning; ours reads RR-Acre in our papers. The Navy's contour maps could not be read.
- **To settle:** the lot's zoning line on the City's map, or one question to the Planning Department. It can go in the same email as the 950 SF question.

**Source** (a third-party copy, read 2026-12-27): [Sec. 656, Part 10](https://www.zoneomics.com/code/jacksonville-FL/chapter_10), 656.1004, 656.1005.2, 656.1010.

## Only the 9th Edition on the sheets (2026-12-28)
- G-001 names the 9th Edition alone; the "2023" labels on S-101, P-103 and X-3 are gone.
- **Our section numbers still fit.** The 2024 IRC moved most of chapter 3 (glazing R308 became R324), but Florida did not follow:
  the 9th Edition's own [table of contents](https://shop.iccsafe.org/media/wysiwyg/material/5610L26-TOC.pdf) still has R308 glazing, R310 escape openings,
  R314 smoke alarms, R315, R318 termites and R319 site address.
- **What changed in sections we use** ([analysis of changes](https://www.floridabuilding.org/fbc/thecode/2026_Code_Development/Analysis_Code_Changes/Analysis_of_changes_9th_Edition-2026-FBC-Residential.pdf)):
  R314.3.1, smoke alarms 10 ft from the range (E-103 says so); M1502.6.1, makeup air for the dryer (A-402);
  R606.3.5.1, grout poured at 8" to 11" slump, in lifts of 12'-8" at most after the block has cured 4 hours, and
  P2603.2.1.1, shield plates. R401.3 is not in the list, so its 2% stays.
