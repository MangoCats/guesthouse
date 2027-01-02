"""G-001 to G-004: cover, energy code, checks, provisions and papers, work by the owner."""
import design as d
import links
import model as m
import plan
import services as sv
from book import ORDER, REFERENCE, SHEETS, sheet
from sheet import *                                                   # noqa: F401,F403

EIFS_SF = m.AREAS['eifs']
# what the contractor builds now so that the house is ready for more: in the contract, due at move-in.  key: (what, sheets); the keys' order gives the numbers on G-003.
# The sheets say only what is built; what each one is for stands on the reference sheets X-5 to X-9 (later.py)
PROVISIONS = {
    'BLOCKING': ('Bath walls: solid 2x10 blocking, flat, flush with the studs, middle 34" AFF; in the shower a second band, 60" to 70"', 'A-401'),
    'CELLS': ('Wall S, in the shower: the cells at 11\'-0" and 14\'-4" E of K1 grouted over the whole height', 'S-302, A-401'),
    'CLOSET': ('Closet openings D7, D8: 5\'-0" x 6\'-8" between the casings, plumb, square, heads level', 'A-104'),
    'BAY': (f'Counter: an open bay under it, {fin(d.CTR["w"] - 2)} wide, {fin(d.CTR["z"][0])} high; in it outlet 19, a 3/8" cold stop and a drain connection, both capped', 'A-404, P-101'),
    'OUTLET': ('Outlet 36, high on wall E', 'E-101'),
    'EAVES': ('Boxes J6 to J10 in the eaves, covers on; their cables on jacks in the network niche, tested', 'E-103'),
    'CONDUIT': ('Data conduit: room for two more cables, a pull tape in it', 'E-103'),
    'LOAD': ('Roof trusses and ties: 4 psf more on the whole roof, and its uplift', 'S-001, S-201'),
    'SEAMS': ('Roof metal: seams of a profile that standard clamps hold, no screw through the metal', 'A-103'),
    'FASCIA': ('A solid, straight 2x6 behind the metal of the W and E eaves and of the porch\'s N edge', 'A-302'),
    'ENTRY': ('Threshold of D1 1/2" high at most; on the porch no post, box or pipe within 12\'-6" of wall R', 'A-302, A-303'),
    'GROUND': ('R1 to R4, S of the house: that ground stays as it is; no machines, no stores, no spoil on it', 'C-101'),
}
PROV_NO = {k: i + 1 for i, k in enumerate(PROVISIONS)}


# ================================================================ G-001
@sheet('G-001', 'COVER SHEET', 'Project data, code basis, sheet index', '1/8" = 1\'-0"', index='Cover sheet: project data, code basis, sheet index', notes=[
    ('GENERAL NOTES', ['1. PRIVATE SINGLE-FAMILY ADU: accessibility is voluntary (no public accommodation, no covered multifamily dwelling). The curbless shower, the 36" doors and the blocking in the bath walls are the owner\'s choice.',
                       '2. Fire department access: as to the primary residence (C-101).', '3. The engineer of record (EOR) confirms all structure (S-001).',
                       '4. Dimensions: feet and inches; positions from K1, the SW corner of the block (S-101). Room sizes: finish to finish (bare block, 1/2" plywood on studs).',
                       '5. Floor: polished concrete slab throughout, also in the curbless shower (A-501).', '6. Nothing here is signed or sealed. Items marked EOR, AHJ, open or "confirm" are open.',
                       '7. Walls: block walls W, B, R, N, E, S; stud walls P-...: their names are on A-104.'])])
def g001(sh):
    sh.head(30, 34, 'ACCESSORY DWELLING UNIT')
    P = [('PROJECT DATA', ['New detached one-story accessory dwelling unit (ADU) on a lot with an existing single-family residence. 11910 Hood Landing Rd., Jacksonville, FL 32258.',
                           'Walls: 8" concrete block with a reinforced tie beam all round, foam and synthetic stucco (EIFS) outside. Gable roof, 4 in 12, on wood trusses, vaulted over the kitchen and living room. Slab on grade.',
                           'Zoning: RR-Acre, City of Jacksonville. Size authority: Reasonable Accommodation RA-26-01, approved 2026-06-10: up to 950 SF; personal to the applicants, does not run with the land (Ord. 656.112(f)).',
                           f"Floor area: {EIFS_SF:.1f} SF to the outside of the walls (EIFS); {m.AREAS['block']:.1f} SF to the outside block face.",
                           f"Highest point: the ridge, {fi(d.roof_top(d.RIDGE_X))} above the finished floor, {fi(d.roof_top(d.RIDGE_X) + d.FF_GRADE)} above the finished ground at the walls, about {fi(d.roof_top(d.RIDGE_X) + d.FF_GROUND, 1)} above today's.", 'All-electric: no fuel-burning appliance, no garage.']),
         ('CODE BASIS', ['Florida Building Code, 9th Edition (2026): Residential, Energy Conservation, Plumbing, Mechanical. ASCE 7-22. National Electrical Code 2023. Florida Fire Prevention Code, 9th Edition. No sprinklers required.',
                         'For the City, in three PDFs: architectural (G, A, P, M, E), structural (S), site (C).']),
         ('DESIGN CRITERIA', [f'Finished floor (FF): {fin(d.FF_GRADE)} above the finished ground at the walls, about {fin(d.FF_GROUND)} above today\'s; the surveyor\'s levels settle it (C-101). Wind speed, exposure, loads, soil: S-001 only, set by the EOR. Windows and outside door: impact rated. Energy: climate zone 2A, prescriptive (G-002).']),
         ('SCALE AND NORTH', [f"The scales are true on 22 x 17 paper; on 11 x 17 the sheets print at 64.7%: use the scale bars. PLAN NORTH is up on every sheet. True north is about {d.TRUE_N:.0f} degrees clockwise of it, by the survey's arrow (C-101)."]),
         ('PRODUCTS', ['Every product named in this set is an example that works. The contractor may propose equals. EVERY REPLACEMENT NEEDS THE OWNER\'S APPROVAL BEFORE IT IS ORDERED OR BUILT FOR.'])]
    y = sh.notes(30, 58, 500, 640, P)
    v = sh.view(60, 1060, 96)
    plan.skin(v)
    plan.block(v, w=.6)
    plan.openings(v)
    plan.studs(v, w=.3)
    plan.doors(v)
    plan.porch(v, w=.4)
    plan.names(v, size=8, bold=False, skip=('WATER HEATER', 'CLOSET', 'MASTER BATH', 'HALF BATH', 'LAUNDRY'))
    v.done()
    sh.head(30, 700, 'KEY PLAN', '1/8" = 1\'-0"; plan north up')
    sh.bar(60, 1100, 96, 10)
    sh.table(350, 712, 'BUILDING SUMMARY', ['ITEM', 'THIS BUILDING'], [
        ['Occupancy, type', 'R-3, one-family dwelling; V-B, no sprinklers'], ['Occupant load', f"{m.AREAS['inside']:.0f} SF / 200 = 5 people"], ['Floor live load', '40 psf; bedroom 30 psf'],
        ['Under roof, open', f"{m.AREAS['cover'] - EIFS_SF:.0f} SF: eaves, porch"], ['Conditioned space', f"{m.AREAS['inside']:.0f} SF, {round(m.VOLUME, -1):,.0f} cu ft"], ['Attic', 'vented; mineral wool batts, R-38'], ['Bedrooms, baths', '1 bedroom, 1 office; 1-1/2 baths']], widths=[96, 114])
    rows = [[k, SHEETS[k][4]] for k in ORDER]
    sh.table(590, 20, 'SHEET INDEX', ['NO.', 'SHEET'], rows, widths=[56, 484])
    if __debug__:
        assert y < 690, y


# ================================================================ G-002
@sheet('G-002', 'ENERGY CODE', 'The route, the limits, the air test', index='Energy code: route, limits, credits, air test', notes=[
    ('BEFORE THE PERMIT', ['The energy rater confirms this route and the credits, which are from the State\'s draft form, and issues the forms the City asks for.']),
    ('FOR THE CONTRACTOR', ['A measured airflow test of the ventilation, a programmable thermostat for each heat pump, an off switch for the hot water loop.']),
    ('NOT ON THIS SHEET', ['Roof and ceiling layers: A-301, S-502. Air barrier: A-301, A-303.'])])
def g002(sh):
    y = sh.notes(24, 24, 540, 700, [
        ('1. THE ROUTE: PRESCRIPTIVE', ['Climate zone 2, FBC-EC 9th Ed. (2026), R402.1. The house meets the limits of the table: R-38 over the ceiling, foam on the block, impact windows, heat pumps. ONE EXCEPTION: the edge of the ceiling insulation at the eaves, 6" to 16" wide, is thinner (4). It goes by the total UA of the whole house (R402.1.5); the rater shows it.']),
        ('2. CREDITS (R407)', ['10 are needed. The heat pumps give 13: 9 if each is at least 16.5 SEER2 and 8.2 HSPF2, as all three of M-102 are, 4 for having no ducts. Enough with the plain water heater.']),
        ('3. AIR TIGHTNESS', ['The barrier: the liquid coat on the block under the EIFS (A-301), the ceiling gypsum with its sealed joints, boxes and grilles (A-105), the tie beam between them, the window and door sealant (A-303).',
                             'EVERY TRADE: seal each hole in an outside wall to the liquid coat, round the sleeve and inside it, before the EIFS covers it. Seal every cable, pipe and duct through the ceiling and through the heads of the stud walls with foam or caulk before the insulation goes in.',
                             'BLOWER DOOR at the end: below 7 ACH50 (the limit); the aim is 3. A first test before the insulation finds the leaks while they can be reached.']),
        ('4. THE CEILING', [f"R-38 over all of it, {m.AREAS['inside']:.0f} SF: mineral wool batts in two layers that cross, R-15 (3-1/2\") between the lower chords, R-23 (5-1/2\") over them, 9\" in all. No blown-in fiber, no spray foam. The vault: the same, put in from below before its gypsum.",
                           'AT THE EAVES the batts thin out under the 1" air channel: full depth begins 6" inside of walls W and E, 16" under the vault; at the plate about R-20 is left.',
                           'Attic hatch: R-38 lid, gasket (A-105). Wall P-MID over the flat ceiling: R-23 and a board (S-502, detail 4); S gable: R-15. Porch and eaves: none.']),
        ('5. SLAB', ['Zone 2 asks for no slab insulation. The EIFS stops 6" over grade (termites): the slab\'s edge stays bare.'])])
    _, h = sh.table(590, 24, 'THE LIMITS', ['PART', 'LIMIT', 'THIS BUILDING', 'SHEET'], [
        ['Ceiling', 'R-38', 'R-38; thinner edge at the eaves by total UA', 'A-301, S-502'], ['Block walls', 'R-4, foam outside', 'R-5.7: 1-1/2" foam under the finish', 'A-301'], ['Windows, glass in doors', 'U-0.65 (impact rated), SHGC 0.25 on average', 'The same, as the most allowed', 'A-601'],
        ['Entry door', 'U-0.65', 'Foam core, no glass', 'A-601'], ['Air leakage', '7 ACH50', '7 at most, 3 is the aim', 'this sheet'], ['Heating', 'No electric resistance heat', 'Three heat pumps, no heat strips', 'M-102'], ['Ducts', 'R-8 in the attic', 'None for heating and cooling. Fresh air ducts R-8 under R-23 batts: THE RATER CONFIRMS R-8 before they are ordered; if not, R-13', 'M-101'],
        ['Fresh air', '24 cfm (32)', '40 cfm, balanced, through an ERV', 'M-101'], ['Water heater', 'UEF 0.93 at 50 gallons', 'Plain electric, the owner\'s: read it off the label', 'M-103'], ['Hot water loop', 'Pump on demand only', 'Push buttons; R-6 on hot and return', 'P-101'], ['Lights', '45 lm/W at least', 'All LED', 'E-102']], widths=[110, 140, 190, 100])
    gl = {}
    for o in d.OPENINGS:
        a = 3.1416 * 1.0 if o['kind'] == 'round' else o['w'] * o['h'] / 144
        gl.setdefault(o['wall'], []).append((o['mark'], a))
    rows = [[w, ', '.join(q[0] for q in v if q[0] != 'D1'), f"{sum(q[1] for q in v if q[0] != 'D1'):.0f}"] for w, v in sorted(gl.items())]
    tot = sum(q[1] for v in gl.values() for q in v if q[0] != 'D1')
    _, h2 = sh.table(590, 24 + h + 20, 'GLASS', ['WALL', 'WINDOWS', 'SF'], rows + [['Total', f"{100 * tot / m.AREAS['inside']:.0f}% of the conditioned floor", f'{tot:.0f}']], widths=[70, 380, 90])
    sh.notes(590, 24 + h + h2 + 50, 540, 300, [('SUN', [f'The large windows WV and WB face plan E: true {90 + d.TRUE_N:.0f} degrees, SE: morning sun, low, under the 14" eave. No tree shades them. The glass keeps 75% of the heat out; blinds are the owner\'s.'])])


# ================================================================ G-003
@sheet('G-003', 'CHECKS, SAMPLES, PAPERS', 'Provisions, abbreviations', index='Checks, samples, papers to send, provisions, abbreviations', notes=[
    ('PROVISIONS', ['Work that makes the house ready for more. Each one is part of the contract, built and tested with the rest, and due at move-in like every other part of the house. None is left out because nothing stands there yet.',
                    'Before the final payment owner and contractor look at them one by one, with the photographs of the open walls.']),
    ('CHECKS, SAMPLES, PAPERS', ['Tell the owner two working days before each check. Cover nothing before it has passed. The building department\'s inspections, and any the engineer asks for, come on top.', 'Samples and papers go to the owner. Order or build nothing they cover before the owner\'s OK in writing.'])])
def g003(sh):
    w = [148, 332, 100]
    _, h = sh.table(24, 24, 'CHECKS', ['WHEN', 'WHAT', 'SHEETS'], [
        ['Before the first footing trench', 'Trees fenced; roots cut by an arborist or by hand. Stakes and the mark for FF stand.', 'C-102, C-101'], ['Before the slab pour', 'Form boards checked by the owner\'s surveyor: setbacks, square, level, height. Call five working days ahead.', 'C-101, S-101'], ['Before the slab pour', 'Drains hold 10 ft of water, no air. Risers measured. The owner has confirmed P-104, the septic contractor the height at CO-1.', 'P-102, P-104'],
        ['Before the slab pour', 'Steel, dowels, sleeves, termite treatment, vapor retarder.', 'S-102, S-101'], ['The day after the pour', 'Slab flat and level; the wet cure has begun.', 'A-602'], ['Before each grout pour', 'Cells clean, bars in place and in the right cells, boxes and sleeves in the open ones.', 'S-301, S-302'],
        ['Before the beams are filled or poured', 'Bars, stirrups, shores, sleeves for the wires, bolts, ties at their marks.', 'S-302, S-502'], ['Before the roof plywood', 'Trusses braced, ties nailed, no truss cut.', 'S-201'], ['Before the other windows', 'Water test of the first window and of D1.', 'A-303'], ['Before the EIFS', 'Every hole in an outside wall sealed, the liquid coat whole.', 'G-002, A-301'],
        ['Before the insulation', 'First air test. Water lines hold their pressure. Photographs of every open wall, a tape in the picture.', 'G-002, P-101'], ['Before the gypsum of the vault', 'Both layers of batts full and tight, baffles open, ducts and wires done.', 'A-301, G-002'], ['Before wool and plywood', 'Framing, fireblocking, blocking. Rough inspections passed.', 'A-106, A-401'], ['Before the ceiling paint', 'Side light check: ridges and screws filled.', 'A-602'],
        ['Before the shower topping', 'Liner holds water for 24 hours.', 'A-501'], ['At the end', 'Air test that counts. ERV balanced, boost set.', 'G-002, M-101'], ['Before the final payment', 'Every fixture, appliance, alarm and breaker run with the owner present. The provisions, one by one.', 'A-603, E-103']], widths=w)
    y = 24 + h + 14
    _, hs = sh.table(24, y, 'SAMPLES', ['OF', 'SAMPLE, WHEN', 'SHEET'], [
        ['EIFS finish and color', '2 x 2 ft, before the EIFS', 'A-301'], ['Limewash and bath paint', 'On loose blocks and gypsum; 3 x 4 ft in the heater nook, before any paint', 'A-602'], ['Door paint', 'Painted piece, before the doors', 'A-602'], ['Floor: stain and polish', 'Before the pour the finisher shows a floor polished in the cream; then 3 x 3 ft in the closet, before the polish. Porch: 2 x 2 ft piece, float swirls, stain', 'A-602, A-302'], ['Ceiling paint', '2 x 2 ft beside the limewash of the same name', 'A-602'], ['Marble of the sills', 'One piece with its edge, sealed', 'A-601']], widths=w)
    low = y + hs
    _, h = sh.table(620, 24, 'PAPERS TO SEND', ['WHAT', 'BEFORE', 'SHEETS'], [
        ['Windows, entry door: Florida approvals with glass, design pressures, U, SHGC; rough openings', 'The first block', 'A-601'], ['Truss drawings, sealed by the truss maker\'s engineer', 'The beams', 'S-201'], ['EIFS: Florida approval over block; its maker accepts the flashing', 'Ordering', 'A-301, A-303'],
        ['Roof metal and underlayment: Florida approvals, warranty', 'Ordering', 'A-103'], ['Heat pumps: Manual J and S; rated SEER2 and HSPF2 of each pair', 'Ordering', 'M-102, G-002'], ['ERV: its maker accepts the short straight ducts at its ports', 'The ducts', 'M-101'], ['Data sheet of every fixture and appliance', 'The rough-in', 'A-603'], ['Concrete and grout mixes, steel', 'The slab pour', 'S-001'],
        ['Soil compaction tests; termite treatment certificate', 'The slab pour', 'S-101'], ['Reports: air test, ERV airflow', 'The final inspection', 'G-002'], ['Manuals, warranties, photographs, changes marked on a set of these sheets', 'The final payment', '-']], widths=[296, 116, 98])
    y = 24 + h + 14
    _, h = sh.table(620, y, 'PROVISIONS: IN THE CONTRACT, DUE AT MOVE-IN', ['NO.', 'BUILT NOW', 'SHEETS'], [[PROV_NO[k], *q] for k, q in PROVISIONS.items()], widths=[36, 376, 98])
    y = max(low, y + h) + 14
    A = [('ACH50', 'air changes per hour, blower door'), ('AFF', 'above finished floor'), ('AHJ', 'the building department'), ('BIB', 'hose bibb'), ('CO', 'cleanout (P); carbon monoxide (E)'), ('DP', 'design pressure'), ('EG, SR', 'exhaust, supply grille'), ('EIFS', 'synthetic stucco on foam'),
         ('ENT', 'flexible plastic conduit'), ('EOR', 'engineer of record'), ('ERV', 'fresh air unit'), ('FBC', 'Florida Building Code'), ('FF', 'finished floor'), ('FR', 'framing type (A-106)'), ('HB, MB', 'half bath, master bath'), ('HP', 'heat pump, inside unit'), ('KO', 'keep-out zone in the steel'), ('LH', 'left hand'),
         ('LS', 'line set'), ('NEC', 'electrical code'), ('OA, EA', 'outdoor, exhaust air'), ('ODU', 'outdoor unit'), ('OSTDS', 'septic system'), ('PB', 'data pull box'), ('PEX', 'plastic water pipe'), ('RA, SA', 'return, supply air'), ('SF', 'square feet'), ('SJ', 'slab joint'), ('WH', 'water heater')]
    n = 5
    k = (len(A) + n - 1) // n
    sh.table(24, y, 'ABBREVIATIONS', ['SHORT', 'MEANS'] * n, [[c for j in range(n) for c in (A[i + j * k] if i + j * k < len(A) else ('', ''))] for i in range(k)], widths=[56, 165.2] * n)


# ================================================================ G-004
@sheet('G-004', 'WORK BY THE OWNER', 'What is not in the contract', index='Work by the owner: what the contract leaves out', notes=[
    ('HOW TO BID', ['Not on this sheet: in the contract, supplied and installed by the contractor, the provisions of G-003 too. Price nothing listed here as the owner\'s, except setting and connecting what the owner supplies.', 'The models named in this set are examples; the owner approves equals first (G-001).', 'Questions on who does what: ask before bidding.'])])
def g004(sh):
    y = sh.notes(24, 24, 530, 620, [
        ('1. PLYWOOD, WOOD FINISH: BY THE OWNER', ['Supplies and puts up 1/2" plywood on the inside stud walls and over the raw edges of the closet openings (A-104), and the matte clear finish on all inside wood: plywood, the contractor\'s trim before it goes up, and the wood of (2); not the doors, which the contractor paints (A-602).',
                                                  'Starts when the rough framing, electrical, plumbing and mechanical inspections have passed. Done before doors, trim, sinks, toilets and covers go on. The walls are ' + fi(d.CEILING) + ' high: 9 or 10 ft sheets, or a strip over 8 ft ones.',
                                                  'The contractor sets boxes, pipes and door jambs for it, and does the shower walls, the heater panel, trim, ceilings, limewash and all other paint.',
                                                  'The plywood braces the tops of stud walls: up before the final inspection (S-502, detail 4).']),
        ('2. PINE STRIP, HOOD COVER, SHELVES: BY THE OWNER', ['Builds and puts up: the pine strip round the kitchen and living room; the cover over the hood\'s duct and the shelf on it (A-404); the linen shelves (A-401); the shelves in the office\'s niche (A-403); the closet\'s shelf and rod (A-104). After the paint, and when the hood\'s duct has been tested.',
                                                          'The contractor leaves the duct, the boxes and a clean wall for them, and puts the casings on both sides of the closet openings D7 and D8.']),
        ('3. LANDING AT THE PORCH: BY THE OWNER', ['Lays it before the final inspection, at the foot of the step: pavers 5\'-0" wide and 3\'-0" deep, N of the porch, in line with D1, on top of the ground, 4" to 6" in all, level. Nothing is dug there, for the sake of tree T6 (C-102). It takes the place of the raised strip.'])])
    sh.notes(24, y + 16, 530, 1100 - y, [
        ('FOR THE ITEMS THE OWNER BUYS', ['The contractor unloads, stores, installs, connects and tests them, except the wood of (1) and (2), the furniture and everything marked "Move-in" that only plugs in.',
                                         'Rough-in items: their data sheets come before the rough-in. The owner buys the exact model: check the sizes on the sheets against it before framing, piping and wiring.']),
        ('POWER, WATER, CLEANUP', ['The crew uses the residence\'s power, from an outlet with GFCI, and its water, from a hose, free of charge. No meter, no generator for the work.',
                                  'IN THE CONTRACT: toilet, dumpster, cleanup every day, and at the end repair of ruts and trenches and a restored lawn.']),
        ('AND EVERY BOX', ['Outlets, switches, lights: E-101, E-102. Data, alarms: E-103. The contractor marks each box, pipe and duct on the floor and photographs the open walls with a tape in the picture; the owner cuts from the photos. Never cover a box, valve or panel.'])])
    for words, k in ((r'ERV \(fresh air unit\)', 'ERV'), (r'Refrigerator', 'REF'), (r'Range, 24" induction', 'RANGE'), (r'Washer(?=, dryer)', 'WASHER'), (r'(?<=Washer, )dryer', 'DRYER'),
                     (r'(?<=Work tables )24 x 24', 'TBL24'), (r'60 x 24', 'TBL60'), (r'wire shelving', 'SHELVES'), (r'Kitchen sink(?= with)', 'KSINK')):
        sh.link(words, links.URL[k])
    _, h = sh.table(590, 24, 'THE OWNER BUYS', ['ITEM', 'SHEETS', 'ON THE SITE BY'], [
        ['Water heater', 'M-103', 'Rough-in'], ['ERV (fresh air unit)', 'M-101', 'Rough-in'], ['Range hood, 6" duct, 400 cfm at most, 24" wide', 'A-404, M-101', 'Rough-in'], ['Inside plywood, its fasteners, clear finish', 'this sheet', 'After the rough inspections'], ['Pine, plywood and hardware for (2)', 'A-404, A-401', 'After the paint'], ['Kitchen sink with its faucet', 'A-603, P-101', 'Finish; data sheet before the rough-in'],
        ['Paper holders, towel bars, hooks, mirrors', '-', 'After the plywood finish'], ['Refrigerator', 'A-404', 'Move-in'], ['Range, 24" induction', 'A-404, E-101', 'Move-in'], ['Washer, dryer, two pedestals', 'A-402', 'Move-in; dryer model before its hole is cored'],
        ['Work tables 24 x 24, 60 x 24; wire shelving, two', 'A-404', 'Move-in'], ['Router, network gear, television', 'E-103', 'Move-in'], ['Furniture, blinds', '-', 'Move-in']], widths=[270, 110, 160])
    y = 24 + h + 20
    _, h = sh.table(590, y, 'THE OWNER HIRES, OUTSIDE THE CONTRACT', ['WHO', 'FOR WHAT', 'WHEN', 'SHEETS'], [
        ['Arborist', 'First look at T1, T2 and T6, and at the landing by the porch, over T6\'s roots', 'Before the permit', 'C-102'],
        ['Tree company', 'Dead oak T4 down, its stump ground', 'Before the contract starts', 'C-102'],
        ['Surveyor, Florida licensed', 'Boundary, trees, ground levels; stakes and the mark for FF; form boards; final survey', 'First visit before the permit; then when the contractor calls, five working days ahead', 'C-101'],
        ['Septic contractor, Florida licensed', 'Evaluation, design, health department permit, tank, drainfield, and the sewer from the cleanout CO-1 on', 'Its permit and the height at CO-1 before the slab drains are laid', 'C-101, X-4'],
        ['Engineer (EOR), energy rater', 'Sealed structural sheets; energy forms, Manual J and S', 'Before the permit', 'S-001, G-002']], widths=[120, 196, 154, 70])
    sh.table(590, y + h + 20, 'OPENINGS TO LEAVE IN THE PLYWOOD', ['FOR', 'WHERE', 'CENTER AFF', 'SIZE, IN.', 'SHEET'], [
        ['Main water shutoff: panel, screwed', 'P-BED, closet, S end', '2\'-0"', '12 x 16', 'P-101'], ['Data pull box PB', 'P-NIC, back of the office\'s niche', '1\'-4"', '12 x 12', 'E-103'], ['Washer box', 'P-LAU, laundry', '4\'-0"', '10 x 9', 'A-402'],
        ['Dryer air T-3', 'P-MID, over D3, both faces', fi(sv.T3['z']), f"{sv.T3['w']:.0f} x {sv.T3['h']:.0f}", 'A-402'], ['Electrical panel', 'P-MID, living room', 'E-101', 'Its trim', 'E-101'], ['Water stops, drain arms', 'Both bath sinks, both toilets, behind the refrigerator', 'P-101', 'Under the covers', 'A-403'],
        ['Fresh air SR-1, SR-2, SR-3', 'P-SIDE, office; P-BED, bedroom; P-MID, W of D4', fi(sv.PORT_Z, 4), f'{sv.GRILLE[0]:.0f} x {sv.GRILLE[1]:.0f}', 'M-101'], ['Exhaust EG-2', 'P-WET, master bath, over the sink', fi(sv.RA_Z, 8), f'{sv.GRILLE[0]:.0f} x {sv.GRILLE[1]:.0f}', 'M-101']], widths=[150, 180, 76, 72, 62])
