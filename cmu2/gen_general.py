"""G-002, work and purchases by the owner; G-003, energy code; G-004, checks, samples, papers, abbreviations; A-602, finish schedule (sheet review, 2026-12-27)."""
import re

import fitz

import design as d
import gen_sheets as gs
from cmu2_model import Model, fmt_fi
from titleblock import (LIMEWASH_SAMPLES, OWNER_PLYWOOD, U, limewash_links, limewash_spec, link_words, new_sheet,
                        notes_block, table_block)

FILE = 'cmu2/gen_general.py'

# What the owner buys (owner, 2026-12-27, WHO-SUPPLIES.md); the contractor buys all the rest.
# (item, sheets, on the site by)
OWNER_SUPPLIES = [
    ('Water heater', 'M-103', 'Rough-in'),
    ('ERV (fresh air unit)', 'M-101', 'Rough-in'),
    ('Range hood, 6" duct, 400 cfm at most', 'E-101, M-101', 'Rough-in'),
    ('Inside plywood, its fasteners and matte clear finish', 'this sheet', 'After the rough inspections'),
    ('Paper holders, towel bars, hooks', '-', 'After the plywood finish'),
    ('Mirrors, framed: the owner hangs them', 'A-401', 'After move-in'),
    ('Refrigerator', 'P-101, M-103', 'Move-in'),
    ('Range, 24" induction', 'E-101', 'Move-in'),
    ('Washer, dryer, two pedestals; models may vary', 'A-402', 'Move-in; dryer model before its vent hole is cored'),
    ('Work tables 24 x 24 and 60 x 24, wire shelving 60 x 18 x 96', '-', 'Move-in'),
    ('Router, network gear, TV', 'E-103', 'Move-in'),
    ('Ice maker, 24", under the kitchen counter; models may vary', 'P-101, P-102, E-101', 'Later, or never'),
    ('Grab bars (blocking now)', 'A-401', 'Later'),
    ('LED strips, their channels, supplies and controllers', 'E-102', 'After move-in'),
    ('Furniture, blinds', '-', 'Move-in')]


def plywood_openings():
    """G-002: (what, where, center above the floor, size, sheet): every hole the owner's plywood needs, but the boxes'."""
    z, t3 = gs.fmt_fi, d.T3
    a = d.BIBB_LINE['panel']
    s0, s1, z0, z1, _dp = gs.PHE_BOX
    off, hall, kit, hbe = 'Office / laundry wall', 'Laundry / half bath wall', 'Laundry / kitchen wall', 'Half bath / bedroom wall'
    return [
        ('Main water shutoff: panel, screwed', 'Closet face, by wall S2', z(SHUTOFF_PANEL[1]), f'{SHUTOFF_PANEL[0]:g} x {SHUTOFF_PANEL[0]:g}', 'P-101'),
        ('Rinse station shutoff: access door', 'Half bath, S wall beside the toilet', z((a[2] + a[3]) / 2), f'{a[1] - a[0]:g} x {a[3] - a[2]:g}', 'P-103'),
        ('Condensate air gap box', f'{hbe}, half bath face, low', 'A-403', '4 x 6', 'A-403'),
        ('Data pull box PB', f'{hbe}, bedroom face', z(gs.HBE_PB_Z), f'{gs.DATA_PB_W:g} x {gs.DATA_PB_W:g}', 'E-103'),
        ('Washer box', f'{hall}, laundry face', z((z0 + z1) / 2), f'{s1 - s0:g} x {z1 - z0:g}', 'A-403'),
        ('Office supply register SR-1', f'{hall}, office end', z(gs.PHE_SA_Z), '4 round', 'M-101'),
        ('Grilles T-1, T-2: 6" duct', f'{off}; {kit}; both faces', z(d.XFER['z']), f'{d.XFER["dia"]:g} round', 'M-101'),
        ('Grille T-3', f'{kit}, over D4, both faces', z(t3['z']), f'{t3["w"]:g} x {t3["h"]:g}', 'M-101'),
        ('Electrical panel', 'Living / bedroom wall, living face', 'E-101', 'Its trim', 'E-101'),
        ('Wall niche', 'Laundry / kitchen wall, living face, E of D5', 'A-403', 'A-403', 'A-403'),
        ('Heat pump heads: pipes, cable', 'Behind each head', 'M-102', 'By the maker', 'M-102'),
        ('Water stops, drain arms', 'Half bath sink, both toilets', 'P-101, P-102', 'Under the cover plates', 'P-101')]


SHUTOFF_PANEL = (12.0, 24.0)         # main shutoff's panel, square; its center AFF (sheet review 2, 2026-12-28)


def write_owner(m: Model, doc, sheet_of):
    """G-002: what the owner does, buys and has put off, on one page for the bidders."""
    sh = new_sheet(doc, gs.fields('G-002', sheet_of, 'WORK BY THE OWNER', 'What is not in the contract',
                                  scale='None', file=FILE), notes=[
        ('HOW TO BID', [
            'Not on this sheet: in the contract, supplied and installed by the contractor.',
            'Price nothing listed here as the owner\'s, except setting and connecting what the owner supplies.',
            'The models named in this set are examples. Equivalents are welcome; the owner approves each one first (G-001).',
            'Questions on who does what: ask before bidding.'])])
    assert not sh['overflow'], sh['overflow']
    page, pen, dr = sh['page'], sh['pen'], sh['draw']
    g = 14 * U
    colw = (dr.width - 3 * g) / 2
    out = {}
    foot = 0.0
    for i, secs in enumerate((
            [('1. PLYWOOD AND WOOD FINISH: BY THE OWNER', OWNER_PLYWOOD),
            ('2. CLOSET OPENINGS D7, D8', [
                f'Owner: {gs.fin(d.CLOSET_STRIP)} plywood strips on their raw edges, screwed, not glued. Contractor: casings on both sides (A-104).'])], [
            ('3. LED STRIPS: BY THE OWNER', [
                'After the certificate of occupancy.',
                'Contractor: coves and the half bath ledge with flat, clear tops (A-105), and the five switched outlets over them (E-102).']),
            ('4. PUT OFF: NOT IN THE CONTRACT', [
                'The contract holds only what makes each possible later.',
                'Motors for the high windows HW1 to HW3: hand cranks now; empty boxes and one cable (E-102).',
                'Closet doors: open now, framed for standard 5\'-0" pairs (A-104).',
                'Grab bars: blocking and grouted cells now (A-401, S-302).',
                'Fan in the master bath: a duct over wall BD, capped at both ends, two empty boxes and a cable now (M-101, E-102).',
                'Heat pump water heater: the plain one now; two framed openings for its ducts (M-103).',
                'Solar panels: loads only (S-001), roof rules (A-103).',
                'Pipe from the downspout to the bamboo grove: a splash block now (C-101).'])])):
        x = dr.x0 + g + i * (colw + g)
        rest = notes_block(pen, fitz.Rect(x, dr.y0 + g, x + colw, dr.y1 - g), list(secs), size=9, out=out)
        assert not rest, rest
        foot = max(foot, out['y'])
    x, y = dr.x0 + g, foot + 24 * U
    w, h = table_block(pen, x, y, 'THE OWNER BUYS', ('ITEM', 'SHEETS', 'ON THE SITE BY'), OWNER_SUPPLIES)
    assert x + w < dr.x1 - 150 * U and y + h < dr.y1 - g, (x + w, dr.x1, y + h)
    rest = notes_block(pen, fitz.Rect(x + w + g, y - 10 * U, dr.x1 - g, dr.y1 - g), [
        ('FOR THESE ITEMS', [
            'The contractor unloads, stores, installs, connects and tests them, except the plywood and its finish, the LED strips, '
            'the furniture and everything marked "Later" or "Move-in" that only plugs in.',
            'Ice maker: the contractor leaves its cold stop, outlet and the air gap for its drain ready.',
            'Rough-in items: their data sheets come before the rough-in. The owner buys the exact model, so check the '
            'sizes on the sheets against it before framing, piping and wiring.',
            'Every appliance position, box and pipe on the sheets fits the models drawn.'])], size=9, out=out)
    assert not rest, rest
    y2 = max(y + h, out['y']) + 22 * U
    w2, h2 = table_block(pen, x, y2, 'OPENINGS TO LEAVE IN THE PLYWOOD', ('FOR', 'WHERE', 'CENTER AFF', 'SIZE, IN.', 'SHEET'),
                         plywood_openings())
    assert y2 + h2 < dr.y1 - g and x + w2 < dr.x1 - 120 * U, (y2 + h2, dr.y1, x + w2, dr.x1)
    rest = notes_block(pen, fitz.Rect(x + w2 + g, y2 - 10 * U, dr.x1 - g, dr.y1 - g), [
        ('AND EVERY BOX', [
            'Outlets, switches, lights: heights on E-102. Data, alarms: E-103.',
            'The contractor marks each box, pipe and duct on the floor and photographs the open walls with a tape in the picture; the '
            'owner cuts from the photos.',
            'Never cover a box, valve or panel.'])], size=9)
    assert not rest, rest
    return sh


def energy_rows():
    """G-003: (part, the code's limit, this building, sheet): the prescriptive limits, climate zone 2."""
    e = d.ENERGY
    return [
        ('Roof', f'R-38, or R-{d.ROOF_R} by the exception', f'R-{d.ROOF_R}: {gs.fin(d.ROOF_FOAM)} open-cell foam under the plywood', 'S-201'),
        ('Block walls', 'R-4, foam outside', f'R-{d.INSUL_T * 3.8:.1f}: {gs.fin(d.INSUL_T)} EPS under the EIFS', 'A-301'),
        ('Windows, glass in doors', f'U-{e["win_u"]:g} (impact rated), SHGC {e["win_shgc"]:g} on average', 'The same, as the most allowed', 'A-601'),
        ('Heating', 'No electric resistance heat', 'Three heat pumps, no heat strips', 'M-102'),
        ('Ducts', '-', 'None for heating and cooling; the ERV\'s are all indoors', 'M-101'),
        ('Water heater', 'UEF 0.93 at 50 gallons', 'Plain electric, the owner\'s: read it off the label', 'M-103'),
        ('Hot water loop', 'Pump on demand only, R403.5.1.1', 'Pump started on demand; R-6 on hot and return', 'P-101'),
        ('Lights', '45 lm/W at least, R404.1', 'All LED', 'E-102')]


def write_energy(m: Model, doc, sheet_of):
    """G-003: how the house meets the energy code: the route of the R-20 roof, its credits, the air tests,
    and the R-39 roof if that route fails.  S-201 has the roof's layers only."""
    e, f, cr = d.ENERGY, d.ROOF_R39, d.ENERGY['credits']
    sh = new_sheet(doc, gs.fields('G-003', sheet_of, 'ENERGY CODE', 'The route, the air tests, the other roof',
                                  scale='None', file=FILE), notes=[
        ('BEFORE THE PERMIT', [
            'The energy rater confirms this route and the credits, which are from the State\'s draft form, and issues the '
            'forms the City asks for.']),
        ('ALSO NEW IN 2026', [
            'For the contractor: a measured airflow test of the ventilation, a programmable thermostat for each heat pump, '
            'an off switch for the hot water loop.']),
        ('NOT ON THIS SHEET', ['Roof layers S-201. Air barrier A-301. The structural side of the R-39 roof: S-502 detail 3.'])])
    assert not sh['overflow'], sh['overflow']
    pen, dr = sh['pen'], sh['draw']
    g = 14 * U
    colw = (dr.width - 3 * g) / 2
    out, foot = {}, 0.0
    for i, secs in enumerate((
            [(f'1. THE ROUTE: PRESCRIPTIVE, WITH THE R-{d.ROOF_R} ROOF', [
                'Climate zone 2, FBC-EC 9th Ed. (2026). R-38 is the usual minimum. R402.1, '
                f'Exception 3 (Florida Statute 553.9065) takes R-{d.ROOF_R} foam if ALL FOUR hold:',
                f'1. Blower door BELOW {e["ach50"]:g} ACH50 (usual: 7).',
                '2. Balanced ventilation: the ERV, tested and balanced (M-101).',
                '3. Gypsum ceiling under every rafter (S-201).',
                '4. Heating, cooling and ventilation units and all ducts indoors: they are (M-101, M-102).']),
             ('2. CREDITS (R407)', [
                f'{e["need"]} are needed. The heat pumps give {sum(cr.values())}: {cr["heat_pump"]} if they are at least '
                f'{e["seer2"]:g} SEER2 and {e["hspf2"]:g} HSPF2, {cr["ductless"]} for having no ducts (M-102). Enough '
                'with the plain water heater.'])],
            [('3. AIR TIGHTNESS', [
                'The barrier: the liquid coat on the block under the EIFS (A-301), the foam under the whole roof and down to '
                'the blocks over the walls (S-502), the window and door sealant (A-601).',
                'EVERY TRADE: seal each hole in an outside wall to that coat, round the sleeve and inside it, before the EIFS '
                'covers it. One open sleeve can fail the test.',
                'DATA CONDUITS TO THE EAVES (E-103): four go through the 2x10 blocks over the outside walls. Seal each to its block all round, on both '
                'sides, before the foam. Plug the inside of each with duct seal round the cable, at the cove end and in the soffit box, before '
                'the first air test. After any new cable, plug it again.',
                'AIR TEST TWICE: 1. before the gypsum and before the metal roof, windows and foam in; 2. at the end, the one that '
                f'counts. Both below {e["ach50"]:g} ACH50.']),
             ('4. IF THAT FAILS: THE R-39 ROOF', [
                f'Same rafters. R-{f["batt"]} batts between them, tight to the plywood, in place of the foam, and a {f["base"]:g}" '
                f'insulated nail base (R-{f["base_r"]:.0f}) over it, under the metal. R-39 meets R-38 with no exception '
                f'(FBC-R R806.5 allows it unvented). The roof top rises {f["rise"]:g}". S-502 detail 3.',
                'Use it if the building department or the rater refuses the exception, or doubts the blower door result. '
                'DECIDE BEFORE THE METAL ROOF GOES ON.',
                'BIDDERS: price it as an alternate, added to the bid, with the foam taken out. It is the only alternate asked for.',
                f'If only the last air test fails: seal and test again. Last resort, from inside: {gs.fin(f["inside"])} of '
                f'closed-cell foam under the R-{d.ROOF_R}, about R-44.'])])):
        x = dr.x0 + g + i * (colw + g)
        rest = notes_block(pen, fitz.Rect(x, dr.y0 + g, x + colw, dr.y1 - g), list(secs), size=9, out=out)
        assert not rest, rest
        foot = max(foot, out['y'])
    w, h = table_block(pen, dr.x0 + g, foot + 24 * U, 'THE OTHER LIMITS', ('PART', 'LIMIT', 'THIS BUILDING', 'SHEET'),
                       energy_rows())
    assert w <= dr.width - 2 * g and foot + 24 * U + h < dr.y1 - g, (w, foot, h)
    return sh


# G-004 (sheet review 2, 2026-12-28): what S-001's STOP AND CHECK does not list, in the order of the work
CHECKS = [
    ('Before the slab pour', 'Drains hold 10 ft of water; no air test on plastic pipe. The owner has confirmed the drain plan.', 'P-102, P-104'),
    ('Before the slab pour', 'Survey of the form boards: setbacks.', 'C-101'),
    ('The day after the pour', 'Slab flat and level; the wet cure has begun.', 'A-602'),
    ('Before the other windows', 'Water test of the first window and of D1.', 'A-303'),
    ('Before the EIFS', 'Every hole in an outside wall sealed, the liquid coat whole.', 'G-003, A-301'),
    ('Before the metal roof', 'First air test, below the limit.', 'G-003'),
    ('Before coves and walls close', 'Water lines hold their pressure test. Photos of every open wall, with a tape in the picture.', 'P-101, A-105'),
    ('Before wool and plywood', 'Framing, fireblocking, blocking for bars and sinks. Rough inspections passed.', 'A-106, A-401'),
    ('Before the ceiling paint', 'Side light check of the ceilings: ridges and screws filled.', 'A-602'),
    ('Before the shower topping', 'Liner holds water for 24 hours.', 'A-501'),
    ('At the end', 'Second air test, the one that counts. Airflow of the ERV measured and balanced.', 'G-003, M-101'),
    ('Before the final payment', 'Every fixture, appliance, alarm and breaker run with the owner present.', 'A-603, E-103')]
SAMPLES = [
    ('EIFS finish and color', '2 x 2 ft', 'Before the EIFS', 'A-301'),
    ('Limewash and bath paint', 'On loose blocks and gypsum; 3 x 4 ft in the heater alcove', 'Before any paint', 'A-602'),
    ('Door paint, inside and outside doors', 'Painted piece', 'Before the doors', 'A-602'),
    ('Floor stain and polish', '3 x 3 ft in the closet', 'Before the polish', 'A-602')]
PAPERS = [
    ('Windows, outside doors: Florida approvals with their glass, design pressures, U, SHGC', 'Ordering', 'A-601'),
    ('Rough openings from the window and door makers', 'The first block', 'A-601'),
    ('EIFS: Florida approval over block; its maker accepts the flashing', 'Ordering', 'A-301, A-303'),
    ('Roof metal and underlayment: Florida approvals; warranty for this address', 'Ordering', 'A-103, A-303'),
    ('Heat pumps: rated SEER2 and HSPF2 of each pair', 'Ordering', 'M-102, G-003'),
    ('Data sheet of every fixture and appliance', 'The rough-in', 'A-603'),
    ('Concrete and grout mixes, steel', 'The slab pour', 'S-001'),
    ('Soil compaction tests; termite treatment certificate', 'The slab pour', 'S-101'),
    ('Reports: both air tests, ERV airflow', 'The final inspection', 'G-003'),
    ('Manuals, warranties, the photos, changes marked on a set of these sheets', 'The final payment', '-')]
ABBREV = {
    'AFF': 'above finished floor', 'AFCI': 'arc fault breaker', 'AHJ': 'the building department', 'BIB': 'hose bibb', 'CIP': 'cast in place',
    'CMU': 'concrete block', 'CO': 'cleanout (P); carbon monoxide (E)', 'DF': 'breaker with AFCI and GFCI', 'DP': 'design pressure', 'DWV': 'drain, waste, vent',
    'EG, SR, T': 'exhaust, supply, transfer grille', 'EIFS': 'synthetic stucco on foam', 'EMT': 'thin steel conduit',
    'EOR': 'engineer of record', 'EPS': 'white foam board', 'ERV': 'fresh air unit', 'FBC': 'Florida Building Code', 'FF': 'finished floor',
    'GFCI': 'ground fault protection', 'HB': 'half bath', 'HW': 'high window', 'KO': 'keep-out zone in the steel',
    'LH, RH': 'left, right hand', 'LS': 'line set', 'LV': 'low voltage; in wall names, living', 'MB': 'master bath', 'MO': 'masonry opening', 'NEC': 'electrical code',
    'OA, SA, RA, EA': 'outdoor, supply, return, exhaust air', 'ODU': 'outdoor unit', 'PB': 'data pull box', 'PEX': 'plastic water pipe',
    'PRV': 'pressure reducing valve', 'PT': 'pressure treated', 'REF': 'refrigerator', 'RO': 'rough opening', 'SF': 'square feet',
    'SG': 'safety glass', 'SM': 'surface mounted', 'TB': 'tie beam', 'TBL': 'work table', 'TR': 'tamper resistant', 'U/G': 'underground',
    'U/S': 'underside', 'VD': 'balancing damper', 'WH': 'water heater'}


def write_checks(m: Model, doc, sheet_of):
    """G-004: checks after S-001's, samples, papers to send, abbreviations."""
    from gen_build import wrap_table
    sh = new_sheet(doc, gs.fields('G-004', sheet_of, 'CHECKS, SAMPLES, PAPERS', 'And the abbreviations',
                                  scale='None', file=FILE), notes=[
        ('HOW TO USE IT', [
            'Tell the owner two working days before each check. Cover nothing before it has passed.',
            'The steel, block, concrete and roof frame have their own list: STOP AND CHECK on S-001.',
            'The building department\'s inspections, and any the engineer asks for, come on top.',
            'Samples and papers go to the owner. Order or build nothing they cover before the owner\'s OK in writing.']),
        ('WALL NAMES', [
            'Block walls: W, N, E, S2 and so on, on A-102. Stud walls: P- and a name, on A-104. Windows W and HW, doors D: A-601.',
            'North on these sheets is PLAN N (G-001).'])])
    assert not sh['overflow'], sh['overflow']
    pen, dr = sh['pen'], sh['draw']
    g = 12 * U
    colw = (dr.width - 3 * g) / 2
    x1, x2, y = dr.x0 + g, dr.x0 + 2 * g + colw, dr.y0 + g + 2 * U
    fr = lambda *f: [colw * k for k in f]
    _w, h1 = wrap_table(pen, x1, y, 'CHECKS', ('WHEN', 'WHAT', 'SHEETS'), CHECKS, fr(0.27, 0.53, 0.20))
    _w, h2 = wrap_table(pen, x2, y, 'SAMPLES FOR THE OWNER\'S OK', ('OF', 'SAMPLE', 'WHEN', 'SHEET'), SAMPLES, fr(0.27, 0.36, 0.23, 0.14))
    y3 = y + h2 + 24 * U
    _w, h3 = wrap_table(pen, x2, y3, 'PAPERS TO SEND', ('WHAT', 'BEFORE', 'SHEETS'), PAPERS, fr(0.56, 0.24, 0.20))
    ya = max(y + h1, y3 + h3) + 24 * U
    items, n = list(ABBREV.items()), 3
    k = -(-len(items) // n)
    cw = (dr.width - 2 * g - (n - 1) * g) / n
    pen.text((x1, ya), 'ABBREVIATIONS', 9, 'tbb')
    ya += 5 * U
    for i in range(n):
        _w, h = table_block(pen, dr.x0 + g + i * (cw + g), ya, '', ('SHORT', 'MEANS'), items[i * k:(i + 1) * k], width=cw,
                            spacing=1.4)
        assert ya + h < dr.y1 - 6 * U and _w < cw + 0.5, (ya + h, dr.y1, _w, cw)
    return sh


def finish_rows():
    """A-602: (room, floor, block walls, stud walls, block above a cove, ceiling)."""
    q, hi = d.LIMEWASH['color'], d.LIMEWASH_HIGH['color']
    slab, lw, ply, clg = 'Polished, stained', f'Limewash, {q}', 'Plywood, clear', f'Limewash, {hi}'
    up = f'{hi}, {fmt_fi(d.LEVEL_COVE[1])} up'
    return [
        ('Kitchen', slab, f'{lw}; W wall sealed', f'{ply}; {d.LIMEWASH_HIGH["wood"]} high: {hi}', up, clg),
        ('Living', slab, lw, ply, up, clg),
        ('Bedroom', slab, lw, ply, f'{hi}, top 1\'-0"', clg),
        ('Closet', slab, lw, ply, '-', clg),
        ('Office', slab, lw, ply, '-', clg),
        ('Laundry', slab, lw, ply, '-', clg),
        ('Half bath', slab, lw, ply, '-', clg),
        ('Master bath', slab, f'Bath paint, {q}', ply, '-', f'Bath paint, {hi}'),
        ('Shower', 'Polished, stained (A-501)', 'Tile; above it bath paint, ' + hi, 'Tile; above it bath paint, ' + hi, '-', f'Bath paint, {hi}'),
        ('Water heater alcove', slab, 'Bare; paint samples', 'Panel: plywood, clear', '-', 'Gypsum, no paint')]


def door_paint_spec():
    """The paint of all doors, on A-602: one color (inside doors: owner, 2026-12-28, CMU2-27)."""
    p = d.DOOR_PAINT
    return ('DOORS, INSIDE AND OUTSIDE', [
        f'D1 to D6 with frames, slab of D9: all faces, all edges. {p["finish"].upper()}, washable, matched to the dry color card of James '
        f'Alexander {p["color"].upper()}. NOT LIMEWASH.',
        f'Clean, scuff, 1 coat bonding primer ({p["primer"]} or equal), 2 coats {p["name"]} or equal. '
        'Raw MDF edges: seal them first.',
        'No paint on glass, gaskets, hinges, locks.'])


# the painted ceilings (owner, 2026-12-28: level 4 and a check in side light, not the skim coat of level 5)
CEILING_SPEC = [
    'Every painted ceiling: level 4 (GA-214). Joints taped, three coats, sanded smooth. No texture.',
    'SIDE LIGHT CHECK in the kitchen, living room, bedroom and half bath, where light from the coves will run along the ceiling:',
    '1. White sealing primer on, dry.',
    '2. Hold a bright work light at cove height, shining along the ceiling. Mark every ridge, dip and screw that shows.',
    '3. Fill, sand, seal those spots again. Look once more.',
    '4. Only then the white Lime-Prep and the limewash.']


def write_finishes(m: Model, doc, sheet_of):
    """A-602: the finishes room by room, every paint and its samples."""
    e = d.EIFS_COLOR
    sh = new_sheet(doc, gs.fields('A-602', sheet_of, 'FINISH SCHEDULE', 'Room by room; paints; the polished floor',
                                  scale='As noted', file=FILE), notes=[
        ('ELSEWHERE', [
            'Shower tile, its mortar and board: A-401. Shower floor: A-501.',
            'EIFS and its color: A-301. Roof metal, soffit boards: A-103.',
            'Inside plywood, clear finish on all wood but doors: by the owner, G-002. Under paint on P-WH and chase (M-103): stain-blocking primer, Lime-Prep.',
            'Order of work: paint, then plywood, then doors, trim, sinks, toilets and covers.']),
        ('FLOOR', ['The slab, stained, polished and sealed, in every room: joints, curing, stain and polish at the bottom of this sheet. '
                   'Entry and notch slabs: broom finish (S-101).']),
        ('BASEBOARD', ['NONE, in any room.']),
        ('CEILING: GYPSUM, LEVEL 4', CEILING_SPEC)])
    assert not sh['overflow'], sh['overflow']
    page, pen, dr = sh['page'], sh['pen'], sh['draw']
    g = 14 * U
    w, h = table_block(pen, dr.x0 + g, dr.y0 + g + 2 * U, 'FINISHES', (
        'ROOM', 'FLOOR', 'BLOCK WALLS', 'STUD WALLS', 'BLOCK HIGH UP', 'CEILING'), finish_rows(), width=dr.width - 2 * g)
    assert w <= dr.width - 2 * g + 0.5, (w, dr.width)
    y = dr.y0 + g + h + 18 * U
    colw = (dr.width - 2 * g - 2 * 12 * U) / 3
    lw = limewash_spec()
    for row in ((('LIMEWASH: WHERE, WHICH COLOR', lw[:2]), ('LIMEWASH: HOW', lw[4:]), ('MASTER BATH', lw[2:4])),
                (('PAINT SAMPLES', LIMEWASH_SAMPLES), door_paint_spec(), ('SOFFITS (A-103), DOWNSPOUT (A-302)', [
                    'Soffits: prime cut edges; seal the joints and the line at the EIFS. '
                    f'2 coats of exterior acrylic, to match the EIFS color, "{e["color"]}" (A-301).',
                    'Downspout: 2 coats of acrylic latex in the same color.']))):
        foot = y
        for i, sec in enumerate(row):
            x, out = dr.x0 + g + i * (colw + 12 * U), {}
            rest = notes_block(pen, fitz.Rect(x, y, x + colw, dr.y1 - g), [sec], size=9, out=out)
            assert not rest, rest
            foot = max(foot, out['y'])
        y = foot + 14 * U
    import gen_build
    gen_build.draw_floor(sh, m, fitz.Rect(dr.x0 + g, y + 4 * U, dr.x1 - g, dr.y1 - g))
    limewash_links(page)
    for pat, url in ((re.escape(d.DOOR_PAINT['name']), d.DOOR_PAINT['url']),
                     (d.DOOR_PAINT['color'].upper(), d.DOOR_PAINT['color_url'])):
        assert link_words(page, [pat], url, underline=True), pat
    return sh
