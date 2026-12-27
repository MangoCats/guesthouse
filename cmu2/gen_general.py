"""G-002, work and purchases by the owner; A-602, finish schedule (sheet review, 2026-12-27)."""
import re

import fitz

import design as d
import gen_sheets as gs
from cmu2_model import Model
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
    ('Mirrors, paper holders, towel bars, hooks', '-', 'After the plywood finish'),
    ('Refrigerator', 'P-101, M-103', 'Move-in'),
    ('Range, 24" induction', 'E-101', 'Move-in'),
    ('Washer, dryer, two pedestals; models may vary', 'A-402', 'Move-in; dryer model before its vent hole is cored'),
    ('Work tables 24 x 24 and 60 x 24, wire shelving 60 x 18 x 96', '-', 'Move-in'),
    ('Router, network gear, TV', 'E-103', 'Move-in'),
    ('Machine under the 30" kitchen counter, and its air gap', 'P-101, E-101', 'Later, or never'),
    ('Grab bars (blocking now)', 'A-401', 'Later'),
    ('LED strips and ledges', 'E-102', 'After move-in'),
    ('Furniture, blinds', '-', 'Move-in')]


def write_owner(m: Model, doc, sheet_of):
    """G-002: what the owner does, buys and has put off, on one page for the bidders."""
    sh = new_sheet(doc, gs.fields('G-002', sheet_of, 'WORK BY THE OWNER', 'What is not in the contract',
                                  scale='None', file=FILE), notes=[
        ('HOW TO BID', [
            'Not on this sheet: in the contract, supplied and installed by the contractor.',
            'Price nothing listed here as the owner\'s, except setting and connecting what the owner supplies.',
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
                'Grab bars: blocking and grouted cells now (A-401).',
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
            'The contractor unloads, stores, installs, connects and tests them, except the plywood and its finish, the LED strips and '
            'the furniture.',
            'Rough-in items: their data sheets come before the rough-in. The owner buys the exact model, so check the '
            'sizes on the sheets against it before framing, piping and wiring.',
            'Every appliance position, box and pipe on the sheets fits the models drawn.'])], size=9)
    assert not rest, rest
    return sh


def finish_rows():
    """A-602: (room, floor, block walls, stud walls, block above a cove, ceiling)."""
    q, hi = d.LIMEWASH['color'], d.LIMEWASH_HIGH['color']
    slab, lw, ply, up, clg = 'Polished slab', f'Limewash, {q}', 'Plywood, clear', f'Limewash, {hi}', f'Limewash, {hi}'
    return [
        ('Kitchen', slab, f'{lw}; W wall sealed', ply, up, clg),
        ('Living', slab, lw, ply, up, clg),
        ('Bedroom', slab, lw, ply, up, clg),
        ('Closet', slab, lw, ply, '-', clg),
        ('Office', slab, lw, ply, '-', clg),
        ('Laundry', slab, lw, ply, '-', clg),
        ('Half bath', slab, lw, ply, '-', clg),
        ('Master bath', slab, f'Bath paint, {q}', ply, '-', f'Bath paint, {hi}'),
        ('Shower', 'Polished topping (A-501)', 'Tile; above it bath paint, ' + hi, 'Tile; above it bath paint, ' + hi, '-', f'Bath paint, {hi}'),
        ('Water heater alcove', slab, 'Bare; paint samples', 'Panel: plywood, clear', '-', 'Gypsum, no paint')]


def door_paint_spec():
    """The paint of both outside doors, on A-602."""
    p = d.DOOR_PAINT
    return ('OUTSIDE DOORS D1, D2-OE', [
        f'Both faces, all edges and the frames. {p["finish"].upper()}, washable, matched to the dry color card of James '
        f'Alexander {p["color"].upper()}. NOT LIMEWASH.',
        f'Clean, scuff, 1 coat bonding primer ({p["primer"]} or equal), 2 coats {p["name"]} or equal.',
        'Owner\'s OK on a painted sample first. Door maker to OK the dark color. No paint on glass, gaskets, hinges, locks.'])


def write_finishes(m: Model, doc, sheet_of):
    """A-602: the finishes room by room, every paint and its samples."""
    e = d.EIFS_COLOR
    sh = new_sheet(doc, gs.fields('A-602', sheet_of, 'FINISH SCHEDULE', 'Room by room; paints and samples',
                                  scale='None', file=FILE), notes=[
        ('ELSEWHERE', [
            'Shower tile, its mortar and board: A-401. Shower floor: A-501.',
            'EIFS and its color: A-301. Roof metal, soffit boards: A-103.',
            'Inside plywood and the clear finish on all wood: by the owner, G-002.',
            'Order of work: paint, then plywood, then doors, trim, sinks, toilets and covers.']),
        ('FLOOR', ['The slab, polished and sealed, in every room. Entry and notch slabs: broom finish (S-101). Cover '
                   'the floor until the job is done.'])])
    assert not sh['overflow'], sh['overflow']
    page, pen, dr = sh['page'], sh['pen'], sh['draw']
    g = 14 * U
    w, h = table_block(pen, dr.x0 + g, dr.y0 + g + 2 * U, 'FINISHES', (
        'ROOM', 'FLOOR', 'BLOCK WALLS', 'STUD WALLS', 'BLOCK OVER A COVE', 'CEILING'), finish_rows(), width=dr.width - 2 * g)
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
    limewash_links(page)
    for pat, url in ((re.escape(d.DOOR_PAINT['name']), d.DOOR_PAINT['url']),
                     (d.DOOR_PAINT['color'].upper(), d.DOOR_PAINT['color_url'])):
        assert link_words(page, [pat], url, underline=True), pat
    return sh
