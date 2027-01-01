"""The register of sheets: each one is a function that draws on a Sheet."""
import fitz

import design as d
from sheet import Sheet

SHEETS = {}                                                           # number -> (title, sub, scale, notes, index line, function), in the order the modules are read


def sheet(no, title, sub='', scale='None', notes=(), index=''):
    def add(fn):
        assert no not in SHEETS, no
        SHEETS[no] = (title, sub, scale, notes, index or f'{title.capitalize()}{": " + sub if sub else ""}', fn)
        return fn
    return add


ORDER = ['G-001', 'G-002', 'G-003', 'G-004', 'C-101', 'C-102', 'S-001', 'S-101', 'S-102', 'S-201', 'S-301', 'S-302', 'S-501', 'S-502',
         'A-101', 'A-102', 'A-103', 'A-104', 'A-105', 'A-106', 'A-201', 'A-202', 'A-301', 'A-302', 'A-303', 'A-401', 'A-402', 'A-403', 'A-404', 'A-501', 'A-601', 'A-602', 'A-603',
         'P-101', 'P-102', 'P-103', 'P-104', 'M-101', 'M-102', 'M-103', 'E-101', 'E-102', 'E-103']
REFERENCE = ['X-1', 'X-2', 'X-3', 'X-4', 'X-5', 'X-6', 'X-7', 'X-8', 'X-9']


def build(nos, file, doc=None):
    """A PDF of the given sheets; returns (doc, [Sheet])."""
    doc, out = doc or fitz.open(), []
    for no in nos:
        title, sub, scale, notes, _, fn = SHEETS[no]
        of = f'{ORDER.index(no) + 1} OF {len(ORDER)}' if no in ORDER else f'{REFERENCE.index(no) + 1} OF {len(REFERENCE)}'
        sh = Sheet(doc, no, title, sub, scale, notes() if callable(notes) else notes, sheet_of=of, date=d.DATE, file=file)
        fn(sh)
        sh.done()
        out.append(sh)
    return doc, out
