"""The footprint AS DRAWN in the IFP 11.29.2026 PDF (A100/A200 linework),
before any change notes.  Used only for comparison (e.g. how far each corner
stake moved).  Same conventions as design.py; units inches, SW block corner
origin.  Its block-face area is 892.3 SF (PDF linework polygon: 892.5 SF).
"""
from cmu2_model import SOLVE, Arc, Corner, Line

WALL_T = 8.0
START = dict(x=0.0, y=0.0, heading=90.0)
OPENINGS = []
WALL_ITEMS = []
CHAIN = [
    Line('W', 344), Arc('A1', 24, 180, 'R'), Arc('A2', 16, 90, 'L'),
    Line('N', 130), Arc('A3', 16, 90, 'L'), Arc('A4', 24, 90, 'R'),
    Line('B', 46.0625, mat='CIP'), Arc('A5', 20, 60, 'R'), Line('E', SOLVE),
    Corner('C_SE', 'R'), Line('S2', SOLVE), Arc('A6', 20, 75, 'R'),
    Line('BD', 83.3125), Arc('A7', 20, 45, 'R'), Line('NE', 36),
    Corner('C_N1', 'L'), Line('NT', 68), Corner('C_N2', 'L'), Line('OE', 86),
    Corner('C_OSE', 'R'), Line('S', 136), Corner('C_SW', 'R'),
]
# Walls of the design.CORNER_STAKES corners that this footprint names differently:
# its water heater alcove is round (arc A1), so it has no wall WN.
STAKE_WALLS = {'ST1': ('W', 'A1@0')}

