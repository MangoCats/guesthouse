"""The current figures on soil and ground water, in one place. Everything else in the project repeats these.

When one changes: change it here, run test_facts.py, and correct every file it names. All depths are inches below today's ground.
"""
AS_OF = '2027-01-02'
BEST = (33, 26, 38)               # wet-season high: best estimate and its 80% range (readings + Albany soil map; out/groundwater_report.md)
READINGS_ONLY = (41, 36, 57)      # the same from the bore hole alone
ALBANY, SAPELO = 21, 12           # typical wet-season high by the soil map, for the two soils that meet at the drainfield
SEEN = (35, '12-28')              # highest bore hole reading
LAST = '35-1/2"'                  # newest reading, 2027-01-01
FLOOD = 'Zone X'                  # FEMA, outside the 100-year and 500-year flood

B = rf'{BEST[0]}"'
R = rf'{BEST[1]}" to {BEST[2]}"'
# file: what it has to say. Files that git ignores are checked where they exist.
SAYS = {
    'cmu-e/NOTES.md': [B, R], 'cmu-e/notes/site-septic.md': [B, R, f'{ALBANY}"', f'{SAPELO}"', LAST, FLOOD], 'cmu-e/siteplan.py': [B, R, f'{ALBANY}", Albany', f'{SAPELO}", Sapelo'],
    'cmu-e/struct_.py': [FLOOD], 'cmu-e/REVIEW.md': [B, R], 'cmu-e/REVIEW-CALCS.md': [B, LAST], 'cmu-e/estimate/prices.py': [f'{BEST[0]} in.'],
    'cmu2/NOTES.md': [B, R, LAST], 'cmu2/notes/site-septic.md': [B, R, LAST, FLOOD], 'cmu2/notes/structure.md': [B, R, LAST], 'cmu2/notes/code-permit.md': [FLOOD], 'cmu2/notes/layout-options.md': [B],
    'cmu2/gen_septic.py': ['EST = (33.0, 26, 38)'], 'cmu2/gen_struct.py': [FLOOD], 'cmu2/titleblock.py': [B], 'cmu2/REVIEW.md': [B, R], 'cmu2/ATTENTION.md': [B], 'cmu2/ROADMAP.md': [B],
    'cmu2/estimate/make_fresh_estimate.py': [f'{BEST[0]} in.'],
}
STALE = [r'soil maps (give|say|put)[^.]{0,60}about 21', r'usual for the soil on the map', r'Usual for the soil on the map', r'21" down, maybe 12"', r'Flood zone, BFE\', \'not looked up', r'Still check the FEMA',
         r'12" for Sapelo, the unit\s+mapped at the parcel', r'about 300 ft NW of the ADU']
