# Layout options: a study, not adopted

*From: owner, 2026-12-29: alternate floor plans with the same living area and functions, with the least root damage to the
existing trees, room for a gravity septic system and its 50% expansion area (water table taken as 42" down), and a similar or
lower construction cost.*

*Owner, 2026-12-31: comments on C (dead kitchen corner, passage beside the daybed, no food or linen shelves, long way to the office,
tight fronts at the toilets, the living window as a screen); optimize a D that cuts no more roots than now; add dimensions. Then: an E with D's floor plan under a conventional gable-end roof,
and room dimensions as on A-101 on every option. Then: E with vaulted trusses and one high round window in the front door wall.*

Drawings: `out/cmu2_layout_options.pdf` (one page on the lot, one of sizes and use, one per option, one of D's and E's roofs). Green
dimensions are clear room sizes, wall to wall, as on A-101; brown ones on C, D and E are clearances, written by `gen_options.py`, which also
checks every clearance below. `design.py` and the drawing set are not changed. The first step in detail, whichever is chosen, is the roof
framing: none of the options has been framed or sized.

## What was asked for

| | |
|---|---|
| Must have | W1 pass-through and counter about where it is, facing N, with an overhang; office away from the busy living space; master bath with shower; separate half bath; closet as now; wide view E from the living room |
| Nice to have | Laundry in its own room (all keep it) |
| Not needed | The notch |
| Placement wishes of 2026-12-28, kept as tests | No more of the maple's circle, less of the big cedar's; clear of the small cedar; NE corner not N or E of the residence's SW corner |

## The options

- **A, five walls.** Today's angles without the notch, the water heater and NE bumps and the diagonal outside wall S. The W wall moves 2'-9" E.
  Bedroom, closet and the living room wall do not move. The house stands 6" N of its stakes.
- **B, long bar.** 24'-0" x 37'-4", square to the S line. Laundry, half bath, hall and master bath stand between the living room and the quiet rooms.
- **C, compact box.** 27'-4" x 32'-8", square to the S line. One straight bearing wall; both baths, laundry and water heater in one block.
- **D, square house with a pantry bump.** 29'-4" x 30'-0", square to the S line, with a 5'-4" x 5'-4" bump at the NW corner. The bump holds the
  water heater and a pantry nook, and shades W1. One straight bearing wall. Made from the comments on C.
- **E, D with a gable roof.** D's walls, rooms and place on the lot. Trusses, 4:12, ridge N-S; vaulted over the kitchen and living room (8'-0" to 10'-5"),
  flat 8'-0" ceilings elsewhere; one high round window in wall N; own low porch roof over W1 and the entry.

| | Now | A | B | C | D | E |
|---|---|---|---|---|---|---|
| Floor area to the EIFS, SF | 931 | 908 | 917 | 913 | 930 | 930 |
| Under the roof, SF | 1144 | 1075 | 1090 | 1080 | 1103 | 1103 |
| Outside wall, ft / corners | 145 / 13 | 118 / 5 | 123 / 4 | 120 / 4 | 129 / 6 | 129 / 6 |
| Big cedar's circle dug | 8.2% | 4.8% | 2.0% | 5.8% | 7.4% | 7.4% |
| Red maple's circle dug | 5.2% | 5.2% | 4.6% | 4.5% | 4.9% | 4.9% |
| Chinese tallow's circle dug (it stays: owner, 2026-12-31) | 5.6% | 11.2% | 16.3% | 1.2% | 0.1% | 0.1% |
| 4 trenches and tank | fits (X-9) | fits | fits | fits | fits, L3 shorter | fits, L3 shorter |
| 2 reserve trenches (50%) | if moved 6" N | fits | fits | fits | fits | fits |
| Kitchen + living, SF | 390 | 376 | 379 | 386 | 390 | 390 |
| Office, SF | 81 | 80 | 80 | 83 | 80 | 80 |
| Bedroom / closet, SF | 154 / 30 | 155 / 30 | 147 / 27 | 152 / 27 | 153 / 31 | 153 / 31 |
| Master / half bath, SF | 51 / 28 | 57 / 29 | 47 / 27 | 50 / 28 | 48 / 39 | 48 / 39 |
| Laundry, SF | 29 | 30 | 36 | 46, with the water heater | 28 | 28 |
| W1 faces | 11° W of N | same | 41° W of N | 41° W of N | 41° W of N | 41° W of N |
| Sun on W1, June afternoon | none | under 1 hour | about 4 hours | about 4 hours | about 1 hour | about 1 hour |
| Roof | shed, 2:12 | same | same | same | same | gable, 4:12 |
| Living ceiling | slopes, up to 13' | same | same | same | same | vaulted, 8'-0" to 10'-5" |
| High windows, N wall | three and a round one | can stay | can stay | can stay | can stay | one round |

"Dug" is the house and porch slabs with 2' of working room; the trenches and the tank are not in it. They stay outside the big cedar's
circle, except C's tank, which enters it by 5".

## How the rooms work

Equal area is not equal use. Now is measured on sheet X-1, C and D on their plans. E works as D.

| | Now | C | D |
|---|---|---|---|
| Counter left of the range | 24"; about 2'-10" to the W1 table | none: 3'-0" of dead corner | 24"; 3'-6" to the W1 table |
| Food shelves in the kitchen, 18" deep | 5'-0" | none | 6'-1" (4'-0" on the S wall, 2'-1" in the nook) |
| Kitchen to office, through the laundry | 4'-1" | 6'-7" | 4'-1" |
| Daybed | SE corner | 3'-9" passage beside it | SE corner |
| Window for the screen | 6'-0", centered on the sofa | two of 5'-4", neither centered | 6'-0", centered on the sofa |
| Sofa front to that window | 9'-8" | 8'-11" | 8'-10" |
| Linen shelves in the half bath | 5'-6" x 14" | none | 3'-5" x 18" |
| In front of the half bath toilet / sink | 3'-5" / 3'-5" | 2'-6" / 3'-11" | 4'-5" / 3'-0" |
| In front of the master toilet / sink | 3'-0" or more | 2'-6" / 3'-9" | 4'-6" / 5'-9" |
| 5' circle in the shower | yes | with the floor beside it | with the floor beside it |

## Result

**D replaces C,** and B is out. Between A and D the question is W1: A is the only one that keeps its N exposure; D shades it instead.

- **D's W1** faces 41° W of N as in C, but the bump stands right beside it and the roof runs 4'-6" past the wall: about 1 hour of sun on a June
  afternoon, none by late August.
- **D's roots:** 146 SF of the big cedar's circle (now 163) and 33 SF of the maple's (now 35).
- **D's cost of fitting:** trench 3 is three pairs of chambers, not four, so that the tank fits beside it: 257 SF of credit, 250 needed.
  Turning D 10° or more toward N leaves no place for house, tank and trenches within today's roots.
- **E or D** is a choice of roof only. E has no inside bearing wall or its footing, level 8'-0" walls on three sides, factory trusses and blown insulation, and
  its gutters end at the N corners, away from the drainfield (D's low edge is the S one, beside the reserve trenches). It loses about 2'-7" of
  ceiling height at the highest point, the three square high windows, and the level coves at 8' to 9' on the W and E walls.
- **E's round window:** 24", E of the porch, its middle 7'-8" from the floor (6'-8" to 8'-8"), about 10" under the vault. A level tie beam would
  cross it, so wall N is block up to the roof and its beam follows the slope. Over the door it would not fit between the porch roof and the vault.
- **Why E's ridge runs N-S:** with a ridge E-W the N slope would come down to about 6'-6" over the W1 counter and drain onto it. N-S, the W slope
  runs on over the bump, and W1 and the entry get a separate porch roof: 4'-6" deep, 8'-3" high at its edge, with one post.
- **B and C fail the W1 requirement.** Square to the S line, the W1 wall turns 30° toward the W. Even with a 4' wing wall and a 4' porch roof
  the counter gets about 4 hours of sun on a June afternoon, 2 to 3 in late August.
- **Turning them back does not help.** At 15° the June sun is still about 2.8 hours and the tank goes about 5' into the big cedar's circle. At 30° W1 is right,
  but 12% to 14% of that circle is dug, more than now.
- **B also breaks a placement wish:** its NE corner stands about 4'-6" N of the residence's SW corner.
- **The present design gets its reserve too,** if it is moved 6" N: as staked, the two reserve trenches miss the 5' setback by 6".

## To settle before any of them is drawn up

- **Water table:** 42" is an assumption. The bore hole showed 35" on 2026-12-28, the best estimate of the wet-season high is about 33" (2027-01-02), and nobody has evaluated the soil. X-9's gravity system needs
  41-1/2" as drawn (notes/site-septic.md).
- **D's roof at the bump and W1:** the rafters run on past wall N without a post, and need a header over the 4'-0" opening of the pantry nook.
- **E's S gable** is framed, not block: it needs bracing for wind. Wall N is block to the roof. The truss maker has to confirm the 2:12 vault under a 4:12 roof.
- **Tank:** A, C, D and E need the smallest listed 900 gallon tank, 7'-0" x 4'-6".
- **Bush to keep:** not taped. It may stand in trench 4.
- **Roof water:** its outlet has to be 15' clear of the reserve trenches when those are built.
- **Office:** it loses its outside door in all of them. The code asks for an escape opening only in sleeping rooms, basements and habitable attics (R310.1),
  so an office needs none. Today's W window, a 2'-8" x 4'-8" casement with its sill at 24", should pass as one anyway if it is ever used as a bedroom (5.7 SF clear, 20" wide, 24" high; the maker's figures decide).
- **Hose bibb/rinse station:** it is in the notch now, so it needs a new place on an outside wall.
- **Not drawn:** the high windows (they can stay in A to D), and the water heater closet's door in A, B, D and E (D, E: a panel at the back of the pantry nook).
- **Porch post and header:** drawn, but the present entry does without them (CMU2-33: rafters run on past wall N). The engineer may agree to the same here.
- **Sun figures:** geometry only, at the middle of the counter. Trees are not counted.
