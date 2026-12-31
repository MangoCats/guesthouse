# Trees: survey info

Tree sizes, species and measured locations.

## Contents

- Species and Size
- Tapes from the corner stakes, 2026-12-28 (C-102)
- Tapes of 2026-12-31: Chinese tallow placed, a third tape to the large cedar
- Chinese tallow: the roots that hold it up
- Roots lost to the construction: large cedar and red maple
- Field measurement tape distances

## Tree Species and Size

Cedar: measured 79" circumference = 25.1" dbh

Red Maple: measured 46" circumference = 14.6" dbh

Chinese Tallow: measured 45" circumference = 14.3" dbh

Crepe Myrtle: 16" diameter to approximately 42" above ground, then forks into two 9" diameter branch-trunks

Small cedar, E of the E wall: about 5" dbh (owner, 2026-12-28)

**Height and crown** (owner, 2026-12-30, by eye; for the 3D model, `blend_look.scenery`):

| Tree | Height | Crown | Drawn: crown radius |
|---|---|---|---|
| T1 large cedar | about 55' | roughly conical, somewhat irregular; reaches barely to the W wall's eaves; branches down to 6' over grade | 18'-2" |
| T2 red maple | about 32' | bare trunk up to 8'; barely reaches the eaves | 11'-8" |
| T6 Chinese tallow | 28', a guess | branches start at 7' over grade (owner, 2026-12-31) | 10', a guess |
| T3 small cedar | about 11'-6" | conical, from about 2' over grade; to about 3' from the E wall's stucco | 10'-1" |

## Tapes from the corner stakes, 2026-12-28 (C-102)

*From: owner, 2026-12-28; positions worked out by us.* Initial measurements, to the OUTSIDE of the trunk. Structure corner stakes, as on X-2.
Drawn on C-102 (`gen_trees.py`, `TREES`), kept in the parcel's frame, so the trees do not move if the building does.

| Tree | Tapes | To S line | To W line | To ADU (EIFS) | To the septic areas |
|---|---|---|---|---|---|
| T1 cedar, 25" | stake 1: 29'-1"; stake 9: 20'-1" | 42'-10" | 6'-5" | 18'-6" | 16'-10" |
| T2 red maple, 15" | stake 2: 12'-3 1/2"; stake 3: 30'-2 1/2" | 40'-3" | 68'-8" | 12'-3" | 43'-11" |
| T3 small cedar, 5" | stake 3: 14'-8"; stake 2: 25'-2" | 19'-8" | 74'-0" | 12'-11" | 34'-0" |

- **T1 agrees with the older tapes** (below): 6'-5" from the W line against 6'-6"; along the W line it comes out about 1' nearer the S line than the 45'.
- **T3:** the 25'-2" was first sent as from stake 3; the owner corrected it to stake 2. It stands about 1'-7" N of the strip kept for the later drain pipe, so its roots
  probably reach into the strip (rule of thumb: 5').
- **Roots,** by the rule of thumb of 1' of radius per inch of trunk: T1's circle (25') reaches 5'-7" past the office's W wall line and into the septic install zone;
  T2's (14'-7") 1'-9" past corner 2. An arborist should look at both before the footings are dug. The rule, the fence and the hand digging on C-102 are ours, not the owner's.
- **Best next tapes** (with 1-1/2" of error in each tape):

| Tree | From | Should read | Why |
|---|---|---|---|
| T1 cedar | septic stake D2: done 2026-12-31, 17'-8" (below) | 16'-10 1/2" | Crosses the first two best: error from about 1.8" to 1.3". Short, too |
| T2 maple | corner stake 1 | 36'-1 1/2" | The best of all the stakes: 1.9" to 1.5" |
| T3 small cedar | corner stake 4 | 31'-4" | A check only: the first two cross at nearly a right angle, so a third hardly improves them |
| Chinese tallow | done 2026-12-31 (below) | | |
| Crepe myrtle | any two corner stakes that see it from different sides | | No tape yet |

## Tapes of 2026-12-31

*From: owner, 2026-12-31; the reading of them is ours.* The corner stakes have not moved since the 12'-10" tapes of 2026-12-28.

**Chinese tallow = T6 on C-102** (sent as "Chinese Mallow"; taken to be the same tree). Trunk face to corner stake 1: 16'-7"; to corner stake 2: 21'-8".

| To S line | To W line | To ADU (EIFS) | To the septic areas | To the line between stakes 1 and 2 |
|---|---|---|---|---|
| 62'-3" | 44'-8" | 14'-10" | 48'-10" | 14'-5" |

- The older single tape, 16' to the N edge, is 1'-7" more. The two new ones replace it.
- By 1' per inch its root circle (14'-4") reaches under the entry slab, not under the house.
- **It stays** (owner, 2026-12-31), and is on every drawing of trees or roots from now on. It is an invasive species in Florida.
- **Branches start 7' above grade** (owner, 2026-12-31): for the next 3D model; already in `blend_look.py`.

**T1 large cedar, a third tape:** trunk face to the septic stake that C-101 calls ST2: 17'-8". Drawn: 16'-10 1/2", so 9" less.

- Sent as "D1 (aka ST2 on C-101)". In our list ST2 is **D2**; D1 (C-101's ST1) would be 39' away. So the stake called D1 in the field is our D2, as in the tapes of 2026-12-28.
- T1 has not been moved on C-102. If the building stands turned 1.25 degrees (site-septic.md), the difference drops to about 3", within the error of the tapes.
- Good news for the cedar: the nearest corner of the septic area is 17'-8" from its trunk, not 16'-10".

## Chinese tallow: the roots that hold it up

*Asked by the owner, 2026-12-31. An estimate from the trunk's size; nobody has looked at the roots.*

**No digging within 7' of the bark, all round** (7'-7" from the middle of the trunk, 6.4 trunk diameters). Red circle on C-102; `gen_trees.HOLD`.

| Distance from the middle of the trunk | | Meaning |
|---|---|---|
| 3 trunk diameters | 3'-7" | Cuts here, even on one side, put it at risk of falling. Bartlett's least for a cut on one side |
| 5 to 6 | 6'-0" to 7'-2" | Bartlett's least for cuts on more than one side |
| **6.4, our limit** | **7'-7"** | Rounded up to 7' from the bark, easy to tape |
| 12 (1' per inch) | 14'-4" | The root circle: health, more than hold |

- **Why not less:** in a pulling test on small red maples, a trench on one side at 1, 3 and 5 trunk diameters cost 45%, 35% and 22% of the holding strength. The authors: cuts within 5 diameters are more
  likely to make a tree unstable. Tallow itself was not tested.
- **Why to be careful with this one:** UF/IFAS puts Chinese tallow in its lowest class of wind resistance (so are laurel oak, water oak and southern red cedar; red maple is medium-low). In the three hurricanes
  with figures, 97%, 83% and 73% of the tallows still stood. At about 28' high (a guess) and 14'-10" from the N wall it can reach the house.
- **The work as drawn stays clear:** the entry slab is 12'-5" from the bark, with 2' to work in the digging comes to 10'-5". No other digging is drawn on that side.

| Circle, ft of radius per inch of trunk | radius | dug | with a 5' work strip |
|---|---|---|---|
| 1.0 | 14.3' | 6% | 15% |
| 1.25 | 17.9' | 11% | 19% |
| 1.5 | 21.5' | 14% | 22% |

- All under the 25% limit used below. A 5' work strip comes to 7'-6" from the bark, just outside the red circle: put the fence there.
- Roots grow unevenly: an air spade along the slab's edge would show the large ones before the footing is dug. Any over 2" there: ask the arborist before cutting.

Sources: [Bartlett, Root Pruning](https://www.bartlett.com/dynamic/pdf/technical-reports/Root%20Pruning.pdf);
[Miesbauer, Koeser, Kane, Arboriculture & Urban Forestry 51(1), 2025](https://auf.isa-arbor.com/content/51/1/94);
[Duryea and Kampf, UF/IFAS FOR119](https://ask.ifas.ufl.edu/publication/FR174).

## Roots lost to the construction: large cedar and red maple

*Calculated 2026-12-28 from the C-102 positions. Areas of ground, used as a stand-in for roots; nobody has looked at the roots.*

"Dug" = house slab and door slabs with 2' of working room round them, and for the cedar the whole septic install zone (worst case; the system is not designed).
"With work strip" = the same with 5' round the building dug or packed down.

| Circle, ft of radius per inch of trunk | T1 cedar: radius | dug | with work strip | T2 maple: radius | dug | with work strip |
|---|---|---|---|---|---|---|
| 1.0 (C-102) | 25.1' | 13% | 18% | 14.6' | 5% | 13% |
| 1.25 (Mississippi State) | 31.4' | 20% | 25% | 18.3' | 10% | 17% |
| 1.5 (Purdue, Colorado State) | 37.7' | 23% | 27% | 22.0' | 14% | 21% |

- Roots lying behind a cut are lost too: for the cedar that makes 13%, 21% and 26% dug, and 18%, 26% and 30% with the work strip. No change for the maple.
- The building alone, with 2' of room, takes 8%, 12% and 14% of the cedar's circle.
- About a third of the cedar's circle lies over the W line. It is counted as undisturbed; that is not checked.
- Not counted: trenches for water, data, power and the sewer (routes not set), and parking or stored material inside the circles.

**Guidelines**

- Purdue FNR-463-W: no more than 25% of the roots in the 1.5 circle damaged.
- Colorado State GardenNotes 652: up to 25% of the area for tolerant kinds, red maple among them. It does not rate redcedar for cut roots; it lists eastern redcedar as sensitive to added soil.
- Mississippi State P2339: 70% or more of the 1.25 circle kept = high chance of survival; 50 to 60% = even. Red maple is resistant; redcedar is not listed. A tree within 20' of the
  building is a poor candidate: both are (18'-6" and 12'-3"). Its chart for one long trench gives about 32% lost for the cedar (dig 17.7' from the middle of the trunk) and 30% for
  the maple (11.1'), more than the areas above. The dig here is not a long straight trench, so that is an upper figure.
- Standing in wind: the root plate is 3 to 6 trunk diameters (Colorado State); cuts within 5 made red maples less stable (Arboriculture & Urban Forestry 51(1), 2025). The dig stays 8.5 from
  the cedar and 9.1 from the maple.

**Result:** the maple is inside the limits. The cedar is inside them for the digging alone, but at the edge when the septic system takes the whole zone and the ground round the house is packed down.

**To keep the cedar inside them:** hold the septic system 25' or more from its trunk (318 SF of the zone is left), keep fill off its circle (a raised drainfield counts as lost ground), and
keep the work strip on its side to 2'. That gives 8%, 17% and 21% (24% with the roots behind the cuts).

## Field measurements

*Before 2026-12-28.*

Cedar: 6'-6" trunk surface to W property boundary  45' trunk surface to S property boundary (measured along W  property boundary @ 7'-6" from W property boundary) 

Red Maple: 12'-1" from trunk surface to ADU corner (ST2)

Chinese Tallow: 16' from trunk surface to ADU N edge (ST1-ST2) *(replaced by the two tapes of 2026-12-31)*

Oak (dead): on the S property line (216.73' line), about 24' along it from the 77 degree SW property corner. 36" dbh estimated, not taped. Remaining trunk about 15' high. *(owner, 2026-12-24)*

- Died about 5 years ago; the crown fell about 2 years ago. A few larger, softening roots seen in the top 12" of the bore hole.
- From the C-101 layout, trunk centre: about 26-1/2' to the nearest EIFS and slab edge, about 6' from septic stake D3 (notes/site-septic.md). Good to about 2', like the 24'. The bore hole is not mapped yet; its distance from the oak is very roughly 16'.
- It cannot reach the building if it falls; it can reach the OSTDS zone. Take it down before digging near it. On the line, so ask the neighbor first; tree permit not checked.

Palm: septic stakes D5 and D6 are the ends of a quarter circle round it, 3'-1 3/4" radius (from D5-D6, 4'-5 1/2"). Centre about 11.5' from the S line and 28.7' from the W line. Inside the arc: septic expansion area only, not the primary system. *(owner, 2026-12-28; notes/site-septic.md)* Trunk not taped.

Bush: mature, bird habitat, **to keep**. E of the septic boundary stakes, so in the expansion area, where X-9 draws trench L4 and the tank. Kind, place and size not known yet; not on C-101, C-102 or X-9. *(owner, 2026-12-28; notes/site-septic.md)*
