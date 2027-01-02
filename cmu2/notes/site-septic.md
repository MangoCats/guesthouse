# Site and septic (OSTDS)

C-101 placement, the OSTDS zone, water table, alternatives, tanks and setbacks.

Part of the CMU2 ADU notes; index, owner decisions and open items: [../NOTES.md](../NOTES.md). Each section is tagged with the round it came from. Sections later replaced are under History at the end.

## Contents
- C-101 site plan
- 2026-12-28: the building placed by tapes from its corner stakes
- Septic system (OSTDS), SW corner (C-101)
- As drawn now (2026-12-28): the owner's six stakes, D1 to D6
- 2026-12-28: tank at the office wall (X-10), and moving the house
- 2026-12-27: building setback, an extra trench, and the roof water
- 2026-12-24: design in flux; high-capacity chambers likely; the cedar taped
- **Wet-season water: best estimate, and the rule (2027-01-02)**
- Wet-season water table: preliminary estimate (2026-12-20, public data)
- Bore hole water readings (2026-12-21 to 2027-01-01, owner's photos)
- Alternative: ATU with a drip field (2026-12-20, preliminary)
- Commonly available tank sizes
- Setbacks (62-6.005, effective 6/8/2026)
- Before design
- History (superseded): Earlier concept (superseded on C-101): nested L trenches, 900 gal tank; Layouts compared

## C-101 site plan
*From: Answers to the 2026-12-20 questions*
Drawn on the boundary survey (`site/site_survey.pdf`, the base the RA-26-01
plan used): the whole parcel at 1" = 40' and the ADU at 1" = 10'.
- **Placed by the owner's tapes from the corner stakes (2026-12-28; next section).** S2's EIFS face is parallel to the
  216.73' (south) line, **12'-10" from it**. The nearest EIFS point is **23.8' from the 275.08' (west) line**. Before: 13'-0" and
  25.5' (2026-12-27); 11'-6" and 25.5' on the RA plan.
- The nearest point, corner stake 2, is **21'-0" from the residence corner** by tape (2026-12-31; the
  RA plan showed 18.6' for the earlier outline).
- Overall EIFS extents and the water (W) and electric (E) entry points
  are marked, along with the ODUs on the E wall.
- **Still needed for the permit:** a current survey with the ADU staked, the
  flood zone and FIRM panel, the drainfield and septic setbacks (FDOH; the RA
  plan's "new drainfield" location isn't carried over), and the impervious
  area.

**House number (owner, 2026-12-28; sheet review 2, G32):** a yard sign stands in front of the primary residence and a reflective sign is on the entrance gate.
Nothing is drawn on the ADU. The code wants an address number that can be seen from the road; C-101 asks the City to confirm that these signs do for the ADU too.

## 2026-12-28: the building placed by tapes from its corner stakes
*From: owner, 2026-12-28, with our calculations*
The owner taped the building's corner stakes (X-2: EIFS faces) to the S fence and to the septic stakes, and takes these as more accurate than the
old site plan values. (`gen_site.CORNER_TAPES`; the result is in `design.py`: `SITE_S_FT`, `SITE_W_FT`.)

| Tape | Taped | Old placement | As drawn now |
|---|---|---|---|
| ST3 and ST4 (the ends of S2) to the S fence | about 12'-10", both | 13'-0" | 12'-10" |
| ST9 (office SW) to D2, sent as D1 | 19'-1" | 20'-9" | 18'-11 1/2" |
| ST9 to D5 | 14'-9" | 15'-1" | 14'-8" |
| ST5 (master bath N) to D5 | 19'-5" | 21'-3" | 19'-6 3/4" |
| ST5 to D4 | 22'-10" | 24'-7" | 22'-9 1/2" |
| ST5 to D1, sent as D2 | 43'-0" | 44'-10" | 43'-1" |

- **Parallel to the S line, 12'-10" from it:** both ends of S2 tape the same. **23'-9 1/2" (23.78') from the W line:** the best fit of the other five tapes, all
  within 1-3/4". The building moved about 21" W and 2" S.
- **D1 and D2 were swapped in the first and last tape.** "Highly probable that the field notes were inaccurate" (owner), as in the 24'-10" tape to D6.
  As sent, even the best fit misses the worst tape by 9' or more.
- **Not turned.** The five tapes alone fit within 1/4" with the building turned 1.25 degrees, S2 at 12'-1" to 12'-6". That was drawn for a few hours; the
  tapes to the fence ruled it out. So the stakes may stand an inch or two off the building's exact shape: check them against X-2.
- **To confirm the W distance:** tape ST9 to the W fence: about 23'-9 1/2" (see the next section).
- **Changed with it:** install zone 414 SF, expansion area 201 SF, no full trench along S2 (below), the gutter's edge 11'-4" from the S line.
- **The W distance is now 1'-8 1/2" less than the 25.5' of RA-26-01.** Ask the City with the S one (ATTENTION).

## 2026-12-31: seven more tapes; the stakes stand turned a little
*From: owner, 2026-12-31, with our calculations.* The corner stakes have not moved since 2026-12-28. **The placement is unchanged: 12'-10", parallel.**

| Tape | Taped | As drawn | Turned 1.25 degrees clockwise |
|---|---|---|---|
| ST1 square to the W fence, near side of the top rail | 33'-7" | 32'-10 1/2" | 33'-7 1/2" |
| Septic stake D2 to the large cedar | 17'-8" | 16'-10 1/2" | 17'-4 1/2" |
| ST2 to the residence corner (house, not patio) | 21'-0" | 20'-8" | 20'-5 1/2" |
| *For comparison:* ST3 to the S fence (2026-12-28) | about 12'-10" | 12'-10" | 12'-1" |
| *For comparison:* ST4 to the S fence (2026-12-28) | about 12'-10" | 12'-10" | 12'-6" |

- **Two of the three say turned.** The five tapes of 2026-12-28 to the septic stakes, on their own, already gave 1.25 degrees. They foretell the new W fence tape
  within 1/2", though it was not used. The cedar tape also fits better.
- **Two things said parallel, until the four tapes below:** the S fence tapes, and by a small margin the residence tape. The two readings agree if the S fence bows out 4" to 9" toward the house's E end, or if the
  12'-10" tapes were rough. Fences stand only "more or less" on the lines, so tapes to them cannot settle it; the surveyor can.
- **If it is turned:** the SE corner is about 12'-1" from the S line, still over the 11.5' of RA-26-01; the W distance hardly changes (23.9').
- **Residence:** C-101 said 19.8', scaled off the survey picture, whose scale is off by about 1/2%. The survey's printed distances for that corner, 46.7' and 74.9', give 20'-8".
  C-101 now gives the tape, 21'-0".
### Later the same day: four tapes that answer it

*From: owner, 2026-12-31, with our calculations.*

| Tape | Taped | As drawn |
|---|---|---|
| ST3 to the S fence | 13'-0 1/2" | 12'-10" |
| ST4 to the S fence | 13'-2" | 12'-10" |
| ST9 to the W fence | 23'-8 3/4" | 23'-9 1/2" |
| ST3 to the residence corner | 39'-10" | 39'-4" |

- **The stakes do stand turned, clockwise.** Every check now says so; they differ in how much:

| Check | Turn |
|---|---|
| ST3 against ST4, S fence (1/2" in each tape is 0.3 degrees) | 0.4 degrees |
| All tapes together | 0.8 |
| Five tapes to the septic stakes, alone | 1.25 |
| ST9 against ST1, W fence | 1.5 |

- The S and W fences do not meet at quite the survey's angle: 1.1 degrees off. So neither tells the turn to a property line; the surveyor can.
- **How far the stakes are off the plan:** all tapes together, 1" to 4-1/2" (most at ST1). By the septic tapes alone up to 10", by the fences alone up to 11-1/2".
- **Setbacks:** the stakes stand 2-1/2" to 4" farther from the S fence than the plan, and 3/4" nearer the W fence. The S one is over RA-26-01's 11.5' either way.
- **The placement is unchanged:** 12'-10", parallel, 23.78' from the W line. These four replace the "about 12'-10"" tapes. C-101 lists them. **Decided (owner, 2026-12-31):
  "Keep the house as drawn for now."** The surveyor sets the corners from the plan; until then the stakes are good to about 6", a foot at worst.

## Septic system (OSTDS), SW corner (C-101)

## As drawn now (2026-12-28): the owner's six stakes, D1 to D6
*On C-101 they are ST1 to ST6 since 2026-12-28, because D1 to D9 are doors.*
*From: owner's field notes and messages, 2026-12-27; stake D6 and the palm, 2026-12-28*
The owner staked the ground available for the tank and drainfield and taped it. C-101 draws the
stakes and two areas (`gen_site.SEPTIC_TAPES`, `SEPTIC_STAKES`, `palm_arc`, `ostds_zone`, `expansion_area`).
They replace the 455 SF zone of 2026-12-20 (W of the W wall line, S of the SW corner line).

| Tape | Length | Tape | Length |
|---|---|---|---|
| D1-D2 | 22'-3" | D2-D5 | 22'-8" |
| D1-D3 | 19'-8" | D3-D4 | 18'-7" |
| D2-D3 | 26'-1" | D3-D5 | 7'-9" |
| D1-D4 | 25'-3" | D4-D5 | 12'-4 1/2" |
| D1-D5 | 23'-8" | D1 to the S fence | 5'-4" |
| D2-D4 | 12'-8" | D3 to the S fence | 5'-4" |
| D4-D6 | 13'-1" | D2 to the W fence | 5'-4" |
| D5-D6 | 4'-5 1/2" | D2-D6 | 24'-10" |

- **The tapes agree.** Ten tapes between the first five points leave three to spare: the best fit misses none by
  more than 1/4". The stakes' angle at D1 is 76.7 degrees; the survey's property corner is 77.0.
- **D6's tapes agree too,** within 0.1". The 24'-10" was first written as D1-D6; it is D2-D6 (owner, 2026-12-28).
  Not taped, for a check: D1-D6 should be 28'-1" and D3-D6 11'-5 1/2".
- **The palm (owner, 2026-12-28):** D5 and D6 mark 90 degrees of a circle round a palm. The ground inside the arc may serve
  the +50% expansion area, but stays out of the primary system. So the radius is 3'-1 3/4", and the palm's
  centre is 11.5' from the S line, 28.7' from the W line and 12.8' from the nearest EIFS. The line D3-D5 runs
  almost exactly (within 3 degrees) into the arc. Photo, looking about S, D6 at the left, D5 at the middle, D3 beyond:
  [stakes-palm-2026-12-28-1239.jpg](photos/stakes-palm-2026-12-28-1239.jpg).
- **A bush to keep (owner, 2026-12-28):** the palm is not the only thing to keep out of E of the boundary stakes. A mature bush there is
  bird habitat and stays. **Its place and size are not taped,** so no sheet shows it, and the expansion area below (201 SF) is too
  large by whatever the bush takes. It also decides whether L4 and the tank on X-9 can stand where they are drawn.
  To tape: from D5 and D6 to its middle, and its width.
- **The fences stand "more or less" on the property lines,** by the most recent survey (owner, 2026-12-27). The
  stakes have 4" to spare over the 5' setback.

| Stake | Along the S line from the SW corner | From the S line | From the W line | From the nearest EIFS (2026-12-28) |
|---|---|---|---|---|
| D1 | 6.6' | 5.3' | 5.2' | 32.4' |
| D2 | 11.7' | 27.0' | 5.3' | 19.0' |
| D3 | 26.3' | 5.3' | 24.4' | 21.0' |
| D4 | 23.9' | 23.7' | 18.0' | 7.5' |
| D5 | 29.1' | 12.5' | 25.6' | 13.4' |
| D6 | 33.2' | 14.5' | 29.1' | 9.7' |

- **A check in the field:** from the office SW corner stake (ST9) to
  D4 7'-6" and to D6 12'-10"; from the office SE corner stake (ST8) to D4 17'-0", to D5 14'-6" and to D6 10'-2".
- **Install zone, 414 SF** (the stakes alone hold 381; 419 before the building was placed by tapes, 400 before D6): the tank and the first drainfield. The owner
  allows it past D4-D5 up to the 5' setback from the building (62-6.005(2)); drawn between the line
  D2-D4 extended and, on the E, D3-D5, the arc round the palm to D6, and from D6 straight away from the palm to that setback.
  That last piece, at D6, was our choice; **the owner agreed (2026-12-28).**
- **Expansion area, 201 SF, E of that edge, with the 8 SF inside the arc** (232 before the building was placed by tapes, 251 before D6)**:** the owner allows it for the +50% area only, not for the first
  installation. It lies 5' from the S line and the building, and ends on the E where it narrows to less than
  3' (owner, 2026-12-27; `EXPANSION_MIN_W`): 48.6' along the S line, about 1' short of the BD / S2 corner. The notch slab does not limit it:
  sidewalks, decks and patios are outside the 5' rule (62-6.005(2)(a)), only nothing may go under them.
- **What fits, by area,** with about 32 SF for a 900 gal tank: sand, conventional, 250 SF in the install
  zone and 375 SF with the open ground, of 607 in all. Moderately limited soil, conventional, 308 / 462
  SF, now fits by area too; it did not in the 455 SF zone. Shape and trench layout are not checked.
- **A raised field is tighter than before.** The low drip mound below needs about 400 to 450 SF overall;
  the install zone has 414. Ask the designer whether the mound's shoulders and slopes may cross D3-D5
  or come nearer the building.
- **Notch slab water: trivial (owner, 2026-12-27).** The outdoor shower is being downgraded to a cold rinse station for
  rare use. The roof water is the concern: next section.
- **Dead oak:** trunk centre about 6' from D3 (its place is good to about 2'). Take it down before digging.
- The building sewer runs from CO-1 (P-102) straight S to the zone, about 2'-8". Tank, distribution box and
  drainfield are designed and permitted by others (DOH-Duval).
- **Not settled (owner, 2026-12-25):** an independent certified evaluation of the soil
  and the wet-season water table comes first. C-101 says so in note 1. The areas below
  are for a field in the ground; the water table sections further down expect a raised
  one, which takes more room.
- The two areas together hold the drainfield, its 1.5x unobstructed ground
  (62-6.005(4): contiguous to the drainfield and in addition to the
  setbacks) and the tank.
- Why a zone, not a layout: the nested L trenches below (History, superseded; bent trenches no longer pursued) are 47.5', 31.4'
  and 8.1' long, against 62-6.014(5)(i) ("as near as practical, the same
  length"); and an existing cedar (79" circumference, 25" DBH) appears to
  stand about 5' inside the W line near the SW corner line, within 6-14'
  of the drawn trenches and tank. Conclusions on the drainfield are on hold
  until the tree and the building corners are surveyed. **Updated
  2026-12-24:** the cedar is now taped (next section); it stands outside the
  zone.

## 2026-12-28: a proposed gravity layout (X-9)
*From: owner's request, 2026-12-28: 200 gpd, high-capacity chambers, a concrete tank, equal trenches, least harm to the big cedar*

Drawn on X-9 (`gen_septic.py`), a reference sheet for the septic designer and DOH-Duval. It is not in the City's set: nobody has evaluated the soil or the water.

- **Four trenches, 18'-2" each, 36" wide,** two rows of 4 Infiltrator Quick4 Equalizer 24 HD chambers in each: 32 x 8.57 = **274 SF**, 250 needed (200 gpd / 0.80, fine sand). The
  trench floor under them is 192 SF, so the credit is 143%.
- **Tank:** 900 gal, two compartments, 8'-0" x 5'-6" at most, N of L4 and E of the palm. 62-6.008 Table II asks for 900 gal up to 300 gpd.
- **The owner has to agree to one thing:** L4 and the tank stand in the expansion area, kept until now for the +50% only. The palm's circle stays free.
  **Open since later on 2026-12-28:** the owner keeps a mature bush in that ground, not taped yet. If L4 or the tank stands in it, the layout changes.
  No set of equal trenches I tried holds 250 SF **and** the tank inside the install zone. The +50% ground is then what is left of both areas: 570 SF with the trenches, 375 needed.
- **Big cedar:** the nearest trench is 25'-6" from the middle of its trunk, the tank 33'-7".

| Root circle | X-9 digs up | The whole zone dug (as counted in [trees](trees.md)) |
|---|---|---|
| 25.1' | under 1% | 5% |
| 31.4' | 3% | 8% |
| 37.7' | 5% | 9% |

- **Gravity is not settled, and the readings so far are against it.** The drain leaves the house 6-1/2" below grade (floor 9" above it since later on 2026-12-28; every level here was 1" lower before). With 1/8" per ft and 2" through the tank, the header is at 11-1/2" and the
  trench floor at 17-1/2". The rule wants 24" more to the wet-season water: 41-1/2" or deeper. The bore hole showed 35" on 12-28, in the dry season.

| Wet-season water, as evaluated | Gravity |
|---|---|
| 41-1/2" or deeper | works as drawn |
| 38" or deeper | with the 8" high version of the chamber (Equalizer 24 LP), 249.6 SF: 0.4 SF under, so ask, or add a chamber or two |
| 35" (seen 12-28) | 6-1/2" too high |
| 33" (best estimate, 2027-01-02) | 8-1/2" too high |
| 21" (typical, Albany soil) | 1'-8-1/2" too high |
| 12" (typical, Sapelo soil) | 2'-5-1/2" too high |

  "Too high" is how much higher the floor of the house, with its drain and the yard over the field, would have to be. Otherwise: a pump, or the drip field below. A raised field needs
  4' shoulders and slopes, which this layout has no room for.
- **Little soil over the house sewer:** about 2" at CO-1 and 4" at the tank. No minimum depth found in 62-6, and FBC-P 305.4.1 (sewer depth) is reserved, but 306.3 has
  trenches backfilled until 12" of tamped earth covers the pipe. **Ask the City** if that is a minimum here. If it is, the water has to be about 51" down, or soil goes on top.
  In any case no vehicles over it, and pavers or a concrete strip.
- **Other chambers tried:** Equalizer 36 (22" wide, 3 SF per ft) needs 84' of trench, and its rows run into the palm or nearer the cedar. BioDiffuser 15" and 22" have the same credit per foot.
- **Assumed:** end caps 1'-1" long, scaled from the maker's drawing; the ground at the field is level with the finished grade at the house; both to be checked.
- **Sources:** [62-6 F.A.C.](https://pasco.floridahealth.gov/wp-content/uploads/sites/53/2025/06/62-6.pdf) (a 2022 text; .014 checked against [the one amended 6-21-22](https://www.law.cornell.edu/regulations/florida/Fla-Admin-Code-Ann-R-62-6-014));
  [DEP's list of approved drainfield products](https://floridadep.gov/sites/default/files/Alternative%20drainfield_mtls_2026.10.13.pdf), 2026-10-13;
  [Infiltrator's Florida manual](https://infiltrator.adspipe.com/Customer-Content/infiltrator/CMS/files/C33_FLORIDA_DesignManual_0928_2026_stamped.pdf), stamped 2026-09-28.

## 2026-12-28: tank at the office wall (X-10), and moving the house
*From: owner's questions, 2026-12-28, with our calculations. A study: **nothing is decided**, and the design's placement has not changed.*

**Moving the house.** The owner's conditions: gutter 10'-6" or more from the property line; no more of the red maple's circle; less of the big cedar's; more usable
septic ground; clear of the small cedar's 5' circle; corner 2 not N or E of the residence's SW corner. All turns and shifts were tried.
No place meets all six and gains much: the maple is in the way. "Dug" = house and door slabs with 2' round them.

| | As staked | Turned 17 degrees counterclockwise | 2'-0" E and 6" N, not turned |
|---|---|---|---|
| Cedar's 25' circle dug | 163 SF (8.2%) | 158 SF (8.0%) | 116 SF (5.9%) |
| Maple's 15' circle dug | 35 SF (5.1%) | 34 SF (5.1%) | 67 SF (10.0%) |
| Gutter to the S line | 11'-4" | 11'-9" | 11'-10" |
| Equal trenches of 18'-2" that fit with the tank | 4 | 4 | 4; 5 with the roof water piped farther E |

**X-10** (`gen_septic.write_wall_tank`, `ALT`) uses the last column: the tank's long side along the office's S wall, 5'-0" off it, its near corner 3'-0" E of the office's SW corner.

- **It needs the house moved.** As staked the tank would stand about 10" inside the palm's circle; at 1'-0" E and 6" N it just touches it, at 2'-0" E it is 7" clear. Taping error is about 3".
- **11' less pipe:** 13' from the house to the header, not 24'. The header comes up from 11-1/2" to 10" below grade.
- **Low chambers under a small mound.** With the 11" chambers and flat ground the trench floor would come up only 1/2", because they need 6" of soil on top. The owner takes a small mound as
  acceptable (2026-12-28), so X-10 has the 8" high Equalizer 24 LP with 2" of soil above the ground. The trench floor is then 12" down, and the chambers' tops are 4" below the ground.
- **265 SF:** four equal trenches would give 249.6 of 250, so L4 has one pair more (22'-2"; the others 18'-2").
- **Water at 36" or deeper in the wet season,** against 41-1/2" on X-9. The bore hole showed 35" on 12-28, in the dry season: still 1" short. X-9 with the same chambers and mound would need 37-1/2".
- **To ask the designer:** do the shoulders and slopes of a mound system apply to 2" of soil over trenches in the ground? There is no room for 4' shoulders. No soil N of L3, toward the cedar.
- **To check:** the inlet in the tank's long side (an end inlet puts the trenches 1/2" lower); the hole, deeper than the slab edge and 4' from it, by the EOR; the bush to keep, since the tank covers
  stake D6 and L4 stands E of the stakes; the maple by an arborist.

## 2026-12-27: building setback, an extra trench, and the roof water
*From: owner, 2026-12-27, with our calculations*
The building's corner stakes are approximate and will be set again, "likely with a 12' or 12'-6" setback from the fence,
maybe even 13' if that means that an additional septic trench could be run through that space". **Owner, later the same day: "Keep the house on 11'-6"
setback for now."** **Changed the same day:** with the corner stakes being moved, the owner's distance from the fence is now **13'-0"**, so far.
C-101 draws it (`SITE_S_FT`), with the W distance still 25.5'. The septic areas followed: 400 + 251 SF (419 + 232 since stake D6). **Since 2026-12-28 the building is placed by tapes** (section above): 12'-10".

- **No full trench fits along S2 as the building is staked now:** the strip 5' off both is 2'-10" wide, and a trench needs 3'-0". It would take
  moving the building 2" N, or the designer agreeing to a trench just as wide as a 34" chamber.
- **Next (owner):** when all stakes are set and checked, tape them to D1 to D6 and to the tree trunks. That settles the distances to the
  fences and trees and the area for the drainfield and tank.
- **The 3'-0" strip along S2 is not in the expansion area.** At 13'-0" it was just as wide as the owner's 3' limit, with nothing to spare; it is narrower now, and near the downspout's
  swale (15' rule). Decide after the taping.
- **No protected tree is removed (owner, 2026-12-27).** On C-101.
- **The house drain is drawn for the design as it is now** and may be revised until the level of the drainfield's base is set (owner;
  C-101, P-102, P-104).

| S2 to the S line | Strip left, 5' off both | Gutter edge to the S line | To the residence |
|---|---|---|---|
| 11'-6" (until 2026-12-27) | 1'-6" | 10'-0" | 18.8' |
| 12'-0" | 2'-0" | 10'-6" | 18.5' |
| 12'-6" | 2'-6" | 11'-0" | 18.3' |
| 13'-0" (2026-12-27) | 3'-0" | 11'-6" | 18.0' |

- **13'-0" is the first that takes a full trench:** 36" is the widest allowed (62-6.014(5)(a)), and a
  [Quick4 Plus High Capacity](https://www.adspipe.com/infiltrator/products/chambers/quick4-plus-series/quick4-plus-high-capacity)
  chamber is 34" wide. There is nothing to spare: 13'-3" would leave 3" for the wall and the digging.
- **Worth:** one straight trench along the S line, 5' to 8' in from it, could run about 62' from the W end of the
  install zone to the S2 / E corner: 186 SF at 3' wide. The part E of D3-D5 is about 43', 129 SF. (100' is the longest drain line.)
- **Only if the field may lie in the ground.** The bore hole says probably not. A raised trench needs 4' shoulders and has no
  room in this strip. Drip lines need only 2' from line and foundation, so they fit at any of these setbacks.
- **It cannot share the strip with the roof water.** 62-6.005(1)(e): 10' from a storm sewer pipe "to the maximum extent
  possible", never under 5'. 62-6.005(1)(f): 15' from the design high water of a swale. At 13' the
  trench ends 5' from the wall, so a buried pipe between them is always under 5' away, and the swale
  E of the downspout is ruled out. W and D cross there too: the water line sleeved or Schedule 40, and never within 24".
- **Before CMU2-21,** even without the trench, the swale started at the downspout, 5' from the end of the expansion area. Of its
  211 SF, 115 SF is 15' or more from the downspout (169 SF is 10' or more). With the install zone that is still 511 SF, enough for sand with a tank.
- **Done (owner, 2026-12-27, CMU2-21; A-302, C-101):** carry the downspout pipe along the S2 wall, under the eave, to the S2 / E corner, and let it down
  there. No buried pipe and no swale in the strip; the water starts 17' farther E, about 19' from the expansion area. It
  replaces the splash block at the BD / S2 corner; the later pipe to the bamboo grove (X-5) then starts at the E corner and needs only its last 25'. The pipe passes
  in front of the ERV exhaust hood, not over it (notes/envelope.md). To check: that a trench under S2 stops 15' short of a swale there.
- The rule's text was read in a [copy amended in 2022](https://www.law.cornell.edu/regulations/florida/Fla-Admin-Code-Ann-R-62-6-005); the designer should use the current one.

## 2026-12-24: design in flux; high-capacity chambers likely; the cedar taped
*From: owner, 2026-12-24*
- **Design still in flux,** by the septic designer and DOH-Duval. The
  bent / nested-L trench concept (History) is dropped; nothing here assumes a
  trench layout.
- **Likely: high-capacity chambers.** Chamber products are credited by their
  DOH approval with more absorption area than they physically occupy, which
  is what this small corner needs. Candidates: ADS / Infiltrator Quick4 Plus
  High Capacity, Infiltrator Low Profile chambers, Prinsco chambers (2026-12-28: Florida's
  list has no "Quick4 Plus High Capacity"; X-9 uses the Quick4 Equalizer 24 HD). The
  credit, row count and spacing, any pump, and the fill come from the
  product approval and the designer, after the soil and seasonal high water
  evaluation.
- **Cedar (owner tape, notes/trees.md):** 79" circumference (25.1" DBH),
  by tapes from corner stakes 1 and 9 (2026-12-28, C-102): trunk surface 6'-5" from the 275.08' W line and
  42'-10" from the 216.73' S line, 16'-10" outside the install zone and 18'-6" from the EIFS. (Older tapes: 6'-6", and 45' along the W line.)
  Its protection zone matters much less now:

  | Protection radius | Zone left | Note |
  |---|---|---|
  | 10 ft | 414 SF | all of it |
  | 15 ft | 414 SF | all of it |
  | 20 ft | 398 SF | |
  | 25 ft (1 ft per inch of DBH, a rule of thumb) | 318 SF | plus the 201 SF expansion area |

  The dripline (the usual measure) is not taped yet. A survey of the tree
  and the staked corners confirms the tape. The other trees: notes/trees.md.

## Wet-season water: best estimate, and the rule (2027-01-02)
*From: owner, 2027-01-02. This section goes before the older ones below.*

**What counts** is the ground water in the wettest season of a normal year, 24" below the trench floor (62-6.006(2)), not a flood. The rule gives no number of days; the Health
Department teaches "in most years" and "several weeks", and soil tables leave out what lasts under 30 days. Sources: [RULES.md](../../groundwater/RULES.md).

| By | Wet-season high, below the ground |
|---|---|
| **Best estimate:** bore hole, soil map and rain since 1871 together | **about 33", likely 26" to 38"** |
| The bore hole and the rain alone | 41", 36" to 57" |
| Soil map, Albany fine sand | 21", 12" to 30" |
| Soil map, Sapelo fine sand | 12", 6" to 18" |

- **X-9 needs 41-1/2", X-10 needs 36":** neither is likely to pass as drawn.
- **Two soils meet here.** Placed by the county's lot lines, the drainfield is on the map's Sapelo side, 20 to 45 ft from the line to Albany, and the house's middle about 30 ft from it. No county soil map is
  that exact. The hole without a dark layer speaks for Albany.
- **Flood:** FEMA Zone X, outside the 100-year and the 500-year flood; nearest 100-year zone about 420 ft away, at 10 ft NAVD88.
- **The estimate** is a daily simulation fitted to eleven days of readings: [report](../../groundwater/out/groundwater_report.md). More readings make it better. The evaluator decides, from the soil first.

## Wet-season water table: preliminary estimate (2026-12-20, public data)
*From: Septic system (OSTDS), SW corner (C-101)*

> **WARNING (2026-12-24): this estimate was looked up at the wrong place.**
> The geocoded point below is about 800 ft NE of the parcel. Do not use this
> section as site data for the septic or foundation design.
> - **Soil:** at the ADU the USDA map shows unit 63, **Sapelo fine sand**
>   (poorly drained), not Albany. Its wet-season high water table is typically
>   **12" below grade, range 6"-18"**, against 21" (12"-30") for Albany.
>   Corrected 2027-01-02: the line to Albany runs only 20 to 45 ft E of the drainfield; map lines are approximate.
> - **Bore hole:** no dark band was seen, which looks more like Albany than
>   Sapelo (next section). An indication only: treat 21" as provisional and
>   12" or less as possible.
> - **Ground:** about 24.1 ft NAVD88 at the ADU (USGS 3DEP lidar, parcel placed
>   by county GIS lines), not 24.9 to 25.0 ft.
> - The soil evaluator's borings at the drainfield govern.

Not a soil evaluation. From the USDA soil survey (SSURGO, via Soil Data
Access) at the geocoded address (30.1555 N, 81.5990 W); the house, the SW
corner and the ground around them are all in one map unit.
- **Map unit 2, Albany fine sand, 0-5% slopes.** Albany 86%: somewhat poorly
  drained, hydrologic group A/D. Wet-season high water table **typically 21"
  (53 cm) below natural grade, range 12"-30" (30-76 cm)**, listed wet January
  to October.
- Layers: 0-50" fine sand (about 95% sand, very permeable; Table III sand,
  0.80 gpd/SF trench); 50-63" fine sandy loam; below 63" sandy clay loam.
- Minor soils (14%): Mascotte, Sapelo, Pelham (poorly drained, water table
  near the surface) and Blanton (better drained). A poorly drained pocket
  under the drainfield would put the water table near the surface.
- Ground: USGS 3DEP about 24.9 ft NAVD88 at the house, 25.0 ft at the SW
  corner; flat.

With 24" required between the drainfield bottom and the wet-season water
table:

| Water table | Drainfield bottom | Top of system (12" stone + 6" cover) |
|---|---|---|
| 30" (best) | 6" below grade | about 12" above grade |
| **21" (typical)** | **3" above grade** | **about 21-24" above grade** |
| 12" (worst) | 12" above grade | about 30"+ above grade |

- At the typical value the drainfield is a **filled system** about 2 ft high.
  The fill's shoulder and side slopes widen the footprint well beyond the
  trenches; whether that fits the SW corner's setbacks (and what it does to
  the cedar's roots) is for the septic designer.
- **A pump is likely.** With FF 8" above grade (monolithic slab, S-101; 9" since 2026-12-28) the 3"
  building drain leaves about 12" below grade (6-1/2" since the 1/8" per ft main and the higher floor), through the slab edge (flagged
  there for the EOR), and the tank outlet is lower by the pipe's fall, under a
  raised drainfield: a pump tank with an alarm. With a pump, a longer pipe
  from the tank to the drainfield costs little extra.
- Alternatives to ask about: a higher floor (also helps any flood-zone
  requirement), or an approved system permitted with less separation.
- The permit value comes from the soil evaluator's borings at the drainfield
  site (redoximorphic features), and may fall anywhere in or outside this
  range.

## Bore hole water readings (2026-12-21 to 2027-01-01, owner's photos)
*From: owner, 2026-12-24 to 2027-01-01*
Field observation, not a soil evaluation. Water stood in a hand-dug hole. The
owner gives the water surface as **42" below grade** on 12-21 and 12-22. After the
12-24 rain it was about **38"** on 12-25, **36-1/2"** on 12-26 and **36"** on 12-27.
After more rain on the evening of 12-27 it was about **35"** on 12-28. With no rain since, it was still
about **35"** on 12-29, about **35-1/4"** on 12-30 and about **35-1/2"** on 1-1.

| Photo taken (camera clock, EST) | Tape at the ground surface, read from the photo | Photo |
|---|---|---|
| Mon 2026-12-21, 2:45 PM | about 42" | [borehole-2026-12-21-1445.jpg](photos/borehole-2026-12-21-1445.jpg) |
| Tue 2026-12-22, 8:25 AM | about 43" | [borehole-2026-12-22-0825.jpg](photos/borehole-2026-12-22-0825.jpg) |
| Fri 2026-12-25, 10:16 AM | about 38" | [borehole-2026-12-25-1016.jpg](photos/borehole-2026-12-25-1016.jpg) |
| Sat 2026-12-26, 11:28 AM | about 36-1/2" | [borehole-2026-12-26-1128.jpg](photos/borehole-2026-12-26-1128.jpg) |
| Sun 2026-12-27, 10:02 AM | about 36" | [borehole-2026-12-27-1002.jpg](photos/borehole-2026-12-27-1002.jpg) |
| Mon 2026-12-28, 12:37 PM | about 35" | [borehole-2026-12-28-1237.jpg](photos/borehole-2026-12-28-1237.jpg) |
| Tue 2026-12-29, 3:37 PM (flash) | about 35" | [borehole-2026-12-29-1537.jpg](photos/borehole-2026-12-29-1537.jpg) |
| Wed 2026-12-30, 5:53 PM (flash) | about 35-1/4" | [borehole-2026-12-30-1753.jpg](photos/borehole-2026-12-30-1753.jpg) |
| Fri 2027-01-01, 5:29 PM (flash), two photos | about 35-1/2" | [borehole-2027-01-01-1729.jpg](photos/borehole-2027-01-01-1729.jpg), [close](photos/borehole-2027-01-01-1729-close.jpg) |

**From the 2026-12-24 rain to 12-28: water up 7" to 8"**, from 42"-43" to about 35", or about
21.0 ft NAVD88 (approximate, like the figure below). About 5" by the first morning, 1-1/2" more
the next day, then only 1/2" to 3/4"; then about 1" more after new rain on the evening of 12-27.
**Since 12-28 the rise has stopped:** level on 12-29, perhaps 1/4" lower on 12-30 and
perhaps 1/2" lower on 1-1. That looks like the start of a slow fall, but it is still within the precision of the photos.
- **Rain:** 1.27" at Fruit Cove 1.9 N, the nearest gauge, in its 12-25 morning report, then
  0.00" on 12-26 and 0.02" on 12-27. It fell from about 10 AM to 8 PM on 12-24 (hourly, NAS
  Jacksonville: 1.07", then only 0.01" through 9:53 AM on 12-27). The owner also saw no rain on
  site between the 12-25 and 12-26 photos. Between the 12-22 reading and the storm Fruit Cove
  had only 0.12".
- **Rain on the evening of 12-27 (owner; gauges agree):** 0.20" at Fruit Cove 1.9 N in its 12-28
  morning report (0.24" at Fruit Cove 1.8 ESE). NAS Jacksonville had 0.17" between about 4 PM and
  7 PM, then none through 12:53 PM on 12-28. Since 12-24 Fruit Cove has 1.49" in all.
- **No rain to speak of between the 12-28 and 12-30 photos:** 0.01" on 12-29 and 0.00" on 12-30 at Fruit Cove 1.9 N;
  0.00" on 12-29, 12-30 and 12-31 at Fruit Cove 1.8 ESE; 0.00" in every hourly report at NAS Jacksonville.
- **No rain between the 12-30 and 1-1 photos:** 0.00" on 12-31 and 1-1 at both Fruit Cove gauges, and in every hourly report at
  NAS Jacksonville through the evening of 1-1.
- **12-25 to 12-26: up about 1-1/2" more.** Checked against two marks in the hole wall that
  show in both photos, a stub of wood and a brown segmented piece: both sit 1-1/2" to 1-3/4"
  lower on the tape on 12-26. So this does not depend on where "grade" is read.
- **12-26 to 12-27: up about 1/2" to 3/4" more, at the limit of what the photos show.** The tape
  hangs in a different place at the rim, so the marks next to it count most: a grass clump at the
  rim sits about 1/2" lower on the tape, and a root touching the tape near 26" about 5/8" lower.
  The stub and the segmented piece, now farther from the tape, also sit lower, by roughly 1/2" to 1".
  Part of this may be the bow in the 12-26 tape, not water.
- **12-27 to 12-28: up about 1" more.** The grass clump at the rim, the stub, the segmented piece
  and a root near the tape all sit 0.9" to 1.2" lower on the tape. The new rain explains it: 0.2"
  at the ratio below is about 1". Because of that rain, this reading cannot show whether the rise
  from the 12-24 storm had already peaked.
- **12-28 to 12-29: no change that the photos can show; 12-29 to 12-30: perhaps 1/4" down.** Read on the tape at three marks close to it:

  | Mark | 12-28 | 12-29 | 12-30 |
  |---|---|---|---|
  | Grass clump at the rim | 34.4" | 34.3" to 34.5" | 34.5" |
  | Upper root, where it meets the tape's right edge | 30.9" | 30.9" to 31.0" | 31.05" |
  | Lower root, on the right | 27.3" | 27.1" to 27.35" | 27.6" to 27.7" |

  A higher number means deeper water. On 12-30 all three are higher than on 12-28, by 0.1" to 0.4", but the tape is bent at the rim and the
  camera stood differently, which can do as much. The stub and the segmented piece are too far from the tape to use in these two photos.
- **12-30 to 1-1: perhaps 1/4" down.** Two photos, 21 seconds apart. The grass clump at the rim reads 34.8" to 34.9" (34.5" on 12-30), the upper root
  31.05" to 31.1" (31.05" on 12-30): 0" to 0.4" deeper. The lower root on the right now meets the tape at about 30.5" in both photos, almost 3" higher up than on
  12-30. The other marks rule out that much water, so the root has moved or the tape hangs in another place: it is left out, and is no longer a mark to rely on.
  The tape's end is too dark to read, but looks to be at the water.
- **Why it can rise without rain:** water still draining down through the sand above, and
  flowing in from the ground around. The readings of 12-25 to 12-27 are about 14, 39 and 62 hours
  after the 12-24 rain ended, and that of 12-28 about 18 hours after the 12-27 rain. The slowing up
  to 12-27 suggested a peak was near. The readings of 12-29 and 12-30, about 45 and 71 hours after the 12-27 rain, are level:
  **the high point after these two rains was about 35"**, around 12-28 to 12-29. By 1-1, about 118 hours after that rain, it was perhaps 1/2" lower: not yet a clear fall.
- **It drains slowly:** three days after the last rain the water was down about 1/4", if at all; five days after, about 1/2". A second storm in such a spell starts from the higher level.
- **Ratio:** 6" to 7" of rise by 12-27 for 1.27" of rain, about 4.7" to 5.5" per inch; 7" to 8"
  by 12-28 for 1.49", the same ratio. That is
  normal for a shallow water table in fine sand: water fills only the open pores, here about
  18% to 21% of the soil if all the rain got there.
- **Open hole:** rain and runoff also fall straight into it, through a mouth wider than the
  hole. In sand that should mostly have drained away by the next morning, so it is
  unlikely to explain a rise after that. Keep the hole covered between readings.
- **Tape:** its end was just touching the water surface in every photo (owner, 2026-12-25 to 2026-12-27, and
  2026-12-31: "as always"), so the reading at the ground is the depth to water. On 12-26 the
  tape bows near the bottom; a bow makes the reading too long, so the water may have been a little
  higher than 36-1/2" that day, not lower.
- **What it suggests for a wet season:** at the same ratio the 4.24" of mid December would be
  a rise of about 20" to 23". Starting from the 12-28 level, that would put the water about 12"
  to 15" below grade, so the soil survey's 12" to 21" is believable. A crude scaling,
  not a design value. **Replaced 2027-01-02:** such a peak lasts days, and only what lasts weeks counts; see the best estimate above.
- **What it means for the drainfield:** a field wholly in the ground, with 12" of stone and
  6" of cover, has its bottom 18" down and needs the water at 42" or lower (24" separation).
  12-21 and 12-22 only just met that; 12-28 to 1-1 miss it by about 6-1/2" to 7", after one ordinary
  storm and a light rain, and the water has been too high in all seven readings since 12-25. The rule uses the wet-season
  high, which is higher still. This supports the raised
  field expected above, and changes no estimate or drawing.

- **Location: approximate, not mapped yet (owner).** Near the SW property
  corner (216.73' S line / 275.08' W line). Two rough figures were given:
  about 12' from the property corner at about equal angles to both lines, and
  about 20' from the building's SW corner. They do not agree (12' would put it
  about 29' from the office SW block corner), and neither is preferred.
  Whether the hole is inside the OSTDS zone is likely but not established.
  Map it before using any distance from it: tape it to stakes D1, D2 and D3.
- **Water elevation about 20.4 ft NAVD88**, approximate: ground about 23.9 ft
  there (USGS 3DEP 1 m lidar, placed by the county parcel lines, which differ
  from the survey) less 42".
- **Hole (owner):** dug by hand with a post hole digger until the sand was too
  wet to lift out; the digger reached **about 50" below grade**. Water at 42"
  is then about 8" deep in the hole. Sand to the bottom; the hole stops short
  of the finer layer the soil survey maps below about 56" to 63", so it says
  nothing about that layer.
- **Soil out of the hole**, laid out in order, surface at the left:
  [borehole-soil-2026-12-21-1439.jpg](photos/borehole-soil-2026-12-21-1439.jpg)
  (Mon 2026-12-21, 2:39 PM EST). From the photo: dark gray topsoil with roots,
  a mixed zone, then pale yellowish tan, paler and grayer in the last pieces.
  The deeper pieces hold the shape of the digger because they were damp:
  **damp fine sand, not clay (owner, who dug it)**. Depths of the changes not
  measured.
- **Gray layer (owner):** 8" to 16" thick, with thin roots and a few larger,
  softening ones in the top 12"; light golden sand below.
- **No dark brown or black band seen (owner).** Sapelo soil normally has one
  (a spodic horizon; soil survey about 23" to 32"); Albany does not. So this
  hole looks more like Albany than Sapelo. An indication only: the soil
  evaluator classifies the soil and reads the wet-season marks (gray or
  rust-colored spots), which this photo is not good enough to show or rule out.
- **Dead oak (owner, approximate):** on the 216.73' S property line, about 24'
  along it from the SW corner; estimated 36" DBH, trunk about 15' high, dead
  about 5 years, crown fell 2 years ago. About 6' from stake D3. Old roots may run into the zone: tell the septic
  designer, and have it located by the survey.
- **Timing:** the digger was still standing in the hole at 2:39 PM and the
  first water reading was 6 minutes later, so that reading may not have
  settled. The next morning's (about 43", 18 hours later) had time to, and
  agrees within the tape's precision.
- **Precision about +/- 1".** The rim is uneven and the tape leans. The 1"
  difference is within that, so it does not show the water falling. The tape's
  lower end is not legible, but the owner confirms it was just touching the
  water.
- **Rain before the readings** (NOAA / CoCoRaHS): the nearest gauge, Fruit
  Cove 1.9 N, about 2 miles away, had 4.24" in its 12-14 and 12-15 morning
  reports, then about 0.06" from 12-16 through 12-22. So the first two readings follow
  about 6 nearly dry days: not a peak after rain.
- **Season:** Oct 1 to late December rain was about 2.6 to 2.9 times normal at
  Jacksonville Intl, Craig and NAS Jacksonville. This was not a dry-season low.
- **Not the wet-season high water table.** Do not design to 42"; the soil
  evaluator's determination governs.
- Not recorded: when digging started, and the measured depths of the soil
  color changes. Record them with any further readings.
- Next: daily readings from a fixed mark at grade (a stake or a board across the hole)
  until the level has clearly fallen back (the rise stopped by 12-29; perhaps 1/2" down by 1-1); one just before the next storm.
- Photos are reduced copies with the original date and time kept in the file.
  No GPS position was recorded. Originals: PXL_20261221_193953090.jpg
  (soil), PXL_20261221_194539403.jpg and PXL_20261222_132500708.jpg (names are
  in UTC).

## Alternative: ATU with a drip field (2026-12-20, preliminary)
*From: Septic system (OSTDS), SW corner (C-101)*
Rule references are 62-6 F.A.C. (10/04/2024 text). Working hypothesis until
the cedar, the corners and the soil borings are surveyed; the septic designer
(an engineer, for drip) chooses.
- **Train, from the house:** ATU tank near the SW building corner (single
  precast tank: settling, aeration with a small blower, clarifier; e.g. Jet
  J-500CF, 5'-0" x 10'-0 3/8", 1,167 gal; ADU minimum 400 gpd treatment,
  62-6.012 Table IV; tank still 5' from property lines and the building) ->
  visual + audible alarm and a 4" sampling port (62-6.012(2)) -> pump chamber
  (in the ATU tank or separate) with disc filter, timed dosing and automatic
  line flushing -> drip field.
- **Drip field (62-6.009(5)):** engineer-designed; lines 2' apart, emitters
  2' apart, 6-12" cover, continuous loop, air-release valve at the high
  point. Area as for an ATU: **188 SF** in sand (25% off 250, 62-6.012(2)(h)),
  counted to 1' beyond the outer lines; about 9 lines x 20 ft.
  **Setbacks 2' from property lines and foundations**, measured from the
  emitter lines. The owner's stakes now limit it: 414 SF, a little more where it may
  come nearer the building than 5'.
- **Water table:** the 24" separation is measured from the emitter. Water
  table 30": emitters 6" below grade, in-ground, fill 18" past the lines.
  **21" (typical): emitters 3" above grade, a low mound about 10-12" high**
  (18" shoulder past the outer lines, then 2:1), about 400-450 SF overall,
  fits. 12": mound about 18-20" high.
- **Compared with a filled trench system:** trench bottoms need the 24", so
  fill is about 2 ft high with a 4' shoulder past the trenches and slopes
  (62-6.009(3)(f)): about 900-1,000 SF overall even with the ATU's 188 SF of
  trench. Does not fit. An ATU with trenches or a bed has the same problem.
- **PBTS** (e.g. a recirculating media filter): higher treatment, 30-40%
  reductions, engineer and operating permit; worth it if nitrogen limits
  apply. **Nitrogen-reducing media layers** only where a nutrient BMAP
  requires them; the designer confirms whether this part of the Lower St.
  Johns basin does (the permit application must say so).
- **Owner obligations:** biennial operating permit, a maintenance contract
  with an approved entity, inspections (no occupancy without them; a few
  hundred dollars a year); power for the blower and pump (about 1-3 kWh/day,
  its own circuit; no treatment in an outage). Installed cost typically about
  1.5-2.5x a conventional system.
- **Cedar:** drip lines are shallow and narrow, often plowed in; they bend
  around roots and cut far fewer than trenches. A mound over roots still
  harms them, so the shallow, low-fill case is best for the tree.
- **S2 tank idea:** the 5'-wide ATU tank needs the house about 15' from the
  S line (15'-6" if measured to the footing); the pump line to the drip field
  can be any length.

## Commonly available tank sizes
*From: Septic system (OSTDS), SW corner (C-101)*
From DEP's HS20 concrete tank list (10/9/2026), exterior width x length:
900 gal tanks 54"x84" (13-094-52, Medley), 66"x96" (13-045-31), 70"x97";
1,050 gal tanks 60"x108", 66"x110", 70"x103", 66"x114", 66"x123". AA Precast
in Jacksonville lists 48"x136" tanks (905 gal at 32" liquid, 1,101 gal at 40")
and, on DEP's ATU list (9/24/2026), a 60"x120-3/8" 1,167 gal tank housing the
Jet J-500CF ATU (NSF 245). DEP posts only the HS20 and ATU lists online; the
full approved-tank list was not available. 62-6.013 sets no length-to-width
ratio, only a liquid depth of 40" to 84".

## Setbacks (62-6.005, effective 6/8/2026)
*From: Septic system (OSTDS), SW corner (C-101)*
- 5' from property lines (tank and drainfield alike); the exceptions are
  lines on utility easements without underground utilities, and recorded
  shared-system easements. Effluent lines of Sch 40 PVC: 2'.
- 5' from building foundations and pool walls; nothing under buildings, and
  no drainfield under sidewalks, decks or patios.
- Private potable well 75'; public wells 100' / 200'; non-potable well 50'.
  The survey's 1-1/4" well (on the 216.73' line, 29.2' from the SE corner)
  is about 187' away. **Neighbours' wells within 75' of the drainfield
  would block this location; check both adjoining lots.**
- Potable water lines 10' (or sleeved / Sch 40), never within 24"; lines
  within 5' not below the absorption surface. Storm sewer 10' (5' min).
- Surface water 75'; swale, retention and dry-ditch design high water 15';
  groundwater interceptor drains 15'.
- Unobstructed area at least 1.5 times the required absorption area,
  contiguous, in addition to the setbacks; soil between trenches counts.
  The corner holds about 450 SF less the tank (about 400 SF), against 281 SF
  for the ATU-credit area.
- Lot flow: 1,500 gpd/acre with a private well (1,830 gpd for 1.22 ac),
  2,500 with public water; the residence plus 200 gpd for the ADU must fit.
- Duval adds no different property-line distance that I found; the permit
  is through DOH-Duval / FDEP.

## Before design
*From: Septic system (OSTDS), SW corner (C-101)*
Soil evaluation for texture (loading rate) and the seasonal high water
table; trench bottom 24" min above it. If the water table is high, a mound
or filled system needs 4' shoulders and will not fit here. Confirm JEA
central sewer is not available (F.S. 381.00655). Chamber credit (above)
from the chosen product's DOH approval.

## History (superseded)

### Earlier concept (superseded on C-101): nested L trenches, 900 gal tank
*From: Septic system (OSTDS), SW corner (C-101)*
- **Design flow:** 200 gpd (62-6.008 Table I: 2 bedrooms counting the office,
  or 751-1,200 SF; the footprint is 925.8 SF to stucco).
- **Tank:** 900 gal precast, two compartments, 54" x 84" top exterior, 61.5"
  liquid depth (DEP HS20 list tank 13-094-52D-C4, the smallest listed
  900 gal tank), or equal. It sits at the north end of the inner L, 1'-9"
  clear of the trenches, inlet toward the building's SW corner, outlet to a
  distribution box.
- **Drainfield:** three nested L-shaped trenches, 3'-0" wide with 2'-0"
  between them (62-6.014). Each L has one leg parallel to the 216.73' S line
  and one parallel to the 275.08' W line, 5', 10' and 15' inside both
  (the property corner is 77 deg, so each L turns about 103 deg).
  - First (outer) L: S leg 20' from the 5'/5' setback corner, as you set it;
    this leg runs about 5'-2" east of the W wall line extended, well clear
    of the building (about 18' from the footing).
  - Second and third L: S legs stop 2' short of the first (18') to keep
    clear of the roots of the existing trees.
  - W legs run north to the building's SW corner line, the inner one to 1'-9"
    short of the tank.
  - **261 SF of trench bottom.**
- **Setbacks drawn:** 5.0' to the 216.73' S line, 5.0' to the 275.08' W line,
  5.6' to the footing.
- **Sizing:** 261 SF meets the 250 SF conventional requirement in slightly
  limited (sand) soil, so no treatment unit is needed there. In moderately
  limited soil (308 SF) it falls short: an ATU (the Jet J-500CF tank, 5'-0" x
  10'-0", in place of the septic tank) with a PBTS credit would then be
  needed (215 SF at 30%).

  | Soil | conventional | ATU 25% | PBTS 30% | PBTS 40% |
  |---|---|---|---|---|
  | slightly limited (sand, 0.80 gpd/SF) | 250 | 187.5 | 175 | 150 |
  | moderately limited (0.65 gpd/SF) | 308 | n/a | 215 | 185 |

  Open ground needed is 1.5 times each (62-6.005(4)(a)). C-101 carried this table until 2026-12-27; the approved design will replace it.

- **Bent trenches:** 62-6.014 requires a level trench bottom, a level header
  and a distribution box with level outlets; I found nothing that forbids a
  trench with a bend. The septic designer and DOH-Duval decide. The
  fallback, two straight legs each fed from the distribution box, gives the
  same area less the shared corner square.

### Layouts compared
*From: Septic system (OSTDS), SW corner (C-101)*
| Layout | Tank | Trench bottom |
|---|---|---|
| six E-W trenches (first pass) | 5'-4" x 9'-6" | 188 SF |
| three trenches along the W line | ATU 5'-0" x 10'-0" | 202.5 SF |
| three trenches along the W line | 900 gal 4'-6" x 7'-0" | 222 SF |
| nested L, legs ending at the W wall line | 900 gal 4'-6" x 7'-0" | about 259 SF |
| **nested L, first S leg 20', others 18' (drawn)** | **900 gal 4'-6" x 7'-0"** | **261 SF** |
