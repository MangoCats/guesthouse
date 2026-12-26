# CMU2 cost-down changes

One row for each change from the CMU design, in the order they were made. The numbers are the ones in
[CHANGELOG.md](CHANGELOG.md). CMU2-1 set up this folder and changed nothing in the design.

Prices are not kept here: each change has its own line in the local cost estimate (`estimate/`, not in git),
under the same number.

**Kinds**

- **Swap:** something cheaper takes its place.
- **Owner supplies:** you buy it, the contractor installs it.
- **Owner builds:** you do the work.
- **Put off:** left out for first occupancy. The money is spent later, not saved for good.

| No. | Change | Kind | Sheets | Built now, ready for later | To add it later |
|---|---|---|---|---|---|
| CMU2-2 | Plain electric water heater instead of a heat pump one | Swap | M-103, P-101, P-102, E-101, A-601 | Alcove and panel opening sized for the larger heat pump heater; 240 V, 30 A circuit; stops and unions; 28" pan; condensate line through the W wall, capped | Drain the heater, undo the unions, lift the work table out and take the panel off; set the new heater; uncap the condensate line |
| CMU2-3 | The owner supplies the water heater: new, already bought, brought to the site when needed | Owner supplies | M-103, A-601, P-101 | | Does not apply |
| CMU2-4 | No intake or exhaust duct, hood, boot or grilles | Put off | M-103, P-101, E-102 | Kitchen cove at full size, its bottom and front screwed on, not glued; two framed openings over the panel's header, covered with plywood; water lines on the wall behind the duct's space; the N wall over the high windows kept clear | Take off the cove's front and bottom and the two covers, hang the ducts, cut the 30 x 8 grille into the cove's front |
| CMU2-5 | No sound seal on the water heater panel: one screwed plywood sheet | Put off | A-601, M-103 | Panel frame set back for the thicker panel | Vinyl sound barrier, plywood plug and gaskets (A-601 detail) |
| CMU2-6 | EIFS (synthetic stucco) on 1-1/2" standard EPS foam, ultra-high-impact mesh on the bottom 6 ft, instead of 1/2" cement stucco on lath over the same foam | Swap | A-301, A-601, A-201 to A-205 | | Does not apply |

**Before the plumber's rough-in:** the data sheet of the heater you have (gallons, watts, diameter, height,
where its pipes connect). The sheets assume a usual tall 50 gallon tank, 21" x 59", 4,500 W.

**Before the EIFS is ordered:** the system by name, with its Florida approval over concrete block at this
house's wind pressures and both meshes in it ([notes/envelope.md](notes/envelope.md)).

**Before the permit:** run the energy calculation with this heater
([notes/mechanical.md](notes/mechanical.md), "plain electric water heater").
