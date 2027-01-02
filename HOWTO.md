# HOWTO — Common Tasks Reference

Step-by-step instructions for common but complex tasks in the ADU project. Consult this before researching the codebase from scratch.

**Seed vs. live:** The database (`app/adu.db`) is the sole source of truth for
building geometry (see CURVED.md § DB Authority). Sections marked **[SEED]**
below edit the `floorplan/` seed modules — those changes only take effect after
File → Reset Database and do **not** alter the currently loaded design. To
change the live design, use the app (canvas tools, constants table, REST API)
— see [Section 17](#17-editing-the-live-design-db--app).

## Table of Contents

1. [Adding a Dimension Line](#1-adding-a-dimension-line)
2. [Identifying Wall Faces and Coordinates](#2-identifying-wall-faces-and-coordinates)
3. [Adding an Interior Wall](#3-adding-an-interior-wall) [SEED]
4. [Adding an Opening](#4-adding-an-opening)
5. [Adding an Appliance or Furniture Item](#5-adding-an-appliance-or-furniture-item) [SEED]
6. [Wall Construction Detail Drawing](#6-wall-construction-detail-drawing)
7. [Verifying Changes](#7-verifying-changes)
8. [Adding Text Captions to site_plan.pdf](#8-adding-text-captions-to-site_planpdf)
9. [Getting Rotation Direction Right](#9-getting-rotation-direction-right)
10. [Changing Exterior Wall Thickness](#10-changing-exterior-wall-thickness)
11. [Contributing to This Document](#11-contributing-to-this-document)
12. [Rotation-Invariant Placement](#12-rotation-invariant-placement)
13. [Modifying F-Series Outline Geometry](#13-modifying-f-series-outline-geometry)
14. [Updating d² Regression Tests](#14-updating-d²-regression-tests)
15. [Adding a New Generator to gen_all.py](#15-adding-a-new-generator-to-gen_allpy)
16. [Debugging a Failed Test](#16-debugging-a-failed-test)
17. [Editing the Live Design (DB / App)](#17-editing-the-live-design-db--app)

---

## 1. Adding a Dimension Line

Dimensions are database elements (type `'dimension'`) whose endpoints are
**anchors** resolved by `_resolve_anchor()` in `app/engine.py`. There are two
ways to add one:

### A. Live path — user dimension (app)

Use the app's dimension tool, or `POST /api/elements` with
`type='dimension'` and `properties` containing `start_anchor` / `end_anchor`.
Anchors support five types: `point`, `wall_face`, `opening_face`,
`line_intersection`, `computed` (see `app/ARCHITECTURE.md` § Anchor resolution
and `app/FORMULAS.md` § Point specs). User dimensions auto-name `UD1`, `UD2`, …

### B. Builtin dimension (seeded set)

**File:** `app/labels.py` — `BUILTIN_DIMENSIONS` list. Each entry is a dict
with `name`, `variant` (None = all variants), `start_anchor`, `end_anchor`,
and optional `label_prefix`. Missing builtins are seeded on startup, so adding
an entry takes effect on next server start without a full DB reset.

### Example (real code, `app/labels.py`)

```python
# dim01: IW1-north → W9 (vertical probe east of F9-F11 midpoint)
{
    "name": "dim01", "variant": None,
    "start_anchor": {
        "type": "line_intersection",
        "line1_point": {"face_mid": "IW1", "face": "north"},
        "line1_dir": {"face_along": "IW1", "face": "north"},
        "line2_point": _F9F11_MID_OFFSET, "line2_dir": "north",
    },
    "end_anchor": {
        "type": "line_intersection",
        "line1_point": "W9", "line1_dir": "east",
        "line2_point": _F9F11_MID_OFFSET, "line2_dir": "north",
    },
},
```

Labels are formatted feet-inches automatically (`fmt_dist` /
client `fmtFtIn`); a `label_prefix` such as `"CLOSET "` may be prepended.

### C. Legacy/standalone path [SEED]

The standalone renderer computes endpoints in
`floorplan/gen_floorplan.py:compute_dimension_endpoints()` (wall-relative
`seg_vecs`/`offset_pt`/`line_isect` math, two named endpoints per dimension)
and draws them with the `dim_line_h` / `dim_line_v` helpers. All parameters
are in survey coordinates (E/N feet); `to_svg()` conversion is internal.
This path only affects the seed/reference output — keep it in sync with the
builtin anchor spec if the dimension should appear in both.

---

## 2. Identifying Wall Faces and Coordinates

Understanding which coordinate to use for "east face of X wall" is the most common source of confusion.

### Perimeter walls (WALL_OUTER thick, F-series outer / W-series inner)

The outline traverses CW (as viewed from above): F1 → F2 → F5 → ... → F18 → F1. The interior is on the **right** side. (There are no F3/F4 or F19/F20 points.)

| Wall side of building | Outer (exterior) face | Inner (interior) face |
|-|-|-|
| **West** (F2-F5) | `pts["F<n>"][0]` (smaller easting) | `pts["W<n>"][0]` (larger easting) |
| **East** (F14-F15) | `pts["F<n>"][0]` (larger easting) | `pts["W<n>"][0]` (smaller easting) |
| **North** (F6-F7, F9-F10) | `pts["F<n>"][1]` (larger northing) | `pts["W<n>"][1]` (smaller northing) |
| **South** (F18-F1) | `pts["F<n>"][1]` (smaller northing) | `pts["W<n>"][1]` (larger northing) |

**Key insight:** For walls on the west side (F2-F5), the "east face" is the **inner** face at `pts["W<n>"]`, not the F-series point.

### Interior walls

Interior wall positions are computed in `floorplan/layout.py` and returned in the `InteriorLayout` NamedTuple. Every wall, appliance, and furniture item is a `Wall` NamedTuple (defined in `shared/types.py`) with both polygon corners and axis-aligned bounding box:

```python
class Wall(NamedTuple):
    poly: list[Point]  # [SW, SE, NE, NW] corners
    w: float; s: float; e: float; n: float  # axis-aligned bounding box
```

Access via `layout.<field>.w`, `.s`, `.e`, `.n` for bounding box, or `layout.<field>.poly` for the corner polygon.

| Wall | Thickness | West face | East face | South face | North face | Polygon |
|-|-|-|-|-|-|-|
| **IW1** (horizontal) | 6" | `layout.iw1.w` | `layout.iw1.e` | `layout.iw1.s` | `layout.iw1.n` | `layout.iw1.poly` |
| **IW2** (vertical) | 6" | `layout.iw2.w` | `layout.iw2.e` | `layout.iw2.s` | `layout.iw2.n` | `layout.iw2.poly` |
| **IW2O** (oblique, IW2→IW2S) | 6" | `layout.iw2o.w` | `layout.iw2o.e` | `layout.iw2o.s` | `layout.iw2o.n` | `layout.iw2o.poly` |
| **IW2S** (shower section) | 6" | `layout.iw2s.w` | `layout.iw2s.e` | `layout.iw2s.s` | `layout.iw2s.n` | `layout.iw2s.poly` |
| **IW3** (perp. to W18-W1) | 4" | `layout.iw3.w` | `layout.iw3.e` | `layout.iw3.s` | `layout.iw3.n` | `layout.iw3.poly` |
| **IW4** (vertical) | 4" | `layout.iw4.w` | `layout.iw4.e` | `layout.iw4.s` | `layout.iw4.n` | `layout.iw4.poly` |
| **IW5** (horizontal) | 3" | `layout.iw5.w` | `layout.iw5.e` | `layout.iw5.s` | `layout.iw5.n` | `layout.iw5.poly` |
| **IW6** (horizontal) | 1" | `layout.iw6.w` | `layout.iw6.e` | `layout.iw6.s` | `layout.iw6.n` | `layout.iw6.poly` |
| **IW7** (par. to W18-W1) | 3" | `layout.iw7.w` | `layout.iw7.e` | `layout.iw7.s` | `layout.iw7.n` | `layout.iw7.poly` |
| **IW8** (horizontal) | 6" | `layout.iw8.w` | `layout.iw8.e` | `layout.iw8.s` | `layout.iw8.n` | `layout.iw8.poly` |
| **IW9** (perp. to W18-W1) | 3" | `layout.iw9.w` | `layout.iw9.e` | `layout.iw9.s` | `layout.iw9.n` | `layout.iw9.poly` |
| **IW11** (N-S) | 4" | `layout.iw11.w` | `layout.iw11.e` | `layout.iw11.s` | `layout.iw11.n` | `layout.iw11.poly` |
| **IW12** (perp. to IW11) | 4" | `layout.iw12.w` | `layout.iw12.e` | `layout.iw12.s` | `layout.iw12.n` | `layout.iw12.poly` |

Appliances and furniture also use `Wall`: `layout.dryer`, `layout.washer`, `layout.ctr`, `layout.dresser`, `layout.bed`.

### Room-relative references

| Reference | Variable | Notes |
|-|-|-|
| Counter east edge | `layout.ctr.e` | |
| Counter north edge | `layout.ctr.n` | |
| Counter south edge | `layout.ctr.s` | Same as `pts["W1"][1]` |
| Bedroom center E-W | `(layout.iw3.e + layout.iw4.w) / 2` | |
| Inner south wall | `pts["W1"][1]` | |
| Inner west wall | `pts["W2"][0]` | |

---

## 3. Adding an Interior Wall

**[SEED]** This section covers the seed/reference modules only. In the live
design, interior walls are DB elements with `wall_rect` formulas — add one via
the app's Draw Wall tool or `POST /api/interior-walls` (auto-names IW13,
IW14, …); see [Section 17](#17-editing-the-live-design-db--app).

Seed interior wall positions are computed in `floorplan/layout.py` and rendered in `floorplan/gen_floorplan.py` (`_render_walls` function).

### Step-by-step

1. **Add a constant** for any new offset/dimension in `floorplan/constants.py`.

2. **Add a field** to the `InteriorLayout` NamedTuple in `floorplan/layout.py`:
   ```python
   mywall: Wall
   ```

3. **Compute the position** in `compute_interior_layout()` in `layout.py` using `_make_wall`:
   ```python
   mywall_sw = <southwest corner>
   mywall_se = <southeast corner>
   mywall_ne = <northeast corner>
   mywall_nw = <northwest corner>
   # _make_wall computes the bounding box automatically
   ```
   Then in the return statement: `mywall=_make_wall([mywall_sw, mywall_se, mywall_ne, mywall_nw])`

4. **Render** in `_render_walls()` in `gen_floorplan.py`:
   ```python
   wall_poly(out, layout.mywall.poly, to_svg)
   ```

5. **Add the polygon to `compute_iw_area()`** in `gen_floorplan.py` so its area is subtracted from the interior area.

6. **Add tests** in `tests/test_layout.py`.

### Wall thickness constants

Import from `floorplan/constants.py`:
- `WALL_3IN` = 3" (0.25')
- `WALL_4IN` = 4" (1/3')
- `WALL_6IN` = 6" (0.5')

---

## 4. Adding an Opening

**Live path:** openings are DB elements with `wall_opening` formulas
(see `app/FORMULAS.md`). Create via the app or `POST /api/openings`; door
configuration (leaf width, hinge, swing, single/double) lives in the `doors`
table (`POST /api/doors`).

Openings are rendered as light-blue rectangles (`rgb(220,235,255)`) with `#4682B4` stroke. They cut through the wall from outer (F-series) to inner (W-series) face.

The current design has **12 outer openings** (O1–O11 plus O8A) and
**7 rough openings** (RO1–RO7).

### Types (seed modules)

- `OuterOpening(name, seg_start, seg_end, poly)` — perimeter wall opening
- `RoughOpening(name, bbox, wall_name, orientation)` — interior wall rough opening
- `WallOpening(name, seg_idx, t_start, t_end)` — parametric form used by `walls/gen_walls.py`

### Adding a perimeter opening [SEED]

1. Add the opening definition in `compute_outer_openings()` in `floorplan/openings.py`.
2. The function returns `OuterOpening` objects with 4-vertex polygons in survey coords.
3. Both `gen_floorplan.py` and `gen_walls.py` consume openings from this single source — no need to update two places.

### Adding a rough opening (interior wall) [SEED]

1. Add the opening in `compute_rough_openings()` in `floorplan/openings.py`.
2. Update rendering in `_render_walls()` in `gen_floorplan.py` and `_render_interior_walls()` in `walls/gen_walls.py`.

### Tests

Opening tests are in `tests/test_gen_floorplan.py` and `tests/test_gen_walls.py` (outer opening set, rough opening set, segment index validity, parametric ranges).

---

## 5. Adding an Appliance or Furniture Item

**[SEED]** In the live design, items are DB elements with `item_rect` /
`item_circle` / shape formulas, placed via the app's catalog tool
(`app/static/js/catalog.js`, backed by the `catalog_items` table) — see
[Section 17](#17-editing-the-live-design-db--app). This section covers the
seed renderer.

**File:** `floorplan/gen_floorplan.py` (appliances section)

**Important:** All positions must be defined relative to wall segments using direction vectors, never using raw coordinate indexing (`pts[...][0]`, `pts[...][1]`) or hardcoded angles. See [Section 12](#12-rotation-invariant-placement) for the full pattern.

### Rectangle items (washer, dryer, bed)

1. Compute the item's anchor point using `seg_vecs()` + `offset_pt()` relative to the nearest wall segment or interior wall polygon face.
2. Build the bounding box from the anchor using direction vectors:
   ```python
   item_nw = offset_pt(anchor, depth, wall_inward)
   item_se = offset_pt(anchor, -width, wall_along)
   ```
3. Convert to SVG and render:
   ```python
   sx1, sy1 = to_svg(item_nw[0], item_nw[1])
   sx2, sy2 = to_svg(item_se[0], item_se[1])
   sw = sx2 - sx1; sh = sy2 - sy1
   out.append(f'<rect x="{sx1:.1f}" y="{sy1:.1f}" width="{sw:.1f}" height="{sh:.1f}"'
              f' fill="rgba(100,150,200,0.2)" stroke="#4682B4" stroke-width="0.8"/>')
   ```
4. Add a centered label.

**Note:** SVG y-axis is inverted from northing. `to_svg(e, n)` handles this, but the NW corner (max northing) maps to the SVG top-left (min y).

### Circular items (water heater)

Use `<circle>` with `cx`, `cy` from `to_svg()` and radius converted via the scale factor.

### Rotated items (chair, loveseat, rocker)

Compute the SVG rotation angle from a wall direction vector using `_svg_angle()`, then apply an SVG `rotate()` transform. See [Section 12](#12-rotation-invariant-placement) for details.

---

## 6. Wall Construction Detail Drawing

**Files:** `walls/gen_walls.py`, `shared/wall_shells.py`, `floorplan/constants.py` (seed) / DB `constants` table (live)

The wall detail drawing (`walls/walls.svg`) shows the double-shell 3D-printed concrete outer wall construction at 1:72 scale.

### Wall construction model

- **Outer shell**: `SHELL_THICKNESS` (2") concrete (F-series to S-series boundary)
- **Air gap**: `AIR_GAP` (seed default `WALL_OUTER - 2*SHELL_THICKNESS`; a live DB constant that can be set independently — e.g. 6" in the Mark10 config)
- **Inner shell**: `SHELL_THICKNESS` (2") concrete (G-series to W-series boundary)
- **Total**: `WALL_OUTER` (adjustable 8"–12", see [Section 10](#10-changing-exterior-wall-thickness))

Four concentric boundary paths trace the building perimeter:

| Path | Point series | Inset from F | Description |
|-|-|-|-|
| Outer face of outer shell | F-series | 0 | Existing `outline_segs` |
| Inner face of outer shell | S-series | `SHELL_THICKNESS` | `compute_inset_path(..., SHELL_THICKNESS, "S")` |
| Outer face of inner shell | G-series | `SHELL_THICKNESS + AIR_GAP` | `compute_inset_path(..., SHELL_THICKNESS + AIR_GAP, "G")` |
| Inner face of inner shell | W-series | `WALL_OUTER` | Existing `inner_segs` |

### Construction constants

Defined in `floorplan/constants.py` (seed) and the DB `constants` table (live):

- `SHELL_THICKNESS` = 2/12 ft (2") — constant regardless of wall thickness
- `AIR_GAP` = `WALL_OUTER - 2*SHELL_THICKNESS` (seed formula; live value stored in DB)
- `OPENING_INSIDE_RADIUS` = 10/304.8 ft (10mm) — legacy default; per-type cap radii
  (`OPENING_DOOR_OUTER_R`, `OPENING_DOOR_INNER_R`, `OPENING_WINDOW_OUTER_R`,
  `OPENING_WINDOW_INNER_R`) allow door/window × outer/inner shell adjustment

### Opening U-turn corners

At each opening boundary, the shells connect via 90-degree corner turns:

- **Inside radius** (`R_in`): `OPENING_INSIDE_RADIUS` (10mm)
- **Outside radius** (`R_out`): `R_in + SHELL_THICKNESS`
- The turned outside face is flush with the opening boundary
- `uturn_polygon()` in `shared/wall_shells.py` builds the U-turn as a single closed polygon using quarter-circle arcs

### Modifying wall constants

1. **Live:** edit the constant in the app's Constants tab (or `PUT /api/constants/<name>`), then regenerate (`python gen_all.py` or the app's Regenerate menu). **Seed:** edit `floorplan/constants.py` (affects Reset Database only).
2. Run `python -m pytest tests/test_gen_walls.py` to verify

### Adding/modifying openings

Opening positions are defined in `floorplan/openings.py` (single source of truth). `walls/gen_walls.py` imports openings via `outer_to_wall_openings()` which converts them to parametric `WallOpening` objects. Each opening maps to a parametric range `(t_start, t_end)` along its outline segment. See Section 4 for details.

---

## 7. Verifying Changes

After any geometry or layout change, regenerate and inspect all outputs:

```bash
python gen_all.py
```

`gen_all.py` reads the DB (`app/adu.db`), captures `git describe --always
--dirty=-DEV` once into `.git_describe`, runs the **in-process** generators
with DB-built `GeneratorData` (floorplan variants, walls, span, roof, site
plan, SCAD flat/2:12, survey path), then runs the remaining scripts as
**subprocesses** (survey variants, points PDF, scad views/line drawings,
3views, plumbing, glTF, Blender). Finally it renders PDFs (site plans,
3views) to 1920px PNGs. The single cached describe value keeps all title
blocks on the same version even though writing the first SVG dirties the
working tree.

**See `GENERATORS.md` for the authoritative script → output → data-source
table.**

Individual scripts can also be run standalone (e.g. `python
floorplan/gen_floorplan.py`) — they fall back to a live `git describe` if the
cache file is absent, and use the seed `floorplan/` modules rather than the
DB, so standalone output may differ from the live design.

The floorplan script prints:
- Outer/inner/wall areas (sanity check for area subtraction)
- All F-series and W-series point coordinates (verify geometry)

The walls script prints:
- Shell and gap dimensions
- Opening corner radius

Open `floorplan/floorplan.svg`, `survey/path_area.svg`, `walls/walls.svg`, and `span/span.svg` to visually inspect.

---

## 8. Adding Text Captions to site_plan.pdf

**File:** `site/gen_site_plan.py`

The site plan overlays the building outline on a copy of `site/site_survey.pdf` using pymupdf (fitz). Adding rotated text captions has several pitfalls.

### Use `page.insert_text` with `morph`, not `TextWriter`

`TextWriter.write_text()` with `morph` produces incorrect positions on pages copied from other PDFs (the text is displaced hundreds of points from the intended location). Use `page.insert_text()` with its `morph` parameter instead — this works correctly on copied pages.

```python
page.insert_text(
    fitz.Point(x, y),
    text, fontname="helv", fontsize=8, color=(0, 0, 0),
    morph=(fitz.Point(pivot_x, pivot_y), fitz.Matrix(angle_degrees)))
```

### Morph rotation convention

`fitz.Matrix(angle)` rotates anti-clockwise in the visual (on-screen) sense. On the survey-copied page:

- Positive angle = visually anti-clockwise (text tilts upward to the right)
- Negative angle = visually clockwise (text tilts downward to the right)

To match the survey's perpendicular-distance captions (46.7', 39.5', etc.), compute the perpendicular direction angle and **negate** it:

```python
perp_deg = math.degrees(math.atan2(dy_pdf, dx_pdf))  # PDF coords (y-down)
morph=(pivot, fitz.Matrix(-perp_deg))                 # negate for correct visual rotation
```

### Centering text at a point

To center text horizontally at `(cx, cy)`:

```python
tw = fitz.get_text_length(text, fontname="helv", fontsize=fs)
page.insert_text(
    fitz.Point(cx - tw / 2.0, cy + fs / 3.0),  # offset left by half width, down by ~1/3 font size
    text, ...,
    morph=(fitz.Point(cx, cy), fitz.Matrix(angle)))
```

The morph pivot should be at the intended center `(cx, cy)`. The text origin is offset by half the text width; the morph rotation keeps the center fixed.

### Coordinate system

All positions in `gen_site_plan.py` use PDF coordinates (x-right, y-down from top-left). The survey scale is 2.4 PDF points per foot (72 pts/inch ÷ 30 ft/inch). Building coordinates are transformed via `building_to_pdf()`.

---

## 9. Getting Rotation Direction Right

Rotation direction errors are common when adding door swings, casement windows, or any arc that should swing "inward" vs "outward" relative to the building. The issue is that the math is correct in isolation but the sign is backwards for the intended physical direction.

### The pattern

A typical swing illustration has:

- **Hinge point** — fixed corner
- **Closed direction** — unit vector from hinge toward the closed-end corner
- **Cross direction** — unit vector perpendicular to the wall, pointing inward or outward
- **Sweep angle** — how far to rotate (90° for doors, 45° for casement windows)

The rotation angle sign determines whether the free end swings inward or outward.

### How to determine the sign

1. Compute the **closed direction** (`c_dir`) and the **target direction** (the direction you want the swing to go — e.g., inward for doors, outward for casements).

2. Take the 2D cross product to find the rotation sense:
   ```python
   cross = c_dir[0] * target_dir[1] - c_dir[1] * target_dir[0]
   ```

3. **Positive cross** → the target is CCW from the closed direction → use `rot_sign = +1`.
   **Negative cross** → the target is CW → use `rot_sign = -1`.

4. Apply the rotation:
   ```python
   angle = rot_sign * sweep_angle
   open_dir = (c_dir[0] * cos(angle) - c_dir[1] * sin(angle),
               c_dir[0] * sin(angle) + c_dir[1] * cos(angle))
   ```

### Common mistake: confusing inward and outward

The "inward direction" is computed as the vector from the outer face midpoint to the inner face midpoint:

```python
outer_mid = ((poly[0][0] + poly[1][0]) / 2, (poly[0][1] + poly[1][1]) / 2)
inner_mid = ((poly[2][0] + poly[3][0]) / 2, (poly[2][1] + poly[3][1]) / 2)
inward_dir = normalize(inner_mid - outer_mid)
```

- To swing **inward** (into the building, e.g., interior doors): use `inward_dir` as the target direction.
- To swing **outward** (away from the building, e.g., casement windows): **negate the sign**. Either use `-inward_dir` as the target, or flip the `rot_sign`:
  ```python
  rot_sign = -1 if cross > 0 else 1   # outward = opposite of inward
  ```

### Quick sanity check

Before committing, verify the swing direction by reasoning about one concrete case. For example, on the east wall (F14-F15):

- Closed direction is **north** (along the wall)
- Inward direction is **west** (toward building center)
- Outward direction is **east** (away from building)
- A casement that should swing east: the free end should rotate CW from north → rot_sign should be **-1**

If the cross product of (north, east) = `(0)(0) - (1)(1) = -1` (negative), then the outward formula `rot_sign = -1 if cross > 0 else 1` gives `+1`. But wait — that rotates CCW from north, which goes west (inward), not east. So for outward you need the opposite: `rot_sign = -1 if cross > 0 else 1` applied to the **inward** cross gives the correct outward rotation. The key insight: compute the cross product against the **inward** direction, then negate.

### Existing examples

- **Interior doors** (RO3, RO4, RO5 in `_render_openings`): swing inward, 90° arcs, use `JAMB_COLOR`.
- **Casement windows** (O8, O9, O10 in `_render_openings`): swing outward, 45° arcs, use `OPENING_STROKE` color. The rotation sign is flipped relative to the inward cross product.

---

## 10. Changing Exterior Wall Thickness

The exterior wall thickness is the `WALL_OUTER` constant (valid range:
8"–12"), with the air gap in `AIR_GAP`.

### Live path (the normal way)

Edit `WALL_OUTER` (and `AIR_GAP` if desired) in the app's Constants tab or via
`PUT /api/constants/WALL_OUTER`. The mechanism, implemented in
`app/gen_provider.py` (see the "Outer-wall airgap parameterization" step in
`build_generator_data()`):

- The outline chain defines the exterior at the **8" design-baseline** wall.
- When `WALL_OUTER` exceeds the baseline, the exterior outline is offset
  **outward** by `WALL_OUTER − 8"`, so the interior (W-series) face stays
  fixed.
- Derived values (`WALL_EXTRA`, `CORNER_SW_R`, …) are computed on the fly by
  `_derive_constant()` in `app/gen_provider.py` / `app/engine.py` — they are
  not separate editable constants.

### Seed path [SEED]

Edit one line in `floorplan/constants.py`:

```python
WALL_OUTER = 8.0 / 12.0           # 8" outer wall (adjustable: 8"-12")
```

`WALL_EXTRA = WALL_OUTER - 8/12` and `AIR_GAP = WALL_OUTER -
2*SHELL_THICKNESS` follow automatically. This affects only a freshly reset
database and standalone script runs.

### Key invariant

**W-series points do not move** when wall thickness changes. Changing
`WALL_OUTER` only moves F-series points outward (or inward), preserving all
interior dimensions.

### After changing

1. Run tests: `python -m pytest tests/ -x`
2. If seed geometry changed: update regression expectations in
   `tests/test_outline.py` and `tests/test_gen_walls.py` (wall polygon count),
   and run `python tests/update_d2.py` (see [Section 14](#14-updating-d²-regression-tests)).
3. Regenerate outputs: `python gen_all.py`

### Wall polygon count

The wall polygon count (tested in `test_gen_walls.py::test_wall_polygon_count`) may change at different thicknesses. Wider walls increase the U-turn trim distance (`R_out / seg_len`), which can eliminate small solid wall ranges between openings. To investigate, count polygons per segment:

```python
from shared.wall_shells import openings_on_seg, solid_ranges
# For each LineSeg with openings, check if adjusted ranges survive:
# t_e_adj > t_s_adj + 1e-9 after delta_t = R_out / seg_len trim
```

---

## 11. Contributing to This Document

**For future agents:** If you encounter a complex task that required significant codebase research and is not already covered here, please add a new section documenting the procedure. Follow the existing format:

1. Add an entry to the Table of Contents.
2. Write a section with:
   - Which file(s) to edit
   - The relevant helper functions or patterns
   - Step-by-step instructions
   - A concrete code example from the codebase
3. Keep instructions concise and focused on the "how", not the "why" — the architecture is documented in `CURVED.md`.
4. Mark seed-module procedures **[SEED]** and say what the live (DB/app) equivalent is.

---

## 12. Rotation-Invariant Placement

All positions in the floorplan are defined relative to wall segments using direction vectors. This ensures geometry remains correct if the building outline is rotated or if wall angles change.

### Core functions (`shared/geometry.py`)

```python
def seg_vecs(p1, p2):
    """Along-direction and CW-inward normal for segment p1->p2."""
    dx, dy = p2[0] - p1[0], p2[1] - p1[1]
    length = math.sqrt(dx*dx + dy*dy)
    along = (dx/length, dy/length)
    inward = (dy/length, -dx/length)    # CW-right perpendicular
    return along, inward

def offset_pt(origin, dist, direction):
    """Offset point by dist along direction vector."""
    return (origin[0] + dist*direction[0], origin[1] + dist*direction[1])
```

- `seg_vecs(p1, p2)` returns two unit vectors: `along` (direction from p1 to p2) and `inward` (CW-right perpendicular, which points into the building for the CW outline traversal).
- `offset_pt(origin, dist, direction)` moves a point by `dist` feet along a direction vector.
- `line_isect(p1, d1, p2, d2)` finds the intersection of two lines defined by point + direction.

### Positioning pattern

**Step 1: Get wall direction vectors**

```python
# From W-series perimeter wall points:
w9w10_al, w9w10_in = seg_vecs(pts["W9"], pts["W10"])   # north wall

# From interior wall polygon faces:
_iw4_w_al, _iw4_w_out = seg_vecs(layout.iw4.poly[3], layout.iw4.poly[0])  # IW4 west face
```

Interior wall polygons are ordered `[SW, SE, NE, NW]`. Face vectors:
- **West face**: `seg_vecs(poly[3], poly[0])` — NW to SW, outward = west
- **East face**: `seg_vecs(poly[1], poly[2])` — SE to NE, outward = east
- **North face**: `seg_vecs(poly[3], poly[2])` — NW to NE, CW = south; negate for outward = north
- **South face**: `seg_vecs(poly[0], poly[1])` — SW to SE, CW = north; negate for outward = south

**Step 2: Position using offsets**

```python
# Single-wall anchor: offset from a wall point
hamper_pos = offset_pt(pts["W2"], 2.0/12.0, w2w3_in)    # 2" inward from W2

# Two-wall anchor: offset from wall intersection corner
corner = line_isect(layout.iw4.poly[3], _iw4_w_al,
                    layout.iw1.poly[3], _iw1_n_al)
item_pos = offset_pt(offset_pt(corner, d_w, _iw4_w_out), d_n, _iw1_n_out)
```

**Step 3: Compute SVG rotation from wall direction**

```python
def _svg_angle(along):
    """SVG rotation angle (degrees, CW) for a direction vector."""
    return -math.degrees(math.atan2(along[1], along[0]))

desk_angle = _svg_angle(w16w17_al)   # desk aligns with W16-W17 wall
```

### Local anchor helpers

Each render function defines local helpers for its reference walls:

- `_render_kitchen` uses `_iwp(d_along, d_inward)` — offset from IW1/W9 intersection along the north wall.
- `_render_furniture` uses `_lwp(d_w, d_n)` — offset from IW4/IW1 corner along their outward directions; and `_nwp(d_along, d_inward)` — offset from W9 along the north wall.
- `_render_appliances` uses direct `offset_pt` calls from wall polygon faces.

### What NOT to do

- **Raw coordinate indexing**: `pts["W9"][0]`, `pts["W9"][1]` — fragile if walls are not axis-aligned.
- **Hardcoded angles**: `rotate(30, ...)` — derive from `_svg_angle(wall_along)` instead.
- **BBox face references for positioning**: `layout.iw5.w`, `layout.iw5.n` — use `seg_vecs` on the polygon face instead. This applies to ALL position definitions including dimension line endpoints.
- **Cardinal direction arithmetic**: `item_e = wall_e + gap` — use `offset_pt(wall_pt, gap, wall_outward)`.

### Existing examples

| Item | Reference wall | Pattern |
|------|---------------|---------|
| Kitchen appliances | W9-W10 (north wall) | `_iwp(d_along, d_inward)` from IW1/W9 corner |
| Sofa, loveseat | IW4 west + IW1 north | `_lwp(d_w, d_n)` from IW4/IW1 corner |
| Desk | W16-W17 | `_svg_angle(w16w17_al)` for rotation |
| Chair | W11-W12 chord | `_svg_angle(w12w13_al) - 45` for rotation |
| Water heater | IW2 east face | Line-circle intersection along `_iw2_e_al` |
| Washer/dryer | W2-W3 + W9-W10 | `offset_pt` along wall vectors |

---

## 13. Modifying F-Series Outline Geometry

**Live path:** the outline lives in the DB `outline_chain` table, edited via
the app's Outline tab, F-point dragging, or `PUT /api/outline/<seq>` /
`add-point` / `DELETE`. Closure is re-solved by `app/outline_solver.py` on
every edit. The live chain may have more segments than the seed (saved
configs add points).

**Seed file [SEED]:** `floorplan/geometry.py`

The seed F-series outline is a chain of 18 line/arc segments starting at F2, traversing CW, and closing back to F2. All segment parameters are explicit constants. Only two values are computed at runtime: `d_F2_F5` and `d_F18_F1` (the closure solver).

### Architecture

```
Segment definitions (hardcoded)  →  Chain  →  Closure solver (d_F2_F5, d_F18_F1)  →  Walk  →  F-series points
```

There are no other runtime solvers. Tangency is automatic (each segment starts where the previous ended). Closure is the only runtime computation.

### Making a change

1. **Identify which segment parameters change.** A change request may specify constraints like "keep F9-F18 fixed" — use these to derive the new parameter values.

2. **Derive new values.** Use `_chain_offset()` or algebraic computation to find segment parameters that satisfy the change request. Verify by walking the chain and checking all constraints.

3. **Hardcode the results.** Replace the old segment parameter values with the new ones. Do NOT add runtime solvers to enforce the change-request constraints — the constraints were only needed to derive the values.

4. **Verify closure and tangency.** Run tests. The closure solver automatically adjusts `d_F2_F5` and `d_F18_F1`. All other points follow from the chain walk.

5. **Update regression tests.** Points that changed need updated expected values in `test_outline.py`, `test_d2_regression.py`, and `test_gen_site_plan.py`.

### Example: changing an arc sweep

To change the C5 sweep from `arctan(9)` to `π/2` while keeping F9-F18 fixed:

1. Compute the old F5→F9 E-displacement (since F9.E must stay the same)
2. With the new sweep, derive the new F6→F7 line length: `L = old_dE - R_C5 - R_C7 - R_C8`
3. Replace the old sweep and line length values in the chain
4. All other segments stay the same → F9-F18 positions are preserved
5. The closure solver recomputes `d_F2_F5` and `d_F18_F1`

### What NOT to do

- **Do not add runtime solvers** for constraints from a change request (e.g., "solve for R_C10 and L_F12F13 to maintain F7→F14 displacement"). Derive the values once, hardcode them, discard the solver.
- **Do not retain a "reference chain"** from a previous geometry state. The current segment definitions ARE the geometry.
- **Do not couple segment parameters** via runtime constraints (e.g., NS_CLEAR_SPAN adjusting d_F14F15). Each segment parameter is independent after derivation.

---

## 14. Updating d² Regression Tests

**Script:** `tests/update_d2.py`

After any geometry or layout change, d² regression values in test files may need updating. The `update_d2.py` script automates this.

### What it updates

Three expected-value tables across two test files:

| Table | File | Reference points | Content |
|-|-|-|-|
| `EXPECTED` | `test_d2_regression.py` | F1, F6, F12, F15 | All layout points (F-series, P-series, IW walls, appliances, furniture, openings, door tips, shell points, placement points, dimension endpoints) |
| `EXPECTED_D2` | `test_gen_site_plan.py` | CORNER_NW/NE/SE/SW | F-series + FC points in PDF coordinates |
| `EXPECTED_P_D2` | `test_gen_site_plan.py` | CORNER_NW/NE/SE/SW | P-series points in PDF coordinates |

### Usage

**Check what changed** (no files modified):

```bash
python tests/update_d2.py --check
```

Reports which points changed, which reference distances shifted, and by how much. Exit code 1 if changes found, 0 if up to date.

**Update test files**:

```bash
python tests/update_d2.py
```

Recomputes all d² values, reports changes, then writes updated tables to the test files. Always run tests afterward:

```bash
python -m pytest tests/ -x
```

### Typical workflow after a geometry change

1. Make geometry changes in `floorplan/geometry.py` or `floorplan/constants.py`
2. Update `test_outline.py` expected coordinates manually (these are hand-verified)
3. Run `python tests/update_d2.py --check` to review which d² values changed
4. Verify only expected points moved (e.g., after changing F6-F7 length, only F7/F8/F9 and downstream layout points should change)
5. Run `python tests/update_d2.py` to update
6. Run `python -m pytest tests/ -x` to verify all tests pass
7. Commit and run `python gen_all.py`


---

## 15. Adding a New Generator to gen_all.py

When you create a new generator script, register it so that `python
gen_all.py` regenerates everything, and update `GENERATORS.md`.

### Steps

1. **Create the generator script** in the appropriate subdirectory (e.g., `mydir/gen_foo.py`). It must:
   - Be runnable as `python mydir/gen_foo.py` from the project root
   - Write its output file(s) to a deterministic path (typically alongside the script)
   - Use `from shared.svg import git_describe` for version stamps

2. **Register it in `gen_all.py`** — two lists:
   - `_INPROCESS_SCRIPTS` (relative paths): scripts with an in-process handler
     in `app/engine.py:_run_generator_inprocess()`. These receive DB-built
     `GeneratorData` and are the preferred path for anything that depends on
     building geometry. Add a dispatch branch in `_run_generator_inprocess()`
     that calls your render function with `gd`.
   - `_SUBPROCESS_SCRIPTS` (absolute paths): scripts without handlers
     (survey-traversal or 3D-parameter driven). These run via
     `subprocess.check_call` and use the seed modules.

3. **If the app should expose it as a view tab**, add a row to the `views`
   table seed (`app/database_seeds.py`) with name, label, script path, and
   output path.

4. **If the generator produces a PDF that should be rendered to PNG**, add its path to the `pdf_pngs` list in `gen_all.py` (requires PyMuPDF).

5. **Test**: run `python gen_all.py` and verify the new output appears. Add a
   row to the table in `GENERATORS.md`.

### How gen_all.py works

- Captures `git describe --always --dirty=-DEV` to `.git_describe` *before* any script runs
- `shared.svg.git_describe()` reads this file so all outputs get the same version stamp
- Builds `GeneratorData` from the DB once, runs in-process handlers, then runs subprocess scripts
- The `.git_describe` cache file is cleaned up in a `finally` block
- Two slow steps skip what has not changed: `scad/gen_views.py` (record: `scad/.views.json`) and
  `blend/gen_blend.py` (record: `blend/.built`). Run either with `--all` to redo everything
- It makes nothing for the CMU designs. `python check.py --build` runs it only when the curved part has changed


---

## 16. Debugging a Failed Test

### Common causes

| Symptom | Likely cause | Fix |
|---------|-------------|-----|
| `test_d2_regression` fails | Geometry changed but d² baselines not updated | Run `python tests/update_d2.py` after verifying only expected points moved |
| `test_outline` fails | F-series coordinates changed | Update expected values in `test_outline.py` (hand-verified) |
| `KeyError: 'W8'` or similar | Missing geometry point after layout change | Check that all required points are computed in `floorplan/geometry.py` or `floorplan/layout.py` |
| `ImportError` | Missing dependency or broken relative import | Run `pip install -e .` to reinstall; check `sys.path.insert` in scripts |
| SVG output differs | Constant changed or computation order changed | Compare old vs new SVG; check `floorplan/constants.py` for unintended changes |

### Diagnostic commands

```bash
# Run all tests with verbose output
python -m pytest tests/ -v

# Run a single test file
python -m pytest tests/test_outline.py -v

# Run tests matching a pattern
python -m pytest tests/ -k "d2_regression" -v

# Check which d² values changed (without updating)
python tests/update_d2.py --check

# Update d² baselines after verified geometry change
python tests/update_d2.py

# Regenerate all SVGs to check for runtime errors
python gen_all.py
```

### Test architecture

- `tests/conftest.py` defines session-scoped fixtures that compute geometry once
- `test_d2_regression.py` checks squared-distance invariants between named points
- `test_outline.py` checks absolute F-series coordinates
- `test_span.py` tests span computation helpers from `span/_common.py`
- `test_zapp_*.py` cover the app layer (DB, engine, API, formulas, undo); shared fixtures in `tests/test_zapp_conftest.py`
- No external services or network access needed

---

## 17. Editing the Live Design (DB / App)

The database is authoritative (CURVED.md § DB Authority). Common live-design
operations and where they happen:

| Task | App UI | API |
|------|--------|-----|
| Change a constant (wall thickness, opening width, …) | Constants tab, inline edit | `PUT /api/constants/<name>` |
| Edit the outline chain | Outline tab; drag F-points / arc handles | `PUT /api/outline/<seq>`, `POST /api/outline/add-point`, `DELETE /api/outline/<seq>` |
| Add an interior wall | Draw Wall tool | `POST /api/interior-walls` (creates `wall_rect` formula; auto-names IW13+) |
| Add/edit an opening | canvas tools / Openings tab | `POST /api/openings`, `PUT /api/openings/<name>` |
| Configure a door | properties panel | `POST/PUT /api/doors[/<opening>]` |
| Place furniture/appliances | Add Element → catalog | `POST /api/elements` |
| Move elements | Move tool (drag, grid snap, offset dialog) | `POST /api/elements/<id>/move` |
| Add dimensions/labels | Dimension / Label tools | `POST /api/elements` (type `dimension`/`label`) |
| Edit element formulas / lock/unlock | properties panel formula section | formula REST endpoints; `GET /api/deps/graph` |
| Inner wall segment overrides | override dialog (live preview) | inner-wall-override endpoints |
| Survey traverse | Survey view | `PUT /api/survey/legs/<seq>`, `PUT /api/survey/config/<key>` |
| Save / load named configs | File → Save As / Load | `GET /api/configs`, `POST /api/configs/save`, `POST /api/configs/load`, `DELETE /api/configs/<name>` |
| Reset to seed defaults | File → Reset Database | `POST /api/reset-database` |
| Export/import project JSON | File menu | `GET /api/project/export`, `POST /api/project/import` |
| Regenerate SVG outputs | Regenerate menu | `POST /api/regenerate` (or `python gen_all.py`) |

Every mutation is undoable (Ctrl+Z / Ctrl+Shift+Z, 50 levels). Element
geometry is defined by JSON formulas — see `app/FORMULAS.md` for the formula
language and `app/DATABASE.md` for the schema. After significant changes,
run `python gen_all.py` so the on-disk SVG/PDF outputs match the DB.
