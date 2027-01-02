"""The 3D models of the comparison page (opts/index.html): each one shows its own house."""
import os
import re
import shutil
import sqlite3

import pytest

from app.database import get_roof_corners
from app.engine import build_generator_data_from_db
from scad import gen_gltf

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
_CONFIGS = os.path.join(_ROOT, "app", "configs")


def test_roof_corners_without_shortcut_column(fresh_db_copy):
    """Saved configs older than the shortcut column still give their roof corners."""
    conn = sqlite3.connect(fresh_db_copy)
    conn.execute("DROP TABLE roof_corners")
    conn.execute("CREATE TABLE roof_corners (seq INTEGER PRIMARY KEY, "
                 "center_name TEXT NOT NULL, radiused INTEGER NOT NULL DEFAULT 0)")
    conn.executemany("INSERT INTO roof_corners VALUES (?,?,?)",
                     [(0, "C1", 0), (1, "C5", 1), (2, "C11", 0)])
    conn.commit()
    conn.close()
    got = get_roof_corners(fresh_db_copy)
    assert [(c["center"], c["radiused"], c["shortcut"]) for c in got["corners"]] == [
        ("C1", False, False), ("C5", True, False), ("C11", False, False)]


def test_roof_corners_without_table(fresh_db_copy):
    conn = sqlite3.connect(fresh_db_copy)
    conn.execute("DROP TABLE roof_corners")
    conn.commit()
    conn.close()
    assert get_roof_corners(fresh_db_copy) is None


@pytest.fixture
def fresh_db_copy(_db_template, tmp_path):
    path = str(tmp_path / "copy.db")
    shutil.copy(_db_template, path)
    return path


@pytest.mark.parametrize("name,stem,roof_type", gen_gltf._VARIANTS)
def test_variant_has_its_own_roof(name, stem, roof_type):
    """The roof comes from the variant's own file and covers the variant's own walls."""
    gd = build_generator_data_from_db(os.path.join(_CONFIGS, f"{stem}.db"))
    assert gd.roof_poly, name
    roof, outside = gd.roof_poly, []
    for x, y in gd.outline_poly:
        inside = False
        for (ax, ay), (bx, by) in zip(roof, roof[1:] + roof[:1]):
            if (ay > y) != (by > y) and x < ax + (y - ay) * (bx - ax) / (by - ay):
                inside = not inside
        if not inside:
            outside.append((round(x, 2), round(y, 2)))
    assert not outside, name


def _area(pts):
    return abs(sum(a[0] * b[1] - a[1] * b[0] for a, b in zip(pts, pts[1:] + pts[:1]))) / 2


@pytest.mark.parametrize("closed", [False, True])
def test_triangles_fill_the_polygon(closed):
    """Also when the path repeats its first point at the end, as the roof outlines do."""
    pts = [(0, 0), (10, 0), (10, 6), (4, 6), (4, 3), (0, 3)]
    if closed:
        pts.append(pts[0])
    tris = gen_gltf._triangulate_polygon(pts)
    assert sum(_area([pts[i] for i in t]) for t in tris) == pytest.approx(_area(pts))


@pytest.mark.parametrize("name,stem,roof_type", gen_gltf._VARIANTS)
def test_roof_slab_has_no_hole(name, stem, roof_type, monkeypatch):
    monkeypatch.setattr("builtins.print", lambda *a, **k: None)
    path = os.path.join(_ROOT, "scad", f"{roof_type}.scad")
    before = None
    if os.path.exists(path):
        with open(path, "rb") as f:
            before = f.read()
    try:
        gd = build_generator_data_from_db(os.path.join(_CONFIGS, f"{stem}.db"))
        data = gen_gltf._parse_scad_text(gen_gltf._generate_variant_scad(gd, roof_type))
    finally:
        if before is None:
            if os.path.exists(path):
                os.remove(path)
        else:
            with open(path, "wb") as f:
                f.write(before)
    pts = [tuple(p) for p in gen_gltf.shell_pts(data["roof_outline"], 0)]
    tris = gen_gltf._triangulate_polygon(pts)
    assert sum(_area([pts[i] for i in t]) for t in tris) == pytest.approx(_area(pts), rel=1e-6)


def test_failed_variant_is_left_out(tmp_path, monkeypatch, capsys):
    """A variant that cannot be built gets no model, never another house's."""
    def fail(gd, roof_type):
        raise KeyError("R_a5")
    monkeypatch.setattr(gen_gltf, "_OPTS", str(tmp_path))
    monkeypatch.setattr(gen_gltf, "_VARIANTS", [("Mark9", "Mark9", "flat_roof"), ("Gone", "Gone", "flat_roof")])
    monkeypatch.setattr(gen_gltf, "_generate_variant_scad", fail)
    gen_gltf.generate()
    assert os.listdir(tmp_path) == ["models.js"]
    assert not re.search(r"window\.GLB_", (tmp_path / "models.js").read_text())
    assert capsys.readouterr().out.count("LEFT OUT") == 2
