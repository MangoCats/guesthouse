"""Outputs that repeat exactly, and slow steps that run only when their input has changed."""
import os
import subprocess
import sys

import pytest

from scad import gen_views

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


@pytest.fixture
def views(tmp_path, monkeypatch):
    """gen_views in an empty folder with two models and no OpenSCAD; gives the models rendered."""
    done = []

    def render(job):
        done.append(os.path.basename(job[0]))
        with open(job[1], "w") as f:
            f.write("picture")
        return "bad" not in open(job[0]).read()
    monkeypatch.setattr(gen_views, "_DIR", str(tmp_path))
    monkeypatch.setattr(gen_views, "_RECORD", str(tmp_path / ".views.json"))
    monkeypatch.setattr(gen_views, "_OPENSCAD", sys.executable)
    monkeypatch.setattr(gen_views, "_render", render)
    (tmp_path / "a.scad").write_text("cube(1);")
    (tmp_path / "b.scad").write_text("cube(2);")

    def run(**kw):
        done.clear()
        gen_views.generate(**kw)
        return sorted(set(done))
    return tmp_path, run


def test_views_only_of_changed_models(views):
    folder, run = views
    assert run() == ["a.scad", "b.scad"]
    assert run() == []
    (folder / "b.scad").write_text("cube(3);")
    assert run() == ["b.scad"]
    (folder / "a_patio.png").unlink()
    assert run() == ["a.scad"]
    assert run(everything=True) == ["a.scad", "b.scad"]


def test_failed_views_are_tried_again(views):
    folder, run = views
    (folder / "a.scad").write_text("bad")
    run()
    assert run() == ["a.scad"]


def test_walls_come_in_the_same_order_every_time():
    """The order of a set of words changes from run to run; the order of the walls must not."""
    code = ("from app.engine import build_generator_data_from_db as b;"
            "print(list(b('app/configs/Base.db').iw_polys))")
    got = {subprocess.run([sys.executable, "-c", code], cwd=_ROOT, capture_output=True, text=True, check=True,
                          env={**os.environ, "PYTHONHASHSEED": s}).stdout for s in "123"}
    assert len(got) == 1 and "IW" in got.pop()
