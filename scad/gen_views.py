"""Render OpenSCAD preview images for each .scad model.

A model whose .scad file, cameras and OpenSCAD are the same as at its last
rendering is skipped (the two split roofs take about 9 minutes each).  The
record is scad/.views.json; delete it, or run with --all, to render everything.
"""

import hashlib
import json
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

_DIR = os.path.dirname(os.path.abspath(__file__))

# OpenSCAD executable
_OPENSCAD = r"C:\Program Files\OpenSCAD\openscad.com"

# Camera views: (name_suffix, eye_x, eye_y, eye_z, center_x, center_y, center_z)
# Coordinates are FC-based (building center = origin)
_VIEWS = [
    ("patio",   -6.5,  81.5,  5,   0, -0.5, 3.5),  # north face from patio, 5'
    ("corner", -51.5, -81.5,  5,   0, -0.5, 3.5),  # SW property corner, 5'
    ("bumpout", 83.4,  37.1, 12,   0, -0.5, 6),    # NE residence bump-out, 12'
]

_IMG_SIZE = "1200,900"


_RECORD = os.path.join(_DIR, ".views.json")


def _stamp(scad_path):
    """What the pictures of one model depend on."""
    h = hashlib.sha256(repr((_VIEWS, _IMG_SIZE, os.path.getmtime(_OPENSCAD))).encode())
    with open(scad_path, "rb") as f:
        h.update(f.read().replace(b"\r\n", b"\n"))
    return h.hexdigest()


def _read_record():
    try:
        with open(_RECORD, encoding="utf-8") as f:
            return json.load(f)
    except (OSError, ValueError):
        return {}


def _render(job):
    scad_path, out_png, cam = job
    r = subprocess.run(
        [_OPENSCAD, "--preview", f"--imgsize={_IMG_SIZE}",
         "--projection=p", f"--camera={cam}",
         "-o", out_png, scad_path],
        cwd=_DIR, capture_output=True, text=True,
    )
    return r.returncode == 0 and os.path.isfile(out_png)


def generate(everything=False):
    if not os.path.isfile(_OPENSCAD):
        print(f"OpenSCAD not found at {_OPENSCAD}, skipping views")
        return

    scad_files = sorted(f for f in os.listdir(_DIR) if f.endswith(".scad"))
    with ThreadPoolExecutor(max_workers=6) as pool:
        running = []
        for scad in scad_files:
            scad_path = os.path.join(_DIR, scad)
            base = scad.removesuffix(".scad")
            jobs = [(scad_path, os.path.join(_DIR, f"{base}_{v[0]}.png"),
                     ",".join(str(c) for c in v[1:])) for v in _VIEWS]
            stamp = _stamp(scad_path)
            if (not everything and _read_record().get(scad) == stamp
                    and all(os.path.isfile(j[1]) for j in jobs)):
                print(f"{scad}: unchanged, its views are kept")
                continue
            running.append((scad, scad_path, stamp, [pool.submit(_render, j) for j in jobs]))
        for scad, scad_path, stamp, results in running:
            ok = all([r.result() for r in results])
            record = _read_record()
            record.pop(scad, None)
            if ok and _stamp(scad_path) == stamp:
                record[scad] = stamp
            with open(_RECORD, "w", encoding="utf-8") as f:
                json.dump(record, f, indent=1, sort_keys=True)
            print(f"rendered {len(_VIEWS)} views for {scad}" if ok
                  else f"{scad}: RENDERING FAILED", flush=True)


if __name__ == "__main__":
    generate(everything="--all" in sys.argv[1:])
