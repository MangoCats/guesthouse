"""Photo-realistic walkthrough renderer for the CMU2 ADU.

    python cmu2/blend_tour.py                 # renders all stops into cmu2/out/tour/
    python cmu2/blend_tour.py --size 960 --samples 32
    python cmu2/blend_tour.py --stops 01 06 12

Loads cmu2/out/cmu2_adu.blend (run gen_blend.py first after color/design edits),
opens interior doors, renders each stop with Cycles using blend_look.ready(),
and writes an HTML gallery (cmu2/out/tour/index.html) to step through the tour.
"""
import argparse
import html
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'out')
BLEND = os.path.join(OUT, 'cmu2_adu.blend')
TOUR_DIR = os.path.join(OUT, 'tour')

# (slug, title, caption, eye (in., AFF), look-at (in.), lens mm, shift_y, ev, kelvin, open_d1)
STOPS = [
    ('01_front_door', '1. Outside the Front Door',
     'Full north elevation from back in the yard (24mm), capturing the entire roof line and entry approach.',
     (235, 760, 62), (235, 360), 24, 0.08, 1.50, 7200, False),
    ('02_entry_living', '2. Stepping Inside',
     'Inside the front door looking across the living room toward the warm pine plywood and bedroom doorway.',
     (168, 314, 60), (206, 200), 18, 0.06, 2.15, 6500, True),
    ('03_sofa_look_west', '3. At the Sofa — Looking West',
     'From in front of the sofa looking west into the kitchen, with the Warm Oatmeal stained slab tying the pine plywood to the Montagna Rossa walls.',
     (192, 268, 58), (70, 210), 18, 0.06, 2.15, 6500, False),
    ('04_sofa_look_north', '4. At the Sofa — Looking North',
     'Turning north from the sofa toward the front door, W1 window, and clerestory high windows under the Ghiaccio ceiling.',
     (192, 258, 58), (132, 330), 18, 0.10, 2.15, 6500, False),
    ('05_sofa_look_east', '5. At the Sofa — Looking East',
     'Looking east from the sofa toward the tall corner window (W2-LV) and Montagna Rossa limewashed block.',
     (184, 268, 58), (325, 298), 18, 0.08, 2.15, 6500, False),
    ('06_sofa_look_se', '6. At the Sofa — Looking Toward the Bedroom',
     'Looking southeast along the plywood partition toward the open bedroom doorway.',
     (184, 268, 58), (264, 154), 18, 0.06, 2.15, 6500, False),
    ('07_bedroom', '7. Entering the Bedroom',
     'Inside the bedroom, looking northeast across the king bed toward window W2-BR.',
     (296, 112, 58), (394, 166), 18, 0.05, 2.15, 6500, False),
    ('08_bedroom_to_bath', '8. Bedroom — Looking to the Master Bath',
     'Turning southwest in the bedroom toward the open barn door leading into the master bath.',
     (322, 138, 58), (260, 48), 18, 0.05, 2.15, 6500, False),
    ('09_master_bath_shower', '9. Master Bath — Shower View',
     'Inside the master bath looking northwest into the tiled curbless shower and blended stained topping.',
     (262, 38, 58), (224, 88), 17, 0.06, 2.35, 6200, False),
    ('10_master_bath_sink', '10. Master Bath — Sink & Window',
     'Looking south across the master bath toward the pedestal sink, W3-MB window, and Montagna Rossa bath paint.',
     (234, 62, 58), (262, -10), 17, 0.04, 2.25, 6400, False),
    ('11_half_bath_glance', '11. Passing the Half Bath',
     'Walking back out toward the kitchen, glancing through the open half bath door.',
     (168, 150, 56), (178, 116), 16, -0.06, 3.0, 6200, False),
    ('12_kitchen_sink_view', '12. Kitchen Sink — Living & Kitchen View',
     'Stopping in front of the kitchen sink to take in the full living and kitchen volume.',
     (48, 246, 60), (258, 272), 18, 0.08, 2.15, 6500, False),
    ('13_laundry', '13. Into the Laundry',
     'Passing through the laundry doorway between the dryer and washer toward the office door ahead.',
     (62, 144, 58), (62, 92), 18, 0.04, 2.35, 6300, False),
    ('14_office', '14. Entering the Office',
     'Stepping into the office toward the desk and west window (W3-OW).',
     (58, 98, 58), (42, 42), 18, 0.04, 2.15, 6500, False),
    ('15_office_chair_window', '15. Seated in the Office Chair',
     'Seated eye height (46" AFF) in the desk chair, looking west out window W3-OW to end the tour.',
     (68, 52, 46), (0, 56), 21, 0.02, 1.90, 6600, False),
]


def write_gallery(stops, size):
    """Write a clean static HTML walkthrough page in TOUR_DIR."""
    cards = []
    for i, (slug, title, caption, *_rest) in enumerate(stops):
        cards.append(
            f'<figure class="stop" id="stop-{i+1}">'
            f'<img src="{slug}.png" alt="{html.escape(title)}" loading="lazy">'
            f'<figcaption><strong>{html.escape(title)}</strong><span>{html.escape(caption)}</span></figcaption>'
            f'</figure>'
        )
    doc = f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>CMU2 ADU — Warm Oatmeal Floor Walkthrough</title>
<style>
  body {{ margin: 0; font-family: system-ui, -apple-system, sans-serif; background: #141312; color: #ece6de; }}
  header {{ padding: 24px 32px; border-bottom: 1px solid #2e2a26; }}
  h1 {{ margin: 0 0 6px; font-size: 22px; font-weight: 600; }}
  p {{ margin: 0; color: #b7aca0; font-size: 14px; }}
  main {{ max-width: 1180px; margin: 0 auto; padding: 24px 20px 64px; display: grid; gap: 28px; }}
  figure {{ margin: 0; background: #1d1b19; border: 1px solid #2e2a26; border-radius: 10px; overflow: hidden; }}
  img {{ display: block; width: 100%; height: auto; }}
  figcaption {{ padding: 14px 18px; display: flex; flex-direction: column; gap: 4px; }}
  figcaption strong {{ font-size: 15px; color: #f6f1ea; }}
  figcaption span {{ font-size: 13px; color: #b7aca0; }}
</style>
</head>
<body>
<header>
  <h1>CMU2 ADU — Walkthrough (Warm Oatmeal / Driftwood Taupe Floor)</h1>
  <p>{len(stops)} photo-realistic Cycles stills ({size[0]} × {size[1]} px) — Montagna Rossa limewash, Ghiaccio ceiling, pine plywood, Warm Oatmeal stained concrete slab.</p>
</header>
<main>
{''.join(cards)}
</main>
</body>
</html>
"""
    os.makedirs(TOUR_DIR, exist_ok=True)
    path = os.path.join(TOUR_DIR, 'index.html')
    with open(path, 'w', encoding='utf-8') as f:
        f.write(doc)
    return path


def in_blender(argv):
    import bpy
    from mathutils import Matrix, Vector
    sys.path.insert(0, HERE)
    import blend_look as look

    ap = argparse.ArgumentParser()
    ap.add_argument('--size', type=int, default=1024)
    ap.add_argument('--samples', type=int, default=32)
    ap.add_argument('--stops', nargs='*', default=None)
    args = ap.parse_args(argv)

    os.makedirs(TOUR_DIR, exist_ok=True)
    scene = bpy.context.scene
    size = (args.size, round(args.size * 2 / 3))

    # Identify exterior door D1 leaf (keep closed outside unless stop requests open)
    d1_leaf = next((o for o in bpy.data.objects if 'D1' in o.name and 'leaf' in o.name.lower()), None)
    d1_open_rot = d1_leaf.rotation_euler.z if d1_leaf else 0.0

    # Keep interior doors open 90 degrees (they are saved open in cmu2_adu.blend).
    # Create/reuse a temporary tour camera.
    cam_data = bpy.data.cameras.new('Tour camera')
    cam = bpy.data.objects.new('Tour camera', cam_data)
    scene.collection.objects.link(cam)

    chosen = [s for s in STOPS if not args.stops or any(s[0].startswith(p) for p in args.stops)]
    for slug, title, _cap, eye, at, lens, shift, ev, kelvin, open_d1 in chosen:
        if d1_leaf:
            d1_leaf.rotation_euler.z = d1_open_rot if open_d1 else 0.0
        cam_data.lens = lens
        cam_data.shift_y = shift
        cam_data.clip_start, cam_data.clip_end = 0.1, 3000
        dvec = Vector((at[0] - eye[0], at[1] - eye[1], 0.0))
        cam.matrix_world = Matrix.Translation(Vector(eye) / 12.0) @ dvec.to_track_quat('-Z', 'Y').to_matrix().to_4x4()
        cam['view layer'] = look.PHOTO_LAYER
        cam['exposure'] = ev
        cam['white balance'] = kelvin
        look.ready(bpy, scene, cam, samples=args.samples, size=size)
        out_path = os.path.join(TOUR_DIR, f'{slug}.png')
        scene.render.filepath = out_path
        print(f'RENDERING {slug} ({title}) -> {out_path}', flush=True)
        bpy.ops.render.render(write_still=True)

    write_gallery(STOPS, size)
    print(f'DONE: {len(chosen)} stops rendered to {TOUR_DIR}', flush=True)


def main(argv=None):
    import subprocess
    sys.path.insert(0, HERE)
    import gen_blend

    ap = argparse.ArgumentParser(description='Render the CMU2 ADU photo walkthrough.')
    ap.add_argument('--size', type=int, default=1024, help='image width in px (height is 2/3)')
    ap.add_argument('--samples', type=int, default=32, help='Cycles samples per pixel')
    ap.add_argument('--stops', nargs='*', default=None, help='optional stop prefixes (e.g. 01 06 12)')
    a = ap.parse_args(argv)

    exe = gen_blend.find_blender()
    if not exe:
        raise SystemExit('Blender not found: install it or set BLENDER_EXE')
    if not os.path.isfile(BLEND):
        raise SystemExit(f'{BLEND} not found; run python cmu2/gen_blend.py first')

    extra = ['--size', str(a.size), '--samples', str(a.samples)]
    if a.stops:
        extra += ['--stops', *a.stops]
    cmd = [exe, '--background', BLEND, '--python', os.path.abspath(__file__), '--', *extra]
    r = subprocess.run(cmd, check=False)
    if r.returncode != 0:
        raise SystemExit(r.returncode)


if __name__ == '__main__':
    if '--' in sys.argv and 'bpy' in sys.modules:
        in_blender(sys.argv[sys.argv.index('--') + 1:])
    else:
        main()
