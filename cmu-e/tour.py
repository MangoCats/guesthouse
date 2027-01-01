"""The walk-through of the house as it stands at move-in: 15 stops as pictures with a page to step through them, and a film that walks from one to the next.

    python cmu-e/tour.py --stills                 # the 15 pictures and out/tour/index.html
    python cmu-e/tour.py --stills 05 11 --size 640 --samples 16      # only these, small, as a test
    python cmu-e/tour.py --page                   # only the page
    python cmu-e/tour.py --plan                   # the film's length and number of frames, renders nothing
    python cmu-e/tour.py --film                   # the film: hours; run it again to go on where it stopped
    python cmu-e/tour.py --film --fresh           # throws away the frames and the model copy of the last film first; that film itself stays, as ..._last.mp4
    python cmu-e/tour.py --assemble               # only makes the .mp4 from the frames

Run gen_blend.py first: the pictures are of out/cmue_adu.blend.  The film works from its own copy of the model, taken when it starts, so the house
can be changed meanwhile; after a change of the path or the house start again with --fresh.  Every frame in which the camera moves is rendered; while it
stands still the same frame is repeated.  It needs ffmpeg.

The camera goes only where a person can: through the door openings, round the furniture.  check_path() proves it (test_cmue.py runs it).
"""
import argparse
import hashlib
import html
import json
import math
import os
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'out')
BLEND = os.path.join(OUT, 'cmue_adu.blend')
TOUR = os.path.join(OUT, 'tour')
FRAMES = os.path.join(TOUR, 'frames')
MODEL = os.path.join(TOUR, 'film_model.blend')
STAMP = os.path.join(FRAMES, 'path.txt')
FILM = os.path.join(TOUR, 'cmue_walkthrough_720p.mp4')
SIZE, FPS, SAMPLES = (1280, 720), 15, 6
D1_OPEN = -90.0                         # degrees the entry door opens, out, for the camera

# stop: slug, title, what it shows, eye (plan in., AFF), a point straight ahead, lens mm, up / down shift, exposure (stops), white balance (K), open doors:
# entry D1, and D3 between kitchen and laundry (the other inside doors stand open)
STOPS = {
    '01': ('front', 'The front', 'The north side: the entry under its porch roof, a wide window on each side of it, the one with a counter, the high round window, the gable.',
           (160, 640, 62), (176, 360), 24, .07, 1.45, 7300, 0, 0),
    '02': ('entry', 'Inside the entry', 'From the entry door across the living room: the view window, the daybed, the plywood wall under the vault.',
           (184, 310, 60), (300, 226), 18, .06, 2.15, 6500, 1, 0),
    '03': ('kitchen', 'The kitchen', 'From behind the sofa to the kitchen along the west wall: refrigerator, counter, sink, range, and the pantry in the nook.',
           (188, 262, 60), (20, 290), 18, .08, 2.15, 6500, 0, 0),
    '04': ('north_wall', 'The north wall', 'Two wide windows, the entry between them, and high in the wall the round window; a pine strip over the windows, and above it the ceiling\'s white.',
           (186, 226, 58), (186, 352), 18, .10, 2.15, 6500, 0, 0),
    '05': ('from_the_sink', 'From the sink', 'The living space from end to end, to the view window in the east wall.',
           (48, 288, 60), (300, 262), 18, .08, 2.15, 6500, 0, 0),
    '06': ('counter_window', 'The kitchen\'s counter window', 'W1: the 5 ft table inside and the granite counter outside, under the porch roof.',
           (126, 311, 62), (112, 372), 18, .02, 2.05, 6600, 0, 0),
    '07': ('laundry', 'The laundry', 'Dryer on the right, washer on the left, 3 ft between the walls; the office door straight ahead.',
           (66, 190, 58), (66, 100), 18, .02, 2.35, 6300, 0, 1),
    '08': ('office', 'The office', 'Behind two doors from the living room: the 7 ft desk and its own window.',
           (62, 130, 58), (40, 34), 18, .04, 2.15, 6500, 0, 1),
    '09': ('desk', 'At the desk', 'Seated, looking out of the west window.',
           (56, 54, 46), (0, 63), 21, .02, 1.90, 6600, 0, 1),
    '10': ('half_bath', 'The half bath', 'From its door: sink on the right, toilet straight ahead, linen shelves behind the corner.',
           (166, 184, 58), (140, 108), 16, -.06, 2.35, 6300, 0, 0),
    '11': ('bedroom', 'The bedroom', 'From its door: a king bed, and the window that is also the way out in a fire.',
           (212, 162, 58), (344, 104), 18, .05, 2.15, 6500, 0, 0),
    '12': ('bedroom_to_bath', 'Bedroom to bath', 'From the window back to the barn door of the master bath; the closet on the left.',
           (316, 64, 58), (186, 70), 18, .05, 2.15, 6500, 0, 0),
    '13': ('shower', 'The shower', 'No curb, no door: the floor falls to a drain across the room. Window in obscure glass.',
           (174, 74, 58), (122, 6), 17, -.04, 2.30, 6200, 0, 0),
    '14': ('master_bath', 'The master bath', 'From the shower to the sink and the toilet.',
           (152, 26, 58), (138, 92), 17, -.10, 2.30, 6300, 0, 0),
    '15': ('sofa', 'On the sofa', 'Seated: the view to the east, over the daybed.',
           (234, 276, 46), (344, 276), 20, .04, 2.05, 6500, 0, 0),
}


def stop(k):
    return tuple(float(v) if isinstance(v, int) else v for v in STOPS[k][3:])


def via(x, y, z, deg, lens=18.0, shift=.05, ev=2.15, kelvin=6500, d1=0.0, d3=1.0):
    """A point on the way: where the eye is, and where it looks, degrees from plan east."""
    a = math.radians(deg)
    return ((x, y, z), (x + 120 * math.cos(a), y + 120 * math.sin(a)), lens, shift, ev, kelvin, float(d1), float(d3))


def heading(p):
    return math.atan2(p[1][1] - p[0][1], p[1][0] - p[0][0])


# the walk: (stop, seconds there), then (seconds, points on the way)
WALK = [
    ('01', 2.4), (6.2, [via(176, 540, 62, -86, 22, .08, 1.5, 7100, .0, d3=0), via(184, 455, 62, -88, 20, .07, 1.72, 6850, 1, d3=0), via(184, 372, 61, -82, 19, .06, 1.95, 6650, 1, d3=0)]),
    ('02', 1.8), (3.6, [via(186, 284, 59, -100, d1=1, d3=0), via(184, 268, 59, -150, d1=.5, d3=0)]),
    ('03', 2.0), (3.4, []),
    ('04', 2.0), (5.2, [via(172, 300, 59, 160, d3=0), via(140, 313, 60, 178, d3=0), via(74, 313, 60, 200, d3=0), via(52, 304, 60, 270, d3=0)]),
    ('05', 2.4), (4.2, [via(54, 306, 60, 40, d3=0), via(84, 314, 61, 60, d3=0)]),
    ('06', 2.0), (5.2, [via(80, 314, 61, 170, d3=0), via(54, 300, 60, 235, d3=0), via(56, 250, 59, 268), via(64, 216, 58, 270, ev=2.25, kelvin=6400)]),
    ('07', 1.4), (3.4, [via(66, 160, 58, -91, ev=2.35, kelvin=6300)]),
    ('08', 1.8), (4.0, [via(74, 92, 54, 215)]),
    ('09', 2.6), (8.4, [via(74, 88, 54, 100), via(66, 126, 57, 90), via(66, 160, 58, 90, ev=2.35, kelvin=6300), via(66, 206, 58, 88), via(62, 236, 58, 45), via(66, 238, 58, 10, d3=0),
                        via(92, 238, 58, 0, d3=0), via(140, 240, 58, 0, d3=0), via(164, 220, 58, -60, 17.5, .02, 2.25, 6400, d3=0)]),
    ('10', 2.0), (4.8, [via(163, 208, 58, -60, 17.5, .02, 2.25, 6400, d3=0), via(180, 238, 58, -20, d3=0), via(196, 226, 58, -55, d3=0), via(211, 204, 58, -90, d3=0)]),
    ('11', 2.2), (5.6, [via(212, 110, 58, -40, d3=0), via(222, 68, 58, 0, d3=0), via(290, 64, 58, 10, d3=0), via(314, 64, 58, 80, d3=0)]),
    ('12', 1.8), (4.6, [via(240, 66, 58, 180, d3=0), via(204, 68, 58, 186, 17.5, .05, 2.28, 6350, d3=0)]),
    ('13', 2.0), (3.8, [via(162, 46, 58, 200, 17, .03, 2.35, 6250, d3=0)]),
    ('14', 1.8), (11.0, [via(164, 52, 58, 40, 17, .02, 2.35, 6300, d3=0), via(186, 68, 58, 5, 17.5, .05, 2.25, 6400, d3=0), via(210, 78, 58, 60, d3=0), via(211, 130, 58, 90, d3=0),
                         via(211, 200, 58, 95, d3=0), via(192, 226, 58, 100, d3=0), via(187, 268, 59, 80, d3=0), via(188, 322, 60, 20, d3=0), via(222, 336, 59, -5, d3=0),
                         via(262, 322, 57, -50, d3=0), via(262, 280, 54, -5, d3=0)]),
    ('15', 5.0),
]


def between(p, q, t):
    """Part of the way from pose p to pose q; the head turns the short way round."""
    a = heading(p)
    a += ((heading(q) - a + math.pi) % (2 * math.pi) - math.pi) * t
    mix = lambda u, v: u + (v - u) * t
    e = tuple(mix(u, v) for u, v in zip(p[0], q[0]))
    return (e, (e[0] + 120 * math.cos(a), e[1] + 120 * math.sin(a)), *(mix(u, v) for u, v in zip(p[2:], q[2:])))


def timeline():
    """Every frame of the film: ('new', pose, what) or ('same', number of an earlier frame, what)."""
    out = []
    for i, (a, b) in enumerate(WALK):
        if isinstance(a, str):
            first = len(out)
            out.append(('new', stop(a), 'stop ' + a))
            out += [('same', first, 'stop ' + a)] * (round(b * FPS) - 1)
            continue
        p = [stop(WALK[i - 1][0])] + b + [stop(WALK[i + 1][0])]
        legs = [math.dist(u[0], v[0]) + .5 * abs(math.degrees((heading(v) - heading(u) + math.pi) % (2 * math.pi) - math.pi)) for u, v in zip(p, p[1:])]
        ends = [sum(legs[:k]) / sum(legs) for k in range(len(p))]
        n = round(a * FPS)
        for k in range(1, n):
            t = k / n
            u = t * t * (3 - 2 * t)                                   # one pace, slower at both ends
            j = max(j for j in range(len(legs)) if ends[j] <= u)
            out.append(('new', between(p[j], p[j + 1], (u - ends[j]) / (ends[j + 1] - ends[j])), f'{WALK[i - 1][0]} to {WALK[i + 1][0]}'))
    return out


def check_path(clear=5.0):
    """Where the camera comes closer than `clear` inches to a wall, a door leaf or the furniture at its height: [(frame, what, inches)]."""
    import design as d
    import model as m
    import pieces
    T = d.WALL_T + 0.03
    things = []                                                       # name, plan box, z0, z1
    for w in m.WALLS:
        cuts = [(o['s'], o['e'], o['sill'], o['head']) for o in d.OPENINGS if o['wall'] == w.name and o['kind'] == 'door']
        runs, s = [], 0.0 if m.CONVEX[m.WALLS.index(w)] else -T
        for a, b, _, _ in cuts:
            runs, s = runs + [(s, a)], b
        for a, b in runs + [(s, w.L)]:
            p, q = w.at(a, -d.SKIN), w.at(b, T)
            things.append((f'wall {w.name}', (min(p[0], q[0]), min(p[1], q[1]), max(p[0], q[0]), max(p[1], q[1])), 0, 999))
    for p in d.PARTITIONS:
        x0, y0, x1, y1 = p['box']
        run, ends = (x0 if p['ew'] else y0), []
        for lo, hi, _ in m.gaps(p):
            ends, run = ends + [(run, lo + 1.25)], hi - 1.25
        for a, b in ends + [(run, x1 if p['ew'] else y1)]:
            things.append((p['id'], (a, y0, b, y1) if p['ew'] else (x0, a, x1, b), 0, 999))
    for f in d.FIXTURES:
        if f['kind'] in ('shower', 'ice'):
            continue
        vs = [v for _, me in pieces.piece(f) for v in me.verts]
        if vs:
            things.append((f['id'], (min(v[0] for v in vs), min(v[1] for v in vs), max(v[0] for v in vs), max(v[1] for v in vs)), 0, max(v[2] for v in vs)))
    things += [('porch post', (x - 3, y - 3, x + 3, y + 3), 0, 999) for x, y in d.PORCH['posts']]
    import look
    for t in d.TREES:                                                 # the trunks
        (x, y), r = look.to_plan(*t['at']), t['dbh'] / 2
        things.append((t['name'], (x - r, y - r, x + r, y + r), 0, 999))
    for o in d.OPENINGS:
        if o['mark'] in d.BRACKETS:
            things.append(('granite counter', (d.NOOK + o['s'], d.L - 13, d.NOOK + o['e'], d.L + 20), 38, 40))
    import scene
    sc = scene.build(1.0)
    doors = {o['props']['door']: o for o in sc.objects if 'door' in o['props'] and not o['name'].endswith('handles')}
    swing = {'D1': 6, 'D3': 7}
    bad = []
    for i, (kind, pose, _) in enumerate(timeline()):
        if kind != 'new':
            continue
        (x, y, z) = pose[0]
        for name, (x0, y0, x1, y1), z0, z1 in things:
            if z < z1 + 4 and not (name == 'SOFA' and z < 56) and not (name == 'DESK CHAIR'):       # seated on the sofa, at the desk
                r = math.hypot(max(x0 - x, 0, x - x1), max(y0 - y, 0, y - y1))
                if r < clear:
                    bad.append((i, name, round(r, 1)))
        for mk, o in doors.items():
            q = o['props']
            k = pose[swing[mk]] if mk in swing else 1.0
            full = D1_OPEN if mk == 'D1' else q['open'] - q['shut']
            a = math.radians(q['shut'] + full * k)
            wide = max(v[0] for v in o['mesh'].verts)
            hx, hy = o['origin'][:2]
            s = min(max((x - hx) * math.cos(a) + (y - hy) * math.sin(a), 0), wide)
            r = math.hypot(x - hx - s * math.cos(a), y - hy - s * math.sin(a))
            if r < clear + 1.5:
                bad.append((i, 'door ' + mk, round(r, 1)))
    return bad


# ------------------------------------------------------------ the page
def stamp(samples=SAMPLES):
    return hashlib.sha1(json.dumps([timeline(), samples, SIZE]).encode()).hexdigest()


def film_fits():
    """Is the film there, and of this path?  The page links it only then."""
    return os.path.isfile(FILM) and os.path.isfile(STAMP) and open(STAMP).read() == stamp()


def page(names=None):
    """A page to step through the stops: arrow keys, or the numbers."""
    esc = html.escape
    rows = [dict(img=f'{k}_{v[0]}.png', title=v[1], text=v[2]) for k, v in STOPS.items()]
    film = f'<p><a href="{os.path.basename(FILM)}">The walk-through as a film</a></p>' if film_fits() else ''
    body = ''.join(f'<figure id="s{i}"><img src="{r["img"]}" alt="{esc(r["title"])}: {esc(r["text"])}" loading="lazy"><figcaption><b>{i + 1}. {esc(r["title"])}</b> {esc(r["text"])}</figcaption></figure>' for i, r in enumerate(rows))
    nav = ''.join(f'<a href="#s{i}" title="{esc(r["title"])}">{i + 1}</a>' for i, r in enumerate(rows))
    text = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>CMU-E: a walk through the house</title>
<style>
body {{ margin: 0; font: 17px/1.5 system-ui, sans-serif; background: #f4f3ee; color: #26302f; }}
header, figure {{ max-width: 1180px; margin: 0 auto; padding: 20px 16px; }}
h1 {{ font-size: 28px; margin: 0 0 6px; }}
nav {{ position: sticky; top: 0; background: #f4f3eef0; text-align: center; padding: 8px; z-index: 1; }}
nav a {{ display: inline-block; min-width: 26px; padding: 3px 4px; color: #2f3f56; text-decoration: none; border-radius: 4px; }}
nav a:hover, nav a:focus, nav a.on {{ background: #2f3f56; color: #fff; }}
figure {{ scroll-margin-top: 44px; }}
img {{ width: 100%; height: auto; display: block; border-radius: 4px; }}
figcaption {{ padding-top: 10px; }}
</style></head><body>
<header><h1>CMU-E: a walk through the house</h1><p>Fifteen stops, computed from the design. Arrow keys go to the next or the last one. The yard, fences and far trees are scenery; colors on a screen are not samples.</p>{film}</header>
<nav>{nav}</nav>{body}
<script>
const f = [...document.querySelectorAll('figure')], n = [...document.querySelectorAll('nav a')];
let at = 0;
const io = new IntersectionObserver(es => es.forEach(e => {{ if (e.isIntersecting) {{ at = f.indexOf(e.target); n.forEach((a, i) => a.classList.toggle('on', i === at)); }} }}), {{ threshold: .6 }});
f.forEach(x => io.observe(x));
addEventListener('keydown', e => {{
  const d = {{ ArrowRight: 1, ArrowDown: 1, ArrowLeft: -1, ArrowUp: -1 }}[e.key];
  if (d) {{ e.preventDefault(); f[Math.max(0, Math.min(f.length - 1, at + d))].scrollIntoView({{ behavior: 'smooth' }}); }}
}});
</script></body></html>
"""
    os.makedirs(TOUR, exist_ok=True)
    with open(os.path.join(TOUR, 'index.html'), 'w', encoding='utf-8', newline='\n') as f:
        f.write(text)


# ------------------------------------------------------------ inside Blender
def in_blender(job):
    import bpy
    from mathutils import Matrix, Vector
    sys.path.insert(0, HERE)
    import look
    scene = bpy.context.scene
    film = job['kind'] == 'film'
    data = bpy.data.cameras.new('Tour')
    cam = bpy.data.objects.new('Tour', data)
    scene.collection.objects.link(cam)
    cam['view layer'], cam['exposure'], cam['white balance'] = look.PHOTO_LAYER, 2.15, 6500
    look.ready(bpy, scene, cam, samples=job['samples'], size=tuple(job['size']))
    if film:                                                          # quick: the denoiser does the rest
        c = scene.cycles
        c.use_guiding, c.adaptive_threshold = False, .08
        c.max_bounces, c.diffuse_bounces, c.glossy_bounces = 6, 4, 2
        scene.render.use_persistent_data = True
    doors = {mk: [o for o in bpy.data.objects if o.get('door') == mk] for mk in ('D1', 'D3')}
    todo = [t for t in job['shots'] if not (film and os.path.isfile(t[0]))]
    for n, (path, pose) in enumerate(todo):
        eye, at, lens, shift, ev, kelvin, d1, d3 = pose
        for mk, k in (('D1', d1), ('D3', d3)):
            for o in doors[mk]:
                o.rotation_euler.z = math.radians(o['shut'] + (D1_OPEN if mk == 'D1' else o['open'] - o['shut']) * k)
        data.lens, data.shift_y, data.clip_start, data.clip_end = lens, shift, .1, 3000
        v = Vector((at[0] - eye[0], at[1] - eye[1], 0.0))
        cam.matrix_world = Matrix.Translation(Vector(eye) / 12) @ v.to_track_quat('-Z', 'Y').to_matrix().to_4x4()
        scene.view_settings.exposure, scene.view_settings.white_balance_temperature = ev, kelvin
        scene.render.filepath = path[:-4] + '.part.png'               # a broken-off picture is not taken for a whole one
        bpy.ops.render.render(write_still=True)
        os.replace(scene.render.filepath, path)
        print(f'DONE {n + 1} of {len(todo)}: {os.path.basename(path)}', flush=True)


def blender(model, job):
    sys.path.insert(0, HERE)
    import gen_blend
    exe = gen_blend.find_blender()
    if not exe:
        raise SystemExit('Blender not found')
    name = os.path.join(TOUR, f'job_{job["kind"]}_{os.getpid()}.json')
    with open(name, 'w', encoding='utf-8') as f:
        json.dump(job, f)
    try:
        r = subprocess.run([exe, '--background', model, '--python-exit-code', '1', '--python', os.path.abspath(__file__), '--', name],
                           creationflags=getattr(subprocess, 'BELOW_NORMAL_PRIORITY_CLASS', 0), stdout=subprocess.PIPE if job['kind'] == 'stills' else None, stderr=subprocess.STDOUT, text=True)
    finally:
        os.remove(name)
    if r.returncode:
        raise SystemExit((r.stdout or '')[-3000:] + '\nBlender stopped early. Run again to go on.')


def assemble():
    path = lambda i: os.path.join(FRAMES, f'frame_{i:04d}.png')
    line = timeline()
    for i, (kind, ref, _) in enumerate(line):
        if kind == 'same' and os.path.isfile(path(ref)):
            shutil.copy2(path(ref), path(i))
    gone = [i for i in range(len(line)) if not os.path.isfile(path(i))]
    if gone:
        raise SystemExit(f'{len(gone)} frames missing, the first: {gone[0]}. Run --film again to go on.')
    subprocess.run(['ffmpeg', '-y', '-hide_banner', '-loglevel', 'error', '-framerate', str(FPS), '-i', os.path.join(FRAMES, 'frame_%04d.png'), '-frames:v', str(len(line)),
                    '-c:v', 'libx264', '-preset', 'medium', '-crf', '18', '-pix_fmt', 'yuv420p', '-movflags', '+faststart', FILM], check=True)
    print('wrote', FILM)


def main(argv=None):
    ap = argparse.ArgumentParser(description='The walk through the house.')
    ap.add_argument('--stills', nargs='*', metavar='STOP', help='pictures of all stops, or these: 01 to 15')
    ap.add_argument('--size', type=int, default=1536, help='width of the pictures')
    ap.add_argument('--samples', type=int, help='light samples per pixel: 20 for pictures, 6 for the film')
    for k in ('page', 'plan', 'film', 'fresh', 'assemble'):
        ap.add_argument('--' + k, action='store_true')
    a = ap.parse_args(argv)
    os.makedirs(TOUR, exist_ok=True)
    line = timeline()
    new = sum(k == 'new' for k, _, _ in line)
    if a.plan or a.film:
        print(f'{len(line)} frames, {len(line) / FPS:.0f} s; {new} to render', flush=True)
    if a.stills is not None:
        test = a.size != 1536 or a.samples
        shots = [(os.path.join(TOUR, f'{"test_" if test else ""}{k}_{STOPS[k][0]}.png'), stop(k)) for k in a.stills or STOPS]
        blender(BLEND, dict(kind='stills', samples=a.samples or 20, size=(a.size, a.size * 9 // 16), shots=shots))
        print('wrote', len(shots), 'pictures in', TOUR)
    if a.page or a.stills == []:
        page()
    if a.film:
        if a.fresh:
            shutil.rmtree(FRAMES, ignore_errors=True)
            if os.path.exists(MODEL):
                os.remove(MODEL)
            if os.path.exists(FILM):                                  # so the page does not link it as the new one
                os.replace(FILM, FILM[:-4] + '_last.mp4')
        os.makedirs(FRAMES, exist_ok=True)
        if not os.path.isfile(MODEL):
            shutil.copy2(BLEND, MODEL)
        n = a.samples or SAMPLES
        mark = stamp(n)
        if any(f.endswith('.png') for f in os.listdir(FRAMES)) and (not os.path.isfile(STAMP) or open(STAMP).read() != mark):
            raise SystemExit('The frames there are of another path: run with --fresh')
        with open(STAMP, 'w') as f:
            f.write(mark)
        blender(MODEL, dict(kind='film', samples=n, size=SIZE, shots=[(os.path.join(FRAMES, f'frame_{i:04d}.png'), p) for i, (k, p, _) in enumerate(line) if k == 'new']))
    if a.film or a.assemble:
        assemble()
        page()


if __name__ == '__main__':
    if '--' in sys.argv and 'bpy' in sys.modules:
        with open(sys.argv[sys.argv.index('--') + 1], encoding='utf-8') as f:
            in_blender(json.load(f))
    else:
        main()
