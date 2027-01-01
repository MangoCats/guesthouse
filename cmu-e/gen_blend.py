"""The 3D model of the house, made from the design.

    python cmu-e/gen_blend.py                 # out/cmue_adu.blend
    python cmu-e/gen_blend.py --render        # also a quick picture from each overview camera
    python cmu-e/gen_blend.py --photo         # also photo-like pictures at eye level, slow
    python cmu-e/gen_blend.py --photo Living Bedroom --size 640 --samples 24      # only these, small, as a test
    python cmu-e/gen_blend.py --doors 0       # inside doors shut (without it: open)

scene.py builds the solids in plain Python; this script passes them to Blender running without a window ($BLENDER_EXE, or the newest installed), which
makes the objects, gives them look.py's materials, light and yard, sets up cameras and view layers, checks every solid and saves.
1 Blender unit = 1 foot, z = 0 at the finished floor, +Y plan north, origin at the SW corner of the block.
"""
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'out')
NAME = 'cmue_adu'
sys.path.insert(0, HERE)
import look                                                           # noqa: E402

MATERIALS = look.MATERIALS
# view layer: collections left out (by number)
LAYERS = {'Complete': (11,), 'Structure only': (4, 6, 7, 8, 9, 11, 12, 13), 'Interior (roof off)': (5, 11, 12, 13), look.PHOTO_LAYER: ()}


# ------------------------------------------------------------ plain Python
def find_blender():
    import glob
    import re
    import shutil
    env = os.environ.get('BLENDER_EXE')
    if env and os.path.isfile(env):
        return env
    found = glob.glob(r'C:\Program Files\Blender Foundation\*\blender.exe')
    ver = lambda p: [int(x) for x in re.findall(r'\d+', os.path.basename(os.path.dirname(p)))]
    return max(found, key=ver) if found else shutil.which('blender')


def manifest(sc):
    """The scene as JSON data for the Blender side."""
    import design as d
    import model as m
    import scene as hs
    c = (d.W / 2, (d.L + d.NOOK) / 2)
    cams = [   # name, eye, target (plan in.), view layer, lens (mm)
        ('NW aerial', (c[0] - 480, c[1] + 640, 430), (c[0], c[1], 50), 'Complete', 35),
        ('SE aerial', (c[0] + 560, c[1] - 600, 420), (c[0], c[1], 40), 'Complete', 35),
        ('North', (c[0] + 20, c[1] + 600, 62), (c[0] + 20, c[1], 72), 'Complete', 32),
        ('East', (c[0] + 640, c[1] - 10, 62), (c[0], c[1] - 10, 72), 'Complete', 32),
        ('South', (c[0], c[1] - 640, 62), (c[0], c[1], 72), 'Complete', 32),
        ('West', (c[0] - 640, c[1] - 10, 62), (c[0], c[1] - 10, 72), 'Complete', 32),
        ('Structure NW', (c[0] - 480, c[1] + 640, 430), (c[0], c[1], 40), 'Structure only', 35),
        ('Structure SE', (c[0] + 560, c[1] - 600, 420), (c[0], c[1], 40), 'Structure only', 35),
        ('Interior from above', (c[0], c[1] - 300, 760), (c[0], c[1], 20), 'Interior (roof off)', 35),
    ]
    return dict(objects=[{k: v for k, v in o.items() if k != 'mesh'} for o in sc.objects], collections=hs.COLLECTIONS, cameras=cams, photo=look.facts(sc),
                scene={'source': 'cmu-e/design.py', 'generator': 'cmu-e/gen_blend.py', 'floor area, SF': round(m.AREAS['eifs'], 1)})


def generate(render=False, open_=1.0, path=None, photo=None, size=None, samples=None, colors=None):
    """Build the .blend; returns Blender's check report.  photo: None, or the names of the photo views to render ([]: all); size: their width;
    colors: {material: '#rrggbb'} to try in place of MATERIALS'."""
    import subprocess
    import tempfile
    import scene as hs
    path = path or os.path.join(OUT, NAME + ('_trial' if colors else '') + '.blend')       # trial colors: a file apart
    exe = find_blender()
    if not exe:
        raise SystemExit('Blender not found: install it or set BLENDER_EXE')
    sc = hs.build(open_)
    bad = hs.check(sc)
    assert not bad, bad
    data = manifest(sc)
    data.update(path=os.path.abspath(path), render=render, colors=colors or {}, views=None if photo is None else list(photo or look.VIEWS), samples=samples or look.SAMPLES,
                size=(size, round(size * look.SIZE[1] / look.SIZE[0])) if size else look.SIZE)
    os.makedirs(os.path.dirname(data['path']), exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        src, rep = os.path.join(tmp, 'scene.json'), os.path.join(tmp, 'report.json')
        data['report'] = rep
        with open(src, 'w', encoding='utf-8') as f:
            json.dump(data, f)
        r = subprocess.run([exe, '--background', '--factory-startup', '--python-exit-code', '1', '--python', os.path.abspath(__file__), '--', src],
                           capture_output=True, text=True, encoding='utf-8', errors='replace')
        if r.returncode or not os.path.isfile(rep):
            raise SystemExit(f'Blender failed ({r.returncode}):\n{r.stdout[-3000:]}\n{r.stderr[-3000:]}')
        with open(rep, encoding='utf-8') as f:
            out = json.load(f)
    if out['problems']:
        raise SystemExit('bad geometry in the .blend:\n' + '\n'.join(out['problems']))
    blocks = sum(o['props'].get('blocks', 0) for o in sc.objects)
    print(f'{out["objects"]} objects, {blocks} blocks; all solids closed')
    for f in [data['path'], *out['renders']]:
        print('wrote', f)
    return out


# ---------------------------------------------------------- inside Blender
def in_blender(src):
    import bmesh
    import bpy
    from mathutils import Matrix, Vector
    from mathutils.geometry import tessellate_polygon
    with open(src, encoding='utf-8') as f:
        data = json.load(f)
    FT = 1 / 12.0
    bpy.ops.wm.read_factory_settings(use_empty=True)
    bpy.context.preferences.filepaths.save_version = 0
    scene = bpy.context.scene
    scene.name = 'ADU, CMU-E'
    us = scene.unit_settings
    us.system, us.length_unit, us.scale_length = 'IMPERIAL', 'FEET', 0.3048
    for k, v in data['scene'].items():
        scene[k] = v

    mats, colors = {}, {k: q[0] for k, q in MATERIALS.items()}
    for k, h in data['colors'].items():
        c = [int(h.lstrip('#')[i:i + 2], 16) / 255 for i in (0, 2, 4)]
        colors[k] = tuple(v / 12.92 if v <= 0.04045 else ((v + 0.055) / 1.055) ** 2.4 for v in c)
    for k, (rgb, alpha, rough, metal) in MATERIALS.items():
        rgb = colors[k]
        mt = mats[k] = bpy.data.materials.new(k)
        mt.use_nodes = True
        sh = next(n for n in mt.node_tree.nodes if n.type == 'BSDF_PRINCIPLED')
        for name, v in (('Base Color', (*rgb, 1)), ('Alpha', alpha), ('Roughness', rough),
                        ('Metallic', metal)):
            sh.inputs[name].default_value = v
        mt.diffuse_color = (*rgb, alpha)
        if alpha < 1:
            mt.surface_render_method = 'BLENDED'
    look.textures(mats, colors, data['photo'])
    colls = {}
    for name in data['collections']:
        colls[name] = bpy.data.collections.new(name)
        scene.collection.children.link(colls[name])

    def mesh_of(name, verts, faces):
        me = bpy.data.meshes.new(name)
        me.from_pydata([[c * FT for c in v] for v in verts], [], faces)
        me.validate()
        return me

    def plate(p):
        loops = [p['outer'], *p['holes']]
        tris = tessellate_polygon([[Vector((x, y, 0)) for x, y in lp] for lp in loops])
        pts = [q for lp in loops for q in lp]
        n = len(pts)
        w = lambda c, q: c[0] + c[1] * q[0] + c[2] * q[1]
        O, U, V, N = p['frame']
        at = lambda q, k: tuple(O[i] + U[i] * q[0] + V[i] * q[1] + N[i] * k for i in range(3))
        verts = [at(q, w(p['lo'], q)) for q in pts] + [at(q, w(p['hi'], q)) for q in pts]
        faces = [f for a, b, c in tris for f in ((a, b, c), (c + n, b + n, a + n))]
        i = 0
        for lp in loops:
            for j in range(len(lp)):
                a, b = i + j, i + (j + 1) % len(lp)
                faces.append((a, b, b + n, a + n))
            i += len(lp)
        return verts, faces

    problems, leaves = [], []

    def check(name, me):
        """Closed solid with outward faces; returns its volume."""
        bm = bmesh.new()
        bm.from_mesh(me)
        if any(e.is_boundary or e.is_wire for e in bm.edges):
            problems.append(f'{name}: open edges')
        vol = bm.calc_volume(signed=True)
        if vol <= 0:
            problems.append(f'{name}: volume {vol:.4f}')
        bm.free()
        return vol

    for o in data['objects']:
        flat = 'plate' in o
        verts, faces = plate(o['plate']) if flat else (o['verts'], o['faces'])
        org = o.get('origin')
        me = mesh_of(o['name'], verts, faces)
        me.materials.append(mats[o['mat']])
        if flat:                                   # tessellation winding: make outward
            bm = bmesh.new()
            bm.from_mesh(me)
            bmesh.ops.recalc_face_normals(bm, faces=bm.faces)
            bm.to_mesh(me)
            bm.free()
        ob = bpy.data.objects.new(o['name'], me)
        colls[o['coll']].objects.link(ob)
        if org:                                    # door leaf: mesh is about its hinge
            ob.location = [c * FT for c in org]
            ob.rotation_euler.z = math.radians(o['rot'])
            leaves.append(ob)
        for k, v in o['props'].items():
            ob[k] = v
        vol = check(o['name'], me)
        want = o['plate']['volume'] * FT ** 3 if flat else vol
        if abs(vol - want) > 1e-3 * want:
            problems.append(f'{o["name"]}: volume {vol:.3f} cu ft, should be {want:.3f}')
        if o.get('smooth'):
            me.shade_smooth()
            me.set_sharp_from_angle(angle=math.radians(30))
        look.map_uv(me, o['mat'] in look.WOODS, o['mat'] in ('plywood', 'plywood_rough'))
        if o['coll'][:2] in ('06', '07', '08', '09') and o['mat'] != 'plywood' and not (o.get('smooth') and o['mat'] in ('fabric', 'sheet')):
            look.soften(ob, o['mat'])
    # light
    world = scene.world = bpy.data.worlds.new('Sky')
    world.use_nodes = True
    bg = next(n for n in world.node_tree.nodes if n.type == 'BACKGROUND')
    bg.inputs[0].default_value, bg.inputs[1].default_value = (0.62, 0.74, 0.90, 1), 0.45
    sun = bpy.data.objects.new('Sun', bpy.data.lights.new('Sun', 'SUN'))
    sun.data.energy, sun.data.angle = look.SUN['strength'], math.radians(look.SUN['soft'])
    sun.data.color = look.SUN['color']
    sun.rotation_euler = Vector(look.SUN['toward']).to_track_quat('-Z', 'Y').to_euler()
    extra = bpy.data.collections.new('Cameras and light')
    scene.collection.children.link(extra)
    extra.objects.link(sun)

    look.scenery(bpy, data)
    look.sky(bpy)
    glow = bpy.data.collections.new('Window lights')
    extra.children.link(glow)
    look.window_lights(bpy, glow, data)

    # view layers
    first = scene.view_layers[0]
    for i, (name, off) in enumerate(LAYERS.items()):
        vl = first if i == 0 else scene.view_layers.new(name)
        vl.name = name
        for lc in vl.layer_collection.children:
            lc.exclude = lc.name[:2].isdigit() and int(lc.name[:2]) in off

    cams = []
    for name, eye, at, layer, lens in data['cameras']:
        cam = bpy.data.objects.new(name, bpy.data.cameras.new(name))
        cam.data.lens, cam.data.clip_end = lens, 2000
        a, b = Vector(eye) * FT, Vector(at) * FT
        cam.matrix_world = Matrix.Translation(a) @ (b - a).to_track_quat('-Z', 'Y').to_matrix().to_4x4()
        cam['view layer'] = layer
        extra.objects.link(cam)
        cams.append(cam)
    photos = {c.name.split(': ')[1]: c for c in look.cameras(bpy, extra)}
    look.ready(bpy, scene, next(iter(photos.values())))       # as saved, F12 takes the first photo view
    bpy.ops.wm.save_as_mainfile(filepath=data['path'], compress=True)

    renders = []

    def shoot(tag):
        scene.render.filepath = os.path.splitext(data['path'])[0] + f'_{tag}.png'
        bpy.ops.render.render(write_still=True)
        renders.append(scene.render.filepath)
    tag = lambda s: ''.join(c if c.isalnum() else '_' for c in s.lower()).strip('_')
    for name in data['views'] or ():
        for o in bpy.data.objects:                 # D3 open would hide the refrigerator
            if o.get('door') in ('D2', 'D3'):      # and D2 open hides the niche
                o.rotation_euler.z = math.radians(o['shut'] if name.startswith(('Living', 'Kitchen') if o['door'] == 'D3' else 'Office niche') else o['open'])
        look.ready(bpy, scene, photos[name], data['samples'], data['size'])
        shoot('photo_' + tag(name))
    # the overviews: Eevee, the plain sky
    scene.world, scene.render.engine = world, 'BLENDER_EEVEE'
    scene.render.resolution_x, scene.render.resolution_y = 1600, 1000
    scene.view_settings.exposure, scene.view_settings.use_white_balance, glow.hide_render = 0.0, False, True
    scene.eevee.taa_render_samples = 16
    if data['render']:                             # after the save: settings untouched there
        for cam in cams:
            scene.camera = cam
            for vl in scene.view_layers:
                vl.use = vl.name == cam['view layer']
            shoot(tag(cam.name))
    n = sum(1 for o in scene.objects if o.type == 'MESH')
    with open(data['report'], 'w', encoding='utf-8') as f:
        json.dump(dict(objects=n, problems=problems, renders=renders), f)


def main(argv=None):
    import argparse
    ap = argparse.ArgumentParser(description='Build the Blender model of the house.')
    ap.add_argument('--render', action='store_true', help='also a quick picture from each overview camera')
    ap.add_argument('--doors', type=float, default=1.0, metavar='0 to 1', help='how far the inside doors stand open')
    ap.add_argument('--photo', nargs='*', metavar='VIEW', help='photo-like pictures: all, or these: ' + ', '.join(look.VIEWS))
    ap.add_argument('--size', type=int, metavar='PX', help=f'width of the photos (default {look.SIZE[0]})')
    ap.add_argument('--samples', type=int, help=f'light samples per pixel (default {look.SAMPLES}); fewer is faster and blotchier')
    ap.add_argument('--color', action='append', default=[], metavar='MATERIAL=#RRGGBB', help='try a color, for example limewash=#8C483A: written apart, as ' + NAME + '_trial')
    a = ap.parse_args(argv)
    colors = dict(c.split('=', 1) for c in a.color)
    bad = [k for k in a.photo or () if k not in look.VIEWS] + [k for k in colors if k not in MATERIALS]
    if bad:
        ap.error(f'unknown view or material: {", ".join(bad)}')
    generate(render=a.render, open_=a.doors, photo=a.photo, size=a.size, samples=a.samples, colors=colors)


if __name__ == '__main__':
    if '--' in sys.argv and 'bpy' in sys.modules:
        in_blender(sys.argv[sys.argv.index('--') + 1])
    else:
        main()
