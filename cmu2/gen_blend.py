"""Blender model of the CMU2 ADU, generated from design.py.

    python cmu2/gen_blend.py              # out/cmu2_adu.blend
    python cmu2/gen_blend.py --render     # also a PNG from each camera
    python cmu2/gen_blend.py --doors 0    # interior door leaves closed (default: open 90)

blend_model.py builds the solids in plain Python; this script passes them to
headless Blender ($BLENDER_EXE, or the newest installed), which makes the
objects, cuts the round openings, sets up materials, cameras and view layers,
checks the result and saves.  1 Blender unit = 1 foot (imperial scene), z = 0
at the finished floor, +Y plan north, origin at the SW block corner.
"""
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'out')
NAME = 'cmu2_adu'

# name: (linear RGB, alpha, roughness, metallic)
MATERIALS = {
    'block': ((0.42, 0.42, 0.41), 1, 0.95, 0), 'mortar': ((0.60, 0.59, 0.56), 1, 1.0, 0),
    'concrete': ((0.55, 0.50, 0.40), 1, 0.85, 0), 'tie': ((0.62, 0.47, 0.24), 1, 0.85, 0),
    'lintel': ((0.22, 0.36, 0.55), 1, 0.8, 0), 'slab': ((0.45, 0.44, 0.42), 1, 0.25, 0),
    'foam': ((0.85, 0.50, 0.60), 1, 0.9, 0),
    'eifs': ((0.533, 0.578, 0.527), 1, 0.95, 0),      # design.EIFS_COLOR, Marinia: about #C1C8C0, from the maker's photos
    'limewash': ((0.202, 0.098, 0.095), 1, 1.0, 0), 'gypsum': ((0.84, 0.84, 0.82), 1, 0.8, 0),
    'eps': ((0.90, 0.86, 0.66), 1, 0.9, 0),
    'plywood': ((0.62, 0.43, 0.23), 1, 0.7, 0), 'stud': ((0.75, 0.58, 0.36), 1, 0.8, 0),
    'metal': ((0.62, 0.64, 0.65), 1, 0.4, 0.9),       # the roof: design.ROOF_METAL, bare Galvalume
    'aluminum': ((0.70, 0.72, 0.75), 1, 0.3, 0.9),
    'steel': ((0.55, 0.56, 0.58), 1, 0.3, 0.9), 'glass': ((0.70, 0.82, 0.88), 0.25, 0.05, 0),
    'frame': ((0.08, 0.08, 0.09), 1, 0.4, 0), 'door': ((0.30, 0.14, 0.06), 1, 0.5, 0),
    'granite': ((0.03, 0.03, 0.035), 1, 0.2, 0), 'wood': ((0.40, 0.23, 0.11), 1, 0.5, 0),
    'fabric': ((0.20, 0.28, 0.36), 1, 0.95, 0), 'white': ((0.85, 0.85, 0.85), 1, 0.3, 0),
    'grey': ((0.35, 0.36, 0.37), 1, 0.4, 0), 'dark': ((0.03, 0.03, 0.03), 1, 0.5, 0),
    'grass': ((0.12, 0.22, 0.06), 1, 1.0, 0), 'paver': ((0.42, 0.34, 0.26), 1, 0.9, 0),
}
# view layer: collections left out (by number)
LAYERS = {'Complete': (12,), 'Structure only': (4, 6, 7, 8, 9, 10, 12), 'Interior (roof off)': (6, 12)}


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
    import blend_model as bm
    import design
    m = sc.m
    ring = bm.gen_cmu2.offset_outline(m, -bm.ENV)
    xs, ys = [p[0] for p in ring], [p[1] for p in ring]
    c = ((min(xs) + max(xs)) / 2, (min(ys) + max(ys)) / 2)
    notch = m.pt('NT', m.geo['NT']['L'] / 2, 0)
    cams = [   # name, eye, target (plan in.), view layer, lens (mm)
        ('NW aerial', (c[0] - 560, c[1] + 650, 430), (c[0], c[1], 50), 'Complete', 35),
        ('SE aerial', (c[0] + 600, c[1] - 600, 420), (c[0], c[1], 40), 'Complete', 35),
        ('Entry (N)', (c[0] - 120, c[1] + 560, 62), (c[0] - 20, c[1], 72), 'Complete', 30),
        ('Notch (S)', (notch[0] - 10, notch[1] - 400, 60), (notch[0], notch[1], 60), 'Complete', 30),
        ('Structure NW', (c[0] - 560, c[1] + 650, 430), (c[0], c[1], 40), 'Structure only', 35),
        ('Structure SE', (c[0] + 600, c[1] - 600, 420), (c[0], c[1], 40), 'Structure only', 35),
        ('Interior from above', (c[0], c[1] - 330, 800), (c[0], c[1], 20), 'Interior (roof off)', 35),
    ]
    objs = []
    for o in sc.objects:
        o = {k: v for k, v in o.items() if k != 'mesh'}
        objs.append(o)
    return dict(objects=objs, cutters=sc.cutters, collections=bm.COLLECTIONS, cameras=cams,
                scene={'source': 'cmu2/design.py', 'generator': 'cmu2/gen_blend.py',
                       'assumed (not in the design)': json.dumps(bm.ASSUMED),
                       'EIFS face area sf': round(m.outline_area(-bm.ENV) / 144, 1),
                       'roof slope': design.ROOF_SLOPE})


def generate(render=False, open_deg=90.0, path=None):
    """Build the .blend; returns Blender's check report."""
    import subprocess
    import tempfile
    sys.path.insert(0, HERE)
    import blend_model
    path = path or os.path.join(OUT, NAME + '.blend')
    exe = find_blender()
    if not exe:
        raise SystemExit('Blender not found: install it or set BLENDER_EXE')
    sc = blend_model.build(open_deg=open_deg)
    for w in sc.m.warnings:
        print('WARNING:', w)
    data = manifest(sc)
    data.update(path=os.path.abspath(path), render=render)
    os.makedirs(os.path.dirname(data['path']), exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        src, rep = os.path.join(tmp, 'scene.json'), os.path.join(tmp, 'report.json')
        data['report'] = rep
        with open(src, 'w', encoding='utf-8') as f:
            json.dump(data, f)
        r = subprocess.run([exe, '--background', '--factory-startup', '--python-exit-code', '1',
                            '--python', os.path.abspath(__file__), '--', src],
                           capture_output=True, text=True, encoding='utf-8', errors='replace')
        if r.returncode or not os.path.isfile(rep):
            raise SystemExit(f'Blender failed ({r.returncode}):\n{r.stdout[-3000:]}\n{r.stderr[-3000:]}')
        with open(rep, encoding='utf-8') as f:
            out = json.load(f)
    if out['problems']:
        raise SystemExit('bad geometry in the .blend:\n' + '\n'.join(out['problems']))
    blocks = sum(o['props'].get('blocks', 0) for o in sc.objects)
    print(f'{out["objects"]} objects, {blocks} blocks, {out["cut"]} parts cut by round openings; '
          'all solids closed')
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
    scene.name = 'CMU2 ADU'
    us = scene.unit_settings
    us.system, us.length_unit, us.scale_length = 'IMPERIAL', 'FEET', 0.3048
    for k, v in data['scene'].items():
        scene[k] = v

    mats = {}
    for k, (rgb, alpha, rough, metal) in MATERIALS.items():
        mt = mats[k] = bpy.data.materials.new(k)
        mt.use_nodes = True
        sh = next(n for n in mt.node_tree.nodes if n.type == 'BSDF_PRINCIPLED')
        for name, v in (('Base Color', (*rgb, 1)), ('Alpha', alpha), ('Roughness', rough),
                        ('Metallic', metal)):
            sh.inputs[name].default_value = v
        mt.diffuse_color = (*rgb, alpha)
        if k == 'paver':                           # 4 x 8 running bond, in plan feet
            nt = mt.node_tree
            br, co = nt.nodes.new('ShaderNodeTexBrick'), nt.nodes.new('ShaderNodeTexCoord')
            for nm, val in (('Color1', (*rgb, 1)), ('Color2', (*(c * 0.8 for c in rgb), 1)),
                            ('Mortar', (0.10, 0.09, 0.08, 1)), ('Scale', 1.0),
                            ('Mortar Size', 0.012), ('Brick Width', 8 / 12), ('Row Height', 4 / 12)):
                br.inputs[nm].default_value = val
            nt.links.new(co.outputs['Object'], br.inputs['Vector'])
            nt.links.new(br.outputs['Color'], sh.inputs['Base Color'])
        if alpha < 1:
            mt.surface_render_method = 'BLENDED'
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
        z = lambda c, q: c[0] + c[1] * q[0] + c[2] * q[1]
        verts = [(*q, z(p['lo'], q)) for q in pts] + [(*q, z(p['hi'], q)) for q in pts]
        faces = [f for a, b, c in tris for f in ((a, b, c), (c + n, b + n, a + n))]
        i = 0
        for lp in loops:
            for j in range(len(lp)):
                a, b = i + j, i + (j + 1) % len(lp)
                faces.append((a, b, b + n, a + n))
            i += len(lp)
        return verts, faces

    cut_obj = {}
    for k, c in data['cutters'].items():
        cut_obj[k] = bpy.data.objects.new('cutter ' + k, mesh_of(k, c['verts'], c['faces']))
        scene.collection.objects.link(cut_obj[k])

    problems, n_cut = [], 0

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
        for k, v in o['props'].items():
            ob[k] = v
        if o.get('cut'):
            before = check(o['name'], me)
            for k in o['cut']:
                md = ob.modifiers.new(k, 'BOOLEAN')
                md.operation, md.solver, md.object = 'DIFFERENCE', 'EXACT', cut_obj[k]
            bpy.context.view_layer.update()
            new = bpy.data.meshes.new_from_object(ob.evaluated_get(
                bpy.context.evaluated_depsgraph_get()))
            ob.modifiers.clear()
            ob.data = new
            bpy.data.meshes.remove(me)
            me = new
            me.name = o['name']
            n_cut += 1
            if not check(o['name'], me) < before - 1e-6:
                problems.append(f'{o["name"]}: round opening not cut')
        else:
            vol = check(o['name'], me)
            want = o['plate']['volume'] * FT ** 3 if flat else vol
            if abs(vol - want) > 1e-3 * want:
                problems.append(f'{o["name"]}: volume {vol:.3f} cu ft, should be {want:.3f}')
        if o.get('smooth'):
            me.shade_smooth()
            me.set_sharp_from_angle(angle=math.radians(30))
    for ob in cut_obj.values():
        me = ob.data
        bpy.data.objects.remove(ob)
        bpy.data.meshes.remove(me)

    # light
    world = scene.world = bpy.data.worlds.new('Sky')
    world.use_nodes = True
    bg = next(n for n in world.node_tree.nodes if n.type == 'BACKGROUND')
    bg.inputs[0].default_value, bg.inputs[1].default_value = (0.62, 0.74, 0.90, 1), 0.45
    sun = bpy.data.objects.new('Sun', bpy.data.lights.new('Sun', 'SUN'))
    sun.data.energy, sun.data.angle = 4.0, 0.01
    sun.rotation_euler = Vector((0.45, 0.35, -0.8)).to_track_quat('-Z', 'Y').to_euler()
    extra = bpy.data.collections.new('Cameras and light')
    scene.collection.children.link(extra)
    extra.objects.link(sun)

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
    scene.camera = cams[0]
    scene.render.resolution_x, scene.render.resolution_y = 1600, 1000
    scene.render.engine = 'BLENDER_EEVEE'
    scene.view_settings.view_transform = 'AgX'
    scene.view_settings.look = 'AgX - Medium High Contrast'
    bpy.ops.wm.save_as_mainfile(filepath=data['path'], compress=True)

    renders = []
    scene.eevee.taa_render_samples = 16
    if data['render']:                             # after the save: settings untouched there
        for cam in cams:
            scene.camera = cam
            for vl in scene.view_layers:
                vl.use = vl.name == cam['view layer']
            tag = ''.join(c if c.isalnum() else '_' for c in cam.name.lower()).strip('_')
            scene.render.filepath = os.path.splitext(data['path'])[0] + f'_{tag}.png'
            bpy.ops.render.render(write_still=True)
            renders.append(scene.render.filepath)
    n = sum(1 for o in scene.objects if o.type == 'MESH')
    with open(data['report'], 'w', encoding='utf-8') as f:
        json.dump(dict(objects=n, cut=n_cut, problems=problems, renders=renders), f)


def main(argv=None):
    import argparse
    ap = argparse.ArgumentParser(description='Build the Blender model of the CMU2 ADU.')
    ap.add_argument('--render', action='store_true', help='also render a PNG from each camera')
    ap.add_argument('--doors', type=float, default=90.0, metavar='DEG',
                    help='interior door leaves open this far (default 90)')
    a = ap.parse_args(argv)
    generate(render=a.render, open_deg=a.doors)


if __name__ == '__main__':
    if '--' in sys.argv and 'bpy' in sys.modules:
        in_blender(sys.argv[sys.argv.index('--') + 1])
    else:
        main()
