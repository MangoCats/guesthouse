"""The look of the pictures: materials and their textures, sun and sky, the yard, the photo cameras.

The top part is plain Python; the rest runs inside Blender, called by gen_blend.py.  Every texture is computed in the material itself: no image
files.  Texture sizes are in feet, the scene's unit.

The yard's fences, bamboo and trees are SCENERY, in their own collection: roughly placed, not surveyed; the two cedars, the red maple and the tallow stand where
the owner's tapes put them (C-102), at the sizes in notes/trees.md.
"""
import math

SCENE = '11 Scenery, not surveyed'
PHOTO_LAYER = 'Photo'
SUN = dict(toward=(0.45, 0.35, -0.8), strength=5.0, soft=1.0, color=(1.0, 0.95, 0.87))   # the way the light travels, in plan: from true south, 55 degrees up; W/m2; degrees across
SKY = 0.125                                   # strength of the sky
WINDOW = 14.0                                 # W per SF of glass: soft light added inside each window, as a photographer's long exposure would gather; 0: none
LAMP = 42.0                                   # W: soft light at each lamp of the rooms with little daylight, laundry and closet; the white and pale baths get less
SAMPLES, SIZE = 64, (1536, 1024)

# name: (linear RGB, alpha, roughness, metallic).  Paint colors are read from the makers' photos: a screen is not a sample (A-602)
MATERIALS = {
    'block': ((0.42, 0.42, 0.41), 1, 0.95, 0), 'mortar': ((0.60, 0.59, 0.56), 1, 1.0, 0), 'concrete': ((0.50, 0.49, 0.46), 1, 0.85, 0), 'tie': ((0.55, 0.53, 0.48), 1, 0.85, 0),
    'slab': ((0.36, 0.31, 0.245), 1, 0.25, 0),            # polished in the cream, warm limestone stain
    'eifs': ((0.533, 0.578, 0.527), 1, 0.95, 0),          # Marinia
    'limewash': ((0.202, 0.098, 0.095), 1, 1.0, 0),       # Montagna Rossa
    'limewash_high': ((0.80, 0.81, 0.80), 1, 1.0, 0),     # Ghiaccio
    'ceiling_paint': ((0.80, 0.81, 0.80), 1, 1.0, 0),     # Ghiaccio, flat ceiling paint
    'bath_paint': ((0.80, 0.81, 0.80), 1, 0.8, 0),        # Ghiaccio, bath paint
    'plywood': ((0.60, 0.40, 0.205), 1, 0.5, 0), 'pine': ((0.54, 0.32, 0.145), 1, 0.45, 0), 'stud': ((0.75, 0.58, 0.36), 1, 0.8, 0), 'plywood_rough': ((0.62, 0.45, 0.25), 1, 0.8, 0),
    'metal': ((0.62, 0.64, 0.65), 1, 0.4, 0.9),           # bare Galvalume
    'aluminum': ((0.70, 0.72, 0.75), 1, 0.3, 0.9), 'steel': ((0.55, 0.56, 0.58), 1, 0.3, 0.9), 'copper': ((0.72, 0.33, 0.18), 1, 0.35, 0.9), 'brass': ((0.62, 0.45, 0.18), 1, 0.35, 0.9),
    'glass': ((0.70, 0.82, 0.88), 0.25, 0.05, 0), 'obscure': ((0.80, 0.84, 0.84), 0.8, 0.4, 0), 'dark_glass': ((0.02, 0.022, 0.025), 1, 0.06, 0), 'frame': ((0.78, 0.78, 0.76), 1, 0.4, 0),
    'door_paint': ((0.072, 0.120, 0.156), 1, 0.4, 0),     # Blu Notte
    'granite': ((0.05, 0.05, 0.055), 1, 0.38, 0), 'marble': ((0.74, 0.73, 0.70), 1, 0.32, 0), 'wood': ((0.36, 0.21, 0.105), 1, 0.5, 0), 'oak': ((0.075, 0.027, 0.011), 1, 0.4, 0), 'leather': ((0.27, 0.155, 0.085), 1, 0.45, 0),
    'fabric': ((0.47, 0.41, 0.34), 1, 0.95, 0), 'sheet': ((0.74, 0.71, 0.66), 1, 0.95, 0),
    'tile': ((0.80, 0.80, 0.78), 1, 0.2, 0), 'white': ((0.85, 0.85, 0.85), 1, 0.3, 0), 'grey': ((0.35, 0.36, 0.37), 1, 0.4, 0), 'dark': ((0.03, 0.03, 0.03), 1, 0.5, 0),
    'lamp': ((0.95, 0.93, 0.88), 1, 0.4, 0), 'grass': ((0.12, 0.22, 0.06), 1, 1.0, 0), 'porch': ((0.47, 0.40, 0.31), 1, 0.9, 0),      # its concrete, stained Safari Tan
    'stone': ((0.40, 0.375, 0.335), 1, 0.9, 0), 'paver': ((0.37, 0.30, 0.235), 1, 0.95, 0),      # examples: washed stone, the landing's pavers
}

# name: eye (plan in., AFF), a plan point straight ahead, lens mm, up / down shift, exposure (stops), white balance (K)
VIEWS = {
    'Living': ((58, 316, 60), (300, 252), 19, 0.10, 2.15, 6500),
    'Living, the view': ((150, 262, 54), (344, 280), 21, 0.08, 2.0, 6500),
    'Living, north wall': ((250, 206, 58), (170, 352), 19, 0.14, 2.15, 6500),
    'Living, plywood wall': ((250, 340, 58), (180, 190), 19, 0.12, 2.15, 6500),
    'Kitchen': ((172, 248, 60), (20, 292), 19, 0.10, 2.15, 6500),
    'Bedroom': ((200, 62, 58), (330, 130), 18, 0.06, 2.15, 6500),
    'Office': ((78, 118, 58), (22, 24), 18, 0.04, 2.15, 6500),
    'Office niche': ((34, 74, 60), (103, 122), 21, -0.10, 2.15, 6500),
    'Entry': ((160, 590, 56), (178, 350), 24, 0.10, 1.4, 7600),
    'North-west corner': ((-230, 690, 56), (110, 330), 25, 0.10, 1.4, 7600),
    'East side': ((468, 610, 56), (340, 240), 24, 0.08, 1.4, 7600),
    'South side': ((420, -330, 56), (180, 60), 27, 0.08, 0.6, 6700),
}


# ------------------------------------------------------------ plain Python
def to_plan(a, n):
    """Feet along the S property line and in from it -> plan inches."""
    import design as d
    return 12 * (a - d.SITE_W_FT) - d.SKIN, 12 * (n - d.SITE_S_FT) - d.SKIN


def facts(sc):
    """What the yard and the lights need to know of the scene."""
    import design as d
    import model as m
    import services as sv
    lamps = []
    for i, x, y, k, _ in sv.LIGHTS:
        if i in ('U1', 'H1', 'H2', 'M1', 'M3', 'C1', 'C2'):
            lamps.append(((x, y, m.ceiling(x, y) - 1.4), (0, 0, -1), 7, 7) if k in ('round', 'small') else ((x + 4, y, sv.BAR_Z), (1, 0, -.3), 22, 3) if i == 'H1' else ((x, y - 4, sv.BAR_Z), (0, -1, -.3), 22, 3))
            lamps[-1] += (LAMP * {'M': .32, 'H': .7}.get(i[0], 1),)
    q = d.PORCH
    at = {t['id']: to_plan(*t['at']) for t in d.TREES}
    end = 275.08
    return dict(grade=-d.FF_GROUND, bank=[(m.bank(0, 0), -d.FF_GRADE), (m.STRIP_RING, -d.FF_GRADE - d.BANK['fall']), (m.BANK_RING, -d.FF_GROUND)], lights=sc.lights, lamps=lamps, fences=[(to_plan(0, 0), to_plan(216.73, 0), 1, 48.0), (to_plan(0, 0), to_plan(d.W_LINE[0] * end, d.W_LINE[1] * end), 3, 56.0)],
                grove=to_plan(90.5, 20.0), along=(0.0, -1.0),        # the bamboo's edge: roughly, by eye
                trees=[('cedar_lg', at['T1']), ('maple', at['T2']), ('cedar_sm', at['T3']), ('palm', to_plan(*d.PALM['at'])), ('tallow', at['T6'])],
                keep_off=[(m.SKIN, 9)] + [([(a, b), (c, b), (c, e), (a, e)], k) for (a, b, c, e), k in [((q['x0'], q['y0'], q['x1'], q['y1']), 9)] + [(v, 7) for v in (*m.STONE.values(), m.LANDING)]],
                tile=(0.0, 12.0, 24.0))


# -------------------------------------------------------------- materials
WOODS = ('plywood', 'plywood_rough', 'pine', 'wood', 'oak', 'stud')


class Tree:
    """A material's node tree, written from the texture to the surface."""

    def __init__(self, mt):
        self.t = mt.node_tree
        self.bsdf = next(n for n in self.t.nodes if n.type == 'BSDF_PRINCIPLED')
        self.out = next(n for n in self.t.nodes if n.type == 'OUTPUT_MATERIAL')
        self.isl = self.n('ShaderNodeNewGeometry').outputs['Random Per Island']      # each block, sheet, board (Cycles)
        self.uv = self.n('ShaderNodeUVMap').outputs[0]
        self.ob = self.n('ShaderNodeTexCoord').outputs['Object']

    def n(self, kind, *ins, **props):
        nd = self.t.nodes.new(kind)
        for k, v in props.items():
            setattr(nd, k, v)
        for i, v in enumerate(ins):
            self.put(nd.inputs[i], v)
        return nd

    def put(self, sock, v):
        if v is None:
            return
        if hasattr(v, 'is_output'):
            self.t.links.new(v, sock)
        else:
            sock.default_value = v

    def math(self, op, a, b=None, c=None):
        return self.n('ShaderNodeMath', a, b, c, operation=op).outputs[0]

    def at(self, vec, scale=(1, 1, 1), rot=0.0, seed=None):
        """Coordinates scaled, turned, and moved by a random amount per island."""
        v = self.n('ShaderNodeMapping', vec, None, (0, 0, rot), scale).outputs[0]
        if seed:
            k = self.n('ShaderNodeCombineXYZ', self.math('MULTIPLY', self.isl, 61.7 * seed), self.math('MULTIPLY', self.isl, 23.3 * seed),
                       self.math('MULTIPLY', self.isl, 97.1 * seed)).outputs[0]
            v = self.n('ShaderNodeVectorMath', v, k, operation='ADD').outputs[0]
        return v

    def noise(self, vec, scale=1.0, detail=4.0, rough=0.55, warp=0.0):
        nd = self.n('ShaderNodeTexNoise')
        for k, v in (('Vector', vec), ('Scale', scale), ('Detail', detail), ('Roughness', rough), ('Distortion', warp)):
            self.put(nd.inputs[k], v)
        return nd.outputs[0]

    def span(self, v, a, b, lo=0.0, hi=1.0):
        return self.n('ShaderNodeMapRange', v, a, b, lo, hi, clamp=True).outputs[0]

    def mix(self, k, a, b, blend='MIX'):
        nd = self.n('ShaderNodeMix', data_type='RGBA', blend_type=blend)
        for i, v in ((0, k), (6, a), (7, b)):
            self.put(nd.inputs[i], v)
        return nd.outputs[2]

    def tone(self, color, amount):
        """color made up to `amount` lighter or darker per island."""
        k = self.span(self.isl, 0, 1, 1 - amount, 1 + amount)
        return self.n('ShaderNodeVectorMath', color, None, None, k, operation='SCALE').outputs[0]

    def bump(self, h, dist, strength=1.0, after=None):
        nd = self.n('ShaderNodeBump')
        for k, v in (('Height', h), ('Distance', dist), ('Strength', strength), ('Normal', after)):
            self.put(nd.inputs[k], v)
        return nd.outputs[0]

    def end(self, color=None, rough=None, normal=None, **more):
        for k, v in (('Base Color', color), ('Roughness', rough), ('Normal', normal), *more.items()):
            self.put(self.bsdf.inputs[k.replace('_', ' ')], v)


def shade(rgb, k, white=0.0):
    return (*(min(1.0, c * k * (1 - white) + white) for c in rgb), 1.0)


def limewash(t, rgb, cloud=1.0, grit=1.0):
    """Lime paint brushed on: clouds in three sizes, crossing brush strokes, the block's grain."""
    big = t.noise(t.ob, 0.55, 5, 0.6, 0.8)
    mid = t.noise(t.ob, 2.6, 6, 0.65, 1.2)
    st = [t.noise(t.at(t.uv, (13, 2.6, 1), r), 1.0, 4, 0.6, 0.4) for r in (0.6, -0.75)]
    f = t.math('ADD', t.math('ADD', t.math('MULTIPLY', big, 0.42), t.math('MULTIPLY', mid, 0.34)),
               t.math('MULTIPLY', t.math('ADD', *st), 0.12))
    f = t.span(f, 0.5 - 0.17, 0.5 + 0.17)
    c = t.mix(f, shade(rgb, 1 - 0.26 * cloud), shade(rgb, 1 + 0.26 * cloud, 0.035 * cloud))
    grain = t.noise(t.ob, 95, 4, 0.7)
    pits = t.span(t.noise(t.ob, 34, 3, 0.6), 0.30, 0.42)
    nrm = t.bump(t.math('ADD', t.math('MULTIPLY', grain, 0.6), t.math('MULTIPLY', pits, 0.7)), 0.0045 * grit, 0.8)
    t.end(t.tone(c, 0.05 * cloud), 0.93, nrm, Specular_IOR_Level=0.25)


def wood(t, rgb, rings=9.0, contrast=0.30, wide=0.9, rough=0.42):
    """Sliced veneer or boards.  UV: x across the grain, y along it.  The growth rings are the contour lines of a
    field stretched along the grain, so they close into the long arches of real veneer."""
    v = t.at(t.uv, (1, 1, 1), 0.0, 1.0)
    h = t.noise(t.at(v, (wide, 0.075 * wide, 1)), 1.0, 1.6, 0.42, 0.25)
    wob = t.noise(t.at(v, (22, 0.9, 1)), 1.0, 3, 0.6)
    k = t.math('FRACT', t.math('ADD', t.math('MULTIPLY', h, rings * 2.2), t.math('MULTIPLY', wob, 0.22)))
    late = t.math('MULTIPLY', t.math('POWER', k, 2.6), t.span(k, 0.93, 1.0, 1.0, 0.0))        # slow darkening, a sharp edge
    fibre = t.noise(t.at(v, (190, 3.2, 1)), 1.0, 3, 0.6)
    pore = t.span(t.noise(t.at(v, (330, 9, 1)), 1.0, 2, 0.5), 0.62, 0.75)
    blot = t.noise(t.at(v, (1.7, 0.35, 1)), 1.0, 3, 0.5)
    f = t.math('ADD', t.math('MULTIPLY', late, 0.62), t.math('ADD', t.math('MULTIPLY', t.span(fibre, 0.3, 0.7), 0.24),
                                                             t.math('MULTIPLY', pore, 0.22)))
    c = t.mix(t.math('MULTIPLY', f, contrast * 2.0), shade(rgb, 1.10), tuple([*(c_ * k_ for c_, k_ in zip(rgb, (0.50, 0.40, 0.30))), 1.0]))
    c = t.mix(t.span(blot, 0.35, 0.7, 0.0, 0.35), c, shade(rgb, 0.86), 'MIX')
    t.end(t.tone(c, 0.07), t.span(fibre, 0.2, 0.8, rough - 0.06, rough + 0.08), t.bump(fibre, 0.0006, 0.5))


def concrete(t, rgb):
    """The slab's troweled face, polished in the cream: clouds, no sand, soft reflections."""
    big, mid = t.noise(t.ob, 0.35, 6, 0.62, 0.9), t.noise(t.ob, 1.9, 8, 0.68, 0.6)
    f = t.span(t.math('ADD', t.math('MULTIPLY', big, 0.6), t.math('MULTIPLY', mid, 0.4)), 0.34, 0.66)
    c = t.mix(f, shade(rgb, 0.72), shade(rgb, 1.22))
    t.end(c, t.span(mid, 0.3, 0.7, 0.16, 0.34), t.bump(t.noise(t.ob, 1.3, 3), 0.0025, 0.35), Specular_IOR_Level=0.5)


def grainy(t, rgb, scale, dist, vary=0.05, rough=0.95):
    """EIFS finish coat, concrete, soil: an even color with a rough surface."""
    c = t.mix(t.span(t.noise(t.ob, 0.8, 5, 0.6), 0.3, 0.7), shade(rgb, 1 - vary), shade(rgb, 1 + vary))
    t.end(c, rough, t.bump(t.noise(t.ob, scale, 3, 0.65), dist, 0.8))


def swirls(t, rgb):
    """The porch slab: a stained float finish, arcs about 9 in. wide that cut into each other."""
    nd = t.n('ShaderNodeTexVoronoi')
    for k, v in (('Vector', t.ob), ('Scale', 1.35)):
        t.put(nd.inputs[k], v)
    arcs = t.math('SINE', t.math('MULTIPLY', nd.outputs['Distance'], 150.0))
    cloud = t.span(t.noise(t.ob, 1.1, 6, 0.62, 0.8), 0.3, 0.7)
    c = t.mix(t.math('ADD', t.math('MULTIPLY', cloud, 0.85), t.math('MULTIPLY', arcs, 0.07)), shade(rgb, 0.82), shade(rgb, 1.14))
    t.end(c, 0.9, t.bump(arcs, 0.0016, 0.7, t.bump(t.noise(t.ob, 70, 3, 0.65), 0.002, 0.7)))


def cloth(t, rgb):
    """Linen: slubs along both threads, a soft sheen."""
    a, b = t.noise(t.at(t.ob, (230, 230, 14)), 1.0, 2, 0.6), t.noise(t.at(t.ob, (16, 16, 260)), 1.0, 2, 0.6)
    w = t.math('ADD', t.math('MULTIPLY', a, 0.5), t.math('MULTIPLY', b, 0.5))
    c = t.mix(t.span(w, 0.36, 0.64), shade(rgb, 0.80), shade(rgb, 1.14))
    folds = t.bump(t.noise(t.ob, 2.2, 3, 0.5, 0.6), 0.035, 0.5)
    t.end(c, 0.95, t.bump(w, 0.002, 0.8, folds), Sheen_Weight=0.25, Sheen_Roughness=0.5)


def pebbles(t, rgb):
    """Washed stone, 3/4 to 1-1/2 in.: round cells, each its own shade, dark between them."""
    nd = t.n('ShaderNodeTexVoronoi')
    for k, v in (('Vector', t.ob), ('Scale', 11.0)):
        t.put(nd.inputs[k], v)
    far, one = nd.outputs['Distance'], t.n('ShaderNodeSeparateColor', nd.outputs['Color'])
    c = t.mix(one.outputs[0], shade(rgb, 0.55), shade(rgb, 1.45))
    c = t.mix(t.math('MULTIPLY', one.outputs[1], 0.5), c, (0.46, 0.33, 0.22, 1))
    c = t.mix(t.span(far, 0.38, 0.62), c, shade(rgb, 0.10))
    t.end(c, 0.85, t.bump(t.math('SUBTRACT', 1.0, t.math('MULTIPLY', far, far)), 0.07, 1.0))


def tiles(t, rgb, low, h, w):
    nd = t.n('ShaderNodeTexBrick', offset=0.0, squash=1.0)
    v = t.n('ShaderNodeMapping', t.uv, (0, -low / 12, 0)).outputs[0]
    for k, x in (('Vector', v), ('Color1', shade(rgb, 1.0)), ('Color2', shade(rgb, 0.96)), ('Mortar', (0.42, 0.42, 0.41, 1)),
                 ('Scale', 1.0), ('Mortar Size', 0.0055), ('Mortar Smooth', 0.1), ('Brick Width', w / 12), ('Row Height', h / 12)):
        t.put(nd.inputs[k], x)
    t.end(nd.outputs[0], 0.22, t.bump(nd.outputs[1], 0.004, -0.8))


def glass(mt, t):
    """Window glass that lets the daylight in: clear, with its reflections, no refraction."""
    # the Fresnel node turns the index over on a pane's back faces, a full mirror beyond 44 degrees: give it turned over there
    ior = t.n('ShaderNodeMapRange', t.n('ShaderNodeNewGeometry').outputs['Backfacing'], 0.0, 1.0, 1.45, 1 / 1.45).outputs[0]
    fr = t.n('ShaderNodeFresnel', ior).outputs[0]
    cl = t.n('ShaderNodeBsdfTransparent', (0.93, 0.955, 0.945, 1)).outputs[0]
    gl = t.n('ShaderNodeBsdfAnisotropic', (1, 1, 1, 1), 0.0).outputs[0]
    t.put(t.out.inputs[0], t.n('ShaderNodeMixShader', fr, cl, gl).outputs[0])
    mt.surface_render_method = 'BLENDED'


def obscure(t, rgb):
    """Obscure glass: the light, no picture."""
    t.put(t.out.inputs[0], t.n('ShaderNodeMixShader', 0.06, t.n('ShaderNodeBsdfTranslucent', shade(rgb, 1)).outputs[0], t.n('ShaderNodeBsdfAnisotropic', (1, 1, 1, 1), 0.25).outputs[0]).outputs[0])


def leaf(t, rgb, thin=0.45):
    """Leaves and grass: the light comes through."""
    c = t.tone(rgb, 0.30)
    d, tr = t.n('ShaderNodeBsdfDiffuse', c).outputs[0], t.n('ShaderNodeBsdfTranslucent', c).outputs[0]
    t.put(t.out.inputs[0], t.n('ShaderNodeMixShader', thin, d, tr).outputs[0])


def textures(mats, colors, data):
    """Give the model's flat materials their textures; a name not listed keeps its flat color."""
    k = lambda name: (mats[name], Tree(mats[name]), colors[name])
    for name, cloud, grit in (('limewash', 1.0, 1.0), ('limewash_high', 0.22, 0.45), ('bath_paint', 0.10, 1.0)):
        limewash(*k(name)[1:], cloud, grit)
    for name, q in (('plywood', dict()), ('pine', dict(rings=11, contrast=0.36, wide=1.5)), ('plywood_rough', dict(rings=10, rough=0.7)),
                    ('wood', dict(rings=14, contrast=0.40, wide=1.8, rough=0.38)), ('stud', dict(rings=16, wide=2.5, rough=0.7)),
                    ('oak', dict(rings=9, contrast=0.55, wide=2.4, rough=0.35))):
        wood(*k(name)[1:], **q)
    concrete(*k('slab')[1:])
    for name, scale, dist in (('eifs', 110, 0.0035), ('concrete', 50, 0.004), ('tie', 50, 0.003),
                              ('block', 70, 0.005), ('mortar', 90, 0.004)):
        grainy(*k(name)[1:], scale, dist)
    swirls(*k('porch')[1:])
    for name in ('fabric', 'sheet'):
        cloth(*k(name)[1:])
    pebbles(*k('stone')[1:])
    mt, t, rgb = k('paver')
    t.end(t.tone(rgb, 0.16), 0.95, t.bump(t.noise(t.ob, 70, 3, 0.65), 0.004, 0.8))
    tiles(*k('tile')[1:], *data['tile'])
    glass(*k('glass')[:2])
    obscure(*k('obscure')[1:])
    mt, t, rgb = k('lamp')
    t.end(Emission_Color=(1.0, 0.86, 0.68, 1), Emission_Strength=1.6)
    mt, t, rgb = k('granite')
    s = t.noise(t.ob, 130, 2, 0.6)
    t.end(t.mix(t.span(s, 0.60, 0.70), shade(rgb, 1), (0.22, 0.22, 0.23, 1)), 0.38)      # honed
    mt, t, rgb = k('marble')
    vein = t.math('ABSOLUTE', t.math('SUBTRACT', t.noise(t.ob, 1.7, 6, 0.6, 1.4), 0.5))
    t.end(t.mix(t.span(vein, 0.0, 0.05), shade(rgb, 0.74), shade(rgb, 1)), 0.32)         # honed, a few soft grey veins
    grainy(*k('ceiling_paint')[1:], 120, 0.0006, 0.01)
    mt, t, rgb = k('grass')
    t.end(t.mix(t.span(t.noise(t.ob, 1.6, 8, 0.7), 0.3, 0.7), shade(rgb, 0.55), (0.23, 0.21, 0.09, 1)), 1.0, t.bump(t.noise(t.ob, 14, 6, 0.7), 0.12, 0.9))


def map_uv(me, wooden, upright):
    """UV in feet.  Flat parts: along the face and up.  Wood: x across and y along the grain, which runs along each
    piece's longest side; up on plywood sheets."""
    uv = me.uv_layers.new(name='UV')
    co = [tuple(v.co) for v in me.vertices]
    up = list(range(len(co)))

    def root(i):
        while up[i] != i:
            up[i] = up[up[i]]
            i = up[i]
        return i
    if wooden:
        for p in me.polygons:
            a = root(p.vertices[0])
            for v in p.vertices[1:]:
                up[root(v)] = a
        far, box = {}, {}
        for ed in me.edges:
            a, b = (co[v] for v in ed.vertices)
            r, L = root(ed.vertices[0]), math.dist(a[:2], b[:2])
            if L > far.get(r, (0,))[0]:
                far[r] = (L, ((b[0] - a[0]) / L, (b[1] - a[1]) / L, 0.0))
        for i, c in enumerate(co):
            q = box.setdefault(root(i), [list(c), list(c)])
            for j in range(3):
                q[0][j], q[1][j] = min(q[0][j], c[j]), max(q[1][j], c[j])
    for p in me.polygons:
        n = p.normal
        if wooden:
            r = root(p.vertices[0])
            lo, hi = box[r]
            L, d = far.get(r, (0.0, (1.0, 0.0, 0.0)))
            g = (0.0, 0.0, 1.0) if upright or hi[2] - lo[2] >= max(L, math.dist(lo[:2], hi[:2]) * 0.72) else d
            c = [(a + b) / 2 for a, b in zip(lo, hi)]
            t = (n[1] * g[2] - n[2] * g[1], n[2] * g[0] - n[0] * g[2], n[0] * g[1] - n[1] * g[0])
            k = math.hypot(*t)
            if k < 0.3:                              # end grain
                t, g = d, (-d[1], d[0], 0.0)
                k = 1.0
            t = [x / k for x in t]
        else:
            c = (0.0, 0.0, 0.0)
            if abs(n[2]) > 0.7:
                t, g = (1.0, 0.0, 0.0), (0.0, 1.0, 0.0)
            else:
                k = math.hypot(n[0], n[1])
                t, g = (-n[1] / k, n[0] / k, 0.0), (0.0, 0.0, 1.0)
        for li in p.loop_indices:
            q = co[me.loops[li].vertex_index]
            uv.data[li].uv = (sum((q[i] - c[i]) * t[i] for i in range(3)), sum((q[i] - c[i]) * g[i] for i in range(3)))


ROUND = {'wood': 0.10, 'oak': 0.12, 'pine': 0.05, 'door_paint': 0.06, 'white': 0.30, 'steel': 0.06, 'dark': 0.10, 'granite': 0.12, 'marble': 0.08, 'grey': 0.05}     # in.


def soften(ob, mat):
    """Round the hard edges of fixtures and trim a little, so that they catch the light; the solid itself is kept."""
    w = ROUND.get(mat)
    if w:
        md = ob.modifiers.new('Soft edges', 'BEVEL')
        md.width, md.segments, md.limit_method, md.angle_limit = w / 12, 2, 'ANGLE', math.radians(40)
        md.use_clamp_overlap, md.harden_normals = True, False


# ---------------------------------------------------------------- the yard
def scenery(bpy, data):
    """Fences on the two lines, the bamboo grove, trees and grass."""
    import random
    from mathutils import Matrix, Vector
    q, FT = data['photo'], 1 / 12.0
    rnd = random.Random(7)
    coll = bpy.data.collections.new(SCENE)
    bpy.context.scene.collection.children.link(coll)
    z0 = q['grade'] * FT

    def mat(name, rgb, kind=leaf, **more):
        mt = bpy.data.materials.new(name)
        mt.use_nodes = True
        mt.diffuse_color = (*rgb, 1)
        kind(Tree(mt), rgb, **more)
        return mt
    bark = mat('bark', (0.17, 0.12, 0.085), grainy, scale=9, dist=0.05, vary=0.3)
    rail = mat('fence', (0.16, 0.10, 0.06), wood, rings=14, wide=2.0, rough=0.8)
    culm = mat('bamboo culm', (0.34, 0.36, 0.10), grainy, scale=6, dist=0.004, vary=0.25, rough=0.4)

    class Parts:
        def __init__(self):
            self.v, self.f, self.m = [], [], []

        def tube(self, pts, radii, mi, n=6):
            rows = []
            for i, (p, r) in enumerate(zip(pts, radii)):
                d = (pts[min(i + 1, len(pts) - 1)] - pts[max(i - 1, 0)]).normalized()
                a = d.cross(Vector((0.3, 1, 0.1))).normalized()
                b = d.cross(a)
                rows.append(len(self.v))
                self.v += [p + a * (r * math.cos(2 * math.pi * k / n)) + b * (r * math.sin(2 * math.pi * k / n)) for k in range(n)]
            for a, b in zip(rows, rows[1:]):
                for k in range(n):
                    self.f.append((a + k, a + (k + 1) % n, b + (k + 1) % n, b + k))
                    self.m.append(mi)

        def leaf(self, p, L, w, mi, droop=0.5):
            d = Vector((rnd.gauss(0, 1), rnd.gauss(0, 1), rnd.gauss(-droop, 0.5))).normalized()
            s = d.cross(Vector((rnd.gauss(0, 1), rnd.gauss(0, 1), rnd.gauss(0, 1)))).normalized() * (w / 2)
            i = len(self.v)
            self.v += [p, p + d * (L * 0.4) + s, p + d * L, p + d * (L * 0.4) - s]
            self.f.append((i, i + 1, i + 2, i + 3))
            self.m.append(mi)

        def mesh(self, name, mats):
            me = bpy.data.meshes.new(name)
            me.from_pydata(self.v, [], self.f)
            for x in mats:
                me.materials.append(x)
            me.polygons.foreach_set('material_index', self.m)
            me.uv_layers.new(name='UV')
            return me

    def place(name, me, p, size=1.0, turn=None):
        ob = bpy.data.objects.new(name, me)
        ob.matrix_world = Matrix.Translation((p[0] * FT, p[1] * FT, z0 - 0.05)) @ Matrix.Rotation(
            rnd.uniform(0, 6.28) if turn is None else turn, 4, 'Z') @ Matrix.Scale(size, 4)
        coll.objects.link(ob)
        return ob

    def bamboo(i):
        me = Parts()
        for _ in range(15):
            a, r, h = rnd.uniform(0, 6.28), 1.7 * math.sqrt(rnd.random()), rnd.uniform(13, 21)
            base, out = Vector((r * math.cos(a), r * math.sin(a), 0)), Vector((math.cos(a), math.sin(a), 0)) * rnd.uniform(0.6, 3.4)
            pts = [base + Vector((0, 0, h * k / 8)) + out * (k / 8) ** 2.4 for k in range(9)]
            me.tube(pts, [0.07 - 0.05 * k / 8 for k in range(9)], 0)
            for _ in range(260):
                k = 1 - 0.80 * rnd.random() ** 1.3
                j = min(int(k * 8), 7)
                c = pts[j].lerp(pts[j + 1], k * 8 - j)
                me.leaf(c + Vector((rnd.gauss(0, 0.55), rnd.gauss(0, 0.55), rnd.gauss(0, 0.3))), rnd.uniform(0.35, 0.65), 0.075, 1, 0.9)
        return me.mesh(f'Bamboo {i}', [culm, mat(f'bamboo leaf {i}', ((0.20, 0.30, 0.055), (0.16, 0.26, 0.05), (0.25, 0.32, 0.07))[i])])

    def tree(name, h, wide, rgb, foot, n=9000, size=0.42, lump=0.34):
        me = Parts()
        top = Vector((rnd.gauss(0, 0.6), rnd.gauss(0, 0.6), h * 0.8))
        me.tube([top * (k / 6) + Vector((rnd.gauss(0, 0.15), rnd.gauss(0, 0.15), 0)) for k in range(7)], [h * 0.021 * (1 - 0.8 * k / 6) for k in range(7)], 0, 9)
        puffs = []
        for _ in range(80):
            a, k = rnd.uniform(0, 6.28), rnd.random()
            r = wide * math.sin(math.pi * (0.12 + 0.80 * k)) * math.sqrt(rnd.uniform(0.15, 1))
            c = Vector((r * math.cos(a), r * math.sin(a), h * (foot + (1 - foot) * k)))
            puffs.append((c, wide * rnd.uniform(0.15, 0.28)))
            c.z = max(c.z, h * foot + puffs[-1][1] * lump * 0.8)         # nothing below the crown's foot
            j, q_ = len(me.v), puffs[-1][1] * lump            # a dark lump inside, so the crown is not see-through
            me.v += [c + Vector((q_ * math.sin(math.pi * v_ / 5) * math.cos(1.0472 * u_), q_ * math.sin(math.pi * v_ / 5) * math.sin(1.0472 * u_),
                                 q_ * 0.8 * math.cos(math.pi * v_ / 5))) for v_ in range(6) for u_ in range(6)]
            for v_ in range(5):
                for u_ in range(6):
                    me.f.append((j + 6 * v_ + u_, j + 6 * v_ + (u_ + 1) % 6, j + 6 * v_ + 6 + (u_ + 1) % 6, j + 6 * v_ + 6 + u_))
                    me.m.append(1)
            s = top * min(1.0, max(foot / 0.8, k * 0.9))                # the lowest branch leaves the trunk at the crown's foot
            me.tube([s, s.lerp(c, 0.5) + Vector((0, 0, 0.4)), c], [h * 0.004, h * 0.0025, h * 0.001], 0, 5)
        for _ in range(n):
            c, r = rnd.choice(puffs)
            d = Vector((rnd.gauss(0, 1), rnd.gauss(0, 1), rnd.gauss(0, 0.8))).normalized() * (r * rnd.random() ** 0.4)
            d.z = max(d.z, 2 * h * foot - 2 * c.z - d.z)                 # a leaf below the crown's foot goes as far above it
            me.leaf(c + d, size * rnd.uniform(0.7, 1.3), size * 0.6, 1, 0.3)
        return me.mesh(name, [bark, mat(name + ' leaf', rgb)])

    # the grove, from the south end outward: how far it really spreads is not measured
    g, u = q['grove'], q['along']
    n = (-u[1], u[0])
    kinds = [bamboo(i) for i in range(3)]
    for i in range(46):
        a, b = rnd.uniform(-20, 17) * 12, rnd.uniform(3, 15) * 12
        place(f'Bamboo {i + 1}', rnd.choice(kinds), (g[0] + u[0] * a + n[0] * b, g[1] + u[1] * a + n[1] * b), rnd.uniform(0.75, 1.1))
    def cedar_tree(name, h, wide, rgb, foot, trunk_r, irregular=0.14, n=26000, size=0.34):
        """Conical evergreen cedar: tapered trunk, tiered conical crown starting at `h * foot`."""
        me = Parts()
        top = Vector((rnd.gauss(0, 0.25 if irregular < 0.1 else 0.7), rnd.gauss(0, 0.25 if irregular < 0.1 else 0.7), h * 0.96))
        me.tube([top * (k / 7) for k in range(8)], [trunk_r * (1 - 0.9 * k / 7) for k in range(8)], 0, 9)
        puffs = []
        n_puffs = 110 if h > 25 else 75
        for _ in range(n_puffs):
            a, k = rnd.uniform(0, 6.28), rnd.random() ** 1.15
            cone_r = wide * ((1.0 - k) ** 0.85) * (1.0 + rnd.gauss(0, irregular))
            r = max(0.2, cone_r * math.sqrt(rnd.uniform(0.18, 1.0)))
            c = Vector((r * math.cos(a), r * math.sin(a), h * (foot + (1.0 - foot) * k)))
            pr = max(0.35, wide * (1.0 - k * 0.65) * rnd.uniform(0.10, 0.18))
            puffs.append((c, pr))
            j, q_ = len(me.v), pr * 0.22
            me.v += [c + Vector((q_ * math.sin(math.pi * v_ / 5) * math.cos(1.0472 * u_), q_ * math.sin(math.pi * v_ / 5) * math.sin(1.0472 * u_),
                                 q_ * 0.75 * math.cos(math.pi * v_ / 5))) for v_ in range(6) for u_ in range(6)]
            for v_ in range(5):
                for u_ in range(6):
                    me.f.append((j + 6 * v_ + u_, j + 6 * v_ + (u_ + 1) % 6, j + 6 * v_ + 6 + (u_ + 1) % 6, j + 6 * v_ + 6 + u_))
                    me.m.append(1)
            s = top * min(0.95, max(foot, foot + (0.95 - foot) * k))
            me.tube([s, s.lerp(c, 0.5) + Vector((0, 0, 0.2)), c], [trunk_r * 0.12, trunk_r * 0.07, 0.03], 0, 5)
            puffs += [(s.lerp(c, k_), pr * 0.9) for k_ in (0.45, 0.72)]          # green along the limb too, not only at its end
        for _ in range(n):
            c, r = rnd.choice(puffs)
            d = Vector((rnd.gauss(0, 1), rnd.gauss(0, 1), rnd.gauss(0, 0.65))).normalized() * (r * rnd.random() ** 0.45)
            me.leaf(c + d, size * rnd.uniform(0.7, 1.3), size * 0.55, 1, 0.4)
        return me.mesh(name, [bark, mat(name + ' leaf', rgb)])

    def palm_tree(name, h, reach, rgb):
        """A short palm: a rough trunk, arching fronds with drooping leaflets."""
        me = Parts()
        me.tube([Vector((0.04 * k, 0, h * k / 5)) for k in range(6)], [0.5, 0.46, 0.42, 0.42, 0.45, 0.35], 0, 10)
        top = Vector((0.2, 0, h))
        for i in range(26):
            a, up_ = i * 2.4, rnd.uniform(0.1, 1.2)
            d = Vector((math.cos(a), math.sin(a), 0))
            pts = [top + d * (reach * t) + Vector((0, 0, up_ * 2.2 * t - (1.4 + up_) * 1.5 * t * t)) for t in (k / 8 for k in range(9))]
            me.tube(pts, [0.05 - 0.005 * k for k in range(9)], 1, 4)
            side = Vector((-d.y, d.x, 0))
            for k in range(1, 9):
                for j in range(5):
                    p = pts[k - 1].lerp(pts[k], j / 5)
                    for s_ in (-1, 1):
                        tip = p + side * (s_ * (0.95 - 0.07 * k)) + d * 0.35 + Vector((0, 0, -0.35))
                        n_ = len(me.v)
                        me.v += [p, p.lerp(tip, 0.4) + Vector((0, 0, 0.05)) + d * 0.05, tip, p.lerp(tip, 0.4) - d * 0.05]
                        me.f.append((n_, n_ + 1, n_ + 2, n_ + 3))
                        me.m.append(1)
        return me.mesh(name, [bark, mat(name + ' leaf', rgb)])

    # height, crown radius, ft; foot: where the crown starts (by the owner's eye, notes/trees.md)
    own = {
        'cedar_lg': cedar_tree('Large cedar (T1)', 55.0, 18.2, (0.052, 0.100, 0.042), 6.0 / 55.0, 25.1 / 24.0, irregular=0.18, n=170000, size=0.42),
        'maple':    tree('Red maple (T2)', 32.0, 11.7, (0.11, 0.19, 0.045), 8.0 / 32.0, 90000, 0.36, lump=0.16),
        'cedar_sm': cedar_tree('Small cedar (T3)', 11.5, 10.1, (0.060, 0.115, 0.048), 2.0 / 11.5, 5.0 / 24.0, irregular=0.06, n=70000, size=0.20),
        'palm':     palm_tree('Palm (T5)', 5.0, 3.2, (0.09, 0.17, 0.045)),
        'tallow':   tree('Chinese tallow (T6)', 28, 10, (0.15, 0.24, 0.05), 7.0 / 28, 60000, 0.28, lump=0.12),
    }
    for name, p in q['trees']:
        place(own[name].name + ' (taped)' if name in ('cedar_lg', 'maple', 'cedar_sm', 'palm', 'tallow') else own[name].name + ' (roughly placed)', own[name], p)
    far = [tree(f'Far tree {i}', h, w, c, 0.12, 13000, 1.25) for i, (h, w, c) in enumerate((
        (48, 17, (0.075, 0.13, 0.04)), (58, 15, (0.06, 0.11, 0.045)), (40, 18, (0.10, 0.17, 0.045))))]
    for i in range(80):                                     # the horizon: neighbors' trees, invented
        a = 2 * math.pi * (i + rnd.uniform(-0.4, 0.4)) / 80
        r = rnd.uniform(150, 215) * 12
        place(f'Far tree {i + 1}', rnd.choice(far), (176 + r * math.cos(a), 200 + r * math.sin(a)), rnd.uniform(0.8, 1.2))

    # post-and-rail fences on the S and W lines
    for i, (a, b, rails, h) in enumerate(q['fences']):
        me, L = Parts(), math.dist(a, b)
        d = ((b[0] - a[0]) / L, (b[1] - a[1]) / L)

        def beam(s0, s1, w, lo, hi):
            c = [Vector(((a[0] + d[0] * s - d[1] * k) * FT, (a[1] + d[1] * s + d[0] * k) * FT, z * FT))
                 for z in (lo, hi) for s, k in ((s0, -w), (s1, -w), (s1, w), (s0, w))]
            j = len(me.v)
            me.v += c
            for f in ((3, 2, 1, 0), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7)):
                me.f.append(tuple(j + k for k in f))
                me.m.append(0)
        s = 0.0
        while s < L:
            beam(s - 2.5, s + 2.5, 2.5, 0, h + 4)
            for r in range(rails):
                z = h - r * (h - 8) / max(rails, 2)
                beam(s, min(s + 96, L), 1.0, z - 6, z)
            s += 96
        m_ = me.mesh(f'Fence {i + 1}', [rail])
        m_.uv_layers.remove(m_.uv_layers[0])
        map_uv(m_, True, False)
        ob = bpy.data.objects.new(f'Fence {i + 1}', m_)
        ob.location.z = z0
        coll.objects.link(ob)

    # the land beyond the lot
    me = bpy.data.meshes.new('Land')
    R = 700
    me.from_pydata([(-R, -R, z0 - 0.3), (R, -R, z0 - 0.3), (R, R, z0 - 0.3), (-R, R, z0 - 0.3)], [], [(0, 1, 2, 3)])
    me.materials.append(bpy.data.materials['grass'])
    coll.objects.link(bpy.data.objects.new('Land beyond', me))
    grass(bpy, coll, q, rnd, Parts, mat, z0)


def grass(bpy, coll, q, rnd, Parts, mat, z0):
    """Tufts on the lawn round the house, off the building, its slabs, the washed stone and the landing."""
    from mathutils import Vector
    FT = 1 / 12.0

    def where(p, ring):
        """Is p inside the ring, and how far from its line."""
        ins, near = False, 1e9
        for a, b in zip(ring, ring[1:] + ring[:1]):
            if (a[1] > p[1]) != (b[1] > p[1]) and p[0] < a[0] + (p[1] - a[1]) * (b[0] - a[0]) / (b[1] - a[1]):
                ins = not ins
            L2 = (b[0] - a[0]) ** 2 + (b[1] - a[1]) ** 2
            k = max(0, min(1, ((p[0] - a[0]) * (b[0] - a[0]) + (p[1] - a[1]) * (b[1] - a[1])) / L2)) if L2 else 0
            near = min(near, math.dist(p, (a[0] + (b[0] - a[0]) * k, a[1] + (b[1] - a[1]) * k)))
        return ins, near

    def off(x, y):
        return not any(ins or near < k for (ins, near), k in ((where((x * 12, y * 12), ring), k) for ring, k in q['keep_off']))

    far = q['bank'][-1][0]
    lo, hi = [min(c) / 12 for c in zip(*far)], [max(c) / 12 for c in zip(*far)]

    def ground(x, y):
        """The lawn's height: today's ground, higher on the bank beside the house."""
        if not (lo[0] < x < hi[0] and lo[1] < y < hi[1]):
            return z0
        last = None
        for ring, z in q['bank']:
            ins, near = where((x * 12, y * 12), ring)
            if ins:
                return (z if last is None else last[1] + (z - last[1]) * last[0] / max(last[0] + near, 1e-6)) * FT
            last = near, z
        return z0
    tuft = Parts()
    for _ in range(26):
        p, a, h = Vector((rnd.gauss(0, 0.13), rnd.gauss(0, 0.13), 0)), rnd.uniform(0, 6.28), rnd.uniform(0.12, 0.27)
        s = Vector((math.cos(a), math.sin(a), 0))
        lean = Vector((-s.y, s.x, 0)) * rnd.uniform(0.02, 0.12) + s * rnd.gauss(0, 0.03)
        i = len(tuft.v)
        tuft.v += [p - s * 0.008, p + s * 0.008, p + lean * 0.5 + s * 0.006 + Vector((0, 0, h * 0.6)), p + lean + Vector((0, 0, h))]
        tuft.f += [(i, i + 1, i + 2, i + 3)]
        tuft.m += [0]
    blade = mat('grass blade', (0.13, 0.20, 0.045))
    tob = bpy.data.objects.new('Grass tuft', tuft.mesh('Grass tuft', [blade]))
    coll.objects.link(tob)
    tob.location = (0, 0, -30)                              # the original, out of sight under the ground
    v, f, step = [], [], 0.75
    cx, cy, R = 15, 17, 66
    for i in range(int(2 * R / step)):
        for j in range(int(2 * R / step)):
            x, y = cx - R + i * step, cy - R + j * step
            if math.hypot(x - cx, y - cy) < R and off(x + step / 2, y + step / 2):
                k = len(v)
                v += [(a, b, ground(a, b)) for a, b in ((x, y), (x + step, y), (x + step, y + step), (x, y + step))]
                f.append((k, k + 1, k + 2, k + 3))
    me = bpy.data.meshes.new('Lawn')
    me.from_pydata(v, [], f)
    lawn = bpy.data.objects.new('Lawn', me)
    coll.objects.link(lawn)
    ng = bpy.data.node_groups.new('Grass', 'GeometryNodeTree')
    ng.interface.new_socket('Geometry', in_out='INPUT', socket_type='NodeSocketGeometry')
    ng.interface.new_socket('Geometry', in_out='OUTPUT', socket_type='NodeSocketGeometry')
    N, L = ng.nodes, ng.links
    i, o = N.new('NodeGroupInput'), N.new('NodeGroupOutput')
    pts, inst, info = N.new('GeometryNodeDistributePointsOnFaces'), N.new('GeometryNodeInstanceOnPoints'), N.new('GeometryNodeObjectInfo')
    pts.inputs['Density'].default_value = 14.0
    info.inputs['Object'].default_value = tob
    turn, size = N.new('FunctionNodeRandomValue'), N.new('FunctionNodeRandomValue')
    turn.data_type = 'FLOAT_VECTOR'
    turn.inputs[0].default_value, turn.inputs[1].default_value = (0, 0, 0), (0.15, 0.15, 6.28)
    size.inputs[2].default_value, size.inputs[3].default_value = 0.55, 1.15
    L.new(i.outputs[0], pts.inputs['Mesh'])
    L.new(pts.outputs['Points'], inst.inputs['Points'])
    L.new(info.outputs['Geometry'], inst.inputs['Instance'])
    L.new(turn.outputs[0], inst.inputs['Rotation'])
    L.new(size.outputs[1], inst.inputs['Scale'])
    L.new(inst.outputs[0], o.inputs[0])
    lawn.modifiers.new('Grass', 'NODES').node_group = ng


# ------------------------------------------------------- light and cameras
def sky(bpy):
    """The photo world: a clear sky with its sun where the Sun lamp is (the lamp gives the sunlight)."""
    w = bpy.data.worlds.new('Photo sky')
    w.use_nodes = True
    w.use_fake_user = True
    t = w.node_tree
    s = t.nodes.new('ShaderNodeTexSky')
    s.sky_type, s.sun_disc = 'MULTIPLE_SCATTERING', False
    x, y, z = SUN['toward']
    s.sun_elevation = math.atan2(-z, math.hypot(x, y))
    s.sun_rotation = math.atan2(-x, -y) % (2 * math.pi)         # clockwise from +Y
    bg = next(n for n in t.nodes if n.type == 'BACKGROUND')
    t.links.new(s.outputs[0], bg.inputs[0])
    bg.inputs[1].default_value = SKY
    return w


def window_lights(bpy, coll, data):
    """Soft light inside each window, and at the lamps of the rooms without one."""
    from mathutils import Matrix, Vector
    photo = data['photo']
    rows = [('Window light', c, (*n, -0.12), w, h, WINDOW * w * h / 144, (1.0, 0.975, 0.94)) for c, n, w, h in photo['lights']]
    rows += [('Lamp', c, n, w, h, watts, (1.0, 0.94, 0.86)) for c, n, w, h, watts in photo['lamps']]
    for i, (name, c, n, w, h, watts, color) in enumerate(rows):
        ld = bpy.data.lights.new(f'{name} {i + 1}', 'AREA')
        ld.shape, ld.size, ld.size_y, ld.energy, ld.color = 'RECTANGLE', w / 12, h / 12, watts, color
        ob = bpy.data.objects.new(ld.name, ld)
        ob.matrix_world = Matrix.Translation(Vector(c) / 12) @ Vector(n).to_track_quat('-Z', 'Y').to_matrix().to_4x4()
        ob.visible_camera = ob.visible_glossy = False
        ob.hide_render = not watts
        coll.objects.link(ob)


def cameras(bpy, coll):
    from mathutils import Matrix, Vector
    out = []
    for name, (eye, at, lens, shift, ev, kelvin) in VIEWS.items():
        cam = bpy.data.objects.new('Photo: ' + name, bpy.data.cameras.new('Photo: ' + name))
        cam.data.lens, cam.data.shift_y = lens, shift
        cam.data.clip_start, cam.data.clip_end = 0.1, 3000
        d = Vector((at[0] - eye[0], at[1] - eye[1], 0))         # level: the walls stay upright in the picture
        cam.matrix_world = Matrix.Translation(Vector(eye) / 12) @ d.to_track_quat('-Z', 'Y').to_matrix().to_4x4()
        cam['view layer'], cam['exposure'], cam['white balance'] = PHOTO_LAYER, ev, kelvin
        coll.objects.link(cam)
        out.append(cam)
    return out


def ready(bpy, scene, cam, samples=SAMPLES, size=SIZE):
    """Set the scene to take photo `cam`: F12 in Blender then gives the same picture."""
    scene.camera = cam
    scene.world = bpy.data.worlds['Photo sky']
    scene.render.engine = 'CYCLES'
    c = scene.cycles
    c.samples, c.use_adaptive_sampling, c.adaptive_threshold = samples, True, 0.03
    c.use_denoising, c.denoiser = True, 'OPENIMAGEDENOISE'
    c.max_bounces, c.diffuse_bounces, c.glossy_bounces, c.transparent_max_bounces = 12, 8, 4, 24
    c.sample_clamp_indirect, c.caustics_reflective, c.caustics_refractive = 6.0, False, False
    c.use_guiding = True
    scene.render.resolution_x, scene.render.resolution_y = size
    scene.view_settings.view_transform = 'AgX'
    scene.view_settings.look = 'AgX - Medium High Contrast'
    scene.view_settings.exposure = cam['exposure']
    scene.view_settings.use_white_balance = True
    scene.view_settings.white_balance_temperature = cam['white balance']
    for vl in scene.view_layers:
        vl.use = vl.name == cam['view layer']
