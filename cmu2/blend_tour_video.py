"""720p 15fps photo-realistic walkthrough video builder for the CMU2 ADU.

    python cmu2/blend_tour_video.py                  # render all keyframes + assemble MP4
    python cmu2/blend_tour_video.py --assemble-only  # rebuild MP4 from rendered keyframes
    python cmu2/blend_tour_video.py --samples 6

Produces:
  - cmu2/out/tour/video_frames/kf_XXX.png   (resumable 1280x720 Cycles keyframes)
  - cmu2/out/tour/01_front_door.png ... 15_office_chair_window.png (updated 720p hero stills)
  - cmu2/out/tour/cmu2_walkthrough_720p.mp4 (15fps H.264 yuv420p, VLC-ready)
"""
import argparse
import math
import os
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'out')
BLEND = os.path.join(OUT, 'cmu2_adu.blend')
TOUR_DIR = os.path.join(OUT, 'tour')
KF_DIR = os.path.join(TOUR_DIR, 'video_frames')
SEG_DIR = os.path.join(TOUR_DIR, 'video_segs')
MP4_OUT = os.path.join(TOUR_DIR, 'cmu2_walkthrough_720p.mp4')

W, H = 1280, 720
FPS = 15

# Each hero stop: (slug, eye (in., AFF), look_at (in.), lens_mm, shift_y, ev, kelvin, open_d1, hold_sec)
HERO_STOPS = {
    '01': ('01_front_door',          (235, 760, 62), (235, 360), 24.0,  0.08, 1.50, 7200, False, 1.8),
    '02': ('02_entry_living',        (168, 314, 60), (206, 200), 18.0,  0.06, 2.15, 6500, True,  0.8),
    '03': ('03_sofa_look_west',      (192, 268, 58), (70, 210),  18.0,  0.06, 2.15, 6500, True,  1.2),
    '04': ('04_sofa_look_north',     (192, 258, 58), (132, 330), 18.0,  0.10, 2.15, 6500, True,  1.2),
    '05': ('05_sofa_look_east',      (184, 268, 58), (325, 298), 18.0,  0.08, 2.15, 6500, True,  1.2),
    '06': ('06_sofa_look_se',        (184, 268, 58), (264, 154), 18.0,  0.06, 2.15, 6500, True,  1.0),
    '07': ('07_bedroom',             (296, 112, 58), (394, 166), 18.0,  0.05, 2.15, 6500, True,  1.4),
    '08': ('08_bedroom_to_bath',     (322, 138, 58), (260, 48),  18.0,  0.05, 2.15, 6500, True,  1.2),
    '09': ('09_master_bath_shower',  (262, 38, 58),  (224, 88),  17.0,  0.06, 2.35, 6200, True,  1.2),
    '10': ('10_master_bath_sink',    (234, 62, 58),  (262, -10), 17.0,  0.04, 2.25, 6400, True,  1.2),
    '11': ('11_half_bath_glance',    (168, 150, 56), (178, 116), 16.0, -0.06, 3.00, 6200, True,  1.2),
    '12': ('12_kitchen_sink_view',   (48, 246, 60),  (258, 272), 18.0,  0.08, 2.15, 6500, True,  2.0),
    '13': ('13_laundry',             (62, 144, 58),  (62, 92),   18.0,  0.04, 2.35, 6300, True,  1.0),
    '14': ('14_office',              (58, 98, 58),   (42, 42),   18.0,  0.04, 2.15, 6500, True,  1.0),
    '15': ('15_office_chair_window', (68, 52, 46),   (0, 56),    21.0,  0.02, 1.90, 6600, True,  2.5),
}


def lerp(a, b, t):
    return a + (b - a) * t


def lerp_dir(e0, a0, e1, a1, t):
    """Interpolate camera look-at direction smoothly by angle (avoiding flip artifacts)."""
    u0 = (a0[0] - e0[0], a0[1] - e0[1])
    u1 = (a1[0] - e1[0], a1[1] - e1[1])
    ang0 = math.atan2(u0[1], u0[0])
    ang1 = math.atan2(u1[1], u1[0])
    diff = (ang1 - ang0 + math.pi) % (2 * math.pi) - math.pi
    ang = ang0 + diff * t
    e = (lerp(e0[0], e1[0], t), lerp(e0[1], e1[1], t), lerp(e0[2], e1[2], t))
    return e, (e[0] + math.cos(ang) * 120.0, e[1] + math.sin(ang) * 120.0)


def kf_from_stops(s0, s1, t):
    _, e0, a0, l0, sh0, ev0, k0, d0, _ = HERO_STOPS[s0]
    _, e1, a1, l1, sh1, ev1, k1, d1, _ = HERO_STOPS[s1]
    e, a = lerp_dir(e0, a0, e1, a1, t)
    return (e, a, lerp(l0, l1, t), lerp(sh0, sh1, t), lerp(ev0, ev1, t), round(lerp(k0, k1, t)), d1 if t >= 0.65 else d0)


def build_sequence():
    """Return (keyframes, segments).

    Each keyframe is (name, eye, at, lens, shift, ev, kelvin, open_d1).
    Each segment is (kind, duration_sec, kf_names) where kind is 'hold', 'interp', or 'fade'.
    """
    kfs = []
    kf_idx = {}

    def add_kf(tag, eye, at, lens, shift, ev, kelvin, open_d1):
        if tag in kf_idx:
            return tag
        kf_idx[tag] = len(kfs)
        kfs.append((tag, eye, at, lens, shift, ev, kelvin, open_d1))
        return tag

    def add_hero(code):
        slug, eye, at, lens, shift, ev, kel, od1, _hold = HERO_STOPS[code]
        return add_kf(f'hero_{code}', eye, at, lens, shift, ev, kel, od1)

    def add_between(name, s0, s1, n_mid, dur, kind='interp'):
        names = [add_hero(s0)]
        for i in range(1, n_mid + 1):
            t = i / (n_mid + 1)
            names.append(add_kf(f'{name}_{i}', *kf_from_stops(s0, s1, t)))
        names.append(add_hero(s1))
        return (kind, dur, names)

    segs = []

    # 01: Backed-up full North elevation
    segs.append(('hold', HERO_STOPS['01'][8], [add_hero('01')]))

    # Walk up the lawn/entry toward door D1 and step inside
    s01_02 = [add_hero('01')]
    approach = [
        ((212, 630, 62), (200, 320), 23.0, 0.08, 1.55, 7100, False),
        ((188, 510, 62), (176, 310), 21.5, 0.07, 1.60, 7000, False),
        ((172, 415, 62), (172, 290), 20.0, 0.06, 1.75, 6800, True),
        ((168, 355, 61), (186, 250), 19.0, 0.06, 1.95, 6650, True),
    ]
    for i, data in enumerate(approach, 1):
        s01_02.append(add_kf(f'walk_01_02_{i}', *data))
    s01_02.append(add_hero('02'))
    segs.append(('interp', 3.4, s01_02))
    segs.append(('hold', HERO_STOPS['02'][8], [add_hero('02')]))

    # Walk from entry to in front of the sofa
    segs.append(add_between('walk_02_03', '02', '03', 2, 2.2))
    segs.append(('hold', HERO_STOPS['03'][8], [add_hero('03')]))

    # Look around from in front of the sofa: West -> North -> East -> SE
    segs.append(add_between('pan_03_04', '03', '04', 2, 2.0))
    segs.append(('hold', HERO_STOPS['04'][8], [add_hero('04')]))
    segs.append(add_between('pan_04_05', '04', '05', 2, 2.2))
    segs.append(('hold', HERO_STOPS['05'][8], [add_hero('05')]))
    segs.append(add_between('pan_05_06', '05', '06', 2, 1.8))
    segs.append(('hold', HERO_STOPS['06'][8], [add_hero('06')]))

    # Walk SE through open bedroom door into the bedroom (crossfade cleanly past door leaf)
    segs.append(('fade', 1.4, [add_hero('06'), add_hero('07')]))
    segs.append(('hold', HERO_STOPS['07'][8], [add_hero('07')]))

    # Turn SW in bedroom toward master bath barn door
    segs.append(add_between('pan_07_08', '07', '08', 2, 2.0))
    segs.append(('hold', HERO_STOPS['08'][8], [add_hero('08')]))

    # Walk into master bath shower view (clean doorway fade)
    segs.append(('fade', 1.3, [add_hero('08'), add_hero('09')]))
    segs.append(('hold', HERO_STOPS['09'][8], [add_hero('09')]))

    # Look around master bath: shower -> sink & window
    segs.append(add_between('pan_09_10', '09', '10', 2, 2.0))
    segs.append(('hold', HERO_STOPS['10'][8], [add_hero('10')]))

    # Walk back out past the open half bath door
    segs.append(('fade', 1.4, [add_hero('10'), add_hero('11')]))
    segs.append(('hold', HERO_STOPS['11'][8], [add_hero('11')]))

    # Continue to in front of the kitchen sink, looking back over kitchen & living room
    s11_12 = [add_hero('11'),
              add_kf('walk_11_12_1', (140, 200, 58), (110, 230), 18.0, 0.06, 2.25, 6400, True),
              add_kf('walk_11_12_2', (88, 228, 59), (190, 256), 18.0, 0.07, 2.20, 6450, True),
              add_hero('12')]
    segs.append(('interp', 2.4, s11_12))
    segs.append(('hold', HERO_STOPS['12'][8], [add_hero('12')]))

    # Turn south into the laundry doorway
    segs.append(('fade', 1.3, [add_hero('12'), add_hero('13')]))
    segs.append(('hold', HERO_STOPS['13'][8], [add_hero('13')]))

    # Walk through laundry into office
    segs.append(add_between('walk_13_14', '13', '14', 2, 2.0))
    segs.append(('hold', HERO_STOPS['14'][8], [add_hero('14')]))

    # Sit down in office chair and turn west to look out W3-OW
    segs.append(add_between('sit_14_15', '14', '15', 2, 2.4))
    segs.append(('hold', HERO_STOPS['15'][8], [add_hero('15')]))

    return kfs, segs


def in_blender(argv):
    import bpy
    from mathutils import Matrix, Vector
    sys.path.insert(0, HERE)
    import blend_look as look

    ap = argparse.ArgumentParser()
    ap.add_argument('--samples', type=int, default=6)
    args = ap.parse_args(argv)

    os.makedirs(KF_DIR, exist_ok=True)
    scene = bpy.context.scene
    d1_leaf = next((o for o in bpy.data.objects if 'D1' in o.name and 'leaf' in o.name.lower()), None)
    d1_open_rot = d1_leaf.rotation_euler.z if d1_leaf else 0.0

    cam_data = bpy.data.cameras.new('TourVid')
    cam = bpy.data.objects.new('TourVid', cam_data)
    scene.collection.objects.link(cam)

    kfs, _segs = build_sequence()
    total = len(kfs)
    for i, (tag, eye, at, lens, shift, ev, kel, open_d1) in enumerate(kfs, 1):
        out_path = os.path.join(KF_DIR, f'{tag}.png')
        if os.path.isfile(out_path):
            print(f'SKIP [{i}/{total}] {tag} (exists)', flush=True)
            continue
        if d1_leaf:
            d1_leaf.rotation_euler.z = d1_open_rot if open_d1 else 0.0
        cam_data.lens = lens
        cam_data.shift_y = shift
        cam_data.clip_start, cam_data.clip_end = 0.1, 3000
        dvec = Vector((at[0] - eye[0], at[1] - eye[1], 0.0))
        cam.matrix_world = Matrix.Translation(Vector(eye) / 12.0) @ dvec.to_track_quat('-Z', 'Y').to_matrix().to_4x4()
        cam['view layer'] = look.PHOTO_LAYER
        cam['exposure'] = ev
        cam['white balance'] = kel
        look.ready(bpy, scene, cam, samples=args.samples, size=(W, H))
        scene.cycles.use_guiding = False
        scene.cycles.adaptive_threshold = 0.08
        scene.cycles.max_bounces, scene.cycles.diffuse_bounces, scene.cycles.glossy_bounces = 6, 4, 2
        scene.render.filepath = out_path
        print(f'RENDER [{i}/{total}] {tag}', flush=True)
        bpy.ops.render.render(write_still=True)

    # Copy updated 720p hero stills into cmu2/out/tour/
    for code, (slug, *_rest) in HERO_STOPS.items():
        src = os.path.join(KF_DIR, f'hero_{code}.png')
        dst = os.path.join(TOUR_DIR, f'{slug}.png')
        if os.path.isfile(src):
            shutil.copy2(src, dst)
    print(f'KEYFRAMES_DONE: {total}', flush=True)


def run_ffmpeg(args):
    subprocess.run(['ffmpeg', '-y', '-hide_banner', '-loglevel', 'error', *args], check=True)


def assemble_video(segs):
    os.makedirs(SEG_DIR, exist_ok=True)
    # Remove stale segments
    for f in os.listdir(SEG_DIR):
        if f.endswith('.mp4') or f == 'concat.txt':
            os.remove(os.path.join(SEG_DIR, f))

    seg_files = []
    for idx, (kind, dur, names) in enumerate(segs):
        out_mp4 = os.path.join(SEG_DIR, f'seg_{idx:02d}.mp4')
        if kind == 'hold':
            src = os.path.join(KF_DIR, f'{names[0]}.png')
            run_ffmpeg([
                '-loop', '1', '-t', f'{dur:.3f}', '-i', src,
                '-vf', f'scale={W}:{H},fps={FPS},format=yuv420p',
                '-c:v', 'libx264', '-preset', 'medium', '-crf', '18',
                '-movflags', '+faststart', out_mp4
            ])
        elif kind == 'fade':
            a = os.path.join(KF_DIR, f'{names[0]}.png')
            b = os.path.join(KF_DIR, f'{names[1]}.png')
            run_ffmpeg([
                '-loop', '1', '-t', f'{dur:.3f}', '-i', a,
                '-loop', '1', '-t', f'{dur:.3f}', '-i', b,
                '-filter_complex',
                f'[0:v]scale={W}:{H},fps={FPS},format=yuv420p[v0];'
                f'[1:v]scale={W}:{H},fps={FPS},format=yuv420p[v1];'
                f'[v0][v1]xfade=transition=fade:duration={dur * 0.75:.3f}:offset={dur * 0.125:.3f},format=yuv420p[v]',
                '-map', '[v]', '-t', f'{dur:.3f}',
                '-c:v', 'libx264', '-preset', 'medium', '-crf', '18', out_mp4
            ])
        else:  # 'interp': optical-flow / smooth blend across keyframes
            n = len(names)
            in_fps = (n - 1) / dur
            # Build temporary numbered sequence for this segment
            tmp_dir = os.path.join(SEG_DIR, f'tmp_{idx:02d}')
            os.makedirs(tmp_dir, exist_ok=True)
            for j, nm in enumerate(names):
                shutil.copy2(os.path.join(KF_DIR, f'{nm}.png'), os.path.join(tmp_dir, f'f_{j:03d}.png'))
            run_ffmpeg([
                '-framerate', f'{in_fps:.4f}', '-i', os.path.join(tmp_dir, 'f_%03d.png'),
                '-vf', f'minterpolate=fps={FPS}:mi_mode=blend,scale={W}:{H},format=yuv420p',
                '-t', f'{dur:.3f}',
                '-c:v', 'libx264', '-preset', 'medium', '-crf', '18', out_mp4
            ])
            shutil.rmtree(tmp_dir, ignore_errors=True)
        seg_files.append(out_mp4)
        print(f'SEG [{idx + 1}/{len(segs)}] {kind} {dur:.1f}s -> {os.path.basename(out_mp4)}', flush=True)

    concat_txt = os.path.join(SEG_DIR, 'concat.txt')
    with open(concat_txt, 'w', encoding='utf-8') as f:
        for p in seg_files:
            f.write(f"file '{p.replace(os.sep, '/')}'\n")

    run_ffmpeg([
        '-f', 'concat', '-safe', '0', '-i', concat_txt,
        '-c:v', 'libx264', '-preset', 'medium', '-crf', '18',
        '-pix_fmt', 'yuv420p', '-r', str(FPS),
        '-movflags', '+faststart', MP4_OUT
    ])
    print(f'VIDEO_DONE: {MP4_OUT}', flush=True)


def main(argv=None):
    sys.path.insert(0, HERE)
    import gen_blend

    ap = argparse.ArgumentParser()
    ap.add_argument('--samples', type=int, default=6)
    ap.add_argument('--assemble-only', action='store_true')
    a = ap.parse_args(argv)

    kfs, segs = build_sequence()
    print(f'Tour plan: {len(kfs)} unique keyframes, {len(segs)} segments, '
          f'~{sum(s[1] for s in segs):.1f}s @ {FPS}fps ({W}x{H})', flush=True)

    if not a.assemble_only:
        exe = gen_blend.find_blender()
        if not exe:
            raise SystemExit('Blender not found')
        r = subprocess.run([
            exe, '--background', BLEND, '--python', os.path.abspath(__file__),
            '--', '--samples', str(a.samples)
        ], check=False)
        if r.returncode != 0:
            raise SystemExit(r.returncode)

    assemble_video(segs)


if __name__ == '__main__':
    if '--' in sys.argv and 'bpy' in sys.modules:
        in_blender(sys.argv[sys.argv.index('--') + 1:])
    else:
        main()
