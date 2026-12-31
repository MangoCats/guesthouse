"""Full native Cycles 720p 15fps walkthrough video (~half speed of blend_tour_video.py).

    python cmu2/blend_tour_full.py                  # render all unique frames + assemble MP4
    python cmu2/blend_tour_full.py --plan           # print frame/time plan only
    python cmu2/blend_tour_full.py --assemble-only  # rebuild MP4 from rendered frames
    python cmu2/blend_tour_full.py --fresh          # drop the frames and the model copy of an earlier run first

Every moving frame along the camera path is rendered natively by Blender Cycles
(no frame blending / optical-flow interpolation).  Exact stationary hold frames
reuse the already-rendered frame of that identical pose, saving hours with zero
visual difference.  Fully resumable: existing PNGs in full_frames/ are skipped.
A run works from its own copy of the model (tour/full_model.blend), taken when it starts, so a rebuild of
out/cmu2_adu.blend in the meantime does not mix two designs; a changed path or model needs --fresh.
The camera goes through the door openings only: test_cmu2.py, test_walkthrough_goes_through_the_doors.
"""
import argparse
import hashlib
import json
import math
import os
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'out')
BLEND = os.path.join(OUT, 'cmu2_adu.blend')
TOUR_DIR = os.path.join(OUT, 'tour')
FRAMES_DIR = os.path.join(TOUR_DIR, 'full_frames')
MODEL = os.path.join(TOUR_DIR, 'full_model.blend')
STAMP = os.path.join(FRAMES_DIR, 'path.txt')
MP4_OUT = os.path.join(TOUR_DIR, 'cmu2_walkthrough_full_720p.mp4')

W, H = 1280, 720
D1_OPEN = 140.0         # degrees: past wall N's corner, so the leaf leaves stop 02 its view of the living room
FPS = 15

# Hero stops: code -> (slug, eye (in., AFF), look_at (in.), lens_mm, shift_y, ev, kelvin, D1 open 0..1)
HERO = {
    '01': ('01_front_door',          (235, 760, 62), (235, 360), 24.0,  0.08, 1.50, 7200, False),
    '02': ('02_entry_living',        (168, 314, 60), (206, 200), 18.0,  0.06, 2.15, 6500, True),
    '03': ('03_sofa_look_west',      (192, 268, 58), (70, 210),  18.0,  0.06, 2.15, 6500, False),
    '04': ('04_sofa_look_north',     (192, 258, 58), (132, 330), 18.0,  0.10, 2.15, 6500, False),
    '05': ('05_sofa_look_east',      (184, 268, 58), (325, 298), 18.0,  0.08, 2.15, 6500, False),
    '06': ('06_sofa_look_se',        (184, 268, 58), (264, 154), 18.0,  0.06, 2.15, 6500, False),
    '07': ('07_bedroom',             (296, 112, 58), (394, 166), 18.0,  0.05, 2.15, 6500, False),
    '08': ('08_bedroom_to_bath',     (322, 138, 58), (260, 48),  18.0,  0.05, 2.15, 6500, False),
    '09': ('09_master_bath_shower',  (262, 38, 58),  (224, 88),  17.0,  0.06, 2.35, 6200, False),
    '10': ('10_master_bath_sink',    (234, 62, 58),  (262, -10), 17.0,  0.04, 2.25, 6400, False),
    '11': ('11_half_bath_glance',    (168, 150, 56), (178, 116), 16.0, -0.06, 3.00, 6200, False),
    '12': ('12_kitchen_sink_view',   (48, 246, 60),  (258, 272), 18.0,  0.08, 2.15, 6500, False),
    '13': ('13_laundry',             (62, 144, 58),  (62, 92),   18.0,  0.04, 2.35, 6300, False),
    '14': ('14_office',              (58, 98, 58),   (42, 42),   18.0,  0.04, 2.15, 6500, False),
    '15': ('15_office_chair_window', (68, 52, 46),   (0, 56),    21.0,  0.02, 1.90, 6600, False),
}


def smoothstep(t):
    return t * t * (3.0 - 2.0 * t)


def lerp(a, b, t):
    return a + (b - a) * t


def lerp_pose(p0, p1, t):
    """Interpolate two hero poses smoothly (shortest angular turn for camera yaw)."""
    e0, a0, l0, sh0, ev0, k0, d0 = p0
    e1, a1, l1, sh1, ev1, k1, d1 = p1
    ang0 = math.atan2(a0[1] - e0[1], a0[0] - e0[0])
    ang1 = math.atan2(a1[1] - e1[1], a1[0] - e1[0])
    diff = (ang1 - ang0 + math.pi) % (2.0 * math.pi) - math.pi
    ang = ang0 + diff * t
    e = (lerp(e0[0], e1[0], t), lerp(e0[1], e1[1], t), lerp(e0[2], e1[2], t))
    a = (e[0] + math.cos(ang) * 120.0, e[1] + math.sin(ang) * 120.0)
    return (e, a, lerp(l0, l1, t), lerp(sh0, sh1, t), lerp(ev0, ev1, t), round(lerp(k0, k1, t)), lerp(float(d0), float(d1), t))


def hero_pose(code):
    return HERO[code][1:]


def build_timeline():
    """Return list of frame entries: (frame_idx, kind, pose_or_ref).

    kind == 'render': pose tuple (eye, at, lens, shift, ev, kel, open_d1)
    kind == 'copy':   frame_idx of an identical already-rendered pose
    """
    frames = []
    hero_frame_idx = {}

    def hold(code, sec):
        n = round(sec * FPS)
        p = hero_pose(code)
        if code not in hero_frame_idx:
            hero_frame_idx[code] = len(frames)
            frames.append(('render', p, f'hero_{code}'))
            n -= 1
        ref = hero_frame_idx[code]
        for _ in range(max(0, n)):
            frames.append(('copy', ref, f'hold_{code}'))

    def move_poses(poses, sec, label, even=False):
        """Walk along a polyline of poses smoothly over `sec` seconds; even: one pace, each leg by its length and turn."""
        n = max(2, round(sec * FPS))
        m = len(poses) - 1
        if even:
            head = [math.atan2(p[1][1] - p[0][1], p[1][0] - p[0][0]) for p in poses]
            legs = [math.dist(p[0], q[0]) + 0.5 * abs(math.degrees((b - a + math.pi) % (2 * math.pi) - math.pi))
                    for p, q, a, b in zip(poses, poses[1:], head, head[1:])]
            ends = [sum(legs[:k]) / sum(legs) for k in range(m + 1)]
        for i in range(1, n):
            u = smoothstep(i / n)
            if even:
                j = max(k for k in range(m) if ends[k] <= u)
                t = (u - ends[j]) / (ends[j + 1] - ends[j])
            else:
                j = min(m - 1, int(u * m))
                t = u * m - j
            frames.append(('render', lerp_pose(poses[j], poses[j + 1], t), f'{label}_{i:03d}'))

    def move(c0, c1, sec, label):
        move_poses([hero_pose(c0), hero_pose(c1)], sec, label)

    # Half-speed (~83 s total @ 15 fps) continuous walkthrough hitting all 15 hero perspectives
    hold('01', 2.4)                                                              # full North elevation
    move_poses([
        hero_pose('01'),
        ((204, 600, 62), (192, 320), 22.5, 0.08, 1.55, 7050, False),
        ((174, 435, 62), (172, 300), 20.5, 0.07, 1.72, 6850, True),
        ((168, 355, 61), (186, 250), 19.0, 0.06, 1.95, 6650, True),
        hero_pose('02'),
    ], 6.8, 'walk_01_02')
    hold('02', 1.4)                                                              # just inside front door
    move_poses([
        hero_pose('02'),
        ((166, 282, 59), (168, 170), 18.0, 0.06, 2.15, 6500, True),              # clear of D1's open leaf,
        ((180, 266, 58), (86, 200), 18.0, 0.06, 2.15, 6500, True),               # which then shuts behind the camera
        hero_pose('03'),
    ], 4.4, 'walk_02_03', even=True)
    hold('03', 2.0)                                                              # sofa: West (kitchen)
    move('03', '04', 4.0, 'pan_03_04')
    hold('04', 2.0)                                                              # sofa: North (D1, W1, high windows)
    move('04', '05', 4.4, 'pan_04_05')
    hold('05', 2.0)                                                              # sofa: East (W2-LV, bamboo)
    move('05', '06', 3.6, 'pan_05_06')
    hold('06', 1.8)                                                              # sofa: SE (toward bedroom door)

    # Walk cleanly through open bedroom doorway to bedroom view
    move_poses([
        hero_pose('06'),
        ((238, 185, 58), (268, 133), 18.0, 0.05, 2.15, 6500, False),
        ((251, 162, 58), (281, 110), 18.0, 0.05, 2.15, 6500, False),             # middle of door D6
        ((266, 135, 58), (330, 110), 18.0, 0.05, 2.15, 6500, False),
        hero_pose('07'),
    ], 4.8, 'walk_06_07', even=True)
    hold('07', 2.2)                                                              # bedroom: king bed & W2-BR
    move('07', '08', 4.0, 'pan_07_08')
    hold('08', 2.0)                                                              # bedroom: barn door to master bath

    # Walk through open barn door into master bath shower view
    move_poses([
        hero_pose('08'),
        ((309, 66, 58), (262, 40), 18.0, 0.05, 2.20, 6450, False),
        ((284, 50, 58), (236, 36), 17.5, 0.05, 2.28, 6320, False),               # middle of the barn door's opening
        hero_pose('09'),
    ], 5.0, 'walk_08_09', even=True)
    hold('09', 2.0)                                                              # master bath: shower
    move('09', '10', 4.0, 'pan_09_10')
    hold('10', 2.0)                                                              # master bath: sink & W3-MB

    # Walk back out through bedroom and living room to glance into open half bath door
    move_poses([
        hero_pose('10'),
        ((260, 38, 58), (310, 62), 17.5, 0.05, 2.25, 6400, False),
        ((284, 50, 58), (332, 80), 17.5, 0.05, 2.20, 6430, False),               # the barn door's opening again
        ((304, 74, 58), (290, 130), 18.0, 0.05, 2.15, 6500, False),
        ((266, 135, 58), (240, 180), 18.0, 0.05, 2.15, 6500, False),
        ((251, 162, 58), (221, 214), 18.0, 0.05, 2.15, 6500, False),             # door D6
        ((236, 186, 58), (180, 190), 18.0, 0.04, 2.20, 6450, False),
        ((190, 184, 58), (166, 134), 17.0, 0.00, 2.50, 6350, False),
        hero_pose('11'),
    ], 9.0, 'walk_10_11', even=True)
    hold('11', 2.0)                                                              # half bath glance

    # Walk to kitchen sink and turn east across living/kitchen
    move_poses([
        hero_pose('11'),
        ((172, 178, 57), (130, 158), 17.0, 0.00, 2.60, 6300, False),             # back out, round the half bath's open door
        ((168, 200, 58), (108, 192), 17.5, 0.05, 2.25, 6400, False),
        ((150, 196, 58), (90, 190), 17.8, 0.05, 2.22, 6430, False),
        ((132, 186, 58), (72, 196), 18.0, 0.05, 2.20, 6450, False),              # between the shelves and the chairs
        ((84, 187, 58), (52, 240), 18.0, 0.06, 2.15, 6500, False),
        ((60, 214, 59), (84, 300), 18.0, 0.07, 2.15, 6500, False),
        hero_pose('12'),
    ], 7.2, 'walk_11_12', even=True)
    hold('12', 3.0)                                                              # kitchen sink vantage point

    # Walk south through laundry doorway toward office
    move_poses([
        hero_pose('12'),
        ((70, 198, 58), (68, 130), 18.0, 0.05, 2.22, 6420, False),
        hero_pose('13'),
    ], 4.0, 'walk_12_13')
    hold('13', 1.8)                                                              # laundry
    move('13', '14', 4.0, 'walk_13_14')
    hold('14', 1.8)                                                              # office entry
    move('14', '15', 4.8, 'sit_14_15')
    hold('15', 3.6)                                                              # seated in office chair looking out W3-OW

    return frames


def in_blender(argv):
    import bpy
    from mathutils import Matrix, Vector
    sys.path.insert(0, HERE)
    import blend_look as look

    ap = argparse.ArgumentParser()
    ap.add_argument('--samples', type=int, default=6)
    args = ap.parse_args(argv)

    os.makedirs(FRAMES_DIR, exist_ok=True)
    scene = bpy.context.scene
    d1 = [bpy.data.objects[n] for n in ('Door D1', 'Door D1 handles')]          # hinged on the E jamb, opens in

    cam_data = bpy.data.cameras.new('TourFull')
    cam = bpy.data.objects.new('TourFull', cam_data)
    scene.collection.objects.link(cam)

    # Apply shared Cycles settings once
    cam['view layer'] = look.PHOTO_LAYER
    cam['exposure'] = 2.15
    cam['white balance'] = 6500
    look.ready(bpy, scene, cam, samples=args.samples, size=(W, H))
    scene.cycles.use_guiding = False
    scene.cycles.adaptive_threshold = 0.08
    scene.cycles.max_bounces, scene.cycles.diffuse_bounces, scene.cycles.glossy_bounces = 6, 4, 2

    timeline = build_timeline()
    unique_total = sum(1 for k, _, _ in timeline if k == 'render')
    done = 0

    for idx, (kind, payload, label) in enumerate(timeline):
        out_path = os.path.join(FRAMES_DIR, f'frame_{idx:04d}.png')
        if kind == 'copy':
            continue
        done += 1
        if os.path.isfile(out_path):
            if done % 25 == 0 or done == 1:
                print(f'SKIP [{done}/{unique_total}] frame_{idx:04d} ({label})', flush=True)
            continue
        eye, at, lens, shift, ev, kel, open_d1 = payload
        for ob in d1:
            ob.rotation_euler.z = math.radians(D1_OPEN * open_d1)
        cam_data.lens = lens
        cam_data.shift_y = shift
        cam_data.clip_start, cam_data.clip_end = 0.1, 3000
        dvec = Vector((at[0] - eye[0], at[1] - eye[1], 0.0))
        cam.matrix_world = Matrix.Translation(Vector(eye) / 12.0) @ dvec.to_track_quat('-Z', 'Y').to_matrix().to_4x4()
        scene.view_settings.exposure = ev
        scene.view_settings.white_balance_temperature = kel
        print(f'RENDER [{done}/{unique_total}] frame_{idx:04d} ({label})', flush=True)
        scene.render.filepath = out_path[:-4] + '.part.png'                     # a broken-off frame is not taken for a whole one
        bpy.ops.render.render(write_still=True)
        os.replace(scene.render.filepath, out_path)

    print(f'FRAMES_DONE: {unique_total} unique Cycles renders', flush=True)


def fill_holds():
    """The frames of a hold are copies of its first; says so if a frame is missing."""
    path = lambda i: os.path.join(FRAMES_DIR, f'frame_{i:04d}.png')
    timeline = build_timeline()
    for idx, (kind, payload, _label) in enumerate(timeline):
        if kind == 'copy' and os.path.isfile(path(payload)):
            shutil.copy2(path(payload), path(idx))
    gone = [i for i in range(len(timeline)) if not os.path.isfile(path(i))]
    if gone:
        raise SystemExit(f'{len(gone)} frames missing, the first: {gone[0]}. Run again to go on.')


def assemble_video():
    subprocess.run([
        'ffmpeg', '-y', '-hide_banner', '-loglevel', 'error',
        '-framerate', str(FPS),
        '-i', os.path.join(FRAMES_DIR, 'frame_%04d.png'),
        '-c:v', 'libx264', '-preset', 'medium', '-crf', '18',
        '-pix_fmt', 'yuv420p', '-r', str(FPS),
        '-movflags', '+faststart', MP4_OUT
    ], check=True)
    print(f'VIDEO_DONE: {MP4_OUT}', flush=True)


def main(argv=None):
    sys.path.insert(0, HERE)
    import gen_blend

    ap = argparse.ArgumentParser()
    ap.add_argument('--samples', type=int, default=6)
    ap.add_argument('--fresh', action='store_true')
    ap.add_argument('--plan', action='store_true')
    ap.add_argument('--assemble-only', action='store_true')
    a = ap.parse_args(argv)

    tl = build_timeline()
    uniq = sum(1 for k, _, _ in tl if k == 'render')
    print(f'Plan: {len(tl)} total frames ({len(tl)/FPS:.1f}s @ {FPS}fps, {W}x{H}); '
          f'{uniq} unique Cycles renders, {len(tl)-uniq} exact hold copies; '
          f'about {uniq * 13.5 / 3600:.1f} h on the CPU at {a.samples} spp', flush=True)
    if a.plan:
        return

    if not a.assemble_only:
        exe = gen_blend.find_blender()
        if not exe:
            raise SystemExit('Blender not found')
        if a.fresh:
            for p in (FRAMES_DIR, MODEL):
                shutil.rmtree(p, ignore_errors=True) if os.path.isdir(p) else os.path.exists(p) and os.remove(p)
        os.makedirs(FRAMES_DIR, exist_ok=True)
        if not os.path.isfile(MODEL):
            shutil.copy2(BLEND, MODEL)
        stamp = hashlib.sha1(json.dumps([tl, a.samples]).encode()).hexdigest()
        if any(f.endswith('.png') for f in os.listdir(FRAMES_DIR)):
            if not os.path.isfile(STAMP) or open(STAMP).read() != stamp:
                raise SystemExit('The frames in full_frames/ are of another path: run with --fresh')
        with open(STAMP, 'w') as f:
            f.write(stamp)
        low = getattr(subprocess, 'BELOW_NORMAL_PRIORITY_CLASS', 0)              # leaves the computer usable
        r = subprocess.run([exe, '--background', MODEL, '--python-exit-code', '1', '--python', os.path.abspath(__file__), '--',
                            '--samples', str(a.samples)], creationflags=low, check=False)
        if r.returncode != 0:
            raise SystemExit('Blender stopped early. Run again to go on.')

    fill_holds()
    assemble_video()


if __name__ == '__main__':
    if '--' in sys.argv and 'bpy' in sys.modules:
        in_blender(sys.argv[sys.argv.index('--') + 1:])
    else:
        main()
