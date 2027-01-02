# Porch study

What if the main roof of CMU-E ran on over the porch? A study, apart from CMU-E's plan set: nothing here changes it, and nothing there changes this.
The sizes were copied from CMU-E on 2027-01-02.

**The change:** the roof goes on N as far as the nook's N wall, on three more vaulted trusses, from wall W to a short beam in line with wall E. One post at
the NE corner. The porch's ceiling is the living room's vault carried on. The nook is under the same trusses. No round window (RW1). Rooms, walls and
the place on the lot are as in CMU-E.

**Nobody has engineered it.** Ask first about the post (weight and uplift), wall N (a little more wind in line with the wall) and the crown of the tallow T6, which has
to be pruned back from the new roof edge.

| for | file (not in git) |
|---|---|
| The drawings: floor plan, north elevation, two sections, pictures; 22 x 17 | `out/porch_study.pdf` |
| Pictures from the front, 1536 x 1024 | `out/porch_study_photo_*.png` |
| Quick overviews, the framing too | `out/porch_study_*.png` |
| 3D model | `out/porch_study.blend` |

```
python cmu-e-porch/gen_blend.py --render --photo     # 3D model and all pictures, first
python cmu-e-porch/study.py                          # then the PDF; it checks the geometry and that no words overlap
```

Change a size in `design.py` and run both. `study.py` draws the sheets, `scene.py` builds the house in 3D, `look.py` has the cameras.
