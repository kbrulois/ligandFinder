"""Where each rapper goes: on land, as close to the open ocean as the silhouette allows.
Searches positions of the silhouette (fixed width) over the segmented map; keeps those with
< 1% of the silhouette over any water; picks the one whose silhouette is, on average, nearest
the open ocean (water connected to the map's ocean edge: lakes and bays do not count). Writes placement.json (offsets in inches from the
map's top-left, map side = M inches).   place_on_land.py SEG_DIR M_INCHES"""
import sys, json, pathlib
import numpy as np
from scipy import ndimage as ndi
from PIL import Image
SEG = pathlib.Path(sys.argv[1]); M = float(sys.argv[2]); P = SEG / "panels"; PEOPLE = SEG / "people"
WATER = (120, 180, 220)
JOBS = [("west", "snoop_segment.png", 0.9, "left"), ("east", "biggie_segment.png", 0.9, "right")]
out = {}
for coast, sil, w_in, pref in JOBS:
    seg = np.asarray(Image.open(P / f"{coast}_seg.png").convert("RGB")); N = seg.shape[0]; px = N / M
    water = np.all(seg == WATER, axis=-1)
    lab, _ = ndi.label(water); edge = lab[:, 0] if pref == "left" else lab[:, -1]
    ocean = np.isin(lab, list(set(np.unique(edge)) - {0}))
    dist = ndi.distance_transform_edt(~ocean)                       # px to the open ocean
    water = water.astype(float)
    a = Image.open(PEOPLE / sil).getchannel("A"); w = int(round(w_in * px)); h = int(round(w * a.height / a.width))
    al = np.asarray(a.resize((w, h), Image.LANCZOS)).astype(float) / 255; tot = al.sum()
    best = None; step = 6
    for y in range(int(0.08 * N), N - h - int(0.04 * N) + 1, step):
        for x in range(0, N - w + 1, step):
            frac = (al * water[y:y + h, x:x + w]).sum() / tot
            if frac >= 0.01: continue
            key = (al * dist[y:y + h, x:x + w]).sum() / tot
            if best is None or key < best[0]: best = (key, x, y, frac)
    _, x, y, frac = best
    out[coast] = dict(dx=x / px, dy=y / px, w=w_in, h=h / px, water_frac=round(frac, 4))
    print(f"{coast}: {sil} at ({x / px:.2f}, {y / px:.2f}) in, {w_in} x {h / px:.2f} in, over water {frac:.2%}, "
          f"mean distance to the ocean {best[0] / px * 2.54:.2f} cm on the slide")
json.dump(out, open(SEG / "placement.json", "w"), indent=1)
