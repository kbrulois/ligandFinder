"""High-zoom insets for slide 1: Snoop Dogg on Long Beach (LA), Biggie on Coney Island (NYC).
Satellite inset = USGS aerial imagery (public domain) + the rapper's photo; segmented inset =
NLCD 2019 land cover (30 m, public domain) in the slide's five classes + the rapper's outline in
the pocket colour. The rapper stands on land as near the open ocean as his outline allows,
touching neither water nor the beach (NLCD 'barren' = the sand).   zoom_insets.py SEG_DIR"""
import sys, json, pathlib
import numpy as np
from PIL import Image
from scipy import ndimage as ndi
SEG = pathlib.Path(sys.argv[1]); Z = SEG / "zoom"; PEOPLE = SEG / "people"
PAL = {"water": (120, 180, 220), "forest": (46, 125, 50), "open land": (233, 216, 166), "urban": (214, 40, 40), "bare": (158, 158, 158)}
NLCD = {(71, 107, 160): "water", (112, 163, 186): "water", (184, 217, 235): "water",
        (170, 0, 0): "urban", (237, 0, 0): "urban", (216, 147, 130): "urban", (221, 201, 201): "urban",
        (178, 173, 163): "bare", (104, 171, 95): "forest", (28, 95, 44): "forest", (181, 197, 143): "forest",
        (226, 226, 193): "open land", (204, 186, 124): "open land", (219, 216, 61): "open land", (170, 112, 40): "open land"}
JOBS = [("longbeach", "snoop", "snoop_cutout_faded.png"), ("coneyisland", "biggie", "biggie_wiki_cutout_faded.png")]
W_FRAC = 0.58                                                    # rapper width / inset width
GAP = 0.07                                                       # keep the beach visible: outline at least this far from the ocean
## the photos fade out at the shoulders, so they read as standing on the city rather than cut off
for photo in ("snoop_cutout.png", "biggie_wiki_cutout.png"):
    im = Image.open(PEOPLE / photo).convert("RGBA"); a_ = np.asarray(im.getchannel("A")).astype(float)
    hh = a_.shape[0]; r = np.ones(hh); n = int(hh * 0.22); r[hh - n:] = np.linspace(1, 0, n) ** 1.3
    im.putalpha(Image.fromarray((a_ * r[:, None]).astype(np.uint8))); im.save(PEOPLE / photo.replace(".png", "_faded.png"))
meta = {}
for place, stem, photo in JOBS:
    lc = np.asarray(Image.open(Z / f"{place}_nlcd.png").convert("RGB")); N = lc.shape[0]
    cls = np.empty(lc.shape[:2], object); miss = 0
    for c, g in NLCD.items(): cls[np.all(lc == c, axis=-1)] = g
    unk = np.equal(cls, None); miss = int(unk.sum()); cls[unk] = "urban"
    seg = np.zeros_like(lc)
    for g, col in PAL.items(): seg[cls == g] = col
    water = cls == "water"; beach = cls == "bare"
    lab, _ = ndi.label(water); ocean = np.isin(lab, list(set(np.unique(lab[-1])) - {0}))   # water touching the bottom edge
    dist = ndi.distance_transform_edt(~ocean)
    sil = Image.open(PEOPLE / f"{stem}_segment.png").getchannel("A")
    w = int(N * W_FRAC); h = int(w * sil.height / sil.width)
    al = np.asarray(sil.resize((w, h), Image.LANCZOS)).astype(float) / 255; tot = al.sum()
    best = None
    for y in range(0, N - h + 1, 6):
        for x in range(0, N - w + 1, 6):
            if (al * water[y:y + h, x:x + w]).sum() / tot >= 0.01: continue
            if (al * beach[y:y + h, x:x + w]).sum() / tot >= 0.03: continue
            if dist[y:y + h, x:x + w][al > 0.5].min() < GAP * N: continue
            key = (al * dist[y:y + h, x:x + w]).sum() / tot + 0.15 * abs(x + w / 2 - N / 2)   # nearest the ocean, and centred
            if best is None or key < best[0]: best = (key, x, y)
    _, x, y = best
    sat = Image.open(Z / f"{place}_usgs.jpg").convert("RGBA")
    ph = Image.open(PEOPLE / photo).convert("RGBA").resize((w, h), Image.LANCZOS); sat.alpha_composite(ph, (x, y))
    sat.convert("RGB").save(Z / f"{place}_sat_inset.png")
    s = Image.fromarray(seg).convert("RGBA")
    blue = Image.new("RGBA", (w, h), (0x19, 0x7E, 0xC0, 0)); blue.putalpha(Image.fromarray((al * 255).astype(np.uint8)))
    s.alpha_composite(blue, (x, y)); s.convert("RGB").save(Z / f"{place}_seg_inset.png")
    meta[place] = dict(x=x / N, y=y / N, w=w / N, h=h / N, unmapped_px=miss)
    print(f"{place}: {stem} at ({x / N:.2f}, {y / N:.2f}) of the inset, size {w / N:.2f} x {h / N:.2f}; "
          f"unmapped NLCD pixels {miss}")
json.dump(meta, open(Z / "insets.json", "w"), indent=1)
