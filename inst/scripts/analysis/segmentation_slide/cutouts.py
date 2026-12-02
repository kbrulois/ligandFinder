"""Cut-outs for the slide: a head-and-shoulders portrait separated from a plain studio
background. The background colour comes from the top band and the upper 40% of each side
(clothes reach the lower sides), background is what is near that colour AND connected to
those edges, and the largest remaining component is the person.
  cutouts.py PEOPLE_DIR"""
import sys, pathlib
import numpy as np
from PIL import Image, ImageFilter
from scipy import ndimage as ndi
D = pathlib.Path(sys.argv[1])

def cutout(src, out, thr=55, keep=0.62, feather=2.5, pale_bg=False):
    im = Image.open(D / src).convert("RGB"); a = np.asarray(im).astype(float); h, w, _ = a.shape
    up = int(h * 0.4)
    border = np.concatenate([a[:10].reshape(-1, 3), a[:up, :10].reshape(-1, 3), a[:up, -10:].reshape(-1, 3)])
    dist = np.sqrt(((a - border.mean(0)) ** 2).sum(-1))
    cand = dist < thr
    if pale_bg:   # also pale, unsaturated wall reaching ANY edge (only for dark clothes)
        mx, mn = a.max(-1), a.min(-1)
        cand |= (mx > 185) & ((mx - mn) / (mx + 1) < 0.18)
    lab, _ = ndi.label(cand)
    edges = [lab[0], lab[:up, 0], lab[:up, -1]] + ([lab[:, 0], lab[:, -1], lab[-1]] if pale_bg else [])
    edge = set(np.unique(np.concatenate(edges))) - {0}
    fg = ~np.isin(lab, list(edge))
    fg = ndi.binary_opening(fg, iterations=2); fg = ndi.binary_fill_holes(fg)
    lab2, n2 = ndi.label(fg); sizes = ndi.sum(fg, lab2, range(1, n2 + 1))
    fg = lab2 == (1 + int(np.argmax(sizes)))                        # the person; wall text etc. drop out
    alpha = Image.fromarray((fg * 255).astype(np.uint8)).filter(ImageFilter.GaussianBlur(feather))
    o = im.convert("RGBA"); o.putalpha(alpha); o = o.crop(o.getbbox())
    o = o.crop((0, 0, o.width, int(o.height * keep)))              # head and shoulders
    o.save(D / out); print(out, o.size, f"person {fg.mean():.0%} of the frame")
    return o

# Snoop Dogg: Glenn Francis, www.PacificProDigital.com, CC BY-SA 4.0
s = cutout("Snoop_Dogg_2019_by_Glenn_Francis.jpg", "snoop_cutout.png", thr=55, keep=0.62)
# Jay-Z: Joella Marano, CC BY-SA 3.0 (Commons has no freely licensed photograph of Biggie)
if (D / "jayz_original.jpg").exists():   # the earlier east-coast stand-in, kept as a fallback
    j = cutout("jayz_original.jpg", "jayz_cutout.png", thr=60, keep=0.80, pale_bg=True)

def cutout_saturation(src, out, upscale=3, feather=1.0, band=None, head=None, keep=1.0):
    """For a greyish background behind a saturated subject: Biggie's wall and carved wood are
    low-saturation (0.19-0.26), his skin (0.4-0.56) and burgundy shirt (0.78) are not. The
    darkest carving reaches 0.4 but is brown (hue 10-40) where the shirt is red (hue ~5)."""
    im = Image.open(D / src).convert("RGB"); a = np.asarray(im).astype(float) / 255
    mx, mn = a.max(-1), a.min(-1); v = mx; s = (mx - mn) / (mx + 1e-6)
    r, g, b = a[..., 0], a[..., 1], a[..., 2]
    hue = (np.degrees(np.arctan2(np.sqrt(3) * (g - b), 2 * r - g - b)) + 360) % 360
    bgc = (s < 0.33) | ((s < 0.5) & (v < 0.25) & (hue > 10) & (hue < 40))
    if band:   # carving beside the head is as saturated as skin: there, wider than the head
               # (measured against the wall above it) and not the red shirt is background
        y0, y1 = band; x0, x1 = head
        red = ((hue < 15) | (hue > 340)) & (s > 0.55)
        cols = np.arange(a.shape[1]); side = (cols < x0) | (cols > x1)
        bgc[y0:y1] |= side[None, :] & ~red[y0:y1]
    lab, _ = ndi.label(bgc)
    edge = set(np.unique(np.concatenate([lab[0], lab[:, 0], lab[:, -1]]))) - {0}
    fg = ~np.isin(lab, list(edge))
    fg = ndi.binary_opening(fg, iterations=1); fg = ndi.binary_closing(fg, iterations=2); fg = ndi.binary_fill_holes(fg)
    lab2, n2 = ndi.label(fg); sizes = ndi.sum(fg, lab2, range(1, n2 + 1)); fg = lab2 == (1 + int(np.argmax(sizes)))
    W, H = im.size; big = im.resize((W * upscale, H * upscale), Image.LANCZOS)
    alpha = Image.fromarray((fg * 255).astype(np.uint8)).resize(big.size, Image.LANCZOS).filter(ImageFilter.GaussianBlur(feather * upscale))
    o = big.convert("RGBA"); o.putalpha(alpha); o = o.crop(o.getbbox())
    o = o.crop((0, 0, o.width, int(o.height * keep))); o.save(D / out)
    print(out, o.size, f"person {fg.mean():.0%} of the frame"); return o

# The Notorious B.I.G.: English Wikipedia infobox photo (Biggie_Smalls_1997.jpg), fair use;
# presumed Lori Shepler / Los Angeles Times, 1997
bg_ = cutout_saturation("biggie_wiki.jpg", "biggie_wiki_cutout.png", band=(78, 178), head=(84, 194), keep=0.62)

## the "rap artist" segment for the segmented maps: each cut-out's own mask, filled with the
## colour of the inserting (pocket) class in the 1D figure (#197EC0)
for name, c in (("snoop", s), ("biggie", bg_)):
    sil = Image.new("RGBA", c.size, (0x19, 0x7E, 0xC0, 0)); sil.putalpha(c.getchannel("A"))
    sil.save(D / f"{name}_segment.png")

prev = Image.new("RGB", (900, 440), (8, 12, 30))
for k, c in enumerate((s, bg_)):
    c = c.copy(); c.thumbnail((420, 420)); prev.paste(c, (10 + 450 * k, 10), c)
prev.save(D / "cutout_preview.png")
