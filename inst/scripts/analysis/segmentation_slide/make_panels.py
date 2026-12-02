"""Panels for the segmentation slide: two coasts (true colour + land-cover segmentation)
and bradykinin in KNG1 (relASA, AlphaMissense mean, two segmentations)."""
import sys, pathlib, collections
import numpy as np, pandas as pd
from PIL import Image
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib import font_manager as fm
for f in ("Arial.ttf", "Arial Bold.ttf"):
    try: fm.fontManager.addfont(f"/System/Library/Fonts/Supplemental/{f}")
    except Exception: pass
plt.rcParams["font.family"] = ["Arial", "DejaVu Sans"]

SEG = pathlib.Path(sys.argv[1]); IM = SEG / "imagery"; OUT = SEG / "panels"

# ---------------------------------------------------------------- 2D: the coasts
## MODIS MCD12Q1 (IGBP) colours as GIBS serves them, grouped into classes that can be
## named with certainty from the colour alone (the GIBS legend file was not available)
GROUP = {"water": [(134, 202, 227), (71, 131, 181)],
         "forest": [(33, 138, 33), (49, 204, 49), (150, 250, 150), (141, 186, 141), (152, 204, 49)],
         "open land": [(240, 185, 103), (218, 235, 157), (245, 222, 179), (186, 141, 141),
                       (250, 239, 115), (255, 213, 0), (153, 147, 86)],
         "urban": [(255, 0, 0)], "bare": [(191, 191, 189)]}
PAL = {"water": (120, 180, 220), "forest": (46, 125, 50), "open land": (233, 216, 166),
       "urban": (214, 40, 40), "bare": (158, 158, 158)}
lut = {c: g for g, cs in GROUP.items() for c in cs}

def square(im, px=900):
    s = min(im.size); l, t = (im.width - s) // 2, (im.height - s) // 2
    return im.crop((l, t, l + s, t + s)).resize((px, px), Image.LANCZOS)

for coast in ("west", "east"):
    square(Image.open(IM / f"{coast}_sat.jpg").convert("RGB")).save(OUT / f"{coast}_sat.png")
    a = np.array(Image.open(IM / f"{coast}_lc.png").convert("RGBA"))
    rgb = [tuple(x) for x in a[..., :3].reshape(-1, 3)]; alpha = a[..., 3].reshape(-1)
    out = np.zeros((len(rgb), 3), np.uint8); miss = collections.Counter()
    for i, (c, al) in enumerate(zip(rgb, alpha)):
        g = "water" if al == 0 else lut.get(c)
        if g is None: miss[c] += 1; g = "open land"
        out[i] = PAL[g]
    if miss: print(coast, "unmapped colours -> open land:", dict(miss.most_common(5)))
    seg = Image.fromarray(out.reshape(a.shape[0], a.shape[1], 3))
    square(seg.resize(seg.size, Image.NEAREST)).save(OUT / f"{coast}_seg.png")
    frac = collections.Counter(tuple(x) for x in out); tot = len(out)
    print(coast, {g: f"{frac[PAL[g]]/tot:.0%}" for g in PAL})

# ---------------------------------------------------------------- 1D: bradykinin
f = pd.read_csv(SEG / "kng1_feats.csv"); f["index"] = np.arange(1, len(f) + 1)
SEQ = {r.index: aa for r, aa in zip(f.itertuples(), open(SEG / "kng1_seq.txt").read().strip())}
LO, HI = 368, 402
PEP = (381, 389); POCKET = set(range(383, 390))          # docked with BDKRB2, iptm 0.96
w = f[(f["index"] >= LO) & (f["index"] <= HI)].set_index("index")
## project palette + labels (nn_class_cols / nn_class_labels, R/plot_proteins_win_new.R)
COL = {"NT-context": "#D2AF81", "CT-context": "#FED439", "peptide": "#D5E4A2",
       "peptide (non-inserting)": "#D5E4A2", "peptide (inserting)": "#197EC0"}
INK, MUTED, BAR = "#1f2328", "#5b6672", "#4a5560"
x = np.arange(LO, HI + 1)
fig = plt.figure(figsize=(12.1, 2.75), dpi=300); fig.patch.set_facecolor("white")
ax = fig.add_axes([0.105, 0.04, 0.885, 0.93]); ax.set_xlim(LO - 0.5, HI + 1.3); ax.set_ylim(0, 6.7)
ax.set_axis_off()
ROWS = {"seq": 5.6, "rel": 4.02, "afm": 2.68, "seg1": 1.55, "seg2": 0.5}
LAB = {"seq": "KNG1 residue", "rel": "relASA", "afm": "AlphaMissense\n(mean)",
       "seg1": "segmentation\n(no pocket)", "seg2": "segmentation\n(with pocket)"}
for k, yy in ROWS.items():
    ax.text(LO - 1.1, yy + (0.45 if k in ("rel", "afm") else 0.41 if k.startswith("seg") else 0.0), LAB[k], ha="right", va="center",
            fontsize=10.5, color=INK, fontweight="bold" if k.startswith("seg") else "normal")
# the peptide, shaded through every row
ax.add_patch(Rectangle((PEP[0] - 0.5, 0.22), PEP[1] - PEP[0] + 1, 6.2, color="#eef3e0", zorder=0, lw=0))
# sequence + numbering
for r in x:
    inpep = PEP[0] <= r <= PEP[1]
    ax.text(r, ROWS["seq"] + 0.12, SEQ[r], ha="center", va="center", fontsize=13,
            fontweight="bold" if inpep else "normal", color=INK if inpep else MUTED, family="monospace")
    if r % 5 == 0 or r in PEP:
        ax.text(r, ROWS["seq"] - 0.38, str(r), ha="center", va="center", fontsize=7.5, color=MUTED)
# bar tracks, 0..1 mapped to 0..1.0 height
for k, col in (("rel", "relASA"), ("afm", "mean_afm")):
    y0 = ROWS[k]
    ax.plot([LO - 0.5, HI + 0.5], [y0, y0], color="#c9d1d9", lw=0.6, zorder=1)
    ax.plot([LO - 0.5, HI + 0.5], [y0 + 1, y0 + 1], color="#eceff2", lw=0.6, zorder=1)
    ax.text(HI + 0.7, y0 + 1, "1", fontsize=7, color=MUTED, va="center"); ax.text(HI + 0.75, y0, "0", fontsize=7, color=MUTED, va="center")
    for r in x:
        ax.add_patch(Rectangle((r - 0.36, y0), 0.72, float(w.loc[r, col]), color=BAR, lw=0, zorder=2))
# segmentation strips
def strip(y0, lab_of):
    runs, cur = [], None
    for r in x:
        l = lab_of(r)
        if cur and cur[0] == l: cur[2] = r
        else: cur = [l, r, r]; runs.append(cur)
    for l, a, b in runs:
        ax.add_patch(Rectangle((a - 0.5, y0), b - a + 1, 0.82, color=COL[l], lw=0, zorder=2))
        for r in range(a, b + 1):   # thin residue ticks so the strip reads as per-residue labels
            ax.plot([r + 0.5, r + 0.5], [y0, y0 + 0.82], color="white", lw=0.5, alpha=0.6, zorder=3)
        text = l.replace("peptide (inserting)", "inserting (pocket)")
        if b - a + 1 >= 5:
            ax.text((a + b) / 2, y0 + 0.41, text, ha="center", va="center", fontsize=10.5, zorder=4,
                    color="white" if "inserting)" in l and "non" not in l else INK, fontweight="bold")
    return runs
def lab_nopocket(r):
    return "NT-context" if r < PEP[0] else "CT-context" if r > PEP[1] else "peptide"
def lab_pocket(r):
    if r < PEP[0]: return "NT-context"
    if r > PEP[1]: return "CT-context"
    return "peptide (inserting)" if r in POCKET else "peptide (non-inserting)"
strip(ROWS["seg1"], lab_nopocket); strip(ROWS["seg2"], lab_pocket)
ax.annotate("non-inserting", xy=(381.5, ROWS["seg2"] - 0.02), xytext=(377.2, ROWS["seg2"] - 0.42),
            fontsize=8.5, color=INK, ha="center", va="center",
            arrowprops=dict(arrowstyle="-", color=INK, lw=0.7))
# the two ends
for xe, lab in ((PEP[0] - 0.5, "N end  (≈ west coast)"), (PEP[1] + 0.5, "C end  (≈ east coast)")):
    ax.plot([xe, xe], [0.25, 6.45], color=INK, lw=1.1, ls=(0, (3, 2)), zorder=5)
ax.text(PEP[0] - 0.8, 6.5, "N end  (≈ west coast)", ha="right", va="center", fontsize=10, color=INK, fontweight="bold")
ax.text(PEP[1] + 0.8, 6.5, "C end  (≈ east coast)", ha="left", va="center", fontsize=10, color=INK, fontweight="bold")
ax.text((PEP[0] + PEP[1]) / 2, 6.5, "bradykinin", ha="center", va="center", fontsize=10, color="#3d5a1a", fontweight="bold")
fig.savefig(OUT / "bradykinin_tracks.png", facecolor="white")
print("wrote panels to", OUT)
