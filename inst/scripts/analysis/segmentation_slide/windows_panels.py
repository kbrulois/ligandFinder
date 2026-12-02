"""Slide 2 panels: anchored windows. 2D = three windows over the east-coast segmentation
(anchored on the coast, shifted inland, shifted out to sea); 1D = NMU's C-terminal windows as
the model builds them (36 residues, end at position 28) anchored on the C end of neuromedin
U-25 and shifted by -6 / +6. Both shifts are the same fraction of a window (6/36).
  windows_panels.py SEG_DIR"""
import sys, pathlib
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
SEG = pathlib.Path(sys.argv[1]); OUT = SEG / "panels"
INK, MUTED, ANCH, OFF = "#1f2328", "#5b6672", "#111111", "#8a96a3"

# ---------------------------------------------------------------- 2D
GROUP = {"water": [(134, 202, 227), (71, 131, 181)],
         "forest": [(33, 138, 33), (49, 204, 49), (150, 250, 150), (141, 186, 141), (152, 204, 49)],
         "open land": [(240, 185, 103), (218, 235, 157), (245, 222, 179), (186, 141, 141),
                       (250, 239, 115), (255, 213, 0), (153, 147, 86)],
         "urban": [(255, 0, 0)], "bare": [(191, 191, 189)]}
PAL = {"water": (120, 180, 220), "forest": (46, 125, 50), "open land": (233, 216, 166),
       "urban": (214, 40, 40), "bare": (158, 158, 158)}
lut = {c: PAL[g] for g, cs in GROUP.items() for c in cs}
a = np.asarray(Image.open(SEG / "imagery/east_lc.png").convert("RGBA"))
H, W, _ = a.shape
seg = np.zeros((H, W, 3), np.uint8)
flat = a.reshape(-1, 4); out = seg.reshape(-1, 3)
for i, px in enumerate(map(tuple, flat)):
    out[i] = PAL["water"] if px[3] == 0 else lut.get(px[:3], PAL["open land"])
XC, YC = 599, 800                      # the northern Jersey Shore: lat 40.2, lon -74.0, a straight N-S coast
CW, CH = 300, 130                      # window, in pixels of the 1200 x 1270 map
SHIFT = CW // 6                        # 6/36 of a window, as in 1D
WIN = [("shifted west (inland)", XC - SHIFT, OFF), ("anchored on the coast", XC, ANCH), ("shifted east (at sea)", XC + SHIFT, OFF)]
VERDICT = ["anchor on land: no", "anchor on the beach: yes", "anchor in the ocean: no"]

## overview: the squared segmented map used on slide 1 (centre-cropped rows, then 900 px)
top = (H - W) // 2; sc = 900 / W
ov = seg[top:top + W].copy()
fig = plt.figure(figsize=(2.7, 2.7), dpi=300); ax = fig.add_axes([0, 0, 1, 1]); ax.set_axis_off()
ax.imshow(Image.fromarray(ov).resize((900, 900), Image.NEAREST)); ax.set_xlim(0, 900); ax.set_ylim(900, 0)
for k, (lab, xc, col) in enumerate(WIN):
    x0 = (xc - CW / 2) * sc; y0 = (YC - top - CH / 2) * sc + (k - 1) * 7     # staggered so all three show
    ax.add_patch(Rectangle((x0, y0), CW * sc, CH * sc, fill=False, lw=1.6 if col == ANCH else 1.1,
                           ls="-" if col == ANCH else (0, (3, 2)), ec=col))
    ax.plot([xc * sc, xc * sc], [y0, y0 + CH * sc], color=col, lw=1.0, ls=(0, (2, 1.5)))
fig.savefig(OUT / "east_overview_windows.png"); plt.close(fig)

## the three windows, side by side
fig = plt.figure(figsize=(9.1, 1.6), dpi=300); fig.patch.set_facecolor("white")
for k, (lab, xc, col) in enumerate(WIN):
    ax = fig.add_axes([0.005 + k * 0.335, 0.2, 0.32, 0.64]); ax.set_xticks([]); ax.set_yticks([])
    crop = seg[YC - CH // 2:YC + CH // 2, xc - CW // 2:xc + CW // 2]
    ax.imshow(crop, interpolation="nearest", aspect="equal")
    for sp in ax.spines.values(): sp.set_color(col); sp.set_linewidth(2.0 if col == ANCH else 1.2)
    if col != ANCH:
        for sp in ax.spines.values(): sp.set_linestyle((0, (3, 2)))
    ax.axvline(CW / 2 - 0.5, color=INK, lw=1.3, ls=(0, (3, 2)))
    ax.plot([CW / 2 - 0.5], [-1], marker="v", ms=7, color=INK, clip_on=False)
    fig.text(0.005 + k * 0.335 + 0.16, 0.94, lab, ha="center", va="center", fontsize=10.5, color=INK, fontweight="bold")
    fig.text(0.005 + k * 0.335 + 0.16, 0.08, VERDICT[k], ha="center", va="center", fontsize=10.5,
             color="#197EC0" if col == ANCH else MUTED, fontweight="bold" if col == ANCH else "normal")
fig.savefig(OUT / "east_windows.png", facecolor="white"); plt.close(fig)

# ---------------------------------------------------------------- 1D
f = pd.read_csv(SEG / "feats_P48645.csv").set_index("index")
SEQ = {i: aa for i, aa in f["AA"].items()}
N_PROT, C_PROT, PEP, POCKET = 35, 174, (142, 166), set(range(162, 167))
SEQ_LEN, ANCHOR_POS = 36, 28                                  # LF_PEPEND: C windows put the end at 28
COL = {"NT-context": "#D2AF81", "CT-context": "#FED439", "non-inserting": "#D5E4A2",
       "inserting": "#197EC0", "padding": "#d9d9d9"}
def cls(r):   # lf_pepend_labels
    if r < N_PROT or r > C_PROT: return "padding"
    if r < PEP[0]: return "NT-context"
    if r > PEP[1]: return "CT-context"
    return "inserting" if r in POCKET else "non-inserting"
ANCHORS = [(160, "−6", OFF, "anchor 160 is inside the peptide: not an end, target 0"),
           (166, "anchored", ANCH, "anchor 166 is the C end of neuromedin U-25: target 1"),
           (172, "+6", OFF, "anchor 172 is in the CT-context: not an end, target 0")]

## the three windows stacked, aligned by window position
fig = plt.figure(figsize=(9.1, 2.35), dpi=300); fig.patch.set_facecolor("white")
ax = fig.add_axes([0.125, 0.02, 0.555, 0.86]); ax.set_xlim(0.5, SEQ_LEN + 0.5); ax.set_ylim(0, 3.3); ax.set_axis_off()
ax.text(ANCHOR_POS, 3.24, "anchor (position 28)", ha="center", va="center", fontsize=9, color=INK, fontweight="bold")
for k, (anc, lab, col, verdict) in enumerate(ANCHORS):
    y0 = 2.15 - k * 1.05; start = anc - ANCHOR_POS + 1
    runs, cur = [], None
    for pos in range(1, SEQ_LEN + 1):
        r = start + pos - 1; c = cls(r)
        ax.add_patch(Rectangle((pos - 0.5, y0), 1, 0.42, color=COL[c], lw=0))
        ax.plot([pos + 0.5] * 2, [y0, y0 + 0.42], color="white", lw=0.5, alpha=0.7)
        aa = SEQ.get(r, "–") if c != "padding" else "–"
        ax.text(pos, y0 + 0.62, aa, ha="center", va="center", fontsize=9.5, family="monospace",
                color=("#197EC0" if c == "inserting" else INK) if c not in ("padding",) else MUTED,
                fontweight="bold" if c in ("inserting", "non-inserting") else "normal")
        if cur and cur[0] == c: cur[2] = pos
        else: cur = [c, pos, pos]; runs.append(cur)
    for c, p0, p1 in runs:
        n = p1 - p0 + 1; t = {"NT-context": "NT-context", "non-inserting": "non-inserting", "inserting": "inserting",
                              "CT-context": "CT", "padding": "padding"}[c]
        if n * 0.155 >= len(t) * 0.11 + 0.1:
            ax.text((p0 + p1) / 2, y0 + 0.21, t, ha="center", va="center", fontsize=8.5, fontweight="bold",
                    color="white" if c == "inserting" else INK)
    ## the anchor residue, outlined; the residue numbers at both window edges
    ax.add_patch(Rectangle((ANCHOR_POS - 0.5, y0 - 0.04), 1, 0.92, fill=False, ec=col, lw=1.8 if col == ANCH else 1.3,
                           ls="-" if col == ANCH else (0, (2, 1.5)), zorder=5))
    ax.text(0.2, y0 + 0.21, f"{start}", ha="right", va="center", fontsize=7.5, color=MUTED)
    ax.text(SEQ_LEN + 0.8, y0 + 0.21, f"{start + SEQ_LEN - 1}", ha="left", va="center", fontsize=7.5, color=MUTED)
    fig.text(0.005, (y0 + 0.4) / 3.3 * 0.86 + 0.02, lab, ha="left", va="center", fontsize=10.5, color=INK, fontweight="bold")
    fig.text(0.715, (y0 + 0.4) / 3.3 * 0.86 + 0.02, verdict, ha="left", va="center", fontsize=9.5,
             color="#197EC0" if col == ANCH else MUTED, fontweight="bold" if col == ANCH else "normal", wrap=True)
fig.savefig(OUT / "nmu_windows.png", facecolor="white"); plt.close(fig)

## overview: NMU 120-180 with the three windows as brackets (the 1D 'map')
LO, HI = 120, 180
fig = plt.figure(figsize=(2.7, 1.35), dpi=300); fig.patch.set_facecolor("white")
ax = fig.add_axes([0.02, 0.18, 0.96, 0.8]); ax.set_xlim(LO - 0.5, HI + 0.5); ax.set_ylim(-0.75, 2.6); ax.set_axis_off()
for r in range(LO, HI + 1):
    c = cls(r); ax.add_patch(Rectangle((r - 0.5, 0), 1, 0.55, color=COL[c], lw=0))
for k, (anc, lab, col, _) in enumerate(ANCHORS):
    start = anc - ANCHOR_POS + 1; y = 0.85 + (2 - k) * 0.55        # -6 on top, as in the windows beside it
    ax.plot([start - 0.5, start + SEQ_LEN - 0.5], [y, y], color=col, lw=1.8 if col == ANCH else 1.2,
            ls="-" if col == ANCH else (0, (3, 2)), solid_capstyle="butt")
    for xe in (start - 0.5, start + SEQ_LEN - 0.5): ax.plot([xe, xe], [y - 0.12, y], color=col, lw=1.2)
    ax.plot([anc], [y], marker="v", ms=4.5, color=col)
for r in (120, 142, 166, 174):
    ax.text(r, -0.35, str(r), ha="center", va="center", fontsize=6.5, color=MUTED)
fig.savefig(OUT / "nmu_overview_windows.png", facecolor="white"); plt.close(fig)
print("wrote slide-2 panels to", OUT)
