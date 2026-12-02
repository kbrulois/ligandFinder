"""Slide 3 panels: preprocessing = input standardisation.
Images: one scene, resampled to one resolution, cut into equal tiles, each pixel 3 channels.
Sequences: NMU's C-terminal windows (one per anchor, 36 positions, end at 28; past the mature
precursor = padding), each residue 26 channels in 0-1 (the curated model's own inputs; verified
verbatim against its stored arrays by nmu_windows_matrix.py).   preprocess_panels.py SEG_DIR"""
import sys, json, pathlib
import numpy as np
from PIL import Image
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch
from matplotlib.colors import LinearSegmentedColormap
from matplotlib import font_manager as fm
for f in ("Arial.ttf", "Arial Bold.ttf"):
    try: fm.fontManager.addfont(f"/System/Library/Fonts/Supplemental/{f}")
    except Exception: pass
plt.rcParams["font.family"] = ["Arial", "DejaVu Sans"]
SEG = pathlib.Path(sys.argv[1]); OUT = SEG / "panels"
INK, MUTED, HL = "#1f2328", "#5b6672", "#197EC0"
FW, FH = 12.1, 2.45
def arrow(fig, x0, x1, y=0.55):
    fig.patches.append(FancyArrowPatch((x0, y), (x1, y), transform=fig.transFigure, arrowstyle="-|>",
                                       mutation_scale=14, lw=1.4, color=INK))
def cap(fig, x, y, s, **kw):
    fig.text(x, y, s, ha="center", va="center", fontsize=10, color=kw.pop("color", MUTED), **kw)
ax_at = lambda fig, x, y, w, h: fig.add_axes([x / FW, y / FH, w / FW, h / FH])

# ------------------------------------------------------------------ images
sat = np.asarray(Image.open(OUT / "east_sat.png").convert("RGB")); T = 150; NT = sat.shape[0] // T
PICK = [(1, 1), (3, 3), (2, 4), (4, 5)]                     # forest, New York, Long Island Sound, Atlantic
fig = plt.figure(figsize=(FW, FH), dpi=300); fig.patch.set_facecolor("white")
ax = ax_at(fig, 0.0, 0.42, 1.95, 1.95); ax.imshow(sat); ax.set_axis_off()
for k in range(1, NT): ax.axhline(k * T - 0.5, color="white", lw=0.6, alpha=0.8); ax.axvline(k * T - 0.5, color="white", lw=0.6, alpha=0.8)
for r, c in PICK: ax.add_patch(Rectangle((c * T - 0.5, r * T - 0.5), T, T, fill=False, ec="#ffd166", lw=1.6))
cap(fig, 0.975 / FW, 0.2 / FH, "one scene, resampled to one\nresolution (metres per pixel)")
arrow(fig, 2.1 / FW, 2.55 / FW, y=1.4 / FH)
x = 2.7
for i, (r, c) in enumerate(PICK):
    if i == 2:
        fig.text((x + 0.12) / FW, 1.4 / FH, "…", ha="center", va="center", fontsize=16, color=INK); x += 0.3
    ax = ax_at(fig, x, 0.92, 0.95, 0.95); ax.imshow(sat[r * T:(r + 1) * T, c * T:(c + 1) * T]); ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values(): sp.set_color("#ffd166"); sp.set_linewidth(1.6)
    x += 1.08
cap(fig, (2.7 + x - 0.13) / 2 / FW, 0.45 / FH, f"cut into equal tiles (here {T} × {T} px)")
arrow(fig, (x + 0.05) / FW, (x + 0.5) / FW, y=1.4 / FH)
tile = sat[3 * T:4 * T, 3 * T:4 * T].astype(float) / 255; x0 = x + 0.75
## each plane black -> its colour, stretched to that channel's own range (the tile is dark)
for k, (nm, hexc) in enumerate((("R", "#ff3b30"), ("G", "#34c759"), ("B", "#3d8bfd"))):
    ax = ax_at(fig, x0 + k * 0.42, 0.62 + (2 - k) * 0.3, 1.2, 1.2)
    cm = LinearSegmentedColormap.from_list(nm, ["#000000", hexc])
    ax.imshow(tile[..., k], cmap=cm, vmin=0, vmax=float(np.percentile(tile[..., k], 99.5))); ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values(): sp.set_color("white"); sp.set_linewidth(1.2)
    fig.text((x0 + k * 0.42 + 1.27) / FW, (0.62 + (2 - k) * 0.3 + 1.1) / FH, nm, fontsize=11, fontweight="bold",
             color={"R": "#c0392b", "G": "#2e7d32", "B": "#1f5fa8"}[nm], va="center")
fig.text((x0 + 2.2) / FW, 1.05 / FH, "× 3\nchannels", fontsize=13, fontweight="bold", color=INK, va="center", ha="left")
cap(fig, (x0 + 1.25) / FW, 0.2 / FH, "each pixel: 3 numbers (R, G, B)\n— or 1 for greyscale")
fig.savefig(OUT / "prep_images.png", facecolor="white"); plt.close(fig)

# ------------------------------------------------------------------ sequences
## the point is the window's SHAPE: whatever the protein's length, every candidate end gets the
## same 36-residue window with the end at position 28 (27 before, 8 after). Three known C ends
## on precursors of 97, 174 and 644 aa (three_windows.py: all found verbatim in the model inputs).
import json as _json
TW = np.load(SEG / "three_windows.npz"); TM = _json.load(open(SEG / "three_windows.json"))
GENES = ["NPY", "NMU", "KNG1"]; APOS, L = 28, 36
FH2 = 2.75
fig = plt.figure(figsize=(FW, FH2), dpi=300); fig.patch.set_facecolor("white")
axf = lambda x, y, w, h: fig.add_axes([x / FW, y / FH2, w / FW, h / FH2])
pre = {g: TM[g] for g in GENES}
## (a) the three precursors to scale, each with its window
LMAX = max(d["len"] for d in pre.values()); BW = 2.35
for k, g in enumerate(GENES):
    d = pre[g]; y = 2.05 - k * 0.62; sc = BW / LMAX
    ax = axf(0.1, y, BW, 0.3); ax.set_xlim(0, BW); ax.set_ylim(0, 1); ax.set_axis_off()
    ax.add_patch(Rectangle((0, 0.15), d["len"] * sc, 0.32, color="#cfd8c4", lw=0))
    ax.add_patch(Rectangle(((d["start"] - 1) * sc, 0.05), L * sc, 0.52, fill=False, ec=HL, lw=1.6))
    ax.plot([(d["anchor"] - 0.5) * sc], [0.78], marker="v", ms=4, color=HL)
    fig.text(0.1 / FW, (y + 0.42) / FH2, f"{g}   {d['len']} aa", fontsize=8.5, color=INK, va="center", ha="left")
cap(fig, (0.1 + BW / 2) / FW, 0.22 / FH2, "any length: one window per\ncandidate end, always 36 residues")
arrow(fig, 2.55 / FW, 2.9 / FW, y=1.3 / FH2)
## (b) the three windows, aligned: a ruler with 27 | anchor | 8, the anchor column through all
X0, XW = 3.45, 4.0; cw = XW / L
axr = axf(X0, 2.18, XW, 0.5); axr.set_xlim(0.5, L + 0.5); axr.set_ylim(0, 1); axr.set_axis_off()
for (a, b, lab) in ((1, 27, "27 residues before"), (28, 28, "anchor"), (29, 36, "8 after")):
    yb = 0.32
    axr.plot([a - 0.4, a - 0.4, b + 0.4, b + 0.4], [yb - 0.12, yb, yb, yb - 0.12], color=HL if a == 28 else INK, lw=1.1)
    axr.text((a + b) / 2, yb + 0.28, lab, ha="center", va="center", fontsize=9, color=HL if a == 28 else INK,
             fontweight="bold")
for pos in (1, 28, 36):
    axr.text(pos, 0.0, str(pos), ha="center", va="center", fontsize=6.5, color=HL if pos == 28 else MUTED)
## outline only, drawn last so it sits over the windows without hiding position 28
for k, g in enumerate(GENES):
    d = pre[g]; yw = 1.62 - k * 0.6
    axl = axf(X0, yw + 0.33, XW, 0.15); axl.set_xlim(0.5, L + 0.5); axl.set_ylim(0, 1); axl.set_axis_off()
    for pos, aa in enumerate(d["letters"], start=1):
        axl.text(pos, 0.5, aa, ha="center", va="center", fontsize=6.5, family="monospace",
                 color=HL if pos == APOS else (MUTED if aa == "–" else INK), fontweight="bold" if pos == APOS else "normal")
    axh = axf(X0, yw, XW, 0.32); axh.imshow(TW[g].T, aspect="auto", cmap="viridis", vmin=0, vmax=1, interpolation="nearest")
    axh.set_xticks([]); axh.set_yticks([])
    for sp in axh.spines.values(): sp.set_color("#c9d1d9"); sp.set_linewidth(0.6)
    fig.text((X0 - 0.08) / FW, (yw + 0.22) / FH2, g, fontsize=9, color=INK, ha="right", va="center", fontweight="bold")
    fig.text((X0 + XW + 0.06) / FW, (yw + 0.22) / FH2, f"{d['start']}–{d['start'] + L - 1}", fontsize=7, color=MUTED, ha="left", va="center")
fig.patches.append(Rectangle(((X0 + (APOS - 1) * cw) / FW, 0.36 / FH2), cw / FW, 1.86 / FH2, transform=fig.transFigure,
                             fill=False, ec=HL, lw=1.6, zorder=10))
cap(fig, (X0 + XW / 2) / FW, 0.18 / FH2, "every window: 36 positions × 26 channels, the candidate end always at 28")
arrow(fig, (X0 + XW + 0.5) / FW, (X0 + XW + 0.85) / FW, y=1.3 / FH2)
## (c) one window enlarged, channels grouped by family (NMU, anchor 166)
CH = _json.load(open(SEG / "nmu_c_windows_curated.json"))["channels"]
FAM = [("conservation", 1), ("AlphaMissense", 2), ("relASA", 1), ("secondary structure", 9), ("dihedrals", 4),
       ("H-bond energies", 4), ("AA properties", 4), ("padding", 1)]
assert sum(n for _, n in FAM) == len(CH) == 26
xe = X0 + XW + 2.0
ax = axf(xe, 0.38, 1.45, 2.1); ax.imshow(TW["NMU"].T, aspect="auto", cmap="viridis", vmin=0, vmax=1, interpolation="nearest")
ax.set_xticks([0, APOS - 1, L - 1]); ax.set_xticklabels(["1", "28", "36"], fontsize=7, color=MUTED); ax.tick_params(length=2, pad=1)
for t in ax.get_xticklabels():
    if t.get_text() == "28": t.set_color(HL); t.set_fontweight("bold")
ax.set_yticks([])
for sp in ax.spines.values(): sp.set_color(HL); sp.set_linewidth(1.4)
r0 = 0
for nm, n in FAM:
    ax.plot([-1.6, -1.6], [r0 - 0.4, r0 + n - 0.6], color=INK, lw=0.8, clip_on=False)
    ax.text(-2.4, r0 + (n - 1) / 2, nm, ha="right", va="center", fontsize=6.8, color=INK, clip_on=False)
    r0 += n
fig.text((xe + 1.55) / FW, 1.4 / FH2, "× 26\nchannels", fontsize=13, fontweight="bold", color=INK, va="center", ha="left")
fig.text((xe + 0.72) / FW, 0.12 / FH2, "NMU window, every value 0–1", ha="center", va="center", fontsize=8.5, color=MUTED)
fig.savefig(OUT / "prep_sequences.png", facecolor="white"); plt.close(fig)
print("wrote prep_images.png, prep_sequences.png")
