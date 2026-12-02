"""1D segmentation figure for one docked peptide: sequence, relASA, AlphaMissense mean,
conservation, and the per-residue segmentation without and with pocket residues.
  tracks.py FEATS_CSV GENE PEP_NAME PEP_START PEP_END POCKET(1,2,..) OUT_PREFIX [FLANK]
writes OUT_PREFIX_full.png, and two pixel-aligned layers for a slide build:
  OUT_PREFIX_base.png     everything but the pocket (all bars grey, no with-pocket row)
  OUT_PREFIX_pocket.png   transparent: the pocket highlighting and the with-pocket row"""
import sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib import font_manager as fm
for f in ("Arial.ttf", "Arial Bold.ttf"):
    try: fm.fontManager.addfont(f"/System/Library/Fonts/Supplemental/{f}")
    except Exception: pass
plt.rcParams["font.family"] = ["Arial", "DejaVu Sans"]

feats, gene, name, a, b, pocket, prefix = sys.argv[1:8]
FL = int(sys.argv[8]) if len(sys.argv) > 8 else 10
PEP = (int(a), int(b)); POCKET = {int(v) for v in pocket.split(",")}
f = pd.read_csv(feats).set_index("index")
LO, HI = max(1, PEP[0] - FL), min(f.index.max(), PEP[1] + FL)
x = np.arange(LO, HI + 1)
## project palette + labels (nn_class_cols / nn_class_labels, R/plot_proteins_win_new.R)
COL = {"NT-context": "#D2AF81", "CT-context": "#FED439", "peptide": "#D5E4A2",
       "non-inserting": "#D5E4A2", "inserting (pocket)": "#197EC0"}
INK, MUTED, BAR, POCK, COLUMN = "#1f2328", "#5b6672", "#4a5560", "#197EC0", "#dbe9f6"
ROWS = {"seq": 7.15, "rel": 5.45, "afm": 4.15, "cons": 2.85, "seg1": 1.6, "seg2": 0.5}
LAB = {"seq": f"{gene} residue", "rel": "relASA", "afm": "AlphaMissense\n(mean)", "cons": "conservation",
       "seg1": "segmentation\n(no pocket)", "seg2": "segmentation\n(with pocket)"}
TRACKS = (("rel", "relASA"), ("afm", "mean_afm"), ("cons", "cons_rs_n"))
fs = 13 if len(x) <= 36 else 11.5 if len(x) <= 46 else 10

def figure():
    fig = plt.figure(figsize=(12.1, 3.2), dpi=300); fig.patch.set_alpha(0)
    ax = fig.add_axes([0.105, 0.03, 0.885, 0.95]); ax.set_xlim(LO - 0.5, HI + 1.3); ax.set_ylim(0, 8.25)
    ax.set_axis_off(); ax.patch.set_alpha(0); return fig, ax

def label(ax, k):
    dy = 0.45 if k in ("rel", "afm", "cons") else 0.41 if k.startswith("seg") else 0.0
    ax.text(LO - 1.1, ROWS[k] + dy, LAB[k], ha="right", va="center", fontsize=10.5, color=INK,
            fontweight="bold" if k.startswith("seg") else "normal")

def letter(ax, r, pocket_colour):
    inpep = PEP[0] <= r <= PEP[1]
    col = (POCK if (pocket_colour and r in POCKET) else INK) if inpep else MUTED
    ax.text(r, ROWS["seq"] + 0.12, f.loc[r, "AA"], ha="center", va="center", fontsize=fs, family="monospace",
            fontweight="bold" if inpep else "normal", color=col, zorder=3)
    if r % 5 == 0 or r in PEP:
        ax.text(r, ROWS["seq"] - 0.4, str(r), ha="center", va="center", fontsize=7.5, color=MUTED, zorder=3)

def bar(ax, r, k, col, colour):
    ax.add_patch(Rectangle((r - 0.36, ROWS[k]), 0.72, float(f.loc[r, col]), lw=0, zorder=2, color=colour))

def strip(ax, y0, lab_of):
    runs, cur = [], None
    for r in x:
        l = lab_of(r)
        if cur and cur[0] == l: cur[2] = r
        else: cur = [l, r, r]; runs.append(cur)
    for l, a_, b_ in runs:
        ax.add_patch(Rectangle((a_ - 0.5, y0), b_ - a_ + 1, 0.82, color=COL[l], lw=0, zorder=2))
        for r in range(a_, b_ + 1):
            ax.plot([r + 0.5, r + 0.5], [y0, y0 + 0.82], color="white", lw=0.5, alpha=0.6, zorder=3)
        n = b_ - a_ + 1
        text = l if n >= len(l) * 0.42 else {"inserting (pocket)": "inserting", "non-inserting": "non-ins."}.get(l, l)
        if n >= 3:
            ax.text((a_ + b_) / 2, y0 + 0.41, text, ha="center", va="center", fontsize=10.5, zorder=4,
                    color="white" if l.startswith("inserting") else INK, fontweight="bold")

lab1 = lambda r: "NT-context" if r < PEP[0] else "CT-context" if r > PEP[1] else "peptide"
lab2 = lambda r: lab1(r) if lab1(r) != "peptide" else ("inserting (pocket)" if r in POCKET else "non-inserting")

def ends(ax, top_labels=True):
    for xe in (PEP[0] - 0.5, PEP[1] + 0.5):
        ax.plot([xe, xe], [0.25, 7.95], color=INK, lw=1.1, ls=(0, (3, 2)), zorder=5)
    if top_labels:
        ax.text(PEP[0] - 0.8, 8.0, "N end  (≈ west coast)", ha="right", va="center", fontsize=10, color=INK, fontweight="bold")
        ax.text(PEP[1] + 0.8, 8.0, "C end  (≈ east coast)", ha="left", va="center", fontsize=10, color=INK, fontweight="bold")
        ax.text((PEP[0] + PEP[1]) / 2, 8.0, name, ha="center", va="center", fontsize=10, color="#3d5a1a", fontweight="bold")

def draw(mode):   # "full" | "base" | "pocket"
    fig, ax = figure()
    if mode != "pocket":
        fig.patch.set_facecolor("white"); fig.patch.set_alpha(1)
        for k in ROWS:
            if k != "seg2" or mode == "full": label(ax, k)
        ax.add_patch(Rectangle((PEP[0] - 0.5, 0.22), PEP[1] - PEP[0] + 1, 7.7, color="#eef3e0", zorder=0, lw=0))
        for r in x: letter(ax, r, pocket_colour=(mode == "full"))
        for k, col in TRACKS:
            y0 = ROWS[k]
            ax.plot([LO - 0.5, HI + 0.5], [y0, y0], color="#c9d1d9", lw=0.6, zorder=1)
            ax.plot([LO - 0.5, HI + 0.5], [y0 + 1, y0 + 1], color="#eceff2", lw=0.6, zorder=1)
            ax.text(HI + 0.7, y0 + 1, "1", fontsize=7, color=MUTED, va="center"); ax.text(HI + 0.7, y0, "0", fontsize=7, color=MUTED, va="center")
            for r in x: bar(ax, r, k, col, POCK if (mode == "full" and r in POCKET) else BAR)
        strip(ax, ROWS["seg1"], lab1)
        if mode == "full": strip(ax, ROWS["seg2"], lab2)
        if mode == "full":
            for r in POCKET: ax.add_patch(Rectangle((r - 0.5, 2.75), 1, 4.85, color=COLUMN, zorder=0.5, lw=0))
        ends(ax)
    else:
        ## only what the click adds, drawn over the base: an opaque pale-blue column hides the
        ## grey pocket bars and black letters, and everything the column covers is redrawn
        for r in POCKET:
            ax.add_patch(Rectangle((r - 0.5, 2.75), 1, 4.85, color=COLUMN, zorder=0.5, lw=0))
            letter(ax, r, pocket_colour=True)
        lo_, hi_ = min(POCKET) - 0.5, max(POCKET) + 0.5
        for k, col in TRACKS:
            y0 = ROWS[k]
            ax.plot([lo_, hi_], [y0, y0], color="#c9d1d9", lw=0.6, zorder=1)
            ax.plot([lo_, hi_], [y0 + 1, y0 + 1], color="#eceff2", lw=0.6, zorder=1)
            for r in POCKET: bar(ax, r, k, col, POCK)
        label(ax, "seg2"); strip(ax, ROWS["seg2"], lab2)
        ends(ax, top_labels=False)
    out = f"{prefix}_{mode}.png"
    fig.savefig(out, facecolor=fig.get_facecolor(), transparent=(mode == "pocket")); plt.close(fig); print("wrote", out)

for m in ("full", "base", "pocket"): draw(m)
