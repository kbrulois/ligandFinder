"""NMU's C-terminal input windows as the AAswap model sees them (36 positions x 43 channels),
built from the residue features + a residue one-hot, and checked for EXACT matches against the
stored model inputs of that arm's C runs.   nmu_windows_matrix.py SEG_DIR [ARM_SUFFIX]
  ARM_SUFFIX "" = the curated 26-channel model (default), "_curated_AAswap" = AAswap (43)"""
import sys, json, pathlib
import numpy as np, pandas as pd
SEG = pathlib.Path(sys.argv[1])
A2 = pathlib.Path.home() / "AF2_analysis"
ARM = sys.argv[2] if len(sys.argv) > 2 else ""
RUN = lambda k: A2 / f"lf_pepend_run_C_cv5_f{k}_nomask_flatten{ARM}_isolated"
cfg = json.load(open(RUN(1) / "in/config.json"))
CH = cfg["channel_names"]; PAD = CH.index("padding")
f = pd.read_csv(SEG / "feats_P48645.csv").set_index("index")
N_PROT, C_PROT, L = 35, 174, 36; APOS = 28
res = np.zeros((len(f), len(CH)), np.float32)
for j, c in enumerate(CH):
    if c.startswith("plm_AA_"): res[:, j] = (f["AA"].values == c[7:]).astype(np.float32)
    elif c != "padding": res[:, j] = f[c].values
def window(anchor):
    w = np.zeros((L, len(CH)), np.float32); start = anchor - APOS + 1
    for p in range(L):
        r = start + p
        if N_PROT <= r <= C_PROT: w[p] = res[r - 1]
        else: w[p, PAD] = 1.0
    return w
anchors = list(range(N_PROT, C_PROT + 1))
W = np.stack([window(a) for a in anchors]); np.save(SEG / f"nmu_c_windows{ARM or '_curated'}.npy", W)
json.dump({"channels": CH, "anchors": anchors}, open(SEG / f"nmu_c_windows{ARM or '_curated'}.json", "w"))
print(f"NMU C-terminal windows: {len(anchors)} (anchors {anchors[0]}-{anchors[-1]}), each {W.shape[1]} x {W.shape[2]}")
## exact matches against what the deployed model was fed (all 5 folds, every split)
found = {}
for k in range(1, 6):
    a = np.load(RUN(k) / "in/arrays.npz", allow_pickle=True)
    for key in a.files:
        if not key.endswith("__x") or a[key].ndim != 3: continue
        X = a[key].reshape(len(a[key]), -1)
        h = {hash(np.round(row, 5).tobytes()): i for i, row in enumerate(X)}
        for ai, anc in enumerate(anchors):
            if hash(np.round(W[ai].reshape(-1), 5).tobytes()) in h: found.setdefault(anc, set()).add(f"f{k}:{key}")
print(f"windows found verbatim in the model's inputs: {len(found)} of {len(anchors)}")
for anc in sorted(found)[:8]: print("  anchor", anc, sorted(found[anc])[:3])
print("anchor 166 (the positive):", sorted(found.get(166, [])))
