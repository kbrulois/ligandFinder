"""C-terminal windows (36 x 26, curated channels) at the known C ends of three precursors of very
different length, checked verbatim against the curated model's stored inputs.
  three_windows.py SEG_DIR"""
import sys, json, pathlib
import numpy as np, pandas as pd
SEG = pathlib.Path(sys.argv[1]); A2 = pathlib.Path.home() / "AF2_analysis"
RUN = lambda k: A2 / f"lf_pepend_run_C_cv5_f{k}_nomask_flatten_isolated"
CH = json.load(open(RUN(1) / "in/config.json"))["channel_names"]; PAD = CH.index("padding"); L, APOS = 36, 28
PICK = [("NPY", "P01303", 64, "neuropeptide Y"), ("NMU", "P48645", 166, "neuromedin U-25"), ("KNG1", "P01042", 389, "bradykinin")]
pre = pd.read_csv(SEG / "three_precursors.csv").set_index("accession")
out = {}
for gene, acc, anc, pep in PICK:
    f = pd.read_csv(SEG / f"feats_{acc}.csv").set_index("index"); n0, n1 = pre.loc[acc, "n_prot"], pre.loc[acc, "c_prot"]
    w = np.zeros((L, len(CH)), np.float32); letters = []; start = anc - APOS + 1
    for p in range(L):
        r = start + p
        if n0 <= r <= n1: w[p] = [f.loc[r, c] if c != "padding" else 0 for c in CH]; letters.append(f.loc[r, "AA"])
        else: w[p, PAD] = 1; letters.append("–")
    out[gene] = dict(acc=acc, anchor=anc, peptide=pep, len=int(pre.loc[acc, "len"]), start=start, letters="".join(letters), w=w)
hits = {g: set() for g in out}
for k in range(1, 6):
    a = np.load(RUN(k) / "in/arrays.npz", allow_pickle=True)
    for key in a.files:
        if not key.endswith("__x") or a[key].ndim != 3: continue
        h = {hash(np.round(r, 5).tobytes()) for r in a[key].reshape(len(a[key]), -1)}
        for g, d in out.items():
            if hash(np.round(d["w"].reshape(-1), 5).tobytes()) in h: hits[g].add(f"f{k}:{key.split('__')[1]}")
for g, d in out.items():
    print(f"{g:5} {d['len']:4} aa  anchor {d['anchor']}  window {d['start']}-{d['start'] + L - 1}  {d['letters']}  found in {len(hits[g])} arrays: {sorted(hits[g])[:4]}")
np.savez(SEG / "three_windows.npz", **{g: d["w"] for g, d in out.items()})
json.dump({g: {k: v for k, v in d.items() if k != "w"} for g, d in out.items()}, open(SEG / "three_windows.json", "w"), indent=1)
