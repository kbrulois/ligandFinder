"""Per-residue class probabilities over the whole secretome, pooled from every window.

The protein page's class tracks ("N / C windows, class probability") are built
per gene at render time (R/pepend_tracks.R, `lf_track_extra_head` with
`per_residue = TRUE` -> `lf_track_pool_residues`), and nothing stores them for
the proteome. This scans every mature anchor of every precursor, once per
terminus, and pools the trunk's per-index softmax onto the residues the window
covers, the page's way:

  1. members are averaged first: the ensemble mean is the prediction. With the
     five fold runs of an arm passed together that is the all-50 ensemble, the
     surface the arm's gallery pages draw;
  2. then, per residue, the mean and sd ACROSS THE COVERING WINDOWS (sample sd,
     n - 1, as R's sd), with the number of windows -- so the band says how much
     the call depends on which window you look through, not how much seeds
     disagree;
  3. a window has an opinion only about residues inside the mature precursor
     [n_prot, c_prot] (and, for a padded trunk, inside its own cut); the
     residues under its padding are skipped, exactly as build_windows pads them.

Every class the trunk outputs is pooled, `none` and `padding` included; the
page draws four of them. Class names are the trunk's own identifiers.

The same forward pass gives the global window score of every anchor; it is
written as `cnn` so a caller can check it against the arm's tracks
(`cnn__all50`) -- the proof that this pass scored the same windows with the
same members the scan did.

    python -m lf_winxgb.residue_classes --term C \\
        --runs ~/AF2_analysis/lf_pepend_run_C_cv5_f{1,2,3,4,5}_nomask_flatten_msa_gap.rds \\
        --residues-npz ~/AF2_analysis/lf_pepend_residues_msa_gap.npz \\
        --out ~/AF2_analysis/lf_pepend_residue_classes_C_msa_gap.npz

Output arrays: `mean`, `sd` (n_residues, K) float32 and `n_win` (n_residues,)
in the residue table's row order (row `offset[i] + r - 1` is residue r of
precursor i); `cnn`, `cnn_sd`, `prot_idx`, `anchor` per anchor; `pi_names`,
`term`, `runs`, `n_members`. Rows no window reaches (signal peptide) have
n_win 0 and NaN mean / sd.
"""
from __future__ import annotations

import argparse
import os
import time

import numpy as np

from .__main__ import _iso


def window_rows(res, i: int, anchors: np.ndarray, seq_len: int, anchor_pos: int,
                ct_pad: bool = False, nt_pad: bool = False):
    """Residue-table rows of every window position, and which ones are inside.

    The same geometry and the same inside test as lf_dcnn.scan.build_windows,
    so a position counts here exactly when it carries features there.
    """
    a = np.asarray(anchors, dtype="int64")
    p = np.arange(1, seq_len + 1, dtype="int64")
    coord = a[:, None] + p[None, :] - anchor_pos
    lo, hi = int(res.n_prot[i]), int(res.c_prot[i])
    hi = np.minimum(hi, a)[:, None] if ct_pad else hi
    lo = np.maximum(lo, a)[:, None] if nt_pad else lo
    ok = (coord >= lo) & (coord <= hi)
    return int(res.offset[i]) + coord - 1, ok


def main(argv=None):
    ap = argparse.ArgumentParser(prog="lf_winxgb.residue_classes")
    ap.add_argument("--runs", nargs="+", required=True,
                    help="run .rds paths; every member of every run is pooled into one ensemble")
    ap.add_argument("--term", required=True, choices=("N", "C"))
    ap.add_argument("--residues-npz", required=True, help="the arm's own residue table")
    ap.add_argument("--out", required=True)
    ap.add_argument("--chunk-windows", type=int, default=50_000)
    ap.add_argument("--batch-size", type=int, default=4096)
    ap.add_argument("--ct-pad", action="store_true")
    ap.add_argument("--nt-pad", action="store_true")
    ap.add_argument("--max-precursors", type=int, default=0,
                    help="scan only the first N precursors (a quick test)")
    a = ap.parse_args(argv)
    if a.ct_pad and a.term != "C":
        ap.error("--ct-pad applies to C windows only")
    if a.nt_pad and a.term != "N":
        ap.error("--nt-pad applies to N windows only")

    from lf_dcnn.config import Config
    from lf_dcnn.pipeline import predict_all
    from lf_dcnn.scan import PEPEND_ANCHOR, Residues, build_windows, load_member_models

    # ---- every member of every run, all on one channel contract -----------------
    cfg, models = None, []
    for run in a.runs:
        iso = _iso(run)
        c = Config.from_json(iso / "in" / "config.json")
        if cfg is None:
            cfg = c
        elif (list(c.channel_names) != list(cfg.channel_names)
              or list(c.pi_names) != list(cfg.pi_names) or c.seq_len != cfg.seq_len):
            raise SystemExit(f"{run}: channels or classes differ from {a.runs[0]}")
        ms = load_member_models(iso / "out", c, a.term)
        print(f"  {len(ms)} members  <-  {iso.name}", flush=True)
        models.extend(ms)
    pi_names = [str(x) for x in cfg.pi_names]
    K = len(pi_names)
    anchor = PEPEND_ANCHOR[a.term]
    pad_col = list(cfg.channel_names).index("padding")

    res = Residues.from_npz(os.path.expanduser(a.residues_npz)).validate(cfg)
    n_res = res.feat.shape[0]
    n_prec = len(res) if not a.max_precursors else min(a.max_precursors, len(res))
    counts = res.n_anchors[:n_prec]
    total = int(counts.sum())
    starts = np.concatenate(([0], np.cumsum(counts)))[:-1]
    prot_idx = np.zeros(total, dtype="int32")
    anchor_of = np.zeros(total, dtype="int32")
    for i in range(n_prec):
        s, n = int(starts[i]), int(counts[i])
        prot_idx[s:s + n] = i
        anchor_of[s:s + n] = np.arange(int(res.n_prot[i]), int(res.c_prot[i]) + 1)
    print(f"scan: {n_prec} precursors, {total:,} {a.term} anchors, {len(models)} members, "
          f"{K} classes {pi_names}", flush=True)

    S = np.zeros((n_res, K), dtype="float64")       # sum over covering windows
    SS = np.zeros((n_res, K), dtype="float64")      # sum of squares
    N = np.zeros(n_res, dtype="int64")
    cnn = np.zeros(total, dtype="float32")
    cnn_sd = np.zeros(total, dtype="float32")

    t0, done, i = time.time(), 0, 0
    while i < n_prec:
        j, k = i, 0
        while j < n_prec and (k == 0 or k + counts[j] <= a.chunk_windows):
            k += int(counts[j]); j += 1
        lo = int(starts[i])
        x = np.empty((k, cfg.seq_len, cfg.n_channels), dtype="float32")
        rows = np.empty((k, cfg.seq_len), dtype="int64")
        ok = np.empty((k, cfg.seq_len), dtype=bool)
        at = 0
        for pi in range(i, j):
            an = anchor_of[int(starts[pi]):int(starts[pi]) + int(counts[pi])]
            x[at:at + an.size] = build_windows(res, pi, an, cfg, anchor, pad_col,
                                               ct_pad=a.ct_pad, nt_pad=a.nt_pad)
            rows[at:at + an.size], ok[at:at + an.size] = window_rows(
                res, pi, an, cfg.seq_len, anchor, a.ct_pad, a.nt_pad)
            at += int(an.size)

        P = np.zeros((k, cfg.seq_len, K), dtype="float64")
        G = np.empty((len(models), k), dtype="float64")
        for mi, m in enumerate(models):
            o = predict_all(m, x, batch_size=a.batch_size)
            P += o["per_index_cat"]
            G[mi] = o["global"]
        P /= len(models)
        cnn[lo:lo + k] = G.mean(0)
        cnn_sd[lo:lo + k] = G.std(0, ddof=1) if len(models) > 1 else 0.0

        r = rows[ok]
        v = P[ok]                                     # (m, K)
        N += np.bincount(r, minlength=n_res)
        for c in range(K):
            S[:, c] += np.bincount(r, weights=v[:, c], minlength=n_res)
            SS[:, c] += np.bincount(r, weights=v[:, c] ** 2, minlength=n_res)

        done += k
        el = time.time() - t0
        print(f"  {done:,}/{total:,} ({100*done/total:.1f}%) {el/60:.1f} min elapsed, "
              f"~{el/done*(total-done)/60:.1f} min left", flush=True)
        i = j

    with np.errstate(invalid="ignore", divide="ignore"):
        n = N[:, None].astype("float64")
        mean = S / n
        var = (SS - S ** 2 / n) / (n - 1)
        sd = np.sqrt(np.maximum(var, 0.0))
    mean[N == 0] = np.nan
    sd[N <= 1] = np.nan

    out = dict(mean=mean.astype("float32"), sd=sd.astype("float32"), n_win=N.astype("int32"),
               cnn=cnn, cnn_sd=cnn_sd, prot_idx=prot_idx, anchor=anchor_of,
               pi_names=np.asarray(pi_names), term=np.asarray(a.term),
               runs=np.asarray([os.path.basename(r) for r in a.runs]),
               n_members=np.asarray(len(models)))
    np.savez_compressed(os.path.expanduser(a.out), **out)
    print(f"\n-> {a.out}  ({(N > 0).sum():,} of {n_res:,} residues covered)", flush=True)


if __name__ == "__main__":
    main()
