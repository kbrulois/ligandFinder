"""Score every distinct candidate peptide with a PDeepPP head.

Writes a CACHE keyed by sequence (pdeeppp_<task>_scores.csv), not by candidate:
candidates share sequences, and re-running the pipeline at another THRESH/TOL
should reuse what is already scored instead of paying for ESM-2 again.

  TASK=neuro ~/.virtualenvs/pdeeppp/bin/python -I candidate_pdeeppp_score.py

The model weights (<task>.pth) and the cache live in ~/AF2_analysis/pdeeppp_run; the
PDeepPP code in ~/AF2_analysis/pdeeppp_ext/PDeepPP (github.com/fondress/PDeepPP).
candidate_pipeline.sh runs this as stage 4b (WITH_PDEEPPP=1).
"""
import os, sys, time, torch, esm, numpy as np, pandas as pd
sys.path.insert(0, "/Users/kbrulois/AF2_analysis/pdeeppp_ext/PDeepPP/train_test/util")
from model import PredictModule

A2 = os.path.expanduser("~/AF2_analysis"); R = f"{A2}/pdeeppp_run"
TASK = os.environ.get("TASK", "neuro")
PAD, BS = 100, 64                      # PAD = their training window; see padtest.py
CACHE = f"{R}/pdeeppp_{TASK}_scores.csv"

dev = torch.device("mps" if torch.backends.mps.is_available() else "cpu")
m, alpha = esm.pretrained.esm2_t33_650M_UR50D(); m = m.to(dev).eval()
bc = alpha.get_batch_converter()
net = PredictModule(1280, 128).to(dev)
net.load_state_dict(torch.load(f"{R}/{TASK}.pth", map_location="cpu", weights_only=False)["model_state_dict"])
net.eval()

seqs = pd.read_csv(f"{A2}/mmseq_cand/cand_ids.csv").sequence.astype(str).tolist()
done = {}
if os.path.exists(CACHE):
    c = pd.read_csv(CACHE); done = dict(zip(c.sequence, c.logit))
    print(f"cache: {len(done):,} sequences already scored", flush=True)
todo = [s for s in seqs if s not in done]
print(f"scoring {len(todo):,} of {len(seqs):,} distinct sequences with the {TASK} head", flush=True)

t0 = time.time(); out = []
with torch.no_grad():
    for i in range(0, len(todo), BS):
        ch = [s[:PAD] for s in todo[i:i+BS]]
        _, _, tok = bc([(str(j), s) for j, s in enumerate(ch)])
        rep = m(tok.to(dev), repr_layers=[33])["representations"][33]
        xs = []
        for j, s in enumerate(ch):
            v = rep[j, 1:len(s)+1]
            if len(s) < PAD: v = torch.cat([v, torch.zeros(PAD-len(s), 1280, device=dev)])
            xs.append(v)
        out.append(net(torch.stack(xs)).cpu().numpy())
        if (i // BS) % 200 == 0 and i:
            el = time.time()-t0
            print(f"  {i:>7,}/{len(todo):,} ({100*i/len(todo):4.1f}%) {el/60:5.1f} min, ~{(len(todo)-i)/(i/el)/60:5.1f} min left", flush=True)
lg = np.concatenate(out) if out else np.array([])
for s, v in zip(todo, lg): done[s] = float(v)
d = pd.DataFrame({"sequence": list(done), "logit": list(done.values())})
d["prob"] = 1/(1+np.exp(-np.clip(d.logit, -500, 500)))
d.to_csv(CACHE, index=False)
print(f"done in {(time.time()-t0)/60:.1f} min -> {CACHE} ({len(d):,} sequences)", flush=True)
