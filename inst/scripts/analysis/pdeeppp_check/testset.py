import sys, torch, esm, numpy as np, pandas as pd
sys.path.insert(0, "/Users/kbrulois/AF2_analysis/pdeeppp_ext/PDeepPP/train_test/util")
from model import PredictModule
from sklearn.metrics import roc_auc_score, average_precision_score
dev = torch.device("mps" if torch.backends.mps.is_available() else "cpu")
m, alpha = esm.pretrained.esm2_t33_650M_UR50D(); m = m.to(dev).eval()
bc = alpha.get_batch_converter()
net = PredictModule(1280, 128).to(dev)
net.load_state_dict(torch.load("neuro.pth", map_location="cpu", weights_only=False)["model_state_dict"]); net.eval()

d = pd.read_excel("/Users/kbrulois/AF2_analysis/pdeeppp_ext/PDeepPP/data/neuro/neuro_test.xlsx")
seqs = d["sequence"].astype(str).tolist(); y = d["label"].values.astype(int)
PAD = 100
out = []
with torch.no_grad():
    for i in range(0, len(seqs), 16):
        chunk = seqs[i:i+16]
        _,_,tok = bc([(str(j), s[:PAD]) for j,s in enumerate(chunk)])
        rep = m(tok.to(dev), repr_layers=[33])["representations"][33]
        xs = []
        for j,s in enumerate(chunk):
            L = min(len(s), PAD); v = rep[j, 1:L+1]
            if L < PAD: v = torch.cat([v, torch.zeros(PAD-L, 1280, device=dev)])
            xs.append(v)
        out.append(net(torch.stack(xs)).cpu().numpy())
s = np.concatenate(out)
print(f"\nscored {len(s)} sequences from THEIR held-out neuro test set ({y.sum()} pos / {(1-y).sum()} neg)")
print(f"  logit range: {s.min():.1f} .. {s.max():.1f}")
print(f"  mean logit, label=1 (neuropeptide): {s[y==1].mean():+.2f}")
print(f"  mean logit, label=0 (not)         : {s[y==0].mean():+.2f}")
auc = roc_auc_score(y, s)
print(f"\n  ROC AUC as-is      : {auc:.4f}")
print(f"  ROC AUC sign-flipped: {roc_auc_score(y, -s):.4f}")
print(f"  AP as-is {average_precision_score(y, s):.4f} | AP flipped {average_precision_score(y, -s):.4f}")
print(f"\n  verdict: {'INVERTED - flipping the sign recovers it' if auc < 0.35 else 'BROKEN - near chance either way' if auc < 0.65 else 'WORKS AS-IS'}")
