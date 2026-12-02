import sys, torch, esm, numpy as np, pandas as pd
sys.path.insert(0, "/Users/kbrulois/AF2_analysis/pdeeppp_ext/PDeepPP/train_test/util")
from model import PredictModule
dev = torch.device("mps" if torch.backends.mps.is_available() else "cpu")
m, alpha = esm.pretrained.esm2_t33_650M_UR50D(); m = m.to(dev).eval()
bc = alpha.get_batch_converter()
net = PredictModule(1280, 128).to(dev)
net.load_state_dict(torch.load("neuro.pth", map_location="cpu", weights_only=False)["model_state_dict"]); net.eval()
PAD = 100

d = pd.read_csv("ligand_list_peptides.csv")
d["sequence"] = d["sequence"].astype(str)
print(f"scoring {len(d)} ligand_list peptides; length {d.sequence.str.len().min()}-{d.sequence.str.len().max()}")
print(f"  longer than the {PAD}-aa training window (truncated): {(d.sequence.str.len() > PAD).sum()}")

seqs = d["sequence"].tolist(); out = []
with torch.no_grad():
    for i in range(0, len(seqs), 16):
        ch = [s[:PAD] for s in seqs[i:i+16]]
        _,_,tok = bc([(str(j), s) for j, s in enumerate(ch)])
        rep = m(tok.to(dev), repr_layers=[33])["representations"][33]
        xs = []
        for j, s in enumerate(ch):
            v = rep[j, 1:len(s)+1]
            if len(s) < PAD: v = torch.cat([v, torch.zeros(PAD-len(s), 1280, device=dev)])
            xs.append(v)
        out.append(net(torch.stack(xs)).cpu().numpy())
lg = np.concatenate(out)
d["pdeeppp_neuro_logit"] = np.round(lg, 3)
d["pdeeppp_neuro_prob"]  = np.round(1/(1+np.exp(-np.clip(lg, -500, 500))), 6)

# was this peptide in PDeepPP's own training/test data, and with what label?
tr = pd.read_excel("/Users/kbrulois/AF2_analysis/pdeeppp_ext/PDeepPP/data/neuro/neuro_train.xlsx")
te = pd.read_excel("/Users/kbrulois/AF2_analysis/pdeeppp_ext/PDeepPP/data/neuro/neuro_test.xlsx")
tr["sequence"] = tr.sequence.astype(str); te["sequence"] = te.sequence.astype(str)
lab = {**{s: ("train", l) for s, l in zip(tr.sequence, tr.label)},
       **{s: ("test",  l) for s, l in zip(te.sequence, te.label)}}
d["pdeeppp_in_data"]    = [lab.get(s, ("no", np.nan))[0] for s in d.sequence]
d["pdeeppp_their_label"] = [lab.get(s, ("no", np.nan))[1] for s in d.sequence]
d.sort_values("pdeeppp_neuro_logit", ascending=False).to_csv("ligand_list_pdeeppp_neuro.csv", index=False)

print(f"\n  in their data: {(d.pdeeppp_in_data!='no').sum()}  (all labelled {sorted(d.loc[d.pdeeppp_in_data!='no','pdeeppp_their_label'].unique())})")
print(f"  scored as neuropeptide (prob > 0.5): {(d.pdeeppp_neuro_prob > 0.5).sum()} / {len(d)}")
print(f"  median logit: {np.median(lg):.1f}   (positive = their 'neuropeptide' class)")
print("\n  highest-scoring:");  [print(f"    {r['name'][:34]:<34} len {r.length:>3}  logit {r.pdeeppp_neuro_logit:>9.1f}  prob {r.pdeeppp_neuro_prob:.3f}  in_data={r.pdeeppp_in_data}") for _,r in d.nlargest(6,"pdeeppp_neuro_logit").iterrows()]
print("  lowest-scoring:");    [print(f"    {r['name'][:34]:<34} len {r.length:>3}  logit {r.pdeeppp_neuro_logit:>9.1f}  prob {r.pdeeppp_neuro_prob:.3f}  in_data={r.pdeeppp_in_data}") for _,r in d.nsmallest(6,"pdeeppp_neuro_logit").iterrows()]
