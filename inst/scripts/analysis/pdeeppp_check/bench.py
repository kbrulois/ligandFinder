import sys, time, torch, esm, pandas as pd
sys.path.insert(0, "/Users/kbrulois/AF2_analysis/pdeeppp_ext/PDeepPP/train_test/util")
from model import PredictModule
dev = torch.device("mps")
t0=time.time()
m, alpha = esm.pretrained.esm2_t33_650M_UR50D(); m = m.to(dev).eval()
bc = alpha.get_batch_converter()
net = PredictModule(1280,128).to(dev)
net.load_state_dict(torch.load("neuro.pth", map_location="cpu", weights_only=False)["model_state_dict"]); net.eval()
print(f"  model load: {time.time()-t0:.1f}s")
u = pd.read_csv("/Users/kbrulois/AF2_analysis/mmseq_cand/cand_ids.csv")
seqs = u.sequence.astype(str).tolist()
print(f"  unique candidate sequences: {len(seqs):,}  (len {min(map(len,seqs))}-{max(map(len,seqs))})")
PAD=100
for BS in (32, 64):
    n = 640
    t0=time.time()
    with torch.no_grad():
        for i in range(0, n, BS):
            ch = [s[:PAD] for s in seqs[i:i+BS]]
            _,_,tok = bc([(str(j),s) for j,s in enumerate(ch)])
            rep = m(tok.to(dev), repr_layers=[33])["representations"][33]
            xs=[]
            for j,s in enumerate(ch):
                v = rep[j,1:len(s)+1]
                if len(s)<PAD: v = torch.cat([v, torch.zeros(PAD-len(s),1280,device=dev)])
                xs.append(v)
            net(torch.stack(xs))
    el = time.time()-t0
    rate = n/el
    print(f"  batch {BS:>3}: {el:.1f}s for {n} -> {rate:.0f} seq/s -> {len(seqs)/rate/60:.0f} min for all {len(seqs):,}")
