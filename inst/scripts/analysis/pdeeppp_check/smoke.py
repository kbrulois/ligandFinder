import sys, torch, esm
sys.path.insert(0, "/Users/kbrulois/AF2_analysis/pdeeppp_ext/PDeepPP/train_test/util")
from model import PredictModule
dev = torch.device("mps" if torch.backends.mps.is_available() else "cpu")
m, alpha = esm.pretrained.esm2_t33_650M_UR50D(); m = m.to(dev).eval()
bc = alpha.get_batch_converter()
ck = torch.load("neuro.pth", map_location="cpu", weights_only=False)
sd = ck.get("model_state_dict", ck)
net = PredictModule(1280, 128).to(dev)
net.load_state_dict(sd); net.eval()
seqs = [("oxytocin","CYIQNCPLG"), ("endothelin2","CSCSSWLDKECVYFCHLDIIW"), ("random","AAAAAAAAAAAAAAA")]
with torch.no_grad():
    _,_,tok = bc(seqs); tok = tok.to(dev)
    rep = m(tok, repr_layers=[33])["representations"][33]
    for i,(n,s) in enumerate(seqs):
        x = rep[i, 1:len(s)+1].unsqueeze(0)
        print(f"  {n:<12} len {len(s):>2}  logit {net(x).item():+.3f}  prob {torch.sigmoid(net(x)).item():.4f}")
