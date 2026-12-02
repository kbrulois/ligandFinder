import sys, torch, esm
sys.path.insert(0, "/Users/kbrulois/AF2_analysis/pdeeppp_ext/PDeepPP/train_test/util")
from model import PredictModule
dev = torch.device("mps" if torch.backends.mps.is_available() else "cpu")
m, alpha = esm.pretrained.esm2_t33_650M_UR50D(); m = m.to(dev).eval()
bc = alpha.get_batch_converter()
net = PredictModule(1280, 128).to(dev)
net.load_state_dict(torch.load("neuro.pth", map_location="cpu", weights_only=False).get("model_state_dict"))
net.eval()
seqs = [("oxytocin","CYIQNCPLG"), ("vasopressin","CYFQNCPRG"), ("NPY","YPSKPDNPGEDAPAEDMARYYSALRHYINLITRQRY"),
        ("endothelin2","CSCSSWLDKECVYFCHLDIIW"), ("polyA","AAAAAAAAAAAAAAA"), ("polyG","GGGGGGGGGGGGGGG")]
with torch.no_grad():
    _,_,tok = bc(seqs); tok = tok.to(dev)
    rep = m(tok, repr_layers=[33])["representations"][33]
    for PAD in (None, 100):
        print(f"\n--- padded to {PAD if PAD else 'none (native length)'} ---")
        for i,(n,s) in enumerate(seqs):
            x = rep[i, 1:len(s)+1]
            if PAD:
                x = torch.cat([x, torch.zeros(PAD-len(s), 1280, device=dev)]) if len(s) < PAD else x[:PAD]
            x = x.unsqueeze(0)
            lg = net(x).item()
            print(f"  {n:<12} len {len(s):>2}  logit {lg:+10.3f}  prob {torch.sigmoid(torch.tensor(lg)).item():.4f}")
