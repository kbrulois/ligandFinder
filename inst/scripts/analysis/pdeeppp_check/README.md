# pdeeppp_check/

**Asked (2026-10-23).** Can PDeepPP (arXiv 2502.15610,
github.com/fondress/PDeepPP) score our candidate peptides, and does its `neuro`
head agree with our known peptides?

The scripts ran with their working directory at `~/AF2_analysis/pdeeppp_run`,
next to `neuro.pth` and `ligand_list_peptides.csv`. They use the venv
`~/.virtualenvs/pdeeppp` (torch, fair-esm, openpyxl) and the PDeepPP clone in
`~/AF2_analysis/pdeeppp_ext/PDeepPP`. The weights come from HuggingFace
`fondress/PDeepPP`.

| script | what it checks |
|---|---|
| `smoke.py` | the checkpoint loads and runs: `PredictModule(1280, 128)` on ESM-2 650M layer 33, BOS/EOS stripped |
| `padtest.py` | native length vs zero-padding to 100 residues (their training length) |
| `testset.py` | their own held-out `neuro` test set: ROC AUC and AP, as-is and sign-flipped |
| `bench.py` | throughput on MPS at batch 32 and 64, to estimate the time for every candidate |
| `score_known.py` | the ligand-list peptides, and whether each is in PDeepPP's train/test data and with which label → `ligand_list_pdeeppp_neuro.csv` |

**Found.**
- **The model works when the input is padded to 100 residues.** On PDeepPP's own
  held-out `neuro` test set the ROC AUC is 0.962, with the correct sign. The released
  weights behave as if `esm_ratio = 1.0`, so the random embedding blend in their
  `file_storing.py` is a no-op.
- **Its labels are not our biology.**
  - Their `neuro` negative class contains oxytocin, vasopressin, FMRFamide peptides
    and an insulin B-chain.
  - All 43 ligand-list peptides that appear in their data are labelled 0 (ACTH,
    SRIF-28, [Leu]enkephalin, ghrelin, amylin, apelin-36, big-dynorphin, CRH, ...).
  - On our own ground truth the head ranks real ligands backwards (AUC 0.21), behaving
    like a length cut near 29 aa.
- **So a high `neuro` score means "unlike our known peptides".** Check label overlap
  with the ligand list before trusting any PDeepPP task.

The candidate scorer, `modeling/candidate_pdeeppp_score.py`, came out of this check.
It is stage 4b of `candidate_pipeline.sh` and is off by default (`WITH_PDEEPPP=1`).
It is kept only so that this finding stays checkable.
