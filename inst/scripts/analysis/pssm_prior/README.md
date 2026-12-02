# pssm_prior/

**Asked (Kevin, 2026-11-13).** Does a fixed motif matrix (a PSSM of peptide-end
windows), added after the fact to the msa arm's full-proteome end scores, help?

    combined = logit(CNN) + lambda * window score

There is no retraining and no TensorFlow. The msa arm barely uses the cleavage
motif, because its motif-matched negatives cancel it. The question was whether a
fixed matrix still adds the context residues around a real end.

**Script.** `arm_compare_pssm_prior.R` (PR kbrulois/ligandFinder#42). It takes about
5 minutes:

    LF_SRC=<checkout> LC_ALL=en_US.UTF-8 RETICULATE_PYTHON=~/.virtualenvs/lf-plm/bin/python \
      Rscript arm_compare_pssm_prior.R

The never-seen tables come from `UNSEEN_DIR`, which defaults to `$LF_RUN`.

**Design.**
- **Sites.** UniProt peptide and propeptide ends, plus the ligand list's ends. Removed
  from these: the cross-validated knowns, every never-seen end, and every site in their
  genes or precursors. The ligand list adds no sites. That leaves N 490 sites
  (109 peptide, 381 propeptide) and C 475 (94 and 381).
- **Matrices.** log2((obs + 2) / (exp + 2)) over offsets -7..+28 (N) and -27..+8 (C).
  There are two site sets (all ends, or peptide ends only) and two backgrounds (the
  mature secretome, or msa's train-split negatives).
- **lambda.** For each fold, lambda is fit on the other four folds' validation ends
  (leave one fold out). The never-seen ends use the lambda fit on all five folds.
- **Ranking.** `rank_std` and `rank_ho`, as in
  `visualization/arm_compare_scan_tables.R`.

**Found.**
- **No context gain.** Against the matched negatives, the motif cancels and only
  context is left. lambda comes out at 0–0.02 on C and at most 0.10 on N, and no
  never-seen median moves by more than 5%.
- **The matrix as pinned (peptide + propeptide sites) does nothing on C.** lambda is 0
  on every fold, because the propeptide ends teach the wrong side of the cut.
- **Peptide sites against the secretome helps, as a motif prior.**
  - Geometric-mean rank improves by a factor of 0.76–0.93 on every set, mostly at
    dibasic and G + dibasic ends.
  - The cost: basic-site anchors among the top 1,000 held-out non-ends rise from 17% to
    34% (N) and from 25% to 34% (C). These are the hard negatives that msa's training
    learned to discount. It is the same trade as the October dibasic prior
    (`cleavage_motifs/`).
- **motifind** has a better median than curated_AAswap on every set.

The full table is in the PR description.

**Outputs.** Written to `~/AF2_analysis/lf_viz_20261113/`: `pssm_prior_summary.csv`,
`pssm_prior_fp_motif.csv`, `pssm_prior_*.png`, and `pssm_prior_data/`.
