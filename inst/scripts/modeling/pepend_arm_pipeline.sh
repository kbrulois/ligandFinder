#!/bin/zsh
# One peptide-end "arm", end to end: extra channels -> trunks -> scans ->
# tracks -> evaluation -> plots -> pages -> per-position attribution (Kevin,
# 2026-10-24: "I want all this as a modifiable pipeline as we will be rerunning
# these trainings and visualizations repeatedly").
#
# AN ARM IS A CHANNEL SET, and it lives in ONE FILE: arms/<ARM>.sh, which says
# what the extra per-residue channels are, which curated channels to drop, how
# many channels the trunk should end up with, and how to build the two things
# that depend on the channel set (the parquet and the residue table). Everything
# else -- model names, scan npz, tracks, result CSVs, plots, page directory --
# derives from $ARM, so a new arm collides with nothing already on disk.
#
#   ./pepend_arm_pipeline.sh                            # the default arm, all stages
#   ARM=esmonly36 ./pepend_arm_pipeline.sh              # the ESM-C-only arm
#   STAGES=5,6 ARM=curated_wAAid ./pepend_arm_pipeline.sh    # re-evaluate and re-plot
#   STAGES=shap ./pepend_arm_pipeline.sh                # just the attribution
#
# TO ADD AN ARM: copy arms/curated_wAAid.sh, change PLM / DROP / N_CHAN_EXPECT
# and the two mk_ functions, and run. Nothing else in this directory changes.
#
# PARAMETERS (all have working defaults -- the bare command is the right command)
#   ARM       arm name; must have arms/$ARM.sh            curated_wAAid
#   THRESH    segment threshold for the evaluation        0.5
#   TOL       segment tolerance, in residues              4
#   PROCS     parallel jobs                               4
#   STAGES    comma list of numbers or names, or "all"    all
#   SHAP_ARMS which arms to attribute in stage 8          "$ARM curated"
#   CMP_ARMS  stage 6's comparison figures (viz_pipeline.sh): the arms this one
#             is drawn against, comma-separated; the LAST is the paired one
#                                                                 curated_AAswap
#   FIG_OUT   where those figures go                    ~/AF2_analysis/lf_viz_<today>
#   FIGS      0 = skip them; VIZ_STAGES = which; VIZ_SHAP=0 = no TensorFlow   1
#
# STAGES (number or name; both are accepted)
#   0 channels  build the arm's extra per-residue parquet (skipped if it exists)
#   1 trunks    train 5 folds x 2 termini                 (skipped per trunk)
#   2 residues  the arm's own residue table + ORDER CHECK (skipped if it exists)
#   2b groups   INPUT_SFX arms: own window groups + ROW CHECK (skipped per npz)
#   3 scans     full-proteome scans, 10 of them           (skipped per npz)
#   4 tracks    assemble the tracks rds                   (skipped if it exists)
#   4b endtable every scanned end, with its motif class and the EEC
#               expression block                         (skipped if it exists)
#   4c restable every RESIDUE: per-fold window scores, the page's pooled class
#               probabilities, the binary residue models and the residue db,
#               one CSV. ~1 h and a multi-GB file, so NOT part of "all":
#               name it, STAGES=restable                  (skipped if it exists)
#   5 eval     segment confusion/ROC, motif, anchor metrics  (always re-runs)
#   6 plots     threshold scan, motif table, metrics, and the comparison
#               figures against CMP_ARMS                   (always re-runs)
#   7 pages     per-gene scans, known-peptide pages, gallery (skipped per page)
#   8 shap      per-residue-position attribution + plots   (always re-runs)
#
# Stages 0-4 and 7 are resumable and skip finished work, so re-running after an
# interruption is cheap. 5, 6 and 8 are cheap and always re-run, which is what
# you want when only THRESH or TOL changed.
#
# WHY A SEPARATE RESIDUE TABLE PER ARM: lf_dcnn.scan.build_windows copies
# res.feat into a (k, seq_len, n_channels) array POSITIONALLY. A table of the
# wrong width raises; one of the right width in the wrong order scans silently
# against the wrong channels. Stage 2 runs check_resid_order.py, which compares
# the table against the trained trunk's own channel_names, name for name.
set -u
A2=~/AF2_analysis
. ${0:A:h:h}/lf_paths.sh          # W = the ligandFinder checkout (LF_SRC, or the one this sits in)
R="LC_ALL=en_US.UTF-8 /usr/local/bin/Rscript"
PY_PLM=~/.virtualenvs/lf-plm/bin/python
PY_TF=~/.virtualenvs/r-tensorflow/bin/python

export ARM=${ARM:-curated_wAAid}

## the arm file comes FIRST, because the segment threshold is a property of the
## arm (ESM-C's optimum is 0.65, the curated model's is nowhere near it) and
## belongs with the channel set, not in this script's defaults.
[[ -r $LF_MOD/arms/$ARM.sh ]] || {
  echo "no arm definition at arms/$ARM.sh; have:"; ls $LF_MOD/arms/*.sh 2>/dev/null | sed 's|.*/|  |'
  exit 1; }
source $LF_MOD/arms/$ARM.sh

export THRESH=${THRESH:-${THRESH_DEFAULT:-0.5}}
## an arm on its own training windows (INPUT_SFX) is evaluated on the never-seen
## set that is clean of ITS negatives too (cv5_unseen_ends<sfx>.csv), and every
## stage-5/6 file goes to its own directory so the shared lf_headcmp tables --
## scored on the full set -- are never overwritten with a different end set.
## UNSEEN_SFX=_padg on an OLD arm puts that arm on the same footing for a paired
## comparison.
export UNSEEN_SFX=${UNSEEN_SFX:-${INPUT_SFX:-}}
export HEADCMP=$A2/lf_headcmp${UNSEEN_SFX:+/unseen${UNSEEN_SFX}}
mkdir -p $HEADCMP
export TOL=${TOL:-4}
export PROCS=${PROCS:-4}
STAGES=${STAGES:-all}
THR_CUR=${THR_CUR:-0.2}      # the curated arm's chip threshold in the gallery index
TAG=_nomask_flatten_${ARM}
PAGES=$A2/pepend_pages_${ARM}
RESID=$A2/lf_pepend_residues_${ARM}.npz
SHAP_ARMS=${SHAP_ARMS:-"$ARM curated"}

## a stage runs if STAGES is "all", or names its number, or names its name
run() {
  [[ $STAGES == all ]] && return 0
  [[ ",$STAGES," == *",$1,"* ]] && return 0
  [[ ",$STAGES," == *",$2,"* ]]
}
say() { echo "[$(date '+%H:%M:%S')] $*" }

echo "=== PEPEND ARM PIPELINE  ARM=$ARM ($ARM_LABEL) ==="
echo "    THRESH=$THRESH TOL=$TOL PROCS=$PROCS STAGES=$STAGES"
echo "    channels : $N_CHAN_EXPECT expected"
echo "    plm      : $PLM"
echo "    tag      : $TAG"
echo "    eval     : $HEADCMP (never-seen set cv5_unseen_ends${UNSEEN_SFX}.csv)"
echo "    inputs   : lf_pepend_nn_input_cv5_f<k>${INPUT_SFX:-}.rds"
echo "    pages    : $PAGES"

# ---- 0. the arm's extra per-residue channels -------------------------------
if run 0 channels; then
  if [[ -s $PLM ]]; then say "stage 0: $(basename $PLM) exists, skipping"
  else
    say "stage 0: building $(basename $PLM)"
    mk_plm || { say "STAGE 0 FAILED"; exit 1; }
  fi
fi

# ---- 1. trunks -------------------------------------------------------------
if run 1 trunks; then
  say "stage 1: training trunks (resumable)"
  $LF_MOD/train_arm.sh || { say "STAGE 1 FAILED"; exit 1; }
  n=$(ls $A2/lf_pepend_run_[NC]_cv5_f*${TAG}.rds 2>/dev/null | wc -l | tr -d ' ')
  [[ $n -eq 10 ]] || { say "STAGE 1: only $n/10 trunks, stopping"; exit 1; }
fi

# ---- 2. residue table ------------------------------------------------------
if run 2 residues; then
  if [[ -s $RESID ]]; then say "stage 2: $(basename $RESID) exists, checking its order"
  else
    say "stage 2: building the arm's $N_CHAN_EXPECT-channel residue table"
    mk_resid || { say "STAGE 2 FAILED"; exit 1; }
  fi
  ## RESID_BASE (arm file): the curated table the arm's channels come from, when it
  ## is not the default lf_pepend_residues.npz (the v2 feature join, 2026-11-12)
  $PY_PLM $LF_RDB/check_resid_order.py --arm $ARM --plm $PLM --residues-npz $RESID \
    ${RESID_BASE:+--curated-npz=$RESID_BASE} \
    || { say "STAGE 2: residue table does not match the trunks"; exit 1; }
fi

# ---- 2b. window groups, for an arm on its own training windows -------------
## full_scan / scan_genes / shap_xgb_head take the xgb head's inner split from a
## groups npz that must be the run's own training windows row for row. Arms on
## the original cv5 inputs share the curated ones; an arm with INPUT_SFX (e.g.
## _padg) exports its own from the SAME inputs it trained on, with an explicit
## --out (10_9r's default would overwrite the shared unsuffixed file).
if [[ -n ${INPUT_SFX:-} ]] && run 2b groups; then
  say "stage 2b: window groups for inputs *${INPUT_SFX}"
  for k in 1 2 3 4 5; do for T in C N; do
    g=$A2/lf_pepend_window_groups_${T}_cv5_f${k}${INPUT_SFX}.npz
    [[ -s $g ]] && continue
    (cd $W && eval $R inst/scripts/modeling/10_9r_export_window_groups.R --term $T \
       --input $A2/lf_pepend_nn_input_cv5_f${k}${INPUT_SFX}.rds --out $g) >> $LF_RUN/pipe_groups_$ARM.log 2>&1 \
      || { say "STAGE 2b FAILED ($T f$k), see pipe_groups_$ARM.log"; exit 1; }
  done; done
  $PY_PLM - $A2 $TAG ${INPUT_SFX} <<'PY' || { say "STAGE 2b: groups do not match the trunks"; exit 1; }
import numpy as np, sys
A2, TAG, SFX = sys.argv[1:4]
bad = 0
for k in range(1, 6):
    for T in ("C", "N"):
        g = np.load(f"{A2}/lf_pepend_window_groups_{T}_cv5_f{k}{SFX}.npz", allow_pickle=True)
        z = np.load(f"{A2}/lf_pepend_run_{T}_cv5_f{k}{TAG}_isolated/in/arrays.npz")
        for s in ("train", "val", "all"):
            a = g[f"{T}__{s}__known"].astype("float32"); b = z[f"{T}__{s}__y_global"].reshape(-1).astype("float32")
            if a.shape != b.shape or not np.array_equal(a, b):
                bad += 1; print(f"  MISMATCH {T} f{k} {s}: groups {a.shape[0]} vs arrays {b.shape[0]}")
print("  groups: all 30 splits match the trunks row for row" if not bad else f"  {bad} splits MISMATCH")
sys.exit(1 if bad else 0)
PY
fi

# ---- 3. full scans ---------------------------------------------------------
if run 3 scans; then
  say "stage 3: full-proteome scans (resumable)"
  $LF_MOD/fullscan_arm.sh || { say "STAGE 3 FAILED"; exit 1; }
fi

# ---- 4. tracks -------------------------------------------------------------
if run 4 tracks; then
  say "stage 4: assembling the tracks rds"
  eval TAG=$TAG $R $LF_MOD/tracks_esmonly36.R || { say "STAGE 4 FAILED"; exit 1; }
fi

# ---- 4b. end table ---------------------------------------------------------
# One row per scanned anchor: the arm's all-50 score, the cleavage motif of
# EVERY end (dibasic / G + dibasic / monobasic / terminus / other) and the EEC
# expression block, which is attached HERE rather than by a later join.
if run 4b endtable; then
  ET=$A2/lf_pepend_end_table_$ARM.csv
  if [[ -s $ET && -z ${END_TABLE_FORCE:-} ]]; then
    say "stage 4b: $(basename $ET) exists, skipping (END_TABLE_FORCE=1 to rebuild)"
  else
    say "stage 4b: end table with motif classes and EEC expression"
    eval $R $LF_MOD/arm_end_table.R --arm $ARM > $LF_RUN/pipe_endtable_$ARM.log 2>&1 \
      || { say "  arm_end_table FAILED, see pipe_endtable_$ARM.log"; }
  fi
fi

# ---- 4c. residue table (opt-in) --------------------------------------------
# One row per precursor residue (3,056,424): the arm's window scores per fold,
# its all-50 class probabilities pooled over every covering window (the page's
# class tracks, for the whole proteome), the binary residue models and the
# residue db. The class pass scores 50 members x 3M windows per terminus, ~30
# min each, so "all" leaves it out.
if [[ $STAGES != all ]] && run 4c restable; then
  RT=$A2/lf_pepend_residue_table_$ARM.csv.gz
  if [[ -s $RT && -z ${RES_TABLE_FORCE:-} ]]; then
    say "stage 4c: $(basename $RT) exists, skipping (RES_TABLE_FORCE=1 to rebuild)"
  else
    say "stage 4c: per-residue class probabilities (both termini), then the residue table"
    $LF_MOD/residue_classes_arm.sh > $LF_RUN/pipe_resclasses_$ARM.log 2>&1 \
      || { say "STAGE 4c FAILED in residue_classes_arm.sh, see pipe_resclasses_$ARM.log"; exit 1; }
    eval $R $LF_MOD/arm_residue_table.R --arm $ARM > $LF_RUN/pipe_restable_$ARM.log 2>&1 \
      || { say "  arm_residue_table FAILED, see pipe_restable_$ARM.log"; }
  fi
fi

# ---- 5. evaluation ---------------------------------------------------------
if run 5 eval; then
  say "stage 5: segment confusion + ROC, by motif, and the anchor ranking metrics"
  eval ARM=_$ARM TOL=$TOL $R $LF_EVAL/segments_roc.R   > $LF_RUN/pipe_segroc_$ARM.log 2>&1 \
    || { say "  segments_roc FAILED, see pipe_segroc_$ARM.log"; }
  eval ARM=_$ARM TOL=$TOL THRESH=$THRESH $R $LF_EVAL/segments_motif.R > $LF_RUN/pipe_segmotif_$ARM.log 2>&1 \
    || { say "  segments_motif FAILED, see pipe_segmotif_$ARM.log"; }
  ## lf_headcmp/final_metrics.csv is ONE SHARED FILE keyed by the ARMS list:
  ## an arm left off a run DISAPPEARS from it. That has already happened once,
  ## when a sibling session re-ran metrics for its own arm and silently dropped
  ## another's rows. So the default is every arm that has a tracks rds on disk,
  ## not just this one. Override with METRIC_ARMS to narrow it deliberately.
  found=(flatten)
  for t in $A2/lf_pepend_cv5_tracks_C_flatten_*.rds(N); do
    a=${${t:t:r}#lf_pepend_cv5_tracks_C_flatten_}
    [[ -n $a ]] && found+=($a)
  done
  MARMS=${METRIC_ARMS:-${(j:,:)found}}
  say "  metrics arms: $MARMS"
  eval ARMS=$MARMS $R $LF_EVAL/metrics_final.R $LF_RUN > $LF_RUN/pipe_metrics_$ARM.log 2>&1 \
    || { say "  metrics_final FAILED, see pipe_metrics_$ARM.log"; }
  say "stage 5 done"
fi

# ---- 6. plots --------------------------------------------------------------
if run 6 plots; then
  say "stage 6: plots"
  O=$HEADCMP
  SUF=_${ARM}$([[ $TOL == 2 ]] && echo "" || echo "_tol$TOL")
  ## stage 6 plots whatever stage 5 wrote AT THE SAME THRESH/TOL. Check first and
  ## name the stage that produces each file, instead of letting the plot script
  ## raise FileNotFoundError on a path the reader has to decode.
  miss=0
  for f in $O/segment_confusion${SUF}.csv $O/segment_motif_T${THRESH}_${ARM}_tol${TOL}.csv; do
    [[ -s $f ]] || { say "  MISSING $(basename $f) -- run STAGES=5 at THRESH=$THRESH TOL=$TOL first"; miss=1 }
  done
  [[ $miss -eq 0 ]] || { say "stage 6: inputs missing, not plotting"; exit 1 }
  SUF=$SUF TOL=$TOL $PY_PLM $LF_VIZ/segments_roc_plot.py $O          >> $LF_RUN/pipe_plots_$ARM.log 2>&1
  ARM=_$ARM $PY_PLM $LF_VIZ/segments_motif_plot.py $THRESH $TOL      >> $LF_RUN/pipe_plots_$ARM.log 2>&1
  TRUNK=$ARM $PY_PLM $LF_VIZ/final_metrics_plot.py $O                >> $LF_RUN/pipe_plots_$ARM.log 2>&1
  ARMS=flatten,$ARM $PY_PLM $LF_VIZ/final_metrics_plot_trunks.py $O  >> $LF_RUN/pipe_plots_$ARM.log 2>&1
  ## ---- the comparison figures, by default (Kevin, 2026-11-13: "for all these
  ## plots, have it be default that it's produced" / "all these scripts should be
  ## part of a visualization pipeline"): viz_pipeline.sh, this arm against
  ## CMP_ARMS (default curated_AAswap, the site's model; the last is the paired
  ## one), on this arm's never-seen set, into FIG_OUT (default
  ## ~/AF2_analysis/lf_viz_<today>). FIGS=0 skips; VIZ_STAGES picks stages;
  ## VIZ_SHAP=0 plots saved attributions only, without running TensorFlow.
  if [[ ${FIGS:-1} != 0 ]]; then
    say "  comparison figures: $ARM against ${CMP_ARMS:-curated_AAswap} (viz_pipeline.sh)"
    ARMS=${CMP_ARMS:-curated_AAswap},$ARM UNSEEN_SETS=$UNSEEN_SFX HEADCMP=$O OUT=${FIG_OUT:-$A2/lf_viz_$(date +%Y%m%d)} \
      STAGES=${VIZ_STAGES:-all} SHAP_RUN=${VIZ_SHAP:-1} zsh $LF_VIZ/viz_pipeline.sh > $LF_RUN/pipe_figs_$ARM.log 2>&1 \
      || say "  viz_pipeline FAILED, see pipe_figs_$ARM.log"
  fi
  say "stage 6 done; see pipe_plots_$ARM.log"
fi

# ---- 7. pages --------------------------------------------------------------
if run 7 pages; then
  say "stage 7: per-gene scans, pages and the gallery index"
  $LF_MOD/cv5_post_esmonly36.sh > $LF_RUN/pipe_cv5post_$ARM.log 2>&1 \
    || { say "  cv5_post FAILED, see pipe_cv5post_$ARM.log"; exit 1; }
  $LF_VIZ/esm_pages.sh || { say "STAGE 7 FAILED"; exit 1; }
  ## the TP/FN gallery index needs end calls for BOTH arms, each at its own
  ## threshold. They are cheap next to the pages, so make them here rather than
  ## leaving the index to a manual step that gets forgotten.
  say "stage 7: end calls for both arms, then the TP/FN index"
  eval THRESH=$THR_CUR TOL=$TOL $R $LF_EVAL/end_calls.R              >> $LF_RUN/pipe_endcalls_$ARM.log 2>&1
  eval THRESH=$THRESH ARM=_$ARM TOL=$TOL $R $LF_EVAL/end_calls.R     >> $LF_RUN/pipe_endcalls_$ARM.log 2>&1
  ## the index is PACKAGE code now (R/gallery_tpfn.R + inst/scripts/
  ## make_tpfn_index.R); an arm is an lf_tpfn_arm() entry in
  ## lf_tpfn_default_arms(), so adding one does not touch this pipeline.
  eval $R $W/inst/scripts/visualization/make_tpfn_index.R --dir $PAGES --tol $TOL \
       --blurb $LF_RUN/final_blurb.html --footer $LF_RUN/final_footer.html \
    >> $LF_RUN/pipe_index_$ARM.log 2>&1 || say "  make_tpfn_index FAILED, see pipe_index_$ARM.log"
fi

# ---- 8. per-residue-position attribution -----------------------------------
if run 8 shap; then
  say "stage 8: per-position attribution for: $SHAP_ARMS"
  ## expected gradients on the trunk's logit -- the Shapley value of each
  ## (position, channel) cell with the arm's own candidate pool as the
  ## background. "curated" means the baseline arm, whose suffix is empty.
  for A in ${=SHAP_ARMS}; do
    [[ $A == curated ]] && AA="" || AA=$A
    say "  attributing arm '${AA:-curated}'"
    ## the flatten head reads the window, so it gets per-POSITION attribution;
    ## the xgb head reads 48 pooled summaries of the trunk surface, so it gets
    ## exact TreeSHAP over those, four of which are positional regions. Both,
    ## because the comparison the user asked for covers both heads.
    $PY_TF $LF_EVAL/shap_positions.py --arm "$AA" >> $LF_RUN/pipe_shap_$ARM.log 2>&1 \
      || { say "  shap_positions FAILED for '${AA:-curated}', see pipe_shap_$ARM.log"; }
    $PY_TF $LF_EVAL/shap_xgb_head.py  --arm "$AA" >> $LF_RUN/pipe_shap_$ARM.log 2>&1 \
      || { say "  shap_xgb_head FAILED for '${AA:-curated}', see pipe_shap_$ARM.log"; }
  done
  $PY_PLM $LF_VIZ/shap_positions_plot.py $A2/lf_headcmp ${=SHAP_ARMS} \
    >> $LF_RUN/pipe_shap_$ARM.log 2>&1 || say "  shap plot FAILED, see pipe_shap_$ARM.log"
  say "stage 8 done; see pipe_shap_$ARM.log"
fi

say "=== PIPELINE DONE  ARM=$ARM ==="
echo "    trunks : $(ls $A2/lf_pepend_run_[NC]_cv5_f*${TAG}.rds 2>/dev/null | wc -l | tr -d ' ')/10"
echo "    scans  : $(ls $A2/lf_winxgb_fullscan_[NC]_cv5_f*${TAG}.npz 2>/dev/null | wc -l | tr -d ' ')/10"
echo "    pages  : $(ls $PAGES/*.html 2>/dev/null | grep -vc index.html)"
echo "    results: $HEADCMP/segment_*_${ARM}_tol${TOL}.csv"
echo "    shap   : $A2/lf_headcmp/shap_position_${ARM}.csv"
