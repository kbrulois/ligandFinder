#!/bin/zsh
# Per-residue class probabilities of one ARM over the whole secretome (Kevin,
# 2026-12-11): the page's "windows, class probability" tracks for every
# precursor, from the arm's all-50 ensemble (its five fold runs pooled), both
# termini. lf_winxgb.residue_classes documents the pooling; it is the page's
# lf_track_pool_residues, checked against it to 3e-8.
#
#   ARM=msa_gap ./residue_classes_arm.sh        -> both termini, in parallel
#   ARM=msa_gap ./residue_classes_arm.sh C      -> one terminus
#   RC_FORCE=1 ...                              -> redo an existing npz
#
# ~30 min per terminus (50 members x 2,980,852 windows). Output:
#   ~/AF2_analysis/lf_pepend_residue_classes_<T>_<ARM>.npz
# which arm_residue_table.R reads. Logs: $LF_RUN/rc_<ARM>_<T>.log
set -u
. ${0:A:h:h}/lf_paths.sh          # W = the ligandFinder checkout (LF_SRC, or the one this sits in)
A2=~/AF2_analysis
PY_TF=~/.virtualenvs/r-tensorflow/bin/python
export ARM=${ARM:-msa_gap}
TAG=_nomask_flatten_${ARM}
RESID=${RESID:-$A2/lf_pepend_residues_${ARM}.npz}
[[ -s $RESID ]] || { echo "MISSING $(basename $RESID) -- stage 2 of pepend_arm_pipeline.sh makes it"; exit 1; }

one() {
  local T=$1
  local OUT=$A2/lf_pepend_residue_classes_${T}_${ARM}.npz
  [[ -s $OUT && -z ${RC_FORCE:-} ]] && { echo "$T: $(basename $OUT) exists (RC_FORCE=1 to redo)"; return 0; }
  local runs=() k
  for k in 1 2 3 4 5; do
    runs+=$A2/lf_pepend_run_${T}_cv5_f${k}${TAG}.rds
    [[ -d ${runs[-1]:r}_isolated ]] || { echo "$T: no members at $(basename ${runs[-1]:r})_isolated"; return 1; }
  done
  local LOG=$LF_RUN/rc_${ARM}_${T}.log
  echo "### $T start $(date '+%F %H:%M:%S')" > $LOG
  ## run from the checkout's inst/python so its lf_dcnn is the one imported, not
  ## an installed ligandFinder's
  (cd $W/inst/python && $PY_TF -m lf_winxgb.residue_classes --term $T --runs $runs \
     --residues-npz $RESID --out $OUT) >> $LOG 2>&1
  local rc=$?
  echo "### $T rc=$rc $(date '+%F %H:%M:%S')" >> $LOG
  echo "$T rc=$rc  (log $LOG)"
  return $rc
}

if [[ $# -gt 0 ]]; then one $1; exit $?; fi
echo "RESIDUE CLASSES arm=$ARM start $(date '+%F %H:%M:%S')"
one N & pN=$!
one C & pC=$!
wait $pN; rN=$?
wait $pC; rC=$?
echo "RESIDUE CLASSES arm=$ARM done $(date '+%F %H:%M:%S')  N rc=$rN C rc=$rC"
exit $(( rN || rC ))
