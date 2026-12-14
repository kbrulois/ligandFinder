#!/usr/bin/env Rscript
## ---- every residue of every precursor: model scores + the residue db, one CSV ----
## Kevin, 2026-12-11: "global export of per-residue data as a csv" -- one row per
## precursor residue (gene x residue), a few hundred columns:
##
##   window scores      <T>_win_<head>_f1..f5, _all50, _sd_fold      (T = N, C)
##     The arm's full-proteome scan (stage 4 tracks): the mean of each fold's 10
##     members, the all-50 mean and the spread of the five fold means, for both
##     heads -- `cnn` (the CNN linear/flatten head) and `xgb_pm` (the per-member
##     xgb window head). A residue's value is the window ANCHORED on it: the
##     peptide's last residue for C, its first for N. Mature residues only.
##   class probabilities <T>_cls_<class>, _sd, <T>_cls_n_win
##     The page's "windows, class probability" track: the all-50 per-index
##     softmax, members averaged first, then mean and sd across every window
##     covering the residue (lf_winxgb.residue_classes; residue_classes_arm.sh
##     makes the npz). Every class the trunk outputs, under its own identifier.
##   binary per-residue models  bin_<target>_<mlp|xgb>, _sd, label_<target>
##     The window-free MLP and xgboost (lf_resid) for pep_pocket, pep_other,
##     ct_context, nt_context, as the page draws them (lf_resid_preds_v2.npz),
##     with the labels they were trained on and their train / val flags.
##   motif, known ends  <T>_motif, <T>_known_peps, <T>_cv_fold
##     lf_pepend_motif_vec at the residue as an anchor ("G + dibasic" IS the
##     amidation class); the docked known ends from lf_pepend_cv5_knowns_<T>.csv.
##   arm channels       plm_* channels of the arm's residue table that are not
##     in the residue db (plm_cons_msa, the MSA conservation, for the msa arms);
##     the plm_AA_* one-hot is left out, it is `AA`.
##   residue db         every per-residue column of secretome_aa (UniProt, DSSP,
##     AlphaMissense, Aminode conservation and species alignment, annotations),
##     placed at its UniProt position with lf_af_to_uniprot -- the 2026-11-12 v2
##     join (an AlphaFold model on another sequence would otherwise shift it).
##     Rows past the first AlphaFold fragment, or outside a model built on
##     another isoform, have no index; where a precursor's rows spell UniProt
##     from residue 1 they are placed by row order (75 precursors, e.g. MUC16,
##     APOB, VEGFA), and `db_index` stays NA.
##     Left out: one-hot copies (AA_*, SS_*, minAA_*, maxAA_*, DB_Dibasic,
##     SV_*), the +/-4 lag/lead copies, the _s6 smoothings, the retired
##     db-anchored model's scores (chem_* / pep_* nn and xgb) and the
##     whole-sequence strings. The 20 AlphaMissense substitution scores, named
##     by the substituted letter in the db (A, C, D, ...), are afm_A, afm_C, ...
##     here, so they cannot be read as a terminus or a residue.
##
## ROWS: the residue table's universe -- all 3,056,424 residues of the 5,616
## precursors, signal peptides included, in lf_resid_labels.npz order. The
## residue db has 1.84M rows (extracellular residues); a residue it lacks,
## whose db row has no position (the 50 giant precursors placed neither by
## index nor by order), or whose letter disagrees with the UniProt sequence
## (~0.1%, the join rule 10_7 uses), has in_db FALSE and NA db columns. Model scores are written to 6 significant digits (they are float32).
##
##   Rscript inst/scripts/modeling/arm_residue_table.R --arm msa_gap
##   ... --genes NPY,AGT,VEGFA --out /tmp/x.csv.gz      # a quick check
##   ... --plain                                        # also an uncompressed .csv
##
## Output: ~/AF2_analysis/lf_pepend_residue_table_<arm>.csv.gz
## ------------------------------------------------------------------------------

suppressMessages({ library(data.table); library(dplyr); library(tibble) })
setDTthreads(0L)

.args <- commandArgs(trailingOnly = TRUE)
.opt  <- function(flag, default) {
  i <- match(flag, .args); if (is.na(i) || i == length(.args)) default else .args[[i + 1L]]
}
.flag <- function(f) f %in% .args

A2 <- path.expand("~/AF2_analysis")
.lf_here <- c(dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))), getwd())[1]
source(file.path(.lf_here, "..", "lf_paths.R"))
source(lf_src("R/pepend_windows.R"))                 # lf_pepend_motif_vec
source(lf_src("R/residue_mapping.R"))                # map_table, lf_af_to_uniprot
source(lf_src("inst/scripts/modeling/arm_vars.R"))   # arm_var -> ARM_LABEL

ARM   <- .opt("--arm", Sys.getenv("ARM", "msa_gap"))
arm_b <- sub("^_", "", ARM)
arm_s <- if (!nzchar(arm_b) || arm_b == "curated") "" else paste0("_", arm_b)
P <- function(flag, default) path.expand(.opt(flag, default))
resid_npz <- P("--residues-npz", file.path(A2, sprintf("lf_pepend_residues%s.npz", arm_s)))
labels_p  <- P("--labels",       file.path(A2, "lf_resid_labels.npz"))
binary_p  <- P("--resid",        file.path(A2, "lf_resid_preds_v2.npz"))
cache_p   <- P("--feature-cache", file.path(A2, "lf_pepend_residue_cache_v2.rds"))
aa_p      <- P("--secretome-aa", "~/peptide_alg/build_residue_db/processed/secretome_aa.rds")
config_p  <- P("--config", file.path(A2, sprintf("lf_pepend_run_C_cv5_f1_nomask_flatten%s_isolated/in/config.json", arm_s)))
cls_tmpl  <- .opt("--classes", file.path(A2, sprintf("lf_pepend_residue_classes_%%s%s.npz", arm_s)))
trk_tmpl  <- .opt("--tracks",  file.path(A2, sprintf("lf_pepend_cv5_tracks_%%s_flatten%s.rds", arm_s)))
kn_tmpl   <- .opt("--knowns",  file.path(A2, "lf_pepend_cv5_knowns_%s.csv"))
out_p     <- P("--out", file.path(A2, sprintf("lf_pepend_residue_table%s.csv.gz", arm_s)))
genes     <- Filter(nzchar, strsplit(.opt("--genes", ""), ",")[[1]])
SIG       <- 6L

say <- function(...) message(sprintf(...))
say("arm %s%s -> %s", if (nzchar(arm_s)) arm_b else "curated",
    if (nzchar(arm_var(arm_b, "ARM_LABEL"))) sprintf(" (%s)", arm_var(arm_b, "ARM_LABEL")) else "", out_p)
need <- c(resid_npz, labels_p, binary_p, cache_p, aa_p, config_p,
          sprintf(cls_tmpl, c("N", "C")), sprintf(trk_tmpl, c("N", "C")))
if (any(!file.exists(need)))
  stop("missing input(s):\n  ", paste(need[!file.exists(need)], collapse = "\n  "),
       "\n  the class npz: ARM=", arm_b, " inst/scripts/modeling/residue_classes_arm.sh", call. = FALSE)

reticulate::use_virtualenv("~/.virtualenvs/r-tensorflow", required = TRUE)
np <- reticulate::import("numpy", convert = FALSE)
npz <- function(p) np$load(p, allow_pickle = FALSE)
npg <- function(z, k) reticulate::py_to_r(z$`__getitem__`(k))
## float32 scores to SIG significant digits; NaN (no covering window) is NA, so
## every missing value is an empty field in the CSV
sig <- function(x) { x <- signif(as.numeric(x), SIG); x[is.nan(x)] <- NA_real_; x }

## ---- 1. the universe: every residue of every precursor, in the table's order ----
lz   <- npz(labels_p)
acc5 <- as.character(npg(lz, "accession")); gen5 <- as.character(npg(lz, "gene"))
pidx <- as.integer(npg(lz, "prot_idx")) + 1L
resno <- as.integer(npg(lz, "resno"))
n_res <- length(resno)
dt <- data.table(gene = gen5[pidx], accession = acc5[pidx], residue = resno)

fc <- readRDS(cache_p)
prec <- as.data.table(fc$prec)[, .(accession, seq, n_prot, c_prot)]; rm(fc); invisible(gc())
prec <- prec[match(acc5, prec$accession)]
if (anyNA(prec$accession)) stop(sum(is.na(prec$accession)), " precursor(s) absent from ", cache_p, call. = FALSE)
rz <- npz(resid_npz)
off <- as.integer(npg(rz, "offset"))
if (!identical(off, c(0L, cumsum(nchar(prec$seq))[-length(off)])) ||
    !identical(as.integer(npg(rz, "n_prot")), as.integer(prec$n_prot)) ||
    !identical(as.integer(npg(rz, "c_prot")), as.integer(prec$c_prot)) ||
    !identical(pidx, rep(seq_along(acc5), nchar(prec$seq))) ||
    !identical(resno, unlist(lapply(nchar(prec$seq), seq_len))))
  stop("the residue table, its labels and the feature cache disagree on the precursors", call. = FALSE)
dt[, `:=`(AA = unlist(strsplit(prec$seq, "", fixed = TRUE)), length = nchar(prec$seq)[pidx],
          n_prot = as.integer(prec$n_prot)[pidx], c_prot = as.integer(prec$c_prot)[pidx])]
dt[, mature := residue >= n_prot & residue <= c_prot]
say("%s residues of %d precursors (%s mature)", format(n_res, big.mark = ","), length(acc5),
    format(sum(dt$mature), big.mark = ","))

sel <- if (length(genes)) which(dt$gene %in% genes) else seq_len(n_res)
if (length(genes)) {
  if (!length(sel)) stop("none of --genes is a precursor gene", call. = FALSE)
  say("--genes: %d of %d genes, %s rows", uniqueN(dt$gene[sel]), length(genes), format(length(sel), big.mark = ","))
}
dt <- dt[sel]
prec <- prec[acc5 %in% dt$accession]

## ---- 2. the residue db, placed at its UniProt position ------------------------
## FIRST, while dt is still small: secretome_aa is ~13 GB in memory, and only
## the kept, placed rows (`db`) outlive this block.
say("reading %s (~1 min) ...", aa_p)
sa <- readRDS(aa_p)
nm <- names(sa)
drop_why <- list(
  `one-hot copies`  = grep("^(AA|SS|minAA|maxAA)_.|^DB_Dibasic$|^SV_", nm, value = TRUE),
  `lag/lead copies` = grep("_(lag|lead)[0-9]+$", nm, value = TRUE),
  `_s6 smoothings`  = grep("_s6$", nm, value = TRUE),
  `retired model`   = grep("^(chem|pep)_(nn|xgb)", nm, value = TRUE),
  `sequences`       = c("sequence_uni", "sequence_ami", "sequence_dssp", "sequence_afm", "files"),
  `matrix columns`  = nm[vapply(sa, is.matrix, TRUE)],
  `all NA`          = nm[vapply(sa, function(v) !is.matrix(v) && all(is.na(v)), TRUE)])
for (w in names(drop_why)) say("  db columns dropped, %s: %d", w, length(intersect(drop_why[[w]], nm)))
keep <- setdiff(nm, c(unlist(drop_why), "accession", "AA", "gene"))
first <- !duplicated(sa$accession)
dssp_seq <- setNames(sa$sequence_dssp[first], sa$accession[first])
uni_seq  <- setNames(sa$sequence_uni[first],  sa$accession[first])
fname    <- setNames(sa$full_name[first],     sa$accession[first])
## names() on a few conservation columns would ride along into data.table;
## strip attributes only where there are any, so the rest are not copied
db <- as.data.table(lapply(sa[, c("accession", "AA", keep)],
                           function(v) { if (!is.null(attributes(v))) attributes(v) <- NULL; v }))
rm(sa); invisible(gc())
say("  db columns kept: %d (of %d)", length(keep), length(nm))

n0 <- nrow(db)
db <- db[accession %in% dt$accession]
remap <- names(dssp_seq)[names(dssp_seq) %in% dt$accession & !is.na(dssp_seq) & nzchar(dssp_seq) &
                         !is.na(uni_seq) & dssp_seq != uni_seq]
af_to_uni <- setNames(lapply(remap, function(a) lf_af_to_uniprot(dssp_seq[[a]], uni_seq[[a]])), remap)
db[, residue := index]
db[accession %in% remap, residue := af_to_uni[[accession[1]]][index], by = accession]
## Some db rows have no index: past the first AlphaFold fragment (residue
## 1400) of the giant precursors (MUC16, APOB, ...), or outside an AlphaFold
## model built on another isoform (VEGFA). They still carry afm and
## conservation. Where a precursor's rows, in table order, spell its UniProt
## sequence from residue 1, row k IS residue k, so its rows are placed by row
## order -- if every indexed row already maps (by its AlphaFold index) to its
## own row number, the check that the two agree. Three precursors have no
## AlphaFold sequence to map their index by (COL18A1 A0AAG2UXZ5, OTOA
## A0AAG2TCD0, IGHV3OR15-7): their raw index puts the UniProt letter right on
## 0-10% of rows, row order on all of them, so all their rows go by row order.
## Precursors whose rows skip TM / intracellular residues do not spell UniProt;
## their order says nothing, and their unindexed rows stay unplaced.
has_af <- !is.na(dssp_seq) & nzchar(dssp_seq)
db[, k := seq_len(.N), by = accession]
by_ord <- db[, .(n_na = sum(is.na(index)), n_idx = sum(!is.na(index)),
                 at_k = all(is.na(index) | (!is.na(residue) & residue == k)),
                 spell = paste(AA, collapse = "")), by = accession][n_na > 0L]
by_ord[, af := has_af[accession]]
by_ord[, ok := (at_k | !af) & spell == substr(uni_seq[accession], 1L, nchar(spell))]
db[accession %in% by_ord[ok == TRUE]$accession, residue := k]
say("  %d precursors have %s rows with no AlphaFold index; %d spell UniProt from residue 1, so %s such rows are placed by row order (%d have no AlphaFold model at all; the %s indexed rows of the %d with no AlphaFold sequence to map them by go by row order too)",
    nrow(by_ord), format(sum(by_ord$n_na), big.mark = ","), sum(by_ord$ok),
    format(sum(by_ord[ok == TRUE]$n_na), big.mark = ","), sum(by_ord$ok & by_ord$n_idx == 0L),
    format(sum(by_ord[ok == TRUE & !af]$n_idx), big.mark = ","),
    sum(by_ord$ok & !by_ord$af & by_ord$n_idx > 0L))
db[dt, on = .(accession, residue), uni_AA := i.AA]
n1 <- nrow(db)
db <- db[!is.na(residue) & !is.na(uni_AA) & AA == uni_AA]
n2 <- nrow(db)
db <- unique(db, by = c("accession", "residue"))
db[, c("AA", "uni_AA", "k") := NULL]
say("residue db: %s rows; %s on these precursors; %s dropped (no UniProt position, or a different letter); %s duplicates; %s placed (%d precursors remapped from their AlphaFold index)",
    format(n0, big.mark = ","), format(n1, big.mark = ","), format(n1 - n2, big.mark = ","),
    format(n2 - nrow(db), big.mark = ","), format(nrow(db), big.mark = ","), length(remap))
invisible(gc())

## ---- 3. the arm's residue table: row alignment, and its extra channels ----------
chan <- as.character(jsonlite::fromJSON(config_p)$channel_names)
feat <- npg(rz, "feat")
if (ncol(feat) != length(chan)) stop(basename(resid_npz), " has ", ncol(feat), " channels, the trunk ", length(chan), call. = FALSE)
colnames(feat) <- chan
oh <- grep("^plm_AA_", chan, value = TRUE)
if (length(oh)) {
  L <- sub("^plm_AA_", "", oh)[max.col(feat[sel, oh, drop = FALSE], ties.method = "first")]
  bad <- sum(L != dt$AA & dt$AA %in% sub("^plm_AA_", "", oh))
  say("row alignment: the table's AA one-hot vs the UniProt letter, %d mismatches", bad)
  if (bad) stop("the arm's residue table is not in the universe's row order", call. = FALSE)
}
ext <- setdiff(grep("^plm_", chan, value = TRUE), oh)
for (cn in ext) set(dt, j = cn, value = sig(feat[sel, cn]))
say("arm channels kept: %s", if (length(ext)) paste(ext, collapse = ", ") else "none")
rm(feat); invisible(gc())

## ---- 4. window scores, per fold and all 50, both heads -------------------------
for (tm in c("N", "C")) {
  b <- as.data.table(readRDS(sprintf(trk_tmpl, tm)))
  setnames(b, "anchor", "residue")
  i <- b[dt, on = .(accession, residue), which = TRUE]          # row of b for each dt row
  for (hd in c("cnn", "xgb_pm")) {
    fk <- paste0(hd, "__f", 1:5)
    for (k in 1:5) set(dt, j = sprintf("%s_win_%s_f%d", tm, hd, k), value = sig(b[[fk[k]]][i]))
    set(dt, j = sprintf("%s_win_%s_all50", tm, hd), value = sig(b[[paste0(hd, "__all50")]][i]))
    M <- as.matrix(b[i, ..fk])
    set(dt, j = sprintf("%s_win_%s_sd_fold", tm, hd),
        value = sig(sqrt(rowSums((M - rowMeans(M))^2) / 4)))
  }
  cov <- sum(!is.na(i))
  say("%s window scores: %s of %s mature residues  <-  %s", tm, format(cov, big.mark = ","),
      format(sum(dt$mature), big.mark = ","), basename(sprintf(trk_tmpl, tm)))
  if (cov != sum(dt$mature) || any(is.na(i[dt$mature]))) stop("the tracks do not cover the mature residues", call. = FALSE)

  ## ---- 5. class probabilities pooled over windows, same terminus --------------
  z <- npz(sprintf(cls_tmpl, tm))
  pin <- as.character(npg(z, "pi_names"))
  M <- npg(z, "mean"); S <- npg(z, "sd"); nw <- as.integer(npg(z, "n_win"))
  if (nrow(M) != n_res) stop(basename(sprintf(cls_tmpl, tm)), " is not over this residue table", call. = FALSE)
  for (k in seq_along(pin)) {
    set(dt, j = sprintf("%s_cls_%s", tm, pin[k]),    value = sig(M[sel, k]))
    set(dt, j = sprintf("%s_cls_%s_sd", tm, pin[k]), value = sig(S[sel, k]))
  }
  set(dt, j = sprintf("%s_cls_n_win", tm), value = nw[sel])
  ## the same forward pass scored every window: its global head IS the scan's
  q <- data.table(accession = acc5[as.integer(npg(z, "prot_idx")) + 1L],
                  residue = as.integer(npg(z, "anchor")), cnn = as.numeric(npg(z, "cnn")))
  q[b, on = .(accession, residue), trk := i.cnn__all50]
  dv <- max(abs(q$cnn - q$trk))
  say("%s classes %s: %s residues covered; the pass's window score vs the scan's cnn__all50, max |diff| %.1e over %s anchors (%s members)",
      tm, paste(pin, collapse = " "), format(sum(nw[sel] > 0), big.mark = ","), dv,
      format(nrow(q), big.mark = ","), as.character(npg(z, "n_members")))
  if (!is.finite(dv) || dv > 1e-4) stop("the class pass did not score the scan's windows", call. = FALSE)
  rm(b, M, S, q); invisible(gc())

  ## ---- 6. motif of every mature residue as an anchor; the known ends ----------
  mc <- sprintf("%s_motif", tm)
  dt[(mature), (mc) := lf_pepend_motif_vec(prec$seq[match(accession[1], prec$accession)], tm,
                                            residue, n_prot[1]), by = accession]
  kn <- fread(sprintf(kn_tmpl, tm), na.strings = "")
  kn <- unique(kn[, .(accession, residue = as.integer(anchor), peps, fold = as.integer(fold))],
               by = c("accession", "residue"))
  i <- kn[dt, on = .(accession, residue), which = TRUE]
  set(dt, j = sprintf("%s_known_peps", tm), value = kn$peps[i])
  set(dt, j = sprintf("%s_cv_fold", tm),    value = kn$fold[i])
  say("%s known ends marked: %d", tm, sum(!is.na(i)))
}

## ---- 7. the window-free binary residue models ----------------------------------
bz <- npz(binary_p)
if (!identical(as.integer(npg(bz, "prot_idx")) + 1L, pidx) || !identical(as.integer(npg(bz, "resno")), resno))
  stop(basename(binary_p), " is not in the residue table's row order", call. = FALSE)
for (tg in c("pep_pocket", "pep_other", "ct_context", "nt_context")) {
  for (md in c("xgb", "mlp")) {
    k <- sprintf("%s__%s", tg, md)
    set(dt, j = sprintf("bin_%s_%s", tg, md),    value = sig(npg(bz, k)[sel]))
    set(dt, j = sprintf("bin_%s_%s_sd", tg, md), value = sig(npg(bz, paste0(k, "__sd"))[sel]))
  }
  set(dt, j = sprintf("label_%s", tg), value = as.integer(npg(bz, paste0("y_", tg)))[sel])
}
set(dt, j = "bin_in_train", value = as.integer(npg(bz, "in_train"))[sel])
set(dt, j = "bin_in_val",   value = as.integer(npg(bz, "in_val"))[sel])
say("binary residue models: 4 targets x xgb/mlp  <-  %s", basename(binary_p))

## ---- 8. attach the residue db -----------------------------------------------------
i <- db[dt, on = .(accession, residue), which = TRUE]
dt[, in_db := !is.na(i)]
set(dt, j = "db_index", value = db$index[i])
## the protein's name on every residue of it, from the db's first row of it
dt[, full_name := unname(fname[accession])]
afm <- c("A", "C", "D", "E", "F", "G", "H", "I", "K", "L", "M", "N", "P", "Q", "R", "S", "T", "V", "W", "Y")
for (cn in setdiff(keep, c("index", "full_name"))) {
  out <- if (cn %in% afm) paste0("afm_", cn) else cn
  if (out %in% names(dt)) out <- paste0("db_", cn)
  set(dt, j = out, value = db[[cn]][i])
}
rm(db); invisible(gc())
say("%s of %s residues carry residue-db values", format(sum(dt$in_db), big.mark = ","),
    format(nrow(dt), big.mark = ","))

## ---- write ------------------------------------------------------------------------
front <- c("gene", "accession", "full_name", "residue", "AA", "length", "n_prot", "c_prot",
           "mature", "in_db", "db_index")
setcolorder(dt, c(front, setdiff(names(dt), front)))
dir.create(dirname(out_p), showWarnings = FALSE, recursive = TRUE)
fwrite(dt, out_p, compress = if (grepl("\\.gz$", out_p)) "gzip" else "none")
say("\n%s rows x %d columns -> %s (%.0f MB)", format(nrow(dt), big.mark = ","), ncol(dt), out_p,
    file.info(out_p)$size / 1e6)
if (.flag("--plain") && grepl("\\.gz$", out_p)) {
  pp <- sub("\\.gz$", "", out_p); fwrite(dt, pp)
  say("  and %s (%.0f MB)", pp, file.info(pp)$size / 1e6)
}
cols <- data.table(column = names(dt), class = vapply(dt, function(v) class(v)[1], ""),
                   non_missing = vapply(dt, function(v) sum(!is.na(v)), 0L))
fwrite(cols, sub("\\.csv(\\.gz)?$", "_columns.csv", out_p))
say("column list -> %s", sub("\\.csv(\\.gz)?$", "_columns.csv", out_p))
