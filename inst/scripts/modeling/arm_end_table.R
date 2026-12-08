#!/usr/bin/env Rscript
## ---- every scanned peptide END of one arm: motif class + EEC expression -------
## The current replacement for lf_pepend_scan_windows_<term>.csv, which came from
## the retired per-seed window ensemble (10_8b + 10_9d, 2026-09-28).
##
## ONE ROW PER SCANNED ANCHOR -- one end, not a peptide. The anchor universe is
## the arm's own full-proteome scan, as stage 4 of pepend_arm_pipeline.sh
## assembled it: lf_pepend_cv5_tracks_<term>_flatten<arm>.rds, 2,980,852
## positions over 5,616 precursors per terminus, step 1 over every mature
## residue. That is the SAME universe the old scan CSV had, now scored by the
## 5-fold all-50 ensemble instead of the retired 20-seed one.
##
## EVERY END TYPE, not just the dibasic ones. `motif` is lf_pepend_motif_vec --
## the rule the knowns are labelled with -- computed at every anchor:
##   C: terminus | dibasic | G + dibasic | monobasic | other
##   N: terminus | dibasic |             | monobasic | other
## "G + dibasic" IS the amidation signal (the glycine that donates the amide,
## with the cleavage pair behind it). `motif4` folds it into `dibasic`, as the
## old table's column of that name did; `motif` keeps the five classes. The
## names are the codebase's identifiers and are not renamed here.
##
## THE EEC BLOCK IS ATTACHED HERE, not by a later step. It is per GENE, so it
## lands on every row of that gene; a table of ends without it would only have
## to be joined by hand afterwards. Join is on gene symbol -- see
## R/eec_expression.R for why that is the only key available.
##
## is_peak / rank_peak collapse each run of near-identical windows to its local
## maximum (nothing higher within +/-5 residues), the rule 10_8b used:
## neighbouring anchors differ by one residue out of 36, so ranking raw windows
## lets a handful of loci swallow the top of the list. rank_all and rank_peak
## are WITHIN A TERMINUS -- an N end and a C end are not on one scale.
##
##   Rscript inst/scripts/modeling/arm_end_table.R --arm msa_gap
##   ... --term C             # one terminus (default: both, in one table)
##   ... --peaks-only         # only the local maxima, ~5% of the rows
##   ... --min-score 0.05     # drop the background
##   ... --head cnn           # score the CNN head instead of xgb_pm
##
## Output (A2 = ~/AF2_analysis):
##   A2/lf_pepend_end_table<arm>.csv       every scanned end  (+ .csv.gz)
##   A2/lf_pepend_end_table<arm>_peaks.csv the local maxima only
## ------------------------------------------------------------------------------

suppressMessages({ library(data.table) })
setDTthreads(0L)

.args <- commandArgs(trailingOnly = TRUE)
.opt  <- function(flag, default) {
  i <- match(flag, .args); if (is.na(i) || i == length(.args)) default else .args[[i + 1L]]
}
.flag <- function(f) f %in% .args

A2 <- path.expand("~/AF2_analysis")
## package source tree: $LF_SRC, or the checkout this script sits in (lf_paths.R)
.lf_here <- c(dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))), getwd())[1]
source(file.path(.lf_here, "..", "lf_paths.R"))
source(lf_src("R/pepend_windows.R"))                 # lf_pepend_motif_vec
source(lf_src("R/eec_expression.R"))                 # lf_eec_attach
source(lf_src("inst/scripts/modeling/arm_vars.R"))   # arm_var -> ARM_LABEL

## an arm may be given with or without the leading underscore the shell scripts
## use; "" and "curated" are the baseline, whose files carry no suffix
ARM   <- .opt("--arm", Sys.getenv("ARM", ""))
arm_b <- sub("^_", "", ARM)
arm_s <- if (!nzchar(arm_b) || arm_b == "curated") "" else paste0("_", arm_b)
HEAD  <- .opt("--head", "xgb_pm")
COL   <- paste0(HEAD, "__all50")

tsel  <- toupper(.opt("--term", "both"))
terms <- if (tsel %in% c("BOTH", "NC", "CN")) c("N", "C") else strsplit(tsel, "")[[1]]
if (!all(terms %in% c("N", "C"))) stop("--term is C, N or both", call. = FALSE)

peak_w     <- as.integer(.opt("--peak-window", "5"))
min_sc     <- as.numeric(.opt("--min-score", "-1"))
peaks_only <- .flag("--peaks-only")
no_gz      <- .flag("--no-gzip")
cache_p    <- path.expand(.opt("--feature-cache", file.path(A2, "lf_pepend_residue_cache.rds")))
eec_p      <- path.expand(.opt("--eec", file.path(A2, "eec_gene_classification.tsv")))
pa_p       <- path.expand(.opt("--proteinatlas", file.path(A2, "hpa_cache", "proteinatlas.tsv")))
kn_tmpl    <- .opt("--knowns", file.path(A2, "lf_pepend_cv5_knowns_%s.csv"))
tsfx       <- if (length(terms) == 1L) paste0("_", terms) else ""
out_csv    <- path.expand(.opt("--out",
                 file.path(A2, sprintf("lf_pepend_end_table%s%s.csv", arm_s, tsfx))))
pk_csv     <- sub("\\.csv$", "_peaks.csv", out_csv)

message(sprintf("arm %s%s | head %s | terminus %s | peak window +/-%d",
                if (nzchar(arm_s)) arm_b else "curated",
                if (nzchar(arm_var(arm_b, "ARM_LABEL"))) sprintf(" (%s)", arm_var(arm_b, "ARM_LABEL")) else "",
                HEAD, paste(terms, collapse = "+"), peak_w))

fc   <- readRDS(cache_p)
prec <- as.data.table(fc$prec)[, .(accession, gene, seq, n_prot)]; rm(fc); invisible(gc())

## ---- one terminus -------------------------------------------------------------
one_term <- function(tm) {
  f <- file.path(A2, sprintf("lf_pepend_cv5_tracks_%s_flatten%s.rds", tm, arm_s))
  if (!file.exists(f))
    stop("no tracks for arm '", arm_b, "' at ", f,
         "\n  stage 4 of pepend_arm_pipeline.sh writes it", call. = FALSE)
  b <- as.data.table(readRDS(f))
  if (!COL %in% names(b)) stop(COL, " is not in ", basename(f), call. = FALSE)
  setorder(b, accession, anchor)
  message(sprintf("\n%s: %s anchors over %s precursors  <-  %s", tm,
                  format(nrow(b), big.mark = ","), format(uniqueN(b$accession), big.mark = ","),
                  basename(f)))

  ## gene and sequence, from the residue cache the scan was built over
  b[prec, on = "accession", `:=`(gene = i.gene, seq = i.seq, n_prot = i.n_prot)]
  if (anyNA(b$gene))
    stop(uniqueN(b[is.na(gene)]$accession), " accession(s) absent from ", cache_p, call. = FALSE)

  ## ---- the cleavage motif of EVERY anchor, not only the dibasic ones ----------
  b[, motif  := lf_pepend_motif_vec(seq[1], tm, anchor, n_prot[1]), by = accession]
  b[, motif4 := fifelse(motif == "G + dibasic", "dibasic", motif)]
  b[, c("seq", "n_prot") := NULL]
  b[, term := tm]
  setnames(b, COL, "score")

  ## spread across the five fold means -- how much the ensemble disagrees here
  fcol <- paste0(HEAD, "__f", 1:5)
  if (all(fcol %in% names(b))) {
    M  <- as.matrix(b[, ..fcol])
    mu <- rowMeans(M)
    b[, sd_fold := sqrt(rowSums((M - mu)^2) / (ncol(M) - 1L))]
    rm(M, mu); invisible(gc())
  }

  ## ---- local maxima, within one precursor ------------------------------------
  sh <- c(lapply(seq_len(peak_w), function(k) list(k, "lag")),
          lapply(seq_len(peak_w), function(k) list(k, "lead")))
  b[, rmax := do.call(pmax, c(list(score),
       lapply(sh, function(z) shift(score, z[[1]], fill = -Inf, type = z[[2]])))), by = accession]
  b[, is_peak := score >= rmax][, rmax := NULL]
  b[, rank_all := frank(-score, ties.method = "first")]
  b[is_peak == TRUE, rank_peak := frank(-score, ties.method = "first")]
  message(sprintf("  local peaks (+/-%d): %s of %s anchors (%.1f%%)", peak_w,
                  format(sum(b$is_peak), big.mark = ","), format(nrow(b), big.mark = ","),
                  100 * mean(b$is_peak)))

  ## ---- the labelled known ends, where this anchor is one ---------------------
  kf <- sprintf(kn_tmpl, tm)
  b[, `:=`(known_peps = NA_character_, cv_fold = NA_integer_)]
  if (file.exists(kf)) {
    ## fread gives an absent text field "" rather than NA, so test nzchar too
    kn <- fread(kf, na.strings = "")
    kn <- kn[, intersect(c("accession", "anchor", "peps", "fold"), names(kn)), with = FALSE]
    setnames(kn, c("peps", "fold"), c("known_peps", "cv_fold"), skip_absent = TRUE)
    kn <- unique(kn, by = c("accession", "anchor"))
    b[kn, on = .(accession, anchor),
      `:=`(known_peps = i.known_peps, cv_fold = i.cv_fold)]
    message(sprintf("  known %s ends marked: %s  <-  %s", tm,
                    format(sum(!is.na(b$known_peps) & nzchar(b$known_peps)), big.mark = ","),
                    basename(kf)))
  } else {
    message("  ", basename(kf), " not found -- known_peps / cv_fold left empty")
  }
  b[, is_known_end := !is.na(known_peps) & nzchar(known_peps)]

  if (min_sc > 0) {
    n0 <- nrow(b); b <- b[score >= min_sc]
    message(sprintf("  --min-score %.3g: %s of %s rows kept", min_sc,
                    format(nrow(b), big.mark = ","), format(n0, big.mark = ",")))
  }
  b[]
}

dt <- rbindlist(lapply(terms, one_term), use.names = TRUE, fill = TRUE)

## ---- EEC expression, per GENE so it lands on every row -------------------------
## attached on the unique genes and joined back, not merged over all 6M rows
eec <- fread(eec_p)
gl  <- as.data.table(lf_eec_attach(data.table(gene = sort(unique(dt$gene))), eec, pa_p))
message(sprintf("\nEEC: %d of %d genes matched (%s), %s rows with a class other than no_expression_data",
                sum(gl$eec_match_type != "none"), nrow(gl),
                paste(sprintf("%s %d", names(table(gl$eec_match_type)), table(gl$eec_match_type)),
                      collapse = ", "),
                format(sum(dt$gene %in% gl[eec_class != "no_expression_data"]$gene), big.mark = ",")))
n0 <- nrow(dt)
dt <- gl[dt, on = "gene"]                       # one row per row of dt, in dt's order
if (nrow(dt) != n0) stop("the EEC join changed the row count", call. = FALSE)

## ---- write ---------------------------------------------------------------------
front <- intersect(c("gene", "accession", "term", "anchor", "score", "sd_fold",
                     "cnn__all50", "rank_all", "is_peak", "rank_peak",
                     "motif", "motif4", "is_known_end", "known_peps", "cv_fold",
                     "hpa_gene", "eec_match_type"), names(dt))
setcolorder(dt, c(front, setdiff(names(dt), front)))
setorderv(dt, c("term", "rank_all"))

say_size <- function(p) message(sprintf("  %s  (%.0f MB)", p, file.info(p)$size / 1e6))
if (!peaks_only) {
  fwrite(dt, out_csv)
  message(sprintf("\n%s rows x %d columns ->", format(nrow(dt), big.mark = ","), ncol(dt)))
  say_size(out_csv)
  if (!no_gz) { fwrite(dt, paste0(out_csv, ".gz"), compress = "gzip"); say_size(paste0(out_csv, ".gz")) }
}
pk <- dt[is_peak == TRUE]
fwrite(pk, pk_csv)
message(sprintf("%s peak rows x %d columns ->", format(nrow(pk), big.mark = ","), ncol(pk)))
say_size(pk_csv)

## ---- what is in it ---------------------------------------------------------------
options(width = 200)
message("\nends by motif class (all rows / peaks):")
print(as.data.frame(dt[, .(rows = .N, pct = round(100 * .N / nrow(dt), 2), peaks = sum(is_peak),
                           known_ends = sum(is_known_end),
                           median_score = round(median(score), 4),
                           max_score = round(max(score), 4)),
                       by = .(term, motif)][order(term, -rows)]), row.names = FALSE)
message("\npeaks by EEC class:")
print(as.data.frame(pk[, .(peaks = .N, genes = uniqueN(gene), known_ends = sum(is_known_end),
                           median_score = round(median(score), 4),
                           max_score = round(max(score), 4)),
                       by = eec_class][order(-peaks)]), row.names = FALSE)
message("\ntop 20 peaks in EEC-specific genes:")
print(as.data.frame(pk[eec_class == "specifically_expressed"][order(-score)][1:20,
        .(gene, term, anchor, score = round(score, 4), sd_fold = round(sd_fold, 4),
          motif, rank_peak, eec_ntpm = round(eec_ntpm, 1), eec_tier,
          known = fifelse(is_known_end, known_peps, ""))]), row.names = FALSE)
