## Screen docked peptides for a slide example: fewer pocket than non-pocket residues, and
## pocket residues that stand out on relASA, AlphaMissense mean and conservation together.
suppressMessages({library(dplyr); library(data.table)})
out <- commandArgs(TRUE)[1]; FL <- 10L
k <- readRDS("~/AF2_analysis/knowns.rds")
is_chemokine <- function(g) grepl("^(CCL|CXCL|XCL|CX3CL)", g)
fc <- readRDS("~/AF2_analysis/lf_pepend_residue_cache.rds")
prec <- as.data.table(fc$prec)[, i := .I]
## 10_7's funnel and pocket rule (relevant site, rank 1, per peptide the model whose
## inserting residue sits closest to a terminus; contacts area > 1, dist < 6, in_pocket)
con <- k %>% filter(location == "relevant") %>% filter(rank == 1, .by = afpd_dir_name) %>%
  mutate(accession = p2_id,
         pep_start = as.integer(stringr::str_extract(p2_range, "^\\d+")),
         pep_end   = as.integer(stringr::str_extract(p2_range, "\\d+$")),
         ins_ind   = as.integer(stringr::str_extract(lig1_end, "\\d+")),
         ins_term  = stringr::str_remove(lig1_end, "\\d+"), pep_id = paste(p2_id, p2_range)) %>%
  group_by(pep_id) %>% arrange(ins_ind, desc(iptm), .by_group = TRUE) %>% slice(1) %>% ungroup()
con$pocket <- lapply(con$contacts, function(ct) {
  if (is.null(ct) || !nrow(ct)) return(integer(0))
  ct <- ct %>% filter(area > 1 & dist < 6) %>% group_by(lig1_residue) %>%
    summarise(in_pocket = first(in_pocket), .groups = "drop")
  as.integer(stringr::str_extract(ct$lig1_residue[ct$in_pocket %in% TRUE], "\\d+$")) })
con <- as.data.table(con %>% select(accession, p1_name, p2_name, pep_start, pep_end, ins_term, iptm, pocket))
con <- prec[, .(accession, gene, i, n_prot, c_prot, seq)][con, on = "accession", nomatch = 0]
con <- con[!is_chemokine(gene)]
cat("docked peptides with features:", nrow(con), "\n")
auc <- function(x, y) { if (!length(x) || !length(y)) return(NA_real_)
  r <- rank(c(x, y)); (sum(r[seq_along(x)]) - length(x) * (length(x) + 1) / 2) / (length(x) * length(y)) }
rows <- list(); pooled <- list()
for (j in seq_len(nrow(con))) {
  r <- con[j]; f <- as.data.table(fc$feats[[r$i]]); f[, idx := .I]
  pk <- intersect(r$pocket[[1]], r$pep_start:r$pep_end)
  lo <- max(r$n_prot, r$pep_start - FL); hi <- min(r$c_prot, r$pep_end + FL)
  w <- f[idx >= lo & idx <= hi]; w[, cls := fifelse(idx %in% pk, "pocket", fifelse(idx >= r$pep_start & idx <= r$pep_end, "pep_other", "context"))]
  pooled[[j]] <- w[, .(cls, relASA, mean_afm, cons_rs_n)]
  P <- w[cls == "pocket"]; O <- w[cls != "pocket"]; PO <- w[cls == "pep_other"]
  rows[[j]] <- data.table(gene = r$gene, accession = r$accession, receptor = r$p1_name, pep_start = r$pep_start,
    pep_end = r$pep_end, len = r$pep_end - r$pep_start + 1L, n_pocket = length(pk),
    n_other = r$pep_end - r$pep_start + 1L - length(pk), ins_term = r$ins_term, iptm = r$iptm,
    pep_seq = substr(r$seq, r$pep_start, r$pep_end), pocket = paste(sort(pk), collapse = ","),
    zero_struct = any(w$relASA == 0 & w$mean_afm == 0),
    auc_rel = auc(P$relASA, O$relASA), auc_afm = auc(P$mean_afm, O$mean_afm), auc_cons = auc(P$cons_rs_n, O$cons_rs_n),
    pep_auc_rel = auc(P$relASA, PO$relASA), pep_auc_afm = auc(P$mean_afm, PO$mean_afm), pep_auc_cons = auc(P$cons_rs_n, PO$cons_rs_n))
}
R <- rbindlist(rows); pooled <- rbindlist(pooled)
cat("\npooled medians by class (all docked peptides, window = peptide +/-", FL, "):\n")
print(pooled[, lapply(.SD, median), by = cls, .SDcols = c("relASA", "mean_afm", "cons_rs_n")])
## direction of 'standing out', from the pooled data: AUC > 0.5 means pocket higher
dir <- c(rel = sign(R[, median(auc_rel, na.rm = TRUE)] - 0.5), afm = sign(R[, median(auc_afm, na.rm = TRUE)] - 0.5),
         cons = sign(R[, median(auc_cons, na.rm = TRUE)] - 0.5))
cat("median AUCs (pocket vs rest of window): rel", R[, round(median(auc_rel, na.rm = TRUE), 3)],
    " afm", R[, round(median(auc_afm, na.rm = TRUE), 3)], " cons", R[, round(median(auc_cons, na.rm = TRUE), 3)], "\n")
## specificity = how far each AUC is from 0.5 in the pooled direction; score = the weakest of the three
s <- function(a, d) if (d >= 0) a else 1 - a
R[, spec_rel := mapply(s, auc_rel, dir["rel"])][, spec_afm := mapply(s, auc_afm, dir["afm"])][, spec_cons := mapply(s, auc_cons, dir["cons"])]
R[, score := pmin(spec_rel, spec_afm, spec_cons)]
R[, pep_score := pmin(mapply(s, pep_auc_rel, dir["rel"]), mapply(s, pep_auc_afm, dir["afm"]), mapply(s, pep_auc_cons, dir["cons"]))]
fwrite(R, file.path(out, "peptide_screen.csv"))
C <- R[n_pocket >= 3 & n_pocket < n_other & len <= 30 & !zero_struct][order(-score)]
cat("\n", nrow(C), "candidates (3 <= pocket < non-pocket, length <= 30, no all-zero structure); top 15:\n")
print(head(C[, .(gene, receptor, range = paste0(pep_start, "-", pep_end), pep_seq, n_pocket, n_other, ins_term,
                 iptm = round(iptm, 2), spec_rel = round(spec_rel, 2), spec_afm = round(spec_afm, 2),
                 spec_cons = round(spec_cons, 2), score = round(score, 2), pep_score = round(pep_score, 2))], 15))
