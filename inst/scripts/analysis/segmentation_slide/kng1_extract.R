suppressMessages({library(dplyr); library(data.table)})
out <- commandArgs(TRUE)[1]
k <- readRDS("~/AF2_analysis/knowns.rds")
b <- k %>% filter(p2_id == "P01042")
## 10_7's funnel: relevant site, rank-1 model, per peptide the model whose inserting
## residue sits closest to a terminus (ties by iptm)
con <- b %>% filter(location == "relevant") %>% filter(rank == 1, .by = afpd_dir_name) %>%
  mutate(pep_start = as.integer(stringr::str_extract(p2_range, "^\\d+")),
         pep_end   = as.integer(stringr::str_extract(p2_range, "\\d+$")),
         ins_ind   = as.integer(stringr::str_extract(lig1_end, "\\d+")),
         ins_term  = stringr::str_remove(lig1_end, "\\d+"), pep_id = p2_range) %>%
  group_by(pep_id) %>% arrange(ins_ind, desc(iptm), .by_group = TRUE) %>% slice(1) %>% ungroup()
con$pocket <- lapply(con$contacts, function(ct) {
  if (is.null(ct) || !nrow(ct)) return(integer(0))
  ct <- ct %>% filter(area > 1 & dist < 6) %>% group_by(lig1_residue) %>%
    summarise(in_pocket = first(in_pocket), .groups = "drop")
  as.integer(stringr::str_extract(ct$lig1_residue[ct$in_pocket %in% TRUE], "\\d+$")) })
for (i in seq_len(nrow(con)))
  cat(sprintf("pep %s  receptor %s  ins %s%d  iptm %.2f  pocket: %s\n", con$pep_id[i], con$p1_name[i],
              con$ins_term[i], con$ins_ind[i], con$iptm[i], paste(sort(con$pocket[[i]]), collapse = ",")))
fc <- readRDS("~/AF2_analysis/lf_pepend_residue_cache.rds")
j <- which(fc$prec$accession == "P01042"); p <- fc$prec[j, ]; f <- as.data.table(fc$feats[[j]])
cat("\nKNG1:", p$gene, " len", nchar(p$seq), " sp_ind", p$sp_ind, " n_prot", p$n_prot, " c_prot", p$c_prot, "\n")
cat("feats:", nrow(f), "rows; cols:", paste(names(f), collapse = " "), "\n")
cat("seq 371-399:", substr(p$seq, 371, 399), "  (381-389 =", substr(p$seq, 381, 389), ")\n")
fwrite(f, file.path(out, "kng1_feats.csv"))
saveRDS(list(con = as.data.frame(con[, c("pep_id", "p1_name", "pep_start", "pep_end", "ins_ind", "ins_term", "iptm", "pocket")]),
             prec = p), file.path(out, "kng1_pocket.rds"))
## is bradykinin among the training knowns, and which classes did its windows get?
for (tm in c("N", "C")) {
  kn <- fread(sprintf("~/AF2_analysis/lf_pepend_cv5_knowns_%s.csv", tm))
  cat(tm, "knowns for P01042:\n"); print(kn[accession == "P01042"])
}
