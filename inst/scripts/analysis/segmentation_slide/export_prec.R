## per-residue features + sequence for the accessions given, one CSV each
suppressMessages(library(data.table))
a <- commandArgs(TRUE); out <- a[1]
fc <- readRDS("~/AF2_analysis/lf_pepend_residue_cache.rds"); prec <- as.data.table(fc$prec)[, i := .I]
for (acc in a[-1]) {
  p <- prec[accession == acc]; f <- as.data.table(fc$feats[[p$i]])
  f[, `:=`(index = .I, AA = strsplit(p$seq, "")[[1]][seq_len(.N)])]
  fwrite(f, file.path(out, sprintf("feats_%s.csv", acc))); cat(acc, p$gene, nrow(f), "residues\n")
}
