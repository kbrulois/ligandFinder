## Stage 6b of the candidate pipeline: every known peptide a candidate overlaps
## (Kevin, 2026-12-03: "add overlap with known peptides including uniprot peptides").
##
##   HEAD=xgb_pm THRESH=0.5 TOL=4 ARM=_msa_gap Rscript candidate_known_overlap.R
##
## Stage 6's curated_relation / uniprot_relation report ONE known per source, and
## only knowns of 8-60 aa. This lists ALL of them, of any length, from both
## sources, on the candidate's own precursor:
##   known_overlap_group       one word for the strongest of them (Kevin, 2026-12-03),
##                             the first that applies:
##                               exact    the candidate's range IS a known peptide's
##                                        (either source)
##                               gpcr     it overlaps a curated ligand (ligand_list,
##                                        from GPCRdb / GtoPdb)
##                               uniprot  it overlaps UniProt peptides only
##                               none     it overlaps no known peptide
##   known_overlap_n           how many known peptides share at least one residue
##                             with the candidate (a range in both sources counts once)
##   known_overlap_best_recip  the best reciprocal overlap, shared residues /
##                             max(known length, candidate length): 1 = the same
##                             range, 0 = no overlap
##   known_overlap             each of them, best first, "; "-separated:
##                             name [source start-end, shared/known length]
## The sources are curated (inst/extdata/ligand_list.rds) and UniProt
## (pepend_locus/uniprot_peptides.csv); a range in both reads "curated+UniProt"
## and takes the curated name. OVERLAP_TYPES picks them: "ligand_list,peptide" by
## default; add "propeptide" for UniProt propeptides (cleavage products, not
## signalling peptides).
##
## Reported, never a feature: it is the label's own annotation, and it runs after
## the classifier. It adds its columns to candidate_peptides_<key>_scored.csv in
## place, after the uniprot_* columns (re-running replaces them, and leaves every
## other byte of the table as it was). Stage 7 copies them into _best_per_group, so
## on a table scored before this stage existed, run this and then
## candidate_best_per_group.R. CAND_DIR (default ~/AF2_analysis/lf_headcmp) points
## the read and the write elsewhere.
suppressMessages({library(data.table)})
A2 <- path.expand("~/AF2_analysis")
.lf_here <- c(dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))), getwd())[1]
source(file.path(.lf_here, "..", "lf_paths.R"))
HEAD <- Sys.getenv("HEAD", "xgb_pm"); ARM <- Sys.getenv("ARM", "")
thr  <- as.numeric(Sys.getenv("THRESH", "0.5")); TOL <- as.integer(Sys.getenv("TOL", "4"))
DIR  <- path.expand(Sys.getenv("CAND_DIR", file.path(A2, "lf_headcmp")))
TYPES <- trimws(strsplit(Sys.getenv("OVERLAP_TYPES", "ligand_list,peptide"), ",")[[1]])
bad <- setdiff(TYPES, c("ligand_list", "peptide", "propeptide"))
if (length(bad)) stop("OVERLAP_TYPES: unknown type(s) ", paste(bad, collapse = ", "),
                      " (ligand_list, peptide, propeptide)")
key  <- sprintf("%s_T%s_tol%d%s", HEAD, thr, TOL, ARM)
f_sc <- file.path(DIR, sprintf("candidate_peptides_%s_scored.csv", key))
if (!file.exists(f_sc)) stop("no scored table (run stage 6 first): ", f_sc)

## ---- the known peptides, one row per range ------------------------------------
kn <- list()
if ("ligand_list" %in% TYPES) {
  ll <- as.data.table(readRDS(lf_src("inst/extdata/ligand_list.rds")))
  kn$ll <- ll[, .(accession, kstart = as.integer(start), kend = as.integer(end),
                  kname = fifelse(!is.na(final_name) & nzchar(final_name), final_name, uniprot_name),
                  src = "curated")]
}
up_types <- setdiff(TYPES, "ligand_list")
if (length(up_types)) {
  up <- fread(file.path(A2, "pepend_locus", "uniprot_peptides.csv"))[type %in% up_types]
  kn$up <- up[, .(accession, kstart = as.integer(start), kend = as.integer(end),
                  kname = fifelse(!is.na(description) & nzchar(description), description, type),
                  src = fifelse(type == "peptide", "UniProt", paste("UniProt", type)))]
}
kn <- rbindlist(kn)[!is.na(accession) & !is.na(kstart) & !is.na(kend) & kend >= kstart]
kn[is.na(kname) | !nzchar(kname), kname := "unnamed"]
kn[, kname := gsub(";", ",", kname, fixed = TRUE)]           # ";" separates entries
kn[, pri := src != "curated"]                                # curated first (C-locale sort puts "U" before "c")
setorder(kn, accession, kstart, kend, pri, src)
kn <- kn[, .(kname = kname[1], src = paste(unique(src), collapse = "+")), by = .(accession, kstart, kend)]

## ---- overlap with every candidate -----------------------------------------------
## na.strings = "": stage 6 writes NA as an empty field; read as "", fwrite would
## write it back quoted, and the rest of the table would not stay byte for byte
sc <- fread(f_sc, na.strings = "")
new <- c("known_overlap_group", "known_overlap_n", "known_overlap_best_recip", "known_overlap")
if (length(intersect(names(sc), new))) sc[, (intersect(names(sc), new)) := NULL]
sc[, row_ := .I]
j <- kn[sc[, .(row_, accession, start, end, length)], on = "accession", allow.cartesian = TRUE,
        nomatch = NULL][pmin(end, kend) >= pmax(start, kstart)]
j[, `:=`(shared = pmin(end, kend) - pmax(start, kstart) + 1L, klen = kend - kstart + 1L)]
j[, recip := shared / pmax(klen, length)]
setorder(j, row_, -recip, -shared, kstart)
s <- j[, .(known_overlap_group = if (any(kstart == start & kend == end)) "exact"
                                  else if (any(grepl("curated", src, fixed = TRUE))) "gpcr" else "uniprot",
           known_overlap_n = .N, known_overlap_best_recip = round(recip[1], 3),
           known_overlap = paste(sprintf("%s [%s %d-%d, %d/%d]", kname, src, kstart, kend, shared, klen),
                                 collapse = "; ")), by = row_]
sc[, `:=`(known_overlap_group = "none", known_overlap_n = 0L, known_overlap_best_recip = 0,
          known_overlap = NA_character_)]
sc[s, on = "row_", `:=`(known_overlap_group = i.known_overlap_group, known_overlap_n = i.known_overlap_n,
                        known_overlap_best_recip = i.known_overlap_best_recip,
                        known_overlap = i.known_overlap)]
sc[, row_ := NULL]
## after the uniprot_* block, else at the end
p <- max(c(0L, grep("^(curated|uniprot)_", setdiff(names(sc), new))))
rest <- setdiff(names(sc), new)
if (p) setcolorder(sc, c(rest[seq_len(p)], new, rest[-seq_len(p)]))
fwrite(sc, f_sc)

cat(sprintf("known peptides (%s): %s ranges on %s precursors\n", paste(TYPES, collapse = ", "),
            format(nrow(kn), big.mark = ","), format(uniqueN(kn$accession), big.mark = ",")))
cat(sprintf("%s of %s candidates overlap at least one (%s exactly); %s overlap several\n",
            format(sc[known_overlap_n > 0, .N], big.mark = ","), format(nrow(sc), big.mark = ","),
            format(sc[known_overlap_best_recip == 1, .N], big.mark = ","),
            format(sc[known_overlap_n > 1, .N], big.mark = ",")))
cat("known_overlap_group:\n")
print(sc[, .(candidates = .N, precursors = uniqueN(accession)), keyby = .(known_overlap_group = factor(
  known_overlap_group, c("exact", "gpcr", "uniprot", "none")))], row.names = FALSE)
if ("curated_relation" %in% names(sc))
  cat(sprintf("curated_relation \"none\" (no known of 8-60 aa) but overlapping a known of another length: %s\n",
              format(sc[curated_relation == "none" & known_overlap_n > 0, .N], big.mark = ",")))
cat("wrote", paste(new, collapse = ", "), "into", basename(f_sc), "\n")
