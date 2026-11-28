# Reproduce the Fig. 3 trees: sorghum + four subgenome copies, six features, 5-Mb block bootstrap.
# Usage: Rscript fig3_trees.R hic3d/subgenome_case_per_locus.tsv
library(tree3d)
args <- commandArgs(TRUE)
d <- read.delim(args[1])
blk <- loci_blocks(d$anc, d$anc_pos)
for (f in c("comp", "TAD", "loop", "ATAC", "CG", "CHG")) {
  x <- d[, paste0(f, c("_sb", "_mL1", "_mL2", "_tL1", "_tL2"))]
  colnames(x) <- c("sorghum", "zm_sub1", "zm_sub2", "td_sub1", "td_sub2")
  r <- tree3d(x, blk, outgroup = "sorghum", nboot = 500)
  cat(f, ""); print(r)
}
