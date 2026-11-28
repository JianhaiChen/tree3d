# tree3d

Trees of genomes (or subgenome copies) whose characters are 3D-genome / chromatin features
measured at the same orthologous loci.

```r
library(tree3d)
d   <- read.delim("subgenome_case_per_locus.tsv")          # loci x (feature_genome) columns
x   <- d[, c("comp_sb", "comp_mL1", "comp_mL2", "comp_tL1", "comp_tL2")]
colnames(x) <- c("sorghum", "zm_sub1", "zm_sub2", "td_sub1", "td_sub2")
r   <- tree3d(x, blocks = loci_blocks(d$anc, d$anc_pos), outgroup = "sorghum", nboot = 500)
r; plot(r)
```

* distance between two genomes = 1 - Spearman rho of the feature across loci
* tree = neighbour-joining (ape::nj), rooted on `outgroup`
* support = % of block-bootstrap replicates (whole 5-Mb blocks resampled with replacement)
  that recover the same split of the ingroup; bootstrap trees are built on the ingroup only
* `inst/scripts/fig3_trees.R` reproduces the Fig. 3 trees; `tests/check.R` is a simulated check
