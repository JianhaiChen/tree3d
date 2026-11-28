#' Assign loci to contiguous genomic blocks for the block bootstrap
#'
#' @param chrom chromosome of each locus (in the reference / ancestral order)
#' @param pos position of each locus (bp)
#' @param size block size in bp (default 5 Mb)
#' @return a character vector of block IDs, one per locus
loci_blocks <- function(chrom, pos, size = 5e6) paste(chrom, floor(pos / size), sep = ":")

#' Tree of genomes from a chromatin feature measured at orthologous loci
#'
#' @param x numeric matrix or data frame, loci in rows, genomes (or subgenome
#'   copies) in columns; one feature per call. Rows with any NA are dropped.
#' @param blocks block ID per row (see loci_blocks); NULL = resample single loci
#' @param outgroup column name used to root the tree (e.g. the unduplicated
#'   outgroup); NULL leaves the tree unrooted and support is not computed
#' @param nboot number of block-bootstrap replicates
#' @param method correlation used for the distance (default "spearman")
#' @param seed random seed for the bootstrap
#' @return object of class tree3d: tree (ape phylo, node.label = % support),
#'   dist (1 - correlation), cor, n (loci used), boot (list of trees)
tree3d <- function(x, blocks = NULL, outgroup = NULL, nboot = 500,
                   method = "spearman", seed = 1) {
  x <- as.matrix(x)
  stopifnot(is.numeric(x), ncol(x) >= 3, !is.null(colnames(x)))
  ok <- complete.cases(x)
  x <- x[ok, , drop = FALSE]
  if (is.null(blocks)) blocks <- seq_len(nrow(x)) else blocks <- blocks[ok]
  build <- function(m) {
    t <- nj(1 - cor(m, method = method))
    if (!is.null(outgroup)) t <- root(t, outgroup, resolve.root = TRUE)
    t
  }
  C <- cor(x, method = method)
  tree <- build(x)
  boot <- NULL
  if (!is.null(outgroup) && nboot > 0) {
    set.seed(seed)
    idx <- split(seq_len(nrow(x)), blocks)
    ing <- setdiff(colnames(x), outgroup)
    # bootstrap trees are built on the ingroup alone (the outgroup only roots the displayed tree);
    # for four copies NJ then reduces to the four-point split, as in the paper
    boot <- lapply(seq_len(nboot), function(i) {
      m <- x[unlist(idx[sample.int(length(idx), replace = TRUE)], use.names = FALSE), ing, drop = FALSE]
      nj(1 - cor(m, method = method))
    })
    class(boot) <- "multiPhylo"
    # support = % of replicates with the same split of the ingroup (outgroup dropped, unrooted)
    key <- function(s) { if (!(ing[1] %in% s)) s <- setdiff(ing, s); paste(sort(s), collapse = ",") }
    splits <- function(t) {
      t <- ape::unroot(t)
      k <- vapply(ape::prop.part(t), function(p) key(t$tip.label[p]), "")
      unique(k[k != key(ing)])
    }
    freq <- table(unlist(lapply(boot, splits))) / nboot
    tips <- ape::prop.part(tree)
    tree$node.label <- vapply(tips, function(p) {
      s <- intersect(tree$tip.label[p], ing)
      if (length(s) < 2 || length(s) > length(ing) - 2) return(NA_real_)
      f <- freq[key(s)]; round(100 * ifelse(is.na(f), 0, f))
    }, 0)
  }
  structure(list(tree = tree, dist = 1 - C, cor = C, n = nrow(x), boot = boot),
            class = "tree3d")
}

print.tree3d <- function(x, ...) {
  cat("tree3d:", x$n, "loci,", length(x$tree$tip.label), "genomes\n")
  cat(ape::write.tree(x$tree), "\n")
  invisible(x)
}

plot.tree3d <- function(x, ...) {
  plot.phylo(x$tree, ...)
  if (!is.null(x$tree$node.label)) nodelabels(ifelse(is.na(x$tree$node.label), "", x$tree$node.label), frame = "none", adj = c(1.2, -0.4), cex = 0.8)
  add.scale.bar()
  invisible(x)
}
