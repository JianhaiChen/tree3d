# Smallest check: two "subgenomes" carried in two "species" must group by subgenome with full support.
library(tree3d)
set.seed(2); n <- 600; s1 <- rnorm(n); s2 <- rnorm(n)
x <- cbind(out = (s1 + s2) / 2 + rnorm(n, 0, 1), a1 = s1 + rnorm(n, 0, .3), a2 = s2 + rnorm(n, 0, .3),
           b1 = s1 + rnorm(n, 0, .3), b2 = s2 + rnorm(n, 0, .3))
r <- tree3d(x, loci_blocks(rep("c1", n), seq_len(n) * 1e5), outgroup = "out", nboot = 200)
cl <- ape::prop.part(r$tree)
lab <- r$tree$tip.label
has <- function(s) any(vapply(cl, function(p) setequal(lab[p], s), TRUE))
stopifnot(has(c("a1", "b1")), has(c("a2", "b2")), min(r$tree$node.label, na.rm = TRUE) >= 95)
cat("tree3d check OK\n")
