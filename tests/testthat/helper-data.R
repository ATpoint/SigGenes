suppressPackageStartupMessages(library(SingleCellExperiment))

# Single cells with three groups and four donors, without real differences
make_test_sce <- function(ncells = 120, ngenes = 100) {
  set.seed(1)
  sce <- mockSCE(ncells = ncells, ngenes = ngenes, nspikes = 0)
  sce$group <- rep(LETTERS[1:3], each = ncells / 3)
  sce$donor <- rep(rep(paste0("D", 1:4), each = ncells / 12), 3)
  sce
}

# Bulk samples in which 50 genes per group are increased 4-fold: genes 1-50 in the first group,
# 51-100 in the second, and so on. The last genes can be zero in all samples.
make_bulk <- function(groups = c("A", "B", "C"), n = 4, ngenes = 1000, nzero = 0) {
  set.seed(1)
  group <- rep(groups, each = n)
  counts <- matrix(rnbinom(ngenes * length(group), mu = 200, size = 10), nrow = ngenes)
  for (i in seq_along(groups)) {
    genes <- (i - 1) * 50 + 1:50
    counts[genes, group == groups[i]] <- counts[genes, group == groups[i]] * 4
  }
  counts <- rbind(counts, matrix(0, nzero, length(group)))
  dimnames(counts) <- list(paste0("g", seq_len(nrow(counts))), paste0("s", seq_along(group)))
  SingleCellExperiment::SingleCellExperiment(
    list(counts = counts),
    colData = S4Vectors::DataFrame(group = group, donor = rep(paste0("D", seq_len(n)), length(groups)))
  )
}

# Results as plain list, sorted by gene, to compare two runs
by_gene <- function(res) {
  lapply(as.list(res$results), function(x) {
    x <- x[order(x$Gene), ]
    rownames(x) <- NULL
    x
  })
}

expect_same_results <- function(a, b) expect_equal(by_gene(a), by_gene(b))
