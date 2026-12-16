# 100 genes that are only expressed in one sample of group A, so in 25% of the samples
make_rare <- function() {
  sce <- make_bulk()
  assay(sce)[901:1000, ] <- 0
  assay(sce)[901:1000, 1] <- 500
  sce
}

ngenes <- function(...) nrow(de_limma(..., main_covariate = "group")$results$A_vs_B)

test_that("min_pct is always applied, in addition to the prefilter_method", {
  sce <- make_rare()
  assay(sce)[801:900, ] <- 1 # always expressed, but too low for filterByExpr

  expect_equal(ngenes(sce), 1000)
  expect_equal(ngenes(sce, min_pct = 50), 900)
  expect_equal(ngenes(sce, prefilter_method = "none"), 1000)
  expect_equal(ngenes(sce, prefilter_method = "none", min_pct = 50), 900)
  expect_equal(ngenes(sce, prefilter_method = "filterByExpr"), 800)
  expect_equal(ngenes(sce, prefilter_method = "filterByExpr", min_pct = 10), 800)
  expect_equal(ngenes(sce, prefilter_method = "filterByExpr", min_pct = 100), 800)
})

test_that("min_pct works with use_directly", {
  sce <- make_rare()
  assay(sce, "logcounts") <- log2(assay(sce) + 1)
  run <- function(...) ngenes(sce, use_assay = "logcounts", use_directly = TRUE, ...)
  expect_equal(run(), 1000)
  expect_equal(run(min_pct = 50), 900)
})

test_that("min_pct is 25 by default, but only if filtering is wanted", {
  sce <- make_test_sce()
  assay(sce)[1, ] <- rep(c(1, 0), c(10, 110)) # 25% of the cells in group A
  assay(sce)[2, ] <- rep(c(1, 0), c(9, 111))
  assay(sce, "logcounts") <- log2(assay(sce) + 1)
  tested <- function(...) {
    res <- de_limma(sce, main_covariate = "group", ...)
    c(rownames(sce)[1:2] %in% res$results$A_vs_B$Gene, res$params$min_pct)
  }
  expect_equal(tested(), c(1, 0, 25))
  expect_equal(tested(min_pct = 0), c(1, 1, 0))
  expect_equal(tested(prefilter_method = "none"), c(1, 1, 0))
  expect_equal(tested(use_assay = "logcounts", use_directly = TRUE), c(1, 1, 0))
})

test_that("percentages are based on cells and belong to the right group", {
  sce <- make_test_sce()
  assay(sce)[1, ] <- rep(c(1, 0, 0), each = 40)
  assay(sce)[2, ] <- rep(c(0, 1, 0), c(40, 20, 60))
  gene <- function(res, i, name) unlist(res$results[[name]][res$results[[name]]$Gene == i, c("pct.1", "pct.2")])
  run <- function(mode) {
    de_limma(sce, aggregate_by = c("group", "donor"), main_covariate = "group", mode = mode, min_pct = 1)
  }
  pairwise <- run("pairwise")
  expect_equal(unname(gene(pairwise, rownames(sce)[1], "A_vs_B")), c(100, 0))
  expect_equal(unname(gene(pairwise, rownames(sce)[2], "A_vs_B")), c(0, 50))
  expect_length(gene(pairwise, rownames(sce)[1], "B_vs_C"), 0)
  expect_equal(unname(gene(run("average"), rownames(sce)[2], "A")), c(0, 25))
})

test_that("p-values are adjusted for the genes that are in the table", {
  table <- de_limma(make_rare(), main_covariate = "group", min_pct = 10)$results$B_vs_C
  expect_equal(nrow(table), 900)
  expect_equal(table$adj.P.Val, p.adjust(table$P.Value, "BH"))
})

test_that("genes without any counts are never significant and do not change other genes", {
  for (nzero in c(1, 1000, 5000)) {
    res <- de_limma(make_bulk(nzero = nzero), main_covariate = "group", min_pct = 0)$results$A_vs_B
    is_zero <- res$Gene %in% paste0("g", 1000 + seq_len(nzero))
    expect_equal(nrow(res), 1000 + nzero)
    expect_true(all(res$P.Value[is_zero] == 1 & res$logFC[is_zero] == 0))
    expected <- de_limma(make_bulk(), main_covariate = "group")$results$A_vs_B
    expect_equal(res$P.Value[match(expected$Gene, res$Gene)], expected$P.Value)
  }
})

test_that("filters that remove everything give a clear error", {
  sce <- make_bulk()
  expect_error(de_limma(sce, main_covariate = "group", min_pct = 101), "No genes left")
  assay(sce)[] <- 0
  expect_error(de_limma(sce, main_covariate = "group"), "No genes left")
  expect_error(de_limma(sce, main_covariate = "group", min_pct = 0), "zero in all samples")
  expect_warning(de_limma(make_bulk()[1:40, ], main_covariate = "group"), "Fewer than 50 genes")
})

test_that("size factors are used as they are, also after filtering", {
  sce <- make_rare()
  size_factors <- seq(0.5, 2, length.out = 12)
  SingleCellExperiment::sizeFactors(sce) <- size_factors
  res <- de_limma(sce, main_covariate = "group", min_pct = 50, return_object = TRUE)

  effective <- unname(res$sce$lib.size * res$sce$norm.factors)
  expect_equal(effective / effective[1], size_factors / size_factors[1])

  # Same with a matrix
  res2 <- de_limma(assay(sce), data.frame(group = sce$group), main_covariate = "group", min_pct = 50,
                   size_factors = size_factors)
  expect_same_results(res, res2)
  expect_error(de_limma(assay(sce), data.frame(group = sce$group), main_covariate = "group",
                        size_factors = 1:3), "one positive number per column")
})

test_that("existing norm.factors are used", {
  sce <- make_bulk()
  expected <- de_limma(sce, main_covariate = "group")
  sce$norm.factors <- as.numeric(edgeR::normLibSizes(assay(sce)))
  expect_same_results(de_limma(sce, main_covariate = "group"), expected)
  sce$norm.factors <- rep(c(0.5, 2), 6)
  expect_false(isTRUE(all.equal(by_gene(de_limma(sce, main_covariate = "group")), by_gene(expected))))
})

test_that("size factors of cells are not used for pseudobulks", {
  sce <- make_test_sce()
  run <- function(x) de_limma(x, aggregate_by = c("group", "donor"), main_covariate = "group")
  expected <- run(sce)
  SingleCellExperiment::sizeFactors(sce) <- seq(0.1, 5, length.out = ncol(sce))
  expect_same_results(run(sce), expected)
})

test_that("the returned object has raw counts, log values and gene annotations", {
  sce <- make_rare()
  SummarizedExperiment::rowData(sce)$symbol <- toupper(rownames(sce))
  res <- de_limma(sce, main_covariate = "group", min_pct = 50, return_object = TRUE)
  expect_equal(SummarizedExperiment::assayNames(res$sce), c("counts", "main"))
  expect_equal(assay(res$sce, "counts"), assay(sce)[1:900, ])
  expect_equal(SummarizedExperiment::rowData(res$sce)$symbol, toupper(rownames(sce)[1:900]))

  sc <- make_test_sce()
  res <- de_limma(sc, aggregate_by = c("group", "donor"), main_covariate = "group", min_pct = 0,
                  return_object = TRUE)
  expect_equal(assay(res$sce, "counts")[, "A.D1"], rowSums(assay(sc)[, sc$group == "A" & sc$donor == "D1"]))
  expect_equal(res$sce$ncells, rep(10, 12))
})
