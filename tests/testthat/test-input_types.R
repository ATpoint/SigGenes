test_that("all matrix-like inputs give the same results as a SingleCellExperiment", {
  sce <- make_bulk()
  counts <- assay(sce)
  metadata <- data.frame(colData(sce))
  expected <- de_limma(sce, main_covariate = "group")
  gene_column <- data.frame(symbol = rownames(counts), counts)

  inputs <- list(
    matrix = counts,
    sparse = as(counts, "CsparseMatrix"),
    data.frame = data.frame(counts),
    gene_column = gene_column,
    gene_column_last = gene_column[, c(2:13, 1)]
  )
  if (requireNamespace("data.table", quietly = TRUE))
    inputs$data.table <- data.table::as.data.table(gene_column)

  for (i in names(inputs))
    expect_same_results(de_limma(inputs[[i]], metadata, main_covariate = "group"), expected)
})

test_that("metadata can be a DataFrame and needs no row names", {
  sce <- make_bulk()
  expected <- de_limma(sce, main_covariate = "group")
  for (metadata in list(colData(sce), data.frame(group = sce$group)))
    expect_same_results(de_limma(assay(sce), metadata, main_covariate = "group"), expected)
})

test_that("a SummarizedExperiment works", {
  sce <- make_bulk()
  se <- SummarizedExperiment::SummarizedExperiment(assays(sce), colData = colData(sce))
  expect_same_results(de_limma(se, main_covariate = "group"), de_limma(sce, main_covariate = "group"))
})

test_that("a SpatialExperiment works, with and without aggregation", {
  skip_if_not_installed("SpatialExperiment")
  sce <- make_test_sce()
  SummarizedExperiment::rowData(sce)$symbol <- toupper(rownames(sce))
  spe <- SpatialExperiment::SpatialExperiment(
    assays = assays(sce), colData = colData(sce), rowData = SummarizedExperiment::rowData(sce),
    spatialCoords = matrix(runif(2 * ncol(sce)), ncol = 2, dimnames = list(NULL, c("x", "y")))
  )
  run <- function(x, ...) de_limma(x, main_covariate = "group", return_object = TRUE, ...)
  expect_same_results(run(spe), run(sce))

  res <- run(spe, aggregate_by = c("group", "donor"))
  expect_same_results(res, run(sce, aggregate_by = c("group", "donor")))
  expect_equal(SummarizedExperiment::rowData(res$sce)$symbol, toupper(rownames(res$sce)))

  sizeFactors(spe) <- sizeFactors(sce) <- seq(0.5, 2, length.out = ncol(sce))
  expect_same_results(run(spe), run(sce))
})

test_that("metadata cannot be given in addition to the colData", {
  sce <- make_bulk()
  expect_error(de_limma(sce, metadata = colData(sce), main_covariate = "group"), "taken from x")
  expect_error(de_limma(sce, size_factors = rep(1, 12), main_covariate = "group"), "taken from x")
})

test_that("sparse and dense single cells give the same pseudobulk results", {
  sce <- make_test_sce()
  sparse <- sce
  assay(sparse) <- as(assay(sce), "CsparseMatrix")
  run <- function(x) {
    de_limma(x, aggregate_by = c("group", "donor"), main_covariate = "group", min_pct = 10, min_expr = 2)
  }
  expect_same_results(run(sparse), run(sce))
})

test_that("samples in a different order than the metadata are detected", {
  sce <- make_bulk()
  metadata <- data.frame(colData(sce))
  expect_error(de_limma(assay(sce), metadata[12:1, ], main_covariate = "group"), "not identical")
  expect_error(de_limma(assay(sce), metadata[1:5, ], main_covariate = "group"), "one row per column")
})

test_that("invalid input is detected", {
  sce <- make_bulk()
  metadata <- data.frame(colData(sce))
  text <- data.frame(id = rownames(sce), symbol = rownames(sce), assay(sce))
  expect_error(de_limma(text, metadata, main_covariate = "group"), "several non-numeric columns")
  expect_error(de_limma(1:10, metadata, main_covariate = "group"), "matrix-like")
  expect_error(de_limma(matrix("a", 2, 12), metadata, main_covariate = "group"), "must be numeric")
  expect_error(de_limma(assay(sce), as.list(metadata), main_covariate = "group"), "must be a data.frame")
  expect_error(de_limma(sce, main_covariate = "group", foo = 1), "unused argument")
})

test_that("duplicated gene names are renamed with a warning", {
  sce <- make_bulk()
  expected <- de_limma(sce, main_covariate = "group")
  rownames(sce)[2:3] <- "g1"

  expect_warning(res <- de_limma(sce, main_covariate = "group", return_object = TRUE), "renamed.*g1")
  table <- res$results$A_vs_B
  expect_true(all(c("g1", "g1.1", "g1.2") %in% table$Gene))
  expect_false(anyNA(table))
  expect_equal(table$logFC[table$Gene == "g1.1"],
               expected$results$A_vs_B$logFC[expected$results$A_vs_B$Gene == "g2"])
})

test_that("missing gene names are handled", {
  sce <- make_bulk()
  metadata <- data.frame(group = sce$group)
  expect_warning(res <- de_limma(unname(assay(sce)), metadata, main_covariate = "group"), "row numbers")
  expect_true("1000" %in% res$results$A_vs_B$Gene)
  rownames(sce)[1] <- NA
  expect_error(de_limma(assay(sce), metadata, main_covariate = "group"), "must not be missing")
})
