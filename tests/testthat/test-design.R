test_that("numeric groups are treated as categories", {
  sce <- make_bulk()
  sce$cluster <- rep(c(10, 2, 1), each = 4)
  res <- de_limma(sce, main_covariate = "cluster")
  expect_named(res$results, c("1_vs_2", "1_vs_10", "2_vs_10"))
  expected <- de_limma(sce, main_covariate = "group")$results$B_vs_C
  table <- res$results$`1_vs_2`
  expect_equal(table$logFC[match(expected$Gene, table$Gene)], -expected$logFC)
})

test_that("numeric covariates are continuous and this is reported", {
  sce <- make_bulk()
  sce$id <- rep(1:4, 3)
  expect_message(res <- de_limma(sce, main_covariate = "group", other_covariates = "id"), "continuous: id")
  sce$id <- factor(sce$id)
  expect_no_message(res2 <- de_limma(sce, main_covariate = "group", other_covariates = "id"))
  expect_same_results(res2, de_limma(sce, main_covariate = "group", other_covariates = "donor"))
  expect_false(isTRUE(all.equal(by_gene(res), by_gene(res2))))
})

test_that("unused factor levels are ignored", {
  sce <- make_bulk()
  expected <- de_limma(sce[, sce$group != "C"], main_covariate = "group", other_covariates = "donor")
  sce$group <- factor(sce$group)
  sce$donor <- factor(sce$donor, levels = paste0("D", 1:9))
  res <- de_limma(sce[, sce$group != "C"], main_covariate = "group", other_covariates = "donor")
  expect_named(res$results, "A_vs_B")
  expect_same_results(res, expected)
})

test_that("factor levels define the order of the comparisons", {
  sce <- make_bulk()
  sce$group <- factor(sce$group, levels = c("C", "A", "B"))
  expect_named(de_limma(sce, main_covariate = "group")$results, c("C_vs_A", "C_vs_B", "A_vs_B"))
})

test_that("designs that cannot be tested give a clear error", {
  expect_error(de_limma(make_bulk("A"), main_covariate = "group"), "at least two groups")
  expect_error(de_limma(make_bulk(n = 1), main_covariate = "group"), "not enough replicates")

  sce <- make_bulk()
  sce$confounded <- sce$group
  expect_error(de_limma(sce, main_covariate = "group", other_covariates = "confounded"), "not full rank")

  sce$group[1] <- NA
  expect_error(de_limma(sce, main_covariate = "group"), "must not contain missing values")
})

test_that("a group without replicates works if others have them", {
  res <- de_limma(make_bulk()[, -(1:3)], main_covariate = "group")
  expect_false(anyNA(res$results$A_vs_B))
})

test_that("sample weights are only used on request", {
  sce <- make_bulk()
  expected <- de_limma(sce, main_covariate = "group")
  sce$sample_weights <- rep(c(1, 1, 1, 0.01), 3)
  expect_same_results(de_limma(sce, main_covariate = "group"), expected)

  res <- de_limma(sce, main_covariate = "group", use_weights = TRUE, return_object = TRUE)
  expect_false(isTRUE(all.equal(by_gene(res), by_gene(expected))))
  expect_false(isTRUE(all.equal(unname(res$sce$sample_weights), rep(c(1, 1, 1, 0.01), 3))))
})
