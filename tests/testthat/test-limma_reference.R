# de_limma must give the same results as the analysis written by hand with edgeR and limma

reference <- function(sce, formula, contrast, trend = TRUE, fc = 1, weights = FALSE) {
  y <- edgeR::normLibSizes(edgeR::DGEList(assay(sce)))
  logcpm <- edgeR::cpm(y, log = TRUE)
  design <- model.matrix(formula, data.frame(colData(sce)))
  w <- if (weights) limma::arrayWeights(logcpm, design)
  fit <- limma::lmFit(logcpm, design, weights = w)
  fit <- limma::contrasts.fit(fit, limma::makeContrasts(contrasts = contrast, levels = design))
  limma::topTreat(limma::treat(fit, fc = fc, trend = trend), number = Inf, confint = TRUE)
}

expect_same_as_reference <- function(result, reference) {
  result <- result[match(rownames(reference), result$Gene), ]
  for (i in colnames(reference)) expect_equal(result[[i]], reference[[i]])
}

test_that("pairwise results are the same as with limma", {
  sce <- make_bulk()
  res <- de_limma(sce, main_covariate = "group", min_fc = 1.2)
  expect_same_as_reference(res$results$A_vs_C, reference(sce, ~ 0 + group, "groupA-groupC", fc = 1.2))
})

test_that("average results are the same as with limma", {
  sce <- make_bulk()
  res <- de_limma(sce, main_covariate = "group", mode = "average")
  expect_same_as_reference(res$results$B, reference(sce, ~ 0 + group, "groupB-(groupA+groupC)/2"))
})

test_that("covariates, weights and ordinary moderation are the same as with limma", {
  sce <- make_bulk()
  res <- de_limma(sce, main_covariate = "group", other_covariates = "donor", use_weights = TRUE,
                  limma_method = "ordinary")
  expected <- reference(sce, ~ 0 + group + donor, "groupA-groupB", trend = FALSE, weights = TRUE)
  expect_same_as_reference(res$results$A_vs_B, expected)
})
