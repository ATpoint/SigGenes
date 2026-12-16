test_that("create_signatures returns a list", {
  sce <- make_test_sce()

  res <- de_limma(
    x = sce,
    aggregate_by = c("group", "donor"),
    main_covariate = "group",
    other_covariates = "donor",
    prefilter_method = "none"
  )

  sig <- create_signatures(res, signif_threshold = 0.9)

  expect_type(sig, "list")
})

test_that("create_signatures requires expected result structure", {
  sce <- make_test_sce()

  res <- de_limma(
    x = sce,
    aggregate_by = c("group", "donor"),
    main_covariate = "group",
    other_covariates = "donor",
    prefilter_method = "none"
  )

  bad <- res
  bad$params <- NULL
  expect_error(create_signatures(bad))

  bad <- res
  bad$results <- NULL
  expect_error(create_signatures(bad))

  bad <- res
  bad$params$min_pct <- NULL
  expect_error(create_signatures(bad))
})

test_that("create_signatures requires expected result columns", {
  sce <- make_test_sce()

  res <- de_limma(
    x = sce,
    aggregate_by = c("group", "donor"),
    main_covariate = "group",
    other_covariates = "donor",
    prefilter_method = "none"
  )

  for (column in c("logFC", "adj.P.Val", "t", "Gene")) {
    bad <- res
    names(bad$results[[1]])[names(bad$results[[1]]) == column] <- "missing_column"
    expect_error(create_signatures(bad))
  }
})

test_that("create_signatures validates arguments", {
  sce <- make_test_sce()

  res <- de_limma(
    x = sce,
    aggregate_by = c("group", "donor"),
    main_covariate = "group",
    other_covariates = "donor",
    prefilter_method = "none"
  )

  for (min_prop in list(0, 2, NA)) expect_error(create_signatures(res, min_prop = min_prop), "min_prop must")
  for (n in list(-1, 0, 2.5, NA)) expect_error(create_signatures(res, n = n), "whole number")
  expect_error(create_signatures(res, exclude_groups = "not_existing"), "not a group: not_existing")
  expect_error(create_signatures(res, exclude_groups = c("A", "B")), "Not enough groups")
})

test_that("create_signatures finds the genes that are up in one group", {
  res <- de_limma(make_bulk(groups = c("CD4+", "CD4-", "B cell")), main_covariate = "group")
  sig <- create_signatures(res)

  # make_bulk() increases 50 genes per group: 1-50, 51-100, 101-150
  expect_named(sig, c("CD4+", "CD4-", "B cell"))
  expect_gte(sum(paste0("g", 1:50) %in% sig[["CD4+"]]), 45)
  expect_gte(sum(paste0("g", 51:100) %in% sig[["CD4-"]]), 45)
  expect_gte(sum(paste0("g", 101:150) %in% sig[["B cell"]]), 45)
})

test_that("the Haemopedia data give known markers", {
  counts <- readRDS(system.file("extdata", "haemopedia_subset.rds", package = "SigGenes"))
  metadata <- data.frame(group = gsub("\\..*", "", colnames(counts)))

  res <- de_limma(counts, metadata, main_covariate = "group", prefilter_method = "filterByExpr",
                  min_fc = 1.5)
  sig <- create_signatures(res)

  # CD8A, CD19 and MS4A1
  expect_true("ENSG00000153563" %in% sig$CD8T)
  expect_true(all(c("ENSG00000177455", "ENSG00000156738") %in% sig$NveB))
})

test_that("delim can have special characters", {
  sce <- make_bulk()
  expected <- create_signatures(de_limma(sce, main_covariate = "group"))
  for (delim in c(".", "|", "+", "(", "\\", " vs. "))
    expect_equal(create_signatures(de_limma(sce, main_covariate = "group", delim = delim)), expected)
})

test_that("genes are ranked by t in the direction of each group, also if p-values are zero", {
  res <- de_limma(make_bulk(), main_covariate = "group")
  sig <- create_signatures(res)

  tied <- res
  for (i in names(tied$results)) tied$results[[i]]$P.Value <- 0
  expect_equal(create_signatures(tied), sig)

  # With two groups, the signatures are the top and the bottom of the table
  res <- de_limma(make_bulk(c("A", "B")), main_covariate = "group")
  sig <- create_signatures(res, n = 10)
  expect_equal(sig, list(A = head(res$results[[1]]$Gene, 10), B = rev(tail(res$results[[1]]$Gene, 10))))
})

test_that("the default of rank_method fits to the rank_column", {
  res <- de_limma(make_bulk(), main_covariate = "group")
  sig <- function(...) create_signatures(res, ...)

  expect_equal(sig(rank_column = "P.Value"), sig(rank_column = "P.Value", rank_method = "increasing"))
  expect_equal(sig(rank_column = "logFC"), sig(rank_column = "logFC", rank_method = "decreasing"))
  expect_equal(sig(rank_column = "P.Value"), sig())
})

test_that("average results give the top genes of each table", {
  res <- de_limma(make_bulk(), main_covariate = "group", mode = "average")
  expected <- lapply(as.list(res$results), function(x) x$Gene[x$adj.P.Val < 0.05 & x$logFC > 0])

  expect_equal(create_signatures(res), expected)
  expect_equal(create_signatures(res, n = 5), lapply(expected, head, 5))
  expect_equal(create_signatures(res, exclude_groups = "B"), expected[c("A", "C")])

  strict <- lapply(as.list(res$results), function(x) x$Gene[x$adj.P.Val < 1e-5 & x$logFC > 1.5])
  expect_equal(create_signatures(res, signif_threshold = 1e-5, effect_threshold = 1.5), strict)
})

test_that("groups without signature genes are empty", {
  for (mode in c("pairwise", "average")) {
    res <- de_limma(make_bulk(), main_covariate = "group", mode = mode)
    expect_equal(create_signatures(res, signif_threshold = 0),
                 list(A = character(0), B = character(0), C = character(0)))
  }
})

test_that("min_prop, n and exclude_groups work for pairwise results", {
  res <- de_limma(make_bulk(LETTERS[1:4]), main_covariate = "group")
  up <- function(tt, sign) tt$Gene[tt$adj.P.Val < 0.05 & sign * tt$logFC > 0]
  higher <- table(c(up(res$results$A_vs_B, 1), up(res$results$A_vs_C, 1), up(res$results$A_vs_D, 1)))

  expect_setequal(create_signatures(res)$A, names(higher)[higher == 3])
  expect_setequal(create_signatures(res, min_prop = 0.67)$A, names(higher)[higher >= 2])
  expect_setequal(create_signatures(res, min_prop = 0.1)$A, names(higher)[higher >= 1])
  expect_equal(create_signatures(res, n = 5)$A, head(create_signatures(res)$A, 5))
  expect_setequal(create_signatures(res, exclude_groups = c("C", "D"))$A, up(res$results$A_vs_B, 1))
})
