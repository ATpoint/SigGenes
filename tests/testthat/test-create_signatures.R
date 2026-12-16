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

  for (column in c("logFC", "adj.P.Val", "P.Value", "Gene")) {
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

  expect_error(create_signatures(res, min_prop = 2))
  expect_error(create_signatures(res, n = -1))
  expect_error(create_signatures(res, exclude_groups = "not_existing"))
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
