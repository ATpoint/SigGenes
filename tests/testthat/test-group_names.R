test_that("names that only differ in special characters are not mixed up", {
  # All of these are 'CD4.' for make.names()
  messy <- c("CD4+", "CD4-", "CD4 ", "CD4.")
  plain <- c("A", "B", "C", "D")

  for (mode in c("pairwise", "average")) {
    res_messy <- de_limma(make_bulk(messy), main_covariate = "group", mode = mode)
    res_plain <- de_limma(make_bulk(plain), main_covariate = "group", mode = mode)

    expected <- if (mode == "pairwise") c(combn(messy, 2, paste, collapse = "_vs_")) else messy
    expect_named(res_messy$results, expected)
    expect_equal(unname(by_gene(res_messy)), unname(by_gene(res_plain)))
  }
})

test_that("any group name works", {
  messy <- c("1", "B cell", "T/NK (a-b)*2", "group", "γδ T", "if")
  res_messy <- de_limma(make_bulk(messy), main_covariate = "group")
  res_plain <- de_limma(make_bulk(LETTERS[1:6]), main_covariate = "group")
  expect_named(res_messy$results, c(combn(messy, 2, paste, collapse = "_vs_")))
  expect_equal(unname(by_gene(res_messy)), unname(by_gene(res_plain)))
})

test_that("any covariate name and level works", {
  sce <- make_bulk()
  expected <- de_limma(sce, main_covariate = "group", other_covariates = "donor")
  sce[["my group"]] <- sce$group
  sce[["donor-id (1)"]] <- paste0(sce$donor, "+/-")
  res <- de_limma(sce, main_covariate = "my group", other_covariates = "donor-id (1)")
  expect_same_results(res, expected)
})

test_that("a covariate can start with the name of the main covariate", {
  sce <- make_bulk()
  expected <- de_limma(sce, main_covariate = "group", other_covariates = "donor")
  sce$group_batch <- sce$donor
  expect_same_results(de_limma(sce, main_covariate = "group", other_covariates = "group_batch"), expected)
})

test_that("safe names are not visible in the returned object", {
  res <- de_limma(make_bulk(c("CD4+", "CD4-")), main_covariate = "group", return_object = TRUE)
  expect_setequal(res$sce$group, c("CD4+", "CD4-"))
})

test_that("delim must not be part of a group name", {
  sce <- make_bulk(c("A", "A_vs_B", "C"))
  expect_error(de_limma(sce, main_covariate = "group"), "is part of a group name")
  expect_length(de_limma(sce, main_covariate = "group", delim = "-vs-")$results, 3)
  expect_length(de_limma(sce, main_covariate = "group", mode = "average")$results, 3)
})
