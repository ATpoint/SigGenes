test_that("create_signatures returns a list", {
  sce <- make_test_sce()

  for (mode in c("pairwise", "average")) {
    res <- de_limma(
      x = sce,
      aggregate_by = c("group", "donor"),
      main_covariate = "group",
      other_covariates = "donor",
      prefilter_method = "none",
      mode = mode
    )

    sig <- create_signatures(res, signif_threshold = 0.9)

    expect_type(sig, "list")

    if (mode == "pairwise") {
      expect_true(all(vapply(sig, is.character, logical(1))))
    } else {
      expect_true(all(vapply(sig, is.data.frame, logical(1))))
    }
  }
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

  bad <- res
  bad$params$mode <- NULL
  expect_error(create_signatures(bad))

  bad <- res
  bad$params$delim <- NULL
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
    names(bad$results[[1]])[
      names(bad$results[[1]]) == column
    ] <- "missing_column"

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

  for (min_prop in list(0, 2, NA))
    expect_error(create_signatures(res, min_prop = min_prop),
                 "min_prop must")

  for (n in list(-1, 0, 2.5, NA))
    expect_error(create_signatures(res, n = n), "whole number")

  expect_error(create_signatures(res, exclude_groups = "not_existing"),
               "not a group: not_existing")

  expect_error(create_signatures(res, exclude_groups = c("A", "B")),
               "Not enough groups")

  expect_error(create_signatures(res, rank_method = "invalid"))
})

test_that("create_signatures finds the genes that are up in one group", {
  res <- de_limma(
    make_bulk(groups = c("CD4+", "CD4-", "B cell")),
    main_covariate = "group"
  )

  sig <- create_signatures(res)

  # make_bulk() increases 50 genes per group: 1-50, 51-100, 101-150
  expect_named(sig, c("CD4+", "CD4-", "B cell"))
  expect_gte(sum(paste0("g", 1:50) %in% sig[["CD4+"]]), 45)
  expect_gte(sum(paste0("g", 51:100) %in% sig[["CD4-"]]), 45)
  expect_gte(sum(paste0("g", 101:150) %in% sig[["B cell"]]), 45)
})

test_that("the Haemopedia data give known markers", {
  counts <- readRDS(
    system.file("extdata", "haemopedia_subset.rds", package = "SigGenes")
  )
  metadata <- data.frame(group = gsub("\\..*", "", colnames(counts)))

  res <- de_limma(
    counts, metadata,
    main_covariate = "group",
    prefilter_method = "filterByExpr",
    min_fc = 1.5
  )

  sig <- create_signatures(res, n = Inf)

  # CD8A, CD19 and MS4A1
  expect_true("ENSG00000153563" %in% sig$CD8T)
  expect_true(all(c("ENSG00000177455", "ENSG00000156738") %in% sig$NveB))
})

test_that("delim can have special characters", {
  sce <- make_bulk()
  expected <- create_signatures(de_limma(sce, main_covariate = "group"))

  for (delim in c(".", "|", "+", "(", "\\", " vs. ")) {
    res <- de_limma(sce, main_covariate = "group", delim = delim)
    expect_equal(create_signatures(res), expected)
  }
})

test_that("genes are ranked by t in the direction of each group", {
  res <- de_limma(make_bulk(), main_covariate = "group")
  sig <- create_signatures(res)

  # Ranking by t must be unaffected by ties in the p-values
  tied <- res
  for (i in names(tied$results))
    tied$results[[i]]$P.Value <- 0

  expect_equal(create_signatures(tied), sig)

  # With two groups, reverse the direction for the second group
  res <- de_limma(make_bulk(c("A", "B")), main_covariate = "group")
  tt <- res$results[[1]]

  up <- tt[which(tt$adj.P.Val < 0.05 & tt$logFC > 0), , drop = FALSE]
  down <- tt[which(tt$adj.P.Val < 0.05 & tt$logFC < 0), , drop = FALSE]

  expected <- list(
    A = head(as.character(up$Gene[order(up$t, decreasing = TRUE)]), 10),
    B = head(as.character(down$Gene[order(down$t)]), 10)
  )

  expect_equal(create_signatures(res, n = 10), expected)
})

test_that("the default of rank_method fits to the rank_column", {
  res <- de_limma(make_bulk(), main_covariate = "group")
  sig <- function(...) create_signatures(res, ...)

  expect_equal(
    sig(rank_column = "P.Value"),
    sig(rank_column = "P.Value", rank_method = "increasing")
  )

  expect_equal(
    sig(rank_column = "adj.P.Val"),
    sig(rank_column = "adj.P.Val", rank_method = "increasing")
  )

  expect_equal(
    sig(rank_column = "logFC"),
    sig(rank_column = "logFC", rank_method = "decreasing")
  )

  expect_equal(
    sig(),
    sig(rank_column = "t", rank_method = "decreasing")
  )
})

test_that("average results give the top genes of each table", {
  res <- de_limma(make_bulk(), main_covariate = "group", mode = "average")

  expected <- lapply(as.list(res$results), function(tt) {
    keep <- tt$adj.P.Val < 0.05 & tt$logFC > 0
    tt <- tt[which(keep), , drop = FALSE]
    tt[order(tt$t, decreasing = TRUE), , drop = FALSE]
  })

  expect_equal(create_signatures(res), lapply(expected, head, 100))
  expect_equal(create_signatures(res, n = Inf), expected)
  expect_equal(create_signatures(res, n = 5), lapply(expected, head, 5))

  expect_equal(
    create_signatures(res, exclude_groups = "B"),
    lapply(expected[c("A", "C")], head, 100)
  )

  strict <- lapply(as.list(res$results), function(tt) {
    keep <- tt$adj.P.Val < 1e-5 & tt$logFC > 1.5
    tt <- tt[which(keep), , drop = FALSE]
    tt[order(tt$t, decreasing = TRUE), , drop = FALSE]
  })

  expect_equal(
    create_signatures(res, signif_threshold = 1e-5, effect_threshold = 1.5),
    lapply(strict, head, 100)
  )
})

test_that("average results respect the ranking column and direction", {
  res <- de_limma(make_bulk(), main_covariate = "group", mode = "average")

  for (column in c("t", "logFC", "P.Value", "adj.P.Val")) {
    for (method in c("increasing", "decreasing")) {
      expected <- lapply(as.list(res$results), function(tt) {
        keep <- tt$adj.P.Val < 0.05 & tt$logFC > 0
        tt <- tt[which(keep), , drop = FALSE]
        tt[order(tt[[column]], decreasing = method == "decreasing"),
           , drop = FALSE]
      })

      expect_equal(
        create_signatures(res, n = Inf, rank_column = column,
                          rank_method = method),
        expected
      )
    }
  }
})

test_that("average signatures retain all original result columns", {
  res <- de_limma(make_bulk(), main_covariate = "group", mode = "average")
  sig <- create_signatures(res)

  expect_named(sig, names(res$results))

  for (group in names(sig)) {
    expect_s3_class(sig[[group]], "data.frame")
    expect_identical(colnames(sig[[group]]),
                     colnames(res$results[[group]]))
  }
})

test_that("groups without signature genes are empty", {
  res <- de_limma(make_bulk(), main_covariate = "group", mode = "pairwise")

  expect_equal(
    create_signatures(res, signif_threshold = 0),
    list(A = character(0), B = character(0), C = character(0))
  )

  res <- de_limma(make_bulk(), main_covariate = "group", mode = "average")

  expected <- lapply(as.list(res$results), function(tt) {
    tt[0, , drop = FALSE]
  })

  expect_equal(create_signatures(res, signif_threshold = 0), expected)
})

test_that("average signatures are limited to 100 genes by default", {
  res <- de_limma(make_bulk(), main_covariate = "group", mode = "average")
  res$params$min_pct <- 0

  # Make all genes eligible for signature creation
  for (i in names(res$results)) {
    res$results[[i]]$adj.P.Val <- 0
    res$results[[i]]$logFC <- 1
  }

  full <- create_signatures(res, n = Inf)
  sig <- create_signatures(res)

  expect_true(all(vapply(full, nrow, integer(1)) > 100L))
  expect_true(all(vapply(sig, nrow, integer(1)) == 100L))
  expect_equal(sig, lapply(full, head, 100))
})

test_that("pairwise signatures are limited to 100 genes by default", {
  res <- de_limma(
    make_bulk(c("A", "B")),
    main_covariate = "group",
    mode = "pairwise"
  )
  res$params$min_pct <- 0

  # Make all genes eligible for the first group
  res$results[[1]]$adj.P.Val <- 0
  res$results[[1]]$logFC <- 1

  full <- create_signatures(res, n = Inf)
  sig <- create_signatures(res)

  expect_gt(length(full$A), 100)
  expect_length(sig$A, 100)
  expect_equal(sig, lapply(full, head, 100))
})

test_that("min_prop, n and exclude_groups work for pairwise results", {
  res <- de_limma(make_bulk(LETTERS[1:4]), main_covariate = "group")

  up <- function(tt, sign) {
    tt$Gene[which(tt$adj.P.Val < 0.05 & sign * tt$logFC > 0)]
  }

  higher <- table(c(
    up(res$results$A_vs_B, 1),
    up(res$results$A_vs_C, 1),
    up(res$results$A_vs_D, 1)
  ))

  expect_setequal(
    create_signatures(res, n = Inf)$A,
    names(higher)[higher == 3]
  )

  expect_setequal(
    create_signatures(res, n = Inf, min_prop = 0.67)$A,
    names(higher)[higher >= 2]
  )

  expect_setequal(
    create_signatures(res, n = Inf, min_prop = 0.1)$A,
    names(higher)[higher >= 1]
  )

  expect_equal(
    create_signatures(res, n = 5)$A,
    head(create_signatures(res, n = Inf)$A, 5)
  )

  expect_setequal(
    create_signatures(res, n = Inf, exclude_groups = c("C", "D"))$A,
    up(res$results$A_vs_B, 1)
  )
})
