test_that("get_pexpr gives the percentage per group", {
  data <- rbind(a = c(0, 1, 2, 3), b = c(0, 0, 0, 5))
  group <- c("y", "y", "x", "x")
  expect_equal(get_pexpr(data, group), data.frame(x = c(100, 50), y = c(50, 0), row.names = c("a", "b")))
  # With a threshold larger than zero it is 'larger or equal'
  expect_equal(get_pexpr(data, group, threshold = 3)$x, c(50, 50))
  expect_equal(get_pexpr(as(data, "CsparseMatrix"), group, threshold = 3)$x, c(50, 50))
  expect_error(get_pexpr(data, group[-1]), "ncol")
  expect_error(get_pexpr(data, c(NA, group[-1])), "missing")
  expect_error(get_pexpr(data, group, threshold = -1), "non-negative")
})

test_that("aggregate_to_pseudobulk sums the counts of the right cells", {
  counts <- matrix(1:8, nrow = 2, dimnames = list(c("a", "b"), NULL))
  metadata <- data.frame(group = c("y", "x", "y", "x"), donor = "D1")
  res <- aggregate_to_pseudobulk(counts, metadata, c("group", "donor"))
  expect_equal(colnames(res$counts), c("y.D1", "x.D1"))
  expect_equal(unname(res$counts), cbind(c(1 + 5, 2 + 6), c(3 + 7, 4 + 8)))
  expect_equal(res$metadata$ncells, c(2, 2))

  ambiguous <- data.frame(a = c("1.1", "1", "1", "1"), b = c("1", "1.1", "2", "3"))
  expect_error(aggregate_to_pseudobulk(counts, ambiguous, c("a", "b")), "not unique")
})

test_that("make_design returns one column per group with the original names", {
  metadata <- data.frame(group = factor(c("a+", "a+", "a-", "a-"), levels = c("a-", "a+", "unused")),
                         batch = c("1", "2", "1", "2"))
  design <- make_design("group", "batch", metadata)
  expect_equal(colnames(design), c("a-", "a+", "batch2"))
  expect_equal(unname(design[, "a+"]), c(1, 1, 0, 0))
  expect_equal(attr(design, "formula"), "~0 + group + batch")
  expect_error(make_design("missing", metadata = metadata), "Not all covariates")
})

test_that("get_pexpr gives the same with a threshold for dense and sparse matrices", {
  set.seed(1)
  x <- matrix(rpois(2000, 1), 20, dimnames = list(paste0("g", 1:20), NULL))
  group <- rep(c("A", "B"), 50)
  for (threshold in c(0.5, 1, 2, 3)) {
    expected <- data.frame(A = rowMeans(x[, group == "A"] >= threshold) * 100,
                           B = rowMeans(x[, group == "B"] >= threshold) * 100)
    expect_equal(get_pexpr(x, group, threshold), expected)
    expect_equal(get_pexpr(Matrix::Matrix(x, sparse = TRUE), group, threshold), expected)
    expect_equal(get_pexpr(as(Matrix::Matrix(x, sparse = TRUE), "RsparseMatrix"), group, threshold), expected)
  }
})
