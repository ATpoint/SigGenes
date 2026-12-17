#' Differential expression analysis with limma
#'
#' Performs differential analysis between all groups of a main covariate. The input may be aggregated
#' to pseudobulk samples, converted from counts to log2 counts per million, or used directly if it
#' already contains prefiltered values on the log2 scale. The main use case is bulk and single-cell
#' RNA-seq, but any count data, or log2-scale data with `use_directly`, can be used.
#'
#' Pairwise comparisons test every level of `main_covariate` against every other level. Average
#' comparisons test each level against the average of all remaining levels.
#'
#' Group names can contain any characters, such as `CD4+` and `CD4-`.
#'
#' Genes that are zero in all samples cannot be tested. If not removed by the prefiltering they are
#' reported with a logFC of 0 and a p-value of 1.
#'
#' @param x Either a `SingleCellExperiment`, `SpatialExperiment` or `SummarizedExperiment`, or any
#'   matrix-like object with genes in rows and samples or cells in columns, such as a matrix, sparse
#'   matrix, data.frame or data.table. A data.frame or data.table may have one text column, which is
#'   used as gene names.
#' @param use_assay Character scalar specifying the assay to use. Defaults to `"counts"`.
#' @param metadata A data.frame with one row per column of `x`, in the same order. If both `x` and
#'   `metadata` have sample names, then these must be identical.
#' @param aggregate_by Optional character vector naming columns in the metadata used to aggregate
#'   cells into pseudobulk samples. All model covariates must be part of it.
#' @param use_directly Logical scalar. If `TRUE`, `x` is used directly for testing and is assumed
#'   to be prefiltered and on the log2 scale. Normalization and `prefilter_method` are skipped. Cannot
#'   be combined with `aggregate_by`, because pseudobulks are sums of counts.
#' @param limma_method Moderation method passed to `limma::treat`. Either `"trend"` to use
#'   intensity-dependent empirical Bayes moderation or `"ordinary"` for ordinary empirical Bayes
#'   moderation.
#' @param prefilter_method Gene-filtering method. One of `"percent_expressed"`, `"filterByExpr"`,
#'   or `"none"`. `"percent_expressed"` only uses the filter defined by `min_pct`.
#' @param mode Contrast mode. `"pairwise"` performs all pairwise comparisons. `"average"` compares
#'   each group against the average of all remaining groups.
#' @param main_covariate Character scalar naming the primary grouping variable in the metadata. It
#'   is always treated as categorical.
#' @param other_covariates Optional character vector naming additional model covariates in the
#'   metadata. Numeric covariates are treated as continuous.
#' @param min_pct Numeric scalar greater than or equal to zero. Minimum percentage of expressing
#'   cells (or samples) required in at least one group. It is applied in addition to
#'   `prefilter_method = "filterByExpr"`. With `prefilter_method = "none"` or `use_directly = TRUE` it
#'   is only applied if set explicitly. Pairwise and average results then only contain genes that reach
#'   it in one of the two sides that are compared. Use 0 to turn it off.
#' @param min_expr Numeric scalar greater than or equal to zero. Expression threshold passed to
#'   `get_pexpr()`.
#' @param min_fc Numeric scalar greater than or equal to one. Minimum fold-change threshold on the
#'   non-log scale passed to `limma::treat`.
#' @param use_weights Logical scalar. If `TRUE`, sample weights are estimated with
#'   `limma::arrayWeights`.
#' @param delim Character scalar used to separate group names in pairwise contrast names. Must not
#'   be part of any group name. Defaults to `"_vs_"`.
#' @param size_factors Optional numeric vector with one size factor per column of `x`. By default,
#'   normalization factors are calculated with `edgeR::normLibSizes`. Not used for pseudobulks. For
#'   a `SingleCellExperiment` this is set automatically, see below.
#' @param return_object Logical scalar. If `TRUE`, a `SingleCellExperiment` with the filtered
#'   counts (assay "counts"), and the log2 values used for testing (assay "main"), is included in
#'   the output.
#' @param verbose Logical scalar. If `TRUE`, progress messages are printed.
#' @param ... For a `SingleCellExperiment`, all the arguments of the matrix method except for
#'   `metadata` and `size_factors`. These are taken from the object, which means that existing size
#'   factors, or else a column "norm.factors" in the `colData`, are used for normalization.
#'
#' @return A `SimpleList` containing:
#' \itemize{
#'   \item `results`: a `SimpleList` of differential-expression tables, one per contrast.
#'     In mode `pairwise` it is every possible pairwise contrast between the group levels.
#'     In mode `average` it s each group level vs the average of all other levels.
#'   \item `params`: parameters and model information used for the analysis.
#'   \item `sce`: the processed `SingleCellExperiment`, included only when `return_object = TRUE`.
#' }
#'
#' @examples
#' library(SingleCellExperiment)
#'
#' set.seed(1)
#' sce <- mockSCE(ncells = 1000, ngenes = 1000, nspikes = 0)
#' sce$group <- rep(LETTERS[1:4], each = 250)
#' sce$donor <- rep(LETTERS[1:4], 250)
#'
#' res <- de_limma(sce, aggregate_by = c("group", "donor"), main_covariate = "group",
#'                 other_covariates = "donor", mode = "pairwise")
#'
#' # The same with a matrix and a data.frame
#' res <- de_limma(counts(sce), metadata = data.frame(colData(sce)),
#'                 aggregate_by = c("group", "donor"), main_covariate = "group",
#'                 other_covariates = "donor", mode = "pairwise")
#'
#' res <- de_limma(sce, aggregate_by = c("group", "donor"), main_covariate = "group",
#'                 other_covariates = "donor", mode = "average")
#' @importFrom methods setGeneric setMethod
#' @export
setGeneric("de_limma", function(x, ...) standardGeneric("de_limma"))

#' @rdname de_limma
#' @importFrom edgeR cpm filterByExpr normLibSizes
#' @importFrom limma arrayWeights
#' @importFrom Matrix colSums rowSums
#' @importFrom S4Vectors DataFrame SimpleList
#' @importFrom SingleCellExperiment SingleCellExperiment
#' @importFrom stats p.adjust setNames
#' @export
setMethod("de_limma", "ANY", function(
    x, metadata, aggregate_by = NULL, use_directly = FALSE, limma_method = c("trend", "ordinary"),
    prefilter_method = c("percent_expressed", "filterByExpr", "none"),
    mode = c("pairwise", "average"), main_covariate, other_covariates = NULL,
    min_pct = 25, min_expr = 0, min_fc = 1, use_weights = FALSE, delim = "_vs_",
    size_factors = NULL, return_object = FALSE, verbose = FALSE) {

  # Check arguments
  if (missing(metadata)) stop("metadata is required if x is a matrix-like object")

  x <- .check_expression(x)
  metadata <- .check_metadata(metadata, x)

  is_flag <- function(a) is.logical(a) && length(a) == 1L && !is.na(a)
  is_string <- function(a) is.character(a) && length(a) == 1L && !is.na(a)
  is_number <- function(a, min) is.numeric(a) && length(a) == 1L && !is.na(a) && a >= min
  is_column <- function(a) is.character(a) && length(a) > 0L && all(a %in% colnames(metadata))

  stopifnot(
    "main_covariate must name one column in the metadata" =
      is_string(main_covariate) && is_column(main_covariate),
    "other_covariates must contain column names from the metadata" =
      is.null(other_covariates) || is_column(other_covariates),
    "aggregate_by must contain column names from the metadata" =
      is.null(aggregate_by) || is_column(aggregate_by),
    "aggregate_by must contain main_covariate and all other_covariates" =
      is.null(aggregate_by) || all(c(main_covariate, other_covariates) %in% aggregate_by),
    "min_pct must be a numeric scalar greater than or equal to zero" = is_number(min_pct, 0),
    "min_expr must be a numeric scalar greater than or equal to zero" = is_number(min_expr, 0),
    "min_fc must be a numeric scalar greater than or equal to one" = is_number(min_fc, 1),
    "use_directly must be TRUE or FALSE" = is_flag(use_directly),
    "use_directly cannot be combined with aggregate_by, as pseudobulks are sums of counts" =
      !use_directly || is.null(aggregate_by),
    "use_weights must be TRUE or FALSE" = is_flag(use_weights),
    "return_object must be TRUE or FALSE" = is_flag(return_object),
    "verbose must be TRUE or FALSE" = is_flag(verbose),
    "delim must be a non-empty character scalar" = is_string(delim) && nzchar(delim),
    "size_factors must contain one positive number per column of x" = is.null(size_factors) ||
      (is.numeric(size_factors) && length(size_factors) == ncol(x) && all(size_factors > 0))
  )

  limma_method <- match.arg(limma_method)
  prefilter_method <- match.arg(prefilter_method)
  mode <- match.arg(mode)
  if (use_directly) prefilter_method <- "none"

  # The default of min_pct must not remove genes if no filtering was requested
  if (prefilter_method == "none" && missing(min_pct)) min_pct <- 0

  # Groups in the order in which they are compared
  if (anyNA(data.frame(metadata[, c(main_covariate, other_covariates), drop = FALSE])))
    stop("main_covariate and other_covariates must not contain missing values")

  group <- metadata[[main_covariate]]
  if (is.character(group)) group <- factor(group, levels = unique(group))
  group <- droplevels(as.factor(group))
  groups <- levels(group)

  if (length(groups) < 2L) stop("main_covariate must have at least two groups")
  if (mode == "pairwise" && any(grepl(delim, groups, fixed = TRUE)))
    stop("delim '", delim, "' is part of a group name, use a different one")

  is_continuous <- vapply(other_covariates, function(i) is.numeric(metadata[[i]]), logical(1))
  if (any(is_continuous))
    message("Numeric, hence treated as continuous: ", toString(other_covariates[is_continuous]),
            ". Use factor() if these are categories.")

  # Percentage of expressing cells, always based on the data before aggregation
  use_pct <- prefilter_method == "percent_expressed" || min_pct > 0
  if (use_pct) {
    if (verbose) message("Calculating percentage of expressing cells")
    pct <- as.matrix(get_pexpr(x, group, threshold = min_expr, digits = 2))
  }

  if (!is.null(aggregate_by)) {
    if (verbose) message("Aggregating to pseudobulk")
    pseudobulk <- aggregate_to_pseudobulk(x, metadata, aggregate_by)
    x <- pseudobulk$counts
    metadata <- DataFrame(pseudobulk$metadata, check.names = FALSE)
    size_factors <- NULL
    rm(pseudobulk)
  }

  # limma needs valid names, so use safe versions internally and translate back at the end
  design <- make_design(main_covariate, other_covariates, metadata)
  formula <- attr(design, "formula")
  safe_names <- setNames(make.names(colnames(design), unique = TRUE), colnames(design))
  colnames(design) <- safe_names

  if (nrow(design) <= ncol(design))
    stop("No residual degrees of freedom, there are not enough replicates for this design")

  # Prefiltering
  keep <- rep(TRUE, nrow(x))
  if (prefilter_method == "filterByExpr") keep <- filterByExpr(x, design = design)
  if (use_pct) keep <- keep & rowSums(pct >= min_pct) > 0

  if (sum(keep) == 0) stop("No genes left after prefiltering")
  if (sum(keep) < 50) warning("Fewer than 50 genes left after prefiltering")

  x <- x[keep, , drop = FALSE]
  if (use_pct) pct <- pct[keep, , drop = FALSE]

  # Genes without any counts have no variance, which would disturb the testing
  testable <- if (use_directly) rep(TRUE, nrow(x)) else rowSums(x) > 0
  if (!any(testable)) stop("All genes are zero in all samples")

  # Normalization
  if (use_directly) {
    logcpm <- as.matrix(x)
  } else {
    if (verbose) message("Normalizing")
    metadata$lib.size <- colSums(x)
    metadata$norm.factors <- if (is.null(size_factors)) {
      as.numeric(normLibSizes(x))
    } else {
      .sf2nf(size_factors, metadata$lib.size)
    }
    logcpm <- cpm(x, lib.size = metadata$lib.size * metadata$norm.factors, log = TRUE)
  }

  # Table for the genes that cannot be tested, they are not part of the model
  n <- sum(!testable)
  untested <- data.frame(logFC = rep(0, n), CI.L = rep(0, n), CI.R = rep(0, n),
                         AveExpr = rowMeans(logcpm[!testable, , drop = FALSE]), t = rep(0, n),
                         P.Value = rep(1, n), adj.P.Val = rep(1, n),
                         row.names = rownames(logcpm)[!testable])

  # Both can be large for single cells, so only keep what is needed
  sce <- if (return_object) {
    assays <- if (use_directly) list(main = logcpm) else list(counts = x, main = logcpm)
    SingleCellExperiment(assays, colData = metadata)
  }
  rm(x)
  if (n > 0) logcpm <- logcpm[testable, , drop = FALSE]

  # Testing
  weights <- if (use_weights) arrayWeights(logcpm, design)
  contrasts <- .make_contrasts(groups, safe_names, mode, delim, design)

  if (verbose) message("Testing ", ncol(contrasts), " contrast(s)")
  results <- .fit_limma(logcpm, design, contrasts, weights, min_fc, trend = limma_method == "trend")

  # Finish the table of each contrast. The loop replaces them one by one, so there is no second copy.
  for (i in seq_along(results)) {

    tt <- rbind(results[[i]], untested[, colnames(results[[i]])])

    if (use_pct) {
      compared <- attr(contrasts, "compared")[[i]]
      tt$pct.1 <- pct[rownames(tt), compared$first]
      tt$pct.2 <- rowMeans(pct[rownames(tt), compared$second, drop = FALSE])
      tt <- tt[tt$pct.1 >= min_pct | tt$pct.2 >= min_pct, , drop = FALSE]
    }

    tt$adj.P.Val <- p.adjust(tt$P.Value, method = "BH")
    tt <- tt[order(tt$t, decreasing = TRUE), , drop = FALSE]
    results[[i]] <- data.frame(Gene = rownames(tt), tt, row.names = NULL)

  }

  out <- SimpleList(results = as(results, "SimpleList"))
  out$params <- list(
    mode = mode, delim = delim, min_pct = min_pct, min_expr = min_expr, min_fc = min_fc,
    formula = formula, main_covariate = main_covariate, other_covariates = other_covariates,
    aggregate_by = aggregate_by, limma_method = limma_method, filtering_method = prefilter_method,
    use_weights = use_weights, use_directly = use_directly
  )

  if (return_object) {
    sce$sample_weights <- weights
    out$sce <- sce
  }

  return(out)
})

#' @rdname de_limma
#' @importFrom methods as is
#' @importFrom SingleCellExperiment sizeFactors
#' @importFrom SummarizedExperiment assay assayNames colData rowData rowData<-
#' @export
setMethod("de_limma", "SummarizedExperiment", function(x, use_assay = "counts", ...) {

  if (!is.character(use_assay) || length(use_assay) != 1L || !use_assay %in% assayNames(x))
    stop("use_assay must name an assay in x")

  if (any(c("metadata", "size_factors") %in% names(list(...))))
    stop("metadata and size_factors are taken from x, so they cannot be given as arguments")

  expression <- assay(x, use_assay)

  size_factors <- if (is(x, "SingleCellExperiment")) sizeFactors(x)
  if (is.null(size_factors) && !is.null(x$norm.factors))
    size_factors <- x$norm.factors * colSums(expression)

  out <- de_limma(expression, metadata = colData(x), size_factors = size_factors, ...)

  # Return gene annotations as well
  if (!is.null(out$sce) && !is.null(rownames(x))) {
    genes <- match(rownames(out$sce), make.unique(rownames(x)))
    rowData(out$sce) <- rowData(x)[genes, , drop = FALSE]
  }

  return(out)
})

#' Fit the model and test all contrasts
#'
#' This is the only place that depends on the testing method. To support another one, such as voom
#' or edgeR, add a function that returns the same kind of list and select it in \code{de_limma}.
#'
#' @return Named list with one data.frame per contrast, with genes as row names.
#' @importFrom limma contrasts.fit lmFit topTreat treat
#' @noRd
.fit_limma <- function(logcpm, design, contrasts, weights, min_fc, trend) {

  fit <- lmFit(logcpm, design = design, weights = weights)
  fit <- treat(contrasts.fit(fit, contrasts), fc = min_fc, trend = trend)

  sapply(colnames(contrasts), function(i) {
    topTreat(fit, coef = i, number = Inf, sort.by = "none", confint = TRUE)
  }, simplify = FALSE)

}

#' Make all pairwise or average contrasts
#'
#' @param groups Original group names, in the order in which they are compared.
#' @param safe_names Named vector to translate the original names to the column names of the design.
#' @return Contrast matrix. The column names, and the attribute "compared" with the groups of each
#'   contrast, use the original names.
#' @importFrom limma makeContrasts
#' @importFrom utils combn
#' @noRd
.make_contrasts <- function(groups, safe_names, mode, delim, design) {

  compared <- if (mode == "pairwise") {
    combn(groups, 2, FUN = function(i) list(first = i[1], second = i[2]), simplify = FALSE)
  } else {
    lapply(groups, function(i) list(first = i, second = setdiff(groups, i)))
  }

  formulas <- vapply(compared, function(i) {
    second <- safe_names[i$second]
    paste0(safe_names[i$first], "-(", paste(second, collapse = "+"), ")/", length(second))
  }, character(1))

  contrasts <- makeContrasts(contrasts = formulas, levels = design)
  colnames(contrasts) <- if (mode == "pairwise") {
    vapply(compared, function(i) paste0(i$first, delim, i$second), character(1))
  } else {
    groups
  }

  attr(contrasts, "compared") <- compared
  return(contrasts)
}
