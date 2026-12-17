#' Percentage of expressing cells per group
#'
#' Calculates, for each gene or observation, the percentage of cells or samples
#' in each group that meet the expression threshold. Aggregation is performed
#' using \pkg{scrapper} to reduce runtime and memory consumption.
#'
#' @param data Numeric matrix-like object with genes or observations in rows and
#'   cells or samples in columns. Dense matrices, data frames, and sparse
#'   \code{Matrix} objects are supported.
#' @param group Vector of length \code{ncol(data)} defining the group of each
#'   column.
#' @param threshold Non-negative expression threshold. When \code{threshold = 0},
#'   values greater than zero are considered expressed. Otherwise, values greater
#'   than or equal to \code{threshold} are considered expressed.
#' @param digits Number of decimal places used to round percentages.
#'
#' @details
#' When \code{threshold = 0}, detection frequencies are calculated directly
#' without constructing an intermediate logical expression matrix.
#' For positive thresholds, the values are compared with the threshold prior
#' to aggregation.
#'
#' @return A numeric data frame with genes or observations in rows, groups in
#'   columns, and percentages as values.
#'
#' @examples
#' ngenes <- 10
#' nsamples <- 1000
#'
#' set.seed(1)
#' data <- matrix(
#'   rnbinom(ngenes * nsamples, size = 1, mu = 0.5),
#'   nrow = ngenes
#' )
#' rownames(data) <- paste0("gene", seq_len(ngenes))
#' group <- rep(LETTERS[1:10], each = nsamples / 10)
#'
#' get_pexpr(data, group)
#'
#' # Sparse matrices are also supported
#' data_sparse <- Matrix::Matrix(data, sparse = TRUE)
#' get_pexpr(data_sparse, group)
#'
#' @author Alexander Bender
#'
#' @importFrom methods is
#' @importFrom scrapper aggregateAcrossCells
#'
#' @export
get_pexpr <- function(data, group, threshold = 0, digits = 2) {

  if (ncol(data) != length(group))
    stop("ncol(data) != length(group)")

  if (!is.numeric(threshold) || length(threshold) != 1L ||
      is.na(threshold) || threshold < 0)
    stop("threshold must be a single non-negative number")

  if (anyNA(group))
    stop("group must not contain missing values")

  group <- factor(group)
  rn <- rownames(data)

  if (is.data.frame(data))
    data <- as.matrix(data)

  # For sparse matrices only compare the stored values, as zeros are always below the threshold
  if (threshold > 0) {
    if (is(data, "dgCMatrix")) data@x <- as.numeric(data@x >= threshold) else data <- data >= threshold
  }

  args <- list(x = data, factors = list(group = group))

  # Compatibility with older scrapper versions
  if ("compute.sum" %in% names(formals(aggregateAcrossCells))) {
    args$compute.sum <- FALSE
    args$compute.detected <- TRUE
    args$compute.median <- FALSE
  }

  agg <- do.call(aggregateAcrossCells, args)

  out <- sweep(agg$detected, 2, agg$counts, "/")
  dimnames(out) <- list(rn, as.character(agg$combinations$group))
  out <- out[, levels(group), drop = FALSE]

  ro <- round(100 * out, digits)
  ro <- data.frame(ro, check.names = FALSE, check.rows = FALSE)

  return(ro)
}

#' Check the expression values and their gene names
#'
#' @return Matrix or matrix-like object with unique row names.
#' @noRd
.check_expression <- function(x) {

  # data.frame and data.table can have the gene names in a text column
  if (is.data.frame(x)) {
    x <- as.data.frame(x)
    is_text <- !vapply(x, is.numeric, logical(1))
    if (sum(is_text) > 1L)
      stop("x has several non-numeric columns: ", toString(colnames(x)[is_text]),
           ". Only one is allowed, which is used as gene names.")
    genes <- if (any(is_text)) as.character(x[[which(is_text)]])
      else if (.row_names_info(x) > 0) rownames(x)
    x <- as.matrix(x[, !is_text, drop = FALSE])
    rownames(x) <- genes
  }

  if (length(dim(x)) != 2L) stop("x must be a SummarizedExperiment or a matrix-like object")
  if (is.matrix(x) && !is.numeric(x)) stop("x must be numeric")

  if (is.null(rownames(x))) {
    warning("x has no row names, using the row numbers as gene names")
    rownames(x) <- seq_len(nrow(x))
  }

  if (anyNA(rownames(x))) stop("Gene names must not be missing")

  if (anyDuplicated(rownames(x))) {
    duplicated_names <- unique(rownames(x)[duplicated(rownames(x))])
    warning(length(duplicated_names), " duplicated gene name(s) were renamed with make.unique: ",
            toString(head(duplicated_names, 5)), if (length(duplicated_names) > 5) ", ...")
    rownames(x) <- make.unique(rownames(x))
  }

  return(x)
}

#' Check that the metadata belong to the expression values
#'
#' @return The metadata as DataFrame.
#' @importFrom S4Vectors DataFrame
#' @importFrom methods is
#' @noRd
.check_metadata <- function(metadata, x) {

  if (!is(metadata, "DataFrame")) {
    if (!is.data.frame(metadata)) stop("metadata must be a data.frame")
    metadata <- DataFrame(as.data.frame(metadata), check.names = FALSE)
  }

  if (nrow(metadata) != ncol(x)) stop("metadata must have one row per column of x")

  if (!is.null(colnames(x)) && !is.null(rownames(metadata)) &&
      !identical(colnames(x), rownames(metadata)))
    stop("Column names of x and row names of metadata are not identical")

  return(metadata)
}

#' Modified from Kolde et al in \code{RobustRankAggreg::rankMatrix()}
#' @param x list with ranked elements
.rankmatrix <- function(x) {
  u <- unique(c(x, recursive = TRUE))
  N <- length(u)

  rmat <- matrix(NA,
    nrow = length(u), ncol = length(x),
    dimnames = list(u, names(x))
  )

  for (i in names(x)) {
    rmat[x[[i]], i] <- seq(1, length(x[[i]]))
  }

  return(rmat)
}

# Convert size factors to edgeR-style normalization factors. The library sizes must be those that are
# later multiplied with the normalization factors, so calculate them after filtering.
.sf2nf <- function(sf, ls) {
  nf <- log(sf / ls)
  nf <- exp(nf - mean(nf))
  nf
}

#' Aggregate counts to pseudobulk
#'
#' Aggregates columns of a count matrix by combinations of metadata variables,
#' returning summed counts and pseudobulk-level metadata. Aggregation is
#' performed using \pkg{scrapper} to reduce runtime and memory consumption.
#'
#' @param count_matrix Numeric matrix-like object with features in rows and
#'   cells in columns. Dense and sparse matrices are supported.
#' @param metadata Data frame-like object with one row per cell, in the same
#'   order as the columns of \code{count_matrix}.
#' @param aggregate_by Character vector naming metadata columns used to define
#'   pseudobulk samples.
#' @param sep Character string separating metadata values in pseudobulk names.
#' @param format Character string specifying the output format. If
#'   \code{"list"}, returns a \code{SimpleList} containing the count matrix
#'   and metadata. If \code{"sce"}, returns a \code{SingleCellExperiment}
#'   with summed counts as the counts assay and metadata as column data.
#'
#' @details
#' Pseudobulk samples are ordered by the first occurrence of each combination
#' of aggregation variables in the metadata. The number of cells contributing
#' to each pseudobulk sample is stored in the \code{ncells} metadata column.
#'
#' Aggregation variables must not contain missing values. If distinct
#' combinations of metadata values produce identical pseudobulk names,
#' an error is raised and a different separator must be specified.
#'
#' The returned count matrix is dense, irrespective of the input matrix
#' representation.
#'
#' @return Depending on \code{format}, either a \code{SimpleList} with:
#' \describe{
#'   \item{\code{counts}}{Feature-by-pseudobulk matrix of summed counts.}
#'   \item{\code{metadata}}{Pseudobulk metadata including the number of cells.}
#' }
#' or a \code{SingleCellExperiment} containing the same information.
#'
#' @examples
#' sce <- mockSCE()
#' sce$group <- rep(c("A", "B"), ncol(sce) / 2)
#' sce$group2 <- rep(c("A", "B", "C", "D"), each = ncol(sce) / 4)
#'
#' pb <- aggregate_to_pseudobulk(
#'   count_matrix = SummarizedExperiment::assay(sce),
#'   metadata = SummarizedExperiment::colData(sce),
#'   aggregate_by = c("group", "group2")
#' )
#'
#' pb_sce <- aggregate_to_pseudobulk(
#'   count_matrix = SummarizedExperiment::assay(sce),
#'   metadata = SummarizedExperiment::colData(sce),
#'   aggregate_by = c("group", "group2"),
#'   format = "sce"
#' )
#'
#' @author Alexander Bender
#'
#' @importFrom scrapper aggregateAcrossCells
#' @importFrom S4Vectors SimpleList DataFrame
#' @importFrom SingleCellExperiment SingleCellExperiment
#'
#' @export
aggregate_to_pseudobulk <- function(count_matrix, metadata, aggregate_by,
                                    sep = ".", format = c("list", "sce")) {

  if (ncol(count_matrix) != nrow(metadata))
    stop("ncol(count_matrix) != nrow(metadata)")

  if (!is.character(aggregate_by) || !length(aggregate_by))
    stop("aggregate_by must be a non-empty character vector")

  if (!all(aggregate_by %in% colnames(metadata)))
    stop("Not all aggregation variables are present in metadata")

  if (anyDuplicated(aggregate_by))
    stop("aggregate_by must not contain duplicated column names")

  if (ncol(count_matrix) == 0L)
    stop("count_matrix must contain at least one column")

  aggreg <- data.frame(metadata[, aggregate_by, drop = FALSE],
                       check.names = FALSE)

  if (anyNA(aggreg))
    stop("Aggregation variables must not contain missing values")

  if ("ncells" %in% colnames(aggreg))
    stop("'ncells' is reserved for the number of aggregated cells")

  format <- match.arg(format)

  ids <- do.call(paste, c(unname(as.list(aggreg)), list(sep = sep)))
  group <- factor(ids, levels = unique(ids))

  if (nrow(unique(aggreg)) != nlevels(group))
    stop("Aggregation identifiers are not unique. Change sep.")

  # Aggregate counts using scrapper
  args <- list(x = count_matrix, factors = list(group = group))

  # Compatibility with older scrapper versions
  if ("compute.sum" %in% names(formals(aggregateAcrossCells))) {
    args$compute.sum <- TRUE
    args$compute.detected <- FALSE
    args$compute.median <- FALSE
  }

  agg <- do.call(aggregateAcrossCells, args)

  # Restore original pseudobulk sample ordering
  idx <- match(levels(group), as.character(agg$combinations$group))

  if (anyNA(idx))
    stop("Failed to match aggregated groups")

  counts <- agg$sum[, idx, drop = FALSE]
  dimnames(counts) <- list(rownames(count_matrix), levels(group))

  # Construct pseudobulk metadata
  meta <- aggreg[match(levels(group), ids), , drop = FALSE]
  rownames(meta) <- levels(group)
  meta$ncells <- tabulate(group, nbins = nlevels(group))

  if (format == "list")
    return(SimpleList(counts = counts, metadata = meta))

  SingleCellExperiment(
    assays = list(counts = counts),
    colData = DataFrame(meta, check.names = FALSE)
  )
}

#' Create an intercept-free design matrix
#'
#' Builds a model matrix for a main covariate and optional adjustment covariates, then verifies that
#' the resulting design is full rank and has unique coefficient names. Unused factor levels are
#' removed.
#'
#' @param main_covariate Character string naming the primary covariate, always treated as categorical.
#' @param other_covariates Optional character vector naming additional covariates to include in the
#'   design.
#' @param metadata Data frame-like object containing the covariates.
#'
#' @return A numeric design matrix. The columns of the main covariate are named by its levels. The
#'   model formula is stored in the \code{"formula"} attribute.
#'
#' @examples
#' metadata <- data.frame(
#'   group = factor(rep(c("control", "treated"), each = 4)),
#'   batch = factor(rep(c("A", "B"), 4))
#' )
#'
#' design <- make_design(main_covariate = "group", other_covariates = "batch", metadata = metadata)
#'
#' @importFrom stats as.formula model.matrix
#' @importFrom limma is.fullrank
#'
#' @export
make_design <- function(main_covariate, other_covariates = NULL, metadata) {

  covariates <- c(main_covariate, other_covariates)

  if (length(main_covariate) != 1L)
    stop("main_covariate must be a single column name")

  if (!all(covariates %in% colnames(metadata)))
    stop("Not all covariates are present in metadata")

  metadata <- data.frame(metadata[, covariates, drop = FALSE], check.names = FALSE)
  metadata[[main_covariate]] <- as.factor(metadata[[main_covariate]])
  metadata <- droplevels(metadata)

  # The backticks allow for any column name
  formula <- as.formula(paste0("~0+`", paste(covariates, collapse = "`+`"), "`"))
  design <- model.matrix(formula, metadata)
  attr(design, "formula") <- paste("~0 +", paste(covariates, collapse = " + "))

  is_main <- attr(design, "assign") == 1
  colnames(design)[is_main] <- levels(metadata[[main_covariate]])

  if (anyDuplicated(colnames(design)))
    stop("Design matrix contains duplicated coefficient names")

  if (!is.fullrank(design))
    stop("Design matrix is not full rank")

  return(design)
}

#' Simulate a SingleCellExperiment
#'
#' An exact copy of \code{scuttle::mockSCE}, so that we don't need it as dependency.
#'
#' @param ncells Number of cells.
#' @param ngenes Number of genes.
#' @param nspikes Number of spike-in transcripts, stored as alternative experiment.
#'
#' @return A \code{SingleCellExperiment} with random counts and cell annotations.
#'
#' @importFrom stats rnbinom runif
#' @importFrom S4Vectors DataFrame
#' @importFrom SummarizedExperiment colData<- colData
#' @importFrom SingleCellExperiment SingleCellExperiment altExp<-
#' @export
mockSCE <- function(ncells = 200, ngenes = 2000, nspikes = 100) {
  spike.means <- 2^runif(nspikes, 3, 8)
  spike.disp <- 100 / spike.means + 0.5
  spike.data <- matrix(rnbinom(nspikes * ncells,
    mu = spike.means,
    size = 1 / spike.disp
  ), ncol = ncells)
  rownames(spike.data) <- sprintf("Spike_%s", formatC(seq_len(nspikes),
    width = 4, flag = 0
  ))
  cell.means <- 2^runif(ngenes, 2, 10)
  cell.disp <- 100 / cell.means + 0.5
  cell.data <- matrix(rnbinom(ngenes * ncells,
    mu = cell.means,
    size = 1 / cell.disp
  ), ncol = ncells)
  rownames(cell.data) <- sprintf("Gene_%s", formatC(seq_len(ngenes),
    width = 4, flag = 0
  ))
  colnames(cell.data) <- sprintf("Cell_%s", formatC(seq_len(ncells),
    width = 3, flag = 0
  ))
  sce <- SingleCellExperiment(list(counts = cell.data))
  colData(sce) <- cbind(colData(sce), DataFrame(Mutation_Status = sample(c(
    "positive",
    "negative"
  ), ncells, replace = TRUE), Cell_Cycle = sample(c(
    "S",
    "G0", "G1", "G2M"
  ), ncells, replace = TRUE), Treatment = sample(c(
    "treat1",
    "treat2"
  ), ncells, replace = TRUE)))
  colnames(spike.data) <- colnames(sce)
  altExp(sce, "Spikes") <- SingleCellExperiment(list(counts = spike.data))
  sce
}
