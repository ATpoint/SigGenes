#' Rank the overexpressed genes of every group in each of its pairwise comparisons
#'
#' @param results Named list with the pairwise result tables.
#' @param rank_genes Function that returns the ranked overexpressed genes of one table, given the column
#'   with the percentage of expressing cells of the group.
#' @param signed_columns Columns in which the sign gives the direction.
#' @return List with one element per group, each being a list with the ranked genes versus every other
#'   group.
#' @noRd
.rank_pairwise <- function(results, delim, rank_genes, signed_columns) {

  compared <- do.call(rbind, strsplit(names(results), delim, fixed = TRUE))
  groups <- unique(c(compared[, 1], compared[, 2]))

  sapply(groups, function(group) {

    # The group is the first one in the contrast, so the table can be used as it is
    is_first <- compared[, 1] == group
    first <- lapply(results[is_first], rank_genes, pct_column = "pct.1")

    # The group is the second one in the contrast, so the signs must be reversed
    is_second <- compared[, 2] == group
    second <- lapply(results[is_second], function(tt) {
      for (i in intersect(signed_columns, colnames(tt))) tt[[i]] <- -tt[[i]]
      rank_genes(tt, pct_column = "pct.2")
    })

    setNames(c(first, second), c(compared[is_first, 2], compared[is_second, 1]))

  }, simplify = FALSE)

}

#' Combine the ranked genes of one group to its signature
#'
#' Genes are sorted by the number of groups they are overexpressed against, then by their median rank.
#'
#' @param ranked List with the ranked genes of the group versus every other group.
#' @return Character vector with gene names, best gene first.
#' @importFrom stats median
#' @importFrom utils head
#' @noRd
.combine_ranks <- function(ranked, min_prop, n) {

  ranks <- .rankmatrix(ranked)
  n_groups <- rowSums(!is.na(ranks))
  ranks <- ranks[n_groups >= max(1, floor(min_prop * ncol(ranks))), , drop = FALSE]
  if (nrow(ranks) == 0) return(character(0))

  median_rank <- apply(ranks, 1, median, na.rm = TRUE)
  head(rownames(ranks)[order(-n_groups[rownames(ranks)], median_rank)], n)

}

#' Create group-specific gene signatures from differential analysis results
#'
#' Selects the genes that are overexpressed in each group, based on the output of \code{de_limma}.
#'
#' With pairwise results, a gene must be overexpressed compared to at least \code{min_prop} of the other
#' groups. Genes are sorted by the number of groups they are overexpressed against, and then by the
#' median of their ranks in the individual comparisons.
#'
#' With average results there is only one comparison per group, so the signature contains the
#' overexpressed genes of this comparison in the order given by \code{rank_column}.
#'
#' If \code{de_limma} used the percentage filter, then a gene must also be expressed in at least
#' \code{min_pct} percent of the cells of the group itself.
#'
#' @param x Output of \code{de_limma}, either with \code{mode="pairwise"} or \code{mode="average"}.
#' @param n The maximum number of top signature genes per group to return, restricted to significant ones
#'   based on the cutoffs, see below \code{"signif_threshold"} and \code{"effect_threshold"}.
#'   Defaults to 100, set to Inf to return all genes passing the thresholds.
#' @param min_prop A number larger than 0 and not larger than 1. Defines the stringency of the signature
#'   for pairwise results. It is the proportion of other groups that a gene must be overexpressed against.
#'   A value of 1 means overexpressed versus all other groups, 0.75 means versus 75\% of the other groups.
#'   The resulting number of groups is rounded down, but is at least one. Not used for average results.
#' @param exclude_groups Vector with group names to exclude from signature creation. For pairwise results
#'   the comparisons with these groups are ignored, which can return more genes for the remaining groups,
#'   for example if a group is transitional between two others. For average results no signature is
#'   returned for these groups, but they are still part of the average the others were compared with.
#' @param signif_column Name of the significance column in the result tables.
#' @param signif_threshold Threshold for significance. Genes must be below.
#' @param effect_column Name of the effect column in the result tables.
#' @param effect_threshold Threshold for the effect size. Genes must be above.
#' @param rank_column Name of the column in the result tables to use for ranking.
#' @param rank_method Either \code{"decreasing"} or \code{"increasing"}, depending on whether large or
#'   small values in \code{rank_column} are best. By default, this is \code{"increasing"} for
#'   \code{"P.Value"} and \code{"adj.P.Val"}, and \code{"decreasing"} for everything else.
#' @param gene_column Name of the gene column in the result tables.
#'
#' @return Named list with one character vector of genes per group, best gene first. It is empty for groups
#'   without any signature genes.
#'
#' @author Alexander Bender
#'
#' @examples
#' library(SingleCellExperiment)
#' set.seed(1)
#' sce <- mockSCE(ncells = 1000, ngenes = 1000, nspikes = 0)
#' sce$group <- rep(LETTERS[1:4], each = 250)
#' sce$donor <- rep(LETTERS[1:4], 250)
#'
#' res_pairwise <- de_limma(sce, aggregate_by = c("group", "donor"), main_covariate = "group",
#'                          other_covariates = "donor")
#' create_signatures(res_pairwise, signif_threshold = 0.95)
#'
#' res_average <- de_limma(sce, aggregate_by = c("group", "donor"), main_covariate = "group",
#'                         other_covariates = "donor", mode = "average")
#' create_signatures(res_average, signif_threshold = 0.95)
#'
#' @importFrom stats setNames
#' @importFrom utils head
#' @export
create_signatures <- function(x, n = 100,
                              min_prop = 1, exclude_groups = NULL,
                              signif_column = "adj.P.Val", signif_threshold = 0.05,
                              effect_column = "logFC", effect_threshold = 0,
                              rank_column = "t", rank_method = NULL, gene_column = "Gene") {

  # Check arguments
  params <- x$params
  if (is.null(params$mode) || is.null(params$delim) || is.null(params$min_pct) || is.null(x$results))
    stop("This does not look like the (unmodified) output of de_limma!")

  is_number <- function(a) is.numeric(a) && length(a) == 1L && !is.na(a)
  stopifnot(
    "n must be a whole number larger than 0, or Inf" =
      is_number(n) && n > 0 && (is.infinite(n) || n %% 1 == 0),
    "min_prop must be larger than 0 and not larger than 1" =
      is_number(min_prop) && min_prop > 0 && min_prop <= 1,
    "signif_threshold must be a number" = is_number(signif_threshold),
    "effect_threshold must be a number" = is_number(effect_threshold)
  )

  if (is.null(rank_method)) {
    is_pvalue <- rank_column %in% c("P.Value", "adj.P.Val", signif_column)
    rank_method <- if (is_pvalue) "increasing" else "decreasing"
  }
  rank_method <- match.arg(rank_method, c("decreasing", "increasing"))

  results <- as.list(x$results)
  for (i in c(gene_column, signif_column, effect_column, rank_column))
    if (!all(vapply(results, function(tt) i %in% colnames(tt), logical(1))))
      stop("Column '", i, "' does not exist in all result tables")

  # Overexpressed genes of one table, best gene first
  rank_genes <- function(tt, pct_column, full = FALSE) {
    keep <- tt[[signif_column]] < signif_threshold & tt[[effect_column]] > effect_threshold
    if (params$min_pct > 0) keep <- keep & tt[[pct_column]] >= params$min_pct
    tt <- tt[which(keep), , drop = FALSE]
    if(!full){
      as.character(tt[[gene_column]][order(tt[[rank_column]], decreasing = rank_method == "decreasing")])
    } else {
      tt[order(tt[[rank_column]], decreasing = rank_method == "decreasing"), ]
    }
  }

  is_pairwise <- params$mode == "pairwise"
  ranked <- if (is_pairwise) {
    .rank_pairwise(results, params$delim, rank_genes, unique(c(effect_column, "logFC", "t")))
  } else {
    lapply(results, rank_genes, pct_column = "pct.1", full = TRUE)
  }

  # Remove unwanted groups
  if (!all(exclude_groups %in% names(ranked)))
    stop("exclude_groups contains names that are not a group: ",
         toString(setdiff(exclude_groups, names(ranked))))

  groups <- setdiff(names(ranked), exclude_groups)
  if (length(groups) < if (is_pairwise) 2 else 1)
    stop("Not enough groups left after removing exclude_groups")

  if (!is_pairwise) return(lapply(ranked[groups], head, n))

  lapply(ranked[groups], function(i) .combine_ranks(i[intersect(names(i), groups)], min_prop, n))

}
