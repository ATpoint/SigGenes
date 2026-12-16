# SigGenes

![CI](https://github.com/ATpoint/siggenes/actions/workflows/ci.yml/badge.svg)

SigGenes performs differential analysis between all groups of a dataset, and turns the results into marker genes (signatures) per group. It has two main functions:

- `de_limma()` tests all groups against each other with limma
- `create_signatures()` selects the genes that are higher in one group than in the others

The main use case is bulk and single-cell RNA-seq, but nothing in the package is specific to it. Any matrix with features in rows and samples in columns can be used, either **counts** (for example ATAC-seq or ChIP-seq peaks, or antibody-derived tags) or, with `use_directly = TRUE`, **values that are already on the log2 scale** (for example microarrays or proteomics). "Gene" below means any kind of feature.

Developed for personal/internal use, no warranty or support for the general public.

## Installation

```r
BiocManager::install("ATpoint/SigGenes")
```

## Quick start

The package contains a small bulk dataset of human T, B and NK cells from Haemopedia, with five samples per cell type.

```r
library(SigGenes)

counts <- readRDS(system.file("extdata", "haemopedia_subset.rds", package = "SigGenes"))
metadata <- data.frame(group = gsub("\\..*", "", colnames(counts)))

res <- de_limma(counts, metadata, main_covariate = "group",
                prefilter_method = "filterByExpr", min_fc = 1.5)

names(res$results)
#> "CD4T_vs_CD8T" "CD4T_vs_NveB" "CD4T_vs_NK" "CD8T_vs_NveB" "CD8T_vs_NK" "NveB_vs_NK"

signatures <- create_signatures(res)
lengths(signatures)
#> CD4T CD8T NveB   NK
#>   81   23 1097  638
```

The gene for CD4 (`ENSG00000010610`) is at the top of `res$results$CD4T_vs_CD8T`, and the one for CD8A (`ENSG00000153563`) is the first gene in `signatures$CD8T`.

## Input

`x` is one of:

- a `SingleCellExperiment`, `SpatialExperiment` or `SummarizedExperiment`. The metadata are taken from the `colData`, and `use_assay` selects the assay.
- a matrix, sparse matrix, data.frame or data.table. `metadata` is then a data.frame with one row per column of `x`, in the same order.

## How the testing works

`de_limma()` runs these steps:

1. **Percentage of expressing cells** (or samples) per group and gene
2. **Aggregation** to pseudobulks, if `aggregate_by` is set
3. **Filtering** of genes with `min_pct` and `prefilter_method`
4. **Normalization** with edgeR (TMM) and conversion to log2 counts per million. Existing size factors are used instead if there is no aggregation.
5. **Model fit** with limma, `~ 0 + main_covariate + other_covariates`
6. **Test** of every contrast with `limma::treat`
7. **Multiple testing correction** (Benjamini-Hochberg), separately for each contrast

### Contrasts

| `mode` | Compares | Example for the groups A, B, C |
|---|---|---|
| `"pairwise"` (default) | every group with every other group | `A_vs_B`, `A_vs_C`, `B_vs_C` |
| `"average"` | every group with the average of all others | `A`, `B`, `C` |

A positive `logFC` means higher in the first group, or higher than the average. Pairwise contrasts show which groups differ from each other. Average contrasts give a single table per group, however many groups there are, but a gene can be significant without being higher than in each of the other groups.

### Filtering

Genes with little or no signal cannot be significant, but they add to the multiple testing correction and influence the variance estimates of limma. Two filters are available:

| Option | Keeps genes that |
|---|---|
| `min_pct` (default 25) | are expressed in at least this percentage of cells (or samples) in at least one group |
| `prefilter_method = "filterByExpr"` | have enough counts in enough samples, as defined by edgeR. `min_pct` is applied in addition. |

- `min_pct` uses the data before aggregation, as a pseudobulk no longer shows how many cells express a gene. Each result table only contains genes that reach it in one of the two compared sides.
- `min_expr` sets from which value on a gene counts as expressed. By default this is any value above zero.
- `prefilter_method = "none"` and `use_directly = TRUE` turn filtering off, unless `min_pct` is set explicitly.

### Fold change

`min_fc` is part of the test. It tests whether the fold change is significantly **larger than this value**, not only whether it is different from zero. This is not the same as testing for any difference and then removing small fold changes, because an estimate above the threshold can still be too uncertain to be significantly above it. In the example above, CD4 vs CD8 T cells at 5% FDR:

| | Genes |
|---|---|
| `min_fc = 1` (default), any difference | 2254 |
| `min_fc = 1`, then removing genes below 1.5-fold | 1717 |
| `min_fc = 1.5` | 414 |

### Covariates

`other_covariates` adds columns of the metadata to the model, for example donor or batch, so that their effect is not mistaken for a difference between groups or for noise. Numeric columns are treated as continuous, and text and factors as categories. `main_covariate` is always a category.

### Aggregation

`aggregate_by` sums the counts of all cells with the same combination of the given columns. Cells from the same donor are not independent of each other, and with pseudobulks the donors are the replicates instead of the cells. All covariates of the model must be part of `aggregate_by`.

```r
set.seed(1)
sce <- mockSCE(ncells = 1200, ngenes = 1000, nspikes = 0)
sce$cluster <- rep(c("A", "B", "C"), each = 400)
sce$donor <- rep(paste0("donor", 1:4), 300)

res_sc <- de_limma(sce, aggregate_by = c("cluster", "donor"), main_covariate = "cluster",
                   other_covariates = "donor")
```

### Other options

| Option | Purpose |
|---|---|
| `use_directly` | Tests the values as they are, without filtering and normalization, for data that are already on the log2 scale. Not possible with `aggregate_by`, as pseudobulks are sums of counts. |
| `limma_method` | `"trend"` (default) lets the variance depend on the expression level, as is typical for counts. `"ordinary"` assumes no such relation. |
| `use_weights` | Estimates a weight for every sample, so that samples of lower quality have less influence |
| `size_factors` | Own size factors for a matrix-like `x`, instead of TMM normalization |
| `delim` | Separator in the contrast names, in case `_vs_` is part of a group name |
| `return_object` | Adds the filtered counts and the log2 values used for testing to the output |

## Results

`res$results` is a list with one table per contrast, sorted from the highest to the lowest `t`:

| Column | Meaning |
|---|---|
| `Gene` | row name of `x` |
| `logFC`, `CI.L`, `CI.R` | log2 fold change with 95% confidence interval |
| `AveExpr` | average log2 value over all samples |
| `t`, `P.Value`, `adj.P.Val` | test statistic, p-value and FDR |
| `pct.1`, `pct.2` | percentage of expressing cells in the first group, and in the second group (or the average of all others). Not present if filtering is off. |

`res$params` contains the settings, and `res$sce` the object from `return_object = TRUE`.

## Signatures

`create_signatures()` returns a list with one vector of genes per group, best gene first. A gene is overexpressed if `adj.P.Val` is below 0.05 (`signif_threshold`) and `logFC` is above 0 (`effect_threshold`). If `min_pct` was used, then the group itself must also reach it.

**With pairwise results**, every group has several comparisons, which are combined:

1. In each comparison, the overexpressed genes are ranked by `t`
2. Genes that are overexpressed against at least `min_prop` of the other groups are kept
3. They are sorted by the number of these groups, and then by their median rank

**With average results**, there is only one comparison per group, so the signature contains the overexpressed genes of that table, sorted by `t`.

```r
create_signatures(res)                          # overexpressed against all other groups
create_signatures(res, n = 50)                  # at most 50 genes per group
create_signatures(res, min_prop = 0.75)         # overexpressed against 75% of the other groups
create_signatures(res, exclude_groups = "NK")   # ignore a group

res_average <- de_limma(counts, metadata, main_covariate = "group", mode = "average")
create_signatures(res_average, n = 50)          # top 50 genes of each table
```

| Option | Purpose |
|---|---|
| `n` | Maximum number of genes per group, by default all |
| `min_prop` | Similar groups share their marker genes, so few genes are higher than in *all* others. Lower values allow for that. The number of groups is rounded down: with three other groups, 0.75 means two. Only for pairwise results. |
| `exclude_groups` | Ignores the comparisons with a group, for example one that is in transition between two others. Without the NK cells, the CD8 T cells above have 195 instead of 23 genes. For average results, the group only gets no signature itself. |
| `signif_column`, `effect_column`, `gene_column` | Columns used for the selection |
| `rank_column`, `rank_method` | Column used for ranking, and whether large (`"decreasing"`) or small (`"increasing"`) values are best. By default small values are best for p-values, and large ones for everything else. |

## Individual steps

These functions are used by `de_limma()` and are also available on their own: `get_pexpr()` (percentage of expressing cells), `aggregate_to_pseudobulk()` and `make_design()`. See the help pages, such as `?de_limma`, for all details, and [NEWS](NEWS) for changes.
