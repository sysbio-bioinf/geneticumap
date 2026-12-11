#' geneticumap: Objective and Robust Parameter Optimization for
#' scRNA-Seq Data
#'
#' The geneticumap package searches for single-cell clustering parameters by
#' treating the Seurat preprocessing and clustering workflow as an
#' optimization problem. UMAP-based pipeline parameters for single-cell
#' RNA-seq data, such as resolution, PC count, and neighbor count, evolve
#' using an evolutionary algorithm to find an optimal configuration for a
#' given dataset. The most appropriate configuration is objectively
#' identified by the Calinski-Harabasz index.
#' Packages such as bluster, scran, scater/scuttle, SC3, and clustree support
#' individual single-cell analysis steps. geneticUMAP uses a genetic
#' algorithm to jointly optimize six pipeline parameters, preserving
#' PCA-derived clusters in UMAP without requiring cell-type annotations.
#'
#' This package is developed at the Institute of Medical Systems Biology of
#' Ulm University.
#'
#' @seealso
#' Useful links:
#' - <https://github.com/sysbio-bioinf/geneticumap>
#' - Report bugs at <https://github.com/sysbio-bioinf/geneticumap/issues>
#'
#' @author
#' **Maintainer**: Hans A. Kestler \email{hans.kestler@uni-ulm.de}
#' ([ORCID](https://orcid.org/0000-0002-4759-5254))
#'
#' Authors:
#' - Hanna Wagner \email{hanna.wagner@uni-ulm.de}
#' - Lisa-Maria Winter \email{lisa-maria-1.winter@uni-ulm.de}
#' - Dominik Dreiheller
#'
#' @keywords internal
"_PACKAGE"
