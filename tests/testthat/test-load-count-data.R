# Unit tests for load_count_data(), which reads the count matrix from a
# SummarizedExperiment, a 10X Genomics folder or an h5 file.

# small 10X Genomics folder (matrix.mtx, genes.tsv, barcodes.tsv)
# shipped with the package
tenx_dir <- system.file("extdata", "testdata", "10x", package = "geneticumap")

# the same data as in tenx_dir: 3 genes x 2 cells
# two gene names contain underscores to be replaced by dashes
counts <- matrix(c(1, 0, 2,
                   0, 3, 0), nrow = 3)
gene_ids <- c("ENSG01", "ENSG02", "ENSG03")
gene_names <- c("CD3E", "MT_CO1", "HLA_DRA")
barcodes <- c("AAAC-1", "AAAG-1")

test_that("load_count_data reads a 10X folder as dgCMatrix", {
    data <- load_count_data(data_dir = tenx_dir, gene_column = 2)
    expect_s4_class(data, "dgCMatrix")
    expect_equal(dim(data), c(3L, 2L))
    expect_equal(colnames(data), barcodes)
    expect_equal(unname(as.matrix(data)), counts)
})

test_that("load_count_data replaces underscores in gene names", {
    data <- load_count_data(data_dir = tenx_dir, gene_column = 2)
    expect_equal(rownames(data), c("CD3E", "MT-CO1", "HLA-DRA"))
})

test_that("load_count_data takes gene names from gene_column", {
    # gene_column = 1 uses the gene ids instead of the gene names
    data <- load_count_data(data_dir = tenx_dir, gene_column = 1)
    expect_equal(rownames(data), gene_ids)
})

test_that("load_count_data reads an h5 file", {
    # reading h5 files needs the optional package hdf5r
    testthat::skip_if_not_installed("hdf5r")
    # the package test data folder has a data.h5 file (and the 10x subfolder,
    # which is ignored because only the folder itself is searched for .h5)
    data <- load_count_data(
        data_dir = system.file("extdata", "testdata", package = "geneticumap"),
        gene_column = 1)
    expect_s4_class(data, "dgCMatrix")
    expect_gt(ncol(data), 0)
    expect_false(any(grepl("_", rownames(data))))
})

test_that("load_count_data returns the counts assay of a SummarizedExperiment", {
    # a second assay (logcounts) makes sure the "counts" assay is chosen
    # and not just the first one
    sparse <- methods::as(counts, "CsparseMatrix")
    dimnames(sparse) <- list(gene_names, barcodes)
    se <- SummarizedExperiment::SummarizedExperiment(
        list(counts = sparse, logcounts = log1p(sparse)))

    expect_identical(load_count_data(se_object = se, gene_column = 1), sparse)
})

test_that("se_object takes precedence over data_dir", {
    # data_dir points to a folder that does not exist
    sparse <- methods::as(counts, "CsparseMatrix")
    dimnames(sparse) <- list(gene_ids, barcodes)
    se <- SummarizedExperiment::SummarizedExperiment(list(counts = sparse))

    expect_identical(load_count_data(se_object = se,
        data_dir = file.path(tempdir(), "missing"), gene_column = 1), sparse)
})

test_that("load_count_data needs se_object or data_dir", {
    expect_error(load_count_data(gene_column = 1),
        "Either 'se_object' or 'data_dir' must be provided.")
})
