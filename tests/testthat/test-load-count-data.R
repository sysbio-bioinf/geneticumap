# Unit tests for load_count_data(), which reads the count matrix from a
# SummarizedExperiment, a 10X Genomics folder or an h5 file.

# writes a small 10X Genomics folder (matrix.mtx, genes.tsv, barcodes.tsv)
# and returns its path
write_10x_dir <- function(counts, gene_ids, gene_names, barcodes) {
    # tempfile() gives a new path for every call, so tests do not share files
    dir <- tempfile("tenx")
    dir.create(dir)
    Matrix::writeMM(methods::as(counts, "CsparseMatrix"),
        file.path(dir, "matrix.mtx"))
    # genes.tsv has the gene ids in column 1 and the gene names in column 2
    utils::write.table(data.frame(gene_ids, gene_names),
        file.path(dir, "genes.tsv"), sep = "\t", quote = FALSE,
        row.names = FALSE, col.names = FALSE)
    writeLines(barcodes, file.path(dir, "barcodes.tsv"))
    dir
}

# 3 genes x 2 cells
# two gene names contain underscores to be replaced by dashes
counts <- matrix(c(1, 0, 2,
                   0, 3, 0), nrow = 3)
gene_ids <- c("ENSG01", "ENSG02", "ENSG03")
gene_names <- c("CD3E", "MT_CO1", "HLA_DRA")
barcodes <- c("AAAC-1", "AAAG-1")

test_that("load_count_data reads a 10X folder as dgCMatrix", {
    dir <- write_10x_dir(counts, gene_ids, gene_names, barcodes)
    # remove the folder when the test ends, also if it fails
    on.exit(unlink(dir, recursive = TRUE))

    loaded <- load_count_data(data_dir = dir, gene_column = 2)
    expect_s4_class(loaded, "dgCMatrix")
    expect_equal(dim(loaded), c(3L, 2L))
    expect_equal(colnames(loaded), barcodes)
    # the values must survive writing and reading unchanged
    expect_equal(unname(as.matrix(loaded)), counts)
})

test_that("load_count_data replaces underscores in gene names", {
    dir <- write_10x_dir(counts, gene_ids, gene_names, barcodes)
    on.exit(unlink(dir, recursive = TRUE))

    loaded <- load_count_data(data_dir = dir, gene_column = 2)
    expect_equal(rownames(loaded), c("CD3E", "MT-CO1", "HLA-DRA"))
})

test_that("load_count_data takes gene names from gene_column", {
    # gene_column = 1 uses the gene ids instead of the gene names
    dir <- write_10x_dir(counts, gene_ids, gene_names, barcodes)
    on.exit(unlink(dir, recursive = TRUE))

    loaded <- load_count_data(data_dir = dir, gene_column = 1)
    expect_equal(rownames(loaded), gene_ids)
})

test_that("load_count_data reads an h5 file", {
    # reading h5 files needs the optional package hdf5r
    testthat::skip_if_not_installed("hdf5r")
    # the package test data is a folder with a single data.h5 file
    loaded <- load_count_data(
        data_dir = system.file("extdata", "testdata", package = "geneticumap"),
        gene_column = 1)
    expect_s4_class(loaded, "dgCMatrix")
    expect_gt(ncol(loaded), 0)
    expect_false(any(grepl("_", rownames(loaded))))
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
