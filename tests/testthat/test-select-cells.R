# Unit tests for the quality control filter select_cells().

# builds a Seurat object whose cells have the given number of detected genes
# and the given mitochondrial percentages
make_qc_seurat <- function(n_features, percent_mt) {
    # one column per cell over 6 genes: the first n genes have a count of 1,
    # the rest 0, so Seurat computes nFeature_RNA = n for that cell
    counts <- vapply(n_features, \(n) rep(c(1, 0), c(n, 6 - n)),
        numeric(6))
    dimnames(counts) <- list(paste0("gene", 1:6),
        paste0("cell", seq_along(n_features)))
    # suppress Seurat warning about tiny data set
    seurat_obj <- suppressWarnings(Seurat::CreateSeuratObject(
        counts = methods::as(counts, "CsparseMatrix")))
    # set percent_mt directly instead of computing it from MT- genes
    seurat_obj$percent_mt <- percent_mt
    seurat_obj
}

test_that("select_cells keeps only cells strictly within the thresholds", {
    config <- make_test_config(qc_nfeature_min = 2, qc_nfeature_max = 5,
        qc_percent_mt_max = 5)
    seurat_obj <- make_qc_seurat(
        n_features = c(2, 3, 5, 4, 4, 1),
        percent_mt = c(0, 1, 0, 5, 4.9, 0))
    # make sure the test object has the intended numbers of genes
    expect_equal(seurat_obj$nFeature_RNA, c(cell1 = 2, cell2 = 3, cell3 = 5,
        cell4 = 4, cell5 = 4, cell6 = 1))

    # cell1: nFeature equal to min       -> removed
    # cell2: within all thresholds       -> kept
    # cell3: nFeature equal to max       -> removed
    # cell4: percent_mt equal to max     -> removed
    # cell5: within all thresholds       -> kept
    # cell6: nFeature below min          -> removed
    expect_equal(colnames(select_cells(seurat_obj, config)),
        c("cell2", "cell5"))
})

test_that("select_cells keeps all cells with permissive thresholds", {
    # all cells are within the thresholds, none are removed
    config <- make_test_config(qc_nfeature_min = 0, qc_nfeature_max = 10,
        qc_percent_mt_max = 100)
    seurat_obj <- make_qc_seurat(n_features = c(1, 3, 6),
        percent_mt = c(0, 50, 99))
    expect_equal(colnames(select_cells(seurat_obj, config)),
        c("cell1", "cell2", "cell3"))
})

test_that("select_cells keeps the metadata of the remaining cells", {
    # cell3 is removed (1 gene)
    # metadata of cell1 and cell2 keep attached
    config <- make_test_config(qc_nfeature_min = 2, qc_nfeature_max = 5,
        qc_percent_mt_max = 5)
    seurat_obj <- make_qc_seurat(n_features = c(3, 4, 1),
        percent_mt = c(1.5, 2.5, 0))
    selected <- select_cells(seurat_obj, config)
    expect_equal(unname(selected$percent_mt), c(1.5, 2.5))
    expect_equal(unname(selected$nFeature_RNA), c(3, 4))
})
