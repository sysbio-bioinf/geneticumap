# Unit tests for extract_best_candidate(), which takes the best individual of
# the evolution, rounds its parameters and runs the Seurat pipeline once more
# to get the UMAP, clusters and marker genes of the result.

# minimal Seurat object with a umap reduction and cluster identities, as
# returned by sc_clustering_pipeline()
make_clustered_seurat <- function() {
    counts <- methods::as(matrix(1, 3, 4, dimnames = list(
        paste0("gene", 1:3), paste0("cell", 1:4))), "CsparseMatrix")
    # suppress Seurat warning about tiny data set
    seurat_obj <- suppressWarnings(Seurat::CreateSeuratObject(counts))
    # fixed UMAP coordinates: two pairs of cells, 10 units apart
    embeddings <- matrix(c(0, 0, 10, 10, 0, 1, 0, 1), ncol = 2,
        dimnames = list(colnames(seurat_obj), c("umap_1", "umap_2")))
    seurat_obj[["umap"]] <- SeuratObject::CreateDimReducObject(
        embeddings = embeddings, key = "umap_", assay = "RNA")
    seurat_obj$seurat_clusters <- factor(c("0", "0", "1", "1"))
    seurat_obj
}

# best individual: six parameters followed by six mutation rates; the values
# are chosen so that rounding changes each of them
ecr_res <- list(best.x = list(c(12345.678, 1999.6, 9.6, 0.456, 29.4, 0.304,
    rep(0.1, 6))))
markers <- data.frame(gene = "gene1", cluster = "0", avg_log2FC = 1)

test_that("extract_best_candidate rounds the best parameters", {
    # mock sc_clustering_pipeline function
    local_mocked_bindings(sc_clustering_pipeline = function(...)
        list(data_obj = make_clustered_seurat(), markers = markers))
    best <- extract_best_candidate(count_data = NULL, res = ecr_res,
        config = make_test_config())

    # nfeatures, dimensionality and umap_neighbors become integers
    # the others are rounded to 2 decimals
    expect_identical(best$best.params, list(scale_factor = 12345.68,
        nfeatures = 2000L, dimensionality = 10L, resolution = 0.46,
        umap_neighbors = 29L, umap_min_dist = 0.3))
})

test_that("extract_best_candidate runs the pipeline with rounded values", {
    # mock sc_clustering_pipeline function, the mock stores what it receives
    received <- NULL
    local_mocked_bindings(sc_clustering_pipeline = function(count_data,
        config, params, return_markers = FALSE) {
        received <<- list(params = params, return_markers = return_markers)
        list(data_obj = make_clustered_seurat(), markers = markers)
    })
    best <- extract_best_candidate(count_data = NULL, res = ecr_res,
        config = make_test_config())

    # the returned UMAP must come from the same (rounded) values that are
    # reported to the user, and the marker genes must be computed
    expect_identical(received$params, best$best.params)
    expect_true(received$return_markers)
})

test_that("extract_best_candidate returns umap, clusters and markers", {
    # the results of the pipeline must be passed on unchanged
    seurat_obj <- make_clustered_seurat()
    # mock sc_clustering_pipeline function
    local_mocked_bindings(sc_clustering_pipeline = function(...)
        list(data_obj = seurat_obj, markers = markers))
    best <- extract_best_candidate(count_data = NULL, res = ecr_res,
        config = make_test_config())

    expect_equal(unname(best$best.umap[, 1]), c(0, 0, 10, 10))
    expect_equal(as.character(best$best.clusters), c("0", "0", "1", "1"))
    expect_identical(best$best.markers, markers)
    expect_s4_class(best$best.seurat, "Seurat")
})
