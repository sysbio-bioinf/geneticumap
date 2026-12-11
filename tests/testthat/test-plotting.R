# small SingleCellExperiment shaped like a run_optimization() result
make_result_sce <- function() {
    counts <- matrix(1, nrow = 5, ncol = 4,
        dimnames = list(paste0("gene", 1:5), paste0("cell", 1:4)))
    sce <- SingleCellExperiment::SingleCellExperiment(
        assays = list(counts = counts, logcounts = counts))
    SingleCellExperiment::reducedDim(sce, "UMAP") <- matrix(
        c(1, 2, 3, 4, 4, 3, 2, 1), ncol = 2,
        dimnames = list(colnames(sce), c("umap_1", "umap_2")))
    sce$seurat_clusters <- factor(c("0", "0", "1", "1"))
    S4Vectors::metadata(sce)$geneticumap <- list(
        fitness_evolution = data.frame(generation = rep(0:1, each = 2),
            fitness = c(10, 12, 15, 14)))
    sce
}

# plot_fitness() reads the fitness table from the metadata of the result
test_that("plot_fitness accepts a run_optimization result", {
    file <- tempfile(fileext = ".png")
    p <- plot_fitness(make_result_sce(), file = file)

    expect_true(file.exists(file))
    expect_s3_class(p, "ggplot")
    # the y axis reaches 5% above the highest fitness by default
    expect_equal(p$coordinates$limits$y, c(0, 15 * 1.05))
})

test_that("plot_fitness accepts a fitness table and a given ymax", {
    fitness_evolution <- data.frame(generation = 0:1, fitness = c(1, 2))
    p <- plot_fitness(fitness_evolution, file = tempfile(fileext = ".png"),
        ymax = 10)
    expect_equal(p$coordinates$limits$y, c(0, 10))
})

test_that("plot_fitness rejects results without fitness values", {
    sce <- make_result_sce()
    S4Vectors::metadata(sce)$geneticumap <- NULL
    expect_error(plot_fitness(sce, file = tempfile(fileext = ".png")),
        "no geneticumap fitness metadata")
    expect_error(plot_fitness(data.frame(x = 1),
        file = tempfile(fileext = ".png")), "generation")
})

# plot_umap() writes both plots from the result
test_that("plot_umap accepts a run_optimization result", {
    file_html <- tempfile(fileext = ".html")
    file_static <- tempfile(fileext = ".png")
    p <- suppressWarnings(plot_umap(make_result_sce(), file_html = file_html,
        file_static = file_static))

    expect_true(file.exists(file_html))
    expect_true(file.exists(file_static))
    expect_s3_class(p, "plotly")
})

test_that("plot_umap rejects results without UMAP or clusters", {
    no_umap <- make_result_sce()
    SingleCellExperiment::reducedDim(no_umap, "UMAP") <- NULL
    expect_error(plot_umap(no_umap, file_html = tempfile(),
        file_static = tempfile()), "UMAP")

    no_clusters <- make_result_sce()
    no_clusters$seurat_clusters <- NULL
    expect_error(plot_umap(no_clusters, file_html = tempfile(),
        file_static = tempfile()), "seurat_clusters")

    expect_error(plot_umap(list(), file_html = tempfile(),
        file_static = tempfile()), "SingleCellExperiment")
})
