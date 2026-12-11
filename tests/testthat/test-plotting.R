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
test_that("plot_fitness returns a ggplot of a run_optimization result", {
    p <- plot_fitness(make_result_sce())

    expect_s3_class(p, "ggplot")
    # the y axis reaches 5% above the highest fitness by default
    expect_equal(p$coordinates$limits$y, c(0, 15 * 1.05))
})

test_that("plot_fitness saves to file and returns the plot invisibly", {
    file <- tempfile(fileext = ".png")
    expect_invisible(p <- plot_fitness(make_result_sce(), file = file))
    expect_true(file.exists(file))
    expect_s3_class(p, "ggplot")
})

test_that("plot_fitness accepts a fitness table and a given ymax", {
    fitness_evolution <- data.frame(generation = 0:1, fitness = c(1, 2))
    p <- plot_fitness(fitness_evolution, ymax = 10)
    expect_equal(p$coordinates$limits$y, c(0, 10))
})

test_that("plot_fitness rejects invalid input", {
    sce <- make_result_sce()
    S4Vectors::metadata(sce)$geneticumap <- NULL
    expect_error(plot_fitness(sce), "no geneticumap fitness metadata")
    expect_error(plot_fitness(data.frame(x = 1)), "generation")
    expect_error(plot_fitness(make_result_sce(), file = 1), "file")
})

# plot_umap() always returns the static plot and saves only the given files
test_that("plot_umap returns the static plot without saving", {
    p <- suppressWarnings(plot_umap(make_result_sce()))
    expect_s3_class(p, "ggplot")
})

test_that("plot_umap saves only the given files", {
    file_html <- tempfile(fileext = ".html")
    file_static <- tempfile(fileext = ".png")

    expect_invisible(p <- suppressWarnings(plot_umap(make_result_sce(),
        file_html = file_html)))
    expect_s3_class(p, "ggplot")
    expect_true(file.exists(file_html))
    expect_false(file.exists(file_static))

    unlink(file_html)
    expect_invisible(p <- suppressWarnings(plot_umap(make_result_sce(),
        file_static = file_static)))
    expect_s3_class(p, "ggplot")
    expect_true(file.exists(file_static))
    expect_false(file.exists(file_html))
})

# the hover text of the interactive plot shows the stored marker genes
test_that("plot_umap shows stored marker genes in the interactive plot", {
    sce <- make_result_sce()
    S4Vectors::metadata(sce)$geneticumap$markers <- data.frame(
        cluster = factor(c("0", "1")), gene = c("MARKERGENE0", "MARKERGENE1"),
        avg_log2FC = c(2, 3))
    file_html <- tempfile(fileext = ".html")
    suppressWarnings(plot_umap(sce, file_html = file_html))

    html <- paste(readLines(file_html, warn = FALSE), collapse = "\n")
    expect_match(html, "MARKERGENE0", fixed = TRUE)
    expect_match(html, "MARKERGENE1", fixed = TRUE)
})

test_that("plot_umap rejects invalid input", {
    no_umap <- make_result_sce()
    SingleCellExperiment::reducedDim(no_umap, "UMAP") <- NULL
    expect_error(plot_umap(no_umap), "UMAP")

    no_clusters <- make_result_sce()
    no_clusters$seurat_clusters <- NULL
    expect_error(plot_umap(no_clusters), "seurat_clusters")

    expect_error(plot_umap(list()), "SingleCellExperiment")
    expect_error(plot_umap(make_result_sce(), file_html = c("a", "b")),
        "file_html")
    expect_error(plot_umap(make_result_sce(), file_static = TRUE),
        "file_static")
})
