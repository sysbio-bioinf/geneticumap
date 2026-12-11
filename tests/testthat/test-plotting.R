# plot_fitness() accepts the fitness table of a run_optimization() result
test_that("plot_fitness writes a plot from a fitness table", {
    fitness_evolution <- data.frame(generation = rep(0:2, each = 2),
        fitness = c(10, 12, 13, 11, 15, 14))
    file <- tempfile(fileext = ".png")
    p <- plot_fitness(fitness_evolution, file = file)

    expect_true(file.exists(file))
    expect_s3_class(p, "ggplot")
    # the y axis reaches 5% above the highest fitness by default
    expect_equal(p$coordinates$limits$y, c(0, 15 * 1.05))
})

test_that("plot_fitness uses a given ymax", {
    fitness_evolution <- data.frame(generation = 0:1, fitness = c(1, 2))
    p <- plot_fitness(fitness_evolution, file = tempfile(fileext = ".png"),
        ymax = 10)
    expect_equal(p$coordinates$limits$y, c(0, 10))
})

# plot_umap() needs a UMAP reduction in the Seurat object for the static plot
test_that("plot_umap fails clearly without a UMAP reduction", {
    counts <- matrix(1, nrow = 5, ncol = 3,
        dimnames = list(paste0("gene", 1:5), paste0("cell", 1:3)))
    clusters <- stats::setNames(c("0", "0", "1"), colnames(counts))
    umap <- matrix(1:6, ncol = 2, dimnames = list(colnames(counts),
        c("umap_1", "umap_2")))
    result <- list(best.umap = umap, best.clusters = clusters,
        best.markers = NULL,
        best.seurat = suppressWarnings(SeuratObject::CreateSeuratObject(counts)))

    expect_error(plot_umap(result, file_html = tempfile(fileext = ".html"),
        file_static = tempfile(fileext = ".png")), "no UMAP reduction")
})
