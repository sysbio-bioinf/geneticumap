#' @importFrom rlang .data

# saves a ggplot in the common output size of the package
save_plot <- function(plot, filename) {
    ggplot2::ggsave(filename = filename, plot = plot, width = 210,
        height = 170, units = "mm", dpi = 600)
}

plot_umap <- function(count_data, config, ind, filename, ...) {
    ind <- as.list(ind)
    names(ind) <- config$evolution$optimization_params
    umap_plot <- Seurat::DimPlot(sc_clustering_pipeline(count_data =
        count_data, config = config, params = ind), reduction = "umap", ...) +
        ggplot2::scale_color_discrete(name = "Cluster", labels = function(x)
            paste("Cluster", x)) +
        ggplot2::theme(plot.margin = ggplot2::margin(5, 5, 0, 5))
    save_plot(umap_plot, filename)
}

# hover text per cluster: its top 20 marker genes, five per line
marker_hover_text <- function(markers) {
    vapply(split(markers, as.character(markers$cluster)), \(df) {
        genes <- utils::head(df$gene[order(df$avg_log2FC,
            decreasing = TRUE)], 20)
        lines <- vapply(split(genes, (seq_along(genes) - 1) %/% 5),
            paste, character(1), collapse = ", ")
        paste0("Cluster: ", df$cluster[1], "<br>Top 20 markers:<br>",
            paste(lines, collapse = "<br>"))
    }, character(1))
}

#' Plot an optimized UMAP as interactive and static figures
#'
#' Writes an interactive UMAP (self-contained HTML, built with plotly) and a
#' static UMAP (PNG, built with Seurat and ggplot2) of an optimization result,
#' with cells colored by cluster. If marker genes are supplied, hovering a cell
#' in the interactive plot shows the top 20 markers of its cluster.
#'
#' @param output_file_html Path of the HTML file for the interactive plot.
#' @param output_file_static Path of the image file for the static plot. The
#'   file extension sets the format, as in [ggplot2::ggsave()].
#' @param res A list with the elements
#'   * `best.umap`: matrix of UMAP coordinates with columns `umap_1` and
#'     `umap_2` and cell barcodes as row names,
#'   * `best.clusters`: cluster identity per cell, named by cell barcode,
#'   * `best.markers`: `NULL`, or a data frame of marker genes with the
#'     columns `cluster`, `gene` and `avg_log2FC`, as returned by
#'     [Seurat::FindAllMarkers()],
#'   * `best.seurat`: Seurat object with a `"umap"` (or `"UMAP"`) reduction and
#'     the cluster identities set as its `Idents()`.
#'
#' @return The plotly widget, invisibly.
#' @export
#'
#' @examples
#' data_dir <- system.file("extdata", "exampledata", package="geneticumap")
#' counts <- Seurat::Read10X_h5(file.path(data_dir, "data.h5"))
#' sce <- run_optimization(
#'     se_object = SummarizedExperiment::SummarizedExperiment(
#'         assays = list(counts = counts)),
#'     mu = 2, lambda = 4, max_iterations = 2, num_processes = 1)
#' clusters <- SummarizedExperiment::colData(sce)$seurat_clusters
#' names(clusters) <- colnames(sce)
#' seurat_obj <- SeuratObject::as.Seurat(sce)
#' SeuratObject::Idents(seurat_obj) <- clusters
#' plot_interactive_umap_from_res(
#'     output_file_html = tempfile(fileext = ".html"),
#'     output_file_static = tempfile(fileext = ".png"),
#'     res = list(best.umap = SingleCellExperiment::reducedDim(sce, "UMAP"),
#'         best.clusters = clusters, best.markers = NULL,
#'         best.seurat = seurat_obj))
plot_interactive_umap_from_res <- function(output_file_html,
    output_file_static, res) {
    umap <- data.frame(res$best.umap,
        cluster = as.character(res$best.clusters[rownames(res$best.umap)]))
    # order clusters numerically rather than alphabetically in the legend
    cluster_ids <- as.character(sort(unique(as.integer(umap$cluster))))
    cluster_labels <- paste("Cluster", cluster_ids)
    cluster_colors <- stats::setNames(grDevices::hcl.colors(
        length(cluster_ids), palette = "Dynamic"), cluster_ids)
    umap$cluster_label <- factor(paste("Cluster", umap$cluster),
        levels = cluster_labels)

    umap$hover <- as.character(umap$cluster_label)
    if (NROW(res$best.markers) > 0L) {
        umap$hover <- marker_hover_text(res$best.markers)[umap$cluster]
    }

    p <- plotly::plot_ly(umap, x = ~umap_1, y = ~umap_2, type = "scattergl",
        mode = "markers", color = ~cluster_label,
        colors = unname(cluster_colors), text = ~hover, hoverinfo = "text")
    htmlwidgets::saveWidget(p, output_file_html, selfcontained = TRUE)

    # the reduction is "umap" from Seurat and "UMAP" after as.Seurat(sce)
    reduction <- grep("^umap$", SeuratObject::Reductions(res$best.seurat),
        ignore.case = TRUE, value = TRUE)[1]
    if (is.na(reduction)) {
        stop("'res$best.seurat' has no UMAP reduction", call. = FALSE)
    }
    umap_plot <- Seurat::DimPlot(res$best.seurat, reduction = reduction) +
        ggplot2::scale_color_manual(name = "Cluster", values = cluster_colors,
            labels = cluster_labels, drop = FALSE) +
        ggplot2::theme(plot.margin = ggplot2::margin(5, 5, 0, 5))
    save_plot(umap_plot, output_file_static)
    invisible(p)
}

#' Plot the fitness of each individual per generation
#'
#' Saves a scatter plot with the generation on the x axis and the fitness
#' (Calinski-Harabasz index) of each individual of that generation on the
#' y axis.
#'
#' @param ecr_result Either a data frame with the columns `generation` and
#'   `fitness`, such as `S4Vectors::metadata(sce)$geneticumap$fitness_evolution`
#'   of a [run_optimization()] result, or a result object of [ecr::ecr()] with
#'   a population log.
#' @param file_name Path of the image file to write. The file extension sets
#'   the format, as in [ggplot2::ggsave()].
#' @param ymax Upper limit of the y axis. Defaults to the largest fitness
#'   value plus 5%.
#'
#' @return The ggplot object, invisibly.
#' @export
#'
#' @examples
#' fitness_evolution <- data.frame(generation = rep(0:2, each = 4),
#'     fitness = c(10, 12, 9, 11, 13, 12, 14, 11, 15, 14, 13, 16))
#' scatter_singledim(fitness_evolution,
#'     file_name = tempfile(fileext = ".png"))
scatter_singledim <- function(ecr_result, file_name, ymax = NULL) {
    if (is.data.frame(ecr_result)) {
        indexed_fitness <- data.frame(Fitness = ecr_result$fitness,
            Generation = ecr_result$generation)
    } else {
        population <- ecr_result$log$env$pop
        indexed_fitness <- as.data.frame(do.call(rbind,
            lapply(seq_along(population), function(i) {
                t(vapply(population[[i]]$fitness,
                    function(x) c(x, i - 1), FUN.VALUE = numeric(2)))})))
        colnames(indexed_fitness) <- c("Fitness", "Generation")
    }
    if (is.null(ymax)) {
        ymax <- max(c(0, indexed_fitness$Fitness), na.rm = TRUE) * 1.05
    }
    scatter_plot <- ggplot2::ggplot(indexed_fitness, ggplot2::aes(x =
        .data[["Generation"]], y = .data[["Fitness"]])) +
        ggplot2::coord_cartesian(ylim = c(0, ymax)) +
        ggplot2::geom_point(size = 0.3)
    save_plot(scatter_plot, file_name)
    invisible(scatter_plot)
}

calc_default_chi <- function(fitness_fun, config) {
    p <- unlist(config$sc_clustering$default, use.names = FALSE)
    as.numeric(fitness_fun(p))
}

calc_ymax <- function(ecr_result, default_chi, pad = 0.05) {
    pop <- ecr_result$log$env$pop
    vals <- unlist(lapply(pop, \(g) as.numeric(g$fitness)))
    max(c(vals, default_chi), na.rm = TRUE) * (1 + pad)
}

# wrapper with dynamic ymax and default_chi based on results object
scatter_plot_from_res <- function(fitness_fun, config, output_file, res) {
    default_chi <- calc_default_chi(fitness_fun = fitness_fun, config = config)
    ymax <- calc_ymax(res, default_chi)
    scatter_singledim(res, output_file, ymax)
}
