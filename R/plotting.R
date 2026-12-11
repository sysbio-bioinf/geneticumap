#' @importFrom rlang .data

# saves a ggplot in the common output size of the package
save_plot <- function(plot, filename) {
    ggplot2::ggsave(filename = filename, plot = plot, width = 210,
        height = 170, units = "mm", dpi = 600)
}

# static UMAP of a pipeline run with the given parameter values `ind`
plot_umap_with_params <- function(count_data, config, ind, filename, ...) {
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

#' Plot the UMAP of an optimization result
#'
#' Creates a static UMAP (built with Seurat and ggplot2) of the result of
#' [run_optimization()],
#' with cells colored by cluster.
#' Optionally, the static UMAP and an interactive UMAP (self-contained HTML,
#' built with plotly) are saved to files.
#'
#' @param result The `SingleCellExperiment` returned by
#'   [run_optimization()].
#'   Its `"UMAP"` reduced dimensions and its `seurat_clusters` cell
#'   metadata are plotted.
#' @param file_html Optional path of the HTML file for the interactive plot
#'   to be saved. Hovering a cell in the interactive plot shows the top 20
#'   marker genes of its cluster, taken from
#'   `S4Vectors::metadata(result)$geneticumap$markers`.
#'   The file is self-contained if pandoc is available. Otherwise, a warning
#'   is given and its JavaScript dependencies are saved to a folder
#'   `<name>_files` next to it.
#' @param file_static Optional path of the image file for the static plot
#'   to be saved. The file extension sets the format.
#'
#' @return The static plot as ggplot object. It is returned invisibly if a
#'   file is saved.
#' @export
#'
#' @examples
#' data_dir <- system.file("extdata", "exampledata", package="geneticumap")
#' counts <- Seurat::Read10X_h5(file.path(data_dir, "data.h5"))
#' sce <- run_optimization(
#'     se_object = SummarizedExperiment::SummarizedExperiment(
#'         assays = list(counts = counts)),
#'     mu = 2, lambda = 4, max_iterations = 2, num_processes = 1)
#'
#' # return the static plot, which can be extended with ggplot2
#' plot_umap(sce) + ggplot2::ggtitle("Optimized UMAP")
#'
#' # save the interactive and the static plot
#' plot_umap(sce, file_html = tempfile(fileext = ".html"),
#'     file_static = tempfile(fileext = ".png"))
plot_umap <- function(result, file_html = NULL, file_static = NULL) {
    checkmate::assert_class(result, "SingleCellExperiment")
    checkmate::assert_string(file_html, null.ok = TRUE)
    checkmate::assert_string(file_static, null.ok = TRUE)
    if (!"UMAP" %in% SingleCellExperiment::reducedDimNames(result)) {
        stop("'result' has no \"UMAP\" reduced dimensions", call. = FALSE)
    }
    clusters <- SummarizedExperiment::colData(result)$seurat_clusters
    if (is.null(clusters)) {
        stop("'result' has no 'seurat_clusters' cell metadata", call. = FALSE)
    }
    names(clusters) <- colnames(result)
    seurat <- Seurat::as.Seurat(result)
    SeuratObject::Idents(seurat) <- clusters
    plot_umap_files(umap = SingleCellExperiment::reducedDim(result, "UMAP"),
        clusters = clusters,
        markers = S4Vectors::metadata(result)$geneticumap$markers,
        seurat = seurat,
        file_html = file_html, file_static = file_static)
}

# creates the static and interactive UMAP plot (if file path is given) and
# saves them to files
# the static plot is always returned
plot_umap_files <- function(umap, clusters, markers, seurat, file_html,
    file_static) {
    umap <- data.frame(umap,
        cluster = as.character(clusters[rownames(umap)]))
    # order clusters numerically rather than alphabetically in the legend
    cluster_ids <- as.character(sort(unique(as.integer(umap$cluster))))
    cluster_labels <- paste("Cluster", cluster_ids)
    cluster_colors <- stats::setNames(grDevices::hcl.colors(
        length(cluster_ids), palette = "Dynamic"), cluster_ids)
    umap$cluster_label <- factor(paste("Cluster", umap$cluster),
        levels = cluster_labels)

    umap$hover <- as.character(umap$cluster_label)
    if (NROW(markers) > 0L) {
        umap$hover <- marker_hover_text(markers)[umap$cluster]
    }

    p <- plotly::plot_ly(umap, x = ~umap_1, y = ~umap_2, type = "scattergl",
        mode = "markers", color = ~cluster_label,
        colors = unname(cluster_colors), text = ~hover, hoverinfo = "text")
    if (!is.null(file_html)) save_widget(p, file_html)

    # the reduction is "umap" from Seurat and "UMAP" after as.Seurat(sce)
    reduction <- grep("^umap$", SeuratObject::Reductions(seurat),
        ignore.case = TRUE, value = TRUE)[1]
    if (is.na(reduction)) {
        stop("the Seurat object has no UMAP reduction", call. = FALSE)
    }
    umap_plot <- Seurat::DimPlot(seurat, reduction = reduction) +
        ggplot2::scale_color_manual(name = "Cluster", values = cluster_colors,
            labels = cluster_labels, drop = FALSE) +
        ggplot2::theme(plot.margin = ggplot2::margin(5, 5, 0, 5))
    if (!is.null(file_static)) save_plot(umap_plot, file_static)
    if (is.null(file_html) && is.null(file_static)) umap_plot
    else invisible(umap_plot)
}

#' Plot the fitness of each individual per generation
#'
#' Creates a scatter plot with the generation on the x axis and the fitness
#' (Calinski-Harabasz index) of each individual of that generation on the
#' y axis.
#'
#' @param result The `SingleCellExperiment` returned by
#'   [run_optimization()],
#'   or a data frame with the columns `generation` and `fitness`, such as
#'   `S4Vectors::metadata(result)$geneticumap$fitness_evolution`.
#' @param file Optional path of the image file to save the plot to. The file
#'   extension sets the format, as in
#'   [ggplot2::ggsave()]. If `NULL`
#'   (default), the plot is not saved.
#' @param ymax Upper limit of the y axis. Defaults to the largest fitness
#'   value plus 5%.
#'
#' @return The ggplot object. It is returned invisibly if `file` is given.
#' @export
#'
#' @examples
#' fitness_evolution <- data.frame(generation = rep(0:2, each = 4),
#'     fitness = c(10, 12, 9, 11, 13, 12, 14, 11, 15, 14, 13, 16))
#' plot_fitness(fitness_evolution)
#'
#' # save the plot as PNG file
#' plot_fitness(fitness_evolution, file = tempfile(fileext = ".png"))
plot_fitness <- function(result, file = NULL, ymax = NULL) {
    checkmate::assert_string(file, null.ok = TRUE)
    if (inherits(result, "SingleCellExperiment")) {
        fitness <- S4Vectors::metadata(result)$geneticumap$fitness_evolution
        if (is.null(fitness)) {
            stop("'result' has no geneticumap fitness metadata",
                call. = FALSE)
        }
    } else {
        checkmate::assert_data_frame(result)
        checkmate::assert_names(colnames(result),
            must.include = c("generation", "fitness"))
        fitness <- result
    }
    if (is.null(ymax)) {
        ymax <- max(c(0, fitness$fitness), na.rm = TRUE) * 1.05
    }
    scatter_plot <- ggplot2::ggplot(fitness, ggplot2::aes(
        x = .data[["generation"]], y = .data[["fitness"]])) +
        ggplot2::coord_cartesian(ylim = c(0, ymax)) +
        ggplot2::geom_point(size = 0.3) +
        ggplot2::labs(x = "Generation", y = "Fitness")
    if (is.null(file)) return(scatter_plot)
    save_plot(scatter_plot, file)
    invisible(scatter_plot)
}

# fitness of each individual per generation of an ecr result, as a data frame
# with the columns generation (starting at 0) and fitness
fitness_table <- function(ecr_result) {
    do.call(rbind, lapply(seq_len(ecr_result$log$env$n.gens),
        function(generation) {
            population <- ecr_result$log$env$pop[[generation]]
            data.frame(generation = generation - 1L,
                fitness = as.numeric(population$fitness))
        }))
}

# fitness of the default parameter set
calc_default_fitness <- function(fitness_fun, config) {
    p <- unlist(config$sc_clustering$default, use.names = FALSE)
    as.numeric(fitness_fun(p))
}

# fitness plot of an ecr result, with the y axis also covering the fitness of
# the default parameter set
plot_fitness_from_evolution <- function(fitness_fun, config, output_file,
    res) {
    default_fitness <- calc_default_fitness(fitness_fun = fitness_fun,
        config = config)
    fitness <- fitness_table(res)
    ymax <- max(c(fitness$fitness, default_fitness), na.rm = TRUE) * 1.05
    plot_fitness(fitness, file = output_file, ymax = ymax)
}

# saves an htmlwidget to an HTML file
# self-contained files need pandoc, so without pandoc the dependencies are
# saved to a folder next to the file
save_widget <- function(widget, file) {
    selfcontained <- requireNamespace("rmarkdown", quietly = TRUE) &&
        rmarkdown::pandoc_available()
    if (!selfcontained) {
        warning("pandoc is not available, so '", file, "' is not ",
            "self-contained: its dependencies are saved to '",
            sub("\\.[^.]*$", "", basename(file)), "_files'",
            call. = FALSE)
    }
    htmlwidgets::saveWidget(widget, file, selfcontained = selfcontained)
}
