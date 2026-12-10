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

    umap_plot <- Seurat::DimPlot(res$best.seurat, reduction = "umap") +
        ggplot2::scale_color_manual(name = "Cluster", values = cluster_colors,
            labels = cluster_labels, drop = FALSE) +
        ggplot2::theme(plot.margin = ggplot2::margin(5, 5, 0, 5))
    save_plot(umap_plot, output_file_static)
    invisible(p)
}

# x axis = generation, y axis = fitness of each individual per generation
scatter_singledim <- function(ecr_result, file_name, ymax, default_chi) {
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
    scatter_plot <- ggplot2::ggplot(indexed_fitness, ggplot2::aes(x =
        .data[["Generation"]], y = .data[["Fitness"]])) +
        ggplot2::coord_cartesian(ylim = c(0, ymax)) +
        ggplot2::geom_point(size = 0.3)
    save_plot(scatter_plot, file_name)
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
    scatter_singledim(res, output_file, ymax, default_chi)
}
