# Files named helper-*.R are sourced by testthat before the tests run, so the
# functions defined here are available in every test file

# builds a config with the default values of run_optimization()
# single values can be overridden by name, e.g. make_test_config(gene_column=2)
make_test_config <- function(...) {
    # replace the defaults by the values passed in ...
    args <- utils::modifyList(list(gene_column = 1, max_iterations = 10,
        mu = 5, lambda = 10, survival_strategy = "plus",
        probability_mutation = 0.3, adapt_mutation_rate = 0.7,
        scale_factor_min = 1000, nfeatures_min = 500, dimensionality_min = 5,
        resolution_min = 0.1, umap_neighbors_min = 5, umap_min_dist_min = 0.01,
        scale_factor_max = 50000, nfeatures_max = 5000,
        dimensionality_max = 50, resolution_max = 2, umap_neighbors_max = 50,
        umap_min_dist_max = 0.7, qc_nfeature_min = 200,
        qc_nfeature_max = 2500, qc_percent_mt_max = 5,
        mt_gene_pattern = "^MT-", qc_gene_min_cells = 3), list(...))
    # call create_config() directly, to allow configs with invalid values
    do.call(create_config, args)
}
