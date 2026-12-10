# Unit tests for check_parameter_validity(), the check of all user input to
# run_optimization().

# call check_parameter_validity with the defaults of run_optimization()
# single values can be overridden by name
check_params <- function(...) {
    args <- utils::modifyList(list(se_object = NULL, data_dir = tempdir(),
        gene_column = 1, max_iterations = 10, mu = 5, lambda = 10,
        survival_strategy = "plus", probability_mutation = 0.3,
        adapt_mutation_rate = 0.7, scale_factor_min = 1000,
        nfeatures_min = 500, dimensionality_min = 5, resolution_min = 0.1,
        umap_neighbors_min = 5, umap_min_dist_min = 0.01,
        scale_factor_max = 50000, nfeatures_max = 5000,
        dimensionality_max = 50, resolution_max = 2, umap_neighbors_max = 50,
        umap_min_dist_max = 0.7, num_processes = 1, qc_nfeature_min = 200,
        qc_nfeature_max = 2500, qc_percent_mt_max = 5,
        mt_gene_pattern = "^MT-", qc_gene_min_cells = 3), list(...),
        keep.null = TRUE)  # keeps arguments set to NULL
    do.call(check_parameter_validity, args)
}

test_that("the defaults of run_optimization are valid", {
    # all other tests change one value of this valid set
    expect_no_error(check_params())
})

# input data -----------------------------------------------------------------

test_that("either se_object or data_dir is required", {
    expect_error(check_params(data_dir = NULL),
        "Either 'se_object' or 'data_dir' must be provided.")
})

test_that("data_dir must be an existing directory", {
    expect_error(check_params(data_dir = file.path(tempdir(), "missing")),
        "does not exist")
})

test_that("se_object must be a SummarizedExperiment with a counts assay", {
    counts <- matrix(1, 2, 2)
    # valid: a SummarizedExperiment with an assay named "counts"
    expect_no_error(check_params(data_dir = NULL,
        se_object = SummarizedExperiment::SummarizedExperiment(
            list(counts = counts))))
    # invalid: a plain matrix instead of a SummarizedExperiment
    expect_error(check_params(data_dir = NULL, se_object = counts),
        "SummarizedExperiment")
    # invalid: a SummarizedExperiment without a "counts" assay
    expect_error(check_params(data_dir = NULL,
        se_object = SummarizedExperiment::SummarizedExperiment(
            list(logcounts = counts))),
        "must contain a 'counts' assay")
})

# limits of the optimized parameters ----------------------------------------

# allowed range of each optimized parameter: _min must be at least `lower`
# and _max at most `upper`. `below` and `above` are just outside this range.
param_limits <- data.frame(
    min_name = c("scale_factor_min", "nfeatures_min", "dimensionality_min",
        "resolution_min", "umap_neighbors_min", "umap_min_dist_min"),
    max_name = c("scale_factor_max", "nfeatures_max", "dimensionality_max",
        "resolution_max", "umap_neighbors_max", "umap_min_dist_max"),
    below = c(999, 499, 4, 0.09, 4, 0.009),
    lower = c(1000, 500, 5, 0.1, 5, 0.01),
    upper = c(50000, 5000, 50, 2, 50, 0.7),
    above = c(50001, 5001, 51, 2.01, 51, 0.71))

test_that("lower limits of the optimized parameters are inclusive", {
    for (i in seq_len(nrow(param_limits))) {
        row <- param_limits[i, ]
        expect_no_error(do.call(check_params,
            stats::setNames(list(row$lower), row$min_name)))
        expect_error(do.call(check_params,
            stats::setNames(list(row$below), row$min_name)), row$min_name)
    }
})

test_that("upper limits of the optimized parameters are inclusive", {
    for (i in seq_len(nrow(param_limits))) {
        row <- param_limits[i, ]
        expect_no_error(do.call(check_params,
            stats::setNames(list(row$upper), row$max_name)))
        expect_error(do.call(check_params,
            stats::setNames(list(row$above), row$max_name)), row$max_name)
    }
})

test_that("a parameter can be fixed but min must not exceed max", {
    # _min = _max fixes the parameter and is allowed
    expect_no_error(check_params(dimensionality_min = 6,
        dimensionality_max = 6))
    # _max is checked against _min, so the error names _max
    expect_error(check_params(dimensionality_min = 20,
        dimensionality_max = 10), "dimensionality_max")
})

# evolution settings ---------------------------------------------------------

test_that("evolution settings are checked", {
    # only "plus" and "comma" are known survival strategies
    expect_error(check_params(survival_strategy = "Something"),
        "survival_strategy")
    expect_no_error(check_params(survival_strategy = "comma"))
    # population sizes, iterations and the gene column are positive integers
    expect_error(check_params(mu = 0), "mu")
    expect_error(check_params(mu = 2.5), "mu")
    expect_error(check_params(lambda = 0), "lambda")
    expect_error(check_params(max_iterations = 0), "max_iterations")
    expect_error(check_params(gene_column = 0), "gene_column")
    # probabilities and rates are within [0, 1]
    expect_no_error(check_params(probability_mutation = 1))
    expect_error(check_params(probability_mutation = 1.1),
        "probability_mutation")
    expect_error(check_params(adapt_mutation_rate = -0.1),
        "adapt_mutation_rate")
})

test_that("num_processes is limited by the available cores", {
    cores <- parallelly::availableCores()
    expect_no_error(check_params(num_processes = cores))
    expect_error(check_params(num_processes = cores + 1), "num_processes")
    expect_error(check_params(num_processes = 0), "num_processes")
})

# quality control ------------------------------------------------------------

test_that("quality control thresholds are checked", {
    # qc_nfeature_max must be at least qc_nfeature_min + 2, so that the
    # strict comparisons in select_cells() can keep any cell at all
    expect_no_error(check_params(qc_nfeature_min = 200,
        qc_nfeature_max = 202))
    expect_error(check_params(qc_nfeature_min = 200, qc_nfeature_max = 201),
        "qc_nfeature_max")
    expect_error(check_params(qc_nfeature_min = -1), "qc_nfeature_min")
    # the mitochondrial percentage is within [0, 100]
    expect_no_error(check_params(qc_percent_mt_max = 100))
    expect_error(check_params(qc_percent_mt_max = 101), "qc_percent_mt_max")
    # an empty pattern would match every gene as mitochondrial
    expect_error(check_params(mt_gene_pattern = ""), "mt_gene_pattern")
    expect_error(check_params(qc_gene_min_cells = -1), "qc_gene_min_cells")
})
