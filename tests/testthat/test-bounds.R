# Unit tests for the search space of the evolutionary algorithm.
# Each individual holds the six optimized parameters (in the order of
# optimization_params) followed by one mutation rate per parameter.

test_that("get_n_dim counts each parameter and its mutation rate", {
    # 6 parameters + 6 mutation rates
    expect_identical(get_n_dim(make_test_config()), 12L)
})

test_that("get_bounds returns parameter bounds followed by rate bounds", {
    # the parameter bounds are the _min / _max defaults of run_optimization();
    # the mutation rates are always bounded by [0.00005, 1]
    config <- make_test_config()
    bounds <- get_bounds(config)

    expect_equal(bounds$lower,
        c(1000, 500, 5, 0.1, 5, 0.01, rep(0.00005, 6)))
    expect_equal(bounds$upper,
        c(50000, 5000, 50, 2, 50, 0.7, rep(1, 6)))
})

test_that("get_bounds follows the order of optimization_params", {
    # change the first (scale_factor) and last (umap_min_dist) parameter to
    # check that the bounds end up at the matching positions 1 and 6
    config <- make_test_config(scale_factor_min = 2000,
        scale_factor_max = 3000, umap_min_dist_min = 0.2,
        umap_min_dist_max = 0.4)
    bounds <- get_bounds(config)

    expect_equal(bounds$lower[c(1, 6)], c(2000, 0.2))
    expect_equal(bounds$upper[c(1, 6)], c(3000, 0.4))
})

test_that("get_bounds gives equal bounds for a fixed parameter", {
    # setting _min = _max fixes a parameter: lower and upper bound are equal
    bounds <- get_bounds(make_test_config(dimensionality_min = 6,
        dimensionality_max = 6))
    expect_equal(bounds$lower[3], 6)
    expect_equal(bounds$upper[3], 6)
})

test_that("get_initial_solutions starts from the Seurat defaults", {
    # the defaults of the Seurat PBMC 3K tutorial are always evaluated,
    # each with a starting mutation rate of 0.1
    expect_equal(get_initial_solutions(make_test_config()),
        list(c(10000, 2000, 10, 0.5, 30, 0.3, rep(0.1, 6))))
})

test_that("the initial solution lies within the default bounds", {
    config <- make_test_config()
    bounds <- get_bounds(config)
    initial <- get_initial_solutions(config)[[1]]

    expect_length(initial, get_n_dim(config))
    expect_true(all(initial >= bounds$lower & initial <= bounds$upper))
})
