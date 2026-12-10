# Unit tests for the fitness function, which scores a candidate by the
# Calinski-Harabasz index of its UMAP coordinates and cluster labels.

# fixed UMAP coordinates with Calinski-Harabasz index computed by hand.
# two clusters of two points each:
#   cluster 1: (0, 0), (0, 1)   centroid (0, 0.5)
#   cluster 2: (10, 0), (10, 1) centroid (10, 0.5)
# overall centroid (5, 0.5)
# between-cluster dispersion B = 2 * 5^2 + 2 * 5^2 = 100
# within-cluster dispersion W = 4 * 0.5^2 = 1
# Calinski-Harabasz = (B / (k - 1)) / (W / (n - k)) = (100 / 1) / (1 / 2) = 200
known_umap <- data.frame(umap_1 = c(0, 0, 10, 10), umap_2 = c(0, 1, 0, 1),
    ident = factor(c("0", "0", "1", "1")))

test_that("fitness_function returns the Calinski-Harabasz index", {
    # mock get_umap_coords call
    local_mocked_bindings(get_umap_coords = function(...) known_umap)

    # candidate values and count data are not used by the mock
    fitness <- fitness_function("Calinski_Harabasz",
        umap_coordinates = numeric(12), count_data = NULL,
        config = make_test_config())
    expect_equal(unname(fitness), 200)
})

test_that("fitness_function returns -1e9 and warns if the pipeline fails", {
    # mock get_umap_coords call
    local_mocked_bindings(get_umap_coords = function(...) stop("too few cells"))

    # candidate gets a very bad fitness instead of an error
    expect_warning(
        fitness <- fitness_function("Calinski_Harabasz",
            umap_coordinates = numeric(12), count_data = NULL,
            config = make_test_config()),
        "Fitness evaluation failed for candidate: too few cells")
    expect_equal(fitness, -1e9)
})

test_that("fitness_function_factory passes the candidate on", {
    # mock get_umap_coords call, store the candidate the mock receives
    received <- NULL
    local_mocked_bindings(get_umap_coords = function(count_data, config,
        parm) {
        received <<- parm
        known_umap
    })

    # factory adds the count data and config
    fitness_fun <- fitness_function_factory("Calinski_Harabasz",
        count_data = NULL, config = make_test_config())
    candidate <- c(10000, 2000, 10, 0.5, 30, 0.3, rep(0.1, 6))

    expect_equal(unname(fitness_fun(candidate)), 200)
    expect_equal(received, candidate)
})

test_that("the Calinski-Harabasz index is maximized", {
    # a higher index means better separated clusters
    expect_false(fitness_function_is_minimize)
})
