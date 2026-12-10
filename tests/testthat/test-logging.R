# Unit tests for create_logging_setup(), which defines the statistics that
# ecr logs for each generation.

# fitness values of a population with minimum 1, mean 3 and maximum 5
fitness <- c(1, 5, 3)

# applies each logged statistic to fitness and returns the results in the
# order the statistics were requested
apply_stats <- function(log_stats_list) {
    vapply(log_stats_list$fitness, \(stat) stat$fun(fitness), numeric(1))
}

test_that("logging names each statistic after the fitness function", {
    # these names become the column names of the logged statistics
    stats <- create_logging_setup(c("worst", "mean", "best"),
        "Calinski_Harabasz", minimize = FALSE)
    expect_named(stats$fitness, c("Calinski_Harabasz worst",
        "Calinski_Harabasz mean", "Calinski_Harabasz best"))
})

test_that("worst is the minimum and best the maximum when maximizing", {
    # the Calinski-Harabasz index is maximized
    stats <- create_logging_setup(c("worst", "mean", "best"), "CH",
        minimize = FALSE)
    expect_equal(unname(apply_stats(stats)), c(1, 3, 5))
})

test_that("logging only sets up the requested statistics", {
    stats <- create_logging_setup("best", "CH", minimize = FALSE)
    expect_named(stats$fitness, "CH best")
    expect_equal(unname(apply_stats(stats)), 5)
})

test_that("logging statistics accept a fitness matrix", {
    # ecr passes the fitness as a 1 x n matrix
    stats <- create_logging_setup(c("worst", "mean", "best"), "CH",
        minimize = FALSE)
    fitness_matrix <- matrix(fitness, nrow = 1)
    expect_equal(unname(vapply(stats$fitness, \(stat)
        stat$fun(fitness_matrix), numeric(1))), c(1, 3, 5))
})
