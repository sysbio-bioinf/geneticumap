# mutate.gauss --------------------------------------------------------------

test_that("mutate.gauss leaves values unchanged when p = 0", {
    x <- c(0.2, 0.5, 0.8)
    expect_equal(mutate.gauss(x, p = 0, sdev = 1, lower = 0, upper = 1), x)
})

test_that("mutate.gauss leaves values unchanged when sdev = 0", {
    x <- c(0.2, 0.5, 0.8)
    expect_equal(mutate.gauss(x, p = 1, sdev = 0, lower = 0, upper = 1), x)
})

test_that("mutate.gauss treats NA standard deviations as 0", {
    x <- c(0.2, 0.5, 0.8)
    expect_equal(mutate.gauss(x, p = 1, sdev = c(NA, NA, NA), lower = 0,
        upper = 1), x)
})

test_that("mutate.gauss clamps values to the bounds", {
    expect_equal(mutate.gauss(c(-5, 0.5, 10), p = 0, lower = c(0, 0, 0),
        upper = c(1, 1, 1)), c(0, 0.5, 1))
})

test_that("mutate.gauss adds normal noise to the selected values", {
    x <- c(1, 2, 3, 4)
    sdev <- c(0.1, 0.2, 0.3, 0.4)

    # draw the same random numbers as mutate.gauss does
    set.seed(42)
    mut_idx <- stats::runif(4) < 0.5
    noise <- stats::rnorm(sum(mut_idx), mean = 0, sd = sdev)
    expected <- x
    expected[mut_idx] <- expected[mut_idx] + noise

    set.seed(42)
    expect_equal(mutate.gauss(x, p = 0.5, sdev = sdev, lower = -Inf,
        upper = Inf), expected)
})

# adaptive mutator ----------------------------------------------------------

# two parameters followed by their two mutation rates
lower <- c(0, 10, 0.00005, 0.00005)
upper <- c(10, 100, 1, 1)

test_that("setup_mutator rejects unknown mutation types", {
    expect_error(setup_mutator("uniform", adapt_mutation_rate = 0.7,
        n_dim = 4L), "Unsupported mutation type: uniform")
})

test_that("adaptive mutator keeps the length of the individual", {
    mutator <- setup_mutator("adaptive", adapt_mutation_rate = 0.7, n_dim = 4L)
    expect_length(mutator(c(5, 50, 0.1, 0.1), lower = lower, upper = upper),
        4L)
})

test_that("adaptive mutator keeps mutation rates when adapt rate is 0", {
    # rlnorm(n) ^ 0 is 1, so the rates are multiplied by 1
    mutator <- setup_mutator("adaptive", adapt_mutation_rate = 0, n_dim = 4L)
    set.seed(1)
    res <- mutator(c(5, 50, 0.1, 0.3), lower = lower, upper = upper)
    expect_equal(res[3:4], c(0.1, 0.3))
})

test_that("adaptive mutator leaves parameters unchanged with rate 0", {
    # a rate of 0 stays 0 and gives a standard deviation of 0
    mutator <- setup_mutator("adaptive", adapt_mutation_rate = 0.7, n_dim = 4L)
    set.seed(1)
    expect_equal(mutator(c(5, 50, 0, 0), lower = lower, upper = upper),
        c(5, 50, 0, 0))
})

test_that("adaptive mutator scales mutation rates by log-normal factors", {
    mutator <- setup_mutator("adaptive", adapt_mutation_rate = 1, n_dim = 4L)
    set.seed(7)
    expected_rates <- c(0.1, 0.2) * stats::rlnorm(2)
    set.seed(7)
    res <- mutator(c(5, 50, 0.1, 0.2), lower = lower, upper = upper)
    expect_equal(res[3:4], expected_rates)
})

test_that("adaptive mutator keeps parameters within their bounds", {
    mutator <- setup_mutator("adaptive", adapt_mutation_rate = 0.7, n_dim = 4L)
    set.seed(123)
    params <- t(replicate(200, mutator(c(9.9, 11, 1, 1), lower = lower,
        upper = upper)[1:2]))
    expect_true(all(params[, 1] >= 0 & params[, 1] <= 10))
    expect_true(all(params[, 2] >= 10 & params[, 2] <= 100))
})
