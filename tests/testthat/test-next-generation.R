# Unit tests for create_next_generation(), one iteration of the evolution:
# select parents, mutate them into lambda offspring, evaluate the offspring
# and select the mu survivors.

# register parallelization level as in run_optimization()
parallelMap::parallelRegisterLevels(package = "ecr", levels = "evaluateFitness")

# define fitness as the sum of the two parameters of an individual (maximized)
dummy_fitness <- function(ind) sum(ind[1:2])

# mutator that shifts both parameters by a fixed amount
# fitness offspring = fitness parent + 2 * shift
shift_mutator <- function(shift) {
    ecr::makeMutator(function(ind, ...) ind + c(shift, shift, 0, 0),
        supported = "float")
}

# same setup as run_evolution(): tournament selection for mating and greedy
# selection for survival
make_toy_control <- function(mutator) {
    create_ecr_control(dummy_fitness, minimize = FALSE, n.objectives = 1L,
        representation = "float", mutator = mutator,
        parent.selector = ecr::selTournament,
        survival.selector = ecr::selGreedy)
}

# parents with fitness 2, 4 and 6 (mu = 3); like run_evolution(), each
# individual also stores its fitness as attribute
make_toy_generation <- function(control) {
    population <- list(c(1, 1, 0.1, 0.1), c(2, 2, 0.1, 0.1),
        c(3, 3, 0.1, 0.1))
    fitness <- ecr::evaluateFitness(control, population)
    for (i in seq_along(population)) {
        attr(population[[i]], "fitness") <- fitness[, i]
    }
    list(population = population, fitness = fitness)
}

# one iteration with mutation probability 1, so every offspring is shifted
next_generation <- function(control, previous_gen, strategy, lambda = 3L) {
    create_next_generation(iter = 1L, control = control,
        previous_gen = previous_gen, lower = c(-Inf, -Inf, 0, 0),
        upper = c(Inf, Inf, 1, 1), lambda = lambda, p.mut = 1,
        survival.strategy = strategy, n.elite = 0L)
}

# set.seed() before each iteration fixes the random parent selection

test_that("plus strategy keeps better parents over worse offspring", {
    # every offspring is 200 worse than its parent
    control <- make_toy_control(shift_mutator(-100))
    set.seed(1)
    next_gen <- next_generation(control, make_toy_generation(control), "plus")

    # all parents beat all offspring, so exactly the parents survive
    expect_equal(sort(as.numeric(next_gen$fitness)), c(2, 4, 6))
    expect_length(next_gen$population, 3L)
})

test_that("comma strategy replaces all parents by offspring", {
    # same worse offspring as above, but the parents may not survive
    control <- make_toy_control(shift_mutator(-100))
    set.seed(1)
    next_gen <- next_generation(control, make_toy_generation(control),
        "comma")

    # offspring of parents with fitness 2, 4 or 6 have fitness -198/-196/-194
    expect_length(next_gen$population, 3L)
    expect_true(all(as.numeric(next_gen$fitness) %in% c(-198, -196, -194)))
})

test_that("plus strategy takes better offspring over parents", {
    # every offspring is 2 better than its parent
    control <- make_toy_control(shift_mutator(1))
    set.seed(1)
    previous_gen <- make_toy_generation(control)
    next_gen <- next_generation(control, previous_gen, "plus")

    # the best possible offspring comes from the best parent (6 + 2 = 8)
    # with this seed the tournament selects the best parent at least once
    expect_gte(max(next_gen$fitness), 8)
    # with plus, the survivors can never be worse than the old population
    expect_gte(min(next_gen$fitness), min(previous_gen$fitness))
})

test_that("population size stays mu with more offspring than parents", {
    # lambda = 6 offspring for mu = 3 parents: survival must reduce the
    # population back to mu for both strategies
    control <- make_toy_control(shift_mutator(1))
    for (strategy in c("plus", "comma")) {
        set.seed(1)
        next_gen <- next_generation(control, make_toy_generation(control),
            strategy, lambda = 6L)
        expect_length(next_gen$population, 3L)
        # the fitness matrix has one column per individual
        expect_equal(ncol(next_gen$fitness), 3L)
    }
})

test_that("offspring carry their fitness as attribute", {
    # with comma all survivors are offspring, whose fitness attribute is set
    # in create_next_generation()
    control <- make_toy_control(shift_mutator(1))
    set.seed(1)
    next_gen <- next_generation(control, make_toy_generation(control),
        "comma")

    attr_fitness <- vapply(next_gen$population, attr, numeric(1), "fitness")
    # the attribute matches the returned fitness matrix ...
    expect_equal(attr_fitness, as.numeric(next_gen$fitness))
    # ... and the fitness computed directly from each individual
    expect_equal(attr_fitness,
        vapply(next_gen$population, dummy_fitness, numeric(1)))
})

test_that("best fitness never decreases over generations with plus", {
    # with the real adaptive mutator the offspring are random, but plus is
    # elitist: the best individual always survives, so the best fitness can
    # only stay the same or increase
    control <- make_toy_control(setup_mutator("adaptive",
        adapt_mutation_rate = 0.7, n_dim = 4L))
    set.seed(42)
    gen <- make_toy_generation(control)
    best <- max(gen$fitness)
    for (iter in 1:5) {
        gen <- create_next_generation(iter, control, gen,
            lower = c(0, 0, 0.00005, 0.00005), upper = c(10, 10, 1, 1),
            lambda = 3L, p.mut = 1, survival.strategy = "plus", n.elite = 0L)
        expect_gte(max(gen$fitness), best)
        best <- max(gen$fitness)
    }
})
