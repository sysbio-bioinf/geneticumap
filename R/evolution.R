get_umap_coords <- function(count_data, config, parm) {
    params <- as.list(parm)
    names(params) <- config$evolution$optimization_params
    seurat_obj <- sc_clustering_pipeline(count_data = count_data, config =
        config, params = params)
    SeuratObject::FetchData(seurat_obj, c("umap_1", "umap_2", "ident"))
}

fitness_function_factory <- function(function_selection, count_data, config) {
    return(\(umap_coors) fitness_function(
        function_selection = function_selection,
        umap_coordinates = umap_coors, count_data = count_data, config = config
    ))
}

# fitness function definition
fitness_function <- function(function_selection, umap_coordinates,
    count_data, config) {
    umap_coors <- tryCatch(
        get_umap_coords(count_data = count_data, config = config, parm =
            umap_coordinates),
        error = function(e) {
            warning(sprintf("Fitness evaluation failed for candidate: %s",
                e$message), call. = FALSE)
            return(NULL)
        }
    )

    if (is.null(umap_coors)) {
        if (function_selection == "Calinski_Harabasz") {
            return(-1e9)
        }
        return(Inf)
    }

    umap_matrix <- cbind(umap_coors$umap_1, umap_coors$umap_2)
    unlist(clusterCrit::intCriteria(umap_matrix, as.integer(umap_coors$ident),
        function_selection))
}

fitness_function_is_minimize <- function(function_selection) {
    if (function_selection == "Calinski_Harabasz") {
        return(FALSE)
    } else {
        return(TRUE)
    }
}

# helper functions for mutation
#' @exportS3Method NULL
mutate.gauss <- function(X, p = 1, sdev = 0.01, lower, upper) {
    n <- length(X)
    mut.idx <- stats::runif(n) < p
    sdev[is.na(sdev)] <- 0 # set all NA values to 0
    mut.noise <- stats::rnorm(sum(mut.idx), mean = 0, sd = sdev)
    X[mut.idx] <- X[mut.idx] + mut.noise
    pmin(pmax(lower, X), upper)
}

check_numeric_mutator_arguments <- function(ind, lower, upper) {
    checkmate::assertNumeric(x = ind, min.len = 1L, any.missing = FALSE,
        all.missing = FALSE)
    checkmate::assertNumeric(x = lower, any.missing = FALSE, all.missing =
        FALSE)
    checkmate::assertNumeric(x = upper, any.missing = FALSE, all.missing =
        FALSE)
}

# mutation operator setup
setup_mutator <- function(mutation_type, adapt_mutation_rate, n_dim) {
    return(if (mutation_type == "adaptive") {
        ecr::makeMutator(
            function(ind, p = 1L, sdev = 0.05, lower, upper, ...) {
                check_numeric_mutator_arguments(ind, lower, upper)
                checkmate::assertNumber(p, lower = 0, finite = TRUE, na.ok =
                    FALSE)
                checkmate::assertNumber(sdev, lower = 0, finite = TRUE, na.ok
                    = FALSE)
                if (length(ind) %% 2 != 0) stop("Number of mutation rates
                does not match number of parameters!")

                n.parm <- n_dim / 2
                params <- ind[seq_len(n.parm)]
                mutation.rates <- ind[(n.parm + 1):length(ind)]

                mutation.rates <- mutation.rates * (stats::rlnorm(n.parm)
                    ^adapt_mutation_rate)

                range.size <- upper[seq_len(n.parm)] - lower[seq_len(n.parm)]
                sdev <- range.size * mutation.rates
                params <- mutate.gauss(params, p, sdev, lower[seq_len(n.parm)
                ], upper[seq_len(n.parm)])

                return(c(params, mutation.rates))
            },
            supported = "float")
    } else {
        stop("Unsupported mutation type: ", mutation_type)
    })
}

get_n_dim <- function(config) {
    n_dim <- length(config$evolution$optimization_params)
    if (config$evolution$mutation_type == "adaptive") {
        n_dim <- 2L * length(config$evolution$optimization_params)
    }
    return(n_dim)
}

get_initial_solutions <- function(config) {
    initial_solutions <- NULL
    if (config$evolution$init_default) {
        default_params <- unlist(config$sc_clustering$default, use.names =
            FALSE)
        initial_solutions <- list(default_params)
        if (config$evolution$mutation_type == "adaptive") {
            default_mut_rates <- rep(0.1,
                length(config$evolution$optimization_params))
            initial_solutions <- list(c(default_params, default_mut_rates))
        }
    }
    return(initial_solutions)
}

get_bounds <- function(config) {
    lower <- vapply(config$evolution$optimization_params,
        \(parm) config$sc_clustering$lower[[parm]],
        FUN.VALUE = numeric(1), USE.NAMES = FALSE
    )
    upper <- vapply(config$evolution$optimization_params,
        \(parm) config$sc_clustering$upper[[parm]],
        FUN.VALUE = numeric(1), USE.NAMES = FALSE
    )

    # adaptive bounds for mutation rates
    if (config$evolution$mutation_type == "adaptive") {
        lower <- c(lower, rep.int(0.00005,
            length(config$evolution$optimization_params)))
        upper <- c(upper, rep.int(1,
            length(config$evolution$optimization_params)))
    }

    return(list(lower = lower, upper = upper))
}

run_evolution <- function(config, count_data) {
    bounds <- get_bounds(config)
    n_dim <- get_n_dim(config)
    fitness_fun <- fitness_function_factory(
        function_selection = config$evolution$fitness_func,
        config = config, count_data = count_data)
    minimize <- fitness_function_is_minimize(config$evolution$fitness_func)
    initial_solutions <- get_initial_solutions(config)
    mutator <- setup_mutator(mutation_type = config$evolution$mutation_type,
        adapt_mutation_rate = config$evolution$adapt_mutation_rate,
        n_dim = n_dim)

    log_stats_list <- create_logging_setup(config$evolution$log$stats,
        config$evolution$fitness_func, minimize)
    control <- create_ecr_control(fitness_fun, minimize, n.objectives = 1,
        representation = "float", mutator, parent.selector = ecr::selTournament,
        survival.selector = ecr::selGreedy)
    log <- ecr::initLogger(control, log.stats = log_stats_list,
        log.pop = config$evolution$log$population, init.size = 1000L)

    gen.fun <- ecr::genReal
    gen.pars <- list(n.dim = n.dim, lower = bounds$lower, upper = bounds$upper)

    population <- do.call(ecr::initPopulation, c(list(mu = config$evolution$mu,
        gen.fun = gen.fun, initial.solutions = initial_solutions), gen.pars))
    fitness <- ecr::evaluateFitness(control, population)

    for (i in seq_along(population)) {
        attr(population[[i]], "fitness") <- fitness[, i]
    }

    ecr::updateLogger(log, population, fitness = fitness, n.evals = mu)

    previous_gen <- list(population = population, fitness = fitness)

    for (iter in seq_len(config$evolution$max_iterations)) {
        next_gen <- create_next_generation(iter, control, previous_gen, lower,
            upper, config$evolution$lambda,
            p.mut = config$evolution$probability_mutation,
            config$evolution$survival_strategy, n.elite = 0L)

        ecr::updateLogger(log, next_gen$population, next_gen$fitness,
            n.evals = config$evolution$lambda)

        previous_gen <- next_gen

        message("Finished iteration ", iter, " of ",
            config$evolution$max_iterations)
    }
    return(make_ecr_result(control, log, next_gen$population, next_gen$fitness))
}

extract_best_candidate <- function(count_data, res, config) {
    # add marker genes, umap coordinates and cluster identities of the best
    # candidate to results object
    # extract and round parameters of best candidate
    best.params <- as.list(res$best.x[[1]][
        seq_along(config$evolution$optimization_params)])
    names(best.params) <- config$evolution$optimization_params
    digits <- c(scale_factor = 2L, nfeatures = 0L, dimensionality = 0L,
        resolution = 2L, umap_neighbors = 0L, umap_min_dist = 2L)
    best.params[names(digits)] <- Map(\(x, d) if (d == 0L)
        as.integer(round(x)) else round(as.numeric(x), d),
        best.params[names(digits)], digits)

    # compute umap and find markers for best parameters
    best.result <- sc_clustering_pipeline(count_data = count_data, config =
        config, params = best.params, return_markers = TRUE)
    best.markers <- best.result$markers
    best.umap <- Seurat::Embeddings(best.result$data_obj, "umap")
    best.clusters <- best.result$data_obj$seurat_clusters
    best.seurat <- best.result$data_obj

    return(list(best.params = best.params, best.markers = best.markers,
        best.umap = best.umap, best.clusters = best.clusters,
        best.seurat = best.seurat))
}

write_result <- function(count_data, res, results_dir, fitness_fun, config) {
    # export parameters, umap coordinates and cluster identities of result
    seurat_params_file <- file.path(results_dir,
        config$results$file_seurat_params)
    jsonlite::write_json(res$best.params, seurat_params_file, pretty = TRUE,
        auto_unbox = TRUE)

    umap_coordinates_file <- file.path(results_dir,
        config$results$file_umap_coordinates)
    utils::write.table(data.frame(cell_id = rownames(res$best.umap),
        res$best.umap, row.names = NULL, check.names = FALSE),
        umap_coordinates_file, sep = "\t", quote = FALSE, row.names = FALSE)

    cluster_identities_file <- file.path(results_dir,
        config$results$file_cluster_identities)
    utils::write.table(data.frame(cell_id = names(res$best.clusters),
        cluster = as.character(res$best.clusters), row.names = NULL,
        check.names = FALSE), cluster_identities_file, sep = "\t",
        quote = FALSE, row.names = FALSE)

    # save scatter_fitness_plot and interactive and static umap plot of best
    # candidate + umap with default seurat params for reference
    scatter_fitness_file <- file.path(results_dir,
        config$results$file_scatter_fitness)
    scatter_plot_from_res(fitness_fun = fitness_fun, config = config,
        output_file = scatter_fitness_file, res = res)

    umap_plot_file <- file.path(results_dir, config$results$file_umap_plot)
    plot_umap(count_data = count_data, config = config,
        ind = unlist(config$sc_clustering$default, use.names = FALSE),
        filename = umap_plot_file)

    umap_plot_html <- file.path(results_dir,
        config$results$file_umap_plot_interactive)
    umap_plot_static <- file.path(results_dir,
        config$results$file_umap_plot_static)

    # check for optional package htmlwidgets
    if (requireNamespace("htmlwidgets", quietly = TRUE)) {
        plot_interactive_umap_from_res(output_file_html = umap_plot_html,
            output_file_static = umap_plot_static, res = res)
    } else {
        message("Optional package 'htmlwidgets' is not installed. No
        interactive umap plot is generated.")
    }
}

create_logging_setup <- function(log.stats, fitness.fun.name, minimize) {
    log_stats_list <- list(fitness = list())
    for (stat in log.stats) {
        if (stat == "mean") {
            log_stats_list$fitness[[paste(fitness.fun.name, stat)]] <-
                list(fun = function(fitness) mean(as.numeric(fitness)))
        } else if (xor(stat == "worst", minimize)) {
            log_stats_list$fitness[[paste(fitness.fun.name, stat)]] <-
                list(fun = function(fitness) min(as.numeric(fitness)))
        } else {
            log_stats_list$fitness[[paste(fitness.fun.name, stat)]] <-
                list(fun = function(fitness) max(as.numeric(fitness)))
        }
    }
    return(log_stats_list)
}

create_ecr_control <- function(fitness.fun, minimize, n.objectives,
    representation, mutator, parent.selector, survival.selector) {
    control <- ecr::initECRControl(fitness.fun, minimize = minimize,
        n.objectives = n.objectives)
    control$type <- representation

    control <- ecr::registerECROperator(control, "mutate", mutator)
    control <- ecr::registerECROperator(control, "selectForMating",
        parent.selector)
    control <- ecr::registerECROperator(control, "selectForSurvival",
        survival.selector)

    return(control)
}

create_next_generation <- function(iter, control, previous_gen, lower, upper,
    lambda, p.mut, survival.strategy, n.elite) {
    parent_sel <- ecr::selectForMating(control, previous_gen$fitness,
        n.select = lambda)
    offspring <- ecr::mutate(control, previous_gen$population[parent_sel],
        p.mut = p.mut, n.iter = iter, lower = lower, upper = upper)

    # this runs in parallel batches per parallelization unit
    fitness.offspring <- ecr::evaluateFitness(control, offspring)

    for (i in seq_along(offspring)) {
        attr(offspring[[i]], "fitness") <- fitness.offspring[, i]
    }

    survival_sel <- if (survival.strategy == "plus") {
        ecr::replaceMuPlusLambda(control, previous_gen$population,
            offspring, previous_gen$fitness, fitness.offspring)
    } else {
        ecr::replaceMuCommaLambda(control, previous_gen$population, offspring,
            previous_gen$fitness, fitness.offspring, n.elite = n.elite)
    }

    # explicitly remove references to old generations
    rm(previous_gen, offspring, fitness.offspring)

    next_gen <- list(population = survival_sel$population,
        fitness = survival_sel$fitness)

    rm(survival_sel) # remove duplicate pointers

    return(next_gen)
}

make_ecr_result <- function(control, log, population, fitness) {
    # Single-objective result object
    return(BBmisc::makeS3Obj(
        task = control$task,
        best.x = log$env$best.x,
        best.y = log$env$best.y,
        log = log,
        last.population = population,
        last.fitness = as.numeric(fitness),
        classes = c("ecr_single_objective_result", "ecr_result")
    ))
}
