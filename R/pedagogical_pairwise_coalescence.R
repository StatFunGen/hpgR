# Time discretization for the SMC transition of Li and Durbin (2011),
# Supplement, equations 6 and 8. Forward-backward uses hmmPosterior.

#' Two-epoch pairwise coalescent HMM
#'
#' Approximate the ancestry of two copies along a chromosome with
#' discrete time bins. Each window records the presence of a heterozygous site.
#' @param recentSize,olderSize Diploid effective sizes on either side of
#'   the epoch boundary.
#' @param boundary Time separating the epochs, in generations before sampling.
#' @param windowLength Callable bases per window. Adjacent window centers
#'   are this many bases apart.
#' @param mutationRate,recombinationRate Rates per base per generation.
#' @param timeCuts Optional increasing positive time-bin boundaries, in
#'   generations. Defaults to the demographic boundary.
#' @param smcPrime Allow the recombined lineage to rejoin its original
#'   branch, as in the SMC' (Wilton, Carmi and Hobolth, 2015).
#' @return Initial probabilities, the row-stochastic transition matrix
#'   and window emission probabilities, in ascending time order.
#' @examples
#' pairwiseCoalescentModel(10000, 10000, 5000, 4000, 1.25e-8, 1e-8)
#' @export
pairwiseCoalescentModel <- function(recentSize, olderSize, boundary, windowLength,
                                   mutationRate, recombinationRate, timeCuts = NULL,
                                   smcPrime = FALSE) {
    checkInputs(recentSize = positiveScalar, olderSize = positiveScalar,
        boundary = positiveScalar, windowLength = scalarInteger,
        mutationRate = positiveScalar,
        recombinationRate = list(positiveScalar, zero = TRUE), smcPrime = logicalScalar)
    recentRate <- 1 / (2 * recentSize)
    olderRate <- 1 / (2 * olderSize)
    if (smcPrime && is.null(timeCuts)) timeCuts <- boundary
    if (!is.null(timeCuts)) {
        checkInputs(timeCuts = list(numericVector, minimum = 0,
            nondecreasing = TRUE, distinct = TRUE))
        positiveScalar(timeCuts[1L], "first time cut")
        return(pairwiseTimeBins(timeCuts, boundary, c(recentRate, olderRate),
            2 * mutationRate * windowLength, 2 * recombinationRate * windowLength, smcPrime))
    }
    recentMass <- -expm1(-recentRate * boundary)
    initial <- c(recentMass, exp(-recentRate * boundary))
    mutation <- 2 * mutationRate * windowLength
    recombination <- 2 * recombinationRate * windowLength
    noDifference <- c(recentRate / (recentRate + mutation) *
        (-expm1(-(recentRate + mutation) * boundary)) / recentMass,
        exp(-mutation * boundary) * olderRate / (olderRate + mutation))

    nextOlder <- function(time) {
        cutBeforeBoundary <- pmin(time, boundary)
        survival <- exp(-recentRate * (boundary - cutBeforeBoundary))
        afterCut <- (survival * (-expm1(-recentRate * cutBeforeBoundary)) /
            recentRate + pmax(time - boundary, 0)) / time
        -expm1(-recombination * time) * afterCut +
            exp(-recombination * time) * (time >= boundary)
    }
    if (recombination == 0) {
        transition <- diag(2)
    } else {
        old <- c(stats::integrate(function(u)
            nextOlder(-log1p(-u * recentMass) / recentRate), 0, 1,
            rel.tol = 1e-9)$value,
            stats::integrate(function(u)
                nextOlder(boundary - log1p(-u) / olderRate), 0, 1,
                rel.tol = 1e-9)$value)
        old <- pmin(1, pmax(0, old))
        transition <- cbind(1 - old, old)
    }
    list(initial = initial, transition = transition,
         emission = cbind(invariant = noDifference, heterozygous = 1 - noDifference))
}

pairwiseTimeBins <- function(cuts, epochBreaks, rates, mutation, recombination, smcPrime) {
    starts <- c(0, epochBreaks)
    cumulative <- c(0, cumsum(diff(starts) * head(rates, -1L)))
    hazard <- function(time) {
        i <- findInterval(time, starts)
        cumulative[i] + rates[i] * (time - starts[i])
    }
    quantile <- function(h) {
        i <- findInterval(h, cumulative)
        starts[i] + (h - cumulative[i]) / rates[i]
    }
    limits <- c(0, cuts, Inf)
    h <- hazard(limits)
    mass <- exp(-head(h, -1L)) * -expm1(-diff(h))
    if (any(mass <= 0))
        stop("each time bin must have positive probability", call. = FALSE)

    # Integrate within each bin in conditional probability coordinates.
    prob <- (seq_len(128L) - 0.5) / 128L
    time <- quantile(rep(head(h, -1L), each = length(prob)) -
        log1p(-as.vector(outer(prob, -expm1(-diff(h))))))
    average <- function(x) colMeans(matrix(x, nrow = length(prob)))
    noDifference <- average(exp(-mutation * time))
    branches <- if (smcPrime) 2 else 1
    reattachmentRates <- branches * rates
    atStart <- numeric(length(rates))
    for (i in seq_along(epochBreaks)) {
        wait <- reattachmentRates[i] * (starts[i + 1L] - starts[i])
        atStart[i + 1L] <- atStart[i] * exp(-wait) - expm1(-wait) / reattachmentRates[i]
    }
    older <- vapply(cuts, function(cut) {
        end <- pmin(cut, time)
        i <- findInterval(end, starts)
        wait <- reattachmentRates[i] * (end - starts[i])
        # Integral of survival from a uniform cut to the earlier of the
        # time threshold and the original merger.
        integral <- atStart[i] * exp(-wait) - expm1(-wait) / reattachmentRates[i]
        afterBreak <- if (smcPrime) {
            ifelse(time >= cut, (time - (cut - integral) / 2) / time,
                integral / time * exp(hazard(end) - hazard(cut)))
        } else {
            (integral * exp(hazard(end) - hazard(cut)) + pmax(time - cut, 0)) / time
        }
        if (smcPrime) return(average(recombination * time * (afterBreak - (time >= cut))))
        average(exp(-recombination * time) * (time >= cut) +
            -expm1(-recombination * time) * afterBreak)
    }, numeric(length(mass)))
    transition <- if (smcPrime) {
        pairwiseMarkovTransition(cbind(0, older) - cbind(older, 0))
    } else cbind(1, older) - cbind(older, 0)
    list(initial = mass, transition = transition,
         emission = cbind(invariant = noDifference, heterozygous = 1 - noDifference))
}

# Uniformization followed by squaring, for a unit-distance transition.
pairwiseMarkovTransition <- function(rate) {
    jumpRate <- max(-diag(rate))
    identity <- diag(nrow(rate))
    if (jumpRate == 0) return(identity)
    steps <- max(0, ceiling(log2(jumpRate)))
    intensity <- jumpRate * 2^(-steps)
    jump <- identity + rate / jumpRate
    power <- identity
    transition <- exp(-intensity) * identity
    for (n in seq_len(stats::qpois(1 - 1e-14, intensity))) {
        power <- power %*% jump
        transition <- transition + stats::dpois(n, intensity) * power
    }
    transition <- transition / rowSums(transition)
    for (i in seq_len(steps)) transition <- transition %*% transition
    transition
}

# Apply the scaled forward recursion to all sequences of the same length.
pairwiseForward <- function(y, model) {
    state <- matrix(rep(model$initial, each = nrow(y)), nrow(y))
    logLikelihood <- 0
    for (j in seq_len(ncol(y))) {
        if (j > 1L) state <- state %*% model$transition
        state <- state * t(model$emission[, y[, j], drop = FALSE])
        scale <- rowSums(state)
        state <- state / scale
        logLikelihood <- logLikelihood + sum(log(scale))
    }
    logLikelihood
}

#' Fit a recent size to pairs of chromosome copies
#'
#' Sum pairwise HMM log likelihoods. When the same copy appears in multiple
#' pairs, the sum is a composite likelihood.
#' @param windows List of binary window sequences, one for each chromosome
#'   and pair of copies. One denotes a window with a heterozygous site.
#' @param olderSize Fixed diploid size before the epoch boundary.
#' @param limits Increasing bounds on the recent effective size.
#' @param profileSizes Optional sizes at which to return a likelihood profile.
#' @inheritParams pairwiseCoalescentModel
#' @return Estimated recent size, log likelihood, fitted model and profile.
#' @examples
#' fitPairwiseCoalescent(list(c(1, 1, 0, 0)), 10000, 5000, 4000, 1.25e-8, 1e-8)
#' @export
fitPairwiseCoalescent <- function(windows, olderSize, boundary, windowLength,
                                 mutationRate, recombinationRate,
                                 limits = c(100, 1e5), profileSizes = NULL,
                                 timeCuts = NULL, smcPrime = FALSE) {
    checkInputs(limits = list(numericVector, length = 2L, minimum = 1,
        nondecreasing = TRUE, distinct = TRUE))
    batches <- pairwiseWindowBatches(windows)
    makeModel <- function(size) pairwiseCoalescentModel(size, olderSize,
        boundary, windowLength, mutationRate, recombinationRate, timeCuts, smcPrime)
    logLikelihood <- function(size) {
        model <- makeModel(size)
        sum(vapply(batches, pairwiseForward, numeric(1L), model = model))
    }
    fit <- stats::optimize(function(logSize) logLikelihood(exp(logSize)),
                           log(limits), maximum = TRUE)
    size <- exp(fit$maximum)
    profile <- if (is.null(profileSizes)) NULL else data.frame(size = profileSizes,
        logLikelihood = vapply(profileSizes, logLikelihood, numeric(1L)))
    list(recentSize = size, logLikelihood = fit$objective,
         model = makeModel(size), profile = profile)
}

pairwiseWindowBatches <- function(windows) {
    if (!is.list(windows) || !length(windows))
        stop("windows must be a list of binary sequences", call. = FALSE)
    encoded <- lapply(windows, function(y) {
        binaryVector(y, "windows")
        as.integer(y) + 1L
    })
    lapply(split(encoded, lengths(encoded)), function(batch) do.call(rbind, batch))
}

#' Fit effective sizes for several coalescent epochs
#' @inheritParams fitPairwiseCoalescent
#' @param startSizes Initial diploid effective size in each epoch, recent first.
#' @param epochBreaks Generation boundaries between demographic epochs.
#' @return Estimated sizes, log likelihood, fitted model and optimizer status.
#' @export
fitPairwiseHistory <- function(windows, startSizes, epochBreaks, windowLength,
                               mutationRate, recombinationRate, timeCuts = epochBreaks,
                               limits = c(100, 1e5)) {
    checkInputs(startSizes = list(numericVector, minimum = limits[1L], maximum = limits[2L]),
        epochBreaks = list(numericVector, length = length(startSizes) - 1L,
            minimum = 0, nondecreasing = TRUE, distinct = TRUE, empty = TRUE),
        windowLength = scalarInteger, mutationRate = positiveScalar,
        recombinationRate = list(positiveScalar, zero = TRUE),
        timeCuts = list(numericVector, minimum = 0, nondecreasing = TRUE, distinct = TRUE),
        limits = list(numericVector, length = 2L, minimum = 1,
            nondecreasing = TRUE, distinct = TRUE))
    if (any(c(epochBreaks, timeCuts) <= 0))
        stop("epoch and time-bin boundaries must be positive", call. = FALSE)
    batches <- pairwiseWindowBatches(windows)
    makeModel <- function(sizes) pairwiseTimeBins(timeCuts, epochBreaks, 1 / (2 * sizes),
        2 * mutationRate * windowLength, 2 * recombinationRate * windowLength, TRUE)
    fit <- stats::optim(log(startSizes), function(logSizes) {
        model <- makeModel(exp(logSizes))
        -sum(vapply(batches, pairwiseForward, numeric(1L), model = model))
    }, method = "L-BFGS-B", lower = log(limits[1L]), upper = log(limits[2L]))
    sizes <- exp(fit$par)
    list(sizes = sizes, logLikelihood = -fit$value,
         model = makeModel(sizes), convergence = fit$convergence)
}

#' Fit the recent coalescent size by expectation maximization
#'
#' Compute the state and adjacent-state posteriors of one binary window
#' sequence. Update the recent size with a scalar maximization of the
#' expected complete-data log likelihood. The older size is supplied.
#' @param windows Binary vector for one chromosome.
#' @param startSize Initial recent diploid size.
#' @param maxIterations Maximum number of EM updates.
#' @param tolerance Stop when the relative change in size is smaller than this value.
#' @inheritParams fitPairwiseCoalescent
#' @return First E-step state probabilities and expected transition counts,
#'   all size and log-likelihood iterates, and convergence status.
#' @export
fitPairwiseCoalescentEM <- function(windows, startSize, olderSize, boundary,
                                    windowLength, mutationRate, recombinationRate,
                                    limits = c(100, 1e5), maxIterations = 200L,
                                    tolerance = 1e-7) {
    checkInputs(windows = binaryVector,
        startSize = list(numericVector, length = 1L, minimum = limits[1L], maximum = limits[2L]),
        maxIterations = scalarInteger, tolerance = positiveScalar,
        limits = list(numericVector, length = 2L, minimum = 1,
            nondecreasing = TRUE, distinct = TRUE))
    y <- as.integer(windows) + 1L
    makeModel <- function(size) pairwiseCoalescentModel(size, olderSize, boundary,
        windowLength, mutationRate, recombinationRate)
    size <- c(startSize, rep(NA_real_, maxIterations))
    logLikelihood <- size
    converged <- FALSE
    for (i in seq_len(maxIterations + 1L)) {
        model <- makeModel(size[i])
        emissions <- t(model$emission[, y, drop = FALSE])
        state <- hmmPosterior(emissions, model$transition, model$initial)
        logLikelihood[i] <- state$log_likelihood
        if (i == maxIterations + 1L) break
        adjacent <- matrix(0, 2L, 2L)
        for (j in seq_len(length(y) - 1L)) {
            probability <- model$transition *
                outer(state$alpha[j, ], emissions[j + 1L, ] * state$beta[j + 1L, ])
            adjacent <- adjacent + probability / sum(probability)
        }
        if (i == 1L) first <- list(state = state$posterior, transitions = adjacent)
        emissionCounts <- cbind(colSums(state$posterior[y == 1L, , drop = FALSE]),
                                colSums(state$posterior[y == 2L, , drop = FALSE]))
        weightedLog <- function(weights, probabilities) {
            positive <- weights > 0
            sum(weights[positive] * log(probabilities[positive]))
        }
        fit <- stats::optimize(function(logSize) {
            proposed <- makeModel(exp(logSize))
            weightedLog(state$posterior[1L, ], proposed$initial) +
                weightedLog(adjacent, proposed$transition) +
                weightedLog(emissionCounts, proposed$emission)
        }, log(limits), maximum = TRUE, tol = 1e-9)
        size[i + 1L] <- exp(fit$maximum)
        if (abs(log(size[i + 1L] / size[i])) < tolerance) {
            i <- i + 1L
            model <- makeModel(size[i])
            logLikelihood[i] <- hmmPosterior(t(model$emission[, y, drop = FALSE]),
                model$transition, model$initial)$log_likelihood
            converged <- TRUE
            break
        }
    }
    list(first = first, trace = data.frame(iteration = seq_len(i) - 1L,
         size = size[seq_len(i)], logLikelihood = logLikelihood[seq_len(i)]),
         converged = converged)
}

#' Encode pairs of chromosome copies as binary windows
#' @param haplotypes Binary phased matrix with copies in rows and sites in columns.
#' @param positions Ordered zero-based variant positions.
#' @param sequenceLength Total callable length in bases, including invariant sites.
#' @param pairs Two-row matrix of one-based row indices. Defaults to all pairs.
#' @inheritParams pairwiseCoalescentModel
#' @return A list of window sequences for the requested pairs, each in genome order.
#' @export
pairwiseWindows <- function(haplotypes, positions, sequenceLength, windowLength,
                            pairs = NULL) {
    checkInputs(haplotypes = list(numericMatrix, rows = 2L, columns = 0L),
        positions = list(numericVector, length = ncol(haplotypes), minimum = 0,
                         nondecreasing = TRUE, distinct = TRUE, empty = TRUE),
        sequenceLength = scalarInteger, windowLength = scalarInteger)
    if (any(!haplotypes %in% 0:1) || any(positions >= sequenceLength) ||
        sequenceLength %% windowLength != 0)
        stop("pairs require at least two copies and a sequence of complete windows",
             call. = FALSE)
    if (is.null(pairs)) pairs <- utils::combn(nrow(haplotypes), 2L)
    if (!is.matrix(pairs) || nrow(pairs) != 2L || !ncol(pairs) ||
        !is.numeric(pairs) || is.complex(pairs) ||
        any(!pairs %in% seq_len(nrow(haplotypes))) || any(pairs[1L, ] == pairs[2L, ]))
        stop("each pair must index two distinct copies", call. = FALSE)
    window <- floor(positions / windowLength) + 1L
    lapply(seq_len(ncol(pairs)), function(j) {
        different <- haplotypes[pairs[1L, j], ] != haplotypes[pairs[2L, j], ]
        as.integer(tabulate(window[different], sequenceLength / windowLength) > 0)
    })
}

#' Sample an ancestor time given a pair's mutation count
#'
#' Use an exponential coalescent prior and a Poisson mutation count.
#' Compare Metropolis draws on the log time with the exact gamma posterior.
#' @param differences Number of mutations distinguishing the pair.
#' @param Ne Diploid effective size.
#' @param sequenceLength Callable sequence length in bases.
#' @param mutationRate Mutation probability per base per generation.
#' @param draws Number of MCMC states, including the initial state.
#' @param step Standard deviation of the proposal on log time.
#' @return Draws in generations, acceptance fraction and the gamma shape and rate.
#' @export
samplePairAncestorTime <- function(differences, Ne, sequenceLength, mutationRate,
                                    draws = 5000L, step = 0.5) {
    checkInputs(differences = list(scalarInteger, minimum = 0L), Ne = positiveScalar,
        sequenceLength = scalarInteger, mutationRate = positiveScalar,
        draws = list(scalarInteger, minimum = 2L), step = positiveScalar)
    shape <- differences + 1
    rate <- 1 / (2 * Ne) + 2 * mutationRate * sequenceLength
    logTime <- numeric(draws)
    logTime[1L] <- log(1 / rate)
    proposal <- stats::rnorm(draws - 1L, sd = step)
    accept <- log(stats::runif(draws - 1L))
    for (i in seq_along(proposal)) {
        current <- logTime[i]
        # The density on log time includes the Jacobian.
        ratio <- shape * proposal[i] - rate * exp(current) * expm1(proposal[i])
        logTime[i + 1L] <- current + if (accept[i] < ratio) proposal[i] else 0
    }
    list(time = exp(logTime), acceptance = mean(diff(logTime) != 0), shape = shape, rate = rate)
}
