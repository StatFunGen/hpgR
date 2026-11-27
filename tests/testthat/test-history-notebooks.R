test_that("coancestry accumulation matches the independent source fixtures", {
    reference <- readRDS(testthat::test_path("fixtures", "coancestry-reference.rds"))
    for (case in reference) {
        actual <- do.call(coancestryCurves, case[names(case) != "expected"])
        expect_identical(serialize(actual, NULL), serialize(case$expected, NULL))
    }
})

test_that("the coalescent HMM reproduces the four-window example", {
    fit <- fitPairwiseCoalescent(list(c(1L, 1L, 0L, 0L)),
        10000, 5000, 4000, 1.25e-8, 1e-8)
    expect_equal(round(fit$recentSize), 3804)
    expect_equal(round(exp(fit$logLikelihood), 5), .03588)
    expect_identical(pairwiseWindows(matrix(0L, 2L, 0L), numeric(), 8000, 4000),
        list(c(0L, 0L)))
})

test_that("known dates and profile proportions are recovered", {
    d <- seq(.0001, .015, length.out = 40L)
    ages <- c(0, 19000, 32000, 41000)
    curves <- sapply(ages, function(age) 0.001 + .03 *
        ancestryDecay(d, (47100 - age) / 28, 6800 / 28))
    fit <- fitAncestryDecay(d, curves, ages, 28, c(44500, 53000), 12000)
    expect_equal(fit$date / 47100, 1, tolerance = 1e-4)
    expect_equal(fit$duration / 6800, 1, tolerance = 1e-3)
    expect_equal(fitSharingMixture(c(.75,.25), c(.9,.1), c(.7,.3))$proportion, .25)
})

test_that("the rank test accounts for uncertainty in both rows", {
    offset <- rbind(diag(6L), -diag(6L)) * .30 * sqrt(12 * 11 / 2)
    x <- sweep(offset[,1:3], 2L, c(4,2,-2), "+")
    y <- sweep(offset[,4:6], 2L, c(1,.5,-.3), "+")
    fit <- fitF4Mixture(x, y)
    expect_equal(round(fit$proportion, 3), .234)
    expect_equal(round(fit$p, 2), .84)
    y[,3L] <- y[,3L] + 1.1
    expect_equal(round(fitF4Mixture(x, y)$statistic, 2), 15.32)
})

test_that("fine time states preserve the coalescent marginals and the HMM likelihood", {
    args <- list(recentSize = 3500, olderSize = 10000, boundary = 5000,
                 windowLength = 1000, mutationRate = 1.25e-8, recombinationRate = 1e-8)
    coarse <- do.call(pairwiseCoalescentModel, args)
    integrated <- do.call(pairwiseCoalescentModel, c(args, list(timeCuts = 5000)))
    expect_lt(max(abs(coarse$transition - integrated$transition)), 2e-5)
    fine <- do.call(pairwiseCoalescentModel,
        c(args, list(timeCuts = c(500, 1500, 5000, 10000, 35000), smcPrime = TRUE)))
    expect_equal(rowSums(fine$transition), rep(1, 6))
    expect_true(all(fine$transition >= 0))
    expect_lt(max(abs(drop(fine$initial %*% fine$transition) - fine$initial)), 2e-5)
    y <- rbind(c(1L, 2L, 2L, 1L), c(2L, 1L, 1L, 2L))
    separate <- sum(apply(y, 1L, function(window)
        hmmPosterior(t(fine$emission[, window]), fine$transition, fine$initial)$log_likelihood))
    expect_equal(pairwiseForward(y, fine), separate)
})

test_that("marker covariance and pulse coverage follow their probability models", {
    x <- rbind(c(0, 1, .5, 0, 1), c(1, .5, 0, 1, .5))
    centered <- x - rowMeans(x)
    expected <- mean(centered[, 1:3] * centered[, 3:5])
    expect_equal(markerAncestryCovariance(x, 2), expected)
    set.seed(12200)
    position <- seq(0, 1.25, by = .00025)
    sample <- simulatePulseMarkers(position, 120, .05, 260, 100, c(0, 1))
    expect_lt(abs(mean(sample$ancestry) - .05), .003)
    d <- .0025
    joint <- expm1(-log1p(-.05) * ancestryDecay(d, 260, 100))
    expect_lt(abs(markerAncestryCovariance(sample$marker, 10) - (1 - .05)^2 * joint / 2),
        .001)
    expect_true(all(sample$marker %in% c(0, .5, 1)))
})

test_that("copying paths and split genealogies respect the source and time bounds", {
    expect_identical(sampleMosaic(c(0, 0.1, 0.3), c(0, 1), 5), rep(2L, 3))
    set.seed(12300)
    tree <- simulateSplitTrees(1, 4, diag(2), c(2000, 2000), 2000, 5000)
    expect_equal(tree$cuts[c(1, length(tree$cuts))], c(0, 1))
    expect_true(all(tree$nodes$time[-(1:2)] >= 2000))
    expect_true(all(tree$population[, 1] == 1 & tree$population[, 2] == 2))
    expect_equal(localTreeSharing(tree, 0L, 1L), 1)
})

test_that("ancestry panels preserve population definitions and reference totals", {
    x <- simulateAdmixturePanel(seq(0, .1, length.out = 20), 8L, 1, 1L, 4L, 20)
    expect_equal(x$realized, 1)
    expect_equal(dim(x$contrast), c(8, 3, 3))

    founder <- rbind(rep(0L, 8), rep(1L, 8))
    dna <- simulateFounderCopies(seq(0, .1, length.out = 8), founder,
        list(1L, 2L), c(1, 0), 14, 13)
    expect_identical(dna$haplotypes, founder)
    segments <- data.frame(hap1 = c(1L, 1L, 2L), hap2 = c(3L, 4L, 3L), lengthCm = c(3, 2, 4))
    profile <- ibdReferenceProfiles(segments, list(1L, 2L), 4L)
    expect_equal(profile[3:4, ], matrix(c(3, 2, 4, 0), 2L))
})

test_that("EM counts the joint state paths and converges to the direct fit", {
    y <- c(1L, 1L, 0L, 0L)
    fit <- fitPairwiseCoalescentEM(y, 10000, 10000, 5000, 4000, 1.25e-8, 1e-8)
    model <- pairwiseCoalescentModel(10000, 10000, 5000, 4000, 1.25e-8, 1e-8)
    paths <- as.matrix(expand.grid(1:2, 1:2, 1:2, 1:2))
    weights <- apply(paths, 1L, function(path) {
        model$initial[path[1L]] * prod(model$transition[cbind(path[-4L], path[-1L])]) *
            prod(model$emission[cbind(path, y + 1L)])
    })
    weights <- weights / sum(weights)
    expected <- matrix(0, 2L, 2L)
    for (i in seq_len(nrow(paths))) {
        path <- paths[i, ]
        for (j in 1:3) expected[path[j], path[j + 1L]] <-
            expected[path[j], path[j + 1L]] + weights[i]
    }
    expect_equal(unname(fit$first$transitions), expected)
    expect_equal(round(fit$trace$size[2L]), 6777)
    expect_equal(round(tail(fit$trace$size, 1L)), 3804)
    expect_true(all(diff(fit$trace$logLikelihood) >= -1e-10) && fit$converged)
})

test_that("multiple epochs set the expected coalescent masses", {
    model <- pairwiseTimeBins(c(2000, 6000), c(2000, 6000),
        c(1/20000, 1/4000, 1/30000), mutation = .000025, recombination = 0,
        smcPrime = TRUE)
    boundaries <- exp(-c(0, .1, 1.1, Inf))
    expect_equal(model$initial, -diff(boundaries))
    expect_equal(model$transition, diag(3))
    expect_equal(rowSums(model$emission), rep(1, 3))
})

test_that("conditional coalescence distinguishes isolation from free mixing", {
    isolated <- pairCoalescenceRates(rep(0, 10), 10000)
    mixed <- pairCoalescenceRates(rep(.5, 10), 10000)
    expect_equal(isolated[, "within"], rep(1e-4, 10))
    expect_equal(isolated[, "across"], rep(0, 10))
    expect_equal(unname(mixed), matrix(5e-5, 10, 2))
})

test_that("the node-time sampler targets the exact gamma distribution", {
    set.seed(12307)
    fit <- samplePairAncestorTime(11L, 10000, 20000L, 1.25e-8, 14000L)
    expect_equal(fit$shape, 12)
    expect_equal(fit$rate, .00055)
    expect_lt(abs(mean(fit$time[-(1:2000)]) / (fit$shape / fit$rate) - 1), .06)
})
