# An exponential pulse and the gamma-distributed pulse of Iasi et al.
# (2024), Supplement, section 5.2. Date and duration use calendar years.

#' Expected ancestry covariance under a pulse
#' @param distance Genetic distance in Morgans.
#' @param elapsed Mean generations between gene flow and sampling.
#' @param duration Four standard deviations of the pulse, in generations.
#'   A duration of zero gives instantaneous gene flow.
#' @return Expected covariance divided by its value at distance zero.
#' @examples
#' ancestryDecay(c(0, 0.01, 0.02), elapsed = 150)
#' @export
ancestryDecay <- function(distance, elapsed, duration = 0) {
    checkInputs(distance = list(numericVector, minimum = 0), elapsed = positiveScalar,
        duration = list(positiveScalar, zero = TRUE))
    if (duration <= sqrt(.Machine$double.eps) * elapsed) return(exp(-elapsed * distance))
    shape <- (4 * elapsed / duration)^2
    exp(-shape * log1p(elapsed * distance / shape))
}

#' Fit a shared date and duration of admixture
#'
#' Fit one covariance curve per sample with its own amplitude and baseline.
#' The sample ages place the recombination clock on a common calendar.
#' Fit by unweighted least squares on the supplied distance bins.
#' @inheritParams ancestryDecay
#' @param covariance Matrix with distance bins in rows and samples in columns.
#' @param ages Sample ages in years before present, in column order.
#' @param yearsPerGeneration Calendar years per generation.
#' @param dateLimits Increasing bounds in years before present, older than
#'   the oldest sample.
#' @param maximumDuration Duration bound in years. Zero fits a single pulse.
#' @param coverageFraction Ancestry fraction for the overlapping-tract
#'   covariance. The default zero uses the dilute-ancestry approximation.
#' @return Date and duration in years, predicted columns, amplitudes,
#'   baselines, and residual sum of squares.
#' @examples
#' d <- seq(0, 0.04, length.out = 20)
#' fitAncestryDecay(d, cbind(0.1 * ancestryDecay(d, 80)), 0, 25, c(500, 5000))
#' @export
fitAncestryDecay <- function(distance, covariance, ages, yearsPerGeneration,
                            dateLimits, maximumDuration = 0, coverageFraction = 0) {
    checkInputs(distance = list(numericVector, minimum = 0, distinct = TRUE),
        covariance = list(numericMatrix, rows = 3L),
        ages = list(numericVector, minimum = 0, length = ncol(covariance)),
        yearsPerGeneration = positiveScalar,
        dateLimits = list(numericVector, length = 2L, minimum = 0,
            nondecreasing = TRUE, distinct = TRUE),
        maximumDuration = list(positiveScalar, zero = TRUE),
        coverageFraction = list(numericVector, length = 1L, minimum = 0, maximum = 1))
    if (coverageFraction >= 1) stop("coverageFraction must be less than one", call. = FALSE)
    if (length(distance) != nrow(covariance) || dateLimits[1L] <= max(ages))
        stop("distance bins must match the covariance and dates must predate sampling",
             call. = FALSE)
    if (maximumDuration >= 4 * (dateLimits[1L] - max(ages)))
        stop("duration bound must be less than four times the shortest elapsed time",
             call. = FALSE)
    evaluate <- function(date, duration) {
        lapply(seq_along(ages), function(j) {
            curve <- ancestryDecay(distance, (date - ages[j]) / yearsPerGeneration,
                                   duration / yearsPerGeneration)
            if (coverageFraction > 0) curve <-
                expm1(-log1p(-coverageFraction) * curve) / (coverageFraction / (1 - coverageFraction))
            response <- covariance[, j]
            coefficients <- stats::lm.fit(cbind(1, curve), response)$coefficients
            if (anyNA(coefficients) || coefficients[2L] < 0)
                coefficients <- c(mean(response), 0)
            predicted <- coefficients[1L] + coefficients[2L] * curve
            list(baseline = coefficients[1L], amplitude = coefficients[2L],
                 predicted = predicted, rss = sum((response - predicted)^2))
        })
    }
    loss <- function(date, duration) sum(vapply(evaluate(date, duration), `[[`,
                                               numeric(1L), "rss"))
    pulse <- stats::optimize(function(date) loss(date, 0), dateLimits)
    date <- pulse$minimum
    duration <- 0
    if (maximumDuration > 0) {
        fit <- stats::optim(c(date, maximumDuration / 2) / 1000,
            function(p) 1e6 * loss(1000 * p[1L], 1000 * p[2L]),
            method = "L-BFGS-B", lower = c(dateLimits[1L], 0) / 1000,
            upper = c(dateLimits[2L], maximumDuration) / 1000)
        if (fit$convergence != 0L)
            stop("extended-pulse fit did not converge", call. = FALSE)
        if (fit$value < 1e6 * pulse$objective) {
            date <- 1000 * fit$par[1L]
            duration <- 1000 * fit$par[2L]
        }
    }
    fitted <- evaluate(date, duration)
    list(date = date, duration = duration,
         predicted = vapply(fitted, `[[`, numeric(length(distance)), "predicted"),
         amplitude = vapply(fitted, `[[`, numeric(1L), "amplitude"),
         baseline = vapply(fitted, `[[`, numeric(1L), "baseline"),
         rss = sum(vapply(fitted, `[[`, numeric(1L), "rss")))
}

#' Simulate ancestry tracts and informative markers after gene flow
#'
#' Tract starts are Poisson in genetic distance. Each tract starts with an
#' age drawn from the size-biased pulse and has an exponential length with
#' rate equal to that age. A site has introduced ancestry if it lies in any
#' tract. The initial tracts represent starts before the observed interval.
#' @param position Increasing genetic positions in Morgans, beginning at zero.
#' @param diploids Number of diploid individuals.
#' @param sourceFraction Genome fraction covered by introduced ancestry.
#' @param markerProbability Two probabilities of allele 1, conditional on
#'   background and introduced ancestry, respectively.
#' @inheritParams ancestryDecay
#' @return A list of diploid marker fractions (0, 1/2, 1) and the generating
#'   haploid ancestry indicators, with individuals or copies in rows.
#' @export
simulatePulseMarkers <- function(position, diploids, sourceFraction, elapsed, duration,
                                 markerProbability = c(0.015, 0.85)) {
    checkInputs(position = list(numericVector, minimum = 0, nondecreasing = TRUE,
                                distinct = TRUE),
        diploids = scalarInteger, sourceFraction = list(probability, open = TRUE),
        elapsed = positiveScalar, duration = list(positiveScalar, zero = TRUE),
        markerProbability = list(probability, length = 2L))
    if (position[1L] != 0 || length(position) < 2L)
        stop("position must begin at zero and include a positive distance", call. = FALSE)
    lengthMorgan <- tail(position, 1L)
    intensity <- -log1p(-sourceFraction)
    shape <- if (duration == 0) Inf else (4 * elapsed / duration)^2
    sampleAge <- function(n, sizeBiased) {
        if (!is.finite(shape) || shape > 1e12) return(rep(elapsed, n))
        stats::rgamma(n, shape + sizeBiased, scale = elapsed / shape)
    }
    ancestry <- matrix(FALSE, 2L * diploids, length(position))
    for (i in seq_len(nrow(ancestry))) {
        crossing <- stats::rpois(1L, intensity)
        starts <- stats::rpois(1L, intensity * elapsed * lengthMorgan)
        left <- c(rep(0, crossing), stats::runif(starts, 0, lengthMorgan))
        age <- c(sampleAge(crossing, FALSE), sampleAge(starts, TRUE))
        right <- left + stats::rexp(length(age), rate = age)
        ancestry[i, ] <- findInterval(position, sort(left)) > findInterval(position, sort(right))
    }
    allele <- matrix(stats::rbinom(length(ancestry), 1L, markerProbability[1L + ancestry]),
                     nrow(ancestry))
    first <- seq.int(1L, nrow(ancestry), by = 2L)
    list(marker = (allele[first, , drop = FALSE] + allele[first + 1L, , drop = FALSE]) / 2,
         ancestry = ancestry)
}

#' Average marker autocovariance across diploid chromosomes
#' @param marker Matrix of diploid marker fractions, one row per individual
#'   and one column per equally spaced informative marker.
#' @param lags Distances in number of markers. Each lag must be positive and
#'   less than the number of markers.
#' @return Covariance at each lag, centered within each chromosome and
#'   divided by the number of marker pairs.
#' @export
markerAncestryCovariance <- function(marker, lags) {
    checkInputs(marker = list(numericMatrix, columns = 2L, minimum = 0, maximum = 1),
        lags = list(numericVector, minimum = 1, maximum = ncol(marker) - 1, integer = TRUE))
    n <- ncol(marker)
    covariance <- vapply(seq_len(nrow(marker)), function(i)
        as.numeric(stats::acf(marker[i, ], lag.max = max(lags), type = "covariance",
                              plot = FALSE)$acf)[lags + 1L], numeric(length(lags)))
    rowMeans(matrix(covariance, nrow = length(lags))) * n / (n - lags)
}
