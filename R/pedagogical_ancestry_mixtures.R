# Rank-one f4 fit for the two-source model in Harney et al. (2021).
# The observed f4 contrasts use the tskitR-derived frequencyF4.

#' Fit a two-source model to f4 contrasts
#'
#' Fit the target row as a multiple of the source row. Estimate the
#' covariance of the contrasts by deleting one equal-sized SNP block.
#' @param source,target Matrices of block means, with one block in each row
#'   and the same reference contrasts in columns. The source row uses
#'   f4(A,B;R0,Rj) and the target row f4(T,B;R0,Rj).
#' @return Estimated contribution of A, its jackknife standard error,
#'   joint rank statistic, approximate p value, and covariance of contrasts.
#'   The p value uses a chi-squared approximation for an interior fit.
#' @export
fitF4Mixture <- function(source, target) {
    checkInputs(source = list(numericMatrix, columns = 2L),
        target = list(numericMatrix, columns = 2L))
    if (!identical(dim(source), dim(target)) || nrow(source) <= 2L * ncol(source))
        stop("matching matrices and more blocks than contrasts are required",
             call. = FALSE)
    n <- nrow(source)
    k <- ncol(source)
    observations <- cbind(source, target)
    estimates <- colMeans(observations)
    leaveOut <- sweep(-observations, 2L, n * estimates, "+") / (n - 1)
    centered <- sweep(leaveOut, 2L, estimates, "-")
    covariance <- (n - 1) / n * crossprod(centered)
    if (qr(covariance)$rank < ncol(covariance))
        stop("the contrast covariance is singular", call. = FALSE)
    fit <- function(row) {
        loss <- function(q) {
            contrast <- cbind(-q * diag(k), diag(k))
            residual <- drop(contrast %*% row)
            variance <- contrast %*% covariance %*% t(contrast)
            drop(crossprod(residual, solve(variance, residual)))
        }
        opt <- stats::optimize(loss, c(0, 1), tol = 1e-9)
        sizes <- c(0, opt$minimum, 1)
        scores <- c(loss(0), opt$objective, loss(1))
        best <- which.min(scores)
        c(q = sizes[best], statistic = scores[best])
    }
    best <- fit(estimates)
    q <- unname(best["q"])
    leaveOutQ <- apply(leaveOut, 1L, function(row) fit(row)[["q"]])
    df <- k - 1L
    p <- if (q > 0 && q < 1) stats::pchisq(best[["statistic"]], df,
                                          lower.tail = FALSE) else NA_real_
    list(proportion = q,
         se = sqrt((n - 1) / n * sum((leaveOutQ - mean(leaveOutQ))^2)),
         statistic = unname(best["statistic"]), df = df, p = p,
         covariance = covariance)
}

#' Fit two source contributions from a sharing profile
#'
#' Find the convex combination of two source vectors that minimizes
#' squared error over the reference groups.
#' @param target,sourceA,sourceB Numeric sharing profiles, with reference
#'   groups in the same order.
#' @return Proportion of source A, fitted profile, and sum of squared errors.
#' @examples
#' fitSharingMixture(c(.75, .25), c(.9, .1), c(.7, .3))
#' @export
fitSharingMixture <- function(target, sourceA, sourceB) {
    checkInputs(target = list(numericVector, minimum = 0),
        sourceA = list(numericVector, minimum = 0, length = length(target)),
        sourceB = list(numericVector, minimum = 0, length = length(target)))
    difference <- sourceA - sourceB
    separation <- sum(difference^2)
    if (separation == 0) stop("the source profiles are identical", call. = FALSE)
    proportion <- min(1, max(0, sum((target - sourceB) * difference) / separation))
    fitted <- sourceB + proportion * difference
    list(proportion = proportion, fitted = fitted, rss = sum((target - fitted)^2))
}

#' Share local ancestry with the closest reference on dated trees
#'
#' At each interval, trace the focal sample back to its first common
#' ancestor with a reference. Split ties equally across references.
#' @param ancestry An hpgR ancestry record with sample, edge and node tables.
#' @param focal Zero-based sample ID to paint.
#' @param references Distinct zero-based reference sample IDs, excluding the focal.
#' @return Fraction of the covered sequence assigned to each reference.
#'   Intervals with no shared root are omitted. Entries follow reference order.
#' @export
localTreeSharing <- function(ancestry, focal, references) {
    ancestryCheckTables(ancestry)
    checkInputs(focal = list(scalarInteger, minimum = 0L),
        references = list(numericVector, minimum = 0, integer = TRUE, distinct = TRUE))
    if (!all(c(focal, references) %in% ancestry$sampleIds) || focal %in% references)
        stop("focal and references must be disjoint sample IDs", call. = FALSE)
    ages <- stats::setNames(ancestry$nodes$time, ancestry$nodes$id)
    cuts <- sort(unique(c(0, ancestry$sequenceLength, ancestry$edges$left,
                          ancestry$edges$right)))
    spans <- numeric(length(references))
    for (i in seq_len(length(cuts) - 1L)) {
        parent <- ancestryParent(ancestry, cuts[i])
        focalPath <- ancestryPath(focal, parent)
        time <- vapply(references, function(reference) {
            shared <- intersect(focalPath, ancestryPath(reference, parent))
            if (length(shared)) min(ages[as.character(shared)]) else Inf
        }, numeric(1L))
        nearest <- which(is.finite(time) & time == min(time))
        if (length(nearest))
            spans[nearest] <- spans[nearest] + (cuts[i + 1L] - cuts[i]) / length(nearest)
    }
    if (sum(spans) == 0) stop("no local ancestry is shared with these references",
                              call. = FALSE)
    spans / sum(spans)
}

#' Simulate a copying path along a genetic map
#' @param position Increasing positions in Morgans.
#' @param weights Nonnegative weights for the source states.
#' @param rate Expected number of redraws per Morgan.
#' @return Integer source states at the supplied positions.
#' @export
sampleMosaic <- function(position, weights, rate) {
    checkInputs(position = list(numericVector, minimum = 0, nondecreasing = TRUE,
                                distinct = TRUE),
        weights = list(numericVector, minimum = 0),
        rate = list(positiveScalar, zero = TRUE))
    if (sum(weights) == 0) stop("at least one source weight must be positive", call. = FALSE)
    redraw <- c(TRUE, stats::runif(length(position) - 1L) < -expm1(-rate * diff(position)))
    sample.int(length(weights), sum(redraw), replace = TRUE, prob = weights)[cumsum(redraw)]
}

#' Simulate local genealogies from split populations
#'
#' Generate exponential block lengths and run a structured Kingman
#' coalescent independently in each block. Each sample draws its population
#' from the corresponding row of `membership`. Populations share an
#' ancestral pool after `split` generations.
#' @param sequenceLength Length of the map in Morgans.
#' @param redrawRate Expected number of changes of tree per Morgan.
#' @param membership Matrix of sample-by-population weights.
#' @param sizes Diploid effective size for each population.
#' @param split Time of the common split in generations.
#' @param ancestralSize Diploid effective size before the split.
#' @return An ancestry record with node and edge tables and the generating
#'   population of each sample in each interval.
#' @export
simulateSplitTrees <- function(sequenceLength, redrawRate, membership, sizes, split,
                               ancestralSize) {
    checkInputs(sequenceLength = positiveScalar, redrawRate = positiveScalar,
        membership = list(numericMatrix, rows = 2L, minimum = 0),
        sizes = list(numericVector, length = ncol(membership), minimum = 1),
        split = positiveScalar, ancestralSize = positiveScalar)
    if (any(rowSums(membership) == 0))
        stop("each sample needs positive population weight", call. = FALSE)
    count <- stats::rpois(1L, redrawRate * sequenceLength)
    cuts <- c(0, sort(stats::runif(count, 0, sequenceLength)), sequenceLength)
    n <- nrow(membership)
    sampleIds <- seq_len(n) - 1L
    time <- rep(0, n + (count + 1L) * (n - 1L))
    nextNode <- n
    population <- matrix(NA_integer_, count + 1L, n)
    edges <- lapply(seq_len(count + 1L), function(b) {
        population[b, ] <<- apply(membership, 1L, function(weights)
            sample.int(length(weights), 1L, prob = weights))
        parents <- children <- integer()
        merge <- function(nodes, now, stopTime, size) {
            while (length(nodes) > 1L) {
                now <- now + stats::rexp(1L, rate = choose(length(nodes), 2L) / (2 * size))
                if (now >= stopTime) break
                pair <- sample.int(length(nodes), 2L)
                time[nextNode + 1L] <<- now
                parents <<- c(parents, nextNode, nextNode)
                children <<- c(children, nodes[pair])
                nodes <- c(nodes[-pair], nextNode)
                nextNode <<- nextNode + 1L
            }
            nodes
        }
        ancestors <- lapply(seq_along(sizes), function(g)
            merge(sampleIds[population[b, ] == g], 0, split, sizes[g]))
        merge(unlist(ancestors), split, Inf, ancestralSize)
        data.frame(left = cuts[b], right = cuts[b + 1L], child = children, parent = parents)
    })
    structure(list(sequenceLength = sequenceLength, sampleIds = sampleIds,
        timeUnits = "generations",
        nodes = data.frame(id = seq_along(time) - 1L, time = time,
                           flags = as.integer(seq_along(time) <= n)),
        edges = do.call(rbind, edges), cuts = cuts, population = population),
        class = "hpgR_ancestry")
}
