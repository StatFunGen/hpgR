#' Simulate linked SNP contrasts for a two-source ancestry model
#'
#' Three parental populations drift independently from a common ancestor.
#' The corresponding source proxies and references undergo private drift.
#' The target receives a mosaic from the first two populations. One of
#' its two alleles is sampled per individual and site.
#' @param position Increasing marker positions on one block, in Morgans.
#' @param blocks Number of independent blocks.
#' @param sourceFraction Target contribution of source A.
#' @param targetDiploids Number of diploid targets.
#' @param referenceCopies Number of copies in each source or reference panel.
#' @param redrawRate Expected number of ancestry redraws per Morgan.
#' @return Block f4 means and the target's realized fraction of source A.
#' @export
simulateAdmixturePanel <- function(position, blocks, sourceFraction, targetDiploids,
                                    referenceCopies, redrawRate) {
    checkInputs(position = list(numericVector, minimum = 0, nondecreasing = TRUE,
                                distinct = TRUE),
        blocks = scalarInteger, sourceFraction = probability, targetDiploids = scalarInteger,
        referenceCopies = scalarInteger, redrawRate = list(positiveScalar, zero = TRUE))
    n <- length(position)
    refs <- c("R1", "R2", "R3")
    contrast <- array(NA_real_, c(blocks, 3L, 3L),
                      dimnames = list(NULL, refs, c("A", "C", "T")))
    drift <- function(p, f) {
        p <- pmin(1 - 1e-5, pmax(1e-5, p))
        stats::rbeta(length(p), p * (1 / f - 1), (1 - p) * (1 / f - 1))
    }
    alleles <- function(p) {
        shared <- rep(stats::rnorm(ceiling(n / 6)), each = 6)[seq_len(n)]
        as.integer(stats::pnorm(sqrt(.4) * shared + sqrt(.6) * stats::rnorm(n)) < p)
    }
    ancestryA <- numeric(blocks)
    for (b in seq_len(blocks)) {
        base <- stats::rbeta(n, 1.2, 1.2)
        parent <- vapply(1:3, function(j) drift(base, .05), numeric(n))
        parent <- matrix(parent, nrow = n)
        pA <- drift(parent[, 1], .010)
        pB <- drift(parent[, 2], .010)
        populations <- list(A = drift(parent[, 1], .015), B = drift(parent[, 2], .015),
            C = drift(parent[, 3], .015), R0 = drift(base, .018), R1 = drift(parent[, 1], .020),
            R2 = drift(parent[, 2], .020), R3 = drift(parent[, 3], .020))
        frequency <- vapply(populations, function(p)
            rowMeans(matrix(replicate(referenceCopies, alleles(p)), nrow = n)), numeric(n))
        frequency <- matrix(frequency, nrow = n, dimnames = list(NULL, names(populations)))
        ancestry <- matrix(replicate(2L * targetDiploids,
            sampleMosaic(position, c(1 - sourceFraction, sourceFraction), redrawRate)), nrow = n)
        dna <- matrix(vapply(seq_len(ncol(ancestry)), function(i)
            alleles(ifelse(ancestry[, i] == 2L, pA, pB)), integer(n)), nrow = n)
        first <- seq.int(1L, ncol(dna), by = 2L)
        pseudo <- vapply(first, function(i)
            ifelse(stats::runif(n) < .5, dna[, i], dna[, i + 1L]), integer(n))
        frequency <- cbind(frequency, T = rowMeans(matrix(pseudo, nrow = n)))
        ancestryA[b] <- mean(ancestry == 2L)
        for (ref in refs) for (g in c("A", "C", "T"))
            contrast[b, ref, g] <- frequencyF4(frequency[, g], frequency[, "B"],
                                               frequency[, "R0"], frequency[, ref])
    }
    list(contrast = contrast, realized = mean(ancestryA))
}

#' Sample haplotypes from shared founder pools
#' @param position Increasing genetic marker positions in Morgans.
#' @param founder Binary matrix with founder copies in rows and sites in columns.
#' @param pools Two vectors of row indices for the two sources.
#' @param sourceFraction Vector of source-one probabilities for the sampled copies.
#' @param mixtureRate,copyingRate Expected ancestry and founder redraws per Morgan.
#' @param errorRate Independent probability of a switched marker allele.
#' @return Sampled marker haplotypes and the ancestry state of each marker.
#' @export
simulateFounderCopies <- function(position, founder, pools, sourceFraction, mixtureRate,
                                   copyingRate, errorRate = 0) {
    checkInputs(position = list(numericVector, length = ncol(founder), minimum = 0,
                                nondecreasing = TRUE, distinct = TRUE),
        founder = binaryMatrix, sourceFraction = list(probability, length = NULL),
        mixtureRate = list(positiveScalar, zero = TRUE),
        copyingRate = list(positiveScalar, zero = TRUE), errorRate = probability)
    if (!is.list(pools) || length(pools) != 2L)
        stop("pools must contain two sets of founder indices", call. = FALSE)
    for (pool in pools)
        numericVector(pool, "founder indices", minimum = 1, maximum = nrow(founder),
                      integer = TRUE, distinct = TRUE)
    haplotypes <- ancestry <- matrix(0L, length(sourceFraction), length(position))
    for (i in seq_along(sourceFraction)) {
        state <- sampleMosaic(position, c(sourceFraction[i], 1 - sourceFraction[i]), mixtureRate)
        first <- sampleMosaic(position, rep(1, length(pools[[1L]])), copyingRate)
        second <- sampleMosaic(position, rep(1, length(pools[[2L]])), copyingRate)
        copy <- ifelse(state == 1L, pools[[1L]][first], pools[[2L]][second])
        allele <- founder[cbind(copy, seq_along(position))]
        haplotypes[i, ] <- as.integer(xor(allele == 1L, stats::runif(length(allele)) < errorRate))
        ancestry[i, ] <- state
    }
    list(haplotypes = haplotypes, ancestry = ancestry)
}

#' Sum matching segment lengths to reference groups
#' @param segments Segment table from `detectIbdSegments()`.
#' @param references List of vectors of reference copy indices.
#' @param copies Number of copies passed to segment detection.
#' @return Matrix of total centimorgans to each reference group, one row per copy.
#' @export
ibdReferenceProfiles <- function(segments, references, copies) {
    checkInputs(copies = scalarInteger)
    if (!is.data.frame(segments) || !all(c("hap1", "hap2", "lengthCm") %in% names(segments)))
        stop("segments must contain copy pairs and their lengths", call. = FALSE)
    if (!is.list(references) || !length(references))
        stop("references must contain at least one group", call. = FALSE)
    vapply(references, function(ids) {
        numericVector(ids, "reference indices", minimum = 1, maximum = copies,
                      integer = TRUE, distinct = TRUE)
        left <- segments$hap1 %in% ids
        right <- segments$hap2 %in% ids
        query <- c(segments$hap2[left], segments$hap1[right])
        value <- c(segments$lengthCm[left], segments$lengthCm[right])
        lengths <- as.numeric(tapply(value, factor(query, levels = seq_len(copies)), sum))
        replace(lengths, is.na(lengths), 0)
    }, numeric(copies))
}
