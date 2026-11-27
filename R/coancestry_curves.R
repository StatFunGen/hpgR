# Daniel Nachun, ancestryTools/src/admixture_dating_curves.cpp (GPL >= 3).
# coancestry_curves_: all pairs within a chromosome, with the original
# accumulation order and binning. The array is indexed explicitly in R.

#' Coancestry decay from local ancestry probabilities
#'
#' Average the probability of matching ancestry across marker pairs in each
#' distance bin. Subtract the sum of squared mean ancestry probabilities.
#' @param posterior Numeric array of haplotypes by markers by ancestry groups.
#'   Supply one chromosome, with ancestry probabilities summing to one at each
#'   haplotype and marker.
#' @param positionsCm Increasing genetic positions in centimorgans.
#' @param maxDistanceCm Maximum pair distance in centimorgans.
#' @param bins Number of equal-width distance bins. The last includes the
#'   maximum distance.
#' @return A list of bin midpoints in centimorgans and the centered
#'   coancestry curve. Empty bins are NA.
#' @export
coancestryCurves <- function(posterior, positionsCm, maxDistanceCm, bins) {
    checkInputs(positionsCm = list(numericVector, nondecreasing = TRUE),
        maxDistanceCm = positiveScalar, bins = scalarInteger)
    dims <- dim(posterior)
    if (length(dims) != 3L || any(dims == 0) || dims[2L] != length(positionsCm) ||
        !is.numeric(posterior) || is.complex(posterior) ||
        any(!is.finite(posterior) | posterior < 0 | posterior > 1) ||
        any(abs(rowSums(matrix(posterior, nrow = prod(dims[1:2]))) - 1) > 1e-10))
        stop("posterior must give ancestry probabilities for each haplotype and marker",
             call. = FALSE)
    width <- maxDistanceCm / bins
    if (width == 0) stop("distance bin width is too small", call. = FALSE)
    numerator <- counts <- numeric(bins)
    for (h in seq_len(dims[1L])) {
        for (i in seq_len(dims[2L] - 1L)) {
            for (j in seq.int(i + 1L, dims[2L])) {
                distance <- positionsCm[j] - positionsCm[i]
                if (distance > maxDistanceCm) break
                bin <- min(bins, trunc(distance / width) + 1L)
                matchProbability <- 0
                for (k in seq_len(dims[3L]))
                    matchProbability <- matchProbability +
                        posterior[h, i, k] * posterior[h, j, k]
                numerator[bin] <- numerator[bin] + matchProbability
                counts[bin] <- counts[bin] + 1
            }
        }
    }
    meanProbability <- numeric(dims[3L])
    for (h in seq_len(dims[1L]))
        for (i in seq_len(dims[2L]))
            for (k in seq_len(dims[3L]))
                meanProbability[k] <- meanProbability[k] + posterior[h, i, k]
    meanProbability <- meanProbability / (as.double(dims[1L]) * dims[2L])
    baseline <- 0
    for (value in meanProbability) baseline <- baseline + value * value
    curve <- rep(NA_real_, bins)
    filled <- counts > 0
    curve[filled] <- numerator[filled] / counts[filled] - baseline
    list(distance = (seq_len(bins) - 0.5) * width, curve = curve)
}
