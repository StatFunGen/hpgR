# R-list accessors for the tsdate routines from Daniel Nachun's tskitR.
# These adapters retain zero-based IDs and half-open genomic intervals.

tdIs <- function(object, class) {
    if (class == "TreeSequence") inherits(object, "hpgR_ancestry") else inherits(object, class)
}
tdTables <- function(ts) ts
tdNodes <- function(tc) tc$nodes
tdEdges <- function(tc) tc$edges
tdNumNodes <- function(ts) nrow(ts$nodes)
tdNumRows <- function(table) nrow(table)
tdSamples <- function(ts) ts$sampleIds
tdTree <- function(ts) {
    x <- new.env(parent = emptyenv())
    x$ts <- ts
    x$cuts <- sort(unique(c(0, ts$sequenceLength, ts$edges$left, ts$edges$right)))
    x$index <- 1L
    x
}
tdFirst <- function(tr) { tr$index <- 1L; invisible(TRUE) }
tdNextTree <- function(tr) {
    if (tr$index >= length(tr$cuts) - 1L) return(FALSE)
    tr$index <- tr$index + 1L
    TRUE
}
tdInterval <- function(tr) tr$cuts[c(tr$index, tr$index + 1L)]
tdNumTrees <- function(ts) length(tdTree(ts)$cuts) - 1L
tdParentNode <- function(tr, node) {
    p <- ancestryParent(tr$ts, mean(tdInterval(tr)))
    unname(p[as.character(node)])
}
tdPreorder <- function(tr) {
    p <- ancestryParent(tr$ts, mean(tdInterval(tr)))
    unique(unlist(lapply(tr$ts$sampleIds, ancestryPath, parent = p)))
}
tdRoots <- function(tr) {
    present <- tdPreorder(tr)
    p <- ancestryParent(tr$ts, mean(tdInterval(tr)))
    present[p[as.character(present)] == -1L]
}
tdNumSamplesNode <- function(tr, node) {
    p <- ancestryParent(tr$ts, mean(tdInterval(tr)))
    sum(vapply(tr$ts$sampleIds, function(s) node %in% ancestryPath(s, p), logical(1)))
}
tdCountEdgeMutations <- function(ts) {
    # tskitR/src/tsdate_rescaling.cpp: tsdate_count_mutations with
    # size_biased = FALSE. Track the active incoming edge for each node.
    edges <- ts$edges
    counts <- integer(nrow(edges))
    if (!nrow(ts$mutations) || !length(counts)) return(counts)
    positions <- ts$sites$position[match(ts$mutations$site, ts$sites$id)]
    mutationNodes <- match(ts$mutations$node, ts$nodes$id)
    child <- match(edges$child, ts$nodes$id)
    insert <- order(edges$left)
    remove <- order(edges$right)
    incoming <- integer(nrow(ts$nodes))
    mutations <- order(positions, na.last = NA)
    a <- b <- m <- 1L
    left <- 0
    while (a <= length(insert) || b <= length(remove)) {
        while (b <= length(remove) && edges$right[remove[b]] == left) {
            incoming[child[remove[b]]] <- 0L
            b <- b + 1L
        }
        while (a <= length(insert) && edges$left[insert[a]] == left) {
            node <- child[insert[a]]
            if (incoming[node] != 0L)
                stop("a child has multiple parents at the same genomic position",
                     call. = FALSE)
            incoming[node] <- insert[a]
            a <- a + 1L
        }
        right <- ts$sequenceLength
        if (a <= length(insert)) right <- min(right, edges$left[insert[a]])
        if (b <= length(remove)) right <- min(right, edges$right[remove[b]])
        while (m <= length(mutations) && positions[mutations[m]] < right) {
            node <- mutationNodes[mutations[m]]
            if (!is.na(node) && incoming[node] != 0L) {
                edge <- incoming[node]
                counts[edge] <- counts[edge] + 1L
            }
            m <- m + 1L
        }
        left <- right
    }
    counts
}
tdPopulationSizeHistory <- function(population_size) {
    structure(list(size = positiveScalar(population_size, "populationSize")),
              class = "PopulationSizeHistory")
}
tdToNaturalTimescale <- function(object, time) time * 2 * object$size
tdToCoalescentTimescale <- function(object, time) time / (2 * object$size)
