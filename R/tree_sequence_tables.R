# R adapters for tskit and tsinfer tree-sequence tables.
# Daniel Nachun's tskitR source snapshot supplies the C routines cited below.
# Half-open edge intervals and zero-based node IDs follow the source table
# conventions. Local trees suppress unary nodes; recorded tables retain
# their mutation-bearing branches.

ancestryCheckTables <- function(x) {
    if (!inherits(x, "hpgR_ancestry") || !is.data.frame(x$nodes) ||
        !all(c("id", "time", "flags") %in% names(x$nodes)) ||
        !is.data.frame(x$edges) ||
        !all(c("left", "right", "parent", "child") %in% names(x$edges))) {
        stop("ancestry must be an hpgR_ancestry object with R node and edge tables",
             call. = FALSE)
    }
    nodes <- x$nodes
    edges <- x$edges
    if (!nrow(nodes) || anyDuplicated(nodes$id) ||
        any(!is.finite(nodes$time) | nodes$time < 0) ||
        any(nodes$id != floor(nodes$id) | nodes$id < 0) ||
        !is.numeric(x$sampleIds) || length(x$sampleIds) < 2L ||
        anyDuplicated(x$sampleIds) || any(!x$sampleIds %in% nodes$id) ||
        length(x$sequenceLength) != 1L || !is.finite(x$sequenceLength) ||
        x$sequenceLength <= 0 || any(!is.finite(as.matrix(edges))) ||
        any(edges$left < 0 | edges$right > x$sequenceLength |
            edges$left >= edges$right) ||
        any(!edges$parent %in% nodes$id | !edges$child %in% nodes$id) ||
        any(nodes$time[match(edges$parent, nodes$id)] <=
            nodes$time[match(edges$child, nodes$id)])) {
        stop("invalid ancestry tables, sample IDs, intervals or node ages", call. = FALSE)
    }
    invisible(x)
}

ancestryParent <- function(ancestry, position) {
    edges <- ancestry$edges
    rows <- which(edges$left <= position & position < edges$right)
    if (anyDuplicated(edges$child[rows])) {
        stop("a child has multiple parents at the same genomic position", call. = FALSE)
    }
    parent <- stats::setNames(rep(-1L, nrow(ancestry$nodes)), ancestry$nodes$id)
    parent[as.character(edges$child[rows])] <- edges$parent[rows]
    parent
}

ancestryPath <- function(node, parent) {
    path <- integer()
    while (node != -1L) {
        if (node %in% path || !as.character(node) %in% names(parent)) {
            stop("invalid local ancestry path", call. = FALSE)
        }
        path <- c(path, as.integer(node))
        node <- unname(parent[as.character(node)])
    }
    path
}

# tskit/trees.c: tsk_tree_get_mrca for real node IDs. Follow the
# younger node's parent until the paths meet or one reaches its root.
ancestryMrca <- function(u, v, parent, time) {
    while (u != v) {
        if (time[[as.character(u)]] < time[[as.character(v)]]) {
            u <- parent[[as.character(u)]]
            if (u == -1L) return(-1L)
        } else {
            v <- parent[[as.character(v)]]
            if (v == -1L) return(-1L)
        }
    }
    as.integer(u)
}

ancestryMarginal <- function(ancestry, position) {
    parent <- ancestryParent(ancestry, position)
    samples <- ancestry$sampleIds
    paths <- lapply(samples, ancestryPath, parent = parent)
    present <- unique(unlist(paths, use.names = FALSE))
    childCounts <- tabulate(match(unname(parent[as.character(present)]), present),
                            nbins = length(present))
    keep <- present[present %in% samples | childCounts >= 2L]
    if (!length(keep)) stop("no local sample ancestry", call. = FALSE)
    list(parent = parent, keep = keep)
}

ancestryLocal <- function(ancestry, left, right) {
    marginal <- ancestryMarginal(ancestry, (left + right) / 2)
    parent <- marginal$parent
    keep <- marginal$keep
    samples <- ancestry$sampleIds
    displayParent <- vapply(keep, function(node) {
        path <- ancestryPath(node, parent)[-1L]
        above <- path[path %in% keep]
        if (length(above)) above[1L] else -1L
    }, integer(1))
    roots <- keep[displayParent == -1L]
    ages <- stats::setNames(ancestry$nodes$time, ancestry$nodes$id)
    pairNode <- ancestryMrca(samples[1L], samples[2L], parent, ages)
    if (pairNode == -1L) pairNode <- NA_integer_
    tree <- data.frame(node = as.integer(keep), parent = displayParent,
        time = unname(ages[as.character(keep)]),
        is_sample = keep %in% samples, row.names = NULL)
    list(tree = tree, root_node = if (length(roots) == 1L) as.integer(roots) else NA_integer_,
        pair_node = as.integer(pairNode), tmrca = if (length(roots) == 1L)
        unname(ages[as.character(roots)]) else NaN,
        pair_time = if (!is.na(pairNode)) unname(ages[as.character(pairNode)]) else NaN)
}

ancestryExtract <- function(ancestry) {
    ancestryCheckTables(ancestry)
    edges <- ancestry$edges
    cuts <- sort(unique(c(0, ancestry$sequenceLength, edges$left, edges$right)))
    local <- lapply(seq_len(length(cuts) - 1L), function(j)
        ancestryLocal(ancestry, cuts[j], cuts[j + 1L]))
    # Distinct recorded boundaries can describe the same unary-suppressed tree.
    signatures <- vapply(local, function(x)
        paste(x$tree$node, x$tree$parent, sep = ":", collapse = ","), character(1))
    start <- c(1L, which(signatures[-1L] != head(signatures, -1L)) + 1L)
    end <- c(start[-1L] - 1L, length(local))
    intervals <- data.frame(left = cuts[start], right = cuts[end + 1L],
        tmrca = vapply(local[start], `[[`, numeric(1), "tmrca"),
        pair_time = vapply(local[start], `[[`, numeric(1), "pair_time"),
        root_node = vapply(local[start], `[[`, integer(1), "root_node"),
        pair_node = vapply(local[start], `[[`, integer(1), "pair_node"))
    positions <- if (is.null(ancestry$sites)) numeric() else ancestry$sites$position
    haplotypes <- matrix(0L, nrow = length(ancestry$sampleIds), ncol = length(positions))
    if (length(positions)) {
        if (anyDuplicated(positions) || is.null(ancestry$mutations)) {
            stop("extraction requires unique site positions and a mutation table",
                 call. = FALSE)
        }
        for (j in seq_along(positions)) {
            parent <- ancestryParent(ancestry, positions[j])
            rows <- which(ancestry$mutations$site == ancestry$sites$id[j])
            origin <- ancestry$mutations$node[rows]
            state <- if ("derived_state" %in% names(ancestry$mutations))
                as.integer(ancestry$mutations$derived_state[rows]) else rep(1L, length(rows))
            rootState <- if ("ancestral_state" %in% names(ancestry$sites))
                as.integer(ancestry$sites$ancestral_state[j]) else 0L
            haplotypes[, j] <- vapply(ancestry$sampleIds, function(sample) {
                path <- ancestryPath(sample, parent)
                affected <- which(origin %in% path)
                if (!length(affected)) return(rootState)
                depth <- match(origin[affected], path)
                nearest <- tail(affected[depth == min(depth)], 1L)
                state[nearest]
            }, integer(1))
        }
    }
    list(nHaplotypes = length(ancestry$sampleIds), nSites = length(positions),
        nTrees = length(start), nRecordedTrees = length(local),
        nNodes = nrow(ancestry$nodes), nEdges = nrow(edges),
        timeUnits = ancestry$timeUnits,
        recombinationNodes = sum(bitwAnd(as.integer(ancestry$nodes$flags),
                                         bitwShiftL(1L, 17L)) != 0L),
        observed = list(haplotypes = haplotypes, positions = positions,
                        sequenceLength = ancestry$sequenceLength),
        intervals = intervals, localTrees = lapply(local[start], `[[`, "tree"),
        nodes = ancestry$nodes, edges = edges)
}

#' Inspect R ancestry tables and observed sequences
#' @param ancestry An hpgR_ancestry R object.
#' @return Observed phased haplotypes, ordered positions and analyzed length;
#'   local root/pair ages; full node/edge tables and unary-suppressed local
#'   trees with node, parent, time and is_sample columns. Node/sample IDs are
#'   zero based.
#' @export
ancestryData <- function(ancestry) ancestryExtract(ancestry)

# Convert copying paths and reduce marginal tables for classroom inspection.
tsiEdges <- function(match, child, positions, sequenceLength) {
    parent <- match$parent
    a <- c(1L, which(diff(parent) != 0L) + 1L)
    b <- c(a[-1L] - 1L, length(parent))
    indices <- seq.int(match$start, match$end)
    boundary <- c(0, positions[-1L], sequenceLength)
    data.frame(left = boundary[indices[a]], right = boundary[indices[b] + 1L],
               parent = parent[a], child = rep(as.integer(child), length(a)))
}

squashAncestryEdges <- function(edges) {
    if (!nrow(edges)) return(edges)
    # tskit/tables.c: tsk_squash_edges on columns without metadata.
    edges <- edges[order(edges$parent, edges$child, edges$left), , drop = FALSE]
    previous <- seq_len(nrow(edges) - 1L)
    nextEdge <- previous + 1L
    samePair <- edges$parent[previous] == edges$parent[nextEdge] &
        edges$child[previous] == edges$child[nextEdge]
    if (any(samePair & edges$right[previous] > edges$left[nextEdge]))
        stop("edges for a child-parent pair overlap", call. = FALSE)
    breaks <- nextEdge[!samePair | edges$right[previous] != edges$left[nextEdge]]
    squashed <- edges[c(1L, breaks), , drop = FALSE]
    squashed$right <- edges$right[c(breaks - 1L, nrow(edges))]
    rownames(squashed) <- NULL
    squashed
}

tsiSimplify <- function(x) {
    # Traverse each marginal tree, retain sample and branching nodes, and move
    # each mutation to its surviving descendant branch. Equivalent tables use
    # the same ancestral node ID across intervals. This adapter targets R lists.
    cuts <- sort(unique(c(0, x$sequenceLength, x$edges$left, x$edges$right)))
    ed <- list()
    mut <- list()
    for (j in seq_len(length(cuts) - 1L)) {
        left <- cuts[j]
        right <- cuts[j + 1L]
        marginal <- ancestryMarginal(x, (left + right) / 2)
        parent <- marginal$parent
        keep <- marginal$keep
        for (u in keep) {
            above <- ancestryPath(u, parent)[-1L]
            p <- above[above %in% keep]
            if (length(p)) ed[[length(ed) + 1L]] <- data.frame(
                left = left, right = right, parent = p[1L], child = u)
        }
        at <- which(x$sites$position >= left & x$sites$position < right)
        for (s in at) {
            rows <- which(x$mutations$site == x$sites$id[s])
            # Depth order retains recurrent and back-mutation ordering.
            rows <- rows[order(x$nodes$time[match(x$mutations$node[rows], x$nodes$id)],
                               decreasing = TRUE)]
            for (r in rows) {
                origin <- x$mutations$node[r]
                under <- keep[vapply(keep, function(u)
                    origin %in% ancestryPath(u, parent), logical(1))]
                if (!length(under)) next
                v <- under[which.max(x$nodes$time[match(under, x$nodes$id)])]
                mut[[length(mut) + 1L]] <- data.frame(site = x$mutations$site[r],
                    node = v, derived_state = x$mutations$derived_state[r])
            }
        }
    }
    x$edges <- squashAncestryEdges(do.call(rbind, ed))
    keep <- c(x$sampleIds, sort(setdiff(unique(c(x$edges$parent, x$edges$child)),
                                      x$sampleIds)))
    x$nodes <- x$nodes[match(keep, x$nodes$id), , drop = FALSE]
    x$mutations <- if (length(mut)) do.call(rbind, mut) else
        data.frame(site = integer(), node = integer(), derived_state = integer())
    x$edges$parent <- as.integer(match(x$edges$parent, keep) - 1L)
    x$edges$child <- as.integer(match(x$edges$child, keep) - 1L)
    x$mutations$node <- as.integer(match(x$mutations$node, keep) - 1L)
    x$nodes$id <- seq_along(keep) - 1L
    x$sampleIds <- seq_along(x$sampleIds) - 1L
    rownames(x$nodes) <- rownames(x$mutations) <- NULL
    x
}
