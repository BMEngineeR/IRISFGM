#' @include generics.R
#' @include Classes.R
NULL

## ---------------------------------------------------------------------------
## Self-contained utility functions.
## These replace small external dependencies (MCL, anocva, AdaptGauss,
## colorspace, Polychrome, ggpubr) with from-scratch base-R implementations
## so the package keeps a minimal dependency footprint.
## ---------------------------------------------------------------------------

#' Qualitative color palette
#'
#' Generate n visually distinct qualitative colors using evenly spaced hues
#' on the HCL color wheel (replacement for colorspace::qualitative_hcl and
#' Polychrome::palette36.colors).
#'
#' @param n number of colors.
#' @return a character vector of n hex colors.
#' @examples
#' QualitativeColors(8)
#' @export
QualitativeColors <- function(n) {
    if (n <= 0) {
        return(character(0))
    }
    hues <- seq(15, 375, length.out = n + 1)[seq_len(n)]
    if (n <= 12) {
        return(grDevices::hcl(h = hues, c = 80, l = 60))
    }
    # for large n, vary luminance and chroma across three rings
    ring <- rep(seq_len(3), length.out = n)
    chroma <- c(90, 60, 100)[ring]
    lum <- c(55, 75, 40)[ring]
    grDevices::hcl(h = hues, c = chroma, l = lum)
}

#' Intersection of two Gaussian components
#'
#' Find the cut point between two weighted Gaussian densities, i.e. the x
#' where w1 * N(x; m1, s1) = w2 * N(x; m2, s2) that lies between the two
#' means (replacement for AdaptGauss::Intersect2Mixtures). Solved in closed
#' form from the quadratic in x obtained by equating the log densities.
#'
#' @param Mean1,SD1,Weight1 mean, standard deviation and weight of component 1.
#' @param Mean2,SD2,Weight2 mean, standard deviation and weight of component 2.
#' @return a list with element \code{CutX}, the intersection point.
#' @keywords internal
Intersect2Gaussians <- function(Mean1, SD1, Weight1, Mean2, SD2, Weight2) {
    if (Mean1 > Mean2) {
        return(Intersect2Gaussians(Mean2, SD2, Weight2, Mean1, SD1, Weight1))
    }
    # log(w1) - log(s1) - (x-m1)^2/(2 s1^2) = log(w2) - log(s2) - (x-m2)^2/(2 s2^2)
    a <- 1 / (2 * SD2^2) - 1 / (2 * SD1^2)
    b <- Mean1 / SD1^2 - Mean2 / SD2^2
    cc <- Mean2^2 / (2 * SD2^2) - Mean1^2 / (2 * SD1^2) +
        log(Weight1 / SD1) - log(Weight2 / SD2)
    if (abs(a) < .Machine$double.eps) {
        # equal variances: single linear solution
        if (abs(b) < .Machine$double.eps) {
            return(list(CutX = (Mean1 + Mean2) / 2))
        }
        return(list(CutX = -cc / b))
    }
    disc <- b^2 - 4 * a * cc
    if (disc < 0) {
        return(list(CutX = (Mean1 + Mean2) / 2))
    }
    roots <- c((-b + sqrt(disc)) / (2 * a), (-b - sqrt(disc)) / (2 * a))
    in.between <- roots[roots >= Mean1 & roots <= Mean2]
    cutx <- if (length(in.between) > 0) {
        in.between[1]
    } else {
        roots[which.min(abs(roots - (Mean1 + Mean2) / 2))]
    }
    list(CutX = cutx)
}

#' Markov clustering (MCL)
#'
#' From-scratch implementation of the Markov CLuster algorithm
#' (van Dongen, 2000): alternate expansion (matrix power) and inflation
#' (element-wise power + column normalization) on the column-stochastic
#' transition matrix until convergence, then read clusters off the rows of
#' the limit matrix (replacement for MCL::mcl).
#'
#' @param A symmetric numeric adjacency matrix.
#' @param inflation inflation exponent (typical 1.5 - 2.5).
#' @param expansion expansion power, default 2.
#' @param max.iter maximum number of iterations.
#' @param addLoops add self loops before normalization.
#' @return a list with \code{K} (number of clusters) and \code{Cluster}
#'   (integer labels, in the order of the rows of A).
#' @keywords internal
MarkovCluster <- function(A, inflation = 2, expansion = 2, max.iter = 100, addLoops = FALSE) {
    A <- as.matrix(A)
    if (addLoops) {
        diag(A) <- 1
    }
    col.sum <- colSums(A)
    col.sum[col.sum == 0] <- 1
    M <- sweep(A, 2, col.sum, "/")
    for (it in seq_len(max.iter)) {
        M.old <- M
        # expansion
        M.exp <- M
        for (e in seq_len(expansion - 1)) {
            M.exp <- M.exp %*% M
        }
        # inflation
        M <- M.exp^inflation
        cs <- colSums(M)
        cs[cs == 0] <- 1
        M <- sweep(M, 2, cs, "/")
        M[M < 1e-12] <- 0
        if (max(abs(M - M.old)) < 1e-08) {
            break
        }
    }
    # attractors are rows with nonzero diagonal; each attractor row defines a cluster
    n <- nrow(M)
    labels <- rep(NA_integer_, n)
    attractors <- which(diag(M) > 1e-06)
    k <- 0
    for (a in attractors) {
        members <- which(M[a, ] > 1e-06)
        if (length(members) == 0) {
            next
        }
        existing <- unique(labels[members])
        existing <- existing[!is.na(existing)]
        if (length(existing) > 0) {
            labels[members] <- existing[1]
        } else {
            k <- k + 1
            labels[members] <- k
        }
    }
    # unassigned nodes get singleton clusters
    for (i in which(is.na(labels))) {
        k <- k + 1
        labels[i] <- k
    }
    labels <- as.integer(factor(labels))
    list(K = length(unique(labels)), Cluster = labels)
}

#' Spectral clustering
#'
#' From-scratch normalized spectral clustering (Ng, Jordan & Weiss, 2002):
#' build the symmetric normalized Laplacian of the affinity matrix, embed
#' the nodes with its bottom-k eigenvectors, row-normalize, and k-means
#' (replacement for anocva::spectralClustering).
#'
#' @param A symmetric affinity (similarity) matrix.
#' @param k number of clusters.
#' @return integer vector of cluster labels.
#' @keywords internal
SpectralCluster <- function(A, k) {
    A <- as.matrix(A)
    A[A < 0] <- 0
    diag(A) <- 0
    d <- rowSums(A)
    d[d == 0] <- 1e-10
    D.inv.sqrt <- 1 / sqrt(d)
    L.sym <- diag(nrow(A)) - (D.inv.sqrt * A) * rep(D.inv.sqrt, each = nrow(A))
    eig <- eigen(L.sym, symmetric = TRUE)
    # bottom-k eigenvectors (smallest eigenvalues are at the end)
    idx <- seq(ncol(eig$vectors), by = -1, length.out = k)
    U <- eig$vectors[, idx, drop = FALSE]
    row.norm <- sqrt(rowSums(U^2))
    row.norm[row.norm == 0] <- 1
    U <- U / row.norm
    stats::kmeans(U, centers = k, nstart = 20, iter.max = 100)$cluster
}

#' Wilcoxon rank-sum differential expression test
#'
#' Minimal from-scratch two-group differential expression: per-gene Wilcoxon
#' rank-sum test plus log fold change of group means, with BH adjusted
#' p-values (replacement for the DEsingle dependency).
#'
#' @param mat genes x cells expression matrix (raw or normalized counts).
#' @param group factor/character vector of length ncol(mat) with two levels.
#' @return data.frame with LFC, pval and pvalue.adj.FDR per gene, where LFC
#'   is log(mean group1 / mean group2) as in the previous DEsingle output.
#' @keywords internal
WilcoxDE <- function(mat, group) {
    group <- as.factor(as.character(group))
    if (nlevels(group) != 2) {
        stop("WilcoxDE requires exactly two groups.")
    }
    g1 <- which(group == levels(group)[1])
    g2 <- which(group == levels(group)[2])
    mat <- as.matrix(mat)
    pseudo <- 1e-09
    pvals <- vapply(seq_len(nrow(mat)), function(i) {
        x <- mat[i, g1]
        y <- mat[i, g2]
        if (all(x == x[1]) && all(y == y[1]) && x[1] == y[1]) {
            return(1)
        }
        suppressWarnings(stats::wilcox.test(x, y, exact = FALSE)$p.value)
    }, FUN.VALUE = numeric(1))
    lfc <- log((rowMeans(mat[, g1, drop = FALSE]) + pseudo) /
                   (rowMeans(mat[, g2, drop = FALSE]) + pseudo))
    res <- data.frame(LFC = lfc,
                      pval = pvals,
                      pvalue.adj.FDR = stats::p.adjust(pvals, method = "BH"),
                      row.names = rownames(mat))
    res
}

#' Arrange ggplot objects side by side
#'
#' Minimal replacement for ggpubr::ggarrange based on the base grid package:
#' draws the given plots in an nrow x ncol layout on a new page.
#'
#' @param ... ggplot objects.
#' @param ncol,nrow layout dimensions.
#' @return invisibly, the list of plots.
#' @keywords internal
ArrangePlots <- function(..., ncol = NULL, nrow = NULL) {
    plots <- list(...)
    n <- length(plots)
    if (is.null(ncol) && is.null(nrow)) {
        ncol <- ceiling(sqrt(n))
    }
    if (is.null(ncol)) {
        ncol <- ceiling(n / nrow)
    }
    if (is.null(nrow)) {
        nrow <- ceiling(n / ncol)
    }
    grid::grid.newpage()
    grid::pushViewport(grid::viewport(layout = grid::grid.layout(nrow, ncol)))
    for (i in seq_len(n)) {
        row.i <- ceiling(i / ncol)
        col.i <- i - (row.i - 1) * ncol
        print(plots[[i]], vp = grid::viewport(layout.pos.row = row.i, layout.pos.col = col.i))
    }
    grid::popViewport()
    invisible(plots)
}
