#' @include generics.R
#' @include Classes.R
NULL

## ---------------------------------------------------------------------------
## Multi-algorithm biclustering suite, implemented from scratch in base R.
##
## Algorithms:
##   - CC       : Cheng & Church (2000) delta-bicluster, mean squared residue
##   - ISA      : Iterative Signature Algorithm (Bergmann et al., 2003)
##   - Spectral : Kluger et al. (2003) SVD-based checkerboard biclustering
##   - Bimax    : inclusion-maximal dense binary submatrices (Prelic 2006 style)
##   - Plaid    : simplified plaid model layers (Lazzeroni & Owen 2002,
##                Turner et al. 2005 update rules)
##   - QUBIC2   : native C++ implementation already shipped in this package
##                (via RunBicluster); its results are folded into the summary.
##
## Every algorithm returns the same structure: a list of biclusters, each
## being list(genes = <character>, cells = <character>, score = <numeric>),
## so results are directly comparable across methods.
## ---------------------------------------------------------------------------

# mean squared residue of a submatrix (Cheng & Church objective)
.msr <- function(X) {
    if (nrow(X) < 2 || ncol(X) < 2) {
        return(0)
    }
    row.mean <- rowMeans(X)
    col.mean <- colMeans(X)
    all.mean <- mean(X)
    resid <- X - outer(row.mean, col.mean, "+") + all.mean
    mean(resid^2)
}

# residue-based scores per row / per column
.msr.row <- function(X) {
    resid <- X - outer(rowMeans(X), colMeans(X), "+") + mean(X)
    rowMeans(resid^2)
}
.msr.col <- function(X) {
    resid <- X - outer(rowMeans(X), colMeans(X), "+") + mean(X)
    colMeans(resid^2)
}

#' Cheng & Church biclustering
#'
#' From-scratch implementation of the Cheng & Church (2000) delta-bicluster
#' algorithm: multiple/single node deletion until the mean squared residue
#' (MSR) drops below delta, then node addition, then masking the found
#' bicluster with random noise and repeating.
#'
#' @param mat numeric genes x cells matrix (log scale recommended).
#' @param delta MSR threshold; if NULL, set to 0.1 * MSR of the full matrix.
#' @param alpha multiple-node-deletion aggressiveness (> 1), default 1.5.
#' @param n.biclusters maximum number of biclusters to search for.
#' @param min.gene,min.cell minimum bicluster dimensions to report.
#' @param seed random seed used for masking values.
#' @return list of biclusters (genes, cells, score = MSR).
#' @examples
#' set.seed(1)
#' mat <- matrix(rnorm(600), 30, 20,
#'     dimnames = list(paste0("g", 1:30), paste0("c", 1:20)))
#' mat[1:10, 1:8] <- mat[1:10, 1:8] + 3
#' res <- BiclusterCC(mat, n.biclusters = 2)
#' @export
BiclusterCC <- function(mat, delta = NULL, alpha = 1.5, n.biclusters = 10,
                        min.gene = 5, min.cell = 5, seed = 1) {
    X.orig <- as.matrix(mat)
    set.seed(seed)
    X <- X.orig
    rng <- range(X)
    if (is.null(delta)) {
        delta <- 0.1 * .msr(X)
    }
    out <- list()
    for (b in seq_len(n.biclusters)) {
        rows <- seq_len(nrow(X))
        cols <- seq_len(ncol(X))
        # multiple node deletion
        repeat {
            sub <- X[rows, cols, drop = FALSE]
            H <- .msr(sub)
            if (H <= delta || length(rows) <= min.gene || length(cols) <= min.cell) {
                break
            }
            d.row <- .msr.row(sub)
            d.col <- .msr.col(sub)
            del.row <- which(d.row > alpha * H)
            del.col <- which(d.col > alpha * H)
            if (length(del.row) == 0 && length(del.col) == 0) {
                break
            }
            if (length(del.row) > 0 && length(rows) - length(del.row) >= min.gene) {
                rows <- rows[-del.row]
            }
            if (length(del.col) > 0 && length(cols) - length(del.col) >= min.cell) {
                cols <- cols[-del.col]
            }
        }
        # single node deletion
        repeat {
            sub <- X[rows, cols, drop = FALSE]
            H <- .msr(sub)
            if (H <= delta || length(rows) <= min.gene || length(cols) <= min.cell) {
                break
            }
            d.row <- .msr.row(sub)
            d.col <- .msr.col(sub)
            if (max(d.row) >= max(d.col) && length(rows) > min.gene) {
                rows <- rows[-which.max(d.row)]
            } else if (length(cols) > min.cell) {
                cols <- cols[-which.max(d.col)]
            } else {
                break
            }
        }
        # node addition (columns then rows, one pass)
        sub <- X[rows, cols, drop = FALSE]
        H <- .msr(sub)
        cand.col <- setdiff(seq_len(ncol(X)), cols)
        if (length(cand.col) > 0 && length(rows) > 1) {
            row.mean <- rowMeans(sub)
            add.score <- vapply(cand.col, function(j) {
                mean((X[rows, j] - row.mean - mean(X[rows, j]) + mean(sub))^2)
            }, numeric(1))
            cols <- sort(c(cols, cand.col[add.score <= H]))
        }
        sub <- X[rows, cols, drop = FALSE]
        H <- .msr(sub)
        cand.row <- setdiff(seq_len(nrow(X)), rows)
        if (length(cand.row) > 0 && length(cols) > 1) {
            col.mean <- colMeans(sub)
            add.score <- vapply(cand.row, function(i) {
                mean((X[i, cols] - col.mean - mean(X[i, cols]) + mean(sub))^2)
            }, numeric(1))
            rows <- sort(c(rows, cand.row[add.score <= H]))
        }
        sub <- X.orig[rows, cols, drop = FALSE]
        if (length(rows) < min.gene || length(cols) < min.cell) {
            break
        }
        out[[length(out) + 1]] <- list(genes = rownames(X.orig)[rows],
                                       cells = colnames(X.orig)[cols],
                                       score = .msr(sub))
        # mask with uniform noise so the same block is not found again
        X[rows, cols] <- stats::runif(length(rows) * length(cols), rng[1], rng[2])
    }
    out
}

#' Iterative Signature Algorithm (ISA) biclustering
#'
#' From-scratch ISA (Bergmann, Ihmels & Barkai, 2003). The matrix is
#' z-scored per gene (for scoring cells) and per cell (for scoring genes).
#' Random gene seeds are refined by alternately selecting cells whose seed
#' expression exceeds thr.cell standard deviations and genes exceeding
#' thr.gene, until a fixed point; duplicated modules (Jaccard > 0.75) are
#' merged.
#'
#' @param mat numeric genes x cells matrix (log scale recommended).
#' @param n.seeds number of random seeds.
#' @param thr.gene gene selection threshold in SDs, default 1.5.
#' @param thr.cell cell selection threshold in SDs, default 1.
#' @param seed.size number of genes per random seed.
#' @param max.iter maximum refinement iterations per seed.
#' @param min.gene,min.cell minimum module dimensions to report.
#' @param seed random seed.
#' @return list of biclusters (genes, cells, score = robustness, i.e. mean
#'   absolute cell score of the converged module).
#' @examples
#' set.seed(1)
#' mat <- matrix(rnorm(600), 30, 20,
#'     dimnames = list(paste0("g", 1:30), paste0("c", 1:20)))
#' mat[1:10, 1:8] <- mat[1:10, 1:8] + 3
#' res <- BiclusterISA(mat, n.seeds = 20)
#' @export
BiclusterISA <- function(mat, n.seeds = 100, thr.gene = 1.5, thr.cell = 1,
                         seed.size = 5, max.iter = 50, min.gene = 5,
                         min.cell = 5, seed = 1) {
    X <- as.matrix(mat)
    set.seed(seed)
    # Eg: rows standardized (used to score cells); Ec: columns standardized
    row.sd <- apply(X, 1, stats::sd)
    row.sd[row.sd == 0] <- 1
    Eg <- (X - rowMeans(X)) / row.sd
    col.sd <- apply(X, 2, stats::sd)
    col.sd[col.sd == 0] <- 1
    Ec <- sweep(sweep(X, 2, colMeans(X), "-"), 2, col.sd, "/")
    modules <- list()
    for (s in seq_len(n.seeds)) {
        genes <- sample(seq_len(nrow(X)), min(seed.size, nrow(X)))
        cells <- integer(0)
        for (it in seq_len(max.iter)) {
            genes.old <- genes
            # score cells by mean z-expression of current genes
            cell.score <- colMeans(Eg[genes, , drop = FALSE])
            cs <- (cell.score - mean(cell.score)) / max(stats::sd(cell.score), 1e-12)
            cells <- which(cs > thr.cell)
            if (length(cells) == 0) {
                break
            }
            # score genes by mean z-expression over current cells
            gene.score <- rowMeans(Ec[, cells, drop = FALSE])
            gs <- (gene.score - mean(gene.score)) / max(stats::sd(gene.score), 1e-12)
            genes <- which(gs > thr.gene)
            if (length(genes) == 0) {
                break
            }
            if (length(genes) == length(genes.old) && all(genes == genes.old)) {
                break
            }
        }
        if (length(genes) >= min.gene && length(cells) >= min.cell) {
            modules[[length(modules) + 1]] <-
                list(genes = sort(genes), cells = sort(cells),
                     score = mean(abs(colMeans(Eg[genes, cells, drop = FALSE]))))
        }
    }
    # merge near-duplicates by gene-set Jaccard similarity
    keep <- list()
    for (m in modules) {
        dup <- FALSE
        for (k in keep) {
            jac <- length(intersect(m$genes, k$genes)) /
                length(union(m$genes, k$genes))
            if (jac > 0.75) {
                dup <- TRUE
                break
            }
        }
        if (!dup) {
            keep[[length(keep) + 1]] <- m
        }
    }
    lapply(keep, function(m) list(genes = rownames(X)[m$genes],
                                  cells = colnames(X)[m$cells],
                                  score = m$score))
}

#' Spectral (checkerboard) biclustering
#'
#' From-scratch spectral biclustering in the spirit of Kluger et al. (2003):
#' the matrix is normalized by row and column means (independent rescaling),
#' decomposed by SVD, genes and cells are clustered by k-means on the
#' leading singular vectors, and each gene cluster is paired with the cell
#' cluster in which it is most strongly expressed.
#'
#' @param mat numeric genes x cells matrix of non-negative values.
#' @param k.gene number of gene clusters.
#' @param k.cell number of cell clusters.
#' @param n.sv number of singular vectors to use (default 6).
#' @param seed random seed for k-means.
#' @return list of biclusters (genes, cells, score = mean normalized
#'   expression of the block).
#' @examples
#' set.seed(1)
#' mat <- matrix(abs(rnorm(600)), 30, 20,
#'     dimnames = list(paste0("g", 1:30), paste0("c", 1:20)))
#' mat[1:10, 1:8] <- mat[1:10, 1:8] + 3
#' res <- BiclusterSpectral(mat, k.gene = 3, k.cell = 3)
#' @export
BiclusterSpectral <- function(mat, k.gene = 4, k.cell = 4, n.sv = 6, seed = 1) {
    X <- as.matrix(mat)
    if (min(X) < 0) {
        X <- X - min(X)
    }
    set.seed(seed)
    # independent rescaling: R^{-1/2} X C^{-1/2}
    r <- rowSums(X)
    r[r == 0] <- 1
    cvec <- colSums(X)
    cvec[cvec == 0] <- 1
    Xn <- (X / sqrt(r)) %*% diag(1 / sqrt(cvec))
    colnames(Xn) <- colnames(X)
    n.sv <- min(n.sv, nrow(X) - 1, ncol(X) - 1)
    sv <- svd(Xn, nu = n.sv, nv = n.sv)
    # discard the first (trivial) singular vector pair
    U <- sv$u[, -1, drop = FALSE]
    V <- sv$v[, -1, drop = FALSE]
    k.gene <- min(k.gene, nrow(X) - 1)
    k.cell <- min(k.cell, ncol(X) - 1)
    gene.cl <- stats::kmeans(U, centers = k.gene, nstart = 20, iter.max = 100)$cluster
    cell.cl <- stats::kmeans(V, centers = k.cell, nstart = 20, iter.max = 100)$cluster
    # z-score of normalized matrix for pairing
    Z <- (Xn - mean(Xn)) / stats::sd(Xn)
    out <- list()
    for (g in seq_len(k.gene)) {
        gi <- which(gene.cl == g)
        block.mean <- vapply(seq_len(k.cell), function(cc) {
            mean(Z[gi, which(cell.cl == cc), drop = FALSE])
        }, numeric(1))
        best <- which.max(block.mean)
        ci <- which(cell.cl == best)
        out[[length(out) + 1]] <- list(genes = rownames(X)[gi],
                                       cells = colnames(X)[ci],
                                       score = block.mean[best])
    }
    # order by block strength
    out[order(vapply(out, `[[`, numeric(1), "score"), decreasing = TRUE)]
}

#' Bimax-style dense binary biclustering
#'
#' From-scratch greedy search for dense all-1 submatrices of a binarized
#' matrix (inclusion-maximal biclusters in the spirit of Prelic et al.,
#' 2006). Starting from the gene with the largest support, genes and cells
#' are refined alternately, keeping members whose within-block density
#' exceeds the consistency threshold; found blocks are masked and the
#' search repeats.
#'
#' @param mat numeric matrix, or an already binarized 0/1 matrix.
#' @param binarize.q if mat is not binary, values above this quantile (per
#'   gene) are set to 1, default 0.75.
#' @param consistency minimum fraction of 1s per member row/column, default 0.65.
#' @param n.biclusters maximum number of biclusters.
#' @param min.gene,min.cell minimum bicluster dimensions.
#' @return list of biclusters (genes, cells, score = block density).
#' @examples
#' set.seed(1)
#' mat <- matrix(rbinom(600, 1, 0.1), 30, 20,
#'     dimnames = list(paste0("g", 1:30), paste0("c", 1:20)))
#' mat[1:10, 1:8] <- 1
#' res <- BiclusterBimax(mat, n.biclusters = 2)
#' @export
BiclusterBimax <- function(mat, binarize.q = 0.75, consistency = 0.65,
                           n.biclusters = 10, min.gene = 5, min.cell = 5) {
    X <- as.matrix(mat)
    if (!all(X %in% c(0, 1))) {
        B <- t(apply(X, 1, function(v) {
            as.numeric(v > stats::quantile(v, binarize.q))
        }))
        dimnames(B) <- dimnames(X)
    } else {
        B <- X
    }
    out <- list()
    for (b in seq_len(n.biclusters)) {
        support <- rowSums(B)
        if (max(support) < min.cell) {
            break
        }
        seed.gene <- which.max(support)
        cells <- which(B[seed.gene, ] == 1)
        genes <- seed.gene
        for (it in seq_len(20)) {
            genes.old <- genes
            cells.old <- cells
            gene.density <- rowSums(B[, cells, drop = FALSE]) / length(cells)
            genes <- which(gene.density >= consistency)
            if (length(genes) == 0) {
                break
            }
            cell.density <- colSums(B[genes, , drop = FALSE]) / length(genes)
            cells <- which(cell.density >= consistency)
            if (length(cells) == 0) {
                break
            }
            if (identical(genes, genes.old) && identical(cells, cells.old)) {
                break
            }
        }
        if (length(genes) < min.gene || length(cells) < min.cell) {
            # remove the seed gene's support so the search can move on
            B[seed.gene, ] <- 0
            next
        }
        density <- mean(B[genes, cells])
        out[[length(out) + 1]] <- list(genes = rownames(B)[genes],
                                       cells = colnames(B)[cells],
                                       score = density)
        B[genes, cells] <- 0
    }
    out
}

#' Simplified plaid model biclustering
#'
#' From-scratch one-layer-at-a-time plaid model (Lazzeroni & Owen, 2002;
#' update rules following Turner et al., 2005). Each layer models the
#' residual matrix as mu + alpha_i + beta_j on a gene x cell block;
#' memberships are updated by whether including a row/column reduces the
#' squared error, the layer effect is subtracted, and fitting continues on
#' the residuals.
#'
#' @param mat numeric genes x cells matrix (log scale recommended).
#' @param n.layers maximum number of layers (biclusters).
#' @param max.iter membership update iterations per layer.
#' @param min.gene,min.cell minimum layer dimensions.
#' @param seed random seed for layer initialization.
#' @return list of biclusters (genes, cells, score = layer sum of squares).
#' @examples
#' set.seed(1)
#' mat <- matrix(rnorm(600), 30, 20,
#'     dimnames = list(paste0("g", 1:30), paste0("c", 1:20)))
#' mat[1:10, 1:8] <- mat[1:10, 1:8] + 3
#' res <- BiclusterPlaid(mat, n.layers = 2)
#' @export
BiclusterPlaid <- function(mat, n.layers = 10, max.iter = 20, min.gene = 5,
                           min.cell = 5, seed = 1) {
    X <- as.matrix(mat)
    set.seed(seed)
    Z <- X - mean(X)
    out <- list()
    for (l in seq_len(n.layers)) {
        # initialize from the strongest residual cell
        top <- which(Z == max(Z), arr.ind = TRUE)[1, ]
        rho <- Z[, top[2]] > stats::quantile(Z[, top[2]], 0.75)
        kappa <- Z[top[1], ] > stats::quantile(Z[top[1], ], 0.75)
        for (it in seq_len(max.iter)) {
            rho.old <- rho
            kappa.old <- kappa
            if (sum(rho) == 0 || sum(kappa) == 0) {
                break
            }
            sub <- Z[rho, kappa, drop = FALSE]
            mu <- mean(sub)
            alpha <- rowMeans(sub) - mu
            beta <- colMeans(sub) - mu
            # update rho: keep rows where the layer model beats the null
            fit.gain <- vapply(seq_len(nrow(Z)), function(i) {
                zi <- Z[i, kappa]
                ai <- mean(zi) - mu
                sum(zi^2) - sum((zi - (mu + ai + beta))^2)
            }, numeric(1))
            rho <- fit.gain > 0
            if (sum(rho) == 0) {
                break
            }
            sub <- Z[rho, kappa, drop = FALSE]
            mu <- mean(sub)
            alpha <- rowMeans(sub) - mu
            fit.gain.c <- vapply(seq_len(ncol(Z)), function(j) {
                zj <- Z[rho, j]
                bj <- mean(zj) - mu
                sum(zj^2) - sum((zj - (mu + alpha + bj))^2)
            }, numeric(1))
            kappa <- fit.gain.c > 0
            if (identical(rho, rho.old) && identical(kappa, kappa.old)) {
                break
            }
        }
        if (sum(rho) < min.gene || sum(kappa) < min.cell) {
            break
        }
        sub <- Z[rho, kappa, drop = FALSE]
        mu <- mean(sub)
        alpha <- rowMeans(sub) - mu
        beta <- colMeans(sub) - mu
        theta <- mu + outer(alpha, beta, "+")
        layer.ss <- sum(theta^2)
        out[[length(out) + 1]] <- list(genes = rownames(X)[rho],
                                       cells = colnames(X)[kappa],
                                       score = layer.ss)
        Z[rho, kappa] <- Z[rho, kappa] - theta
    }
    out
}

## ---------------------------------------------------------------------------
## IRISFGM-level wrapper, summary and plotting
## ---------------------------------------------------------------------------

#' Run the multi-algorithm biclustering suite
#'
#' Runs several from-scratch biclustering algorithms (Cheng & Church, ISA,
#' Spectral, Bimax, Plaid) on the processed count matrix of an IRISFGM
#' object and stores all results, in a unified format, in
#' \code{object@BiCluster@Suite}. QUBIC2 results produced by
#' \code{\link{RunBicluster}} (the native C++ algorithm of this package)
#' are automatically included in the stored suite as method "QUBIC2" when
#' available.
#'
#' @param object an IRISFGM object with a processed count matrix
#'   (\code{\link{ProcessData}}).
#' @param methods character vector of methods to run, any of
#'   "CC", "ISA", "Spectral", "Bimax", "Plaid".
#' @param n.biclusters maximum number of biclusters per method.
#' @param min.gene,min.cell minimum bicluster dimensions.
#' @param seed random seed.
#' @return the IRISFGM object with \code{object@BiCluster@Suite} filled: a
#'   named list, one entry per method, each a list of biclusters
#'   (genes, cells, score) plus an attribute "runtime" in seconds.
#' @examples
#' data("example_object")
#' example_object <- ProcessData(example_object, normalization = "cpm")
#' example_object <- RunBiclusterSuite(example_object,
#'     methods = c("CC", "ISA"), n.biclusters = 5)
#' @export
RunBiclusterSuite <- function(object, methods = c("CC", "ISA", "Spectral", "Bimax", "Plaid"),
                              n.biclusters = 10, min.gene = 5, min.cell = 5, seed = 1) {
    if (is.null(object@Processed_count)) {
        stop("No processed counts found; please run ProcessData first.")
    }
    X <- as.matrix(object@Processed_count)
    X.log <- if (max(X) > 100) log1p(X) else X
    methods <- match.arg(methods, several.ok = TRUE)
    suite <- list()
    for (m in methods) {
        message("Running ", m, " biclustering ...")
        t0 <- proc.time()[["elapsed"]]
        res <- switch(m,
            CC = BiclusterCC(X.log, n.biclusters = n.biclusters,
                             min.gene = min.gene, min.cell = min.cell, seed = seed),
            ISA = BiclusterISA(X.log, min.gene = min.gene,
                               min.cell = min.cell, seed = seed),
            Spectral = BiclusterSpectral(X.log - min(X.log), seed = seed),
            Bimax = BiclusterBimax(X.log, n.biclusters = n.biclusters,
                                   min.gene = min.gene, min.cell = min.cell),
            Plaid = BiclusterPlaid(X.log, n.layers = n.biclusters,
                                   min.gene = min.gene, min.cell = min.cell, seed = seed))
        attr(res, "runtime") <- proc.time()[["elapsed"]] - t0
        message("  ", length(res), " biclusters (",
                round(attr(res, "runtime"), 2), " s)")
        suite[[m]] <- res
    }
    # fold in QUBIC2 results from RunBicluster, if the user has run it
    if (is.data.frame(object@BiCluster@CoReg_gene) &&
        nrow(object@BiCluster@CoReg_gene) > 0) {
        qres <- lapply(sort(unique(object@BiCluster@CoReg_gene$Condition)), function(i) {
            list(genes = as.character(
                     object@BiCluster@CoReg_gene$Gene[object@BiCluster@CoReg_gene$Condition == i]),
                 cells = as.character(
                     object@BiCluster@CoCond_cell$cell_name[object@BiCluster@CoCond_cell$Condition == i]),
                 score = NA_real_)
        })
        # runtime is recorded by RunBicluster; NA for results produced by
        # package versions that predate runtime tracking
        q.rt <- attr(object@BiCluster@CoReg_gene, "runtime")
        attr(qres, "runtime") <- if (is.null(q.rt)) NA_real_ else q.rt
        suite[["QUBIC2"]] <- qres
    }
    object@BiCluster@Suite <- suite
    object
}

#' Retrieve biclustering suite results
#'
#' @param object an IRISFGM object after \code{\link{RunBiclusterSuite}}.
#' @param method optional method name; if omitted the full named list is
#'   returned.
#' @return the stored suite list, or one method's bicluster list.
#' @examples
#' data("example_object")
#' example_object <- ProcessData(example_object, normalization = "cpm")
#' example_object <- RunBiclusterSuite(example_object, methods = "CC")
#' cc.res <- GetBiclusterSuite(example_object, "CC")
#' @export
GetBiclusterSuite <- function(object, method = NULL) {
    suite <- tryCatch(object@BiCluster@Suite, error = function(e) NULL)
    if (is.null(suite) || length(suite) == 0) {
        stop("No suite results found; please run RunBiclusterSuite first.")
    }
    if (is.null(method)) {
        return(suite)
    }
    if (!method %in% names(suite)) {
        stop("Method '", method, "' not found. Available: ",
             paste(names(suite), collapse = ", "))
    }
    suite[[method]]
}

# mean pairwise gene-gene Pearson correlation inside a bicluster
.bicluster.coherence <- function(X.log, genes, cells) {
    genes <- intersect(genes, rownames(X.log))
    cells <- intersect(cells, colnames(X.log))
    if (length(genes) < 2 || length(cells) < 3) {
        return(NA_real_)
    }
    sub <- X.log[genes, cells, drop = FALSE]
    sub <- sub[apply(sub, 1, stats::sd) > 0, , drop = FALSE]
    if (nrow(sub) < 2) {
        return(NA_real_)
    }
    cm <- suppressWarnings(stats::cor(t(sub)))
    mean(cm[upper.tri(cm)], na.rm = TRUE)
}

#' Summarize and compare biclustering methods
#'
#' Builds a comparison table across all methods stored by
#' \code{\link{RunBiclusterSuite}}: number of biclusters, mean number of
#' genes and cells, coverage, runtime, and mean within-bicluster gene-gene
#' correlation (co-expression coherence) as a method-agnostic quality score.
#'
#' @param object an IRISFGM object after \code{\link{RunBiclusterSuite}}.
#' @return a data.frame with one row per method.
#' @examples
#' data("example_object")
#' example_object <- ProcessData(example_object, normalization = "cpm")
#' example_object <- RunBiclusterSuite(example_object, methods = "CC")
#' SummarizeBiclusterSuite(example_object)
#' @export
SummarizeBiclusterSuite <- function(object) {
    suite <- GetBiclusterSuite(object)
    X <- as.matrix(object@Processed_count)
    X.log <- if (max(X) > 100) log1p(X) else X
    rows <- lapply(names(suite), function(m) {
        res <- suite[[m]]
        if (length(res) == 0) {
            return(data.frame(method = m, n_biclusters = 0, mean_genes = NA,
                              mean_cells = NA, gene_coverage = 0,
                              cell_coverage = 0, mean_coherence = NA,
                              runtime_s = attr(res, "runtime")))
        }
        ngene <- vapply(res, function(b) length(b$genes), numeric(1))
        ncell <- vapply(res, function(b) length(b$cells), numeric(1))
        coher <- vapply(res, function(b) {
            .bicluster.coherence(X.log, b$genes, b$cells)
        }, numeric(1))
        data.frame(method = m,
                   n_biclusters = length(res),
                   mean_genes = round(mean(ngene), 1),
                   mean_cells = round(mean(ncell), 1),
                   gene_coverage = round(length(unique(unlist(lapply(res, `[[`, "genes")))) / nrow(X), 3),
                   cell_coverage = round(length(unique(unlist(lapply(res, `[[`, "cells")))) / ncol(X), 3),
                   mean_coherence = round(mean(coher, na.rm = TRUE), 3),
                   runtime_s = round(attr(res, "runtime"), 2))
    })
    do.call(rbind, rows)
}

#' Heatmap of one bicluster from the suite
#'
#' Draws a pheatmap of the selected bicluster (block genes x all cells,
#' with block cells marked) so block coherence can be inspected visually.
#'
#' @param object an IRISFGM object after \code{\link{RunBiclusterSuite}}.
#' @param method method name stored in the suite.
#' @param N.bicluster index of the bicluster within that method.
#' @param show.all.cells if TRUE (default) plot all cells annotated by
#'   in/out of the bicluster; if FALSE plot only the block.
#' @return invisibly, the plotted matrix.
#' @examples
#' data("example_object")
#' example_object <- ProcessData(example_object, normalization = "cpm")
#' example_object <- RunBiclusterSuite(example_object, methods = "CC")
#' PlotBiclusterSuite(example_object, method = "CC", N.bicluster = 1)
#' @export
PlotBiclusterSuite <- function(object, method, N.bicluster = 1,
                               show.all.cells = TRUE) {
    res <- GetBiclusterSuite(object, method)
    if (N.bicluster > length(res)) {
        stop("Method ", method, " only has ", length(res), " biclusters.")
    }
    b <- res[[N.bicluster]]
    X <- as.matrix(object@Processed_count)
    X.log <- if (max(X) > 100) log1p(X) else X
    genes <- intersect(b$genes, rownames(X.log))
    if (show.all.cells) {
        in.block <- colnames(X.log) %in% b$cells
        ord <- order(!in.block)
        mat <- X.log[genes, ord, drop = FALSE]
        ann <- data.frame(row.names = colnames(mat),
                          bicluster = ifelse(in.block[ord], "in", "out"))
        pheatmap::pheatmap(mat, scale = "row", cluster_rows = FALSE,
                           cluster_cols = FALSE, show_colnames = FALSE,
                           show_rownames = nrow(mat) <= 60,
                           annotation_col = ann,
                           color = grDevices::colorRampPalette(
                               c("#2D80BD", "#DCEAF5", "#B0390C"))(100),
                           main = paste0(method, " bicluster ", N.bicluster,
                                         " (", length(genes), " genes x ",
                                         length(b$cells), " cells)"))
    } else {
        cells <- intersect(b$cells, colnames(X.log))
        mat <- X.log[genes, cells, drop = FALSE]
        pheatmap::pheatmap(mat, scale = "row", show_colnames = FALSE,
                           show_rownames = nrow(mat) <= 60,
                           color = grDevices::colorRampPalette(
                               c("#2D80BD", "#DCEAF5", "#B0390C"))(100),
                           main = paste0(method, " bicluster ", N.bicluster))
    }
    invisible(mat)
}
