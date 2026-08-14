#' @include generics.R
#' @include Classes.R
NULL

#' separateBic
#' separate biclusters 
#'
#' @param object Input IRIS-FGM object.
#'
#' @return It will reture a list for shoring gene and cell. 
#'
.separateBic <- function(object = NULL) {
    tmp.expression <- object@Processed_count
    bic.number <- length(unique(object@BiCluster@CoCond_cell$Condition))
    Bic <- c()
    Bic.name <- c()
    for (i in seq_len(bic.number)) {
        gene.name <- object@BiCluster@CoReg_gene$Gene[object@BiCluster@CoReg_gene$Condition == i]
        cell.name <- object@BiCluster@CoCond_cell$cell_name[object@BiCluster@CoCond_cell$Condition == i]
        tmp.Bic <- tmp.expression[gene.name, cell.name]
        Bic.name <- c(Bic.name, paste0("Bicluster", i))
        Bic <- c(Bic, list(tmp.Bic))
    }
    names(Bic) <- Bic.name
    return(Bic)
}



#' PlotNetwork
#' This function is to plot the network for selected biclusters to show the genes (or cells) overlapping relations.
#'
#' @param object Input IRIS-FGM object.
#' @param edge.by Should be "cell" or by "gene," indicating nodes label. The default value is by "gene."
#' @param lay.out Should be one type of layouts to show nodes' arrangement, including 'linear'(default), 'star', 'circle', 'gem', 'dh', 'graphopt', 'grid', 'mds', 
#' 'randomly', 'fr', 'kk', 'drl', 'lgl'.
#' @param N.bicluster Should be two integers indicating the number of two biclusters.
#'
#' @name PlotNetwork
#' @return It will generate a global network regarding overlapping genes or cells.
#' @importFrom igraph graph_from_adjacency_matrix layout_in_circle layout_with_fr layout_with_kk layout_on_grid layout_with_mds layout_randomly layout_as_star E V
#' @examples
#' data(example_object)
#' PlotNetwork(example_object,
#' N.bicluster =c(1:20))
globalVariables(c("name", "weight", "status","weight"))

# resolve a layout name to node coordinates using igraph's built-in layouts
.igraphLayout <- function(g, lay.out) {
    switch(lay.out,
           linear = ,
           circle = igraph::layout_in_circle(g),
           star = igraph::layout_as_star(g),
           grid = igraph::layout_on_grid(g),
           mds = igraph::layout_with_mds(g),
           randomly = igraph::layout_randomly(g),
           kk = igraph::layout_with_kk(g),
           igraph::layout_with_fr(g))
}

.plotnetwork <- function(object, edge.by = "gene", lay.out = "linear", N.bicluster = seq_len(20)) {
    Bic.list <- .separateBic(object)
    Bic.list.select <- Bic.list[N.bicluster]
    ntwork.adjacency.mtx <- matrix(seq_len((length(N.bicluster) * length(N.bicluster))),
                                   nrow = length(N.bicluster))
    rownames(ntwork.adjacency.mtx) <- colnames(ntwork.adjacency.mtx) <- names(Bic.list.select)
    for (i in seq_len(nrow(ntwork.adjacency.mtx))) {
        for (j in seq_len(ncol(ntwork.adjacency.mtx))) {
            tmp.block.1 <- Bic.list.select[[rownames(ntwork.adjacency.mtx)[i]]]
            tmp.block.2 <- Bic.list.select[[colnames(ntwork.adjacency.mtx)[j]]]
            if (edge.by == "gene") {
                n.intersect <- length(intersect(rownames(tmp.block.1), rownames(tmp.block.2)))
                n.intersect.proportion <- n.intersect/length(union(rownames(tmp.block.1), 
                                                                   rownames(tmp.block.2)))
            } else if (edge.by == "cell") {
                n.intersect <- length(intersect(colnames(tmp.block.1), 
                                                colnames(tmp.block.2)))
                n.intersect.proportion <- n.intersect/length(union(colnames(tmp.block.1), 
                                                                   colnames(tmp.block.2)))
            } else {
                stop(paste("Please select 'gene' or 'cell' to edge.by parameter"))
            }
            ntwork.adjacency.mtx[i, j] <- n.intersect.proportion
        }
    }
    edge.list <- graph_from_adjacency_matrix(adjmatrix = ntwork.adjacency.mtx, 
                                             mode = "undirected", 
                                             weighted = TRUE, 
                                             diag = FALSE)
    w <- igraph::E(edge.list)$weight
    edge.width <- if (length(w) > 0 && max(w) > min(w)) {
        0.5 + 1.5 * (w - min(w)) / (max(w) - min(w))
    } else {
        rep(1, length(w))
    }
    coords <- .igraphLayout(edge.list, lay.out)
    graphics::plot(edge.list,
                   layout = coords,
                   vertex.size = 8,
                   vertex.color = "gray50",
                   vertex.frame.color = NA,
                   vertex.label = rownames(ntwork.adjacency.mtx),
                   vertex.label.color = "black",
                   vertex.label.cex = 0.8,
                   vertex.label.dist = 1.2,
                   edge.width = edge.width,
                   edge.color = grDevices::adjustcolor("orange", alpha.f = 0.8),
                   main = paste0("Bicluster overlap by ", edge.by))
}


#' @rdname PlotNetwork
#' @export
#'
setMethod("PlotNetwork", "IRISFGM", .plotnetwork)



#' GenerateNetObject
#' Generate Net Object for the network use.
#'
#' @param object Input IRIS-FGM object.
#'
#' @param N.bicluster Should be two integers indicating the number of two biclusters.
#' @param method Should be a statistical method to calculate edge weight based on expression data. It can be either "Spearman" (default) or "Pearson."
#' @return get generateNetObject
.generateNetObject <- function(object, N.bicluster = c(1, 5), method = "spearman") {
    groups <- N.bicluster
    tmp.data <- object@Processed_count
    if (length(N.bicluster) < 1) {
        stop("please choose number of biclusters")
    }
    rownamelist <- list()
    colnamelist <- list()
    for (i in seq_along(N.bicluster)) {
        idx <- i
        rownamelist[[paste0("Bicluster_", N.bicluster[idx])]] <- object@BiCluster@CoReg_gene$Gene[object@BiCluster@CoReg_gene$Condition == N.bicluster[idx]]
        colnamelist[[paste0("Bicluster_", N.bicluster[idx])]] <- object@BiCluster@CoCond_cell$cell_name[object@BiCluster@CoCond_cell$Condition == N.bicluster[idx]]
    }
    allrownames <- Reduce(union, rownamelist)
    allcolnames <- Reduce(union, colnamelist)
    un <- tmp.data[allrownames, allcolnames]
    rowidlist <- list()
    index <- paste0("Bicluster_", N.bicluster)
    # Bic.list <- .separateBic(object) bics <- Bic.list
    if (length(groups) > 2) 
        stop("length(group) > 2")
    if (length(groups) == 1) {
        rowidlist[[index[[1]]]] <- match(rownamelist[[index[[1]]]], rownames(un))
    } else if (length(groups) == 2) {
        rowidlist[[paste0(index[[1]], " & ", index[[2]])]] <- match(intersect(rownamelist[[index[[1]]]], rownamelist[[index[[2]]]]), rownames(un))
        rowidlist[[index[[1]]]] <- match(setdiff(rownamelist[[index[[1]]]], rownamelist[[index[[2]]]]), rownames(un))
        rowidlist[[index[[2]]]] <- match(setdiff(rownamelist[[index[[2]]]], rownamelist[[index[[1]]]]), rownames(un))
        rowidlist[["Others"]] <- match(setdiff(allrownames, union(rownamelist[[index[[1]]]], rownamelist[[index[[2]]]])), rownames(un))
    }
    cort <- stats::cor(t(un), method = method)
    return(list(cort, rowidlist))
}


#' @title PlotModuleNetwork
#' @description This function will visualize co-expression gene network based on selected two biclusters. 
#' The nodes represent the gene module network from the selected bicluster. 
#' The size of the nodes indicates the degree of presence.
#'  The thickness of edges indicates the value of the correlation coefficient.
#'
#' @param object Input IRIS-FGM object.
#' @param method Should be a statistical method to calculate edge weight based on expression data. It can be either "Spearman" (default) or "Pearson."
#' @param cutoff.neg Should be a cutoff to show a negative correlation between two nodes (default: -0.8).
#' @param cutoff.pos Should be a cutoff to show a positive correlation between two nodes (default: 0.8).
#' @param layout Should be one type of layouts to show nodes' arrangement, including 'linear', 'star', 'circle'(default), 'gem', 'dh', 'graphopt', 'grid', 'mds', 
#' 'randomly', 'fr', 'kk', 'drl', 'lgl'.
#' @param node.label Should be logic to show the nodes' label (default: TRUE).
#' @param node.label.cex Should be a number to control the label size.
#' @param N.bicluster Should be the two numbers of biclsuters.
#' @param node.col Should a color name (or color code) for nodes
#'
#' @importFrom igraph graph_from_adjacency_matrix degree vertex.attributes edge.attributes vertex.attributes<- edge.attributes<-
#' @return It will generate co-expression network based on selected bicluster (can be one or multiple.)
#' @name PlotModuleNetwork
#'
#' @examples 
#' data("example_object")
#' PlotModuleNetwork(object = example_object, 
#' method = "spearman", 
#' node.col = "black",
#' N.bicluster = c(1, 5),
#' cutoff.neg = -0.8, 
#' cutoff.pos = 0.8, 
#' layout = "circle", 
#' node.label = TRUE, 
#' node.label.cex = 1) 
#' 
.plotmodulenetwork <- function(object = NULL, 
                               method = "spearman",
                               node.col = "orange",
                               N.bicluster = c(1, 5),
                               cutoff.neg = -0.8, 
                               cutoff.pos = 0.8, 
                               layout = "circle", 
                               node.label = TRUE, 
                               node.label.cex = 1) 
{
    my.list <- .generateNetObject(object = object, N.bicluster = N.bicluster, method = method)
    cort <- my.list[[1]]
    my.adjacency <- ifelse(cort < cutoff.neg | cort > cutoff.pos, cort, 0)
    g <- graph_from_adjacency_matrix(my.adjacency, weighted = TRUE, diag = FALSE, mode = "undirected")
    if (length(N.bicluster) > 1) {
        vertex.attributes(g)$Bicluster <- c(rep(names(my.list[[2]][1]), length(my.list[[2]][[1]])), rep(names(my.list[[2]][2]), length(my.list[[2]][[2]])), 
                                            rep(names(my.list[[2]][3]), length(my.list[[2]][[3]])), rep(names(my.list[[2]][4]), length(my.list[[2]][[4]])))
    }
    if (length(N.bicluster) == 1) {
        vertex.attributes(g)$Bicluster <- rep(names(my.list[[2]][1]), length(my.list[[2]][[1]]))
    }
    edge.attributes(g)$status <- ifelse(edge.attributes(g)$weight < 0, "negative", "positive")
    deg <- degree(g)
    node.size <- if (max(deg) > min(deg)) {
        4 + 8 * (deg - min(deg)) / (max(deg) - min(deg))
    } else {
        rep(6, length(deg))
    }
    w <- abs(igraph::E(g)$weight)
    edge.width <- if (length(w) > 0 && max(w) > min(w)) {
        0.5 + 1.5 * (w - min(w)) / (max(w) - min(w))
    } else {
        rep(1, length(w))
    }
    edge.col <- ifelse(igraph::E(g)$status == "negative", "#2D80BD", "#B0390C")
    coords <- .igraphLayout(g, layout)
    graphics::plot(g,
                   layout = coords,
                   vertex.size = node.size,
                   vertex.color = node.col,
                   vertex.frame.color = NA,
                   vertex.label = if (node.label) igraph::V(g)$name else NA,
                   vertex.label.cex = 0.6 * node.label.cex,
                   vertex.label.color = "black",
                   vertex.label.dist = 0.8,
                   edge.width = edge.width,
                   edge.color = edge.col,
                   main = paste0("Co-expression module network (bicluster ",
                                 paste(N.bicluster, collapse = " & "), ")"))
    graphics::legend("bottomright",
                     legend = c("positive", "negative"),
                     col = c("#B0390C", "#2D80BD"), lwd = 2, bty = "n")
}


#' @rdname PlotModuleNetwork
#' @export
#'
setMethod("PlotModuleNetwork", "IRISFGM", .plotmodulenetwork)



