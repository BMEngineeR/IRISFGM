#' @include generics.R
#' @include Classes.R
NULL

#' Check that the optional pathway-enrichment stack is installed
#'
#' Pathway enrichment relies on the optional packages clusterProfiler and
#' the org.Hs.eg.db / org.Mm.eg.db annotation databases (Suggests, not
#' Imports, to keep the core dependency footprint small).
#' @param species "human" or "mouse"
#' @return invisibly TRUE, or stops with an installation hint
.checkEnrichDeps <- function(species = "human") {
    orgdb <- if (grepl("mouse", species, ignore.case = TRUE)) "org.Mm.eg.db" else "org.Hs.eg.db"
    missing <- c("clusterProfiler", orgdb)[!vapply(c("clusterProfiler", orgdb),
                                                   requireNamespace, logical(1),
                                                   quietly = TRUE)]
    if (length(missing) > 0) {
        stop("Pathway enrichment requires the optional package(s): ",
             paste(missing, collapse = ", "),
             ". Install via BiocManager::install(c(",
             paste0("'", missing, "'", collapse = ", "), ")).")
    }
    invisible(TRUE)
}

.getOrgDb <- function(species) {
    if (grepl("mouse", species, ignore.case = TRUE)) {
        getExportedValue("org.Mm.eg.db", "org.Mm.eg.db")
    } else {
        getExportedValue("org.Hs.eg.db", "org.Hs.eg.db")
    }
}

#' RunGO
#' RunGO
#' @param genes.use Provide gene list
#' @param species which species is in the provided gene list
#'
#' @return GO pathway enrichment analysis
.RunGO <- function(genes.use = NULL, species = "mouse") {
    .checkEnrichDeps(species)
    pathway <- invisible(suppressMessages(clusterProfiler::enrichGO(gene = genes.use, OrgDb = .getOrgDb(species), ont = "ALL", keyType = "SYMBOL", pAdjustMethod = "BH",
                                                                    pvalueCutoff = 0.05, qvalueCutoff = 0.05)))
    return(pathway)
}

#' convert ID
#' convert ID
#' @param genes.use Provide gene list
#' @param species which species is in the provided gene list 
#'
#' @return converted ID
.IDConvert <- function(genes.use = NULL, species = NULL) {
    .checkEnrichDeps(species)
    gene.convert <- clusterProfiler::bitr(genes.use, fromType = "SYMBOL", toType = c("ENSEMBL", "ENTREZID"), OrgDb = .getOrgDb(species))
    return(gene.convert)
}

#' RunKEGG
#' RunKEGG
#' @param genes.use Provide gene list
#' @param species which species is in the provided gene list
#'
#' @return KEGG results
#'
.RunKEGG <- function(genes.use = NULL, species = "mouse") {
    .checkEnrichDeps(species)
    organism <- if (grepl("mouse", species, ignore.case = TRUE)) "mmu" else "hsa"
    pathway <- invisible(suppressMessages(clusterProfiler::enrichKEGG(gene = genes.use, organism = organism, keyType = "kegg", pAdjustMethod = "BH",
                                                                      pvalueCutoff = 0.05, qvalueCutoff = 0.05)))
    return(pathway)
}
#' Functional enrichment analysis
#' 
#' This function will perform enrichment analysis based on a gene module or identified differentially expressed genes (DEG).
#' This function is also depended on clusterProfiler, AnnotationDbi, org.Mm.eg.db, and org.Hs.eg.db package.
#'
#' @param object Input IRIS-FGM object
#'
#' @param N.bicluster Select the numebr of bicluster to perform this function.
#' @param selected.gene.cutoff Set up a statistical significance cutoff for all identified DEGs.
#' @param species You can choose either 'Human' or 'Mouse'
#' @param database You can choose either 'GO' or 'KEGG' database
#' @param genes.source You can choose a gene list source, either 'CTS' or 'Bicluster.' 'CTS' means from cell-type-specific DEGs, 
#' and 'Bicluster means using gene module from the selected bicluster.'
#'
#' @name RunPathway
#' @return It will reture a function enrichment analysis.
#' @examples 
#' 
#' # To rum this function based on the gene module from an identified bicluster use: 
#' data("example_object")
#' # due to execute time for this function, please use the function below
#' \donttest{
#' object <- RunPathway(object = example_object, 
#'  N.bicluster = 4, 
#'  selected.gene.cutoff = 0.05,
#'  species = 'Human', database = 'GO', genes.source = 'Bicluster')
#' }

.runPathway <- function(object = NULL, 
                        N.bicluster = c(10, 11, 12, 13), 
                        selected.gene.cutoff = 0.05, 
                        species = "Human", 
                        database = "GO", 
                        genes.source = c("CTS", 
                                         "Bicluster")) {
    
    if (genes.source == "CTS") {
        tmp.table <- as.data.frame(object@LTMG@MarkerGene)
        genes.use.LTMG <- rownames(tmp.table)[tmp.table$pvalue.adj.FDR < selected.gene.cutoff]
        if (database == "GO") {
            pathway <- .RunGO(genes.use = genes.use.LTMG, species = species)
        } else if (database == "KEGG") {
            ID.covert <- .IDConvert(genes.use.LTMG, species = species)
            pathway <- .RunKEGG(genes.use = ID.covert$ENTREZID, species = species)
        }
        object@LTMG@Pathway <- pathway
    } else if (genes.source == "Bicluster") {
        if (length(N.bicluster) < 1) {
            stop("please choose number of biclusters")
        }
        rownamelist <- list()
        for (i in seq_along(N.bicluster)) {
            idx <- i
            rownamelist[[paste0("Bicluster_", N.bicluster[idx])]] <- object@BiCluster@CoReg_gene$Gene[object@BiCluster@CoReg_gene$Condition == N.bicluster[idx]]
        }
        allrownames <- Reduce(union, rownamelist)
        genes.use.module <- allrownames
        # run on Bicluster marker gene
        if (is.null(object@BiCluster@MarkerGene)) {
            message("There is no gene in MarkerGene slot.
                                                     \n Ignore pathway analysis based on marker gene derived from MC defined cell type. ")
            genes.use.MC <- NULL
        } else {
            tmp.table <- object@BiCluster@MarkerGene
            genes.use.MC <- rownames(tmp.table)[tmp.table$pvalue.adj.FDR < selected.gene.cutoff]
        }
        gene.list <- c(genes.use.module = list(genes.use.module), genes.use.MC = list(genes.use.MC))
        if (database == "GO") {
            pathway <- lapply(gene.list, function(x) .RunGO(genes.use = x, species = species))
        } else if (database == "KEGG") {
            ID.covert <- lapply(gene.list, function(x) .IDConvert(genes.use = x, species = species))
            pathway <- lapply(ID.covert, function(x) .RunKEGG(genes.use = x$ENTREZID, species = species))
        }
        object@BiCluster@PathwayFromModule <- pathway$genes.use.module
        if (is.null(genes.use.MC)) {
            message("not find MC based marker genes, ignore pathway enrichment.......")
        } else {
            object@BiCluster@PathwayFromMC <- pathway$genes.use.MC
        }
    }
    
    return(object)
    
}

#' @rdname RunPathway
#' @export
setMethod("RunPathway", "IRISFGM", .runPathway)


#' DotPlotPathway
#'
#' Plot dotplot for enrichment pathway
#' @param object Input IRIS-FGM object
#' @param genes.source Decide the plot source either "CTS", 
#' "MC" or "Bicluster." "CTS" means DEGs from DEsingle label, 
#' "MC" means DEGs from MC label, and "Bicluster" means using gene module from the selected bicluster.
#' @param showCategory Show this number of pathway results.
#'
#' @return This function will generate dot plot for pathway enrichment results.
#' @name DotPlotPathway
#' @examples 
#' data("example_object")
#' DotPlotPathway(example_object, genes.source = "module" )
#' 
.dotPlotPathway <- function(object = NULL, genes.source = c("CTS", "MC", "Bicluster"),showCategory= 20) {
    object_tmp <- object 
    if(length(genes.source) > 1){
        stop(paste0("\nPlease select one gene source from CTS, MC, and Bicluster."))
    }
    if (genes.source == "CTS") {
        if(is.null(object_tmp@LTMG@Pathway)){
            stop("please run RunPathway and set genes.source as 'CTS'")
        }
        print(clusterProfiler::dotplot(object_tmp@LTMG@Pathway, showCategory = 20))
    }
    if (genes.source == "MC") {
        if(is.null(object_tmp@BiCluster@PathwayFromMC)){
            stop("please run RunPathway and set genes.source as 'Bicluster'")
        }
        print(clusterProfiler::dotplot(object_tmp@BiCluster@PathwayFromMC, showCategory = 20))
    }
    if (genes.source == "Bicluster") {
        if(is.null(object_tmp@BiCluster@PathwayFromModule)){
            stop("please run RunPathway and set genes.source as 'Bicluster'")
        }
        print(clusterProfiler::dotplot(object_tmp@BiCluster@PathwayFromModule, showCategory = 20))
    }
}

#' @rdname DotPlotPathway
#' @export
setMethod("DotPlotPathway", "IRISFGM", .dotPlotPathway)
