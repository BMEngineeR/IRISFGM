## ---------------------------------------------------------------------------
## IRIS-FGM v2.0 demo: single-cell RNA-seq biclustering with multiple
## algorithms.
##
## Data: the bundled example_object (human early-embryo scRNA-seq subset,
## 970 genes x 90 cells, Yan et al.).
##
## Pipeline:
##   1. build an IRISFGM object from raw counts and add meta information
##   2. normalize (CPM, no external dependency)
##   3. LTMG modeling of gene regulatory signals
##   4. QUBIC2 biclustering (native C++) on the LTMG discretized signal
##   5. from-scratch multi-algorithm suite: CC, ISA, Spectral, Bimax, Plaid
##   6. cross-method comparison table and heatmaps
##   7. cell clustering (MCL on the bicluster graph + Seurat on LTMG),
##      UMAP, and marker genes
##
## Note: QUBIC2 writes temporary files (tmp_expression.txt*) into the
## current working directory, so run this demo from a writable directory.
## ---------------------------------------------------------------------------

library(IRISFGM)

out.dir <- file.path(getwd(), "demo_output")
dir.create(out.dir, showWarnings = FALSE)

## 1. object creation -------------------------------------------------------
data("example_object")
raw.counts <- example_object@Raw_count
meta.orig <- getMeta(example_object)
object <- CreateIRISFGMObject(raw.counts)
object <- AddMeta(object, meta.info = data.frame(
    row.names = colnames(raw.counts),
    Cluster = meta.orig[colnames(raw.counts), "Cluster"]))

pdf(file.path(out.dir, "01_qc_meta.pdf"), width = 8, height = 4)
PlotMeta(object)
dev.off()

## 2. normalization (CPM, dependency-free) ----------------------------------
object <- ProcessData(object, normalization = "cpm")

## 3. LTMG modeling ---------------------------------------------------------
set.seed(1)
object <- RunLTMG(object, Gene_use = "500")
object <- CalBinaryMultiSignal(object)

## 4. QUBIC2 biclustering on the LTMG signal --------------------------------
object <- RunBicluster(object,
                       DiscretizationModel = "LTMG",
                       OpenDual = FALSE,
                       NumBlockOutput = 100,
                       BlockOverlap = 0.7,
                       BlockCellMin = 15)
cat("QUBIC2 found", length(unique(object@BiCluster@CoReg_gene$Condition)),
    "gene modules /", length(unique(object@BiCluster@CoCond_cell$Condition)),
    "cell blocks\n")

## 5. from-scratch multi-algorithm biclustering suite -----------------------
object <- RunBiclusterSuite(object,
                            methods = c("CC", "ISA", "Spectral", "Bimax", "Plaid"),
                            n.biclusters = 10)

## 6. cross-method comparison -----------------------------------------------
suite.summary <- SummarizeBiclusterSuite(object)
print(suite.summary)
write.csv(suite.summary, file.path(out.dir, "02_bicluster_method_comparison.csv"),
          row.names = FALSE)

pdf(file.path(out.dir, "03_suite_heatmaps.pdf"), width = 7, height = 6)
for (m in setdiff(names(GetBiclusterSuite(object)), "QUBIC2")) {
    if (length(GetBiclusterSuite(object, m)) > 0) {
        PlotBiclusterSuite(object, method = m, N.bicluster = 1)
    }
}
dev.off()

pdf(file.path(out.dir, "04_qubic2_heatmap.pdf"), width = 7, height = 6)
PlotHeatmap(object, N.bicluster = c(1, 2), show.annotation = TRUE,
            show.clusters = TRUE)
dev.off()

pdf(file.path(out.dir, "05_bicluster_network.pdf"), width = 7, height = 7)
n.found <- length(unique(object@BiCluster@CoReg_gene$Condition))
PlotNetwork(object, N.bicluster = seq_len(min(10, n.found)))
dev.off()

## 7. cell clustering, UMAP and markers -------------------------------------
object <- FindClassBasedOnMC(object)          # MCL on the bicluster graph
object <- RunDimensionReduction(object, mat.source = "LTMG",
                                reduction = "umap", dims = 1:10,
                                perplexity = 15, seed = 1)
object <- RunClassification(object, dims = 1:10, k.param = 20,
                            resolution = 0.6, algorithm = 1)

pdf(file.path(out.dir, "06_umap.pdf"), width = 10, height = 4)
PlotDimension(object, reduction = "umap", pt_size = 1, idents = "MC_Label")
PlotDimension(object, reduction = "umap", pt_size = 1, idents = "Seurat_r_0.6_k_20")
dev.off()

markers <- FindGlobalMarkers(object, idents = "Seurat_r_0.6_k_20")
write.csv(markers, file.path(out.dir, "07_global_markers.csv"), row.names = FALSE)

pdf(file.path(out.dir, "08_marker_heatmap.pdf"), width = 7, height = 8)
PlotMarkerHeatmap(Globalmarkers = markers, object = object,
                  idents = "Seurat_r_0.6_k_20", top.gene = 20)
dev.off()

cat("\nDemo finished. Results in", out.dir, "\n")
