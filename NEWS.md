# 2.0.0 - 08/14/2026

## New features
  + From-scratch multi-algorithm biclustering suite (`R/BiclusterSuite.R`), implemented in pure base R with no new dependencies:
    - `BiclusterCC()` — Cheng & Church (2000) delta-biclusters (mean squared residue)
    - `BiclusterISA()` — Iterative Signature Algorithm (Bergmann et al., 2003)
    - `BiclusterSpectral()` — SVD-based checkerboard biclustering (Kluger et al., 2003)
    - `BiclusterBimax()` — inclusion-maximal dense binary submatrices (Prelic et al., 2006 style)
    - `BiclusterPlaid()` — simplified plaid model layers (Lazzeroni & Owen, 2002)
  + Unified object-level interface: `RunBiclusterSuite()`, `GetBiclusterSuite()`, `SummarizeBiclusterSuite()` (cross-method comparison table incl. native QUBIC2 results), `PlotBiclusterSuite()`.
  + New runnable demo: `demo/scRNAseq_biclustering.R` — full single-cell RNA-seq pipeline (QC, CPM, LTMG, QUBIC2, multi-algorithm suite, MCL/Seurat clustering, UMAP, markers).

## Bug fixes
  + Fixed a segfault in the native QUBIC2 C++ code: file paths longer than 64 characters overflowed fixed-size buffers (`Prog_options::FN/BN`, `stream_nm`, `open()`), corrupting the heap. Paths now use a dedicated 2048-byte buffer with an explicit length check, and gene/condition labels are copied with bounded `strncpy`.
  + Fixed `RunDimensionReduction()` for Seurat >= 5: `ScaleData()` now scales the counts layer explicitly and the `data` layer is restored to counts (Seurat v3 semantics) so `FindAllMarkers()` works.
  + `MCL()` cell clustering: the modal cluster number is now taken over informative (>= 2 cluster) runs only, and the inflation grid was made denser/wider.
  + Replaced the deprecated `giveCsparse` argument (`Matrix::sparseMatrix`) with `repr`, and `igraph::graph.data.frame` with `graph_from_data_frame`.
  + Removed the obsolete `Rcpp:::LdFlags()` from `src/Makevars`; C++ standard bumped to C++17.

## Dependency reduction (from-scratch re-implementations, base R only)
  + `MarkovCluster()` replaces `MCL::mcl`; `SpectralCluster()` replaces `anocva::spectralClustering`; `Intersect2Gaussians()` replaces `AdaptGauss::Intersect2Mixtures`; `WilcoxDE()` replaces the hard `DEsingle` dependency in `FindMarker()` (DEsingle still usable via `method = "DEsingle"` if installed); `QualitativeColors()` replaces `colorspace`/`Polychrome` palettes; `ArrangePlots()` (grid) replaces `ggpubr::ggarrange`; network plots use base igraph plotting instead of `ggraph`.
  + Moved optional heavy dependencies to Suggests with runtime checks: `clusterProfiler`, `org.Hs.eg.db`, `org.Mm.eg.db`, `DEsingle`, `DrImpute`, `scran`, `scater`, `SingleCellExperiment`, `hdf5r`.
  + Imports reduced from 30 packages to 14 (Rcpp, RColorBrewer, ggplot2, pheatmap, Matrix, Seurat, igraph, mixtools, and base/recommended packages).

# 0.99.8 - 02/19/2021
  + Submitted to Bioconductor
