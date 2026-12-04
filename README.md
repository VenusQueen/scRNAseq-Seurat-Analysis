# Single-cell RNA-seq analysis with Seurat

**Tasnim Ansari | M.S. Bioinformatics & Computational Biology, University of Maryland**

BIOI611 coursework-derived portfolio documenting analysis of a filtered 10x PBMC gene-expression matrix on the UMD Zaratan cluster. Based on the recorded outputs of the final reviewed Homework 5 notebook. The original course notebook, instructor materials, shared input matrix, per-cell records and internal HPC paths are not redistributed. The R scripts are newly written portable supplementary adaptations.

## Recorded historical results

| Metric | Value |
|---|---:|
| Cells after Seurat object creation | 4,884 |
| Features | 24,785 |
| Cells after QC | 4,559 |
| Cells removed | 325 |
| Cells retained | 93.35% |
| Variable features requested | 2,000 |
| PCs selected by historical heuristic | 41 |
| Louvain clustering resolution | 0.2 |
| Communities | 13 |
| Reported maximum modularity | 0.9573 |

These values were transcribed from stored notebook outputs, not a fresh run. See [cluster counts](reports/historical_clusters.csv) and [summary](reports/historical_summary.csv).

## Workflow

- Read sparse Cell Ranger HDF5 counts and create a Seurat object (min.cells=3, min.features=200).
- Examine cell-level gene count, UMI count and mitochondrial fraction; calculate median/MAD thresholds.
- Log-normalize counts, select variable features, scale, run PCA, build nearest-neighbor graph, perform clustering and UMAP.
- Explore marker expression, differential expression and reference-based SingleR labels using Human Primary Cell Atlas and Blueprint/ENCODE references.

## Historical marker interpretation

The notebook reports the following proposed annotations based on paired marker evidence, not independently established ground truth:

| Cluster | Proposed identity | Marker pair |
|---|---|---|
| 2 | NK cells | GNLY, NKG7 |
| 7 | FCGR3A+ monocytes | FCGR3A, MS4A7 |
| 11 | Dendritic cells | FCER1A, CST3 |

The cluster 5 versus clusters 0 and 3 comparison reported CST7 avg_log2FC 8.519445, detection fractions 0.946 and 0.010. CST7 was not specific to cluster 5. The remaining inherited labels require independent confirmation. SingleR reference-based predictions were also recorded, but agreement with the manual labels was not quantified. Cluster-level marker tests are exploratory; they do not establish donor-level differential expression.

## Methodological audit

The historical filter compared nFeature_RNA against an nCount_RNA lower threshold (-1224), a mismatch in units. The actual observed nFeature lower threshold was 583.5; upper was 5243.5; mitochondrial upper threshold was 8.447837%. The original PCA heuristic normalized PC standard deviations rather than their squares, so its percentages are not explained-variance proportions. The portable script defaults to correcting both issues. Its legacy option preserves those two historical formulas for comparison, not guaranteed exact replication (seeds and environment may differ). Neither corrected nor legacy full reruns have been performed for this repository. The original environment reported a Matrix/SeuratObject ABI-version warning; a compatible environment should be used for a new run.

## Reproduce the supplementary workflow

R with Seurat and ggplot2 installed; run from the repository root with a permitted human gene-expression 10x HDF5 input:

```bash
Rscript tests/test_qc.R
Rscript R/run_seurat.R /path/to/filtered_feature_bc_matrix.h5 results/corrected corrected
Rscript R/run_seurat.R /path/to/filtered_feature_bc_matrix.h5 results/legacy legacy
```

The script produces summary and QC tables, cluster counts, UMAP, a marker dot plot, RDS and session information. Reference-based annotation and differential-expression analyses are documented historical work, not implemented in this portable script. The original notebook recorded R 4.5.3, Seurat 5.5.1, SeuratObject 5.4.0, SingleR 2.12.0 and celldex 1.20.0. No complete dependency lockfile is available. The CI workflow checks the base-R QC and PCA helper assertions only; it does not run Seurat on the original data.

Course source: UMD BIOI611 lab materials, [Bix4UMD/BIOI611_lab](https://github.com/Bix4UMD/BIOI611_lab). Methods reference: [Seurat](https://satijalab.org/seurat/).

[Academic portfolio](https://venusqueen.github.io/projects.html#academic-projects) · [Python Scanpy companion project](https://github.com/VenusQueen/scRNAseq-PBMC3k-Analysis)
