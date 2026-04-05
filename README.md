# SepCofromBulk
This script can separate individual expression profile from co-culture bulk RNA-seq data.

Gene expression data were obtained from RNA-seq experiments across three conditions: cell type A monoculture (3 replicates), cell type B monoculture (3 replicates), and A+B co-culture (3 replicates). Marker genes were selected based on differential expression between monocultures (|logFC| > 1, adj.P.Val < 0.01). Cell type proportions in co-culture samples were estimated via non-negative least squares (NNLS) regression using the nnls package. Separated expression profiles for each cell type were recovered through linear regression using the estimated proportions as predictors.

Differential expression analysis for co-culture interaction effects was performed using limma with a design matrix including proportion of cell type A, co-culture status, and their interaction term. Genes with |logFC| > 1 and P.Value < 0.05 were considered significant. Visualization included stacked bar plots for proportions, volcano plots, and heatmaps of interaction-specific genes.

> Note: Due to inherent limitations of the NNLS algorithm and the constraints of bulk RNA-seq data from co-cultures (which measure mixed but not cell type-resolved signals), these computational deconvolution results should be interpreted with caution. Experimental validation (e.g., qPCR, flow cytometry, or single-cell RNA-seq) is strongly recommended to confirm key findings.
