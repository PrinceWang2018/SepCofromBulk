# Load expression data
exp <- read.table("./expression_data.txt", header = TRUE)
rownames(exp) <- exp$gene_name
exp <- exp[, -1]

# Define sample groups
expr_A_mono <- exp[, 7:9]   # Cell type A monoculture
expr_B_mono <- exp[, 10:12] # Cell type B monoculture
expr_mix <- exp[, 22:24]    # Co-culture samples

# Calculate mean expression for reference
E_A <- rowMeans(expr_A_mono)
E_B <- rowMeans(expr_B_mono)

ref_mat <- cbind(A = E_A, B = E_B)

# Differential expression between monocultures
library(limma)

design <- model.matrix(~ factor(c(rep("A", 3), rep("B", 3))))
expr_AB <- cbind(expr_A_mono, expr_B_mono)

fit <- lmFit(expr_AB, design)
fit <- eBayes(fit)
tt <- topTable(fit, coef = 2, number = Inf)

# Select marker genes
markers <- rownames(tt)[which(abs(tt$logFC) > 1 & tt$adj.P.Val < 0.01)]

ref_mat_sub <- ref_mat[markers, ]
expr_mix_sub <- expr_mix[markers, ]

# Non-negative least squares for deconvolution
library(nnls)

props <- matrix(NA, ncol = ncol(expr_mix_sub), nrow = 2,
                dimnames = list(c("A", "B"), colnames(expr_mix_sub)))

for (i in seq_len(ncol(expr_mix_sub))) {
  y <- expr_mix_sub[, i]
  fit_i <- nnls(ref_mat_sub, y)
  w <- coef(fit_i)
  w <- w / sum(w)
  props[, i] <- w
}

# Visualization of proportions
library(ggplot2)
library(reshape2)

df <- as.data.frame(props)
df$CellType <- rownames(df)

df_m <- melt(df, id.vars = "CellType",
             variable.name = "Sample",
             value.name = "Proportion")

pdf("proportion_stacked_barplot.pdf", width = 5, height = 4)

ggplot(df_m, aes(x = Sample, y = Proportion, fill = CellType)) +
  geom_bar(stat = "identity") +
  scale_fill_manual(values = c("A" = "#E64B35", "B" = "#4DBBD5")) +
  theme_bw() +
  labs(title = "Cell-type proportions (NNLS)",
       y = "Proportion",
       x = "")

dev.off()

# Estimate separated expression using linear regression
expr_mix <- as.matrix(expr_mix)
pA <- props["A", ]
pB <- 1 - pA

E_A_co <- numeric(nrow(expr_mix))
E_B_co <- numeric(nrow(expr_mix))

for (g in seq_len(nrow(expr_mix))) {
  y <- expr_mix[g, ]
  X <- cbind(pA, pB)
  fit <- lm(y ~ X - 1)
  coef_g <- coef(fit)
  E_A_co[g] <- coef_g[1]
  E_B_co[g] <- coef_g[2]
}

names(E_A_co) <- rownames(expr_mix)
names(E_B_co) <- rownames(expr_mix)

E_A_co_exp <- as.data.frame(E_A_co)
E_B_co_exp <- as.data.frame(E_B_co)

write.table(E_A_co_exp, "./coculture_separated_A_avg_expression.tsv", 
            row.names = TRUE, quote = FALSE, sep = "\t")
write.table(E_B_co_exp, "./coculture_separated_B_avg_expression.tsv", 
            row.names = TRUE, quote = FALSE, sep = "\t")

# Differential expression analysis for co-culture effects
library(edgeR)
library(limma)

# Select all 9 samples
samples_all <- c(colnames(exp)[7:9],   # A monoculture
                 colnames(exp)[10:12], # B monoculture
                 colnames(exp)[22:24]) # Co-culture

counts <- exp[, samples_all]

# Construct pA values
pA_mix <- as.numeric(props["A", colnames(exp)[22:24]])
pA_all <- c(rep(1, 3), rep(0, 3), pA_mix)

# Co-culture indicator
isMix <- c(rep(0, 6), rep(1, 3))

sample_info <- data.frame(
  sample = samples_all,
  pA = pA_all,
  isMix = isMix
)

# DGEList and normalization
y <- DGEList(counts = counts)
keep <- filterByExpr(y)
y <- y[keep, , keep.lib.sizes = FALSE]
y <- calcNormFactors(y)

# Design matrix: pA * isMix interaction
design <- model.matrix(~ pA * isMix, data = sample_info)

# voom transformation
v <- voom(y, design, plot = FALSE)

# Fit linear model
fit <- lmFit(v, design)
fit <- eBayes(fit)

# Extract interaction effects
tt_A_specific <- topTable(fit, coef = "pA:isMix", number = Inf)
tt_B_specific <- topTable(fit, coef = "isMix", number = Inf)

# Export A-specific results
logFC_cutoff <- 1
padj_cutoff <- 0.05

up_A <- tt_A_specific[
  tt_A_specific$logFC > logFC_cutoff &
    tt_A_specific$P.Value < padj_cutoff,
]

down_A <- tt_A_specific[
  tt_A_specific$logFC < -logFC_cutoff &
    tt_A_specific$P.Value < padj_cutoff,
]

write.csv(tt_A_specific, file = "A_specific_interaction_all_genes.csv")
write.csv(up_A, file = "A_specific_up_genes.csv")
write.csv(down_A, file = "A_specific_down_genes.csv")

# Volcano plot for A-specific
res <- tt_A_specific
res$gene <- rownames(res)

res$group <- "NS"
res$group[res$logFC > logFC_cutoff & res$P.Value < padj_cutoff] <- "Up_in_A"
res$group[res$logFC < -logFC_cutoff & res$P.Value < padj_cutoff] <- "Down_in_A"

pdf("volcano_A_specific_interaction.pdf", width = 6, height = 6)

ggplot(res, aes(x = logFC, y = -log10(P.Value), color = group)) +
  geom_point(alpha = 0.6, size = 1) +
  scale_color_manual(values = c(
    "Up_in_A" = "red",
    "Down_in_A" = "blue",
    "NS" = "grey70"
  )) +
  geom_vline(xintercept = c(-logFC_cutoff, logFC_cutoff),
             linetype = "dashed", color = "black") +
  geom_hline(yintercept = -log10(padj_cutoff),
             linetype = "dashed", color = "black") +
  theme_bw() +
  labs(title = "A-specific interaction (pA:isMix)",
       x = "logFC (interaction term)",
       y = "-log10(P.Value)")

dev.off()

# Heatmap for A-specific genes
library(pheatmap)

genes_heat <- unique(c(rownames(up_A), rownames(down_A)))
expr_heat <- v$E[genes_heat, ]

expr_heat_scaled <- t(scale(t(expr_heat)))

sample_type <- c(rep("A_mono", 3),
                 rep("B_mono", 3),
                 rep("Mix", 3))
ann_col <- data.frame(
  Type = factor(sample_type,
                levels = c("A_mono", "B_mono", "Mix"))
)
rownames(ann_col) <- colnames(expr_heat_scaled)

pdf("heatmap_A_specific_genes.pdf", width = 7, height = 8)

pheatmap(expr_heat_scaled,
         annotation_col = ann_col,
         show_rownames = FALSE,
         clustering_distance_rows = "euclidean",
         clustering_distance_cols = "euclidean",
         clustering_method = "complete",
         color = colorRampPalette(c("blue", "white", "red"))(100),
         main = "A-specific interaction genes")

dev.off()

# B-specific results
up_B <- tt_B_specific[
  tt_B_specific$logFC > logFC_cutoff &
    tt_B_specific$P.Value < padj_cutoff,
]

down_B <- tt_B_specific[
  tt_B_specific$logFC < -logFC_cutoff &
    tt_B_specific$P.Value < padj_cutoff,
]

write.csv(tt_B_specific, file = "B_specific_interaction_all_genes.csv")
write.csv(up_B, file = "B_specific_up_genes.csv")
write.csv(down_B, file = "B_specific_down_genes.csv")

# Volcano plot for B-specific
res <- tt_B_specific
res$gene <- rownames(res)

res$group <- "NS"
res$group[res$logFC > logFC_cutoff & res$P.Value < padj_cutoff] <- "Up_in_B"
res$group[res$logFC < -logFC_cutoff & res$P.Value < padj_cutoff] <- "Down_in_B"

pdf("volcano_B_specific_interaction.pdf", width = 6, height = 6)

ggplot(res, aes(x = logFC, y = -log10(P.Value), color = group)) +
  geom_point(alpha = 0.6, size = 1) +
  scale_color_manual(values = c(
    "Up_in_B" = "red",
    "Down_in_B" = "blue",
    "NS" = "grey70"
  )) +
  geom_vline(xintercept = c(-logFC_cutoff, logFC_cutoff),
             linetype = "dashed", color = "black") +
  geom_hline(yintercept = -log10(padj_cutoff),
             linetype = "dashed", color = "black") +
  theme_bw() +
  labs(title = "B-specific interaction (isMix)",
       x = "logFC (interaction term)",
       y = "-log10(P.Value)")

dev.off()

# Heatmap for B-specific genes
genes_heat <- unique(c(rownames(up_B), rownames(down_B)))
expr_heat <- v$E[genes_heat, ]

expr_heat_scaled <- t(scale(t(expr_heat)))

pdf("heatmap_B_specific_genes.pdf", width = 7, height = 8)

pheatmap(expr_heat_scaled,
         annotation_col = ann_col,
         show_rownames = FALSE,
         cluster_cols = FALSE,
         clustering_distance_rows = "euclidean",
         clustering_method = "complete",
         color = colorRampPalette(c("blue", "white", "red"))(100),
         main = "B-specific interaction genes")

dev.off()