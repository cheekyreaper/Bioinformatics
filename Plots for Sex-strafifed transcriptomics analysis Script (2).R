# 5a. Box Plot 
# =============================
boxplot(expr_collapsed_mat, main="RMA Normalized Data")

# 5b. PCA 
# =============================
# Data frame for plotting
pca_res <- prcomp(t(expr_filtered), scale. = TRUE)

# Variance explained
var_exp <- pca_res$sdev^2 / sum(pca_res$sdev^2) * 100

pca_df <- data.frame(
  PC1 = pca_res$x[, 1],
  PC2 = pca_res$x[, 2],
  Diabetes = meta_filtered$diabetes_status,  # <-- correct name
  Gender = meta_filtered$gender              # <-- correct name
)


head(pca_df)

# Better PCA plot (no labels)
pca_plot <- ggplot(pca_df, aes(x = PC1, y = PC2, color = Diabetes, shape = Gender)) +
  geom_point(size = 4, alpha = 0.9) +
  stat_ellipse(aes(group = interaction(Diabetes, Gender)),
               linetype = 2, linewidth = 0.8, alpha = 0.5) +
  theme_minimal(base_size = 14) +
  labs(
    title = "PCA of Expression Data",
    subtitle = "Colored by Diabetes status, shaped by Gender",
    x = paste0("PC1 (", round(var_exp[1], 1), "%)"),
    y = paste0("PC2 (", round(var_exp[2], 1), "%)")
  ) +
  theme(
    plot.title = element_text(face = "bold", size = 16),
    legend.position = "right",
    panel.grid = element_blank()
  )

ggsave("PCA_plot.pdf", pca_plot, width = 8, height = 6, units = "in", device = "pdf")   # vector (scalable)
# 5C. Array Quality Metrics (Comprehensive QC Report)
# =============================
eset <- ExpressionSet(assayData = expr_collapsed_mat)
pData(eset) <- meta_filtered

arrayQualityMetrics(expressionset = eset,
                    outdir = "Array_QC_Report",
                    force = TRUE,
                    do.logtransform = TRUE)



# 5d. Heatmap (Comprehensive QC Report)
# =============================
# Compute sample-sample correlation
sample_cor <- cor(expr_collapsed_mat)

# Prepare annotation
annotation <- meta_filtered[, c("diabetes_status","gender")]
rownames(annotation) <- colnames(sample_cor)

# Order samples by Diabetes status: ND first, then T2D
annotation_order <- order(annotation$diabetes_status)
sample_cor_ordered <- sample_cor[annotation_order, annotation_order]
annotation_ordered <- annotation[annotation_order, , drop=FALSE]

# Convert annotation tibble to data.frame
annotation_df <- as.data.frame(annotation)

# Assign GSM IDs as rownames (from meta_filtered)
rownames(annotation_df) <- meta_filtered$sample_id  # or whatever column has GSM IDs

# Reorder strictly by sample_cor_ordered colnames
annotation_ordered <- annotation_df[match(colnames(sample_cor_ordered),
                                          rownames(annotation_df)), , drop=FALSE]

# Plot
pheatmap(sample_cor_ordered,
         annotation_col = annotation_ordered,
         show_rownames = FALSE,
         show_colnames = FALSE,
         cluster_rows = TRUE,
         cluster_cols = FALSE,
         main = "Sample-Sample Correlation Heatmap (ND → T2D)")

tiff("SampleCorr_pheatmap_600dpi.tiff", width = 10, height = 10, units = "in", res = 600, compression = "lzw")
# =============================
# Volcano Plot Function
# =============================

plot_volcano <- function(deg_table, group_name, 
                         logFC_cutoff = 1, pval_cutoff = 0.05, 
                         top_n = 10) {
  
  # Add Gene column if not present (safer than relying on rownames)
  if (!"Gene" %in% colnames(deg_table)) {
    deg_table$Gene <- rownames(deg_table)
  }
  
  # Add significance labels
  deg_table$Significance <- "NS"
  deg_table$Significance[deg_table$adj.P.Val < pval_cutoff & deg_table$logFC > logFC_cutoff] <- "Up"
  deg_table$Significance[deg_table$adj.P.Val < pval_cutoff & deg_table$logFC < -logFC_cutoff] <- "Down"
  
  # --- Select top genes (by adj.P.Val and extreme logFC) ---
  sig_genes <- deg_table |>
    dplyr::filter(Significance %in% c("Up", "Down"))
  
  top_genes <- dplyr::bind_rows(
    sig_genes |> dplyr::arrange(adj.P.Val) |> dplyr::slice_head(n = top_n),
    sig_genes |> dplyr::arrange(dplyr::desc(abs(logFC))) |> dplyr::slice_head(n = top_n)
  ) |> 
    dplyr::distinct(Gene, .keep_all = TRUE)
  
  # --- Volcano plot ---
  p <- ggplot(deg_table, aes(x = logFC, y = -log10(adj.P.Val), color = Significance)) +
    # Base points
    geom_point(alpha = 0.6, size = 1.5) +
    # Highlight top genes with larger points (on top of base layer)
    {if (nrow(top_genes) > 0) geom_point(
      data = top_genes,
      size = 3.0,
      alpha = 0.9,
      shape = 21,
      fill = "white",
      stroke = 1
    )} +
    scale_color_manual(values = c("Down" = "#0072B2",  # blue
                                  "Up"   = "#D55E00",  # orange
                                  "NS"   = "grey70")) +
    geom_vline(xintercept = c(-logFC_cutoff, logFC_cutoff), linetype = "dashed", color = "black") +
    geom_hline(yintercept = -log10(pval_cutoff), linetype = "dashed", color = "black") +
    # Add labels for top genes
    {if (nrow(top_genes) > 0) ggrepel::geom_text_repel(
      data = top_genes,
      aes(label = Gene),
      size = 3,
      max.overlaps = 20,
      box.padding = 0.3,
      point.padding = 0.2,
      show.legend = FALSE
    )} +
    theme_minimal(base_size = 14) +
    labs(
      title = paste0("Volcano Plot: ", group_name,
                     " (Up: ", sum(deg_table$Significance == "Up"), 
                     ", Down: ", sum(deg_table$Significance == "Down"), ")"),
      x = "log2 Fold Change",
      y = "-log10 Adjusted P-value",
      color = "Regulation"
    ) +
    theme(
      plot.title = element_text(size = 16, face = "bold"),
      legend.position = "right"
    )
  
  return(p)
}

# Example usage
volcano_female   <- plot_volcano(deg_female,   "Female T2D vs ND")
volcano_male     <- plot_volcano(deg_male,     "Male T2D vs ND")
volcano_interact <- plot_volcano(deg_interact, "Interaction (Male vs Female)")

# Display
volcano_female
volcano_male
volcano_interact

# =============================
# Save as high-resolution TIFF
# =============================
ggsave("Volcano_Female.tiff", volcano_female, dpi = 300, width = 6, height = 5)
ggsave("Volcano_Male.tiff", volcano_male, dpi = 300, width = 6, height = 5)
ggsave("Volcano_Interaction.tiff", volcano_interact, dpi = 300, width = 6, height = 5)

### 1️⃣ Venn diagram: Female vs Male DEGs

# Get gene lists
genes_female <- rownames(deg_female_sig)
genes_male   <- rownames(deg_male_sig)

venn.plot <- venn.diagram(
  x = list(Female = genes_female, Male = genes_male),
  filename = NULL,
  fill = c("orange", "skyblue"),
  alpha = 0.5,
  cex = 1.5,
  cat.cex = 1.5,
  cat.pos = 0,
  main = "Overlap of Female vs Male DEGs"
)

grid.newpage()
grid.draw(venn.plot)
ggsave("VennPlot_Male&Female.tiff", venn.plot, dpi = 300, width = 6, height = 5)

# =============================
# ==========================

# =============================
# 2. Helper function
# =============================
run_enrichment <- function(deg_table, group_name) {
  
  # Convert gene symbols to Entrez IDs
  genes_entrez <- mapIds(
    org.Hs.eg.db,
    keys = rownames(deg_table),
    column = "ENTREZID",
    keytype = "SYMBOL",
    multiVals = "first"
  )
  genes_entrez <- na.omit(unique(genes_entrez))
  if(length(genes_entrez) < 5){
    message("Not enough genes for enrichment in ", group_name, " (n=", length(genes_entrez), "). Skipping.")
    return(list(kegg = NULL, go = NULL, plot = NULL))
  }
  
  # ---- KEGG ----
  kegg_res <- enrichKEGG(
    gene          = genes_entrez,
    organism      = "hsa",
    pAdjustMethod = "BH",
    qvalueCutoff  = 0.05
  )
  
  # ---- GO BP ----
  go_res <- enrichGO(
    gene          = genes_entrez,
    OrgDb         = org.Hs.eg.db,
    keyType       = "ENTREZID",
    ont           = "BP",
    pAdjustMethod = "BH",
    qvalueCutoff  = 0.05,
    readable      = TRUE
  )
  
  # ---- Plots ----
  p_kegg <- dotplot(kegg_res, showCategory=10) +
    ggtitle(paste("KEGG Pathways -", group_name)) +
    theme(axis.text.y=element_text(size=9),
          plot.title=element_text(size=13, face="bold"))
  
  p_go <- dotplot(go_res, showCategory=10) +
    ggtitle(paste("GO BP -", group_name)) +
    theme(axis.text.y=element_text(size=9),
          plot.title=element_text(size=13, face="bold"))
  
  # Combine side by side
  combined <- p_kegg | p_go   # patchwork operator
  
  return(list(kegg=kegg_res, go=go_res, plot=combined))
}

# =============================
# 3. Run enrichment per group
# =============================
res_female   <- run_enrichment(deg_female_sig,   "Female T2D DEGs")
res_male     <- run_enrichment(deg_male_sig,     "Male T2D DEGs")
res_interact <- run_enrichment(deg_interact_sig, "Interaction (Male vs Female)")

# =============================
# 4. Save side-by-side plots
# =============================
ggsave("Female_KEGG_GO.tiff",   res_female$plot,   dpi=300, width=12, height=5)
ggsave("Male_KEGG_GO.tiff",     res_male$plot,     dpi=300, width=12, height=5)
ggsave("Interaction_KEGG_GO.tiff", res_interact$plot, dpi=300, width=12, height=5)



sig_deg_gender_female <- deg_female %>%
  filter(adj.P.Val < 0.05 & abs(logFC) > 1)
sig_deg_gender_female$Gene <- rownames(sig_deg_gender_female)

write.csv(sig_deg_gender_female, 
          file = "DEG_Gender_Significant_female.csv", 
          row.names = FALSE)

sig_deg_gender_male <- deg_male %>%
  filter(adj.P.Val < 0.05 & abs(logFC) > 1)
sig_deg_gender_male$Gene <- rownames(sig_deg_gender_male)

write.csv(sig_deg_gender_male, 
          file = "DEG_Gender_Significant_male.csv", 
          row.names = FALSE)


# Save session info + package versions for reproducibility
# =============================
session_file <- file.path(output_dir, "sessionInfo.txt")
sink(session_file)
cat("Session info (R version + loaded packages):\n\n")
sessionInfo()
cat("\n\nPackage versions (for reproducibility):\n")
packages <- c("oligo","affy","limma","dplyr","hgu133plus2.db",
              "ggplot2","dendextend","GEOquery","clusterProfiler",
              "org.Hs.eg.db","enrichplot","patchwork","VennDiagram","pheatmap","ggrepel")
package_versions <- sapply(packages, function(pkg){
  if(requireNamespace(pkg, quietly = TRUE)){
    paste(pkg, ":", as.character(packageVersion(pkg)))
  } else {
    paste(pkg, ": not installed")
  }
})
cat(paste(package_versions, collapse = "\n"))
sink()