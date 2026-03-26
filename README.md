Sex-Stratified Transcriptomics Analysis in Type 2 Diabetes (T2DM)

#This repository contains a complete pipeline for performing sex-stratified differential gene expression analysis using microarray data, with a focus on identifying molecular differences between male and female T2DM patients.#

🧬 Project Overview

This workflow processes raw Affymetrix microarray data and performs:

- Data normalization (RMA)
- Metadata extraction from GEO
- Probe-to-gene mapping
- Differential gene expression (DEG) analysis
- Sex-specific comparisons (Male vs Female)
- Functional enrichment (KEGG & GO)
- Visualization (PCA, heatmaps, volcano plots, Venn diagrams)

The dataset used:

*GEO accession: GSE76896*
⚙️ Pipeline Workflow
1. 📦 Package Installation

Required Bioconductor and CRAN packages are installed automatically:

oligo, affy – microarray processing
limma – differential expression
GEOquery – metadata retrieval
clusterProfiler – enrichment analysis
ggplot2, pheatmap, VennDiagram – visualization
2. 🧪 Data Preprocessing
Raw .CEL files are read and normalized using RMA
Expression matrix is extracted
Probes are mapped to gene symbols
Duplicate probes are collapsed using limma::avereps
3. 📋 Metadata Processing
Metadata is retrieved from GEO
Key variables extracted:
Age
Gender (M/F)
BMI
Diabetes status (ND vs T2D)
Data is cleaned and standardized
Only ND (Normal) and T2D samples retained
4. 🔗 Sample Matching
Expression data and metadata are aligned
Sample IDs are standardized and matched
Final consistency checks ensure correct ordering
5. 🧮 Differential Expression Analysis

Linear modeling is performed using:

~ Gender * Diabetes + age + bmi

Contrasts computed:

Female T2D vs ND
Male T2D vs ND
Interaction (Male vs Female differences)

DEGs are filtered using:

Adjusted p-value < 0.05
|log2FC| > 1
📊 Visualizations & Outputs
📈 Quality Control
Boxplots of normalized data
PCA plots with diabetes status and gender grouping
Array quality metrics report
🔥 Differential Expression
Volcano plots for:
Female DEGs
Male DEGs
Interaction DEGs
Top genes labeled automatically
🧩 Comparative Analysis
Venn diagram of male vs female DEGs

🧠 Functional Enrichment
KEGG pathway enrichment
Gene Ontology (Biological Process)
Combined dotplots for visualization

🔬 Clustering & Correlation
Sample–sample correlation heatmap
Annotated by gender and disease status
📁 Output Files

Generated outputs include:

PCA_plot.pdf
Volcano_*.tiff
SampleCorr_pheatmap_600dpi.tiff
VennPlot_Male&Female.tiff
*_KEGG_GO.tiff
DEG_Gender_Significant_*.csv
sessionInfo.txt (for reproducibility)
🔁 Reproducibility
Random seed set (set.seed(123))
Session info and package versions saved automatically
All outputs exported in high-resolution formats


🚀 How to Run

Place raw .CEL files in the specified directory:

cel_dir <- "path/to/CEL_files/"

Run the main script:

Sex-stratified transcriptomics analysis Script (1).R

Run the plotting script:

Plots for Sex-stratified transcriptomics analysis Script (2).R
📌 Key Features

✔ Sex-stratified analysis (rare in standard pipelines)
✔ Interaction modeling (Gender × Diabetes)
✔ Fully automated GEO metadata parsing
✔ Publication-ready plots (300–600 dpi)
✔ End-to-end reproducible workflow

📚 Citation

If you use this pipeline, please cite:

GEO dataset: GSE76896
Bioconductor packages: limma, clusterProfiler, etc.
👨‍🔬 Author

Developed for advanced transcriptomics analysis and research in metabolic diseases, with emphasis on sex-specific molecular mechanisms in T2DM.
