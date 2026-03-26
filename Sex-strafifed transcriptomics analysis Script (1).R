# =============================
# 1. Load Packages
# =============================
output_dir <- "./T2DM_Analysis_Output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

if (!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager")
BiocManager::install(c("oligo","affy","limma","dplyr","hgu133plus2.db",
                       "ggplot2","arrayQualityMetrics","dendextend","GEOquery",
                       "clusterProfiler", "org.Hs.eg.db", "enrichplot", "patchwork", "metafor"))

# Load libraries
library(oligo)            # Microarray normalization (RMA)
library(affy)             # Affymetrix utilities
library(limma)            # Linear modeling for differential expression
library(dplyr)            # Data wrangling
library(hgu133plus2.db)   # Probe ↔ gene annotation database
library(ggplot2)          # Visualization
library(GEOquery)         # Download & parse GEO metadata
library(clusterProfiler)  # Functional enrichment (KEGG, GO)
library(org.Hs.eg.db)     # Human gene annotation
library(enrichplot)       # Enrichment visualization
library(patchwork)        # Combine ggplots
library(VennDiagram)      # DEG overlap visualization
library(pheatmap)         # Heatmap visualization
library(ggrepel)          # Improved text labeling for plots
library(purrr)            # Functional programming (map, reduce)
library(tidyr)            # Data reshaping (pivot, separate)
# For reproducibility
set.seed(123)

# =============================
# 2. Read CEL Files
# =============================
cel_dir <- "J:/Degs analysis in t2dm patients/Raw Files/"
cel_files <- list.celfiles(cel_dir, full.names = TRUE)
raw_data <- read.celfiles(cel_files)

norm_data <- oligo::rma(raw_data)
exprs_mat <- exprs(norm_data)

# =============================
# 3. Metadata from GEO
# =============================
gse <- getGEO("GSE76896", GSEMatrix = TRUE)
if (is.list(gse)) {
  gse <- gse[[1]]
} else {
  gse <- gse
}

# --- Get phenotype data ---
pheno <- pData(gse)

# --- Parse metadata from 'characteristics_ch1' ---

char_cols <- grep("^characteristics_ch1", colnames(pheno), value = TRUE)

long <- pheno |>
  tibble::rownames_to_column("GSM") |>
  dplyr::select(GSM, all_of(char_cols)) |>
  tidyr::pivot_longer(-GSM, names_to = "field", values_to = "raw") |>
  mutate(raw = tolower(trimws(raw))) |>
  tidyr::separate_wider_delim(raw, delim = ":", names = c("key","value"), too_few = "align_start") |>
  mutate(
    key   = trimws(key),
    value = trimws(value)
  )

# Flexible grab function: matches by regex (case-insensitive)
grab <- function(pattern) {
  long |>
    dplyr::filter(grepl(pattern, key, ignore.case = TRUE)) |>
    dplyr::select(GSM, value)
}

# Match keys robustly
age     <- grab("^age")
gender  <- grab("gender|sex")
bmi     <- grab("mass index|bmi")
status  <- grab("^diabetes status")
batch   <- grab("^batch")

# Combine available metadata columns
meta_filtered <- reduce(list(age, gender, bmi, status, batch), ~dplyr::full_join(.x, .y, by="GSM")) |>
  dplyr::rename(
    sample_id       = GSM,
    age             = value.x,
    gender          = value.y,
    bmi             = value.x.x,
    diabetes_status = value.y.y,  # ✅ rename here so downstream cleaning works
    batch           = value
  )

# Clean & normalize
if ("gender" %in% names(meta_filtered)) {
  meta_filtered$gender <- toupper(substr(meta_filtered$gender, 1, 1))  # F/M
}

if ("age" %in% names(meta_filtered)) {
  meta_filtered$age <- suppressWarnings(as.numeric(meta_filtered$age))
}

if ("bmi" %in% names(meta_filtered)) {
  meta_filtered$bmi <- suppressWarnings(as.numeric(meta_filtered$bmi))
}

if ("diabetes_status" %in% names(meta_filtered)) {
  meta_filtered$diabetes_status <- toupper(meta_filtered$diabetes_status)  # ✅ Capitalize ND, T2D, IGT, etc.
}

# Show result
print(head(meta_filtered))
table(meta_filtered$gender, useNA = "ifany")
table(meta_filtered$diabetes_status, useNA = "ifany")

# Filter only ND and T2D samples
meta_filtered <- subset(meta_filtered, diabetes_status %in% c("ND", "T2D"))

# =============================
# 4. Match Sample Order
# =============================
# ----- Robust sample matching -----
# Standardize sample names in expression (best-effort)
expr_samples_raw   <- colnames(exprs_mat)
expr_samples_simple <- sub("_.*$", "", expr_samples_raw)
expr_samples_simple <- sub("\\..*$", "", expr_samples_simple)

# Ensure sample_id is character
meta_filtered$sample_id <- as.character(meta_filtered$sample_id)

# Find intersection
common <- intersect(expr_samples_simple, meta_filtered$sample_id)
if(length(common) == 0) stop("No overlap between expression sample names and metadata sample IDs. Inspect names.")

# Map columns in exprs_mat corresponding to 'common'
col_idx <- sapply(common, function(s) which(expr_samples_simple == s)[1])
expr_filtered <- exprs_mat[, col_idx, drop = FALSE]
# Set column names to the sample_id values (in same order as 'common')
colnames(expr_filtered) <- meta_filtered$sample_id[match(common, meta_filtered$sample_id)]

# Reorder metadata to match expression columns
meta_filtered <- meta_filtered[match(colnames(expr_filtered), meta_filtered$sample_id), , drop = FALSE]

# Final checks
if(!all(colnames(expr_filtered) == meta_filtered$sample_id)) stop("Final sample name alignment failed.")
message("Samples matched: ", ncol(expr_filtered))


# =============================
# 5. Probe Annotation & Collapsing with limma::avereps
# =============================

# Map probes to gene symbols
gene_symbols <- mapIds(
  hgu133plus2.db,
  keys = rownames(expr_filtered),
  column = "SYMBOL",
  keytype = "PROBEID",
  multiVals = "first"
)

expr_annotated <- expr_filtered
rownames(expr_annotated) <- gene_symbols
expr_annotated <- expr_annotated[!is.na(rownames(expr_annotated)), ]

expr_collapsed_mat <- avereps(expr_annotated, ID = rownames(expr_annotated))

cat("Final dimensions after collapsing:", dim(expr_collapsed_mat), "\n")

# =============================
# Metadata Sanity Checks
# =============================

# 1. Check missing values
stopifnot(!any(is.na(meta_filtered$gender)))
stopifnot(!any(is.na(meta_filtered$diabetes_status)))

# 2. Check factor levels are as expected
expected_genders <- c("M", "F")
expected_status  <- c("ND", "T2D")

if (!all(meta_filtered$gender %in% expected_genders)) {
  warning("Unexpected gender values found: ",
          paste(unique(meta_filtered$gender), collapse = ", "))
}

if (!all(meta_filtered$diabetes_status %in% expected_status)) {
  warning("Unexpected diabetes status values found: ",
          paste(unique(meta_filtered$diabetes_status), collapse = ", "))
}

# 3. Cross-tabulation of gender × diabetes
print(table(meta_filtered$gender, meta_filtered$diabetes_status))

# 4. Sanity check: expression columns align to metadata
stopifnot(all(colnames(expr_filtered) == meta_filtered$sample_id))


# =============================
# 6. Design & Contrasts (with missing BMI handling)
# =============================

# Identify samples with missing BMI
missing_bmi_samples <- meta_filtered$sample_id[is.na(meta_filtered$bmi)]

# Remove samples from metadata
meta_filtered <- meta_filtered[!meta_filtered$sample_id %in% missing_bmi_samples, ]

# Remove corresponding columns from expression matrices
expr_collapsed_mat <- expr_collapsed_mat[, !colnames(expr_collapsed_mat) %in% missing_bmi_samples, drop = FALSE]
expr_filtered      <- expr_filtered[, !colnames(expr_filtered) %in% missing_bmi_samples, drop = FALSE]

length(missing_bmi_samples)

# Recreate factors
meta_filtered$Diabetes <- factor(meta_filtered$diabetes_status, levels = c("ND","T2D"))
meta_filtered$Gender   <- factor(meta_filtered$gender, levels = c("F","M"))

# Recreate design matrix
design <- model.matrix(~ Gender * Diabetes + age + bmi, data = meta_filtered)
colnames(design) <- make.names(colnames(design))

# Final alignment check
stopifnot(all(colnames(expr_collapsed_mat) == meta_filtered$sample_id))
stopifnot(all(colnames(expr_filtered) == meta_filtered$sample_id))

# Create contrasts
cont.matrix <- makeContrasts(
  Female_T2DvsND    = DiabetesT2D,
  Male_T2DvsND      = DiabetesT2D + GenderM.DiabetesT2D,
  Diff_MaleVsFemale = GenderM.DiabetesT2D,
  levels = design
)

# Fit linear model and extract DEGs
fit  <- lmFit(expr_collapsed_mat, design)
fit2 <- contrasts.fit(fit, cont.matrix)
fit2 <- eBayes(fit2)

deg_female   <- topTable(fit2, coef="Female_T2DvsND", number=Inf, adjust.method="BH")
deg_male     <- topTable(fit2, coef="Male_T2DvsND", number=Inf, adjust.method="BH")
deg_interact <- topTable(fit2, coef="Diff_MaleVsFemale", number=Inf, adjust.method="BH")

# Apply thresholds
deg_female_sig   <- subset(deg_female,   adj.P.Val < 0.05 & abs(logFC) > 1)
deg_male_sig     <- subset(deg_male,     adj.P.Val < 0.05 & abs(logFC) > 1)
deg_interact_sig <- subset(deg_interact, adj.P.Val < 0.05 & abs(logFC) > 1)

cat("Female DEGs:", nrow(deg_female_sig), "\n")
cat("Male DEGs:", nrow(deg_male_sig), "\n")
cat("Interaction DEGs:", nrow(deg_interact_sig), "\n")


# =============================

