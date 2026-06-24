# ============================================================
# Pseudobulk differential expression and pathway enrichment
# Recommended when biological replicates are available
# Tools:
# - Seurat aggregation
# - edgeR pseudobulk DE
# - clusterProfiler GO/KEGG enrichment
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(tidyverse)
  library(edgeR)
  library(limma)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(org.Mm.eg.db)
})

source("R/utils_common.R")

# ---------------------------
# User parameters
# ---------------------------

input_rds <- "results/R_scRNA_Integration_Annotation_DEG/integrated_annotated_seurat.rds"
output_dir <- "results/R_pseudobulk_enrichment"
species <- "human"

sample_column <- "sample_id"
group_column <- "group"
celltype_column <- "SingleR_label"

case_group <- "Case"
control_group <- "Control"

min_samples_per_group <- 2

create_dir(output_dir)

# ---------------------------
# Load object
# ---------------------------

obj <- readRDS(input_rds)
DefaultAssay(obj) <- "RNA"

required_cols <- c(sample_column, group_column, celltype_column)
missing_cols <- setdiff(required_cols, colnames(obj@meta.data))
if (length(missing_cols) > 0) {
  stop("Missing metadata columns: ", paste(missing_cols, collapse = ", "))
}

# ---------------------------
# Function for pseudobulk DE within one cell type
# ---------------------------

run_pseudobulk_edger <- function(obj, celltype_name) {
  # Subset one cell type.
  sub <- subset(obj, subset = .data[[celltype_column]] == celltype_name)

  if (ncol(sub) < 50) {
    warning("Too few cells for cell type: ", celltype_name)
    return(NULL)
  }

  # Aggregate raw counts by sample.
  counts <- GetAssayData(sub, assay = "RNA", slot = "counts")
  meta <- sub@meta.data

  sample_ids <- unique(meta[[sample_column]])
  pb_counts <- sapply(sample_ids, function(sid) {
    cells <- rownames(meta)[meta[[sample_column]] == sid]
    Matrix::rowSums(counts[, cells, drop = FALSE])
  })

  pb_counts <- as.matrix(pb_counts)
  colnames(pb_counts) <- sample_ids

  sample_meta <- meta %>%
    distinct(.data[[sample_column]], .data[[group_column]]) %>%
    as.data.frame()

  rownames(sample_meta) <- sample_meta[[sample_column]]
  sample_meta <- sample_meta[colnames(pb_counts), , drop = FALSE]

  group_table <- table(sample_meta[[group_column]])
  if (!all(c(case_group, control_group) %in% names(group_table))) {
    warning("Both comparison groups are not present for cell type: ", celltype_name)
    return(NULL)
  }

  if (any(group_table[c(case_group, control_group)] < min_samples_per_group)) {
    warning("Not enough biological replicates for cell type: ", celltype_name)
    return(NULL)
  }

  group <- factor(sample_meta[[group_column]], levels = c(control_group, case_group))

  y <- DGEList(counts = pb_counts, group = group)
  keep <- filterByExpr(y, group = group)
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y)

  design <- model.matrix(~ group)
  y <- estimateDisp(y, design)
  fit <- glmQLFit(y, design)
  qlf <- glmQLFTest(fit, coef = 2)

  res <- topTags(qlf, n = Inf)$table
  res$gene <- rownames(res)
  res$cell_type <- celltype_name
  res <- res %>% arrange(FDR)

  return(res)
}

# ---------------------------
# Run pseudobulk DE for all cell types
# ---------------------------

cell_types <- sort(unique(obj@meta.data[[celltype_column]]))
all_results <- list()

for (ct in cell_types) {
  message("Running pseudobulk DE for cell type: ", ct)
  res <- tryCatch(
    run_pseudobulk_edger(obj, ct),
    error = function(e) {
      warning("Failed for cell type ", ct, ": ", conditionMessage(e))
      return(NULL)
    }
  )

  if (!is.null(res)) {
    safe_ct <- gsub("[^A-Za-z0-9_]+", "_", ct)
    write.csv(res, file.path(output_dir, paste0("pseudobulk_DE_", safe_ct, ".csv")), row.names = FALSE)
    all_results[[ct]] <- res
  }
}

if (length(all_results) > 0) {
  combined_res <- bind_rows(all_results)
  write.csv(combined_res, file.path(output_dir, "pseudobulk_DE_all_cell_types.csv"), row.names = FALSE)
}

# ---------------------------
# Enrichment analysis for significant genes
# ---------------------------

run_enrichment <- function(gene_symbols, species = "human", output_prefix = "enrichment") {
  # Convert gene symbols to Entrez IDs.
  OrgDb <- if (tolower(species) %in% c("human", "homo sapiens", "hs")) org.Hs.eg.db else org.Mm.eg.db

  converted <- bitr(
    gene_symbols,
    fromType = "SYMBOL",
    toType = "ENTREZID",
    OrgDb = OrgDb
  )

  if (nrow(converted) == 0) {
    warning("No genes were converted to Entrez IDs.")
    return(NULL)
  }

  ego <- enrichGO(
    gene = unique(converted$ENTREZID),
    OrgDb = OrgDb,
    ont = "BP",
    pAdjustMethod = "BH",
    qvalueCutoff = 0.05,
    readable = TRUE
  )

  if (!is.null(ego) && nrow(as.data.frame(ego)) > 0) {
    write.csv(as.data.frame(ego), paste0(output_prefix, "_GO_BP.csv"), row.names = FALSE)
    p_go <- dotplot(ego, showCategory = 20) + ggtitle("GO Biological Process enrichment")
    save_ggplot(p_go, paste0(output_prefix, "_GO_BP_dotplot.png"), width = 9, height = 7)
  }

  return(ego)
}

if (exists("combined_res") && nrow(combined_res) > 0) {
  sig_genes <- combined_res %>%
    filter(FDR < 0.05, abs(logFC) > 0.25) %>%
    pull(gene) %>%
    unique()

  if (length(sig_genes) >= 10) {
    run_enrichment(
      gene_symbols = sig_genes,
      species = species,
      output_prefix = file.path(output_dir, "all_cell_types_significant_genes")
    )
  }
}

message("Pseudobulk and enrichment workflow finished.")
