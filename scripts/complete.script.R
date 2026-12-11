setwd("C:/Users/Public/CellSpecific_Target_Discovery")
list.files("data/filtered_gene_bc_matrices/hg19")
setwd("C:/Users/Public/CellSpecific_Target_Discovery")

library(Seurat)
library(ggplot2)
library(dplyr)
library(Matrix)
setwd("C:/Users/Public/CellSpecific_Target_Discovery")

dir.create("scripts", showWarnings = FALSE)

script <- '
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(Matrix)
})

project <- getwd()
data_dir <- file.path(project, "data/filtered_gene_bc_matrices/hg19")

cat("Loading PBMC3K data...\\n")

counts <- Read10X(data.dir = data_dir)

pbmc <- CreateSeuratObject(
  counts = counts,
  project = "PBMC3K",
  min.cells = 3,
  min.features = 200
)

pbmc[["percent.mt"]] <- PercentageFeatureSet(pbmc, pattern = "^MT-")

cat("Generating QC plots...\\n")

pdf("results/plots/01_quality_control.pdf", width = 10, height = 5)
print(VlnPlot(pbmc, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3))
dev.off()

pbmc <- subset(pbmc, subset = nFeature_RNA > 200 & nFeature_RNA < 2500 & percent.mt < 5)

cat("Normalizing and clustering...\\n")

pbmc <- NormalizeData(pbmc)
pbmc <- FindVariableFeatures(pbmc, nfeatures = 2000)
pbmc <- ScaleData(pbmc, features = VariableFeatures(pbmc))
pbmc <- RunPCA(pbmc, features = VariableFeatures(pbmc))
pbmc <- FindNeighbors(pbmc, dims = 1:15)
pbmc <- FindClusters(pbmc, resolution = 0.5)
pbmc <- RunUMAP(pbmc, dims = 1:15)

pdf("results/plots/02_umap_clusters.pdf", width = 7, height = 6)
print(DimPlot(pbmc, reduction = "umap", label = TRUE))
dev.off()

cat("Finding cluster markers...\\n")

markers <- FindAllMarkers(pbmc, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)

write.csv(markers, "results/tables/cluster_markers.csv", row.names = FALSE)

known_markers <- c(
  "CD3D", "CD3E", "TRAC", "IL7R", "CD4", "CD8A", "CD8B",
  "MS4A1", "CD79A", "NKG7", "GNLY", "PRF1",
  "LYZ", "S100A8", "S100A9", "FCN1",
  "FCER1A", "CST3", "PPBP", "PF4"
)

available_markers <- intersect(known_markers, rownames(pbmc))

pdf("results/plots/03_known_cell_markers.pdf", width = 12, height = 7)
print(DotPlot(pbmc, features = available_markers) + RotatedAxis())
dev.off()

avg <- AverageExpression(pbmc, assays = "RNA", layer = "data", group.by = "seurat_clusters")$RNA

candidate_tables <- lapply(colnames(avg), function(cl) {
  target <- avg[, cl]
  others <- avg[, setdiff(colnames(avg), cl), drop = FALSE]
  other_mean <- rowMeans(others)

  data.frame(
    gene = rownames(avg),
    cluster = cl,
    target_expression = as.numeric(target),
    other_mean_expression = as.numeric(other_mean),
    expression_difference = as.numeric(target - other_mean),
    specificity_ratio = as.numeric(target / (other_mean + 0.01))
  )
})

candidates <- bind_rows(candidate_tables) %>%
  filter(target_expression > 0.25, expression_difference > 0) %>%
  arrange(cluster, desc(specificity_ratio))

write.csv(candidates, "results/tables/exploratory_candidates.csv", row.names = FALSE)

saveRDS(pbmc, "results/pbmc3k_processed.rds")

writeLines(capture.output(sessionInfo()), "results/session_info.txt")

cat("ANALYSIS COMPLETE!\\n")
'

writeLines(script, "scripts/01_analysis.R")

source("scripts/01_analysis.R")
getwd()
list.files("results/plots")
list.files("results/tables")
browseURL("results/plots/02_umap_clusters.pdf")
browseURL("results/plots/03_known_cell_markers.pdf")
setwd("C:/Users/Public/CellSpecific_Target_Discovery")

library(Seurat)
library(dplyr)
library(ggplot2)

pbmc <- readRDS("results/pbmc3k_processed.rds")

# Provisional cluster annotation
cluster_map <- c(
  "0" = "IL7R-positive T cells",
  "1" = "IL7R-positive T cells",
  "2" = "Monocytes",
  "3" = "B cells",
  "4" = "Cytotoxic T cells",
  "5" = "Monocytes",
  "6" = "NK cells",
  "7" = "Dendritic-like cells",
  "8" = "Platelets"
)

pbmc$cell_type <- unname(
  cluster_map[as.character(pbmc$seurat_clusters)]
)

# Save annotated object
saveRDS(pbmc, "results/pbmc3k_annotated.rds")

# UMAP by provisional cell type
pdf("results/plots/04_cell_type_umap.pdf", width = 9, height = 7)
print(
  DimPlot(pbmc, group.by = "cell_type", label = TRUE, repel = TRUE) +
    ggtitle("Provisional PBMC cell-type annotation")
)
dev.off()

# Marker visualization
markers_to_plot <- c(
  "CD3D", "IL7R", "CD8A", "NKG7", "GNLY",
  "MS4A1", "CD79A", "LYZ", "S100A8",
  "FCN1", "FCER1A", "CST3", "PPBP", "PF4"
)

markers_to_plot <- intersect(markers_to_plot, rownames(pbmc))

pdf("results/plots/05_cell_type_markers.pdf", width = 13, height = 7)
print(
  DotPlot(pbmc, features = markers_to_plot, group.by = "cell_type") +
    RotatedAxis()
)
dev.off()

# Differential expression between annotated cell types
Idents(pbmc) <- "cell_type"

cell_markers <- FindAllMarkers(
  pbmc,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25
)

write.csv(
  cell_markers,
  "results/tables/cell_type_markers.csv",
  row.names = FALSE
)

# Exploratory specificity ranking
cell_candidates <- cell_markers %>%
  filter(
    p_val_adj < 0.05,
    pct.1 >= 0.50,
    pct.2 <= 0.20,
    avg_log2FC > 0
  ) %>%
  mutate(
    specificity_score = avg_log2FC * (pct.1 - pct.2)
  ) %>%
  group_by(cluster) %>%
  arrange(desc(specificity_score), .by_group = TRUE)

write.csv(
  cell_candidates,
  "results/tables/cell_specific_candidates.csv",
  row.names = FALSE
)

cat("ANNOTATION AND CANDIDATE ANALYSIS COMPLETE\n")
nrow(cell_candidates)

cell_candidates %>%
  group_by(cluster) %>%
  summarise(
    candidate_count = n(),
    top_genes = paste(head(gene, 5), collapse = ", ")
  )
browseURL("results/plots/04_cell_type_umap.pdf")
browseURL("results/plots/05_cell_type_markers.pdf")
# Install Excel-writing package if required
if (!requireNamespace("openxlsx", quietly = TRUE)) {
  install.packages("openxlsx")
}
library(openxlsx)
library(dplyr)

# Check analysis results
stopifnot(exists("cell_candidates"))

# Create ranked shortlist
top_candidates <- cell_candidates %>%
  group_by(cluster) %>%
  slice_max(order_by = specificity_score, n = 10, with_ties = FALSE) %>%
  ungroup() %>%
  select(cluster, gene, avg_log2FC, pct.1, pct.2,
         p_val_adj, specificity_score)

# Summary
summary_table <- cell_candidates %>%
  group_by(cluster) %>%
  summarise(
    candidate_count = n(),
    top_genes = paste(head(gene[order(-specificity_score)], 5),
                      collapse = ", "),
    .groups = "drop"
  )

# Workbook
wb <- createWorkbook()

addWorksheet(wb, "Executive Summary")
addWorksheet(wb, "Cell Type Summary")
addWorksheet(wb, "All 216 Candidates")
addWorksheet(wb, "Top 10 Candidates")
addWorksheet(wb, "Methods and Limitations")

# Executive summary
overview <- data.frame(
  Item = c(
    "Project",
    "Dataset",
    "Analysis",
    "Cells after QC",
    "Clusters detected",
    "Filtered candidate genes",
    "Objective"
  ),
  Details = c(
    "Computational Discovery of Cell-Type-Specific Targets",
    "10x Genomics PBMC 3K",
    "Seurat single-cell RNA sequencing analysis",
    "2638",
    "9",
    nrow(cell_candidates),
    "Identify genes with enriched expression in specific immune populations"
  )
)

writeData(wb, "Executive Summary", overview)

# Cell type summary
writeData(wb, "Cell Type Summary", summary_table)

# Full candidate table
writeData(wb, "All 216 Candidates", cell_candidates)

# Ranked shortlist
writeData(wb, "Top 10 Candidates", top_candidates)

# Methods and limitations
notes <- data.frame(
  Section = c(
    "Dataset",
    "Quality control",
    "Analysis",
    "Candidate filtering",
    "Specificity score",
    "Important limitation",
    "Next research step"
  ),
  Details = c(
    "Processed 10x PBMC 3K gene expression matrix.",
    "Filtered cells by feature count and mitochondrial percentage.",
    "Normalization, variable feature selection, PCA, clustering, UMAP and differential expression.",
    "Adjusted p-value < 0.05; pct.1 >= 0.50; pct.2 <= 0.20; positive log2 fold change.",
    "avg_log2FC multiplied by the difference between pct.1 and pct.2.",
    "Cell identities are provisional. Expression enrichment does not demonstrate promoter specificity or gene-editing specificity.",
    "Validate cell identities and candidates, then investigate promoter/enhancer regulatory evidence."
  )
)

writeData(wb, "Methods and Limitations", notes)

# Formatting
header_style <- createStyle(
  fontColour = "#FFFFFF",
  fgFill = "#183A5A",
  textDecoration = "bold",
  halign = "center",
  wrapText = TRUE
)

for (sheet in names(wb)) {
  addStyle(
    wb, sheet, header_style,
    rows = 1, cols = 1:2,
    gridExpand = TRUE
  )
  freezePane(wb, sheet, firstRow = TRUE)
  setColWidths(wb, sheet, cols = 1:10, widths = "auto")
}

# Candidate sheets have seven columns
for (sheet in c("All 216 Candidates", "Top 10 Candidates")) {
  addStyle(
    wb, sheet, header_style,
    rows = 1, cols = 1:7,
    gridExpand = TRUE
  )
  setColWidths(wb, sheet, cols = 1:7, widths = "auto")
  addFilter(wb, sheet, row = 1, cols = 1:7)
}

output_file <- file.path(getwd(), "Cell_Specific_Target_Discovery.xlsx")

saveWorkbook(wb, output_file, overwrite = TRUE)

cat("\nEXCEL WORKBOOK CREATED:\n", output_file, "\n")

browseURL(output_file)
library(Seurat)
library(ggplot2)

# Load annotated Seurat object
pbmc <- readRDS("results/pbmc3k_annotated.rds")

# Check cell-type labels
table(pbmc$cell_type)

# Expression distribution
p1 <- VlnPlot(
  pbmc,
  features = c("FCER1A", "CLEC10A", "CD1C"),
  group.by = "cell_type",
  pt.size = 0
)

ggsave(
  "results/plots/06_dendritic_candidate_expression.pdf",
  p1, width = 12, height = 6
)

# UMAP expression plots
p2 <- FeaturePlot(
  pbmc,
  features = c("FCER1A", "CLEC10A", "CD1C"),
  ncol = 3
)

ggsave(
  "results/plots/07_dendritic_candidate_umap.pdf",
  p2, width = 12, height = 5
)

p1
p2

# Load our previously analysed single-cell dataset
setwd("C:/Users/Public/CellSpecific_Target_Discovery")

obj <- readRDS("results/pbmc3k_annotated.rds")

# Check metadata and gene availability
cat("Metadata columns:\n")
print(colnames(obj@meta.data))

cat("\nFCER1A available:", "FCER1A" %in% rownames(obj), "\n")

# Find the cell-type annotation column
annotation_col <- grep(
  "cell.type|cell_type|annotation",
  colnames(obj@meta.data),
  ignore.case = TRUE,
  value = TRUE
)

cat("\nPossible annotation columns:\n")
print(annotation_col)

# Stop if the required information is missing
if (!"FCER1A" %in% rownames(obj)) {
  stop("FCER1A was not found in the expression matrix.")
}

if (length(annotation_col) == 0) {
  stop("No cell-type annotation column found. Check the metadata output.")
}

# Use the first matching annotation column
cell_type_col <- annotation_col[1]

# Extract expression and cell-type labels
df <- FetchData(obj, vars = "FCER1A")
df$cell_type <- obj@meta.data[[cell_type_col]]

# Calculate average expression and percentage of expressing cells
library(dplyr)

fcera_summary <- df %>%
  group_by(cell_type) %>%
  summarise(
    cells = n(),
    average_expression = mean(FCER1A),
    percent_expressing = mean(FCER1A > 0) * 100,
    .groups = "drop"
  ) %>%
  arrange(desc(average_expression))

print(fcera_summary)

# Save results
write.csv(
  fcera_summary,
  "results/tables/FCER1A_expression_by_cell_type.csv",
  row.names = FALSE
)

library(Seurat)
library(dplyr)

genes <- c("FCER1A", "CLEC10A", "CD1C")

# Extract expression
expr <- FetchData(obj, vars = genes)
expr$cell_type <- obj$cell_type

# Summarise expression by cell type
candidate_summary <- bind_rows(
  lapply(genes, function(gene) {
    expr %>%
      group_by(cell_type) %>%
      summarise(
        cells = n(),
        average_expression = mean(.data[[gene]]),
        percent_expressing = mean(.data[[gene]] > 0) * 100,
        .groups = "drop"
      ) %>%
      mutate(gene = gene)
  })
) %>%
  select(gene, cell_type, cells,
         average_expression, percent_expressing)

print(candidate_summary, n = Inf)

write.csv(
  candidate_summary,
  "results/tables/three_gene_validation.csv",
  row.names = FALSE
)

library(ggplot2)
library(dplyr)

plot_data <- candidate_summary %>%
  mutate(
    cell_type = factor(
      cell_type,
      levels = c(
        "Dendritic-like cells",
        "Monocytes",
        "B cells",
        "NK cells",
        "Cytotoxic T cells",
        "IL7R-positive T cells",
        "Platelets"
      )
    )
  )

p <- ggplot(
  plot_data,
  aes(x = cell_type, y = percent_expressing, fill = gene)
) +
  geom_col(position = "dodge") +
  labs(
    title = "Cell-type expression of dendritic-associated candidates",
    x = "Cell type",
    y = "Cells expressing gene (%)",
    fill = "Gene"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 40, hjust = 1),
    plot.title = element_text(face = "bold")
  )

ggsave(
  "results/plots/08_three_gene_comparison.pdf",
  p, width = 11, height = 6
)

p
library(Seurat)
library(ggplot2)

obj <- readRDS("results/pbmc3k_annotated.rds")

dc_markers <- c(
  "FCER1A", "CD1C", "CLEC10A", "CST3", "HLA-DRA",
  "LYZ", "CD14", "FCN1", "S100A8", "S100A9",
  "CLEC4C", "IL3RA", "GZMB"
)

p <- DotPlot(
  obj,
  features = dc_markers,
  group.by = "seurat_clusters"
) +
  RotatedAxis() +
  labs(
    title = "Marker expression across PBMC clusters",
    x = "Marker genes",
    y = "Seurat cluster"
  ) +
  theme_bw()

ggsave(
  "results/plots/09_cluster_annotation_validation.pdf",
  p, width = 12, height = 6
)

p