library(Seurat)
library(tidyverse)
library(ggpubr)
library(patchwork)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggrepel)
library(harmony)

setwd("D:/Koziol_lab/AD_Project/TOP1_analysis")
getwd()
# Helper function to load one sample
load_sample <- function(barcode_path, features_path, matrix_path, sample_name) {
  counts <- ReadMtx(mtx = matrix_path,
                    features = features_path,
                    cells = barcode_path)
  seurat_obj <- CreateSeuratObject(counts = counts, project = sample_name)
  seurat_obj$group <- sample_name
  return(seurat_obj)
}

# Load samples
A1 <- load_sample("D:/Koziol_lab/AD_Project/TOP1_analysis/GSE175814/GSM5348374_A1_barcodes.tsv.gz",
                  "D:/Koziol_lab/AD_Project/TOP1_analysis/GSE175814/GSM5348374_A1_features.tsv.gz",
                  "D:/Koziol_lab/AD_Project/TOP1_analysis/GSE175814/GSM5348374_A1_matrix.mtx.gz", "AD")

A2 <- load_sample("D:/Koziol_lab/AD_Project/TOP1_analysis/GSE175814/GSM5348375_A2_barcodes.tsv.gz",
                  "D:/Koziol_lab/AD_Project/TOP1_analysis/GSE175814/GSM5348375_A2_features.tsv.gz",
                  "D:/Koziol_lab/AD_Project/TOP1_analysis/GSE175814/GSM5348375_A2_matrix.mtx.gz", "Control")

A3 <- load_sample("D:/Koziol_lab/AD_Project/TOP1_analysis/GSE175814/GSM5348376_A3_barcodes.tsv.gz",
                  "D:/Koziol_lab/AD_Project/TOP1_analysis/GSE175814/GSM5348376_A3_features.tsv.gz",
                  "D:/Koziol_lab/AD_Project/TOP1_analysis/GSE175814/GSM5348376_A3_matrix.mtx.gz", "AD")

A4 <- load_sample("D:/Koziol_lab/AD_Project/TOP1_analysis/GSE175814/GSM5348377_A4_barcodes.tsv.gz",
                  "D:/Koziol_lab/AD_Project/TOP1_analysis/GSE175814/GSM5348377_A4_features.tsv.gz",
                  "D:/Koziol_lab/AD_Project/TOP1_analysis/GSE175814/GSM5348377_A4_matrix.mtx.gz", "Control")

############################################################
# 1. Merge and basic preprocessing
############################################################
merged_seurat <- merge(A1, y = list(A2, A3, A4), add.cell.ids = c("A1", "A2", "A3", "A4"))
merged_seurat$condition <- ifelse(grepl("AD", merged_seurat$group), "AD", "Control")
merged_seurat$sample_id <- sapply(strsplit(colnames(merged_seurat), "_"), `[`, 1)

rna_counts <- LayerData(merged_seurat, assay = "RNA", layer = "counts")
n_cells_per_gene <- Matrix::rowSums(rna_counts > 0)

genes_to_keep <- names(n_cells_per_gene[n_cells_per_gene >= 10])
merged_seurat <- subset(merged_seurat, features = genes_to_keep)

merged_seurat[["percent.mt"]] <- PercentageFeatureSet(merged_seurat, pattern = "^MT-")
merged_seurat <- subset(
  merged_seurat,
  subset = nCount_RNA > 1000 &
    nFeature_RNA > 200 &
    nFeature_RNA < 9000 &
    percent.mt < 15
)

merged_seurat$condition <- factor(merged_seurat$condition, levels = c("Control", "AD"))

############################################################
# 2. Normalization + clustering
############################################################
merged_seurat <- NormalizeData(merged_seurat)
merged_seurat <- FindVariableFeatures(merged_seurat)
merged_seurat <- ScaleData(merged_seurat)
merged_seurat <- RunPCA(merged_seurat)
merged_seurat <- RunUMAP(merged_seurat, dims = 1:10)
merged_seurat <- FindNeighbors(merged_seurat, dims = 1:10)
merged_seurat <- FindClusters(merged_seurat, resolution = 0.5)

##########################################################
#Save Seurat object 
##########################################################
library(SeuratDisk)
SaveH5Seurat(
  merged_seurat,
  filename = "Results/merged_seurat.h5Seurat",
  overwrite = TRUE
)

Convert(
  "Results/merged_seurat.h5Seurat",
  dest = "h5ad",
  overwrite = TRUE
)
############################################################
# 3. Cell-type annotation
############################################################
Idents(merged_seurat) <- "seurat_clusters"

merged_seurat <- JoinLayers(merged_seurat)

cluster_markers <- FindAllMarkers(
  merged_seurat,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25
)

write.csv(cluster_markers, "Results/cluster_markers.csv", row.names = FALSE)

celltype_annotations <- c(
  "0"  = "Oligodendrocytes",
  "1"  = "ExN_1 (EMX2+)",
  "2"  = "ExN_2 (CBLN2+)",
  "3"  = "Disease-associated microglia",
  "4"  = "Vascular cells",
  "5"  = "OPCs",
  "6"  = "InN_1 (VIP+/CALB2+)",
  "7"  = "Specialized neurons",
  "8"  = "InN_2 (LHX6+/ARX+)",
  "9"  = "Endothelial cells",
  "10" = "Peptidergic neurons",
  "11" = "Astrocytes",
  "12" = "Macrophages",
  "13" = "OPCs",
  "14" = "ExN_3 (EGR3+)",
  "15" = "Astrocytes",
  "16" = "InN_3 (GRIN2C+)",
  "17" = "Vascular cells",
  "18" = "Homeostatic microglia",
  "19" = "Microglia (intermediate)",
  "20" = "Low-quality / Doublets"
)

missing_clusters <- setdiff(levels(Idents(merged_seurat)), names(celltype_annotations))
if (length(missing_clusters) > 0) {
  stop("Missing annotations for clusters: ", paste(missing_clusters, collapse = ", "))
}

merged_seurat <- RenameIdents(merged_seurat, celltype_annotations)
merged_seurat$celltype <- Idents(merged_seurat)

dir.create("Results", showWarnings = FALSE, recursive = TRUE)

p_annotated <- DimPlot(
  merged_seurat,
  group.by = "celltype",
  label = TRUE,
  repel = TRUE,
  label.size = 3
) +
  labs(title = "Cell-Type Annotations") +
  theme(legend.position = "right")

ggsave(
  "Results/Annotated_UMAP_TOP1.png",
  p_annotated,
  width = 11,
  height = 8,
  dpi = 300
)

############################################################
# 4. TOP1 UMAP FeaturePlot
############################################################
gene <- "TOP1"

if (!gene %in% rownames(merged_seurat)) {
  stop("TOP1 not found in Seurat object.")
}

p_top1_umap <- FeaturePlot(
  merged_seurat,
  features = gene,
  cols = c("lightgrey", "red"),
  reduction = "umap",
  pt.size = 0.4,
  split.by = "condition",
  order = TRUE
)

ggsave(
  "Results/TOP1_FeaturePlot_AD_Control.png",
  p_top1_umap,
  width = 8,
  height = 4,
  dpi = 600
)

p_top1_umap

############################################################
# 5. TOP1 violin: AD vs Control (all cells)
############################################################
Idents(merged_seurat) <- "condition"

exp_data <- FetchData(merged_seurat, vars = c("TOP1", "condition", "celltype"))
exp_data$group <- factor(exp_data$condition, levels = c("Control", "AD"))

expr_long <- exp_data %>%
  pivot_longer(cols = c(TOP1), names_to = "Gene", values_to = "Expression")

p_top1_violin <- ggviolin(
  expr_long,
  x = "group",
  y = "Expression",
  fill = "group",
  facet.by = "Gene",
  add = "boxplot",
  add.params = list(fill = "white")
) +
  stat_compare_means(method = "wilcox.test", label = "p.format") +
  scale_fill_manual(values = c("Control" = "azure4", "AD" = "brown3")) +
  theme_minimal() +
  labs(x = "", y = "TOP1 expression")

ggsave(
  "Results/Violin_TOP1_AD_vs_Control.tif",
  p_top1_violin,
  width = 5,
  height = 4,
  dpi = 600
)

p_top1_violin

############################################################
# 6. TOP1 violin by cell type
############################################################
Idents(merged_seurat) <- "celltype"

top1_celltype_df <- FetchData(
  merged_seurat,
  vars = c("TOP1", "celltype", "condition")
)

p_top1_celltype <- ggplot(top1_celltype_df, aes(x = celltype, y = TOP1, fill = celltype)) +
  geom_violin(scale = "width", trim = TRUE) +
  geom_boxplot(width = 0.12, outlier.size = 0.2, fill = "white") +
  theme_classic(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 60, hjust = 1),
    legend.position = "none"
  ) +
  labs(x = "", y = "TOP1 expression (expressing cells only)", title = "TOP1 across cell types")

ggsave(
  "Results/TOP1_by_celltype_violin.png",
  p_top1_celltype,
  width = 11,
  height = 5,
  dpi = 600
)

p_top1_celltype

############################################################
# 7. TOP1 violin by cell type split by condition
############################################################
p_top1_celltype_condition <- ggplot(
  top1_celltype_df,
  aes(x = condition, y = TOP1, fill = condition)
) +
  geom_violin(scale = "width", trim = TRUE) +
  geom_boxplot(width = 0.12, outlier.size = 0.2, fill = "white") +
  facet_wrap(~celltype, scales = "free_y") +
  
  stat_compare_means(
    method = "wilcox.test",
    label = "p.format",
    label.y = 1.8   # adjust this value
  ) +
  
  scale_fill_manual(values = c("Control" = "azure4", "AD" = "brown3")) +
  theme_classic(base_size = 10) +
  theme(
    legend.position = "top",
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 8)
  ) +
  labs(x = "", y = "TOP1 expression")
ggsave(
  "Results/TOP1_by_celltype_AD_Control_violin.png",
  p_top1_celltype_condition,
  width = 14,
  height = 8,
  dpi = 600
)

p_top1_celltype_condition

############################################################
# 8. Percentage of TOP1-positive cells by cell type and condition
############################################################
top1_pos_df <- FetchData(
  merged_seurat,
  vars = c("TOP1", "celltype", "condition", "sample_id")
) %>%
  mutate(TOP1_positive = TOP1 > 0)

prop_df <- top1_pos_df %>%
  group_by(celltype, condition) %>%
  summarise(
    positive_cells = sum(TOP1_positive),
    total_cells = n(),
    proportion = positive_cells / total_cells,
    .groups = "drop"
  )

p_prop <- ggplot(prop_df, aes(x = celltype, y = proportion, fill = condition)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  scale_fill_manual(values = c("Control" = "azure4", "AD" = "brown3")) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  theme_classic(base_size = 11) +
  theme(axis.text.x = element_text(angle = 60, hjust = 1)) +
  labs(x = "", y = "TOP1-positive cells (%)", title = "TOP1-positive proportion by cell type")

ggsave(
  "Results/TOP1_positive_proportion_by_celltype.png",
  p_prop,
  width = 12,
  height = 5,
  dpi = 600
)

p_prop

############################################################
# 9. Pseudobulk mean TOP1 per sample within each cell type
############################################################
obj <- merged_seurat
DefaultAssay(obj) <- "RNA"

if (!"data" %in% SeuratObject::Layers(obj[["RNA"]])) {
  obj <- SeuratObject::JoinLayers(obj)
}
mat <- SeuratObject::LayerData(obj[["RNA"]], layer = "data")

gene <- "TOP1"

pb_top1 <- tibble(
  expr = as.numeric(mat[gene, colnames(obj), drop = TRUE]),
  sample_id = obj$sample_id,
  condition = obj$condition,
  celltype = obj$celltype
) %>%
  group_by(sample_id, condition, celltype) %>%
  summarise(mean_expr = mean(expr), .groups = "drop")

sumdf_top1 <- pb_top1 %>%
  group_by(celltype, condition) %>%
  summarise(
    mean = mean(mean_expr),
    se = ifelse(n() > 1, sd(mean_expr) / sqrt(n()), NA_real_),
    n = n(),
    .groups = "drop"
  )

pvals_top1 <- pb_top1 %>%
  group_by(celltype) %>%
  summarise(
    p = tryCatch(wilcox.test(mean_expr ~ condition, exact = FALSE)$p.value,
                 error = function(e) NA_real_),
    .groups = "drop"
  ) %>%
  mutate(
    label = ifelse(
      is.na(p),
      "p = n/a",
      ifelse(p < 1e-4, "p < 1e-4", paste0("p = ", signif(p, 3)))
    )
  )

tops_top1 <- sumdf_top1 %>%
  group_by(celltype) %>%
  summarise(
    y_top = max(mean + ifelse(is.na(se), 0, se), na.rm = TRUE),
    .groups = "drop"
  )

ann_top1 <- left_join(pvals_top1, tops_top1, by = "celltype") %>%
  mutate(
    x = 1.5,
    y = y_top * 1.12
  )

p_pb_top1 <- ggplot() +
  geom_col(
    data = sumdf_top1,
    aes(x = condition, y = mean, fill = condition),
    width = 0.65
  ) +
  geom_errorbar(
    data = sumdf_top1,
    aes(x = condition, ymin = mean - se, ymax = mean + se),
    width = 0.15
  ) +
  geom_point(
    data = pb_top1,
    aes(x = condition, y = mean_expr, color = condition),
    position = position_jitter(width = 0.08, height = 0),
    size = 1.8,
    alpha = 0.9
  ) +
  geom_text(
    data = ann_top1,
    aes(x = x, y = y, label = label),
    inherit.aes = FALSE,
    size = 2.8,
    fontface = "bold"
  ) +
  facet_wrap(~celltype, scales = "free_y") +
  scale_fill_manual(values = c("Control" = "azure4", "AD" = "brown3"), name = "Condition") +
  scale_color_manual(values = c("Control" = "azure4", "AD" = "brown3"), guide = "none") +
  theme_minimal(base_size = 10) +
  labs(x = "", y = "Mean log-normalized TOP1 expression") +
  theme(
    legend.position = "top",
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 8)
  )

ggsave(
  "Results/TOP1_pseudobulk_by_celltype.tif",
  p_pb_top1,
  width = 14,
  height = 8,
  dpi = 600
)

p_pb_top1


