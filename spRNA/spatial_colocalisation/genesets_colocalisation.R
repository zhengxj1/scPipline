# ==============================================================================
# Pipeline: Spatial Transcriptomics Gene Module Profiling & Spatial Correlation
# Input: Seurat spatial objects list, Gene module definition table
# Output: AUCell module scores, Filtered cancer spots, Subtype comparisons, 
#         Per-sample & Cross-sample spatial correlation heatmaps
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(AUCell)
  library(GSEABase)
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(ggpubr)
  library(rstatix)
  library(pheatmap)
  library(RColorBrewer)
  library(Hmisc)
})

# ------------------------------------------------------------------------------
# 1. 基因集（Gene Modules）格式化
# ------------------------------------------------------------------------------
# 输入为包含两列的数据框: 'cluster' (模块编号/名称) 与 'gene' (基因符号)
format_gene_modules <- function(module_df) {
  gene_set_list <- lapply(unique(module_df$cluster), function(cls) {
    genes <- unique(module_df$gene[module_df$cluster == cls])
    GeneSet(genes, setName = paste0("GM_", cls))
  })
  GeneSetCollection(gene_set_list)
}

# ------------------------------------------------------------------------------
# 2. AUCell 空间模块活性打分并封装进 Seurat 对象
# ------------------------------------------------------------------------------
score_spatial_modules <- function(seu_obj, gene_set_coll, assay = "SCT", n_cores = 4) {
  expr_mat <- GetAssayData(seu_obj, assay = assay)
  
  # 按照每个 Spot 的基因表达秩次计算前 5% 基因的 AUC 曲线下面积
  rankings <- AUCell_buildRankings(expr_mat, nCores = n_cores, plotStats = FALSE)
  valid_sets <- subsetGeneSets(gene_set_coll, rownames(expr_mat))
  auc_res <- AUCell_calcAUC(valid_sets, rankings, aucMaxRank = ceiling(0.05 * nrow(rankings)))
  
  # 转置矩阵并与 Seurat spots 对齐
  auc_mat <- as.data.frame(t(getAUC(auc_res)))
  auc_mat <- auc_mat[colnames(seu_obj), , drop = FALSE]
  
  # 写入 meta.data
  seu_obj <- AddMetaData(seu_obj, metadata = auc_mat)
  
  # 封装为降维对象，方便空间投影可视化
  dim_reduc <- CreateDimReducObject(
    embeddings = as.matrix(auc_mat),
    key = "GM_",
    assay = assay
  )
  seu_obj[["gene_modules"]] <- dim_reduc
  return(seu_obj)
}

# ------------------------------------------------------------------------------
# 3. 基于细胞反卷积丰度与病理注释过滤 Spots (提取纯肿瘤微区)
# ------------------------------------------------------------------------------
filter_target_spots <- function(seu_obj, 
                                deconv_reduction = "stereoscope", 
                                target_celltype = "Epithelial_cancer", 
                                min_abundance = 0.1, 
                                remove_annotations = c("Necrosis", "Artefact", "Normal Gland", 
                                                       "Normal + stroma + lymphocytes",
                                                       "Stroma + adipose tissue", "", "NA")) {
  # 提取反卷积细胞比例
  cell_weights <- Embeddings(seu_obj, reduction = deconv_reduction)
  
  if (!target_celltype %in% colnames(cell_weights)) {
    stop("目标细胞类型未在反卷积结果中找到。")
  }
  
  # 丰度阈值过滤
  is_target <- cell_weights[, target_celltype] > min_abundance
  
  # 病理分类过滤（若元数据中包含病理标签）
  if ("Classification" %in% colnames(seu_obj@meta.data)) {
    is_valid_pathology <- !seu_obj$Classification %in% remove_annotations
    valid_barcodes <- colnames(seu_obj)[is_target & is_valid_pathology]
  } else {
    valid_barcodes <- colnames(seu_obj)[is_target]
  }
  
  subset(seu_obj, cells = valid_barcodes)
}

# ------------------------------------------------------------------------------
# 4. 跨样本/跨亚型模块活性差异统计与箱线图展示
# ------------------------------------------------------------------------------
compare_module_activities <- function(seu_list, group_var = "subtype") {
  # 提取所有样本的模块打分长表格
  df_combined <- bind_rows(lapply(names(seu_list), function(sid) {
    obj <- seu_list[[sid]]
    gm_cols <- grep("^GM_", colnames(obj@meta.data), value = TRUE)
    
    obj@meta.data %>%
      dplyr::select(all_of(c(group_var, gm_cols))) %>%
      mutate(sample_id = sid) %>%
      pivot_longer(cols = all_of(gm_cols), names_to = "Module", values_to = "AUC")
  }))
  
  # 差异假设检验 (t-test / Wilcoxon + BH 校正)
  stat_res <- df_combined %>%
    group_by(Module) %>%
    t_test(as.formula(paste0("AUC ~ ", group_var)), p.adjust.method = "none") %>%
    mutate(p.adj = p.adjust(p, method = "BH"))
  
  # 绘制分面箱线图
  p <- ggplot(df_combined, aes_string(x = group_var, y = "AUC", fill = group_var)) +
    geom_boxplot(outlier.size = 0.1, alpha = 0.8) +
    facet_wrap(~ Module, scales = "free_y", nrow = 1) +
    stat_compare_means(method = "t.test", label = "p.signif", hide.ns = TRUE) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  list(stats = stat_res, plot = p, data = df_combined)
}

# ------------------------------------------------------------------------------
# 5.1 单样本内部计算模块空间相关性 (Per-Sample Correlation)
# ------------------------------------------------------------------------------
calc_sample_module_cor <- function(seu_obj) {
  gm_cols <- grep("^GM_", colnames(seu_obj@meta.data), value = TRUE)
  mat <- seu_obj@meta.data[, gm_cols, drop = FALSE]
  
  # 计算单个切片内部的 Pearson 相关系数与显著性
  cor_res <- Hmisc::rcorr(as.matrix(mat), type = "pearson")
  r_mat <- cor_res$r
  p_mat <- cor_res$P
  
  diag(r_mat) <- NA
  diag(p_mat) <- NA
  
  # 展开为表格并进行去重与多重检验校正
  r_df <- as.data.frame(r_mat) %>%
    rownames_to_column("module_A") %>%
    pivot_longer(-module_A, names_to = "module_B", values_to = "pearson_r")
  
  p_df <- as.data.frame(p_mat) %>%
    rownames_to_column("module_A") %>%
    pivot_longer(-module_A, names_to = "module_B", values_to = "p_val")
  
  left_join(r_df, p_df, by = c("module_A", "module_B")) %>%
    filter(!is.na(pearson_r)) %>%
    mutate(
      pair_id = ifelse(module_A < module_B, 
                       paste0(module_A, "_vs_", module_B), 
                       paste0(module_B, "_vs_", module_A))
    ) %>%
    distinct(pair_id, .keep_all = TRUE) %>%
    mutate(p_adj = p.adjust(p_val, method = "BH"))
}

# ------------------------------------------------------------------------------
# 5.2 按样本独立计算并绘制跨样本空间相关热图 (Cross-Sample Heatmap)
# ------------------------------------------------------------------------------
build_cross_sample_module_heatmap <- function(seu_list, 
                                              sample_meta = NULL, 
                                              p_cutoff = 0.05,
                                              output_pdf = NULL) {
  # 遍历每个样本独立计算
  all_cor_df <- bind_rows(lapply(names(seu_list), function(s_id) {
    df <- calc_sample_module_cor(seu_list[[s_id]])
    df$sample_id <- s_id
    df
  }))
  
  # 转换为 模块对 × 样本 矩阵
  r_mat <- all_cor_df %>%
    dplyr::select(pair_id, sample_id, pearson_r) %>%
    pivot_wider(names_from = sample_id, values_from = pearson_r) %>%
    column_to_rownames("pair_id") %>%
    as.matrix()
  
  padj_mat <- all_cor_df %>%
    dplyr::select(pair_id, sample_id, p_adj) %>%
    pivot_wider(names_from = sample_id, values_from = p_adj) %>%
    column_to_rownames("pair_id") %>%
    as.matrix()
  
  # 不显著的相关性填充为 NA（热图显示为灰色）
  plot_mat <- r_mat
  plot_mat[padj_mat > p_cutoff | is.na(padj_mat)] <- NA
  
  # 对齐样本元数据
  if (!is.null(sample_meta)) {
    common_samples <- intersect(colnames(plot_mat), rownames(sample_meta))
    plot_mat <- plot_mat[, common_samples, drop = FALSE]
    sample_meta <- sample_meta[common_samples, , drop = FALSE]
  }
  
  # 绘制跨样本对比热图
  p <- pheatmap(
    plot_mat,
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
    breaks = seq(-0.8, 0.8, length.out = 101),
    legend_breaks = seq(-0.8, 0.8, 0.4),
    annotation_col = sample_meta,
    na_col = "lightgrey",
    filename = output_pdf,
    width = 8,
    height = max(4, nrow(plot_mat) * 0.25)
  )
  
  return(list(r_matrix = r_mat, padj_matrix = padj_mat, full_df = all_cor_df, plot = p))
}


gene_modules <- format_gene_modules(module_df)

se.list <- lapply(se.list, function(obj) {
  score_spatial_modules(
    seu_obj = obj, 
    gene_set_coll = gene_modules, 
    assay = "SCT", 
    n_cores = 4
  )
})

se.list_sub <- lapply(se.list, function(obj) {
  filter_target_spots(
    seu_obj = obj,
    deconv_reduction = "stereoscope",          # 反卷积降维名称
    target_celltype = "Epithelial_cancer",      # 目标细胞类型名称
    min_abundance = 0.1,                        # 丰度阈值（10%）
    remove_annotations = c("Necrosis", "Artefact", "Normal Gland", "NA", "")
  )
})

comp_res <- compare_module_activities(
  seu_list = se.list_sub, 
  group_var = "subtype"
)

sample_metadata <- data.frame(
  row.names = names(se.list_sub),
  Subtype = c("TNBC", "TNBC", "TNBC", "TNBC", "ER+", "ER+")
)

# 运行计算并输出热图
coloc_heatmap_res <- build_cross_sample_module_heatmap(
  seu_list = se.list_sub,
  sample_meta = sample_metadata,
  p_cutoff = 0.05,
  output_pdf = "output/02_cross_sample_module_correlation.pdf"
)

SpatialDimPlot(se.list_sub[[1]], reduction = "gene_modules", dims = c(3, 4))
