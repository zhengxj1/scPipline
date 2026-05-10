#1. load packages####
library(tidyverse)
library(biomaRt)
library(qs)
library(pacman)
library(reticulate)
library(Seurat,SeuratWrappers)
library(dplyr)
library(Matrix)
library(pacman)
library(future)
library(glue)
library(Seurat)
library(ComplexHeatmap)
library(circlize)
library(harmony)
library(SoupX)
library(scDblFinder)
library(celldex)
library(SingleR)
library(BiocParallel)
library(Seurat)
library(SeuratData)
library(patchwork)
library("wesanderson");library("yarrr");library("rcartocolor")





#functions 数据处理####
# 1. 获取基因注释
filter_genes_matrix <- function(expr_matrix, 
                         protein_coding_only = TRUE,
                         remove_mitochondrial = TRUE,
                         remove_ribosomal = TRUE, 
                         remove_xy = TRUE,
                         min_cpm = 1, 
                         min_samples = 0.1) {
  library(org.Hs.eg.db)
  # 获取基因注释
  detailed_info <- AnnotationDbi::select(org.Hs.eg.db,
                          keys = rownames(expr_matrix),
                          columns = c("SYMBOL", "GENETYPE", "CHR"),
                          keytype = "SYMBOL")
  
  
  # 计算CPM并过滤低表达基因
  cpm_matrix <- apply(expr_matrix, 2, function(x) (x/sum(x)) * 1e6)
  keep_expr <- rowSums(cpm_matrix >= min_cpm) >= (ncol(expr_matrix) * min_samples)
  filtered <- expr_matrix[keep_expr, ]
  # 构建过滤条件
  gene_info=detailed_info
  keep_conditions <- rep(TRUE, nrow(gene_info))
  if(protein_coding_only) {
    keep_conditions <- keep_conditions & (gene_info$GENETYPE == "protein-coding")
  }
  if(remove_ribosomal) {
    keep_conditions <- keep_conditions & !str_detect(gene_info$SYMBOL, "^RPS|^RPL|^MRPS|^MRPL|^MT")
  }
  
  if(remove_xy) {
    keep_conditions <- keep_conditions & !(gene_info$CHR %in% c("X", "Y"))
  }
  
  # 应用过滤
  keep_genes <- gene_info$SYMBOL[keep_conditions]
  final_matrix <- filtered[rownames(filtered) %in% keep_genes, ]
  
  # 输出统计信息
  cat("原始基因:", nrow(expr_matrix), 
      "→ 过滤后:", nrow(final_matrix), 
      "(", round(nrow(final_matrix)/nrow(expr_matrix)*100, 1), "%)\n")
  
  return(final_matrix)
}
filter_genes_gene <- function(gene, 
                         protein_coding_only = TRUE,
                         remove_mitochondrial = TRUE,
                         remove_ribosomal = TRUE, 
                         remove_xy = TRUE) {
  library(org.Hs.eg.db)
  # 获取基因注释
  detailed_info <- AnnotationDbi::select(org.Hs.eg.db,
                          keys = gene,
                          columns = c("SYMBOL", "GENENAME", "GENETYPE", 
                                      "CHR", "CHRLOC", "CHRLOCEND", 
                                      "ENSEMBL", "ENTREZID", "UNIPROT"),
                          keytype = "SYMBOL")
  # 构建过滤条件
  gene_info=detailed_info
  keep_conditions <- rep(TRUE, nrow(gene_info))
  if(protein_coding_only) {
    keep_conditions <- keep_conditions & (gene_info$GENETYPE == "protein-coding")
  }
  if(remove_ribosomal) {
    keep_conditions <- keep_conditions & !str_detect(gene_info$SYMBOL, "^RPS|^RPL|^MRPS|^MRPL|^MT")
  }
  
  if(remove_xy) {
    keep_conditions <- keep_conditions & !(gene_info$CHR %in% c("X", "Y"))
  }
  
  # 应用过滤
  keep_genes <- gene_info$SYMBOL[keep_conditions]
  return(keep_genes)
}
filter_genes_seurat <- function(obj, 
                                assay = "RNA",
                                protein_coding_only = TRUE,
                                remove_mitochondrial = TRUE,
                                remove_ribosomal = TRUE, 
                                remove_xy = TRUE,
                                min_cpm = 1, 
                                min_samples = 0.1) {
  library(org.Hs.eg.db)
  library(stringr)
  library(Seurat)
  library(Matrix)
  
  # 1. 获取原始矩阵（通常使用 counts 槽位计算 CPM）
  expr_matrix <- GetAssayData(obj, assay = assay, slot = "counts")
  all_genes <- rownames(obj)
  
  # 2. 获取基因注释信息
  # 注意：select 可能会返回一对多的匹配，这里取唯一值
  gene_info <- AnnotationDbi::select(org.Hs.eg.db,
                      keys = all_genes,
                      columns = c("SYMBOL", "GENETYPE", "CHR"),
                      keytype = "SYMBOL")
  # 处理重复匹配，保留第一条
  gene_info <- gene_info[!duplicated(gene_info$SYMBOL), ]
  
  # 3. 构建【生物学类别】过滤条件
  keep_bio <- rep(TRUE, nrow(gene_info))
  
  if(protein_coding_only) {
    keep_bio <- keep_bio & (!is.na(gene_info$GENETYPE) & gene_info$GENETYPE == "protein-coding")
  }
  
  # 移除核糖体及线粒体基因 (按照你之前的逻辑，MT 也放在这里)
  if(remove_ribosomal) {
    # 如果 remove_mitochondrial 也是 TRUE，这里正则匹配 MT 基因
    pattern <- "^RPS|^RPL|^MRPS|^MRPL"
    if(remove_mitochondrial) pattern <- paste0(pattern, "|^MT-")
    keep_bio <- keep_bio & !str_detect(gene_info$SYMBOL, pattern)
  }
  
  if(remove_xy) {
    keep_bio <- keep_bio & !(gene_info$CHR %in% c("X", "Y"))
  }
  
  # 获取通过生物学过滤的基因名
  bio_pass_genes <- gene_info$SYMBOL[keep_bio]
  
  # 4. 构建【表达量】过滤条件 (基于 CPM)
  # 使用 Matrix 库的方法处理稀疏矩阵以节省内存
  cell_sums <- colSums(expr_matrix)
  # 计算哪些基因在至少 min_samples 比例的细胞中 CPM >= min_cpm
  # 这里逻辑：count / cell_sum * 1e6 >= min_cpm  => count >= (min_cpm * cell_sum / 1e6)
  pass_count <- rowSums(expr_matrix >= (min_cpm * cell_sums / 1e6))
  expr_pass_genes <- all_genes[pass_count >= (ncol(obj) * min_samples)]
  
  # 5. 取交集并过滤 Seurat 对象
  final_genes <- intersect(bio_pass_genes, expr_pass_genes)
  
  # 这一步是关键：直接对 Seurat 对象取子集
  filtered_obj <- obj[final_genes, ]
  
  # 输出统计
  cat("--- 过滤统计 ---\n")
  cat("原始基因总数:", length(all_genes), "\n")
  cat("通过生物学过滤:", length(bio_pass_genes), "\n")
  cat("通过表达量过滤:", length(expr_pass_genes), "\n")
  cat("最终保留基因:", length(final_genes), "\n")
  cat("保留比例:", round(length(final_genes)/length(all_genes)*100, 2), "%\n")
  
  return(filtered_obj)
}

filter_patient_specific_genes <- function(obj, threshold = 0.8, whitelist = NULL, assay = "RNA") {
  message("Step 1: Calculating patient-level expression matrix...")
  # 获取 Raw Counts
  counts <- Seurat::GetAssayData(obj, assay = assay, slot = "counts")
  idents <- obj$orig.ident
  # 计算每个病人的 Sum Counts (Pseudobulk)
  freq_pt <- sapply(unique(idents), function(x) {
    return(Matrix::rowSums(counts[, idents == x, drop = FALSE]))
  })
  message("Step 2: Normalizing and calculating Gini coefficients...")
  # CPM 标准化 (Log)
  freq_pt_cpm <- edgeR::cpm(freq_pt, log = TRUE, prior.count = 1)
  # 计算 Gini 系数
  gini_pt <- apply(freq_pt_cpm, 1, reldist::gini)
  # 识别病人特异性基因
  pt_specific_genes <- names(which(gini_pt > threshold))
  # 执行白名单保护
  if (!is.null(whitelist)) {
    protected <- intersect(pt_specific_genes, whitelist)
    if (length(protected) > 0) {
      message(paste("Protecting", length(protected), "genes in whitelist..."))
      pt_specific_genes <- setdiff(pt_specific_genes, whitelist)
    }
  }
  message(paste("Total genes to remove:", length(pt_specific_genes)))
  genes_to_keep <- setdiff(rownames(obj), pt_specific_genes)
  obj_filtered <- subset(obj, features = genes_to_keep)
  return(obj_filtered)
}

run_seurat <- function(sc) {
  sc <-sc%>% NormalizeData() %>%
    FindVariableFeatures(nfeatures = 3000)%>%
    ScaleData() %>%  
    RunPCA()  %>%
    return(sc)
}

cell_cycle=function(data){
  print("input sp= Human or M")
  sp='Human'
  s.genes <- cc.genes$s.genes
  g2m.genes <- cc.genes$g2m.genes
  if(sp=='Human'){
    s.genes <- cc.genes$s.genes
    g2m.genes <- cc.genes$g2m.genes}else{
      s.genes <- str_to_title(cc.genes$s.genes)
      g2m.genes <-str_to_title (cc.genes$g2m.genes)
    }
  data <- CellCycleScoring(data, s.features = s.genes, g2m.features = g2m.genes, set.ident = TRUE)
  data $CC.Difference <- data$S.Score - data$G2M.Score
  return(data)
}

doublet_detection <- function(scRNA_obj, dbr_threshold =NULL) {
  scRNA_list <- Seurat::SplitObject(scRNA_obj, split.by = "orig.ident")
  for(i in 1:length(scRNA_list)){
    sce <- Seurat::as.SingleCellExperiment(scRNA_list[[i]])
    sce <- scDblFinder::scDblFinder(sce, dbr = dbr_threshold)
    scRNA_list[[i]] <- Seurat::as.Seurat(sce, data = NULL, project = levels(scRNA_list[[i]]))
    scRNA_list[[i]]$ident <- NULL
  }
  sc=merge(scRNA_list[[1]],scRNA_list[-1])
  return(sc)
}


basic_qc_v5 <- function(input_sce, cols = NULL, mt = 20, rb = 50, hb = 1) {
  # 创建QC文件夹（如果不存在）
  qc_dir <- "qc"
  if (!dir.exists(qc_dir)) {
    dir.create(qc_dir)
    message("Created QC directory: ", qc_dir)
  }
  
  # 计算并打印线粒体基因
  mito_genes <- rownames(input_sce)[grep("^MT-", rownames(input_sce), ignore.case = T)] 
  print(mito_genes)
  
  # 更新线粒体基因比例计算
  input_sce[["pct_counts_mt"]] <- PercentageFeatureSet(input_sce, pattern = "^MT-")
  fivenum(input_sce$pct_counts_mt)
  
  # 计算并打印核糖体基因
  ribo_genes <- rownames(input_sce)[grep("^RP[SL]", rownames(input_sce), ignore.case = T)]
  print(ribo_genes)
  
  # 更新核糖体基因比例计算
  input_sce[["pct_counts_rb"]] <- PercentageFeatureSet(input_sce, pattern = "^RP[SL]")
  fivenum(input_sce$pct_counts_rb)
  
  # 计算并打印红血细胞基因
  Hb_genes <- rownames(input_sce)[grep("^HB[^(P)]", rownames(input_sce), ignore.case = T)]
  print(Hb_genes)
  
  # 更新血红蛋白基因比例计算
  input_sce[["pct_counts_hb"]] <- PercentageFeatureSet(input_sce, pattern = "^HB[^(P)]")
  fivenum(input_sce$pct_counts_hb)
  
  # 可视化QC指标
  feats <- c("nFeature_RNA", "nCount_RNA", "pct_counts_mt", "pct_counts_rb", "pct_counts_hb")
  p1 <- VlnPlot(input_sce, group.by = "orig.ident", features = feats, 
                pt.size = 0, ncol = 1, cols = cols) + NoLegend()
  w <- length(unique(input_sce$orig.ident)) / 3 + 5
  
  # 保存到QC文件夹
  ggsave(filename = file.path(qc_dir, "Vlnplot1.pdf"), 
         plot = p1, width = w, height = 20)
  
  # 高表达基因分析
  input_sce.filt <- input_sce
  C <- LayerData(subset(input_sce.filt, downsample = 100), layer = "counts", assay = "RNA")
  C_percent <- Matrix::t(Matrix::t(C) / Matrix::colSums(C)) * 100
  median_expression <- apply(C_percent, 1, median)
  top50_genes <- names(sort(median_expression, decreasing = TRUE)[1:50])
  top50_matrix <- as.matrix(Matrix::t(C_percent[top50_genes, ]))
  # 保存到QC文件夹
  pdf(file.path(qc_dir, "TOP50_most_expressed_gene.pdf"), width = 14)
  boxplot(top50_matrix,
          cex.axis = 0.6, las = 1, 
          col = scales::hue_pal()(50), 
          horizontal = TRUE,
          xlab = "% Total Count per Cell")
  dev.off()
  rm(C)
  
  # 根据QC指标过滤细胞
  input_sce.filt <- subset(input_sce.filt, 
                           subset = pct_counts_mt < mt & 
                             pct_counts_rb < rb & 
                             pct_counts_hb < hb)
  
  # 可视化过滤后的结果
  p1_filtered <- VlnPlot(input_sce.filt, group.by = "orig.ident", 
                         features = feats, pt.size = 0, ncol = 1, cols = cols) + 
    NoLegend()
  w <- length(unique(input_sce.filt$orig.ident)) / 3 + 5
  
  # 保存到QC文件夹
  ggsave(filename = file.path(qc_dir, "Vlnplot1_filtered.pdf"), 
         plot = p1_filtered, width = w, height = 20)  
  
  return(input_sce.filt) 
}

celltype_celltype_table <- function(adata, celltype1, celltype2) {
  if (inherits(adata, "Seurat")) {
    metadata <- adata@meta.data
  } else {
    metadata <- adata
  }  
  # 验证列是否存在
  if (!celltype1 %in% colnames(metadata)) {
    stop(paste("Column", celltype1, "not found in metadata"))
  }
  if (!celltype2 %in% colnames(metadata)) {
    stop(paste("Column", celltype2, "not found in metadata"))
  }
  total_counts <- table(metadata[[celltype1]])
  table_df <- data.frame(
    "Total Cells" = as.numeric(total_counts),
    row.names = names(total_counts),
    check.names = FALSE
  )
  cross_counts <- as.data.frame.matrix(
    table(metadata[[celltype1]], metadata[[celltype2]])
  )
  result_df <- cbind(table_df, cross_counts)
  result_df <- data.frame(
    `Cell Type` = rownames(result_df), 
    result_df,
    row.names = NULL,
    check.names = FALSE
  )
  colnames(result_df)[1] <- celltype1
  return(result_df)
}

degs_by_celltype <- function(seu,
                             celltype_col = "cell.type",
                             group_col    = "group",
                             control_lab  = "Control",
                             treat_lab    = "Treatment",
                             logfc_thr_keep = 0.25,
                             padj_thr_keep  = 0.05) {
  
  if (!celltype_col %in% colnames(seu@meta.data)) {
    stop(sprintf("在 seu@meta.data 中找不到列：%s", celltype_col))
  }
  if (!group_col %in% colnames(seu@meta.data)) {
    stop(sprintf("在 seu@meta.data 中找不到列：%s", group_col))
  }
  grp_vals <- unique(seu@meta.data[[group_col]])
  if (!all(c(control_lab, treat_lab) %in% grp_vals)) {
    stop(sprintf("在 %s 列中找不到指定组别：%s / %s",
                 group_col, control_lab, treat_lab))
  }
  all_res <- data.frame()
  for (ct in unique(seu@meta.data[[celltype_col]])) {
    message("---- 正在分析细胞类型: ", ct)
    
    # 取该 cell type 的细胞条目（以 meta.data 的行名作为细胞名）
    cells_ct <- rownames(seu@meta.data[seu@meta.data[[celltype_col]] == ct, ])
    
    # 如果该 cell type 一个细胞都没有（通常不会发生），跳过
    if (length(cells_ct) == 0) next
    
    # 从原对象中抽取该 cell type 的子集
    seu_ct <- subset(seu, cells = cells_ct)
    
    # 将分组列设置为 Idents，便于后续 FindMarkers 按组比较
    Idents(seu_ct) <- seu_ct@meta.data[[group_col]]
    
    # 保险：如果该 cell type 中有某一组不存在，跳过，避免报错
    n_ctrl <- sum(Idents(seu_ct) == control_lab)
    n_trt  <- sum(Idents(seu_ct) == treat_lab)
    if (n_ctrl == 0 | n_trt == 0) {
      message(sprintf("    跳过：%s 组内某个分组无细胞（%s=%d, %s=%d）",
                      ct, control_lab, n_ctrl, treat_lab, n_trt))
      next
    }
    
    # 做差异分析：Treatment vs Control
    # 说明：
    #   - ident.1 = treat_lab, ident.2 = control_lab
    #   - avg_log2FC > 0 表示 Treatment 表达更高
    #   - logfc.threshold 设 0：不在这里先砍阈值，统一在下游用 logfc_thr_keep 过滤
    res <- FindMarkers(seu_ct,
                       ident.1 = treat_lab,
                       ident.2 = control_lab,
                       test.use = "wilcox",
                       logfc.threshold = 0,
                       min.pct = 0.1,
                       only.pos = FALSE)
    res$group_compare= paste0( treat_lab,"_vs_",control_lab)
    # 如果没有任何基因通过内部筛选（例如 min.pct），则跳过
    if (nrow(res) == 0) next
    
    # 补充“基因名”和“细胞类型”两列，便于跨 cell type 合并
    res$gene <- rownames(res)
    res$cell_type <- ct
    
    # 合并到总表
    all_res <- rbind(all_res, res)
    # 
    
  }
  
  if (nrow(all_res) == 0) {
    warning("没有得到任何差异结果（检查分组、min.pct、细胞数量等设置）。")
    # 同样返回结构，但为空
    all_res$change <- character(0)
    return(list(all = all_res, sig = all_res))
  }
  # 逻辑：
  #   1) 先判断显著性（FDR）：p_val_adj < padj_thr_keep
  #   2) 在显著的前提下，判断 log2FC 大小：>= 阈值（up）、<= -阈值（down）
  #   3) 其他一律记为 "no_change"（含不显著、未达 fold-change、或 p_val_adj 为 NA）
  all_res <- all_res %>%
    mutate(
      change = case_when(
        !is.na(p_val_adj) & p_val_adj < padj_thr_keep & avg_log2FC >=  logfc_thr_keep ~ "up",
        !is.na(p_val_adj) & p_val_adj < padj_thr_keep & avg_log2FC <= -logfc_thr_keep ~ "down",
        TRUE ~ "no_change"
      )
    )
  sig_res <- all_res %>% filter(change %in% c("up", "down"))
  
  # 返回：全部结果（含 change）与显著子集
  return(list(all = all_res, sig = sig_res))
}

add_meta_from_dict_to_seurat <- function(seurat_obj, meta) {
  # Ensure 'meta' is a data frame
  if (!is.data.frame(meta)) {
    stop("The 'meta' argument should be a data frame.")
  }
  
  # Ensure the 'orig.ident' column exists in both meta and Seurat object
  if (!"orig.ident" %in% colnames(meta)) {
    stop("'orig.ident' column not found in meta data.")
  }
  if (!"orig.ident" %in% colnames(seurat_obj@meta.data)) {
    stop("'orig.ident' column not found in Seurat object.")
  }
  # 检查重复的orig.ident
  if (any(duplicated(meta$orig.ident))) {
    warning("Duplicate 'orig.ident' values found in meta. Using first occurrence.")
    meta <- meta[!duplicated(meta$orig.ident), ]
  }
  # Map all columns from meta to Seurat's meta.data
  for (colname in colnames(meta)) {
    if (colname != "orig.ident") {
      # Perform the mapping based on 'orig.ident'
      seurat_obj@meta.data[[colname]] <- meta[[colname]][match(seurat_obj@meta.data$orig.ident, meta$orig.ident)]
    }
  }
  
  return(seurat_obj)
}

func_translabel <- function(seurat_obj, 
                            target_col = "level3", #目标分层
                            source_col = "level2", #来源分层
                            filter_label = "Epithelial") {
  
  # 1. 安全检查：确保列名存在
  if (!all(c(target_col, source_col) %in% colnames(seurat_obj@meta.data))) {
    stop("错误：Seurat 对象的 metadata 中找不到指定的列名。")
  }
  
  # 2. 转换类型：确保 target_col 是字符型，避免 Factor 级别冲突
  seurat_obj@meta.data[[target_col]] <- as.character(seurat_obj@meta.data[[target_col]])
  
  # 3. 执行逻辑替换
  # 将 source_col 为指定标签（Epithelial）的细胞，在 target_col 中统一命名
  mask <- seurat_obj@meta.data[[source_col]] == filter_label
  seurat_obj@meta.data[[target_col]][mask] <- filter_label
  
  # 4. 打印执行摘要
  message("--- 标签转换完成 ---")
  message(paste0("已将所有 ", filter_label, " 细胞的 ", target_col, " 标签统一。"))
  print(table(seurat_obj@meta.data[[target_col]]))
  
  return(seurat_obj)
}

mediangene_summary <- function(seurat_obj, sample_column = "orig.ident") {
  if (!sample_column %in% names(seurat_obj@meta.data)) {
    stop("在metadata中找不到列: '", sample_column, "'")
  }
  
  meta_data <- seurat_obj@meta.data
  meta_data$sample <- meta_data[[sample_column]]
  
  summary_table <- meta_data %>%
    group_by(sample) %>%
    summarise(
      cells = n(),
      median_genes = median(nFeature_RNA, na.rm = TRUE),
      median_umi = median(nCount_RNA, na.rm = TRUE)
    ) %>%
    arrange(desc(cells))
  
  cat("=== Seurat对象样本统计 ===\n")
  print(summary_table, n = Inf)
  
  cat("\n总计细胞数:", ncol(seurat_obj), "\n")
  cat("样本数量:", length(unique(meta_data$sample)), "\n")
  
  return(invisible(as.data.frame(summary_table)))
}

select_cell <- function(seurat_obj, identities) {
  # 获取当前激活的细胞标识
  current_idents <- as.character(Idents(seurat_obj))
  
  # 检查输入的细胞群是否存在于数据中
  if (!all(identities %in% current_idents)) {
    stop("部分指定的细胞群在当前的 Idents 中不存在。")
  }
  
  # 选取匹配的细胞
  selected_cells <- WhichCells(seurat_obj, idents = identities)
  
  # 返回子集
  return(subset(seurat_obj, cells = selected_cells))
}

# 选择排除特定细胞群
drop_cell <- function(seurat_obj, identities) {
  # 获取当前激活的细胞标识
  current_idents <- as.character(Idents(seurat_obj))
  
  # 检查输入的细胞群是否存在于数据中
  if (!all(identities %in% current_idents)) {
    stop("部分指定的细胞群在当前的 Idents 中不存在。")
  }
  
  # 获取需要保留的细胞
  keep_idents <- setdiff(unique(current_idents), identities)
  kept_cells <- WhichCells(seurat_obj, idents = keep_idents)
  
  # 返回子集
  return(subset(seurat_obj, cells = kept_cells))
}

func_bar = function(var_df, var_x, var_fill, var_pos, var_cols, celltype) {
  # create barplot
  p1 = ggplot(var_df) +
    geom_bar(aes_string(x = var_x, fill = var_fill), position = var_pos) + 
    xlab("") + ylab("") + scale_fill_manual(values = var_cols) +
    theme(axis.ticks.x = element_blank(), axis.title.y = element_blank(), 
          panel.background = element_blank(),axis.title.x = element_blank(), 
          axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, margin = margin(2,0,0,0, "pt")), axis.ticks = element_blank(), 
          legend.title = element_blank())
  # theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
  #         legend.text = element_text(),
  #         panel.background = element_blank())
  
  # save the plot
  ggsave(p1, file = paste0(save_path, "/p_bar", celltype,"_", var_pos, "_", var_fill, "_", var_x, ".pdf"), width = 4, height = 3) #12, 6.5
  ggsave(p1, file = paste0(save_path, "/p_bar", celltype,"_", var_pos, "_", var_fill, "_", var_x, ".png"), width = 4, height = 3) #12, 6.5
  return(p1)
}

func_cluster_vst = function(tum_int = seu_object, var_split = var_split, dims = dims, k.param = k.param, markers1 = fts1, markers2 = fts2, 
                            markers3 = fts3, markers4 = fts4,
                            var_scale = var_scale,
                            cols = colors_canv,
                            ref_set = NULL,
                            save_path = save_path){
  
  DefaultAssay(tum_int) <- "RNA"
  message("splitting object....1/8")
  tum.sep.list   <- SplitObject(object = tum_int, split.by = var_split)
  reference.list <- tum.sep.list[names(tum.sep.list)]
  
  #var_regex = '^HLA-|^IG[HJKL]|^RNA|^MT|^RP'
  var_regex = "TR[ABDG][VDJ]|^IG[HJKL]|PLCG2"
  stress_sig = list(c("JUNB", "JUN", "FOS","FOSB", "DNAJB1", "HSPA1A", "HSPA1B", "CXCL8","CXCL1","HMOX1","SAT1","SOD2","CXCL3","AKR1C1","GAPDH","TXN","CXCL2","EDNRB","MEDAG","CD59",    
                      "EIF5A","CLEC2B","TXNRD1","TPI1","SERPINE1", "SLC43A3","PRDX1","PGAM1","WTAP","ADRM1","EIF3I","PRELID1","RAD23A",  
                      "TUBB","PSMB2","ATP1A1","MPZL1","NEAT1","PIM3","AKR1C2","HSPA5"))
  
  message("normalizing object....2/8")
  for (i in 1:length(tum.sep.list)) {
    message(i)
    reference.list[[i]] <- NormalizeData(reference.list[[i]])
    reference.list[[i]] <- AddModuleScore(reference.list[[i]], features = stress_sig, assay = "RNA", name = "stress_mod_rna")
    reference.list[[i]] <- FindVariableFeatures(reference.list[[i]], selection.method = "vst", nfeatures = 5000)
    reference.list[[i]]@assays$RNA@var.features = reference.list[[i]]@assays$RNA@var.features[!str_detect(reference.list[[i]]@assays$RNA@var.features, var_regex)]
    reference.list[[i]]@assays$RNA@var.features = reference.list[[i]]@assays$RNA@var.features[!reference.list[[i]]@assays$RNA@var.features %in% stress_sig]
  }}
  
heatmap_patient_custom_color = function(scdata, markers, highlight_genes, 
                                        group_col = "ANPY", 
                                        clinical_cols = c("Stage", "Grade"),
                                        group_custom_colors = NULL) { # 新增参数
  
  # 1. Pseudobulk 聚合
  mean_gene_exp <- AverageExpression(scdata, assays = 'RNA', slot = 'data', 
                                     features = markers, group.by = "orig.ident")$RNA %>% as.matrix()
  colnames(mean_gene_exp) <- gsub("[.-]", "_", colnames(mean_gene_exp))
  htdf <- t(scale(t(mean_gene_exp)))
  
  # 2. 提取临床信息
  patient_meta <- as.data.frame(scdata@meta.data) %>%
    dplyr::select(orig.ident, all_of(group_col), all_of(clinical_cols)) %>%
    # 2. 去重，确保每个病人只有一行
    distinct(orig.ident,.keep_all = T) %>%
    # 3. 核心修复：清除所有潜在的行名/索引
    remove_rownames() %>% 
    # 4. 重新将 orig.ident 设为行名
    column_to_rownames("orig.ident")
  
  patient_meta <- patient_meta[colnames(htdf), , drop = FALSE]
  
  # 3. 动态构建颜色列表
  col_list <- list()
  
  for (col_name in colnames(patient_meta)) {
    vec <- patient_meta[[col_name]]
    
    # 针对主分组 group_col 的特殊处理
    if (col_name == group_col && !is.null(group_custom_colors)) {
      col_list[[col_name]] <- group_custom_colors
    } else if (is.numeric(vec)) {
      # 连续变量渐变色
      col_list[[col_name]] <- colorRamp2(c(min(vec, na.rm=T), max(vec, na.rm=T)), c("white", "orange"))
    } else {
      # 离散变量自动分配颜色
      unique_vals <- sort(unique(as.character(vec)))
      col_list[[col_name]] <- setNames(brewer.pal(max(3, length(unique_vals)), "Pastel1")[1:length(unique_vals)], unique_vals)
    }
  }
  
  # 4. 构建顶部注释
  top_anno = HeatmapAnnotation(
    df = patient_meta,
    col = col_list,
    annotation_name_side = "right",
    simple_anno_size = unit(5, 'mm'),
    gap = unit(1, "mm")
  )
  
  # 5. 右侧基因标记
  gene_idx <- which(rownames(htdf) %in% highlight_genes)
  right_anno = rowAnnotation(
    mark_gene = anno_mark(at = gene_idx, labels = rownames(htdf)[gene_idx], 
                          labels_gp = gpar(fontsize = 10, fontface = "italic"))
  )
  
  # 6. 绘图
  col_fun = circlize::colorRamp2(
    breaks=c(-2, 0, 2), colors=c("navy", "white", "firebrick2"))
  
  p=Heatmap(htdf, name = "Z-score", col = col_fun,
            top_annotation = top_anno, right_annotation = right_anno,
            column_split = patient_meta[[group_col]],
            cluster_columns = TRUE, cluster_rows = TRUE,
            show_row_names = FALSE, show_column_names = F,
            show_row_dend=F,show_column_dend=F,
            column_names_gp = gpar(fontsize = 8),
            rect_gp = gpar(col = "white", lwd = 0.5),
            heatmap_legend_param = list(direction = "horizontal"))
  
  # 7. 保存
  pdf("Manual_Color_Heatmap.pdf", width = 8, height = 9)
  draw(p, heatmap_legend_side = "bottom", annotation_legend_side = "right")
  dev.off()
}
  
####VolcanoPlot####
VolcanoPlot <- function(allmarkers,project="ALL",combine=T){
  de_df=allmarkers  
  dir.create("./Allmakers and GSEA")
  dir.create("./Allmakers and GSEA/VolcanoPlot")
  x_metric = "diff_pct"
  de_df[, "diff_pct"] <- de_df[, "pct.1"] - de_df[, "pct.2"]
  de_df[, "-log10padj"] <- -log10(de_df[, "p_val_adj"])
  de_df[, "DE"] <- FALSE
  de_df[with(de_df, eval(rlang::parse_expr("p_val_adj < 0.05"))), "DE"] <- TRUE
  
  x_upper <- quantile(de_df[["avg_log2FC"]][is.finite(de_df[["avg_log2FC"]])], c(0.99, 1))
  x_lower <- quantile(de_df[["avg_log2FC"]][is.finite(de_df[["avg_log2FC"]])], c(0.01, 0))
  x_upper <- ifelse(x_upper[1] > 0, x_upper[1],x_upper[2])
  x_lower <- ifelse(x_lower[1] < 0, x_lower[1],x_lower[2])
  if (x_upper > 0 & x_lower < 0) {
    value_range <- min(abs(c(x_upper, x_lower)), na.rm = TRUE)
    x_upper <- value_range
    x_lower <- -value_range
  }
  de_df[, "border"] <- FALSE
  de_df[de_df[["avg_log2FC"]] > x_upper, "border"] <- TRUE
  de_df[de_df[["avg_log2FC"]] < x_lower, "border"] <- TRUE
  de_df[["score"]]=de_df[["avg_log2FC"]]
  de_df[de_df[["score"]] > x_upper, "score"] <- x_upper
  de_df[de_df[["score"]] <x_lower, "score"] <- x_lower
  de_df[, "y"] <- de_df[, "avg_log2FC"]
  de_df[, "x"] <- de_df[, "diff_pct"]
  de_df <- de_df[order(abs(de_df[, "avg_log2FC"]), decreasing = FALSE, na.last = FALSE), , drop = FALSE]
  de_df[, "distance"] <- de_df[, "x"]^2 + de_df[, "y"]^2
  if(!is.null(de_df$cluster)){
    top10 <- de_df%>% group_by(cluster) %>%  filter(avg_log2FC > 0& p_val_adj<0.05) %>%top_n(w =avg_log2FC, n = 10)
    top10_ <- de_df%>% group_by(cluster) %>%  filter(avg_log2FC < 0& p_val_adj<0.05) %>%top_n(w =-avg_log2FC, n = 10)
    top20=rbind(top10,top10_)}else{
      top10=top_n(de_df,w =avg_log2FC, n = 10)
      top10_=top_n(de_df,w =-avg_log2FC, n = 10)
      top20=rbind(top10,top10_)
      top20$cluster="TOP DEGs"
      de_df$cluster="TOP DEGs"
      top20$gene=row.names(top20)
    }
  jitter <- position_jitter(width = 0.002, height = 0.002, seed = 11)
  pt.size=1
  pt.alpha=1
  palette = "RdBu"
  cols.highlight = "black"
  sizes.highlight = 1
  alpha.highlight = 1
  stroke.highlight = 0.5
  nlabel = 5
  label.fg = "black"
  label.bg = "white"
  label.bg.r = 0.1
  label.size = 4
  aspect.ratio = NULL
  xlab =" diff_pct"
  ylab = "log2FC"
  theme_use = "theme_scp"
  theme_args = list()
  combine = TRUE
  nrow = NULL
  ncol = NULL
  byrow = TRUE
  library(ggrepel)
  library(scales)
  library(patchwork)
  rescale <- function(x, from = range(x, na.rm = TRUE, finite = TRUE), to = c(0, 1)) {
    if (zero_range(from) || zero_range(to)) {
      return(ifelse(is.na(x), NA, mean(to)))
    } else {
      return((x - from[1]) / diff(from) * diff(to) + to[1])
    }
  }
  plist <- list()
  if(is.null(de_df$cluster)){
    df <- de_df
    df$gene=row.names(df)
    group="TOP DEGs"}
  for (group in levels(de_df[["cluster"]])) {
    df <- de_df[de_df[["cluster"]] == group, ,drop = FALSE]
    if (nrow(df) == 0) {
      next}
    x_nudge <- diff(range(df$x)) * 0.05
    df[, "label"] <- FALSE
    features_label = dplyr::filter(top20,cluster==group)
    features_label = features_label$gene
    if (is.null(features_label)) {
      df[df[["y"]] >= 0, ][head(order(df[df[["y"]] >= 0, "distance"], decreasing = TRUE), nlabel), "label"] <- TRUE
      df[df[["y"]] < 0, ][head(order(df[df[["y"]] < 0, "distance"], decreasing = TRUE), nlabel), "label"] <- TRUE
    } else {
      df[df[["gene"]] %in% features_label, "label"] <- TRUE
    }
    p <- ggplot2::ggplot() +
      geom_point(data = df[!df[["DE"]] & !df[["border"]], , drop = FALSE], aes(x = x, y = y, color = score), size = pt.size, alpha = pt.alpha) +
      geom_point(data = df[!df[["DE"]] & df[["border"]], , drop = FALSE], aes(x = x, y = y, color = score), size = pt.size, alpha = pt.alpha, position = jitter) +
      geom_point(data = df[df[["DE"]] & !df[["border"]], , drop = FALSE], aes(x = x, y = y), color = cols.highlight, size = sizes.highlight + stroke.highlight, alpha = alpha.highlight) +
      geom_point(data = df[df[["DE"]] & df[["border"]], , drop = FALSE], aes(x = x, y = y), color = cols.highlight, size = sizes.highlight + stroke.highlight, alpha = alpha.highlight, position = jitter) +
      geom_point(data = df[df[["DE"]] & !df[["border"]], , drop = FALSE], aes(x = x, y = y, color =score), size = pt.size, alpha = pt.alpha) +
      geom_point(data = df[df[["DE"]] & df[["border"]], , drop = FALSE], aes(x = x, y = y, color = score), size = pt.size, alpha = pt.alpha, position = jitter) +
      geom_hline(yintercept = 0, color = "black", linetype = 1) +
      geom_vline(xintercept = 0, color = "grey", linetype = 2) +
      geom_text_repel(
        data = df[df[["label"]], , drop = FALSE], aes(x = x, y = y, label = gene),
        min.segment.length = 0, max.overlaps = 100, segment.colour = "grey40",
        color = label.fg, bg.color = label.bg, bg.r = label.bg.r, size = label.size, force = 20,
        nudge_x = ifelse(df[df[["label"]], "y"] >= 0, -x_nudge, x_nudge)
      ) +
      labs(x = xlab, y = ylab) +
      scale_color_gradientn(name = ifelse(x_metric == "diff_pct", "log2FC", "diff_pct"), colors = palette_scp(palette = palette),
                            values =rescale(unique(c(min(c(df[, "score"], 0), na.rm = TRUE), 0, max(df[, "score"], na.rm = TRUE)))),
                            guide = guide_colorbar(frame.colour = "black", ticks.colour = "black", barheight = 4, barwidth = 1, title.hjust = 0, order = 1)
      ) +
      scale_y_continuous(labels = abs) +
      facet_wrap(~cluster) +
      do.call(theme_use, theme_args) +
      theme(aspect.ratio = aspect.ratio)
    ggplot2::ggplot() +
      geom_point(data = df[!df[["DE"]] & !df[["border"]], , drop = FALSE], aes(x = x, y = y, color = score), size = pt.size, alpha = pt.alpha) +
      geom_point(data = df[!df[["DE"]] & df[["border"]], , drop = FALSE], aes(x = x, y = y, color = score), size = pt.size, alpha = pt.alpha, position = jitter) +
      geom_point(data = df[df[["DE"]] & !df[["border"]], , drop = FALSE], aes(x = x, y = y), color = cols.highlight, size = sizes.highlight + stroke.highlight, alpha = alpha.highlight) +
      geom_point(data = df[df[["DE"]] & df[["border"]], , drop = FALSE], aes(x = x, y = y), color = cols.highlight, size = sizes.highlight + stroke.highlight, alpha = alpha.highlight, position = jitter) +
      geom_point(data = df[df[["DE"]] & !df[["border"]], , drop = FALSE], aes(x = x, y = y, color =score), size = pt.size, alpha = pt.alpha) +
      geom_point(data = df[df[["DE"]] & df[["border"]], , drop = FALSE], aes(x = x, y = y, color = score), size = pt.size, alpha = pt.alpha, position = jitter) +
      geom_hline(yintercept = 0, color = "black", linetype = 1) +
      geom_vline(xintercept = 0, color = "grey", linetype = 2) +
      geom_text_repel(
        data = df[df[["label"]], , drop = FALSE], aes(x = x, y = y, label = gene),
        min.segment.length = 0, max.overlaps = 100, segment.colour = "grey40",
        color = label.fg, bg.color = label.bg, bg.r = label.bg.r, size = label.size, force = 20,
        nudge_x = ifelse(df[df[["label"]], "y"] >= 0, -x_nudge, x_nudge)
      ) +
      labs(x = xlab, y = ylab) +
      scale_color_gradientn(name = ifelse(x_metric == "diff_pct", "log2FC", "diff_pct"), colors = palette_scp(palette = palette),
                            values =rescale(unique(c(min(c(df[, "score"], 0), na.rm = TRUE), 0, max(df[, "score"], na.rm = TRUE)))),
                            guide = guide_colorbar(frame.colour = "black", ticks.colour = "black", barheight = 4, barwidth = 1, title.hjust = 0, order = 1)
      ) +
      scale_y_continuous(labels = abs) +
      facet_wrap(~cluster) +
      do.call(theme_use, theme_args) +
      theme(aspect.ratio = aspect.ratio)
    ggsave(file=paste(project,group,".pdf"),path="./Allmakers and GSEA/VolcanoPlot",width =5,height = 5)
    plist[[group]] <- p
  }
  if (isTRUE(combine)) {
    if (length(plist) > 1) {
      wrap_plots(plotlist = plist, nrow = nrow, ncol = ncol, byrow = byrow)
      ggsave(file=paste(project,"_all.pdf"),path="/Allmakers and GSEA/VolcanoPlot",width = 10) 
    }else {
      plot <- plist[[1]]
    }
    return(plot)
  } else {
    return(plist)
  }
}
heatmap_patient_custom_color = function(scdata, markers, highlight_genes, 
                                        group_col = "ANPY", 
                                        clinical_cols = c("Stage", "Grade"),
                                        group_custom_colors = NULL) { # 新增参数
  
  # 1. Pseudobulk 聚合
  mean_gene_exp <- AverageExpression(scdata, assays = 'RNA', slot = 'data', 
                                     features = markers, group.by = "orig.ident")$RNA %>% as.matrix()
  colnames(mean_gene_exp) <- gsub("[.-]", "_", colnames(mean_gene_exp))
  htdf <- t(scale(t(mean_gene_exp)))
  
  # 2. 提取临床信息
  patient_meta <- as.data.frame(scdata@meta.data) %>%
    dplyr::select(orig.ident, all_of(group_col), all_of(clinical_cols)) %>%
    # 2. 去重，确保每个病人只有一行
    distinct(orig.ident,.keep_all = T) %>%
    # 3. 核心修复：清除所有潜在的行名/索引
    remove_rownames() %>% 
    # 4. 重新将 orig.ident 设为行名
    column_to_rownames("orig.ident")
  
  patient_meta <- patient_meta[colnames(htdf), , drop = FALSE]
  
  # 3. 动态构建颜色列表
  col_list <- list()
  
  for (col_name in colnames(patient_meta)) {
    vec <- patient_meta[[col_name]]
    
    # 针对主分组 group_col 的特殊处理
    if (col_name == group_col && !is.null(group_custom_colors)) {
      col_list[[col_name]] <- group_custom_colors
    } else if (is.numeric(vec)) {
      # 连续变量渐变色
      col_list[[col_name]] <- colorRamp2(c(min(vec, na.rm=T), max(vec, na.rm=T)), c("white", "orange"))
    } else {
      # 离散变量自动分配颜色
      unique_vals <- sort(unique(as.character(vec)))
      col_list[[col_name]] <- setNames(brewer.pal(max(3, length(unique_vals)), "Pastel1")[1:length(unique_vals)], unique_vals)
    }
  }
  
  # 4. 构建顶部注释
  top_anno = HeatmapAnnotation(
    df = patient_meta,
    col = col_list,
    annotation_name_side = "right",
    simple_anno_size = unit(5, 'mm'),
    gap = unit(1, "mm")
  )
  
  # 5. 右侧基因标记
  gene_idx <- which(rownames(htdf) %in% highlight_genes)
  right_anno = rowAnnotation(
    mark_gene = anno_mark(at = gene_idx, labels = rownames(htdf)[gene_idx], 
                          labels_gp = gpar(fontsize = 10, fontface = "italic"))
  )
  
  # 6. 绘图
  col_fun = circlize::colorRamp2(
    breaks=c(-2, 0, 2), colors=c("navy", "white", "firebrick2"))
  
  p=Heatmap(htdf, name = "Z-score", col = col_fun,
            top_annotation = top_anno, right_annotation = right_anno,
            column_split = patient_meta[[group_col]],
            cluster_columns = TRUE, cluster_rows = TRUE,
            show_row_names = FALSE, show_column_names = F,
            show_row_dend=F,show_column_dend=F,
            column_names_gp = gpar(fontsize = 8),
            rect_gp = gpar(col = "white", lwd = 0.5),
            heatmap_legend_param = list(direction = "horizontal"))
  
  # 7. 保存
  pdf("Manual_Color_Heatmap.pdf", width = 8, height = 9)
  draw(p, heatmap_legend_side = "bottom", annotation_legend_side = "right")
  dev.off()
}
####theme####
theme_science <- function(base_size = 12, base_family = "sans") {
  theme_classic(base_size = base_size, base_family = base_family) %+replace%
    theme(
      # 1. 坐标轴与刻度线：纯黑，且比默认的稍微粗一点点，显得更有质感
      axis.line = element_line(color = "black", linewidth = 0.6),
      axis.ticks = element_line(color = "black", linewidth = 0.6),
      axis.ticks.length = unit(0.2, "cm"),
      
      # 2. 坐标轴文字：纯黑（ggplot默认是灰色的，顶刊大忌），大小适中
      axis.text = element_text(color = "black", size = base_size),
      axis.text.x = element_text(margin = margin(t = 5),angle = 90, hjust = 1),
      axis.text.y = element_text(margin = margin(r = 5)),
      
      # 3. 坐标轴标题：加粗，显得有分量
      axis.title = element_text(color = "black", face = "bold", size = base_size + 2),
      axis.title.x = element_text(margin = margin(t = 10)),
      axis.title.y = element_text(margin = margin(r = 10), angle = 90),
      
      # 4. 图例设置：去背景，标题加粗
      legend.background = element_blank(),
      legend.key = element_blank(),
      legend.title = element_text(face = "bold", size = base_size),
      legend.text = element_text(size = base_size),
      
      # 5. 分面标签（Facet Strip）：去背景框，文字加粗（针对多面板图）
      strip.background = element_blank(),
      strip.text = element_text(color = "black", face = "bold", size = base_size + 2),
      
      # 6. 画布与网格：绝对干净，不允许任何网格线存在
      panel.background = element_rect(fill = "white", color = NA),
      plot.background = element_rect(fill = "white", color = NA),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      
      # 7. 整体标题：居中加粗
      plot.title = element_text(face = "bold", size = base_size + 4, hjust = 0.5, margin = margin(b = 10)),
      plot.subtitle = element_text(size = base_size, hjust = 0.5, margin = margin(b = 10))
    )
}
theme_dimplot=function(aspect.ratio = NULL, base_size = 12, ...) {
  text_size_scale <- base_size / 12
  args1 <- list(
    aspect.ratio = aspect.ratio,
    text = element_text(size = 12 * text_size_scale, color = "black"),
    plot.title = element_text(size = 14 * text_size_scale, colour = "black", vjust = 1),
    plot.subtitle = element_text(size = 13 * text_size_scale, hjust = 0, margin = margin(b = 3)),
    plot.background = element_rect(fill = "white", color = "white"),
    axis.line = element_blank(),
    axis.title = element_text(size = 13 * text_size_scale, colour = "black"),
    axis.text = element_text(size = 12 * text_size_scale, colour = "black"),
    strip.text = element_text(size = 12.5 * text_size_scale, colour = "black", hjust = 0.5, margin = margin(3, 3, 3, 3)),
    strip.background = element_rect(fill = "transparent", linetype = 0),
    strip.switch.pad.grid = unit(-1, "pt"),
    strip.switch.pad.wrap = unit(-1, "pt"),
    strip.placement = "outside",
    legend.title = element_text(size = 12 * text_size_scale, colour = "black", hjust = 0),
    legend.text = element_text(size = 11 * text_size_scale, colour = "black"),
    legend.key = element_rect(fill = "transparent", color = "transparent"),
    legend.background = element_blank(),
    panel.background = element_rect(fill = "white", color = "white"),
    panel.border = element_rect(fill = "transparent", colour = "black", linewidth = 1),
    complete = TRUE
  )
  args2 <- as.list(match.call())[-1]
  call.envir <- parent.frame(1)
  args2 <- lapply(args2, function(arg) {
    if (is.symbol(arg)) {
      eval(arg, envir = call.envir)
    } else if (is.call(arg)) {
      eval(arg, envir = call.envir)
    } else {
      arg
    }
  })
  for (n in names(args2)) {
    args1[[n]] <- args2[[n]]
  }
  args <- args1[names(args1) %in% formalArgs(theme)]
  out <- do.call(
    what = theme,
    args = args
  )
  return(out)
}
theme_blank <- function(add_coord = TRUE, xlen_npc = 0.15, ylen_npc = 0.15, xlab = "", ylab = "", lab_size = 12, ...) {
  if (isTRUE(add_coord) && isTRUE(xlab != "")) {
    x_space <- lab_size + 2
  } else {
    x_space <- 0
  }
  if (isTRUE(add_coord) && isTRUE(ylab != "")) {
    y_space <- lab_size + 2
  } else {
    y_space <- 0
  }
  library(grid)
  args1 <- list(
    panel.border = element_blank(),
    panel.grid = element_blank(),
    axis.title = element_blank(),
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    axis.text = element_blank(),
    legend.background = element_blank(),
    legend.box.margin = margin(0, 0, 0, 0),
    legend.margin = margin(0, 0, 0, 0),
    plot.margin = margin(0, 0, x_space, y_space, unit = "points"),
    complete = FALSE
  )
  args2 <- as.list(match.call())[-1]
  call.envir <- parent.frame(1)
  args2 <- lapply(args2, function(arg) {
    if (is.symbol(arg)) {
      eval(arg, envir = call.envir)
    } else if (is.call(arg)) {
      eval(arg, envir = call.envir)
    } else {
      arg
    }
  })
  for (n in names(args2)) {
    args1[[n]] <- args2[[n]]
  }
  args <- args1[names(args1) %in% formalArgs(theme)]
  out <- do.call(
    what = theme,
    args = args
  )
  if (isTRUE(add_coord)) {
    g <- grobTree(gList(
      linesGrob(x = unit(c(0, xlen_npc), "npc"), y = unit(c(0, 0), "npc"), arrow = arrow(length = unit(0.02, "npc")), gp = gpar(lwd = 2)),
      textGrob(label = xlab, x = unit(0, "npc"), y = unit(0, "npc"), vjust = 4 / 3, hjust = 0, gp = gpar(fontsize = lab_size)),
      linesGrob(x = unit(c(0, 0), "npc"), y = unit(c(0, ylen_npc), "npc"), arrow = arrow(length = unit(0.02, "npc")), gp = gpar(lwd = 2)),
      textGrob(label = ylab, x = unit(0, "npc"), y = unit(0, "npc"), vjust = -2 / 3, hjust = 0, rot = 90, gp = gpar(fontsize = lab_size))
    ))
    return(list(
      list(annotation_custom(g)),
      list(theme_scp() + out),
      list(coord_cartesian(clip = "off"))
    ))
  } else {
    return(list(
      list(theme_scp() + out)
    ))
  }
}
zxj_theme_light=function(){theme_light(base_size = 15)+labs(title = "TNFA_SIGNALING_VIA_NFKB")+
    theme(panel.border = element_rect(fill=NA,color="black", size=1, linetype="solid"))+
    theme(plot.title = element_text(hjust = 0.5))}

theme_boxplot=function(){theme_bw(base_rect_size = 1)+
    theme(legend.title = element_text(size = 12),
          legend.text = element_text(size = 10),
          legend.position = "right",
          axis.title = element_text(size = 12),
          axis.text = element_text(colour = 'black',size = 10))}
theme_volin=function(){
  theme_bw() +
    theme(
      panel.grid = element_blank(), #移除背景网格线
      axis.text.x = element_text(size = 14), #x轴标签大小调整
      axis.text.y = element_text(size = 16), #y轴标签大小调整
      axis.title.x = element_text(size = 16), #x轴标题大小调整
      axis.title.y = element_blank(), #移除y轴标题
      strip.background = element_blank(), #移除分面外围边框
      strip.text.x = element_text(size = 16, angle = 60), #分面文本标签倾斜60°
      legend.title = element_text(size = 10), #图例标题大小调整
      legend.text = element_text(size = 10) #图例标签大小调整
    )
}
library(ggplot2)
theme_CNS <- function(base_size = 12, base_family = "Times New Roman") {
  theme_minimal(base_size = base_size) +
    theme(
      plot.title = element_text(size = base_size + 2, hjust = 0.5, face = "bold"),
      plot.subtitle = element_text(size = base_size, hjust = 0.5),
      plot.caption = element_text(size = base_size - 2, hjust = 0.5),
      axis.title = element_text(size = base_size, face = "bold"),
      axis.title.x = element_text(margin = margin(t = 10), vjust = 0.5),
      axis.title.y = element_text(margin = margin(r = 10), vjust = 0.5, angle = 90),
      axis.text = element_text(size = base_size - 2),
      axis.line = element_line(size = 0.5),
      legend.position = "right",
      legend.title = element_text(size = base_size, face = "bold"),
      legend.text = element_text(size = base_size - 2),
      panel.grid.major = element_line(size = 0.5),
      panel.grid.minor = element_line(size = 0.25),
      panel.background = element_rect(fill = "white"),
      panel.border = element_rect(color = "black", fill = NA, size = 0.5)
    )
}
theme_CNS_blank <- function(base_size = 12, base_family = "Helvetica") {
  theme_minimal(base_size = base_size) +
    theme(
      plot.title = element_text(size = base_size + 2, hjust = 0.5, face = "bold"),
      plot.subtitle = element_text(size = base_size, hjust = 0.5),
      plot.caption = element_text(size = base_size - 2, hjust = 0.5),
      axis.title = element_text(size = base_size, face = "bold"),
      axis.title.x = element_text(margin = margin(r = 10), vjust = 0.5, angle = 90),
      axis.title.y = element_text(margin = margin(r = 10), vjust = 0.5, angle = 90),
      axis.text = element_text(size = base_size - 2),
      
      axis.ticks = element_blank(),  # 去除坐标轴刻度
      legend.position = "right",
      legend.title = element_text(size = base_size, face = "bold"),
      legend.text = element_text(size = base_size - 2),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.background = element_rect(fill = "white"),
      panel.border = element_rect(color = "black", fill = NA, size = 0.5)
    )
}
theme_angle=function(){
  theme(axis.text.x = element_text(angle = 90, vjust = 1,hjust = 1))
}
theme_coord_flip=function(){
  theme(axis.title.x = element_text(angle = 0, vjust = 0.5))
}
theme_seurat=function(base_size = 12){
  tidydr::theme_dr()+
    theme( text = element_text(size = base_size),
           plot.title = element_text(size = base_size + 2, hjust = 0.5, face = "bold"),
           plot.subtitle = element_text(size = base_size, hjust = 0.5),
           plot.caption = element_text(size = base_size - 2, hjust = 0.5),
           axis.title = element_text(size = base_size, face = "bold"),
           legend.title = element_text(size = base_size, face = "bold"),
           legend.text = element_text(size = base_size - 2),
           panel.grid = element_blank()
    )
}
####SIGTEST####
sig_test <- function(data,factors,values){
  
  compare_list <- unique(data[[factors]]) %>% combn(2) 
  compare_list <- t(compare_list )
  
  wil_test <- data.frame("comp1" = c(), "comp2" = c(), "p.value" = c(), "position" = c() )
  for(i in 1:dim(compare_list)[1] ){
    a = data[data["meta_tissue"] == compare_list[i,][1],values]
    b = data[data["meta_tissue"] == compare_list[i,][2],values]
    
    wilcox_test = wilcox.test(x = a, y = b)
    p.value = round(wilcox_test$p.value, 5)
    
    position = max(a,b, na.rm = T)
    
    tmp = data.frame("comp1" = compare_list[i,][1], "comp2" = compare_list[i,][2], "p.value" = p.value ,  "position" = position)
    
    wil_test = rbind(wil_test, tmp)
  }
  
  return(wil_test)
}  
####Seurat plot####
plot_featureplot=function(scRNA_harmony,features,split.by=NULL){
  scCustomize::FeaturePlot_scCustom(scRNA_harmony, features =features,split.by = split.by, slot = "counts", colors_use = color_gradient4) + NoAxes()
}
plot_dotplot=function(scRNA_harmony,features){
  DotPlot(scRNA_harmony, features = features,assay = "RNA")+theme_bw()+#去除背景，旋转图片  
    theme(panel.grid = element_blank(),  
          axis.text.x=element_text(angle=90,hjust = 1,vjust=0.5))+#文字90度呈现  
    scale_color_gradientn(values = seq(0,1,0.2),colours = c('#330066','#336699','#66CC66','#FFCC33'))+#颜色渐变设置  
    labs(x=NULL,y=NULL)+guides(size=guide_legend(order=3)) 
}
function(aspect.ratio = NULL, base_size = 12, ...) {
  text_size_scale <- base_size / 12
  args1 <- list(
    aspect.ratio = aspect.ratio,
    text = element_text(size = 12 * text_size_scale, color = "black"),
    plot.title = element_text(size = 14 * text_size_scale, colour = "black", vjust = 1),
    plot.subtitle = element_text(size = 13 * text_size_scale, hjust = 0, margin = margin(b = 3)),
    plot.background = element_rect(fill = "white", color = "white"),
    axis.line = element_blank(),
    axis.title = element_text(size = 13 * text_size_scale, colour = "black"),
    axis.text = element_text(size = 12 * text_size_scale, colour = "black"),
    strip.text = element_text(size = 12.5 * text_size_scale, colour = "black", hjust = 0.5, margin = margin(3, 3, 3, 3)),
    strip.background = element_rect(fill = "transparent", linetype = 0),
    strip.switch.pad.grid = unit(-1, "pt"),
    strip.switch.pad.wrap = unit(-1, "pt"),
    strip.placement = "outside",
    legend.title = element_text(size = 12 * text_size_scale, colour = "black", hjust = 0),
    legend.text = element_text(size = 11 * text_size_scale, colour = "black"),
    legend.key = element_rect(fill = "transparent", color = "transparent"),
    legend.background = element_blank(),
    panel.background = element_rect(fill = "white", color = "white"),
    panel.border = element_rect(fill = "transparent", colour = "black", linewidth = 1),
    complete = TRUE
  )
  args2 <- as.list(match.call())[-1]
  call.envir <- parent.frame(1)
  args2 <- lapply(args2, function(arg) {
    if (is.symbol(arg)) {
      eval(arg, envir = call.envir)
    } else if (is.call(arg)) {
      eval(arg, envir = call.envir)
    } else {
      arg
    }
  })
  for (n in names(args2)) {
    args1[[n]] <- args2[[n]]
  }
  args <- args1[names(args1) %in% formalArgs(theme)]
  out <- do.call(
    what = theme,
    args = args
  )
  return(out)
}
####custom function####
remove_small_batches <- function(seurat_obj, batch_key, min_cells = 10) {
  # 获取每个批次的细胞数
  batch_counts <- table(seurat_obj@meta.data[[batch_key]])
  
  # 找出细胞数大于等于 min_cells 的批次
  valid_batches <- names(batch_counts[batch_counts >= min_cells])
  
  # 过滤掉细胞数小于 min_cells 的批次
  seurat_filtered <- seurat_obj[, seurat_obj@meta.data[[batch_key]] %in% valid_batches]
  
  return(seurat_filtered)
}  
  
pca_analysis <- function(data, is.log = TRUE) {
  if (!is.log) {
    data <- log2(data + 1)
  }
  
  # 直接使用 prcomp 进行 PCA 计算
  # 假设输入的 data 格式为：行是样本，列是基因
  # prcomp 默认自带 center = TRUE（按列/基因中心化），非常安全
  pca_res <- prcomp(data, scale. = F) 
  
  # 计算方差贡献率
  percent <- round(pca_res$sdev^2 / sum(pca_res$sdev^2) * 100, 1)
  
  return(list(
    pcs = pca_res$x,       # pca_res$x 包含了已经乘以奇异值 D 的真实样本坐标
    variation = percent
  ))
}
plot_pca_scatter <- function(
    pcs, 
    pc.var, 
    group.name, 
    group, 
    color, 
    strokeSize, 
    pointSize, 
    strokeColor,
    alpha,
    title
){
  pair.pcs <- utils::combn(ncol(pcs), 2)
  pList <- list()
  for(i in 1:ncol(pair.pcs)){
    if(i == 1){
      x <- pair.pcs[1,i]
      y <- pair.pcs[2,i]
      p <- ggplot(mapping = aes(
        x = pcs[,x], 
        y = pcs[,y], 
        fill = group)) +
        xlab(paste0('PC', x, ' (', pc.var[x], '%)')) +
        ylab(paste0('PC', y, ' (', pc.var[y], '%)')) +
        geom_point(
          aes(fill = group), 
          pch = 21, 
          color = strokeColor, 
          stroke = strokeSize, 
          size = pointSize,
          alpha = alpha) +
        scale_x_continuous(breaks = scales::pretty_breaks(n = 5)) +
        scale_y_continuous(breaks = scales::pretty_breaks(n = 5)) +
        ggtitle(title) +
        theme(
          legend.position = "right",
          panel.background = element_blank(), 
          axis.line = element_line(colour = "black", size = 1.1),
          legend.background = element_blank(),
          legend.text = element_text(size = 12),
          legend.title = element_text(size = 14),
          legend.key = element_blank(),
          axis.text.x = element_text(size = 10),
          axis.text.y = element_text(size = 10),
          axis.title.x = element_text(size = 14),
          axis.title.y = element_text(size = 14)) +
        guides(fill = guide_legend(override.aes = list(size = 4))) + 
        scale_fill_manual(name = group.name, values = color)
      
      le <- ggpubr::get_legend(p)
    }else{
      x <- pair.pcs[1,i]
      y <- pair.pcs[2,i]
      p <- ggplot(mapping = aes(
        x = pcs[,x], 
        y = pcs[,y], 
        fill = group)) +
        xlab(paste0('PC', x, ' (',pc.var[x],  '%)')) +
        ylab(paste0('PC', y, ' (',pc.var[y], '%)')) +
        geom_point(
          aes(fill = group), 
          pch = 21, 
          color = strokeColor, 
          stroke = strokeSize,
          size = pointSize,
          alpha = alpha) +
        scale_x_continuous(breaks = scales::pretty_breaks(n = 5)) +
        scale_y_continuous(breaks = scales::pretty_breaks(n = 5)) +
        theme(
          panel.background = element_blank(), 
          axis.line = element_line(colour = "black", size = 1.1),
          legend.position = "none",
          axis.text.x = element_text(size = 10),
          axis.text.y = element_text(size = 10),
          axis.title.x = element_text(size = 14),
          axis.title.y = element_text(size = 14)) +
        scale_fill_manual(values = color, name = group.name)
    }
    p <- p + theme(legend.position = "right")
    xdens <- cowplot::axis_canvas(p, axis = "x")+
      geom_density(
        mapping = aes(
          x = pcs[,x], 
          fill = group),
        alpha = 0.7, 
        size = 0.2
      ) +
      theme(legend.position = "none") +
      scale_fill_manual(values = color)
    
    ydens <- cowplot::axis_canvas(
      p, 
      axis = "y", 
      coord_flip = TRUE) +
      geom_density(
        mapping = aes(
          x = pcs[,y],
          fill = group),
        alpha = 0.7,
        size = 0.2) +
      theme(legend.position = "none") +
      scale_fill_manual(name = group.name, values = color) +
      coord_flip()
    
    p1 <- insert_xaxis_grob(
      p,
      xdens,
      grid::unit(.2, "null"),
      position = "top"
    )
    p2 <- insert_yaxis_grob(
      p1,
      ydens,
      grid::unit(.2, "null"),
      position = "right"
    )
    pList[[i]] <- ggdraw(p2)
  }
  pList[[i+1]] <- le
  return(pList)}

pca_analysis_plot <- function(
    data,
    # 数据预处理参数
    is.log = FALSE,
    scale.features = FALSE, # 新增：是否对特征（基因）进行scale（除以标准差）
    # 分组与可视化参数
    group,                   # 必须：分组信息向量
    group.name = "Group",    # 图例名称
    color = NULL,            # 自定义颜色向量，长度需与group水平数一致
    # PCA绘图选择参数
    plot.pc.pairs = 2,       # 绘制前N对PC，可设为数值或向量c(1,2,3)
    title = "PCA Analysis",
    # 图形细节参数
    strokeColor = "black",
    strokeSize = 0.5,
    pointSize = 3,
    alpha = 0.8,
    # 输出控制
    return.type = "plot",    # "plot": 返回图形；"all": 返回列表(包含pca结果和图形)
    verbose = TRUE           # 是否打印解释方差信息
) {
  # 1. 加载必要包（静默加载）
  suppressPackageStartupMessages({
    if(!require(ggplot2, quietly = TRUE)) install.packages("ggplot2")
    if(!require(cowplot, quietly = TRUE)) install.packages("cowplot")
    if(!require(ggpubr, quietly = TRUE)) install.packages("ggpubr")
    library(ggplot2); library(cowplot); library(ggpubr)
  })
  
  # 2. 数据预处理
  if(verbose) message("1. 数据预处理中...")
  if (!is.log) {
    data <- log2(data + 1)
  }
  
  # 数据转置：行变为样本，列变为特征（基因）
  data_t <- t(data)
  
  # 中心化（必须）和可选的标准化
  data_scaled <- scale(data_t, center = TRUE, scale = scale.features)
  
  # 3. PCA计算（使用svd）
  if(verbose) message("2. 进行PCA计算...")
  svd_result <- svd(data_scaled)
  pcs <- svd_result$u %*% diag(svd_result$d)  # 样本的PC得分
  
  # 计算方差贡献百分比
  percent_var <- round((svd_result$d^2) / sum(svd_result$d^2) * 100, 1)
  
  # 设置列名
  colnames(pcs) <- paste0("PC", 1:ncol(pcs))
  
  if(verbose) {
    message(paste0("  前5个主成分解释方差: ", 
                   paste(percent_var[1:5], collapse="%, "), "%"))
    message(paste0("  累计解释方差(PC1-3): ", 
                   sum(percent_var[1:3]), "%"))
  }
  
  # 4. 准备分组信息
  if(length(group) != nrow(pcs)) {
    stop("分组向量长度必须与样本数一致")
  }
  group <- as.factor(group)
  
  # 设置默认颜色（如果未提供）
  if(is.null(color)) {
    n_groups <- length(levels(group))
    color_palette <- c("#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", 
                       "#FF7F00", "#FFFF33", "#A65628", "#F781BF")
    color <- color_palette[1:n_groups]
    names(color) <- levels(group)
  }
  
  # 5. 确定要绘制的PC对
  if(length(plot.pc.pairs) == 1 && is.numeric(plot.pc.pairs)) {
    # 如果输入单个数字N，绘制前N对主成分
    pc_pairs <- combn(min(plot.pc.pairs, ncol(pcs)), 2)
  } else {
    # 如果输入向量，绘制指定主成分对
    pc_pairs <- combn(plot.pc.pairs, 2)
  }
  
  # 6. 创建图形列表
  if(verbose) message("3. 生成可视化图形...")
  plot_list <- list()
  
  # 生成第一个图（包含图例）
  for(i in 1:ncol(pc_pairs)) {
    x_pc <- pc_pairs[1, i]
    y_pc <- pc_pairs[2, i]
    
    # 创建基础散点图
    p <- ggplot(data.frame(pcs), 
                aes(x = .data[[paste0("PC", x_pc)]], 
                    y = .data[[paste0("PC", y_pc)]], 
                    fill = group)) +
      geom_point(pch = 21, color = strokeColor, 
                 stroke = strokeSize, size = pointSize, alpha = alpha) +
      xlab(paste0("PC", x_pc, " (", percent_var[x_pc], "%)")) +
      ylab(paste0("PC", y_pc, " (", percent_var[y_pc], "%)")) +
      ggtitle(ifelse(i == 1, title, "")) +
      scale_fill_manual(name = group.name, values = color) +
      theme_minimal() +
      theme(
        panel.grid = element_blank(),
        panel.border = element_rect(fill = NA, color = "black", size = 0.8),
        plot.title = element_text(hjust = 0.5, size = 14),
        legend.position = ifelse(i == 1, "right", "none"),
        axis.text = element_text(size = 10),
        axis.title = element_text(size = 12)
      )
    
    # 添加边际密度图（仅前3对PC）
    if(i <= 3) {
      # X轴边际密度
      xdens <- axis_canvas(p, axis = "x") +
        geom_density(data = data.frame(pcs, group), 
                     aes(x = .data[[paste0("PC", x_pc)]], fill = group),
                     alpha = 0.5, size = 0.2) +
        scale_fill_manual(values = color)
      
      # Y轴边际密度
      ydens <- axis_canvas(p, axis = "y", coord_flip = TRUE) +
        geom_density(data = data.frame(pcs, group), 
                     aes(x = .data[[paste0("PC", y_pc)]], fill = group),
                     alpha = 0.5, size = 0.2) +
        scale_fill_manual(values = color) +
        coord_flip()
      
      # 组合图形
      p <- insert_xaxis_grob(p, xdens, grid::unit(0.15, "null"), position = "top")
      p <- insert_yaxis_grob(p, ydens, grid::unit(0.15, "null"), position = "right")
    }
    
    plot_list[[i]] <- ggdraw(p)
  }
  
  # 7. 提取图例（仅第一个）
  if(length(plot_list) > 0) {
    first_plot <- ggplot(data.frame(pcs), 
                         aes(x = PC1, y = PC2, fill = group)) +
      geom_point() +
      scale_fill_manual(name = group.name, values = color) +
      theme(legend.position = "right")
    
    legend <- get_legend(first_plot)
    plot_list[["legend"]] <- legend
  }
  
  # 8. 返回结果
  if(return.type == "all") {
    result <- list(
      pca_result = list(
        pc_scores = pcs,
        percent_var = percent_var,
        svd = list(d = svd_result$d, u = svd_result$u, v = svd_result$v)
      ),
      plots = plot_list,
      metadata = list(
        groups = group,
        colors = color,
        n_pcs_plotted = ncol(pc_pairs)
      )
    )
    return(result)
  } else {
    # 如果只画了一对PC，直接返回图形对象
    if(length(plot_list) == 1) {
      return(plot_list[[1]])
    } else {
      return(plot_list)
    }
  }
}
