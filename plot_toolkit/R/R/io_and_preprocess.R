library(tidyverse)
library(biomaRt)

# 1. 获取基因注释
filter_genes <- function(expr_matrix, 
                         protein_coding_only = TRUE,
                         remove_mitochondrial = TRUE,
                         remove_ribosomal = TRUE, 
                         remove_xy = TRUE,
                         min_cpm = 1, 
                         min_samples = 0.1) {
  library(org.Hs.eg.db)
  # 获取基因注释
  detailed_info <- select(org.Hs.eg.db,
                          keys = rownames(expr_matrix),
                          columns = c("SYMBOL", "GENENAME", "GENETYPE", 
                                      "CHR", "CHRLOC", "CHRLOCEND", 
                                      "ENSEMBL", "ENTREZID", "UNIPROT"),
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

library(harmony)
library(SoupX)
library(scDblFinder)
library(celldex)
library(SingleR)
library(BiocParallel)
library(Seurat)
library(SeuratData)
library(patchwork)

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

  #---------------- 安全检查（有助于早发现列名/标签不一致） ----------------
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

  #---------------- 初始化存放结果的 data.frame ----------------
  all_res <- data.frame()

  #---------------- 遍历每个细胞类型做差异分析 ----------------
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

  #---------------- 如果所有 cell type 都没有结果，直接返回空 ----------------
  if (nrow(all_res) == 0) {
    warning("没有得到任何差异结果（检查分组、min.pct、细胞数量等设置）。")
    # 同样返回结构，但为空
    all_res$change <- character(0)
    return(list(all = all_res, sig = all_res))
  }

  #---------------- 新增 change 列（上调/下调/无显著变化） ----------------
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

  #---------------- 提取显著（上/下调）子集，作为常用输出 ----------------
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
  }

  tum.integrated.ns = ScaleData(tum.integrated.ns, assay = "integrated", vars.to.regress = var_scale, features = rownames(tum.integrated.ns@assays$integrated@data)) # no scaling # no scaling
























