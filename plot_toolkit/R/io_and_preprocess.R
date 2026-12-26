# ================================================================
# 单细胞预处理、质控与对象操作辅助函数
# 所有重型生信包均在函数内部按需检查加载，避免影响纯画图环境
# ================================================================

.require_pkgs <- function(pkgs) {
  missing_pkgs <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing_pkgs) > 0L) {
    stop("缺少依赖包，请先安装: ", paste(missing_pkgs, collapse = ", "))
  }
}

filter_genes <- function(expr_matrix,
                         protein_coding_only = TRUE,
                         remove_mitochondrial = TRUE,
                         remove_ribosomal = TRUE,
                         remove_xy = TRUE,
                         min_cpm = 1,
                         min_samples = 0.1) {
  .require_pkgs(c("org.Hs.eg.db", "AnnotationDbi"))

  gene_info <- AnnotationDbi::select(
    org.Hs.eg.db::org.Hs.eg.db,
    keys = rownames(expr_matrix),
    columns = c("SYMBOL", "GENENAME", "GENETYPE",
                "CHR", "CHRLOC", "CHRLOCEND",
                "ENSEMBL", "ENTREZID", "UNIPROT"),
    keytype = "SYMBOL"
  )

  cpm_matrix <- apply(expr_matrix, 2, function(x) (x / sum(x)) * 1e6)
  keep_expr <- rowSums(cpm_matrix >= min_cpm) >= (ncol(expr_matrix) * min_samples)
  filtered <- expr_matrix[keep_expr, , drop = FALSE]

  keep_conditions <- rep(TRUE, nrow(gene_info))
  if (protein_coding_only) {
    keep_conditions <- keep_conditions & !is.na(gene_info$GENETYPE) & (gene_info$GENETYPE == "protein-coding")
  }
  if (remove_mitochondrial) {
    keep_conditions <- keep_conditions & !grepl("^MT-", gene_info$SYMBOL, ignore.case = TRUE)
  }
  if (remove_ribosomal) {
    keep_conditions <- keep_conditions & !grepl("^RPS|^RPL|^MRPS|^MRPL", gene_info$SYMBOL, ignore.case = TRUE)
  }
  if (remove_xy) {
    keep_conditions <- keep_conditions & !(gene_info$CHR %in% c("X", "Y"))
  }

  keep_genes <- unique(gene_info$SYMBOL[keep_conditions])
  final_matrix <- filtered[rownames(filtered) %in% keep_genes, , drop = FALSE]

  cat("原始基因:", nrow(expr_matrix),
      "→ 过滤后:", nrow(final_matrix),
      "(", round(nrow(final_matrix) / nrow(expr_matrix) * 100, 1), "%)\n")
  final_matrix
}

run_seurat <- function(sc, nfeatures = 3000) {
  .require_pkgs("Seurat")
  sc <- Seurat::NormalizeData(sc)
  sc <- Seurat::FindVariableFeatures(sc, nfeatures = nfeatures)
  sc <- Seurat::ScaleData(sc)
  sc <- Seurat::RunPCA(sc)
  sc
}

cell_cycle <- function(data, sp = c("Human", "Mouse")) {
  .require_pkgs("Seurat")
  sp <- match.arg(sp)
  s.genes <- Seurat::cc.genes$s.genes
  g2m.genes <- Seurat::cc.genes$g2m.genes
  if (sp == "Mouse") {
    s.genes <- tools::toTitleCase(tolower(s.genes))
    g2m.genes <- tools::toTitleCase(tolower(g2m.genes))
  }
  data <- Seurat::CellCycleScoring(data, s.features = s.genes, g2m.features = g2m.genes, set.ident = TRUE)
  data$CC.Difference <- data$S.Score - data$G2M.Score
  data
}

doublet_detection <- function(scRNA_obj, dbr_threshold = NULL) {
  .require_pkgs(c("Seurat", "scDblFinder"))
  scRNA_list <- Seurat::SplitObject(scRNA_obj, split.by = "orig.ident")
  for (i in seq_along(scRNA_list)) {
    sce <- Seurat::as.SingleCellExperiment(scRNA_list[[i]])
    sce <- scDblFinder::scDblFinder(sce, dbr = dbr_threshold)
    scRNA_list[[i]] <- Seurat::as.Seurat(sce, data = NULL, project = levels(scRNA_list[[i]]))
    scRNA_list[[i]]$ident <- NULL
  }
  if (length(scRNA_list) == 1L) return(scRNA_list[[1]])
  merge(scRNA_list[[1]], scRNA_list[-1])
}

basic_qc_v5 <- function(input_sce, cols = NULL, mt = 20, rb = 50, hb = 1, qc_dir = "qc") {
  .require_pkgs(c("Seurat", "SeuratObject", "ggplot2", "Matrix", "scales"))
  if (!dir.exists(qc_dir)) {
    dir.create(qc_dir, recursive = TRUE)
    message("Created QC directory: ", qc_dir)
  }

  input_sce[["pct_counts_mt"]] <- Seurat::PercentageFeatureSet(input_sce, pattern = "^MT-")
  input_sce[["pct_counts_rb"]] <- Seurat::PercentageFeatureSet(input_sce, pattern = "^RP[SL]")
  input_sce[["pct_counts_hb"]] <- Seurat::PercentageFeatureSet(input_sce, pattern = "^HB[^(P)]")

  feats <- c("nFeature_RNA", "nCount_RNA", "pct_counts_mt", "pct_counts_rb", "pct_counts_hb")
  p1 <- Seurat::VlnPlot(input_sce, group.by = "orig.ident", features = feats,
                        pt.size = 0, ncol = 1, cols = cols) + Seurat::NoLegend()
  w <- length(unique(input_sce$orig.ident)) / 3 + 5
  ggplot2::ggsave(filename = file.path(qc_dir, "Vlnplot1.pdf"), plot = p1, width = w, height = 20)

  C <- SeuratObject::LayerData(subset(input_sce, downsample = 100), layer = "counts", assay = "RNA")
  C_percent <- Matrix::t(Matrix::t(C) / Matrix::colSums(C)) * 100
  median_expression <- apply(C_percent, 1, stats::median)
  top50_genes <- names(sort(median_expression, decreasing = TRUE)[seq_len(min(50L, length(median_expression)))])
  top50_matrix <- as.matrix(Matrix::t(C_percent[top50_genes, , drop = FALSE]))

  grDevices::pdf(file.path(qc_dir, "TOP50_most_expressed_gene.pdf"), width = 14)
  graphics::boxplot(top50_matrix, cex.axis = 0.6, las = 1,
                    col = scales::hue_pal()(ncol(top50_matrix)),
                    horizontal = TRUE, xlab = "% Total Count per Cell")
  grDevices::dev.off()
  rm(C)

  input_sce.filt <- subset(
    input_sce,
    subset = pct_counts_mt < mt & pct_counts_rb < rb & pct_counts_hb < hb
  )

  p1_filtered <- Seurat::VlnPlot(input_sce.filt, group.by = "orig.ident", features = feats,
                                 pt.size = 0, ncol = 1, cols = cols) + Seurat::NoLegend()
  w <- length(unique(input_sce.filt$orig.ident)) / 3 + 5
  ggplot2::ggsave(filename = file.path(qc_dir, "Vlnplot1_filtered.pdf"),
                  plot = p1_filtered, width = w, height = 20)
  input_sce.filt
}

celltype_celltype_table <- function(adata, celltype1, celltype2) {
  metadata <- if (inherits(adata, "Seurat")) adata@meta.data else adata
  if (!celltype1 %in% colnames(metadata)) stop("Column ", celltype1, " not found in metadata")
  if (!celltype2 %in% colnames(metadata)) stop("Column ", celltype2, " not found in metadata")

  total_counts <- table(metadata[[celltype1]])
  table_df <- data.frame("Total Cells" = as.numeric(total_counts),
                         row.names = names(total_counts), check.names = FALSE)
  cross_counts <- as.data.frame.matrix(table(metadata[[celltype1]], metadata[[celltype2]]))
  result_df <- cbind(table_df, cross_counts)
  result_df <- data.frame(`Cell Type` = rownames(result_df), result_df,
                          row.names = NULL, check.names = FALSE)
  colnames(result_df)[1] <- celltype1
  result_df
}

degs_by_celltype <- function(seu,
                             celltype_col = "cell.type",
                             group_col = "group",
                             control_lab = "Control",
                             treat_lab = "Treatment",
                             logfc_thr_keep = 0.25,
                             padj_thr_keep = 0.05) {
  .require_pkgs("Seurat")
  if (!celltype_col %in% colnames(seu@meta.data)) stop("在 seu@meta.data 中找不到列：", celltype_col)
  if (!group_col %in% colnames(seu@meta.data)) stop("在 seu@meta.data 中找不到列：", group_col)
  grp_vals <- unique(seu@meta.data[[group_col]])
  if (!all(c(control_lab, treat_lab) %in% grp_vals)) {
    stop(sprintf("在 %s 列中找不到指定组别：%s / %s", group_col, control_lab, treat_lab))
  }

  all_res <- data.frame()
  for (ct in unique(seu@meta.data[[celltype_col]])) {
    message("---- 正在分析细胞类型: ", ct)
    cells_ct <- rownames(seu@meta.data[seu@meta.data[[celltype_col]] == ct, , drop = FALSE])
    if (length(cells_ct) == 0L) next

    seu_ct <- subset(seu, cells = cells_ct)
    Seurat::Idents(seu_ct) <- seu_ct@meta.data[[group_col]]

    n_ctrl <- sum(Seurat::Idents(seu_ct) == control_lab)
    n_trt  <- sum(Seurat::Idents(seu_ct) == treat_lab)
    if (n_ctrl == 0L || n_trt == 0L) {
      message(sprintf("    跳过：%s 组内某个分组无细胞（%s=%d, %s=%d）", ct, control_lab, n_ctrl, treat_lab, n_trt))
      next
    }

    res <- Seurat::FindMarkers(seu_ct, ident.1 = treat_lab, ident.2 = control_lab,
                               test.use = "wilcox", logfc.threshold = 0,
                               min.pct = 0.1, only.pos = FALSE)
    if (nrow(res) == 0L) next
    res$group_compare <- paste0(treat_lab, "_vs_", control_lab)
    res$gene <- rownames(res)
    res$cell_type <- ct
    all_res <- rbind(all_res, res)
  }

  if (nrow(all_res) == 0L) {
    warning("没有得到任何差异结果（检查分组、min.pct、细胞数量等设置）。")
    all_res$change <- character(0)
    return(list(all = all_res, sig = all_res))
  }

  all_res$change <- ifelse(
    !is.na(all_res$p_val_adj) & all_res$p_val_adj < padj_thr_keep & all_res$avg_log2FC >= logfc_thr_keep, "up",
    ifelse(!is.na(all_res$p_val_adj) & all_res$p_val_adj < padj_thr_keep & all_res$avg_log2FC <= -logfc_thr_keep, "down", "no_change")
  )
  sig_res <- all_res[all_res$change %in% c("up", "down"), , drop = FALSE]
  list(all = all_res, sig = sig_res)
}

add_meta_from_dict_to_seurat <- function(seurat_obj, meta) {
  if (!is.data.frame(meta)) stop("The 'meta' argument should be a data frame.")
  if (!"orig.ident" %in% colnames(meta)) stop("'orig.ident' column not found in meta data.")
  if (!"orig.ident" %in% colnames(seurat_obj@meta.data)) stop("'orig.ident' column not found in Seurat object.")
  if (any(duplicated(meta$orig.ident))) {
    warning("Duplicate 'orig.ident' values found in meta. Using first occurrence.")
    meta <- meta[!duplicated(meta$orig.ident), , drop = FALSE]
  }
  idx <- match(seurat_obj@meta.data$orig.ident, meta$orig.ident)
  for (colname in setdiff(colnames(meta), "orig.ident")) {
    seurat_obj@meta.data[[colname]] <- meta[[colname]][idx]
  }
  seurat_obj
}

mediangene_summary <- function(seurat_obj, sample_column = "orig.ident") {
  meta_data <- seurat_obj@meta.data
  if (!sample_column %in% names(meta_data)) stop("在metadata中找不到列: '", sample_column, "'")

  sp <- split(meta_data, meta_data[[sample_column]])
  summary_table <- data.frame(
    sample = names(sp),
    cells = vapply(sp, nrow, integer(1)),
    median_genes = vapply(sp, function(d) stats::median(d$nFeature_RNA, na.rm = TRUE), numeric(1)),
    median_umi = vapply(sp, function(d) stats::median(d$nCount_RNA, na.rm = TRUE), numeric(1)),
    row.names = NULL
  )
  summary_table <- summary_table[order(summary_table$cells, decreasing = TRUE), , drop = FALSE]

  cat("=== Seurat对象样本统计 ===\n")
  print(summary_table, row.names = FALSE)
  cat("\n总计细胞数:", ncol(seurat_obj), "\n")
  cat("样本数量:", nrow(summary_table), "\n")
  invisible(summary_table)
}

select_cell <- function(seurat_obj, identities) {
  .require_pkgs("Seurat")
  current_idents <- as.character(Seurat::Idents(seurat_obj))
  if (!all(identities %in% current_idents)) stop("部分指定的细胞群在当前的 Idents 中不存在。")
  subset(seurat_obj, cells = Seurat::WhichCells(seurat_obj, idents = identities))
}

drop_cell <- function(seurat_obj, identities) {
  .require_pkgs("Seurat")
  current_idents <- as.character(Seurat::Idents(seurat_obj))
  if (!all(identities %in% current_idents)) stop("部分指定的细胞群在当前的 Idents 中不存在。")
  keep_idents <- setdiff(unique(current_idents), identities)
  subset(seurat_obj, cells = Seurat::WhichCells(seurat_obj, idents = keep_idents))
}

func_bar <- function(var_df, var_x, var_fill, var_pos, var_cols, celltype, save_path = ".") {
  .require_pkgs("ggplot2")
  p1 <- ggplot2::ggplot(var_df, ggplot2::aes(x = .data[[var_x]], fill = .data[[var_fill]])) +
    ggplot2::geom_bar(position = var_pos) +
    ggplot2::labs(x = NULL, y = NULL, fill = NULL) +
    ggplot2::scale_fill_manual(values = var_cols) +
    ggplot2::theme(
      axis.ticks = ggplot2::element_blank(),
      panel.background = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5, margin = ggplot2::margin(2, 0, 0, 0, "pt"))
    )
  dir.create(save_path, recursive = TRUE, showWarnings = FALSE)
  stem <- file.path(save_path, paste0("p_bar", celltype, "_", var_pos, "_", var_fill, "_", var_x))
  ggplot2::ggsave(paste0(stem, ".pdf"), plot = p1, width = 4, height = 3)
  ggplot2::ggsave(paste0(stem, ".png"), plot = p1, width = 4, height = 3)
  p1
}
