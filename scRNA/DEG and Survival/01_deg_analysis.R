# ==============================================================================
# 0. 参数设置与环境加载（先修改这里的列名和分组，选中第 0-1 节运行） ----
# ==============================================================================
suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
  library(dplyr)
  library(stringr)
  library(ggplot2)
  library(ComplexHeatmap)
  library(circlize)
  library(pheatmap)
  library(RColorBrewer)
  library(viridis)
  library(writexl)
  library(enrichR)
  library(edgeR)
  library(limma)
  library(Matrix)
  library(fgsea)
})

# --- 用户自定义参数区 ---
seurat_obj=scdata
ASSAY_NAME     <- "RNA"
CELL_TYPE_COL  <- "NMF3"           # 你的自定义细胞类型列名（存在于 scdata@meta.data）
GROUP_COL      <- "Neoadjuvant"          # 你的自定义分组列名（如治疗前后/响应分组）
SAMPLE_COL     <- "orig.ident"          # 你的样本/患者 ID 列名（用于 Pseudo-bulk）

# 自定义分组对比（可按需增删多组；正 log2FC 表示在 ident.1 中上调；不做组间对比可设为 NULL）
build_contrasts <- function(obj, group_col,
                            mode = c("pairwise", "vs_ref", "manual"),
                            ref_group = NULL,
                            group_order = NULL,
                            manual_contrasts = NULL) {
  mode <- match.arg(mode)
  raw_vals <- obj@meta.data[[group_col]]
  
  # 获取有效分组顺序（去除 NA）
  avail_grps <- if (is.factor(raw_vals)) {
    intersect(levels(raw_vals), as.character(unique(stats::na.omit(raw_vals))))
  } else {
    sort(unique(as.character(stats::na.omit(raw_vals))))
  }
  
  if (length(avail_grps) < 2) {
    warning("分组列 '", group_col, "' 有效组数少于 2，无法构建对比。")
    return(list())
  }
  
  # 若用户指定了分组顺序（如 c("Normal", "Primary", "Metastasis")），按该顺序排列
  if (!is.null(group_order)) {
    missing_ord <- setdiff(group_order, avail_grps)
    if (length(missing_ord) > 0) {
      warning("group_order 中以下分组不存在，已忽略: ", paste(missing_ord, collapse = ", "))
    }
    avail_grps <- intersect(group_order, avail_grps)
  }
  
  # 若指定了对照组基线 ref_group，将其置顶作为默认分母 (ident.2)
  if (!is.null(ref_group)) {
    stopifnot("ref_group 不存在于当前分组列中" = ref_group %in% avail_grps)
    avail_grps <- c(ref_group, setdiff(avail_grps, ref_group))
  }
  
  contrasts <- list()
  
  if (mode == "manual") {
    stopifnot("manual 模式必须提供 manual_contrasts" = !is.null(manual_contrasts))
    for (nm in names(manual_contrasts)) {
      pair <- unname(manual_contrasts[[nm]])
      if (!all(pair %in% avail_grps)) {
        warning("手动对比 [", nm, "] 包含不存在的分组，已跳过。")
        next
      }
      contrasts[[nm]] <- c(ident.1 = pair[1], ident.2 = pair[2])
    }
  } else if (mode == "vs_ref") {
    base_grp <- avail_grps[1]
    if (is.null(ref_group)) {
      message("未指定 REF_GROUP，默认以第一组 '", base_grp, "' 作为对照基线 (ident.2)。")
    }
    for (g1 in avail_grps[-1]) {
      cname <- paste0(g1, "_vs_", base_grp)
      contrasts[[cname]] <- c(ident.1 = g1, ident.2 = base_grp)
    }
  } else if (mode == "pairwise") {
    # 默认按“靠后组 vs 靠前组”构建，保证对照组在前时正 log2FC 代表实验组/进展期上调
    pairs <- utils::combn(avail_grps, 2, simplify = FALSE)
    for (p in pairs) {
      g2 <- p[1] # 对照/早期基线 (ident.2)
      g1 <- p[2] # 实验/进展组 (ident.1)
      cname <- paste0(g1, "_vs_", g2)
      contrasts[[cname]] <- c(ident.1 = g1, ident.2 = g2)
    }
  }
  
  # 在控制台实时打印生成的对比方向，方便确认后再跑后续步骤
  message(">>> 已自动生成 ", length(contrasts), " 组对比 (log2FC > 0 代表在左侧组 ident.1 上调):")
  for (nm in names(contrasts)) {
    message(sprintf("    - %-20s : %s (ident.1) vs %s (ident.2)",
                    nm, contrasts[[nm]][["ident.1"]], contrasts[[nm]][["ident.2"]]))
  }
  return(contrasts)
}
CONTRAST_MODE <- "pairwise"  # 可选: "pairwise" (全两两) / "vs_ref" (全部比基线) / "manual" (手动)
REF_GROUP     <- NULL        # 可选: 指定对照基线组名，如 "DX" 或 "Control"（放分母 ident.2）
GROUP_ORDER   <- NULL        # 可选: 指定疾病/治疗先后顺序，如 c("Normal", "Primary", "Metastasis")
MY_CONTRASTS <- build_contrasts(
  obj         = seurat_obj,
  group_col   = GROUP_COL,
  mode        = CONTRAST_MODE,
  ref_group   = REF_GROUP,
  group_order = GROUP_ORDER
)
CUSTOM_MARKERS <- NULL                  # 可选：想单独画热图的基因，如 c("CALCA", "SPP1", "MKI67")
CELL_COLORS    <- NULL                  # 可选：自定义命名配色向量，留 NULL 自动生成

OUT_DIR        <- "./DEG_Interactive_Results"
SHOW_PLOTS     <- TRUE                  # TRUE = 每张图在 Plots 面板实时弹出，同时保存 PDF

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ==============================================================================
# 1. 内置工具函数库（可点击行号左侧小三角折叠，选中本节运行一次即可） ----
# ==============================================================================

# --- 1.1 Seurat v4/v5 兼容数据提取 ---
get_avg_expr_matrix <- function(obj, features, group_by, assay = "RNA") {
  valid_features <- intersect(unique(features), rownames(obj[[assay]]))
  if (length(valid_features) == 0) stop("指定基因在当前 Assay 中均不存在。")
  
  is_v5 <- utils::packageVersion("Seurat") >= "5.0.0"
  avg_res <- if (is_v5) {
    Seurat::AverageExpression(
      obj, assays = assay, layer = "data",
      features = valid_features, group.by = group_by
    )
  } else {
    Seurat::AverageExpression(
      obj, assays = assay, slot = "data",
      features = valid_features, group.by = group_by
    )
  }
  mat <- as.matrix(avg_res[[assay]])
  if (nrow(mat) == 1) rownames(mat) <- valid_features
  return(mat)
}

get_raw_counts <- function(obj, assay = "RNA") {
  is_v5 <- utils::packageVersion("Seurat") >= "5.0.0"
  if (is_v5) {
    if (length(SeuratObject::Layers(obj[[assay]], search = "counts")) > 1) {
      obj[[assay]] <- SeuratObject::JoinLayers(obj[[assay]])
    }
    SeuratObject::LayerData(obj, assay = assay, layer = "counts")
  } else {
    Seurat::GetAssayData(obj, assay = assay, slot = "counts")
  }
}

# ==============================================================================
# CNS 出版级统一主题、配色与矢量保存模块（替换原脚本第 1.2 - 1.8 节）
# ==============================================================================

# --- 1.2 CNS 配色、主题与矢量输出辅助函数 ---
get_color_palette <- function(groups, custom_colors = NULL) {
  groups <- as.character(unique(groups))
  if (!is.null(custom_colors) && all(groups %in% names(custom_colors))) {
    return(custom_colors[groups])
  }
  # Nature / Cell 经典 NPG 扩展低饱和配色
  npg_pal <- c(
    "#3C5488", "#E64B35", "#00A087", "#4DBBD5", "#F39B7F",
    "#8491B4", "#91D1C2", "#B09C85", "#7E6148", "#DC0000",
    "#6A4C93", "#1982C4", "#8AC926", "#E09F3E", "#9E2A2B"
  )
  cols <- if (length(groups) <= length(npg_pal)) {
    npg_pal[seq_along(groups)]
  } else {
    grDevices::colorRampPalette(npg_pal)(length(groups))
  }
  stats::setNames(cols, groups)
}

# CNS 统一 ggplot2 主题（纯白背景、0.5pt 锐利轴线、无灰底分面框）
theme_cns <- function(base_size = 10, base_family = "sans", grid = FALSE) {
  grid_line <- if (isTRUE(grid)) {
    ggplot2::element_line(color = "grey92", linewidth = 0.3, linetype = "dashed")
  } else {
    ggplot2::element_blank()
  }
  ggplot2::theme_classic(base_size = base_size, base_family = base_family) +
    ggplot2::theme(
      plot.title         = ggplot2::element_text(face = "bold", size = base_size + 1, hjust = 0, color = "black"),
      plot.subtitle      = ggplot2::element_text(size = base_size - 1, color = "grey30", hjust = 0),
      axis.line          = ggplot2::element_line(color = "black", linewidth = 0.5),
      axis.ticks         = ggplot2::element_line(color = "black", linewidth = 0.45),
      axis.ticks.length  = grid::unit(0.14, "cm"),
      axis.text          = ggplot2::element_text(color = "black", size = base_size - 1),
      axis.title         = ggplot2::element_text(color = "black", size = base_size, face = "bold"),
      panel.grid.major   = grid_line,
      panel.grid.minor   = ggplot2::element_blank(),
      strip.background   = ggplot2::element_blank(),
      strip.text         = ggplot2::element_text(face = "bold", size = base_size, color = "black"),
      legend.title       = ggplot2::element_text(face = "bold", size = base_size - 1, color = "black"),
      legend.text        = ggplot2::element_text(size = base_size - 1.5, color = "black"),
      legend.key         = ggplot2::element_blank(),
      legend.background  = ggplot2::element_blank(),
      plot.margin        = ggplot2::margin(8, 10, 8, 8)
    )
}

# CNS 标准带黑框刻度 Colorbar
cns_colorbar <- function(title, height_cm = 3.0, width_cm = 0.35) {
  ggplot2::guide_colorbar(
    title           = title,
    barwidth        = grid::unit(width_cm, "cm"),
    barheight       = grid::unit(height_cm, "cm"),
    frame.colour    = "black",
    frame.linewidth = 0.4,
    ticks.colour    = "black",
    ticks.linewidth = 0.4
  )
}

# AI 友好型矢量 PDF 保存（强制 useDingbats = FALSE，防止散点在 Illustrator 变乱码）
save_cns_pdf <- function(plot_obj, filename, width, height) {
  dir.create(dirname(filename), recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(
    filename    = filename,
    plot        = plot_obj,
    device      = "pdf",
    width       = width,
    height      = height,
    useDingbats = FALSE
  )
}

sanitize_filename <- function(x) {
  gsub("[^A-Za-z0-9._-]", "_", as.character(x))
}

sanitize_sheet_names <- function(x) {
  clean <- gsub("[\\[\\]\\*\\?/\\\\:]", "_", as.character(x))
  clean <- substr(clean, 1, 31)
  make.unique(clean, sep = "_")
}

get_valid_latent_vars <- function(obj, latent_vars, test_use) {
  if (is.null(latent_vars) || !(test_use %in% c("LR", "negbinom", "poisson", "MAST"))) {
    return(NULL)
  }
  valid <- intersect(latent_vars, colnames(obj@meta.data))
  if (length(valid) == 0) return(NULL)
  return(valid)
}

# --- 1.3 CNS 级平均表达 Z-score 热图（5 锚点 RdBu 渐变 + 精致顶部色条） ---
plot_avg_zscore_heatmap <- function(obj, features, group_by, out_pdf = NULL,
                                    row_title = "Marker genes",
                                    colors = NULL, assay = "RNA",
                                    row_fontsize = 8, z_limit = 2,
                                    show_plot = TRUE) {
  mat <- get_avg_expr_matrix(obj, features = features, group_by = group_by, assay = assay)
  row_sds <- apply(mat, 1, stats::sd, na.rm = TRUE)
  mat <- mat[!is.na(row_sds) & row_sds > 0, , drop = FALSE]
  if (nrow(mat) == 0 || ncol(mat) < 2) {
    warning("有效基因数为 0 或分组数小于 2，跳过热图绘制。")
    return(invisible(NULL))
  }
  
  htdf <- t(scale(t(mat), center = TRUE, scale = TRUE))
  htdf[htdf > z_limit]  <- z_limit
  htdf[htdf < -z_limit] <- -z_limit
  
  # 5 锚点经典 Nature/Cell RdBu 配色
  col_fun <- circlize::colorRamp2(
    seq(-z_limit, z_limit, length.out = 5),
    c("#2166AC", "#67A9CF", "#F7F7F7", "#EF8A62", "#B2182B")
  )
  
  col_groups <- colnames(htdf)
  anno_col   <- get_color_palette(col_groups, colors)
  column_ha  <- ComplexHeatmap::HeatmapAnnotation(
    Group = col_groups,
    col = list(Group = anno_col),
    simple_anno_size = grid::unit(0.32, "cm"),
    border = TRUE,
    show_annotation_name = FALSE,
    show_legend = FALSE
  )
  
  ht <- ComplexHeatmap::Heatmap(
    htdf,
    name                     = "Z-score",
    top_annotation           = column_ha,
    cluster_columns          = FALSE,
    cluster_rows             = nrow(htdf) > 1,
    show_row_dend            = FALSE,
    row_title                = row_title,
    row_title_gp             = grid::gpar(fontsize = 10, fontface = "bold"),
    row_names_gp             = grid::gpar(fontface = "italic", fontsize = row_fontsize, col = "black"),
    row_names_side           = "left",
    column_names_gp          = grid::gpar(fontsize = 9.5, fontface = "bold", col = "black"),
    column_names_side        = "top",
    column_names_rot         = 45,
    border                   = TRUE,
    border_gp                = grid::gpar(col = "black", lwd = 0.8),
    rect_gp                  = grid::gpar(col = "white", lwd = 0.5),
    col                      = col_fun,
    heatmap_legend_param     = list(
      title           = "Z-score",
      title_gp        = grid::gpar(fontsize = 9, fontface = "bold"),
      labels_gp       = grid::gpar(fontsize = 8),
      legend_height   = grid::unit(3.2, "cm"),
      grid_width      = grid::unit(0.35, "cm"),
      border          = "black"
    )
  )
  
  if (isTRUE(show_plot)) {
    grid::grid.newpage()
    ComplexHeatmap::draw(ht, padding = grid::unit(c(4, 4, 4, 4), "mm"))
  }
  
  if (!is.null(out_pdf)) {
    dir.create(dirname(out_pdf), recursive = TRUE, showWarnings = FALSE)
    pdf_width  <- max(4.5, ncol(htdf) * 0.55 + 2.8)
    pdf_height <- max(4.0, min(26, nrow(htdf) * 0.20 + 2.2))
    grDevices::pdf(file = out_pdf, width = pdf_width, height = pdf_height, useDingbats = FALSE)
    tryCatch(
      ComplexHeatmap::draw(ht, padding = grid::unit(c(4, 4, 4, 4), "mm")),
      finally = grDevices::dev.off()
    )
  }
  invisible(ht)
}

# --- 1.4 CNS 级 EnrichR 富集（ComplexHeatmap 暖红渐变 + 描边气泡图） ---
run_and_plot_enrichr <- function(degs_sig_dt, dbs, out_root,
                                 use_padj = TRUE, pval_cutoff = 0.05,
                                 min_count = 3, top_n = 8, score_cap = 10,
                                 site = "Enrichr",
                                 show_plot = TRUE,
                                 show_individual_bars = FALSE) {
  dir.create(out_root, recursive = TRUE, showWarnings = FALSE)
  dbs         <- unique(dbs)
  pval_col    <- if (use_padj) "Adjusted.P.value" else "P.value"
  score_label <- if (use_padj) "-log10(padj)" else "-log10(P)"
  
  enrichR::setEnrichrSite(site)
  all_res_by_db <- stats::setNames(vector("list", length(dbs)), dbs)
  
  for (ct in unique(degs_sig_dt$cell_type)) {
    genes <- unique(degs_sig_dt[cell_type == ct]$gene)
    if (length(genes) < min_count) {
      message("  [EnrichR] 跳过 ", ct, "：显著基因不足 ", min_count, " 个。")
      next
    }
    message("  [EnrichR] 正在富集 ", ct, " (", length(genes), " genes)...")
    
    enriched <- tryCatch(enrichR::enrichr(genes, dbs), error = function(e) {
      warning("EnrichR 请求失败 (", ct, "): ", e$message); NULL
    })
    Sys.sleep(1)
    if (is.null(enriched)) next
    
    ct_safe <- sanitize_filename(ct)
    for (db in names(enriched)) {
      res_dt <- data.table::as.data.table(enriched[[db]])
      if (nrow(res_dt) == 0) next
      
      res_dt[, Count        := as.numeric(sub("/.*", "", Overlap))]
      res_dt[, GeneSet      := as.numeric(sub(".*/", "", Overlap))]
      res_dt[, OverlapRatio := Count / GeneSet]
      res_dt[, p_metric     := res_dt[[pval_col]]]
      res_dt[, score        := -log10(pmax(p_metric, 1e-300))]
      res_dt[, cell_type    := ct]
      
      sig_dt <- res_dt[Count >= min_count & p_metric < pval_cutoff][order(p_metric)]
      if (nrow(sig_dt) == 0) next
      
      db_dir <- file.path(out_root, db)
      dir.create(db_dir, recursive = TRUE, showWarnings = FALSE)
      file_prefix <- file.path(db_dir, paste0(db, "_", ct_safe))
      data.table::fwrite(sig_dt, file = paste0(file_prefix, ".tsv"), sep = "\t")
      
      plot_dt <- utils::head(sig_dt, 15)
      plot_dt[, Term_short := stringr::str_trunc(sub("\\s*\\(GO:.*\\)$", "", Term), 58)]
      plot_dt[, Term_short := factor(Term_short, levels = rev(unique(Term_short)))]
      
      p_bar <- ggplot2::ggplot(plot_dt, ggplot2::aes(x = Term_short, y = score, fill = score)) +
        ggplot2::geom_col(width = 0.72, color = "black", linewidth = 0.25) +
        ggplot2::coord_flip() +
        ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.08))) +
        ggplot2::scale_fill_gradientn(
          colors = c("#FEE5D9", "#FCAE91", "#FB6A4A", "#CB181D"),
          guide  = cns_colorbar(score_label)
        ) +
        ggplot2::labs(x = NULL, y = score_label, title = paste0(db, " | ", ct)) +
        theme_cns(base_size = 10)
      
      if (isTRUE(show_plot) && isTRUE(show_individual_bars)) print(p_bar)
      save_cns_pdf(p_bar, paste0(file_prefix, ".pdf"),
                   width = 9.5, height = max(2.6, nrow(plot_dt) * 0.34 + 1.2))
      
      all_res_by_db[[db]][[ct]] <- sig_dt
    }
  }
  
  summary_tables <- list()
  for (db in dbs) {
    ct_list <- all_res_by_db[[db]]
    if (length(ct_list) == 0) next
    
    combined <- data.table::rbindlist(ct_list, use.names = TRUE, fill = TRUE)
    if (nrow(combined) == 0) next
    summary_tables[[db]] <- combined
    
    if (grepl("^GO_", db)) {
      combined[, Term_clean := stringr::str_to_sentence(trimws(sub("\\s*\\(GO:.*\\)$", "", Term)))]
    } else {
      combined[, Term_clean := Term]
    }
    combined[, Term_clean := stringr::str_trunc(Term_clean, width = 56)]
    
    top_terms <- unique(combined[, utils::head(.SD[order(p_metric)], top_n), by = cell_type]$Term_clean)
    plot_dt   <- combined[Term_clean %in% top_terms]
    plot_dt   <- plot_dt[, .(
      score        = max(score, na.rm = TRUE),
      OverlapRatio = max(OverlapRatio, na.rm = TRUE),
      Count        = max(Count, na.rm = TRUE)
    ), by = .(Term_clean, cell_type)]
    plot_dt[, score_capped := pmin(score, score_cap)]
    
    wide_dt <- data.table::dcast(
      plot_dt, Term_clean ~ cell_type,
      value.var = "score_capped", fun.aggregate = max, fill = 0
    )
    mat <- as.matrix(wide_dt[, -1, with = FALSE])
    rownames(mat) <- wide_dt$Term_clean
    
    # 确定性层次聚类，确保热图和气泡图行列顺序严格一致
    hc_row    <- if (nrow(mat) > 1) stats::hclust(stats::dist(mat)) else FALSE
    hc_col    <- if (ncol(mat) > 1) stats::hclust(stats::dist(t(mat))) else FALSE
    row_order <- if (inherits(hc_row, "hclust")) rev(rownames(mat)[hc_row$order]) else rev(rownames(mat))
    col_order <- if (inherits(hc_col, "hclust")) colnames(mat)[hc_col$order] else colnames(mat)
    
    # 1) CNS ComplexHeatmap 汇总热图（暖珊瑚红渐变）
    seq_col <- circlize::colorRamp2(
      seq(0, max(2, max(mat)), length.out = 5),
      c("#FFFFFF", "#FEE5D9", "#FCAE91", "#FB6A4A", "#A50F15")
    )
    ht_enr <- ComplexHeatmap::Heatmap(
      mat,
      name                 = score_label,
      col                  = seq_col,
      cluster_rows         = hc_row,
      cluster_columns      = hc_col,
      show_row_dend        = FALSE,
      show_column_dend     = FALSE,
      row_names_side       = "left",
      row_names_gp         = grid::gpar(fontsize = 8.5, col = "black"),
      column_names_gp      = grid::gpar(fontsize = 9, fontface = "bold", col = "black"),
      column_names_rot     = 45,
      column_title         = paste0("EnrichR: ", db),
      column_title_gp      = grid::gpar(fontsize = 11, fontface = "bold"),
      border               = TRUE,
      border_gp            = grid::gpar(col = "black", lwd = 0.8),
      rect_gp              = grid::gpar(col = "grey90", lwd = 0.4),
      heatmap_legend_param = list(
        title         = score_label,
        title_gp      = grid::gpar(fontsize = 9, fontface = "bold"),
        labels_gp     = grid::gpar(fontsize = 8),
        legend_height = grid::unit(3.0, "cm"),
        grid_width    = grid::unit(0.35, "cm"),
        border        = "black"
      )
    )
    
    if (isTRUE(show_plot)) {
      grid::grid.newpage()
      ComplexHeatmap::draw(ht_enr, padding = grid::unit(c(4, 4, 4, 4), "mm"))
    }
    
    db_dir <- file.path(out_root, db)
    h_hm   <- max(4.2, min(20, nrow(mat) * 0.25 + 2.2))
    w_hm   <- max(6.2, ncol(mat) * 0.55 + 5.2)
    
    grDevices::pdf(file.path(db_dir, paste0("Summary_Heatmap_", db, ".pdf")),
                   width = w_hm, height = h_hm, useDingbats = FALSE)
    tryCatch(
      ComplexHeatmap::draw(ht_enr, padding = grid::unit(c(4, 4, 4, 4), "mm")),
      finally = grDevices::dev.off()
    )
    
    # 2) CNS 描边气泡图
    plot_dt[, Term_clean := factor(Term_clean, levels = row_order)]
    plot_dt[, cell_type  := factor(cell_type,  levels = col_order)]
    
    p_dot <- ggplot2::ggplot(plot_dt, ggplot2::aes(x = cell_type, y = Term_clean)) +
      ggplot2::geom_point(
        ggplot2::aes(fill = score_capped, size = OverlapRatio),
        shape = 21, color = "black", stroke = 0.45
      ) +
      ggplot2::scale_fill_gradientn(
        colors = c("#FFF5F0", "#FCBBA1", "#FB6A4A", "#CB181D", "#67000D"),
        guide  = cns_colorbar(score_label)
      ) +
      ggplot2::scale_size_continuous(range = c(2.0, 6.2), name = "Overlap Ratio") +
      ggplot2::labs(title = paste0("EnrichR: ", db), x = NULL, y = NULL) +
      theme_cns(base_size = 9.5, grid = TRUE) +
      ggplot2::theme(
        panel.border = ggplot2::element_rect(color = "black", fill = NA, linewidth = 0.6),
        axis.line    = ggplot2::element_blank(),
        axis.text.x  = ggplot2::element_text(angle = 45, hjust = 1, face = "bold"),
        axis.text.y  = ggplot2::element_text(size = 8.5)
      )
    
    if (isTRUE(show_plot)) print(p_dot)
    save_cns_pdf(p_dot, file.path(db_dir, paste0("Summary_Dotplot_", db, ".pdf")),
                 width = max(6.2, ncol(mat) * 0.55 + 5.4), height = h_hm)
  }
  invisible(summary_tables)
}

# --- 1.5 单细胞细胞类型内分组对比 & 交集分析（逻辑保持一致） ---
run_within_celltype_contrasts <- function(obj, cell_type_col, group_col, contrasts,
                                          assay = "RNA", test_use = "LR",
                                          latent_vars = NULL, max_cells = 500,
                                          min_cells = 10,
                                          logfc_cut = 0.25, padj_cut = 0.05,
                                          pct_diff_cut = 0.05,
                                          out_dir = "./Contrasts") {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  results_list <- list()
  
  for (cname in names(contrasts)) {
    pair <- contrasts[[cname]]; g1 <- unname(pair[1]); g2 <- unname(pair[2])
    message(">>> [sc-Contrast] ", cname, ": ", g1, " vs ", g2)
    ct_degs_list <- list()
    
    for (ct in unique(as.character(obj@meta.data[[cell_type_col]]))) {
      cells_use <- colnames(obj)[
        obj@meta.data[[cell_type_col]] == ct & obj@meta.data[[group_col]] %in% c(g1, g2)
      ]
      if (length(cells_use) == 0) next
      
      grp_counts <- table(obj@meta.data[cells_use, group_col])
      n1 <- ifelse(g1 %in% names(grp_counts), grp_counts[[g1]], 0)
      n2 <- ifelse(g2 %in% names(grp_counts), grp_counts[[g2]], 0)
      if (n1 < min_cells || n2 < min_cells) {
        message("    跳过 ", ct, " (", g1, "=", n1, ", ", g2, "=", n2, "，不足 ", min_cells, ")")
        next
      }
      
      sub_obj <- subset(obj, cells = cells_use)
      Seurat::Idents(sub_obj) <- sub_obj@meta.data[[group_col]]
      
      res <- tryCatch(
        Seurat::FindMarkers(
          object = sub_obj, assay = assay, ident.1 = g1, ident.2 = g2,
          test.use = test_use, logfc.threshold = 0.0, min.pct = 0.1,
          latent.vars = latent_vars, max.cells.per.ident = max_cells, only.pos = FALSE
        ),
        error = function(e) { warning("    FindMarkers 失败 (", ct, "): ", e$message); NULL }
      )
      
      if (!is.null(res) && nrow(res) > 0) {
        res_dt <- data.table::as.data.table(res, keep.rownames = "gene")
        res_dt[, `:=`(cell_type = ct, contrast = cname, ident.1 = g1, ident.2 = g2, pct.diff = pct.1 - pct.2)]
        ct_degs_list[[ct]] <- res_dt
      }
    }
    
    if (length(ct_degs_list) == 0) next
    all_c_dt <- data.table::rbindlist(ct_degs_list, use.names = TRUE, fill = TRUE)
    sig_c_dt <- all_c_dt[abs(avg_log2FC) > logfc_cut & p_val_adj < padj_cut & abs(pct.diff) > pct_diff_cut]
    
    cname_safe <- sanitize_filename(cname)
    saveRDS(all_c_dt, file.path(out_dir, paste0("all_DEGs_", cname_safe, ".rds")))
    saveRDS(sig_c_dt, file.path(out_dir, paste0("sig_DEGs_", cname_safe, ".rds")))
    
    if (nrow(sig_c_dt) > 0) {
      split_c <- split(as.data.frame(sig_c_dt), sig_c_dt$cell_type)
      names(split_c) <- sanitize_sheet_names(names(split_c))
      writexl::write_xlsx(split_c, path = file.path(out_dir, paste0("sig_DEGs_", cname_safe, ".xlsx")))
    }
    results_list[[cname]] <- list(all = all_c_dt, sig = sig_c_dt)
  }
  return(results_list)
}

intersect_celltype_and_contrast <- function(celltype_degs, contrast_degs,
                                            direction = c("up", "down", "both")) {
  direction <- match.arg(direction)
  c_dt <- data.table::copy(contrast_degs)
  if (direction == "up")   c_dt <- c_dt[avg_log2FC > 0 & pct.diff > 0]
  if (direction == "down") c_dt <- c_dt[avg_log2FC < 0 & pct.diff < 0]
  if (nrow(celltype_degs) == 0 || nrow(c_dt) == 0) return(data.table::data.table())
  
  dt1 <- celltype_degs[, .(gene, cell_type, p_val_ct = p_val, avg_log2FC_ct = avg_log2FC,
                           pct.diff_ct = pct.diff, p_val_adj_ct = p_val_adj)]
  dt2 <- c_dt[, .(gene, cell_type, contrast, ident.1, ident.2, p_val_cond = p_val,
                  avg_log2FC_cond = avg_log2FC, pct.diff_cond = pct.diff, p_val_adj_cond = p_val_adj)]
  merge(dt1, dt2, by = c("gene", "cell_type"))[order(cell_type, -avg_log2FC_cond)]
}

# --- 1.6 样本水平 Pseudo-bulk (edgeR QLF + limma-voom) ---
aggregate_counts_matrix <- function(counts_mat, group_vec) {
  grp_fac <- factor(group_vec)
  mm <- Matrix::sparse.model.matrix(~ 0 + grp_fac)
  colnames(mm) <- levels(grp_fac)
  as.matrix(counts_mat %*% mm)
}

fit_edger_and_limma <- function(pb_counts, design, coef_idx, group_factor) {
  dge  <- edgeR::DGEList(counts = pb_counts)
  keep <- edgeR::filterByExpr(dge, group = group_factor)
  dge  <- dge[keep, , keep.lib.sizes = FALSE]
  if (nrow(dge) < 10) return(list(edger = NULL, limma = NULL))
  dge <- edgeR::calcNormFactors(dge, method = "TMM")
  
  res_edger <- tryCatch({
    dge_e <- edgeR::estimateDisp(dge, design)
    fit_e <- edgeR::glmQLFit(dge_e, design)
    qlf   <- edgeR::glmQLFTest(fit_e, coef = coef_idx)
    dt    <- data.table::as.data.table(edgeR::topTags(qlf, n = Inf, sort.by = "none")$table, keep.rownames = "gene")
    dt[, stat := sign(logFC) * -log10(pmax(PValue, 1e-300))]
    dt
  }, error = function(e) { warning("edgeR 拟合失败: ", e$message); NULL })
  
  res_limma <- tryCatch({
    v     <- limma::voom(dge, design, plot = FALSE)
    fit_l <- limma::eBayes(limma::lmFit(v, design))
    dt    <- data.table::as.data.table(limma::topTable(fit_l, coef = coef_idx, number = Inf, sort.by = "none"), keep.rownames = "gene")
    dt[, stat := t]
    dt
  }, error = function(e) { warning("limma-voom 拟合失败: ", e$message); NULL })
  
  list(edger = res_edger, limma = res_limma)
}

run_pseudobulk_celltypes <- function(obj, cell_type_col, sample_col, assay = "RNA",
                                     min_cells = 10, min_samples = 2,
                                     logfc_cut = 0.5, padj_cut = 0.05, out_dir = "./PB") {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  counts_mat  <- get_raw_counts(obj, assay = assay)
  meta        <- obj@meta.data
  unit_id     <- paste(meta[[sample_col]], meta[[cell_type_col]], sep = "___")
  cell_n      <- table(unit_id)
  valid_units <- names(cell_n)[cell_n >= min_cells]
  
  keep_cells <- unit_id %in% valid_units
  pb_all     <- aggregate_counts_matrix(counts_mat[, keep_cells, drop = FALSE], unit_id[keep_cells])
  unit_meta  <- data.table::data.table(unit = colnames(pb_all))
  unit_meta[, c("sample", "cell_type") := data.table::tstrsplit(unit, "___", fixed = TRUE)]
  
  edger_list <- list(); limma_list <- list()
  for (ct in unique(unit_meta$cell_type)) {
    unit_meta[, is_target := factor(ifelse(cell_type == ct, "Target", "Rest"), levels = c("Rest", "Target"))]
    if (sum(unit_meta$is_target == "Target") < min_samples || sum(unit_meta$is_target == "Rest") < min_samples) {
      message("  [PB-CellType] 跳过 ", ct, "：有效样本数不足。")
      next
    }
    use_paired <- length(unique(unit_meta$sample)) > 1 && length(unique(unit_meta[is_target == "Target"]$sample)) > 1
    design <- if (use_paired) stats::model.matrix(~ sample + is_target, data = unit_meta) else stats::model.matrix(~ is_target, data = unit_meta)
    coef_idx <- which(colnames(design) == "is_targetTarget")
    
    fit_res <- fit_edger_and_limma(pb_all, design, coef_idx, unit_meta$is_target)
    if (!is.null(fit_res$edger)) { fit_res$edger[, cell_type := ct]; edger_list[[ct]] <- fit_res$edger }
    if (!is.null(fit_res$limma)) { fit_res$limma[, cell_type := ct]; limma_list[[ct]] <- fit_res$limma }
  }
  
  out <- list(
    edger = data.table::rbindlist(edger_list, use.names = TRUE, fill = TRUE),
    limma = data.table::rbindlist(limma_list, use.names = TRUE, fill = TRUE)
  )
  if (nrow(out$edger) > 0) {
    saveRDS(out$edger, file.path(out_dir, "PB_celltype_all_edgeR.rds"))
    sig_e <- out$edger[logFC > logfc_cut & FDR < padj_cut]
    if (nrow(sig_e) > 0) {
      sp <- split(as.data.frame(sig_e), sig_e$cell_type); names(sp) <- sanitize_sheet_names(names(sp))
      writexl::write_xlsx(sp, file.path(out_dir, "PB_celltype_sig_edgeR.xlsx"))
    }
  }
  if (nrow(out$limma) > 0) {
    saveRDS(out$limma, file.path(out_dir, "PB_celltype_all_limmaVoom.rds"))
    sig_l <- out$limma[logFC > logfc_cut & adj.P.Val < padj_cut]
    if (nrow(sig_l) > 0) {
      sp <- split(as.data.frame(sig_l), sig_l$cell_type); names(sp) <- sanitize_sheet_names(names(sp))
      writexl::write_xlsx(sp, file.path(out_dir, "PB_celltype_sig_limmaVoom.xlsx"))
    }
  }
  return(out)
}

run_pseudobulk_contrasts <- function(obj, cell_type_col, group_col, sample_col, contrasts,
                                     assay = "RNA", min_cells = 10, min_samples = 2,
                                     logfc_cut = 0.5, padj_cut = 0.05, out_dir = "./PB") {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  counts_mat <- get_raw_counts(obj, assay = assay)
  meta <- obj@meta.data
  all_contrast_pb <- list()
  
  for (cname in names(contrasts)) {
    pair <- contrasts[[cname]]; g1 <- unname(pair[1]); g2 <- unname(pair[2])
    message(">>> [PB-Contrast] ", cname, " (", g1, " vs ", g2, ")")
    edger_list <- list(); limma_list <- list()
    
    for (ct in unique(as.character(meta[[cell_type_col]]))) {
      idx <- which(meta[[cell_type_col]] == ct & meta[[group_col]] %in% c(g1, g2))
      if (length(idx) == 0) next
      
      sub_meta <- meta[idx, , drop = FALSE]
      unit_id  <- paste(sub_meta[[sample_col]], sub_meta[[group_col]], sep = "___")
      cell_n   <- table(unit_id)
      valid_u  <- names(cell_n)[cell_n >= min_cells]
      if (length(valid_u) < min_samples * 2) next
      
      keep_sub <- unit_id %in% valid_u
      pb_mat   <- aggregate_counts_matrix(counts_mat[, idx[keep_sub], drop = FALSE], unit_id[keep_sub])
      u_meta   <- data.table::data.table(unit = colnames(pb_mat))
      u_meta[, c("sample", "group") := data.table::tstrsplit(unit, "___", fixed = TRUE)]
      u_meta[, group := factor(group, levels = c(g2, g1))]
      
      n1 <- sum(u_meta$group == g1); n2 <- sum(u_meta$group == g2)
      if (n1 < min_samples || n2 < min_samples) {
        message("    跳过 ", ct, " (", g1, "=", n1, " 样本, ", g2, "=", n2, " 样本)")
        next
      }
      
      design  <- stats::model.matrix(~ group, data = u_meta)
      fit_res <- fit_edger_and_limma(pb_mat, design, 2, u_meta$group)
      if (!is.null(fit_res$edger)) {
        fit_res$edger[, `:=`(cell_type = ct, contrast = cname, ident.1 = g1, ident.2 = g2)]
        edger_list[[ct]] <- fit_res$edger
      }
      if (!is.null(fit_res$limma)) {
        fit_res$limma[, `:=`(cell_type = ct, contrast = cname, ident.1 = g1, ident.2 = g2)]
        limma_list[[ct]] <- fit_res$limma
      }
    }
    
    cname_safe <- sanitize_filename(cname)
    res_e <- data.table::rbindlist(edger_list, use.names = TRUE, fill = TRUE)
    res_l <- data.table::rbindlist(limma_list, use.names = TRUE, fill = TRUE)
    
    if (nrow(res_e) > 0) {
      saveRDS(res_e, file.path(out_dir, paste0("PB_contrast_", cname_safe, "_all_edgeR.rds")))
      sig_e <- res_e[abs(logFC) > logfc_cut & FDR < padj_cut]
      if (nrow(sig_e) > 0) {
        sp <- split(as.data.frame(sig_e), sig_e$cell_type); names(sp) <- sanitize_sheet_names(names(sp))
        writexl::write_xlsx(sp, file.path(out_dir, paste0("PB_contrast_", cname_safe, "_sig_edgeR.xlsx")))
      }
    }
    if (nrow(res_l) > 0) {
      saveRDS(res_l, file.path(out_dir, paste0("PB_contrast_", cname_safe, "_all_limmaVoom.rds")))
      sig_l <- res_l[abs(logFC) > logfc_cut & adj.P.Val < padj_cut]
      if (nrow(sig_l) > 0) {
        sp <- split(as.data.frame(sig_l), sig_l$cell_type); names(sp) <- sanitize_sheet_names(names(sp))
        writexl::write_xlsx(sp, file.path(out_dir, paste0("PB_contrast_", cname_safe, "_sig_limmaVoom.xlsx")))
      }
    }
    all_contrast_pb[[cname]] <- list(edger = res_e, limma = res_l)
  }
  return(all_contrast_pb)
}

# --- 1.7 CNS 级 fgsea 可视化（ComplexHeatmap 叠显著星号 * / ** / *** + 精致 NES 气泡图） ---
load_fgsea_pathways <- function(source = "msigdbr", species = "Homo sapiens",
                                msigdb_sets = NULL, gmt_files = NULL) {
  pathway_list <- list()
  if (source == "msigdbr") {
    if (!requireNamespace("msigdbr", quietly = TRUE)) stop("请先安装 msigdbr 包，或改用本地 GMT 文件。")
    is_v10 <- utils::packageVersion("msigdbr") >= "10.0.0"
    for (set_name in names(msigdb_sets)) {
      cfg <- msigdb_sets[[set_name]]
      df <- if (is_v10) {
        msigdbr::msigdbr(species = species, collection = cfg$category, subcollection = cfg$subcategory)
      } else {
        msigdbr::msigdbr(species = species, category = cfg$category, subcategory = cfg$subcategory)
      }
      pathway_list[[set_name]] <- split(df$gene_symbol, df$gs_name)
    }
  } else if (source == "gmt") {
    for (set_name in names(gmt_files)) {
      pathway_list[[set_name]] <- fgsea::gmtPathways(gmt_files[[set_name]])
    }
  }
  return(pathway_list)
}

run_and_plot_fgsea <- function(deg_dt, stat_col, pathway_list, out_dir,
                               prefix = "sc_celltype", padj_cut = 0.05,
                               top_n = 10, min_size = 15, max_size = 500,
                               show_plot = TRUE) {
  if (is.null(deg_dt) || nrow(deg_dt) == 0) return(invisible(NULL))
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  fgsea_out <- list()
  
  for (set_name in names(pathway_list)) {
    pathways <- pathway_list[[set_name]]
    res_list <- list()
    
    for (ct in unique(deg_dt$cell_type)) {
      sub_dt <- deg_dt[cell_type == ct & !is.na(get(stat_col)) & is.finite(get(stat_col))]
      if (nrow(sub_dt) < min_size) next
      
      sub_dt <- sub_dt[, .(rank_val = get(stat_col)[which.max(abs(get(stat_col)))]), by = gene]
      ranks  <- sort(stats::setNames(sub_dt$rank_val, sub_dt$gene), decreasing = TRUE)
      
      set.seed(42)
      fg <- fgsea::fgseaMultilevel(pathways = pathways, stats = ranks, minSize = min_size, maxSize = max_size)
      if (nrow(fg) > 0) {
        fg[, cell_type := ct]
        fg[, leadingEdge_str := vapply(leadingEdge, paste, collapse = ",", FUN.VALUE = character(1))]
        res_list[[ct]] <- fg[, .(pathway, pval, padj, log2err, ES, NES, size, cell_type, leadingEdge_str)]
      }
    }
    
    if (length(res_list) == 0) next
    all_fg <- data.table::rbindlist(res_list, use.names = TRUE, fill = TRUE)
    fgsea_out[[set_name]] <- all_fg
    
    set_dir <- file.path(out_dir, paste0(prefix, "_", set_name))
    dir.create(set_dir, recursive = TRUE, showWarnings = FALSE)
    data.table::fwrite(all_fg, file.path(set_dir, paste0("fgsea_all_", prefix, "_", set_name, ".tsv")), sep = "\t")
    
    sig_fg <- all_fg[padj < padj_cut]
    if (nrow(sig_fg) == 0) {
      message("  [fgsea] ", prefix, " - ", set_name, " 无显著通路。")
      next
    }
    
    top_pws <- unique(sig_fg[, utils::head(.SD[order(-abs(NES))], top_n), by = cell_type]$pathway)
    plot_dt <- all_fg[pathway %in% top_pws]
    plot_dt[, neg_log10_padj := pmin(-log10(pmax(padj, 1e-10)), 10)]
    plot_dt[, is_sig := ifelse(padj < padj_cut, "Sig", "NS")]
    plot_dt[, pathway_clean := stringr::str_to_title(gsub("_", " ", gsub("^(HALLMARK_|KEGG_|REACTOME_)", "", pathway)))]
    plot_dt[, pathway_clean := stringr::str_trunc(pathway_clean, width = 54)]
    
    # 同时构建 NES 矩阵和 padj 矩阵（严格行列对齐，供热图叠加显著性星号）
    wide_nes  <- data.table::dcast(plot_dt, pathway_clean ~ cell_type, value.var = "NES",  fill = 0)
    wide_padj <- data.table::dcast(plot_dt, pathway_clean ~ cell_type, value.var = "padj", fill = 1)
    
    mat_nes  <- as.matrix(wide_nes[, -1, with = FALSE]);  rownames(mat_nes)  <- wide_nes$pathway_clean
    mat_padj <- as.matrix(wide_padj[, -1, with = FALSE]); rownames(mat_padj) <- wide_padj$pathway_clean
    mat_padj <- mat_padj[rownames(mat_nes), colnames(mat_nes), drop = FALSE]
    
    hc_row  <- if (nrow(mat_nes) > 1) stats::hclust(stats::dist(mat_nes)) else FALSE
    hc_col  <- if (ncol(mat_nes) > 1) stats::hclust(stats::dist(t(mat_nes))) else FALSE
    row_ord <- if (inherits(hc_row, "hclust")) rev(rownames(mat_nes)[hc_row$order]) else rev(rownames(mat_nes))
    col_ord <- if (inherits(hc_col, "hclust")) colnames(mat_nes)[hc_col$order] else colnames(mat_nes)
    
    nes_lim <- max(2, min(3.2, max(abs(mat_nes), na.rm = TRUE)))
    nes_col <- circlize::colorRamp2(
      seq(-nes_lim, nes_lim, length.out = 5),
      c("#2166AC", "#67A9CF", "#F7F7F7", "#EF8A62", "#B2182B")
    )
    
    # 1) CNS 叠星号 NES 热图（* padj<0.05, ** padj<0.01, *** padj<0.001）
    ht_nes <- ComplexHeatmap::Heatmap(
      mat_nes,
      name             = "NES",
      col              = nes_col,
      cluster_rows     = hc_row,
      cluster_columns  = hc_col,
      show_row_dend    = FALSE,
      show_column_dend = FALSE,
      row_names_side   = "left",
      row_names_gp     = grid::gpar(fontsize = 8.5, col = "black"),
      column_names_gp  = grid::gpar(fontsize = 9, fontface = "bold", col = "black"),
      column_names_rot = 45,
      column_title     = paste0("fgsea NES: ", prefix, " (", set_name, ")\n* padj<0.05  ** padj<0.01  *** padj<0.001"),
      column_title_gp  = grid::gpar(fontsize = 10, fontface = "bold"),
      border           = TRUE,
      border_gp        = grid::gpar(col = "black", lwd = 0.8),
      rect_gp          = grid::gpar(col = "white", lwd = 0.6),
      cell_fun         = function(j, i, x, y, width, height, fill) {
        p_val <- mat_padj[i, j]
        star  <- if (is.na(p_val)) "" else if (p_val < 0.001) "***" else if (p_val < 0.01) "**" else if (p_val < 0.05) "*" else ""
        if (nzchar(star)) {
          txt_col <- if (abs(mat_nes[i, j]) > nes_lim * 0.65) "white" else "black"
          grid::grid.text(star, x, y, gp = grid::gpar(fontsize = 9, fontface = "bold", col = txt_col))
        }
      },
      heatmap_legend_param = list(
        title         = "NES",
        title_gp      = grid::gpar(fontsize = 9, fontface = "bold"),
        labels_gp     = grid::gpar(fontsize = 8),
        legend_height = grid::unit(3.2, "cm"),
        grid_width    = grid::unit(0.35, "cm"),
        border        = "black"
      )
    )
    
    if (isTRUE(show_plot)) {
      grid::grid.newpage()
      ComplexHeatmap::draw(ht_nes, padding = grid::unit(c(4, 4, 4, 4), "mm"))
    }
    
    h_fig <- max(4.2, min(20, nrow(mat_nes) * 0.26 + 2.4))
    w_fig <- max(6.2, ncol(mat_nes) * 0.60 + 5.4)
    
    grDevices::pdf(file.path(set_dir, paste0("NES_Heatmap_", set_name, ".pdf")),
                   width = w_fig, height = h_fig, useDingbats = FALSE)
    tryCatch(
      ComplexHeatmap::draw(ht_nes, padding = grid::unit(c(4, 4, 4, 4), "mm")),
      finally = grDevices::dev.off()
    )
    
    # 2) CNS NES 气泡图（显著项实黑描边，非显著浅灰半透明）
    plot_dt[, pathway_clean := factor(pathway_clean, levels = row_ord)]
    plot_dt[, cell_type     := factor(cell_type,     levels = col_ord)]
    
    p_dot <- ggplot2::ggplot(plot_dt, ggplot2::aes(x = cell_type, y = pathway_clean)) +
      ggplot2::geom_point(
        ggplot2::aes(fill = NES, size = neg_log10_padj, color = is_sig, stroke = is_sig),
        shape = 21
      ) +
      ggplot2::scale_fill_gradientn(
        colors = c("#2166AC", "#67A9CF", "#F7F7F7", "#EF8A62", "#B2182B"),
        limits = c(-nes_lim, nes_lim),
        oob    = scales::squish,
        guide  = cns_colorbar("NES")
      ) +
      ggplot2::scale_color_manual(values = c(Sig = "black", NS = "grey78"), name = paste0("padj < ", padj_cut)) +
      ggplot2::scale_discrete_manual(aesthetics = "stroke", values = c(Sig = 0.75, NS = 0.35), guide = "none") +
      ggplot2::scale_size_continuous(range = c(1.6, 6.4), name = "-log10(padj)") +
      ggplot2::labs(title = paste0("fgsea: ", prefix, " | ", set_name), x = NULL, y = NULL) +
      theme_cns(base_size = 9.5, grid = TRUE) +
      ggplot2::theme(
        panel.border = ggplot2::element_rect(color = "black", fill = NA, linewidth = 0.6),
        axis.line    = ggplot2::element_blank(),
        axis.text.x  = ggplot2::element_text(angle = 45, hjust = 1, face = "bold"),
        axis.text.y  = ggplot2::element_text(size = 8.5)
      )
    
    if (isTRUE(show_plot)) print(p_dot)
    save_cns_pdf(p_dot, file.path(set_dir, paste0("NES_Dotplot_", set_name, ".pdf")),
                 width = w_fig, height = h_fig)
  }
  invisible(fgsea_out)
}

# --- 1.8 CNS 级单细胞 vs Pseudo-bulk 一致性散点图 + 堆叠交集柱状图 ---
plot_sc_vs_pb_consistency <- function(sc_dt, pb_dt,
                                      pb_label = "limma-voom",
                                      sc_logfc_cut = 0.25, pb_logfc_cut = 0.5,
                                      padj_cut = 0.05, top_label_n = 5,
                                      out_dir = "./Consistency",
                                      prefix = "celltype",
                                      show_plot = TRUE) {
  if (is.null(sc_dt) || nrow(sc_dt) == 0 || is.null(pb_dt) || nrow(pb_dt) == 0) {
    message("  [Consistency] 输入为空，跳过 ", prefix, " 一致性分析。")
    return(invisible(NULL))
  }
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  pb_padj_col <- if ("adj.P.Val" %in% names(pb_dt)) "adj.P.Val" else "FDR"
  sc_sub <- sc_dt[, .(gene, cell_type = as.character(cell_type), sc_log2FC = avg_log2FC, sc_padj = p_val_adj)]
  pb_sub <- pb_dt[, c("gene", "cell_type", "logFC", pb_padj_col), with = FALSE]
  data.table::setnames(pb_sub, c("gene", "cell_type", "pb_log2FC", "pb_padj"))
  pb_sub[, cell_type := as.character(cell_type)]
  
  m_dt <- merge(sc_sub, pb_sub, by = c("gene", "cell_type"))
  m_dt <- m_dt[is.finite(sc_log2FC) & is.finite(pb_log2FC) & !is.na(sc_padj) & !is.na(pb_padj)]
  if (nrow(m_dt) == 0) return(invisible(NULL))
  
  m_dt[, sig_sc := abs(sc_log2FC) > sc_logfc_cut & sc_padj < padj_cut]
  m_dt[, sig_pb := abs(pb_log2FC) > pb_logfc_cut & pb_padj < padj_cut]
  m_dt[, status := data.table::fcase(
    sig_sc & sig_pb & sc_log2FC > 0 & pb_log2FC > 0, "Both Up",
    sig_sc & sig_pb & sc_log2FC < 0 & pb_log2FC < 0, "Both Down",
    sig_sc & sig_pb & (sc_log2FC * pb_log2FC < 0),   "Discordant",
    sig_sc & !sig_pb,                                "SC only",
    !sig_sc & sig_pb,                                "PB only",
    default = "NS"
  )]
  
  status_levels <- c("NS", "SC only", "PB only", "Discordant", "Both Down", "Both Up")
  m_dt[, status := factor(status, levels = status_levels)]
  data.table::setorder(m_dt, status)
  
  stats_dt <- m_dt[, {
    valid_cor <- .N >= 3 && stats::sd(sc_log2FC) > 0 && stats::sd(pb_log2FC) > 0
    r_p  <- if (valid_cor) stats::cor(sc_log2FC, pb_log2FC, method = "pearson") else NA_real_
    r_s  <- if (valid_cor) stats::cor(sc_log2FC, pb_log2FC, method = "spearman") else NA_real_
    n_up <- sum(status == "Both Up")
    n_dn <- sum(status == "Both Down")
    .(
      n_genes = .N, pearson_r = r_p, spearman_r = r_s,
      n_both_up = n_up, n_both_down = n_dn,
      n_sc_only = sum(status == "SC only"), n_pb_only = sum(status == "PB only"),
      cor_expr  = sprintf("italic(r) == %.2f * ',' ~~ italic(rho) == %.2f", r_p, r_s),
      cnt_txt   = sprintf("Both: %d Up / %d Down", n_up, n_dn)
    )
  }, by = cell_type]
  
  label_up <- m_dt[status == "Both Up"][order(-(abs(sc_log2FC) + abs(pb_log2FC))),
                                        utils::head(.SD, top_label_n), by = cell_type]
  label_dn <- m_dt[status == "Both Down"][order(-(abs(sc_log2FC) + abs(pb_log2FC))),
                                          utils::head(.SD, top_label_n), by = cell_type]
  label_dt <- data.table::rbindlist(list(label_up, label_dn), use.names = TRUE)
  
  status_cols <- c(
    "NS"         = "#E2E2E2",
    "SC only"    = "#9ECAE1",
    "PB only"    = "#FDBE85",
    "Discordant" = "#8C510A",
    "Both Down"  = "#2166AC",
    "Both Up"    = "#B2182B"
  )
  
  n_ct   <- length(unique(m_dt$cell_type))
  ncol_f <- min(3, n_ct)
  nrow_f <- ceiling(n_ct / ncol_f)
  
  base_theme <- if (exists("theme_cns")) {
    theme_cns(base_size = 9.5)
  } else {
    ggplot2::theme_classic(base_size = 9.5) +
      ggplot2::theme(
        plot.title       = ggplot2::element_text(face = "bold", size = 10.5, hjust = 0, color = "black"),
        strip.background = ggplot2::element_blank(),
        strip.text       = ggplot2::element_text(face = "bold", size = 9.5, color = "black"),
        axis.text        = ggplot2::element_text(color = "black"),
        axis.title       = ggplot2::element_text(face = "bold", color = "black")
      )
  }
  
  p_scatter <- ggplot2::ggplot(m_dt, ggplot2::aes(x = sc_log2FC, y = pb_log2FC)) +
    # 修复点：将 dashed 0 线与 dotted 阈值线拆开，确保每个图层 linetype 长度为 1
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "grey55", linewidth = 0.4) +
    ggplot2::geom_hline(yintercept = c(-pb_logfc_cut, pb_logfc_cut), linetype = "dotted", color = "grey65", linewidth = 0.35) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "grey55", linewidth = 0.4) +
    ggplot2::geom_vline(xintercept = c(-sc_logfc_cut, sc_logfc_cut), linetype = "dotted", color = "grey65", linewidth = 0.35) +
    ggplot2::geom_point(
      data = m_dt[!(status %in% c("Both Up", "Both Down"))],
      ggplot2::aes(color = status), size = 1.1, alpha = 0.45
    ) +
    ggplot2::geom_point(
      data = m_dt[status %in% c("Both Up", "Both Down")],
      ggplot2::aes(fill = status), shape = 21, color = "black", stroke = 0.25, size = 1.8, alpha = 0.92
    ) +
    ggplot2::scale_color_manual(values = status_cols, drop = FALSE, name = "Category") +
    ggplot2::scale_fill_manual(values = status_cols, drop = FALSE, guide = "none") +
    ggplot2::geom_text(
      data = stats_dt, ggplot2::aes(x = -Inf, y = Inf, label = cor_expr),
      parse = TRUE, hjust = -0.06, vjust = 1.35, size = 3.0, color = "black", inherit.aes = FALSE
    ) +
    ggplot2::geom_text(
      data = stats_dt, ggplot2::aes(x = -Inf, y = Inf, label = cnt_txt),
      hjust = -0.06, vjust = 2.85, size = 2.7, color = "grey25", inherit.aes = FALSE
    ) +
    ggplot2::facet_wrap(~ cell_type, scales = "free", ncol = ncol_f) +
    ggplot2::labs(
      title = paste0("Single-cell vs. Pseudo-bulk (", pb_label, ") | ", prefix),
      x     = expression(bold("Single-cell log"[2]*"FC")),
      y     = bquote(bold("Pseudo-bulk ("*.(pb_label)*") log"[2]*"FC"))
    ) +
    base_theme +
    ggplot2::theme(
      panel.border    = ggplot2::element_rect(color = "black", fill = NA, linewidth = 0.55),
      axis.line       = ggplot2::element_blank(),
      legend.position = "bottom"
    ) +
    ggplot2::guides(color = ggplot2::guide_legend(nrow = 1, override.aes = list(size = 2.6, alpha = 1)))
  
  if (nrow(label_dt) > 0) {
    if (requireNamespace("ggrepel", quietly = TRUE)) {
      p_scatter <- p_scatter + ggrepel::geom_text_repel(
        data = label_dt, ggplot2::aes(label = gene, color = status),
        size = 2.6, fontface = "italic", max.overlaps = 18,
        segment.size = 0.25, segment.color = "grey40", min.segment.length = 0.1,
        box.padding = 0.28, show.legend = FALSE
      )
    } else {
      p_scatter <- p_scatter + ggplot2::geom_text(
        data = label_dt, ggplot2::aes(label = gene, color = status),
        size = 2.6, fontface = "italic", vjust = -0.4, check_overlap = TRUE, show.legend = FALSE
      )
    }
  }
  
  if (isTRUE(show_plot)) print(p_scatter)
  pref_safe <- sanitize_filename(paste0(prefix, "_", pb_label))
  ggplot2::ggsave(
    file.path(out_dir, paste0("Scatter_SC_vs_PB_", pref_safe, ".pdf")),
    plot = p_scatter, device = "pdf",
    width = max(6.2, ncol_f * 3.8 + 0.8), height = max(4.6, nrow_f * 3.5 + 1.1),
    useDingbats = FALSE
  )
  
  # 显著基因交集柱状图
  bar_dt <- m_dt[status != "NS", .N, by = .(cell_type, status)]
  if (nrow(bar_dt) > 0) {
    p_bar <- ggplot2::ggplot(bar_dt, ggplot2::aes(x = cell_type, y = N, fill = status)) +
      ggplot2::geom_col(position = "stack", width = 0.68, color = "black", linewidth = 0.25) +
      ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.08))) +
      ggplot2::scale_fill_manual(values = status_cols, name = "Category") +
      ggplot2::labs(
        title = paste0("DEG Concordance Summary (", pb_label, ") | ", prefix),
        x = NULL, y = "Number of Significant DEGs"
      ) +
      base_theme +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, face = "bold"))
    
    if (isTRUE(show_plot)) print(p_bar)
    ggplot2::ggsave(
      file.path(out_dir, paste0("Barplot_Overlap_", pref_safe, ".pdf")),
      plot = p_bar, device = "pdf",
      width = max(5.5, n_ct * 0.65 + 2.8), height = 4.2,
      useDingbats = FALSE
    )
  }
  
  conc_dt <- m_dt[status %in% c("Both Up", "Both Down")][order(cell_type, status, -(abs(sc_log2FC) + abs(pb_log2FC)))]
  data.table::fwrite(stats_dt[, .(cell_type, n_genes, pearson_r, spearman_r,
                                  n_both_up, n_both_down, n_sc_only, n_pb_only)],
                     file.path(out_dir, paste0("Stats_SC_vs_PB_", pref_safe, ".tsv")), sep = "\t")
  if (nrow(conc_dt) > 0) {
    saveRDS(conc_dt, file.path(out_dir, paste0("Concordant_DEGs_", pref_safe, ".rds")))
    sp_c <- split(as.data.frame(conc_dt), conc_dt$cell_type)
    names(sp_c) <- sanitize_sheet_names(names(sp_c))
    writexl::write_xlsx(sp_c, file.path(out_dir, paste0("Concordant_DEGs_", pref_safe, ".xlsx")))
  }
  
  invisible(list(merged = m_dt, concordant = conc_dt, stats = stats_dt))
}

# ==============================================================================
# 2. 直接读取环境中的 scdata 并做实时质控（按 Ctrl+Enter 逐步运行） ----
# ==============================================================================
if (!exists("scdata", envir = .GlobalEnv)) {
  stop("当前 R 环境中未找到对象 'scdata'，请先载入后再运行本节。")
}
seurat_obj <- get("scdata", envir = .GlobalEnv)
stopifnot("scdata 必须是 Seurat 对象" = inherits(seurat_obj, "Seurat"))

DefaultAssay(seurat_obj) <- ASSAY_NAME

# 【检查点 1】查看所有可用列名，核对第 0 节填写的 CELL_TYPE_COL / GROUP_COL / SAMPLE_COL
colnames(seurat_obj@meta.data)

stopifnot(
  "CELL_TYPE_COL 不在 meta.data 中" = CELL_TYPE_COL %in% colnames(seurat_obj@meta.data),
  "GROUP_COL 不在 meta.data 中"     = GROUP_COL %in% colnames(seurat_obj@meta.data),
  "SAMPLE_COL 不在 meta.data 中"    = SAMPLE_COL %in% colnames(seurat_obj@meta.data)
)

# 实时检查各细胞类型在不同分组和样本中的细胞数分布
table(seurat_obj@meta.data[[CELL_TYPE_COL]], seurat_obj@meta.data[[GROUP_COL]])
table(seurat_obj@meta.data[[CELL_TYPE_COL]], seurat_obj@meta.data[[SAMPLE_COL]])

# 锁定自定义细胞类型 Idents 与统一配色
seurat_obj[[CELL_TYPE_COL]] <- factor(seurat_obj@meta.data[[CELL_TYPE_COL]])
Idents(seurat_obj) <- CELL_TYPE_COL
all_cell_types <- levels(Idents(seurat_obj))
cell_palette   <- get_color_palette(all_cell_types, CELL_COLORS)
valid_latent   <- get_valid_latent_vars(seurat_obj, c("nCount_RNA", "percent.mt"), "LR")

# ==============================================================================
# 3. 自定义细胞类型间差异分析 (FindAllMarkers) ----
# ==============================================================================
degs_raw <- FindAllMarkers(
  object              = seurat_obj,
  assay               = ASSAY_NAME,
  test.use            = "LR",
  logfc.threshold     = 0.0,               # 保留全量基因供 fgsea 与相关性散点图使用
  latent.vars         = valid_latent,
  max.cells.per.ident = 1000
)

degs_dt <- as.data.table(degs_raw)
degs_dt[, `:=`(pct.diff = pct.1 - pct.2, cell_type = as.character(cluster))]

dir.create(file.path(OUT_DIR, "01_DEGs"), recursive = TRUE, showWarnings = FALSE)
saveRDS(degs_dt, file.path(OUT_DIR, "01_DEGs/all_degs_by_celltype.rds"))

# 筛选显著上调 Marker
degs_sig <- degs_dt[avg_log2FC > 0.5 & p_val_adj < 0.05 & pct.diff > 0]

# 【检查点 2】实时查看各细胞类型显著 Marker 数量及 Top 基因
table(degs_sig$cell_type)
head(degs_sig[order(cell_type, -avg_log2FC)], 15)

if (nrow(degs_sig) > 0) {
  sp_sig <- split(as.data.frame(degs_sig), degs_sig$cell_type)
  names(sp_sig) <- sanitize_sheet_names(names(sp_sig))
  writexl::write_xlsx(sp_sig, file.path(OUT_DIR, "01_DEGs/sig_DEGs_by_celltype.xlsx"))
}

# ==============================================================================
# 4. 实时可视化：多亚群火山图、Z-score 平均热图、DoHeatmap ----
# ==============================================================================
# 4.1 多亚群火山图
if (requireNamespace("scRNAtoolVis", quietly = TRUE)) {
  df_vol <- as.data.frame(degs_dt)
  df_vol$cluster <- factor(df_vol$cell_type, levels = all_cell_types)
  active_cts <- unique(as.character(df_vol$cluster[abs(df_vol$avg_log2FC) >= 0.25]))
  
  if (length(active_cts) > 0) {
    p_vol <- scRNAtoolVis::jjVolcano(
      diffData = df_vol, log2FC.cutoff = 0.25, size = 3.0, fontface = "italic",
      tile.col = unname(cell_palette[active_cts]), topGeneN = 5
    )
    if (SHOW_PLOTS) print(p_vol)
    ggsave(file.path(OUT_DIR, "02_jjVolcano_by_celltype.pdf"), p_vol,
           width = max(8, length(active_cts) * 1.6), height = 6)
  }
}

# 4.2 Top10 Marker 平均表达 Z-score 热图
top10_degs <- degs_dt %>%
  as_tibble() %>%
  filter(avg_log2FC > 0, p_val_adj < 0.05) %>%
  group_by(cell_type) %>%
  slice_max(order_by = avg_log2FC, n = 10, with_ties = FALSE) %>%
  ungroup()

fwrite(top10_degs, file.path(OUT_DIR, "01_DEGs/top10_markers_by_celltype.csv"))

if (nrow(top10_degs) > 0) {
  plot_avg_zscore_heatmap(
    obj = seurat_obj, features = unique(top10_degs$gene), group_by = CELL_TYPE_COL,
    out_pdf = file.path(OUT_DIR, "02_Heatmap_avg_top10.pdf"),
    row_title = "Top 10 DEGs", colors = cell_palette, assay = ASSAY_NAME,
    row_fontsize = 7, show_plot = SHOW_PLOTS
  )
}

# 4.3 自定义 Marker 热图（若第 0 节填写了 CUSTOM_MARKERS）
if (!is.null(CUSTOM_MARKERS) && length(CUSTOM_MARKERS) > 0) {
  plot_avg_zscore_heatmap(
    obj = seurat_obj, features = CUSTOM_MARKERS, group_by = CELL_TYPE_COL,
    out_pdf = file.path(OUT_DIR, "02_Heatmap_avg_customMarkers.pdf"),
    row_title = "Custom Markers", colors = cell_palette, assay = ASSAY_NAME,
    row_fontsize = 10, show_plot = SHOW_PLOTS
  )
}

# 4.4 单细胞下采样 DoHeatmap
if (nrow(top10_degs) > 0) {
  sele_genes  <- unique(top10_degs$gene)
  seurat_down <- subset(seurat_obj, downsample = 100)
  seurat_down <- ScaleData(seurat_down, features = sele_genes, assay = ASSAY_NAME, verbose = FALSE)
  
  p_do <- DoHeatmap(
    seurat_down, features = sele_genes, group.by = CELL_TYPE_COL,
    group.colors = unname(cell_palette[levels(Idents(seurat_down))]),
    disp.min = -2, disp.max = 2
  ) + scale_fill_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu"))[-c(1, 11)])
  
  if (SHOW_PLOTS) print(p_do)
  ggsave(file.path(OUT_DIR, "02_DoHeatmap_singlecell_top10.pdf"), p_do,
         width = 10, height = max(6, length(sele_genes) * 0.14 + 2))
}

# ==============================================================================
# 5. EnrichR 通路富集与实时汇总图（需联网；离线可直接跳过本节） ----
# ==============================================================================
enrichr_dbs <- c(
  "GO_Biological_Process_2023",
  "GO_Molecular_Function_2023",
  "KEGG_2021_Human",
  "Reactome_2022",
  "MSigDB_Hallmark_2020"
)

enrichr_res <- run_and_plot_enrichr(
  degs_sig_dt = degs_sig,
  dbs         = enrichr_dbs,
  out_root    = file.path(OUT_DIR, "03_EnrichR"),
  use_padj    = TRUE,          # 若某亚群无 padj 显著通路，可改为 FALSE
  pval_cutoff = 0.05,
  min_count   = 3,
  top_n       = 8,
  show_plot   = SHOW_PLOTS
)

# ==============================================================================
# 6. 自定义分组细胞类型内对比（如 PTX vs DX）与交集基因 ----
# ==============================================================================
contrast_res   <- list()
shared_results <- list()

if (!is.null(MY_CONTRASTS) && length(MY_CONTRASTS) > 0) {
  contrast_res <- run_within_celltype_contrasts(
    obj           = seurat_obj,
    cell_type_col = CELL_TYPE_COL,
    group_col     = GROUP_COL,
    contrasts     = MY_CONTRASTS,
    assay         = ASSAY_NAME,
    test_use      = "LR",
    latent_vars   = valid_latent,
    max_cells     = 500,
    min_cells     = 10,
    logfc_cut     = 0.25,
    padj_cut      = 0.05,
    pct_diff_cut  = 0.05,
    out_dir       = file.path(OUT_DIR, "04_Contrasts")
  )
  
  # 【检查点 3】实时查看第一组对比各细胞类型的显著上下调基因数
  first_contrast <- names(MY_CONTRASTS)[1]
  if (!is.null(contrast_res[[first_contrast]])) {
    dt_c <- contrast_res[[first_contrast]]$sig
    print(table(dt_c$cell_type, ifelse(dt_c$avg_log2FC > 0, "Up", "Down")))
  }
  
  # 交集分析：细胞类型固有高表达 + 目标条件下进一步上调
  dir.create(file.path(OUT_DIR, "05_Intersection"), recursive = TRUE, showWarnings = FALSE)
  for (cname in names(contrast_res)) {
    sh_dt <- intersect_celltype_and_contrast(degs_sig, contrast_res[[cname]]$sig, direction = "up")
    shared_results[[cname]] <- sh_dt
    if (nrow(sh_dt) > 0) {
      cname_safe <- sanitize_filename(cname)
      saveRDS(sh_dt, file.path(OUT_DIR, "05_Intersection", paste0("shared_up_", cname_safe, ".rds")))
      sp_sh <- split(as.data.frame(sh_dt), sh_dt$cell_type)
      names(sp_sh) <- sanitize_sheet_names(names(sp_sh))
      writexl::write_xlsx(sp_sh, file.path(OUT_DIR, "05_Intersection", paste0("shared_up_", cname_safe, ".xlsx")))
    }
  }
  
  if (length(shared_results) > 0) head(shared_results[[first_contrast]], 15)
}

# ==============================================================================
# 7. 样本水平 Pseudo-bulk 验证（edgeR QLF + limma-voom） ----
# ==============================================================================
# 7.1 细胞类型间 Pseudo-bulk（自动加入样本配对协变量）
pb_celltype_res <- run_pseudobulk_celltypes(
  obj = seurat_obj, cell_type_col = CELL_TYPE_COL, sample_col = SAMPLE_COL,
  assay = ASSAY_NAME, min_cells = 10, min_samples = 2,
  logfc_cut = 0.5, padj_cut = 0.05,
  out_dir = file.path(OUT_DIR, "06_Pseudobulk")
)

# 7.2 细胞类型内分组对比 Pseudo-bulk

first_contrast <- names(MY_CONTRASTS)[1]
pb_edger_dt    <- pb_contrast_res[[first_contrast]]$edger

if (!is.null(pb_edger_dt) && nrow(pb_edger_dt) > 0) {
  print(head(pb_edger_dt[order(FDR)], 15))
  # 查看各细胞类型在 edgeR 下的显著差异基因数 (|logFC| > 0.5 & FDR < 0.05)
  sig_e <- pb_edger_dt[abs(logFC) > 0.5 & FDR < 0.05]
  if (nrow(sig_e) > 0) {
    print(table(sig_e$cell_type, ifelse(sig_e$logFC > 0, "Up", "Down")))
  } else {
    message("提示：", first_contrast, " 在 FDR < 0.05 & |logFC| > 0.5 下暂无显著基因，可检查 PValue < 0.05。")
  }
}

# ==============================================================================
# 8. fgsea 全基因排序富集与 NES 实时气泡图/热图（PB 改用 edgeR stat 排序） ----
# ==============================================================================
fgsea_pathways <- load_fgsea_pathways(
  source      = "msigdbr",
  species     = "Homo sapiens",
  msigdb_sets = list(
    Hallmark = list(category = "H",  subcategory = NULL),
    KEGG     = list(category = "C2", subcategory = "CP:KEGG_LEGACY"), # 若提示不存在改为 "CP:KEGG"
    Reactome = list(category = "C2", subcategory = "CP:REACTOME")
  )
)

# 8.1 基于单细胞细胞类型全量 DEG (avg_log2FC 排序)
fgsea_sc_res <- run_and_plot_fgsea(
  deg_dt       = degs_dt,
  stat_col     = "avg_log2FC",
  pathway_list = fgsea_pathways,
  out_dir      = file.path(OUT_DIR, "07_fgsea"),
  prefix       = "sc_celltype",
  padj_cut     = 0.05,
  top_n        = 10,
  show_plot    = SHOW_PLOTS
)

# 8.2 基于 Pseudo-bulk 分组对比结果（改用 edgeR 的 signed -log10(PValue) 排序）
fgsea_pb_res <- list()
for (cname in names(pb_contrast_res)) {
  edger_dt <- pb_contrast_res[[cname]]$edger
  if (!is.null(edger_dt) && nrow(edger_dt) > 0) {
    fgsea_pb_res[[cname]] <- run_and_plot_fgsea(
      deg_dt       = edger_dt,
      stat_col     = "stat",
      pathway_list = fgsea_pathways,
      out_dir      = file.path(OUT_DIR, "07_fgsea"),
      prefix       = paste0("PB_edgeR_", sanitize_filename(cname)),
      padj_cut     = 0.05,
      top_n        = 10,
      show_plot    = SHOW_PLOTS
    )
  }
}

# ==============================================================================
# 9. 单细胞 vs Pseudo-bulk (edgeR) 一致性交叉验证 ----
# ==============================================================================
consistency_dir <- file.path(OUT_DIR, "08_SC_vs_PB_Consistency")

# 9.1 细胞类型 Marker 一致性（SC FindAllMarkers vs PB edgeR）
cons_ct_edger <- NULL
if (exists("pb_celltype_res") && !is.null(pb_celltype_res$edger) && nrow(pb_celltype_res$edger) > 0) {
  cons_ct_edger <- plot_sc_vs_pb_consistency(
    sc_dt        = degs_dt,
    pb_dt        = pb_celltype_res$edger,
    pb_label     = "edgeR",
    sc_logfc_cut = 0.5,
    pb_logfc_cut = 0.5,
    padj_cut     = 0.05,
    top_label_n  = 5,
    out_dir      = consistency_dir,
    prefix       = "CellType_Markers",
    show_plot    = SHOW_PLOTS
  )
  if (!is.null(cons_ct_edger)) {
    print(cons_ct_edger$stats[, .(cell_type, n_genes, pearson_r, spearman_r, n_both_up, n_both_down)])
  }
}

# 9.2 分组对比一致性（SC FindMarkers vs PB edgeR）
cons_contrast_edger <- list()
for (cname in intersect(names(contrast_res), names(pb_contrast_res))) {
  sc_c_dt <- if (is.list(contrast_res[[cname]]) && "all" %in% names(contrast_res[[cname]])) {
    contrast_res[[cname]]$all
  } else {
    contrast_res[[cname]]
  }
  pb_c_dt <- pb_contrast_res[[cname]]$edger
  
  if (!is.null(pb_c_dt) && nrow(pb_c_dt) > 0) {
    cons_contrast_edger[[cname]] <- plot_sc_vs_pb_consistency(
      sc_dt        = sc_c_dt,
      pb_dt        = pb_c_dt,
      pb_label     = "edgeR",
      sc_logfc_cut = 0.25,
      pb_logfc_cut = 0.5,
      padj_cut     = 0.05,
      top_label_n  = 6,
      out_dir      = consistency_dir,
      prefix       = paste0("Contrast_", cname),
      show_plot    = SHOW_PLOTS
    )
  }
}

# 【检查点 5】控制台查看分组对比的单细胞 vs edgeR 相关性与共有显著基因统计
if (!is.null(cons_contrast_edger[[first_contrast]])) {
  print(cons_contrast_edger[[first_contrast]]$stats[, .(cell_type, n_genes, pearson_r, spearman_r, n_both_up, n_both_down)])
  # View(cons_contrast_edger[[first_contrast]]$concordant)
}
# ==============================================================================
# 10. CNS 风格经典 GSEA Running Enrichment Score 曲线图（直接接末尾运行） ----
# ==============================================================================

# --- 10.0 参数设置 ---
GSEA_PADJ_CUT        <- 0.05   # 自动挑通路时的 padj 阈值
GSEA_TOP_UP          <- 3      # 每个细胞类型自动叠画 Top N 条显著上调通路 (NES > 0)
GSEA_TOP_DOWN        <- 3      # 每个细胞类型自动叠画 Top N 条显著下调通路 (NES < 0)
GSEA_SETS_TO_PLOT    <- NULL   # 指定要画的基因集名，如 c("Hallmark", "KEGG")；留 NULL 画全部已有基因集
CUSTOM_GSEA_PATHWAYS <- NULL   # 可选：手动指定想叠画的通路原名，如 c("HALLMARK_HYPOXIA", "HALLMARK_MYC_TARGETS_V1")
PLOT_SINGLE_PATHWAYS <- FALSE  # TRUE = 除了多通路叠画总图，还为每条显著通路单独导出单页图

gsea_curve_dir <- file.path(if (exists("OUT_DIR")) OUT_DIR else "./DEG_Interactive_Results", "09_GSEA_Curves")
dir.create(gsea_curve_dir, recursive = TRUE, showWarnings = FALSE)
show_gsea_plots <- if (exists("SHOW_PLOTS")) SHOW_PLOTS else TRUE

if (!exists("sanitize_filename")) {
  sanitize_filename <- function(x) gsub("[^A-Za-z0-9._-]", "_", as.character(x))
}

# --- 10.1 核心计算与 CNS 三联图绘制函数 ---

#' 精确计算单条通路的 GSEA Running Enrichment Score 曲线（矢量顶点优化版）
calc_gsea_res_curve <- function(ranks, pathway_genes, gsea_param = 1) {
  n_total <- length(ranks)
  hits    <- names(ranks) %in% pathway_genes
  hit_idx <- which(hits)
  n_hit   <- length(hit_idx)
  if (n_hit == 0 || n_hit >= n_total) return(NULL)
  
  w <- abs(ranks[hit_idx])^gsea_param
  if (sum(w) == 0) w <- rep(1, n_hit)
  p_hit  <- w / sum(w)
  p_miss <- 1 / (n_total - n_hit)
  
  step <- rep(-p_miss, n_total)
  step[hit_idx] <- p_hit
  es_full <- c(0, cumsum(step)) # 对应坐标 x = 0..n_total
  
  # 仅保留起止点与每个 hit 前后的转折点：几何上与全点曲线 100% 等价，大幅降低 PDF 锚点数
  keep_x  <- sort(unique(c(0L, hit_idx - 1L, hit_idx, n_total)))
  peak_i  <- which.max(abs(es_full))
  
  list(
    curve = data.table::data.table(x = keep_x, y = es_full[keep_x + 1L]),
    hits  = hit_idx,
    peak  = data.table::data.table(x = peak_i - 1L, y = es_full[peak_i])
  )
}

#' 绘制单细胞类型、多通路叠画的 CNS 风格 GSEA Running ES 三联图
plot_cns_gsea_overlay <- function(ranks, fg_sub, pathways_db,
                                  title_text = "",
                                  ident1 = "Group1", ident2 = "Group2",
                                  out_pdf = NULL, show_plot = TRUE) {
  if (nrow(fg_sub) == 0 || length(ranks) < 20) return(invisible(NULL))
  
  # 按 NES 从高到低排列：上方暖色为上调，下方冷色为下调
  fg_sub <- data.table::copy(fg_sub)[order(-NES)]
  
  # 分配 CNS 方向性配色（上调暖红橙，下调冷蓝青）
  n_up <- sum(fg_sub$NES >= 0)
  n_dn <- sum(fg_sub$NES < 0)
  warm_base <- c("#B2182B", "#E64B35", "#D95F02", "#E09F3E", "#8C2D04")
  cool_base <- c("#2166AC", "#00A087", "#3C5488", "#4DBBD5", "#6A4C93")
  
  up_cols <- if (n_up == 0) character(0) else if (n_up <= length(warm_base)) warm_base[seq_len(n_up)] else grDevices::colorRampPalette(warm_base)(n_up)
  dn_cols <- if (n_dn == 0) character(0) else if (n_dn <= length(cool_base)) cool_base[seq_len(n_dn)] else grDevices::colorRampPalette(cool_base)(n_dn)
  
  curve_list <- list(); hits_list <- list(); peak_list <- list()
  valid_labels <- character(0)
  pw_colors    <- character(0)
  u_idx <- 0L; d_idx <- 0L
  
  for (k in seq_len(nrow(fg_sub))) {
    pw_raw <- fg_sub$pathway[k]
    genes  <- pathways_db[[pw_raw]]
    if (is.null(genes)) next
    
    res_obj <- calc_gsea_res_curve(ranks, genes, gsea_param = 1)
    if (is.null(res_obj)) next
    
    pw_clean <- stringr::str_to_title(gsub("_", " ", gsub("^(HALLMARK_|KEGG_|REACTOME_)", "", pw_raw)))
    pw_clean <- stringr::str_trunc(pw_clean, width = 46)
    p_str    <- if (is.na(fg_sub$padj[k])) "NA" else if (fg_sub$padj[k] < 1e-3) sprintf("%.1e", fg_sub$padj[k]) else sprintf("%.3f", fg_sub$padj[k])
    lbl      <- sprintf("%s  (NES = %+.2f, padj = %s)", pw_clean, fg_sub$NES[k], p_str)
    
    if (fg_sub$NES[k] >= 0) {
      u_idx <- u_idx + 1L; col_k <- up_cols[u_idx]
    } else {
      d_idx <- d_idx + 1L; col_k <- dn_cols[d_idx]
    }
    
    valid_labels <- c(valid_labels, lbl)
    pw_colors    <- c(pw_colors, stats::setNames(col_k, lbl))
    
    res_obj$curve[, pw_label := lbl]
    res_obj$peak[,  pw_label := lbl]
    curve_list[[lbl]] <- res_obj$curve
    peak_list[[lbl]]  <- res_obj$peak
    hits_list[[lbl]]  <- data.table::data.table(x = res_obj$hits, pw_label = lbl)
  }
  
  n_pw <- length(valid_labels)
  if (n_pw == 0) return(invisible(NULL))
  
  curve_dt <- data.table::rbindlist(curve_list)
  hits_dt  <- data.table::rbindlist(hits_list)
  peak_dt  <- data.table::rbindlist(peak_list)
  
  curve_dt[, pw_label := factor(pw_label, levels = valid_labels)]
  hits_dt[,  pw_label := factor(pw_label, levels = valid_labels)]
  peak_dt[,  pw_label := factor(pw_label, levels = valid_labels)]
  
  # 为中层条形码分配轨道 Y 坐标（从上到下与图例顺序严格一致）
  hits_dt[, y_track := n_pw + 1L - as.integer(pw_label)]
  
  n_total <- length(ranks)
  zero_x  <- which.min(abs(ranks))
  
  # 1) 上层：Running Enrichment Score 曲线
  p_top <- ggplot2::ggplot(curve_dt, ggplot2::aes(x = x, y = y, color = pw_label)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "grey45", linewidth = 0.4) +
    ggplot2::geom_line(linewidth = 0.85, alpha = 0.95) +
    ggplot2::geom_point(data = peak_dt, ggplot2::aes(fill = pw_label),
                        shape = 21, color = "black", size = 1.9, stroke = 0.35, show.legend = FALSE) +
    ggplot2::scale_color_manual(values = pw_colors, name = NULL) +
    ggplot2::scale_fill_manual(values = pw_colors, guide = "none") +
    ggplot2::scale_x_continuous(limits = c(0, n_total), expand = c(0.01, 0.01)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.08, 0.08))) +
    ggplot2::labs(title = title_text, x = NULL, y = "Enrichment Score (ES)") +
    ggplot2::theme_classic(base_size = 9.5) +
    ggplot2::theme(
      plot.title       = ggplot2::element_text(face = "bold", size = 10.5, hjust = 0, color = "black"),
      axis.line.x      = ggplot2::element_blank(),
      axis.ticks.x     = ggplot2::element_blank(),
      axis.text.x      = ggplot2::element_blank(),
      axis.line.y      = ggplot2::element_line(color = "black", linewidth = 0.5),
      axis.ticks.y     = ggplot2::element_line(color = "black", linewidth = 0.45),
      axis.text.y      = ggplot2::element_text(color = "black", size = 8.5),
      axis.title.y     = ggplot2::element_text(face = "bold", size = 9.5, color = "black"),
      panel.border     = ggplot2::element_rect(color = "black", fill = NA, linewidth = 0.55),
      legend.position  = "top",
      legend.justification = "left",
      legend.text      = ggplot2::element_text(size = 8.0, color = "black"),
      legend.key.width = grid::unit(0.55, "cm"),
      legend.key.height = grid::unit(0.32, "cm"),
      legend.margin    = ggplot2::margin(0, 0, 2, 0),
      plot.margin      = ggplot2::margin(6, 8, 0, 8)
    ) +
    ggplot2::guides(color = ggplot2::guide_legend(ncol = 1, override.aes = list(linewidth = 1.3)))
  
  # 2) 中层：基因命中位置条形码 (Hits Barcode)
  p_mid <- ggplot2::ggplot(hits_dt, ggplot2::aes(x = x, xend = x, y = y_track - 0.44, yend = y_track + 0.44, color = pw_label)) +
    ggplot2::geom_segment(linewidth = 0.32, alpha = 0.85, show.legend = FALSE) +
    ggplot2::scale_color_manual(values = pw_colors) +
    ggplot2::scale_x_continuous(limits = c(0, n_total), expand = c(0.01, 0.01)) +
    ggplot2::scale_y_continuous(limits = c(0.45, n_pw + 0.55), expand = c(0, 0)) +
    ggplot2::labs(x = NULL, y = NULL) +
    ggplot2::theme_void() +
    ggplot2::theme(
      panel.border = ggplot2::element_rect(color = "black", fill = NA, linewidth = 0.55),
      plot.margin  = ggplot2::margin(0, 8, 0, 8)
    )
  
  # 3) 底层：全基因排序指标分布 (edgeR signed -log10 P) —— 等距抽稀加速矢量渲染
  grid_idx  <- sort(unique(c(1L, round(seq(1, n_total, length.out = min(700L, n_total))), zero_x, n_total)))
  stat_cap  <- max(4, stats::quantile(abs(ranks), 0.99, na.rm = TRUE))
  stat_vis  <- pmax(pmin(ranks[grid_idx], stat_cap), -stat_cap)
  metric_dt <- data.table::data.table(x = grid_idx, y = stat_vis)
  
  p_bot <- ggplot2::ggplot(metric_dt, ggplot2::aes(x = x, y = y)) +
    ggplot2::geom_area(fill = "#D9D9D9", color = "#525252", linewidth = 0.35) +
    ggplot2::geom_hline(yintercept = 0, color = "black", linewidth = 0.35) +
    ggplot2::geom_vline(xintercept = zero_x, linetype = "dashed", color = "grey35", linewidth = 0.4) +
    ggplot2::annotate("text", x = n_total * 0.02, y = stat_cap * 0.86,
                      label = paste0("Enriched in ", ident1),
                      hjust = 0, vjust = 1, size = 2.8, fontface = "bold", color = "#B2182B") +
    ggplot2::annotate("text", x = n_total * 0.98, y = -stat_cap * 0.86,
                      label = paste0("Enriched in ", ident2),
                      hjust = 1, vjust = 0, size = 2.8, fontface = "bold", color = "#2166AC") +
    ggplot2::annotate("text", x = zero_x, y = -stat_cap * 0.86,
                      label = paste0("Zero cross: ", zero_x),
                      hjust = if (zero_x > n_total * 0.75) 1.05 else -0.05,
                      vjust = 0, size = 2.4, color = "grey30") +
    ggplot2::scale_x_continuous(limits = c(0, n_total), expand = c(0.01, 0.01)) +
    ggplot2::scale_y_continuous(limits = c(-stat_cap * 1.05, stat_cap * 1.05),
                                breaks = scales::pretty_breaks(n = 3)) +
    ggplot2::labs(x = "Rank in Ordered Gene List", y = "Ranked Metric") +
    ggplot2::theme_classic(base_size = 9.5) +
    ggplot2::theme(
      panel.border = ggplot2::element_rect(color = "black", fill = NA, linewidth = 0.55),
      axis.line    = ggplot2::element_blank(),
      axis.ticks   = ggplot2::element_line(color = "black", linewidth = 0.45),
      axis.text    = ggplot2::element_text(color = "black", size = 8.0),
      axis.title   = ggplot2::element_text(face = "bold", size = 9.0, color = "black"),
      plot.margin  = ggplot2::margin(0, 8, 6, 8)
    )
  
  # 垂直拼接三联图
  mid_h   <- max(0.32, min(1.35, n_pw * 0.19))
  p_combo <- patchwork::wrap_plots(p_top, p_mid, p_bot, ncol = 1, heights = c(2.6, mid_h, 0.95))
  
  if (isTRUE(show_plot)) print(p_combo)
  
  if (!is.null(out_pdf)) {
    dir.create(dirname(out_pdf), recursive = TRUE, showWarnings = FALSE)
    pdf_h <- 4.5 + n_pw * 0.28
    ggplot2::ggsave(
      filename = out_pdf, plot = p_combo, device = "pdf",
      width = 6.6, height = pdf_h, useDingbats = FALSE
    )
  }
  invisible(p_combo)
}

# --- 10.2 批量读取环境中的 pb_contrast_res (edgeR) 与 fgsea_pb_res 绘图 ---
stopifnot(
  "未找到 pb_contrast_res，请先运行第 7.2 节" = exists("pb_contrast_res") && length(pb_contrast_res) > 0,
  "未找到 fgsea_pb_res，请先运行第 8.2 节"    = exists("fgsea_pb_res") && length(fgsea_pb_res) > 0,
  "未找到 fgsea_pathways，请先运行第 8 节"     = exists("fgsea_pathways") && length(fgsea_pathways) > 0
)

gsea_curve_plots <- list()

for (cname in intersect(names(pb_contrast_res), names(fgsea_pb_res))) {
  edger_dt <- pb_contrast_res[[cname]]$edger
  fg_sets  <- fgsea_pb_res[[cname]]
  if (is.null(edger_dt) || nrow(edger_dt) == 0 || length(fg_sets) == 0) next
  
  ident1 <- if ("ident.1" %in% names(edger_dt)) unique(edger_dt$ident.1)[1] else sub("_vs_.*", "", cname)
  ident2 <- if ("ident.2" %in% names(edger_dt)) unique(edger_dt$ident.2)[1] else sub(".*_vs_", "", cname)
  
  sets_run <- if (is.null(GSEA_SETS_TO_PLOT)) names(fg_sets) else intersect(GSEA_SETS_TO_PLOT, names(fg_sets))
  
  for (set_name in sets_run) {
    fg_dt       <- fg_sets[[set_name]]
    pathways_db <- fgsea_pathways[[set_name]]
    if (is.null(fg_dt) || nrow(fg_dt) == 0 || is.null(pathways_db)) next
    
    sub_out_dir <- file.path(gsea_curve_dir, paste0(sanitize_filename(cname), "_", sanitize_filename(set_name)))
    dir.create(sub_out_dir, recursive = TRUE, showWarnings = FALSE)
    
    for (ct in unique(fg_dt$cell_type)) {
      # 1) 按与第 8.2 节完全一致的规则重建该细胞类型的排序基因向量
      sub_deg <- edger_dt[cell_type == ct & !is.na(stat) & is.finite(stat)]
      if (nrow(sub_deg) < 20) next
      sub_deg <- sub_deg[, .(rank_val = stat[which.max(abs(stat))]), by = gene]
      ranks   <- sort(stats::setNames(sub_deg$rank_val, sub_deg$gene), decreasing = TRUE)
      
      # 2) 筛选待绘制的通路（自定义优先；否则自动选 Top 上调 + Top 下调显著通路）
      fg_ct <- fg_dt[cell_type == ct]
      if (!is.null(CUSTOM_GSEA_PATHWAYS)) {
        sel_fg <- fg_ct[pathway %in% CUSTOM_GSEA_PATHWAYS]
      } else {
        sig_ct <- fg_ct[!is.na(padj) & padj < GSEA_PADJ_CUT]
        if (nrow(sig_ct) == 0) {
          message("  [GSEA Curve] ", cname, " | ", set_name, " | ", ct, " 无 padj < ", GSEA_PADJ_CUT, " 的显著通路，跳过。")
          next
        }
        up_fg  <- utils::head(sig_ct[NES > 0][order(-NES, padj)], GSEA_TOP_UP)
        dn_fg  <- utils::head(sig_ct[NES < 0][order( NES, padj)], GSEA_TOP_DOWN)
        sel_fg <- data.table::rbindlist(list(up_fg, dn_fg))
      }
      if (nrow(sel_fg) == 0) next
      
      ct_safe <- sanitize_filename(ct)
      out_pdf <- file.path(sub_out_dir, paste0("GSEA_Overlay_", ct_safe, ".pdf"))
      ttl     <- sprintf("%s (%s vs %s) | %s - %s", ct, ident1, ident2, set_name, "PB edgeR")
      
      p_ov <- plot_cns_gsea_overlay(
        ranks       = ranks,
        fg_sub      = sel_fg,
        pathways_db = pathways_db,
        title_text  = ttl,
        ident1      = ident1,
        ident2      = ident2,
        out_pdf     = out_pdf,
        show_plot   = show_gsea_plots
      )
      gsea_curve_plots[[paste(cname, set_name, ct, sep = "__")]] <- p_ov
      
      # 3) 可选：为选中的每条通路单独绘制单通路细节图
      if (isTRUE(PLOT_SINGLE_PATHWAYS)) {
        single_dir <- file.path(sub_out_dir, paste0("Single_", ct_safe))
        for (i_pw in seq_len(nrow(sel_fg))) {
          pw_i <- sel_fg[i_pw]
          plot_cns_gsea_overlay(
            ranks       = ranks,
            fg_sub      = pw_i,
            pathways_db = pathways_db,
            title_text  = sprintf("%s | %s (%s vs %s)", ct, pw_i$pathway, ident1, ident2),
            ident1      = ident1,
            ident2      = ident2,
            out_pdf     = file.path(single_dir, paste0(sanitize_filename(pw_i$pathway), ".pdf")),
            show_plot   = FALSE
          )
        }
      }
    }
  }
}

message(">>> CNS 风格 GSEA 曲线图已全部导出至: ", normalizePath(gsea_curve_dir, mustWork = FALSE))

# ==============================================================================
# 11. 单细胞细胞类型标志性通路 GSEA 曲线图（复用 plot_cns_gsea_overlay） ----
# ==============================================================================
stopifnot(
  "未找到 plot_cns_gsea_overlay，请先运行第 10.1 节" = exists("plot_cns_gsea_overlay"),
  "未找到 degs_dt，请先运行第 3 节"                 = exists("degs_dt") && nrow(degs_dt) > 0,
  "未找到 fgsea_sc_res，请先运行第 8.1 节"          = exists("fgsea_sc_res") && length(fgsea_sc_res) > 0,
  "未找到 fgsea_pathways，请先运行第 8 节"          = exists("fgsea_pathways") && length(fgsea_pathways) > 0
)

# --- 参数设置 ---
SC_GSEA_PADJ_CUT   <- 0.05   # 显著性阈值
SC_GSEA_TOP_UP     <- 4      # 每个细胞类型自动叠画 Top N 条显著上调通路 (NES > 0)
SC_GSEA_TOP_DOWN   <- 0      # 仅展示该亚群正向上调特征设 0；想双向展示可改为 2 或 3
SC_GSEA_SETS       <- NULL   # 指定基因集，如 c("Hallmark", "KEGG")；留 NULL 画全部
SC_CUSTOM_PATHWAYS <- NULL   # 可选：指定叠画的通路原名，如 c("HALLMARK_HYPOXIA", "HALLMARK_EMT")

sc_curve_dir <- file.path(if (exists("OUT_DIR")) OUT_DIR else "./DEG_Interactive_Results",
                          "09_GSEA_Curves", "sc_celltype")
dir.create(sc_curve_dir, recursive = TRUE, showWarnings = FALSE)
show_sc_plots <- if (exists("SHOW_PLOTS")) SHOW_PLOTS else TRUE

sets_run <- if (is.null(SC_GSEA_SETS)) names(fgsea_sc_res) else intersect(SC_GSEA_SETS, names(fgsea_sc_res))
gsea_sc_curve_plots <- list()

for (set_name in sets_run) {
  fg_dt       <- fgsea_sc_res[[set_name]]
  pathways_db <- fgsea_pathways[[set_name]]
  if (is.null(fg_dt) || nrow(fg_dt) == 0 || is.null(pathways_db)) next
  
  set_out_dir <- file.path(sc_curve_dir, sanitize_filename(set_name))
  dir.create(set_out_dir, recursive = TRUE, showWarnings = FALSE)
  
  for (ct in unique(fg_dt$cell_type)) {
    # 与第 8.1 节完全一致的 avg_log2FC 排序与去重
    sub_deg <- degs_dt[cell_type == ct & !is.na(avg_log2FC) & is.finite(avg_log2FC)]
    if (nrow(sub_deg) < 20) next
    sub_deg <- sub_deg[, .(rank_val = avg_log2FC[which.max(abs(avg_log2FC))]), by = gene]
    ranks   <- sort(stats::setNames(sub_deg$rank_val, sub_deg$gene), decreasing = TRUE)
    
    # 挑选待叠画通路
    fg_ct <- fg_dt[cell_type == ct]
    if (!is.null(SC_CUSTOM_PATHWAYS)) {
      sel_fg <- fg_ct[pathway %in% SC_CUSTOM_PATHWAYS]
    } else {
      sig_ct <- fg_ct[!is.na(padj) & padj < SC_GSEA_PADJ_CUT]
      if (nrow(sig_ct) == 0) {
        message("  [sc-GSEA Curve] ", set_name, " | ", ct, " 无 padj < ", SC_GSEA_PADJ_CUT, " 显著通路，跳过。")
        next
      }
      up_fg  <- utils::head(sig_ct[NES > 0][order(-NES, padj)], SC_GSEA_TOP_UP)
      dn_fg  <- utils::head(sig_ct[NES < 0][order( NES, padj)], SC_GSEA_TOP_DOWN)
      sel_fg <- data.table::rbindlist(list(up_fg, dn_fg))
    }
    if (nrow(sel_fg) == 0) next
    
    out_pdf <- file.path(set_out_dir, paste0("GSEA_sc_", sanitize_filename(ct), ".pdf"))
    p_sc <- plot_cns_gsea_overlay(
      ranks       = ranks,
      fg_sub      = sel_fg,
      pathways_db = pathways_db,
      title_text  = sprintf("%s vs. Other Cells | %s", ct, set_name),
      ident1      = ct,
      ident2      = "Other cells",
      out_pdf     = out_pdf,
      show_plot   = show_sc_plots
    )
    gsea_sc_curve_plots[[paste(set_name, ct, sep = "__")]] <- p_sc
  }
}

message(">>> 单细胞亚群 GSEA 曲线图已导出至: ", normalizePath(sc_curve_dir, mustWork = FALSE))


# ==============================================================================
# 12. fgsea Leading-Edge 核心驱动基因提取 + CNS 级 DotPlot 与表达热图 ----
# ==============================================================================

# --- 12.0 参数配置 ---
LE_SETS_TO_PLOT     <- c("Hallmark")  # 要绘制的基因集名，如 c("Hallmark", "KEGG")；设 NULL 跑全部已有基因集
LE_PADJ_CUT         <- 0.05           # 显著通路 padj 阈值
LE_DIRECTION        <- "up"           # "up" = 仅取正向上调标志通路 (NES > 0)；"both" = 双向均取
LE_TOP_PATHWAYS     <- 2              # 每个细胞类型自动选取 Top N 条显著通路
LE_TOP_GENES_PER_PW <- 6              # 每条通路提取前 N 个最核心的 Leading-edge 基因
LE_CUSTOM_PATHWAYS  <- NULL           # 可选：手动指定想展示的通路原名，如 c("HALLMARK_HYPOXIA", "HALLMARK_MYC_TARGETS_V1")
LE_Z_LIMIT          <- 2.0            # Z-score 颜色截断上限 [-2, 2]

# --- 12.1 环境对象检查与轻量辅助函数 ---
stopifnot(
  "未找到 fgsea_sc_res，请先运行第 8.1 节" = exists("fgsea_sc_res") && length(fgsea_sc_res) > 0
)
obj_use <- if (exists("seurat_obj")) seurat_obj else if (exists("scdata", envir = .GlobalEnv)) get("scdata", envir = .GlobalEnv) else stop("未找到 seurat_obj 或 scdata。")
ct_col  <- if (exists("CELL_TYPE_COL")) CELL_TYPE_COL else stop("请先定义 CELL_TYPE_COL。")
assay_u <- if (exists("ASSAY_NAME")) ASSAY_NAME else DefaultAssay(obj_use)
out_dir_le <- file.path(if (exists("OUT_DIR")) OUT_DIR else "./DEG_Interactive_Results", "10_LeadingEdge_Expression")
dir.create(out_dir_le, recursive = TRUE, showWarnings = FALSE)
show_le_plots <- if (exists("SHOW_PLOTS")) SHOW_PLOTS else TRUE

if (!exists("sanitize_filename")) {
  sanitize_filename <- function(x) gsub("[^A-Za-z0-9._-]", "_", as.character(x))
}
if (!exists("get_color_palette")) {
  get_color_palette <- function(groups, custom_colors = NULL) {
    groups <- as.character(unique(groups))
    npg <- c("#3C5488", "#E64B35", "#00A087", "#4DBBD5", "#F39B7F",
             "#8491B4", "#91D1C2", "#B09C85", "#7E6148", "#6A4C93")
    cols <- if (length(groups) <= length(npg)) npg[seq_along(groups)] else grDevices::colorRampPalette(npg)(length(groups))
    stats::setNames(cols, groups)
  }
}

#' 兼容 Seurat v4/v5 的大样本极速表达均值与检出比例计算（稀疏矩阵乘法）
calc_group_expr_stats <- function(obj, features, group_by, assay = "RNA") {
  is_v5 <- utils::packageVersion("Seurat") >= "5.0.0"
  expr_mat <- if (is_v5) {
    if (length(SeuratObject::Layers(obj[[assay]], search = "data")) > 1) {
      obj[[assay]] <- SeuratObject::JoinLayers(obj[[assay]])
    }
    SeuratObject::LayerData(obj, assay = assay, layer = "data")
  } else {
    Seurat::GetAssayData(obj, assay = assay, slot = "data")
  }
  
  valid_genes <- intersect(unique(features), rownames(expr_mat))
  if (length(valid_genes) == 0) stop("提取的 Leading-edge 基因在表达矩阵中均不存在。")
  
  # 仅截取目标基因子矩阵（几十行 × 全细胞），极低内存占用
  sub_mat <- expr_mat[valid_genes, , drop = FALSE]
  if (!inherits(sub_mat, "CsparseMatrix")) sub_mat <- Matrix::Matrix(sub_mat, sparse = TRUE)
  
  grp_raw <- obj@meta.data[[group_by]]
  keep_c  <- !is.na(grp_raw)
  sub_mat <- sub_mat[, keep_c, drop = FALSE]
  grp_fac <- if (is.factor(grp_raw)) droplevels(grp_raw[keep_c]) else factor(as.character(grp_raw[keep_c]))
  
  mm <- Matrix::sparse.model.matrix(~ 0 + grp_fac)
  colnames(mm) <- levels(grp_fac)
  grp_n <- Matrix::colSums(mm)
  
  # 1) 各组平均 log 表达量
  mean_mat <- as.matrix((sub_mat %*% mm) %*% Matrix::Diagonal(x = 1 / grp_n))
  rownames(mean_mat) <- valid_genes
  colnames(mean_mat) <- levels(grp_fac)
  
  # 2) 各组表达检出百分比 (%)
  bin_mat <- Matrix::drop0(sub_mat)
  if (length(bin_mat@x) > 0) bin_mat@x <- rep(1, length(bin_mat@x))
  pct_mat <- as.matrix((bin_mat %*% mm) %*% Matrix::Diagonal(x = 100 / grp_n))
  rownames(pct_mat) <- valid_genes
  colnames(pct_mat) <- levels(grp_fac)
  
  # 3) 行方向 Z-score（剔除零方差基因）
  row_sds <- apply(mean_mat, 1, stats::sd, na.rm = TRUE)
  keep_g  <- !is.na(row_sds) & row_sds > 0
  mean_mat <- mean_mat[keep_g, , drop = FALSE]
  pct_mat  <- pct_mat[keep_g, , drop = FALSE]
  z_mat    <- t(scale(t(mean_mat), center = TRUE, scale = TRUE))
  
  list(mean = mean_mat, pct = pct_mat, z = z_mat)
}

#' 绘制单基因集的 Leading-edge CNS 级气泡图 + 表达热图
plot_leading_edge_dot_and_heatmap <- function(obj, fg_dt, set_name,
                                              cell_type_col, assay = "RNA",
                                              padj_cut = 0.05, direction = "up",
                                              top_pathways = 2, top_genes_per_pw = 6,
                                              custom_pathways = NULL,
                                              z_limit = 2.0,
                                              cell_colors = NULL,
                                              out_dir = "./LeadingEdge",
                                              show_plot = TRUE) {
  # 1) 筛选目标显著通路
  dt <- data.table::copy(fg_dt)[!is.na(padj)]
  if (!is.null(custom_pathways)) {
    dt <- dt[pathway %in% custom_pathways]
    if (direction == "up") dt <- dt[NES > 0]
    # 自定义通路按每个细胞类型保留全部或按 NES 排序
    sel_pw <- dt[order(cell_type, -abs(NES))]
  } else {
    dt <- dt[padj < padj_cut]
    if (direction == "up") dt <- dt[NES > 0]
    if (nrow(dt) == 0) {
      message("  [LeadingEdge] ", set_name, " 无满足条件的显著通路，跳过。")
      return(invisible(NULL))
    }
    sel_pw <- dt[order(cell_type, -abs(NES), padj),
                 utils::head(.SD, top_pathways), by = cell_type]
  }
  if (nrow(sel_pw) == 0) return(invisible(NULL))
  
  # 2) 展开 leadingEdge_str（fgsea 已按排序统计量从强到弱排列，前 N 个即为核心驱动基因）
  le_rows <- lapply(seq_len(nrow(sel_pw)), function(i) {
    g_vec <- trimws(unlist(strsplit(sel_pw$leadingEdge_str[i], ",", fixed = TRUE)))
    g_vec <- g_vec[nzchar(g_vec)]
    if (length(g_vec) == 0) return(NULL)
    g_top <- utils::head(g_vec, top_genes_per_pw)
    data.table::data.table(
      cell_type = as.character(sel_pw$cell_type[i]),
      pathway   = sel_pw$pathway[i],
      NES       = sel_pw$NES[i],
      padj      = sel_pw$padj[i],
      gene      = g_top,
      le_rank   = seq_along(g_top)
    )
  })
  le_dt <- data.table::rbindlist(le_rows)
  if (nrow(le_dt) == 0) return(invisible(NULL))
  
  # 若环境中存在 degs_dt，补充单细胞 avg_log2FC 方便核对
  if (exists("degs_dt") && nrow(degs_dt) > 0) {
    deg_map <- degs_dt[, .(cell_type = as.character(cell_type), gene, avg_log2FC, p_val_adj)]
    le_dt   <- merge(le_dt, deg_map, by = c("cell_type", "gene"), all.x = TRUE, sort = FALSE)
  }
  
  # 清洗通路短名，并去重基因（同一基因跨通路重复时，保留在 NES 绝对值最大通路中的归属）
  le_dt[, pw_short := stringr::str_to_title(gsub("_", " ", gsub("^(HALLMARK_|KEGG_|REACTOME_)", "", pathway)))]
  le_dt[, pw_short := stringr::str_trunc(pw_short, width = 34)]
  le_dt[, block_label := paste0(cell_type, " | ", pw_short)]
  
  le_unique <- le_dt[order(-abs(NES), le_rank)][!duplicated(gene)]
  
  # 按细胞类型顺序 + 通路 NES + 基因排名锁定展示顺序
  ct_levels <- if (is.factor(obj@meta.data[[cell_type_col]])) {
    levels(obj@meta.data[[cell_type_col]])
  } else {
    sort(unique(as.character(stats::na.omit(obj@meta.data[[cell_type_col]]))))
  }
  le_unique[, cell_type := factor(cell_type, levels = ct_levels)]
  data.table::setorder(le_unique, cell_type, -NES, le_rank)
  
  # 3) 极速计算表达矩阵
  stats_res <- calc_group_expr_stats(obj, features = le_unique$gene, group_by = cell_type_col, assay = assay)
  le_unique <- le_unique[gene %in% rownames(stats_res$z)]
  if (nrow(le_unique) == 0) return(invisible(NULL))
  
  gene_ord  <- le_unique$gene
  block_ord <- unique(le_unique$block_label)
  le_unique[, block_label := factor(block_label, levels = block_ord)]
  
  z_mat   <- stats_res$z[gene_ord, ct_levels, drop = FALSE]
  pct_mat <- stats_res$pct[gene_ord, ct_levels, drop = FALSE]
  z_cap   <- pmax(pmin(z_mat, z_limit), -z_limit)
  
  # 导出提取的 Leading-edge 核心基因表
  set_safe <- sanitize_filename(set_name)
  writexl::write_xlsx(
    list(
      LeadingEdge_Unique = as.data.frame(le_unique),
      LeadingEdge_All    = as.data.frame(le_dt),
      Mean_LogExpr       = cbind(Gene = rownames(stats_res$mean), as.data.frame(round(stats_res$mean[gene_ord, , drop = FALSE], 3))),
      Pct_Expressed      = cbind(Gene = rownames(pct_mat), as.data.frame(round(pct_mat, 2)))
    ),
    path = file.path(out_dir, paste0("LeadingEdge_Genes_", set_safe, ".xlsx"))
  )
  
  # ----------------------------------------------------------------------------
  # 图 1：CNS 风格分块基因表达气泡图（Y 轴 = 斜体基因按通路分块，X 轴 = 细胞类型）
  # ----------------------------------------------------------------------------
  long_z   <- data.table::melt(data.table::as.data.table(z_cap, keep.rownames = "gene"),
                               id.vars = "gene", variable.name = "eval_ct", value.name = "Z_score")
  long_pct <- data.table::melt(data.table::as.data.table(pct_mat, keep.rownames = "gene"),
                               id.vars = "gene", variable.name = "eval_ct", value.name = "Pct_Exp")
  dot_dt   <- merge(long_z, long_pct, by = c("gene", "eval_ct"))
  dot_dt   <- merge(dot_dt, le_unique[, .(gene, block_label, owner_ct = cell_type)], by = "gene")
  
  dot_dt[, gene    := factor(gene, levels = rev(gene_ord))]
  dot_dt[, eval_ct := factor(eval_ct, levels = ct_levels)]
  
  p_dot <- ggplot2::ggplot(dot_dt, ggplot2::aes(x = eval_ct, y = gene)) +
    ggplot2::geom_point(
      ggplot2::aes(fill = Z_score, size = Pct_Exp),
      shape = 21, color = "black", stroke = 0.4
    ) +
    ggplot2::scale_fill_gradientn(
      colors = c("#2166AC", "#67A9CF", "#F7F7F7", "#EF8A62", "#B2182B"),
      limits = c(-z_limit, z_limit),
      name   = "Scaled Exp\n(Z-score)",
      guide  = ggplot2::guide_colorbar(
        barwidth = grid::unit(0.35, "cm"), barheight = grid::unit(3.0, "cm"),
        frame.colour = "black", frame.linewidth = 0.4, ticks.colour = "black"
      )
    ) +
    ggplot2::scale_size_continuous(range = c(1.2, 5.8), limits = c(0, 100),
                                   breaks = c(10, 25, 50, 75, 100), name = "Pct. Expressed (%)") +
    ggplot2::facet_grid(block_label ~ ., scales = "free_y", space = "free_y") +
    ggplot2::labs(
      title = paste0("Leading-Edge Driver Genes | ", set_name),
      x     = NULL,
      y     = NULL
    ) +
    ggplot2::theme_classic(base_size = 9.5) +
    ggplot2::theme(
      plot.title        = ggplot2::element_text(face = "bold", size = 11, hjust = 0, color = "black"),
      panel.border      = ggplot2::element_rect(color = "black", fill = NA, linewidth = 0.55),
      panel.grid.major  = ggplot2::element_line(color = "grey93", linewidth = 0.3, linetype = "dashed"),
      axis.line         = ggplot2::element_blank(),
      axis.ticks        = ggplot2::element_line(color = "black", linewidth = 0.45),
      axis.text.x       = ggplot2::element_text(angle = 45, hjust = 1, face = "bold", color = "black", size = 9.5),
      axis.text.y       = ggplot2::element_text(face = "italic", color = "black", size = 8.5),
      strip.background  = ggplot2::element_rect(fill = "#F4F6F8", color = "black", linewidth = 0.45),
      strip.text.y      = ggplot2::element_text(angle = 0, hjust = 0, face = "bold", size = 8.2, color = "black"),
      panel.spacing.y   = grid::unit(0.16, "cm"),
      legend.title      = ggplot2::element_text(face = "bold", size = 8.5),
      legend.text       = ggplot2::element_text(size = 8)
    )
  
  if (isTRUE(show_plot)) print(p_dot)
  
  h_dot <- max(4.5, min(26, nrow(le_unique) * 0.22 + length(block_ord) * 0.25 + 1.8))
  w_dot <- max(6.2, length(ct_levels) * 0.55 + 5.2)
  ggplot2::ggsave(
    filename = file.path(out_dir, paste0("LeadingEdge_DotPlot_", set_safe, ".pdf")),
    plot = p_dot, device = "pdf", width = w_dot, height = h_dot, useDingbats = FALSE
  )
  
  # ----------------------------------------------------------------------------
  # 图 2：CNS 风格分块平均表达 Z-score 热图（左侧通路来源色条 + 顶部细胞类型色条）
  # ----------------------------------------------------------------------------
  ct_pal  <- get_color_palette(ct_levels, cell_colors)
  col_fun <- circlize::colorRamp2(
    seq(-z_limit, z_limit, length.out = 5),
    c("#2166AC", "#67A9CF", "#F7F7F7", "#EF8A62", "#B2182B")
  )
  
  col_ha <- ComplexHeatmap::HeatmapAnnotation(
    CellType = colnames(z_cap),
    col = list(CellType = ct_pal[colnames(z_cap)]),
    simple_anno_size = grid::unit(0.32, "cm"),
    border = TRUE, show_annotation_name = FALSE, show_legend = FALSE
  )
  
  row_ha <- ComplexHeatmap::rowAnnotation(
    EnrichedIn = as.character(le_unique$cell_type),
    col = list(EnrichedIn = ct_pal),
    simple_anno_size = grid::unit(0.28, "cm"),
    border = TRUE, show_annotation_name = FALSE,
    annotation_legend_param = list(
      title = "Pathway Owner", title_gp = grid::gpar(fontsize = 8.5, fontface = "bold"),
      labels_gp = grid::gpar(fontsize = 8)
    )
  )
  
  ht_le <- ComplexHeatmap::Heatmap(
    z_cap,
    name                 = "Z-score",
    col                  = col_fun,
    top_annotation       = col_ha,
    left_annotation      = row_ha,
    row_split            = le_unique$block_label,
    row_title_rot        = 0,
    row_title_gp         = grid::gpar(fontsize = 8.2, fontface = "bold", col = "black"),
    row_gap              = grid::unit(1.6, "mm"),
    cluster_rows         = FALSE,
    cluster_columns      = FALSE,
    row_names_side       = "right",
    row_names_gp         = grid::gpar(fontface = "italic", fontsize = 8.2, col = "black"),
    column_names_side    = "top",
    column_names_rot     = 45,
    column_names_gp      = grid::gpar(fontsize = 9.5, fontface = "bold", col = "black"),
    column_title         = paste0("Leading-Edge Expression Heatmap | ", set_name),
    column_title_gp      = grid::gpar(fontsize = 10.5, fontface = "bold"),
    border               = TRUE,
    border_gp            = grid::gpar(col = "black", lwd = 0.7),
    rect_gp              = grid::gpar(col = "white", lwd = 0.45),
    heatmap_legend_param = list(
      title = "Z-score", title_gp = grid::gpar(fontsize = 8.5, fontface = "bold"),
      labels_gp = grid::gpar(fontsize = 8), legend_height = grid::unit(3.0, "cm"),
      grid_width = grid::unit(0.35, "cm"), border = "black"
    )
  )
  
  if (isTRUE(show_plot)) {
    grid::grid.newpage()
    ComplexHeatmap::draw(ht_le, merge_legend = TRUE, padding = grid::unit(c(4, 4, 4, 4), "mm"))
  }
  
  w_hm <- max(6.5, length(ct_levels) * 0.52 + 5.6)
  h_hm <- max(4.5, min(26, nrow(z_cap) * 0.20 + length(block_ord) * 0.25 + 2.0))
  grDevices::pdf(file.path(out_dir, paste0("LeadingEdge_Heatmap_", set_safe, ".pdf")),
                 width = w_hm, height = h_hm, useDingbats = FALSE)
  tryCatch(
    ComplexHeatmap::draw(ht_le, merge_legend = TRUE, padding = grid::unit(c(4, 4, 4, 4), "mm")),
    finally = grDevices::dev.off()
  )
  
  invisible(list(genes = le_unique, dotplot = p_dot, heatmap = ht_le))
}

# --- 12.2 执行提取与绘图 ---
sets_le <- if (is.null(LE_SETS_TO_PLOT)) names(fgsea_sc_res) else intersect(LE_SETS_TO_PLOT, names(fgsea_sc_res))
ct_pal_use <- if (exists("cell_palette")) cell_palette else NULL
le_plot_results <- list()

for (sn in sets_le) {
  message(">>> [LeadingEdge] 正在处理基因集: ", sn)
  le_plot_results[[sn]] <- plot_leading_edge_dot_and_heatmap(
    obj              = obj_use,
    fg_dt            = fgsea_sc_res[[sn]],
    set_name         = sn,
    cell_type_col    = ct_col,
    assay            = assay_u,
    padj_cut         = LE_PADJ_CUT,
    direction        = LE_DIRECTION,
    top_pathways     = LE_TOP_PATHWAYS,
    top_genes_per_pw = LE_TOP_GENES_PER_PW,
    custom_pathways  = LE_CUSTOM_PATHWAYS,
    z_limit          = LE_Z_LIMIT,
    cell_colors      = ct_pal_use,
    out_dir          = out_dir_le,
    show_plot        = show_le_plots
  )
}

# 【检查点】在控制台预览提取出的核心驱动基因表
if (length(le_plot_results) > 0 && !is.null(le_plot_results[[1]])) {
  print(head(le_plot_results[[1]]$genes[, .(cell_type, pw_short, gene, NES, padj)], 20))
}




