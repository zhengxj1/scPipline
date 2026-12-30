
library(ComplexHeatmap)
library(circlize)
library(RColorBrewer)
library(grid)

#' 计算并绘制单细胞 Ro/e 热图（支持数值与多档符号标记）
#'
#' @param meta 数据框，通常为 seurat_obj@meta.data
#' @param row_var 字符串，行变量名（如 "tissue", "group"）
#' @param col_var 字符串，列变量名（如 "celltype", "subCluster"）
#' @param row_anno_var 字符串（可选），行分组注释列名（如 "system"）
#' @param row_anno_colors 命名向量（可选），行注释颜色
#' @param color_mapping colorRamp2 对象，自定义热图颜色映射
#' @param cell_label 字符串，单元格文字模式：
#'                   "symbol4" (四档 ±/+/++/+++), "symbol3" (原论文 +/++/+++),
#'                   "value" (具体数值), "both" (符号+数值), "none" (无)
#' @param digits 整数，显示数值时保留的小数位数，默认 2
#' @param cell_fontsize 数值，单元格内文字字号，默认 7
#' @param title 字符串，热图标题
#' @param cluster_rows,cluster_cols 逻辑值，是否对行/列聚类
#' @param output_pdf 字符串（可选），PDF 保存路径
#' @param pdf_width,pdf_height 数值，PDF 宽高（英寸）

plot_sc_roe <- function(meta,
                        row_var,
                        col_var,
                        row_anno_var = NULL,
                        row_anno_colors = NULL,
                        color_mapping = NULL,
                        cell_label = c("symbol4", "symbol3", "value", "both", "none"),
                        digits = 2,
                        cell_fontsize = 7,
                        title = "Tissue prevalence (Ro/e)",
                        cluster_rows = FALSE,
                        cluster_cols = FALSE,
                        output_pdf = NULL,
                        pdf_width = 6,
                        pdf_height = 6) {
  
  cell_label <- match.arg(cell_label)
  
  # 1. 构建列联表并计算 Ro/e 矩阵
  count_mat <- table(meta[[row_var]], meta[[col_var]])
  chisq_res <- chisq.test(count_mat)
  roe_mat <- as.matrix(chisq_res$observed / chisq_res$expected)
  
  # 2. 定义默认 color_mapping
  if (is.null(color_mapping)) {
    color_mapping <- colorRamp2(
      breaks = seq(0, 3, length.out = 4),
      colors = brewer.pal(n = 7, name = "RdBu")[4:1]
    )
  }
  
  # 3. 处理可选的行注释
  right_ha <- NULL
  if (!is.null(row_anno_var)) {
    ann_df <- unique(meta[, c(row_var, row_anno_var), drop = FALSE])
    rownames(ann_df) <- ann_df[[row_var]]
    ann_df <- ann_df[rownames(roe_mat), , drop = FALSE]
    ann_df <- ann_df[order(ann_df[[row_anno_var]]), , drop = FALSE]
    roe_mat <- roe_mat[rownames(ann_df), , drop = FALSE]
    
    if (is.null(row_anno_colors)) {
      groups <- unique(ann_df[[row_anno_var]])
      pal <- colorRampPalette(brewer.pal(8, "Set2"))(length(groups))
      row_anno_colors <- setNames(pal, groups)
    }
    
    right_ha <- rowAnnotation(
      Group = ann_df[[row_anno_var]],
      col = list(Group = row_anno_colors),
      annotation_label = row_anno_var,
      border = FALSE,
      annotation_name_gp = gpar(fontsize = 8),
      simple_anno_size = unit(3, "mm"),
      annotation_legend_param = list(
        title = row_anno_var,
        labels_gp = gpar(fontsize = 7),
        title_gp = gpar(fontsize = 8),
        grid_width = unit(3, "mm"),
        grid_height = unit(3, "mm")
      )
    )
  }
  
  # 4. 辅助函数：将数值转换为四档或三档符号
  get_symbol <- function(val, mode) {
    if (mode == "symbol3") {
      if (val > 3) return("+++")
      if (val > 2) return("++")
      if (val > 1) return("+")
      return("")
    } else {
      # 四档标记（若需改用张泽民团队 0.8 / 1 / 1.5 阈值，直接修改此处数字即可）
      if (val > 3) return("+++")
      if (val > 2) return("++")
      if (val > 1) return("+")
      if (val > 0) return("±")
      return("-")
    }
  }
  
  # 5. 根据 cell_label 决定图例标签
  legend_param <- if (cell_label %in% c("symbol4", "both")) {
    list(
      at = c(0, 0.5, 1, 1.5, 2, 2.5, 3, 3.5),
      labels = c("0 (-)", "(±)", "1", "(+)", "2", "(++)", "3", "(+++)"),
      title = "Ro/e",
      grid_width = unit(3.5, "mm"),
      labels_gp = gpar(fontsize = 7),
      title_gp = gpar(fontsize = 8)
    )
  } else {
    list(
      at = c(0, 1, 2, 3),
      labels = c("0", "1", "2", "3"),
      title = "Ro/e",
      grid_width = unit(3.5, "mm"),
      labels_gp = gpar(fontsize = 7),
      title_gp = gpar(fontsize = 8)
    )
  }
  
  # 6. 绘制 ComplexHeatmap
  ht <- Heatmap(
    matrix = roe_mat,
    col = color_mapping,
    name = "Ro/e",
    border = TRUE,
    right_annotation = right_ha,
    cluster_rows = cluster_rows,
    cluster_columns = cluster_cols,
    row_names_gp = gpar(fontsize = 8),
    column_names_gp = gpar(fontsize = 8),
    column_title = title,
    column_title_gp = gpar(fontsize = 10, fontface = "bold"),
    cell_fun = function(j, i, x, y, width, height, fill) {
      val <- roe_mat[i, j]
      if (is.na(val) || cell_label == "none") return()
      
      txt <- switch(
        cell_label,
        "value"   = formatC(val, format = "f", digits = digits),
        "symbol3" = get_symbol(val, "symbol3"),
        "symbol4" = get_symbol(val, "symbol4"),
        "both"    = paste0(get_symbol(val, "symbol4"), "\n", formatC(val, format = "f", digits = digits))
      )
      
      if (nzchar(txt)) {
        grid.text(txt, x, y, gp = gpar(fontsize = cell_fontsize))
      }
    },
    heatmap_legend_param = legend_param
  )
  
  # 7. 输出或保存 PDF
  if (!is.null(output_pdf)) {
    pdf(output_pdf, width = pdf_width, height = pdf_height)
    draw(ht)
    dev.off()
    message("热图已保存至: ", output_pdf)
  } else {
    draw(ht)
  }
  
  invisible(roe_mat)
}
