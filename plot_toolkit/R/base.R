# %% 通用基础图形。先 source("plot_toolkit/R/project_style.R")，再 source 本文件。
# 仅接收已整理的数据表，列名用字符串。所有公开函数返回 ggplot，调用方可继续 + labs()。
# save_pub_fig(p, "figures/panel_A") 自动导出 PDF、PNG 和所用列的 CSV。
# 非绘图步骤（汇总、检验、校正、聚类、Z-score）均保留在分析层。

# %% 共享检查与点图层
.base_data <- function(data, cols, numeric_cols = NULL, allow_na = NULL) {
  cols <- unique(cols)
  if (!is.data.frame(data) || nrow(data) == 0L || anyDuplicated(names(data))) {
    stop("data 必须是非空且列名唯一的数据框")
  }
  if (!is.character(cols) || !all(cols %in% names(data))) {
    stop("未找到绘图列 ", paste(setdiff(cols, names(data)), collapse = ", "))
  }
  d <- as.data.frame(data)[cols]
  for (key in cols) {
    z <- d[[key]]
    if (key %in% numeric_cols && !is.numeric(z)) stop(key, " 需要数值列")
    if (is.numeric(z) && any(is.infinite(z))) stop(key, " 含无穷值")
    if (all(is.na(z)) || (!key %in% allow_na && anyNA(z))) stop(key, " 含缺失值，请在上游显式处理")
    if (!is.numeric(z) && any(!nzchar(trimws(as.character(z))))) stop(key, " 含空标签")
  }
  attr(d, "plot_toolkit_source") <- TRUE
  d
}

.base_factor <- function(z, order = NULL) {
  seen <- unique(as.character(z))
  if (is.null(order)) {
    order <- if (is.factor(z)) levels(droplevels(z)) else seen
  }
  order <- as.character(order)
  if (anyDuplicated(order) || !setequal(order, seen)) stop("order 必须恰好列出所有已观察到的类别")
  factor(z, levels = order)
}

.base_points <- function(n, ..., stroke = 0) {
  layer <- ggplot2::geom_point(..., stroke = stroke)
  if (n <= RASTER_THRESHOLD) return(layer)
  if (!requireNamespace("ggrastr", quietly = TRUE)) stop("超过 5000 个点，需安装 ggrastr 用于局部栅格化")
  ggrastr::rasterise(layer, dpi = EXPORT_DPI)
}

# 显示截断只改变颜色，保留 CSV 中的原始数值。
.base_gradient <- function(aes, diverging, limit, limits = NULL) {
  # 避免 PDF 中的连续图例默认变成位图。
  guide <- if ("display" %in% names(formals(ggplot2::guide_colourbar))) {
    ggplot2::guide_colourbar(display = "rectangles")
  } else ggplot2::guide_colourbar(raster = FALSE)
  if (diverging) {
    if (length(limit) != 1L || !is.finite(limit) || limit <= 0) stop("limit 必须为正数")
    ggplot2::scale_colour_gradient2(aesthetics = aes, limits = c(-limit, limit),
      low = "#2166AC", mid = "#FFFFFF", high = "#B2182B", midpoint = 0,
      oob = scales::squish, guide = guide, na.value = "#D9D9D9")
  } else {
    ggplot2::scale_colour_gradientn(aesthetics = aes, limits = limits,
      colours = c("#F5F5F5", "#FCAE91", "#A50F15"), oob = scales::squish, guide = guide, na.value = "#D9D9D9")
  }
}

# %% 分布图。每行应为一个观测值，sample_key 用于检查同一面板内重复样本。
.base_distribution <- function(data, x, y, order, sample_key, show_points, seed, show_n, violin) {
  d <- .base_data(data, c(x, y, sample_key), y)
  if (!is.null(sample_key) && anyDuplicated(d[[sample_key]])) {
    stop("每个独立样本仅允许一行，请在分析层先汇总或明确配对设计")
  }
  d[[x]] <- .base_factor(d[[x]], order)
  pal <- resolve_palette(levels(d[[x]]))
  ticks <- names(pal)
  if (show_n) ticks <- paste0(ticks, "\nn = ", as.integer(table(d[[x]])))
  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data[[x]], y = .data[[y]], fill = .data[[x]])) +
    ggplot2::scale_fill_manual(values = pal, guide = "none") +
    ggplot2::scale_x_discrete(breaks = names(pal), labels = ticks) + theme_pub() +
    ggplot2::labs(x = NULL, y = y)
  if (violin) {
    # 常量或单样本组不画核密度，仍展示该组的箱线与原始点。
    variable <- vapply(split(d[[y]], d[[x]]), function(z) length(unique(z)) > 1L, logical(1))
    if (any(!variable)) warning("以下组不足两个不同值，省略其密度轮廓 ", paste(names(variable)[!variable], collapse = ", "))
    if (any(variable)) {
      p <- p + ggplot2::geom_violin(data = d[d[[x]] %in% names(variable)[variable], , drop = FALSE],
        scale = "width", trim = TRUE, width = 0.78, alpha = 0.22, linewidth = .pub_lw(AXIS_LW))
    }
  }
  p <- p + ggplot2::geom_boxplot(width = if (violin) 0.17 else 0.54,
    linewidth = .pub_lw(AXIS_LW), alpha = 0.22, colour = "#151515",
    outlier.shape = if (show_points) NA_integer_ else 16L, outlier.size = 0.8)
  if (show_points) {
    p <- p + .base_points(nrow(d), shape = 21, colour = "white", size = 1.35, stroke = 0.12,
      position = ggplot2::position_jitter(width = 0.12, height = 0, seed = seed))
  }
  p
}

plot_boxplot <- function(data, x, y, order = NULL, sample_key = NULL, show_points = TRUE, seed = 0L, show_n = TRUE) {
  .base_distribution(data, x, y, order, sample_key, show_points, seed, show_n, violin = FALSE)
}

plot_violin <- function(data, x, y, order = NULL, sample_key = NULL, show_points = TRUE, seed = 0L, show_n = TRUE) {
  .base_distribution(data, x, y, order, sample_key, show_points, seed, show_n, violin = TRUE)
}

# %% 散点图、折线图、柱状图。折线、柱状图只接收每组每个 x 一个值的汇总表。
plot_scatter <- function(data, x, y, group = NULL, size = 1.1, alpha = 1, id_col = NULL) {
  d <- .base_data(data, c(x, y, group, id_col), c(x, y))
  if (!is.null(group)) d[[group]] <- .base_factor(d[[group]])
  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data[[x]], y = .data[[y]])) + theme_pub()
  if (!is.null(group)) {
    p <- p + ggplot2::aes(colour = .data[[group]]) +
      ggplot2::scale_colour_manual(values = resolve_palette(levels(d[[group]])))
  }
  p + .base_points(nrow(d), size = size, alpha = alpha)
}

plot_line <- function(data, x, y, group = NULL, show_points = TRUE, lower = NULL, upper = NULL) {
  if (is.null(lower) != is.null(upper)) stop("请同时指定区间上下界列 lower、upper")
  d <- .base_data(data, c(x, y, group, lower, upper), c(x, y, lower, upper), allow_na = y)
  if (anyDuplicated(d[c(x, group)])) stop("每组每个 x 只能有一个 y，请先汇总或指定 group")
  if (!is.null(group)) d[[group]] <- .base_factor(d[[group]])
  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data[[x]], y = .data[[y]])) + theme_pub()
  if (!is.null(group)) {
    p <- p + ggplot2::aes(colour = .data[[group]], group = .data[[group]]) +
      ggplot2::scale_colour_manual(values = resolve_palette(levels(d[[group]])))
  }
  if (!is.null(lower)) {
    if (any(d[[lower]] > d[[upper]])) stop("区间下界不能大于上界")
    bounds <- ggplot2::aes(ymin = .data[[lower]], ymax = .data[[upper]])
    if (!is.null(group)) {
      bounds$fill <- ggplot2::aes(fill = .data[[group]])$fill
      p <- p + ggplot2::scale_fill_manual(values = resolve_palette(levels(d[[group]])), guide = "none")
    }
    p <- p + ggplot2::geom_ribbon(bounds, colour = NA, alpha = 0.15)
  }
  # y = NA 对应无可用分母等情况，保留折线内部断点。
  p <- p + ggplot2::geom_line(linewidth = .pub_lw(0.85), na.rm = TRUE)
  if (show_points) p <- p + .base_points(nrow(d), size = 1, na.rm = TRUE)
  p
}

plot_bar <- function(data, x, y, group = NULL, stack = FALSE, order = NULL, group_order = NULL) {
  d <- .base_data(data, c(x, y, group), y)
  if (anyDuplicated(d[unique(c(x, group))])) stop("每组每个 x 只能有一个 y，请先汇总")
  if (stack && is.null(group)) stop("堆叠柱图需要指定 group")
  if (!is.null(group) && nrow(d) != length(unique(d[[x]])) * length(unique(d[[group]]))) {
    stop("x 与 group 的组合不完整，请明确区分缺失值与真实零值")
  }
  d[[x]] <- .base_factor(d[[x]], order)
  fill <- if (is.null(group)) x else group
  d[[fill]] <- .base_factor(d[[fill]], group_order)
  ggplot2::ggplot(d, ggplot2::aes(x = .data[[x]], y = .data[[y]], fill = .data[[fill]])) +
    ggplot2::geom_col(width = 0.665, position = if (stack) ggplot2::position_stack(reverse = TRUE) else "dodge") +
    ggplot2::scale_fill_manual(values = resolve_palette(levels(d[[fill]])),
      guide = if (fill == x) "none" else "legend") + theme_pub()
}

# %% 常规火山图。p 传入预先计算的 P 值或校正值，阈值由分析层指定。
# 旧 functions/R_functions.R 的 VolcanoPlot 展示 diff_pct 与 avg_log2FC，保留旧语义。
plot_volcano <- function(data, fc, p, fc_cutoff, p_cutoff, gene = NULL, labels = NULL, p_floor = NULL) {
  if (anyDuplicated(c(gene, fc, p))) stop("gene、fc 和 p 应使用不同的列")
  d <- .base_data(data, c(fc, p, gene), c(fc, p))
  if (length(fc_cutoff) != 1L || !is.finite(fc_cutoff) || fc_cutoff < 0 ||
      length(p_cutoff) != 1L || !is.finite(p_cutoff) || p_cutoff <= 0 || p_cutoff >= 1) {
    stop("fc_cutoff 必须为非负数，p_cutoff 必须在 (0, 1) 内")
  }
  if (any(d[[p]] < 0 | d[[p]] > 1)) stop("概率列必须处于 [0, 1]")
  if (is.null(p_floor) && any(d[[p]] == 0)) stop("存在 p = 0，请显式指定仅用于显示的 p_floor")
  if (!is.null(p_floor) && (length(p_floor) != 1L || !is.finite(p_floor) || p_floor <= 0 ||
                            p_floor >= p_cutoff)) stop("p_floor 必须处于 (0, p_cutoff)")
  if (any(c("neg_log10_p", "significance", "labelled") %in% names(d))) stop("请避开火山图保留列名")
  if (length(labels) && (is.null(gene) || !all(labels %in% d[[gene]]))) {
    stop("请指定 gene 列并确保所有待标注基因均在该列中")
  }
  prob <- d[[p]]
  if (!is.null(p_floor)) prob <- pmax(prob, p_floor)
  d$neg_log10_p <- -log10(prob)
  d$significance <- factor(ifelse(d[[p]] < p_cutoff & d[[fc]] > fc_cutoff, "Up",
                      ifelse(d[[p]] < p_cutoff & d[[fc]] < -fc_cutoff, "Down", "NS")),
                      levels = c("NS", "Down", "Up"))
  d$labelled <- if (length(labels)) d[[gene]] %in% labels else FALSE
  counts <- table(d$significance)
  d <- d[order(d$significance != "NS"), , drop = FALSE]
  fig <- ggplot2::ggplot(d, ggplot2::aes(x = .data[[fc]], y = .data[["neg_log10_p"]])) +
    ggplot2::geom_hline(yintercept = -log10(p_cutoff), colour = "#606060", linetype = 2,
                        linewidth = .pub_lw(GUIDE_LW)) +
    ggplot2::geom_vline(xintercept = unique(c(-fc_cutoff, fc_cutoff)), colour = "#606060",
                        linetype = 2, linewidth = .pub_lw(GUIDE_LW)) +
    .base_points(nrow(d), ggplot2::aes(colour = .data[["significance"]]), size = 1.1) +
    ggplot2::scale_colour_manual(values = resolve_palette(levels(d$significance), strict = TRUE),
      labels = paste0(names(counts), " (", counts, ")"), drop = FALSE) +
    ggplot2::expand_limits(y = 0) +
    ggplot2::labs(x = fc, y = paste0("−log10(", p, ")"), colour = NULL) + theme_pub()
  if (length(labels)) {
    if (!requireNamespace("ggrepel", quietly = TRUE)) stop("基因标注需安装 ggrepel")
    fig <- fig + ggrepel::geom_text_repel(data = d[d$labelled, , drop = FALSE],
      ggplot2::aes(label = .data[[gene]]), seed = 0L, size = NOTE_PT / ggplot2::.pt,
      family = PUB_FONT, fontface = "italic", segment.size = .pub_lw(GUIDE_LW), min.segment.length = 0)
  }
  fig
}

# %% 长表矩阵。按已有行列顺序展示，第一行位于顶部，未计算的热图格为灰色。
plot_heatmap <- function(data, x, y, value, diverging = FALSE, limit = Z_LIMIT) {
  d <- .base_data(data, c(x, y, value), value, allow_na = value)
  if (length(unique(c(x, y, value))) != 3L || anyDuplicated(d[c(x, y)])) {
    stop("x、y、value 三列须各自独立，每个 x-y 组合只允许一个格子")
  }
  d[[x]] <- .base_factor(d[[x]])
  d[[y]] <- .base_factor(d[[y]])
  ggplot2::ggplot(d, ggplot2::aes(x = .data[[x]], y = .data[[y]], fill = .data[[value]])) +
    ggplot2::geom_tile() + .base_gradient("fill", diverging, limit) +
    ggplot2::scale_x_discrete(expand = c(0, 0)) +
    ggplot2::scale_y_discrete(limits = rev(levels(d[[y]])), expand = c(0, 0)) +
    ggplot2::labs(x = NULL, y = NULL) + theme_pub(matrix = TRUE) +
    ggplot2::theme(panel.background = ggplot2::element_rect(fill = "#D9D9D9", colour = NA))
}

# 与旧 Seurat 包装函数同名。并行使用时将本文件与 project_style.R source 到独立环境。
plot_dotplot <- function(data, x, y, value, size, diverging = FALSE, limit = Z_LIMIT) {
  d <- .base_data(data, c(x, y, value, size), c(value, size))
  if (anyDuplicated(d[c(x, y)])) stop("每个 x-y 组合只允许一个点")
  if (any(d[[size]] < 0) || max(d[[size]]) == 0) stop("气泡大小不能为负数，且至少有一个正值")
  d[[x]] <- .base_factor(d[[x]])
  d[[y]] <- .base_factor(d[[y]])
  ggplot2::ggplot(d, ggplot2::aes(x = .data[[x]], y = .data[[y]],
                                   colour = .data[[value]], size = .data[[size]])) +
    .base_points(nrow(d)) + .base_gradient("colour", diverging, limit) +
    ggplot2::scale_size_area(max_size = 3.2, limits = c(0, max(d[[size]]))) +
    ggplot2::scale_y_discrete(limits = rev(levels(d[[y]]))) +
    ggplot2::labs(x = NULL, y = NULL) + theme_pub(matrix = TRUE)
}

# %% 降维图。保持横纵比，连续值按升序叠放并仅在色标上做分位数截断。
plot_embedding <- function(data, x, y, group = NULL, value = NULL, quantiles = FEATURE_Q, size = 0.5, id_col = NULL) {
  if (is.null(group) == is.null(value)) stop("必须且只能指定 group 或 value 之一")
  if (is.null(value)) {
    p <- plot_scatter(data, x, y, group, size = size, id_col = id_col)
  } else {
    d <- .base_data(data, c(x, y, value, id_col), c(x, y, value))
    if (length(quantiles) != 2L || !all(is.finite(quantiles)) ||
        quantiles[1] < 0 || quantiles[2] > 1 || diff(quantiles) <= 0) stop("请指定递增的两个分位点")
    d <- d[order(d[[value]]), , drop = FALSE]
    limits <- stats::quantile(d[[value]], quantiles, names = FALSE)
    if (diff(limits) == 0) limits <- range(d[[value]])
    if (diff(limits) == 0) limits <- if (limits[1] >= 0) c(0, max(1, limits[1])) else c(limits[1], 0)
    p <- ggplot2::ggplot(d, ggplot2::aes(x = .data[[x]], y = .data[[y]], colour = .data[[value]])) +
      .base_points(nrow(d), size = size) + .base_gradient("colour", FALSE, NULL, limits) + theme_pub()
  }
  # 轴箭头长度与画布比例可在这里调节。
  axis_mark <- grid::grobTree(
    grid::segmentsGrob(x0 = 0, y0 = 0, x1 = c(0.14, 0), y1 = c(0, 0.14),
      arrow = grid::arrow(length = grid::unit(2.5, "pt"), type = "closed"),
      gp = grid::gpar(lwd = AXIS_LW * 96 / 72, fill = "#151515")),
    grid::textGrob(x, x = 0, y = grid::unit(-2, "pt"), hjust = 0, vjust = 1),
    grid::textGrob(y, x = grid::unit(-2, "pt"), y = 0, rot = 90, hjust = 0, vjust = 0),
    gp = grid::gpar(fontfamily = PUB_FONT, fontsize = NOTE_PT))
  p + ggplot2::coord_fixed(clip = "off") + ggplot2::annotation_custom(axis_mark) +
    ggplot2::theme(axis.line = ggplot2::element_blank(), axis.text = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(), axis.title = ggplot2::element_blank(),
      plot.margin = ggplot2::margin(4, 4, 14, 14, "pt"))
}
