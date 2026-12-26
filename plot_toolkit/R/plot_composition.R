# %% 已有样本组成表时直接复用。依次加载 project_style.R、base.R、本文件。
# 输入与 Python compare_composition() 的 tables/values.csv 一致（0–100 百分比）。
# 只在此层计算堆叠柱的样本等权均值，不重新做检验。按 feature 选取单图时保留零值。
plot_composition <- function(values, feature = NULL, kind = c("boxplot", "violin"), order = NULL) {
  kind <- match.arg(kind)
  d <- .base_data(values, c("sample", "group", "feature", "abundance_pct"), "abundance_pct")
  if (anyDuplicated(d[c("sample", "feature")]) ||
      anyDuplicated(unique(d[c("sample", "group")])$sample)) {
    stop("样本必须只属于一组，每个 sample × feature 只能有一行")
  }
  if (any(d$abundance_pct < 0 | d$abundance_pct > 100)) stop("abundance_pct 应为 0–100")
  if (nrow(d) != length(unique(d$sample)) * length(unique(d$feature))) {
    stop("样本 × 特征表不完整。请上游区分真实零和缺测")
  }
  d$group <- .base_factor(d$group, order)
  if (is.null(feature)) {
    totals <- tapply(d$abundance_pct, as.character(d$sample), sum)
    if (any(abs(totals - 100) > 1e-6)) stop("堆叠图要求每个样本的组成和为 100，请传入完整百分比表")
    d$feature <- .base_factor(d$feature)
    means <- stats::aggregate(d["abundance_pct"], d[c("group", "feature")], mean)
    return(plot_bar(means, "group", "abundance_pct", group = "feature", stack = TRUE,
                    order = levels(d$group)) +
           ggplot2::labs(x = NULL, y = "Mean abundance (%)", fill = NULL))
  }
  if (length(feature) != 1L || !feature %in% d$feature) stop("请选择一个存在的 feature")
  one <- d[d$feature == feature, , drop = FALSE]
  draw <- if (kind == "boxplot") plot_boxplot else plot_violin
  p <- draw(one, "group", "abundance_pct", order = levels(d$group), sample_key = "sample") +
    ggplot2::labs(x = NULL, y = "Abundance (%)")
  p$data$feature <- feature
  p
}
