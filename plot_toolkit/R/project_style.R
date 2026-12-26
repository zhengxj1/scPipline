# ================================================================
# R 出版级通用配色、ggplot2 主题与矢量导出底座
# 与 Python 版 py/project_style.py 共用同一份 config/color_maping.json
# 依赖包：jsonlite, ggplot2（建议同时安装 svglite / ragg）
# ================================================================

# 物理印刷常量（与 Python 版完全一致）
SINGLE_MM <- 89.0
DOUBLE_MM <- 180.0
PANEL_PT  <- 8.5
LABEL_PT  <- 7.5
TICK_PT   <- 6.5
LEGEND_PT <- 6.5
NOTE_PT   <- 6.0
AXIS_LW   <- 0.5
EXPORT_DPI <- 600
STRICT_COLORS <- FALSE

color_maping <- character(0)
.auto_color_labels <- character(0)

.label_key <- function(label, case_insensitive = TRUE) {
  txt <- trimws(as.character(label))
  is_cn <- grepl("^CN_?[0-9]+$", txt, ignore.case = case_insensitive)
  if (any(is_cn)) {
    nums <- as.integer(sub("^CN_?", "", txt[is_cn], ignore.case = TRUE))
    txt[is_cn] <- sprintf("CN_%02d", nums)
  }
  if (case_insensitive) tolower(txt) else txt
}

.suggest_color_r <- function(label) {
  # 纯 Base R 确定性补色，避免额外依赖
  bytes <- as.integer(charToRaw(tolower(trimws(as.character(label)))))
  code <- sum(bytes * seq_along(bytes) * 131L) %% 360000L
  hue <- (code %% 3600L) / 3600
  sat <- 0.45 + ((code %/% 3600L) %% 20L) / 100
  val <- 0.68 + ((code %/% 72000L) %% 15L) / 100
  grDevices::hsv(h = hue, s = sat, v = val)
}

#' 从本地 JSON 路径或 GitHub Raw URL 加载统一配色表
#' @param source 本地路径（如 "~/jing-bio-toolkit/config/color_maping.json"）或 https://raw.githubusercontent.com/...
#' @param replace TRUE 替换全部；FALSE 叠加覆写（适合课题专属配色）
load_palette <- function(source, replace = FALSE) {
  if (!requireNamespace("jsonlite", quietly = TRUE)) {
    stop("请先安装 jsonlite: install.packages('jsonlite')")
  }
  raw_list <- jsonlite::fromJSON(source, simplifyVector = TRUE)
  vec <- unlist(raw_list, use.names = TRUE)
  if (replace) {
    color_maping <<- character(0)
    .auto_color_labels <<- character(0)
  }
  existing_keys <- setNames(names(color_maping), .label_key(names(color_maping)))
  for (nm in names(vec)) {
    lk <- .label_key(nm)
    if (lk %in% names(existing_keys) && existing_keys[[lk]] != nm) {
      color_maping <<- color_maping[names(color_maping) != existing_keys[[lk]]]
    }
    color_maping[[nm]] <<- unname(vec[[nm]])
    .auto_color_labels <<- setdiff(.auto_color_labels, nm)
  }
  invisible(color_maping)
}

#' 解析一组标签对应的命名颜色向量，保留调用方原始标签名
resolve_palette <- function(labels, strict = STRICT_COLORS, case_insensitive = TRUE) {
  labels <- as.character(labels)
  if (any(is.na(labels) | trimws(labels) == "")) {
    stop("标签包含空值或 NA，请先显式替换为 Unknown / Unassigned")
  }
  lookup <- setNames(names(color_maping), .label_key(names(color_maping), case_insensitive))
  res <- setNames(character(length(labels)), labels)
  added <- character(0)

  for (lb in unique(labels)) {
    lk <- .label_key(lb, case_insensitive)
    if (lk %in% names(lookup)) {
      matched <- lookup[[lk]]
      if (isTRUE(strict) && matched %in% .auto_color_labels) {
        stop(sprintf("'%s' 为暂定色，请补入 config/color_maping.json 后再锁定出图", matched))
      }
      res[labels == lb] <- color_maping[[matched]]
    } else {
      if (isTRUE(strict)) {
        stop(sprintf("未登记标签: '%s'", lb))
      }
      col <- .suggest_color_r(lk)
      color_maping[[lb]] <<- col
      .auto_color_labels <<- union(.auto_color_labels, lb)
      added[[lb]] <- col
      res[labels == lb] <- col
    }
  }
  if (length(added) > 0) {
    warning("已自动生成暂定色，请确认后补入 config/color_maping.json: ",
            paste(names(added), added, sep = "=", collapse = ", "))
  }
  res
}

#' 出版级 ggplot2 统一主题（与 Python matplotlib 样式严格对齐）
theme_pub <- function(base_size = LABEL_PT, base_family = "Arial", matrix = FALSE) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("请先安装 ggplot2")
  }
  lw_mm <- AXIS_LW * 0.352778  # pt -> mm
  th <- ggplot2::theme_classic(base_size = base_size, base_family = base_family) +
    ggplot2::theme(
      plot.background   = ggplot2::element_rect(fill = "white", colour = NA),
      panel.background  = ggplot2::element_rect(fill = "white", colour = NA),
      panel.grid        = ggplot2::element_blank(),
      axis.line         = ggplot2::element_line(colour = "#151515", linewidth = lw_mm),
      axis.ticks        = ggplot2::element_line(colour = "#151515", linewidth = lw_mm),
      axis.ticks.length = grid::unit(2.5, "pt"),
      axis.title        = ggplot2::element_text(size = LABEL_PT, colour = "#151515"),
      axis.text         = ggplot2::element_text(size = TICK_PT, colour = "#151515"),
      plot.title        = ggplot2::element_text(size = LABEL_PT + 0.5, face = "bold", hjust = 0.5, colour = "#151515"),
      legend.background = ggplot2::element_blank(),
      legend.key        = ggplot2::element_blank(),
      legend.title      = ggplot2::element_text(size = LEGEND_PT, colour = "#151515"),
      legend.text       = ggplot2::element_text(size = LEGEND_PT, colour = "#151515"),
      strip.background  = ggplot2::element_blank(),
      strip.text        = ggplot2::element_text(size = LABEL_PT, face = "bold", colour = "#151515")
    )
  if (isTRUE(matrix)) {
    th <- th + ggplot2::theme(
      panel.border = ggplot2::element_rect(colour = "#151515", fill = NA, linewidth = lw_mm),
      axis.line    = ggplot2::element_blank(),
      axis.ticks   = ggplot2::element_blank()
    )
  }
  th
}

#' 按物理毫米尺寸同时导出可编辑 PDF、600 DPI PNG 与源数据 CSV
save_pub_fig <- function(plot_obj,
                         stem,
                         width_mm = SINGLE_MM,
                         height_mm = 65,
                         source_data = NULL,
                         dpi = EXPORT_DPI) {
  stem <- sub("\\.(pdf|png|svg|csv)$", "", stem, ignore.case = TRUE)
  dir.create(dirname(stem), recursive = TRUE, showWarnings = FALSE)

  pdf_path <- paste0(stem, ".pdf")
  png_path <- paste0(stem, ".png")

  # 优先使用 cairo_pdf 以保证字体嵌入和中文/特殊符号兼容
  pdf_dev <- if (capabilities("cairo")) grDevices::cairo_pdf else "pdf"
  ggplot2::ggsave(pdf_path, plot = plot_obj, width = width_mm, height = height_mm,
                  units = "mm", device = pdf_dev, bg = "white")
  ggplot2::ggsave(png_path, plot = plot_obj, width = width_mm, height = height_mm,
                  units = "mm", dpi = dpi, bg = "white")

  if (!is.null(source_data)) {
    utils::write.csv(source_data, paste0(stem, ".csv"), row.names = FALSE, fileEncoding = "UTF-8")
  }
  message(sprintf("已导出: %s (.pdf/.png) [%.1f x %.1f mm]", basename(stem), width_mm, height_mm))
  invisible(list(pdf = pdf_path, png = png_path))
}

# 若通过 source(".../R/project_style.R") 本地加载，自动定位同仓库的 config/color_maping.json
.autoload_r_palette <- function() {
  frames <- sys.frames()
  ofile <- NULL
  for (i in rev(seq_along(frames))) {
    if (!is.null(frames[[i]]$ofile)) {
      ofile <- frames[[i]]$ofile
      break
    }
  }
  if (!is.null(ofile) && !grepl("^https?://", ofile)) {
    cand <- file.path(dirname(dirname(normalizePath(ofile))), "config", "color_maping.json")
    if (file.exists(cand)) load_palette(cand, replace = TRUE)
  }
}
.autoload_r_palette()
