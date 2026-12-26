# ================================================================
# R 出版级通用配色、ggplot2 主题与矢量导出底座
# 与 Python 版 py/project_style.py 共用同一份 config/color_maping.json
# 依赖包：jsonlite, ggplot2 >= 3.4（建议同时安装 ragg）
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
GUIDE_LW  <- 0.35
EXPORT_DPI <- 600
RASTER_THRESHOLD <- 5000L
FEATURE_Q <- c(0.01, 0.99)
Z_LIMIT <- 2
STRICT_COLORS <- FALSE
PUB_FONT <- if (capabilities("cairo")) "Arial" else "Helvetica"
.pub_fonts <- NULL
if (capabilities("cairo") && requireNamespace("systemfonts", quietly = TRUE)) {
  .pub_fonts <- unique(systemfonts::system_fonts()$family)
  if (!"Arial" %in% .pub_fonts && "Helvetica" %in% .pub_fonts) PUB_FONT <- "Helvetica"
}

# ggplot2 将 linewidth 乘以 .pt 传给 grid，grid 的单位为 1/96 英寸。
.pub_lw <- function(pt) pt * (96 / 72) / ggplot2::.pt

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
  raw_list <- jsonlite::fromJSON(source, simplifyVector = FALSE)
  nm <- names(raw_list)
  if (!is.list(raw_list) || is.null(nm) || any(!nzchar(trimws(nm))) ||
      any(nm != trimws(nm)) || anyDuplicated(.label_key(nm)) ||
      !all(vapply(raw_list, function(z) is.character(z) && length(z) == 1L, logical(1)))) {
    stop("配色表需要唯一的标签和对应的颜色字符串，请检查重复名称及 CN 别名")
  }
  vec <- unlist(raw_list, use.names = TRUE)
  # 先校验再替换，避免无效覆盖文件清空原配色。首载时 names(character(0)) 为 NULL。
  grDevices::col2rgb(vec)
  keep <- !replace & !(.label_key(names(color_maping)) %in% .label_key(nm))
  previous <- color_maping[keep]
  color_maping <<- c(previous, vec)
  .auto_color_labels <<- intersect(.auto_color_labels, names(previous))
  invisible(color_maping)
}

#' 解析一组标签对应的命名颜色向量，保留调用方原始标签名
resolve_palette <- function(labels, strict = STRICT_COLORS, case_insensitive = TRUE) {
  labels <- as.character(labels)
  if (any(is.na(labels) | trimws(labels) == "")) {
    stop("标签包含空值或 NA，请先显式替换为 Unknown / Unassigned")
  }
  known <- as.character(names(color_maping))
  lookup <- stats::setNames(known, .label_key(known, case_insensitive))
  res <- stats::setNames(character(length(labels)), labels)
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
      if (!case_insensitive && .label_key(lb) %in% .label_key(known)) {
        stop(sprintf("请核对标签 '%s' 的大小写", lb))
      }
      col <- .suggest_color_r(lk)
      color_maping[[lb]] <<- col
      lookup[[lk]] <- lb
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
theme_pub <- function(base_size = LABEL_PT, base_family = PUB_FONT, matrix = FALSE) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("请先安装 ggplot2")
  }
  lw_mm <- .pub_lw(AXIS_LW)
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
      legend.key.size   = grid::unit(3.5, "mm"),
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
  if (!is.null(.pub_fonts) && !PUB_FONT %in% .pub_fonts) {
    warning("系统未找到 ", PUB_FONT, "。本次预览可能采用替代字体，请安装项目字体后再正式导出")
  }
  pdf_dev <- if (capabilities("cairo")) grDevices::cairo_pdf else {
    function(file, ...) grDevices::pdf(file = file, ..., useDingbats = FALSE)
  }
  # 只自动导出 base.R 已精简的图表数据，避免误写普通 ggplot 所附的大表或临床字段。
  if (missing(source_data) && inherits(plot_obj, "ggplot") &&
      isTRUE(attr(plot_obj$data, "plot_toolkit_source"))) {
    source_data <- plot_obj$data
  }
  ggplot2::ggsave(pdf_path, plot = plot_obj, width = width_mm, height = height_mm,
                  units = "mm", device = pdf_dev, bg = "white")
  ggplot2::ggsave(png_path, plot = plot_obj, width = width_mm, height = height_mm,
                  units = "mm", dpi = dpi, bg = "white")

  paths <- list(pdf = pdf_path, png = png_path)
  if (!is.null(source_data)) {
    paths$csv <- paste0(stem, ".csv")
    utils::write.csv(source_data, paths$csv, row.names = FALSE, fileEncoding = "UTF-8")
  }
  message(sprintf("已导出 %s (%s) [%.1f x %.1f mm]", basename(stem),
                  paste(names(paths), collapse = "/"), width_mm, height_mm))
  invisible(paths)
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
    if (file.exists(cand)) {
      load_palette(cand, replace = TRUE)
      return(invisible(color_maping))
    }
  }
  if (exists("EMBEDDED_COLOR_MAPPING_JSON", inherits = TRUE)) {
    load_palette(get("EMBEDDED_COLOR_MAPPING_JSON", inherits = TRUE), replace = TRUE)
  }
}
.autoload_r_palette()
