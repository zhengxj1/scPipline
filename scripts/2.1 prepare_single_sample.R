#!/usr/bin/env Rscript   prepare_single_sample.R

# 为单个样本准备输入文件
library(Seurat)
library(data.table)
library(qs)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("用法: Rscript prepare_single_sample.R <seurat_file> <sample_name>")
}

seurat_file <- args[1]
sample_name <- args[2]
output_dir <- paste0("data/input_", sample_name)

# 创建输出目录
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

cat("处理样本:", sample_name, "\n")
cat("输入文件:", seurat_file, "\n")
cat("输出目录:", output_dir, "\n")

# 读取Seurat对象
if (!file.exists(seurat_file)) {
  stop("文件不存在: ", seurat_file)
}

seurat_obj <- qread(seurat_file)

# 基本质控检查
cat("细胞数量:", ncol(seurat_obj), "\n")
cat("基因数量:", nrow(seurat_obj), "\n")

# 导出表达矩阵
cat("导出表达矩阵...\n")
count_matrix <- GetAssayData(seurat_obj, slot = "counts")

# 转换为数据框
count_df <- as.data.frame(as.matrix(count_matrix))
count_df <- cbind(gene = rownames(count_df), count_df)

fwrite(count_df, 
       file = paste0(output_dir, "/count_matrix.txt"),
       sep = "\t", row.names = FALSE)

# 导出样本注释
cat("导出样本注释...\n")
meta_data <- seurat_obj@meta.data

sample_annot <- data.frame(
  cell_id = rownames(meta_data),
  cell_type = if ("cell_type" %in% colnames(meta_data)) {
    meta_data$cell_type
  } else if ("seurat_clusters" %in% colnames(meta_data)) {
    paste0("cluster_", meta_data$seurat_clusters)
  } else {
    "unknown"
  },
  sample = sample_name  # 添加样本信息
)

fwrite(sample_annot,
       file = paste0(output_dir, "/sample_annotation.txt"),
       sep = "\t", row.names = FALSE)

# 导出参考组文件
cat("导出参考组文件...\n")
cell_types <- unique(sample_annot$cell_type)

# 智能识别正常细胞类型
identify_normal_cells <- function(cell_types) {
  normal_patterns <- c("normal", "fibroblast", "endothelial", "t_cell", "b_cell", 
                       "macrophage", "neutrophil", "dendritic", "stromal")
  cancer_patterns <- c("tumor", "cancer", "malignant", "carcinoma")
  
  normal_types <- character()
  
  for (type in cell_types) {
    type_lower <- tolower(type)
    
    # 检查是否包含癌症关键词
    has_cancer <- any(sapply(cancer_patterns, function(p) grepl(p, type_lower)))
    
    # 检查是否包含正常细胞关键词
    has_normal <- any(sapply(normal_patterns, function(p) grepl(p, type_lower)))
    
    if (!has_cancer && (has_normal || !grepl("unknown|cluster", type_lower))) {
      normal_types <- c(normal_types, type)
    }
  }
  
  # 如果没有找到正常细胞，使用非"unknown"的细胞类型
  if (length(normal_types) == 0) {
    normal_types <- cell_types[!grepl("unknown", cell_types, ignore.case = TRUE)]
  }
  
  # 如果仍然没有，使用前3个细胞类型
  if (length(normal_types) == 0) {
    normal_types <- head(cell_types, min(3, length(cell_types)))
  }
  
  return(normal_types)
}

normal_cell_types <- identify_normal_cells(cell_types)

ref_groups_df <- data.frame(ref_groups = normal_cell_types)
fwrite(ref_groups_df,
       file = paste0(output_dir, "/ref_groups.txt"),
       sep = "\t", row.names = FALSE)

# 生成质控报告
qc_report <- data.frame(
  sample = sample_name,
  total_cells = ncol(seurat_obj),
  total_genes = nrow(seurat_obj),
  median_umi = median(seurat_obj$nCount_RNA %||% 0),
  median_genes = median(seurat_obj$nFeature_RNA %||% 0),
  normal_cell_types = paste(normal_cell_types, collapse = ";"),
  date_processed = Sys.Date()
)

fwrite(qc_report,
       file = paste0(output_dir, "/qc_report.txt"),
       sep = "\t", row.names = FALSE)

cat("完成! 样本", sample_name, "已处理\n")
cat("参考细胞类型:", paste(normal_cell_types, collapse = ", "), "\n")
cat("输出文件:\n")
system(paste("ls -la", output_dir))
