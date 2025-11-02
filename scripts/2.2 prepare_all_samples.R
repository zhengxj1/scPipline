#!/usr/bin/env Rscript  prepare_all_samples.R

# 批量处理所有样本 - 直接处理版本
library(qs)
library(Seurat)
library(data.table)
library(dplyr)

# 设置参数
seurat_file <- "path/to/your/seurat_object.qs"  # 请修改为您的文件路径
output_base_dir <- "data"  # 输出基础目录

cat("开始处理 Seurat 对象:", seurat_file, "\n")

# 检查文件是否存在
if (!file.exists(seurat_file)) {
  stop("错误: Seurat 对象文件不存在: ", seurat_file)
}

# 读取 Seurat 对象
cat("读取 Seurat 对象...\n")
seurat_obj <- qs::qread(seurat_file)

cat("Seurat 对象维度:", dim(seurat_obj), "\n")
cat("样本数量:", length(unique(seurat_obj$orig.ident)), "\n")

# 获取所有样本名称
sample_names <- unique(seurat_obj$orig.ident)
cat("样本列表:", paste(sample_names, collapse = ", "), "\n")

successful_samples <- c()
failed_samples <- c()

# 处理每个样本
for (sample_name in sample_names) {
  cat("\n", paste(rep("=", 50), collapse = ""), "\n")
  cat("处理样本:", sample_name, "\n")
  
  tryCatch({
    # 提取当前样本的细胞
    sample_cells <- WhichCells(seurat_obj, expression = orig.ident == sample_name)
    
    if (length(sample_cells) == 0) {
      stop("没有找到属于样本 ", sample_name, " 的细胞")
    }
    
    cat("细胞数量:", length(sample_cells), "\n")
    
    # 创建子集
    sample_obj <- subset(seurat_obj, cells = sample_cells)
    
    # 创建输出目录
    output_dir <- file.path(output_base_dir, paste0("input_", sample_name))
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    
    # --------------------------------------------------------------------------
    # 1. 导出表达矩阵
    # --------------------------------------------------------------------------
    cat("导出表达矩阵...\n")
    count_matrix <- GetAssayData(sample_obj, slot = "counts")
    
    # 转换为数据框
    count_df <- as.data.frame(as.matrix(count_matrix))
    count_df <- cbind(gene = rownames(count_df), count_df)
    
    data.table::fwrite(count_df, 
                      file = file.path(output_dir, "count_matrix.txt"),
                      sep = "\t", row.names = FALSE, quote = FALSE)
    
    # --------------------------------------------------------------------------
    # 2. 导出样本注释
    # --------------------------------------------------------------------------
    cat("导出样本注释...\n")
    meta_data <- sample_obj@meta.data
    
    sample_annot <- data.frame(
      cell_id = rownames(meta_data),
      cell_type = if ("cell_type" %in% colnames(meta_data)) {
        meta_data$cell_type
      } else if ("seurat_clusters" %in% colnames(meta_data)) {
        paste0("cluster_", meta_data$seurat_clusters)
      } else {
        "unknown"
      },
      sample = sample_name
    )
    
    data.table::fwrite(sample_annot,
                      file = file.path(output_dir, "sample_annotation.txt"),
                      sep = "\t", row.names = FALSE, quote = FALSE)
    
    # --------------------------------------------------------------------------
    # 3. 导出参考组文件
    # --------------------------------------------------------------------------
    cat("导出参考组文件...\n")
    cell_types <- unique(sample_annot$cell_type)
    
    # 智能识别正常细胞类型
    identify_normal_cells <- function(cell_types) {
      normal_patterns <- c("normal", "fibroblast","fibro", "endothelial", "t_cell", "b_cell", 
                          "myeloid", "neutrophil", "stromal","pericyte", "immune")
      cancer_patterns <- c("tumor", "cancer", "malignant", "carcinoma", "enothelial")
      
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
    data.table::fwrite(ref_groups_df,
                      file = file.path(output_dir, "ref_groups.txt"),
                      sep = "\t", row.names = FALSE, quote = FALSE)
    
    # --------------------------------------------------------------------------
    # 4. 生成质控报告
    # --------------------------------------------------------------------------
    cat("生成质控报告...\n")
    qc_report <- data.frame(
      sample = sample_name,
      total_cells = ncol(sample_obj),
      total_genes = nrow(sample_obj),
      median_umi = ifelse(!is.null(sample_obj$nCount_RNA), 
                         median(sample_obj$nCount_RNA), 0),
      median_genes = ifelse(!is.null(sample_obj$nFeature_RNA), 
                           median(sample_obj$nFeature_RNA), 0),
      normal_cell_types = paste(normal_cell_types, collapse = ";"),
      date_processed = Sys.Date()
    )
    
    data.table::fwrite(qc_report,
                      file = file.path(output_dir, "qc_report.txt"),
                      sep = "\t", row.names = FALSE, quote = FALSE)
    
    cat("✅ 成功处理样本:", sample_name, "\n")
    cat("   细胞数量:", ncol(sample_obj), "\n")
    cat("   参考细胞类型:", paste(normal_cell_types, collapse = ", "), "\n")
    cat("   输出目录:", output_dir, "\n")
    
    successful_samples <- c(successful_samples, sample_name)
    
  }, error = function(e) {
    cat("❌ 处理失败:", sample_name, "\n")
    cat("   错误信息:", e$message, "\n")
    failed_samples <- c(failed_samples, sample_name)
  })
}

# 生成处理报告
cat("\n", paste(rep("=", 50), collapse = ""), "\n")
cat("处理完成!\n")
cat("成功样本:", length(successful_samples), "/", length(sample_names), "\n")
cat("失败样本:", length(failed_samples), "/", length(sample_names), "\n")

if (length(successful_samples) > 0) {
  cat("成功的样本:", paste(successful_samples, collapse = ", "), "\n")
}

if (length(failed_samples) > 0) {
  cat("失败的样本:", paste(failed_samples, collapse = ", "), "\n")
}

# 保存处理日志
processing_log <- data.frame(
  timestamp = Sys.time(),
  seurat_file = seurat_file,
  total_samples = length(sample_names),
  successful = length(successful_samples),
  failed = length(failed_samples),
  successful_list = paste(successful_samples, collapse = ";"),
  failed_list = paste(failed_samples, collapse = ";")
)

# 创建日志目录
dir.create("logs", showWarnings = FALSE)
data.table::fwrite(processing_log, "logs/sample_preparation_log.txt", 
                  sep = "\t", row.names = FALSE)

cat("\n所有输出文件已保存到:", output_base_dir, "\n")
cat("处理日志已保存到: logs/sample_preparation_log.txt\n")
