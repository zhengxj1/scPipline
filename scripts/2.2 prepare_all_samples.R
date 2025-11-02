#!/usr/bin/env Rscript  prepare_all_samples.R

# 批量处理所有样本
library(yaml)

# 读取配置文件
config <- yaml::read_yaml("config.yaml")

cat("开始处理", length(config$samples), "个样本...\n")

successful_samples <- c()
failed_samples <- c()

for (sample_info in config$samples) {
  sample_name <- sample_info$name
  seurat_file <- sample_info$seurat_file
  
  cat("\n", "="^50, "\n")
  cat("处理样本:", sample_name, "\n")
  cat("文件:", seurat_file, "\n")
  
  # 检查文件是否存在
  if (!file.exists(seurat_file)) {
    cat("❌ 错误: 文件不存在\n")
    failed_samples <- c(failed_samples, sample_name)
    next
  }
  
  # 运行单个样本准备
  cmd <- paste(
    "Rscript scripts/prepare_single_sample.R",
    shQuote(seurat_file),
    shQuote(sample_name)
  )
  
  result <- system(cmd, intern = FALSE)
  
  if (result == 0) {
    cat("✅ 成功处理样本:", sample_name, "\n")
    successful_samples <- c(successful_samples, sample_name)
  } else {
    cat("❌ 处理失败:", sample_name, "\n")
    failed_samples <- c(failed_samples, sample_name)
  }
}

# 生成处理报告
cat("\n", "="^50, "\n")
cat("处理完成!\n")
cat("成功样本:", length(successful_samples), "/", length(config$samples), "\n")
cat("失败样本:", length(failed_samples), "/", length(config$samples), "\n")

if (length(failed_samples) > 0) {
  cat("失败的样本:", paste(failed_samples, collapse = ", "), "\n")
}

# 保存处理日志
processing_log <- data.frame(
  timestamp = Sys.time(),
  total_samples = length(config$samples),
  successful = length(successful_samples),
  failed = length(failed_samples),
  failed_list = paste(failed_samples, collapse = ";")
)

write.table(processing_log, "logs/sample_preparation_log.txt", 
            sep = "\t", row.names = FALSE)
