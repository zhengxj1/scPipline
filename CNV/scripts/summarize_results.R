ibrary(data.table)
library(dplyr)
library(ggplot2)

# 获取所有样本
sample_dirs <- list.dirs("data", full.names = FALSE, recursive = FALSE)
samples <- gsub("input_", "", sample_dirs[grepl("input_", sample_dirs)])

cat("开始汇总", length(samples), "个样本的结果...\n")

# 初始化汇总表格
summary_list <- list()

for (sample in samples) {
    cat("处理样本:", sample, "\n")
    
    sample_summary <- data.frame(
        sample = sample,
        total_cells = NA,
        copykat_aneuploid = NA,
        copykat_diploid = NA,
        copykat_undefined = NA,
        stringsAsFactors = FALSE
    )
    
    # 获取细胞总数
    annot_file <- paste0("data/input_", sample, "/sample_annotation.txt")
    if (file.exists(annot_file)) {
        annot <- fread(annot_file)
        sample_summary$total_cells <- nrow(annot)
    }
    
    # CopyKat 结果
    copykat_file <- paste0("results/output_", sample, "/copykat/", sample, "_copykat_prediction.txt")
    if (file.exists(copykat_file)) {
        copykat_pred <- fread(copykat_file)
        sample_summary$copykat_aneuploid <- sum(copykat_pred$copykat.pred == "aneuploid", na.rm = TRUE)
        sample_summary$copykat_diploid <- sum(copykat_pred$copykat.pred == "diploid", na.rm = TRUE)
        sample_summary$copykat_undefined <- sum(copykat_pred$copykat.pred == "not.defined", na.rm = TRUE)
    }
    
    # InferCNV 结果（可以根据实际输出格式添加）
    infercnv_file <- paste0("results/output_", sample, "/infercnv/infercnv.observations.txt")
    if (file.exists(infercnv_file)) {
        # 这里可以添加 InferCNV 结果的解析
        sample_summary$infercnv_completed <- TRUE
    } else {
        sample_summary$infercnv_completed <- FALSE
    }
    
    summary_list[[sample]] <- sample_summary
}

# 合并所有结果
summary_df <- bind_rows(summary_list)

# 计算百分比
summary_df <- summary_df %>%
    mutate(
        copykat_aneuploid_pct = round(copykat_aneuploid / total_cells * 100, 2),
        copykat_diploid_pct = round(copykat_diploid / total_cells * 100, 2),
        copykat_undefined_pct = round(copykat_undefined / total_cells * 100, 2)
    )

# 保存汇总结果
output_file <- "results/summary/cnv_analysis_summary.tsv"
dir.create("results/summary", showWarnings = FALSE, recursive = TRUE)

fwrite(summary_df, output_file, sep = "\t")

cat("汇总完成! 结果保存到:", output_file, "\n")
print(summary_df)

# 生成简单报告
report_file <- "results/summary/analysis_report.txt"
sink(report_file)
cat("CNV 分析报告\n")
cat("=============\n\n")
cat("生成时间:", as.character(Sys.time()), "\n\n")
cat("样本数量:", length(samples), "\n")
cat("总细胞数:", sum(summary_df$total_cells, na.rm = TRUE), "\n\n")

cat("CopyKat 结果汇总:\n")
cat("-----------------\n")
cat("平均非整倍体细胞比例:", round(mean(summary_df$copykat_aneuploid_pct, na.rm = TRUE), 2), "%\n")
cat("平均二倍体细胞比例:", round(mean(summary_df$copykat_diploid_pct, na.rm = TRUE), 2), "%\n")
cat("平均未定义细胞比例:", round(mean(summary_df$copykat_undefined_pct, na.rm = TRUE), 2), "%\n\n")

cat("各样本详细结果:\n")
print(summary_df)
sink()

cat("分析报告保存到:", report_file, "\n")
