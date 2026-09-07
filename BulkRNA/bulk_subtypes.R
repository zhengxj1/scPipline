calculate_bulk_subtypes_ssgsea <- function(expr_mat, 
                                           gene_list, 
                                           top_n = NULL, 
                                           column_name = "BulkSubtypeCall") {
  # expr_mat: 行是 Gene Symbol，列是样本名（建议用 log2(TPM + 1)）
  # gene_list: 包含各亚型特征基因的 list
  # top_n: 整数或 NULL。若为整数（如 top_n = 30），各亚型仅保留前 N 个基因
  
  expr_mat <- as.matrix(expr_mat)
  valid_genes <- rownames(expr_mat)
  
  # 1. 过滤并筛选 Top N 基因
  filtered_gene_list <- lapply(names(gene_list), function(subtype) {
    genes <- unique(as.character(gene_list[[subtype]]))
    # 先只保留表达矩阵中存在的基因（保持原 list 排序不变）
    genes_present <- genes[genes %in% valid_genes]
    
    if (!is.null(top_n) && is.numeric(top_n)) {
      genes_present <- head(genes_present, top_n)
    }
    
    if (length(genes_present) < 5) {
      warning(paste0("亚型 '", subtype, "' 在表达矩阵中有效基因数少于 5 个 (当前: ", 
                     length(genes_present), ")，ssGSEA 结果可能不稳定！"))
    }
    return(genes_present)
  })
  names(filtered_gene_list) <- names(gene_list)
  
  # 打印各亚型实际入选计算的基因数
  gene_counts <- sapply(filtered_gene_list, length)
  message("各亚型实际入选的基因数量: ", paste(names(gene_counts), gene_counts, sep = "=", collapse = ", "))
  
  # 2. 构建 ssgsea 参数对象并计算富集得分（GSVA >= 1.50 API）
  ssgsea_par <- ssgseaParam(exprData = expr_mat, 
                            geneSets = filtered_gene_list, 
                            normalize = TRUE)
  
  message("正在使用 ssGSEA 计算 Bulk 亚型得分...")
  score_matrix <- gsva(ssgsea_par)
  
  # score_matrix: 行为亚型，列为样本
  score_df <- as.data.frame(t(score_matrix))
  
  # 3. 对每个亚型的得分进行跨样本 Z-score 标准化（消除各亚型打分基线差异）
  scaled_scores <- as.data.frame(scale(score_df))
  
  # 4. 判定各样本的最高亚型
  calls <- colnames(scaled_scores)[max.col(scaled_scores, ties.method = "first")]
  
  score_df[[column_name]] <- calls
  return(score_df)
}
