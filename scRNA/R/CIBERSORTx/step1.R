
library(Seurat)
library(data.table)
library(tidyverse)
CIBERSORTx=function(seuratObj){
  #从Seurat对象中制作单细胞表达矩阵（行为基因，列为细胞）
  set.seed(123456)
  Idents(seuratObj)=seuratObj$celltypes
  seuratObj=subset(seuratObj, downsample = 2000)
  print(dim(seuratObj))
  exp_matrix = GetAssayData(seuratObj,layer = "counts")#表达矩阵
  metadata = seuratObj@meta.data#metadata
  identical(row.names(seuratObj@meta.data),colnames(exp_matrix))#TRUE
  exp_matrix = exp_matrix %>% as.data.frame() %>% 
    rownames_to_column(var = "GeneSymbol") %>%
    dplyr::select(GeneSymbol,everything())
  exp_matrix[1:3,1:12]
  colnames(exp_matrix)[-1] = as.character(seuratObj$celltypes)
  fwrite(exp_matrix, "./Step1.CibersortX_scRNAassay_secondtype.txt",sep = "\t",row.names =F)
}

CIBERSORTx = function(seuratObj, celltype_col = "celltypes", max_cells_per_type = 2000, output_path = "./Step1.CibersortX_scRNAassay_secondtype.txt"){
  set.seed(123456)
  # 1. 检查并设置 Identity
  if (!celltype_col %in% colnames(seuratObj@meta.data)) {
    stop(paste("错误：Meta.data 中未找到列名", celltype_col))
  }
  Idents(seuratObj) <- seuratObj@meta.data[[celltype_col]]
  # 2. 按细胞类型下采样 (Downsample)
  non_mt_ribo <- !grepl("^MT-|^RPS|^RPL", rownames(seuratObj), ignore.case = TRUE)
  seuratObj <- seuratObj[non_mt_ribo, ]
  raw_counts <- GetAssayData(seuratObj, assay = "RNA", layer = "counts")
  expressed_genes <- Matrix::rowSums(raw_counts > 0) >= 10
  seuratObj <- seuratObj[expressed_genes, ]
  seuratObj=filter_genes_seurat(seuratObj)
  seuratObj <- subset(seuratObj, downsample = max_cells_per_type)
  message(paste0("下采样后数据维度：", paste(dim(seuratObj), collapse = " x ")))
  # 3. 归一化为 CPM (Counts Per Million，非 Log 空间)
  # 官方推荐归一化方式：Scale Factor 设为 1e6
  message("正在进行 CPM 归一化...")
  seuratObj <- NormalizeData(seuratObj, 
                             normalization.method = "RC", 
                             scale.factor = 1e6, 
                             verbose = FALSE)
  
  # 4. 提取 CPM 表达矩阵 (支持 Seurat v4 / v5)
  if (packageVersion("Seurat") >= "5.0.0") {
    cpm_matrix <- GetAssayData(seuratObj, assay = "RNA", layer = "data")
  } else {
    cpm_matrix <- GetAssayData(seuratObj, assay = "RNA", slot = "data")
  }
  # 5. 检查最大值，确保避开 CIBERSORTx < 50 的反 Log 误判
  max_val <- max(cpm_matrix)
  message(paste0("矩阵表达量最大值为：", round(max_val, 2)))
  if (max_val < 50) {
    warning("警告：矩阵最大值小于 50！请检查数据是否异常，否则可能触发 CIBERSORTx 自动反对数误判。")
  }
  # 6. 安全转为 data.table（避免 as.data.frame 内存爆仓）
  message("正在构建 CIBERSORTx 格式文件...")
  # 提取基因名与细胞表型标签
  cpm_matrix = cpm_matrix  %>% as.data.frame() %>% 
    rownames_to_column(var = "GeneSymbol") %>%
    dplyr::select(GeneSymbol,everything())
  cpm_matrix[1:3,1:12]
  cell_labels <- as.character(seuratObj@meta.data[[celltype_col]])
  colnames(cpm_matrix)[-1] <- cell_labels
  fwrite(cpm_matrix, file = output_path,sep = "\t",row.names =F)
  message(paste("成功导出至：", output_path))
}

scdata$celltypes=scdata$level3
table(scdata$celltypes)
CIBERSORTx(scdata)

fwrite(GNEC_TPM, 
       file = "bulk_mixture_tpm.txt", 
       sep = "\t", 
       quote = FALSE)
