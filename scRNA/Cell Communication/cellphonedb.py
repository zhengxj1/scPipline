library(Seurat)
library(SeuratDisk)
# 定义函数：自动生成CellPhoneDB输入文件
generate_cellphonedb <- function(seurat_obj, 
                                    group_column = NULL, 
                                    celltype_column = "celltype", 
                                    output_dir = "cellphonedb_input",
                                    assay = "RNA") {
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }
  
  if (!celltype_column %in% names(seurat_obj@meta.data)) {
    stop(paste("细胞类型列", celltype_column, "在元数据中不存在！"))
  }
  
  if (!is.null(group_column)) {
    if (!group_column %in% names(seurat_obj@meta.data)) {
      stop(paste("分组列", group_column, "在元数据中不存在！"))
    }
    groups <- unique(as.character(seurat_obj@meta.data[[group_column]]))
  } else {
    groups <- "all"
  }
  
  for (group in groups) {
    message("\n-----------------------------------------")
    if (group == "all") {
      message("正在处理全量数据集 (无分组)...")
      sub_obj <- seurat_obj
      prefix <- "all"
    } else {
      message("正在处理分组: ", group)
      sub_obj <- seurat_obj[, seurat_obj@meta.data[[group_column]] == group]
      prefix <- group
    }
    
    # 1. 导出 meta.txt
    meta_df <- data.frame(
      Cell = colnames(sub_obj),
      cell_type = as.character(sub_obj@meta.data[[celltype_column]])
    )
    meta_file <- file.path(output_dir, paste0("meta_", prefix, ".txt"))
    message("保存 meta 文件: ", basename(meta_file))
    write.table(meta_df, meta_file, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
    
    # 2. 提取表达矩阵 (严格适配 Seurat v5 layer)
    message("提取表达矩阵...")
    norm_data <- SeuratObject::LayerData(sub_obj, assay = assay, layer = "data")
    
    # 3. 稀疏矩阵极速还原与导出 (避免内存溢出)
    if (max(norm_data@x) < 50) {
      message("检测到数据已取对数，执行 expm1 还原为线性标准化表达量...")
      norm_data@x <- expm1(norm_data@x)
    }
    
    counts_file <- file.path(output_dir, paste0("counts_", prefix, ".txt"))
    message("正在极速写入 counts 文件: ", basename(counts_file))
    
    # 导出为 CellPhoneDB 要求的制表符文本 (Gene 列 + 细胞列)
    counts_dense <- as.data.frame(as.matrix(norm_data))
    counts_dense <- cbind(Gene = rownames(counts_dense), counts_dense)
    
    if (requireNamespace("data.table", quietly = TRUE)) {
      data.table::fwrite(counts_dense, file = counts_file, sep = "\t", quote = FALSE, row.names = FALSE)
    } else {
      write.table(counts_dense, file = counts_file, sep = "\t", quote = FALSE, row.names = FALSE)
    }
  }
  
  message("\n处理完成！文件已保存在: ", normalizePath(output_dir))
}

# 3. 运行函数 (默认参数)
generate_cellphonedb(
    seurat_obj = scdata,
    group_column = NULL,
    celltype_column = "celltype",
    output_dir = "cellphonedb_input"
  )


conda create -n cpdb -c conda-forge python=3.8 pip -y
conda activate cpdb
pip install cellphonedb -i https://pypi.tuna.tsinghua.edu.cn/simple --default-timeout=600

 /home/jing/Desktop/biopipline/cellphoneDB/
curl https://raw.githubusercontent.com/Teichlab/cellphonedb/master/in/example_data/test_counts.txt --output test_counts.txt
curl https://raw.githubusercontent.com/Teichlab/cellphonedb/master/in/example_data/test_meta.txt --output test_meta.txt
cellphonedb method statistical_analysis test_meta.txt test_counts.txt
cellphonedb method analysis test_meta.txt test_counts.txt 
cellphonedb method analysis test_meta.txt test_counts.h5ad

python

import os
import glob
import cellphonedb
from cellphonedb.src.core.methods import cpdb_statistical_analysis_method

# 定义路径 - 使用绝对路径
base_dir = "/home/jing/Desktop/biopipline/cellphoneDB"
input_dir = os.path.join(base_dir, "cellphonedb_input")
output_base_dir = os.path.join(base_dir, "cellphonedb_output")
os.makedirs(out_path, exist_ok=True)

##不可以终端跑
# 指定数据库路径（如果就在当前目录下，可直接写 "cellphonedb.zip"）
cpdb_file_path = os.path.join(base_dir, "cellphonedb.zip")
if not os.path.exists(cpdb_file_path):
    # 兼容 NatProtocol 路径
    alt_db = os.path.join(base_dir, "cellphonedb_v500_NatProtocol/v5.0.0/cellphonedb.zip")
    if os.path.exists(alt_db):
        cpdb_file_path = alt_db
    else:
        raise FileNotFoundError(f"未找到数据库文件，请确认 cellphonedb.zip 路径！")

# 2. 自动匹配所有导出的 meta 与 counts 文件
meta_files = sorted(glob.glob(os.path.join(input_dir, "meta_*.txt")))

if not meta_files:
    raise FileNotFoundError(f"在 {input_dir} 下未找到任何 meta_*.txt 文件！")

print(f"共检测到 {len(meta_files)} 个数据集需要分析。")

# 3. 循环运行 CellPhoneDB
for meta_path in meta_files:
    # 提取前缀名 (如 all, Ctrl, Tumor 等)
    prefix = os.path.basename(meta_path).replace("meta_", "").replace(".txt", "")
    counts_path = os.path.join(input_dir, f"counts_{prefix}.txt")
    
    if not os.path.exists(counts_path):
        print(f"警告: 未找到对应的表达矩阵 {counts_path}，跳过此组。")
        continue

    # 为每个前缀创建独立的输出文件夹
    out_path = os.path.join(output_base_dir, f"result_{prefix}")
    os.makedirs(out_path, exist_ok=True)
    
    print(f"\n==========================================")
    print(f"正在运行分析: {prefix}")
    print(f"Meta 文件:   {meta_path}")
    print(f"Counts 文件: {counts_path}")
    print(f"输出目录:    {out_path}")
    print(f"==========================================")
    
    try:
        cpdb_statistical_analysis_method.call(
            cpdb_file_path=cpdb_file_path,
            meta_file_path=meta_path,
            counts_file_path=counts_path,
            counts_data='gene_name',    # 如果基因名是 Ensembl ID，则改为 'ensembl'
            iterations=1000,            # 置换检验次数 (标准为 1000)
            threshold=0.1,              # 表达细胞比例阈值 (10%)
            threads=8,                  # 根据服务器 CPU 核心数调整
            pvalue=0.05,
            output_path=out_path
        )
        print(f">>> [{prefix}] 分析完成！结果已存至: {out_path}")
        
    except Exception as e:
        print(f"运行 [{prefix}] 时出错: {e}")

print("\n所有任务执行完毕！")
























