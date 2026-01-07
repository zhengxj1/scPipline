infercnvpy 默认不会像 CopyKAT 那样直接输出一个“二分类（Tumor/Normal）”的文本文件，它主要用于计算 CNV 及其聚类。

为了达到你的目的，我们需要在 Python 脚本中手动增加两步：

计算 CNV 评分 (CNV Score)：量化每个细胞基因组的不稳定性。

自动判别 (Prediction)：利用 CNV 评分，通过简单的聚类（如 K-Means）将非参考细胞分为“aneuploid (tumor)”和“diploid (normal)”，模拟 CopyKAT 的输出。

下面是修改后的方案。

1. 修改 Python 脚本 (scripts/run_infercnvpy.py)
我在脚本末尾加入了计算评分、自动分类和导出 .txt 文件的逻辑。

Python

# scripts/run_infercnvpy.py

import scanpy as sc
import infercnvpy as cnv
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
from sklearn.cluster import KMeans
import os

# --- 1. 参数获取 ---
try:
    matrix_file = snakemake.input.matrix
    annot_file = snakemake.input.annot
    ref_groups_file = snakemake.input.ref_groups
    gene_pos_file = snakemake.input.gene_pos
    
    output_h5ad = snakemake.output.h5ad
    output_heatmap = snakemake.output.heatmap
    # 新增：预测结果输出文件
    output_pred = snakemake.output.pred_file
    
    threads = snakemake.threads
except NameError:
    raise RuntimeError("请通过 Snakemake 运行此脚本")

# Scanpy 设置
sc.settings.n_jobs = threads
sc.settings.verbosity = 3
sc.settings.set_figure_params(figsize=(5, 5))

# --- 2. 数据加载与预处理 ---
print(f"Loading data...")
df_counts = pd.read_csv(matrix_file, sep="\t", index_col=0)
adata = sc.AnnData(X=df_counts.T)

meta = pd.read_csv(annot_file, sep="\t")
meta.index = meta["cell_id"]
common_cells = adata.obs_names.intersection(meta.index)
adata = adata[common_cells, :]
adata.obs = meta.loc[common_cells, :]

# 加载基因位置
gene_loc = pd.read_csv(gene_pos_file, sep="\t", header=None, names=["gene", "chromosome", "start", "end"])
gene_loc = gene_loc.set_index("gene")
common_genes = adata.var_names.intersection(gene_loc.index)
adata = adata[:, common_genes].copy()
adata.var = adata.var.join(gene_loc)

# 加载参考组
ref_df = pd.read_csv(ref_groups_file, sep="\t")
ref_groups = ref_df.iloc[:, 0].tolist()

# 预处理
sc.pp.calculate_qc_metrics(adata, inplace=True)
sc.pp.filter_genes(adata, min_cells=3)
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)

# --- 3. 运行 Infercnvpy ---
print("Running infercnvpy...")
cnv.tl.infercnv(
    adata,
    reference_key="cell_type",
    reference_cat=ref_groups,
    window_size=250,
    n_jobs=threads
)

# --- 4. 核心：计算评分与自动判别 ---
print("Calculating CNV scores and predicting...")

# 4.1 聚类 (用于绘图和辅助判断)
cnv.tl.pca(adata)
cnv.pp.neighbors(adata)
cnv.tl.leiden(adata, key_added="cnv_leiden")

# 4.2 计算 CNV 评分 (Mean Squared Error from reference)
# 这会生成 'cnv_score' 列
cnv.tl.cnv_score(adata)

# 4.3 自动判别逻辑 (模拟 CopyKAT)
# 逻辑：
# 1. 参考细胞直接标记为 "diploid"
# 2. 对非参考细胞，根据 CNV Score 进行 K-Means (k=2) 聚类
# 3. CNV Score 均值高的一组为 "aneuploid"，低的一组为 "diploid"

obs = adata.obs.copy()
obs['infercnvpy_pred'] = 'unknown'

# 标记参考细胞
is_ref = obs['cell_type'].isin(ref_groups)
obs.loc[is_ref, 'infercnvpy_pred'] = 'diploid'

# 处理非参考细胞 (Query cells)
query_cells = obs[~is_ref].index

if len(query_cells) > 0:
    # 获取 Query 细胞的 CNV 分数
    X_score = obs.loc[query_cells, 'cnv_score'].values.reshape(-1, 1)
    
    # K-Means 聚类 (k=2)
    kmeans = KMeans(n_clusters=2, random_state=42).fit(X_score)
    labels = kmeans.labels_
    
    # 判断哪个簇的分数更高 (更高代表是 Tumor)
    center_0 = kmeans.cluster_centers_[0][0]
    center_1 = kmeans.cluster_centers_[1][0]
    
    tumor_label = 0 if center_0 > center_1 else 1
    
    # 赋值
    pred_labels = ['aneuploid' if l == tumor_label else 'diploid' for l in labels]
    obs.loc[query_cells, 'infercnvpy_pred'] = pred_labels
else:
    print("Warning: No query cells found!")

# 将结果存回 adata (可选)
adata.obs['infercnvpy_pred'] = obs['infercnvpy_pred']

# --- 5. 保存结果 ---
print("Saving results...")

# 保存 h5ad
adata.write_h5ad(output_h5ad)

# 保存热图
# 使用自动生成的 leiden 聚类或预测结果来分组
cnv.pl.chromosome_heatmap(adata, groupby="infercnvpy_pred", save=output_heatmap, show=False)

# 【重点】导出类似 CopyKAT 的预测表格
# 包含：cell_id, cnv_score, cnv_leiden, prediction
out_df = obs[['cnv_score', 'cnv_leiden', 'infercnvpy_pred']]
out_df.index.name = 'cell_id'
out_df.reset_index(inplace=True)
out_df.to_csv(output_pred, sep="\t", index=False)

print("Done.")
