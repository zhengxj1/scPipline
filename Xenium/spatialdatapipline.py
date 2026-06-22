conda activate

import os
import glob
import numpy as np
import pandas as pd
import scipy.sparse as sp
import matplotlib.pyplot as plt

import scanpy as sc
import squidpy as sq
import spatialdata as sd
import spatialdata_io as sdio
import celltypist
import liana as ln
# 1. 数据读取与多样本 TMA 元数据合并
print("====== 1. Loading Data ======")
xenium_dir = "." 
sdata = sdio.xenium(xenium_dir)
adata_raw = sdata.tables["table"].copy() # 原始 Xenium AnnData
adata_raw.var_names_make_unique()

metadata_dir = "./metadata"
csv_files = glob.glob(os.path.join(metadata_dir, "*.csv"))
all_tma_df = []

for file_path in csv_files:
    core_id = os.path.basename(file_path).replace(".csv", "")
    df = pd.read_csv(
        file_path, 
        comment='#',          # 忽略以 # 开头的行
        sep=None,             # 自动检测分隔符 (Tab / 逗号)
        engine='python',      
        encoding='utf-8'      
    )
    df.rename(columns={'Cell ID': 'cell_id'}, inplace=True)
    df['batch'] = core_id    # 注入批次/Core标签
    all_tma_df.append(df)

# 【修复语法】闭合括号，合并 TMA 细胞属性
merged_metadata = pd.concat(all_tma_df, axis=0)
merged_metadata.set_index('cell_id', inplace=True)

# 确保索引交集对齐，防止有些细胞在 CSV 或表里缺失
common_cells = adata_raw.obs.index.intersection(merged_metadata.index)
adata = adata_raw[common_cells].copy()

# 融合临床/TMA 元数据到 adata.obs
adata.obs = adata.obs.join(merged_metadata[['batch', 'Cluster', 'Area (㎛^2)']], how='left')
adata.obs['cell_area'] = adata.obs['Area (㎛^2)'].astype(float)

# ==============================================================================
# 2. 严格的高分辨率空间质控 (QC)
# ==============================================================================
print("====== 2. High-standard QC ======")
# 2.1 计算阴性对照探针比例 (Xenium 特异性噪声质控)
is_control = adata.var_names.str.startswith(('NegControl-', 'BLANK_', 'Deprecated'))
adata.obs['total_counts_control'] = np.sum(adata[:, is_control].X, axis=1)
sc.pp.calculate_qc_metrics(adata, percent_top=None, log1p=False, inplace=True)
adata.obs['pct_counts_control'] = (adata.obs['total_counts_control'] / adata.obs['total_counts']) * 100

# 2.2 联合基因与空间形态学（面积）过滤
# 剔除空背景噪点（Count过低）、切片碎片（面积过小）和融合双细胞（面积过大）
sc.pp.filter_cells(adata, min_counts=15)
sc.pp.filter_cells(adata, min_genes=5)
adata = adata[(adata.obs['cell_area'] >= 15) & (adata.obs['cell_area'] <= 150)].copy()
adata = adata[adata.obs['pct_counts_control'] < 1.0].copy() # 噪声占比小于1%
adata.layers["counts"] = adata.X.copy()

os.makedirs("1-DataPre",exist_ok=True)
adata.write('./1-DataPre/adata_raw.h5ad')
adata=sc.read('./1-DataPre/adata_raw.h5ad')
print(f"质控后保留的高质量细胞数: {adata.n_obs}")

# ==============================================================================
# 3. 标准化与 Harmony 空间去批次
# ==============================================================================
print("====== 3. Normalization & Batch Correction ======")
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)

# 降维（Xenium 无需单独筛选 HVG，直接整图降维）
sc.tl.pca(adata, svd_solver='arpack', n_comps=50)

# 记录未矫正的 UMAP
sc.pp.neighbors(adata, n_pcs=30, use_rep='X_pca', key_added='uncorrected_neighbors')
sc.tl.umap(adata, neighbors_key='uncorrected_neighbors')
adata=adata_full.copy()
adata.obsm['X_umap_uncorrected'] = adata.obsm['X_umap'].copy()

sc.external.pp.harmony_integrate(adata, key='batch', adjusted_basis='X_pca_harmony')

# 基于去批次空间重构邻居与正式 UMAP
sc.pp.neighbors(adata, n_pcs=30, use_rep='X_pca_harmony')
sc.tl.umap(adata)

# 分群（同时保存高级 Leiden 和底层传统的 Louvain 分群结果）
sc.tl.leiden(adata, resolution=0.1, key_added='leiden')
sc.tl.louvain(adata, resolution=0.1, key_added='louvain')

# 可视化去批次对比与分群
sc.pl.embedding(adata, basis='X_umap_uncorrected', color='batch', title='Before Harmony')
sc.pl.umap(adata, color=['batch', 'leiden'], wspace=0.3)


adata = adata[adata.obs['louvain'] != '2']
sc.pp.pca(adata)
sc.external.pp.harmony_integrate(adata, 'batch')
sc.pp.neighbors(adata, use_rep='X_pca_harmony')
sc.tl.umap(adata)
sc.tl.louvain(adata, resolution = 0.8)
sc.pl.umap(adata, color=['batch', "louvain"])

sc.tl.rank_genes_groups(adata, 'louvain', method='wilcoxon', key_added = "wilcoxon")
sc.pl.rank_genes_groups(adata, n_genes=25, sharey=False, key="wilcoxon")
adata.obs["cell_type"] = adata.obs["louvain"].map(
    {
        "0": "Neuroblast",
        "1": "Neuroblast",
        "2": "Neuroblast",
        "3": "Macrophage",
        "4": "Neuroblast",
        "5": "Fibroblast",
        "6": "Endothelial",
        "7": "Neuroblast",
        "8": "Neuroblast",
    }
)

# 2.2 空间中心性与共定位分析
# 分析不同细胞类型（Leiden 聚类）在空间上是否倾向于聚集在一起
sq.gr.nhood_enrichment(adata, cluster_key="leiden")
sq.pl.nhood_enrichment(adata, cluster_key="leiden", method="ward")

# 计算空间自相关性 (Moran's I)，寻找展现出空间模式的基因
sq.gr.spatial_autocorr(adata, mode="moran", n_perms=100, transformation="vector")
print(adata.uns["moranI"].head())


# ---------------------------------------------------------
# 3.1 使用空间权重进行平滑处理 (Spatial Domain Detection)
# ---------------------------------------------------------
# 融合表达和空间图，使相邻细胞的表达谱更相似
# 这里使用简单的空间平滑作为示范，进阶可使用单细胞图神经网络 (如 GraphST)
import scipy.sparse as sp

# 提取空间邻接矩阵
spatial_connectivities = adata.obsp["spatial_connectivities"]

# 对基因表达矩阵进行空间平滑
X_smooth = spatial_connectivities.dot(adata.X)
adata.obsm["X_spatial_smooth"] = X_smooth.toarray() if sp.issparse(X_smooth) else X_smooth

# 基于平滑后的特征重新聚类，得到的就是空间结构域 (Spatial Domains)
sc.pp.neighbors(adata, use_rep="X_spatial_smooth", key_added="spatial_domain_neighbors")
sc.tl.leiden(adata, neighbors_key="spatial_domain_neighbors", key_added="spatial_domain")

# 可视化空间结构域
sq.pl.spatial_scatter(adata, color="spatial_domain", size=10, shape=None)

import celltypist
from celltypist import models

# ---------------------------------------------------------
# 4.1 使用自动注释模型
# ---------------------------------------------------------
# 下载或加载一个标准参考模型（例如免疫细胞、组织特异性模型）
# 推荐输入未对数标准化的原始计数数据给 CellTypist，此处克隆一个 adata_raw
adata_raw = adata.raw.to_adata() if adata.raw is not None else adata.copy()

# 预测细胞类型
predictions = celltypist.annotate(adata_raw, model='Immune_All_Low.pkl', majority_voting=True)
adata.obs['cell_type'] = predictions.predicted_labels['majority_voting'].values

# 可视化注释结果
sq.pl.spatial_scatter(adata, color="cell_type", size=10)

import liana as ln

# ---------------------------------------------------------
# 5.1 空间限制的细胞通讯分析 (Spatial Cell-Cell Communication)
# ---------------------------------------------------------
# liana 的 spatial_neighbors 允许将受体-配体得分限制在真实物理邻近的细胞对中
# 确保 adata.obs['cell_type'] 已经存在

# 运行 LIANA 空间通讯分析 (以人类为例，使用默认 Consensus 数据库)
ln.mt.bivariate_spatial(
    adata,
    cluster_key='cell_type',
    layer='logged', # 指向对数过后的表达数据层
    connectivity_key='spatial_connectivities',
    n_perms=100,
    resource_name='consensus'
)

# 查看显著的空间细胞通讯对
df_comm = adata.uns['liana_res']
print(df_comm.sort_values('pvalue').head())
