conda activate
# -*- coding: utf-8 -*-
"""
Created on Sun Jun  7 22:43:11 2026

@author: Jing
"""

import spatialdata as sd
import spatialdata_io as sdio
import squidpy as sq
import scanpy as sc
import anndata as ad
import numpy as np
import pandas as pd

# ---------------------------------------------------------
# 1.1 读取 Xenium 数据
# ---------------------------------------------------------
# 假设你的当前目录就是 Xenium 的输出目录
xenium_dir = "." 
sdata = sdio.xenium(xenium_dir)
print(sdata)

# 1.2 提取表达矩阵与预处理 (Spatial-preprocessing)
# ---------------------------------------------------------
# 从 SpatialData 对象中提取 AnnData (通常存储在 sdata.tables["table"])
adata = sdata.tables["table"]

# 传统单细胞 QC
adata.var_names_make_unique()
sc.pp.filter_cells(adata, min_counts=10)

# 空间转录组特有的标准化：因为 Xenium 是靶向定量（Targeted），
# 除非控制探针数量，通常使用简单的 Total Count 标准化或不标准化（对于某些空间算法）
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)

# 降维与聚类（为后续步骤做准备）
sc.pp.pca(adata)
sc.pp.neighbors(adata)
sc.tl.leiden(adata, resolution=0.5)
sc.tl.umap(adata)

sq.gr.spatial_neighbors(adata, coord_type="generic", delaunay=True)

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





















