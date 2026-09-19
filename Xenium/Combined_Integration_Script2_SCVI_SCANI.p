adata_concat = ad.concat([sn, adata_concat], join='inner', index_unique=None)
print(adata_concat)
print(adata_concat.obs['tech'].value_counts())
print(adata_concat.obs['annotation_final_level1'].value_counts())
adata_concat.write('/home/bcd/revision_nature/integration_new_atlas/integration_combined/xenium_cosmx_sn_prescvi.h5ad')

import gc
import os
from pathlib import Path

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import scvi
import torch
from scipy.sparse import csr_matrix, issparse, vstack
from sklearn.neighbors import NearestNeighbors

# ==========================================
# 0. 全局环境与路径配置
# ==========================================
os.environ["CUDA_VISIBLE_DEVICES"] = "0"
torch.set_float32_matmul_precision("high")
sc.settings.verbosity = 2

# 路径设置
work_dir = Path("/home/bcd/revision_nature/integration_new_atlas")
work_dir.mkdir(parents=True, exist_ok=True)
sc.settings.figdir = str(work_dir / "figures")

input_h5ad = work_dir / "xenium_cosmx_sn_prescvi.h5ad"
scvi_model_dir = work_dir / "models/scvi_model"
scanvi_model_dir = work_dir / "models/scanvi_model"

# ==========================================
# 1. 读取数据与 scVI 批次校正训练
# ==========================================
print(">>> 读取待整合数据...")
adata = sc.read_h5ad(input_h5ad)

# 确保必要的图层与注释字段类型规范
if "counts" not in adata.layers:
    adata.layers["counts"] = adata.X.copy()

# 配置 scVI 观测变量与协变量
scvi.model.SCVI.setup_anndata(
    adata,
    layer="counts",
    batch_key="tech",
    categorical_covariate_keys=["proj", "orig_ident"],
    continuous_covariate_keys=["nCount_RNA", "percent_mt"],
)

# Initialize and train the SCVI model
vae = scvi.model.SCVI(
    adata,
    n_layers=2,
    n_latent=30,
    gene_likelihood="nb",
    dropout_rate=0.1,
)
vae.train(
    max_epochs=1000,
    plan_kwargs={"lr": 0.001},
    early_stopping=True,
    early_stopping_patience=20,
    batch_size=2048,
)
# Save the model with a unique name for each HVG count
vae.save(scvi_model_dir, overwrite=True)

# 提取潜空间表征
adata.obsm["X_scVI"] = vae.get_latent_representation()

# ==========================================
# 2. scANVI 半监督标签转移与聚类
# ==========================================
print(">>> 构建并训练半监督 scANVI 模型...")
scanvi_model = scvi.model.SCANVI.from_scvi_model(
    vae,
    labels_key="annotation_final_level1",
    unlabeled_category="Unknown",
)
scanvi_model.train(
    max_epochs=50,
    plan_kwargs={"lr": 0.001},
    early_stopping=True,
    early_stopping_patience=15,
    n_samples_per_label=100,
    batch_size=512,
)
scanvi_model.save(scanvi_model_dir, overwrite=True)

# 预测空间细胞类别并提取解耦潜空间
adata.obs["C_scANVI"] = scanvi_model.predict(adata)
adata.obsm["X_scANVI"] = scanvi_model.get_latent_representation(adata)

# 基于 scANVI 潜空间重构近邻图并降维
sc.pp.neighbors(adata, use_rep="X_scANVI")
sc.tl.umap(adata)
sc.tl.leiden(adata, resolution=1.0, key_added="leiden_postscanvi")

# 绘制初筛 UMAP
sc.pl.umap(adata, color=["tech", "C_scANVI", "leiden_postscanvi"], save="_scanvi_summary.png")

# 保存整合后对象
adata.write_h5ad(work_dir / "atlas_integrated_scanvi.h5ad")

# ==========================================
# 3. 潜空间 kNN 反距离加权表达补全（高效分块）
# ==========================================
print(">>> 开始潜空间 kNN 反距离加权表达补全...")

# 区分参考细胞 (snRNA/scRNA) 与空间切片细胞 (CosMx/Xenium)
ref_mask = (adata.obs["tech"] == "SN_SEQ").to_numpy()
spatial_mask = ~ref_mask

ref_indices = np.where(ref_mask)[0]
spatial_indices = np.where(spatial_mask)[0]

# 在潜空间构建参考细胞近邻树
nn = NearestNeighbors(n_neighbors=15, metric="euclidean", n_jobs=-1)
nn.fit(adata.obsm["X_scANVI"][ref_mask])

# 提取参考细胞的表达矩阵（保持稀疏或稠密格式，避免 .to_df() 造成内存激增）
ref_X = adata[ref_mask].layers["counts"]
if issparse(ref_X):
    ref_X = ref_X.tocsr()

n_spatial = len(spatial_indices)
chunk_size = 50000  # 每次处理 5 万个细胞，兼顾速度与内存
imputed_chunks = []
epsilon = 1e-6
sparsity_cutoff = 0.01  # 低表达背景截断阈值

for start_idx in range(0, n_spatial, chunk_size):
    end_idx = min(start_idx + chunk_size, n_spatial)
    batch_spatial_idx = spatial_indices[start_idx:end_idx]

    # 查询当前分块的潜空间近邻
    batch_latent = adata.obsm["X_scANVI"][batch_spatial_idx]
    distances, neighbor_idx = nn.kneighbors(batch_latent)

    # 计算反距离权重：W = 1 / (d + eps)^2，并做行归一化
    weights = (distances + epsilon) ** -2.0
    weights /= weights.sum(axis=1, keepdims=True)

    # 矢量化批量插补：X_imputed = Sum_k ( weight_k * ref_X[neighbor_k] )
    n_batch = end_idx - start_idx
    batch_imputed = np.zeros((n_batch, adata.n_vars), dtype=np.float32)

    for k in range(15):
        k_ref_cell_idx = neighbor_idx[:, k]
        k_weights = weights[:, k : k + 1]

        sub_expr = ref_X[k_ref_cell_idx]
        if issparse(sub_expr):
            sub_expr = sub_expr.toarray()

        batch_imputed += sub_expr * k_weights

    # 截断噪声并转为稀疏矩阵节省内存
    batch_imputed[batch_imputed < sparsity_cutoff] = 0.0
    imputed_chunks.append(csr_matrix(batch_imputed, dtype=np.float32))

    print(f"  已完成空间细胞补全: {end_idx:,} / {n_spatial:,}")
    gc.collect()

# 拼接所有补全的分块矩阵
final_imputed_matrix = vstack(imputed_chunks)
print(f"插补完成，矩阵规模: {final_imputed_matrix.shape}")

# ==========================================
# 4. 组装空间子集对象并输出验证
# ==========================================
adata_spatial = adata[spatial_mask].copy()
adata_spatial.layers["scanvi_imputed"] = final_imputed_matrix
adata_spatial.X = adata_spatial.layers["scanvi_imputed"]

# 导出最终的空间插补数据
output_final_h5ad = work_dir / "spatial_atlas_imputed.h5ad"
adata_spatial.write_h5ad(output_final_h5ad)
print(f">>> 成功导出插补对象至: {output_final_h5ad}")

# 绘制关键 Marker 验证插补质量
check_markers = ["LRP2", "UMOD", "SLC12A3", "EMCN", "NPHS2", "HAVCR1"]
available_markers = [g for g in check_markers if g in adata_spatial.var_names]

if available_markers:
    sc.pl.umap(
        adata_spatial,
        color=available_markers,
        color_map="coolwarm",
        ncols=3,
        save="_imputed_markers_validation.png",
    )
    print(">>> 验证图表已保存至 figures 目录。")
