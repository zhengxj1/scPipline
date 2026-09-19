import gc
import os
from pathlib import Path
import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
import squidpy as sq

# ==========================================
# 0. 路径与参数配置
# ==========================================
input_h5ad = "/home/bcd/revision_nature/imputation_new_atlas/xenium_cosmx_sn_imputed.h5ad"
output_dir = Path("/home/bcd/revision_nature/neighbors_neighborhood/neighbor_histograms_v2")
output_h5ad = "/home/bcd/revision_nature/neighbors_neighborhood/xenium_cosmx_imputed_neighbored.h5ad"
output_dir.mkdir(parents=True, exist_ok=True)

# 待测试的空间物理半径（微米）
radii = [20, 40, 60, 80, 200]

# 平台与坐标系参数映射：(空间坐标键名, 物理尺度转换因子: um / 坐标单位)
# CosMx 像素为 0.12 um/pixel，计算半径需转换为像素半径: radius_um / 0.12
# Xenium 默认坐标已为微米 (um)，转换因子为 1.0
tech_configs = {
    "CosMx": {"spatial_key": "spatial_fov", "scale_factor": 0.12},
    "Xenium": {"spatial_key": "spatial", "scale_factor": 1.0},
}

# ==========================================
# 1. 加载数据与初始化
# ==========================================
print(f">>> 加载数据: {input_h5ad}")
adata = sc.read_h5ad(input_h5ad)
n_cells = adata.n_obs

# 记录样本分组信息
sample_col = "orig_ident"
samples = adata.obs[sample_col].unique()

# ==========================================
# 2. 多尺度空间邻居图计算与统计
# ==========================================
for r_um in radii:
    print(f"\n========== 开始计算 {r_um} µm 邻域 ==========")
    key_name = f"{r_um}_micron"
    n_neighbor_col = f"n_neighbors_{r_um}um"

    # 初始化全量稀疏图与邻居计数数组（保持与原 adata 细胞索引完全一致）
    adata.obs[n_neighbor_col] = 0
    connectivities_list = []
    distances_list = []

    # 按样本独立切片计算局部近邻，防止样本间出现 cross-sample 连边
    for sample_id in samples:
        # 获取当前样本细胞在总矩阵中的行掩码
        sample_mask = (adata.obs[sample_col] == sample_id).to_numpy()
        sample_tech = adata.obs.loc[sample_mask, "tech"].iloc[0]

        config = tech_configs.get(sample_tech, {"spatial_key": "spatial", "scale_factor": 1.0})
        actual_radius = r_um / config["scale_factor"]
        spatial_key = config["spatial_key"]

        # 提取单个样本视图进行空间近邻图计算
        sub_adata = adata[sample_mask].copy()

        sq.gr.spatial_neighbors(
            sub_adata,
            radius=actual_radius,
            coord_type="generic",
            spatial_key=spatial_key,
            key_added=key_name,
        )

        # 提取连接矩阵并统计邻居数（行非零元或行求和）
        conn = sub_adata.obsp[f"{key_name}_connectivities"]
        dist = sub_adata.obsp[f"{key_name}_distances"]

        neighbor_counts = np.asarray(conn.sum(axis=1)).flatten()
        adata.obs.loc[sample_mask, n_neighbor_col] = neighbor_counts

        # 绘制该样本的邻居分布直方图
        max_bin = int(max(np.percentile(neighbor_counts, 99) * 1.2, 20))
        plt.figure(figsize=(5, 4))
        plt.hist(neighbor_counts, bins=np.linspace(0, max_bin, min(max_bin + 1, 50)), color="#3470a3", edgecolor="white")
        plt.title(f"{sample_id} ({sample_tech}) - {r_um} µm")
        plt.xlabel("Number of neighbors")
        plt.ylabel("Frequency")
        plt.tight_layout()

        plot_path = output_dir / f"neighbors_{sample_id}_{sample_tech}_{r_um}um.png"
        plt.savefig(plot_path, dpi=200)
        plt.close()

        print(f"  样本 {sample_id} ({sample_tech}): 平均邻居数 = {neighbor_counts.mean():.1f}")

    print(f"\n{r_um} µm 邻居全局统计描述:")
    print(adata.obs[n_neighbor_col].describe())

# ==========================================
# 3. 保存最终带有邻居元数据的对象
# ==========================================
print(f"\n>>> 保存最终结果至: {output_h5ad}")
# 仅保存一次，避免每个半径都写入几 GB 文件导致 IO 瓶颈
adata.write_h5ad(output_h5ad)
print(">>> 全部多尺度邻域计算完成！")
