# -*- coding: utf-8 -*-
"""
Created on Sun May 24 22:14:12 2026

@author: Jing
"""

import scanpy as sc
import pandas as pd
import numpy as np
import anndata as ad
import scanorama
import os
# 1. 明确声明你的 34 个黄金谱系决定性 Marker 列表 (完全剔除 Vimentin 等易渗漏广谱拉力及功能抗体)
lineage_markers = [
    "Pan-Cytokeratin", "EpCAM", "E-cadherin", "Keratin 5", "Keratin 14", "Keratin 8/18",  # 上皮/肿瘤
    "CD31", "CD34", "Podoplanin",                                                      # 内皮
    "SMA",                                                                             # 间质/成纤维
    "CD45",                                                                            # 全白细胞
    "CD3e", "CD4", "CD8", "FOXP3",                                                     # T细胞
    "CD20", "CD79a", "CD21", "CD38",                                                   # B细胞/浆细胞
    "CD68", "CD163", "CD206", "CD14", "CD11b", "MPO", "CD66",                          # 髓系细胞
    "CD11c", "HLA-DR", "CD209"                                                        # 树突/提呈                                                                   # NK细胞
]


# 1. 读取矩阵 (注意：mtx 读进来通常需要转置，因为 R 和 Python 的维度习惯相反)
adata = sc.read_mtx("counts.mtx").T
adata = ad.read_mtx("counts.mtx").T# 2. 载入基因名和细胞名
genes = pd.read_csv("genes.csv", header=None)[0].values
cells = pd.read_csv("cells.csv", header=None)[0].values
adata.var_names = genes
adata.obs_names = cells
# 3. 载入之前在 R 里做好的元数据 (这一步最关键，保留你的样本分组信息)
metadata = pd.read_csv("metadata.csv", index_col=0)
# 确保元数据和矩阵的细胞顺序完全一致
adata.obs = metadata.loc[adata.obs_names].copy()
# 4. 验证数据是否真的是原始整数 (确保没有 log 和 normalize)
print(f"检查数据完整性: 最大值 {adata.X.max()}, 细胞数 {adata.n_obs}")
# 5. 备份原始 counts 层，准备开始 Scrublet 流程
adata.layers["counts"] = adata.X.copy()
os.makedirs("1-DataPre",exist_ok=True)
adata.write('./1-DataPre/adata_raw.h5ad')
adata=sc.read('./1-DataPre/adata_raw.h5ad')

# 2. 检查并确保这些 Marker 100% 存在于你的 adata.var_names 中
lineage_markers = [m for m in lineage_markers if m in adata.var_names]
print(f"参与计算的谱系 Marker 数量: {len(lineage_markers)}")


adata.X = np.arcsinh(adata.X / 5.0)
sc.pp.scale(adata)

adata.var['highly_variable'] = False
adata.var.loc[lineage_markers, 'highly_variable'] = True
adata.layers["scaled"] = adata.X.toarray()
adata_hvg = adata[:, adata.var.highly_variable].copy()
adata_hvg.write('./1-DataPre/adata_hvg.h5ad')
adata_hvg=sc.read('./1-DataPre/adata_hvg.h5ad')

sc.tl.pca(adata_hvg, svd_solver='arpack')
batch_key = ["orig.ident"]
def run_harmony(adata, batch_key, n_neighbors=15, n_pcs=30):
    sc.external.pp.harmony_integrate(adata,key=batch_key)
    sc.pp.neighbors(adata, n_neighbors=n_neighbors,n_pcs=n_pcs,use_rep='X_pca_harmony')
    sc.tl.umap(adata)
    return adata

adata_hvg = run_harmony(adata_hvg, batch_key=batch_key)
sc.pl.umap(adata_hvg,color=['orig.ident'])

adata_hvg.write('./1-DataPre/intergrate/adata_harmony_hvg.h5ad')
adata_hvg=sc.read('./1-DataPre/intergrate/adata_harmony_hvg.h5ad')

adata.obsm['X_pca_harmony'] = adata_hvg.obsm['X_pca_harmony'].copy()
adata.obsm['X_umap_harmony'] = adata_hvg.obsm['X_umap'].copy()

sc.pl.embedding(adata, basis='X_umap_harmony', color=['orig.ident'], title='Harmony Integration')
sc.pp.neighbors(adata, use_rep="X_pca_harmony", n_neighbors=50)

sc.tl.umap(adata) # min_dist 较小时，群内部会更紧凑
sc.pl.umap(adata) 
sc.tl.leiden(adata, resolution=0.1)




adata.obsm['X_umap'] = adata.obsm['X_umap_harmony']
sc.pl.umap(adata, color = ['leiden_harmony_0.1'],save="_celltypes.pdf",title="Celltypes")
adata.obs["leiden"] = adata.obs["leiden_harmony_0.1"].copy()
sc.tl.rank_genes_groups(adata, "leiden", mask_var="highly_variable", method="t-test")
sc.pl.rank_genes_groups(adata, n_genes=25, sharey=False)
pd.DataFrame(adata.uns["rank_genes_groups"]["names"]).head(5)
pd.DataFrame(adata.uns["rank_genes_groups"]["names"]).head(20)
qc_summary = adata.obs.groupby('leiden_harmony_0.1')[['pct_counts_mt', 'n_genes_by_counts']].mean()
print(qc_summary)







# ====================================================================
# 3. 核心步骤：按照样本/TMA孔位 (orig.ident) 将巨大 adata 拆分为独立的单样本列表
# ====================================================================
print("正在执行 adata 多样本按 orig.ident 分层拆分...")
sample_ids = adata.obs['orig.ident'].unique()

# 建立切片列表容器
adata_list = []
for sample in sample_ids:
    # 提取单样本子集 (使用 .copy() 强行断开内存指针，防止残留历史降维缓存)
    sample_adata = adata[adata.obs['orig.ident'] == sample].copy()
    
    # 3.1 顶刊标准的 Arcsinh (Cofactor = 5) 归一化拉平
    # 空间蛋白组学在 Python 端通常不采用传统的 log1p，而是用标准的反双曲正弦变换稳定方差
    sc.pp.normalize_total(sample_adata, target_sum=None) # 保持细胞内相对密度
    sample_adata.X = np.arcsinh(sample_adata.X / 5.0)
    
    # 3.2 强制将谱系 Marker 锁定为高变特征（HGV），确保降维不被 Ki67 等状态基因拉偏
    sample_adata.var['highly_variable'] = False
    sample_adata.var.loc[lineage_markers, 'highly_variable'] = True
    
    adata_list.append(sample_adata)

print(f"成功拆分出 {len(adata_list)} 个独立的 TMA 孔位样本。")

# 将整合校正后的各个子 adata 重新无缝缝合（Concatenate）回一个巨大的全局大 adata
adata_integrated = ad.concat(adata_list, join='outer', label='batch', index_unique=None)
adata_integrated.X = np.asarray(adata_integrated.X)
adata_integrated.var['highly_variable'] = False
adata_integrated.var.loc[lineage_markers, 'highly_variable'] = True
sc.tl.pca(
    adata_integrated, 
    n_comps=15, 
    use_highly_variable=True, # 💡 [关键] 强制降维计算只看你的 31 个谱系 Marker
    svd_solver='arpack'       # 💡 [关键] 对应 R 的 approx=FALSE，对小规模 Marker 进行高精度奇异值分解
)
harmony_integrate(
    adata_integrated, 
    key='orig.ident',         # 💡 按你的样本/TMA孔位标签进行批次对齐
    basis='X_pca', 
    adjusted_basis='X_pca_harmony', 
    max_iter=20
)
sc.pp.neighbors(adata_integrated, n_neighbors=15, use_rep='X_pca_harmony')

# 7.2 生成消减了技术噪声和孔位批次、完全反映真实生物学距离的二维 UMAP 图
sc.tl.umap(adata_integrated)

# 7.3 【分群策略优化】：使用 Leiden 算法对细胞进行精准切分
# 💡 再次强调：251万超大体量空间蛋白数据最忌讳 resolution 开得过低（如0.1）。
# 推荐设定为 0.6。只有分辨率足够细，你的免疫亚群（如 FOXP3+ Treg）才能独立成群，Marker 气泡图断点才会清晰！
sc.tl.leiden(adata_integrated, resolution=0.6, key_added='leiden_clusters')
#harmony
adata.var['highly_variable'] = adata.var_names.isin(lineage_markers)
adata_hvg = adata[:, adata.var.highly_variable].copy()
def run_harmony(adata, batch_key, n_neighbors=15, n_pcs=15):
    sc.external.pp.harmony_integrate(adata,key=batch_key)
    sc.pp.neighbors(adata, n_neighbors=n_neighbors,n_pcs=n_pcs,use_rep='X_pca_harmony')
    sc.tl.umap(adata)
    return adata

batch_key = ["orig.ident"]
adata_hvg = run_harmony(adata_integrated, batch_key=batch_key)
sc.pl.umap(adata_hvg,color=['orig.ident', 'Platform'])
adata.obsm['X_pca_harmony'] = adata_hvg.obsm['X_pca_harmony'].copy()
adata.obsm['X_umap_harmony'] = adata_hvg.obsm['X_umap'].copy()
# 查看 Harmony 的结果
sc.pl.embedding(adata, basis='X_umap_harmony', color=['orig.ident', 'batch1', 'batch2'], title='Harmony Integration')





































# ====================================================================
# 4. 【顶刊大体量核心】：调用 Scanorama 算法进行多样本图层大规模高速线性整合
# ====================================================================
print("开始跑 Scanorama 多样本原位批次消除算法...")
# scanorama.integrate 能够高保真对齐各孔位细胞大类，同时绝不修改原始蛋白 counts 的物理真值
adata_list_subset = [adata[:, lineage_markers].copy() for adata in adata_list]
integrated_embeddings = scanorama.integrate_scanpy(adata_list_subset, dimred=15) 
# 跑完之后，把得到的降维坐标 (X_scanorama) 塞回到原本包含 60 个蛋白的完整 adata_list 中
for i, adata in enumerate(adata_list):
    adata.obsm['X_scanorama'] = integrated_embeddings[i].obsm['X_scanorama']

# 将整合校正后的各个子 adata 重新无缝缝合（Concatenate）回一个巨大的全局大 adata
adata_integrated = ad.concat(adata_list, join='outer', label='batch', index_unique=None)
# 强制将校正后的低维特征槽位（类似于 Seurat的 integrated.rpca 槽位）写入全局对象
# Scanorama 默认计算 15 维的核心无噪物理重组空间
adata_integrated.obsm['X_scanorama'] = np.vstack(integrated_embeddings)
print("Scanorama 批次层级整合完成。")


# ====================================================================
# 5. 顺畅进入下游无监督精细分群与降维可视化
# ====================================================================
print("正在构建高级邻接图网络并运行 UMAP...")
# 5.1 使用整合后的 X_scanorama 空间计算单细胞的 K-近邻图 (KNN Graph)
sc.pp.neighbors(adata_integrated, n_neighbors=15, use_rep='X_scanorama')

# 5.2 生成美观、完全消减了批次效应的二维 UMAP 拓扑图
sc.tl.umap(adata_integrated)

# 5.3 【核心策略调优】：使用 Leiden 图论聚类算法切分表型
# 💡 注意：将 resolution 设定为 0.6。空间蛋白数据最忌讳 resolution 开得过低（如0.1）。
# 只有切分得足够细，你的免疫亚群（如Treg、浆细胞）才能浮出水面，Marker 泡泡图才能断得极其干净！
sc.tl.leiden(adata_integrated, resolution=0.6, key_added='leiden_clusters')


# ====================================================================
# 6. 保存并输出顶刊标准的专业学术可视化图表
# ====================================================================
print("正在导出高清晰度结果图表...")
# 设置全局扫描图的做图分辨率
sc.settings.set_figure_params(dpi=300, facecolor='white', frameon=False)

# 6.1 绘制全局分群 UMAP 散点图
sc.pl.umap(adata_integrated, color=['leiden_clusters', 'orig.ident'], 
           legend_loc='on data', show=False)
import matplotlib.pyplot as plt
plt.savefig("./umap_integrated_perfect.pdf", bbox_inches='tight')
plt.close()

# 6.2 绘制完全拉平伪色的、极具生物学震撼力的精细分群 Marker 矩阵气泡图 (Matrixplot / Dotplot)
sc.pl.matrixplot(adata_integrated, var_names=lineage_markers, groupby='leiden_clusters',
                 vmax=2.5, vmin=0, cmap='bwr', standard_scale='var', show=False)
plt.savefig("./matrixplot_perfect_markers.pdf", bbox_inches='tight')
plt.close()

# 保存这珍贵的完全体高质量 H5AD 对象，随时可以对接后期的空间距离统计
adata_integrated.write_h5ad("adata_harmony_scanorama_perfect.h5ad")
print("🎉 全流程复现圆满成功！所有结果已安全导出。")
