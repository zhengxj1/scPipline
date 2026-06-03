# -*- coding: utf-8 -*-
"""
Created on Tue Jun  2 20:49:53 2026

@author: Jing
"""

import os
import warnings
import numpy as np
import pandas as pd
import scanpy as sc
import anndata as ad
import seaborn as sns
import matplotlib.pyplot as plt
import scipy.stats as stats
import pytometry as pm
import scanpy.external as sce
from joblib import parallel_backend
from sklearn.metrics import adjusted_rand_score
import scipy.sparse as sparse

warnings.filterwarnings('ignore')
sc.set_figure_params(scanpy=True, dpi=80, dpi_save=400)

# 确保 cell_ID 唯一并作为索引
if 'cell_ID' in adata.obs.columns:
    adata.obs.index = adata.obs['cell_ID'].astype(str)
else:
    adata.obs['cell_ID'] = adata.obs.index.astype(str)

# 备份最原始的完整对象
adata_full = adata.copy()

lineage_markers = [
    "Pan-Cytokeratin", "EpCAM", "E-cadherin","Keratin 8/18", "CD56",
    "CD31", "CD34", "Podoplanin", "SMA", "CD45", "CD3e", "CD4", "CD8", "FOXP3", 
    "CD20", "CD79a", "CD21", "CD38", "CD68", "CD163", "CD206", "CD14", "CD11b", 
    "MPO", "CD66", "CD11c", "HLA-DR", "CD209"
]
adata_lineage = adata_full[:, adata_full.var_names.isin(lineage_markers)].copy()
# 2. 严格按 sample（TMA批次）切分并进行双重标准化
samples = adata_lineage.obs['orig.ident'].unique()
adata_list = []

print("正在对 250 万细胞进行全量双重标准化...")
for s in samples:
    sub_ad = adata_lineage[adata_lineage.obs['orig.ident'] == s].copy()
    # 步骤 A: 经典反双曲正弦归一化
    pm.tl.normalize_arcsinh(sub_ad, cofactor=150, inplace=True)
    # 步骤 B: 标志物维度的 scale
    sc.pp.scale(sub_ad)
    # 步骤 C: 严格还原原代码：沿着 axis=1 对每个细胞内部的所有蛋白进行 zscore
    sub_ad.X = stats.zscore(sub_ad.X, axis=1)
    adata_list.append(sub_ad)

# 重新纵向拼接
adata_lineage = adata_list[0].concatenate(adata_list[1:], join='outer')
print("全量数据标准化完成。Shape:", adata_lineage.shape)


# 主成分降维
sc.tl.pca(adata_lineage, n_comps=15)

# 开启全核心并发运行 Harmony 去除 TMA 批次效应
print("开始全量 Harmony 整合（去批次）...")
with parallel_backend('threading', n_jobs=-1):
    sc.external.pp.harmony_integrate(adata_lineage, key='sample', max_iter_harmony=40)

# 严格保留未校正的 PCA，并用校正后的坐标覆盖 X_pca
adata_lineage.obsm['X_pca_d'] = adata_lineage.obsm['X_pca'].copy()
adata_lineage.obsm['X_pca'] = adata_lineage.obsm['X_pca_harmony'].copy()

if 'cell_ID' in adata_lineage.obs.columns:
    adata_lineage.obs = adata_lineage.obs.rename(columns={'cell_ID': 'cell_ID_col'})

adata_lineage.obs.index.name = None
for col in adata_lineage.obs.columns:
    if adata_lineage.obs[col].dtype == 'object':
        adata_lineage.obs[col] = adata_lineage.obs[col].astype(str)

# 4. 确保保存的文件夹确实存在（1-DataPre 文件夹）
os.makedirs('./1-DataPre', exist_ok=True)
import anndata as ad
ad.settings.allow_write_nullable_strings = True
adata_lineage.write('./1-DataPre/adata_lineage.h5ad')
adata_lineage=sc.read('./1-DataPre/adata_lineage.h5ad')

import phenograph
def calc_cluster_characteristics(k, PCA):
    results = pd.Series(dtype='float64')
    results['k'] = k
    # 核心修改：指定使用 hnsw 算法（如果报错，请先在环境里 pip install hnswlib）
    # 如果 phenograph 版本不支持此参数，它会自动降级，但新版全面支持高效近邻库
    results['communities'], results['graph'], results['Q'] = phenograph.cluster(
        PCA, 
        k=k, 
        neighbor_algo='hnsw', # 强行使用近似最近邻图，瞬间完成
        n_jobs=-1
    )
    results['components'], _ = sparse.csgraph.connected_components(results['graph'], directed=False)
    return results

print("开始在大规模数据集上探索鲁棒 k 值...")
ks = np.arange(15, 61, 15)  # 250万数据下步长设大（如15, 30, 45, 60）以保证内存安全
with parallel_backend('threading', n_jobs=-1):
    cluster_chars_list = [calc_cluster_characteristics(k, adata_lineage.obsm['X_pca']) for k in ks]
    
cluster_characteristics = pd.concat(cluster_chars_list, axis=1).transpose()


 
# 计算 调整兰德系数 (ARI) 矩阵
n = len(ks)
Rand_indices = pd.DataFrame(np.zeros((n, n)), index=ks, columns=ks)
Rand_indices.index.name = 'k1'
Rand_indices.columns.name = 'k2'

for i in range(n):
    for j in range(n):
        Rand_indices.iloc[i, j] = adjusted_rand_score(
            cluster_characteristics['communities'][i], 
            cluster_characteristics['communities'][j]
        )

# 绘制并保存最优参数热图
plt.figure(figsize=(6, 6))
sns.heatmap(Rand_indices, cmap='coolwarm', square=True, vmin=0, vmax=1).invert_yaxis()
plt.title('Adjusted Rand Score (Lineage)')
plt.savefig('Lineage_k_optimization.svg')

print("执行正式全量系谱聚类 (PhenoGraph)...")
# 严格遵循原作者：基于 leiden 算法变体，分辨率0.2
sce.tl.phenograph(adata_lineage, clustering_algo='leiden', resolution_parameter=0.2, n_jobs=-1, k=15)

# 清理超大图邻接矩阵以释放内存
if 'pheno_jaccard_ig' in adata_lineage.obsp:
    del adata_lineage.obsp['pheno_jaccard_ig']

# 建立用于可视化的二维 UMAP（用未校正的 X_pca_d 观察初始空间结构）
print("生成大图近邻与 UMAP 可视化...")
sc.pp.neighbors(adata_lineage, n_neighbors=15, n_pcs=10, use_rep='X_pca_d')
sc.tl.umap(adata_lineage)

# 渲染保存大类聚类图
sc.pl.umap(adata_lineage, color=['pheno_leiden'],  title=["Phenograph Clusters"], save='_Lineage_Clusters.svg')

sc.pl.matrixplot(
    adata_lineage, 
    var_names=lineage_markers, 
    groupby='pheno_leiden', 
    cmap="coolwarm", 
    standard_scale='var', 
    swap_axes=True,
    save='_TMA_31markers_coarse_check.svg'
)

sc.tl.rank_genes_groups(adata_lineage, groupby='pheno_leiden', method='t-test')
result_df_full = pd.DataFrame(adata_lineage.uns['rank_genes_groups']['names']).head(10)
result_df_full.to_csv('./1-DataPre/cluster_markers_top10.csv')


CT_1_mapping = {
    0: 'Tumour',         # Pan-Cytokeratin+ / EpCAM+
    1: 'Stroma',         # SMA+ / Vimentin+
    2: 'CD4_cells',      # CD3e+ / CD4+
    3: 'CD8_cells',      # CD3e+ / CD8+
    4: 'B_cells',        # CD20+ 
    5: 'Macrophage',     # CD68+ / CD14+
    6: 'Vessels'         # CD31+ / CD34+
}

adata_lineage.obs['CT_1'] = adata_lineage.obs['pheno_leiden'].map(CT_1_mapping).astype('category')

# 将大类标签和 UMAP 坐标安全合入完整大表中
adata_full.obs['CT_1'] = adata_lineage.obs['CT_1']
adata_full.obsm['X_umap_lineage'] = adata_lineage.obsm['X_umap']

print("开始进行 T 细胞全量二级细分...")
# 1. 捞出所有被归为 T 细胞的完整通道切片
adata_t = adata_full[adata_full.obs['CT_1'].isin(['CD4_cells', 'CD8_cells'])].copy()

# 2. 精准圈定 T 细胞功能谱系标志物
t_markers = ['CD3e', 'CD4', 'CD8', 'FOXP3', 'PD-1', 'Granzyme B', 'Ki67', 'ICOS', 'LAG3', 'TCF-1', 'TOX', 'CD45RO']
adata_t = adata_t[:, adata_t.var_names.isin(t_markers)].copy()

# 3. 子群内独立重新双重归一化与去批次
t_samples = adata_t.obs['sample'].unique()
t_list = []
for s in t_samples:
    sub_t = adata_t[adata_t.obs['sample'] == s].copy()
    pm.tl.normalize_arcsinh(sub_t, cofactor=150, inplace=True)
    sc.pp.scale(sub_t)
    sub_t.X = stats.zscore(sub_t.X, axis=1)
    t_list.append(sub_t)

adata_t = t_list[0].concatenate(t_list[1:], join='outer')

sc.tl.pca(adata_t, n_comps=10)
with parallel_backend('threading', n_jobs=-1):
    sc.external.pp.harmony_integrate(adata_t, key='sample', max_iter_harmony=40)
adata_t.obsm['X_pca_d'] = adata_t.obsm['X_pca'].copy()
adata_t.obsm['X_pca'] = adata_t.obsm['X_pca_harmony'].copy()

# 4. 运行高分辨率 PhenoGraph 细分
sce.tl.phenograph(adata_t, clustering_algo='leiden', resolution_parameter=0.1, n_jobs=-1, k=30)

# 检查 T 细胞亚群热图
sc.pl.matrixplot(adata_t, var_names=t_markers, groupby='pheno_leiden', cmap="coolwarm", standard_scale='var', save='_T_sub_matrix.svg')

T_types = {
    0: 'Treg',            # FOXP3+ CD4+
    1: 'Exhausted_CD8',   # PD-1+ LAG3+ CD8+
    2: 'Cytotoxic_CD8',   # Granzyme B+ CD8+
    3: 'Helper_CD4',      # CD4+
    4: 'Proliferating_T'  # Ki67+
}
adata_t.obs['CD4_CD8_types'] = adata_t.obs['pheno_leiden'].map(T_types).astype('category')

# 将子群标签合并回全量总表
adata_full.obs = pd.merge(adata_full.obs, adata_t.obs[['cell_ID', 'CD4_CD8_types']], on='cell_ID', how='left')

def phenotype_mac(adata_mac):
    # 将矩阵转换为 DataFrame 以应用分位数算子
    count_df = adata_mac.to_df()
    
    # 初始化亚型列
    adata_mac.obs['mac_types'] = np.nan
    
    # 严格按你当前数据持有的标志物分位数定义逻辑条件
    # CD11c 极高判定为树突状细胞 DCs
    dc_cond = (count_df['CD11c'] >= count_df['CD11c'].quantile(0.75))
    
    # CD68 高表达下，依靠 CD163/CD206 判定为 M2 型；依靠 iNOS 判定为 M1 型
    m2_cond = (count_df['CD68'] >= count_df['CD68'].quantile(0.40)) & \
              ((count_df['CD163'] >= count_df['CD163'].quantile(0.50)) | (count_df['CD206'] >= count_df['CD206'].quantile(0.50))) & (~dc_cond)
              
    m1_cond = (count_df['CD68'] >= count_df['CD68'].quantile(0.40)) & \
              (count_df['iNOS'] >= count_df['iNOS'].quantile(0.50)) & (~m2_cond) & (~dc_cond)

    # 动态写入标签
    adata_mac.obs.loc[m1_cond, 'mac_types'] = 'M1_mac'
    adata_mac.obs.loc[m2_cond, 'mac_types'] = 'M2_mac'
    adata_mac.obs.loc[dc_cond, 'mac_types'] = 'DCs'
    
    # 未匹配到的保留为基线巨噬细胞
    adata_mac.obs['mac_types'].fillna('Macrophage_base', inplace=True)
    return adata_mac

print("正在对髓系群体执行基于先验知识的规则阈值分型...")
adata_mac_sub = adata_full[adata_full.obs['CT_1'] == 'Macrophage'].copy()
adata_mac_sub = phenotype_mac(adata_mac_sub)

# 拼回总表
adata_full.obs = pd.merge(adata_full.obs, adata_mac_sub[['cell_ID', 'mac_types']], on='cell_ID', how='left')

print("正在执行多层级多米诺标签合并...")
# 提取大类列、T细胞细分列、巨噬细胞细分列
layer_cols = ['CT_1', 'CD4_CD8_types', 'mac_types']

# 确保所有合并列均为字符串格式以防止 fillna 报错
for col in layer_cols:
    if col in adata_full.obs.columns:
        adata_full.obs[col] = adata_full.obs[col].astype(str).replace('nan', np.nan)

# 核心多米诺骨牌式向前覆盖填充
adata_full.obs['CT_final'] = adata_full.obs[layer_cols].fillna(method='ffill', axis=1).iloc[:, -1]

# 统一清理残留的基线重叠标签
adata_full.obs['CT_final'] = adata_full.obs['CT_final'].replace({
    'CD4_cells': 'Unassigned_T',
    'CD8_cells': 'Unassigned_T',
    'Macrophage': 'Unassigned_Myeloid'
})

print("🎉 全量 251.7 万细胞终极分型大盘点：")
print(adata_full.obs['CT_final'].value_counts())

# 保存最终无损的全量单细胞空间大对象
adata_full.write('TMA_162_Full_Processed.h5ad')









