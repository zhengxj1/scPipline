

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
import copy
import scipy.sparse as sparse
import plotly
# ----------------- 全局参数设置 -----------------
sc.set_figure_params(
    scanpy=True, 
    dpi=100,               # 屏幕显示：刚好
    dpi_save=300,          # 保存质量：出版级
    vector_friendly=True,  # 重点：防止 PDF 导出后卡顿
    fontsize=12,           # 字体：适中，AI里好调
    figsize=(5, 5),        # 尺寸：正方形，美观
    format='pdf',          # 默认保存为 pdf 矢量图
    facecolor='white',     # 背景：纯白
    ipython_format='retina'# 高清渲染
)
warnings.filterwarnings('ignore')

# ----------------- 1. 数据加载与预处理 -----------------
os.makedirs("1-DataPre",exist_ok=True)
adata.write('./1-DataPre/adata_raw.h5ad')
adata=sc.read('./1-DataPre/adata_raw.h5ad')
adata_full = adata.copy()

samples = adata_full.obs['orig.ident'].unique()
adata_list = []
for s in samples:
    # 提取完整特征的子集
    sub_ad = adata_full[adata_full.obs['orig.ident'] == s].copy()
    pm.tl.normalize_arcsinh(sub_ad, cofactor=150, inplace=True)
    sc.pp.scale(sub_ad)
    adata_list.append(sub_ad)

# 使用 ad.concat 拼接 (比较老的 .concatenate 更好，不容易丢失 obs 信息)
adata_processed = ad.concat(adata_list, join='outer')
adata_processed.obs_names_make_unique() # 确保细胞名不重复

#计算marker相关
all_potential_markers=adata_processed.var_names
marker_data = adata_processed[:, all_potential_markers].to_df()
# 2. 计算 Spearman 相关性矩阵
# 推荐单细胞/CyTOF数据使用 Spearman，因为它对非正态分布和异常值更鲁棒
corr_matrix = marker_data.corr(method='spearman')
# 3. 绘制层次聚类热图
sns.set_context("paper", font_scale=1.0) 

g = sns.clustermap(
    corr_matrix, 
    cmap='RdBu_r',       
    center=0, 
    figsize=(12, 12),     # 如果 marker 超过 50 个，建议放大到 (15, 15) 或以上
    linewidths=0.5,
    annot=False,
    xticklabels=True,     # [关键修改] 强制显示所有 X 轴标签
    yticklabels=True      # [关键修改] 强制显示所有 Y 轴标签
)
# 2. 获取热图的坐标轴对象，对标签文字进行旋转和排版优化
plt.setp(
    g.ax_heatmap.get_xticklabels(), 
    rotation=45,          # 倾斜 45 度
    ha="right",           # 右对齐，防止倾斜后文字戳进图里
    rotation_mode="anchor",
    fontsize=10           # 单独设置标签字体大小，如果还是挤可以调到 8 或 9
)
plt.setp(
    g.ax_heatmap.get_yticklabels(), 
    rotation=0,           # Y轴保持水平
    fontsize=10
)

# 3. [关键修改] Clustermap 正确的加标题方式
g.fig.suptitle("Marker Expression Correlation Network", y=1.02, fontsize=14)

plt.show()

# 1. 使用所有备选特征跑一次 PCA
adata_processed.var['highly_variable'] = adata_processed.var_names.isin(all_potential_markers)
sc.tl.pca(adata_processed, n_comps=10, use_highly_variable=True)

# 2. 绘制前几个主成分的特征权重图
sc.pl.pca_loadings(adata_processed, components='1,2,3,4,5', save='_PCA_Loadings.pdf')

# 3. (可选) 用代码把权重最大的 Marker 提取出来
top_markers = set()
for pc in range(5):  # 查看前5个主成分
    pc_name = f'PC{pc+1}'
    # 按绝对值排序，找出对该 PC 贡献最大的前 5 个特征
    top_genes = adata_processed.varm['PCs'][:, pc]
    gene_names = adata_processed.var_names[adata_processed.var['highly_variable']]
    
    # 组合成 DataFrame 并取绝对值 Top 5
    df_pc = pd.DataFrame({'Gene': gene_names, 'Weight': abs(top_genes)})
    df_pc = df_pc.sort_values(by='Weight', ascending=False).head(5)
    top_markers.update(df_pc['Gene'].tolist())

print(f"数据驱动筛选出的核心 Marker 组合：{list(top_markers)}")


marker_panels = {
    "Panel1": [
        "Pan-Cytokeratin", "EpCAM", "E-cadherin", "Keratin 8/18", 
        "CD45", "CD3e", "CD4", "CD8", 
        "CD68", "CD14", "CD11b", "MPO", "CD66", "CD11c", 
        "CD20", "CD21",
        "CD38",  "CD79a"
    ],
    "Panel2": [
        "Pan-Cytokeratin", "EpCAM", "E-cadherin", "Keratin 8/18", 'CD56',
        "CD31", "CD34", "Podoplanin", 
        "SMA","Vimentin", "Caveolin", "Collagen IV",
        "CD45", "CD3e", "CD4", "CD8", 
        "CD68", "CD14", "CD11b", "MPO", "CD66", "CD11c", 
        "CD20", "CD21",
        "CD38",  "CD79a"
    ]
}

marker_panels = {
    "Panel1": [
        "Pan-Cytokeratin", "EpCAM", "E-cadherin", "Keratin 8/18", 
        "CD31", "CD34", "Podoplanin", 
        "SMA",
        "CD45", "CD3e", "CD4", "CD8", 
        "CD68", "CD14", "CD11b", "MPO", "CD66", "CD11c", 
        "CD20", "CD21",
        "CD38",  "CD79a"
    ],
    "Panel2": [
        "Pan-Cytokeratin", "EpCAM", "E-cadherin", "Keratin 8/18", 
        "CD31", "CD34", "Podoplanin", 
        "SMA","Caveolin", 
        "CD45", "CD3e", "CD4", "CD8", 
        "CD68", "CD14", "CD11b", "MPO", "CD66", "CD11c", 
        "CD20", "CD21",
        "CD38",  "CD79a"
    ]
}

# ----------------- 3. 循环遍历降维聚类 -----------------
for panel_name, markers in marker_panels.items():
    valid_markers = [m for m in markers if m in adata_processed.var_names]
    adata_processed.var['highly_variable'] = adata_processed.var_names.isin(valid_markers)
    # 降维 (通过 use_highly_variable=True，让 PCA 仅基于选定的 Markers 进行计算)
    sc.tl.pca(adata_processed, n_comps=20, use_highly_variable=True)
    with parallel_backend('threading', n_jobs=-1):
        sce.pp.harmony_integrate(adata_processed, key='orig.ident', max_iter_harmony=40)
    sc.pp.neighbors(adata_processed, n_neighbors=15, use_rep='X_pca_harmony')
    sc.tl.leiden(
        adata_processed, 
        resolution=0.1, 
        key_added=f'leiden_{panel_name}',  # 为每个组合保存独立的聚类结果列
        flavor='igraph', 
        n_iterations=2, 
        directed=False
    )
    
    sc.tl.umap(adata_processed)
    adata_processed.obsm[f'X_pca_{panel_name}'] = adata_processed.obsm['X_pca'].copy()
    adata_processed.obsm[f'X_pca_harmony_{panel_name}'] = adata_processed.obsm['X_pca_harmony'].copy()
    adata_processed.obsm[f'X_umap_{panel_name}'] = adata_processed.obsm['X_umap'].copy()
    
    sc.pl.embedding(
        adata_processed, 
        basis=f'X_umap_{panel_name}', 
        color=[f'leiden_{panel_name}'], 
        palette='tab20b', 
        title=[f"Phenograph Clusters - {panel_name}"]
    )
    
    # 生成质控检查热图
    sc.pl.matrixplot(
        adata_processed, 
        var_names=valid_markers, 
        groupby=f'leiden_{panel_name}', 
        cmap="coolwarm", 
        standard_scale='var', 
        swap_axes=True,
        title=f"Marker Expression: {panel_name}",
        save=f'_Gastric_NEC_Lineage_{panel_name}.png' 
    )


for panel_name, markers in marker_panels.items():
    print(f"\n[策略 B: No-PCA] 正在处理组合: {panel_name} ...")
    valid_markers = [m for m in markers if m in adata_processed.var_names]
    # 1. 提取并存入专属表达矩阵
    X_subset = adata_processed[:, valid_markers].X
    if sparse.issparse(X_subset):
        X_subset = X_subset.toarray()
        
    basis_name_noPCA = f'X_panel_{panel_name}_raw'
    adata_processed.obsm[basis_name_noPCA] = X_subset
    # 2. Harmony 去批次 (直接基于表达矩阵)
    harmony_out_noPCA = f'X_harmony_{panel_name}_noPCA'
    with parallel_backend('threading', n_jobs=-1):
        sce.pp.harmony_integrate(
            adata_processed, 
            key='orig.ident', 
            basis=basis_name_noPCA,              # 【输入】使用纯 Marker 表达矩阵
            adjusted_basis=harmony_out_noPCA,    # 【输出】保存为专属名称
            max_iter_harmony=40
        )
        
    # 3. 构建邻接图与聚类
    sc.pp.neighbors(adata_processed, n_neighbors=15, use_rep=harmony_out_noPCA)
    sc.tl.leiden(
        adata_processed, 
        resolution=0.1, 
        key_added=f'leiden_{panel_name}_noPCA',  # 【输出】聚类结果命名
        flavor='igraph', 
        n_iterations=2, directed=False
    )
    
    # 4. UMAP 降维与保存
    sc.tl.umap(adata_processed)
    umap_key_noPCA = f'X_umap_{panel_name}_noPCA'
    adata_processed.obsm[umap_key_noPCA] = adata_processed.obsm['X_umap'].copy()
    
    # 5. 渲染可视化
    sc.pl.embedding(
        adata_processed, basis=umap_key_noPCA, color=[f'leiden_{panel_name}_noPCA'], 
        palette='tab20b', title=[f"{panel_name} (No-PCA strategy)"], show=False
    )
    
    
# 此时的对象中包含了所有的基因，以及多个 Leiden 结果和多个 UMAP 坐标系
adata_processed.write('./1-DataPre/adata_multi_panels_tested.h5ad')
adata_compare = sc.read('./1-DataPre/adata_multi_panels_tested.h5ad')

target_panel = "Panel1"
target_panel = "Panel2"
# 自动遍历字典中所有的组合进行并排可视化呈现
for panel_to_plot in marker_panels.keys():
    sc.pl.embedding(
        adata_compare, basis=f'X_umap_{panel_to_plot}', color=f'leiden_{panel_to_plot}', 
        title=f"{panel_to_plot} (With PCA)", palette='tab20b'
    )
    
    sc.pl.embedding(
        adata_compare, basis=f'X_umap_{panel_to_plot}_noPCA', color=f'leiden_{panel_to_plot}_noPCA', 
        title=f"{panel_to_plot} (No PCA)", palette='tab20b'
    )
    
    sc.pl.matrixplot(
        adata_compare, var_names=[m for m in marker_panels[panel_to_plot] if m in adata_compare.var_names], 
        groupby=f'leiden_{panel_to_plot}', cmap="coolwarm", standard_scale='var', swap_axes=True, title=f"{panel_to_plot} - PCA Matrix"
    )
    sc.pl.matrixplot(
        adata_compare, var_names=[m for m in marker_panels[panel_to_plot] if m in adata_compare.var_names], 
        groupby=f'leiden_{panel_to_plot}_noPCA', cmap="coolwarm", standard_scale='var', swap_axes=True, title=f"{panel_to_plot} - No-PCA Matrix"
    )
    
target_strategy = f'leiden_{target_panel}'          # 如果想看 No-PCA 的结果，可以改为 f'leiden_{target_panel}_noPCA'

# 1. 运行差异表达分析 (Wilcoxon 检验)
sc.tl.rank_genes_groups(
    adata_compare, 
    groupby=target_strategy, 
    method='wilcoxon', 
    use_raw=False,       # 我们直接使用当前缩放好的表达矩阵 .X
    key_added='rank_genes' # 将结果专门存入这个 key 中，防止与其他分析冲突
)

sc.pl.rank_genes_groups_dotplot(
    adata_compare,        # 为每个亚群提取排名前 3 的标志物进行展示
    key='rank_genes',
    cmap='bwr',                # 蓝-白-红 配色，红色代表高表达
    standard_scale='var',      # 0-1 缩放，让不同丰度的蛋白可以在同一个色阶下对比
    title=f"Top Markers per Cluster ({target_strategy})",
    save=f'_Top_Markers_{target_strategy}.png',
    show=True
)

# 3. 提取详细统计结果并保存为独立表格
# Scanpy 提供了一个非常便捷的 API 将复杂的计算结果转为 Pandas DataFrame
print("正在提取统计学表格...")
marker_df = sc.get.rank_genes_groups_df(adata_compare, group=None, key='rank_genes')

# 对结果进行一下整理：过滤掉没有统计学意义的噪音，按亚群和得分排序
# 设定阈值：通常 pvals_adj < 0.05 且 logfoldchanges > 0 表示在该群中显著高表达
significant_markers = marker_df[
    (marker_df['pvals_adj'] < 0.05) & 
    (marker_df['logfoldchanges'] > 0)
].sort_values(by=['group', 'scores'], ascending=[True, False])

# 4. 保存为 CSV，方便使用 Excel 打开进行细胞亚群注释 (Cell Type Annotation)
os.makedirs('./1-DataPre/Marker_Results', exist_ok=True)
csv_export_path = f'./1-DataPre/Marker_Results/Cluster_Markers_{target_strategy}.csv'
marker_df.to_csv(csv_export_path, index=False)
adata_compare.obs[target_strategy].value_counts()
adata_compare.obs['leiden_Panel1'].value_counts()
adata_compare.obs['leiden_Panel2'].value_counts()














# 原版
sc.tl.pca(adata_lineage, n_comps=20) # 标志物增加，建议主成分增加到 20 维
print("开始 Harmony 跨样本阵列对齐...")
with parallel_backend('threading', n_jobs=-1):
    sc.external.pp.harmony_integrate(adata_lineage, key='orig.ident', max_iter_harmony=40)

adata_lineage.obsm['X_pca_d'] = adata_lineage.obsm['X_pca'].copy()

os.makedirs('./1-DataPre', exist_ok=True)
adata_lineage.write('./1-DataPre/adata_lineage.h5ad')        

#sc.external.tl.phenograph(adata_lineage, clustering_algo='leiden', resolution_parameter=0.1, n_jobs=-1, k=15)
#sc.tl.leiden(adata_lineage, clustering_algo='leiden', resolution_parameter=0.1, n_jobs=-1, k=15)
adata_lineage.write('./1-DataPre/adata_lineage.h5ad')
adata_lineage=sc.read('./1-DataPre/adata_lineage.h5ad')

# 渲染保存大类聚类图
sc.pl.umap(adata_lineage, color=['leiden'], palette='tab20b', title=["Phenograph Clusters"])

# 6. 生成第一阶段质控检查热图
sc.pl.matrixplot(
    adata_lineage, 
    var_names=lineage_markers , 
    groupby='leiden', 
    cmap="coolwarm", 
    standard_scale='var', 
    swap_axes=True,
    save='_Gastric_NEC_Lineage_Coarse.png' 
)


# 假设根据你给出的抗体，映射关系如下（请务必根据实际热图修改）：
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

# 筛选覆盖全细胞谱系的核心展示抗体
ct_final_markers = [
    'Pan-Cytokeratin', 'EpCAM', 'E-cadherin', 'Ki67', 'PCNA',
    'CD3e', 'CD4', 'FOXP3', 'CD8', 'PD-1', 'Granzyme B', 'LAG3',
    'CD20', 'CD79a', 'CD68', 'CD163', 'CD206', 'iNOS', 'CD11c',
    'CD31', 'CD34', 'SMA', 'Vimentin', 'Collagen IV'
]

# 1. 终极层级堆叠小提琴图
sc.pl.stacked_violin(
    adata_full, 
    var_names=ct_final_markers, 
    groupby='CT_final',
    standard_scale='obs', 
    cmap="seismic",
    swap_axes=True,
    save='_Final_TMA_CellTypes_Violin.svg'
)

# 2. 终极谱系表达丰度热图
sc.pl.matrixplot(
    adata_full, 
    var_names=ct_final_markers, 
    groupby='CT_final', 
    dendrogram=True, 
    cmap="coolwarm", 
    standard_scale='var', 
    swap_axes=True,
    save='_Final_TMA_CellTypes_Matrix.svg'
)
print("所有核心分析已全部完成，结果已输出为矢量图！")

