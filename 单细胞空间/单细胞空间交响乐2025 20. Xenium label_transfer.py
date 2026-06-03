#! usr/bin/python
####zhaoyunfei
####20250416

import scanpy as sc
import anndata as ad
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from sklearn.neighbors import NearestNeighbors
import harmonypy as hm

def preprocess_data(adata, n_top_genes=3000):
    """预处理单细胞或Xenium数据"""
    # 基本过滤
    sc.pp.filter_genes(adata, min_cells=10)
    sc.pp.filter_cells(adata, min_genes=200)
    
    # 标准化
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    
    # 高变基因选择
    sc.pp.highly_variable_genes(adata, n_top_genes=n_top_genes, flavor='cell_ranger')
    adata = adata[:, adata.var.highly_variable]
    
    # 缩放数据
    sc.pp.scale(adata, max_value=10)
    return adata

# 预处理单细胞数据
sc_data = preprocess_data('sc_data')
# 预处理Xenium数据 (注意可能使用不同的基因数量)
xenium_data = preprocess_data('xenium_data', n_top_genes=2000)

# 3. 数据整合 - 使用Harmony
def integrate_datasets(sc_data, xenium_data):
    """使用Harmony整合单细胞和Xenium数据"""
    # 合并数据集
    merged_data = sc_data.concatenate(xenium_data, batch_key='dataset')
    
    # PCA降维
    sc.tl.pca(merged_data, svd_solver='arpack')
    
    # 运行Harmony
    ho = hm.run_harmony(merged_data.obsm['X_pca'], merged_data.obs, 'dataset')
    harmony_emb = ho.Z_corr.T
    
    # 将Harmony嵌入存储到AnnData中
    merged_data.obsm['X_harmony'] = harmony_emb
    
    return merged_data

merged_data = integrate_datasets(sc_data, xenium_data)

# 4. 标签转移 - 将单细胞注释转移到Xenium数据
def transfer_labels(merged_data, sc_data, label_key='cell_type'):
    """将细胞类型标签从单细胞数据转移到Xenium数据"""
    # 分离出Xenium数据
    xenium_mask = merged_data.obs['dataset'] == '1'
    xenium_harmony = merged_data.obsm['X_harmony'][xenium_mask]
    sc_harmony = merged_data.obsm['X_harmony'][~xenium_mask]
    
    # 获取单细胞标签
    sc_labels = sc_data.obs[label_key].values
    
    # 使用KNN进行标签转移
    n_neighbors = 30
    nn = NearestNeighbors(n_neighbors=n_neighbors)
    nn.fit(sc_harmony)
    distances, indices = nn.kneighbors(xenium_harmony)
    
    # 计算权重 (距离越近权重越高)
    weights = 1 / (distances + 1e-6)
    weights = weights / weights.sum(axis=1, keepdims=True)
    
    # 预测Xenium点的细胞类型
    predicted_labels = []
    label_classes = np.unique(sc_labels)
    
    for i in range(len(xenium_harmony)):
        neighbor_labels = sc_labels[indices[i]]
        label_probs = np.zeros(len(label_classes))
        
        for j, lbl in enumerate(label_classes):
            mask = neighbor_labels == lbl
            label_probs[j] = np.sum(weights[i][mask])
        
        predicted_label = label_classes[np.argmax(label_probs)]
        predicted_labels.append(predicted_label)
    
    # 将预测标签添加到Xenium数据
    xenium_data.obs['predicted_cell_type'] = predicted_labels
    
    return xenium_data

# 假设单细胞数据中有'cell_type'列
xenium_data = transfer_labels(merged_data, sc_data, label_key='cell_type')

# 5. 增强分析 - 空间模式分析
def enhanced_spatial_analysis(xenium_data):
    """利用转移的标签进行增强的空间分析"""
    # 可视化空间分布
    plt.figure(figsize=(10, 8))
    sc.pl.spatial(xenium_data, color='predicted_cell_type', size=1.5, 
                  palette='tab20', show=False)
    plt.title('Cell Type Distribution in Xenium Data')
    plt.show()
    
    # 计算细胞类型共定位
    from squidpy import gr
    sq.gr.spatial_neighbors(xenium_data)
    sq.gr.interaction_matrix(xenium_data, cluster_key='predicted_cell_type')
    sq.gr.co_occurrence(xenium_data, cluster_key='predicted_cell_type')
    
    # 可视化共定位
    plt.figure(figsize=(8, 6))
    sq.pl.interaction_matrix(xenium_data, cluster_key='predicted_cell_type')
    plt.show()

enhanced_spatial_analysis(xenium_data)

# 6. 基因表达增强 (可选)
def enhance_gene_expression(sc_data, xenium_data):
    """使用单细胞数据增强Xenium的基因表达"""
    # 找到共享基因
    shared_genes = list(set(sc_data.var_names) & set(xenium_data.var_names))
    
    # 为每个Xenium点找到最近的单细胞邻居
    sc_pca = sc_data.obsm['X_pca']
    xenium_pca = xenium_data.obsm['X_pca']
    
    nn = NearestNeighbors(n_neighbors=10).fit(sc_pca)
    distances, indices = nn.kneighbors(xenium_pca)
    
    # 对每个Xenium点，用邻居单细胞的平均表达增强其表达
    enhanced_data = xenium_data.copy()
    
    for gene in shared_genes:
        sc_exp = sc_data[:, gene].X.toarray().flatten()
        enhanced_exp = []
        
        for i in range(len(xenium_data)):
            neighbor_exps = sc_exp[indices[i]]
            # 可以加权平均，这里简单使用平均值
            enhanced_exp.append(np.mean(neighbor_exps))
        
        enhanced_data[:, gene].X = np.array(enhanced_exp).reshape(-1, 1)
    
    return enhanced_data

enhanced_xenium = enhance_gene_expression(sc_data, xenium_data)

enhanced_xenium.write('enhanced_xenium_data.h5ad')
