import scrublet as scr
import numpy as np
import pandas as pd
import scanpy as sc
import matplotlib.pyplot as plt
import os

# 创建输出目录
os.makedirs("scrublet_histograms", exist_ok=True)

# 初始化结果容器
all_scores = []
summary_stats = []

for sample in adata.obs['orig.ident'].unique():
    print(f"🔍 Processing sample: {sample}")
    
    # 提取样本
    adata_sample = adata[adata.obs['orig.ident'] == sample].copy()
    counts_matrix = adata_sample.X
    cell_names = adata_sample.obs_names
    
    if not isinstance(counts_matrix, np.ndarray):
        counts_matrix = counts_matrix.toarray()

    # 初始化 Scrublet
    scrub = scr.Scrublet(counts_matrix, expected_doublet_rate=0.025)
    doublet_scores, auto_predicted = scrub.scrub_doublets()
    
    # 自动阈值图
    fig = scrub.plot_histogram()
    plt.title(f"{sample} (auto threshold)")
    plt.savefig(f"scrublet_histograms/{sample}_auto.png")
    plt.close()
    
    # 手动阈值调用
    adjusted_predicted = scrub.call_doublets(threshold=0.22)
    fig = scrub.plot_histogram()
    plt.title(f"{sample} (threshold = 0.22)")
    plt.savefig(f"scrublet_histograms/{sample}_thresh022.png")
    plt.close()
    
    # 统计信息记录
    summary_stats.append({
        'sample': sample,
        'n_cells': len(cell_names),
        'auto_doublets': int(np.sum(auto_predicted)),
        'manual_doublets': int(np.sum(adjusted_predicted)),
        'auto_rate': round(np.mean(auto_predicted) * 100, 2),
        'manual_rate': round(np.mean(adjusted_predicted) * 100, 2),
        'agreement': round(np.mean(auto_predicted == adjusted_predicted) * 100, 2)
    })

    # 收集分数和标签
    all_scores.append(pd.DataFrame({
        'cell': cell_names,
        'sample': sample,
        'doublet_score': doublet_scores,
        'auto_predicted': auto_predicted,
        'adjusted_predicted': adjusted_predicted
    }).set_index('cell'))

# 合并所有样本结果
score_df = pd.concat(all_scores)

# 写入到 adata.obs
adata.obs['scrublet_doublet_score'] = score_df.loc[adata.obs_names, 'doublet_score']
adata.obs['scrublet_doublet_auto'] = score_df.loc[adata.obs_names, 'auto_predicted'].astype(bool)
adata.obs['scrublet_doublet_022'] = score_df.loc[adata.obs_names, 'adjusted_predicted'].astype(bool)

# 保存汇总统计表格
summary_df = pd.DataFrame(summary_stats)
summary_df.to_csv("scrublet_summary.csv", index=False)
print("📈 Doublet summary table saved to: scrublet_summary.csv")

# 🧠 可视化：UMAP 标注双细胞
print("🧠 Generating UMAP doublet visualizations...")
sc.pl.umap(adata, color=['orig.ident', 'scrublet_doublet_score', 
                         'scrublet_doublet_auto', 'scrublet_doublet_022'], 
           wspace=0.4, save="_scrublet_doublets.png")

# 🧪 预测一致性分析（自动 vs 阈值0.22）
adata.obs['scrublet_prediction_agreement'] = (
    adata.obs['scrublet_doublet_auto'] == adata.obs['scrublet_doublet_022']
)
agreement_rate = adata.obs['scrublet_prediction_agreement'].mean()
print(f"🧪 Prediction agreement across all cells: {agreement_rate*100:.2f}%")

adata_clean = adata[~adata.obs['scrublet_predicted_doublet'], :].copy()

