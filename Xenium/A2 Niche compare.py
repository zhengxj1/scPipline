import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib as mpl
import seaborn as sns
from scipy.stats import kruskal, mannwhitneyu
from statsmodels.stats.multitest import multipletests
from itertools import combinations
from pathlib import Path

SPOT_COL  = "orig.ident"       # 样本/Spot标识，或者使用 "orig.ident"
GROUP_COL = "class"      # 临床/病理分组列名
NICHE_COL = "NICHES"     # Niche预测结果列名
PROFILE_KEY = "NICHES"
# 定义你想要分析的分组及其展示顺序
GROUPS = ["AC", "NEC", "Stemness"]

# 预期的 Niche 列表（如果只想分析特定 Niche，可以只写其中几个）
NICHES = [f"CN_{i:02d}" for i in range(8)] # 对应 CN_00 到 CN_07

# 质控与统计检验参数
MIN_CELLS_PER_SPOT = 30  # 每个 spot/样本 至少需要多少个有Niche标签的细胞
ALPHA_FDR = 0.05         # 显著性阈值
SHOW_NS = False          # 是否在图中画出不显著(ns)的两两比较连线
OUTPUT_DIR = "Niche_CNS_Results" # 结果保存目录

niche_hex = ["#E6C8A0", "#9CA8B8", "#B5C2A8", "#D9B8B8", 
             "#A3B19B", "#C9B5D1", "#D1C3B4", "#8A9B9E"]


# 颜色映射 (Morandi 高级色系)
CUSTOM_GROUP_COLORS = {
    "AC": "#AAB5A8",       # 莫兰迪绿
    "NEC": "#B88A8D",      # 莫兰迪红
    "Stemness": "#9EAFC2"  # 莫兰迪蓝
}

niche_hex = ["#E6C8A0", "#9CA8B8", "#B5C2A8", "#D9B8B8", 
             "#A3B19B", "#C9B5D1", "#D1C3B4", "#8A9B9E"]
CUSTOM_NICHE_COLORS = {f"CN_{i:02d}": niche_hex[i] for i in range(8)}

# ==============================================================================
# 2. 核心函数1：Niche 细胞组成特征热图 (CNS级别)
# ==============================================================================
def show_niche_cns(
    adata, 
    niche_key="NICHES", 
    celltype_key="celltype", 
    cmap="Reds", 
    output_dir="Niche_CNS_Results"
):
    """
    专门适配你基于 4 个多重空间环 (20, 40, 60, 80um) 聚类得到的 Niche。
    直接从 adata.obs 和 adata.obsm["X_niche_features"] 实时计算中心与邻域细胞组成，并渲染 CNS 级热图。
    """
    # 1. CNS 全局排版参数
    mpl.rcParams['pdf.fonttype'] = 42
    mpl.rcParams['font.sans-serif'] = ['Arial', 'Helvetica', 'DejaVu Sans']
    mpl.rcParams['axes.facecolor'] = 'white'
    mpl.rcParams['figure.facecolor'] = 'white'
    
    out_path = Path(output_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    # 2. 检查必要数据是否存在
    if niche_key not in adata.obs or celltype_key not in adata.obs:
        raise KeyError(f"adata.obs 中找不到 {niche_key} 或 {celltype_key}")
    if "X_niche_features" not in adata.obsm or "niche_feature_names" not in adata.uns:
        raise KeyError("未找到 X_niche_features 或 niche_feature_names，请确认之前已执行第 4 步建图")

    print(f"📊 正在分析 Niche 分组: {niche_key}")

    # ==========================================
    # 3. 计算【右图】：Focal Center (中心细胞组成)
    # ==========================================
    obs_df = adata.obs[[niche_key, celltype_key]].dropna().copy()
    obs_df[niche_key] = obs_df[niche_key].astype(str)
    
    focal_counts = pd.crosstab(obs_df[niche_key], obs_df[celltype_key])
    focal_percent = focal_counts.div(focal_counts.sum(axis=1).replace(0, np.nan), axis=0) * 100
    focal_percent = focal_percent.fillna(0)
    
    niche_order = sorted(focal_percent.index.tolist())
    celltype_order = sorted(focal_percent.columns.tolist())
    focal_percent = focal_percent.loc[niche_order, celltype_order]

    display(pd.DataFrame({"Cell Counts per Niche": focal_counts.sum(axis=1)}))

    # ==========================================
    # 4. 计算【左图】：Neighborhood (邻域细胞组成)
    # ==========================================
    # 提取多重环特征矩阵
    X_features = adata.obsm["X_niche_features"]
    feature_names = adata.uns["niche_feature_names"]
    
    # 构建 DataFrame 并加入 Niche 标签
    df_neighborhood = pd.DataFrame(X_features, index=adata.obs_names, columns=feature_names)
    df_neighborhood[niche_key] = adata.obs[niche_key].astype(str).to_numpy()
    df_neighborhood = df_neighborhood.dropna(subset=[niche_key])
    
    # 按照你的原始逻辑：先算出每个 Niche 各个环的均值
    cluster_profiles = df_neighborhood.groupby(niche_key, observed=True).mean()
    
    # 然后把不同环的名字截断（例如 "T_cell__0_20um" -> "T_cell"）
    base_celltypes = [col.split("__")[0] for col in cluster_profiles.columns]
    
    # 根据 base_celltype 再次平均，把 4 个环合并成一个整体邻域均值，并转化为百分比
    neighbor_percent = cluster_profiles.T.groupby(base_celltypes).mean().T * 100
    
    # 对齐坐标轴确保左右两图细胞类型顺序完全一致
    missing_cols = set(celltype_order) - set(neighbor_percent.columns)
    for col in missing_cols:
        neighbor_percent[col] = 0
    neighbor_percent = neighbor_percent.loc[niche_order, celltype_order]

    # ==========================================
    # 5. 动态画布大小与双热图渲染
    # ==========================================
    n_types = len(celltype_order)
    n_niches = len(niche_order)
    
    fig_width = max(6, n_types * 0.75)
    fig_height = max(4, n_niches * 0.6)
    
    fig, axes = plt.subplots(1, 2, figsize=(2 * fig_width, fig_height), constrained_layout=True)
    
    matrices = [neighbor_percent, focal_percent]
    titles = ["Mean neighborhood composition (%)", "Focal center composition (%)"]
    
    for ax, matrix, title in zip(axes, matrices, titles):
        sns.heatmap(
            matrix, 
            ax=ax, 
            cmap=cmap, 
            vmin=0, 
            vmax=100,
            annot=True, 
            fmt=".1f", 
            annot_kws={"size": 9, "weight": "bold"}, 
            linewidths=0.5, 
            linecolor='white',
            cbar_kws={"label": "Abundance (%)", "shrink": 0.8}
        )
        
        ax.set_title(title, fontsize=14, fontweight='bold', pad=15)
        ax.set_xlabel("Cell type", fontsize=12, fontweight='bold')
        
        if ax == axes[0]:
            ax.set_ylabel(niche_key, fontsize=12, fontweight='bold')
        else:
            ax.set_ylabel("")
            
        ax.set_xticklabels(ax.get_xticklabels(), rotation=45, ha="right", fontsize=10)
        ax.set_yticklabels(ax.get_yticklabels(), rotation=0, fontsize=10)

    fig.suptitle(f"Niche Profile Analysis: {niche_key}", fontsize=16, fontweight='bold', y=1.05)
    
    # 6. 保存导出
    save_path = out_path / f"Niche_Dual_Heatmap_{niche_key}.pdf"
    fig.savefig(save_path, bbox_inches='tight')
    plt.show()
    
    print(f"✅ 热图已保存至: {save_path}")
    
    return {"neighborhood_percent": neighbor_percent, "focal_percent": focal_percent}

# ==============================================================================
# 3. 核心函数2：Niche 丰度统计与组间差异可视化 (CNS级别)
# ==============================================================================
def analyze_and_plot_niches_cns(
    adata, sample_key, group_key, niche_key, group_order, target_niches,
    palette_group, palette_niche, min_cells, alpha, show_ns, output_dir
):
    mpl.rcParams['pdf.fonttype'] = 42
    mpl.rcParams['font.sans-serif'] = ['Arial', 'Helvetica', 'DejaVu Sans']
    mpl.rcParams['axes.facecolor'] = 'white'
    mpl.rcParams['figure.facecolor'] = 'white'
    mpl.rcParams['axes.linewidth'] = 1.2
    
    out_path = Path(output_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    obs = adata.obs[[sample_key, group_key, niche_key]].copy()
    for col in [sample_key, group_key, niche_key]:
        obs[col] = obs[col].astype("string").str.strip()
    
    obs = obs[obs[group_key].isin(group_order) & obs[niche_key].isin(target_niches)].dropna()
    
    sample_to_group = obs.groupby(sample_key)[group_key].nunique()
    if (sample_to_group > 1).any():
        raise ValueError(f"存在跨组样本，请检查 {sample_key} 与 {group_key} 的对应关系。")
    
    counts = pd.crosstab(obs[sample_key], obs[niche_key]).reindex(columns=target_niches, fill_value=0)
    total_cells = counts.sum(axis=1)
    
    valid_samples = total_cells[total_cells >= min_cells].index
    counts = counts.loc[valid_samples]
    abundance = counts.div(total_cells.loc[valid_samples], axis=0) * 100
    
    sample_group_map = obs.groupby(sample_key)[group_key].first()
    abundance[group_key] = sample_group_map.loc[abundance.index]
    
    df_long = abundance.reset_index().melt(
        id_vars=[sample_key, group_key], 
        value_vars=target_niches, 
        var_name="Niche", value_name="Percent"
    )

    pairs = list(combinations(group_order, 2))
    kw_results, pair_results = [], []

    for niche in target_niches:
        sub = df_long[df_long['Niche'] == niche]
        vals = {g: sub.loc[sub[group_key] == g, "Percent"].dropna().values for g in group_order}
        
        valid_kw = [v for v in vals.values() if len(v) >= 2]
        p_kw = kruskal(*valid_kw)[1] if len(valid_kw) >= 2 else np.nan
        kw_results.append({"Niche": niche, "p_raw": p_kw})
        
        for g1, g2 in pairs:
            x, y = vals[g1], vals[g2]
            p_mwu = mannwhitneyu(x, y, alternative="two-sided")[1] if (len(x) >= 2 and len(y) >= 2) else np.nan
            pair_results.append({
                "Niche": niche, "group1": g1, "group2": g2,
                "mean_delta": np.mean(y) - np.mean(x) if (len(x) and len(y)) else np.nan,
                "p_raw": p_mwu
            })
            
    kw_df, pair_df = pd.DataFrame(kw_results), pd.DataFrame(pair_results)
    
    def fdr_correct(df):
        df = df.copy()
        mask = df["p_raw"].notna()
        df["p_adj"] = np.nan
        if mask.any():
            df.loc[mask, "p_adj"] = multipletests(df.loc[mask, "p_raw"], method="fdr_bh")[1]
        return df

    kw_df, pair_df = fdr_correct(kw_df), fdr_correct(pair_df)
    
    def p_to_star(p):
        if pd.isna(p): return "ns"
        if p < 0.001: return "***"
        if p < 0.01: return "**"
        if p < 0.05: return "*"
        return "ns"
    
    pair_df["significance"] = pair_df["p_adj"].apply(p_to_star)
    
    kw_df.to_csv(out_path / "Niche_Kruskal_Wallis_FDR.csv", index=False)
    pair_df.to_csv(out_path / "Niche_Pairwise_FDR.csv", index=False)

    # 绘图1：组别均值堆叠柱状图
    mean_abundance = abundance.groupby(group_key)[target_niches].mean().reindex(group_order)
    fig1, ax1 = plt.subplots(figsize=(max(4, len(group_order) * 1.5), 5))
    bottom = np.zeros(len(group_order))
    
    for niche in target_niches:
        values = mean_abundance[niche].fillna(0).values
        ax1.bar(group_order, values, bottom=bottom, label=niche, 
                color=palette_niche[niche], edgecolor='black', linewidth=0.8, width=0.6)
        bottom += values
        
    ax1.set_ylabel("Mean Niche Abundance (%)", fontsize=12, fontweight='bold')
    ax1.set_ylim(0, 100)
    ax1.spines['top'].set_visible(False)
    ax1.spines['right'].set_visible(False)
    ax1.legend(title="Niches", bbox_to_anchor=(1.05, 1), loc='upper left', frameon=False)
    fig1.savefig(out_path / "Niche_Composition_Barplot.pdf", bbox_inches='tight')
    plt.show()

    # 绘图2：显著性箱线+散点图
    cols = min(4, len(target_niches))
    rows = int(np.ceil(len(target_niches) / cols))
    fig2, axes = plt.subplots(rows, cols, figsize=(cols * 3.8, rows * 4.5))
    axes = np.array(axes).flatten()
    
    for i, niche in enumerate(target_niches):
        ax = axes[i]
        sub = df_long[df_long['Niche'] == niche]
        
        sns.boxplot(data=sub, x=group_key, y="Percent", order=group_order,
                    palette=palette_group, showfliers=False, width=0.5, 
                    linewidth=1.2, ax=ax, boxprops=dict(alpha=0.6))
        sns.stripplot(data=sub, x=group_key, y="Percent", order=group_order,
                      color="#253241", size=4, jitter=0.2, alpha=0.8, ax=ax)
        
        sub_pair = pair_df[(pair_df["Niche"] == niche) & ((pair_df["p_adj"] < alpha) | show_ns)]
        
        ymax = sub["Percent"].max() if not pd.isna(sub["Percent"].max()) else 0
        y_offset = max(ymax * 0.08, 1.5)
        current_y = ymax + y_offset
        
        for _, row in sub_pair.iterrows():
            if row['significance'] == 'ns' and not show_ns: continue
            x1, x2 = group_order.index(row["group1"]), group_order.index(row["group2"])
            bar_height = y_offset * 0.25
            
            ax.plot([x1, x1, x2, x2], [current_y, current_y + bar_height, current_y + bar_height, current_y], 
                    lw=1.2, c='black')
            ax.text((x1 + x2) / 2, current_y + bar_height + (y_offset * 0.1), 
                    f"{row['significance']}\nq={row['p_adj']:.2g}" if row['significance'] != 'ns' else "ns", 
                    ha='center', va='bottom', color='black', fontsize=9)
            current_y += y_offset * 2.5
            
        ax.set_ylim(0, current_y)
        kw_p = kw_df.loc[kw_df["Niche"] == niche, "p_adj"].values[0]
        ax.set_title(f"{niche}\nKW FDR = {kw_p:.2e}", fontsize=11, fontweight='bold')
        ax.set_ylabel("Abundance (%)" if i % cols == 0 else "", fontsize=11)
        ax.set_xlabel("")
        ax.tick_params(axis="x", rotation=25)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        
    for ax in axes[len(target_niches):]: ax.set_visible(False)
    plt.tight_layout()
    fig2.savefig(out_path / "Niche_Abundance_Boxplots.pdf", bbox_inches='tight')
    plt.show()

    return {"abundance": df_long, "KW_stats": kw_df, "MWU_stats": pair_df}

show_niche_cns(
    adata=adata, 
    niche_key="NICHES", 
    celltype_key="leiden2_l1", 
    cmap="Reds"
)

analyze_and_plot_niches_cns(
    adata=adata,
    sample_key=SPOT_COL,
    group_key=GROUP_COL,
    niche_key=NICHE_COL,
    group_order=GROUPS,
    target_niches=NICHES,
    palette_group=CUSTOM_GROUP_COLORS,
    palette_niche=CUSTOM_NICHE_COLORS,
    min_cells=MIN_CELLS_PER_SPOT,
    alpha=ALPHA_FDR,
    show_ns=SHOW_NS,
    output_dir=OUTPUT_DIR
)
