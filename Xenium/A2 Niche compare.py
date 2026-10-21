# %% [markdown]
# # GNEC Spatial Niche：患者分组差异分析
# 在已经计算完成的 adata_sp.obs['NICHES'] 上分析；不重算 Squidpy / PCA / KMeans。
# 参考旧脚本 compare_niche_groups：样本为单位计算 Niche 相对丰度，MWU、BH-FDR、组合图。
# 扩充：可选 patient_id 合并多个 TMA spot、可选配对 Wilcoxon、严格样本/患者 QC。

# %% 0. 参数：先按自己的元数据修改
from pathlib import Path
from itertools import combinations
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import mannwhitneyu, wilcoxon
from statsmodels.stats.multitest import multipletests

GRAPH_FILE = Path('/media/jing/6925d280-b75f-4b1b-8820-c188dfe9f7cf/home/jing/ALL data/project/GNEC/6. Xenium/neighbors_neighborhood/tumor_niche_step_by_step/tumor_spatial_graphs_20_40_60_80um.h5ad')
OUT = GRAPH_FILE.parent / 'niche_group_comparison_K8'
OUT.mkdir(parents=True, exist_ok=True)
GROUP_KEY = 'tma_IHC'               # 旧代码中的临床分组；按实际 obs 列修改
NICHE_KEY = 'NICHES'                # 也可以选 'NICHES_annotated'
SAMPLE_KEYS = ['tech_std', 'sample_std']  # 避免不同平台相同 orig.ident 被误合并
PATIENT_KEY = None                 # 如果同一患者有多个 TMA spot，改为实际患者ID列（例如 'patient_id'）
PAIRED = False                     # 同一患者配对前后：设 True，且必须提供 PATIENT_KEY
GROUP_ORDER = None                 # 可写 ['Negative', 'Positive']；None 自动读取
CONTRASTS = None                   # None 比较全部组对；也可 [('Negative', 'Positive')]
MIN_NICHE_CELLS_PER_SPOT = 30
MIN_REPLICATES = 2
ALPHA = 0.05

# 如果尚未在当前 VS Code session 中加载 adata_sp，就读取之前保存的对象
if 'adata_sp' not in globals():
    import scanpy as sc
    adata_sp = sc.read_h5ad(GRAPH_FILE)
print('总细胞数:', adata_sp.n_obs)
print('可用分组列:', [c for c in ['tma_IHC','Patho','group','patient_id'] if c in adata_sp.obs.columns])

# %% 1. 单个 TMA spot 的 Niche 数量、占比与数据质量控制
needed = list(dict.fromkeys(SAMPLE_KEYS + [GROUP_KEY, NICHE_KEY] + ([PATIENT_KEY] if PATIENT_KEY else [])))
missing = [k for k in needed if k not in adata_sp.obs.columns]
if missing:
    raise KeyError(f'当前 adata_sp.obs 缺少列: {missing}。请检查 adata_sp.obs.columns，或先合并患者临床分组。')
if PAIRED and PATIENT_KEY is None:
    raise ValueError('配对分析必须指定 PATIENT_KEY（相同患者不同组应共享患者ID）')

obs = adata_sp.obs[needed].copy()
# 只丢弃没有完整样本标识的细胞；不要过早丢弃 NICHES=NaN 的细胞
has_id = obs[SAMPLE_KEYS].notna().all(axis=1)
obs = obs.loc[has_id].copy()
if obs.empty:
    raise ValueError('全部细胞都缺少完整样本ID')
for key in SAMPLE_KEYS:
    obs[key] = obs[key].astype('string').str.strip()
    if obs[key].eq('').any():
        raise ValueError(f'{key} 存在空样本ID')

obs['group'] = obs[GROUP_KEY].astype('string').str.strip().replace('', pd.NA)
if PATIENT_KEY is not None:
    obs['patient_id'] = obs[PATIENT_KEY].astype('string').str.strip().replace('', pd.NA)
else:
    print('注意：PATIENT_KEY=None，默认每个样本/spot 属于不同患者；若一人多片，必须指定真实患者ID。')

sample_ids, _ = pd.factorize(pd.MultiIndex.from_frame(obs[SAMPLE_KEYS]), sort=False)
obs['sample_code'] = sample_ids
by_sample = obs.groupby('sample_code', observed=True, sort=False)
# 不能让一个样本被分配到多个临床组或多个患者
assert (by_sample['group'].nunique(dropna=True) <= 1).all(), '同一 sample_id 存在不同临床分组'
if PATIENT_KEY is not None:
    assert (by_sample['patient_id'].nunique(dropna=True) <= 1).all(), '同一 sample_id 对应多个 patient_id'

sample_info = by_sample[SAMPLE_KEYS].first()
sample_info['group'] = by_sample['group'].first()
sample_info['total_cells'] = by_sample.size()
sample_info['patient_id'] = by_sample['patient_id'].first() if PATIENT_KEY else [f'Sample_{i}' for i in sample_info.index]
sample_info.index = pd.Index([f'Sample_{i}' for i in sample_info.index], name='sample_id')

# 注意：占比以有 NICHES 标签的细胞数为分母，与旧 compare_niche_groups 一致
labeled = obs[NICHE_KEY].notna()
if not labeled.any():
    raise ValueError(f'{NICHE_KEY} 没有可用的 Niche 标签')
original_categories = adata_sp.obs[NICHE_KEY]
if isinstance(original_categories.dtype, pd.CategoricalDtype):
    niche_order = original_categories.cat.categories.astype(str).tolist()
else:
    niche_order = sorted(obs.loc[labeled, NICHE_KEY].astype(str).unique())

counts = pd.crosstab(
    obs.loc[labeled, 'sample_code'],
    obs.loc[labeled, NICHE_KEY].astype(str)
).reindex(index=range(len(sample_info)), columns=niche_order, fill_value=0)
counts.index = sample_info.index
counts.columns.name = 'niche'
sample_info['labeled_cells'] = counts.sum(axis=1)
sample_info['label_coverage_percent'] = sample_info['labeled_cells'] / sample_info['total_cells'] * 100
sample_info['included'] = (
    sample_info['group'].notna() & sample_info['patient_id'].notna()
    & (sample_info['labeled_cells'] >= MIN_NICHE_CELLS_PER_SPOT)
)
sample_info['exclude_reason'] = np.select(
    [sample_info['group'].isna(), sample_info['patient_id'].isna(), sample_info['labeled_cells'] < MIN_NICHE_CELLS_PER_SPOT],
    ['missing_group', 'missing_patient_id', 'too_few_labeled_cells'],
    default='included'
)
sample_info.to_csv(OUT / 'sample_QC_including_excluded.csv')
print('样本级 QC:')
print(sample_info[['group','patient_id','total_cells','labeled_cells','label_coverage_percent','included','exclude_reason']].head(15))

included = sample_info.loc[sample_info['included']].copy()
if included.empty:
    raise ValueError('没有符合条件的样本/spot。检查分组、样本ID和 NICHES 标签。')
sample_counts = counts.loc[included.index].copy()
sample_percent = sample_counts.div(sample_counts.sum(axis=1), axis=0) * 100
sample_counts.to_csv(OUT / 'sample_niche_counts.csv')
sample_percent.to_csv(OUT / 'sample_niche_percent.csv')
included.join(sample_percent).to_csv(OUT / 'sample_niche_percent_with_metadata.csv')

# %% 2. 患者为独立统计单位：同一患者同组多个 spot 聚合后求百分比
# 如果 PATIENT_KEY=None，则每个 spot 默认是一名独立患者。
# 若一人多 spot，合并规则是 sum(niche_counts)/sum(all_labeled_cells)：按细胞数加权。
# 这与旧版简单平均各 spot 的百分比不同，但更适合作为聚合后的相对丰度。
unit_counts = sample_counts.groupby(
    [included['patient_id'].astype(str), included['group'].astype(str)],
    observed=True, sort=False
).sum()
unit_counts.index = unit_counts.index.set_names(['patient_id','group'])
patient_percent = unit_counts.div(unit_counts.sum(axis=1), axis=0) * 100
patient_long = patient_percent.reset_index().melt(
    id_vars=['patient_id','group'], var_name='Niche', value_name='percent'
)
patient_percent.to_csv(OUT / 'patient_group_niche_percent.csv')
patient_long.to_csv(OUT / 'patient_group_niche_percent_long.csv', index=False)

if not PAIRED:
    patient_group_numbers = patient_percent.reset_index().groupby('patient_id')['group'].nunique()
    if (patient_group_numbers > 1).any():
        raise ValueError('同一患者出现在多个临床组，不能作为非配对独立样本；请检查分组或设置 PAIRED=True。')

groups = sorted(patient_long['group'].unique().tolist()) if GROUP_ORDER is None else list(GROUP_ORDER)
if set(groups) != set(patient_long['group'].unique()) or len(set(groups)) != len(groups):
    raise ValueError(f'GROUP_ORDER 与实际临床组不一致: {patient_long.group.unique().tolist()}')
if len(groups) < 2:
    raise ValueError(f'至少需要2个临床分组，目前为 {groups}')
contrasts = list(combinations(groups, 2)) if CONTRASTS is None else list(CONTRASTS)
for a,b in contrasts:
    if a == b or a not in groups or b not in groups:
        raise ValueError(f'无效的组间比较: {a}, {b}')
print('患者/样本分组数量:')
print(patient_percent.reset_index().groupby('group')['patient_id'].nunique().reindex(groups))

# %% 3. 患者水平差异检验 + 全部 Niche/组对 BH-FDR
stats_rows = []
for group_a, group_b in contrasts:
    for niche in niche_order:
        dfa = patient_long.loc[(patient_long['group'] == group_a) & (patient_long['Niche'] == niche), ['patient_id','percent']]
        dfb = patient_long.loc[(patient_long['group'] == group_b) & (patient_long['Niche'] == niche), ['patient_id','percent']]
        if PAIRED:
            joined = dfa.merge(dfb, on='patient_id', suffixes=('_a','_b'), validate='one_to_one')
            x = joined['percent_a'].to_numpy(dtype=float)
            y = joined['percent_b'].to_numpy(dtype=float)
        else:
            x = dfa['percent'].to_numpy(dtype=float)
            y = dfb['percent'].to_numpy(dtype=float)
        n_a, n_b = len(x), len(y)
        if min(n_a, n_b) < MIN_REPLICATES:
            pvalue, status = np.nan, 'insufficient_replicates'
        elif np.allclose(x, y) if PAIRED else np.allclose(np.r_[x,y], x[0]):
            pvalue, status = 1.0, 'identical_values'
        elif PAIRED:
            pvalue, status = float(wilcoxon(x, y, alternative='two-sided', zero_method='wilcox').pvalue), 'tested'
        else:
            pvalue, status = float(mannwhitneyu(x, y, alternative='two-sided', method='auto').pvalue), 'tested'
        stats_rows.append({
            'Niche':niche, 'group_A':group_a, 'group_B':group_b,
            'n_A':n_a, 'n_B':n_b, 'mean_A_percent':float(np.mean(x)) if n_a else np.nan,
            'mean_B_percent':float(np.mean(y)) if n_b else np.nan,
            'median_A_percent':float(np.median(x)) if n_a else np.nan,
            'median_B_percent':float(np.median(y)) if n_b else np.nan,
            'delta_mean_pp':float(np.mean(y)-np.mean(x)) if min(n_a,n_b) else np.nan,
            'delta_median_pp':float(np.median(y)-np.median(x)) if min(n_a,n_b) else np.nan,
            'pvalue':pvalue, 'status':status,
        })

stats_df = pd.DataFrame(stats_rows)
stats_df['FDR'] = np.nan
mask = stats_df['pvalue'].notna()
if mask.any():
    stats_df.loc[mask, 'FDR'] = multipletests(stats_df.loc[mask,'pvalue'], method='fdr_bh')[1]
stats_df['significant_FDR05'] = stats_df['FDR'] < ALPHA
stats_df['higher_mean_group'] = np.where(
    stats_df['delta_mean_pp'] > 0, stats_df['group_B'],
    np.where(stats_df['delta_mean_pp'] < 0, stats_df['group_A'], 'equal')
)
stats_df = stats_df.sort_values(['FDR','pvalue'], na_position='last').reset_index(drop=True)
stats_df.to_csv(OUT / 'NICHES_group_statistics.csv', index=False)
print(stats_df[['Niche','group_A','group_B','n_A','n_B','mean_A_percent','mean_B_percent','delta_mean_pp','pvalue','FDR']].to_string(index=False))
print('FDR < 0.05 的组间比较:', stats_df['significant_FDR05'].sum())

# %% 4. 按患者等权平均后，绘制不同组 Niche 总体丰度
mean_percent = patient_percent.reset_index().groupby('group')[niche_order].mean().reindex(groups)
median_percent = patient_percent.reset_index().groupby('group')[niche_order].median().reindex(groups)
mean_percent.to_csv(OUT / 'group_mean_niche_percent.csv')
median_percent.to_csv(OUT / 'group_median_niche_percent.csv')
ax = mean_percent.plot.bar(stacked=True, figsize=(max(8, 1.5*len(groups)),5), colormap='tab20', width=0.72)
ax.set_ylim(0,100)
ax.set_xlabel(GROUP_KEY)
ax.set_ylabel('Mean patient niche abundance (%)')
ax.legend(title=NICHE_KEY, bbox_to_anchor=(1.02,1),loc='upper left',frameon=False)
ax.figure.tight_layout()
ax.figure.savefig(OUT / 'group_mean_niche_composition.png', dpi=300, bbox_inches='tight')
plt.show()
plt.close(ax.figure)

# %% 5. 每一个 Niche 画组间箱线图 + 每位患者散点（若两组配对则连接）
cols = min(4, len(niche_order))
rows = int(np.ceil(len(niche_order)/cols))
fig, axes = plt.subplots(rows, cols, figsize=(4.3*cols,3.6*rows), squeeze=False)
for ax, niche in zip(axes.flat, niche_order):
    sub = patient_long.loc[patient_long['Niche'] == niche]
    sns.boxplot(data=sub, x='group',y='percent',order=groups,color='#e0e6ef',showfliers=False, ax=ax)
    sns.stripplot(data=sub, x='group',y='percent',order=groups,color='#293440',jitter=0.11,size=4,ax=ax)
    if PAIRED and len(groups)==2:
        p = sub.pivot(index='patient_id',columns='group',values='percent').reindex(columns=groups).dropna()
        for _, vals in p.iterrows():
            ax.plot([0,1], vals.to_numpy(dtype=float), color='#888888',linewidth=0.6, alpha=0.45,zorder=0)
    label = niche
    if len(contrasts)==1:
        stat = stats_df.loc[stats_df['Niche'] == niche].iloc[0]
        label += f'  FDR={stat.FDR:.3g}' if pd.notna(stat.FDR) else '  FDR=NA'
    ax.set_title(label)
    ax.set_xlabel('')
    ax.set_ylabel('Niche abundance (%)')
    ax.set_ylim(bottom=0)
    ax.tick_params(axis='x',labelrotation=25)
for ax in axes.flat[len(niche_order):]:
    ax.set_visible(False)
fig.tight_layout()
fig.savefig(OUT / 'patient_niche_abundance_by_group.png', dpi=300,bbox_inches='tight')
plt.show()
plt.close(fig)

# %% 6. 最终核查与结果路径
print('已保存到:', OUT)
print('sample_niche_percent_with_metadata.csv：每 spot 的 Niche 丰度')
print('patient_group_niche_percent.csv：每患者-每组的 Niche 丰度')
print('NICHES_group_statistics.csv：组间差异检验及 FDR')
print('group_mean_niche_composition.png：组平均组成')
print('patient_niche_abundance_by_group.png：各 Niche 样本散点和统计')
print('注意：这是相对丰度（%），不是每 mm² 的细胞密度，也不能将所有细胞当作独立重复。')
