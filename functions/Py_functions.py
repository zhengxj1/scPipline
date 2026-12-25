# -*- coding: utf-8 -*-
"""
Created on Sat Jan 17 18:52:29 2026

@author: Jing
"""

import pandas as pd
import numpy as np
import scipy.stats as stats
import statsmodels.api as sm
from statsmodels.formula.api import ols
import matplotlib.pyplot as plt
import seaborn as sns

# -*- coding: utf-8 -*-
# ================================================================
# 所有论文统一配色字典（唯一对象：color_maping）
# 与 color_maping_unified.R 完全对应：281 个标签，颜色值完全一致。
# 适用：GNEC / 胃癌 / scRNA-seq / Xenium / CosMx / CODEX / 临床 / 空间分析
# 版本：v1.1（2026-10-31）
# ================================================================

color_maping = {
    # ---- 核心类型与已有固定颜色 ----
    "ASCL1": "#E41A1C",
    "ASCL2": "#984EA3",
    "YAP1": "#377EB8",
    "NEUROD1": "#4DAF4A",
    "GNEC": "#0073C2",
    "TCGA_STAD": "#EFC000",
    "TCGA_Normal": "#008B45",
    "NEC": "#0073C2",
    "PRI": "#EFC000",
    "N": "#008B45",
    "Stemness": "#EFC000",
    "AC": "#008B45",
    "Epithelial": "#1f77b4",
    "Stromal": "#ff7f0e",
    "Fibroblast": "#ff7f0e",
    "Fibro": "#ff7f0e",
    "Endothelial": "#9467bd",
    "T_cell": "#2ca02c",
    "T/NK": "#2ca02c",
    "Myeloid": "#d62728",
    "B_cell": "#8c564b",
    "NK_cell": "#e377c2",
    "Neutrophil": "#882E72",
    "Immune": "#3B3B3BFF",
    "Mast": "#7f7f7f",
    "Pericyte": "#6a3d9a",
    "Plasma": "#bcbd22",
    "SMC": "#FFFF33",
    "Diffused": "#d62728",
    "Intestinal": "#2ca02c",
    "MIX": "#ff7f0e",
    "iCAF": "#d62728",
    "NF": "#2ca02c",
    "myoCAF": "#ff7f0e",
    "mCAF": "#1b5ba4",
    "Cycling_CAF": "#2B3D26",

    # ---- 当前 level1–level6 实际出现的精细注释 ----
    "Ambiguous": "#969696",
    "Unknown": "#D9D9D9",
    "B_cell_Mature": "#845447",
    "B_cell_Naïve": "#C49C94",
    "EC_Capillary": "#AC9CD2",
    "EC_Venous": "#8172B2",
    "EC_Arterial": "#4F2C91",
    "EC_Lymphatic": "#C7B5E3",
    "EC_Cycling": "#9A41B2",
    "CD4+ Tfh/Tph": "#91BF43",
    "CD8+ Tex": "#006D77",
    "CD8+ Tem/Trm": "#1B9E77",
    "Cycling T/NK": "#355C45",
    "NK cells": "#E377C2",
    "Naive/Tcm": "#B2DF8A",
    "Tregs": "#006D2C",
    "GPNMB_Mac": "#A50F15",
    "LYVE1_Mac": "#D6604D",
    "VCAN_Mono": "#F4A582",
    "MKI67_Myeloid": "#67000D",
    "C1QC_TAM": "#CB181D",
    "CD274_Mac": "#C51B7D",
    "FLT3_DC": "#762A83",

    # ---- 常见细胞细分及命名别名 ----
    "Epithelial_cell": "#1f77b4",
    "Epithelial cells": "#1f77b4",
    "Tumor_cell": "#246AB5",
    "Tumor_cells": "#246AB5",
    "Malignant": "#246AB5",
    "Malignant_cell": "#246AB5",
    "Normal_epithelial": "#6BAED6",
    "Neuroendocrine": "#0073C2",
    "NE": "#0073C2",
    "non_NE": "#008B45",
    "Epithelial_AC": "#008B45",
    "Epithelial_NEC": "#0073C2",
    "Epithelial_Stemness": "#EFC000",
    "TN": "#7F7F7F",
    "Stem_cell": "#EFC000",
    "Cycling_Epithelial": "#08306B",
    "EMT_epithelial": "#7E6BA1",
    "T": "#2ca02c",
    "CD4_T": "#66A61E",
    "CD8_T": "#1B9E77",
    "CD4_Tfh": "#91BF43",
    "CD8_Tex": "#006D77",
    "CD8_Tem_Trm": "#1B9E77",
    "Treg": "#006D2C",
    "Tfh": "#91BF43",
    "Tph": "#91BF43",
    "Trm": "#2D6A4F",
    "CD8_Cytotoxic": "#008B8B",
    "Cytotoxic_T": "#008B8B",
    "Cycling_T": "#00441B",
    "NK": "#e377c2",
    "NKT": "#DD3497",
    "B": "#8c564b",
    "Naive_B": "#C49C94",
    "B_cell_Naive": "#C49C94",
    "Memory_B": "#845447",
    "Plasma_cell": "#bcbd22",
    "Plasmablast": "#E6AB02",
    "IgA_Plasma": "#D9C31A",
    "IgG_Plasma": "#9EAD22",
    "Monocyte": "#EF6548",
    "Macrophage": "#C62828",
    "TAM": "#B2182B",
    "SPP1_TAM": "#B2182B",
    "GPNMB_Macrophage": "#A50F15",
    "LYVE1_Macrophage": "#D6604D",
    "C1QC_Macrophage": "#CB181D",
    "TREM2_TAM": "#7F0000",
    "FCN1_Mono": "#EF6548",
    "DC": "#9E0142",
    "cDC1": "#C51B7D",
    "cDC2": "#DE77AE",
    "pDC": "#9970AB",
    "mregDC": "#762A83",
    "Mast_cell": "#7f7f7f",
    "Neutrophils": "#882E72",
    "CAF": "#E67E22",
    "Normal_fibroblast": "#2ca02c",
    "apCAF": "#9467bd",
    "vCAF": "#00A087",
    "pCAF": "#B17BA6",
    "FAP_CAF": "#E76F51",
    "COL1A1_Fibro": "#F4A261",
    "ACTA2_CAF": "#D95F02",
    "CXCL12_CAF": "#E63946",
    "POSTN_CAF": "#B56576",
    "Myofibroblast": "#E76F51",
    "Smooth_muscle": "#FFFF33",
    "VSMC": "#D4C500",
    "Pericytes": "#6a3d9a",
    "EC": "#9467bd",
    "Arterial_EC": "#4F2C91",
    "Venous_EC": "#8172B2",
    "Capillary_EC": "#AC9CD2",
    "Lymphatic_EC": "#C7B5E3",
    "Cycling_EC": "#9A41B2",
    "Unassigned": "#BDBDBD",
    "Unclassified": "#BDBDBD",
    "Other": "#BDBDBD",
    "Doublet": "#444444",

    # ---- 临床分组、队列来源、疾病分型及平台 ----
    "External": "#984EA3",
    "Internal": "#00A087",
    "Primary": "#EFC000",
    "Primary_tumor": "#EFC000",
    "Normal": "#008B45",
    "Adjacent": "#66C2A5",
    "Adjacent_normal": "#66C2A5",
    "Tumor": "#E41A1C",
    "Metastasis": "#984EA3",
    "Metastatic": "#984EA3",
    "LN": "#4DBBD5",
    "Lymph_node": "#4DBBD5",
    "TDLN": "#00A087",
    "Non_TDLN": "#8491B4",
    "NET": "#4DAF4A",
    "MiNEN": "#984EA3",
    "MANEC": "#984EA3",
    "GAC": "#008B45",
    "STAD": "#008B45",
    "SCNEC": "#0073C2",
    "LCNEC": "#4DBBD5",
    "Diffuse": "#d62728",
    "Intestinal_type": "#2ca02c",
    "Mixed": "#ff7f0e",
    "MSI-H": "#D62728",
    "MSI_H": "#D62728",
    "MSIH": "#D62728",
    "MSI-L": "#F3B44B",
    "MSS": "#1F77B4",
    "dMMR": "#D62728",
    "pMMR": "#1F77B4",
    "EBV": "#984EA3",
    "MSI": "#D62728",
    "GS": "#4DAF4A",
    "CIN": "#377EB8",
    "CR": "#006D2C",
    "PR": "#33A02C",
    "SD": "#EFC000",
    "PD": "#D62728",
    "Responder": "#2CA02C",
    "Non-responder": "#D62728",
    "Non_responder": "#D62728",
    "Response": "#2CA02C",
    "Nonresponse": "#D62728",
    "R": "#2CA02C",
    "NR": "#D62728",
    "Pre_treatment": "#1F77B4",
    "Post_treatment": "#D62728",
    "Baseline": "#1F77B4",
    "On_treatment": "#EFC000",
    "Treated": "#D62728",
    "Untreated": "#1F77B4",
    "ICB": "#0073C2",
    "Non_ICB": "#BDBDBD",
    "I": "#E0ECF4",
    "II": "#9EBCDA",
    "III": "#8856A7",
    "IV": "#810F7C",
    "Stage I": "#E0ECF4",
    "Stage II": "#9EBCDA",
    "Stage III": "#8856A7",
    "Stage IV": "#810F7C",
    "Early": "#9EBCDA",
    "Advanced": "#810F7C",
    "T1": "#EFF3FF",
    "T2": "#BDD7E7",
    "T3": "#6BAED6",
    "T4": "#2171B5",
    "TX": "#BDBDBD",
    "N0": "#F7FCF5",
    "N1": "#C7E9C0",
    "N2": "#74C476",
    "N3": "#238B45",
    "NX": "#BDBDBD",
    "M0": "#74C476",
    "M1": "#D62728",
    "MX": "#BDBDBD",
    "G1": "#FEE8C8",
    "G2": "#FDBB84",
    "G3": "#E34A33",
    "G4": "#B30000",
    "Well": "#FEE8C8",
    "Moderate": "#FDBB84",
    "Poor": "#E34A33",
    "HER2+": "#C51B7D",
    "HER2-": "#4A90C3",
    "EBV+": "#984EA3",
    "EBV-": "#1F77B4",
    "PD-L1+": "#D62728",
    "PD-L1-": "#1F77B4",
    "Positive": "#D62728",
    "Negative": "#1F77B4",
    "High": "#D62728",
    "Low": "#1F77B4",
    "Intermediate": "#EFC000",
    "Alive": "#2CA02C",
    "Dead": "#D62728",
    "Event": "#D62728",
    "Censored": "#2CA02C",
    "Male": "#377EB8",
    "Female": "#E377C2",
    "Other/Unknown": "#BDBDBD",
    "Xenium": "#0073C2",
    "CosMx": "#E64B35",
    "CODEX": "#00A087",
    "Visium": "#7E6148",
    "Visium_HD": "#B09C85",
    "scRNA-seq": "#3C5488",
    "snRNA-seq": "#8491B4",
    "Bulk_RNA": "#F39B7F",

    # ---- 空间区域及免疫状态 ----
    "Tumor_core": "#B2182B",
    "Tumor_boundary": "#EF8A62",
    "Tumor_edge": "#EF8A62",
    "Invasive_margin": "#D6604D",
    "Intratumoral": "#D6604D",
    "Peritumoral": "#4393C3",
    "Normal_region": "#5AAE61",
    "Stromal_region": "#FDB863",
    "Interface": "#9970AB",
    "Necrosis": "#636363",
    "Perivascular": "#00A087",
    "Immune_inflamed": "#1A9850",
    "Immune_excluded": "#FDAE61",
    "Immune_desert": "#D73027",
    "TLS": "#756BB1",
    "Mature_TLS": "#54278F",
    "Immature_TLS": "#B3A2D5",

    # ---- 空间生态位编号（仅用于同一聚类定义的生态位） ----
    "CN_00": "#66C2A5",
    "CN_01": "#FC8D62",
    "CN_02": "#8DA0CB",
    "CN_03": "#E78AC3",
    "CN_04": "#A6D854",
    "CN_05": "#FFD92F",
    "CN_06": "#E5C494",
    "CN_07": "#B3B3B3",
    "CN_08": "#1B5BA4",
    "CN_09": "#E95217",
    "CN_10": "#F7AB56",
    "CN_11": "#269C39",
    "CN_12": "#8DC151",
    "CN_13": "#DA000E",
    "CN_14": "#D0498A",
    "CN_15": "#D3D6E8",
}

# 使用示例：
# import seaborn as sns
# sns.boxplot(data=df, x="level6", y="score", hue="level6", palette=color_maping)
# import scanpy as sc
# sc.pl.umap(adata, color="level6", palette=color_maping)
# missing = set(adata.obs["level6"].dropna().astype(str)) - set(color_maping)

def compare_cell_proportions(
    adata,
    celltype_col="secondtype",
    group_col="Patho",
    sample_col="orig.ident",
    test_method="wilcox",
    fill_colors=None
):
    # 1. 前面的数据清洗、比例计算和之前完全一样
    required_cols = [celltype_col, group_col, sample_col]
    missing_cols = [col for col in required_cols if col not in adata.obs.columns]
    if missing_cols:
        raise ValueError(f"adata.obs 中缺少以下列: {missing_cols}")
    
    meta = adata.obs[required_cols].copy()
    meta.columns = ['celltype', 'group', 'sample']
    meta = meta.dropna(subset=['sample', 'group', 'celltype'])
    meta['group'] = meta['group'].astype(str)
    meta['sample'] = meta['sample'].astype(str)
    meta['celltype'] = meta['celltype'].astype(str)
    
    n_df = meta.groupby(['sample', 'group', 'celltype']).size().reset_index(name='n')
    total_df = meta.groupby('sample').size().reset_index(name='total')
    prop_df = pd.merge(n_df, total_df, on='sample')
    prop_df['proportion'] = prop_df['n'] / prop_df['total']
    
    samples = prop_df[['sample', 'group']].drop_duplicates()
    celltypes = prop_df['celltype'].unique()
    
    full_grid = pd.MultiIndex.from_product([samples['sample'].unique(), celltypes], names=['sample', 'celltype']).to_frame(index=False)
    full_grid = pd.merge(full_grid, samples, on='sample', how='left')
    
    prop_complete = pd.merge(full_grid, prop_df[['sample', 'celltype', 'n', 'proportion']], on=['sample', 'celltype'], how='left')
    prop_complete['n'] = prop_complete['n'].fillna(0)
    prop_complete['proportion'] = prop_complete['proportion'].fillna(0.0)
    
    groups = prop_complete['group'].unique()
    n_groups = len(groups)
    if n_groups < 2:
        raise ValueError("分组数量小于 2，无法进行组间比较！")
    
    # 2. 绘图
    plt.figure(figsize=(max(9, len(celltypes) * 1.0), 6))
    sns.set_theme(style="ticks")
    
    if fill_colors is None:
        if n_groups == 2:
            fill_colors = ["#4E79A7", "#E15759"]
        else:
            palette = sns.color_palette("tab10", n_groups)
            fill_colors = [f"#{int(r*255):02x}{int(g*255):02x}{int(b*255):02x}" for r, g, b in palette]

    ax = sns.boxplot(
        data=prop_complete,
        x='celltype',
        y='proportion',
        hue='group',
        palette=fill_colors,
        fliersize=0,
        boxprops=dict(alpha=0.8)
    )
    
    sns.stripplot(
        data=prop_complete,
        x='celltype',
        y='proportion',
        hue='group',
        dodge=True,
        color='black',
        size=4,
        alpha=0.7,
        jitter=0.15,
        legend=False
    )
    
    # 3. 使用 statannotations 自动在图上添加显著性 P 值横线和星号
    if n_groups == 2:
        # 为每一种细胞类型构建两组之间的比较对
        pairs = [((ct, groups[0]), (ct, groups[1])) for ct in celltypes]
        
        annotator = Annotator(ax, pairs, data=prop_complete, x='celltype', y='proportion', hue='group')
        annotator.configure(test='Mann-Whitney', text_format='star', loc='top', verbose=2)
        annotator.apply_and_annotate()

    plt.title(f"Cell Proportion Comparison ({celltype_col})", fontsize=12, fontweight='bold')
    plt.xlabel("Cell Types", fontsize=11, fontweight='bold')
    plt.ylabel("Proportion per Sample", fontsize=11, fontweight='bold')
    plt.xticks(rotation=45, ha='right', fontweight='bold')
    plt.legend(title=group_col, bbox_to_anchor=(1.02, 1), loc='upper left')
    
    sns.despine()
    plt.tight_layout()
    plt.show()
    
    return prop_complete



color_mapping = {
    # --- 基因/Marker ---
    "ASCL1": "#E41A1C",
    "ASCL2": "#984EA3",
    "YAP1":  "#377EB8",
    "NEUROD1": "#4DAF4A",

    # --- 样本分组 (Sample Groups) ---
    "GNEC": "#0073C2", 
    "TCGA_STAD": "#EFC000", 
    "TCGA_Normal": "#008B45",
    "NEC": "#0073C2", 
    "PRI": "#EFC000", 
    "N": "#008B45",

    # --- 细胞类型 (Cell Types) ---
    "Epithelial": '#1f77b4',
    'Mast': '#7f7f7f',
    "Stromal": '#ff7f0e',
    "Endothelial": '#9467bd',
    "T_cell": '#2ca02c', 
    "Myeloid": '#d62728',
    "B_cell": '#8c564b',
    "Neutrophil": "#882E72",
    "Immune": "#3B3B3B", # 注意：颜色代码最好统一长度，这里去掉了FF透明度以便兼容

}


def clean_obs_for_h5ad(adata):

    for col in adata.obs.columns:

        s = adata.obs[col]

        # categorical 保留
        if isinstance(s.dtype, pd.CategoricalDtype):
            continue

        # bool / int / float 本身没问题
        if (
            pd.api.types.is_numeric_dtype(s.dtype)
            or pd.api.types.is_bool_dtype(s.dtype)
        ):
            continue

        # object/string：尝试数值化
        numeric = pd.to_numeric(s, errors="coerce")

        n_nonnull = s.notna().sum()
        n_numeric = numeric.notna().sum()

        if n_nonnull > 0 and n_numeric / n_nonnull >= 0.95:

            adata.obs[col] = numeric

        else:

            # 所有非数值类型统一转成普通字符串
            adata.obs[col] = s.map(
                lambda x: str(x) if pd.notna(x) else pd.NA
            ).astype("string")

    # obs_names / var_names 也强制为字符串
    adata.obs_names = adata.obs_names.astype(str)
    adata.var_names = adata.var_names.astype(str)

    return adata


def remove_small_batches(adata, batch_key, min_cells):
    cell_counts = adata.obs[batch_key].value_counts()
    valid_batches = cell_counts[cell_counts >= min_cells].index
    adata_filtered = adata[adata.obs[batch_key].isin(valid_batches)].copy()
    return adata_filtered

def select_celltypes(adata, batch, selected_celltypes):
    selected_cells = adata.obs[batch].isin(selected_celltypes)
    adata_subset = adata[selected_cells]
    return adata_subset

def exclude_celltypes(adata,  batch, selected_celltypes):
    unselected_cells = ~adata.obs[batch].isin(selected_celltypes)
    adata_subset = adata[unselected_cells].copy()
    return adata_subset

def celltype_celltype_table(adata, celltype1, celltype2):
    celltype_counts = adata.obs[celltype1].value_counts()
    table_df = pd.DataFrame(index=celltype_counts.index)
    table_df['Total Counts'] = celltype_counts.values
    celltype2_counts = adata.obs.groupby([celltype1, celltype2]).size().unstack(fill_value=0)
    table_df = pd.concat([table_df, celltype2_counts], axis=1)
    return table_df

def merge_celltypes(adata, column, source, target, inplace=True):
    """将 obs[column] 中的 source 类型合并为 target。"""
    if column not in adata.obs:
        raise KeyError(f"找不到注释列：{column}")

    result = adata if inplace else adata.copy()
    sources = [source] if isinstance(source, str) else list(source)

    labels = result.obs[column].copy()
    mask = labels.isin(sources)

    if isinstance(labels.dtype, pd.CategoricalDtype):
        if target not in labels.cat.categories:
            labels = labels.cat.add_categories([target])
        labels.loc[mask] = target
        labels = labels.cat.remove_unused_categories()
    else:
        labels.loc[mask] = target

    result.obs[column] = labels
    print(f"已将 {int(mask.sum())} 个细胞从 {sources} 合并为 {target}")
    return result

def merge_adata_metadata(adata, metadata):
    metadata.index = metadata.index.astype(str)
    common_cells = adata.obs_names.intersection(metadata.index)
    adata_filtered = adata[common_cells].copy()
    adata_filtered.obs = adata_filtered.obs.drop(columns=metadata.columns.intersection(adata_filtered.obs.columns))
    adata_filtered.obs = adata_filtered.obs.join(metadata.loc[common_cells])
    return adata_filtered

def remove_duplicate_cells(adata):
    duplicate_indices = adata.obs.index[adata.obs.index.duplicated()]
    mask = ~adata.obs.index.isin(duplicate_indices)
    adata_unique = adata[mask].copy()
    return adata_unique

def merge_clinical(adata, clinical_df, on='orig.ident'):
    if on not in adata.obs.columns:
        raise ValueError(f"adata.obs 中找不到关联列: {on}")
    if on not in clinical_df.columns:
        raise ValueError(f"临床信息表中找不到关联列: {on}")

    # 2. 统一数据类型，防止因为 '1' (str) 和 1 (int) 导致匹配失败
    clinical_df[on] = clinical_df[on].astype(str)
    adata.obs[on] = adata.obs[on].astype(str)

    # 3. 处理重复列：从 adata.obs 中找出除了关联键以外的重复列名
    # 找出 clinical_df 和 adata.obs 共同拥有的列
    common_columns = clinical_df.columns.intersection(adata.obs.columns)
    # 排除掉用来连接的 'on' 列，剩下的就是需要被覆盖的旧列
    cols_to_drop = [c for c in common_columns if c != on]
    
    if cols_to_drop:
        print(f"以下列将被临床信息表覆盖: {cols_to_drop}")
        # 在 adata.obs 中删除这些旧列
        adata.obs = adata.obs.drop(columns=cols_to_drop)

    # 4. 执行合并 (Left Join)
    # 此时 adata.obs 已经没有重名列了，merge 不会产生 _x, _y 后缀
    new_obs = adata.obs.merge(clinical_df, on=on, how='left')

    # 5. 极其重要：恢复细胞名索引
    # pandas merge 会丢失原始的 index，必须手动接回来
    new_obs.index = adata.obs_names
    
    adata.obs = new_obs
    return adata

import numpy as np
import pandas as pd
import copy
from scipy import sparse

def transfer_adata(data1, data2, copy_obsp=True, copy_uns=True, copy_gene=False):
    """将 data1 的信息覆盖到 data2，保留 data2.X、data2.raw。"""
    assert data1.obs_names.is_unique and data2.obs_names.is_unique
    assert data1.n_obs == data2.n_obs, "两个对象细胞数量不同"
    idx = data1.obs_names.get_indexer(data2.obs_names)
    assert (idx >= 0).all(), "两个对象的细胞 ID 不完全一致"

    # 1. obs：同名覆盖，按细胞 ID 对齐
    for col in data1.obs.columns:
        data2.obs[col] = data1.obs[col].reindex(data2.obs_names).copy()

    # 2. obsm：降维、空间坐标等
    for key, value in data1.obsm.items():
        data2.obsm[key] = (
            value.iloc[idx].copy()
            if isinstance(value, pd.DataFrame)
            else value[idx].copy()
        )

    # 3. obsp：邻接矩阵、距离矩阵等
    if copy_obsp:
        for key, value in data1.obsp.items():
            if sparse.issparse(value):
                data2.obsp[key] = value.tocsr()[idx, :][:, idx].copy()
            else:
                data2.obsp[key] = np.asarray(value)[np.ix_(idx, idx)].copy()

    # 4. uns：聚类结果及分析参数等
    if copy_uns:
        for key, value in data1.uns.items():
            data2.uns[key] = copy.deepcopy(value)

    # 5. 可选：基因相关信息
    if copy_gene:
        assert data1.var_names.is_unique and data2.var_names.is_unique
        assert data1.n_vars == data2.n_vars
        vidx = data1.var_names.get_indexer(data2.var_names)
        assert (vidx >= 0).all(), "两个对象基因不完全一致"
        for col in data1.var.columns:
            data2.var[col] = data1.var[col].reindex(data2.var_names).copy()
        for key, value in data1.varm.items():
            data2.varm[key] = value.iloc[vidx].copy() if isinstance(value, pd.DataFrame) else value[vidx].copy()
        for key, value in data1.varp.items():
            data2.varp[key] = value.tocsr()[vidx, :][:, vidx].copy() if sparse.issparse(value) else np.asarray(value)[np.ix_(vidx, vidx)].copy()
        for key, value in data1.layers.items():
            data2.layers[key] = value[idx, :][:, vidx].copy()

    print(f"转移完成：{data1.n_obs:,} 个细胞")
    print("obs:", len(data2.obs.columns), "列")
    print("obsm:", list(data2.obsm.keys()))
    print("obsp:", list(data2.obsp.keys()))
    return data2

# %% 4.0 直接接 0. Setup.py。只需加载本文件一次，之后仅调用 plot_cn_pairwise。
"""CN 构成比较。只读 adata_sp.obs 或 DataFrame，不修改原对象、配色定义或原分析文件。
已有比例长表可单独调用 pairwise_mwu。完整流程的五参数示例见文件末尾。
版式微调在 4.5 与 plot_cn()。过滤与检验参数集中在 compare_cn() 的调用处。
"""
from pathlib import Path
from itertools import combinations
import re
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, kruskal


def plot_cn_pairwise(adata_sp, group_key="class", sample_key="orig.ident",
                     cn_key="NICHES", exclude_cn=()):
    """直接出图。exclude_cn 可为单个 CN、多个 CN 的列表、空列表或 None。
    统计口径沿用 GNEC 参考图。全分组纳入，按实际出现的组生成全部组对。
    %run -i 时沿用当前内核的 OUT、color_maping 和 SHOW_PLOTS。
    返回 result["pairwise"]、result["joint"]、result["qc"] 等及输出目录。
    """
    obs = getattr(adata_sp, "obs", adata_sp)
    missing = [k for k in (group_key, sample_key, cn_key) if k not in obs.columns]
    if missing:
        raise KeyError(f"缺少列 {missing}")
    # 仅取实际观测到的组，避免把未使用的分类水平当作空组。
    labels = obs[group_key]
    observed = list(labels.dropna().unique())
    if isinstance(labels.dtype, pd.CategoricalDtype) and labels.cat.ordered:
        observed = [g for g in labels.cat.categories if g in observed]
    names = {}
    for x in observed:
        label = str(x).strip()
        names.setdefault(label.casefold(), label)
    preferred = ["AC", "NEC", "Stemness"]
    groups = [g for g in preferred if g.casefold() in names]
    groups += [name for key, name in names.items() if key not in {"ac", "nec", "stemness"}]
    if exclude_cn is None:
        exclude_cn = []
    if isinstance(exclude_cn, str):
        exclude_cn = [exclude_cn]
    removed = sorted({_cn_name(x) for x in exclude_cn})
    suffix = "without_" + "_".join(removed) if removed else "all_CN"
    tag = re.sub(r"[^\w.-]+", "_", f"{group_key}_{sample_key}_{cn_key}_{suffix}")
    folder = Path(globals().get("OUT", ".")) / "04_Niche_abundance_pairwise" / tag
    result = compare_cn(
        adata_sp, sample_key=sample_key, group_key=group_key, niche_key=cn_key,
        group_order=groups, exclude=removed, min_cells=30, min_n=3,
        permutations=9999, seed=42, output_dir=folder, plot=True,
    )
    result["output_dir"] = folder.resolve()
    print("样本量", result["settings"]["n"], "输出目录", result["output_dir"])
    return result


# %% 4.1 已有百分比长表时可直接使用以下函数
def pairwise_mwu(data, *, sample_key="sample", group_key="group", feature_key="niche",
                 value_key="abundance_pct", group_order=None, min_n=3):
    """每个特征逐对比较。输入一行一个样本 × 特征，百分比为 0–100，不读细胞级行。
    返回双侧原始 P、两组 n、中位数差（百分点）和 Cliff's delta，方向为前组减后组。
    缺测保留为 NA，按特征剔除；真实的零务必在输入表中显式保留为 0。
    """
    d = data[[sample_key, group_key, feature_key, value_key]].copy()
    d.columns = ["sample", "group", "niche", "pct"]
    if d.empty or d[["sample", "group", "niche"]].isna().any().any():
        raise ValueError("需要非空长表，样本、分组和特征标识不能缺失")
    if d.duplicated(["sample", "niche"]).any() or d.groupby("sample", observed=True).group.nunique().gt(1).any():
        raise ValueError("一个样本只能属于一组，每个样本 × 特征只能有一行。请先汇总或检查样本 ID")
    d["pct"] = pd.to_numeric(d.pct, errors="raise")
    if not d.pct.dropna().between(0, 100).all():
        raise ValueError("请传入 0–100 的有限百分比")
    groups = list(pd.unique(d.group) if group_order is None else group_order)
    if len(set(groups)) != len(groups) or len(groups) < 2 or set(groups) != set(d.group):
        raise ValueError("group_order 需与表中分组一一对应，至少两组。仅比较子集时请先筛选")
    if not isinstance(min_n, (int, np.integer)) or min_n < 2:
        raise ValueError("min_n 必须是至少为 2 的整数")
    rows = []
    for cn, block in d.groupby("niche", observed=True, sort=False):
        values = {g: block.loc[block.group == g, "pct"].dropna().to_numpy(float) for g in groups}
        for a, b in combinations(groups, 2):
            x, y = values[a], values[b]
            n1, n2 = len(x), len(y)
            m1, m2 = (np.median(v) if len(v) else np.nan for v in (x, y))
            u = p = delta = np.nan
            if min(n1, n2) >= min_n:
                u, p = mannwhitneyu(x, y, alternative="two-sided",
                                    method="asymptotic", use_continuity=True)
                delta = 2 * u / (n1 * n2) - 1
            rows.append(dict(niche=cn, group1=a, group2=b, n1=n1, n2=n2,
                             median1_pct=m1, median2_pct=m2, difference_pp=m1-m2,
                             cliffs_delta=delta, U=u, p_raw=p,
                             status="ok" if np.isfinite(p) else "insufficient_n"))
    return pd.DataFrame(rows)


# %% 4.2 从逐细胞注释，或一行一个样本的 CN 原始计数宽表，构建同一份分母
def _cn_name(label):
    text = str(label).strip()
    m = re.fullmatch(r"CN[ _-]?(\d+)", text, re.I)
    return f"CN_{int(m[1]):02d}" if m else text


def _cn_input(data, sample_key, group_key, niche_key, group_order, exclude,
              min_cells, count_cols, stratum_key):
    obs = getattr(data, "obs", data)
    if not isinstance(obs, pd.DataFrame):
        raise TypeError("请传入 AnnData、adata_sp.obs 或 DataFrame")
    if not isinstance(min_cells, (int, np.integer)) or min_cells < 1:
        raise ValueError("min_cells 必须为正整数")
    if sample_key == group_key or (count_cols is None and niche_key in (sample_key, group_key)):
        raise ValueError("样本、分组、CN 应为不同列")
    def clean(key):
        return obs[key].astype("string").str.strip().replace("", pd.NA).reset_index(drop=True)
    ids, labels = clean(sample_key), clean(group_key)
    if ids.isna().any() or labels.isna().any():
        raise ValueError("样本或组名缺失，请明确处理后重试。CN 缺失单独统计")
    if stratum_key is not None:
        layer = clean(stratum_key)
        if layer.isna().any():
            raise ValueError("平台或玻片 ID 缺失")
        ids = layer + "::" + ids
    elif "tech_std" in obs or "tech" in obs:
        tech = clean("tech_std" if "tech_std" in obs else "tech")
        if tech.groupby(ids).nunique().gt(1).any():
            raise ValueError("不同平台出现同名样本，请核对后使用全局唯一 ID 或传入 stratum_key")
    names = list(pd.unique(labels)) if group_order is None else list(group_order)
    groups = [str(s).strip() for s in names]
    lookup = {g.casefold(): g for g in groups}
    if len(lookup) < 2 or len(lookup) != len(groups) or "" in groups:
        raise ValueError("请指定至少两个不重复的组名")
    labels = labels.str.casefold().map(lookup)
    if labels.isna().any():
        raise ValueError("存在 group_order 之外的组。请显式筛选所需组或补足 group_order")
    if labels.groupby(ids).nunique().gt(1).any():
        raise ValueError("同一个样本跨组，请核对样本 ID，勿把多个 core 合并到不同组")
    group = labels.groupby(ids).first().sort_index().rename("group")
    group.index.name = "sample"
    if count_cols is None:
        raw = clean(niche_key)
        raw = raw.mask(raw.str.casefold().eq("unassigned"))
        mapping = {x: _cn_name(x) for x in raw.dropna().unique()}
        cn = raw.map(mapping)
        counts = pd.crosstab(ids, cn).reindex(group.index, fill_value=0)
        missing = cn.isna().groupby(ids).sum()
    else:
        cols = list(count_cols)
        if ids.duplicated().any() or not cols or len(set(cols)) != len(cols):
            raise ValueError("计数宽表要求每样本一行，并显式指定不重复的 CN 计数列")
        x = obs[cols].to_numpy(dtype=float)
        if not (np.isfinite(x).all() and (x >= 0).all() and (x == np.floor(x)).all()):
            raise ValueError("宽表只能传非负整数原始计数，不能传比例、缺失值或标准化值")
        mapping = {c: _cn_name(c) for c in cols}
        counts = pd.DataFrame(x.astype("int64"), index=ids, columns=list(mapping.values()))
        counts = counts.T.groupby(level=0).sum().T.reindex(group.index)
        missing = pd.NA  # 宽表没有未分配行的信息，不能推定为 0
    removed = {_cn_name(c) for c in ([exclude] if isinstance(exclude, str) else exclude)}
    if removed.difference(counts.columns):
        raise ValueError(f"待剔除的标签不存在 {sorted(removed.difference(counts.columns))}，请核对 exclude")
    niches = sorted(set(counts.columns) - removed)
    if len(niches) < 2:
        raise ValueError("组成分析需要分母中至少两种 CN")
    kept = counts[niches].copy()
    qc = pd.DataFrame({"group": group, "unassigned": missing, "assigned": counts.sum(axis=1),
                       "excluded_cells": counts.sum(axis=1)-kept.sum(axis=1),
                       "denominator": kept.sum(axis=1)})
    qc.index.name = "sample"
    qc["keep"] = qc.denominator >= min_cells
    qc["reason"] = np.where(qc.keep, "included", f"remaining_cells_below_{min_cells}")
    kept = kept.loc[qc.keep]
    kept.index.name = "sample"
    group = group.loc[kept.index]
    if set(group) != set(groups):
        raise ValueError(f"过滤后缺少组 {sorted(set(groups)-set(group))}。请核对样本标签和 min_cells")
    return kept, group, groups, qc.reset_index(), mapping


# %% 4.3 组成整体检验，对应 A。按全局样本顺序取子集，每个比较独立重置种子。
def _cn_permanova(counts, group, groups, permutations, seed, min_n):
    """CLR 欧氏距离的单因素 PERMANOVA，附到组质心的距离离散度置换诊断。"""
    if not isinstance(permutations, (int, np.integer)) or permutations < 1:
        raise ValueError("permutations 需为正整数")
    total = counts.sum(axis=1)
    frac = counts.div(total, axis=0).to_numpy(float)
    eps = 0.5 / np.median(total)  # 仅本检验替换零，箱线图、堆叠柱和 U 检验不变
    logs = np.log(np.where(frac == 0, eps, frac))
    clr = logs - logs.mean(axis=1, keepdims=True)
    rows = []
    contrasts = ([tuple(groups)] if len(groups) > 2 else []) + list(combinations(groups, 2))
    for gs in contrasts:
        idx = group.isin(gs)
        lab = pd.Categorical(group[idx], categories=gs).codes
        x = clr[idx]
        x = x - x.mean(axis=0)
        n, k = len(lab), len(gs)
        sizes = np.bincount(lab)
        eye = np.eye(k)
        def pseudo_f(between, within):
            if within == 0:
                return np.inf if between > 0 else np.nan
            return between / within * (n-k) / (k-1)
        def calc(z):
            indicator = eye[z].T
            center = indicator @ x / sizes[:, None]
            dist = np.linalg.norm(x-center[z], axis=1)
            ssb, ssw = sizes @ np.square(center).sum(1), dist @ dist
            avg = indicator @ dist / sizes
            b, w = sizes @ np.square(avg-dist.mean()), np.square(dist-avg[z]).sum()
            return ssb/(ssb+ssw), pseudo_f(ssb, ssw), pseudo_f(b, w)
        status = "insufficient_n" if sizes.min() < min_n else ("constant" if not np.ptp(x, axis=0).any() else "ok")
        r2 = f = fd = p = pdsp = np.nan
        if status == "ok":
            r2, f, fd = calc(lab)
            rng = np.random.default_rng(seed)
            sim = np.array([calc(rng.permutation(lab))[1:] for _ in range(permutations)])
            def p_perm(v, obs):
                if np.isnan(obs) or np.isnan(v).any():
                    return np.nan
                return (1 + (v >= obs-1e-12).sum()) / (permutations+1)
            p, pdsp = p_perm(sim[:, 0], f), p_perm(sim[:, 1], fd)
        rows.append(dict(groups="|".join(gs), group1=gs[0] if k == 2 else None,
                         group2=gs[1] if k == 2 else None, n=n, R2=r2, F=f, p_raw=p,
                         dispersion_F=fd, dispersion_p_raw=pdsp, zero_replacement=eps,
                         permutations=permutations, seed=seed, status=status))
    return pd.DataFrame(rows)


# %% 4.4 一键分析。未给 output_dir 时仅在内存中返回表格，不写文件。
def compare_cn(data, *, sample_key="orig.ident", group_key="class", niche_key="NICHES",
               group_order=None, exclude=(), min_cells=1, count_cols=None, stratum_key=None,
               min_n=3, permutations=9999, seed=42, output_dir=None, plot=True, **plot_options):
    """data 可传 adata_sp、obs，或指定 count_cols 的原始计数宽表。
    排除 CN 后按剩余细胞数过滤并重算百分比。默认保留全部 CN。每个样本等权。
    plot=False 只保存表格。plot_cn(result, ...) 可在不重做置换的情况下重新排版。
    """
    if count_cols is not None:
        count_cols = list(count_cols)
    exclude = [exclude] if isinstance(exclude, str) else list(exclude)
    counts, group, groups, qc, mapping = _cn_input(
        data, sample_key, group_key, niche_key, group_order, exclude, min_cells, count_cols, stratum_key)
    total = counts.sum(axis=1)
    pct = counts.div(total, axis=0)*100
    if not np.allclose(pct.sum(axis=1), 100, rtol=0, atol=1e-10):
        raise ArithmeticError("样本组成未闭合至 100%")
    parts, global_tests = [], []
    for c in counts:
        block = pd.DataFrame(dict(group=group, niche=c, cells=counts[c], denominator=total,
                                  abundance_pct=pct[c])).reset_index()
        vals = block.groupby("group", observed=True).abundance_pct
        lo, hi = vals.transform("quantile", q=0.25), vals.transform("quantile", q=0.75)
        block["outside_whiskers"] = ~block.abundance_pct.between(lo-1.5*(hi-lo), hi+1.5*(hi-lo))
        parts.append(block.sort_values("group", kind="stable", key=lambda v: v.map(groups.index)))
        arrays = [pct.loc[group == g, c].to_numpy() for g in groups]
        kw = np.nan
        if min(map(len, arrays)) >= min_n:
            kw = kruskal(*arrays).pvalue if pct[c].nunique() > 1 else 1.0
        global_tests.append(dict(niche=c, P_Kruskal_Wallis=kw))
    values = pd.concat(parts, ignore_index=True)
    tests = pairwise_mwu(values, group_order=groups, min_n=min_n)
    joint = _cn_permanova(counts, group, groups, permutations, seed, min_n)
    summary = values.groupby(["niche", "group"], observed=True).agg(
        n=("sample", "size"), zero=("cells", lambda s: (s == 0).sum()),
        mean_pct=("abundance_pct", "mean"), median_pct=("abundance_pct", "median"),
        outside_whiskers=("outside_whiskers", "sum")).reset_index()
    settings = dict(sample_key=sample_key, group_key=group_key, niche_key=niche_key,
                    count_cols=count_cols, stratum_key=stratum_key, group_order=groups,
                    niches=list(counts), exclude=exclude, min_cells=min_cells, min_n=min_n,
                    permutations=permutations, seed=seed, label_map={str(k): v for k, v in mapping.items()},
                    n=group.value_counts().reindex(groups).to_dict())
    result = dict(settings=settings, qc=qc, values=values, summary=summary, pairwise=tests,
                  omnibus=pd.DataFrame(global_tests), joint=joint)
    if output_dir is not None:
        import json
        folder = Path(output_dir) / "tables"
        folder.mkdir(parents=True, exist_ok=True)
        for name, frame in result.items():
            if name != "settings":
                frame.to_csv(folder / f"{name}.csv", index=False, encoding="utf-8-sig")
        (folder/"settings.json").write_text(json.dumps(settings, indent=2, ensure_ascii=False, default=str),
                                             encoding="utf-8")
        if plot:
            plot_cn(result, output_dir, **plot_options)
    return result


# %% 4.5 标注与散点。单独在已有的箱线图上调用 add_pairwise_p 时，在轴上方留出空间。
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from types import SimpleNamespace


def _cn_p_string(p):
    if not np.isfinite(p):
        return "n.d."
    if p == 0:
        return r"$P$ < 1e−300"
    number = f"{p:.3f}" if p >= .1 else f"{p:.4f}" if p >= .001 else f"{p:.2e}".replace("e-0", "e−")
    return r"$P$ = " + number


def add_pairwise_p(ax, tests, group_order, *, positions=None, start_pt=9, step_pt=13,
                   fontsize=6.45, alpha=.05, linewidth=.5):
    """向已有 ax 逐对标注原始 P。tests 必须只含一个特征，列为 group1/group2/p_raw。
    positions 默认为 0,1,2…，原生 Matplotlib 箱线图也可传 [1,2,3]。保持原 y 轴不变。
    """
    groups = list(group_order)
    xs = np.arange(len(groups)) if positions is None else np.asarray(positions)
    if len(xs) != len(groups) or len(set(xs)) != len(groups):
        raise ValueError("positions 需与每个分组的位置一一对应")
    order = sorted(combinations(range(len(groups)), 2), key=lambda ij: ij[1]-ij[0])
    lookup = {frozenset((t.group1, t.group2)): t.p_raw for t in tests.itertuples()}
    expected = {frozenset(pair) for pair in combinations(groups, 2)}
    if len(lookup) != len(tests) or set(lookup) != expected:
        raise ValueError("请传入单个特征全部组对的检验结果，每对恰好一行")
    printed = []
    for level, (i, j) in enumerate(order):
        a, b = groups[i], groups[j]
        p = lookup[frozenset((a, b))]
        y = start_pt + level*step_pt
        # x 为数据坐标，y 锚定轴顶，间距用 pt 固定，不受丰度范围和对数坐标影响。
        trans = ax.get_xaxis_transform()
        def shift(dy):
            return trans + mpl.transforms.ScaledTranslation(0, dy/72, ax.figure.dpi_scale_trans)
        tip = 1 - 1.8 / (72*ax.get_position().height*ax.figure.get_figheight())
        ax.plot([xs[i], xs[i], xs[j], xs[j]], [tip, 1, 1, tip], lw=linewidth, color="#151515",
                transform=shift(y), clip_on=False, solid_capstyle="butt", solid_joinstyle="miter")
        label = _cn_p_string(p)
        ax.text((xs[i]+xs[j])/2, 1, label, transform=shift(y+4.55), fontsize=fontsize,
                ha="center", va="center", weight="bold" if p < alpha else "normal", clip_on=False)
        printed.append(dict(group1=a, group2=b, p_raw=p, printed=label))
    return pd.DataFrame(printed)


def _cn_points(y, span, max_d):
    """仅沿 x 轴排点，不改动任何 y 值。大量并列值在可用宽度内横排。"""
    if len(y) <= 120:
        for diameter in np.arange(max_d, 1.18, -.05):
            gap = diameter + .13
            placed, dx = [], np.zeros(len(y))
            for j in np.argsort(y, kind="stable"):
                near = [(x, z) for x, z in placed if abs(y[j]-z) < gap]
                candidates = [0.]
                for x, z in near:
                    h = np.sqrt(max(0., gap**2-(y[j]-z)**2))+.002
                    candidates.extend((x-h, x+h))
                dx[j] = min((u for u in candidates if all(
                    (u-x)**2+(y[j]-z)**2 >= gap**2-1e-7 for x, z in near)), key=abs)
                placed.append((dx[j], y[j]))
            if np.ptp(dx)+diameter <= span:
                return dx-(dx.max()+dx.min())/2, diameter
    # 密集样本采用确定性横向抖动，可能存在散点重叠。所有点仍各画一次。
    return np.random.default_rng(0).uniform(-.43*span, .43*span, len(y)), min(max_d, 1.15)


def _cn_ticks(peak):
    if peak <= 0:
        return np.linspace(0, 1, 5)
    peak = min(100., peak * 1.025)  # 预留点径，纵轴最大值不超过 100%
    scale = 10.**np.floor(np.log10(peak))
    for limit, steps in [(1, 4), (1.5, 3), (2, 4), (2.5, 5), (3, 3), (4, 4),
                         (5, 5), (6, 3), (8, 4), (10, 4)]:
        if limit*scale >= peak:
            return np.linspace(0, limit*scale, steps+1)


# %% 4.6 拼版与独立子图。重画可只运行 plot_cn(result, ...)，复用已完成的置换。
def plot_cn(result, output_dir, *, stem="CN_pairwise", ncols=None, width_mm=None,
            point_pt=3.05, box_alpha=.22, bracket_step=13, alpha=.05, titles=None,
            singles=True, show=None, allow_draft_font=False):
    """可调列数、总宽、点径、箱体透明度、括号间距、加粗阈值与显示组名。
    titles 仅改显示组名，例如 {"Stemness": "STEMNESS"}，不改变统计与颜色映射。
    """
    # 直接粘贴或 %run -i 时使用当前内核的项目设置。作为模块导入时用同目录原设置。
    if "save_figure" in globals() and "resolve_palette" in globals():
        style = SimpleNamespace(**{k: globals()[k] for k in (
            "set_publication_style", "resolve_palette", "style_ax", "save_figure",
            "PANEL_PT", "TICK_PT", "LEGEND_PT", "LABEL_PT", "NOTE_PT", "AXIS_LW", "DOUBLE_MM")})
    else:
        import project_style as style
    settings, values = result["settings"], result["values"]
    groups, cn = settings["group_order"], settings["niches"]
    names = [None] + cn
    ng = len(groups)
    colors = style.resolve_palette(groups+cn, section="CN")
    labels = [str((titles or {}).get(g, g.upper() if g.casefold() == "stemness" else g)) for g in groups]
    if len(set(labels)) < ng:
        raise ValueError("不同组不能使用相同的显示名称")
    # 每格宽度和图内位置以 pt 计。标准三组时每格 45 mm，四列为 180 mm。
    min_width = max(45, 13 + 10.5*ng)
    max_width = style.DOUBLE_MM if width_mm is None else width_mm
    ncols = min(len(names), max(1, int(max_width//min_width)) if ncols is None else int(ncols))
    if ncols < 1 or max_width <= 0:
        raise ValueError("ncols 和 width_mm 须为正数")
    panel_w = (min_width if width_mm is None and ncols*min_width <= max_width else max_width/ncols)*72/25.4
    left, right, axis_h = 28.8, 5.8, 94.0
    axis_w = panel_w-left-right
    top = 33.0 + (ng*(ng-1)//2-1)*bracket_step
    row_h = top + axis_h + 26.5
    spacing = axis_w/(ng+.12)
    dest = Path(output_dir)/"figures"
    ink = "#151515"
    if spacing < 20:
        raise ValueError("组间空间过窄，请减少 ncols 或增加 width_mm")
    def export(indices, path):
        full = len(indices) > 1
        cols = ncols if full else 1
        width = cols*panel_w
        body = int(np.ceil(len(indices)/cols))*row_h
        key_step = max(49.7 if full else 30.6, 11 + 3.65*max(map(len, cn)))
        per_row = max(1, int(width//key_step))
        lines = int(np.ceil(len(cn)/per_row)) if 0 in indices else 0
        height = body + (lines*10 + (5 if full else 2) if lines else 0)
        fig = plt.figure(figsize=(width/72, height/72), layout="none")
        def text_pt(x, y, label, size, align="center", **kwargs):
            fig.text(x/width, 1-y/height, label, fontsize=size, ha=align, va="center", **kwargs)
        printed, dense = [], []
        for pos, idx in enumerate(indices):
            c = names[idx]
            x0, y0 = (pos % cols)*panel_w, (pos//cols)*row_h
            ax = fig.add_axes([(x0+left)/width, 1-(y0+top+axis_h)/height, axis_w/width, axis_h/height])
            style.style_ax(ax)
            if full:
                letter = chr(65+idx) if idx < 26 else str(idx+1)
                text_pt(x0+3.3, y0+7.6, letter, style.PANEL_PT, "left", weight="bold")
            text_pt(x0+left+axis_w/2, y0+7.6, c or "Composition", style.LABEL_PT+.3, weight="bold")
            sub = values if c is None else values.loc[values.niche == c]
            tab = (result["joint"].dropna(subset=["group1"]) if c is None
                   else result["pairwise"].loc[result["pairwise"].niche == c])
            ticks = _cn_ticks(100 if c is None else sub.abundance_pct.max())
            ax.set(xlim=(-.56, ng-.44), ylim=(0, ticks[-1]), xticks=[], yticks=ticks)
            ax.set_yticklabels([f"{v:g}" for v in ticks], fontsize=style.TICK_PT-.25)
            ax.spines["bottom"].set_zorder(1.6)
            ax.set_ylabel("Mean abundance (%)" if c is None else "Abundance (%)", fontsize=style.LABEL_PT-.3)
            ax.yaxis.set_label_coords(-18.7/axis_w, .5)
            pairs = add_pairwise_p(ax, tab, groups, step_pt=bracket_step,
                                   alpha=alpha, linewidth=style.AXIS_LW, fontsize=style.TICK_PT-.05)
            printed.append(pairs.assign(niche=c or "Composition"))
            blocks = [sub.loc[sub.group == g].sort_values("sample") for g in groups]
            if c is not None:
                ys = [b.abundance_pct.to_numpy() for b in blocks]
                coords = [y*axis_h/ticks[-1] for y in ys]
                diameter = min(_cn_points(v, spacing*.935, point_pt)[1] for v in coords)
                if diameter < 1.18:
                    dense.append(c)
            for i, (g, block) in enumerate(zip(groups, blocks)):
                x = x0+left+spacing*(i+.56)
                text_pt(x, y0+top+axis_h+7.6, labels[i], style.TICK_PT-.35)
                text_pt(x, y0+top+axis_h+16.2, r"$n$ = "+str(block["sample"].nunique()),
                        style.NOTE_PT+.1, color="#404040")
                if c is None:
                    # 组内每个样本等权。分母不同的样本不直接池化。
                    bottom = 0.
                    for k, v in block.groupby("niche").abundance_pct.mean().loc[cn].items():
                        ax.bar(i, v, width=.665, bottom=bottom, color=colors[k], lw=0)
                        bottom += v
                    continue
                shade = (1-box_alpha)+box_alpha*np.array(mpl.colors.to_rgb(colors[g]))
                props = dict(lw=style.AXIS_LW, color=ink)
                # 关闭箱线图内置重复离群点标记，随后画出包括离群值在内的每一枚 core。
                ax.boxplot([ys[i]], positions=[i], widths=.54, whis=1.5, patch_artist=True,
                           manage_ticks=False, showfliers=False, capprops=props, whiskerprops=props,
                           boxprops=dict(edgecolor=ink, facecolor=shade, lw=style.AXIS_LW),
                           medianprops=dict(color=ink, lw=.8, zorder=3.9))
                dx, _ = _cn_points(coords[i], spacing*.935, diameter)
                ax.scatter(i+dx/spacing, ys[i], s=diameter**2, lw=.18, facecolor=colors[g],
                           edgecolor="white", clip_on=False, zorder=4)
        if lines:
            for j, k in enumerate(cn):
                row, col = divmod(j, per_row)
                length = min(len(cn)-row*per_row, per_row)
                x = width/2 + (col-(length-1)/2)*key_step - (15 if full else 13)
                y = body + (6 if full else 4) + 10*row
                fig.add_artist(Rectangle((x/width, 1-(y+2.9)/height), 5.8/width, 5.8/height,
                                         transform=fig.transFigure, facecolor=colors[k], edgecolor="none"))
                text_pt(x+7.8, y, k, style.LEGEND_PT-.1, "left")
        stats = pd.concat(printed, ignore_index=True)
        src = values if full or 0 in indices else sub
        src = src.copy()
        src.attrs.update(settings=settings, colors=colors, p_labels=stats.astype(object).where(stats.notna(), None).to_dict("records"),
                         dense_scatter=dense, alpha_bold=alpha)
        method = "CLR Euclidean PERMANOVA" if 0 in indices else ""
        if full or 0 not in indices:
            method += (" / " if method else "") + "two-sided Mann-Whitney U, asymptotic, continuity correction"
        try:
            qc = style.save_figure(fig, path, src, method=method, correction="Raw P, no adjustment",
                                   notes="Independent sample IDs assumed. Zeros and outliers retained.",
                                   show=show if full else False, close=True, allow_draft_font=allow_draft_font)
        finally:
            plt.close(fig)
        if full:
            stats.to_csv(dest/(stem+"_P.csv"), index=False, encoding="utf-8-sig")
        return qc
    with mpl.rc_context():
        font = style.set_publication_style()
        mpl.rcParams.update({"mathtext.fontset": "custom", "mathtext.rm": font,
                             "mathtext.it": font+":italic", "mathtext.bf": font+":bold",
                             "axes.edgecolor": ink, "axes.labelcolor": ink, "text.color": ink})
        reports = {"combined": export(list(range(len(names))), dest/stem)}
        if singles:
            for i, c in enumerate(names):
                label = c or "Composition"
                prefix = chr(65+i) if i < 26 else str(i+1)
                safe = re.sub(r"[^\w-]", "_", label)
                reports[label] = export([i], dest/"panels"/f"{prefix}_{safe}")
    return reports


# %% 4.7 调用示例。首次加载后，只需要运行一行。
# result = plot_cn_pairwise(adata_sp, "class", "orig.ident", "NICHES", ["CN_00"])
# print(result["pairwise"])   # 单个 CN 两两比较
# print(result["joint"])      # 整体组成的总体、两两比较及离散度诊断
