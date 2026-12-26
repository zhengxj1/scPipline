# -*- coding: utf-8 -*-
"""纯 AnnData 清洗、筛选、注释合并与跨对象迁移工具（不含任何绘图依赖）。"""

from __future__ import annotations

import copy
import numpy as np
import pandas as pd
from scipy import sparse


def clean_obs_for_h5ad(adata):
    """清理 obs 混合类型列，避免保存 h5ad 时报错。"""
    for col in adata.obs.columns:
        s = adata.obs[col]
        if isinstance(s.dtype, pd.CategoricalDtype):
            continue
        if pd.api.types.is_numeric_dtype(s.dtype) or pd.api.types.is_bool_dtype(s.dtype):
            continue

        numeric = pd.to_numeric(s, errors="coerce")
        n_nonnull = s.notna().sum()
        n_numeric = numeric.notna().sum()

        if n_nonnull > 0 and n_numeric / n_nonnull >= 0.95:
            adata.obs[col] = numeric
        else:
            adata.obs[col] = s.map(lambda x: str(x) if pd.notna(x) else pd.NA).astype("string")

    adata.obs_names = adata.obs_names.astype(str)
    adata.var_names = adata.var_names.astype(str)
    return adata


def remove_small_batches(adata, batch_key: str, min_cells: int):
    """过滤细胞数低于 min_cells 的批次或样本。"""
    cell_counts = adata.obs[batch_key].value_counts()
    valid_batches = cell_counts[cell_counts >= min_cells].index
    return adata[adata.obs[batch_key].isin(valid_batches)].copy()


def select_celltypes(adata, batch: str, selected_celltypes):
    """保留指定类别的细胞，返回独立拷贝。"""
    selected_cells = adata.obs[batch].isin(selected_celltypes)
    return adata[selected_cells].copy()


def exclude_celltypes(adata, batch: str, selected_celltypes):
    """剔除指定类别的细胞，返回独立拷贝。"""
    unselected_cells = ~adata.obs[batch].isin(selected_celltypes)
    return adata[unselected_cells].copy()


def celltype_celltype_table(adata, celltype1: str, celltype2: str) -> pd.DataFrame:
    """生成两列注释的交叉计数表及总数列。"""
    celltype_counts = adata.obs[celltype1].value_counts()
    table_df = pd.DataFrame({"Total Counts": celltype_counts.values}, index=celltype_counts.index)
    celltype2_counts = adata.obs.groupby([celltype1, celltype2], observed=False).size().unstack(fill_value=0)
    return pd.concat([table_df, celltype2_counts], axis=1)


def merge_celltypes(adata, column: str, source, target: str, inplace: bool = True):
    """将 obs[column] 中的一个或多个 source 类型合并为 target。"""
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


def merge_adata_metadata(adata, metadata: pd.DataFrame):
    """按细胞 ID（obs_names）取交集并覆盖合并细胞级元数据表。"""
    meta = metadata.copy()
    meta.index = meta.index.astype(str)
    common_cells = adata.obs_names.intersection(meta.index)
    adata_filtered = adata[common_cells].copy()
    overlap = meta.columns.intersection(adata_filtered.obs.columns)
    adata_filtered.obs = adata_filtered.obs.drop(columns=overlap).join(meta.loc[common_cells])
    return adata_filtered


def remove_duplicate_cells(adata, keep: str | bool = "first"):
    """按细胞 ID 去重。keep='first' 保留首个出现；keep=False 剔除所有重名细胞。"""
    mask = ~adata.obs_names.duplicated(keep=keep)
    return adata[mask].copy()


def merge_clinical(adata, clinical_df: pd.DataFrame, on: str = "orig.ident"):
    """将样本级临床信息表 Left Join 到 adata.obs，同名列自动覆盖并保留细胞索引。"""
    if on not in adata.obs.columns:
        raise ValueError(f"adata.obs 中找不到关联列: {on}")
    if on not in clinical_df.columns:
        raise ValueError(f"临床信息表中找不到关联列: {on}")

    clin = clinical_df.copy()
    clin[on] = clin[on].astype(str)
    if clin[on].duplicated().any():
        dup = clin.loc[clin[on].duplicated(), on].unique().tolist()
        raise ValueError(f"临床信息表中存在重复样本键 {on}: {dup[:5]}")

    adata.obs[on] = adata.obs[on].astype(str)
    common_columns = clin.columns.intersection(adata.obs.columns)
    cols_to_drop = [c for c in common_columns if c != on]
    if cols_to_drop:
        print(f"以下列将被临床信息表覆盖: {cols_to_drop}")
        adata.obs = adata.obs.drop(columns=cols_to_drop)

    new_obs = adata.obs.merge(clin, on=on, how="left")
    new_obs.index = adata.obs_names
    adata.obs = new_obs
    return adata


def transfer_adata(data1, data2, copy_obsp: bool = True, copy_uns: bool = True, copy_gene: bool = False):
    """将 data1 的注释与降维信息按细胞 ID 对齐覆盖到 data2，保留 data2.X 与 data2.raw。"""
    assert data1.obs_names.is_unique and data2.obs_names.is_unique
    assert data1.n_obs == data2.n_obs, "两个对象细胞数量不同"
    idx = data1.obs_names.get_indexer(data2.obs_names)
    assert (idx >= 0).all(), "两个对象的细胞 ID 不完全一致"

    for col in data1.obs.columns:
        data2.obs[col] = data1.obs[col].reindex(data2.obs_names).copy()

    for key, value in data1.obsm.items():
        data2.obsm[key] = value.iloc[idx].copy() if isinstance(value, pd.DataFrame) else value[idx].copy()

    if copy_obsp:
        for key, value in data1.obsp.items():
            if sparse.issparse(value):
                data2.obsp[key] = value.tocsr()[idx, :][:, idx].copy()
            else:
                data2.obsp[key] = np.asarray(value)[np.ix_(idx, idx)].copy()

    if copy_uns:
        for key, value in data1.uns.items():
            data2.uns[key] = copy.deepcopy(value)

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
            data2.varp[key] = (
                value.tocsr()[vidx, :][:, vidx].copy()
                if sparse.issparse(value)
                else np.asarray(value)[np.ix_(vidx, vidx)].copy()
            )
        for key, value in data1.layers.items():
            data2.layers[key] = value[idx, :][:, vidx].copy()

    print(f"转移完成：{data1.n_obs:,} 个细胞")
    print("obs:", len(data2.obs.columns), "列")
    print("obsm:", list(data2.obsm.keys()))
    print("obsp:", list(data2.obsp.keys()))
    return data2
