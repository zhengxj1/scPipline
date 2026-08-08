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



def remove_small_batches(adata, batch_key, min_cells):
    cell_counts = adata.obs[batch_key].value_counts()
    valid_batches = cell_counts[cell_counts >= min_cells].index
    adata_filtered = adata[adata.obs[batch_key].isin(valid_batches)].copy()
    return adata_filtered

def select_celltypes(adata, obs_key, selected_celltypes):
    """
    从 AnnData 中仅保留指定的细胞类型或聚类簇
    
    参数:
    - adata: AnnData 对象
    - obs_key: str, adata.obs 中的列名 (如 'leiden', 'cell_type')
    - selected_celltypes: str, int, list 或 set, 需要保留的类别名称
    """
    # 1. 确保 selected_celltypes 为列表格式 (允许传入单值，如 11 或 '11')
    if isinstance(selected_celltypes, (str, int)):
        selected_celltypes = [selected_celltypes]
    
    # 2. 统一转换为字符串列表，避免 int 与 str 混淆导致提取为空
    selected_str = [str(x) for x in selected_celltypes]
    # 3. 提取布尔掩码
    obs_series = adata.obs[obs_key].astype(str)
    selected_cells = obs_series.isin(selected_str)
    # 4. 提取子集并显式 .copy()，避免后续修改触发 AnnData View 警告
    adata_subset = adata[selected_cells].copy()
    return adata_subset

def exclude_celltypes(adata, obs_key, selected_celltypes):
    """
    从 AnnData 中剔除指定的细胞类型或聚类簇
    参数:
    - adata: AnnData 对象
    - obs_key: str, adata.obs 中的列名 (如 'leiden', 'cell_type')
    - selected_celltypes: str, int, list 或 set, 需要剔除的类别名称
    """
    # 确保 selected_celltypes 是列表/集合格式
    if isinstance(selected_celltypes, (str, int)):
        selected_celltypes = [selected_celltypes]
    
    # 转换为字符串列表，匹配 Scanpy 默认的 categorical string 类型
    selected_str = [str(x) for x in selected_celltypes]
    # 获取需要剔除的布尔掩码 (兼容 string 和原类型)
    obs_series = adata.obs[obs_key].astype(str)
    unselected_cells = ~obs_series.isin(selected_str)
    # 过滤并返回新 AnnData 对象
    adata_subset = adata[unselected_cells].copy()
    return adata_subset

def celltype_celltype_table(adata, celltype1, celltype2):
    celltype_counts = adata.obs[celltype1].value_counts()
    table_df = pd.DataFrame(index=celltype_counts.index)
    table_df['Total Counts'] = celltype_counts.values
    celltype2_counts = adata.obs.groupby([celltype1, celltype2]).size().unstack(fill_value=0)
    table_df = pd.concat([table_df, celltype2_counts], axis=1)
    return table_df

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







adata = merge_clinical(adata,df)
