# -*- coding: utf-8 -*-
"""已完成差异分析的 Xenium 结果表。仅负责筛选标注、标明方向及保存，不拟合模型。"""
from __future__ import annotations

from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

if __package__:
    from . import project_style as ps
    from .base import new_figure, plot_volcano
else:
    import project_style as ps
    from base import new_figure, plot_volcano


# %% 两份旧脚本的 lfc_thresh 不同，必须由小节明确给出
def plot_cns_volcano(deg_df, target_celltype, group1, group2, lfc_thresh, fdr_thresh,
                     top_n_labels=0, output_dir="Niche_DEG_Results", *, p_floor=None,
                     method="Upstream differential analysis", correction="FDR supplied by caller",
                     allow_draft_font=None, show=None):
    """输入为单次对比的 Gene、Log2FC、FDR，正方向代表 group1。每方向按效应量选标签。"""
    if not isinstance(top_n_labels, (int, np.integer)) or top_n_labels < 0:
        raise ValueError("top_n_labels 为每个方向的非负整数")
    if not str(group1).strip() or not str(group2).strip() or str(group1) == str(group2):
        raise ValueError("请明确两个不同的比较组和方向")
    cols = ["Gene", "Log2FC", "FDR"]
    table = deg_df[cols].copy()
    if table.Gene.duplicated().any() or table.Gene.isna().any():
        raise ValueError("需要单次比较、每个基因一行的表")
    for col in cols[1:]:
        table[col] = pd.to_numeric(table[col], errors="raise")
    hits = table.loc[table.FDR.lt(fdr_thresh)].sort_values("Gene", kind="stable")
    up = hits.loc[hits.Log2FC.gt(lfc_thresh)].nlargest(top_n_labels, "Log2FC")
    down = hits.loc[hits.Log2FC.lt(-lfc_thresh)].nsmallest(top_n_labels, "Log2FC")
    stem = "Volcano_" + "_".join(map(ps._safe_fname, (target_celltype, group1, "vs", group2)))
    fig, ax = new_figure()
    try:
        source = plot_volcano(
            ax, table, fc="Log2FC", p="FDR", fc_cutoff=lfc_thresh, p_cutoff=fdr_thresh,
            gene="Gene", labels=up.Gene.tolist() + down.Gene.tolist(), p_floor=p_floor,
            direction_labels={"Up": f"Up in {group1}", "Down": f"Up in {group2}"},
        )
        source.attrs.update(target_celltype=target_celltype, positive_group=group1,
                            negative_group=group2, labels_per_direction=top_n_labels)
        qc = ps.save_figure(fig, Path(output_dir) / f"{stem}_top{top_n_labels}", source,
                            method=method, correction=correction,
                            allow_draft_font=allow_draft_font, show=show)
    finally:
        plt.close(fig)
    return {"source": source, "qc": qc}
