# -*- coding: utf-8 -*-
"""共享图型。plot_*(ax, data, ...) 在指定坐标轴上绘图并返回 Source Data。
这里不读取 AnnData、不决定统计单元、不做假设检验、不写文件。
"""
from __future__ import annotations

import warnings
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, Normalize, TwoSlopeNorm
from matplotlib.lines import Line2D

# 同时支持仓库包导入、旧的 py/ 搜索路径与 dist 单文件。
if __package__:
    from . import project_style as ps
    from .plot_primitives import layout_beeswarm
else:
    import project_style as ps
    from plot_primitives import layout_beeswarm


# %% 1. 与 Xenium 的 0. Setup.py 一致，尺寸按最终印刷宽度指定
def new_figure(width_mm=None, height_mm=65, *, nrows=1, ncols=1, **kwargs):
    """先用 ps.configure 配置字体或尺寸。支持单图及多子图。"""
    width_mm = ps.SINGLE_MM if width_mm is None else width_mm
    if width_mm <= 0 or height_mm <= 0:
        raise ValueError("画布尺寸须为正数，单位 mm")
    ps.set_publication_style()
    kwargs.setdefault("layout", "constrained")
    return plt.subplots(nrows, ncols, figsize=(ps.mm_to_inch(width_mm), ps.mm_to_inch(height_mm)), **kwargs)


def _plot_table(data, columns, numeric=(), *, allow_na=()):
    """仅提取使用的列。违规输入交回上游，不在出图时静默删样本或补零。"""
    if not isinstance(data, pd.DataFrame) or data.empty or not data.columns.is_unique:
        raise ValueError("需要非空、列名唯一的 DataFrame")
    cols = list(dict.fromkeys(k for k in columns if k is not None))
    table = data.loc[:, cols].copy().reset_index(drop=True)
    table.attrs = {}
    for key in cols:
        if key not in numeric and table[key].astype("string").str.strip().eq("").any():
            raise ValueError(f"{key} 含空白标签")
    if table.drop(columns=list(allow_na)).isna().any().any():
        raise ValueError("作图列存在缺失，请先明确处理，不能自动补零")
    for k in numeric:
        if k is not None:
            table[k] = pd.to_numeric(table[k], errors="raise").astype(float)
            if not np.isfinite(table[k].dropna()).all():
                raise ValueError(f"{k} 存在非有限值")
    return table


def _levels(series, order=None):
    keys = list(pd.unique(series))
    if order is not None:
        if len(order) != len(keys) or set(order) != set(keys):
            raise ValueError(f"{series.name} 的顺序必须与实际类别一一对应")
        return list(order)
    if isinstance(series.dtype, pd.CategoricalDtype) and series.cat.ordered:
        return [k for k in series.cat.categories if k in keys]
    return keys


def _plot_source(table, n_input=None, **meta):
    n = len(table) if n_input is None else n_input
    table = table.reset_index(drop=True)
    table.attrs = dict(n_input=int(n), n_plotted=len(table), n_excluded=int(n - len(table)), **meta)
    return table


# %% 2. 组间分布。箱线与小提琴共用样本验证、配色和原始点
def _distribution(ax, data, x, y, *, order, sample_key, show_points, point_pt,
                  box_alpha, violin, show_n, ylim):
    table = _plot_table(data, [x, y, sample_key], [y])
    if sample_key is not None and table[sample_key].duplicated().any():
        raise ValueError("单个面板每个独立样本只允许一行，请先汇总或明确配对设计")
    if not 0 <= box_alpha <= 1 or point_pt <= 0:
        raise ValueError("填充强度需在 [0, 1]，点直径需为正")
    groups = _levels(table[x], order)
    pal = ps.resolve_palette(groups)
    blocks = [table.loc[table[x] == g] for g in groups]
    if sample_key:
        blocks = [b.sort_values(sample_key, kind="stable") for b in blocks]
    vals = [b[y].to_numpy() for b in blocks]
    n = {str(g): len(b) for g, b in zip(groups, blocks)}
    ink = "#151515"
    ps.style_ax(ax)
    for i, (g, v) in enumerate(zip(groups, vals)):
        shade = (1 - box_alpha) + box_alpha * np.array(mpl.colors.to_rgb(pal[g]))
        width = 0.54
        if violin:
            # 单值组无可估计的核密度，仍保留中位线和真实点。
            if len(v) > 1 and np.ptp(v) > 0:
                body = ax.violinplot([v], positions=[i], widths=0.78, showextrema=False)["bodies"][0]
                body.set(facecolor=shade, edgecolor=ink, linewidth=ps.AXIS_LW, alpha=1)
            width = 0.17
            shade = "white"
        props = dict(lw=ps.AXIS_LW, color=ink)
        ax.boxplot(
            [v], positions=[i], widths=width, whis=1.5, patch_artist=True,
            manage_ticks=False, showfliers=not show_points, capprops=props, whiskerprops=props,
            flierprops=dict(markersize=point_pt, markeredgewidth=ps.AXIS_LW),
            boxprops=dict(edgecolor=ink, facecolor=shade, lw=ps.AXIS_LW),
            medianprops=dict(color=ink, lw=0.8, zorder=3.9),
        )
    labels = [f"{g}\nn = {n[str(g)]}" if show_n else str(g) for g in groups]
    ax.set(xticks=np.arange(len(groups)), xticklabels=labels, ylabel=y,
           xlim=(-0.56, len(groups) - 0.44))
    if ylim is not None:
        ax.set_ylim(ylim)
    dense = False
    if show_points:
        # 物理 pt 空间只挪动横坐标。固定版面直接用实际轴宽，自动布局先排一次。
        if ax.figure.get_constrained_layout():
            ax.figure.canvas.draw()
        spacing = ax.get_window_extent().width * 72 / ax.figure.dpi / (len(groups) + 0.12)
        coords = [ax.transData.transform(np.column_stack((np.zeros(len(v)), v)))[:, 1]
                  * 72 / ax.figure.dpi for v in vals]
        diameter = min(layout_beeswarm(v, spacing * 0.935, point_pt)[1] for v in coords)
        dense = diameter < 1.18
        for i, (g, v) in enumerate(zip(groups, vals)):
            dx, _ = layout_beeswarm(coords[i], spacing * 0.935, diameter)
            ax.scatter(i + dx / spacing, v, s=diameter**2, lw=0.18, facecolor=pal[g],
                       edgecolor="white", clip_on=False, zorder=4,
                       rasterized=len(table) > ps.RASTER_THRESHOLD)
    return _plot_source(table, n_by_group=n, sample_key=sample_key, dense_scatter=dense,
                        unit=sample_key or "row", colors={str(g): pal[g] for g in groups},
                        outliers="retained", whis=1.5)


def plot_boxplot(ax, data, x, y, *, order=None, sample_key=None, show_points=True,
                 point_pt=3.05, box_alpha=0.22, show_n=True, ylim=None):
    """1.5 IQR 箱线 + 真实点。sample_key 指明独立样本 ID，未传时 n 仅为行数。"""
    return _distribution(ax, data, x, y, order=order, sample_key=sample_key,
                         show_points=show_points, point_pt=point_pt, box_alpha=box_alpha,
                         violin=False, show_n=show_n, ylim=ylim)


def plot_violin(ax, data, x, y, *, order=None, sample_key=None, show_points=True,
                point_pt=3.05, box_alpha=0.22, show_n=True, ylim=None):
    """观测范围内的小提琴 + 窄箱线 + 原始点。"""
    return _distribution(ax, data, x, y, order=order, sample_key=sample_key,
                         show_points=show_points, point_pt=point_pt, box_alpha=box_alpha,
                         violin=True, show_n=show_n, ylim=ylim)


# %% 3. 柱图、散点和折线。汇总或拟合由上游单独完成
def plot_bar(ax, data, x, y, group=None, *, stack=False, order=None, group_order=None,
             legend=True, width=0.665):
    """直接画预汇总值。同一 x × group 不允许重复，不擅自求均值、归一化或补零。"""
    tab = _plot_table(data, [x, y, group], [y])
    if tab.duplicated([x] if group is None else [x, group]).any():
        raise ValueError("每个柱段只能有一行，请先汇总")
    if stack and group is None:
        raise ValueError("堆叠柱图需指定 group")
    xs = _levels(tab[x], order)
    groups = _levels(tab[group], group_order) if group else [None]
    pal = ps.resolve_palette(groups if group else xs)
    ps.style_ax(ax)
    pos = np.arange(len(xs))
    top, bottom = np.zeros(len(xs)), np.zeros(len(xs))
    for j, g in enumerate(groups):
        sub = tab if group is None else tab.loc[tab[group] == g]
        values = sub.set_index(x)[y].reindex(xs).to_numpy()
        if np.isnan(values).any():
            raise ValueError("柱图缺少部分 x × group 组合。真实零请在源表中显式填入")
        w = width if stack else width / len(groups)
        xx = pos if stack else pos + w * (j - (len(groups) - 1) / 2)
        base_y = np.where(values >= 0, top, bottom)
        colors = pal[g] if group else [pal[k] for k in xs]
        ax.bar(xx, values, width=w, bottom=base_y, color=colors, lw=0,
               label=str(g) if group else None)
        if stack:
            top += values.clip(min=0)
            bottom += values.clip(max=0)
    ax.set(xticks=pos, xticklabels=xs, xlim=(-0.56, len(xs) - 0.44), ylabel=y)
    if group and legend:
        ax.legend(loc="center left", bbox_to_anchor=(1, 0.5))
    return _plot_source(tab, colors={str(k): v for k, v in pal.items()}, stacked=stack)


def _series(ax, tab, x, y, group, *, line, legend, point_pt, lower=None, upper=None):
    ps.style_ax(ax)
    groups = _levels(tab[group]) if group else [None]
    pal = ps.resolve_palette(groups) if group else {None: "#151515"}
    for g in groups:
        sub = tab.loc[tab[group] == g] if group else tab
        kwargs = dict(color=pal[g], label=str(g) if group else None)
        if line:
            sub = sub.sort_values(x, kind="stable")
            if sub[x].duplicated().any():
                raise ValueError("同一条曲线的 x 不能重复。请先汇总或拆分曲线")
            if lower:
                if (sub[lower] > sub[upper]).any():
                    raise ValueError("区间下界大于上界")
                ax.fill_between(sub[x], sub[lower], sub[upper], color=pal[g], alpha=0.15, lw=0)
            ax.plot(sub[x], sub[y], lw=0.85, **kwargs)
        if point_pt > 0:
            ax.scatter(sub[x], sub[y], s=point_pt**2, lw=0, color=pal[g],
                       label=None if line else kwargs["label"], rasterized=len(tab) > ps.RASTER_THRESHOLD)
    ax.set(xlabel=x, ylabel=y)
    if group and legend:
        ax.legend(loc="center left", bbox_to_anchor=(1, 0.5))
    return _plot_source(tab, colors={str(k): v for k, v in pal.items()})


def plot_scatter(ax, data, x, y, group=None, *, id_col=None, point_pt=2.4, legend=True):
    """按原始坐标绘制散点，无拟合或相关性检验。"""
    if point_pt <= 0:
        raise ValueError("散点直径需为正")
    tab = _plot_table(data, [x, y, group, id_col], [x, y])
    return _series(ax, tab, x, y, group, line=False, legend=legend, point_pt=point_pt)


def plot_line(ax, data, x, y, group=None, *, lower=None, upper=None, point_pt=2.3, legend=True):
    """按 x 升序连线。可提供已计算的上下界，如患者水平置信区间。"""
    if (lower is None) != (upper is None):
        raise ValueError("区间列 lower、upper 需同时提供")
    tab = _plot_table(data, [x, y, group, lower, upper], [x, y, lower, upper], allow_na=[y])
    if tab[y].isna().all():
        raise ValueError("曲线没有有效 y 值")
    return _series(ax, tab, x, y, group, line=True, legend=legend,
                   point_pt=point_pt, lower=lower, upper=upper)


# %% 4. 标准火山图。p 输入原始概率尺度的列，可明确选择 FDR 或 P
def plot_volcano(ax, data, fc, p, fc_cutoff, p_cutoff, *, gene=None, labels=None,
                 p_floor=None, legend=True, direction_labels=None):
    """阈值边界归 NS。显示下限仅改变纵坐标，保留原始 p、效应量和分类结果。"""
    roles = [k for k in (gene, fc, p) if k is not None]
    if len(set(roles)) != len(roles):
        raise ValueError("gene、fc 和 p 应使用不同的列")
    tab = _plot_table(data, roles, [fc, p])
    if not np.isfinite(fc_cutoff) or fc_cutoff < 0 or not 0 < p_cutoff < 1:
        raise ValueError("需要有限 fc_cutoff ≥ 0 且 0 < p_cutoff < 1")
    if not tab[p].between(0, 1).all():
        raise ValueError("p 列必须为 [0, 1] 范围内的概率")
    if p_floor is not None and not 0 < p_floor < p_cutoff:
        raise ValueError("需满足 0 < p_floor < p_cutoff")
    if p_floor is None and tab[p].eq(0).any():
        raise ValueError("含 0 值。请显式指定纵轴显示下限 p_floor，原始概率将保留")
    if set(tab.columns) & {"significance", "neg_log10_p", "labelled"}:
        raise ValueError("请先重命名与火山图派生列同名的输入列")
    selected = [labels] if isinstance(labels, str) else list(labels) if labels is not None else []
    if selected and (gene is None or not set(selected).issubset(set(tab[gene]))):
        raise ValueError("请传入 gene 列，且 labels 必须出现在该列")
    z = tab[fc]
    sig = tab[p] < p_cutoff
    tab["significance"] = np.select([sig & (z > fc_cutoff), sig & (z < -fc_cutoff)],
                                    ["Up", "Down"], default="NS")
    tab["neg_log10_p"] = -np.log10(tab[p].clip(lower=p_floor) if p_floor else tab[p])
    tab["labelled"] = tab[gene].isin(selected) if selected else False
    ps.style_ax(ax)
    pal = ps.resolve_palette(["NS", "Down", "Up"])
    names = {"NS": "NS", "Down": "Down", "Up": "Up", **(direction_labels or {})}
    lines = dict(color="#686868", ls="--", lw=ps.GUIDE_LW, zorder=0)
    ax.axhline(-np.log10(p_cutoff), **lines)
    for bound in sorted({fc_cutoff, -fc_cutoff}):
        ax.axvline(bound, **lines)
    counts = {}
    for status in ("NS", "Down", "Up"):
        sub = tab.loc[tab.significance == status]
        counts[status] = len(sub)
        ax.scatter(sub[fc], sub.neg_log10_p, label=f"{names[status]} ({len(sub)})",
                   color=pal[status], s=3 if status == "NS" else 6, linewidths=0,
                   rasterized=len(tab) > ps.RASTER_THRESHOLD)
    ax.set(xlabel=fc, ylabel=f"−log10({p})")
    ax.margins(x=0.08, y=0.12)
    ax.set_ylim(bottom=-0.02 * ax.get_ylim()[1])
    if legend:
        ax.legend(loc="center left", bbox_to_anchor=(1, 0.5))
    texts = [ax.text(r[fc], r["neg_log10_p"], str(r[gene]), ha="center", va="bottom",
                     fontstyle="italic", fontsize=ps.NOTE_PT)
             for _, r in tab.loc[tab.labelled].iterrows()]
    if texts:
        try:
            from adjustText import adjust_text
        except ImportError:
            warnings.warn("未安装 adjustText，保留原位标签，需检查重叠", stacklevel=2)
        else:
            # 固定迭代次数与随机序列，结束时还原调用者状态。
            state = np.random.get_state()
            try:
                np.random.seed(0)
                adjust_text(texts, ax=ax, iter_lim=150,
                            arrowprops=dict(arrowstyle="-", color="#777777", lw=ps.GUIDE_LW))
            finally:
                np.random.set_state(state)
    return _plot_source(tab, fc=fc, p_column=p, p_floor=p_floor, p_cutoff=p_cutoff,
                        fc_cutoff=fc_cutoff, n_by_status=counts, colors=pal, direction=names,
                        clipped=int((tab[p] < p_floor).sum()) if p_floor else 0)


# %% 5. 共用 Xenium 的空间图、降维图、连续色阶与矩阵图
def panel_label(ax, letter, *, x=0.0, y=1.025):
    return ax.text(
        x,
        y,
        letter,
        transform=ax.transAxes,
        ha="left",
        va="bottom",
        fontsize=ps.PANEL_PT,
        fontweight="bold",
        clip_on=False,
    )


def embedding_axes(ax, labels=("UMAP 1", "UMAP 2"), *, origin=(0.045, 0.045), length=0.14):
    """L 型短轴。可通过 origin 和 length 避开数据。"""
    x, y = origin
    ax.set_aspect("equal", adjustable="box")
    ax.set_axis_off()
    ax.margins(0.08)
    if labels is None:
        return ax
    for end in ((x + length, y), (x, y + length)):
        ax.annotate(
            "",
            xy=end,
            xytext=(x, y),
            xycoords="axes fraction",
            arrowprops=dict(
                arrowstyle="-|>", lw=ps.AXIS_LW, mutation_scale=5, color="black", shrinkA=0, shrinkB=0
            ),
        )
    ax.text(
        x,
        y - 0.03,
        labels[0],
        ha="left",
        va="top",
        transform=ax.transAxes,
        fontsize=ps.NOTE_PT,
    )
    ax.text(
        x - 0.025,
        y,
        labels[1],
        ha="right",
        va="bottom",
        rotation=90,
        transform=ax.transAxes,
        fontsize=ps.NOTE_PT,
    )
    return ax


# 连续与发散色阶。数值截断只作用于颜色，原值保留在 Source Data
CMAP_SEQ = LinearSegmentedColormap.from_list("GNEC_sequential", ["#F5F5F5", "#FCAE91", "#A50F15"], N=256)
# 奇数色阶保证 0.5 处确为白色。缺失值用灰色单独标记。
CMAP_DIV = LinearSegmentedColormap.from_list("GNEC_diverging", ["#2166AC", "#FFFFFF", "#B2182B"], N=257)
CMAP_SEQ.set_bad("#D9D9D9")
CMAP_DIV.set_bad("#D9D9D9")


def diverging_norm(limit=None):
    bound = float(ps.Z_LIMIT if limit is None else limit)
    if not np.isfinite(bound) or bound <= 0:
        raise ValueError("对称截断上限必须为有限正数")
    return TwoSlopeNorm(vmin=-bound, vcenter=0, vmax=bound)


def sequential_norm(values, quantiles=None):
    x = np.asarray(values, dtype=float)
    x = x[np.isfinite(x)]
    q0, q1 = ps.FEATURE_Q if quantiles is None else quantiles
    if not len(x) or not 0 <= q0 < q1 <= 1:
        raise ValueError("需有限数值及满足 0 ≤ q0 < q1 ≤ 1 的分位数")
    lo, hi = np.quantile(x, [q0, q1])
    if lo == hi:  # 高度稀疏：退回观测范围，避免所有点同色
        lo, hi = x.min(), x.max()
    if lo == hi:
        lo, hi = (0.0, max(1.0, hi)) if lo >= 0 else (lo, 0.0)
    return Normalize(vmin=float(lo), vmax=float(hi), clip=True)


def _clean_rows(data, columns, numeric):
    table = data.loc[:, list(dict.fromkeys(columns))].copy()
    for col in numeric:
        table[col] = pd.to_numeric(table[col], errors="raise").astype(float)
    table = table.replace([np.inf, -np.inf], np.nan).dropna()
    if len(table) < len(data):
        warnings.warn(f"降维图已排除 {len(data) - len(table)} 行不完整记录", stacklevel=2)
    if table.empty:
        raise ValueError("没有完整的可绘制记录")
    return table


def plot_feature(
    ax,
    data,
    x,
    y,
    value,
    *,
    id_col=None,
    quantiles=None,
    point_size=1.0,
    labels=("UMAP 1", "UMAP 2"),
    colorbar=True,
    cmap=None,
):
    """低值先绘，高值后绘；剔除坐标、表达值及指定 ID 字段中的缺失或非有限值。"""
    cols = [x, y, value] + ([id_col] if id_col else [])
    table = _clean_rows(data, cols, [x, y, value]).sort_values(value, kind="stable")
    norm = sequential_norm(table[value], quantiles)
    im = ax.scatter(
        table[x],
        table[y],
        c=table[value],
        s=point_size,
        linewidths=0,
        rasterized=len(table) > ps.RASTER_THRESHOLD,
        cmap=CMAP_SEQ if cmap is None else cmap,
        norm=norm,
    )
    embedding_axes(ax, labels)
    if colorbar:
        bar = ax.figure.colorbar(im, ax=ax, shrink=0.63, aspect=20, pad=0.02)
        if bar.solids is not None:
            bar.solids.set_rasterized(False)
            bar.solids.set_edgecolor("face")  # 避免 PDF 预览器在相邻矢量色块间显示细缝
            bar.solids.set_linewidth(0.12)
        bar.set_label(str(value))
        bar.outline.set_linewidth(ps.AXIS_LW)
    return _plot_source(table, len(data), vmin=norm.vmin, vmax=norm.vmax, order="ascending", unit="cell")


def plot_categories(
    ax,
    data,
    x,
    y,
    category,
    *,
    id_col=None,
    point_size=1.0,
    labels=("UMAP 1", "UMAP 2"),
    legend=True,
    legend_cols=1,
):
    """按原行顺序画点。空间图用 labels=('X','Y')，不在本函数翻转坐标。"""
    table = _clean_rows(data, [x, y, category] + ([id_col] if id_col else []), [x, y])
    keys = list(pd.unique(table[category]))
    pal = ps.resolve_palette(keys)
    ax.scatter(
        table[x],
        table[y],
        c=[pal[k] for k in table[category]],
        s=point_size,
        linewidths=0,
        rasterized=len(table) > ps.RASTER_THRESHOLD,
    )
    embedding_axes(ax, labels)
    if legend:
        handles = [
            Line2D([], [], marker="o", ls="", mec="none", mfc=pal[k], ms=3.7, label=str(k)) for k in keys
        ]
        # 单图使用画布级外置图例，避免等比例坐标轴在布局迭代中反复改变可用宽度。
        if len(ax.figure.axes) == 1 and ax.figure.get_constrained_layout():
            ax.figure.legend(handles=handles, ncol=legend_cols, loc="outside right center", borderaxespad=0.2)
        else:
            ax.legend(
                handles=handles, ncol=legend_cols, loc="center left", bbox_to_anchor=(1, 0.5), borderaxespad=0
            )
    return _plot_source(table, len(data), unit="cell", palette={str(k): v for k, v in pal.items()})


def plot_matrix(
    ax, matrix, *, diverging=False, limit=None, vmin=None, vmax=None, colorbar_label=None, rotation=0
):
    """画已排好序的矩阵。此处不擅自做聚类、标准化或 Z 变换。"""
    if not isinstance(matrix, pd.DataFrame) or not matrix.index.is_unique or not matrix.columns.is_unique:
        raise ValueError("matrix 应为行列名唯一的 DataFrame")
    z = matrix.to_numpy(dtype=float, na_value=np.nan)
    vals = z[np.isfinite(z)]
    if np.isinf(z).any():
        raise ValueError("矩阵含无穷值")
    if not len(vals):
        raise ValueError("矩阵没有有限值")
    if diverging:
        if vmin is not None or vmax is not None:
            raise ValueError("发散图请只传 limit，自动构成 [-limit,+limit]")
        norm, cmap = diverging_norm(limit), CMAP_DIV
    else:
        lo = float(vals.min() if vmin is None else vmin)
        hi = float(vals.max() if vmax is None else vmax)
        if hi == lo and vmin is None and vmax is None:
            lo, hi = (min(0.0, lo), max(1.0, hi))
        if hi <= lo:
            raise ValueError("色阶上界应大于下界")
        norm, cmap = Normalize(lo, hi, clip=True), CMAP_SEQ
    # pcolormesh 保留可编辑矢量方格，y 轴由上向下与表格行顺序相同。
    im = ax.pcolormesh(np.ma.masked_invalid(z), norm=norm, cmap=cmap, edgecolors="none", shading="flat")
    ax.set_xticks(np.arange(z.shape[1]) + 0.5, labels=matrix.columns.astype(str), rotation=rotation)
    ax.set_yticks(np.arange(z.shape[0]) + 0.5, labels=matrix.index.astype(str))
    ax.set_ylim(len(matrix), 0)
    ps.style_ax(ax, matrix=True)
    bar = ax.figure.colorbar(im, ax=ax, shrink=0.72, aspect=20, pad=0.04)
    if bar.solids is not None:
        bar.solids.set_rasterized(False)
        bar.solids.set_edgecolor("face")  # 避免 PDF 预览器在相邻矢量色块间显示细缝
        bar.solids.set_linewidth(0.12)
    bar.outline.set_linewidth(ps.AXIS_LW)
    if colorbar_label:
        bar.set_label(colorbar_label)
    src = pd.DataFrame(
        dict(
            row=np.repeat(matrix.index.to_numpy(), z.shape[1]),
            column=np.tile(matrix.columns.to_numpy(), z.shape[0]),
            value=z.ravel(),
        )
    )
    return _plot_source(src, z.size, vmin=norm.vmin, vmax=norm.vmax, missing=int((~np.isfinite(z)).sum()))


def plot_embedding(ax, data, x, y, *, group=None, value=None, **kwargs):
    """group 分类图或 value 连续图。沿用原 plot_categories / plot_feature 参数。"""
    if (group is None) == (value is None):
        raise ValueError("group 或 value 必须且只能选一个")
    if group is not None:
        return plot_categories(ax, data, x, y, group, **kwargs)
    return plot_feature(ax, data, x, y, value, **kwargs)


# %% 6. 长表热图 / 气泡图。预先汇总，每个格子至多一个观测
def plot_heatmap(ax, data, x, y, value, *, diverging=False, limit=None, rotation=0):
    """保持行列顺序。NA 及缺失格用灰色显示，不视为零。原值用于 Source Data。"""
    tab = _plot_table(data, [x, y, value], [value], allow_na=[value])
    if tab.duplicated([x, y]).any() or len({x, y, value}) != 3:
        raise ValueError("需要独立的 x、y、value 列，每个格子应只有一个值")
    mat = tab.pivot(index=y, columns=x, values=value).reindex(
        index=_levels(tab[y]), columns=_levels(tab[x]))
    src = plot_matrix(ax, mat, diverging=diverging, limit=limit, rotation=rotation,
                      colorbar_label=value)
    src.columns = [y, x, value]
    return src


def plot_dotplot(ax, data, x, y, value, size, *, diverging=False, limit=None,
                 max_pt=7.0, rotation=0):
    """每格一行，颜色表示 value，点面积正比于 size，无自动缩放表达量或求均值。"""
    tab = _plot_table(data, [x, y, value, size], [value, size])
    if tab.duplicated([x, y]).any():
        raise ValueError("气泡图每个格子应只有一行")
    if tab[size].min() < 0 or tab[size].max() <= 0 or max_pt <= 0:
        raise ValueError("需非负大小列，至少有一个正值，且 max_pt 为正")
    xs, ys = _levels(tab[x]), _levels(tab[y])
    norm = diverging_norm(limit) if diverging else sequential_norm(tab[value], (0, 1))
    cmap = CMAP_DIV if diverging else CMAP_SEQ
    peak = tab[size].max()
    im = ax.scatter(pd.Index(xs).get_indexer(tab[x]), pd.Index(ys).get_indexer(tab[y]),
                    c=tab[value], s=tab[size] / peak * max_pt**2, cmap=cmap, norm=norm,
                    lw=0, rasterized=len(tab) > ps.RASTER_THRESHOLD)
    ax.set_xticks(range(len(xs)), labels=xs, rotation=rotation)
    ax.set_yticks(range(len(ys)), labels=ys)
    ax.set(xlim=(-0.5, len(xs)-0.5), ylim=(len(ys)-0.5, -0.5))
    ps.style_ax(ax, matrix=True)
    bar = ax.figure.colorbar(im, ax=ax, shrink=0.70, aspect=20, pad=0.035)
    bar.set_label(value)
    bar.outline.set_linewidth(ps.AXIS_LW)
    if bar.solids is not None:
        bar.solids.set_rasterized(False)
        bar.solids.set_edgecolor("face")  # 避免 PDF 预览器在相邻矢量色块间显示细缝
        bar.solids.set_linewidth(0.12)
    handles = [Line2D([], [], ls="", marker="o", markeredgewidth=0, color="#606060",
                      ms=max_pt * np.sqrt(r), label=f"{peak * r:.3g}") for r in (0.25, 0.5, 1)]
    ax.legend(handles=handles, title=size, loc="lower center", bbox_to_anchor=(0.55, 1),
              ncol=3, columnspacing=0.9, handlelength=1, borderaxespad=0.2)
    return _plot_source(tab, vmin=norm.vmin, vmax=norm.vmax, size_max=peak)


# %% 7. 子图与拼版复用同一绘图回调，核对 Source Data
def save_panels(drawers, stem, *, ncols=2, width_mm=None, row_mm=63, single_mm=85, **options):
    """drawers 形如 {'A': draw_A, 'B': draw_B}。每个函数接收一个 ax 并返回该面板的 Source Data。
    用相同回调分别生成原尺寸单图及拼版。随机点使用固定种子，核对两次绘图数据一致。
    """
    if not drawers or ncols < 1:
        raise ValueError("需至少一个面板且 ncols ≥ 1")
    width_mm = ps.DOUBLE_MM if width_mm is None else width_mm
    ncols = min(len(drawers), int(ncols))
    rows = (len(drawers) + ncols - 1) // ncols
    stems = [ps._safe_fname(k) for k in drawers]
    if len(set(stems)) != len(stems) or "combined" in drawers:
        raise ValueError("子图名不可冲突或使用保留名 combined")
    fig, axes = new_figure(width_mm, row_mm * rows, nrows=rows, ncols=ncols, squeeze=False)
    try:
        parts, results, meta = [], {}, {}
        for ax, (label, draw) in zip(axes.flat, drawers.items()):
            one, individual = new_figure(single_mm, row_mm)
            try:
                src = draw(individual)
                other = draw(ax)
                pd.testing.assert_frame_equal(src.reset_index(drop=True), other.reset_index(drop=True))
                panel_label(ax, label, x=-0.16)
                results[label] = ps.save_figure(one, f"{stem}_{ps._safe_fname(label)}", src, **options)
            finally:
                plt.close(one)
            meta[label] = dict(src.attrs)
            table = src.copy()
            table.attrs = {}
            table.insert(0, "panel", label)
            parts.append(table)
        for unused in list(axes.flat)[len(parts) :]:
            unused.remove()
        combined = pd.concat(parts, ignore_index=True)
        combined.attrs["panels"] = meta
        results["combined"] = ps.save_figure(fig, stem, combined, **options)
        return results
    finally:
        plt.close(fig)
