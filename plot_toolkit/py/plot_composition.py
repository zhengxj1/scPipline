# -*- coding: utf-8 -*-
"""组成构成比较与出版级拼版出图（通吃 CN 空间生态位与细胞类型比例比较）。

计算与绘图彻底解耦：
1. compare_composition(..., plot=False) 只做统计与落盘 tables/。
2. load_composition(folder) 秒读已存盘表格，再用 plot_composition() 反复调版式。
3. plot_cn_pairwise() / plot_cell_proportions() 提供一行快捷入口。
"""

from __future__ import annotations

import json
import re
from itertools import combinations
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle
from scipy.stats import kruskal

import project_style as ps
from plot_primitives import add_pairwise_p, layout_beeswarm, nice_ticks, pairwise_mwu


# ================================================================
# 1. 输入校验与统计计算
# ================================================================
def _normalize_feature_name(label, normalize_cn: bool = True) -> str:
    text = str(label).strip()
    if normalize_cn:
        m = re.fullmatch(r"CN[ _-]?(\d+)", text, re.I)
        if m:
            return f"CN_{int(m[1]):02d}"
    return text


def _prepare_composition_input(
    data,
    sample_key: str,
    group_key: str,
    feature_key: str,
    group_order,
    exclude,
    min_cells: int,
    count_cols,
    stratum_key: str | None,
    normalize_cn: bool,
    conflict_check_cols: tuple[str, ...],
):
    obs = getattr(data, "obs", data)
    if not isinstance(obs, pd.DataFrame):
        raise TypeError("请传入 AnnData、adata.obs 或 DataFrame")
    if not isinstance(min_cells, (int, np.integer)) or min_cells < 1:
        raise ValueError("min_cells 必须为正整数")
    if sample_key == group_key or (count_cols is None and feature_key in (sample_key, group_key)):
        raise ValueError("样本、分组、特征应为不同列")

    def clean(key):
        return obs[key].astype("string").str.strip().replace("", pd.NA).reset_index(drop=True)

    ids, labels = clean(sample_key), clean(group_key)
    if ids.isna().any() or labels.isna().any():
        raise ValueError("样本或组名缺失，请明确处理后重试。特征缺失会单独统计")

    if stratum_key is not None:
        layer = clean(stratum_key)
        if layer.isna().any():
            raise ValueError("分层/平台 ID 缺失")
        ids = layer + "::" + ids
    else:
        for check_col in conflict_check_cols:
            if check_col in obs.columns:
                tech = clean(check_col)
                if tech.groupby(ids).nunique().gt(1).any():
                    raise ValueError(
                        f"不同 {check_col} 出现同名样本，请使用全局唯一 ID 或显式传入 stratum_key='{check_col}'"
                    )
                break

    names = list(pd.unique(labels)) if group_order is None else list(group_order)
    groups = [str(s).strip() for s in names]
    lookup = {g.casefold(): g for g in groups}
    if len(lookup) < 2 or len(lookup) != len(groups) or "" in groups:
        raise ValueError("请指定至少两个不重复的组名")
    labels = labels.str.casefold().map(lookup)
    if labels.isna().any():
        raise ValueError("存在 group_order 之外的组。请显式筛选所需组或补足 group_order")
    if labels.groupby(ids).nunique().gt(1).any():
        raise ValueError("同一个样本跨组，请核对样本 ID")

    group = labels.groupby(ids).first().sort_index().rename("group")
    group.index.name = "sample"

    if count_cols is None:
        raw = clean(feature_key)
        raw = raw.mask(raw.str.casefold().eq("unassigned"))
        mapping = {x: _normalize_feature_name(x, normalize_cn) for x in raw.dropna().unique()}
        feat = raw.map(mapping)
        counts = pd.crosstab(ids, feat).reindex(group.index, fill_value=0)
        missing = feat.isna().groupby(ids).sum()
    else:
        cols = list(count_cols)
        if ids.duplicated().any() or not cols or len(set(cols)) != len(cols):
            raise ValueError("计数宽表要求每样本一行，并显式指定不重复的计数列")
        x = obs[cols].to_numpy(dtype=float)
        if not (np.isfinite(x).all() and (x >= 0).all() and (x == np.floor(x)).all()):
            raise ValueError("宽表只能传非负整数原始计数，不能传比例、缺失值或标准化值")
        mapping = {c: _normalize_feature_name(c, normalize_cn) for c in cols}
        counts = pd.DataFrame(x.astype("int64"), index=ids, columns=list(mapping.values()))
        counts = counts.T.groupby(level=0).sum().T.reindex(group.index)
        missing = pd.NA

    removed = {_normalize_feature_name(c, normalize_cn) for c in ([exclude] if isinstance(exclude, str) else exclude)}
    if removed.difference(counts.columns):
        raise ValueError(f"待剔除的标签不存在 {sorted(removed.difference(counts.columns))}，请核对 exclude")
    features = sorted(set(counts.columns) - removed)
    if len(features) < 2:
        raise ValueError("组成分析需要分母中至少两种类别")

    kept = counts[features].copy()
    qc = pd.DataFrame(
        {
            "group": group,
            "unassigned": missing,
            "assigned": counts.sum(axis=1),
            "excluded_cells": counts.sum(axis=1) - kept.sum(axis=1),
            "denominator": kept.sum(axis=1),
        }
    )
    qc.index.name = "sample"
    qc["keep"] = qc.denominator >= min_cells
    qc["reason"] = np.where(qc.keep, "included", f"remaining_cells_below_{min_cells}")
    kept = kept.loc[qc.keep]
    kept.index.name = "sample"
    group = group.loc[kept.index]
    if set(group) != set(groups):
        raise ValueError(f"过滤后缺少组 {sorted(set(groups) - set(group))}。请核对样本标签和 min_cells")
    return kept, group, groups, qc.reset_index(), mapping


def _clr_permanova(counts: pd.DataFrame, group: pd.Series, groups: list[str], permutations: int, seed: int, min_n: int):
    """CLR 欧氏距离单因素 PERMANOVA，附带离散度置换诊断。"""
    if not isinstance(permutations, (int, np.integer)) or permutations < 1:
        raise ValueError("permutations 需为正整数")
    total = counts.sum(axis=1)
    frac = counts.div(total, axis=0).to_numpy(float)
    eps = 0.5 / np.median(total)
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
            return between / within * (n - k) / (k - 1)

        def calc(z):
            indicator = eye[z].T
            center = indicator @ x / sizes[:, None]
            dist = np.linalg.norm(x - center[z], axis=1)
            ssb, ssw = sizes @ np.square(center).sum(1), dist @ dist
            avg = indicator @ dist / sizes
            b, w = sizes @ np.square(avg - dist.mean()), np.square(dist - avg[z]).sum()
            return ssb / (ssb + ssw), pseudo_f(ssb, ssw), pseudo_f(b, w)

        status = "insufficient_n" if sizes.min() < min_n else ("constant" if not np.ptp(x, axis=0).any() else "ok")
        r2 = f = fd = p = pdsp = np.nan
        if status == "ok":
            r2, f, fd = calc(lab)
            rng = np.random.default_rng(seed)
            sim = np.array([calc(rng.permutation(lab))[1:] for _ in range(permutations)])

            def p_perm(v, obs_val):
                if np.isnan(obs_val) or np.isnan(v).any():
                    return np.nan
                return (1 + (v >= obs_val - 1e-12).sum()) / (permutations + 1)

            p, pdsp = p_perm(sim[:, 0], f), p_perm(sim[:, 1], fd)
        rows.append(
            dict(
                groups="|".join(gs),
                group1=gs[0] if k == 2 else None,
                group2=gs[1] if k == 2 else None,
                n=n,
                R2=r2,
                F=f,
                p_raw=p,
                dispersion_F=fd,
                dispersion_p_raw=pdsp,
                zero_replacement=eps,
                permutations=permutations,
                seed=seed,
                status=status,
            )
        )
    return pd.DataFrame(rows)


def compare_composition(
    data,
    *,
    sample_key: str = "orig.ident",
    group_key: str = "class",
    feature_key: str = "NICHES",
    group_order=None,
    exclude=(),
    min_cells: int = 1,
    count_cols=None,
    stratum_key: str | None = None,
    min_n: int = 3,
    permutations: int = 9999,
    seed: int = 42,
    normalize_cn: bool = True,
    conflict_check_cols: tuple[str, ...] = ("tech_std", "tech"),
    output_dir: str | Path | None = None,
    plot: bool = True,
    **plot_options,
) -> dict:
    """核心计算函数：汇总样本等权百分比、Kruskal-Wallis、逐对 MWU 及 CLR PERMANOVA。"""
    if count_cols is not None:
        count_cols = list(count_cols)
    exclude = [exclude] if isinstance(exclude, str) else list(exclude)

    counts, group, groups, qc, mapping = _prepare_composition_input(
        data, sample_key, group_key, feature_key, group_order, exclude,
        min_cells, count_cols, stratum_key, normalize_cn, conflict_check_cols,
    )
    total = counts.sum(axis=1)
    pct = counts.div(total, axis=0) * 100
    if not np.allclose(pct.sum(axis=1), 100, rtol=0, atol=1e-10):
        raise ArithmeticError("样本组成未闭合至 100%")

    parts, global_tests = [], []
    for c in counts:
        block = pd.DataFrame(
            dict(group=group, feature=c, cells=counts[c], denominator=total, abundance_pct=pct[c])
        ).reset_index()
        vals = block.groupby("group", observed=True).abundance_pct
        lo, hi = vals.transform("quantile", q=0.25), vals.transform("quantile", q=0.75)
        block["outside_whiskers"] = ~block.abundance_pct.between(lo - 1.5 * (hi - lo), hi + 1.5 * (hi - lo))
        parts.append(block.sort_values("group", kind="stable", key=lambda v: v.map(groups.index)))

        arrays = [pct.loc[group == g, c].to_numpy() for g in groups]
        kw = np.nan
        if min(map(len, arrays)) >= min_n:
            kw = kruskal(*arrays).pvalue if pct[c].nunique() > 1 else 1.0
        global_tests.append(dict(feature=c, P_Kruskal_Wallis=kw))

    values = pd.concat(parts, ignore_index=True)
    tests = pairwise_mwu(
        values,
        sample_key="sample",
        group_key="group",
        feature_key="feature",
        value_key="abundance_pct",
        group_order=groups,
        min_n=min_n,
        value_bounds=(0, 100),
    )
    joint = _clr_permanova(counts, group, groups, permutations, seed, min_n)
    summary = (
        values.groupby(["feature", "group"], observed=True)
        .agg(
            n=("sample", "size"),
            zero=("cells", lambda s: (s == 0).sum()),
            mean_pct=("abundance_pct", "mean"),
            median_pct=("abundance_pct", "median"),
            outside_whiskers=("outside_whiskers", "sum"),
        )
        .reset_index()
    )
    settings = dict(
        sample_key=sample_key,
        group_key=group_key,
        feature_key=feature_key,
        count_cols=count_cols,
        stratum_key=stratum_key,
        group_order=groups,
        features=list(counts),
        exclude=exclude,
        min_cells=min_cells,
        min_n=min_n,
        permutations=permutations,
        seed=seed,
        normalize_cn=normalize_cn,
        label_map={str(k): v for k, v in mapping.items()},
        n=group.value_counts().reindex(groups).to_dict(),
    )
    result = dict(
        settings=settings,
        qc=qc,
        values=values,
        summary=summary,
        pairwise=tests,
        omnibus=pd.DataFrame(global_tests),
        joint=joint,
    )
    if output_dir is not None:
        folder = Path(output_dir) / "tables"
        folder.mkdir(parents=True, exist_ok=True)
        for name, frame in result.items():
            if name != "settings":
                frame.to_csv(folder / f"{name}.csv", index=False, encoding="utf-8-sig")
        (folder / "settings.json").write_text(
            json.dumps(settings, indent=2, ensure_ascii=False, default=str), encoding="utf-8"
        )
        if plot:
            plot_composition(result, output_dir, **plot_options)
    return result


def load_composition(output_dir: str | Path) -> dict:
    """从 compare_composition() 落盘的目录秒级回读计算结果，用于重新排版出图。"""
    folder = Path(output_dir) / "tables"
    if not folder.is_dir():
        raise FileNotFoundError(f"找不到已落盘的 tables 目录: {folder}")
    settings = json.loads((folder / "settings.json").read_text(encoding="utf-8"))
    result = {"settings": settings}
    for name in ("qc", "values", "summary", "pairwise", "omnibus", "joint"):
        df = pd.read_csv(folder / f"{name}.csv")
        # 兼容旧版以 niche 命名的落盘表
        if "niche" in df.columns and "feature" not in df.columns:
            df = df.rename(columns={"niche": "feature"})
        result[name] = df
    if "niches" in settings and "features" not in settings:
        settings["features"] = settings["niches"]
    result["output_dir"] = Path(output_dir).resolve()
    return result


# ================================================================
# 2. 出版级拼版与独立子图绘制
# ================================================================
def plot_composition(
    result: dict,
    output_dir: str | Path,
    *,
    stem: str = "Composition_pairwise",
    ncols: int | None = None,
    width_mm: float | None = None,
    point_pt: float = 3.05,
    box_alpha: float = 0.22,
    bracket_step: float = 13.0,
    alpha: float = 0.05,
    titles: dict[str, str] | None = None,
    singles: bool = True,
    show: bool | None = None,
    allow_draft_font: bool | None = None,
) -> dict:
    """读取 compare_composition / load_composition 结果，导出拼版图与独立子图。"""
    settings, values = result["settings"], result["values"]
    groups = settings["group_order"]
    feats = settings.get("features", settings.get("niches"))
    names = [None] + list(feats)
    ng = len(groups)

    colors = ps.resolve_palette(groups + list(feats), section=settings.get("feature_key", "Composition"))
    labels = [str((titles or {}).get(g, g)) for g in groups]
    if len(set(labels)) < ng:
        raise ValueError("不同组不能使用相同的显示名称")

    min_width = max(45, 13 + 10.5 * ng)
    max_width = ps.DOUBLE_MM if width_mm is None else width_mm
    ncols = min(len(names), max(1, int(max_width // min_width)) if ncols is None else int(ncols))
    if ncols < 1 or max_width <= 0:
        raise ValueError("ncols 和 width_mm 须为正数")

    panel_w = (min_width if width_mm is None and ncols * min_width <= max_width else max_width / ncols) * 72 / 25.4
    left, right, axis_h = 28.8, 5.8, 94.0
    axis_w = panel_w - left - right
    top = 33.0 + (ng * (ng - 1) // 2 - 1) * bracket_step
    row_h = top + axis_h + 26.5
    spacing = axis_w / (ng + 0.12)
    dest = Path(output_dir) / "figures"
    ink = "#151515"
    if spacing < 20:
        raise ValueError("组间空间过窄，请减少 ncols 或增加 width_mm")

    def export(indices, path):
        full = len(indices) > 1
        cols = ncols if full else 1
        width = cols * panel_w
        body = int(np.ceil(len(indices) / cols)) * row_h
        key_step = max(49.7 if full else 30.6, 11 + 3.65 * max(map(len, feats)))
        per_row = max(1, int(width // key_step))
        lines = int(np.ceil(len(feats) / per_row)) if 0 in indices else 0
        height = body + (lines * 10 + (5 if full else 2) if lines else 0)
        fig = plt.figure(figsize=(width / 72, height / 72), layout="none")

        def text_pt(x, y, label, size, align="center", **kwargs):
            fig.text(x / width, 1 - y / height, label, fontsize=size, ha=align, va="center", **kwargs)

        printed, dense = [], []
        sub = values
        for pos, idx in enumerate(indices):
            c = names[idx]
            x0, y0 = (pos % cols) * panel_w, (pos // cols) * row_h
            ax = fig.add_axes([(x0 + left) / width, 1 - (y0 + top + axis_h) / height, axis_w / width, axis_h / height])
            ps.style_ax(ax)
            if full:
                letter = chr(65 + idx) if idx < 26 else str(idx + 1)
                text_pt(x0 + 3.3, y0 + 7.6, letter, ps.PANEL_PT, "left", weight="bold")
            text_pt(x0 + left + axis_w / 2, y0 + 7.6, c or "Composition", ps.LABEL_PT + 0.3, weight="bold")

            sub = values if c is None else values.loc[values.feature == c]
            tab = (
                result["joint"].dropna(subset=["group1"])
                if c is None
                else result["pairwise"].loc[result["pairwise"].feature == c]
            )
            ticks = nice_ticks(100 if c is None else sub.abundance_pct.max(), max_cap=100.0)
            ax.set(xlim=(-0.56, ng - 0.44), ylim=(0, ticks[-1]), xticks=[], yticks=ticks)
            ax.set_yticklabels([f"{v:g}" for v in ticks], fontsize=ps.TICK_PT - 0.25)
            ax.spines["bottom"].set_zorder(1.6)
            ax.set_ylabel("Mean abundance (%)" if c is None else "Abundance (%)", fontsize=ps.LABEL_PT - 0.3)
            ax.yaxis.set_label_coords(-18.7 / axis_w, 0.5)

            pairs = add_pairwise_p(
                ax, tab, groups, step_pt=bracket_step, alpha=alpha,
                linewidth=ps.AXIS_LW, fontsize=ps.TICK_PT - 0.05, color=ink,
            )
            printed.append(pairs.assign(feature=c or "Composition"))

            blocks = [sub.loc[sub.group == g].sort_values("sample") for g in groups]
            if c is not None:
                ys = [b.abundance_pct.to_numpy() for b in blocks]
                coords = [y * axis_h / ticks[-1] for y in ys]
                diameter = min(layout_beeswarm(v, spacing * 0.935, point_pt)[1] for v in coords)
                if diameter < 1.18:
                    dense.append(c)

            for i, (g, block) in enumerate(zip(groups, blocks)):
                x = x0 + left + spacing * (i + 0.56)
                text_pt(x, y0 + top + axis_h + 7.6, labels[i], ps.TICK_PT - 0.35)
                text_pt(x, y0 + top + axis_h + 16.2, r"$n$ = " + str(block["sample"].nunique()), ps.NOTE_PT + 0.1, color="#404040")
                if c is None:
                    bottom = 0.0
                    for k, v in block.groupby("feature").abundance_pct.mean().loc[feats].items():
                        ax.bar(i, v, width=0.665, bottom=bottom, color=colors[k], lw=0)
                        bottom += v
                    continue
                shade = (1 - box_alpha) + box_alpha * np.array(mpl.colors.to_rgb(colors[g]))
                props = dict(lw=ps.AXIS_LW, color=ink)
                ax.boxplot(
                    [ys[i]], positions=[i], widths=0.54, whis=1.5, patch_artist=True,
                    manage_ticks=False, showfliers=False, capprops=props, whiskerprops=props,
                    boxprops=dict(edgecolor=ink, facecolor=shade, lw=ps.AXIS_LW),
                    medianprops=dict(color=ink, lw=0.8, zorder=3.9),
                )
                dx, _ = layout_beeswarm(coords[i], spacing * 0.935, diameter)
                ax.scatter(
                    i + dx / spacing, ys[i], s=diameter**2, lw=0.18,
                    facecolor=colors[g], edgecolor="white", clip_on=False, zorder=4,
                )

        if lines:
            for j, k in enumerate(feats):
                row, col = divmod(j, per_row)
                length = min(len(feats) - row * per_row, per_row)
                x = width / 2 + (col - (length - 1) / 2) * key_step - (15 if full else 13)
                y = body + (6 if full else 4) + 10 * row
                fig.add_artist(
                    Rectangle(
                        (x / width, 1 - (y + 2.9) / height), 5.8 / width, 5.8 / height,
                        transform=fig.transFigure, facecolor=colors[k], edgecolor="none",
                    )
                )
                text_pt(x + 7.8, y, k, ps.LEGEND_PT - 0.1, "left")

        stats = pd.concat(printed, ignore_index=True)
        src = (values if full or 0 in indices else sub).copy()
        src.attrs.update(
            settings=settings,
            colors=colors,
            p_labels=stats.astype(object).where(stats.notna(), None).to_dict("records"),
            dense_scatter=dense,
            alpha_bold=alpha,
        )
        method = "CLR Euclidean PERMANOVA" if 0 in indices else ""
        if full or 0 not in indices:
            method += (" / " if method else "") + "two-sided Mann-Whitney U, asymptotic, continuity correction"
        try:
            qc = ps.save_figure(
                fig, path, src, method=method, correction="Raw P, no adjustment",
                notes="Independent sample IDs assumed. Zeros and outliers retained.",
                show=show if full else False, close=True, allow_draft_font=allow_draft_font,
            )
        finally:
            plt.close(fig)
        if full:
            stats.to_csv(dest / f"{stem}_P.csv", index=False, encoding="utf-8-sig")
        return qc

    with mpl.rc_context():
        font = ps.set_publication_style()
        mpl.rcParams.update(
            {
                "mathtext.fontset": "custom",
                "mathtext.rm": font,
                "mathtext.it": f"{font}:italic",
                "mathtext.bf": f"{font}:bold",
                "axes.edgecolor": ink,
                "axes.labelcolor": ink,
                "text.color": ink,
            }
        )
        reports = {"combined": export(list(range(len(names))), dest / stem)}
        if singles:
            for i, c in enumerate(names):
                label = c or "Composition"
                prefix = chr(65 + i) if i < 26 else str(i + 1)
                safe = re.sub(r"[^\w-]", "_", label)
                reports[label] = export([i], dest / "panels" / f"{prefix}_{safe}")
    return reports


# ================================================================
# 3. 一行快捷入口（CN 生态位 / 细胞比例通用）
# ================================================================
def _resolve_observed_groups(obs: pd.DataFrame, group_key: str, preferred_groups=None) -> list[str]:
    labels = obs[group_key]
    observed = list(labels.dropna().unique())
    if isinstance(labels.dtype, pd.CategoricalDtype) and labels.cat.ordered:
        observed = [g for g in labels.cat.categories if g in observed]
    names: dict[str, str] = {}
    for x in observed:
        label = str(x).strip()
        names.setdefault(label.casefold(), label)
    if not preferred_groups:
        return list(names.values())
    pref_keys = {g.casefold() for g in preferred_groups}
    ordered = [names[g.casefold()] for g in preferred_groups if g.casefold() in names]
    ordered += [name for key, name in names.items() if key not in pref_keys]
    return ordered


def plot_cn_pairwise(
    adata_sp,
    group_key: str = "class",
    sample_key: str = "orig.ident",
    cn_key: str = "NICHES",
    exclude_cn=(),
    *,
    preferred_groups=None,
    min_cells: int = 30,
    output_root: str | Path | None = None,
    **plot_options,
) -> dict:
    """空间 CN 生态位快捷入口。"""
    obs = getattr(adata_sp, "obs", adata_sp)
    missing = [k for k in (group_key, sample_key, cn_key) if k not in obs.columns]
    if missing:
        raise KeyError(f"缺少列 {missing}")
    groups = _resolve_observed_groups(obs, group_key, preferred_groups)
    exclude_list = [] if exclude_cn is None else ([exclude_cn] if isinstance(exclude_cn, str) else list(exclude_cn))
    removed = sorted({_normalize_feature_name(x, True) for x in exclude_list})
    suffix = "without_" + "_".join(removed) if removed else "all_CN"
    tag = re.sub(r"[^\w.-]+", "_", f"{group_key}_{sample_key}_{cn_key}_{suffix}")
    folder = Path(ps.OUT if output_root is None else output_root) / "04_Niche_abundance_pairwise" / tag
    result = compare_composition(
        adata_sp,
        sample_key=sample_key,
        group_key=group_key,
        feature_key=cn_key,
        group_order=groups,
        exclude=removed,
        min_cells=min_cells,
        min_n=3,
        permutations=9999,
        seed=42,
        normalize_cn=True,
        output_dir=folder,
        plot=True,
        stem="CN_pairwise",
        **plot_options,
    )
    result["output_dir"] = folder.resolve()
    print("样本量", result["settings"]["n"], "输出目录", result["output_dir"])
    return result


def plot_cell_proportions(
    adata,
    celltype_col: str = "secondtype",
    group_col: str = "Patho",
    sample_col: str = "orig.ident",
    exclude=(),
    *,
    preferred_groups=None,
    min_cells: int = 1,
    output_root: str | Path | None = None,
    **plot_options,
) -> dict:
    """细胞类型比例比较快捷入口（替代旧版 compare_cell_proportions）。"""
    obs = getattr(adata, "obs", adata)
    missing = [k for k in (group_col, sample_col, celltype_col) if k not in obs.columns]
    if missing:
        raise KeyError(f"缺少列 {missing}")
    groups = _resolve_observed_groups(obs, group_col, preferred_groups)
    exclude_list = [] if exclude is None else ([exclude] if isinstance(exclude, str) else list(exclude))
    tag = re.sub(r"[^\w.-]+", "_", f"{group_col}_{sample_col}_{celltype_col}")
    folder = Path(ps.OUT if output_root is None else output_root) / "04_Cell_proportion_pairwise" / tag
    result = compare_composition(
        adata,
        sample_key=sample_col,
        group_key=group_col,
        feature_key=celltype_col,
        group_order=groups,
        exclude=exclude_list,
        min_cells=min_cells,
        min_n=3,
        permutations=9999,
        seed=42,
        normalize_cn=False,
        output_dir=folder,
        plot=True,
        stem="CellProp_pairwise",
        **plot_options,
    )
    result["output_dir"] = folder.resolve()
    print("样本量", result["settings"]["n"], "输出目录", result["output_dir"])
    return result
