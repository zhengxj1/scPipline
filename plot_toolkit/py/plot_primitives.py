# -*- coding: utf-8 -*-
"""跨图种复用的通用统计与物理排版零件（非参两两检验、P 值括号、Beeswarm 排点、智能刻度）。"""

from __future__ import annotations

from itertools import combinations

import matplotlib as mpl
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu


def pairwise_mwu(
    data: pd.DataFrame,
    *,
    sample_key: str = "sample",
    group_key: str = "group",
    feature_key: str = "feature",
    value_key: str = "value",
    group_order=None,
    min_n: int = 3,
    value_bounds: tuple[float, float] | None = None,
) -> pd.DataFrame:
    """长表按特征逐对做双侧 Mann-Whitney U 检验（每行一个样本 x 特征）。

    返回双侧原始 P、两组 n、中位数差（前组减后组）和 Cliff's delta。
    若比较 0-100 百分比，可传入 value_bounds=(0, 100) 进行范围校验。
    """
    d = data[[sample_key, group_key, feature_key, value_key]].copy()
    d.columns = ["sample", "group", "feature", "val"]
    if d.empty or d[["sample", "group", "feature"]].isna().any().any():
        raise ValueError("需要非空长表，样本、分组和特征标识不能缺失")
    if d.duplicated(["sample", "feature"]).any() or d.groupby("sample", observed=True).group.nunique().gt(1).any():
        raise ValueError("一个样本只能属于一组，每个样本 x 特征只能有一行。请先汇总或检查样本 ID")
    d["val"] = pd.to_numeric(d.val, errors="raise")
    finite_vals = d.val.dropna()
    if not np.isfinite(finite_vals).all():
        raise ValueError("数值列存在无穷值")
    if value_bounds is not None:
        lo, hi = value_bounds
        if not finite_vals.between(lo, hi).all():
            raise ValueError(f"请传入 {lo}-{hi} 范围内的有限数值")

    groups = list(pd.unique(d.group) if group_order is None else group_order)
    if len(set(groups)) != len(groups) or len(groups) < 2 or set(groups) != set(d.group):
        raise ValueError("group_order 需与表中分组一一对应，至少两组。仅比较子集时请先筛选")
    if not isinstance(min_n, (int, np.integer)) or min_n < 2:
        raise ValueError("min_n 必须是至少为 2 的整数")

    rows = []
    for feat, block in d.groupby("feature", observed=True, sort=False):
        values = {g: block.loc[block.group == g, "val"].dropna().to_numpy(float) for g in groups}
        for a, b in combinations(groups, 2):
            x, y = values[a], values[b]
            n1, n2 = len(x), len(y)
            m1, m2 = (np.median(v) if len(v) else np.nan for v in (x, y))
            u = p = delta = np.nan
            if min(n1, n2) >= min_n:
                u, p = mannwhitneyu(x, y, alternative="two-sided", method="asymptotic", use_continuity=True)
                delta = 2 * u / (n1 * n2) - 1
            rows.append(
                {
                    feature_key: feat,
                    "group1": a,
                    "group2": b,
                    "n1": n1,
                    "n2": n2,
                    "median1": m1,
                    "median2": m2,
                    "difference": m1 - m2,
                    "cliffs_delta": delta,
                    "U": u,
                    "p_raw": p,
                    "status": "ok" if np.isfinite(p) else "insufficient_n",
                }
            )
    return pd.DataFrame(rows)


def format_p_string(p: float) -> str:
    """期刊标准 P 值格式化（斜体 P、真实减号）。"""
    if not np.isfinite(p):
        return "n.d."
    if p == 0:
        return r"$P$ < 1e−300"
    number = f"{p:.3f}" if p >= 0.1 else f"{p:.4f}" if p >= 0.001 else f"{p:.2e}".replace("e-0", "e−")
    return r"$P$ = " + number


def add_pairwise_p(
    ax,
    tests: pd.DataFrame,
    group_order,
    *,
    positions=None,
    start_pt: float = 9.0,
    step_pt: float = 13.0,
    fontsize: float = 6.45,
    alpha: float = 0.05,
    linewidth: float = 0.5,
    color: str = "#151515",
) -> pd.DataFrame:
    """向已有 ax 顶部按物理 pt 间距逐对绘制显著性括号与 P 值，不受 y 轴量纲或对数坐标影响。"""
    groups = list(group_order)
    xs = np.arange(len(groups)) if positions is None else np.asarray(positions)
    if len(xs) != len(groups) or len(set(xs)) != len(groups):
        raise ValueError("positions 需与每个分组的位置一一对应")
    order = sorted(combinations(range(len(groups)), 2), key=lambda ij: ij[1] - ij[0])
    lookup = {frozenset((t.group1, t.group2)): t.p_raw for t in tests.itertuples()}
    expected = {frozenset(pair) for pair in combinations(groups, 2)}
    if len(lookup) != len(tests) or set(lookup) != expected:
        raise ValueError("请传入单个特征全部组对的检验结果，每对恰好一行")

    printed = []
    trans = ax.get_xaxis_transform()
    tip = 1 - 1.8 / (72 * ax.get_position().height * ax.figure.get_figheight())
    for level, (i, j) in enumerate(order):
        a, b = groups[i], groups[j]
        p = lookup[frozenset((a, b))]
        y = start_pt + level * step_pt

        def shift(dy):
            return trans + mpl.transforms.ScaledTranslation(0, dy / 72, ax.figure.dpi_scale_trans)

        ax.plot(
            [xs[i], xs[i], xs[j], xs[j]],
            [tip, 1, 1, tip],
            lw=linewidth,
            color=color,
            transform=shift(y),
            clip_on=False,
            solid_capstyle="butt",
            solid_joinstyle="miter",
        )
        label = format_p_string(p)
        ax.text(
            (xs[i] + xs[j]) / 2,
            1,
            label,
            transform=shift(y + 4.55),
            fontsize=fontsize,
            ha="center",
            va="center",
            weight="bold" if np.isfinite(p) and p < alpha else "normal",
            clip_on=False,
        )
        printed.append(dict(group1=a, group2=b, p_raw=p, printed=label))
    return pd.DataFrame(printed)


def layout_beeswarm(y: np.ndarray, span: float, max_d: float) -> tuple[np.ndarray, float]:
    """仅沿 x 轴（pt 空间）防重叠排点，不改动任何 y 值。超过 120 点自动降级为确定性抖动。"""
    if len(y) <= 120:
        for diameter in np.arange(max_d, 1.18, -0.05):
            gap = diameter + 0.13
            placed: list[tuple[float, float]] = []
            dx = np.zeros(len(y))
            for j in np.argsort(y, kind="stable"):
                near = [(x, z) for x, z in placed if abs(y[j] - z) < gap]
                candidates = [0.0]
                for x, z in near:
                    h = np.sqrt(max(0.0, gap**2 - (y[j] - z) ** 2)) + 0.002
                    candidates.extend((x - h, x + h))
                dx[j] = min(
                    (u for u in candidates if all((u - x) ** 2 + (y[j] - z) ** 2 >= gap**2 - 1e-7 for x, z in near)),
                    key=abs,
                )
                placed.append((dx[j], y[j]))
            if np.ptp(dx) + diameter <= span:
                return dx - (dx.max() + dx.min()) / 2, float(diameter)
    return np.random.default_rng(0).uniform(-0.43 * span, 0.43 * span, len(y)), float(min(max_d, 1.15))


def nice_ticks(peak: float, *, max_cap: float | None = 100.0) -> np.ndarray:
    """生成清爽的 0 起点等距刻度；百分比场景默认封顶 100。"""
    if peak <= 0:
        return np.linspace(0, 1, 5)
    peak = peak * 1.025
    if max_cap is not None:
        peak = min(float(max_cap), peak)
    scale = 10.0 ** np.floor(np.log10(peak))
    for limit, steps in [
        (1, 4), (1.5, 3), (2, 4), (2.5, 5), (3, 3),
        (4, 4), (5, 5), (6, 3), (8, 4), (10, 4),
    ]:
        if limit * scale >= peak:
            return np.linspace(0, limit * scale, steps + 1)
    return np.linspace(0, peak, 5)
