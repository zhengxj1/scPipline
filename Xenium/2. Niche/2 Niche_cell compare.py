# %% 1. 在加载 adata_sp 的同一 VS Code 交互内核运行。本段调整输出、版式和字体。
from pathlib import Path
import pandas as pd

CN_ROOT = Path.cwd() / "CODEX plot" / "06_Xenium" / "10_Niche_cell_compare"
CN_LAYOUT = dict(ncols=4, width_mm=180, kind="boxplot", point_pt=3.05,
                 singles=True, show=True, allow_draft_font=True)
# 正式出图可将 allow_draft_font 改为 False，强制使用 Arial / Helvetica。
# 如果改画小提琴图，将 kind 改成 "violin"，并换一个输出目录以保留原图。
CN_GROUPS = ["AC", "NEC", "Stemness"]
CN_KEYS = [f"CN_{i:02d}" for i in range(8)]
CN_MIN_CELLS = 30
# 兼容 0. Setup.py 的拼写和常见别名，优先取当前会话已加载的颜色。
CN_PALETTE = next((globals()[k] for k in ("color_maping", "colormapping", "color_mapping")
                   if isinstance(globals().get(k), dict)), {})
if "adata_sp" not in globals():
    raise RuntimeError("请在加载了 adata_sp 的同一交互内核运行本文件的各个单元。")

# %% 2. 运行一次。内置 scPipline 7db1d3e 的组成分析和基础绘图函数，离线可用。
# region plot_toolkit，可折叠。独立作用域，避免覆盖 0. Setup.py 里的同名函数和色表。
def _make_cn_toolkit():
    from types import SimpleNamespace
    # ---- plot_toolkit/py/project_style.py ----
    # -*- coding: utf-8 -*-








    import colorsys
    import json
    import platform
    import re
    import urllib.request
    import warnings
    import zlib
    from importlib import metadata
    from pathlib import Path

    import matplotlib as mpl
    import matplotlib.pyplot as plt
    import numpy as np
    import pandas as pd
    from matplotlib import font_manager
    from matplotlib.collections import PathCollection

    try:
        from pypdf import PdfReader
    except ImportError:
        PdfReader = None

    try:
        from IPython import get_ipython
        from IPython.display import Image as IPyImage, display
    except ImportError:
        IPyImage = None


    # ================================================================
    # 全局运行参数
    # ================================================================
    OUT = Path(".")
    SHOW_PLOTS = True
    STRICT_COLORS = False  # True 时未登记的类别直接报错，适合锁定投稿终版
    ALLOW_DRAFT_FONT = False
    FONT_FILES: tuple[str, ...] = ()  # 本机已授权的 Arial 常规/粗体 .ttf 路径列表
    PREFERRED_FONTS = ("Arial", "Helvetica")
    FONT_FAMILY: str | None = None

    # 物理印刷尺寸、字号与线宽常量
    SINGLE_MM = 89.0
    DOUBLE_MM = 180.0
    PANEL_PT = 8.5
    LABEL_PT = 7.5
    TICK_PT = 6.5
    LEGEND_PT = 6.5
    NOTE_PT = 6.0
    AXIS_LW = 0.5
    GUIDE_LW = 0.35
    TICK_LEN = 2.5
    EXPORT_DPI = 600
    RASTER_THRESHOLD = 5000
    FEATURE_Q = (0.01, 0.99)
    Z_LIMIT = 2.0

    color_maping: dict[str, str] = {}
    _auto_color_labels: set[str] = set()

















    # ================================================================
    # 配色加载、校验与解析
    # ================================================================
    def _as_hex(value) -> str:
        if isinstance(value, str):
            value = value.strip()
            if re.fullmatch(r"[0-9A-Fa-f]{6}(?:[0-9A-Fa-f]{2})?", value):
                value = "#" + value
            if re.fullmatch(r"#[0-9A-Fa-f]{6}(?:[0-9A-Fa-f]{2})?", value):
                return value
        rgba = mpl.colors.to_rgba(value)
        return mpl.colors.to_hex(rgba, keep_alpha=rgba[3] != 1)


    def _label_key(label, case_insensitive: bool = True) -> str:
        text = str(label).strip()
        # 仅在配色时兼容 CN1、CN_1、CN_01；不会重写 NICHES 或合并统计单元。
        hit = re.fullmatch(r"CN_?([0-9]+)", text, flags=re.I if case_insensitive else 0)
        if hit:
            text = f"CN_{int(hit.group(1)):02d}"
        return text.casefold() if case_insensitive else text


    def _check_colors(mapping: dict[str, str]) -> dict[str, str]:
        keys: dict[str, str] = {}
        for name, hue in mapping.items():
            if not isinstance(name, str) or not name.strip() or name != name.strip():
                raise ValueError(f"分类名有误 {name!r}")
            key = _label_key(name)
            if key in keys:
                raise ValueError(f"颜色表中等价标签重复 {name!r} 和 {keys[key]!r}")
            if not mpl.colors.is_color_like(hue):
                raise ValueError(f"{name} 的颜色无法识别 {hue!r}")
            keys[key] = name
        return keys


    def _suggest_color(label: str) -> str:
        """确定性建议色：相同标签在子集、换序或重启后均保持一致。"""
        code = zlib.crc32(label.casefold().encode("utf-8"))
        hue = (code % 3600) / 3600
        sat = 0.43 + ((code >> 13) % 19) / 100
        light = 0.40 + ((code >> 20) % 20) / 100
        return mpl.colors.to_hex(colorsys.hls_to_rgb(hue, light, sat))


    def load_palette(source: str | Path | dict[str, str], *, replace: bool = False) -> dict[str, str]:
        """从本地 JSON 路径、HTTP/HTTPS Raw URL 或字典加载配色，默认叠加到 color_maping。"""
        if isinstance(source, dict):
            data = source
        else:
            src = str(source)
            if src.startswith(("http://", "https://")):
                with urllib.request.urlopen(src, timeout=15) as resp:
                    data = json.loads(resp.read().decode("utf-8"))
            else:
                data = json.loads(Path(src).expanduser().read_text(encoding="utf-8"))
        if not isinstance(data, dict):
            raise ValueError("配色 JSON 必须是键值对象")
        cleaned = {k: _as_hex(v) for k, v in data.items()}
        # 先完整校验，再原位更新，防止错误覆盖文件破坏主色表或外部引用。
        incoming = _check_colors(cleaned)
        kept = {} if replace else {k: v for k, v in color_maping.items() if _label_key(k) not in incoming}
        merged = {**kept, **cleaned}
        _check_colors(merged)
        _auto_color_labels.intersection_update(kept)
        color_maping.clear()
        color_maping.update(merged)
        return color_maping













    def resolve_palette(
        labels,
        palette_override: dict[str, str] | None = None,
        section: str | None = None,
        case_insensitive: bool = True,
    ) -> dict[str, str]:
        """返回保留调用方原始键名的颜色字典；未登记标签在非严格模式下自动生成暂定色。"""
        palette = color_maping
        if palette_override is not None and palette_override is not palette:
            raise ValueError("请直接更新 project_style.color_maping 或调用 load_palette()，调用时省略第二个参数")
        lookup = _check_colors(palette)
        if not case_insensitive:
            lookup = {_label_key(k, False): k for k in palette}
        if isinstance(labels, str):
            labels = [labels]
        result: dict[str, str] = {}
        pending: dict[str, tuple[str, str]] = {}
        for label in labels:
            if pd.isna(label) or not str(label).strip():
                raise ValueError("请显式指定缺失标签的去向，例如先填入 Unknown 或 Unassigned")
            raw = str(label).strip()
            match = lookup.get(_label_key(raw, case_insensitive))
            if match is not None:
                if STRICT_COLORS and match in _auto_color_labels:
                    raise KeyError(f"{match} 是暂定色，请在 config/color_maping.json 中确认")
                result[label] = palette[match]
            else:
                if not case_insensitive and any(_label_key(raw) == _label_key(k) for k in palette):
                    raise KeyError(f"请核对大小写 {raw}")
                alt = _label_key(raw, case_insensitive)
                if alt not in pending:
                    pending[alt] = (raw, _suggest_color(alt))
                result[label] = pending[alt][1]
        if pending:
            unknown = dict(pending.values())
            if STRICT_COLORS:
                raise KeyError(f"{section or '分类'} 未登记标签 {list(unknown)}")
            palette.update(unknown)
            _auto_color_labels.update(unknown)
            warnings.warn(
                f"{section or '分类'} 暂定色已写入 color_maping，请确认后补入 config/color_maping.json: {unknown}",
                stacklevel=2,
            )
        return result














    # ================================================================
    # 印刷风格、坐标轴与质检导出
    # ================================================================
    def mm_to_inch(mm: float) -> float:
        return float(mm) / 25.4


    def _safe_fname(text: str) -> str:
        return "".join(c if c.isalnum() or c in "_-" else "_" for c in str(text))


    def _show_saved_plot_inline(png_path: Path) -> None:
        if IPyImage is None:
            return
        try:
            if get_ipython() is not None:
                display(IPyImage(filename=str(png_path)))
        except (ValueError, OSError) as exc:
            warnings.warn(f"预览读取失败 {exc}", stacklevel=2)


    def set_publication_style(font_files=None) -> str:
        """全局设置应在 seaborn 导入之后执行；更换字体或重置主题后可再次调用。"""
        nonlocal FONT_FAMILY
        for file in FONT_FILES if font_files is None else font_files:
            font_manager.fontManager.addfont(str(Path(file).expanduser()))
        available = {f.name for f in font_manager.fontManager.ttflist}
        faces = [f for f in (*PREFERRED_FONTS, "Liberation Sans", "DejaVu Sans") if f in available]
        FONT_FAMILY = faces[0]
        if FONT_FAMILY not in PREFERRED_FONTS:
            warnings.warn(
                f"Arial / Helvetica 不可用，预览使用 {FONT_FAMILY}。正式出图前请配置 FONT_FILES。",
                stacklevel=2,
            )
        mpl.rcParams.update(
            {
                "font.family": "sans-serif",
                "font.sans-serif": faces,
                "pdf.fonttype": 42,
                "ps.fonttype": 42,
                "pdf.use14corefonts": False,
                "text.usetex": False,
                "axes.unicode_minus": True,
                "svg.fonttype": "none",
                "font.size": LABEL_PT,
                "axes.labelsize": LABEL_PT,
                "axes.titlesize": LABEL_PT,
                "xtick.labelsize": TICK_PT,
                "ytick.labelsize": TICK_PT,
                "legend.fontsize": LEGEND_PT,
                "legend.title_fontsize": LEGEND_PT,
                "legend.frameon": False,
                "legend.handlelength": 1.25,
                "legend.handletextpad": 0.45,
                "legend.labelspacing": 0.32,
                "axes.spines.right": False,
                "axes.spines.top": False,
                "axes.spines.left": True,
                "axes.spines.bottom": True,
                "axes.grid": False,
                "axes.linewidth": AXIS_LW,
                "axes.labelpad": 2.0,
                "lines.linewidth": 0.85,
                "figure.facecolor": "white",
                "axes.facecolor": "white",
                "savefig.facecolor": "white",
                "figure.dpi": 120,
                "savefig.dpi": EXPORT_DPI,
                "savefig.bbox": None,
                "savefig.transparent": False,
                "figure.figsize": (mm_to_inch(SINGLE_MM), mm_to_inch(65)),
                "figure.constrained_layout.w_pad": 1.6 / 72,
                "figure.constrained_layout.h_pad": 1.6 / 72,
                **{
                    f"{axis}tick.{name}": value
                    for axis in "xy"
                    for name, value in [
                        ("direction", "out"),
                        ("major.width", AXIS_LW),
                        ("major.size", TICK_LEN),
                        ("major.pad", 2.0),
                    ]
                },
                **{f"boxplot.{name}props.linewidth": AXIS_LW for name in ("box", "cap", "whisker", "median")},
            }
        )
        return FONT_FAMILY


    def style_ax(ax, *, matrix: bool = False):
        ax.set_facecolor("white")
        ax.grid(False)
        ax.tick_params(
            axis="both",
            direction="out",
            length=0 if matrix else TICK_LEN,
            width=AXIS_LW,
            labelsize=TICK_PT,
            pad=2,
        )
        for side, spine in ax.spines.items():
            spine.set_visible(matrix or side in ("left", "bottom"))
            spine.set_linewidth(AXIS_LW)
        return ax


    def _inspect_figure(fig) -> dict:
        """自动检测文本/图例出界、相邻刻度重叠与过小字号。"""
        fig.canvas.draw()
        fig.canvas.draw()
        renderer = fig.canvas.get_renderer()
        texts, tick_sets = list(fig.texts), []
        for ax in fig.axes:
            if not ax.get_visible():
                continue
            texts.extend(ax.texts)
            texts.append(ax.title)
            if not ax.axison:
                continue
            for axis in (ax.xaxis, ax.yaxis):
                if not axis.get_visible():
                    continue
                texts.extend([axis.label, axis.get_offset_text()])
                lo, hi = sorted(axis.get_view_interval())
                eps = (hi - lo) * 1e-10
                ticks = [
                    t
                    for t in axis.get_major_ticks() + axis.get_minor_ticks()
                    if t.get_visible() and lo - eps <= t.get_loc() <= hi + eps
                ]
                for side in ("label1", "label2"):
                    labels = [getattr(t, side) for t in sorted(ticks, key=lambda z: z.get_loc())]
                    tick_sets.append(labels)
                    texts.extend(labels)
        for legend in fig.findobj(mpl.legend.Legend):
            if legend.get_visible():
                texts.extend([legend.get_title(), *legend.get_texts()])
        visible = [
            t
            for t in texts
            if t.get_visible() and t.get_text().strip() and t.get_window_extent(renderer).width > 0
        ]
        fonts = sorted({t.get_fontproperties().get_name() for t in visible})
        pts = [t.get_fontsize() for t in visible]
        risk = []

        def outside(bounds):
            return (
                bounds.xmin < -1
                or bounds.ymin < -1
                or bounds.xmax > fig.bbox.xmax + 1
                or bounds.ymax > fig.bbox.ymax + 1
            )

        for t in visible:
            if outside(t.get_window_extent(renderer)):
                risk.append("文本可能出界 " + t.get_text()[:50])
        for legend in fig.findobj(mpl.legend.Legend):
            if legend.get_visible() and outside(legend.get_window_extent(renderer)):
                risk.append("图例可能出界")
        for ticks in tick_sets:
            boxes = [t.get_window_extent(renderer) for t in ticks if t.get_visible() and t.get_text()]
            if any(x.overlaps(y) for x, y in zip(boxes, boxes[1:])):
                risk.append("相邻刻度包围框重叠，请看预览")
        if pts and min(pts) < 5:
            risk.append("有小于 5 pt 的文字")
        return dict(
            size_mm=[round(float(x) * 25.4, 3) for x in fig.get_size_inches()],
            font_families=fonts,
            font_pt=[min(pts), max(pts)] if pts else [],
            rotations_deg=sorted({float(t.get_rotation()) for t in visible if t.get_rotation()}),
            layout_warnings=sorted(set(risk)),
        )


    def _version_report() -> dict[str, str | None]:
        info: dict[str, str | None] = {"python": platform.python_version()}
        for name in (
            "numpy", "pandas", "matplotlib", "seaborn", "scipy",
            "scikit-learn", "statsmodels", "anndata", "scanpy",
            "squidpy", "pypdf", "ipython",
        ):
            try:
                info[name] = metadata.version(name)
            except metadata.PackageNotFoundError:
                info[name] = None
        return info


    def save_figure(
        fig,
        stem: str | Path,
        source_data: pd.DataFrame,
        *,
        method: str = "未做假设检验",
        correction: str = "不适用",
        notes: str | None = None,
        allow_draft_font: bool | None = None,
        show: bool | None = None,
        close: bool = False,
    ) -> dict:
        """导出同名 PDF、600 DPI PNG、源数据 CSV 及 QC JSON，并校验 PDF 物理毫米尺寸。"""
        if not isinstance(source_data, pd.DataFrame) or source_data.empty:
            raise ValueError("请提供直接用于绘图的非空 DataFrame")
        path = Path(stem)
        if path.suffix.lower() in (".pdf", ".png", ".csv"):
            path = path.with_suffix("")
        path.parent.mkdir(parents=True, exist_ok=True)

        raster_count = 0
        for ax in fig.axes:
            dots = [p for p in ax.collections if isinstance(p, PathCollection)]
            total = sum(len(p.get_offsets()) for p in dots)
            for p in dots:
                if total > RASTER_THRESHOLD:
                    p.set_rasterized(True)
                if p.get_rasterized():
                    raster_count += len(p.get_offsets())

        qc = _inspect_figure(fig)
        allow_draft = ALLOW_DRAFT_FONT if allow_draft_font is None else allow_draft_font
        unexpected = sorted(set(qc["font_families"]) - set(PREFERRED_FONTS))
        if unexpected and not allow_draft:
            raise RuntimeError(
                f"图中使用了 {unexpected}。先配置 Arial / Helvetica 并重画，或设置 allow_draft_font=True 生成校样。"
            )

        qc.update(
            draft_font=bool(unexpected),
            rasterized_points=raster_count,
            source_rows=len(source_data),
            source=source_data.attrs,
            method=method,
            correction=correction,
            notes=notes,
            png_dpi=EXPORT_DPI,
            versions=_version_report(),
        )
        if qc["layout_warnings"]:
            warnings.warn("；".join(qc["layout_warnings"]), stacklevel=2)

        paths = {ext: Path(f"{path}.{ext}") for ext in ("pdf", "png", "csv", "qc.json")}
        with mpl.rc_context(
            {
                "pdf.fonttype": 42,
                "ps.fonttype": 42,
                "savefig.bbox": None,
                "pdf.use14corefonts": False,
                "savefig.transparent": False,
            }
        ):
            fig.savefig(paths["pdf"], dpi=EXPORT_DPI, facecolor="white")
            fig.savefig(paths["png"], dpi=EXPORT_DPI, facecolor="white")

        if PdfReader is not None:
            page = PdfReader(str(paths["pdf"])).pages[0].mediabox
            qc["pdf_mm"] = [round(float(x) * 25.4 / 72, 3) for x in (page.width, page.height)]
            if not np.allclose(qc["size_mm"], qc["pdf_mm"], atol=0.02):
                raise RuntimeError("导出 PDF 的物理尺寸与设计稿不一致")

        source_data.to_csv(paths["csv"], index=False, encoding="utf-8-sig")
        paths["qc.json"].write_text(json.dumps(qc, ensure_ascii=False, indent=2, default=str), encoding="utf-8")
        print(
            path.name, qc["size_mm"], "mm", qc["font_pt"], "pt",
            qc["font_families"], "栅格化点数", raster_count, "质检", qc["layout_warnings"],
        )
        if SHOW_PLOTS if show is None else show:
            _show_saved_plot_inline(paths["png"])
        if close:
            plt.close(fig)
        return qc

    load_palette({'AC': '#008B45',
     'NEC': '#0073C2',
     'Stemness': '#EFC000',
     'CN_01': '#FC8D62',
     'CN_02': '#8DA0CB',
     'CN_03': '#E78AC3',
     'CN_04': '#A6D854',
     'CN_05': '#FFD92F',
     'CN_06': '#E5C494',
     'CN_07': '#B3B3B3'})
    ps = SimpleNamespace(**locals().copy())

    # ---- plot_toolkit/py/plot_primitives.py ----
    # -*- coding: utf-8 -*-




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

    # ---- plot_toolkit/py/base.py ----
    # -*- coding: utf-8 -*-





    import warnings
    import matplotlib as mpl
    import matplotlib.pyplot as plt
    import numpy as np
    import pandas as pd
    from matplotlib.colors import LinearSegmentedColormap, Normalize, TwoSlopeNorm
    from matplotlib.lines import Line2D










    # -- 1. 与 Xenium 的 0. Setup.py 一致，尺寸按最终印刷宽度指定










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


    # -- 2. 组间分布。箱线与小提琴共用样本验证、配色和原始点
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


    # -- 3. 柱图、散点和折线。汇总或拟合由上游单独完成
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

    # ---- plot_toolkit/py/plot_composition.py ----
    # -*- coding: utf-8 -*-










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
            # 保留 001、01 等 ID 及名为 NA 的分组，空白数值仍按缺测读取。
            key_types = {k: str for k in ("sample", "group", "group1", "group2", "feature", "niche")}
            df = pd.read_csv(folder / f"{name}.csv", dtype=key_types, keep_default_na=False, na_values=[""])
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
        kind: str = "boxplot",
        show: bool | None = None,
        allow_draft_font: bool | None = None,
    ) -> dict:
        """读取 compare_composition / load_composition 结果，导出拼版图与独立子图。"""
        if kind not in ("boxplot", "violin"):
            raise ValueError("kind 必须为 boxplot 或 violin")
        draw_distribution = plot_boxplot if kind == "boxplot" else plot_violin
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
                # 仅在此处定义组成的统计口径。堆叠柱按独立样本等权取均值。
                if c is None:
                    means = sub.groupby(["group", "feature"], observed=True, as_index=False).abundance_pct.mean()
                    plot_bar(ax, means, "group", "abundance_pct", group="feature", stack=True,
                             order=groups, group_order=feats, legend=False)
                else:
                    drawn = draw_distribution(
                        ax, sub, "group", "abundance_pct", sample_key="sample", order=groups,
                        point_pt=point_pt, box_alpha=box_alpha, show_n=False, ylim=(0, ticks[-1]),
                    )
                    if drawn.attrs["dense_scatter"]:
                        dense.append(c)
                ax.set(ylim=(0, ticks[-1]), xticks=[], yticks=ticks)
                ax.set_yticklabels([f"{v:g}" for v in ticks], fontsize=ps.TICK_PT - 0.25)
                ax.spines["bottom"].set_zorder(1.6)
                ax.set_ylabel("Mean abundance (%)" if c is None else "Abundance (%)", fontsize=ps.LABEL_PT - 0.3)
                ax.yaxis.set_label_coords(-18.7 / axis_w, 0.5)

                pairs = add_pairwise_p(
                    ax, tab, groups, step_pt=bracket_step, alpha=alpha,
                    linewidth=ps.AXIS_LW, fontsize=ps.TICK_PT - 0.05, color=ink,
                )
                printed.append(pairs.assign(feature=c or "Composition"))

                # 固定物理间距的组名、样本数和共用图例仍由拼版层负责。
                for i, g in enumerate(groups):
                    x = x0 + left + spacing * (i + 0.56)
                    n = sub.loc[sub.group == g, "sample"].nunique()
                    text_pt(x, y0 + top + axis_h + 7.6, labels[i], ps.TICK_PT - 0.35)
                    text_pt(x, y0 + top + axis_h + 16.2, r"$n$ = " + str(n), ps.NOTE_PT + 0.1, color="#404040")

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
                distribution_kind=kind,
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

    return SimpleNamespace(ps=ps, plot_cn_pairwise=plot_cn_pairwise, plot_composition=plot_composition, load_composition=load_composition)

cn = _make_cn_toolkit()
# endregion

# %% 3. 核对元数据和配色。只读 obs，保留缺失 Niche 供质控，不改原对象。
def check_cn_obs(obs):
    required = ["orig.ident", "class", "NICHES"]
    missing = [key for key in required if key not in obs]
    if missing:
        raise KeyError(f"adata_sp.obs 缺少 {missing}，请先核对 1. create niche.py 的输出。")
    if "tma_core" in obs:
        pair = obs[["orig.ident", "tma_core"]].drop_duplicates()
        if pair.isna().any().any() or pair["orig.ident"].duplicated().any() or pair["tma_core"].duplicated().any():
            raise ValueError("orig.ident 与 tma_core 并非一一对应，请先确定唯一 core ID。")
    def labels(key):
        return {str(x).strip().casefold() for x in obs[key].dropna().unique()}
    groups = labels("class")
    if groups != {x.casefold() for x in CN_GROUPS}:
        raise ValueError(f"class 的实测组别为 {sorted(groups)}，请核对是否为目标肿瘤子集。")
    niches = labels("NICHES") - {"", "unassigned"}
    if niches != {x.casefold() for x in CN_KEYS}:
        raise ValueError(f"NICHES 的实测类别为 {sorted(niches)}，请核对 CN_00 至 CN_07，避免改变分母。")

check_cn_obs(adata_sp.obs)
_cn_colors = {str(k).strip().casefold(): v for k, v in CN_PALETTE.items()}
_cn_keys = CN_GROUPS + CN_KEYS[1:]
cn.ps.load_palette({k: _cn_colors[k.casefold()] for k in _cn_keys if k.casefold() in _cn_colors})
print("本次配色", cn.ps.resolve_palette(_cn_keys))

# %% 4. 主分析。A 为各 core 百分比的组均值，B–H 每点为一个 core。
# 先排除 CN_00 和未分配，按每芯 CN_01–07 总细胞数重新计算分母，再做 >=30 筛选。
# 内部调用统一的 plot_bar 和 plot_boxplot。无需另外调用它们。
res_cn = cn.plot_cn_pairwise(
    adata_sp,
    sample_key="orig.ident", group_key="class", cn_key="NICHES",
    preferred_groups=CN_GROUPS, exclude_cn=["CN_00"], min_cells=CN_MIN_CELLS,
    titles={"Stemness": "STEMNESS"}, output_root=CN_ROOT, **CN_LAYOUT,
)
cn_dir = res_cn["output_dir"]
cn_qc = res_cn["qc"]
print("被排除的 core")
print(cn_qc.loc[~cn_qc["keep"], ["sample", "group", "denominator"]].to_string(index=False))
print("保留的 core 数", res_cn["settings"]["n"])
print("拼图", cn_dir / "figures" / "CN_pairwise.png")
print("原始 P 值及效应量", cn_dir / "tables" / "pairwise.csv")

# %% 5. 查看结果。A 为 CLR-PERMANOVA，B–H 为双侧 Mann–Whitney U，均为原始 P。
# 同病例重复取芯及跨组可能影响独立性，按 core 的结果仅作探索性解读。
print(res_cn["joint"].to_string(index=False))
print(res_cn["pairwise"].to_string(index=False))
# 重画时可修改 CN_LAYOUT 后只运行下面一行，无需重算置换检验。
# cn.plot_composition(res_cn, cn_dir, titles={"Stemness": "STEMNESS"}, stem="CN_pairwise_v2", **dict(CN_LAYOUT, singles=False))

