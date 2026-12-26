# -*- coding: utf-8 -*-
"""通用出版级配色、字体样式与质检导出底座。

自动加载同仓库 config/color_maping.json；也支持通过 load_palette() 从本地文件或
GitHub Raw URL 加载主色表及课题覆写色表。
"""

from __future__ import annotations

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
# 全局运行参数（可通过 configure() 或直接赋值修改）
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


def configure(**kwargs) -> None:
    """集中修改项目级设置，如 OUT、STRICT_COLORS、SHOW_PLOTS、FONT_FILES、ALLOW_DRAFT_FONT。"""
    allowed = {
        "OUT", "SHOW_PLOTS", "STRICT_COLORS", "ALLOW_DRAFT_FONT", "FONT_FILES",
        "PREFERRED_FONTS", "SINGLE_MM", "DOUBLE_MM", "PANEL_PT", "LABEL_PT",
        "TICK_PT", "LEGEND_PT", "NOTE_PT", "AXIS_LW", "GUIDE_LW", "TICK_LEN",
        "EXPORT_DPI", "RASTER_THRESHOLD", "FEATURE_Q", "Z_LIMIT",
    }
    g = globals()
    for key, value in kwargs.items():
        if key not in allowed:
            raise KeyError(f"未知配置项: {key}")
        g[key] = Path(value) if key == "OUT" else value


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


def _autoload_default_palette() -> None:
    if "__file__" in globals():
        default_json = Path(__file__).resolve().parent.parent / "config" / "color_maping.json"
        if default_json.is_file():
            load_palette(default_json, replace=True)
            return
    embedded = globals().get("EMBEDDED_COLOR_MAPPING")
    if isinstance(embedded, dict) and embedded:
        load_palette(embedded, replace=True)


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


def canonicalize_labels(series: pd.Series, palette_override=None, section: str = "CELLTYPE") -> pd.Series:
    """只统一大小写与首尾空格；不修改原 obs。"""
    if palette_override is not None and palette_override is not color_maping:
        raise ValueError("统一使用 project_style.color_maping")
    raw = series.astype("string").str.strip()
    names = {k.upper(): k for k in color_maping if k not in _auto_color_labels}
    for s in raw.dropna().unique():
        if s:
            names.setdefault(s.upper(), str(s))
    return raw.str.upper().map(names)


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
    global FONT_FAMILY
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


_autoload_default_palette()
