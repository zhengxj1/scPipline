# %% 最小公用部分。仅颜色和印刷样式，独立于输入文件和各分析参数
"""项目通用配色与出图辅助。原第一部分已运行时可直接跳过。"""

from pathlib import Path
import colorsys, json, platform, re, warnings, zlib
from importlib import metadata
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.collections import PathCollection
from matplotlib.colors import LinearSegmentedColormap, Normalize, TwoSlopeNorm
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

try:
    from pypdf import PdfReader
except ImportError:
    PdfReader = None
try:
    from IPython import get_ipython
    from IPython.display import Image as IPyImage, display
except ImportError:
    IPyImage = None
SHOW_PLOTS = globals().get("SHOW_PLOTS", True)
# %% 0.3 修改入口二：唯一项目分类色表。保留原 281 项的顺序、拼写、大小写及 Alpha 通道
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
    "T_cell": "#2ca02c","T/NK": "#2ca02c",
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
    "Unassigned": "#D9D9D9",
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


# %% 0.4 分类颜色解析与标签规范化
# 永久新增或改色，直接编辑上一节。只想临时更改可运行 color_maping["AC"] = "#008B45"。
# 只读这一张平面表。不从旧对象的 obs / uns 回填颜色，不做按展示顺序的循环配色。
STRICT_COLORS = False  # True 时未登记的类别会直接报出，适合锁定投稿版
_auto_color_labels = set()


def _as_hex(value):
    if isinstance(value, str):
        value = value.strip()
        if re.fullmatch(r"[0-9A-Fa-f]{6}(?:[0-9A-Fa-f]{2})?", value):
            value = "#" + value
        if re.fullmatch(r"#[0-9A-Fa-f]{6}(?:[0-9A-Fa-f]{2})?", value):
            return value
    rgba = mpl.colors.to_rgba(value)
    return mpl.colors.to_hex(rgba, keep_alpha=rgba[3] != 1)


def _check_colors(mapping):
    keys = {}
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


def _label_key(label, case_insensitive=True):
    text = str(label).strip()
    # 仅在配色时兼容 CN1、CN_1、CN_01；不会重写 NICHES 或合并统计单元。
    hit = re.fullmatch(r"CN_?([0-9]+)", text, flags=re.I if case_insensitive else 0)
    if hit:
        text = f"CN_{int(hit.group(1)):02d}"
    return text.casefold() if case_insensitive else text


def _suggest_color(label):
    # 无随机状态依赖。相同标签在子集、换序或重启后仍得到相同建议色。
    code = zlib.crc32(label.casefold().encode("utf-8"))
    hue = (code % 3600) / 3600
    sat = 0.43 + ((code >> 13) % 19) / 100
    light = 0.40 + ((code >> 20) % 20) / 100
    return mpl.colors.to_hex(colorsys.hls_to_rgb(hue, light, sat))


def resolve_palette(labels, color_maping=None, section=None, case_insensitive=True):
    """返回保留调用方原始键名的子集。第二个位置实参兼容后续调用；section 只用于提示。"""
    palette = globals()["color_maping"]
    if color_maping is not None and color_maping is not palette:
        raise ValueError("请直接修改全局 color_maping，调用时可省略第二个参数")
    lookup = _check_colors(palette)
    if not case_insensitive:
        lookup = {_label_key(k, False): k for k in palette}
    if isinstance(labels, str):
        labels = [labels]
    result, pending = {}, {}
    for label in labels:
        if pd.isna(label) or not str(label).strip():
            raise ValueError("请显式指定缺失标签的去向，例如先填入 Unknown 或 Unassigned")
        raw = str(label).strip()
        match = lookup.get(_label_key(raw, case_insensitive))
        if match is not None:
            if STRICT_COLORS and match in _auto_color_labels:
                raise KeyError(f"{match} 是暂定色，请在第 0.3 节确认")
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
            f"{section or '分类'} 暂定色已写入 color_maping，请确认后补入 0.3 节 {unknown}", stacklevel=2
        )
    return result


def canonicalize_labels(series, color_maping=None, section="CELLTYPE"):
    """只统一大小写与首尾空格；不改原 obs。保留原先空标签处理。"""
    palette = globals()["color_maping"]
    if color_maping is not None and color_maping is not palette:
        raise ValueError("统一使用全局 color_maping")
    raw = series.astype("string").str.strip()
    # 图形补色不得改变统计时优先使用的细胞注释名称。
    names = {k.upper(): k for k in palette if k not in _auto_color_labels}
    for s in raw.dropna().unique():
        if s:
            names.setdefault(s.upper(), str(s))
    return raw.str.upper().map(names)


_check_colors(color_maping)


def _safe_fname(text):
    return "".join(c if c.isalnum() or c in "_-" else "_" for c in str(text))


def _show_saved_plot_inline(png_path):
    if IPyImage is None:
        return
    try:
        if get_ipython() is not None:
            display(IPyImage(filename=str(png_path)))
    except (ValueError, OSError) as exc:
        warnings.warn(f"预览读取失败 {exc}", stacklevel=2)


# %% 0.7 修改入口三：印刷物理尺寸、字号、线宽与字体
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
FONT_FILES = globals().get("FONT_FILES", ())  # 例：本机已授权的 Arial 常规和粗体 .ttf 路径列表
PREFERRED_FONTS = ("Arial", "Helvetica")
FONT_FAMILY = None


def mm_to_inch(mm):
    return float(mm) / 25.4


def set_publication_style(font_files=None):
    """全局设置必须在 seaborn 导入之后执行。更换字体或重新设主题后可再次调用。"""
    global FONT_FAMILY
    for file in FONT_FILES if font_files is None else font_files:
        font_manager.fontManager.addfont(str(Path(file).expanduser()))
    available = {f.name for f in font_manager.fontManager.ttflist}
    faces = [f for f in (*PREFERRED_FONTS, "Liberation Sans", "DejaVu Sans") if f in available]
    FONT_FAMILY = faces[0]
    if FONT_FAMILY not in PREFERRED_FONTS:
        warnings.warn(
            f"Arial / Helvetica 不可用，预览使用 {FONT_FAMILY}。正式出图前请提供 FONT_FILES。", stacklevel=2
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


def new_figure(width_mm=SINGLE_MM, height_mm=65, *, nrows=1, ncols=1, **kwargs):
    """按最终印刷尺寸起图。多图返回 axes 数组，单图返回 Axes。"""
    if width_mm <= 0 or height_mm <= 0:
        raise ValueError("画布尺寸必须为正数，单位 mm")
    kwargs.setdefault("layout", "constrained")
    return plt.subplots(nrows, ncols, figsize=(mm_to_inch(width_mm), mm_to_inch(height_mm)), **kwargs)


def style_ax(ax, *, matrix=False):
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


def panel_label(ax, letter, *, x=0.0, y=1.025):
    return ax.text(
        x,
        y,
        letter,
        transform=ax.transAxes,
        ha="left",
        va="bottom",
        fontsize=PANEL_PT,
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
                arrowstyle="-|>", lw=AXIS_LW, mutation_scale=5, color="black", shrinkA=0, shrinkB=0
            ),
        )
    ax.text(
        x + length * 0.5,
        y - 0.012,
        labels[0],
        ha="center",
        va="top",
        transform=ax.transAxes,
        fontsize=NOTE_PT,
    )
    ax.text(
        x - 0.012,
        y + length * 0.5,
        labels[1],
        ha="right",
        va="center",
        rotation=90,
        transform=ax.transAxes,
        fontsize=NOTE_PT,
    )
    return ax


# %% 0.8 连续与发散色阶。数值截断只作用于颜色，原值保留在 Source Data
CMAP_SEQ = LinearSegmentedColormap.from_list("GNEC_sequential", ["#F5F5F5", "#FCAE91", "#A50F15"], N=256)
# 奇数色阶保证 0.5 处确为白色。缺失值用灰色单独标记。
CMAP_DIV = LinearSegmentedColormap.from_list("GNEC_diverging", ["#2166AC", "#FFFFFF", "#B2182B"], N=257)
CMAP_SEQ.set_bad("#D9D9D9")
CMAP_DIV.set_bad("#D9D9D9")


def diverging_norm(limit=None):
    bound = float(Z_LIMIT if limit is None else limit)
    if not np.isfinite(bound) or bound <= 0:
        raise ValueError("对称截断上限必须为有限正数")
    return TwoSlopeNorm(vmin=-bound, vcenter=0, vmax=bound)


def sequential_norm(values, quantiles=None):
    x = np.asarray(values, dtype=float)
    x = x[np.isfinite(x)]
    q0, q1 = FEATURE_Q if quantiles is None else quantiles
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
    if table.empty:
        raise ValueError("没有完整的可绘制记录")
    return table


def _source(table, n_input, **meta):
    table = table.reset_index(drop=True)
    table.attrs.update(
        n_input=int(n_input), n_plotted=len(table), n_excluded=int(n_input - len(table)), **meta
    )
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
        rasterized=len(table) > RASTER_THRESHOLD,
        cmap=CMAP_SEQ if cmap is None else cmap,
        norm=norm,
    )
    embedding_axes(ax, labels)
    if colorbar:
        bar = ax.figure.colorbar(im, ax=ax, shrink=0.63, aspect=20, pad=0.02)
        if bar.solids is not None:
            bar.solids.set_rasterized(False)
        bar.set_label(str(value))
        bar.outline.set_linewidth(AXIS_LW)
    return _source(table, len(data), vmin=norm.vmin, vmax=norm.vmax, order="ascending", unit="cell")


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
    pal = resolve_palette(keys)
    ax.scatter(
        table[x],
        table[y],
        c=[pal[k] for k in table[category]],
        s=point_size,
        linewidths=0,
        rasterized=len(table) > RASTER_THRESHOLD,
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
    return _source(table, len(data), unit="cell", palette={str(k): v for k, v in pal.items()})


def plot_matrix(
    ax, matrix, *, diverging=False, limit=None, vmin=None, vmax=None, colorbar_label=None, rotation=0
):
    """画已排好序的矩阵。此处不擅自做聚类、标准化或 Z 变换。"""
    if not isinstance(matrix, pd.DataFrame) or not matrix.index.is_unique or not matrix.columns.is_unique:
        raise ValueError("matrix 应为行列名唯一的 DataFrame")
    z = matrix.to_numpy(dtype=float, na_value=np.nan)
    vals = z[np.isfinite(z)]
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
    style_ax(ax, matrix=True)
    bar = ax.figure.colorbar(im, ax=ax, shrink=0.72, aspect=20, pad=0.04)
    if bar.solids is not None:
        bar.solids.set_rasterized(False)
    bar.outline.set_linewidth(AXIS_LW)
    if colorbar_label:
        bar.set_label(colorbar_label)
    src = pd.DataFrame(
        dict(
            row=np.repeat(matrix.index.to_numpy(), z.shape[1]),
            column=np.tile(matrix.columns.to_numpy(), z.shape[0]),
            value=z.ravel(),
        )
    )
    return _source(src, z.size, vmin=norm.vmin, vmax=norm.vmax, missing=int((~np.isfinite(z)).sum()))


# %% 0.9 一键导出、物理尺寸核对与多子图拼版
def _inspect_figure(fig):
    """报告可自动发现的风险；图例与数据互相遮挡、显著性括号等仍需查看预览。"""
    # 含等比例坐标轴和外置图例的图，首次布局后需要更新一次位置。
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
            # Locator 会额外生成视窗以外的刻度。质检只计入实际显示的标签。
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


def _version_report():
    info = {"python": platform.python_version()}
    for name in (
        "numpy",
        "pandas",
        "matplotlib",
        "seaborn",
        "scipy",
        "scikit-learn",
        "statsmodels",
        "anndata",
        "scanpy",
        "squidpy",
        "pypdf",
        "ipython",
    ):
        try:
            info[name] = metadata.version(name)
        except metadata.PackageNotFoundError:
            info[name] = None
    return info


def save_figure(
    fig,
    stem,
    source_data,
    *,
    method="未做假设检验",
    correction="不适用",
    notes=None,
    allow_draft_font=False,
    show=None,
    close=False,
):
    """stem 为无后缀路径。PDF、PNG 和 CSV 同名，附带 QC JSON。源表须为绘图实际使用的记录。
    若有检验，显式传入 method、correction，并在源表提供独立样本 ID 和原始/校正 p 值。
    """
    if not isinstance(source_data, pd.DataFrame) or source_data.empty:
        raise ValueError("请提供直接用于绘图的非空 DataFrame")
    path = Path(stem)
    if path.suffix.lower() in (".pdf", ".png", ".csv"):
        path = path.with_suffix("")
    path.parent.mkdir(parents=True, exist_ok=True)
    # 同一轴多批叠加散点也按总点数判断；只栅格化散点图层。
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
    unexpected = sorted(set(qc["font_families"]) - set(PREFERRED_FONTS))
    if unexpected and not allow_draft_font:
        raise RuntimeError(
            f"图中使用了 {unexpected}。先配置 Arial / Helvetica 并重画，或显式设置 allow_draft_font=True 生成校样。"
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
    paths = {ext: Path(str(path) + "." + ext) for ext in ("pdf", "png", "csv", "qc.json")}
    # 不用 bbox_inches='tight'，防止导出时把预定的毫米画幅改掉。
    with mpl.rc_context(
        {
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "savefig.bbox": None,
            "pdf.use14corefonts": False,
            "savefig.transparent": False,
        }
    ):
        fig.savefig(paths["pdf"], dpi=600, facecolor="white")
        fig.savefig(paths["png"], dpi=EXPORT_DPI, facecolor="white")
    if PdfReader is not None:
        page = PdfReader(str(paths["pdf"])).pages[0].mediabox
        qc["pdf_mm"] = [round(float(x) * 25.4 / 72, 3) for x in (page.width, page.height)]
        if not np.allclose(qc["size_mm"], qc["pdf_mm"], atol=0.02):
            raise RuntimeError("导出 PDF 的物理尺寸与设计稿不一致")
    source_data.to_csv(paths["csv"], index=False, encoding="utf-8-sig")
    paths["qc.json"].write_text(json.dumps(qc, ensure_ascii=False, indent=2, default=str), encoding="utf-8")
    print(
        path.name,
        qc["size_mm"],
        "mm",
        qc["font_pt"],
        "pt",
        qc["font_families"],
        "栅格化点数",
        raster_count,
        "质检",
        qc["layout_warnings"],
    )
    if SHOW_PLOTS if show is None else show:
        _show_saved_plot_inline(paths["png"])
    if close:
        plt.close(fig)
    return qc


def save_panels(drawers, stem, *, ncols=2, width_mm=DOUBLE_MM, row_mm=63, single_mm=85, **options):
    """drawers 形如 {'A': draw_A, 'B': draw_B}。每个函数接收一个 ax 并返回该面板的 Source Data。
    用相同回调分别生成原尺寸单图及拼版。随机点使用固定种子，核对两次绘图数据一致。
    """
    if not drawers or ncols < 1:
        raise ValueError("需至少一个面板且 ncols ≥ 1")
    ncols = min(len(drawers), int(ncols))
    rows = (len(drawers) + ncols - 1) // ncols
    fig, axes = new_figure(width_mm, row_mm * rows, nrows=rows, ncols=ncols, squeeze=False)
    parts, results, meta = [], {}, {}
    for ax, (label, draw) in zip(axes.flat, drawers.items()):
        one, individual = new_figure(single_mm, row_mm)
        src = draw(individual)
        other = draw(ax)
        pd.testing.assert_frame_equal(src.reset_index(drop=True), other.reset_index(drop=True))
        panel_label(ax, label)
        results[label] = save_figure(one, f"{stem}_{_safe_fname(label)}", src, **options)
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
    results["combined"] = save_figure(fig, stem, combined, **options)
    plt.close(fig)
    return results
