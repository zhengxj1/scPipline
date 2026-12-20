# %% 0. 数据与共用参数。已有 adata 时直接按顺序运行；独立执行可指定 INPUT_H5AD 或命令行第一个参数。
from pathlib import Path
from itertools import combinations
from contextlib import nullcontext
import re, warnings, json, sys
import numpy as np
import pandas as pd
from pathlib import Path
from hashlib import sha256
import re
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.ticker import FuncFormatter, MaxNLocator
from scipy.stats import gaussian_kde
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import seaborn as sns
from scipy import ndimage as ndi
from scipy.spatial import cKDTree, Delaunay, QhullError
from scipy.stats import kruskal, friedmanchisquare, mannwhitneyu, wilcoxon
from sklearn.cluster import DBSCAN
try:
    from statsmodels.stats.multitest import multipletests
except ImportError:
    from scipy.stats import false_discovery_control
    def multipletests(p, method="fdr_bh"):
        return None, false_discovery_control(np.asarray(p), method="bh")
try:
    from IPython.display import display
except ImportError:
    display = print

INPUT_H5AD = globals().get("INPUT_H5AD", None)  # 例如 "/data/tumor_spatial_graphs_20_40_60_80um.h5ad"
DISTANCE_OUT = Path(globals().get("DISTANCE_OUT", globals().get("OUT", ".")))
SHOW_PLOTS = globals().get("SHOW_PLOTS", False)     # 无论是否展示，均保存 PDF
RUN_CAF_COMPARISONS = globals().get("RUN_CAF_COMPARISONS", True)
SAVE_DISTANCE_H5AD = globals().get("SAVE_DISTANCE_H5AD", False)  # 可选，另存新文件，避免覆盖输入
SAMPLE_KEY, TECH_KEY, XY_KEY = "orig.ident", "tech", "spatial_um"
CELLTYPE_KEY = globals().get("CELLTYPE_KEY")  # 也可直接写 "celltype" 或 "leiden2_l1"，两份保持相同
DISPLAY_KEY = globals().get("DISPLAY_KEY")   # 展示注释，默认 cellanno_l2，无此列则用 CELLTYPE_KEY
GROUP_KEY, NICHE_KEY = "class", "NICHES"
GROUP_ORDER = ["AC", "NEC", "Stemness"]
TUMOR_LABEL = "Epithelial"   # 只在 CELLTYPE_KEY 上判定，不使用 CN 或 cellanno_l2 判定肿瘤
DBSCAN_EPS_UM, DBSCAN_MIN_SAMPLES, DBSCAN_MIN_CLUSTER_CELLS = 20.0, 4, 15
MASK_COL = "distance_to_EPITHELIAL_k3_mean_dbscan_um_reference_mask"
PARTITION_KEY = "auto"       # 同平台、同取芯、同空间分区，不跨 FOV
TARGET_TYPES = ("myoCAF", "iCAF")   # 仅用于额外检验/分带。逐细胞距离和全部类型总览不受此限制
MIN_SOURCE_CELLS, MIN_REPLICATES = 10, 3


# %% 色表与数据工具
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
COLOR_MAPPING = color_maping

def _color(label):
    s = str(label).strip()
    if s in color_maping:
        return color_maping[s]
    return next((v for k, v in color_maping.items() if k.casefold() == s.casefold()), color_maping["Unknown"])


def _get_adata():
    for name in ("adata", "adata_m2", "adata_sp"):
        obj = globals().get(name)
        if obj is not None and hasattr(obj, "obsm") and XY_KEY in obj.obsm:
            return obj
    path = INPUT_H5AD
    if not path and len(sys.argv) > 1 and sys.argv[1].lower().endswith(".h5ad"):
        path = sys.argv[1]
    if not path:
        raise ValueError("先加载带 spatial_um 的 adata，或配置 INPUT_H5AD。")
    try:
        from anndata import read_h5ad
    except ImportError:
        from scanpy import read_h5ad
    return read_h5ad(path)


def _configure(obj):
    global CELLTYPE_KEY, DISPLAY_KEY, PATIENT_KEY
    CELLTYPE_KEY = globals().get("CELLTYPE_KEY") or ("celltype" if "celltype" in obj.obs else "leiden2_l1")
    DISPLAY_KEY = globals().get("DISPLAY_KEY") or ("cellanno_l2" if "cellanno_l2" in obj.obs else CELLTYPE_KEY)
    PATIENT_KEY = "patient_id" if "patient_id" in obj.obs else None
    for k in (SAMPLE_KEY, CELLTYPE_KEY, DISPLAY_KEY):
        if k not in obj.obs:
            raise KeyError(f"缺少 obs[{k!r}]，请核对 CELLTYPE_KEY 和 DISPLAY_KEY。")
    if not obj.obs.index.is_unique:
        raise ValueError("细胞 ID 需唯一，才能安全对应逐细胞结果。")
    epi = _is_epi(obj, CELLTYPE_KEY, TUMOR_LABEL)
    if not epi.any():
        warnings.warn(f"{CELLTYPE_KEY} 没有匹配 {TUMOR_LABEL}，不会改用其他标注。请核对定义。")
    print(f"肿瘤参照 {CELLTYPE_KEY}={TUMOR_LABEL}，共 {epi.sum():,} 个；展示注释 {DISPLAY_KEY}。")
    DISTANCE_OUT.mkdir(exist_ok=True, parents=True)


def _is_epi(obj, key, label):
    return obj.obs[key].astype("string").str.strip().str.casefold().eq(str(label).strip().casefold()).fillna(False).to_numpy(bool)


def _partitions(obj, sample_key, spatial_key, tech_key, partition_key):
    xy = np.asarray(obj.obsm[spatial_key], dtype=np.float64)
    if xy.ndim != 2 or xy.shape[0] != obj.n_obs or xy.shape[1] < 2:
        raise ValueError("空间坐标需为 n_cells × 2 或更多列，前两列为 μm。")
    xy = xy[:, :2]
    if partition_key == "auto":
        partition_key = "spatial_group" if "spatial_group" in obj.obs else None
    if partition_key and partition_key not in obj.obs:
        raise KeyError(f"未找到指定分区 {partition_key}")
    if not partition_key and tech_key in obj.obs and _is_epi(obj, tech_key, "CosMx").any():
        raise ValueError("CosMx 需要有效的 spatial_group/FOV，避免跨局部坐标系计算。")
    keys = list(dict.fromkeys(k for k in (tech_key, sample_key, partition_key) if k and k in obj.obs))
    key_data = obj.obs[keys].astype("string").apply(lambda x: x.str.strip().replace("", pd.NA))
    valid = key_data.notna().all(axis=1).to_numpy(bool) & np.isfinite(xy).all(axis=1)
    valid_pos = np.flatnonzero(valid)
    groups = []
    for name, j in key_data.iloc[valid_pos].groupby(keys, observed=True, sort=False).indices.items():
        vals = name if isinstance(name, tuple) else (name,)
        groups.append((dict(zip(keys, map(str, vals))), valid_pos[j]))
    if not valid.all():
        warnings.warn(f"坐标或空间分区缺失的 {(~valid).sum():,} 个细胞保留为 NA。")
    return xy, keys, groups, valid


def _dbscan_select(xy, eps, min_samples, min_cluster, core_only=False):
    if not np.isfinite(eps) or eps <= 0 or min_samples < 2 or min_cluster < min_samples:
        raise ValueError("DBSCAN 要求 eps > 0，最小团块细胞数 ≥ min_samples ≥ 2。")
    if len(xy) < min_samples:
        return np.zeros(len(xy), bool), 0
    db = DBSCAN(eps=eps, min_samples=int(min_samples), algorithm="kd_tree", n_jobs=1).fit(xy)
    lab = db.labels_
    good = np.flatnonzero(np.bincount(lab[lab >= 0]) >= min_cluster)
    keep = np.isin(lab, good)
    if core_only:
        core = np.zeros(len(lab), bool)
        core[db.core_sample_indices_] = True
        keep &= core
    return keep, int(len(good))


def _mask_version(obj, epi, mask, xy, keys, eps, minimum, size, core_only, celltype_key):
    # 比较运行设置及逐细胞空间输入，避免切片、改坐标或换标注后误用旧 mask。
    from hashlib import sha256
    h = sha256()
    h.update(str((keys, celltype_key, float(eps), int(minimum), int(size), bool(core_only))).encode())
    h.update(np.ascontiguousarray(xy, dtype=np.float64).tobytes())
    h.update(np.asarray(epi, bool).tobytes())
    h.update(np.asarray(mask, bool).tobytes())
    for key in keys:
        h.update(pd.util.hash_pandas_object(obj.obs[key].astype("string"), index=True).to_numpy().tobytes())
    return h.hexdigest()


def _export_cells(obj, columns, folder, stem):
    # 全量保留细胞 ID、注释、分区、坐标和距离。分批写出，避免复制整个转录组。
    folder = Path(folder)
    folder.mkdir(exist_ok=True, parents=True)
    keys = [SAMPLE_KEY, TECH_KEY, "spatial_group", PATIENT_KEY, GROUP_KEY, NICHE_KEY, CELLTYPE_KEY, DISPLAY_KEY, *columns]
    keys = list(dict.fromkeys(k for k in keys if k and k in obj.obs))
    import gzip
    path = folder / f"{stem}_all_cells.csv.gz"
    with gzip.open(path, "wt", encoding="utf8", newline="") as fh:
        for s in range(0, max(1, obj.n_obs), 100000):
            part = obj.obs.iloc[s:s+100000][keys].copy()
            xy = np.asarray(obj.obsm[XY_KEY])[s:s+100000, :2]
            part["x_um"], part["y_um"] = xy[:, 0], xy[:, 1]
            part.to_csv(fh, header=(s == 0), index_label="cell_id", na_rep="NA")
    print("逐细胞结果", path)
    if SAVE_DISTANCE_H5AD:
        dest = folder / f"{stem}.h5ad"
        if not dest.exists():
            obj.write_h5ad(dest)
        else:
            warnings.warn(f"{dest} 已存在，未覆盖。CSV 仍为本次输出。")


def _target_labels(obj):
    present = {str(v).strip().casefold() for v in obj.obs[DISPLAY_KEY].dropna().unique()}
    return [v for v in TARGET_TYPES if v.casefold() in present]


def _present_groups(obj):
    if GROUP_KEY not in obj.obs:
        return []
    seen = sorted(obj.obs[GROUP_KEY].astype("string").str.strip().dropna().unique().tolist())
    return list(dict.fromkeys([g for g in GROUP_ORDER if g in seen] + [g for g in seen if g]))


def _all_views(obj, columns, folder):
    result = {}
    for k in dict.fromkeys([CELLTYPE_KEY, DISPLAY_KEY]):
        for col in columns:
            result[(k, col)] = plot_cell_distances(
                obj, col, celltype_key=k, cell_types="all", sample_key=SAMPLE_KEY, group_key=GROUP_KEY,
                group_order=GROUP_ORDER, patient_key=PATIENT_KEY, tech_key=TECH_KEY,
                out_dir=Path(folder) / "all_types", min_cells=1, show_plots=SHOW_PLOTS)
    return result


# %% 通用绘图
def plot_cell_distances(
    adata, distance_col, celltype_key=None, cell_types="all",
    group_key="class", group_order=("AC", "NEC", "Stemness"),
    sample_key="orig.ident", patient_key="auto", tech_key="tech", stratify_key=None,
    min_cells=1, out_dir=None, show_plots=False,
):
    """复用已计算的距离列。可传细胞类型名称、多个名称或 all，无需重新构图。
    每个点是一个患者的取芯中位数的中位数。无患者编号时每个点是一个取芯。
    """
    from matplotlib.patches import Patch
    from textwrap import fill
    import re

    obs = adata.obs
    celltype_key = celltype_key or DISPLAY_KEY
    if patient_key == "auto":
        patient_key = "patient_id" if "patient_id" in obs else None
    if min_cells < 1:
        raise ValueError("min_cells 至少为 1")
    for key in [celltype_key, sample_key, distance_col, patient_key, stratify_key]:
        if key is not None and key not in obs:
            raise KeyError(f"缺少 obs[{key!r}]")
    if pd.api.types.is_bool_dtype(obs[distance_col]):
        raise TypeError("请选择距离数值列，不能使用布尔筛选列。")

    def clean(key):
        return obs[key].astype("string").str.strip().replace("", pd.NA).reset_index(drop=True)

    spot_id = clean(sample_key)
    if tech_key and tech_key in obs:
        spot_id = clean(tech_key) + "__" + spot_id
    groups = clean(group_key) if group_key and group_key in obs else None
    dist = pd.to_numeric(obs[distance_col], errors="coerce").to_numpy(dtype=float, na_value=np.nan)
    cells = pd.DataFrame({
        "spot": spot_id, "unit_id": clean(patient_key) if patient_key else spot_id,
        "group": groups if groups is not None and groups.notna().any() else "ALL",
        "niche": clean(stratify_key) if stratify_key else "ALL",
        "celltype": clean(celltype_key).fillna("Unknown"),
        "distance_um": np.where(np.isfinite(dist), dist, np.nan),
    })
    cells = cells.dropna(subset=["spot", "unit_id", "group", "niche"])
    if cells.groupby("spot")[["unit_id", "group"]].nunique().gt(1).any().any():
        raise ValueError("同一个取芯有多个患者编号或分组，请检查元数据。")
    aliases = {t.casefold(): t for t in reversed(cells.celltype.unique())}
    cells["celltype"] = cells.celltype.str.casefold().map(aliases)
    subset = ""
    if isinstance(cell_types, str) and cell_types.strip().casefold() == "all":
        order = sorted(aliases.values(), key=str.casefold)
    else:
        requested = [cell_types] if isinstance(cell_types, str) else list(cell_types)
        order = list(dict.fromkeys(aliases.get(str(t).strip().casefold()) for t in requested))
        if None in order or not order:
            missing = [x for x in requested if str(x).strip().casefold() not in aliases]
            raise ValueError(f"未匹配到目标细胞 {missing}，{celltype_key} 可选 {list(aliases.values())}")
        cells = cells[cells.celltype.isin(order)]
        subset = "_" + ("_".join(order)[:56] if len(order) <= 3 else "selection")

    keys = ["niche", "celltype", "group"]
    spot = cells.groupby(keys + ["spot", "unit_id"], observed=True).distance_um.agg(
        n_source="size", n_valid="count", median_um="median").reset_index()
    spot["pass_qc"] = spot.n_valid.ge(min_cells)
    unit = spot[spot.pass_qc].groupby(keys + ["unit_id"], observed=True).agg(
        distance_um=("median_um", "median"), n_spots=("spot", "size"), n_valid=("n_valid", "sum")).reset_index()
    summary = spot.groupby(keys, observed=True).agg(
        n_spots=("spot", "size"), n_spots_pass=("pass_qc", "sum"),
        n_source=("n_source", "sum"), n_valid=("n_valid", "sum"))
    agg = unit.groupby(keys, observed=True).distance_um.agg(
        n_units="size", median_um="median", q25_um=lambda x: x.quantile(.25), q75_um=lambda x: x.quantile(.75))
    summary = summary.join(agg).reset_index()
    summary["n_units"] = summary.n_units.fillna(0).astype(int)
    prefix = re.sub(r"[^\w.-]+", "_", f"{distance_col}_{celltype_key}_{stratify_key or 'overall'}{subset}")
    folder = Path(out_dir) if out_dir is not None else Path("Distance_results") / "celltype_views"
    folder.mkdir(parents=True, exist_ok=True)
    result = {"spot": spot, "unit": unit, "summary": summary}
    for name, tab in result.items():
        tab.to_csv(folder / f"{prefix}_{name}.csv", index=False)
    result["pdf"] = None
    if unit.empty:
        print(f"[距离图] 无有效单位，请核查 {distance_col} 和 min_cells，已导出 QC 表。")
        return result

    seen = sorted(spot.group.unique())
    ordered = [] if group_order is None else list(group_order)
    g_order = list(dict.fromkeys([g for g in ordered if g in seen] + seen))
    gp = {g: _color(g) for g in g_order}
    handles = [Patch(color=gp[g], label=g) for g in g_order]
    rng = np.random.default_rng(42)
    pdf_file = folder / f"{prefix}.pdf"
    ncol = max(2, min(9, 27 // len(g_order)))
    who = "patient" if patient_key else "core"
    with mpl.rc_context({"pdf.fonttype": 42, "font.size": 9}), PdfPages(pdf_file) as pdf:
        for niche, sub in unit.groupby("niche", observed=True):
            present = set(sub.celltype)
            names = [t for t in order if t in present]
            data = sub.groupby(["celltype", "group"], observed=True).distance_um
            for start in range(0, len(names), ncol):
                shown = names[start:start + ncol]
                width = .8 / len(g_order)
                fig, ax = plt.subplots(figsize=(max(7.5, len(shown)*1.45), 5.5), layout="constrained")
                ticks = []
                for i, ct in enumerate(shown):
                    counts = []
                    for j, g in enumerate(g_order):
                        vals = data.get_group((ct, g)).to_numpy(float) if (ct, g) in data.groups else []
                        counts.append(str(len(vals)))
                        if not len(vals):
                            continue
                        x = i + (j - (len(g_order)-1)/2) * width
                        ax.boxplot(vals, positions=[x], widths=.8*width, manage_ticks=False, patch_artist=True,
                                   showfliers=False, boxprops={"facecolor": gp[g], "edgecolor": "#344759"},
                                   medianprops={"color": "#152636", "linewidth": 1.45})
                        ax.scatter(x + rng.uniform(-.22,.22,len(vals))*width, vals, s=13, color="#172D3D",
                                   edgecolor="white", linewidth=.3, alpha=.78, zorder=3, rasterized=True)
                    ticks.append(fill(ct, 16) + "\nn=" + "/".join(counts))
                    ax.plot(i, 0, marker="s", ms=6, color=_color(ct), transform=ax.get_xaxis_transform(), clip_on=False)
                if sub.distance_um.min() < 0 or "signed" in distance_col.lower():
                    ax.axhline(0, ls="--", lw=1, color="#526777")
                ax.set_xticks(range(len(shown)), ticks, fontsize=8)
                ax.tick_params(axis="x", length=0, pad=9)
                ax.set(xlim=(-.5, len(shown)-.5), ylabel="Median distance (μm)", axisbelow=True)
                ax.grid(axis="y", color="#DFE7EC")
                ax.spines[["top","right","bottom"]].set_visible(False)
                ax.legend(handles=handles, ncol=min(len(handles),6), loc="lower left", bbox_to_anchor=(0,1), frameon=False)
                ax.set_xlabel(f"One dot per {who}   ·   n in legend order", labelpad=9)
                label = f"   |   {niche}" if stratify_key else ""
                fig.suptitle(fill(f"{distance_col}   ·   {celltype_key}{label}", 80), fontsize=12, weight="bold")
                pdf.savefig(fig, dpi=240, bbox_inches="tight")
                if show_plots:
                    plt.show()
                plt.close(fig)
    result["pdf"] = pdf_file
    return result


def _cell_labels(s):
    return s.astype("string").str.strip().str.upper()


def _safe_ref_name(x):
    return re.sub(r"[^0-9A-Z]+", "_", str(x).upper()).strip("_")


def _fdr(df):
    df = df.copy()
    if df.empty:
        df["p_adj"] = pd.Series(dtype=float)
        return df
    df["p_adj"] = np.nan
    keep = df["p_raw"].notna()
    if keep.any():
        df.loc[keep, "p_adj"] = multipletests(df.loc[keep, "p_raw"].to_numpy(), method="fdr_bh")[1]
    return df


def _sig(p):
    if pd.isna(p):
        return "NA"
    if p < 0.001:
        return "***"
    if p < 0.01:
        return "**"
    if p < 0.05:
        return "*"
    return "ns"


# %% 1. 所有细胞 → 同一分区内的肿瘤细胞中心。k=1 最近距离，k>1 前 k 个距离的算术均值。
def calculate_distance_to_types(
    adata, reference_types="all", sample_key="orig.ident",
    celltype_key=None, spatial_key="spatial_um",
    tech_key="tech", partition_key="auto", k=1, qc_csv=None,
    dbscan_filter=False, dbscan_eps_um=20.0,
    dbscan_min_samples=4, dbscan_min_cluster_cells=15,
    dbscan_core_only=False, dbscan_save_mask=True,
):
    if not isinstance(k, (int, np.integer)) or k < 1:
        raise ValueError("k 应为正整数。")
    celltype_key = celltype_key or CELLTYPE_KEY
    if sample_key not in adata.obs or celltype_key not in adata.obs:
        raise KeyError(f"缺少 {sample_key} 或 {celltype_key}")
    coords, group_cols, groups, valid = _partitions(adata, sample_key, spatial_key, tech_key, partition_key)
    types = _cell_labels(adata.obs[celltype_key]).fillna("UNKNOWN").replace("", "UNKNOWN").to_numpy(dtype=str)
    if isinstance(reference_types, str) and reference_types.strip().casefold() == "all":
        refs = sorted(set(types) - {"<NA>", "UNKNOWN", "NAN", "NONE", ""})
    else:
        refs = [reference_types] if isinstance(reference_types, str) else list(reference_types)
        refs = [str(x).strip().upper() for x in refs]
    safe = [_safe_ref_name(r) for r in refs]
    if not all(safe) or len(set(safe)) != len(refs):
        raise ValueError("参考类型为空或名称清洗后冲突。")
    qc_rows, columns = [], {}
    meta = adata.uns.setdefault("distance_to_metadata", {})
    for ref, ref_safe in zip(refs, safe):
        stem = f"distance_to_{ref_safe}" if k == 1 else f"distance_to_{ref_safe}_k{k}_mean"
        col = f"{stem}_dbscan_um" if dbscan_filter else f"{stem}_um"
        dest = np.full(adata.n_obs, np.nan, dtype=np.float32)
        mask = np.zeros(adata.n_obs, dtype=bool)
        mask_col = f"{col}_reference_mask" if dbscan_filter and dbscan_save_mask else ""
        for info, ids in groups:
            all_ref = ids[types[ids] == ref]
            n_clusters, selected = np.nan, all_ref
            if dbscan_filter:
                keep, n_clusters = _dbscan_select(coords[all_ref], dbscan_eps_um, dbscan_min_samples,
                                                  dbscan_min_cluster_cells, dbscan_core_only)
                selected = all_ref[keep]
            mask[selected] = True
            # 每个细胞都查询。先辨认参考集合中的自身 ID，再剔除该项，保留同坐标的其他细胞。
            # 未入团的上皮细胞也按普通查询计算。邻居不足 k 个时仅该查询为 NA。
            if len(selected) >= k:
                tree = cKDTree(coords[selected])
                for start in range(0, len(ids), 100000):
                    q = ids[start:start+100000]
                    distances, near = tree.query(coords[q], k=int(k)+1, workers=1)
                    near = np.minimum(near, len(selected)-1)
                    distances[selected[near] == q[:, None]] = np.inf
                    values = np.sort(distances, axis=1)[:, :k].mean(axis=1)
                    dest[q] = np.where(np.isfinite(values), values, np.nan)
            n_valid = int(np.isfinite(dest[ids]).sum())
            qc_rows.append({**info, "reference_type": ref, "dbscan_filter": dbscan_filter,
                            "k": k, "n_reference_raw": len(all_ref), "n_reference_kept": len(selected),
                            "n_reference_excluded": len(all_ref)-len(selected), "n_clusters_kept": n_clusters,
                            "n_query": len(ids), "n_query_with_distance": n_valid,
                            "status": "ok" if n_valid == len(ids) else ("partial" if n_valid else "too_few_reference")})
        adata.obs[col] = dest
        meta[col] = dict(reference_type=ref, k=int(k), units="um", self_excluded=True,
                         dbscan_filter=bool(dbscan_filter), celltype_key=celltype_key, reference_mask_col=mask_col)
        if mask_col:
            adata.obs[mask_col] = mask
            record = dict(eps_um=float(dbscan_eps_um), min_samples=int(dbscan_min_samples),
                          min_cluster=int(dbscan_min_cluster_cells), core_only=bool(dbscan_core_only),
                          version=_mask_version(adata, types == ref, mask, coords, group_cols, dbscan_eps_um,
                                                dbscan_min_samples, dbscan_min_cluster_cells, dbscan_core_only, celltype_key))
            # 仅缓存每个空间分区的团块数，供第二份脚本验证后复用。
            record["counts"] = np.asarray([r["n_clusters_kept"] for r in qc_rows if r["reference_type"]==ref], dtype=int)
            adata.uns.setdefault("tumor_reference_masks", {})[mask_col] = record
        columns[ref] = col
        print(f"{col} 有效细胞 {np.isfinite(dest).sum():,}/{adata.n_obs:,}")
    qc = pd.DataFrame(qc_rows)
    if qc_csv is not None:
        Path(qc_csv).parent.mkdir(parents=True, exist_ok=True)
        qc.to_csv(qc_csv, index=False)
    return columns, qc


# %% 2. Compare Distances Across Clinical Groups & Between Source Subtypes
def compare_distance_groups(
    adata, source_type, distance_col, group_key="class",
    sample_key="orig.ident", celltype_key=None,
    patient_key=None, tech_key="tech", stratify_key=None,
    summary="median", min_source_cells=10, min_replicates=3,
    paired=False, group_order=None, alpha=0.05,
    show_ns=False, out_dir="Distance_results", plot=True,
    compare_sources_within_group=True,
):
    celltype_key = celltype_key or DISPLAY_KEY
    raw_sources = [source_type] if isinstance(source_type, str) else list(source_type)
    sources = [str(v).strip().upper() for v in raw_sources]
    if not sources or len(sources) != len(set(sources)):
        raise ValueError("source_type 不能为空且不能重复")
    if distance_col.endswith("_reference_mask"):
        raise ValueError("distance_col 不能是布尔 mask 列")
    for name in [sample_key, celltype_key, group_key, distance_col] + [x for x in (patient_key, stratify_key) if x]:
        if name not in adata.obs:
            raise KeyError(f"Missing obs[{name!r}]")
    if pd.api.types.is_bool_dtype(adata.obs[distance_col]) or not pd.api.types.is_numeric_dtype(adata.obs[distance_col]):
        raise TypeError("distance_col 必须是数值列")

    obs = adata.obs
    src_values = _cell_labels(obs[celltype_key]).fillna("<NA>").to_numpy(dtype=str)
    missing_sources = set(sources) - set(src_values)
    if missing_sources:
        raise ValueError(f"未找到细胞类型 {sorted(missing_sources)}；可选: {sorted(set(src_values))}")

    sample = obs[sample_key].astype("string").str.strip().reset_index(drop=True)
    spot = (obs[tech_key].astype("string").str.strip().reset_index(drop=True) + "__" + sample) if (tech_key and tech_key in obs) else sample
    patient = spot if patient_key is None else obs[patient_key].astype("string").str.strip().reset_index(drop=True)
    strata = pd.Series("ALL", index=np.arange(adata.n_obs), dtype="string") if stratify_key is None else obs[stratify_key].astype("string").str.strip().reset_index(drop=True)

    data = pd.DataFrame({
        "source_type": src_values, "sample": sample, "spot": spot,
        "patient_id": patient, "group": obs[group_key].astype("string").str.strip().reset_index(drop=True),
        "niche": strata, "distance_um": pd.to_numeric(obs[distance_col], errors="coerce").reset_index(drop=True),
    })
    for col in ("spot", "patient_id", "group", "niche"):
        data[col] = data[col].mask(data[col].eq(""))
    data = data.dropna(subset=["spot", "patient_id", "group", "niche"])
    if data[["spot", "patient_id", "group"]].drop_duplicates().groupby("spot", observed=True).size().max() > 1:
        raise ValueError("同一个 spot 存在冲突的 patient_id 或 group。")

    sub = data[data["source_type"].isin(sources)].copy()
    spot_res = sub.groupby(["source_type", "spot", "patient_id", "group", "niche"], observed=True)["distance_um"].agg(
        n_source="size", n_valid="count", median_distance_um="median", mean_distance_um="mean"
    ).reset_index()
    spot_res["pass_qc"] = (spot_res["n_source"] >= min_source_cells) & (spot_res["n_valid"] >= min_source_cells)
    accepted = spot_res[spot_res["pass_qc"]].copy()
    if accepted.empty:
        print(f"[{out_dir}] 无符合条件的取芯，仅保存 QC。")
        Path(out_dir).mkdir(exist_ok=True, parents=True)
        spot_res.to_csv(Path(out_dir) / "spot_distances_QC.csv", index=False)
        return {"spot":spot_res, "patient":pd.DataFrame(), "omnibus":pd.DataFrame(),
                "pairwise":pd.DataFrame(), "source_pairwise":pd.DataFrame()}

    patient_res = accepted.groupby(["source_type", "patient_id", "group", "niche"], observed=True).agg(
        distance_um=(f"{summary}_distance_um", summary),
        n_spots=("spot", "nunique"), n_source=("n_source", "sum"), n_valid=("n_valid", "sum"),
    ).reset_index()

    seen_groups = sorted(patient_res["group"].astype(str).unique())
    group_order = ([g for g in GROUP_ORDER if g in seen_groups] + [g for g in seen_groups if g not in GROUP_ORDER]
                   if group_order is None else list(map(str, group_order)))
    if set(group_order) != set(seen_groups):
        raise ValueError(f"group_order 与 QC 后实际组别不符: {seen_groups}")
    if not paired and patient_res.groupby("patient_id", observed=True)["group"].nunique().gt(1).any():
        raise ValueError("同一患者出现在多个组，需设 paired=True。")

    kw_rows, group_pair_rows = [], []
    niches = sorted(patient_res["niche"].astype(str).unique())
    for source in sources:
        for niche in niches:
            d = patient_res[(patient_res["source_type"] == source) & (patient_res["niche"] == niche)]
            if d.empty:
                continue
            vectors = {g: d.loc[d["group"] == g, "distance_um"].to_numpy(dtype=float) for g in group_order}
            if paired:
                wide = d.pivot(index="patient_id", columns="group", values="distance_um").reindex(columns=group_order).dropna()
                n_comp = len(wide)
                if n_comp < min_replicates:
                    kw_p, test = np.nan, "paired insufficient"
                elif len(group_order) == 2:
                    diff = wide[group_order[1]].to_numpy() - wide[group_order[0]].to_numpy()
                    kw_p, test = (1.0 if np.allclose(diff, 0) else float(wilcoxon(diff).pvalue)), "Wilcoxon paired"
                else:
                    vals = [wide[g].to_numpy() for g in group_order]
                    kw_p = 1.0 if np.allclose(np.ptp(np.vstack(vals), axis=0), 0) else float(friedmanchisquare(*vals).pvalue)
                    test = "Friedman paired"
            else:
                n_comp = np.nan
                if len(group_order) < 2 or min(map(len, vectors.values())) < min_replicates:
                    kw_p = np.nan
                else:
                    vals = np.concatenate(list(vectors.values()))
                    if np.allclose(vals, vals[0]):
                        kw_p = 1.0
                    elif len(group_order) == 2:
                        kw_p = float(mannwhitneyu(vectors[group_order[0]], vectors[group_order[1]], alternative="two-sided").pvalue)
                    else:
                        kw_p = float(kruskal(*vectors.values()).pvalue)
                test = "Kruskal-Wallis" if len(group_order) > 2 else "Mann-Whitney U"

            kw_rows.append({"source_type": source, "niche": niche, "test": test, "n_complete": n_comp, "p_raw": kw_p, **{f"n_{g}": len(vectors[g]) for g in group_order}})
            for g1, g2 in combinations(group_order, 2):
                if paired:
                    w = d[d["group"].isin([g1, g2])].pivot(index="patient_id", columns="group", values="distance_um").reindex(columns=[g1, g2]).dropna()
                    x, y = w[g1].to_numpy(dtype=float), w[g2].to_numpy(dtype=float)
                    p = np.nan if len(x) < min_replicates else (1.0 if np.allclose(y - x, 0) else float(wilcoxon(y - x).pvalue))
                else:
                    x, y = vectors[g1], vectors[g2]
                    p = np.nan if min(len(x), len(y)) < min_replicates else float(mannwhitneyu(x, y, alternative="two-sided").pvalue)
                group_pair_rows.append({
                    "source_type": source, "niche": niche, "group1": g1, "group2": g2,
                    "n1": len(x), "n2": len(y),
                    "median1": float(np.median(x)) if len(x) else np.nan,
                    "median2": float(np.median(y)) if len(y) else np.nan,
                    "delta_median_um": float(np.median(y) - np.median(x)) if len(x) and len(y) else np.nan,
                    "p_raw": p,
                })

    omnibus = _fdr(pd.DataFrame(kw_rows))
    pairwise = _fdr(pd.DataFrame(group_pair_rows, columns=["source_type","niche","group1","group2","n1","n2","median1","median2","delta_median_um","p_raw"]))
    pairwise["significance"] = pairwise["p_adj"].map(_sig)

    source_pair_rows = []
    if compare_sources_within_group and len(sources) > 1:
        for niche in niches:
            for group in group_order:
                dd = patient_res[(patient_res["niche"] == niche) & (patient_res["group"] == group)]
                piv = dd.pivot(index="patient_id", columns="source_type", values="distance_um")
                for s1, s2 in combinations(sources, 2):
                    po = piv.reindex(columns=[s1, s2]).dropna()
                    x, y = po[s1].to_numpy(dtype=float), po[s2].to_numpy(dtype=float)
                    p = np.nan if len(x) < min_replicates else (1.0 if np.allclose(y - x, 0) else float(wilcoxon(y - x).pvalue))
                    source_pair_rows.append({
                        "niche": niche, "group": group, "source1": s1, "source2": s2,
                        "n_matched_patients": len(x),
                        "median_source1_um": float(np.median(x)) if len(x) else np.nan,
                        "median_source2_um": float(np.median(y)) if len(y) else np.nan,
                        "median_paired_delta_um": float(np.median(y - x)) if len(x) else np.nan,
                        "test": "Wilcoxon paired", "p_raw": p,
                    })
    source_pairwise = _fdr(pd.DataFrame(source_pair_rows))
    if not source_pairwise.empty:
        source_pairwise["significance"] = source_pairwise["p_adj"].map(_sig)

    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    spot_res.to_csv(out / "spot_distances_QC.csv", index=False)
    patient_res.to_csv(out / "patient_distances.csv", index=False)
    omnibus.to_csv(out / "Distance_KW_FDR.csv", index=False)
    pairwise.to_csv(out / "Distance_group_pairwise_FDR.csv", index=False)
    source_pairwise.to_csv(out / "Distance_source_pairwise_FDR.csv", index=False)

    if plot:
        colors = {g:_color(g) for g in group_order}
        with mpl.rc_context({"pdf.fonttype": 42, "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"]}):
            for source in sources:
                src_niches = [n for n in niches if ((patient_res["source_type"] == source) & (patient_res["niche"] == n)).any()]
                if not src_niches:
                    continue
                ncol = min(4, len(src_niches))
                nrow = int(np.ceil(len(src_niches) / ncol))
                fig, axes = plt.subplots(nrow, ncol, figsize=(4.2 * ncol, 4.3 * nrow), squeeze=False)
                for i, niche in enumerate(src_niches):
                    ax = axes.flat[i]
                    d = patient_res[(patient_res["source_type"] == source) & (patient_res["niche"] == niche)]
                    sns.boxplot(
                        data=d, x="group", y="distance_um", order=group_order,
                        hue="group", hue_order=group_order, palette=colors, dodge=False, legend=False,
                        showfliers=False, width=0.55, linewidth=1.1, saturation=1, ax=ax,
                    )
                    sns.stripplot(data=d, x="group", y="distance_um", order=group_order, color="#253241", size=4, jitter=0.15, alpha=0.8, ax=ax)
                    ymax = max(float(d["distance_um"].max()), 1.0)
                    step = max(ymax * 0.12, 1.0)
                    height = ymax + step
                    ann = pairwise[(pairwise["source_type"] == source) & (pairwise["niche"] == niche) & ((pairwise["p_adj"] < alpha) | show_ns)]
                    for _, line in ann.iterrows():
                        i1, i2 = group_order.index(line["group1"]), group_order.index(line["group2"])
                        ax.plot([i1, i1, i2, i2], [height, height + step * 0.25, height + step * 0.25, height], c="black", lw=1.0)
                        ax.text((i1 + i2) / 2, height + step * 0.35, f"{line['significance']} q={line['p_adj']:.2g}", ha="center", va="bottom", fontsize=8)
                        height += 1.7 * step
                    ax.set_ylim(bottom=0, top=max(height, ymax + step))
                    q_row = omnibus[(omnibus["source_type"] == source) & (omnibus["niche"] == niche)]
                    q = q_row["p_adj"].iloc[0] if len(q_row) else np.nan
                    ax.set_title(f"{niche} | omnibus q={q:.2g}" if pd.notna(q) else f"{niche} | insufficient n")
                    ax.set(xlabel="", ylabel="Distance (μm)")
                    ax.tick_params(axis="x", rotation=25)
                    ax.spines[["top", "right"]].set_visible(False)
                for ax in axes.flat[len(src_niches):]:
                    ax.set_visible(False)
                fig.suptitle(f"{source} → {distance_col}", y=1.01, fontsize=13, color=_color(source))
                fig.tight_layout()
                fname = "Distance_group_boxplots.pdf" if len(sources) == 1 else f"Distance_group_boxplots_{_safe_ref_name(source)}.pdf"
                fig.savefig(out / fname, bbox_inches="tight")
                if SHOW_PLOTS:
                    plt.show()
                plt.close(fig)

    return {"spot": spot_res, "patient": patient_res, "omnibus": omnibus, "pairwise": pairwise, "source_pairwise": source_pairwise}


# %% 3. 执行。两个主距离都以全部 Epithelial 为参照。DBSCAN 列是原有的补充分析和下一份的掩膜。
def run_cell_distances(adata):
    _configure(adata)
    out = DISTANCE_OUT / "Distance_results"
    settings = dict(adata=adata, reference_types=TUMOR_LABEL, sample_key=SAMPLE_KEY, celltype_key=CELLTYPE_KEY,
                    spatial_key=XY_KEY, tech_key=TECH_KEY, partition_key=PARTITION_KEY)
    near, qc_near = calculate_distance_to_types(**settings, k=1, qc_csv=out / "qc_epithelial_k1_raw.csv")
    raw, qc_raw = calculate_distance_to_types(**settings, k=3, qc_csv=out / "qc_epithelial_k3_raw.csv")
    db, qc_db = calculate_distance_to_types(
        **settings, k=3, dbscan_filter=True, dbscan_eps_um=DBSCAN_EPS_UM, dbscan_min_samples=DBSCAN_MIN_SAMPLES,
        dbscan_min_cluster_cells=DBSCAN_MIN_CLUSTER_CELLS, qc_csv=out / "qc_epithelial_k3_dbscan.csv")
    ref = TUMOR_LABEL.upper()
    cols = [near[ref], raw[ref], db[ref]]
    _export_cells(adata, cols + [db[ref] + "_reference_mask"], out, "01_cell_distance")
    views = _all_views(adata, cols[:2], out)
    comparisons = {}
    sources = _target_labels(adata)
    if RUN_CAF_COMPARISONS and sources and len(_present_groups(adata)) >= 2:
        # 保留原来的三组及 NE/non_NE 比较，不改写已有的临床分组列。
        ne_key = "neuroendocrine_type"
        if ne_key not in adata.obs:
            mapping = {"NEC":"NE", "AC":"non_NE", "Stemness":"non_NE"}
            adata.obs[ne_key] = adata.obs[GROUP_KEY].astype("string").str.strip().map(mapping).astype("category")
        for tag, dist, group in [("class_nearest",cols[0],GROUP_KEY),("class_raw",cols[1],GROUP_KEY),
                                 ("class_dbscan",cols[2],GROUP_KEY),("NE_dbscan",cols[2],ne_key)]:
            for niche in (None, NICHE_KEY):
                if niche and niche not in adata.obs:
                    continue
                name = tag + ("_By_Niche" if niche else "_No_Niche")
                comparisons[name] = compare_distance_groups(
                    adata, source_type=sources, distance_col=dist, sample_key=SAMPLE_KEY, group_key=group,
                    celltype_key=DISPLAY_KEY, tech_key=TECH_KEY, patient_key=PATIENT_KEY, stratify_key=niche,
                    summary="median", min_source_cells=MIN_SOURCE_CELLS, min_replicates=MIN_REPLICATES,
                    out_dir=out / name)
    return dict(nearest=near, raw=raw, dbscan=db, qc_near=qc_near, qc_raw=qc_raw, qc_db=qc_db,
                views=views, comparisons=comparisons)


if __name__ == "__main__":
    adata = _get_adata()
    cell_distance_results = run_cell_distances(adata)
    colmap_raw, colmap_db = cell_distance_results["raw"], cell_distance_results["dbscan"]
    qc_raw, qc_db = cell_distance_results["qc_raw"], cell_distance_results["qc_db"]
    res_class_niche = cell_distance_results["comparisons"].get("class_raw_By_Niche")
    res_class_all = cell_distance_results["comparisons"].get("class_raw_No_Niche")
    res_ne_niche = cell_distance_results["comparisons"].get("NE_dbscan_By_Niche")


# %% 4. 重画任意细胞类型，无需重新计算。取消下面示例的注释即可。
# view = plot_cell_distances(adata, "distance_to_EPITHELIAL_um", celltype_key=DISPLAY_KEY,
#                            cell_types=["iCAF","myoCAF"], stratify_key="NICHES",
#                            out_dir=DISTANCE_OUT / "Distance_results" / "selected", show_plots=True)
# view_all = plot_cell_distances(adata, "distance_to_EPITHELIAL_k3_mean_um",
#                                celltype_key=CELLTYPE_KEY, cell_types="all", show_plots=True)

_VLN_TITLES = {
    "distance_to_EPITHELIAL_um": "Distance to the nearest tumor cell",
    "distance_to_EPITHELIAL_k3_mean_um": "Mean distance to the three nearest tumor cells",
    "distance_to_EPITHELIAL_k3_mean_dbscan_um": "Mean distance to the three nearest DBSCAN-retained tumor cells",
}
VLN_ROOT = Path(globals().get("DISTANCE_OUT", globals().get("OUT","."))) / "Distance_results"
VLN_CSV = VLN_ROOT / "01_cell_distance_all_cells.csv.gz"

def _vln_draw(ax, x, values, color, show_points, max_points, rng, log1p):
    if not len(values):
        return
    y = np.log1p(values) if log1p else values
    if len(y) > 1 and y.max() > y.min():
        # 与 cut=0 一致。每把琴按自己的最大密度归一化宽度，保留真实观察范围。
        grid = np.linspace(y.min(), y.max(), 256)
        density = gaussian_kde(y)(grid)
        width = .385 * density / density.max()
        ax.fill_betweenx(grid, x-width, x+width, color=color, alpha=.93, lw=0)
        ax.plot(np.r_[x-width, (x+width)[::-1], x-width[0]], np.r_[grid,grid[::-1],grid[0]],
                lw=.68, color="#314454", alpha=.84)
        if show_points:
            dots = y if max_points is None or len(y)<=max_points else rng.choice(y, max_points, replace=False)
            jitter = rng.uniform(-.88, .88, len(dots)) * np.interp(dots,grid,width)
            ax.scatter(x+jitter, dots, s=3, alpha=.22, linewidths=0, c="#142135", rasterized=True, zorder=2)
    else:
        ax.plot([x-.14,x+.14],[y[0],y[0]],lw=4,color=color,solid_capstyle="round",clip_on=False)
    q = np.quantile(values,[.25,.5,.75])
    lo,mid,hi = np.log1p(q) if log1p else q
    ax.plot([x,x],[lo,hi],lw=2.9,color="#1B2C40",solid_capstyle="round",zorder=4)
    ax.scatter([x],[mid],color="white",s=27,edgecolor="#1B2C40",linewidth=1.2,zorder=5,clip_on=False)


def plot_cell_distance_vln(
    adata=None, cell_types="all", distance_col="distance_to_EPITHELIAL_um",
    celltype_key=None, group_key="class", group_order=("AC","NEC","Stemness"),
    stratify_key=None, niches=None, sample_key="orig.ident", patient_key="patient_id",
    tech_key="tech", show_points=False, max_points=800, log1p=False,
    out_dir=None, show_plots=True, seed=42, figure_note=None,
):
    """输入 AnnData、obs DataFrame 或 01 的逐细胞 CSV 路径。返回 pdf、summary 和 csv。
    按细胞等权绘图，不筛掉细胞数较少的取芯，也不要求患者编号。每组独立归一化琴宽。
    group_key=None 时合并临床组，横轴为细胞类型。按 NICHES 分页时不改变距离参照。
    """
    if niches is not None and not stratify_key:
        stratify_key = "NICHES"
    if max_points is not None and (not isinstance(max_points, (int, np.integer)) or max_points < 1):
        raise ValueError("max_points 需为正整数或 None。")
    source = VLN_CSV if adata is None else adata
    file = Path(source) if isinstance(source, (str,Path)) else None
    if file is not None:
        if not file.is_file():
            raise FileNotFoundError(f"未找到 {file}。请传入包含逐细胞距离的 adata 或指定 01 的逐细胞表。")
        cols = pd.read_csv(file,nrows=0).columns
    else:
        obs = source if isinstance(source,pd.DataFrame) else source.obs
        cols = obs.columns
    if celltype_key is None:
        celltype_key = next((k for k in (globals().get("DISPLAY_KEY"),"cellanno_l2",
                             globals().get("CELLTYPE_KEY"),"celltype","leiden2_l1") if k in cols),None)
    if not celltype_key:
        raise KeyError("请指定细胞注释列 celltype_key。")
    for key in [celltype_key,distance_col,group_key,stratify_key]:
        if key is not None and key not in cols:
            raise KeyError(f"缺少 {key!r}。请核对 01 的逐细胞表和列名。合并临床组可传 group_key=None。")
    if file is not None:
        keys = list(dict.fromkeys(k for k in [celltype_key,distance_col,group_key,stratify_key,
                                              sample_key,tech_key,patient_key] if k and k in cols))
        obs = pd.read_csv(file, usecols=keys, dtype={k:"string" for k in keys if k!=distance_col},
                          keep_default_na=False, na_values=["", "NA"])
    if pd.api.types.is_bool_dtype(obs[distance_col]) or distance_col.endswith("_mask"):
        raise TypeError("请选择逐细胞的距离数值列。")
    def clean(key):
        return obs[key].astype("string").str.strip().replace("",pd.NA).reset_index(drop=True)
    def match(s, chosen, label):
        lut = {v.casefold():v for v in reversed(s.dropna().unique())}
        s = s.str.casefold().map(lut)
        if chosen is None or (isinstance(chosen,str) and chosen.casefold()=="all"):
            return s, sorted(lut.values(),key=str.casefold)
        chosen = [chosen] if isinstance(chosen,str) else list(chosen)
        missing = [v for v in chosen if str(v).strip().casefold() not in lut]
        if missing or not chosen:
            raise ValueError(f"请核对 {label} 的选项 {missing}。可选 {list(lut.values())}")
        return s, list(dict.fromkeys(lut[str(v).strip().casefold()] for v in chosen))

    ct, types = match(clean(celltype_key).fillna("Unknown"),cell_types,celltype_key)
    if stratify_key:
        strata, pages = match(clean(stratify_key),niches,stratify_key)
    else:
        strata, pages = "ALL", ["ALL"]
    distance = pd.to_numeric(obs[distance_col], errors="coerce").to_numpy(dtype=float,na_value=np.nan)
    d = pd.DataFrame({"celltype":ct, "group":clean(group_key) if group_key else "ALL",
                      "niche":strata,"distance_um":distance})
    # 这些 ID 只用于报告有多少取芯和患者，缺失也保留有效距离。
    if sample_key and sample_key in cols:
        d["spot"] = clean(sample_key)
        if tech_key and tech_key in cols:
            d["spot"] = clean(tech_key).fillna("") + "__" + d.spot
    if patient_key and patient_key in cols:
        d["patient"] = clean(patient_key)
    d = d.loc[d.celltype.isin(types) & d.niche.isin(pages) & d.group.notna()]
    source_sizes = d.groupby(["niche","celltype","group"],observed=True,sort=False).size()
    d = d[np.isfinite(d.distance_um)]
    if d.empty:
        raise ValueError("所选细胞没有有效距离或分组，请检查距离列、类型及 Niche。")
    if d.distance_um.min() < 0:
        raise ValueError("01 的距离应为非负值，请核对所选距离列。")
    present = sorted(d.group.unique())
    order = list(dict.fromkeys([g for g in (group_order or []) if g in present]+present))
    grouped = d.groupby(["niche","celltype","group"],observed=True,sort=False)
    # 中位数和四分位数在各临床组的原始细胞距离上计算，仅用于标注与导出。
    summary = grouped.distance_um.agg(n_cells="size",median_um="median",mean_um="mean")
    summary["q25_um"],summary["q75_um"] = grouped.distance_um.quantile(.25),grouped.distance_um.quantile(.75)
    for k, field in [("spot","n_spots"),("patient","n_patients")]:
        if k in d:
            summary[field] = grouped[k].nunique()
    summary = source_sizes.rename("n_source").to_frame().join(summary)
    for col in ("n_cells","n_spots","n_patients"):
        if col in summary:
            summary[col] = summary[col].fillna(0).astype(int)
    summary["distance_col"] = distance_col
    summary = summary.reset_index()

    folder = Path(out_dir) if out_dir is not None else (file.parent if file else VLN_ROOT) / "cell_violins"
    folder.mkdir(parents=True,exist_ok=True)
    tag = sha256(repr((types,pages,group_key,stratify_key,order,log1p,show_points,max_points)).encode()).hexdigest()[:8]
    slug = re.sub(r"[^\w.-]+","_",f"{distance_col}_{celltype_key}_{stratify_key or 'overall'}")[:110]
    pdf_path = folder / f"Vln_{slug}_{tag}.pdf"
    csv = pdf_path.with_suffix(".csv")
    summary.to_csv(csv,index=False)
    rng = np.random.default_rng(seed)
    colors = {k.casefold():v for k,v in color_maping.items()}
    def color(x):
        return color_maping.get(x, colors.get(x.casefold(),color_maping["Unknown"]))
    ink = "#182D41"
    panels = min(3, max(1, 12 // len(order))) if group_key else 7
    title = _VLN_TITLES.get(distance_col,distance_col)
    with mpl.rc_context({"pdf.fonttype":42, "font.size":10, "text.parse_math":False}), PdfPages(pdf_path) as pdf:
        for niche in pages:
            seen = set(d.loc[d.niche.eq(niche),"celltype"])
            visible = [t for t in types if t in seen]
            for start in range(0,len(visible),panels):
                page = visible[start:start+panels]
                count = len(page) if group_key else 1
                cols_n = len(order) if group_key else len(page)
                width = max(7.3, count*max(3.65,1.12*cols_n)+.8)
                fig, axes = plt.subplots(1,count,figsize=(width,5.85),squeeze=False,sharey=True)
                fig.subplots_adjust(left=.81/width,right=1-.25/width,bottom=.225,top=.765,wspace=.16)
                fig.text(.81/width,.93,title,fontsize=15,weight="bold",color=ink)
                context = f"{celltype_key}    /    {group_key or 'All groups'}"
                if stratify_key:
                    context += f"    /    {stratify_key}  {niche}"
                if figure_note:
                    context += f"    /    {figure_note}"
                fig.text(.81/width,.873,context,fontsize=10,color="#516779")
                for i, ax in enumerate(axes.flat):
                    entries = [(page[i],g,g) for g in order] if group_key else [(t,"ALL",t) for t in page]
                    ticks = []
                    if group_key:
                        ax.set_title(page[i],fontsize=11,weight="bold",color=color(page[i]),pad=9)
                    for pos,(ct,g,tick) in enumerate(entries):
                        key = (niche,ct,g)
                        values = grouped.get_group(key).distance_um.to_numpy() if key in grouped.indices else np.array([])
                        _vln_draw(ax,pos,values,color(tick),show_points,max_points,rng,log1p)
                        ticks.append(f"{tick}\nn={len(values):,}")
                    ax.set_xticks(range(len(entries)),ticks,fontsize=9)
                    ax.tick_params(axis="x",length=0,pad=8,labelcolor=ink)
                    ax.set_xlim(-.55,len(entries)-.45)
                    ax.grid(axis="y",color="#DBE4EC",linewidth=.75)
                    ax.set_axisbelow(True)
                    ax.spines[["left","right","top"]].set_visible(False)
                    ax.spines["bottom"].set_color("#B4C3CF")
                    ax.tick_params(axis="y",length=0,labelcolor="#516779")
                left = axes[0,0]
                left.set_ylabel("Distance (μm)" + ("  ·  log1p scale" if log1p else ""),labelpad=9,color=ink)
                top = left.get_ylim()[1]
                left.set_ylim(0,top if top>0 else 1)
                if log1p:
                    limit = np.expm1(left.get_ylim()[1])
                    ticks = [0]+[m*10.**i for i in range(max(1,int(np.log10(max(1,limit)))+1))
                                 for m in (1,2,5) if m*10.**i<=limit]
                    if len(ticks)>1:
                        left.set_yticks(np.log1p(ticks),[f"{t:g}" for t in ticks])
                    else:
                        left.yaxis.set_major_formatter(FuncFormatter(lambda x,p:f"{np.expm1(x):.2g}"))
                else:
                    left.yaxis.set_major_locator(MaxNLocator(nbins=6))
                fig.text(.81/width,.052,"Pooled cells    ·    n = cells    ·    White dot = median    ·    Bar = 25th–75th percentile",
                         size=9,color="#475F73")
                if show_points and max_points is not None:
                    fig.text(.81/width,.015,f"Up to {max_points:,} points shown per violin. Density and quartiles use all valid cells.",
                             size=8.5,color="#516779")
                pdf.savefig(fig,dpi=250,bbox_inches="tight",pad_inches=.23)
                if show_plots:
                    plt.show()
                plt.close(fig)
    print("逐细胞分布",pdf_path)
    return {"pdf":pdf_path,"csv":csv,"summary":summary}


# %% 运行一次 01b。根据需要改成名单，例如 ["iCAF", "myoCAF", "CD8+ Tex"]。
if __name__ == "__main__":
    VLN_DISTANCE = "distance_to_EPITHELIAL_um"
    VLN_TYPES = "all"
    VLN_ANNOTATION = None       # 可写 "cellanno_l2" 或 "celltype"
    VLN_GROUP = "class"         # 合并所有临床分组并按细胞类型画图时，改为 None
    VLN_STRATIFY = None         # 按生态位分页改为 "NICHES"
    VLN_INPUT = globals().get("adata")  # 也可直接填写 01 的 CSV 路径
    if VLN_INPUT is None:
        VLN_INPUT = VLN_CSV
    if hasattr(VLN_INPUT,"obs") and VLN_DISTANCE not in VLN_INPUT.obs:
        raise KeyError(f"当前 adata 没有 {VLN_DISTANCE}。如有 01 的导出结果，请改用 VLN_INPUT = VLN_CSV。")
    vln_result = plot_cell_distance_vln(
        VLN_INPUT, cell_types=VLN_TYPES, distance_col=VLN_DISTANCE,
        celltype_key=VLN_ANNOTATION, group_key=VLN_GROUP, stratify_key=VLN_STRATIFY,
        show_points=False, log1p=False, show_plots=True,
    )
    print(vln_result["summary"].head(100).to_string(index=False))


# %% 按需重画，取消以下示例注释即可，不重新计算距离。
# selected = plot_cell_distance_vln(VLN_INPUT, cell_types=["iCAF","myoCAF"], celltype_key="cellanno_l2")
# k3 = plot_cell_distance_vln(VLN_INPUT, cell_types=["CD8+ Tex","Tregs"],
#      distance_col="distance_to_EPITHELIAL_k3_mean_um", stratify_key="NICHES", niches=["CN_04","CN_06"])
# pooled = plot_cell_distance_vln(VLN_INPUT, celltype_key="celltype", group_key=None, show_points=True)

