# %% 0. Imports, Part-1 Inheritance, COLOR_STORE & Global Parameters
# 依次运行 0–10 节。沿用已有 adata / adata_sp，或从 GRAPH_FILE 加载第一阶段的 h5ad。
# 运行前可设置 OUT、GRAPH_FILE、SHOW_PLOTS。配色只需维护下方 color_maping。
# 若需要临时改色，可预先传入 COLOR_MAPPING_OVERRIDE（字典或多行映射文本）。
from pathlib import Path
from itertools import combinations
import ast
import json
import re
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.patches import Ellipse
from matplotlib.tri import Triangulation
import seaborn as sns
from scipy import sparse
from scipy.sparse.csgraph import connected_components
from scipy.spatial import Delaunay, QhullError, cKDTree
from scipy.spatial.distance import pdist, squareform
from scipy.stats import chi2, kruskal, mannwhitneyu, wilcoxon
from sklearn.decomposition import PCA
try:
    from statsmodels.stats.multitest import multipletests
except ImportError:
    from scipy.stats import false_discovery_control
    multipletests = None

try:
    from IPython.display import display
except ImportError:
    display = print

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

# --- 1. 承接第一部分输出目录与空间对象 ---
DEFAULT_OUT = Path("/media/jing/6925d280-b75f-4b1b-8820-c188dfe9f7cf/home/jing/ALL data/project/GNEC/6. Xenium/neighbors_neighborhood/tumor_niche_step_by_step")
OUT = Path(globals()["OUT"]) if "OUT" in globals() else DEFAULT_OUT
GRAPH_FILE = Path(globals()["GRAPH_FILE"]) if "GRAPH_FILE" in globals() else (OUT / "tumor_spatial_graphs_20_40_60_80um.h5ad")

if "adata" in globals() and "NICHES" in globals()["adata"].obs and "spatial_um" in globals()["adata"].obsm:
    adata_m2 = globals()["adata"]
    print("已承接内存中的完整 adata。")
elif "adata_sp" in globals() and "NICHES" in globals()["adata_sp"].obs and "spatial_um" in globals()["adata_sp"].obsm:
    adata_m2 = globals()["adata_sp"]
    print("已承接第一部分内存中的 adata_sp。")
else:
    if not GRAPH_FILE.exists():
        raise FileNotFoundError(f"未找到第一部分保存的文件: {GRAPH_FILE}")
    import scanpy as sc
    adata_m2 = sc.read_h5ad(GRAPH_FILE)
    print("已从磁盘加载第一部分空间对象:", GRAPH_FILE)


# --- 2. 统一配色与统计辅助工具 ---
def _as_hex(value):
    if isinstance(value, str):
        value = value.strip()
        if re.fullmatch(r"[0-9A-Fa-f]{6}([0-9A-Fa-f]{2})?", value):
            value = "#" + value
    if isinstance(value, str) and re.fullmatch(r"#[0-9A-Fa-f]{6}([0-9A-Fa-f]{2})?", value):
        return value
    return mpl.colors.to_hex(value)


def _parse_color_mapping(raw_input):
    """兼容多行字符串、逗号/分号字符串、JSON 或字典，解析为统一 COLOR_STORE。"""
    store = {"FLAT": {}}
    if raw_input is None:
        return store
    if isinstance(raw_input, dict):
        for k, v in raw_input.items():
            if isinstance(v, dict):
                sec = str(k).strip().upper()
                store.setdefault(sec, {})
                for sk, sv in v.items():
                    hx = _as_hex(sv)
                    store[sec][str(sk).strip()] = hx
                    store["FLAT"][str(sk).strip()] = hx
            else:
                store["FLAT"][str(k).strip()] = _as_hex(v)
        return store

    text = str(raw_input).strip()
    if not text:
        return store
    if text.startswith("{") and text.endswith("}"):
        try:
            return _parse_color_mapping(json.loads(text))
        except json.JSONDecodeError:
            try:
                return _parse_color_mapping(ast.literal_eval(text))
            except (ValueError, SyntaxError):
                pass

    cur_sec = None
    for raw_line in text.splitlines():
        line = raw_line.strip()
        if not line or line.startswith("#"):
            continue
        sec_m = re.fullmatch(r"\[(.+?)\]", line)
        if sec_m:
            cur_sec = sec_m.group(1).strip().upper()
            store.setdefault(cur_sec, {})
            continue
        tokens = re.split(r"[,;]+", line) if len(re.findall(r"[:=]", line)) >= 2 else [line]
        for tok in tokens:
            tok = tok.strip().rstrip(",;").strip()
            if not tok or tok.startswith("#"):
                continue
            parts = re.split(r"\s*[:=\t]\s*", tok, maxsplit=1) if re.search(r"[:=\t]", tok) else re.split(r"\s*,\s*", tok, maxsplit=1)
            if len(parts) != 2:
                continue
            k_clean = parts[0].strip().strip("'\"")
            v_clean = re.split(r"\s+#", parts[1].strip().strip("'\""), maxsplit=1)[0].strip()
            if re.fullmatch(r"[0-9A-Fa-f]{6}([0-9A-Fa-f]{2})?", v_clean):
                v_clean = "#" + v_clean
            hx = _as_hex(v_clean)
            store["FLAT"][k_clean] = hx
            if cur_sec is not None:
                store[cur_sec][k_clean] = hx
    return store


def load_color_store(adata_obj, override_color_mapping=None):
    """保留原配色作缺省值。优先级最高的是显式覆盖，其次为用户的 COLOR_MAPPING。"""
    store = {"FLAT": {}}
    for col in ("NICHES", "NICHES_annotated", "celltype", "leiden2_l1", "class", "neuroendocrine_type"):
        ckey = f"{col}_colors"
        if col in adata_obj.obs and ckey in adata_obj.uns and isinstance(adata_obj.obs[col].dtype, pd.CategoricalDtype):
            cats = [str(c) for c in adata_obj.obs[col].cat.categories]
            sec = col.upper()
            store.setdefault(sec, {})
            for c, hx in zip(cats, adata_obj.uns[ckey]):
                hx_norm = mpl.colors.to_hex(hx)
                store[sec][c] = hx_norm
                store["FLAT"][c] = hx_norm
    # 后加载的平面映射也必须覆盖旧分区中的同名颜色。
    for source, raw in (
        ("COLOR_STORE", globals().get("COLOR_STORE")),
        ("uns.color_mapping", adata_obj.uns.get("color_mapping")),
        ("color_mapping", globals().get("color_mapping")),
        ("uns.COLOR_MAPPING", adata_obj.uns.get("COLOR_MAPPING")),
        ("COLOR_MAPPING", globals().get("COLOR_MAPPING")),
        ("COLOR_MAPPING_OVERRIDE", override_color_mapping),
    ):
        if raw is None:
            continue
        layer = _parse_color_mapping(raw)
        if not layer["FLAT"]:
            print(f"[配色] {source} 没有可解析的颜色，请核对格式。")
            continue
        flat_ci = {k.casefold(): v for k, v in layer["FLAT"].items()}
        for mapping in store.values():
            for label in mapping:
                if label.casefold() in flat_ci:
                    mapping[label] = flat_ci[label.casefold()]
        for sec, mapping in layer.items():
            sec = {"GROUPS": "GROUP", "CLASS": "GROUP", "NEUROENDOCRINE_TYPE": "GROUP",
                   "NICHE": "NICHES", "CELLTYPES": "CELLTYPE", "LEIDEN2_L1": "CELLTYPE"}.get(sec, sec)
            store.setdefault(sec, {}).update(mapping)
        print(f"[配色] 已读取 {source}（{len(layer['FLAT'])} 项）")
    return store


def resolve_palette(labels, color_store, section=None, case_insensitive=True, fallback_colors=None):
    merged = dict(color_store.get("FLAT", {}))
    if section is not None:
        merged.update(color_store.get(str(section).upper(), {}))
    ci_map = {str(k).strip().upper(): v for k, v in merged.items()} if case_insensitive else {}
    pool = list(fallback_colors) if fallback_colors else [mpl.colors.to_hex(c) for c in plt.get_cmap("tab20").colors]
    extra = [c for c in pool if c not in set(merged.values())] + pool
    out, idx = {}, 0
    for lbl in labels:
        s = str(lbl).strip()
        if s in merged:
            out[lbl] = merged[s]
        elif case_insensitive and s.upper() in ci_map:
            out[lbl] = ci_map[s.upper()]
        else:
            out[lbl] = extra[idx % len(extra)]
            idx += 1
    return out


def canonicalize_labels(series, color_store, section="CELLTYPE"):
    """以 COLOR_STORE 中的大小写为规范名合并细胞类型（如保留 Fibro、Epithelial）。"""
    raw = series.astype("string").str.strip()
    ref = dict(color_store.get("FLAT", {}))
    ref.update(color_store.get(str(section).upper(), {}))
    canon_map = {str(k).strip().upper(): str(k).strip() for k in ref.keys()}
    # 大小写以明确指定的映射为准，不让 adata.uns 内的旧标签覆盖。
    canon_map.update({k.upper(): k for k in COLOR_MAPPING if k in ref})
    for val in raw.dropna().unique():
        s = str(val)
        if s:
            canon_map.setdefault(s.upper(), s)
    return raw.str.upper().map(canon_map)


def fdr_correct(df, p_col="p_raw"):
    df = df.copy()
    df["p_adj"] = np.nan
    if len(df) and p_col in df:
        mask = df[p_col].notna() & np.isfinite(df[p_col])
        if mask.any():
            p = df.loc[mask, p_col].to_numpy(dtype=float)
            df.loc[mask, "p_adj"] = (multipletests(p, method="fdr_bh")[1] if multipletests is not None
                                     else false_discovery_control(p, method="bh"))
    return df


def p_to_star(p):
    if pd.isna(p):
        return "NA"
    if p < 0.001:
        return "***"
    if p < 0.01:
        return "**"
    if p < 0.05:
        return "*"
    return "ns"


def _safe_fname(text):
    return "".join(c if c.isalnum() or c in "_-" else "_" for c in str(text))


def _cohort_mask(obs, sample_key, group_key, patient_key, tech_key, tech_filter, group_order):
    keep = obs[sample_key].notna() & obs[group_key].notna()
    if patient_key:
        keep &= obs[patient_key].notna()
    if tech_filter is not None:
        keep &= obs[tech_key].eq(str(tech_filter).strip().casefold())
    if group_order is not None:
        keep &= obs[group_key].isin([str(g).strip() for g in group_order])
    return keep.fillna(False).astype(bool)


def _analysis_obs(adata, sample_key, group_key, niche_key, patient_key, tech_key, tech_filter, group_order):
    # 保持行号与空间矩阵一致，不改写原始 obs。只从同平台同 spot 的唯一非空值补齐元数据。
    cols = [sample_key, group_key, niche_key] + ([patient_key] if patient_key else [])
    if tech_filter is not None or tech_key in adata.obs:
        cols.append(tech_key)
    missing = [k for k in cols if k not in adata.obs]
    if missing:
        raise KeyError(f"adata.obs 缺少列: {missing}")
    obs = adata.obs[cols].astype("string")
    for col in cols:
        obs[col] = obs[col].str.strip().replace("", pd.NA)
    obs[niche_key] = obs[niche_key].replace("Unassigned", pd.NA)
    use = obs[sample_key].notna()
    keys = [sample_key]
    if tech_key in obs:
        obs[tech_key] = obs[tech_key].str.casefold()
        keys.insert(0, tech_key)
        if tech_filter is not None:
            use &= obs[tech_key].eq(str(tech_filter).strip().casefold()).fillna(False)
    ids = [group_key] + ([patient_key] if patient_key else [])
    grouped = obs.loc[use].groupby(keys, dropna=False, sort=False)[ids]
    conflicts = grouped.nunique().gt(1).any(axis=1)
    if conflicts.any():
        raise ValueError(f"下列 spot 的患者或分组信息有冲突: {conflicts[conflicts].index[:5].tolist()}")
    if obs.loc[use, ids].isna().any().any():
        obs.loc[use, ids] = grouped.transform("first").to_numpy()
    if patient_key:
        cohort = _cohort_mask(obs, sample_key, group_key, patient_key, tech_key, tech_filter, group_order)
        if obs.loc[cohort].groupby(patient_key)[group_key].nunique().gt(1).any():
            raise ValueError("同一患者属于多个临床组，不能直接做独立组检验。")
    return obs


def _neighborhood_counts(adata, valid_idx, ct_canon, celltypes, obs, sample_key, tech_key):
    """同平台、spot 和空间分区的 80 μm 邻居计数。分批处理，排除自身和未注释细胞。"""
    adj = sparse.csr_matrix(adata.obsp["r80um_connectivities"])
    keys = [obs[sample_key]]
    if tech_key in obs:
        keys.append(obs[tech_key].fillna(""))
    if "spatial_group" in adata.obs:
        keys.append(adata.obs["spatial_group"].astype("string").str.strip().fillna(""))
    part = pd.factorize(pd.MultiIndex.from_arrays(keys), sort=False)[0]
    codes = pd.Categorical(ct_canon, categories=celltypes).codes.astype(np.int64)
    width = len(celltypes)
    counts = np.zeros((len(valid_idx), width), dtype=np.float64)
    for start in range(0, len(valid_idx), 8192):
        centers = valid_idx[start:start + 8192]
        block = adj[centers].tocoo()
        src, dst = centers[block.row], block.col
        keep = (src != dst) & (part[src] == part[dst]) & (codes[dst] >= 0) & (block.data > 0)
        ix = block.row[keep].astype(np.int64) * width + codes[dst[keep]]
        counts[start:start + len(centers)] = np.bincount(ix, minlength=len(centers) * width).reshape(-1, width)
    return counts


def _clr_counts(counts, pseudocount, method=None):
    """质控后排除全零列。默认在统一相对尺度只替换零，保持非零成分间的比值。"""
    if not np.isfinite(pseudocount) or pseudocount <= 0:
        raise ValueError("CLR 伪计数必须为有限正数。")
    if counts.empty:
        return np.empty(counts.shape, dtype=float)
    method = CLR_ZERO_METHOD if method is None else method
    x = counts.to_numpy(dtype=float)
    if method == "relative":
        # 先转比例，零项用伪计数 / 队列中位总细胞数代替。CLR 中重新闭合不改变结果。
        totals = x.sum(axis=1, keepdims=True)
        if np.any(totals <= 0):
            raise ValueError("CLR 输入含总数为零的样本。")
        x = x / totals
        x[x == 0] = float(pseudocount) / np.median(totals)
    elif method == "count":
        x = x + float(pseudocount)
    else:
        raise ValueError("CLR_ZERO_METHOD 只能为 relative 或 count")
    log_c = np.log(x)
    return log_c - log_c.mean(axis=1, keepdims=True)



# --- 3. 全局参数配置 ---
COLOR_MAPPING_OVERRIDE = globals().get("COLOR_MAPPING_OVERRIDE", None)  # 仅用于临时覆盖
COLOR_STORE = load_color_store(adata_m2, COLOR_MAPPING_OVERRIDE)
print(f"已加载 COLOR_STORE（共 {len(COLOR_STORE['FLAT'])} 项）")

SAMPLE_KEY = "orig.ident"
TECH_KEY = "tech"
CELLTYPE_KEY = "celltype" if "celltype" in adata_m2.obs else "leiden2_l1"
NICHE_KEY = "NICHES"           # 可切换为 "NICHES_annotated"
GROUP_KEY = "class"            # 临床分组列（可切为 "neuroendocrine_type"）
PATIENT_KEY = "patient_id" if "patient_id" in adata_m2.obs else None

GROUP_ORDER = ["AC", "NEC", "Stemness"]  # None 则自动按字母排序识别
ABUNDANCE_TECH_FILTER = "xenium"         # 设为 None 可合并 Xenium + CosMx 做细胞丰度与 PERMANOVA

if NICHE_KEY not in adata_m2.obs:
    raise KeyError(f"adata_m2.obs 缺少 {NICHE_KEY!r}")
if isinstance(adata_m2.obs[NICHE_KEY].dtype, pd.CategoricalDtype):
    NICHES = [str(c) for c in adata_m2.obs[NICHE_KEY].cat.categories]
else:
    NICHES = sorted(adata_m2.obs[NICHE_KEY].dropna().astype(str).str.strip().unique().tolist())

# Unassigned 由面积模块单独补一行，避免双计。
NICHES = list(dict.fromkeys(n.strip() for n in NICHES if n.strip() not in ("", "Unassigned")))
if not NICHES:
    raise ValueError("没有有效的 Niche 标签。")

# 质控、面积与统计参数
MIN_CELLS_PER_SPOT_ABUND = 30
BIN_UM = 10.0 # 计算NICHE面积参数
BIN_SENSITIVITY_UM = (5.0, 15.0)  # 与主分析网格比较，设为 () 可关闭额外重建
CLR_ZERO_METHOD = "relative"  # 可改为 "count" 复现原来计数直接加伪计数的算法
CLR_PSEUDOCOUNTS = (0.1, 0.5, 1.0)  # 主分析仍为 0.5，附表报告敏感性
EDGE_UM = 60.0 #计算面积参数
EDGE_THRESHOLDS_UM = (40.0, 60.0, 80.0)
MIN_SPOT_CELLS_AREA = 50
MIN_REPLICATES = 3
MIN_NICHE_CELLS_PER_SPOT = 10
MIN_NICHE_AREA_MM2 = 0.0005
COUNT_ONLY_INSIDE_MESH = True
MAX_SENSITIVITY = None         # 例如 0.3 可过滤对边长阈值高度敏感的斑块
ALPHA_FDR = 0.05
SHOW_NS = False
PERMANOVA_PERMS = globals().get("PERMANOVA_PERMS", 9999)
RANDOM_SEED = 42
SHOW_PLOTS = globals().get("SHOW_PLOTS", True)

# 统一归档目录：OUT / 02_Niche_compare
OUT_M2 = OUT / "02_Niche_compare"
OUT_PROFILE = OUT_M2 / "01_niche_profile_heatmap"
OUT_ABUND = OUT_M2 / "02_niche_cell_abundance"
OUT_MULTI = OUT_M2 / "03_multivariate_CLR_PCA_PERMANOVA"
OUT_AREA = OUT_M2 / "04_tma_area_estimation"
OUT_DENSITY = OUT_M2 / "05_niche_area_and_cell_density"
PLOT_DIR = OUT_DENSITY / "publication_plots"
for d in (OUT_PROFILE, OUT_ABUND, OUT_MULTI, OUT_AREA, OUT_DENSITY, PLOT_DIR):
    d.mkdir(parents=True, exist_ok=True)

TUMOR_CELL_LABELS = ("Epithelial",)             # 来自 CELLTYPE_KEY
TUMOR_NICHES = ("CN_00", "CN_05", "CN_07")     # 来自 NICHE_KEY
TME_NICHES = None   # None = 其余已分配的 CN。也可手动给出要保留的标签列表。
TME_UNCERTAIN = ("Ambiguous", "Unknown", "Unassigned", "Unclassified", "Other",
                 "Doublet", "Other/Unknown", "NA", "N/A", "nan", "None")
TME_MIN_CELLS = MIN_CELLS_PER_SPOT_ABUND   # 默认 30，在合并同一患者有效取芯后判断
TME_MIN_AREA_MM2 = MIN_NICHE_AREA_MM2     # 默认 0.0005 mm²，针对保留 CN 合计面积
TME_MIN_LABEL_COVERAGE = 0.90             # 细胞类型可判定比例，保留覆盖率和失败原因
# 7c 使用细胞纯度。面积和密度的纯度仅以 Step 5 实际计入的细胞重算。
OUT_TME = OUT_M2 / "08_tumor_purity_TME"
OUT_3B = OUT_TME / "3b_tumor_purity"
OUT_3C = OUT_TME / "3c_all_niche_ROE"
OUT_3D = OUT_TME / "3d_TME_composition"
OUT_7B = OUT_TME / "7b_TME_area"
OUT_7C = OUT_TME / "7c_purity_sensitivity"
for _tme_dir in (OUT_3B, OUT_3C, OUT_3D, OUT_7B, OUT_7C):
    _tme_dir.mkdir(parents=True, exist_ok=True)
    
# %% 1. Niche Profile Dual Heatmap (0-80 um Neighborhood + Focal Center Composition)
def show_niche_cns(
    adata, color_store, niche_key="NICHES", celltype_key="celltype",
    neighborhood_mode="cumulative_80um", cmap="Reds",
    output_dir=OUT_PROFILE, show_plots=SHOW_PLOTS,
    sample_key=SAMPLE_KEY, group_key=GROUP_KEY, patient_key=PATIENT_KEY,
    tech_key=TECH_KEY, tech_filter=ABUNDANCE_TECH_FILTER, group_order=GROUP_ORDER,
):
    out_path = Path(output_dir)
    out_path.mkdir(parents=True, exist_ok=True)
    if niche_key not in adata.obs or celltype_key not in adata.obs:
        raise KeyError(f"adata.obs 缺少 {niche_key} 或 {celltype_key}")

    obs = _analysis_obs(adata, sample_key, group_key, niche_key, patient_key, tech_key, tech_filter, group_order)
    cohort = _cohort_mask(obs, sample_key, group_key, patient_key, tech_key, tech_filter, group_order)
    ct_canon_all = canonicalize_labels(adata.obs[celltype_key], color_store, section="CELLTYPE")
    valid_mask = cohort & obs[niche_key].notna() & ct_canon_all.notna()
    valid_idx = np.flatnonzero(valid_mask.to_numpy(dtype=bool))
    if not len(valid_idx):
        print("[Step 1] 没有可用的中心细胞，跳过双热图。")
        return {"neighborhood_percent": pd.DataFrame(), "focal_percent": pd.DataFrame()}
    niche_vec = obs[niche_key].iloc[valid_idx].to_numpy()
    ct_vec = ct_canon_all.iloc[valid_idx].astype(str).to_numpy()

    focal_counts = pd.crosstab(niche_vec, ct_vec)
    focal_percent = focal_counts.div(focal_counts.sum(axis=1).replace(0, np.nan), axis=0).fillna(0) * 100.0
    if isinstance(adata.obs[niche_key].dtype, pd.CategoricalDtype):
        niche_order = list(dict.fromkeys(str(c).strip() for c in adata.obs[niche_key].cat.categories if str(c).strip() in focal_percent.index))
    else:
        niche_order = sorted(focal_percent.index.tolist())
    celltype_order = sorted(ct_canon_all.loc[cohort].dropna().unique().tolist())
    focal_percent = focal_percent.reindex(index=niche_order, columns=celltype_order, fill_value=0.0)
    display(pd.DataFrame({"Cell Counts per Niche": focal_counts.loc[niche_order].sum(axis=1)}))

    used_mode = neighborhood_mode
    if neighborhood_mode == "cumulative_80um" and "r80um_connectivities" in adata.obsp:
        cum_counts = _neighborhood_counts(adata, valid_idx, ct_canon_all, celltype_order, obs, sample_key, tech_key)
        df_nb = pd.DataFrame(cum_counts, columns=celltype_order)
        df_nb["__niche__"] = niche_vec
        grouped = df_nb.groupby("__niche__", observed=True).sum()
        neighbor_percent = grouped.div(grouped.sum(axis=1).replace(0, np.nan), axis=0) * 100.0
        left_title = "Cumulative 0-80 μm neighborhood (%)"
    elif "X_niche_features" in adata.obsm and "niche_feature_names" in adata.uns:
        used_mode = "ring_mean_normalized"
        feats = adata.obsm["X_niche_features"]
        X_feat = feats[valid_idx].toarray() if sparse.issparse(feats) else np.asarray(feats)[valid_idx]
        feat_names = list(adata.uns["niche_feature_names"])
        upper_to_canon = {c.upper(): c for c in celltype_order}
        base_ct = [upper_to_canon.get(c.split("__")[0].strip().upper(), c.split("__")[0].strip()) for c in feat_names]
        raw_mean = pd.DataFrame(X_feat, columns=feat_names).T.groupby(base_ct).mean().T
        raw_mean = raw_mean.reindex(columns=celltype_order, fill_value=0.0)
        ring_pct = raw_mean.div(raw_mean.sum(axis=1).replace(0, np.nan), axis=0) * 100.0
        neighbor_percent = ring_pct.groupby(niche_vec, observed=True).mean()
        left_title = "Normalized 4-ring neighborhood (%)"
    else:
        used_mode = "unavailable"
        neighbor_percent = pd.DataFrame(np.nan, index=niche_order, columns=celltype_order)
        left_title = "Neighborhood data unavailable"
        print("[Step 1] 缺少 80 μm 图及环特征，仅展示中心细胞组成。")

    neighbor_percent = neighbor_percent.reindex(index=niche_order, columns=celltype_order)
    n_pal = resolve_palette(niche_order, color_store, section=niche_key)
    c_pal = resolve_palette(celltype_order, color_store, section="CELLTYPE")
    neighbor_percent.to_csv(out_path / f"Niche_Neighborhood_Percent_{niche_key}.csv")
    focal_percent.to_csv(out_path / f"Niche_Focal_Percent_{niche_key}.csv")

    with mpl.rc_context({
        "pdf.fonttype": 42, "ps.fonttype": 42,
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "axes.facecolor": "white", "figure.facecolor": "white",
    }):
        fig_w = max(6.0, len(celltype_order) * 0.75)
        fig_h = max(4.2, len(niche_order) * 0.6)
        fig, axes = plt.subplots(1, 2, figsize=(2 * fig_w, fig_h), constrained_layout=True)
        for ax, mat, title in zip(axes, [neighbor_percent, focal_percent], [left_title, "Focal center composition (%)"]):
            sns.heatmap(
                mat, ax=ax, cmap=cmap, vmin=0, vmax=100,
                annot=True, fmt=".1f", annot_kws={"size": 9, "weight": "bold"},
                linewidths=0.5, linecolor="white",
                cbar_kws={"label": "Abundance (%)", "shrink": 0.8},
            )
            ax.set_title(title, fontsize=13, fontweight="bold", pad=12)
            ax.set_xlabel("Cell type", fontsize=11, fontweight="bold")
            ax.set_ylabel(niche_key if ax == axes[0] else "", fontsize=11, fontweight="bold")
            ax.set_xticklabels(ax.get_xticklabels(), rotation=45, ha="right", fontsize=10)
            ax.set_yticklabels(ax.get_yticklabels(), rotation=0, fontsize=10)
            for tick in ax.get_xticklabels():
                tick.set_color(c_pal[tick.get_text()])
            for tick in ax.get_yticklabels():
                tick.set_color(n_pal[tick.get_text()])
        fig.suptitle(f"Niche Profile Analysis: {niche_key} ({used_mode})", fontsize=15, fontweight="bold")
        save_path = out_path / f"Niche_Dual_Heatmap_{niche_key}.pdf"
        fig.savefig(save_path, bbox_inches="tight")
        if show_plots:
            plt.show()
        plt.close(fig)
    print(f"[Step 1] 双热图已保存: {save_path}")
    return {"neighborhood_percent": neighbor_percent, "focal_percent": focal_percent}


niche_heatmaps = show_niche_cns(adata_m2, COLOR_MAPPING, niche_key=NICHE_KEY, celltype_key=CELLTYPE_KEY)


# %% 2. Niche Cell Abundance (%) Comparison + Per-Unit Barplot + CLR Sensitivity
def analyze_niche_cell_abundance(
    adata, color_store,
    sample_key=SAMPLE_KEY, group_key=GROUP_KEY, niche_key=NICHE_KEY,
    patient_key=PATIENT_KEY, tech_key=TECH_KEY, tech_filter=ABUNDANCE_TECH_FILTER,
    group_order=GROUP_ORDER, target_niches=None,
    min_cells_per_spot=MIN_CELLS_PER_SPOT_ABUND, min_replicates=MIN_REPLICATES,
    alpha_fdr=ALPHA_FDR, show_ns=SHOW_NS, max_brackets=6,
    clr_pseudocount=0.5, plot=True, show_plots=SHOW_PLOTS, output_dir=OUT_ABUND,
):
    """
    比较各临床分组的 Niche 细胞丰度占比（% of all Niche-assigned cells）：
    - 存在同患者多 spot 时自动按患者池化细胞计数后再算占比，杜绝伪重复。
    - 同步输出 CLR（中心对数比）矩阵与 CLR 组间检验表，检查结果对组成变换的敏感性。
    """
    out_path = Path(output_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    obs = _analysis_obs(adata, sample_key, group_key, niche_key, patient_key, tech_key, tech_filter, group_order)
    cohort = _cohort_mask(obs, sample_key, group_key, patient_key, tech_key, tech_filter, group_order)
    obs = obs.loc[cohort & obs[niche_key].notna()].copy()
    if obs.empty:
        raise ValueError("过滤分组与 Niche 缺失值后无有效细胞。")

    if tech_key and tech_key in obs and obs[tech_key].nunique(dropna=False) > 1:
        obs["__spot_id__"] = obs[tech_key].fillna("NA") + "__" + obs[sample_key]
    else:
        obs["__spot_id__"] = obs[sample_key]
    obs["__patient_id__"] = obs[patient_key] if patient_key else obs["__spot_id__"]
    obs = obs.dropna(subset=["__patient_id__"]).copy()

    if obs.groupby("__spot_id__", observed=True)[["__patient_id__", group_key]].nunique().gt(1).any().any():
        raise ValueError(f"同一个 {sample_key} 对应多个患者或临床分组。")

    if isinstance(adata.obs[niche_key].dtype, pd.CategoricalDtype):
        observed = set(obs[niche_key].unique())
        all_niches = list(dict.fromkeys(str(c).strip() for c in adata.obs[niche_key].cat.categories if str(c).strip() in observed))
    else:
        all_niches = sorted(obs[niche_key].unique().tolist())
    niches = all_niches if target_niches is None else [str(x).strip() for x in target_niches]
    bad = set(niches) - set(all_niches)
    if bad:
        raise ValueError(f"target_niches 含不存在类别: {sorted(bad)}")

    # Spot 级计数与 QC（分母为全部已分配 Niche 的总细胞数）
    spot_counts_all = pd.crosstab(obs["__spot_id__"], obs[niche_key]).reindex(columns=all_niches, fill_value=0)
    spot_totals = spot_counts_all.sum(axis=1)
    spot_meta = (
        obs[["__spot_id__", "__patient_id__", group_key]]
        .drop_duplicates("__spot_id__").set_index("__spot_id__").reindex(spot_counts_all.index)
    )
    spot_meta["total_niche_cells"] = spot_totals
    spot_meta["qc_pass"] = spot_totals >= int(min_cells_per_spot)
    spot_meta.reset_index().rename(columns={"__spot_id__": "spot_id", "__patient_id__": "patient_id"}).to_csv(
        out_path / "spot_niche_abundance_QC.csv", index=False
    )

    valid_spots = spot_meta.index[spot_meta["qc_pass"]]
    if len(valid_spots) == 0:
        print(f"[Step 2] 无 spot 通过 min_cells_per_spot={min_cells_per_spot}，已保存 QC，跳过丰度检验。")
        empty = pd.DataFrame()
        clr = pd.DataFrame(columns=[group_key], index=pd.Index([], name="spot_id"))
        return {
            "unit_col": "spot_id", "has_repeats": False, "group_order": [], "all_niches": [],
            "unit_counts": spot_counts_all.iloc[:0, :0], "clr_pseudocount": clr_pseudocount, "clr_zero_method": CLR_ZERO_METHOD,
            "dropped_niches": all_niches, "clr_wide": clr,
            **{key: empty.copy() for key in ("spot_wide", "patient_wide", "unit_wide", "long", "summary",
                                            "omnibus", "pairwise", "clr_omnibus", "clr_pairwise")},
        }

    spot_counts_valid = spot_counts_all.loc[valid_spots]
    # 剔除只出现在未通过 QC 的 spot 中的列，避免给全零列加伪计数。
    dropped_niches = spot_counts_valid.columns[spot_counts_valid.sum(axis=0).eq(0)].tolist()
    if dropped_niches:
        print(f"[Step 2] QC 后排除全零 Niche: {dropped_niches}")
    spot_counts_valid = spot_counts_valid.drop(columns=dropped_niches)
    all_niches = spot_counts_valid.columns.tolist()
    niches = [n for n in niches if n in all_niches]
    if not niches:
        raise ValueError("目标 Niche 在所有通过 QC 的 spot 中均为零。")
    spot_meta_valid = spot_meta.loc[valid_spots]
    spot_pct = spot_counts_valid.div(spot_counts_valid.sum(axis=1), axis=0) * 100.0
    spot_wide = spot_meta_valid[["__patient_id__", group_key, "total_niche_cells"]].join(spot_pct)
    spot_wide = spot_wide.reset_index().rename(columns={"__spot_id__": "spot_id", "__patient_id__": "patient_id"})
    spot_wide.to_csv(out_path / "spot_niche_cell_abundance_wide.csv", index=False)

    # 患者级池化
    if spot_meta_valid.groupby("__patient_id__")[group_key].nunique().gt(1).any():
        raise ValueError("同一患者属于多个临床组，不能直接做独立组检验。")
    patient_n_spots = spot_meta_valid.groupby("__patient_id__").size()
    has_repeats = bool((patient_n_spots > 1).any())

    patient_counts = spot_counts_valid.groupby(spot_meta_valid["__patient_id__"], observed=True).sum()
    patient_totals = patient_counts.sum(axis=1)
    patient_pct = patient_counts.div(patient_totals, axis=0) * 100.0
    patient_group = spot_meta_valid.groupby("__patient_id__", observed=True)[group_key].first()
    patient_wide = pd.DataFrame({
        "patient_id": patient_counts.index,
        group_key: patient_group.loc[patient_counts.index].to_numpy(),
        "n_spots": patient_n_spots.loc[patient_counts.index].to_numpy(dtype=int),
        "total_niche_cells": patient_totals.to_numpy(dtype=int),
    }).set_index("patient_id").join(patient_pct).reset_index()
    patient_wide.to_csv(out_path / "patient_niche_cell_abundance_wide.csv", index=False)

    unit_col = "patient_id" if has_repeats else "spot_id"
    unit_wide = patient_wide if has_repeats else spot_wide
    unit_counts = patient_counts if has_repeats else spot_counts_valid
    unit_counts.index.name = unit_col

    seen_groups = sorted(unit_wide[group_key].astype(str).unique().tolist())
    g_order = seen_groups if group_order is None else [str(g).strip() for g in group_order if str(g).strip() in seen_groups]
    if len(g_order) < 2:
        print(f"[Step 2] 有效分组不足 2 组，仅做描述性汇总: {g_order}")

    print(
        f"[Step 2] QC 通过 spot: {len(valid_spots)}/{len(spot_meta)} | "
        f"统计单位: {unit_col} (n={len(unit_wide)}) | 分组: {g_order}"
    )

    df_long = unit_wide.melt(
        id_vars=[unit_col, group_key, "total_niche_cells"],
        value_vars=niches, var_name="Niche", value_name="Percent",
    )
    df_long.to_csv(out_path / "unit_niche_cell_abundance_long.csv", index=False)

    # 使用所有通过 QC 且至少出现一次的 Niche。
    clr_mat = _clr_counts(unit_counts[all_niches], clr_pseudocount)
    clr_wide = pd.DataFrame(clr_mat, index=unit_counts.index, columns=all_niches)
    grp_lut = unit_wide.set_index(unit_col)[group_key]
    clr_wide.insert(0, group_key, grp_lut.loc[clr_wide.index].to_numpy())
    clr_wide_export = clr_wide.reset_index()
    clr_wide_export.to_csv(out_path / "unit_niche_CLR_matrix.csv", index=False)

    def _run_univariate(long_df, val_col):
        omni_rows, pair_rows, desc_rows = [], [], []
        test_name = ("Kruskal-Wallis" if len(g_order) > 2 else "Mann-Whitney U" if len(g_order) == 2 else "NA")
        for niche in niches:
            sub = long_df.loc[long_df["Niche"] == niche]
            vals = {g: sub.loc[sub[group_key] == g, val_col].dropna().to_numpy(dtype=float) for g in g_order}
            for g in g_order:
                v = vals[g]
                desc_rows.append({
                    "Niche": niche, "group": g, "n": len(v),
                    "median": float(np.median(v)) if len(v) else np.nan,
                    "q25": float(np.percentile(v, 25)) if len(v) else np.nan,
                    "q75": float(np.percentile(v, 75)) if len(v) else np.nan,
                    "mean": float(np.mean(v)) if len(v) else np.nan,
                })
            p_omni = np.nan
            if len(g_order) >= 2 and all(len(vals[g]) >= min_replicates for g in g_order):
                concat = np.concatenate([vals[g] for g in g_order])
                if np.allclose(concat, concat[0]):
                    p_omni = 1.0
                elif len(g_order) == 2:
                    p_omni = float(mannwhitneyu(vals[g_order[0]], vals[g_order[1]], alternative="two-sided").pvalue)
                else:
                    p_omni = float(kruskal(*(vals[g] for g in g_order)).pvalue)
            omni_rows.append({
                "Niche": niche, "unit": unit_col, "test": test_name,
                "n_by_group": "; ".join(f"{g}:{len(vals[g])}" for g in g_order),
                "p_raw": p_omni,
            })
            for g1, g2 in combinations(g_order, 2):
                x, y = vals[g1], vals[g2]
                p_pair = np.nan
                if min(len(x), len(y)) >= min_replicates:
                    p_pair = 1.0 if np.allclose(np.r_[x, y], x[0]) else float(mannwhitneyu(x, y, alternative="two-sided").pvalue)
                pair_rows.append({
                    "Niche": niche, "unit": unit_col, "group1": g1, "group2": g2,
                    "n1": len(x), "n2": len(y),
                    "median1": float(np.median(x)) if len(x) else np.nan,
                    "median2": float(np.median(y)) if len(y) else np.nan,
                    "delta_median_2_minus_1": float(np.median(y) - np.median(x)) if len(x) and len(y) else np.nan,
                    "mean1": float(np.mean(x)) if len(x) else np.nan,
                    "mean2": float(np.mean(y)) if len(y) else np.nan,
                    "delta_mean_2_minus_1": float(np.mean(y) - np.mean(x)) if len(x) and len(y) else np.nan,
                    "p_raw": p_pair,
                })
        omni_df = fdr_correct(pd.DataFrame(omni_rows))
        omni_df["significance"] = omni_df["p_adj"].map(p_to_star)
        pair_df = fdr_correct(pd.DataFrame(pair_rows, columns=[
            "Niche", "unit", "group1", "group2", "n1", "n2", "median1", "median2",
            "delta_median_2_minus_1", "mean1", "mean2", "delta_mean_2_minus_1", "p_raw",
        ]))
        pair_df["significance"] = pair_df["p_adj"].map(p_to_star)
        return omni_df, pair_df, pd.DataFrame(desc_rows)

    kw_df, pair_df, desc_df = _run_univariate(df_long, "Percent")
    kw_df.to_csv(out_path / "Niche_CellAbundance_Omnibus_FDR.csv", index=False)
    pair_df.to_csv(out_path / "Niche_CellAbundance_Pairwise_FDR.csv", index=False)
    desc_df.to_csv(out_path / "Niche_CellAbundance_GroupSummary.csv", index=False)

    clr_long = clr_wide_export.melt(id_vars=[unit_col, group_key], value_vars=niches, var_name="Niche", value_name="CLR")
    clr_omni, clr_pair, _ = _run_univariate(clr_long, "CLR")
    clr_omni.to_csv(out_path / "Niche_CellAbundance_CLR_Omnibus_FDR.csv", index=False)
    clr_pair.to_csv(out_path / "Niche_CellAbundance_CLR_Pairwise_FDR.csv", index=False)

    # 伪计数敏感性：逐个伪计数分别做 BH 校正，不按 P 值选择伪计数。
    sensitivity = []
    for pc in sorted(set(CLR_PSEUDOCOUNTS) | {float(clr_pseudocount)}):
        tmp = clr_wide_export.copy()
        tmp[all_niches] = _clr_counts(unit_counts[all_niches], pc)
        tmp_long = tmp.melt(id_vars=[unit_col, group_key], value_vars=niches, var_name="Niche", value_name="CLR")
        sens_omni, _, _ = _run_univariate(tmp_long, "CLR")
        sensitivity.append(sens_omni.assign(pseudocount=pc, zero_method=CLR_ZERO_METHOD))
    pd.concat(sensitivity, ignore_index=True).to_csv(out_path / "CLR_pseudocount_sensitivity.csv", index=False)

    # 统一从 COLOR_STORE 取色
    g_pal = resolve_palette(g_order, color_store, section="GROUP", case_insensitive=True)
    n_pal = resolve_palette(all_niches, color_store, section=niche_key.upper(), case_insensitive=True)

    if plot:
        unit_label = "Patient" if has_repeats else "Spot"
        with mpl.rc_context({
            "pdf.fonttype": 42, "ps.fonttype": 42,
            "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
            "axes.facecolor": "white", "figure.facecolor": "white", "axes.linewidth": 1.15,
        }):
            # 1) 组均值堆叠柱状图
            mean_ab = unit_wide.groupby(group_key, observed=True)[niches].mean().reindex(g_order).fillna(0.0)
            fig1, ax1 = plt.subplots(figsize=(max(4.5, len(g_order) * 1.6), 5.0))
            bottom = np.zeros(len(g_order))
            for ni in niches:
                vals = mean_ab[ni].to_numpy(dtype=float)
                ax1.bar(g_order, vals, bottom=bottom, label=ni, color=n_pal[ni], edgecolor="#253241", lw=0.75, width=0.58)
                bottom += vals
            ax1.set(ylabel="Mean Niche Cell Abundance (%)", ylim=(0, 100), title=f"Niche Cell Composition by {group_key} ({unit_label}-level)")
            ax1.spines[["top", "right"]].set_visible(False)
            ax1.legend(title=niche_key, bbox_to_anchor=(1.04, 1.0), loc="upper left", frameon=False)
            fig1.tight_layout()
            fig1.savefig(out_path / "Niche_CellAbundance_GroupMean_Barplot.pdf", bbox_inches="tight")
            if show_plots:
                plt.show()
            plt.close(fig1)

            # 2) 单样本 / 单患者堆叠柱状图（按亚型分块 + 首 Niche 排序）
            sort_niche = niches[0]
            ordered_frames, spans, cursor = [], [], 0
            for g in g_order:
                sub_u = unit_wide.loc[unit_wide[group_key] == g].sort_values(sort_niche, ascending=False)
                ordered_frames.append(sub_u)
                spans.append((g, cursor, cursor + len(sub_u)))
                cursor += len(sub_u)
            ordered_df = pd.concat(ordered_frames, ignore_index=True)

            fig_u, ax_u = plt.subplots(figsize=(max(8.5, len(ordered_df) * 0.22), 4.8))
            x_idx = np.arange(len(ordered_df))
            bot_u = np.zeros(len(ordered_df))
            for ni in niches:
                vals = ordered_df[ni].to_numpy(dtype=float)
                ax_u.bar(x_idx, vals, bottom=bot_u, width=0.88, color=n_pal[ni], label=ni, edgecolor="none")
                bot_u += vals
            for gi, (g, start, end) in enumerate(spans):
                if gi > 0:
                    ax_u.axvline(start - 0.5, color="#1F2933", lw=1.4, ls="--")
                if end > start:
                    ax_u.text((start + end - 1) / 2.0, 102.5, f"{g}\n(n={end - start})", ha="center", va="bottom", fontsize=9.5, fontweight="bold")
            ax_u.set(xlim=(-0.6, len(ordered_df) - 0.4), ylim=(0, 100), ylabel="Niche Cell Abundance (%)", xlabel=f"{unit_label}s (grouped by {group_key})")
            ax_u.set_xticks(x_idx)
            ax_u.set_xticklabels(ordered_df[unit_col].astype(str), rotation=90, fontsize=7)
            ax_u.spines[["top", "right"]].set_visible(False)
            ax_u.legend(title=niche_key, bbox_to_anchor=(1.01, 1.0), loc="upper left", frameon=False, fontsize=8.5)
            fig_u.tight_layout()
            fig_u.savefig(out_path / f"Niche_CellAbundance_Per{unit_label}_Barplot.pdf", bbox_inches="tight")
            if show_plots:
                plt.show()
            plt.close(fig_u)

            # 3) 多面板箱线图 + 散点 + FDR 显著性括号
            ncols = min(4, len(niches))
            nrows = int(np.ceil(len(niches) / ncols))
            fig2, axes = plt.subplots(nrows, ncols, figsize=(ncols * 3.9, nrows * 4.4), squeeze=False)
            for i, ni in enumerate(niches):
                ax = axes.flat[i]
                sub = df_long.loc[df_long["Niche"] == ni]
                sns.boxplot(
                    data=sub, x=group_key, y="Percent", order=g_order,
                    hue=group_key, hue_order=g_order, palette=g_pal,
                    dodge=False, legend=False, showfliers=False, width=0.5,
                    linewidth=1.15, saturation=1, ax=ax,
                )
                sns.stripplot(data=sub, x=group_key, y="Percent", order=g_order, color="#253241", size=4.0, jitter=0.18, alpha=0.82, ax=ax)
                valid_y = sub["Percent"].dropna().to_numpy(dtype=float)
                ymax = float(valid_y.max()) if len(valid_y) else 10.0
                y_offset = max(ymax * 0.09, 2.0)
                cur_y = ymax + y_offset

                ann = pair_df.loc[(pair_df["Niche"] == ni) & pair_df["p_adj"].notna()]
                ann = ann.loc[(ann["p_adj"] < alpha_fdr) | show_ns].sort_values("p_adj").head(max_brackets)
                for _, row in ann.iterrows():
                    x1, x2 = g_order.index(row["group1"]), g_order.index(row["group2"])
                    bh = y_offset * 0.25
                    ax.plot([x1, x1, x2, x2], [cur_y, cur_y + bh, cur_y + bh, cur_y], lw=1.1, c="#20262F")
                    lbl = f"{row['significance']}\nq={row['p_adj']:.2g}" if row["significance"] != "ns" else "ns"
                    ax.text((x1 + x2) / 2.0, cur_y + bh + y_offset * 0.1, lbl, ha="center", va="bottom", fontsize=8.3, color="#20262F")
                    cur_y += y_offset * 2.5

                ax.set_ylim(0, max(ymax + 2.0 * y_offset, cur_y + y_offset * 0.6))
                kw_p = kw_df.loc[kw_df["Niche"] == ni, "p_adj"].iloc[0]
                clr_p = clr_omni.loc[clr_omni["Niche"] == ni, "p_adj"].iloc[0]
                q_txt = f"FDR={kw_p:.2e}" if pd.notna(kw_p) else "FDR=NA"
                c_txt = f"CLR={clr_p:.2e}" if pd.notna(clr_p) else "CLR=NA"
                ax.set_title(f"{ni}\n{q_txt} | {c_txt}", fontsize=9.8, fontweight="bold")
                ax.plot(0.05, 1.06, marker="s", ms=7, color=n_pal[ni], transform=ax.transAxes, clip_on=False)
                ax.set(ylabel="Cell Abundance (%)" if i % ncols == 0 else "", xlabel="")
                ax.tick_params(axis="x", rotation=25)
                ax.spines[["top", "right"]].set_visible(False)

            for ax in axes.flat[len(niches):]:
                ax.set_visible(False)
            fig2.suptitle(f"Niche Cell Abundance by {group_key} ({unit_label}-level)", fontsize=14, fontweight="bold", y=1.01)
            fig2.tight_layout()
            fig2.savefig(out_path / "Niche_CellAbundance_Boxplots_FDR.pdf", bbox_inches="tight")
            if show_plots:
                plt.show()
            plt.close(fig2)

    return {
        "unit_col": unit_col, "has_repeats": has_repeats, "group_order": g_order,
        "unit_counts": unit_counts, "clr_pseudocount": clr_pseudocount, "clr_zero_method": CLR_ZERO_METHOD, "dropped_niches": dropped_niches,
        "all_niches": all_niches, "spot_wide": spot_wide, "patient_wide": patient_wide,
        "unit_wide": unit_wide, "clr_wide": clr_wide, "long": df_long,
        "summary": desc_df, "omnibus": kw_df, "pairwise": pair_df,
        "clr_omnibus": clr_omni, "clr_pairwise": clr_pair,
    }


res_abund = analyze_niche_cell_abundance(adata_m2, COLOR_MAPPING)
display(res_abund["omnibus"])
display(res_abund["clr_omnibus"])


# %% 3. Multivariate Global Niche Composition: CLR-PCA Biplot + Aitchison PERMANOVA + PERMDISP
def _permanova_euclidean(D2, group_codes, n_groups, n_perms=9999, seed=42, min_replicates=MIN_REPLICATES):
    """Monte Carlo 标签置换 PERMANOVA，D2 为 CLR 空间中的平方欧氏距离。"""
    group_codes = np.asarray(group_codes, dtype=int)
    n = len(group_codes)
    skipped = dict(n=n, n_groups=n_groups, R2=np.nan, pseudo_F=np.nan, p_perm=np.nan, n_perms=0)
    if n_groups < 2 or n <= n_groups or np.any(np.bincount(group_codes, minlength=n_groups) < min_replicates):
        return {**skipped, "status": "insufficient_groups_or_n"}

    ss_t = float(D2.sum()) / (2.0 * n)
    if not np.isfinite(ss_t) or ss_t <= 1e-15:
        return {**skipped, "status": "no_finite_variation"}

    def _ss_within(codes):
        ss_w = 0.0
        for g in range(n_groups):
            idx = np.flatnonzero(codes == g)
            ng = len(idx)
            if ng > 1:
                ss_w += float(D2[np.ix_(idx, idx)].sum()) / (2.0 * ng)
        return ss_w

    ss_w_obs = _ss_within(group_codes)
    ss_a_obs = max(ss_t - ss_w_obs, 0.0)
    r2_obs = ss_a_obs / ss_t
    if ss_w_obs <= 0:
        return {**skipped, "R2": r2_obs, "status": "zero_within_variation"}
    f_obs = (ss_a_obs / (n_groups - 1)) / (ss_w_obs / (n - n_groups))
    if n_perms < 1:
        return {**skipped, "R2": r2_obs, "pseudo_F": f_obs, "status": "no_permutations"}

    rng = np.random.default_rng(seed)
    ge_count = 0
    # 同一置换下 ss_t、n、n_groups 恒定，F_perm >= F_obs 等价于 ss_w_perm <= ss_w_obs
    tol = 1e-12 * ss_t
    for _ in range(int(n_perms)):
        perm_codes = rng.permutation(group_codes)
        if _ss_within(perm_codes) <= ss_w_obs + tol:
            ge_count += 1

    p_perm = (ge_count + 1.0) / (n_perms + 1.0)
    return {
        "n": int(n), "n_groups": int(n_groups),
        "R2": float(r2_obs), "pseudo_F": float(f_obs),
        "p_perm": float(p_perm), "n_perms": int(n_perms), "status": "ok",
    }


def _permdisp_centroid(X, codes, n_groups, n_perms=9999, seed=42, min_replicates=MIN_REPLICATES):
    """在完整 CLR 欧氏空间计算质心型 PERMDISP。每次置换重算质心、到质心的距离及单因素 F。"""
    codes = np.asarray(codes, dtype=int)
    n = len(codes)
    sizes = np.bincount(codes, minlength=n_groups)
    if not n or not X.shape[1] or not np.isfinite(X).all():
        return np.full(n, np.nan), np.nan, np.nan, "no_finite_data"
    if np.any(sizes == 0):
        return np.full(n, np.nan), np.nan, np.nan, "insufficient_groups_or_n"
    X = X - X.mean(axis=0)
    design = np.eye(n_groups)

    def _dist_and_f(labels):
        membership = design[labels].T
        centers = (membership @ X) / sizes[:, None]
        dist = np.linalg.norm(X - centers[labels], axis=1)
        if n_groups < 2 or n <= n_groups:
            return dist, np.nan
        means = (membership @ dist) / sizes
        ss_between = sizes @ ((means - dist.mean()) ** 2)
        ss_within = np.sum((dist - means[labels]) ** 2)
        # 组内距离完全相同时，置换结果区分“组均值不同”和“全部距离相等”。
        tol = (1e-14 ** 2) * float(dist @ dist)
        if ss_within <= tol:
            return dist, np.inf if ss_between > tol else 0.0
        return dist, (ss_between / (n_groups - 1)) / (ss_within / (n - n_groups))

    dist, f_obs = _dist_and_f(codes)
    if n_groups < 2 or n <= n_groups or np.any(sizes < min_replicates):
        return dist, np.nan, np.nan, "insufficient_groups_or_n"
    if not np.isfinite(f_obs) or np.ptp(dist) <= 1e-14 * max(float(np.abs(X).max()), 1.0):
        return dist, np.nan, np.nan, "zero_distance_variation"
    if n_perms < 1:
        return dist, f_obs, np.nan, "no_permutations"
    rng = np.random.default_rng(seed)
    ge_count = 0
    for _ in range(int(n_perms)):
        _, f_perm = _dist_and_f(rng.permutation(codes))
        ge_count += int(f_perm >= f_obs - 1e-12 * max(1.0, f_obs))
    return dist, f_obs, (ge_count + 1.0) / (n_perms + 1.0), "ok"


def _draw_cov_ellipse(ax, pts, color, level=0.68):
    """在二维 PCA 平面绘制数据协方差椭圆，默认覆盖水平 68%。"""
    if len(pts) < 3:
        return
    cov = np.cov(pts, rowvar=False)
    if not np.isfinite(cov).all():
        return
    eigvals, eigvecs = np.linalg.eigh(cov)
    order = eigvals.argsort()[::-1]
    eigvals, eigvecs = np.maximum(eigvals[order], 0.0), eigvecs[:, order]
    if eigvals[0] <= 1e-12:
        return
    scale = float(np.sqrt(chi2.ppf(level, df=2)))
    width = 2.0 * scale * np.sqrt(eigvals[0])
    height = 2.0 * scale * np.sqrt(eigvals[1])
    angle = float(np.degrees(np.arctan2(eigvecs[1, 0], eigvecs[0, 0])))
    mean_xy = pts.mean(axis=0)
    ell = Ellipse(
        xy=mean_xy, width=width, height=height, angle=angle,
        facecolor=color, edgecolor=color, alpha=0.16, lw=1.4, zorder=1,
    )
    ell_edge = Ellipse(
        xy=mean_xy, width=width, height=height, angle=angle,
        facecolor="none", edgecolor=color, alpha=0.85, lw=1.4, ls="--", zorder=2,
    )
    ax.add_patch(ell)
    ax.add_patch(ell_edge)


def run_niche_clr_pca_permanova(
    abund_res, color_store, group_key=GROUP_KEY, niche_key=NICHE_KEY,
    n_perms=PERMANOVA_PERMS, ellipse_level=0.68, seed=RANDOM_SEED,
    show_plots=SHOW_PLOTS, output_dir=OUT_MULTI, min_replicates=MIN_REPLICATES,
):
    """基于 Step 2 的单位级 CLR 矩阵执行 Aitchison PERMANOVA（全局+两两）、PERMDISP 及 CLR-PCA 双标图。"""
    out_path = Path(output_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    clr_wide = abund_res["clr_wide"].copy()
    niches = list(abund_res["all_niches"])
    g_order = [g for g in abund_res["group_order"] if g in set(clr_wide[group_key])]
    unit_col = abund_res["unit_col"]
    unit_label = "Patient" if abund_res["has_repeats"] else "Spot"

    X_clr = clr_wide[niches].to_numpy(dtype=float)
    groups = clr_wide[group_key].astype(str).to_numpy()
    g_to_int = {g: i for i, g in enumerate(g_order)}
    g_codes = np.array([g_to_int[g] for g in groups], dtype=int)

    # 1. 全局 Aitchison PERMANOVA
    D2 = squareform(pdist(X_clr, metric="sqeuclidean")) if len(X_clr) else np.empty((0, 0))
    test_opts = dict(n_perms=n_perms, seed=seed, min_replicates=min_replicates)
    global_res = _permanova_euclidean(D2, g_codes, len(g_order), **test_opts)
    global_res["comparison"] = "Global (" + " vs ".join(g_order) + ")"
    global_res["unit"] = unit_col
    global_res["clr_pseudocount"] = abund_res.get("clr_pseudocount", np.nan)
    global_res["clr_zero_method"] = abund_res.get("clr_zero_method", CLR_ZERO_METHOD)
    if "unit_counts" in abund_res and len(abund_res["unit_counts"]):
        global_res["median_total_cells"] = abund_res["unit_counts"].sum(axis=1).median()

    # 2. PERMDISP（组内到质心距离的离散度齐性检验）
    dist_to_centroid, disp_f, permdisp_p, disp_status = _permdisp_centroid(
        X_clr, g_codes, len(g_order), **test_opts
    )
    global_res["permdisp_F"] = disp_f
    global_res["permdisp_p"] = permdisp_p
    global_res["permdisp_test"] = "PERMDISP (centroid, label permutations)"
    global_res["permdisp_status"] = disp_status
    global_res["permdisp_n_perms"] = n_perms if disp_status == "ok" else 0

    global_df = pd.DataFrame([global_res])
    global_df.to_csv(out_path / "PERMANOVA_Aitchison_Global.csv", index=False)

    # 3. 两两 Aitchison PERMANOVA + BH-FDR
    pair_rows = []
    for g1, g2 in combinations(g_order, 2):
        sel = np.isin(groups, [g1, g2])
        sub_codes = (groups[sel] == g2).astype(int)
        sub_D2 = D2[np.ix_(sel, sel)]
        pr = _permanova_euclidean(sub_D2, sub_codes, 2, **test_opts)
        pair_rows.append({
            "group1": g1, "group2": g2, "unit": unit_col,
            "n1": int(np.sum(groups == g1)), "n2": int(np.sum(groups == g2)),
            "R2": pr["R2"], "pseudo_F": pr["pseudo_F"], "p_raw": pr["p_perm"],
            "n_perms": pr["n_perms"], "status": pr["status"],
        })
    pair_df = fdr_correct(pd.DataFrame(pair_rows, columns=[
        "group1", "group2", "unit", "n1", "n2", "R2", "pseudo_F", "p_raw", "n_perms", "status",
    ]))
    pair_df["significance"] = pair_df["p_adj"].map(p_to_star)
    pair_df.to_csv(out_path / "PERMANOVA_Aitchison_Pairwise_FDR.csv", index=False)

    # 4. CLR-PCA（仅中心化，不缩放方差）。无可用主成分时仍保留 CSV 表头。
    if len(niches) < 2 or len(X_clr) < 3 or not np.isfinite(X_clr).all() or D2.max() <= 1e-15:
        scores_df = pd.DataFrame({
            unit_col: clr_wide.index.astype(str), group_key: groups, "PC1": np.nan, "PC2": np.nan,
            "dist_to_group_centroid": dist_to_centroid,
        })
        loadings_df = pd.DataFrame(index=pd.Index(niches, name=niche_key), columns=["PC1", "PC2"])
        scores_df.to_csv(out_path / "CLR_PCA_scores.csv", index=False)
        loadings_df.to_csv(out_path / "CLR_PCA_loadings.csv")
        print("[Step 3] 样本或有效 Niche 不足、CLR 无变异或包含非有限值，跳过 PCA 绘图。")
        return {"global": global_df, "pairwise": pair_df, "scores": scores_df, "loadings": loadings_df}
    X_centered = X_clr - X_clr.mean(axis=0, keepdims=True)
    n_comp = min(len(niches), len(X_clr) - 1)
    pca = PCA(n_components=n_comp, random_state=seed)
    scores = pca.fit_transform(X_centered)
    var_pct = pca.explained_variance_ratio_ * 100.0
    loadings = pca.components_.T  # shape: (n_niches, n_comp)
    # 仅两个 Niche 等情形下，去除零方差方向的数值噪声与任意载荷。
    scores[:, var_pct < 1e-12] = 0.0
    loadings[:, var_pct < 1e-12] = 0.0

    scores_df = pd.DataFrame({
        unit_col: clr_wide.index.astype(str),
        group_key: groups,
        "PC1": scores[:, 0],
        "PC2": scores[:, 1] if n_comp >= 2 else 0.0,
        "dist_to_group_centroid": dist_to_centroid,
    })
    scores_df.to_csv(out_path / "CLR_PCA_scores.csv", index=False)
    loadings_df = pd.DataFrame(
        loadings[:, :min(4, n_comp)],
        index=niches,
        columns=[f"PC{i + 1}" for i in range(min(4, n_comp))],
    )
    loadings_df.index.name = niche_key
    loadings_df.to_csv(out_path / "CLR_PCA_loadings.csv")

    # 5. 双面板图：左 = CLR-PCA + 数据椭圆 + 载荷箭头，右 = 组内离散度
    g_pal = resolve_palette(g_order, color_store, section="GROUP", case_insensitive=True)
    n_pal = resolve_palette(niches, color_store, section=niche_key.upper())
    with mpl.rc_context({
        "pdf.fonttype": 42, "ps.fonttype": 42,
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "axes.facecolor": "white", "figure.facecolor": "white", "axes.linewidth": 1.15,
    }):
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 5.4), gridspec_kw={"width_ratios": [1.55, 1.0]})

        # 左图：CLR-PCA Biplot
        ax1.axhline(0, color="#CBD2D9", lw=0.9, ls=":", zorder=0)
        ax1.axvline(0, color="#CBD2D9", lw=0.9, ls=":", zorder=0)
        for g in g_order:
            m = groups == g
            pts = scores[m, :2]
            _draw_cov_ellipse(ax1, pts, g_pal[g], level=ellipse_level)
            ax1.scatter(
                pts[:, 0], pts[:, 1], s=58, c=g_pal[g],
                edgecolors="#253241", linewidths=0.75,
                label=f"{g} (n={m.sum()})", zorder=3,
            )
            # 组质心菱形标记
            cen = pts.mean(axis=0)
            ax1.scatter(
                cen[0], cen[1], s=135, marker="D", c=g_pal[g],
                edgecolors="#1F2933", linewidths=1.2, zorder=5,
            )

        # 叠加 Niche 载荷箭头，按坐标范围统一缩放
        if n_comp >= 2:
            score_radius = float(np.percentile(np.linalg.norm(scores[:, :2], axis=1), 90))
            load_norm = np.linalg.norm(loadings[:, :2], axis=1)
            arrow_scale = (0.68 * score_radius) / max(float(load_norm.max()), 1e-6)
            # PC2 方差很小时，按两个坐标轴的可用范围共同约束箭头，避免标签越界。
            for lim, extent in zip((ax1.get_xlim(), ax1.get_ylim()), np.abs(loadings[:, :2]).max(axis=0)):
                if extent > 1e-12:
                    arrow_scale = min(arrow_scale, 0.78 * min(-lim[0], lim[1]) / extent)
            for ni, vec in zip(niches, loadings[:, :2]):
                dx, dy = vec[0] * arrow_scale, vec[1] * arrow_scale
                ax1.annotate(
                    "", xy=(dx, dy), xytext=(0, 0),
                    arrowprops={"arrowstyle": "->", "color": n_pal[ni], "lw": 1.5},
                    zorder=4,
                )
                ax1.text(
                    dx * 1.10, dy * 1.10, ni,
                    fontsize=8.3, fontweight="bold", color="#2D3748",
                    ha="center", va="center", zorder=6,
                )

        perm_txt = (f"R² = {global_res['R2']:.3f}, F = {global_res['pseudo_F']:.2f}, "
                    f"P = {global_res['p_perm']:.4g}") if pd.notna(global_res['p_perm']) else "P = NA"
        disp_txt = f"PERMDISP P = {permdisp_p:.3g}" if pd.notna(permdisp_p) else "PERMDISP P = NA"
        stat_box = (
            f"Aitchison PERMANOVA ({unit_label}-level)\n"
            f"{perm_txt}\n{disp_txt} | Ellipses: {int(ellipse_level * 100)}%"
        )
        ax1.text(
            0.03, 0.97, stat_box, transform=ax1.transAxes, va="top", ha="left", fontsize=8.6,
            color="#1F2933",
            bbox={"boxstyle": "round,pad=0.35", "facecolor": "white", "edgecolor": "#CBD2D9", "alpha": 0.92},
        )
        pc2_pct = var_pct[1] if n_comp >= 2 else 0.0
        ax1.set(
            xlabel=f"PC1 ({var_pct[0]:.1f}% var, CLR)",
            ylabel=f"PC2 ({pc2_pct:.1f}% var, CLR)",
            title=f"Global Niche Architecture (CLR-PCA Biplot, {niche_key})",
        )
        ax1.spines[["top", "right"]].set_visible(False)
        ax1.legend(title=group_key, frameon=False, loc="lower right", fontsize=8.8)

        # 右图：PERMDISP（各亚型微环境异质性 / 到质心距离）
        sns.boxplot(
            data=scores_df, x=group_key, y="dist_to_group_centroid", order=g_order,
            hue=group_key, hue_order=g_order, palette=g_pal,
            dodge=False, legend=False, showfliers=False, width=0.5,
            linewidth=1.15, saturation=1, ax=ax2,
        )
        sns.stripplot(
            data=scores_df, x=group_key, y="dist_to_group_centroid", order=g_order,
            color="#253241", size=4.2, jitter=0.16, alpha=0.82, ax=ax2,
        )
        ax2.set(
            xlabel="", ylabel="Aitchison distance to group centroid",
            title=f"Within-group Niche Dispersion\n{disp_txt}",
        )
        ax2.tick_params(axis="x", rotation=20)
        ax2.spines[["top", "right"]].set_visible(False)

        fig.tight_layout()
        pdf_path = out_path / f"CLR_PCA_PERMANOVA_{niche_key}.pdf"
        fig.savefig(pdf_path, bbox_inches="tight")
        if show_plots:
            plt.show()
        plt.close(fig)

    print(f"[Step 3] Aitchison PERMANOVA: {perm_txt} | {disp_txt}")
    return {"global": global_df, "pairwise": pair_df, "scores": scores_df, "loadings": loadings_df}


res_multi = run_niche_clr_pca_permanova(res_abund, COLOR_STORE)
display(res_multi["global"])
display(res_multi["pairwise"])

# 附表沿用同一套置换标签和样本，单独记录伪计数对全局 PERMANOVA 的影响。
_sensitivity_rows = []
_codes = pd.Categorical(res_abund["clr_wide"][GROUP_KEY], categories=res_abund["group_order"]).codes
for _pc in sorted(set(CLR_PSEUDOCOUNTS) | {float(res_abund["clr_pseudocount"])}):
    if _pc == res_abund["clr_pseudocount"]:
        _test = res_multi["global"].iloc[0].to_dict()
    else:
        _mat = _clr_counts(res_abund["unit_counts"], _pc)
        _test = _permanova_euclidean(squareform(pdist(_mat, "sqeuclidean")), _codes,
                                     len(res_abund["group_order"]), PERMANOVA_PERMS, RANDOM_SEED)
    _sensitivity_rows.append({"pseudocount": _pc, "zero_method": CLR_ZERO_METHOD, **{k: _test[k] for k in
                              ("n", "n_groups", "R2", "pseudo_F", "p_perm", "n_perms", "status")}})
pd.DataFrame(_sensitivity_rows).to_csv(OUT_MULTI / "PERMANOVA_pseudocount_sensitivity.csv", index=False)


def _tme_keys(labels):
    if isinstance(labels, str):
        labels = [labels]
    return {str(x).strip().casefold() for x in labels if str(x).strip()}


def _tme_settings():
    pos = _tme_keys(TUMOR_CELL_LABELS)
    unknown = _tme_keys(TME_UNCERTAIN)
    if not pos or pos & unknown or not 0 < TME_MIN_LABEL_COVERAGE <= 1:
        raise ValueError("请检查恶性细胞标签、待排除的未知标签及最小标注覆盖率。")
    if TME_MIN_CELLS < 1 or TME_MIN_AREA_MM2 <= 0:
        raise ValueError("TME 的最小细胞数与面积须为正。")
    labels = {n.casefold(): n for n in NICHES}
    if len(labels) != len(NICHES):
        raise ValueError("两个 Niche 名仅大小写不同，请先统一名称。")
    wanted = _tme_keys(TUMOR_NICHES)
    tumor = [n for n in NICHES if n.casefold() in wanted]
    keep = (set(labels) - wanted - unknown) if TME_NICHES is None else _tme_keys(TME_NICHES)
    if keep & wanted or keep - set(labels):
        raise ValueError("TME_NICHES 与 TUMOR_NICHES 重叠或含未知标签，请核对。")
    tme = [n for n in NICHES if n.casefold() in keep]
    if wanted - set(labels):
        print("[TME] 本数据未出现以下肿瘤主导型 CN，请核对命名", sorted(wanted - set(labels)))
    if not tumor and TME_NICHES is None:
        tme = []
        print("[TME] 无匹配的肿瘤主导型 CN，不自动使用全体 CN 代替 TME。")
    roles = ["tumor_dominant" if n in tumor else "TME" if n in tme else "excluded" for n in NICHES]
    pd.DataFrame({"niche": NICHES, "set": roles}).to_csv(OUT_TME / "niche_definition.csv", index=False)
    print("[TME] 恶性细胞", CELLTYPE_KEY, list(TUMOR_CELL_LABELS), "| 肿瘤主导型", tumor, "| TME", tme)
    return tumor, tme


def _tme_cell_flags(ct):
    key = ct.astype("string").str.strip().str.casefold().fillna("")
    tumor = key.isin(_tme_keys(TUMOR_CELL_LABELS))
    known = key.ne("") & ~key.isin(_tme_keys(TME_UNCERTAIN))
    return tumor.to_numpy(bool), (known & ~tumor).to_numpy(bool)


def _tme_purity(frame, key, directory, stem):
    """用合格取芯的全部细胞作分母，另列排除未判定细胞后的比例供核对。"""
    pos, neg = _tme_cell_flags(frame["celltype"])
    d = frame[[key, "group"]].copy()
    d["n_tumor"], d["n_non_tumor"] = pos.astype(int), neg.astype(int)
    if d.groupby(key)["group"].nunique().gt(1).any():
        raise ValueError("一个独立单位属于多个分组，请检查样本信息。")
    a = d.groupby(key, sort=False).agg(group=("group", "first"), n_all=("group", "size"),
                                    n_tumor=("n_tumor", "sum"), n_non_tumor=("n_non_tumor", "sum"))
    known = a.n_tumor + a.n_non_tumor
    a["n_unknown"] = a.n_all - known
    a["label_coverage"] = known / a.n_all
    a["purity_all_raw"] = a.n_tumor / a.n_all
    a["purity_labeled_only"] = a.n_tumor / known.where(known > 0)
    a["status"] = np.where(a.label_coverage >= TME_MIN_LABEL_COVERAGE, "ok", "low_label_coverage")
    if not pos.any():
        a["status"] = "no_matching_tumor_label_in_cohort"
        if len(a):
            print(f"[{stem}] 未发现 {TUMOR_CELL_LABELS}。请核对 {CELLTYPE_KEY}，暂停依赖该标注的推断。")
    a["purity"] = a.purity_all_raw.where(a.status.eq("ok"))
    a.to_csv(directory / f"{stem}_QC.csv")
    return a


def _tme_tests(tbl, groups):
    """对各单位百分比做独立样本检验。同一特征的 Ro/e 是固定比例缩放，不重复检验。"""
    omnibus, pairs = [], []
    for name, sub in tbl.groupby("feature", observed=True, sort=False):
        x = {g: sub.loc[sub.group.eq(g), "percent"].dropna().to_numpy(float) for g in groups}
        def compare(gs):
            arrays = [x[g] for g in gs]
            if len(arrays) < 2 or min(map(len, arrays)) < MIN_REPLICATES:
                return np.nan
            if np.ptp(np.concatenate(arrays)) == 0:
                return 1.
            if len(arrays) == 2:
                return float(mannwhitneyu(*arrays, alternative="two-sided").pvalue)
            return float(kruskal(*arrays).pvalue)
        omnibus.append(dict(feature=name, n_by_group=" | ".join(f"{g}={len(x[g])}" for g in groups),
                             p_raw=compare(groups)))
        for g, h in combinations(groups, 2):
            v, w = x[g], x[h]
            delta = np.median(w) - np.median(v) if len(v) and len(w) else np.nan
            pairs.append(dict(feature=name, group1=g, group2=h, n1=len(v), n2=len(w),
                              delta_median_pp=delta, p_raw=compare([g, h])))
    out = []
    for arr, cols in [(omnibus, ["feature", "n_by_group", "p_raw"]),
                      (pairs, ["feature", "group1", "group2", "n1", "n2", "delta_median_pp", "p_raw"])]:
        z = fdr_correct(pd.DataFrame(arr, columns=cols))
        z["significance"] = z.p_adj.map(p_to_star)
        out.append(z)
    return out


def _tme_report(wide, group, denom, status, groups, folder, stem, title, section, measure="cells"):
    """每行一个患者或独立取芯。按质控合格单位的合计数求参照，推断按单位进行。"""
    w = wide.reindex(group.index).fillna(0).astype(float)
    den = denom.reindex(group.index).astype(float)
    reasons = status.reindex(group.index).fillna("missing_data").astype(str).copy()
    reasons.loc[reasons.eq("ok") & ~(den > 0)] = "zero_denominator"
    valid = reasons.eq("ok")
    qc = pd.DataFrame({"group": group, "denominator": den, "status": reasons})
    qc.index.name = "unit_id"
    qc.to_csv(folder / f"{stem}_denominators.csv")
    print(f"[{stem}] 有效单位 {int(valid.sum())}/{len(qc)}，特征 {len(w.columns)}")
    if not w.empty and section != "PURITY" and not np.allclose(w.sum(axis=1), den, atol=1e-10):
        raise ValueError(f"{stem} 分子合计与分母不一致。")
    if w.empty:
        empty = pd.DataFrame(columns=["unit_id","group","feature","observed","denominator","status",
                                      "percent","ref_fraction","expected","roe","log2_roe","measure","omnibus_fdr"])
        empty.to_csv(folder / f"{stem}_units.csv", index=False)
        return empty
    w.index.name = "unit_id"
    t = w.reset_index().melt(id_vars="unit_id", var_name="feature", value_name="observed").join(qc, on="unit_id")
    base = t.denominator.where(t.status.eq("ok"))
    t["percent"] = (100 * t.observed / base).clip(0, 100)
    t["measure"] = measure
    t["ref_fraction"] = np.nan
    if valid.any() and section != "PURITY":
        freq = w.loc[valid].sum() / den.loc[valid].sum()
        t["ref_fraction"] = t.feature.map(freq)
    t["expected"] = base * t.ref_fraction
    t["roe"] = t.observed / t.expected.where(t.expected > 0)
    with np.errstate(divide="ignore"):
        t["log2_roe"] = np.log2(t.roe)
    s = t.loc[t.status.eq("ok")].groupby(["feature", "group"], sort=False, observed=True).agg(
        n=("unit_id","size"), median_percent=("percent","median"), mean_percent=("percent","mean"),
        median_roe=("roe","median"), observed_sum=("observed","sum"), denominator_sum=("denominator","sum"),
        expected_sum=("expected","sum")).reset_index()
    s["pooled_roe"] = s.observed_sum / s.expected_sum.where(s.expected_sum > 0)
    s["pooled_percent"] = 100 * s.observed_sum / s.denominator_sum
    s.to_csv(folder / f"{stem}_group_summary.csv", index=False)
    omnibus, pairwise = _tme_tests(t, groups)
    omnibus.to_csv(folder / f"{stem}_omnibus_FDR.csv", index=False)
    pairwise.to_csv(folder / f"{stem}_pairwise_FDR.csv", index=False)
    t["omnibus_fdr"] = t.feature.map(omnibus.set_index("feature").p_adj)
    t.to_csv(folder / f"{stem}_units.csv", index=False)
    _tme_plot_composition(t, groups, title, section, folder, stem)
    return t


# 新增图使用同一套分类配色，连续色阶只表达富集方向与大小。
from matplotlib.backends.backend_pdf import PdfPages
from textwrap import fill as _tme_wrap


def _tme_save_page(pdf, fig):
    pdf.savefig(fig, dpi=240, bbox_inches="tight", pad_inches=0.16)
    if SHOW_PLOTS:
        plt.show()
    plt.close(fig)


def _tme_plot_composition(long, groups, title, section, folder, stem):
    """每个点为一个有效统计单位。先求 Ro/e 中位数，再对中位数取对数着色。"""
    groups = list(groups)
    if long.empty or not groups or not long["percent"].notna().any():
        return
    features = long["feature"].drop_duplicates().tolist()
    gp = resolve_palette(groups, COLOR_STORE, section="GROUP")
    fp = resolve_palette(features, COLOR_STORE, section=section)
    rng = np.random.default_rng(42)
    folder.mkdir(exist_ok=True, parents=True)
    style = {"pdf.fonttype": 42, "font.size": 9, "text.color": "#21334A", "axes.titlecolor": "#21334A"}
    with mpl.rc_context(style), PdfPages(folder / f"{stem}_percent.pdf") as pdf:
        for start in range(0, len(features), 9):
            page = features[start:start + 9]
            nc = min(3, len(page))
            nr = (len(page) + nc - 1) // nc
            w = max(4.2, 0.92 * len(groups))
            fig, axes = plt.subplots(nr, nc, squeeze=False, figsize=(max(6.4, w * nc), 3.25 * nr + .6),
                                     constrained_layout=True)
            fig.suptitle(_tme_wrap(title, int(fig.get_figwidth() * 8)), weight="bold", size=13)
            for ax, feature in zip(axes.flat, page):
                part = long.loc[long.feature.eq(feature)]
                labels = []
                for i, g in enumerate(groups):
                    y = part.loc[part.group.eq(g), "percent"].dropna().to_numpy(float)
                    labels.append(_tme_wrap(str(g), 12) + f"\nn={len(y)}")
                    if not len(y):
                        continue
                    ax.boxplot(y, positions=[i], widths=.54, manage_ticks=False, showfliers=False,
                               patch_artist=True, boxprops={"facecolor": gp[g], "edgecolor": gp[g]},
                               medianprops={"color": "#122033", "linewidth": 1.5})
                    ax.scatter(i + rng.uniform(-.16, .16, len(y)), y, s=13, color="#172A3B",
                               edgecolors="white", linewidths=.35, alpha=.85, zorder=4, rasterized=True)
                ax.set_xticks(range(len(groups)), labels)
                ax.set(xlim=(-.57, len(groups) - .43), ylabel="Percent (%)", axisbelow=True)
                q = part["omnibus_fdr"].iloc[0]
                fdr = f"Overall FDR = {q:.3g}" if pd.notna(q) else "Overall FDR = NA"
                ax.set_title(_tme_wrap(str(feature), 35) + "\n" + fdr, fontsize=10, weight="bold", pad=9)
                ax.grid(axis="y", color="#E7ECF0")
                ax.spines[["top", "right"]].set_visible(False)
                if section != "PURITY":
                    ax.spines["top"].set(visible=True, color=fp[feature], linewidth=2.8)
                if not part.percent.notna().any():
                    ax.text(.5, .5, "No eligible units", ha="center", transform=ax.transAxes)
            for ax in axes.flat[len(page):]:
                ax.remove()
            _tme_save_page(pdf, fig)
    if section == "PURITY" or not long["roe"].notna().any():
        return

    med = long.groupby(["feature", "group"], observed=True)["roe"].median().unstack()
    med = med.reindex(index=features, columns=groups)
    nums = long.dropna(subset=["percent"]).groupby("group", observed=True)["unit_id"].nunique()
    with mpl.rc_context(style), PdfPages(folder / f"{stem}_roe.pdf") as pdf:
        for start in range(0, len(features), 20):
            names = features[start:start + 20]
            v = med.loc[names].to_numpy(dtype=float, na_value=np.nan)
            # 0 的对数是负无穷，在色标下界显示。缺失值单独留灰，不做伪计数替换。
            z = np.log2(np.where(v > 0, v, 1.0))
            z[v == 0], z[~np.isfinite(v)] = -2, np.nan
            fig, ax = plt.subplots(figsize=(max(7, 3.6 + 1.33 * len(groups)), 2.3 + .5 * len(names)),
                                   constrained_layout=True)
            image = ax.imshow(z, aspect="auto", cmap=mpl.colormaps["RdBu_r"].with_extremes(bad="#ECEFF2"),
                              interpolation="nearest", vmin=-2, vmax=2)
            cb = fig.colorbar(image, ax=ax, shrink=.84, ticks=range(-2, 3), extend="both")
            cb.set_label("log₂(median Ro/e)")
            ax.set_title(_tme_wrap(title, 52) + "\nMedian Ro/e by group", weight="bold", pad=12)
            ax.set_xticks(range(len(groups)), [_tme_wrap(str(g), 15) + f"\nn={nums.get(g, 0)}" for g in groups])
            ax.set_yticks(range(len(names)), [_tme_wrap(str(f), 30) for f in names])
            ax.tick_params(length=0, pad=6)
            ax.spines[:].set_visible(False)
            for i, name in enumerate(names):
                ax.plot(-.5, i, marker="s", ms=6, color=fp[name], clip_on=False)
            for j, tick in enumerate(ax.get_xticklabels()):
                tick.set(color=gp[groups[j]], weight="bold")
            for (i, j), value in np.ndenumerate(v):
                label = f"{value:.3g}×" if np.isfinite(value) else "NA"
                ax.text(j, i, label, ha="center", va="center", color="white" if abs(z[i, j]) > 1.2 else "#172A3B")
            _tme_save_page(pdf, fig)


def _tme_plot_effects(results, groups, folder):
    """每页一组对，点和线表示回归效应与置信区间。未通过质控的模型不画点。"""
    if results.empty:
        return
    ok = results.loc[results.status.eq("ok")].dropna(subset=["effect", "ci_low", "ci_high"])
    numbers = ok[["effect", "ci_low", "ci_high"]].to_numpy(float)
    ok = ok.loc[np.isfinite(numbers).all(axis=1) & (~ok.kind.eq("count") | (numbers > 0).all(axis=1))]
    if ok.empty:
        return
    gp = resolve_palette(groups, COLOR_STORE, section="GROUP")
    folder.mkdir(exist_ok=True, parents=True)
    with mpl.rc_context({"pdf.fonttype": 42, "font.size": 9}), PdfPages(folder / "Purity_model_effects.pdf") as pdf:
        for (fam, g1, g2, kind), d in ok.groupby(["family", "group1", "group2", "kind"], sort=False, observed=True):
            features = d.feature.drop_duplicates().tolist()
            ratio = kind == "count"
            for start in range(0, len(features), 18):
                names = features[start:start + 18]
                fig, ax = plt.subplots(figsize=(9, 2.7 + .54 * len(names)), constrained_layout=True)
                if ratio:
                    ax.set_xscale("log")
                ax.axvline(1 if ratio else 0, color="#374A5F", ls="--", lw=1, zorder=1)
                for j in range(0, len(names), 2):
                    ax.axhspan(j - .5, j + .5, color="#F4F7F9", zorder=0)
                for mode, offset, color, symbol in [("unadjusted", -.15, "#738398", "o"),
                                                    ("adjusted", .15, gp[g2], "D")]:
                    rows = d.loc[d.model.eq(mode) & d.feature.isin(names)]
                    if rows.empty:
                        continue
                    ys = [names.index(f) + offset for f in rows.feature]
                    ax.hlines(ys, rows.ci_low, rows.ci_high, color=color, lw=1.6)
                    ax.scatter(rows.effect, ys, marker=symbol, color=color, edgecolors="#374A5F", linewidths=.45,
                               s=30, label=mode.capitalize(), zorder=3)
                    for y, row in zip(ys, rows.itertuples()):
                        if pd.notna(row.p_adj) and row.p_adj < .05:
                            ax.annotate("*", (row.effect, y), xytext=(5, 1), textcoords="offset points", weight="bold")
                # 对数坐标下线段的自动取界可能漏掉 CI 端点，按该页全区间单独取界。
                block = d.loc[d.feature.isin(names)]
                limits = np.array([block.ci_low.min(), block.ci_high.max(), 1 if ratio else 0], dtype=float)
                vals = np.log(limits) if ratio else limits
                pad = max(.06 * np.ptp(vals), .01)
                bounds = np.array([vals.min() - pad, vals.max() + pad])
                ax.set_xlim(np.exp(np.clip(bounds, -700, 700)) if ratio else bounds)
                if ratio and np.ptp(vals) < 5.5:
                    if np.ptp(vals) < 1.6:
                        ax.xaxis.set_major_locator(mpl.ticker.MaxNLocator(nbins=6))
                    else:
                        ax.xaxis.set_major_locator(mpl.ticker.LogLocator(subs=[1., 2., 5.], numticks=20))
                    ax.xaxis.set_major_formatter(mpl.ticker.StrMethodFormatter("{x:g}"))
                    ax.xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
                ax.set_yticks(range(len(names)), [_tme_wrap(str(f), 32) for f in names])
                ax.set_ylim(len(names) - .5, -.5)
                ax.spines[["top", "right", "left"]].set_visible(False)
                ax.tick_params(axis="y", length=0)
                scale = "Incidence rate ratio (log scale)" if ratio else "Difference (percentage points)"
                ax.set_xlabel(f"{scale}    ·    95% CI    ·    * BH-FDR < 0.05", labelpad=9)
                ax.legend(loc="lower left", bbox_to_anchor=(0, 1), ncol=2, frameon=False)
                fig.suptitle(_tme_wrap(f"{str(fam).replace('_', ' ')}    |    {g2} vs {g1}", 76), weight="bold")
                _tme_save_page(pdf, fig)

# %% 3b. 肿瘤纯度。按 Step 2 的有效取芯纳入，纯度分母也包括其中未分配 CN 的细胞。
_tumor_cn, _tme_cn = _tme_settings()
_tme_unit = res_abund["unit_col"]
_tme_groups = list(res_abund["group_order"])


def _tme_prepare_abundance():
    empty = pd.DataFrame(columns=["spot_id", "unit_id", "group", "celltype", "niche"])
    if res_abund["unit_counts"].empty:
        cells = empty
    else:
        m = _analysis_obs(adata_m2, SAMPLE_KEY, GROUP_KEY, NICHE_KEY, PATIENT_KEY,
                          TECH_KEY, ABUNDANCE_TECH_FILTER, GROUP_ORDER)
        mask = _cohort_mask(m, SAMPLE_KEY, GROUP_KEY, PATIENT_KEY, TECH_KEY, ABUNDANCE_TECH_FILTER, GROUP_ORDER)
        spots = m[SAMPLE_KEY]
        # 完全复用第 2 节的样本命名。即便两平台有重名取芯，也不让零注释的其他平台混入。
        if TECH_KEY in m:
            tech = m.loc[mask & m[NICHE_KEY].notna(), TECH_KEY].fillna("NA").unique()
            if len(tech) > 1:
                spots = m[TECH_KEY].fillna("NA") + "__" + spots
            elif len(tech):
                mask &= m[TECH_KEY].fillna("NA").eq(tech[0])
        selected = res_abund["spot_wide"]["spot_id"]
        idx = np.flatnonzero((mask & spots.isin(selected)).to_numpy(bool))
        ctype = canonicalize_labels(adata_m2.obs[CELLTYPE_KEY].iloc[idx], COLOR_STORE)
        units = m[PATIENT_KEY] if _tme_unit == "patient_id" else spots
        cells = pd.DataFrame(dict(spot_id=spots.iloc[idx].to_numpy(), unit_id=units.iloc[idx].to_numpy(),
                                  group=m[GROUP_KEY].iloc[idx].to_numpy(), celltype=ctype.to_numpy(),
                                  niche=m[NICHE_KEY].iloc[idx].to_numpy()))
    _tme_purity(cells, "spot_id", OUT_3B, "spot_purity")
    pu = _tme_purity(cells, "unit_id", OUT_3B, "unit_purity")
    tumor, non = _tme_cell_flags(cells.celltype)
    counts = pd.DataFrame({"label": cells.celltype.fillna("<missing>"),
                           "role": np.select([tumor, non], ["tumor", "non_tumor"], default="excluded")})
    counts.value_counts().rename("n_cells").reset_index().to_csv(OUT_3B / "label_audit.csv", index=False)
    def counts_of(what):
        v = cells.loc[non, ["unit_id", what]].dropna()
        return pd.crosstab(v.unit_id, v[what]).reindex(index=pu.index, fill_value=0)
    return pu, counts_of("celltype"), counts_of("niche").reindex(columns=res_abund["all_niches"], fill_value=0)


purity_3b, _tme_ct_counts, _tme_noncn_counts = _tme_prepare_abundance()
_tme_tumor_names = [TUMOR_CELL_LABELS] if isinstance(TUMOR_CELL_LABELS, str) else list(TUMOR_CELL_LABELS)
res_3b = _tme_report(purity_3b[["n_tumor"]].rename(columns={"n_tumor": " + ".join(sorted(_tme_tumor_names)) + " / all cells"}),
                     purity_3b.group, purity_3b.n_all, purity_3b.status, _tme_groups,
                     OUT_3B, "Tumor_purity", "Tumor cell fraction in eligible cores", "PURITY")
print(f"[3b] 细胞分析单位 {_tme_unit}，质控结果")
display(purity_3b.groupby(["group", "status"]).size().rename("n_units").reset_index())


# %% 3c. 全部已分配 Niche 的 Ro/e。完全复用 Step 2 的原始计数，零观测保留为零。
_tme_all_counts = res_abund["unit_counts"].copy()
_tme_all_counts.index.name = "unit_id"
if set(_tme_all_counts.index) != set(purity_3b.index):
    raise ValueError("3b 与 Step 2 的统计单位不一致，请重新依次运行。")
res_3c = _tme_report(_tme_all_counts, purity_3b.group, _tme_all_counts.sum(axis=1),
                     pd.Series("ok", index=purity_3b.index), _tme_groups, OUT_3C, "All_niches",
                     "All niches among cells with a niche assignment", NICHE_KEY.upper())


# %% 3d. 三个问题分别归一化。未分配 CN 的细胞仍可用于第一项的细胞类型分析。
def _tme_restricted_counts(wide, stem, title, section, require_labels=True):
    den = wide.sum(axis=1)
    reasons = purity_3b.status.copy() if require_labels else pd.Series("ok", index=purity_3b.index)
    reasons.loc[reasons.eq("ok") & (den < TME_MIN_CELLS)] = "too_few_cells"
    if len(wide.columns) == 0:
        reasons[:] = "no_eligible_features"
    return _tme_report(wide, purity_3b.group, den, reasons, _tme_groups, OUT_3D, stem, title, section)


# A. 排除 Epithelial 和不明确标签，保留所有空间位置，包括肿瘤主导型 Niche 内的非肿瘤细胞。
res_3d_celltype = _tme_restricted_counts(
    _tme_ct_counts, "Non_tumor_celltypes", "Cell types among classified non-tumor cells", "CELLTYPE")
# B. 这些非肿瘤细胞在所有已分配 CN 中的分布。
res_3d_non_tumor_niche = _tme_restricted_counts(
    _tme_noncn_counts, "Non_tumor_by_niche", "Niche distribution of assigned non-tumor cells", NICHE_KEY.upper())
# C. 以保留 CN 的全部细胞为分母。此项与 7b 的面积分析使用完全相同的 CN 集合。
res_3d_tme_niche = _tme_restricted_counts(
    _tme_all_counts.reindex(columns=_tme_cn, fill_value=0), "TME_niches",
    "All cells within the selected TME niches", NICHE_KEY.upper(), require_labels=False)


# %% 4. Xenium TMA Cell-Supported Area Estimation (Delaunay Mesh + Sensitivity QC)
def _cell_support_geometry(coords_um, bin_um=10.0, return_bins=False):
    p = np.asarray(coords_um, dtype=np.float64)
    p = p[np.isfinite(p).all(axis=1)]
    if len(p) < 3:
        raise ValueError("Less than 3 finite cell positions")
    ij = np.floor((p - p.min(axis=0)) / bin_um).astype(np.int64)
    _, inv = np.unique(ij, axis=0, return_inverse=True)
    inv = inv.reshape(-1)
    n = np.bincount(inv)
    q = np.column_stack((
        np.bincount(inv, weights=p[:, 0]) / n,
        np.bincount(inv, weights=p[:, 1]) / n,
    ))
    if len(q) < 3:
        raise ValueError("Too few unique spatial bins")
    triangles = Delaunay(q).simplices
    v = q[triangles]
    e01 = np.sum((v[:, 0] - v[:, 1]) ** 2, axis=1)
    e12 = np.sum((v[:, 1] - v[:, 2]) ** 2, axis=1)
    e20 = np.sum((v[:, 2] - v[:, 0]) ** 2, axis=1)
    longest_edge2 = np.maximum.reduce([e01, e12, e20])
    t_area = np.abs(
        (v[:, 1, 0] - v[:, 0, 0]) * (v[:, 2, 1] - v[:, 0, 1])
        - (v[:, 1, 1] - v[:, 0, 1]) * (v[:, 2, 0] - v[:, 0, 0])
    ) / 2.0
    if return_bins:
        return q, triangles, t_area, longest_edge2, inv
    return q, triangles, t_area, longest_edge2


def _components_of_triangles(n_points, triangles, areas, min_component_area_mm2=0.01):
    if len(triangles) == 0:
        return 0, 0.0
    edges = np.concatenate((triangles[:, [0, 1]], triangles[:, [1, 2]], triangles[:, [0, 2]]))
    rows = np.r_[edges[:, 0], edges[:, 1]]
    cols = np.r_[edges[:, 1], edges[:, 0]]
    graph = sparse.csr_matrix((np.ones(len(rows), dtype=np.uint8), (rows, cols)), shape=(n_points, n_points))
    n_comps, labels = connected_components(graph, directed=False)
    comp_area = np.bincount(labels[triangles[:, 0]], weights=areas, minlength=n_comps) / 1e6
    substantive = comp_area[comp_area >= min_component_area_mm2]
    return int(len(substantive)), (float(comp_area.max() / comp_area.sum()) if comp_area.sum() else 0.0)


def estimate_tma_areas_from_cells(
    adata, sample_key=SAMPLE_KEY, xy_key="spatial_um",
    tech_key=TECH_KEY, xenium_only=True, bin_um=BIN_UM,
    edge_thresholds_um=EDGE_THRESHOLDS_UM, selected_edge_um=EDGE_UM,
    min_cells=MIN_SPOT_CELLS_AREA, max_plots=1000, out_dir=OUT_AREA,
    attach_to_obs=True, min_component_area_mm2=0.01,
):
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    if sample_key not in adata.obs or xy_key not in adata.obsm:
        raise KeyError(f"缺少 obs[{sample_key!r}] 或 obsm[{xy_key!r}]")
    xy = np.asarray(adata.obsm[xy_key], dtype=np.float64)[:, :2]
    if bin_um <= 0 or selected_edge_um <= 0 or selected_edge_um < np.sqrt(2) * bin_um:
        raise ValueError("Check bin_um and selected_edge_um (> sqrt(2)*bin_um)")

    edges = sorted(set(float(e) for e in list(edge_thresholds_um) + [selected_edge_um]))
    use = np.ones(adata.n_obs, dtype=bool)
    if xenium_only and tech_key not in adata.obs:
        raise KeyError(f"无法确认 Xenium 平台，缺少 {tech_key}")
    if xenium_only:
        use = adata.obs[tech_key].astype("string").str.strip().str.casefold().eq("xenium").fillna(False).to_numpy(dtype=bool)
    sample_vec = adata.obs[sample_key].astype("string").str.strip()
    use &= sample_vec.notna().to_numpy() & sample_vec.ne("").fillna(False).to_numpy(dtype=bool)
    ids_by_spot = pd.Series(np.flatnonzero(use)).groupby(sample_vec.iloc[np.flatnonzero(use)].to_numpy(), sort=False)

    rows, plots_made = [], 0
    for sample, id_series in ids_by_spot:
        ids = id_series.to_numpy(dtype=np.int64)
        raw = xy[ids]
        record = {"sample_uid": str(sample), "n_cells": len(ids), "status": "ok"}
        if not np.isfinite(raw).all():
            record.update(status="nonfinite_coordinates", estimated_tma_area_mm2=np.nan)
            rows.append(record)
            continue
        if len(ids) < min_cells:
            record.update(status="too_few_cells", estimated_tma_area_mm2=np.nan)
            rows.append(record)
            continue
        try:
            points, triangles, areas_um2, max_edge2 = _cell_support_geometry(raw, bin_um)
        except (ValueError, QhullError) as exc:
            record.update(status="triangulation_failed", estimated_tma_area_mm2=np.nan, error=str(exc)[:150])
            rows.append(record)
            continue

        record["n_mesh_points"] = len(points)
        record["convex_hull_area_mm2"] = float(areas_um2.sum() / 1e6)
        for e in edges:
            mask_e = (max_edge2 <= e ** 2) & (areas_um2 > 0)
            record[f"area_edge_{int(e)}um_mm2"] = float(areas_um2[mask_e].sum() / 1e6)
        chosen = (max_edge2 <= selected_edge_um ** 2) & (areas_um2 > 0)
        record["estimated_tma_area_mm2"] = float(areas_um2[chosen].sum() / 1e6)
        record["fraction_of_convex_hull"] = (
            record["estimated_tma_area_mm2"] / record["convex_hull_area_mm2"]
            if record["convex_hull_area_mm2"] > 0 else np.nan
        )
        nc, frac = _components_of_triangles(len(points), triangles[chosen], areas_um2[chosen], min_component_area_mm2)
        record["n_components_ge_0p01mm2"] = nc
        record["largest_component_area_fraction"] = frac
        record["nominal_all_cell_density_per_mm2"] = (
            len(ids) / record["estimated_tma_area_mm2"] if record["estimated_tma_area_mm2"] > 0 else np.nan
        )
        if record["estimated_tma_area_mm2"] == 0:
            record["status"] = "zero_kept_area"
        a_lo = record[f"area_edge_{int(edges[0])}um_mm2"]
        a_hi = record[f"area_edge_{int(edges[-1])}um_mm2"]
        record["area_sensitivity_fraction"] = (
            (a_hi - a_lo) / record["estimated_tma_area_mm2"] if record["estimated_tma_area_mm2"] > 0 else np.nan
        )

        if plots_made < max_plots:
            fig, ax = plt.subplots(figsize=(6.0, 6.0))
            if chosen.any():
                ax.add_collection(PolyCollection(
                    points[triangles[chosen]], facecolors="#8bd3c7", edgecolors="none", alpha=0.7, rasterized=True
                ))
            rng = np.random.default_rng(42)
            sub = raw if len(raw) <= 15000 else raw[rng.choice(len(raw), 15000, replace=False)]
            ax.scatter(sub[:, 0], sub[:, 1], s=0.3, c="#263f48", alpha=0.25, rasterized=True)
            ax.set_aspect("equal", adjustable="box")
            ax.autoscale_view()
            ax.set(
                xlabel="X (μm)", ylabel="Y (μm)",
                title=f"{sample} | area ≈ {record['estimated_tma_area_mm2']:.3f} mm²\nedge ≤ {selected_edge_um:g} μm; n={len(ids):,}",
            )
            fig.tight_layout()
            fig.savefig(out / f"QC_TMA_area_{_safe_fname(sample)}.png", dpi=180, bbox_inches="tight")
            plt.close(fig)
            plots_made += 1

        rows.append(record)
        print(
            f"{sample}: n={len(ids):,} area≈{record['estimated_tma_area_mm2']:.4f} mm² "
            f"(sens={record['area_sensitivity_fraction']:.1%})",
            flush=True,
        )

    result = pd.DataFrame(rows)
    for name in ["sample_uid", "status", "n_cells", "estimated_tma_area_mm2", "convex_hull_area_mm2",
                 "area_sensitivity_fraction"]:
        if name not in result:
            result[name] = np.nan
    if not result["status"].eq("ok").any():
        print("[Step 4] 无有效 Xenium 面积，保留 QC 结果，跳过面积和密度绘图。")
    result.to_csv(out / "TMA_cell_supported_area_estimates.csv", index=False)
    if attach_to_obs and len(result):
        lut = result.set_index("sample_uid")["estimated_tma_area_mm2"]
        adata.obs["tma_area_est_mm2"] = sample_vec.where(use).map(lut).to_numpy(dtype=float)
    return result


area_df = estimate_tma_areas_from_cells(adata_m2)
display(area_df[["sample_uid", "n_cells", "estimated_tma_area_mm2", "convex_hull_area_mm2", "area_sensitivity_fraction", "status"]].head(15))

# %% 4b. TMA QC | 每个 Xenium 样本一页，依次展示细胞类型、NICHES、网格面积和各 Niche 面积分布。默认整页 300 dpi 栅格化。
# 放在 Step 4 的 area_df 生成后运行。复用已有对象和 _cell_support_geometry，不改动原始数据。
from pathlib import Path
from contextlib import nullcontext
from io import BytesIO
import re
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.collections import LineCollection, PolyCollection
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.font_manager import FontProperties
from matplotlib.textpath import TextToPath
from matplotlib.tri import Triangulation
try:
    from pypdf import PdfReader, PdfWriter
except ImportError:
    PdfWriter = None   # 无 pypdf 时直接用 Matplotlib 导出多页 PDF


def _draw_niche_territories(ax, points, tri, tri_um2, bins, labels, include, names, palette):
    """按 Step 5 的面积份额绘图。names 最后一项为 Unassigned，返回各类面积（mm²）。

    连接三角形重心与边中点，每个顶点对应一个等面积的四边形。
    混合网格再按各 Niche 的细胞比例拆分四边形；内部边界只表达面积份额。
    """
    n, k = len(points), len(names)
    b = bins[include].astype(np.int64, copy=False)
    code = pd.Categorical(np.asarray(labels)[include], categories=names).codes.astype(np.int64)
    code[code < 0] = k - 1
    count = np.bincount(b, minlength=n)
    # 与 Step 5 相同，顶点面积按格内保留细胞均分。空网格归入 Unassigned。
    vertex_mm2 = np.bincount(tri.ravel(), weights=np.repeat(tri_um2 / 3, 3), minlength=n) / 1e6
    totals = np.bincount(code, weights=vertex_mm2[b] / count[b], minlength=k).astype(float)
    totals[-1] += vertex_mm2[count == 0].sum()

    # 每个顶点按 Niche 聚合，累计份额构成 [0,1] 区间。空格补一个灰色份额。
    empty = np.flatnonzero(count == 0)
    pairs, freq = np.unique(np.r_[b * k + code, empty * k + k - 1], return_counts=True)
    vertex, color = np.divmod(pairs, k)
    lengths = np.bincount(vertex, minlength=n)
    start = np.cumsum(lengths) - lengths
    denom = np.maximum(count, 1)
    before = np.cumsum(denom) - denom
    cum = np.cumsum(freq) - before[vertex]
    lo, hi = (cum - freq) / denom[vertex], cum / denom[vertex]
    rgb = mpl.colors.to_rgba_array([palette[key] for key in names])
    drawn = np.zeros(k)

    def paint(polygons, codes):
        # 独立用实际多边形计算面积，避免从栅格像素数反推面积。
        diff = polygons[:, 1:] - polygons[:, :1]
        cross = diff[:, :-1, 0] * diff[:, 1:, 1] - diff[:, :-1, 1] * diff[:, 1:, 0]
        drawn[:] += np.bincount(codes, weights=np.abs(cross.sum(axis=1)) / 2e6, minlength=k)
        ax.add_collection(PolyCollection(polygons, facecolors=rgb[codes], edgecolors="none",
                                         linewidths=0, antialiaseds=False, rasterized=True))

    # 三个顶点都只属于同一个 Niche 的三角形直接整块绘制。
    first = color[start[tri]]
    uniform = (lengths[tri] == 1).all(axis=1) & (first == first[:, :1]).all(axis=1)
    if uniform.any():
        paint(points[tri[uniform]], first[uniform, 0])
    mixed = tri[~uniform]
    for offset in range(0, len(mixed), 12000):
        t = mixed[offset:offset + 12000]
        centers = points[t].mean(axis=1)
        for i in range(3):
            ids = t[:, i]
            sizes = lengths[ids]
            rows = np.repeat(np.arange(len(t)), sizes)
            run_start = np.cumsum(sizes) - sizes
            entry = start[ids[rows]] + (np.arange(len(rows)) - run_start[rows])
            v = points[ids[rows]]
            m1 = (v + points[t[rows, (i + 1) % 3]]) / 2
            m2 = (v + points[t[rows, (i + 2) % 3]]) / 2
            g = centers[rows]

            def rim(f):
                # 边中点 → 重心 → 另一边中点，每段对应顶点区域的 1/2 面积。
                u = 2 * f[:, None]
                return g + np.maximum(1 - u, 0) * (m1 - g) + np.maximum(u - 1, 0) * (m2 - g)

            a, z = lo[entry], hi[entry]
            elbow = np.clip(0.5, a, z)
            paint(np.stack((v, rim(a), rim(elbow), rim(z)), axis=1), color[entry])

    if not np.allclose(drawn, totals, rtol=1e-8, atol=1e-12):
        raise ValueError("分色多边形的实际面积与各 Niche 按细胞份额计算的面积不一致。")
    if not np.isclose(totals.sum(), tri_um2.sum() / 1e6, rtol=1e-8, atol=1e-12):
        raise ValueError("Niche 面积之和与保留网格总面积不一致。")
    return totals


def export_tma_area_qc(
    adata, area_table, *, out_dir, sample_key="orig.ident", tech_key="tech",
    xy_key="spatial_um", celltype_key="celltype", niche_key="NICHES", xenium_only=True,
    bin_um=10.0, edge_um=60.0, dpi=300, save_each_pdf=True, save_png=True,
    invert_y=False, point_size=None, rasterize_page=True, inside_only=True,
):
    """按 area_table 顺序作图。正常样本重建同一批三角形并核对面积，异常样本保留质控状态。"""
    if area_table.empty:
        print("[Step 4b] 面积表为空，没有需要导出的样本。")
        return None
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    for ext, enabled in (("pdf", save_each_pdf), ("png", save_png)):
        if enabled:
            (out / ext).mkdir(exist_ok=True)

    xy = np.asarray(adata.obsm[xy_key], dtype=float)[:, :2]
    sid = adata.obs[sample_key].astype("string").str.strip()
    use = sid.notna() & sid.ne("")
    if xenium_only:
        use &= adata.obs[tech_key].astype("string").str.strip().str.casefold().eq("xenium")
    idx = np.flatnonzero(use.fillna(False).to_numpy(dtype=bool))
    ids_by_sample = pd.Series(idx).groupby(sid.iloc[idx].to_numpy(), sort=False)
    if area_table["sample_uid"].astype(str).str.strip().duplicated().any():
        raise ValueError("area_table 的 sample_uid 必须唯一。")

    # 从同一批细胞读取两列注释。缺失值只影响标签，不删除对应的点。
    for k in (celltype_key, niche_key):
        if k not in adata.obs:
            raise KeyError(f"四联图需要 adata.obs[{k!r}]，请核对 celltype_key 和 niche_key。")
    specified = globals().get("color_maping", globals().get("COLOR_MAPPING", {}))
    store = globals().get("COLOR_STORE") or {"FLAT": specified}
    user_colors = {str(k).strip().casefold(): v for k, v in specified.items()} if isinstance(specified, dict) else {}
    types = adata.obs[celltype_key].astype("string").str.strip().replace("", pd.NA)
    if "canonicalize_labels" in globals() and "COLOR_MAPPING" in globals():
        types = canonicalize_labels(types, store, section="CELLTYPE")
    types = types.fillna("Unknown")
    niches = adata.obs[niche_key].astype("string").str.strip().replace("", pd.NA).fillna("Unassigned")

    def make_palette(series, section):
        names = sorted(series.iloc[idx].unique().tolist())
        if "resolve_palette" in globals():
            colors = resolve_palette(names, store, section=section)
        else:
            colors = {k: store["FLAT"].get(k, plt.get_cmap("tab20")(i % 20)) for i, k in enumerate(names)}
        for name in names:
            key = name.casefold()
            # 优先采用用户指定的原始颜色。兼容 CN_1 与 CN_01 这两种编号写法。
            if section != "CELLTYPE" and key not in user_colors:
                m = re.fullmatch(r"cn_?(\d+)", key)
                if m:
                    key = f"cn_{int(m.group(1)):02d}"
            if key in user_colors:
                colors[name] = user_colors[key]
        return colors

    ct_pal = make_palette(types, "CELLTYPE")
    cn_pal = make_palette(niches, niche_key.upper())
    cn_pal.setdefault("Unassigned", user_colors.get("unassigned", "#BDBDBD"))
    # 与统计模块使用相同的 Niche 集合，包含未出现类别的零值供复核。
    all_cn = sorted(set(cn_pal) - {"Unassigned"})
    if globals().get("NICHE_KEY") == niche_key and "NICHES" in globals():
        for label in globals()["NICHES"]:
            if label not in cn_pal and label != "Unassigned":
                cn_pal[label] = user_colors.get(label.casefold(), store.get("FLAT", {}).get(label, "#BDBDBD"))
                all_cn.append(label)
    area_names = sorted(set(all_cn)) + ["Unassigned"]
    area_rows_qc = []
    output_pdf = out / "TMA_QC_4panel_all.pdf"
    ink, muted, blue, red = "#172E43", "#496276", "#0073C2", "#C94024"
    style = {"pdf.fonttype": 42, "pdf.compression": 6, "font.size": 9, "figure.facecolor": "white",
             "font.family": "sans-serif", "font.sans-serif": ["DejaVu Sans", "Noto Sans CJK SC", "Microsoft YaHei", "SimHei"],
             "text.color": ink, "axes.labelcolor": muted, "axes.edgecolor": "#9AB0C0", "axes.linewidth": 0.7}

    # 四个等大的物理绘图区。图例按标签的实际宽度分栏，始终在同一页。
    width, side, top = 22.41, 4.80, 1.50
    x0 = (0.74, 6.23, 11.72, 17.21)
    text_path, font = TextToPath(), FontProperties(family="DejaVu Sans", size=8.4)
    widths = {k: text_path.get_text_width_height_descent(str(k), font, ismath=False)[0]
              for k in set(ct_pal) | set(cn_pal)}

    def legend_shape(labels):
        if not labels:
            return 1, 0
        lengths = [widths[k] for k in labels]
        for nc in range(min(5, len(labels)), 0, -1):
            parts = np.array_split(lengths, nc)
            if nc == 1 or sum(max(col) + 28 for col in parts) <= 72 * side:
                return nc, max(map(len, parts))

    # 有 pypdf 时复用已压缩的单页，可避免多页 PDF 缓存全部未压缩的栅格图层。
    writer = PdfWriter() if PdfWriter is not None else None
    pages = nullcontext() if writer is not None else PdfPages(output_pdf)
    with mpl.rc_context(style), pages as pdf:
        for page, row in enumerate(area_table.itertuples(index=False), 1):
            sample = str(row.sample_uid).strip()
            if sample not in ids_by_sample.groups:
                raise ValueError(f"{sample} 无对应细胞，请核对平台和样本键。")
            ids = ids_by_sample.get_group(sample).to_numpy(dtype=int)
            if len(ids) != row.n_cells:
                raise ValueError(f"{sample} 细胞数与 area_df 不一致，请核对样本筛选条件。")
            ids = ids[np.isfinite(xy[ids]).all(axis=1)]
            raw, ct, cn = xy[ids], types.iloc[ids], niches.iloc[ids]
            status, area = str(row.status), float(row.estimated_tma_area_mm2)
            mesh = None
            if status in ("ok", "zero_kept_area"):
                points, triangles, areas, edge2, bins = _cell_support_geometry(raw, bin_um, return_bins=True)
                keep = (edge2 <= edge_um ** 2) & (areas > 0)
                calc = float(areas[keep].sum() / 1e6)
                if not np.isclose(calc, area, rtol=1e-7, atol=1e-12):
                    raise ValueError(f"{sample} 重建面积 {calc:.9g} 与表格 {area:.9g} mm² 不符，请核对 bin_um 和 edge_um。")
                if keep.any():
                    mesh = Triangulation(points[:, 0], points[:, 1], triangles=triangles, mask=~keep)
                    inside = mesh.get_trifinder()(raw[:, 0], raw[:, 1]) >= 0

            ct_names = sorted(ct.unique().tolist())
            cn_names = sorted(cn.unique().tolist(), key=lambda k: (k == "Unassigned", k))
            nct, rct = legend_shape(ct_names)
            # B 与 D 共用图例，额外预留 Unassigned 可能出现的空边界网格。
            max_labels = len(cn_names) + int("Unassigned" not in cn_names)
            max_w = max([widths[k] for k in cn_names] + [widths["Unassigned"]])
            area_cols = max(1, min(4, int((x0[-1] + side - x0[1]) * 72 / (max_w + 177))))
            footer = 1.04 + 0.246 * max(rct, int(np.ceil(max_labels / area_cols)), 1)
            height = round(top + side + footer, 2)
            fig = plt.figure(figsize=(width, height))
            # 包括坐标轴、图例和文字在内，PDF 每页写入一张位图。
            # 设为 False 可以让文字保持矢量，密集的散点与网格仍按 dpi 栅格化。
            fig.set_rasterized(rasterize_page)
            try:
                left, middle, right, territory_ax = [fig.add_axes([x / width, footer / height, side / width, side / height]) for x in x0]
                def heading(x, y, text, **kw):
                    fig.text(x / width, 1 - y / height, text, va="center", **kw)

                end = x0[-1] + side
                heading(x0[0], 0.23, f"TMA    /    {page:03d} OF {len(area_table):03d}", fontsize=9, color=blue, weight="bold")
                heading(x0[0], 0.56, sample, fontsize=min(18, 1080 / max(len(sample), 1)), weight="bold")
                value = f"{area:.6f} mm²" if np.isfinite(area) else "NA"
                heading(end, 0.23, "ESTIMATED AREA", ha="right", color=muted, fontsize=9, weight="bold")
                heading(end, 0.56, value, ha="right", color=blue if mesh is not None else red, fontsize=18, weight="bold")
                fig.add_artist(Line2D([x0[0]/width, end/width], [1-0.84/height]*2, transform=fig.transFigure,
                                      lw=0.8, color="#C7D7E1"))
                for x, letter, title in zip(x0, "ABCD", ("Cell types", niche_key, "Cell-supported tissue area", "Niche territory area")):
                    heading(x, 1.07, letter, fontsize=12, weight="bold", color=blue)
                    heading(x + 0.28, 1.07, title, fontsize=12, weight="bold")
                subtitle = f"{len(raw):,} cells plotted" + (f"  /  {int(row.n_cells):,} total" if len(raw) != row.n_cells else "")
                assigned = int(cn.ne("Unassigned").sum())
                heading(x0[0], 1.31, subtitle, fontsize=9, color=muted)
                heading(x0[1], 1.31, f"{assigned:,} assigned    ·    {len(raw)-assigned:,} unassigned", fontsize=9, color=muted)
                heading(x0[2], 1.31, f"Bin {bin_um:g} μm    ·    Longest edge ≤ {edge_um:g} μm", fontsize=9, color=muted)
                area_note = ("Mixed bins split proportionally    ·    Empty bins unassigned" if mesh is not None else "Area unavailable")
                heading(x0[3], 1.31, area_note, fontsize=9, color=muted)
                size = point_size if point_size is not None else np.clip(30000 / max(len(raw), 1), 0.45, 20)
                if len(raw):
                    lo, hi = raw.min(axis=0), raw.max(axis=0)
                    center, half = (lo + hi) / 2, max(float(np.max(hi - lo)) * 0.542, bin_um)
                    # 两张散点图复用同一 raw 和 ids，保持坐标、细胞顺序、点径与方向完全一致。
                    for ax, group, names, pal in ((left, ct, ct_names, ct_pal), (middle, cn, cn_names, cn_pal)):
                        colors = mpl.colors.to_rgba_array([pal[k] for k in names])
                        codes = pd.Categorical(group, categories=names).codes
                        ax.scatter(*raw.T, s=size, c=colors[codes], lw=0, rasterized=True)
                    for ax in (left, middle, right, territory_ax):
                        ax.set(xlim=(center[0]-half, center[0]+half), ylim=(center[1]-half, center[1]+half),
                               aspect="equal", xlabel="X (μm)", ylabel="Y (μm)", facecolor="#F8FAFC")
                        if invert_y:
                            ax.invert_yaxis()
                        ax.tick_params(colors=muted, labelsize=8, length=3)
                        ax.locator_params(axis="both", nbins=5)
                        ax.ticklabel_format(style="plain", useOffset=False)
                else:
                    for ax in (left, middle):
                        ax.set_axis_off()
                        ax.text(.5, .5, "No finite coordinates", ha="center", va="center", transform=ax.transAxes)

                if mesh is not None:
                    # 直接填充计入面积的三角形，保留孔洞、裂隙及分离的组织块。
                    right.add_collection(PolyCollection(points[triangles[keep]], facecolors="#96CEE9",
                                         edgecolors="none", antialiaseds=False, rasterized=True))
                    i, j = np.where((mesh.neighbors < 0) & keep[:, None])
                    boundary = np.column_stack([triangles[i, j], triangles[i, (j + 1) % 3]])
                    right.add_collection(LineCollection(points[boundary], colors=blue, linewidths=.7, rasterized=True))
                    if (~inside).any():
                        right.scatter(*raw[~inside].T, s=max(size, 3), color=red, lw=0, rasterized=True, zorder=3)
                    heading(x0[2] + side, 1.07, f"{(~inside).sum():,} outside", color=red if (~inside).any() else muted,
                            ha="right", weight="bold", fontsize=9)
                    heading(x0[2] + side, 1.31, f"{inside.sum():,} inside", ha="right", color=muted, fontsize=9)
                    selected = inside if inside_only else np.ones(len(raw), dtype=bool)
                    values = _draw_niche_territories(territory_ax, points, triangles[keep], areas[keep],
                                                     bins, cn, selected, area_names, cn_pal)
                    if values[-1] > 0 and "Unassigned" not in cn_names:
                        cn_names.append("Unassigned")
                else:
                    values = np.full(len(area_names), np.nan)
                    for ax in (right, territory_ax):
                        ax.set_axis_off()
                        ax.text(.5, .54, "No retained mesh", transform=ax.transAxes, ha="center", fontsize=13, weight="bold")
                        ax.text(.5, .46, status, transform=ax.transAxes, ha="center", color=red, fontsize=10)

                # 数字基于原始几何，不从栅格图反推。面积无效的样本仍保留一页。
                by_name = dict(zip(area_names, values))
                for label, amount in by_name.items():
                    area_rows_qc.append(dict(spot_id=sample, niche=label, color=cn_pal[label],
                        niche_area_est_mm2=amount, tma_area_mm2=area,
                        area_fraction_percent=100 * amount / area if area > 0 else np.nan,
                        status=status))
                y_key = top + side + .64
                fig.add_artist(Line2D([x0[0]/width, end/width], [1-(y_key-.11)/height]*2,
                                      transform=fig.transFigure, lw=.7, color="#C7D7E1"))
                heading(x0[0], y_key+.06, "A    CELL TYPES", fontsize=9, color=muted, weight="bold")
                if ct_names:
                    handles = [Line2D([], [], marker="o", linestyle="none", ms=6, markeredgewidth=0,
                                      markerfacecolor=ct_pal[k], label=k) for k in ct_names]
                    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(x0[0]/width, 1-(y_key+.22)/height),
                               ncol=nct, frameon=False, borderaxespad=0, borderpad=0, columnspacing=1.05,
                               handlelength=1, handletextpad=.45, fontsize=8.4)
                heading(x0[1], y_key+.06, "B  /  D    NICHE AREAS", fontsize=9, color=muted, weight="bold")
                heading(end, y_key+.06, "Area in mm²    ·    Share of total estimated tissue area",
                        fontsize=8.8, color=muted, ha="right")
                ncols = min(area_cols, max(len(cn_names), 1))
                for j, column in enumerate(np.array_split(cn_names, ncols)):
                    cell_w = (end - x0[1] + .40) / area_cols
                    x = x0[1] + j * cell_w
                    for r, key in enumerate(column):
                        y = y_key + .325 + r * .246
                        amount = by_name[key]
                        fig.add_artist(Rectangle((x/width, 1-(y+.054)/height), .108/width, .108/height,
                                                 transform=fig.transFigure, color=cn_pal[key], linewidth=0))
                        heading(x+.17, y, key, fontsize=8.7, weight="bold")
                        number = f"{amount:.6f} mm²" if np.isfinite(amount) else "NA"
                        percent = f"{100*amount/area:.2f}%" if area > 0 and np.isfinite(amount) else "NA"
                        if np.isfinite(amount) and 0 < amount < 0.000001:
                            number = "<0.000001 mm²"
                        if area > 0 and 0 < amount < area * 0.0001:
                            percent = "<0.01%"
                        heading(x + cell_w - 1.24, y, number, fontsize=8.6, ha="right", color=muted)
                        heading(x + cell_w - .40, y, percent, fontsize=8.7, ha="right", weight="bold")
                stem = f"{page:03d}_" + re.sub(r"[^\w-]", "_", sample)[:64]
                if writer is not None:
                    buf = BytesIO()
                    fig.savefig(buf, format="pdf", dpi=dpi)
                    if save_each_pdf:
                        (out / "pdf" / (stem + ".pdf")).write_bytes(buf.getvalue())
                    buf.seek(0)
                    writer.add_page(PdfReader(buf).pages[0])
                else:
                    pdf.savefig(fig, dpi=dpi)
                    if save_each_pdf:
                        fig.savefig(out / "pdf" / (stem + ".pdf"), dpi=dpi)
                if save_png:
                    fig.savefig(out / "png" / (stem + ".png"), dpi=dpi)
            finally:
                plt.close(fig)
        if writer is not None:
            with output_pdf.open("wb") as fp:
                writer.write(fp)
            writer.close()
    pd.DataFrame(area_rows_qc).to_csv(out / "TMA_QC_niche_areas.csv", index=False)
    print(f"[Step 4b] 已导出 {len(area_table)} 个样本：{output_pdf}")
    return output_pdf


# 在已有 Step 4 的会话中直接运行。默认写入新目录，保留原来的三联图文件。
tma_qc_pdf = export_tma_area_qc(
    adata_m2, area_df, out_dir=Path(OUT_AREA) / "TMA_QC_4panel",
    sample_key=SAMPLE_KEY, tech_key=TECH_KEY, celltype_key=globals().get("CELLTYPE_KEY", "celltype"),
    niche_key=globals().get("NICHE_KEY", "NICHES"), bin_um=BIN_UM, edge_um=EDGE_UM,
    inside_only=globals().get("COUNT_ONLY_INSIDE_MESH", True),
    dpi=300, rasterize_page=True, save_each_pdf=True, save_png=True,
)


# %% 5. Niche Territory Area (%) + Overall & Within-Niche Cell Densities (cells/mm²)
for key in [SAMPLE_KEY, TECH_KEY, CELLTYPE_KEY, NICHE_KEY, GROUP_KEY]:
    if key not in adata_m2.obs:
        raise KeyError(f"adata_m2.obs 缺少 {key}")

def _niche_territories(raw, labels, bin_um, edge_um, niches, inside_only=True):
    """保留原 Delaunay 网格，三角形面积各 1/3 分给顶点，顶点再按格内细胞组成分配。"""
    points, triangles, a, e2, bins = _cell_support_geometry(raw, bin_um, return_bins=True)
    kept = (e2 <= edge_um ** 2) & (a > 0)
    if not kept.any():
        raise ValueError("没有通过边长阈值的三角形")
    inside = np.ones(len(raw), dtype=bool)
    if inside_only:
        mesh = Triangulation(points[:, 0], points[:, 1], triangles=triangles, mask=~kept)
        inside = np.asarray(mesh.get_trifinder()(raw[:, 0], raw[:, 1])) >= 0
    vertex_area = np.bincount(triangles[kept].ravel(), weights=np.repeat(a[kept] / 3, 3),
                              minlength=len(points)) / 1e6
    used_bins = bins[inside]
    counts = np.bincount(used_bins, minlength=len(points))
    codes = pd.Categorical(np.asarray(labels)[inside], categories=niches).codes.astype(int)
    codes[codes < 0] = len(niches)
    # 同格混合细胞按比例共享顶点面积，避免单个最近细胞独占整格。
    cell_area = vertex_area[used_bins] / counts[used_bins]
    territory = np.bincount(codes, weights=cell_area, minlength=len(niches) + 1).astype(float)
    # 边界网格可能没有保留任何细胞，其面积归入 Unassigned。
    territory[-1] += vertex_area[counts == 0].sum()
    total = float(a[kept].sum() / 1e6)
    if not np.isclose(territory.sum(), total, rtol=1e-8, atol=1e-12):
        raise ValueError("各 Niche 面积之和与网格面积不一致")
    return total, territory, inside



_area_obs = _analysis_obs(adata_m2, SAMPLE_KEY, GROUP_KEY, NICHE_KEY, PATIENT_KEY, TECH_KEY, "xenium", GROUP_ORDER)
tech_s = _area_obs[TECH_KEY]
spot_s = _area_obs[SAMPLE_KEY]
use_mask = _cohort_mask(_area_obs, SAMPLE_KEY, GROUP_KEY, PATIENT_KEY, TECH_KEY, "xenium", GROUP_ORDER)
ids = np.flatnonzero(use_mask.to_numpy())
xy = np.asarray(adata_m2.obsm["spatial_um"], dtype=np.float64)[ids, :2]

obs_x = adata_m2.obs.iloc[ids]
cell = pd.DataFrame(index=obs_x.index)
cell["spot_id"] = obs_x[SAMPLE_KEY].astype("string").str.strip().to_numpy()
cell["celltype"] = canonicalize_labels(obs_x[CELLTYPE_KEY], COLOR_STORE, section="CELLTYPE").to_numpy()
cell["niche"] = _area_obs[NICHE_KEY].iloc[ids].to_numpy()
cell["group"] = _area_obs[GROUP_KEY].iloc[ids].to_numpy()
cell["patient_id"] = _area_obs[PATIENT_KEY].iloc[ids].to_numpy() if PATIENT_KEY else cell["spot_id"].to_numpy()
del _area_obs

celltypes = sorted(cell["celltype"].dropna().unique().tolist())
if (cell.groupby("spot_id", observed=True)[["patient_id", "group"]].nunique(dropna=True) > 1).any().any():
    raise ValueError("同一个 spot_id 对应多个患者或多个临床组。")

spot_meta = cell[["spot_id", "patient_id", "group"]].drop_duplicates("spot_id")
area_table = area_df.copy()
area_table["sample_uid"] = area_table["sample_uid"].astype("string").str.strip()
keep_area = area_table["status"].eq("ok") & area_table["estimated_tma_area_mm2"].gt(0)
if MAX_SENSITIVITY is not None:
    keep_area &= area_table["area_sensitivity_fraction"].le(MAX_SENSITIVITY)
area_lut = area_table.loc[keep_area].set_index("sample_uid")["estimated_tma_area_mm2"]

spot_meta["tma_area_mm2"] = spot_meta["spot_id"].map(area_lut).astype(float)
spot_meta["n_cells"] = spot_meta["spot_id"].map(cell["spot_id"].value_counts()).astype(int)
spot_meta["QC_pass"] = spot_meta["tma_area_mm2"].gt(0) & spot_meta["n_cells"].ge(MIN_SPOT_CELLS_AREA)
spot_meta = spot_meta.merge(
    area_table[["sample_uid", "area_sensitivity_fraction", "status"]],
    how="left", left_on="spot_id", right_on="sample_uid",
).drop(columns="sample_uid")
spot_meta.to_csv(OUT_DENSITY / "spot_area_and_QC.csv", index=False)

selected_spots = set(spot_meta.loc[spot_meta["QC_pass"], "spot_id"])
if not selected_spots:
    print("[Step 5] 无通过 QC 的 Xenium TMA spot，保留空结果表。")

keep_cell_mask = cell["spot_id"].isin(selected_spots).to_numpy()
cell = cell.loc[keep_cell_mask].copy()
xy = xy[keep_cell_mask]
spot_meta = spot_meta.loc[spot_meta["QC_pass"], ["spot_id", "patient_id", "group", "tma_area_mm2"]].copy()
meta_lookup = spot_meta.set_index("spot_id")

area_rows, nc_rows, usable_parts, support_qc, bin_qc = [], [], [], [], []
for spot_id, positions in cell.groupby("spot_id", sort=False).indices.items():
    sub, raw = cell.iloc[positions], xy[positions]
    calc_area, territories, inside = _niche_territories(
        raw, sub["niche"], BIN_UM, EDGE_UM, NICHES, COUNT_ONLY_INSIDE_MESH
    )
    reg_area = float(meta_lookup.loc[spot_id, "tma_area_mm2"])
    if not np.isclose(calc_area, reg_area, rtol=0.001, atol=1e-7):
        raise ValueError(f"{spot_id}: 重建面积与 area_df 不一致")
    support_qc.append({"spot_id": spot_id, "n_all_cells": len(raw), "n_cells_in_area": int(inside.sum()),
                       "fraction_cells_in_area": float(inside.mean())})
    sub_used = sub.iloc[np.flatnonzero(inside)]
    usable_parts.append(sub_used)

    # 固定边长阈值，只改变网格分辨率，逐个生态位报告面积占比变化（百分点）。
    for bin_size in sorted(set(BIN_SENSITIVITY_UM) | {BIN_UM}):
        try:
            if bin_size == BIN_UM:
                area_b, terr_b, in_b = calc_area, territories, inside
            else:
                area_b, terr_b, in_b = _niche_territories(
                    raw, sub["niche"], bin_size, EDGE_UM, NICHES, COUNT_ONLY_INSIDE_MESH
                )
            for k, name in enumerate(NICHES + ["Unassigned"]):
                pct = 100 * terr_b[k] / area_b
                bin_qc.append(dict(spot_id=spot_id, bin_um=bin_size, niche=name, tma_area_mm2=area_b,
                                   area_fraction_percent=pct, delta_pp_vs_main=pct - 100 * territories[k] / reg_area,
                                   fraction_cells_in_area=in_b.mean(), status="ok"))
        except (QhullError, ValueError, RuntimeError) as exc:
            bin_qc.append(dict(spot_id=spot_id, bin_um=bin_size, status=str(exc)[:150]))

    niche_totals = sub_used["niche"].value_counts()
    niche_counts = pd.crosstab(sub_used["niche"], sub_used["celltype"]).reindex(index=NICHES, columns=celltypes, fill_value=0)
    info = meta_lookup.loc[spot_id]
    for ni, niche in enumerate(NICHES + ["Unassigned"]):
        terr = float(territories[ni])
        n_niche = int(niche_totals.get(niche, 0)) if niche in NICHES else int((~sub_used["niche"].isin(NICHES)).sum())
        area_rows.append({
            "spot_id": spot_id, "patient_id": info.patient_id, "group": info.group,
            "niche": niche, "niche_area_est_mm2": terr, "tma_area_mm2": reg_area,
            "area_fraction_percent": 100.0 * terr / reg_area, "n_niche_cells": n_niche,
        })
        if niche == "Unassigned":
            continue
        niche_qc_pass = bool(n_niche >= MIN_NICHE_CELLS_PER_SPOT and terr >= MIN_NICHE_AREA_MM2)
        for ct in celltypes:
            n_ct = int(niche_counts.loc[niche, ct])
            nc_rows.append({
                "spot_id": spot_id, "patient_id": info.patient_id, "group": info.group,
                "niche": niche, "celltype": ct, "n_cells": n_ct, "n_niche_cells": n_niche,
                "niche_qc_pass": niche_qc_pass, "niche_area_est_mm2": terr, "tma_area_mm2": reg_area,
                "density_within_niche_cells_mm2": n_ct / terr if niche_qc_pass else np.nan,
                "density_per_TMA_mm2": n_ct / reg_area,
            })

pd.DataFrame(bin_qc, columns=["spot_id", "bin_um", "niche", "tma_area_mm2", "area_fraction_percent",
                              "delta_pp_vs_main", "fraction_cells_in_area", "status"]).to_csv(
    OUT_DENSITY / "spot_niche_bin_sensitivity.csv", index=False
)
qc_support_df = pd.DataFrame(support_qc, columns=["spot_id", "n_all_cells", "n_cells_in_area", "fraction_cells_in_area"])
qc_support_df.to_csv(OUT_DENSITY / "spot_cell_support_QC.csv", index=False)
print(f"[Step 5] 网格细胞保留率: median={qc_support_df['fraction_cells_in_area'].median():.2%}, min={qc_support_df['fraction_cells_in_area'].min():.2%}")

usable_cell = pd.concat(usable_parts) if usable_parts else cell.iloc[:0].copy()
spot_ct_count = pd.crosstab(usable_cell["spot_id"], usable_cell["celltype"]).reindex(index=sorted(selected_spots), columns=celltypes, fill_value=0)
overall_long = spot_ct_count.stack().rename("n_cells").reset_index()
overall_long.columns = ["spot_id", "celltype", "n_cells"]
overall_long = overall_long.merge(spot_meta, on="spot_id", validate="many_to_one")
overall_long["density_cells_mm2"] = overall_long["n_cells"] / overall_long["tma_area_mm2"]

spot_area = pd.DataFrame(area_rows, columns=[
    "spot_id", "patient_id", "group", "niche", "niche_area_est_mm2", "tma_area_mm2", "area_fraction_percent", "n_niche_cells",
])
spot_niche_ct = pd.DataFrame(nc_rows, columns=[
    "spot_id", "patient_id", "group", "niche", "celltype", "n_cells", "n_niche_cells", "niche_qc_pass",
    "niche_area_est_mm2", "tma_area_mm2", "density_within_niche_cells_mm2", "density_per_TMA_mm2",
])
overall_long.to_csv(OUT_DENSITY / "spot_overall_celltype_density.csv", index=False)
spot_area.to_csv(OUT_DENSITY / "spot_niche_area_fractions.csv", index=False)
spot_niche_ct.to_csv(OUT_DENSITY / "spot_niche_celltype_densities.csv", index=False)

# 患者级汇总
patient_overall = overall_long.groupby(["patient_id", "group", "celltype"], dropna=False, observed=True)[["n_cells", "tma_area_mm2"]].sum().reset_index()
patient_overall["density_cells_mm2"] = patient_overall["n_cells"] / patient_overall["tma_area_mm2"]

patient_area = spot_area.groupby(["patient_id", "group", "niche"], dropna=False, observed=True)[["niche_area_est_mm2", "tma_area_mm2", "n_niche_cells"]].sum().reset_index()
patient_area["area_fraction_percent"] = 100.0 * patient_area["niche_area_est_mm2"] / patient_area["tma_area_mm2"]

# 全 TMA 分母包含该患者所有通过面积 QC 的 spot，包括该 Niche 计数为 0 的 spot。
_patient_keys = ["patient_id", "group", "niche", "celltype"]
patient_niche_ct = spot_niche_ct.groupby(_patient_keys, observed=True, dropna=False)[
    ["n_cells", "niche_area_est_mm2", "tma_area_mm2"]
].sum().reset_index()
patient_niche_ct["density_per_TMA_mm2"] = patient_niche_ct["n_cells"] / patient_niche_ct["tma_area_mm2"]

# Niche 内密度的分子与分母同时限于通过该 Niche 质控的 spot，缺乏支持时记 NA。
_within = spot_niche_ct.loc[spot_niche_ct["niche_qc_pass"].eq(True)].groupby(
    _patient_keys, observed=True, dropna=False
)[["n_cells", "niche_area_est_mm2"]].sum().reset_index().rename(
    columns={"n_cells": "n_cells_qc", "niche_area_est_mm2": "niche_area_qc_mm2"}
)
patient_niche_ct = patient_niche_ct.merge(_within, how="left", on=_patient_keys, validate="one_to_one")
patient_niche_ct["density_within_niche_cells_mm2"] = (
    patient_niche_ct["n_cells_qc"] / patient_niche_ct["niche_area_qc_mm2"].where(patient_niche_ct["niche_area_qc_mm2"].gt(0))
)

patient_overall.to_csv(OUT_DENSITY / "patient_overall_celltype_density.csv", index=False)
patient_area.to_csv(OUT_DENSITY / "patient_niche_area_fractions.csv", index=False)
patient_niche_ct.to_csv(OUT_DENSITY / "patient_niche_celltype_densities.csv", index=False)

repeats = bool((spot_meta.groupby("patient_id")["spot_id"].nunique() > 1).any())
UNIT = "patient_id" if repeats else "spot_id"


# %% 6. Statistical Tests for Territory Area (%) & Cell Densities (BH-FDR)
stats_overall = patient_overall if repeats else overall_long
stats_niche = (patient_niche_ct if repeats else spot_niche_ct).dropna(subset=["density_within_niche_cells_mm2"]).copy()
stats_area = patient_area if repeats else spot_area

all_groups = sorted(set(stats_area["group"].dropna().astype(str)))
group_order = all_groups if GROUP_ORDER is None else [str(x) for x in GROUP_ORDER if str(x) in all_groups]


def run_group_tests(df, feature_cols, value_col, analysis_name, min_n=MIN_REPLICATES):
    kw_rows, pair_rows = [], []
    if len(group_order) < 2 or df.empty:
        kw_cols = ["analysis", *feature_cols, "test", "n_total", "n_by_group", "p_raw", "p_adj", "significance"]
        pair_cols = ["analysis", *feature_cols, "group1", "group2", "n1", "n2", "median1", "median2",
                     "delta_median_2_minus_1", "p_raw", "p_adj", "significance"]
        return pd.DataFrame(columns=kw_cols), pd.DataFrame(columns=pair_cols)
    for feature_ids, sub in df.groupby(feature_cols, sort=False, observed=True, dropna=False):
        feature_ids = (feature_ids,) if not isinstance(feature_ids, tuple) else feature_ids
        feature = dict(zip(feature_cols, map(str, feature_ids)))
        dat = {g: sub.loc[sub["group"].astype("string").eq(g).fillna(False), value_col].dropna().to_numpy(dtype=float) for g in group_order}
        sizes = {g: len(v) for g, v in dat.items()}
        p_kw = np.nan
        test_name = "Kruskal-Wallis" if len(group_order) > 2 else "Mann-Whitney U"
        if all(sizes[g] >= min_n for g in group_order):
            concat = np.concatenate(list(dat.values()))
            if np.allclose(concat, concat[0]):
                p_kw = 1.0
            elif len(group_order) == 2:
                p_kw = float(mannwhitneyu(dat[group_order[0]], dat[group_order[1]], alternative="two-sided").pvalue)
            else:
                p_kw = float(kruskal(*(dat[g] for g in group_order)).pvalue)
        kw_rows.append({
            "analysis": analysis_name, **feature, "test": test_name,
            "n_total": sum(sizes.values()),
            "n_by_group": "; ".join(f"{g}:{sizes[g]}" for g in group_order),
            "p_raw": p_kw,
        })
        for g1, g2 in combinations(group_order, 2):
            a, b = dat[g1], dat[g2]
            p = np.nan
            if min(len(a), len(b)) >= min_n:
                p = 1.0 if np.allclose(np.r_[a, b], a[0]) else float(mannwhitneyu(a, b, alternative="two-sided").pvalue)
            pair_rows.append({
                "analysis": analysis_name, **feature, "group1": g1, "group2": g2,
                "n1": len(a), "n2": len(b),
                "median1": float(np.median(a)) if len(a) else np.nan,
                "median2": float(np.median(b)) if len(b) else np.nan,
                "delta_median_2_minus_1": float(np.median(b) - np.median(a)) if len(a) and len(b) else np.nan,
                "p_raw": p,
            })
    kw_df, pair_df = fdr_correct(pd.DataFrame(kw_rows)), fdr_correct(pd.DataFrame(pair_rows))
    if len(kw_df):
        kw_df["significance"] = kw_df["p_adj"].map(p_to_star)
    if len(pair_df):
        pair_df["significance"] = pair_df["p_adj"].map(p_to_star)
    return kw_df, pair_df


kw_overall, pair_overall = run_group_tests(stats_overall, ["celltype"], "density_cells_mm2", "overall_density")
kw_niche, pair_niche = run_group_tests(stats_niche, ["celltype", "niche"], "density_within_niche_cells_mm2", "within_niche_density")
area_compare = stats_area.loc[stats_area["niche"].isin(NICHES)].copy()
kw_area, pair_area = run_group_tests(area_compare, ["niche"], "area_fraction_percent", "niche_area_fraction")

for fname, frame in {
    "Overall_Celltype_Kruskal_Wallis_FDR.csv": kw_overall,
    "Overall_Celltype_Pairwise_FDR.csv": pair_overall,
    "Niche_Celltype_Kruskal_Wallis_FDR.csv": kw_niche,
    "Niche_Celltype_Pairwise_FDR.csv": pair_niche,
    "Niche_Area_Kruskal_Wallis_FDR.csv": kw_area,
    "Niche_Area_Pairwise_FDR.csv": pair_area,
}.items():
    frame.to_csv(OUT_DENSITY / fname, index=False)

# 跨 Niche 配对 Wilcoxon（全细胞类型 × 全部 CN 对）
between_rows = []
for ct in celltypes:
    piv = stats_niche.loc[stats_niche["celltype"].eq(ct)].pivot_table(
        index=UNIT, columns="niche", values="density_within_niche_cells_mm2", aggfunc="first"
    ).reindex(columns=NICHES)
    for na, nb in combinations(NICHES, 2):
        matched = piv[[na, nb]].dropna()
        a, b = matched[na].to_numpy(dtype=float), matched[nb].to_numpy(dtype=float)
        p = np.nan
        if len(a) >= MIN_REPLICATES:
            p = 1.0 if np.allclose(a, b) else float(wilcoxon(a, b, alternative="two-sided").pvalue)
        between_rows.append({
            "celltype": ct, "niche1": na, "niche2": nb, "n_paired": len(a),
            "median_paired_difference": float(np.median(b - a)) if len(a) else np.nan, "p_raw": p,
        })
between_df = fdr_correct(pd.DataFrame(between_rows, columns=[
    "celltype", "niche1", "niche2", "n_paired", "median_paired_difference", "p_raw",
]))
between_df["significance"] = between_df["p_adj"].map(p_to_star)
between_df.to_csv(OUT_DENSITY / "All_Celltypes_Between_Niches_Paired_Wilcoxon_FDR.csv", index=False)


# %% 7. Publication-Grade Vector PDF Plots (Territory Area % & Cell Densities)
palette_group = resolve_palette(group_order, COLOR_STORE, section="GROUP", case_insensitive=True)
palette_celltype = resolve_palette(celltypes, COLOR_STORE, section="CELLTYPE")
palette_niche = resolve_palette(NICHES, COLOR_STORE, section=NICHE_KEY.upper(), case_insensitive=True)
palette_niche.update(resolve_palette(["Unassigned"], COLOR_STORE, section=NICHE_KEY))


def draw_box_panel(ax, sub, y_col, title, kw_subset, pair_subset, y_label="", show_ns=SHOW_NS, max_brackets=6):
    if len(sub):
        sns.boxplot(
            data=sub, x="group", y=y_col, order=group_order,
            hue="group", hue_order=group_order, palette=palette_group,
            dodge=False, legend=False, showfliers=False, width=0.5,
            linewidth=1.15, ax=ax, saturation=1,
        )
        sns.stripplot(data=sub, x="group", y=y_col, order=group_order, color="#253241", size=3.8, jitter=0.17, alpha=0.8, ax=ax)
    valid = sub[y_col].dropna().to_numpy(dtype=float)
    ymax = max(float(valid.max()), 0.0) if len(valid) else 0.0
    ymin = min(float(valid.min()), 0.0) if len(valid) else 0.0
    scale = max(ymax - ymin, abs(ymax) * 0.15, 1e-6)
    y_offset = max(scale * 0.09, 1e-6)
    current = ymax + y_offset
    if len(pair_subset):
        ann = pair_subset.loc[pair_subset["p_adj"].notna()]
        ann = ann.loc[(ann["p_adj"] < ALPHA_FDR) | show_ns].sort_values("p_adj").head(max_brackets)
        for _, row in ann.iterrows():
            x1, x2 = group_order.index(str(row["group1"])), group_order.index(str(row["group2"]))
            bh = y_offset * 0.25
            ax.plot([x1, x1, x2, x2], [current, current + bh, current + bh, current], lw=1.1, c="#20262F")
            lbl = f"{row['significance']}\nq={row['p_adj']:.2g}" if row["significance"] != "ns" else "ns"
            ax.text((x1 + x2) / 2, current + bh + y_offset * 0.1, lbl, ha="center", va="bottom", color="#20262F", fontsize=8.3)
            current += y_offset * 2.6
    ax.set_ylim(bottom=min(0.0, ymin - 0.025 * scale), top=max(ymax + 2 * y_offset, current + y_offset))
    q = kw_subset["p_adj"].iloc[0] if len(kw_subset) else np.nan
    ax.set_title(f"{title}\nOmnibus FDR = {q:.2e}" if pd.notna(q) else f"{title}\nOmnibus FDR = NA", fontsize=10.3, fontweight="bold")
    marker_color = palette_niche.get(title, palette_celltype.get(title, "#20262F"))
    ax.plot(0.05, 1.06, marker="s", ms=7, color=marker_color, transform=ax.transAxes, clip_on=False)
    ax.set(ylabel=y_label, xlabel="")
    ax.tick_params(axis="x", labelrotation=25, labelsize=9)
    ax.spines[["top", "right"]].set_visible(False)


if group_order and not stats_area.empty:
    with mpl.rc_context({
        "pdf.fonttype": 42, "ps.fonttype": 42,
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "axes.linewidth": 1.1, "figure.facecolor": "white", "axes.facecolor": "white",
    }):
        # 1) 组均 Niche 面积占比堆叠柱状图
        all_area_names = NICHES + ["Unassigned"]
        area_piv = stats_area.pivot_table(index=[UNIT, "group"], columns="niche", values="area_fraction_percent", aggfunc="first").reindex(columns=all_area_names, fill_value=0)
        mean_area = area_piv.groupby(level="group").mean().reindex(group_order).fillna(0)
        fig1, ax1 = plt.subplots(figsize=(max(5, len(group_order) * 1.6), 5))
        bottoms = np.zeros(len(group_order))
        for ni in all_area_names:
            vals = mean_area[ni].to_numpy(dtype=float)
            ax1.bar(group_order, vals, bottom=bottoms, label=ni, color=palette_niche[ni], edgecolor="#263241", lw=0.7, width=0.6)
            bottoms += vals
        ax1.set(ylabel="Mean estimated Niche territory (%)", ylim=(0, 100), xlabel="Clinical group")
        ax1.spines[["top", "right"]].set_visible(False)
        ax1.legend(title=NICHE_KEY, bbox_to_anchor=(1.04, 1), loc="upper left", frameon=False)
        fig1.tight_layout()
        fig1.savefig(PLOT_DIR / "Group_Mean_Niche_Area_Composition_Barplot.pdf", bbox_inches="tight")
        if SHOW_PLOTS:
            plt.show()
        plt.close(fig1)

        # 2) Niche 面积占比组间比较
        n_cols_n = min(4, len(NICHES))
        n_rows_n = int(np.ceil(len(NICHES) / n_cols_n))
        fig2, axes = plt.subplots(n_rows_n, n_cols_n, figsize=(4.0 * n_cols_n, 4.5 * n_rows_n), squeeze=False)
        for i, ni in enumerate(NICHES):
            draw_box_panel(
                axes.flat[i], area_compare.loc[area_compare["niche"].eq(ni)],
                "area_fraction_percent", ni, kw_area.loc[kw_area["niche"].eq(ni)],
                pair_area.loc[pair_area["niche"].eq(ni)], y_label="Estimated area (%)" if i % n_cols_n == 0 else "",
            )
        for ax in axes.flat[len(NICHES):]:
            ax.set_visible(False)
        fig2.suptitle("Estimated Niche territory fractions by clinical group", fontsize=14, fontweight="bold")
        fig2.tight_layout(rect=(0, 0, 1, 0.975))
        fig2.savefig(PLOT_DIR / "Niche_Area_Percent_Boxplot_FDR.pdf", bbox_inches="tight")
        if SHOW_PLOTS:
            plt.show()
        plt.close(fig2)

        if celltypes:
            # 3) 全细胞类型整体 TMA 密度
            ncols = min(4, max(1, len(celltypes)))
            nrows = int(np.ceil(len(celltypes) / ncols))
            fig3, axes = plt.subplots(nrows, ncols, figsize=(ncols * 3.8, nrows * 4.3), squeeze=False)
            for i, ct in enumerate(celltypes):
                draw_box_panel(
                    axes.flat[i], stats_overall.loc[stats_overall["celltype"].eq(ct)],
                    "density_cells_mm2", ct, kw_overall.loc[kw_overall["celltype"].eq(ct)],
                    pair_overall.loc[pair_overall["celltype"].eq(ct)], y_label="Cells/mm²" if i % ncols == 0 else "",
                )
            for ax in axes.flat[len(celltypes):]:
                ax.set_visible(False)
            fig3.suptitle("Whole-TMA cell-type density by clinical group", fontsize=14, fontweight="bold")
            fig3.tight_layout(rect=(0, 0, 1, 0.975))
            fig3.savefig(PLOT_DIR / "All_Celltypes_Overall_Density_Boxplot_FDR.pdf", bbox_inches="tight")
            if SHOW_PLOTS:
                plt.show()
            plt.close(fig3)

            # 4) 每个细胞类型在各 CN 内的组间密度差异
            for ci, ct in enumerate(celltypes, 1):
                part = stats_niche.loc[stats_niche["celltype"].eq(ct)]
                fig, axes = plt.subplots(n_rows_n, n_cols_n, figsize=(4.0 * n_cols_n, 4.5 * n_rows_n), squeeze=False)
                for i, ni in enumerate(NICHES):
                    draw_box_panel(
                        axes.flat[i], part.loc[part["niche"].eq(ni)],
                        "density_within_niche_cells_mm2", ni,
                        kw_niche.loc[kw_niche["celltype"].eq(ct) & kw_niche["niche"].eq(ni)],
                        pair_niche.loc[pair_niche["celltype"].eq(ct) & pair_niche["niche"].eq(ni)],
                        y_label="Cells/mm²" if i % n_cols_n == 0 else "",
                    )
                for ax in axes.flat[len(NICHES):]:
                    ax.set_visible(False)
                fig.suptitle(f"{ct}: within-Niche density by clinical group", fontsize=14, fontweight="bold")
                fig.tight_layout(rect=(0, 0, 1, 0.975))
                fig.savefig(PLOT_DIR / f"Within_Niche_Density_{_safe_fname(ct)}_Boxplot_FDR.pdf", bbox_inches="tight")
                if SHOW_PLOTS:
                    plt.show()
                plt.close(fig)

                fig4, ax4 = plt.subplots(figsize=(max(10, len(NICHES) * 1.3), 5))
                if len(part):
                    sns.boxplot(
                        data=part, x="niche", y="density_within_niche_cells_mm2",
                        order=NICHES, hue="group", hue_order=group_order,
                        palette=palette_group, saturation=1, showfliers=False, width=0.75, ax=ax4,
                    )
                    ax4.legend(title="Clinical group", bbox_to_anchor=(1.01, 1), loc="upper left", frameon=False)
                ax4.set(title=f"{ct}: density across Niches", xlabel=NICHE_KEY, ylabel="Density (cells/mm²)")
                for tick in ax4.get_xticklabels():
                    tick.set_color(palette_niche.get(tick.get_text(), "#20262F"))
                ax4.spines[["top", "right"]].set_visible(False)
                fig4.tight_layout()
                fig4.savefig(PLOT_DIR / f"Between_Niches_Density_{_safe_fname(ct)}.pdf", bbox_inches="tight")
                if SHOW_PLOTS:
                    plt.show()
                plt.close(fig4)
                print(f"[Step 7] 已绘制 {ci}/{len(celltypes)}: {ct}", flush=True)

# %% 7b. TME 内部面积占比。使用 Step 5 的原始网格结果，不重建网格，不去掉 CN 内的上皮细胞。
def _tme_area_analysis():
    # Step 5 的可用细胞已经与网格、平台及取芯质控对齐。不可沿用 Step 3b 的分母。
    m = stats_area[[UNIT, "group", "tma_area_mm2"]].drop_duplicates().set_index(UNIT)
    m.index.name = "unit_id"
    if not m.index.is_unique:
        raise ValueError("同一面积统计单位有不一致的分组或总面积。")
    a = stats_area.pivot(index=UNIT, columns="niche", values="niche_area_est_mm2").reindex(
        index=m.index, columns=NICHES + ["Unassigned"], fill_value=0).fillna(0).astype(float)
    n = stats_area.pivot(index=UNIT, columns="niche", values="n_niche_cells").reindex(
        index=m.index, columns=NICHES + ["Unassigned"], fill_value=0).fillna(0).astype(int)
    if not np.allclose(a.sum(axis=1), m.tma_area_mm2.astype(float), rtol=.001, atol=1e-7):
        raise ValueError("分区面积与 Step 5 总面积不一致。")
    # 取芯级表便于核对患者汇总。零面积 TME 的占比留空。
    core = spot_area.loc[spot_area.niche.isin(_tme_cn)].copy()
    core["tme_area_mm2"] = core.groupby("spot_id")["niche_area_est_mm2"].transform("sum")
    core["percent_in_TME"] = 100 * core.niche_area_est_mm2 / core.tme_area_mm2.where(core.tme_area_mm2 > 0)
    core.to_csv(OUT_7B / "spot_TME_area_raw.csv", index=False)
    pu = _tme_purity(usable_cell, UNIT, OUT_7B, "mesh_cell_purity")
    if not pu.index.isin(m.index).all() or not pu.group.eq(m.group.reindex(pu.index)).all():
        raise ValueError("面积和网格细胞分组不一致。")
    m = m.join(pu.drop(columns="group"))
    m["status"] = m.status.fillna("no_supported_cells")
    m["tme_area_mm2"] = a[_tme_cn].sum(axis=1)
    m["tme_cells"] = n[_tme_cn].sum(axis=1)
    m["unassigned_mm2"] = a["Unassigned"]
    m["tumor_CN_area_mm2"] = a[_tumor_cn].sum(axis=1) if _tumor_cn else np.nan
    m["tumor_CN_percent_of_TMA"] = 100 * m.tumor_CN_area_mm2 / m.tma_area_mm2
    m["tme_percent_of_TMA"] = 100 * m.tme_area_mm2 / m.tma_area_mm2
    # 单独报告 TME 面积分析质控。TME 太小不妨碍其总 TMA 面积比例被报告为 0。
    m["tme_status"] = np.select(
        [m.tme_area_mm2 < TME_MIN_AREA_MM2, m.tme_cells < TME_MIN_CELLS],
        ["too_little_TME_area", "too_few_TME_cells"], default="ok")
    if not _tme_cn:
        m["tme_status"] = "no_matching_TME_niches"
        m["tme_percent_of_TMA"] = np.nan
    m.to_csv(OUT_7B / "unit_area_and_purity_QC.csv")
    if _tumor_cn:
        _tme_report(m[["tumor_CN_area_mm2"]].rename(columns={"tumor_CN_area_mm2": "Tumor-dominant niches"}),
                    m.group, m.tma_area_mm2, pd.Series("ok", index=m.index), group_order,
                    OUT_7B, "Tumor_CN_share", "Tumor-dominant niche area / total tissue area", "PURITY", "mm2")
    t = _tme_report(a[_tme_cn], m.group, m.tme_area_mm2, m.tme_status, group_order,
                    OUT_7B, "TME_area", "Estimated area within the selected TME niches", NICHE_KEY.upper(), "mm2")
    return m, t


purity_7b, res_7b = _tme_area_analysis()
print(f"[7b] 面积分析单位 {UNIT}，TME 面积质控结果")
display(purity_7b.groupby(["group", "tme_status"]).size().rename("n_units").reset_index())

# %% 7c. 同一批样本，比较校正细胞纯度前后效应、95% 区间及 BH 校正结果。
def _tme_models(data, groups, min_n=MIN_REPLICATES):
    """逐对比较 group2 与 group1。同一对的两个模型共用完整病例，每个独立单位仅一行。
    回归系数的区间与检验采用 HC3 三明治标准误和残差自由度 t 近似，仅用于敏感性分析。
    共同支持检查不裁剪样本。BH 在每种 family 和 model 内跨特征、组对校正。
    """
    from scipy.stats import t as t_dist

    cols = ["family", "feature", "kind", "group1", "group2", "model", "n1", "n2",
            "overlap_low", "overlap_high", "n1_overlap", "n2_overlap", "method",
            "effect_scale", "alpha_nb2", "df_resid", "effect", "ci_low", "ci_high",
            "p_raw", "p_adj", "status"]
    if data.empty:
        return pd.DataFrame(columns=cols)
    if data.duplicated(["family", "feature", "unit_id"]).any() or data.unit_id.isna().any():
        raise ValueError("7c 需要每个 family × feature × unit_id 唯一且单位 ID 完整。")

    def fit(x, y, area, is_count):
        # NB2 对数连接。先以 Poisson 均值对 Var(Y)=μ+αμ² 作矩估计，再固定 α 用 IRLS。
        # α=0 是 Poisson 极限。组内初值按总数 / 总暴露面积计算，不加伪计数。
        alpha = np.nan
        if is_count:
            a = x[:, 1] == 0
            rates = [y[i].sum() / area[i].sum() for i in (a, ~a)]
            beta = np.zeros(x.shape[1])
            beta[:2] = np.log(rates[0]), np.log(rates[1] / rates[0])
            offset = np.log(area)
            for stage in (0, 1):
                if stage == 0:
                    alpha = 0.
                else:
                    alpha = max(0., float(((y - mu)**2 - mu).sum() / (mu @ mu)))
                    if alpha < 1e-10:
                        alpha = 0.
                        break
                for _ in range(100):
                    mu = np.exp(offset + x @ beta)
                    w = mu / (1 + alpha * mu)
                    step = np.linalg.solve(x.T @ (w[:, None] * x), x.T @ ((y - mu) / (1 + alpha * mu)))
                    if np.max(np.abs(step)) < 1e-9:
                        break
                    beta += step / max(1., np.max(np.abs(x @ step)) / 2.)
                else:
                    raise ArithmeticError("not_converged")
            score = (y - mu) / (1 + alpha * mu)
        else:
            # 直接在 0–100 尺度拟合，允许真实的 0% 和 100%。
            beta = np.linalg.lstsq(x, y, rcond=None)[0]
            score, w = y - x @ beta, np.ones(len(y))
        hessian = x.T @ (w[:, None] * x)
        if np.linalg.cond(hessian) > 1e12:
            raise ArithmeticError("ill_conditioned")
        influence = x @ np.linalg.inv(hessian)
        h = w * (influence * x).sum(axis=1)
        if h.max() >= 1 - 1e-8:
            raise ArithmeticError("high_leverage")
        se = np.linalg.norm(influence[:, 1] * score / (1 - h))
        if not np.isfinite(se) or se < 1e-12:
            raise ArithmeticError("degenerate_variance")
        df = len(y) - x.shape[1]
        half = t_dist.ppf(0.975, df) * se
        estimates = beta[1] + np.array([0., -half, half])
        if is_count:
            estimates = np.exp(estimates)
        if not np.isfinite(estimates).all():
            raise ArithmeticError("nonfinite_estimates")
        return dict(alpha_nb2=alpha, effect=estimates[0], ci_low=estimates[1], ci_high=estimates[2],
                    p_raw=2 * t_dist.sf(abs(beta[1] / se), df), status="ok")

    rows = []
    for (fam, feat), s in data.groupby(["family", "feature"], observed=True, sort=False):
        if s.kind.nunique(dropna=False) != 1 or not s.kind.isin(["count", "percent"]).all():
            raise ValueError(f"7c 无法识别 {fam}/{feat} 的结局类型。")
        count = s.kind.iloc[0] == "count"
        y0 = pd.to_numeric(s.value, errors="coerce").to_numpy(float, na_value=np.nan)
        purity = pd.to_numeric(s.purity, errors="coerce").to_numpy(float, na_value=np.nan)
        area = pd.to_numeric(s.exposure, errors="coerce").to_numpy(float, na_value=np.nan) if count else np.ones(len(s))
        ok = np.isfinite(y0) & (y0 >= 0) & (purity >= 0) & (purity <= 1)
        ok &= (np.isfinite(area) & (area > 0) & (y0 == np.rint(y0))) if count else (y0 <= 100)
        for g1, g2 in combinations(groups, 2):
            use = ok & s.group.isin([g1, g2]).to_numpy(bool)
            b = s.group[use].eq(g2).to_numpy(bool)
            z, y = purity[use], y0[use]
            n1, n2 = int((~b).sum()), int(b.sum())
            low = high = np.nan
            if min(n1, n2) > 0:
                low, high = max(z[~b].min(), z[b].min()), min(z[~b].max(), z[b].max())
            shared = (z >= low) & (z <= high)
            m1, m2 = int((shared & ~b).sum()), int((shared & b).sum())
            for model in ("unadjusted", "adjusted"):
                adj = model == "adjusted"
                row = dict(family=fam, feature=feat, kind=s.kind.iloc[0], group1=g1, group2=g2,
                           model=model, n1=n1, n2=n2, overlap_low=low, overlap_high=high,
                           n1_overlap=m1, n2_overlap=m2, df_resid=len(y) - 2 - int(adj),
                           method="NB2_MoM_offset_HC3" if count else "OLS_HC3",
                           effect_scale="IRR" if count else "percentage_points")
                rows.append(row)
                if min(n1, n2) < min_n or row["df_resid"] < 2:
                    row["status"] = "too_few_units"
                elif count and min(y[b].sum(), y[~b].sum()) == 0:
                    row["status"] = "zero_count_group"
                elif adj and np.ptp(z) < 1e-9:
                    row["status"] = "constant_purity"
                elif adj and (high <= low or min(m1, m2) < 2):
                    row["status"] = "insufficient_purity_overlap"
                else:
                    x = np.column_stack((np.ones(len(y)), b))
                    if adj:
                        x = np.column_stack((x, (z - z.mean()) / z.std()))
                    try:
                        with np.errstate(over="raise", divide="raise", invalid="raise"):
                            row.update(fit(x, y, area[use], count))
                    except (np.linalg.LinAlgError, FloatingPointError):
                        row["status"] = "singular_or_unstable"
                    except ArithmeticError as err:
                        row["status"] = str(err)
    out = pd.DataFrame(rows, columns=cols)
    for _, block in out.groupby(["family", "model"], sort=False):
        out.loc[block.index, "p_adj"] = fdr_correct(block)["p_adj"]
    return out


def _tme_sensitivity():
    # 按结局选择同范围的纯度。计数用每位患者合计的原始细胞数和真实暴露面积，不回归密度比值。
    parts = []
    def add(z, family, key, feature, value, base, kind):
        if z.empty:
            return
        a = pd.DataFrame(dict(unit_id=z[key], group=z["group"], family=family, feature=z[feature],
                              value=z[value], kind=kind, exposure=z["tma_area_mm2"] if kind == "count" else np.nan))
        a["unit_type"] = _tme_unit if base is purity_3b else UNIT
        a["source"] = "abundance_cores" if base is purity_3b else "area_mesh"
        a["purity"] = a.unit_id.map(base.purity)
        a["purity_status"] = a.unit_id.map(base.status)
        parts.append(a)

    for table, family in [(res_3c, "All_niche_cell_share"),
                          (res_3d_celltype, "Non_tumor_celltype_share"),
                          (res_3d_non_tumor_niche, "Non_tumor_niche_share"),
                          (res_3d_tme_niche, "TME_niche_cell_share")]:
        add(table, family, "unit_id", "feature", "percent", purity_3b, "percent")
    add(area_compare, "All_niche_area_share", UNIT, "niche", "area_fraction_percent", purity_7b, "percent")
    add(res_7b, "TME_niche_area_share", "unit_id", "feature", "percent", purity_7b, "percent")
    add(area_compare, "Niche_density", UNIT, "niche", "n_niche_cells", purity_7b, "count")
    # 避免用 Epithelial 比例直接校正 Epithelial 自身计数。
    _, non = _tme_cell_flags(stats_overall["celltype"])
    add(stats_overall.loc[non], "Non_tumor_celltype_density", UNIT, "celltype", "n_cells", purity_7b, "count")
    z = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame(columns=[
        "unit_id", "group", "family", "feature", "value", "kind", "exposure", "unit_type", "source", "purity", "purity_status"])
    z.to_csv(OUT_7C / "model_inputs.csv", index=False)
    groups = list(dict.fromkeys(_tme_groups + group_order))
    models = _tme_models(z, groups)
    if len(models):
        lookup = z.drop_duplicates("family").set_index("family")
        for col in ("unit_type", "source"):
            models[col] = models.family.map(lookup[col])
        models["significance"] = models.p_adj.map(p_to_star)
    models.to_csv(OUT_7C / "unadjusted_vs_purity_adjusted_FDR.csv", index=False)
    overlap = models.loc[models.model.eq("adjusted"), [
        "family","feature","group1","group2","n1","n2","overlap_low","overlap_high",
        "n1_overlap","n2_overlap","status"]]
    overlap.to_csv(OUT_7C / "purity_overlap_and_QC.csv", index=False)
    _tme_plot_effects(models, groups, OUT_7C)
    print("[7c] 各模型状态汇总。未通过纯度重叠或数据质量检查的调整模型不报告推断值。")
    display(models.groupby(["model", "status"]).size().rename("n_models").reset_index())
    return models


res_7c = _tme_sensitivity()
_tme_manifest = dict(
    tumor_key=CELLTYPE_KEY, tumor_labels=list(TUMOR_CELL_LABELS), ignored_labels=list(TME_UNCERTAIN),
    niche_key=NICHE_KEY, requested_tumor_niches=list(TUMOR_NICHES), tumor_niches=_tumor_cn, tme_niches=_tme_cn,
    min_label_coverage=TME_MIN_LABEL_COVERAGE, min_tme_cells=TME_MIN_CELLS, min_tme_area_mm2=TME_MIN_AREA_MM2,
    abundance_unit=_tme_unit, area_unit=UNIT, min_replicates=MIN_REPLICATES,
    purity="configured tumor cells / all eligible cells", area_proxy="sum of tumor-dominant CN areas / total TMA area",
    roe="unit proportion / pooled proportion in QC-passing units; zero if observed=0 and expected>0",
    tests="Kruskal-Wallis (3+ groups), two-sided Mann-Whitney U (2 groups), BH separately per table",
    sensitivity="pairwise group2 vs group1, complete cases common to both models, BH within outcome family and model",
    counts="NB2 with log(area_mm2) offset; Poisson if moment dispersion is zero; HC3, approximate t",
    percentages="OLS on 0-100 scale; HC3, approximate t", confidence_level=0.95,
    overlap="positive shared interval and at least two observations per group in it, no trimming")
with open(OUT_TME / "analysis_settings.json", "w", encoding="utf-8") as _tme_fp:
    json.dump(_tme_manifest, _tme_fp, indent=2, ensure_ascii=False, default=str)
print("[3b–7c] 补充分析输出", OUT_TME)


# %% 8. [Item 6] Niche-to-Niche Spatial Interface / Adjacency Enrichment Across Clinical Groups
if not all(k in globals() for k in ("OUT_M2", "adata_m2", "COLOR_STORE", "_analysis_obs", "_cohort_mask", "_neighborhood_counts")):
    raise RuntimeError("请先在同一 Python 会话中运行配套的第 0–7 节，再运行第 8–10 节。")

OUT_INTERFACE = OUT_M2 / "06_niche_interface_interaction"
OUT_INTERFACE.mkdir(parents=True, exist_ok=True)

INTERFACE_RADIUS_UM = 40.0        # 推荐 20 或 40 μm（相邻 1-2 层细胞接触界面）
INTERFACE_MIN_NICHE_EDGES = 20    # 单个样本/患者内某 Niche 总边数低于此阈值时，不计算其 O/E
INTERFACE_PSEUDOCOUNT = 1.0       # O/E 计算平滑伪计数
INTERFACE_TOP_BOXPLOTS = 8        # 额外绘制组间差异最显著的前 N 对跨 Niche 界面箱线图


def _color_ticks(ticks, palette):
    """只给分类标签上色，连续数值仍使用各热图的原色阶。"""
    for tick in ticks:
        if tick.get_text() in palette:
            tick.set_color(palette[tick.get_text()])
            tick.set_fontweight("bold")


def _collect_unit_niche_edge_matrices(
    adata, sample_key, group_key, niche_key, patient_key,
    tech_key, tech_filter, group_order, niches, radius_um,
    partition_key="spatial_group", spatial_key="spatial_um",
):
    """
    向量化统计每个独立统计单位（患者或 spot）的 Niche x Niche 对称接触边计数矩阵 C。
    对称约定：无向边 (u, v) 若属于同一 Niche i，则 C[i, i] += 2；若分属 i != j，则 C[i, j] += 1, C[j, i] += 1。
    该约定与 O^T A O 完全一致，满足行和 d_i = sum_j C[i, j] 且总度数 M = sum_i d_i = 2|E|。
    """
    n_obs = adata.n_obs
    n_k = len(niches)
    niche_to_idx = {n: i for i, n in enumerate(niches)}

    obs = _analysis_obs(adata, sample_key, group_key, niche_key, patient_key, tech_key, tech_filter, group_order)
    cohort = _cohort_mask(obs, sample_key, group_key, patient_key, tech_key, tech_filter, group_order)
    sample_s, group_s, niche_s = obs[sample_key], obs[group_key], obs[niche_key]
    valid_idx = np.flatnonzero((cohort & niche_s.isin(niches)).to_numpy(dtype=bool))
    if not len(valid_idx) or not n_k:
        return np.zeros((0, n_k, n_k), dtype=np.int64), pd.DataFrame(columns=["spot_id", "group", "n_spots"]), "spot_id", False

    # 唯一 spot 与统计单位（患者优先）
    if tech_key in obs and obs[tech_key].iloc[valid_idx].nunique(dropna=False) > 1:
        spot_all = obs[tech_key].fillna("NA") + "__" + sample_s.fillna("")
    else:
        spot_all = sample_s.fillna("")
    patient_all = obs[patient_key] if patient_key else spot_all

    part_all = (
        adata.obs[partition_key].astype("string").str.strip().fillna("")
        if partition_key in adata.obs else spot_all
    )

    meta_cells = pd.DataFrame({
        "spot_id": spot_all.iloc[valid_idx].to_numpy(),
        "patient_id": patient_all.iloc[valid_idx].to_numpy(),
        "group": group_s.iloc[valid_idx].to_numpy(),
        "partition": part_all.iloc[valid_idx].to_numpy(),
    })
    if meta_cells.groupby("spot_id")[["patient_id", "group"]].nunique().gt(1).any().any():
        raise ValueError("同一 spot_id 存在冲突的 patient_id 或临床分组。")
    if meta_cells.groupby("patient_id")["group"].nunique().gt(1).any():
        raise ValueError("同一患者归属多个临床分组，请使用配对设计。")

    has_repeats = bool((meta_cells.groupby("patient_id")["spot_id"].nunique() > 1).any())
    unit_col = "patient_id" if has_repeats else "spot_id"

    unit_meta = (
        meta_cells[[unit_col, "group"]]
        .drop_duplicates(unit_col)
        .sort_values(unit_col)
        .reset_index(drop=True)
    )
    unit_meta["n_spots"] = unit_meta[unit_col].map(meta_cells.groupby(unit_col)["spot_id"].nunique()).astype(int)
    unit_names = unit_meta[unit_col].to_numpy()
    unit_to_code = {u: i for i, u in enumerate(unit_names)}
    n_units = len(unit_names)

    # 细胞级编码数组（长度为 adata.n_obs）
    cell_niche_code = niche_s.map(niche_to_idx).fillna(-1).to_numpy(dtype=np.int32)
    cell_unit_code = np.full(n_obs, -1, dtype=np.int32)
    cell_unit_code[valid_idx] = meta_cells[unit_col].map(unit_to_code).to_numpy(dtype=np.int32)

    # 分区名可在不同切片重复。即便属于同一患者，也禁止跨 spot 连边。
    part_codes_valid = meta_cells.groupby(["spot_id", "partition"], sort=False).ngroup().to_numpy()
    cell_part_code = np.full(n_obs, -1, dtype=np.int32)
    cell_part_code[valid_idx] = part_codes_valid.astype(np.int32)

    conn_key = f"r{int(round(radius_um))}um_connectivities"
    C_units = np.zeros((n_units, n_k, n_k), dtype=np.int64)

    if float(radius_um).is_integer() and conn_key in adata.obsp:
        print(f"[Step 8] 直接复用空间图: adata.obsp[{conn_key!r}]")
        A = sparse.csr_matrix(adata.obsp[conn_key])
        # 强制二值对称并去对角线，避免有向图或不对称权重影响计数
        A = (A > 0).astype(np.int8)
        coo = sparse.triu(A.maximum(A.T), k=1, format="coo")
        r_idx, c_idx = coo.row, coo.col
        keep_e = (
            (cell_unit_code[r_idx] >= 0)
            & (cell_unit_code[r_idx] == cell_unit_code[c_idx])
            & (cell_part_code[r_idx] == cell_part_code[c_idx])
        )
        r_idx, c_idx = r_idx[keep_e], c_idx[keep_e]
        u_e = cell_unit_code[r_idx]
        ni = cell_niche_code[r_idx]
        nj = cell_niche_code[c_idx]
        # 每条无向边双向计入：对角线 +2，非对角线 (i,j) 与 (j,i) 各 +1
        flat_ij = (u_e * n_k + ni) * n_k + nj
        flat_ji = (u_e * n_k + nj) * n_k + ni
        counts_flat = np.bincount(flat_ij, minlength=n_units * n_k * n_k) + np.bincount(flat_ji, minlength=n_units * n_k * n_k)
        C_units = counts_flat.reshape(n_units, n_k, n_k)
    else:
        print(f"[Step 8] 未找到 obsp[{conn_key!r}]，使用 cKDTree 按分区即时构建 {radius_um:g} μm 邻接边...")
        if spatial_key not in adata.obsm:
            raise KeyError(f"缺少 adata.obsm[{spatial_key!r}]，无法构建空间图。")
        xy = np.asarray(adata.obsm[spatial_key], dtype=np.float64)[:, :2]
        for _, grp_pos in pd.Series(valid_idx).groupby(cell_part_code[valid_idx], sort=False):
            pos = grp_pos.to_numpy(dtype=np.int64)
            if len(pos) < 2:
                continue
            pos = pos[np.isfinite(xy[pos]).all(axis=1)]
            if len(pos) < 2:
                continue
            pairs = cKDTree(xy[pos]).query_pairs(r=float(radius_um), output_type="ndarray")
            if len(pairs) == 0:
                continue
            r_idx = pos[pairs[:, 0]]
            c_idx = pos[pairs[:, 1]]
            u_e = cell_unit_code[r_idx]
            ni = cell_niche_code[r_idx]
            nj = cell_niche_code[c_idx]
            np.add.at(C_units, (u_e, ni, nj), 1)
            np.add.at(C_units, (u_e, nj, ni), 1)

    return C_units, unit_meta, unit_col, has_repeats


def analyze_niche_interfaces(
    adata, color_store,
    sample_key=SAMPLE_KEY, group_key=GROUP_KEY, niche_key=NICHE_KEY,
    patient_key=PATIENT_KEY, tech_key=TECH_KEY, tech_filter=ABUNDANCE_TECH_FILTER,
    group_order=GROUP_ORDER, niches=NICHES,
    radius_um=INTERFACE_RADIUS_UM, min_niche_edges=INTERFACE_MIN_NICHE_EDGES,
    pseudocount=INTERFACE_PSEUDOCOUNT, min_replicates=MIN_REPLICATES,
    alpha_fdr=ALPHA_FDR, top_boxplots=INTERFACE_TOP_BOXPLOTS,
    show_plots=SHOW_PLOTS, output_dir=OUT_INTERFACE,
):
    """
    计算每个样本/患者的 Niche-to-Niche 空间接触频率与度校正 log2(O/E)，
    检验跨临床亚型的空间界面重组，并绘制分亚型热图、亚型差值显著性热图及 Top 界面箱线图。
    """
    out_path = Path(output_dir)
    out_path.mkdir(parents=True, exist_ok=True)
    if radius_um <= 0 or min_niche_edges < 1 or pseudocount <= 0:
        raise ValueError("界面半径与伪计数须为正，min_niche_edges 至少为 1。")

    C_units, unit_meta, unit_col, has_repeats = _collect_unit_niche_edge_matrices(
        adata, sample_key, group_key, niche_key, patient_key,
        tech_key, tech_filter, group_order, niches, radius_um,
    )
    n_units, n_k, _ = C_units.shape
    seen_groups = sorted(unit_meta["group"].astype(str).unique().tolist())
    g_order = seen_groups if group_order is None else [str(g).strip() for g in group_order if str(g).strip() in seen_groups]

    unit_label = "Patient" if has_repeats else "Spot"
    print(f"[Step 8] 界面分析统计单位: {unit_col} (n={n_units}) | 半径={radius_um:g} μm | 分组={g_order}")

    # 1. 计算每个单位的 O/E、log2(O/E) 与定向接触比例 (%)
    undir_rows, dir_rows = [], []
    for ui in range(n_units):
        uid = str(unit_meta.loc[ui, unit_col])
        grp = str(unit_meta.loc[ui, "group"])
        C = C_units[ui].astype(float)
        deg = C.sum(axis=1)
        M = float(deg.sum())
        # 无边的单位保留在 QC 表中，O/E 与接触比例均记为缺失。
        E = np.outer(deg, deg) / M if M > 0 else np.zeros_like(C)
        oe = (C + pseudocount) / (E + pseudocount)
        log2_oe = np.log2(oe)

        # 定向接触比例：从 Niche i 出发的边中，连向 Niche j 的比例 (%)
        for i in range(n_k):
            for j in range(n_k):
                share_pct = 100.0 * C[i, j] / deg[i] if deg[i] >= min_niche_edges else np.nan
                dir_rows.append({
                    unit_col: uid, "group": grp,
                    "source_niche": niches[i], "target_niche": niches[j],
                    "is_self": bool(i == j),
                    "edge_count": int(C[i, j]), "source_degree": int(deg[i]),
                    "contact_share_percent": share_pct,
                })

        # 无向唯一界面对 (i <= j) 的度校正 log2(O/E)
        for i in range(n_k):
            for j in range(i, n_k):
                pass_qc = bool(deg[i] >= min_niche_edges and deg[j] >= min_niche_edges)
                undir_rows.append({
                    unit_col: uid, "group": grp,
                    "niche1": niches[i], "niche2": niches[j],
                    "pair": f"{niches[i]} <-> {niches[j]}",
                    "is_self": bool(i == j),
                    "obs_directed_edges": int(C[i, j]),
                    "exp_directed_edges": float(E[i, j]),
                    "deg1": int(deg[i]), "deg2": int(deg[j]),
                    "pass_qc": pass_qc,
                    "oe_ratio": float(oe[i, j]) if pass_qc else np.nan,
                    "log2_oe": float(log2_oe[i, j]) if pass_qc else np.nan,
                })

    undir_df = pd.DataFrame(undir_rows)
    dir_df = pd.DataFrame(dir_rows)
    if not undir_df.empty:
        undir_df.to_csv(out_path / f"unit_niche_interface_log2OE_r{radius_um:g}um.csv", index=False)
        dir_df.to_csv(out_path / f"unit_niche_directed_contact_share_r{radius_um:g}um.csv", index=False)
    if len(g_order) < 2 or undir_df.empty:
        print(f"[Step 8] 有效分组不足 2 组，跳过界面组间比较：{g_order}")
        return {"unit_log2oe": undir_df, "directed_share": dir_df,
                "omnibus": pd.DataFrame(columns=["is_self", "p_adj"]), "pairwise": pd.DataFrame(columns=["p_adj"])}

    # 2. 跨亚型统计检验（拆分为两个独立 FDR 家族：跨 Niche 异质界面 vs 同 Niche 自聚集度）
    omni_rows, pair_rows = [], []
    test_name = "Kruskal-Wallis" if len(g_order) > 2 else "Mann-Whitney U"

    for (n1, n2, is_self), sub in undir_df.groupby(["niche1", "niche2", "is_self"], sort=False):
        pair_lbl = f"{n1} <-> {n2}"
        fam = "self_cohesion" if is_self else "cross_niche_interface"
        vecs = {g: sub.loc[sub["group"] == g, "log2_oe"].dropna().to_numpy(dtype=float) for g in g_order}
        p_omni = np.nan
        if all(len(vecs[g]) >= min_replicates for g in g_order):
            concat = np.concatenate([vecs[g] for g in g_order])
            if np.allclose(concat, concat[0]):
                p_omni = 1.0
            elif len(g_order) == 2:
                p_omni = float(mannwhitneyu(vecs[g_order[0]], vecs[g_order[1]], alternative="two-sided").pvalue)
            else:
                p_omni = float(kruskal(*(vecs[g] for g in g_order)).pvalue)
        omni_rows.append({
            "family": fam, "niche1": n1, "niche2": n2, "pair": pair_lbl, "is_self": is_self,
            "unit": unit_col, "test": test_name,
            "n_by_group": "; ".join(f"{g}:{len(vecs[g])}" for g in g_order),
            **{f"median_{g}": float(np.median(vecs[g])) if len(vecs[g]) else np.nan for g in g_order},
            "p_raw": p_omni,
        })
        for g1, g2 in combinations(g_order, 2):
            a, b = vecs[g1], vecs[g2]
            p_p = np.nan
            if min(len(a), len(b)) >= min_replicates:
                p_p = 1.0 if np.allclose(np.r_[a, b], a[0]) else float(mannwhitneyu(a, b, alternative="two-sided").pvalue)
            pair_rows.append({
                "family": fam, "niche1": n1, "niche2": n2, "pair": pair_lbl, "is_self": is_self,
                "group1": g1, "group2": g2, "n1": len(a), "n2": len(b),
                "median1": float(np.median(a)) if len(a) else np.nan,
                "median2": float(np.median(b)) if len(b) else np.nan,
                "delta_median_2_minus_1": float(np.median(b) - np.median(a)) if len(a) and len(b) else np.nan,
                "p_raw": p_p,
            })

    omni_all = pd.concat([fdr_correct(df) for _, df in pd.DataFrame(omni_rows).groupby("family", sort=False)], ignore_index=True)
    omni_all["significance"] = omni_all["p_adj"].map(p_to_star)
    pair_all = pd.concat([fdr_correct(df) for _, df in pd.DataFrame(pair_rows).groupby("family", sort=False)], ignore_index=True)
    pair_all["significance"] = pair_all["p_adj"].map(p_to_star)

    omni_all = omni_all.sort_values(["is_self", "p_adj", "p_raw"], na_position="last").reset_index(drop=True)
    pair_all = pair_all.sort_values(["is_self", "p_adj", "p_raw"], na_position="last").reset_index(drop=True)
    omni_all.to_csv(out_path / f"Interface_log2OE_Omnibus_FDR_r{radius_um:g}um.csv", index=False)
    pair_all.to_csv(out_path / f"Interface_log2OE_Pairwise_FDR_r{radius_um:g}um.csv", index=False)

    # 3. 可视化
    if not undir_df["pass_qc"].any():
        print("[Step 8] 没有通过边数阈值的界面，已保存质控与统计表，跳过绘图。")
        return {"unit_log2oe": undir_df, "directed_share": dir_df, "omnibus": omni_all, "pairwise": pair_all}
    g_pal = resolve_palette(g_order, color_store, section="GROUP", case_insensitive=True)
    n_pal = resolve_palette(niches, color_store, section=niche_key.upper())
    with mpl.rc_context({
        "pdf.fonttype": 42, "ps.fonttype": 42,
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "axes.facecolor": "white", "figure.facecolor": "white", "axes.linewidth": 1.1,
    }):
        # 图 1：各临床亚型的对称中位 log2(O/E) 热图
        fig1, axes1 = plt.subplots(1, len(g_order), figsize=(5.2 * len(g_order) + 0.8, 4.8), squeeze=False)
        group_mats = {}
        vmax_abs = 1.0
        for g in g_order:
            mat = pd.DataFrame(np.nan, index=niches, columns=niches)
            for _, r in omni_all.iterrows():
                val = r[f"median_{g}"]
                mat.loc[r["niche1"], r["niche2"]] = val
                mat.loc[r["niche2"], r["niche1"]] = val
            group_mats[g] = mat
            fin = mat.to_numpy(dtype=float)
            fin = fin[np.isfinite(fin)]
            if len(fin):
                vmax_abs = max(vmax_abs, float(np.percentile(np.abs(fin), 95)))
        vmax_abs = float(np.clip(vmax_abs, 1.0, 3.0))

        for gi, g in enumerate(g_order):
            ax = axes1[0, gi]
            sns.heatmap(
                group_mats[g], ax=ax, cmap="RdBu_r", center=0.0, vmin=-vmax_abs, vmax=vmax_abs,
                annot=True, fmt=".2f", annot_kws={"size": 7.8},
                linewidths=0.45, linecolor="white", square=True,
                cbar=(gi == len(g_order) - 1),
                cbar_kws={"label": "Median log2(O/E)", "shrink": 0.82},
            )
            ax.set_title(f"{g} (r = {radius_um:g} μm)", color=g_pal[g], fontsize=11.5, fontweight="bold")
            ax.set_xticklabels(ax.get_xticklabels(), rotation=45, ha="right", fontsize=8.8)
            ax.set_yticklabels(ax.get_yticklabels(), rotation=0, fontsize=8.8 if gi == 0 else 0)
            if gi > 0:
                ax.set_yticks([])
            _color_ticks(ax.get_xticklabels() + ax.get_yticklabels(), n_pal)
        fig1.suptitle(
            f"Niche-to-Niche Spatial Adjacency Preference ({unit_label}-level Median log2 O/E)\n"
            "(>0: enriched contact / cohesion; <0: spatial avoidance)",
            fontsize=12.5, fontweight="bold", y=1.04,
        )
        fig1.tight_layout()
        fig1.savefig(out_path / f"Interface_log2OE_ByGroup_Heatmaps_r{radius_um:g}um.pdf", bbox_inches="tight")
        if show_plots:
            plt.show()
        plt.close(fig1)

        # 图 2：组间两两差值热图（Delta median log2 O/E + BH-FDR 星号）
        g_pairs = list(combinations(g_order, 2))
        fig2, axes2 = plt.subplots(1, len(g_pairs), figsize=(5.2 * len(g_pairs) + 0.8, 4.9), squeeze=False)
        for pi, (g1, g2) in enumerate(g_pairs):
            ax = axes2[0, pi]
            sub_p = pair_all[(pair_all["group1"] == g1) & (pair_all["group2"] == g2)]
            d_mat = pd.DataFrame(np.nan, index=niches, columns=niches)
            a_mat = pd.DataFrame("", index=niches, columns=niches, dtype=object)
            for _, r in sub_p.iterrows():
                n1, n2 = r["niche1"], r["niche2"]
                delta = r["delta_median_2_minus_1"]
                star = r["significance"] if r["significance"] != "ns" else ("·" if pd.notna(r["p_raw"]) and r["p_raw"] < 0.05 else "")
                txt = f"{delta:+.2f}\n{star}".strip() if pd.notna(delta) else ""
                d_mat.loc[n1, n2] = delta
                d_mat.loc[n2, n1] = delta
                a_mat.loc[n1, n2] = txt
                a_mat.loc[n2, n1] = txt
            sns.heatmap(
                d_mat, ax=ax, cmap="PuOr_r", center=0.0, vmin=-1.5, vmax=1.5,
                annot=a_mat, fmt="", annot_kws={"size": 7.2, "weight": "bold"},
                linewidths=0.45, linecolor="white", square=True,
                cbar=(pi == len(g_pairs) - 1),
                cbar_kws={"label": "Δ Median log2(O/E)", "shrink": 0.82},
            )
            ax.set_title(f"{g2} minus {g1}", fontsize=11.5, fontweight="bold")
            ax.set_xticklabels(ax.get_xticklabels(), rotation=45, ha="right", fontsize=8.8)
            ax.set_yticklabels(ax.get_yticklabels(), rotation=0, fontsize=8.8 if pi == 0 else 0)
            if pi > 0:
                ax.set_yticks([])
            _color_ticks(ax.get_xticklabels() + ax.get_yticklabels(), n_pal)
        fig2.suptitle(
            f"Differential Niche-to-Niche Interface Remodeling ({unit_label}-level, r={radius_um:g} μm)\n"
            "(* / ** / ***: BH-FDR < 0.05 / 0.01 / 0.001; ·: nominal P < 0.05; NA: not tested)",
            fontsize=12.2, fontweight="bold", y=1.05,
        )
        fig2.tight_layout()
        fig2.savefig(out_path / f"Interface_log2OE_Delta_Heatmaps_r{radius_um:g}um.pdf", bbox_inches="tight")
        if show_plots:
            plt.show()
        plt.close(fig2)

        # 图 3：Top 差异跨 Niche 界面的箱线图
        cross_top = omni_all.loc[(~omni_all["is_self"]) & omni_all["p_raw"].notna()].head(int(top_boxplots))
        if len(cross_top):
            ncols = min(4, len(cross_top))
            nrows = int(np.ceil(len(cross_top) / ncols))
            fig3, axes3 = plt.subplots(nrows, ncols, figsize=(3.9 * ncols, 4.3 * nrows), squeeze=False)
            for idx_p, (_, prow) in enumerate(cross_top.iterrows()):
                ax = axes3.flat[idx_p]
                pair_lbl = prow["pair"]
                sub = undir_df.loc[undir_df["pair"] == pair_lbl].dropna(subset=["log2_oe"])
                sns.boxplot(
                    data=sub, x="group", y="log2_oe", order=g_order,
                    hue="group", hue_order=g_order, palette=g_pal,
                    dodge=False, legend=False, showfliers=False, width=0.5,
                    linewidth=1.15, saturation=1, ax=ax,
                )
                sns.stripplot(data=sub, x="group", y="log2_oe", order=g_order, color="#253241", size=3.8, jitter=0.16, alpha=0.82, ax=ax)
                ax.axhline(0.0, ls="--", lw=0.9, color="#777777", alpha=0.75)

                ann = pair_all[(pair_all["pair"] == pair_lbl) & pair_all["p_adj"].notna() & (pair_all["p_adj"] < alpha_fdr)]
                ymax = float(sub["log2_oe"].max()) if len(sub) else 1.0
                ymin = float(sub["log2_oe"].min()) if len(sub) else -1.0
                span = max(ymax - ymin, 0.8)
                cur_y = ymax + span * 0.1
                for _, arow in ann.iterrows():
                    x1, x2 = g_order.index(arow["group1"]), g_order.index(arow["group2"])
                    bh = span * 0.03
                    ax.plot([x1, x1, x2, x2], [cur_y, cur_y + bh, cur_y + bh, cur_y], lw=1.05, c="#20262F")
                    ax.text((x1 + x2) / 2.0, cur_y + bh + span * 0.015, f"{arow['significance']} q={arow['p_adj']:.2g}", ha="center", va="bottom", fontsize=8.0)
                    cur_y += span * 0.22
                ax.set_ylim(ymin - span * 0.08, max(ymax + span * 0.2, cur_y + span * 0.08))
                ax.set_title(f"{pair_lbl}\nFDR={prow['p_adj']:.2e} (P={prow['p_raw']:.2e})", fontsize=9.3, fontweight="bold")
                ax.set(xlabel="", ylabel="log2(O/E)" if idx_p % ncols == 0 else "")
                ax.tick_params(axis="x", rotation=22)
                ax.spines[["top", "right"]].set_visible(False)
            for ax in axes3.flat[len(cross_top):]:
                ax.set_visible(False)
            fig3.suptitle(f"Top Differential Cross-Niche Interfaces ({unit_label}-level, r={radius_um:g} μm)", fontsize=13.2, fontweight="bold", y=1.01)
            fig3.tight_layout()
            fig3.savefig(out_path / f"Interface_TopCrossNiche_Boxplots_r{radius_um:g}um.pdf", bbox_inches="tight")
            if show_plots:
                plt.show()
            plt.close(fig3)

    print(f"[Step 8] Niche 界面互作分析完成，输出目录: {out_path}")
    return {"unit_log2oe": undir_df, "directed_share": dir_df, "omnibus": omni_all, "pairwise": pair_all}


res_interface = analyze_niche_interfaces(adata_m2, COLOR_STORE)
if not res_interface["omnibus"].empty:
    display(res_interface["omnibus"].loc[~res_interface["omnibus"]["is_self"]].head(12))


# %% 9. [Item 7] Subtype-Stratified Niche Composition Stability & Within-Niche Shift Check
OUT_STABILITY = OUT_M2 / "07_niche_composition_stability"
OUT_STABILITY.mkdir(parents=True, exist_ok=True)

STABILITY_MIN_NICHE_CELLS_PER_UNIT = 20  # 每个单位内该 Niche 至少含 20 个细胞才计入该单位的组成谱


def _profile_similarity_metrics(p_pct, q_pct, celltypes):
    """比较两个百分比组成向量 p_pct, q_pct：返回 Cosine、Pearson r、TVD(%)、最大单类型偏移。"""
    p = np.asarray(p_pct, dtype=float)
    q = np.asarray(q_pct, dtype=float)
    norm_p, norm_q = np.linalg.norm(p), np.linalg.norm(q)
    cos = float(np.dot(p, q) / (norm_p * norm_q)) if (norm_p > 1e-12 and norm_q > 1e-12) else np.nan
    if len(p) >= 2 and np.std(p) > 1e-12 and np.std(q) > 1e-12:
        pear = float(np.corrcoef(p, q)[0, 1])
    else:
        pear = np.nan
    diff = q - p
    tvd = float(0.5 * np.abs(diff).sum())  # 0-100%，表示总组成偏移比例
    max_idx = int(np.argmax(np.abs(diff)))
    return cos, pear, tvd, float(np.abs(diff[max_idx])), str(celltypes[max_idx]), float(diff[max_idx])


def analyze_niche_composition_stability(
    adata, color_store,
    sample_key=SAMPLE_KEY, group_key=GROUP_KEY, niche_key=NICHE_KEY,
    celltype_key=CELLTYPE_KEY, patient_key=PATIENT_KEY,
    tech_key=TECH_KEY, tech_filter=ABUNDANCE_TECH_FILTER,
    group_order=GROUP_ORDER, niches=NICHES,
    min_niche_cells_per_unit=STABILITY_MIN_NICHE_CELLS_PER_UNIT,
    min_replicates=MIN_REPLICATES, show_plots=SHOW_PLOTS,
    output_dir=OUT_STABILITY,
):
    """
    分临床亚型核查每个 Niche 的组成稳定性（Focal 中心组成 + 0-80 μm 邻域组成）：
    1) 输出按单位等权平均的 (Niche x Subtype) 组成谱，避免超大样本主导亚型均值。
    2) 计算亚型两两之间的 Cosine 相似度、Pearson r 与 TVD 漂移 (%)，描述 Niche 组成的跨亚型一致性。
    3) 在单位级别检验每个 Niche 内各细胞类型占比的亚型差异（BH-FDR），识别可能的组成差异。
    """
    out_path = Path(output_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    obs = _analysis_obs(adata, sample_key, group_key, niche_key, patient_key, tech_key, tech_filter, group_order)
    cohort = _cohort_mask(obs, sample_key, group_key, patient_key, tech_key, tech_filter, group_order)
    ct_canon = canonicalize_labels(adata.obs[celltype_key], color_store, section="CELLTYPE")
    celltypes = sorted(ct_canon.loc[cohort].dropna().unique().tolist())
    valid = cohort & obs[niche_key].isin(niches) & ct_canon.notna()
    valid_idx = np.flatnonzero(valid.to_numpy(dtype=bool))
    spot_vec = obs[sample_key].iloc[valid_idx]
    if tech_key in obs and obs[tech_key].iloc[valid_idx].nunique(dropna=False) > 1:
        spot_vec = obs[tech_key].iloc[valid_idx].fillna("NA") + "__" + spot_vec
    cell_df = pd.DataFrame({
        "spot_id": spot_vec.to_numpy(),
        "patient_id": obs[patient_key].iloc[valid_idx].to_numpy() if patient_key else spot_vec.to_numpy(),
        "group": obs[group_key].iloc[valid_idx].to_numpy(),
        "niche": obs[niche_key].iloc[valid_idx].to_numpy(),
        "celltype": ct_canon.iloc[valid_idx].astype(str).to_numpy(),
    })
    if cell_df.groupby("spot_id")[["patient_id", "group"]].nunique().gt(1).any().any():
        raise ValueError("同一 spot_id 存在冲突的 patient_id 或临床分组。")
    if cell_df.groupby("patient_id")["group"].nunique().gt(1).any():
        raise ValueError("同一患者归属多个临床分组，请使用配对设计。")
    has_repeats = bool((cell_df.groupby("patient_id")["spot_id"].nunique() > 1).any())
    unit_col = "patient_id" if has_repeats else "spot_id"
    unit_label = "Patient" if has_repeats else "Spot"
    cell_df["unit_id"] = cell_df[unit_col]

    seen_groups = sorted(cell_df["group"].astype(str).unique().tolist())
    g_order = seen_groups if group_order is None else [str(g).strip() for g in group_order if str(g).strip() in seen_groups]
    if len(g_order) < 2:
        print(f"[Step 9] 有效分组不足 2 组，跳过跨亚型稳定性比较：{g_order}")
        return {"stability": pd.DataFrame(columns=["comparison"]), "shift_omnibus": pd.DataFrame(columns=["p_adj"]),
                "shift_pairwise": pd.DataFrame(columns=["p_adj"]), "unit_focal": pd.DataFrame(), "unit_neighborhood": pd.DataFrame()}

    # 1. 计算单位级 Focal 组成 (%)
    focal_unit_cnt = (
        cell_df.groupby(["unit_id", "group", "niche", "celltype"], observed=True)
        .size().unstack(fill_value=0).reindex(columns=celltypes, fill_value=0)
    )
    focal_unit_tot = focal_unit_cnt.sum(axis=1)
    focal_unit_pct = focal_unit_cnt.div(focal_unit_tot.replace(0, np.nan), axis=0) * 100.0
    focal_unit_pct["n_niche_cells"] = focal_unit_tot
    focal_unit_pct = focal_unit_pct.loc[focal_unit_pct["n_niche_cells"] >= min_niche_cells_per_unit].reset_index()

    # 2. 计算单位级 Neighborhood 组成 (%)（优先 0-80 μm 累计图，否则用归一化 4 环均值）
    if "r80um_connectivities" in adata.obsp:
        cum_nb = _neighborhood_counts(adata, valid_idx, ct_canon, celltypes, obs, sample_key, tech_key)
        nb_cell_df = pd.DataFrame(cum_nb, columns=celltypes)
        nb_cell_df["unit_id"] = cell_df["unit_id"].to_numpy()
        nb_cell_df["group"] = cell_df["group"].to_numpy()
        nb_cell_df["niche"] = cell_df["niche"].to_numpy()
        nb_unit_sum = nb_cell_df.groupby(["unit_id", "group", "niche"], observed=True)[celltypes].sum()
        nb_unit_n = nb_cell_df.groupby(["unit_id", "group", "niche"], observed=True).size()
        nb_unit_pct = nb_unit_sum.div(nb_unit_sum.sum(axis=1).replace(0, np.nan), axis=0) * 100.0
        nb_unit_pct["n_niche_cells"] = nb_unit_n
        nb_unit_pct = nb_unit_pct.loc[nb_unit_pct["n_niche_cells"] >= min_niche_cells_per_unit].reset_index()
        nb_mode = "0-80 μm cumulative"
    elif "X_niche_features" in adata.obsm and "niche_feature_names" in adata.uns:
        feats = adata.obsm["X_niche_features"]
        X_feat = feats[valid_idx].toarray() if sparse.issparse(feats) else np.asarray(feats)[valid_idx]
        feat_names = list(adata.uns["niche_feature_names"])
        upper_to_canon = {c.upper(): c for c in celltypes}
        base_ct = [upper_to_canon.get(c.split("__")[0].strip().upper(), c.split("__")[0].strip()) for c in feat_names]
        nb_raw = pd.DataFrame(X_feat, columns=feat_names).T.groupby(base_ct).mean().T
        for ct in celltypes:
            if ct not in nb_raw.columns:
                nb_raw[ct] = 0.0
        nb_raw = nb_raw[celltypes]
        nb_raw = nb_raw.div(nb_raw.sum(axis=1).replace(0, np.nan), axis=0) * 100.0
        nb_raw["unit_id"] = cell_df["unit_id"].to_numpy()
        nb_raw["group"] = cell_df["group"].to_numpy()
        nb_raw["niche"] = cell_df["niche"].to_numpy()
        nb_unit_pct = nb_raw.groupby(["unit_id", "group", "niche"], observed=True)[celltypes].mean()
        nb_unit_pct["n_niche_cells"] = nb_raw.groupby(["unit_id", "group", "niche"], observed=True).size()
        nb_unit_pct = nb_unit_pct.loc[nb_unit_pct["n_niche_cells"] >= min_niche_cells_per_unit].reset_index()
        nb_mode = "4-ring normalized"
    else:
        nb_mode = "unavailable"
        nb_unit_pct = focal_unit_pct.iloc[:0].copy()
        print("[Step 9] 缺少邻域图和环状特征，仅分析中心细胞组成。")
    # 没有有效邻居时组成无定义，不能将全零向量当作观察值。
    nb_unit_pct = nb_unit_pct.dropna(subset=celltypes, how="all").reset_index(drop=True)

    focal_unit_pct.to_csv(out_path / "unit_focal_composition_by_niche.csv", index=False)
    nb_unit_pct.to_csv(out_path / "unit_neighborhood_composition_by_niche.csv", index=False)

    # 3. 汇总亚型均值谱 & 稳定性指标（Cosine / Pearson / TVD）& 单位级细胞类型偏移检验
    stability_rows, shift_omni_rows, shift_pair_rows = [], [], []
    profile_tables = {}
    unit_count_tables = {}
    test_name = "Kruskal-Wallis" if len(g_order) > 2 else "Mann-Whitney U"

    for layer_name, u_df in [("focal", focal_unit_pct), ("neighborhood", nb_unit_pct)]:
        grp_mean = u_df.groupby(["niche", "group"], observed=True)[celltypes].mean()
        grp_n = u_df.groupby(["niche", "group"], observed=True)["unit_id"].nunique()
        overall_mean = u_df.groupby("niche", observed=True)[celltypes].mean()
        profile_tables[layer_name] = grp_mean
        unit_count_tables[layer_name] = grp_n
        grp_mean.reset_index().to_csv(out_path / f"subtype_mean_{layer_name}_composition_by_niche.csv", index=False)

        for ni in niches:
            sub_ni = u_df.loc[u_df["niche"] == ni]
            # 亚型两两相似度
            for g1, g2 in combinations(g_order, 2):
                n1 = int(grp_n.get((ni, g1), 0))
                n2 = int(grp_n.get((ni, g2), 0))
                if n1 >= min_replicates and n2 >= min_replicates and (ni, g1) in grp_mean.index and (ni, g2) in grp_mean.index:
                    cos, pear, tvd, max_abs, top_ct, signed_d = _profile_similarity_metrics(
                        grp_mean.loc[(ni, g1), celltypes], grp_mean.loc[(ni, g2), celltypes], celltypes
                    )
                else:
                    cos, pear, tvd, max_abs, top_ct, signed_d = np.nan, np.nan, np.nan, np.nan, "", np.nan
                stability_rows.append({
                    "layer": layer_name, "niche": ni, "comparison": f"{g2} vs {g1}",
                    "group1": g1, "group2": g2, "n_units_1": n1, "n_units_2": n2,
                    "cosine_similarity": cos, "pearson_r": pear, "tvd_percent": tvd,
                    "max_abs_shift_percent": max_abs, "top_shifted_celltype": top_ct,
                    "top_shift_g2_minus_g1": signed_d,
                })

            # 各亚型与全队列均值谱的相似度（验证整体一致性）
            for g in g_order:
                ng = int(grp_n.get((ni, g), 0))
                if ng >= min_replicates and (ni, g) in grp_mean.index and ni in overall_mean.index:
                    cos, pear, tvd, max_abs, top_ct, signed_d = _profile_similarity_metrics(
                        overall_mean.loc[ni, celltypes], grp_mean.loc[(ni, g), celltypes], celltypes
                    )
                else:
                    cos, pear, tvd, max_abs, top_ct, signed_d = np.nan, np.nan, np.nan, np.nan, "", np.nan
                stability_rows.append({
                    "layer": layer_name, "niche": ni, "comparison": f"{g} vs Cohort",
                    "group1": "Cohort", "group2": g, "n_units_1": int(sub_ni["unit_id"].nunique()), "n_units_2": ng,
                    "cosine_similarity": cos, "pearson_r": pear, "tvd_percent": tvd,
                    "max_abs_shift_percent": max_abs, "top_shifted_celltype": top_ct,
                    "top_shift_g2_minus_g1": signed_d,
                })

            # 单位级 Niche 内细胞类型占比的亚型偏移检验
            for ct in celltypes:
                vecs = {g: sub_ni.loc[sub_ni["group"] == g, ct].dropna().to_numpy(dtype=float) for g in g_order}
                p_omni = np.nan
                if all(len(vecs[g]) >= min_replicates for g in g_order):
                    concat = np.concatenate([vecs[g] for g in g_order])
                    if np.allclose(concat, concat[0]):
                        p_omni = 1.0
                    elif len(g_order) == 2:
                        p_omni = float(mannwhitneyu(vecs[g_order[0]], vecs[g_order[1]], alternative="two-sided").pvalue)
                    else:
                        p_omni = float(kruskal(*(vecs[g] for g in g_order)).pvalue)
                shift_omni_rows.append({
                    "layer": layer_name, "niche": ni, "celltype": ct, "test": test_name,
                    "n_by_group": "; ".join(f"{g}:{len(vecs[g])}" for g in g_order),
                    "p_raw": p_omni,
                })
                for g1, g2 in combinations(g_order, 2):
                    a, b = vecs[g1], vecs[g2]
                    p_p = np.nan
                    if min(len(a), len(b)) >= min_replicates:
                        p_p = 1.0 if np.allclose(np.r_[a, b], a[0]) else float(mannwhitneyu(a, b, alternative="two-sided").pvalue)
                    shift_pair_rows.append({
                        "layer": layer_name, "niche": ni, "celltype": ct,
                        "group1": g1, "group2": g2, "n1": len(a), "n2": len(b),
                        "median1": float(np.median(a)) if len(a) else np.nan,
                        "median2": float(np.median(b)) if len(b) else np.nan,
                        "delta_median_2_minus_1": float(np.median(b) - np.median(a)) if len(a) and len(b) else np.nan,
                        "p_raw": p_p,
                    })

    stability_df = pd.DataFrame(stability_rows)
    shift_omni_df = pd.concat([fdr_correct(df) for _, df in pd.DataFrame(shift_omni_rows).groupby("layer", sort=False)], ignore_index=True)
    shift_omni_df["significance"] = shift_omni_df["p_adj"].map(p_to_star)
    shift_pair_df = pd.concat([fdr_correct(df) for _, df in pd.DataFrame(shift_pair_rows).groupby("layer", sort=False)], ignore_index=True)
    shift_pair_df["significance"] = shift_pair_df["p_adj"].map(p_to_star)

    stability_df.to_csv(out_path / "Niche_Subtype_Stability_Metrics.csv", index=False)
    shift_omni_df.to_csv(out_path / "WithinNiche_CelltypeShift_Omnibus_FDR.csv", index=False)
    shift_pair_df.to_csv(out_path / "WithinNiche_CelltypeShift_Pairwise_FDR.csv", index=False)

    # 4. 可视化
    result = {
        "stability": stability_df,
        "shift_omnibus": shift_omni_df,
        "shift_pairwise": shift_pair_df,
        "unit_focal": focal_unit_pct,
        "unit_neighborhood": nb_unit_pct,
    }
    if focal_unit_pct.empty and nb_unit_pct.empty:
        print("[Step 9] 没有达到细胞数阈值的单位，已保存统计表，跳过绘图。")
        return result
    g_pal = resolve_palette(g_order, color_store, section="GROUP")
    n_pal = resolve_palette(niches, color_store, section=niche_key.upper())
    ct_pal = resolve_palette(celltypes, color_store, section="CELLTYPE")
    with mpl.rc_context({
        "pdf.fonttype": 42, "ps.fonttype": 42,
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "axes.facecolor": "white", "figure.facecolor": "white", "axes.linewidth": 1.1,
    }):
        # 图 1：跨亚型稳定性总览（左：Cosine 相似度；右：TVD 漂移 %）
        pair_comps = [f"{g2} vs {g1}" for g1, g2 in combinations(g_order, 2)]
        sub_stab = stability_df.loc[stability_df["comparison"].isin(pair_comps)].copy()
        sub_stab["col_key"] = sub_stab["layer"].str.capitalize() + "\n" + sub_stab["comparison"]
        col_order = [f"{lyr}\n{cmp}" for lyr in ("Focal", "Neighborhood") for cmp in pair_comps]

        cos_piv = sub_stab.pivot(index="niche", columns="col_key", values="cosine_similarity").reindex(index=niches, columns=col_order)
        tvd_piv = sub_stab.pivot(index="niche", columns="col_key", values="tvd_percent").reindex(index=niches, columns=col_order)

        fig1, (ax1, ax2) = plt.subplots(1, 2, figsize=(max(10.5, 1.35 * len(col_order) * 2), max(4.6, 0.52 * len(niches))))
        sns.heatmap(
            cos_piv, ax=ax1, cmap="YlGnBu", vmin=0.70, vmax=1.0,
            annot=True, fmt=".3f", annot_kws={"size": 8.5, "weight": "bold"},
            linewidths=0.5, linecolor="white", cbar_kws={"label": "Cosine similarity", "shrink": 0.85},
        )
        ax1.axvline(len(pair_comps), color="#1F2933", lw=1.6)
        ax1.set(title="Cross-Subtype Profile Similarity (Cosine)", xlabel="", ylabel=niche_key)
        ax1.set_xticklabels(ax1.get_xticklabels(), rotation=30, ha="right", fontsize=8.5)
        ax1.set_yticklabels(ax1.get_yticklabels(), rotation=0, fontsize=9)
        _color_ticks(ax1.get_yticklabels(), n_pal)

        sns.heatmap(
            tvd_piv, ax=ax2, cmap="OrRd", vmin=0.0, vmax=35.0,
            annot=True, fmt=".1f", annot_kws={"size": 8.5, "weight": "bold"},
            linewidths=0.5, linecolor="white", cbar_kws={"label": "Total Variation Distance (%)", "shrink": 0.85},
        )
        ax2.axvline(len(pair_comps), color="#1F2933", lw=1.6)
        ax2.set(title="Cross-Subtype Composition Drift (TVD %)", xlabel="", ylabel="")
        ax2.set_xticklabels(ax2.get_xticklabels(), rotation=30, ha="right", fontsize=8.5)
        ax2.set_yticklabels([])
        fig1.suptitle(
            f"Niche Identity Stability Across Subtypes ({unit_label}-level, min {min_niche_cells_per_unit} cells/{unit_label})",
            fontsize=13, fontweight="bold", y=1.03,
        )
        fig1.tight_layout()
        fig1.savefig(out_path / "Niche_Stability_Cosine_TVD_Summary.pdf", bbox_inches="tight")
        if show_plots:
            plt.show()
        plt.close(fig1)

        # 图 2：分亚型拼接组成热图（左：Neighborhood %，右：Focal %，按 Niche 分块便于肉眼直查）
        row_tuples = [(ni, g) for ni in niches for g in g_order]
        nb_mat = profile_tables["neighborhood"].reindex(row_tuples)
        fo_mat = profile_tables["focal"].reindex(row_tuples)

        fig2, (ax_l, ax_r) = plt.subplots(
            1, 2, figsize=(max(12.5, len(celltypes) * 1.45), max(6.5, len(row_tuples) * 0.34)),
            constrained_layout=True,
        )
        for ax, mat, ttl in [
            (ax_l, nb_mat, f"Neighborhood composition ({nb_mode}, %)"),
            (ax_r, fo_mat, "Focal center composition (%)"),
        ]:
            sns.heatmap(
                mat, ax=ax, cmap="Reds", vmin=0, vmax=100,
                annot=True, fmt=".1f", annot_kws={"size": 7.4},
                linewidths=0.35, linecolor="white",
                cbar_kws={"label": "Mean abundance (%)", "shrink": 0.72},
            )
            # 在不同 Niche 块之间加粗分割线
            for k in range(1, len(niches)):
                ax.axhline(k * len(g_order), color="#1F2933", lw=1.5)
            ax.set_title(ttl, fontsize=12, fontweight="bold", pad=10)
            ax.set_xlabel("Cell type", fontsize=10.5, fontweight="bold")
            ax.set_ylabel("" if ax is ax_r else f"{niche_key} | {group_key}", fontsize=10.5, fontweight="bold")
            ax.set_xticklabels(ax.get_xticklabels(), rotation=40, ha="right", fontsize=9)
            _color_ticks(ax.get_xticklabels(), ct_pal)
            layer = "neighborhood" if ax is ax_l else "focal"
            labels = [f"{ni} | {g} (n={int(unit_count_tables[layer].get((ni, g), 0))})" for ni, g in row_tuples]
            ax.set_yticks(np.arange(len(row_tuples)) + 0.5)
            ax.set_yticklabels(labels, rotation=0, fontsize=8.4)
            for tick, (ni, g) in zip(ax.get_yticklabels(), row_tuples):
                tick.set_color(g_pal[g])
                tick.set_fontweight("bold")
        fig2.suptitle(f"Subtype-Stratified Niche Composition Profiles ({unit_label}-level means)", fontsize=13.5, fontweight="bold")
        fig2.savefig(out_path / "Niche_Subtype_Stratified_Dual_Heatmap.pdf", bbox_inches="tight")
        if show_plots:
            plt.show()
        plt.close(fig2)

        # 图 3：各亚型对在每个 Niche 内部的 Focal 细胞类型偏移热图（Δ median % + BH-FDR 星号）
        g_pairs = list(combinations(g_order, 2))
        focal_pair = shift_pair_df.loc[shift_pair_df["layer"] == "focal"]
        fig3, axes3 = plt.subplots(1, len(g_pairs), figsize=(max(4.8, len(celltypes) * 0.65) * len(g_pairs) + 1.0, max(4.5, 0.52 * len(niches))), squeeze=False)
        for pi, (g1, g2) in enumerate(g_pairs):
            ax = axes3[0, pi]
            sub_p = focal_pair[(focal_pair["group1"] == g1) & (focal_pair["group2"] == g2)]
            d_piv = sub_p.pivot(index="niche", columns="celltype", values="delta_median_2_minus_1").reindex(index=niches, columns=celltypes)
            s_piv = sub_p.pivot(index="niche", columns="celltype", values="significance").reindex(index=niches, columns=celltypes).fillna("NA")
            annot_m = pd.DataFrame("", index=niches, columns=celltypes, dtype=object)
            for ni in niches:
                for ct in celltypes:
                    val = d_piv.loc[ni, ct]
                    st = s_piv.loc[ni, ct]
                    if pd.notna(val):
                        annot_m.loc[ni, ct] = f"{val:+.1f}\n{st}" if st != "ns" else f"{val:+.1f}"
            sns.heatmap(
                d_piv, ax=ax, cmap="RdBu_r", center=0.0, vmin=-25.0, vmax=25.0,
                annot=annot_m, fmt="", annot_kws={"size": 7.4, "weight": "bold"},
                linewidths=0.45, linecolor="white",
                cbar=(pi == len(g_pairs) - 1),
                cbar_kws={"label": "Δ Median Focal %", "shrink": 0.85},
            )
            ax.set_title(f"{g2} minus {g1}", fontsize=11.5, fontweight="bold")
            ax.set_xticklabels(ax.get_xticklabels(), rotation=40, ha="right", fontsize=8.8)
            ax.set_yticklabels(ax.get_yticklabels() if pi == 0 else [], rotation=0, fontsize=9)
            _color_ticks(ax.get_xticklabels(), ct_pal)
            _color_ticks(ax.get_yticklabels(), n_pal)
            ax.set(xlabel="", ylabel=niche_key if pi == 0 else "")
        fig3.suptitle(
            f"Within-Niche Focal Cell-Type Compositional Shifts ({unit_label}-level)\n"
            "(* / ** / ***: BH-FDR < 0.05 / 0.01 / 0.001; NA: not tested)",
            fontsize=12.5, fontweight="bold", y=1.05,
        )
        fig3.tight_layout()
        fig3.savefig(out_path / "WithinNiche_Focal_CelltypeShift_Heatmaps_FDR.pdf", bbox_inches="tight")
        if show_plots:
            plt.show()
        plt.close(fig3)

    # 打印简明稳定性摘要
    pair_only = stability_df.loc[stability_df["comparison"].isin(pair_comps)]
    for lyr in ("focal", "neighborhood"):
        sub_l = pair_only.loc[pair_only["layer"] == lyr].dropna(subset=["cosine_similarity", "tvd_percent"])
        if sub_l.empty:
            print(f"[Step 9] {lyr.capitalize()} 无满足最小样本数的亚型对。")
            continue
        print(
            f"[Step 9] {lyr.capitalize()} 跨亚型稳定性: "
            f"median Cosine = {sub_l['cosine_similarity'].median():.3f} (min={sub_l['cosine_similarity'].min():.3f}), "
            f"median TVD = {sub_l['tvd_percent'].median():.1f}%"
        )
    print(f"[Step 9] 组成稳定性核查完成，输出目录: {out_path}")
    return result


res_stability = analyze_niche_composition_stability(adata_m2, COLOR_STORE)
if not res_stability["stability"].empty:
    display(res_stability["stability"].loc[res_stability["stability"]["group1"] != "Cohort"])
    display(res_stability["shift_omnibus"].loc[res_stability["shift_omnibus"]["p_adj"] < ALPHA_FDR].head(15))


# %% 10. Final Complete Run Manifest (All 7 Analysis Modules)
# 将实际用到的色值保留下来，便于核对哪些新标签尚未包含在用户色表中。
_color_rows = []
for _section, _labels in [
    ("GROUP", list(dict.fromkeys(res_abund["group_order"] + group_order))),
    (NICHE_KEY.upper(), NICHES + ["Unassigned"]),
    ("CELLTYPE", sorted(set(celltypes) | set(niche_heatmaps["focal_percent"].columns))),
]:
    for _label, _color in resolve_palette(_labels, COLOR_STORE, section=_section).items():
        _color_rows.append({"section": _section, "label": _label, "color": _color,
                            "in_user_mapping": _label in COLOR_MAPPING})
pd.DataFrame(_color_rows).to_csv(OUT_M2 / "COLOR_MAPPING_used.csv", index=False)

print("\n========== 02_Niche_compare.py（全 7 项比较）运行完成 ==========")
print(f"总输出根目录: {OUT_M2}")
print(f"  1) Niche 组成双热图          : {OUT_PROFILE}")
print(f"  2) Niche 细胞丰度 & CLR 检验 : {OUT_ABUND}")
print(f"  3) CLR-PCA & PERMANOVA       : {OUT_MULTI}")
print(f"  4) TMA 面积估算 QC           : {OUT_AREA}")
print(f"  5) Niche 面积 & 细胞密度     : {OUT_DENSITY}")
print(f"  6) Niche 空间界面互作 (O/E)  : {OUT_INTERFACE}")
print(f"  7) 分亚型 Niche 稳定性核查   : {OUT_STABILITY}")
print(f"  新增 3b、3c、3d、7b、7c · 肿瘤纯度、Ro/e、TME 及校正模型   {OUT_TME}")
