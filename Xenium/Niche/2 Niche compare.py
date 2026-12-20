# %% 0. Imports, Part-1 Inheritance & COLOR_MAPPING Loader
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
from matplotlib.tri import Triangulation
import seaborn as sns
import scanpy as sc
from scipy import sparse
from scipy.sparse.csgraph import connected_components
from scipy.spatial import Delaunay, QhullError, cKDTree
from scipy.stats import kruskal, mannwhitneyu, wilcoxon
from statsmodels.stats.multitest import multipletests

try:
    from IPython.display import display
except ImportError:
    display = print

# --- 1. 承接第一部分输出目录与空间对象 ---
DEFAULT_OUT = Path("/media/jing/6925d280-b75f-4b1b-8820-c188dfe9f7cf/home/jing/ALL data/project/GNEC/6. Xenium/neighbors_neighborhood/tumor_niche_step_by_step")
OUT = Path(globals()["OUT"]) if "OUT" in globals() else DEFAULT_OUT
GRAPH_FILE = Path(globals()["GRAPH_FILE"]) if "GRAPH_FILE" in globals() else (OUT / "tumor_spatial_graphs_20_40_60_80um.h5ad")

# 优先复用当前内核中第一部分生成的对象；若重启了内核则自动读取 GRAPH_FILE
if "adata" in globals() and "NICHES" in globals()["adata"].obs and "spatial_um" in globals()["adata"].obsm:
    adata_m2 = globals()["adata"]
    print("已直接承接内存中的完整 adata。")
elif "adata_sp" in globals() and "NICHES" in globals()["adata_sp"].obs:
    adata_m2 = globals()["adata_sp"]
    print("已直接承接第一部分内存中的 adata_sp。")
else:
    if not GRAPH_FILE.exists():
        raise FileNotFoundError(f"未找到第一部分保存的文件: {GRAPH_FILE}")
    adata_m2 = sc.read_h5ad(GRAPH_FILE)
    print("已从磁盘加载第一部分空间对象:", GRAPH_FILE)

# --- 2. 承接或解析 COLOR_MAPPING ---
def _m2_parse_color_mapping(raw_input):
    """兼容字符串（多行/逗号/JSON）或字典，解析为 {'FLAT': {...}, 'NICHES': {...}, 'GROUP': {...}, 'CELLTYPE': {...}}。"""
    store = {"FLAT": {}}
    if raw_input is None:
        return store
    if isinstance(raw_input, dict):
        if "FLAT" in raw_input and isinstance(raw_input["FLAT"], dict):
            return {k: dict(v) for k, v in raw_input.items() if isinstance(v, dict)}
        for k, v in raw_input.items():
            if isinstance(v, dict):
                sec = str(k).strip().upper()
                store.setdefault(sec, {})
                for sk, sv in v.items():
                    hx = mpl.colors.to_hex(str(sv).strip())
                    store[sec][str(sk).strip()] = hx
                    store["FLAT"][str(sk).strip()] = hx
            else:
                store["FLAT"][str(k).strip()] = mpl.colors.to_hex(str(v).strip())
        return store

    text = str(raw_input).strip()
    if not text:
        return store
    if text.startswith("{") and text.endswith("}"):
        try:
            return _m2_parse_color_mapping(json.loads(text))
        except json.JSONDecodeError:
            try:
                return _m2_parse_color_mapping(ast.literal_eval(text))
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
            hx = mpl.colors.to_hex(v_clean)
            store["FLAT"][k_clean] = hx
            if cur_sec is not None:
                store[cur_sec][k_clean] = hx
    return store


def load_color_store_from_part1(adata_obj, override_color_mapping=None):
    """
    优先级：显式覆盖 > 第一部分保存的 adata.uns['color_mapping'] / 槽位 > 当前内核的 COLOR_STORE / color_mapping > 默认莫兰迪色板。
    """
    store = {"FLAT": {}}
    # 默认莫兰迪兜底色
    fallback_defaults = {
        "CN_00": "#E6C8A0", "CN_01": "#9CA8B8", "CN_02": "#B5C2A8", "CN_03": "#D9B8B8",
        "CN_04": "#A3B19B", "CN_05": "#C9B5D1", "CN_06": "#D1C3B4", "CN_07": "#8A9B9E",
        "AC": "#AAB5A8", "NEC": "#B88A8D", "Stemness": "#9EAFC2", "NE": "#B88A8D", "non_NE": "#9EAFC2",
    }
    store["FLAT"].update(fallback_defaults)

    # 1) 读取第一部分写入的 uns 配色
    if "color_mapping" in adata_obj.uns and isinstance(adata_obj.uns["color_mapping"], dict):
        uns_store = _m2_parse_color_mapping(adata_obj.uns["color_mapping"])
        for sec, mapping in uns_store.items():
            store.setdefault(sec, {}).update(mapping)
            store["FLAT"].update(mapping)
    for col in ("NICHES", "NICHES_annotated", "celltype"):
        ckey = f"{col}_colors"
        if col in adata_obj.obs and ckey in adata_obj.uns and isinstance(adata_obj.obs[col].dtype, pd.CategoricalDtype):
            cats = [str(c) for c in adata_obj.obs[col].cat.categories]
            sec = col.upper()
            store.setdefault(sec, {})
            for c, hx in zip(cats, adata_obj.uns[ckey]):
                hx_norm = mpl.colors.to_hex(hx)
                store[sec][c] = hx_norm
                store["FLAT"][c] = hx_norm

    # 2) 读取同一内核中第一部分的 COLOR_STORE 或 color_mapping 字符串
    if "COLOR_STORE" in globals() and isinstance(globals()["COLOR_STORE"], dict):
        for sec, mapping in globals()["COLOR_STORE"].items():
            if isinstance(mapping, dict):
                store.setdefault(sec, {}).update(mapping)
                store["FLAT"].update(mapping)
    elif "color_mapping" in globals() and globals()["color_mapping"] is not None:
        g_store = _m2_parse_color_mapping(globals()["color_mapping"])
        for sec, mapping in g_store.items():
            store.setdefault(sec, {}).update(mapping)
            store["FLAT"].update(mapping)

    # 3) 若用户在模块 2 手动传入新配色则覆盖
    if override_color_mapping is not None:
        ov_store = _m2_parse_color_mapping(override_color_mapping)
        for sec, mapping in ov_store.items():
            store.setdefault(sec, {}).update(mapping)
            store["FLAT"].update(mapping)
    return store


def resolve_palette(labels, color_store, section=None, case_insensitive=True, fallback_colors=None):
    """根据 COLOR_STORE 解析任意标签列表的 {label: #HEX}，缺失项自动按确定顺序补齐。"""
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
    """按 COLOR_STORE 的规范大小写合并细胞类型，保留美观首字母大写并防大小写重复。"""
    raw = series.astype("string").str.strip()
    ref = dict(color_store.get("FLAT", {}))
    ref.update(color_store.get(str(section).upper(), {}))
    canon_map = {str(k).strip().upper(): str(k).strip() for k in ref.keys()}
    for val in raw.dropna().unique():
        s = str(val)
        if s:
            canon_map.setdefault(s.upper(), s)
    return raw.str.upper().map(canon_map)


# 若需在模块 2 临时覆盖第一部分配色，在此传入字符串或字典；默认 None 直接继承第一部分
COLOR_MAPPING_OVERRIDE = None
COLOR_STORE = load_color_store_from_part1(adata_m2, COLOR_MAPPING_OVERRIDE)
print(f"已成功导入 COLOR_MAPPING（共 {len(COLOR_STORE['FLAT'])} 项）")

# --- 3. 分析参数 ---
SAMPLE_KEY = "orig.ident"
TECH_KEY = "tech"
CELLTYPE_KEY = "celltype" if "celltype" in adata_m2.obs else "leiden2_l1"
NICHE_KEY = "NICHES"           # 可切为 "NICHES_annotated"
GROUP_KEY = "class"            # 需确保临床分组列已写入 adata_m2.obs
PATIENT_KEY = "patient_id" if "patient_id" in adata_m2.obs else None

GROUP_ORDER = ["AC", "NEC", "Stemness"]  # None 自动识别

# 自动继承第一部分的 Niche 顺序
if NICHE_KEY not in adata_m2.obs:
    raise KeyError(f"adata_m2.obs 缺少 {NICHE_KEY!r}，请先完成第一部分 Niche 聚类。")
if isinstance(adata_m2.obs[NICHE_KEY].dtype, pd.CategoricalDtype):
    NICHES = [str(c) for c in adata_m2.obs[NICHE_KEY].cat.categories]
else:
    NICHES = sorted(adata_m2.obs[NICHE_KEY].dropna().astype(str).str.strip().unique().tolist())

BIN_UM = 10.0
EDGE_UM = 60.0
EDGE_THRESHOLDS_UM = (40.0, 60.0, 80.0)
MIN_SPOT_CELLS = 50
MIN_REPLICATES = 3
MIN_NICHE_CELLS_PER_SPOT = 10
MIN_NICHE_AREA_MM2 = 0.0005
COUNT_ONLY_INSIDE_MESH = True
MAX_SENSITIVITY = None         # 例如 0.3 可过滤面积敏感斑块
ALPHA_FDR = 0.05
SHOW_NS = False

# 统一归档到第一部分 OUT 下的独立子目录
OUT_M2 = OUT / "02_tma_area_density"
OUT_AREA = OUT_M2 / "TMA_area_from_spatial"
OUT_CNS = OUT_M2 / "Niche_CNS_Results"
OUT_DENSITY = OUT_M2 / "spot_density_niche_area"
for d in (OUT_AREA, OUT_CNS, OUT_DENSITY):
    d.mkdir(parents=True, exist_ok=True)


# %% 1. Core Geometry & TMA Area Estimation Functions
def _cell_support_geometry(coords_um, bin_um=10.0):
    """Delaunay mesh of binned cell centroids; returns vertices, triangles, areas (um^2), longest_edge^2."""
    p = np.asarray(coords_um, dtype=np.float64)
    p = p[np.isfinite(p).all(axis=1)]
    if len(p) < 3:
        raise ValueError("Less than 3 finite cell positions")
    ij = np.floor((p - p.min(axis=0)) / bin_um).astype(np.int64)
    _, inv = np.unique(ij, axis=0, return_inverse=True)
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
    adata, sample_key="orig.ident", xy_key="spatial_um",
    tech_key="tech", xenium_only=True, bin_um=10.0,
    edge_thresholds_um=(40.0, 60.0, 80.0), selected_edge_um=60.0,
    min_cells=50, max_plots=100, out_dir=OUT_AREA,
    attach_to_obs=True, min_component_area_mm2=0.01,
):
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    if sample_key not in adata.obs:
        raise KeyError(f"Missing obs[{sample_key!r}]")
    if xy_key not in adata.obsm:
        raise KeyError(f"Missing obsm[{xy_key!r}]")
    xy = np.asarray(adata.obsm[xy_key], dtype=np.float64)
    if xy.ndim != 2 or xy.shape[0] != adata.n_obs or xy.shape[1] < 2:
        raise ValueError("Spatial coordinates should have shape (n_cells, >=2)")
    xy = xy[:, :2]
    if not np.isfinite(xy).all():
        raise ValueError("Coordinates contain NaN/inf")
    if bin_um <= 0 or selected_edge_um <= 0 or selected_edge_um < np.sqrt(2) * bin_um:
        raise ValueError("Check bin_um and selected_edge_um (> sqrt(2)*bin_um)")

    edges = sorted(set(float(e) for e in list(edge_thresholds_um) + [selected_edge_um]))
    use = np.ones(adata.n_obs, dtype=bool)
    if xenium_only:
        if tech_key in adata.obs:
            use = adata.obs[tech_key].astype("string").str.strip().str.casefold().eq("xenium").fillna(False).to_numpy()
        else:
            print(f"Warning: {tech_key!r} absent; treating all cells as Xenium.")
    sample_vec = adata.obs[sample_key].astype("string").str.strip()
    use &= sample_vec.notna().to_numpy() & sample_vec.ne("").fillna(False).to_numpy()
    ids_by_spot = pd.Series(np.flatnonzero(use)).groupby(sample_vec.iloc[np.flatnonzero(use)].to_numpy(), sort=False)

    rows, plots_made = [], 0
    for sample, id_series in ids_by_spot:
        ids = id_series.to_numpy(dtype=np.int64)
        raw = xy[ids]
        record = {"sample_uid": str(sample), "n_cells": len(ids), "status": "ok"}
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
            len(ids) / record["estimated_tma_area_mm2"]
            if record["estimated_tma_area_mm2"] > 0 else np.nan
        )
        if record["estimated_tma_area_mm2"] == 0:
            record["status"] = "zero_kept_area"
        a_lo = record[f"area_edge_{int(edges[0])}um_mm2"]
        a_hi = record[f"area_edge_{int(edges[-1])}um_mm2"]
        record["area_sensitivity_fraction"] = (
            (a_hi - a_lo) / record["estimated_tma_area_mm2"]
            if record["estimated_tma_area_mm2"] > 0 else np.nan
        )

        if plots_made < max_plots:
            fig, ax = plt.subplots(figsize=(6.3, 6.3))
            if chosen.any():
                coll = PolyCollection(
                    points[triangles[chosen]], facecolors="#8bd3c7",
                    edgecolors="none", alpha=0.7, rasterized=True
                )
                ax.add_collection(coll)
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
            safe = "".join(c if c.isalnum() or c in "._-" else "_" for c in str(sample))
            fig.savefig(out / f"QC_TMA_area_{safe}.png", dpi=200, bbox_inches="tight")
            plt.close(fig)
            plots_made += 1

        rows.append(record)
        print(
            f"{sample}: n={len(ids):,} area≈{record['estimated_tma_area_mm2']:.4f} mm² "
            f"(hull={record['convex_hull_area_mm2']:.4f}, sens={record['area_sensitivity_fraction']:.1%})",
            flush=True,
        )

    result = pd.DataFrame(rows)
    if result.empty:
        raise ValueError("No Xenium samples found; check tech_key and sample_key.")
    result.to_csv(out / "TMA_cell_supported_area_estimates.csv", index=False)
    if attach_to_obs:
        lut = result.set_index("sample_uid")["estimated_tma_area_mm2"]
        adata.obs["tma_area_est_mm2"] = sample_vec.where(use).map(lut).to_numpy(dtype=float)
    return result


# %% 2. Run TMA Area Estimation
area_df = estimate_tma_areas_from_cells(
    adata_m2,
    sample_key=SAMPLE_KEY,
    xy_key="spatial_um",
    tech_key=TECH_KEY,
    xenium_only=True,
    bin_um=BIN_UM,
    edge_thresholds_um=EDGE_THRESHOLDS_UM,
    selected_edge_um=EDGE_UM,
    min_cells=MIN_SPOT_CELLS,
    max_plots=1000,
    out_dir=OUT_AREA,
)
display(area_df[["sample_uid", "n_cells", "estimated_tma_area_mm2", "convex_hull_area_mm2", "area_sensitivity_fraction", "status"]].head(20))


# %% 3. CNS Dual Heatmap (Neighborhood + Focal Composition, Case-Preserving & 100%-Summed)
def show_niche_cns(
    adata,
    color_store,
    niche_key="NICHES",
    celltype_key="celltype",
    neighborhood_mode="cumulative_80um",
    cmap="Reds",
    output_dir=OUT_CNS,
):
    """渲染 Niche 邻域组成（左）+ 中心细胞组成（右）双热图，保留 COLOR_MAPPING 规范大小写。"""
    out_path = Path(output_dir)
    out_path.mkdir(parents=True, exist_ok=True)
    if niche_key not in adata.obs or celltype_key not in adata.obs:
        raise KeyError(f"adata.obs 缺少 {niche_key} 或 {celltype_key}")

    valid_mask = adata.obs[niche_key].notna() & adata.obs[celltype_key].notna()
    valid_idx = np.flatnonzero(valid_mask.to_numpy())
    niche_vec = adata.obs[niche_key].iloc[valid_idx].astype(str).str.strip().to_numpy()
    ct_canon_all = canonicalize_labels(adata.obs[celltype_key], color_store, section="CELLTYPE")
    ct_vec = ct_canon_all.iloc[valid_idx].astype(str).to_numpy()

    focal_counts = pd.crosstab(niche_vec, ct_vec)
    focal_percent = focal_counts.div(focal_counts.sum(axis=1).replace(0, np.nan), axis=0).fillna(0) * 100.0
    if isinstance(adata.obs[niche_key].dtype, pd.CategoricalDtype):
        niche_order = [str(c) for c in adata.obs[niche_key].cat.categories if str(c) in focal_percent.index]
    else:
        niche_order = sorted(focal_percent.index.tolist())
    celltype_order = sorted(focal_percent.columns.tolist())
    focal_percent = focal_percent.loc[niche_order, celltype_order]
    display(pd.DataFrame({"Cell Counts per Niche": focal_counts.loc[niche_order].sum(axis=1)}))

    used_mode = neighborhood_mode
    if neighborhood_mode == "cumulative_80um" and "r80um_connectivities" in adata.obsp:
        all_ct = ct_canon_all.fillna("Unknown").astype(str)
        all_cats = sorted(all_ct.unique().tolist())
        ct_codes = pd.Categorical(all_ct, categories=all_cats).codes
        onehot = sparse.csr_matrix(
            (np.ones(adata.n_obs, dtype=np.float32), (np.arange(adata.n_obs), ct_codes)),
            shape=(adata.n_obs, len(all_cats)),
        )
        cum_counts = (adata.obsp["r80um_connectivities"] @ onehot).toarray().astype(np.float64)[valid_idx]
        df_nb = pd.DataFrame(cum_counts, columns=all_cats)
        df_nb["__niche__"] = niche_vec
        grouped = df_nb.groupby("__niche__", observed=True).sum()
        neighbor_percent = grouped.div(grouped.sum(axis=1).replace(0, np.nan), axis=0).fillna(0) * 100.0
        left_title = "Cumulative 0-80 μm neighborhood (%)"
    else:
        used_mode = "ring_mean_normalized"
        if "X_niche_features" not in adata.obsm or "niche_feature_names" not in adata.uns:
            raise KeyError("缺少 X_niche_features / niche_feature_names")
        X_feat = np.asarray(adata.obsm["X_niche_features"])[valid_idx]
        feat_names = list(adata.uns["niche_feature_names"])
        df_nb = pd.DataFrame(X_feat, columns=feat_names)
        df_nb["__niche__"] = niche_vec
        cluster_profiles = df_nb.groupby("__niche__", observed=True).mean()
        # 大小写不敏感映射回规范细胞类型名
        upper_to_canon = {c.upper(): c for c in celltype_order}
        base_ct = [upper_to_canon.get(c.split("__")[0].strip().upper(), c.split("__")[0].strip()) for c in cluster_profiles.columns]
        raw_mean = cluster_profiles.T.groupby(base_ct).mean().T
        neighbor_percent = raw_mean.div(raw_mean.sum(axis=1).replace(0, np.nan), axis=0).fillna(0) * 100.0
        left_title = "Normalized 4-ring neighborhood (%)"

    for col in celltype_order:
        if col not in neighbor_percent.columns:
            neighbor_percent[col] = 0.0
    neighbor_percent = neighbor_percent.loc[niche_order, celltype_order]

    with mpl.rc_context({
        "pdf.fonttype": 42, "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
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
        fig.suptitle(f"Niche Profile Analysis: {niche_key} ({used_mode})", fontsize=15, fontweight="bold", y=1.04)
        save_path = out_path / f"Niche_Dual_Heatmap_{niche_key}.pdf"
        fig.savefig(save_path, bbox_inches="tight")
        plt.show()
        plt.close(fig)

    print(f"热图已保存: {save_path}")
    return {"neighborhood_percent": neighbor_percent, "focal_percent": focal_percent}


niche_heatmaps = show_niche_cns(adata_m2, COLOR_STORE, niche_key=NICHE_KEY, celltype_key=CELLTYPE_KEY, cmap="Reds")


# %% 4. All-Celltype Density + Niche Territory Area Calculation
for key in [SAMPLE_KEY, TECH_KEY, CELLTYPE_KEY, NICHE_KEY, GROUP_KEY]:
    if key not in adata_m2.obs:
        raise KeyError(f"adata_m2.obs 缺少 {key}（若缺失临床分组列 {GROUP_KEY!r}，请先合并临床元数据）")
if "spatial_um" not in adata_m2.obsm:
    raise KeyError('缺少 adata_m2.obsm["spatial_um"]')
if not adata_m2.obs_names.is_unique:
    raise ValueError("adata_m2.obs_names 不唯一")

tech_s = adata_m2.obs[TECH_KEY].astype("string").str.strip().str.casefold()
spot_s = adata_m2.obs[SAMPLE_KEY].astype("string").str.strip()
use_mask = tech_s.eq("xenium").fillna(False) & spot_s.notna() & spot_s.ne("").fillna(False)
ids = np.flatnonzero(use_mask.to_numpy())
if not len(ids):
    raise ValueError("没有符合条件的 Xenium 细胞")
xy = np.asarray(adata_m2.obsm["spatial_um"], dtype=np.float64)[ids, :2]
if not np.isfinite(xy).all():
    raise ValueError("Xenium spatial_um 存在非有限坐标")

obs_x = adata_m2.obs.iloc[ids]
cell = pd.DataFrame(index=obs_x.index)
cell["spot_id"] = obs_x[SAMPLE_KEY].astype("string").str.strip().to_numpy()
# 保留 COLOR_MAPPING 规范大小写，不再强制全大写
cell["celltype"] = canonicalize_labels(obs_x[CELLTYPE_KEY], COLOR_STORE, section="CELLTYPE").to_numpy()
cell["niche"] = obs_x[NICHE_KEY].astype("string").str.strip().to_numpy()
cell["group"] = obs_x[GROUP_KEY].astype("string").str.strip().replace("", pd.NA).to_numpy()

if PATIENT_KEY is None:
    cell["patient_id"] = cell["spot_id"].to_numpy()
    print("提示：未找到 patient_id，按 spot 作为统计单位；若同一患者有多个 spot，请补充 patient_id 列。")
else:
    cell["patient_id"] = obs_x[PATIENT_KEY].astype("string").str.strip().replace("", pd.NA).to_numpy()
    if cell["patient_id"].isna().any():
        raise ValueError("部分 Xenium 细胞缺少 patient_id，请先补齐临床表匹配。")

celltypes = sorted(cell["celltype"].dropna().unique().tolist())
if (cell.groupby("spot_id", observed=True)[["patient_id", "group"]].nunique(dropna=True) > 1).any().any():
    raise ValueError("同一个 spot_id 对应多个患者或多个临床组，请检查映射。")

spot_meta = cell[["spot_id", "patient_id", "group"]].drop_duplicates("spot_id")
area_table = area_df.copy()
area_table["sample_uid"] = area_table["sample_uid"].astype("string").str.strip()
keep_area = area_table["status"].eq("ok") & area_table["estimated_tma_area_mm2"].gt(0)
if MAX_SENSITIVITY is not None:
    keep_area &= area_table["area_sensitivity_fraction"].le(MAX_SENSITIVITY)
area_lut = area_table.loc[keep_area].set_index("sample_uid")["estimated_tma_area_mm2"]

spot_meta["tma_area_mm2"] = spot_meta["spot_id"].map(area_lut).astype(float)
spot_meta["n_cells"] = spot_meta["spot_id"].map(cell["spot_id"].value_counts()).astype(int)
spot_meta["QC_pass"] = spot_meta["tma_area_mm2"].gt(0) & spot_meta["n_cells"].ge(MIN_SPOT_CELLS)
spot_meta = spot_meta.merge(
    area_table[["sample_uid", "area_sensitivity_fraction", "status"]],
    how="left", left_on="spot_id", right_on="sample_uid"
).drop(columns="sample_uid")
spot_meta.to_csv(OUT_DENSITY / "spot_area_and_QC.csv", index=False)

selected_spots = set(spot_meta.loc[spot_meta["QC_pass"], "spot_id"])
if not selected_spots:
    raise ValueError("无通过 QC 的 TMA spot。")

keep_cell_mask = cell["spot_id"].isin(selected_spots).to_numpy()
cell = cell.loc[keep_cell_mask].copy()
xy = xy[keep_cell_mask]
spot_meta = spot_meta.loc[spot_meta["QC_pass"], ["spot_id", "patient_id", "group", "tma_area_mm2"]].copy()
meta_lookup = spot_meta.set_index("spot_id")
print(f"通过 QC 的 spot: {len(selected_spots)} | 细胞类型 ({len(celltypes)}): {celltypes}")

area_rows, nc_rows, usable_parts, support_qc = [], [], [], []
for spot_id, positions in cell.groupby("spot_id", sort=False).indices.items():
    sub = cell.iloc[positions]
    raw = xy[positions]
    points, triangles, areas_um2, max_edge2 = _cell_support_geometry(raw, BIN_UM)
    chosen = (max_edge2 <= EDGE_UM ** 2) & (areas_um2 > 0)
    calc_area = areas_um2[chosen].sum() / 1e6
    reg_area = float(meta_lookup.loc[spot_id, "tma_area_mm2"])
    if not np.isclose(calc_area, reg_area, rtol=0.001, atol=1e-7):
        raise ValueError(f"{spot_id}: 重建面积 {calc_area:.6f} 与 area_df {reg_area:.6f} 不一致")

    if COUNT_ONLY_INSIDE_MESH:
        mesh = Triangulation(points[:, 0], points[:, 1], triangles=triangles, mask=~chosen)
        inside = np.asarray(mesh.get_trifinder()(raw[:, 0], raw[:, 1])) >= 0
    else:
        inside = np.ones(len(raw), dtype=bool)
    support_qc.append({
        "spot_id": spot_id,
        "n_all_cells": len(raw),
        "n_cells_in_area": int(inside.sum()),
        "fraction_cells_in_area": float(inside.mean()),
    })
    sub_used, raw_used = sub.iloc[np.flatnonzero(inside)], raw[inside]
    if len(sub_used) == 0:
        raise ValueError(f"{spot_id}: 网格内无细胞")
    usable_parts.append(sub_used)

    nearest = cKDTree(raw_used).query(points, k=1)[1]
    vertex_niche = pd.Categorical(sub_used["niche"], categories=NICHES).codes[nearest]
    tri_vertex_niches = vertex_niche[triangles[chosen]].ravel()
    tri_vertex_niches = np.where(tri_vertex_niches >= 0, tri_vertex_niches, len(NICHES))
    area_weights = np.repeat(areas_um2[chosen] / 3.0, 3)
    territories = np.bincount(tri_vertex_niches, weights=area_weights, minlength=len(NICHES) + 1) / 1e6
    assert np.isclose(territories.sum(), reg_area, rtol=1e-4)

    niche_counts = pd.crosstab(sub_used["niche"], sub_used["celltype"]).reindex(
        index=NICHES, columns=celltypes, fill_value=0
    )
    info = meta_lookup.loc[spot_id]
    for ni, niche in enumerate(NICHES + ["Unassigned"]):
        terr = float(territories[ni])
        n_niche = int(niche_counts.loc[niche].sum()) if niche in NICHES else int(sub_used["niche"].isna().sum())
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

qc_support_df = pd.DataFrame(support_qc)
qc_support_df.to_csv(OUT_DENSITY / "spot_cell_support_QC.csv", index=False)
print(
    f"网格内细胞保留率: median={qc_support_df['fraction_cells_in_area'].median():.2%}, "
    f"min={qc_support_df['fraction_cells_in_area'].min():.2%}"
)
if qc_support_df["fraction_cells_in_area"].median() < 0.95:
    print("提示：中位保留率低于 95%，建议核查 spot_cell_support_QC.csv 或将 COUNT_ONLY_INSIDE_MESH 设为 False。")

usable_cell = pd.concat(usable_parts)
spot_ct_count = pd.crosstab(usable_cell["spot_id"], usable_cell["celltype"]).reindex(
    index=sorted(selected_spots), columns=celltypes, fill_value=0
)
overall_long = spot_ct_count.stack().rename("n_cells").reset_index()
overall_long.columns = ["spot_id", "celltype", "n_cells"]
overall_long = overall_long.merge(spot_meta, on="spot_id", validate="many_to_one")
overall_long["density_cells_mm2"] = overall_long["n_cells"] / overall_long["tma_area_mm2"]

spot_area = pd.DataFrame(area_rows)
spot_niche_ct = pd.DataFrame(nc_rows)
overall_long.to_csv(OUT_DENSITY / "spot_overall_celltype_density.csv", index=False)
spot_area.to_csv(OUT_DENSITY / "spot_niche_area_fractions.csv", index=False)
spot_niche_ct.to_csv(OUT_DENSITY / "spot_niche_celltype_densities.csv", index=False)

# 患者级汇总
patient_overall = overall_long.groupby(["patient_id", "group", "celltype"], dropna=False, observed=True)[
    ["n_cells", "tma_area_mm2"]
].sum().reset_index()
patient_overall["density_cells_mm2"] = patient_overall["n_cells"] / patient_overall["tma_area_mm2"]

patient_area = spot_area.groupby(["patient_id", "group", "niche"], dropna=False, observed=True)[
    ["niche_area_est_mm2", "tma_area_mm2", "n_niche_cells"]
].sum().reset_index()
patient_area["area_fraction_percent"] = 100.0 * patient_area["niche_area_est_mm2"] / patient_area["tma_area_mm2"]

patient_niche_ct = spot_niche_ct.loc[spot_niche_ct["niche_qc_pass"]].groupby(
    ["patient_id", "group", "niche", "celltype"], dropna=False, observed=True
)[["n_cells", "niche_area_est_mm2", "tma_area_mm2"]].sum().reset_index()
patient_niche_ct["density_within_niche_cells_mm2"] = np.where(
    patient_niche_ct["niche_area_est_mm2"] > 0,
    patient_niche_ct["n_cells"] / patient_niche_ct["niche_area_est_mm2"],
    np.nan,
)
patient_niche_ct["density_per_TMA_mm2"] = patient_niche_ct["n_cells"] / patient_niche_ct["tma_area_mm2"]

patient_overall.to_csv(OUT_DENSITY / "patient_overall_celltype_density.csv", index=False)
patient_area.to_csv(OUT_DENSITY / "patient_niche_area_fractions.csv", index=False)
patient_niche_ct.to_csv(OUT_DENSITY / "patient_niche_celltype_densities.csv", index=False)

repeats = (spot_meta.groupby("patient_id")["spot_id"].nunique() > 1).any()
if spot_meta.groupby("patient_id")["group"].nunique(dropna=True).gt(1).any():
    raise ValueError("同一患者存在多个临床分组，需使用配对统计设计。")
UNIT = "patient_id" if repeats else "spot_id"
print(f"统计单位: {UNIT} ({'患者级汇总' if repeats else 'spot 级'})")


# %% 5. Omnibus (KW/MWU) + Pairwise MWU + Paired Between-Niche Wilcoxon (BH-FDR)
stats_overall = patient_overall if repeats else overall_long
stats_niche = patient_niche_ct if repeats else spot_niche_ct.loc[spot_niche_ct["niche_qc_pass"]].copy()
stats_area = patient_area if repeats else spot_area

all_groups = sorted(set(stats_area["group"].dropna().astype(str)))
group_order = all_groups if GROUP_ORDER is None else [str(x) for x in GROUP_ORDER]
assert set(group_order) == set(all_groups), f"GROUP_ORDER 与实际组别不一致: {all_groups}"


def fdr_correct(df):
    df = df.copy()
    df["p_adj"] = np.nan
    if len(df):
        mask = df["p_raw"].notna()
        if mask.any():
            df.loc[mask, "p_adj"] = multipletests(df.loc[mask, "p_raw"], method="fdr_bh")[1]
    return df


def p_to_star(p):
    if pd.isna(p):
        return "ns"
    if p < 0.001:
        return "***"
    if p < 0.01:
        return "**"
    if p < 0.05:
        return "*"
    return "ns"


def run_group_tests(df, feature_cols, value_col, analysis_name, min_n=MIN_REPLICATES):
    kw_rows, pair_rows = [], []
    if len(group_order) < 2:
        return pd.DataFrame(), pd.DataFrame()
    for feature_ids, sub in df.groupby(feature_cols, sort=False, observed=True, dropna=False):
        feature_ids = (feature_ids,) if not isinstance(feature_ids, tuple) else feature_ids
        feature = dict(zip(feature_cols, map(str, feature_ids)))
        dat = {
            g: sub.loc[sub["group"].astype("string").eq(g).fillna(False), value_col].dropna().to_numpy(dtype=float)
            for g in group_order
        }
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
        kw_df["significance"] = kw_df["p_adj"].apply(p_to_star)
    if len(pair_df):
        pair_df["significance"] = pair_df["p_adj"].apply(p_to_star)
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
            "median_paired_difference": float(np.median(b - a)) if len(a) else np.nan,
            "p_raw": p,
        })
between_df = fdr_correct(pd.DataFrame(between_rows))
between_df["significance"] = between_df["p_adj"].apply(p_to_star)
between_df.to_csv(OUT_DENSITY / "All_Celltypes_Between_Niches_Paired_Wilcoxon_FDR.csv", index=False)


# %% 6. Publication-Grade Vector PDF Plots (Using Inherited COLOR_MAPPING)
PLOT_DIR = OUT_DENSITY / "publication_plots"
PLOT_DIR.mkdir(exist_ok=True)

FALLBACK_GROUP = ["#91A8BE", "#D9A59B", "#A9B9A1", "#BDB0CD", "#E2C08C", "#96C9D0"]
palette_group = resolve_palette(
    group_order, COLOR_STORE, section="GROUP",
    case_insensitive=True, fallback_colors=FALLBACK_GROUP,
)
palette_niche = resolve_palette(
    NICHES, COLOR_STORE, section=NICHE_KEY.upper(),
    case_insensitive=False,
)
palette_niche["Unassigned"] = "#D9D9D9"
print("组别配色:", palette_group)
print("Niche 配色:", {k: palette_niche[k] for k in NICHES})


def _safe(text):
    return "".join(c if c.isalnum() or c in "_-" else "_" for c in str(text))


def draw_box_panel(ax, sub, y_col, title, kw_subset, pair_subset, y_label="", show_ns=SHOW_NS, max_brackets=6):
    if len(sub):
        sns.boxplot(
            data=sub, x="group", y=y_col, order=group_order,
            hue="group", hue_order=group_order, palette=palette_group,
            dodge=False, legend=False, showfliers=False, width=0.5,
            linewidth=1.2, ax=ax, boxprops={"alpha": 0.65},
        )
        sns.stripplot(
            data=sub, x="group", y=y_col, order=group_order,
            color="#253241", size=3.8, jitter=0.17, alpha=0.8, ax=ax,
        )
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
            bar_h = y_offset * 0.25
            ax.plot([x1, x1, x2, x2], [current, current + bar_h, current + bar_h, current], lw=1.15, c="#20262F")
            lbl = f"{row['significance']}\nq={row['p_adj']:.2g}" if row["significance"] != "ns" else "ns"
            ax.text((x1 + x2) / 2, current + bar_h + y_offset * 0.1, lbl, ha="center", va="bottom", color="#20262F", fontsize=8.3)
            current += y_offset * 2.6
    ax.set_ylim(bottom=min(0.0, ymin - 0.025 * scale), top=max(ymax + 2 * y_offset, current + y_offset))
    q = kw_subset["p_adj"].iloc[0] if len(kw_subset) else np.nan
    ax.set_title(f"{title}\nOmnibus FDR = {q:.2e}" if pd.notna(q) else f"{title}\nOmnibus FDR = NA", fontsize=10.5, fontweight="bold")
    ax.set(ylabel=y_label, xlabel="")
    ax.tick_params(axis="x", labelrotation=25, labelsize=9)
    ax.spines[["top", "right"]].set_visible(False)


with mpl.rc_context({
    "pdf.fonttype": 42, "ps.fonttype": 42,
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "axes.linewidth": 1.1, "figure.facecolor": "white", "axes.facecolor": "white",
}):
    # 1) 组均 Niche 面积占比堆叠柱状图
    all_area_names = NICHES + ["Unassigned"]
    area_piv = stats_area.pivot_table(
        index=[UNIT, "group"], columns="niche", values="area_fraction_percent", aggfunc="first"
    ).reindex(columns=all_area_names, fill_value=0)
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
    plt.show()
    plt.close(fig1)

    # 2) Niche 面积占比组间比较
    n_cols_n = min(4, len(NICHES))
    n_rows_n = int(np.ceil(len(NICHES) / n_cols_n))
    fig2, axes = plt.subplots(n_rows_n, n_cols_n, figsize=(4.0 * n_cols_n, 4.5 * n_rows_n), squeeze=False)
    for i, ni in enumerate(NICHES):
        draw_box_panel(
            axes.flat[i],
            area_compare.loc[area_compare["niche"].eq(ni)],
            "area_fraction_percent", ni,
            kw_area.loc[kw_area["niche"].eq(ni)],
            pair_area.loc[pair_area["niche"].eq(ni)],
            y_label="Estimated area (%)" if i % n_cols_n == 0 else "",
        )
    for ax in axes.flat[len(NICHES):]:
        ax.set_visible(False)
    fig2.suptitle("Estimated Niche territory fractions by clinical group", fontsize=14, fontweight="bold")
    fig2.tight_layout(rect=(0, 0, 1, 0.975))
    fig2.savefig(PLOT_DIR / "Niche_Area_Percent_Boxplot_FDR.pdf", bbox_inches="tight")
    plt.show()
    plt.close(fig2)

    # 3) 全细胞类型整体 TMA 密度
    ncols = min(4, max(1, len(celltypes)))
    nrows = int(np.ceil(len(celltypes) / ncols))
    fig3, axes = plt.subplots(nrows, ncols, figsize=(ncols * 3.8, nrows * 4.3), squeeze=False)
    for i, ct in enumerate(celltypes):
        draw_box_panel(
            axes.flat[i],
            stats_overall.loc[stats_overall["celltype"].eq(ct)],
            "density_cells_mm2", ct,
            kw_overall.loc[kw_overall["celltype"].eq(ct)],
            pair_overall.loc[pair_overall["celltype"].eq(ct)],
            y_label="Cells/mm²" if i % ncols == 0 else "",
        )
    for ax in axes.flat[len(celltypes):]:
        ax.set_visible(False)
    fig3.suptitle("Whole-TMA cell-type density by clinical group", fontsize=14, fontweight="bold")
    fig3.tight_layout(rect=(0, 0, 1, 0.975))
    fig3.savefig(PLOT_DIR / "All_Celltypes_Overall_Density_Boxplot_FDR.pdf", bbox_inches="tight")
    plt.show()
    plt.close(fig3)

    # 4) 每个细胞类型在各 CN 内的组间密度差异
    for ci, ct in enumerate(celltypes, 1):
        part = stats_niche.loc[stats_niche["celltype"].eq(ct)]
        fig, axes = plt.subplots(n_rows_n, n_cols_n, figsize=(4.0 * n_cols_n, 4.5 * n_rows_n), squeeze=False)
        for i, ni in enumerate(NICHES):
            draw_box_panel(
                axes.flat[i],
                part.loc[part["niche"].eq(ni)],
                "density_within_niche_cells_mm2", ni,
                kw_niche.loc[kw_niche["celltype"].eq(ct) & kw_niche["niche"].eq(ni)],
                pair_niche.loc[pair_niche["celltype"].eq(ct) & pair_niche["niche"].eq(ni)],
                y_label="Cells/mm²" if i % n_cols_n == 0 else "",
            )
        for ax in axes.flat[len(NICHES):]:
            ax.set_visible(False)
        fig.suptitle(f"{ct}: within-Niche density by clinical group", fontsize=14, fontweight="bold")
        fig.tight_layout(rect=(0, 0, 1, 0.975))
        fig.savefig(PLOT_DIR / f"Within_Niche_Density_{_safe(ct)}_Boxplot_FDR.pdf", bbox_inches="tight")
        plt.show()
        plt.close(fig)

        fig4, ax4 = plt.subplots(figsize=(max(10, len(NICHES) * 1.3), 5))
        if len(part):
            sns.boxplot(
                data=part, x="niche", y="density_within_niche_cells_mm2",
                order=NICHES, hue="group", hue_order=group_order,
                palette=palette_group, showfliers=False, width=0.75, ax=ax4,
            )
            ax4.legend(title="Clinical group", bbox_to_anchor=(1.01, 1), loc="upper left", frameon=False)
        ax4.set(title=f"{ct}: density across Niches", xlabel=NICHE_KEY, ylabel="Density (cells/mm²)")
        ax4.spines[["top", "right"]].set_visible(False)
        fig4.tight_layout()
        fig4.savefig(PLOT_DIR / f"Between_Niches_Density_{_safe(ct)}.pdf", bbox_inches="tight")
        plt.show()
        plt.close(fig4)
        print(f"已绘制 {ci}/{len(celltypes)}: {ct}", flush=True)

print("模块 2 全部完成。输出目录:", OUT_M2)
