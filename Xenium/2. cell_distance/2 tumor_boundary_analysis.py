# %% 0. Imports & Helpers
from pathlib import Path
from itertools import combinations
import re
import warnings
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import seaborn as sns
from scipy import ndimage as ndi
from scipy.spatial import cKDTree
from scipy.stats import kruskal, friedmanchisquare, mannwhitneyu, wilcoxon
from sklearn.cluster import DBSCAN
from statsmodels.stats.multitest import multipletests

try:
    from IPython.display import display, Image as IPyImage
except ImportError:
    display = print
    IPyImage = None


def _show_saved_plot_inline(png_path):
    if IPyImage is None:
        return
    try:
        from IPython import get_ipython
        if get_ipython() is not None:
            display(IPyImage(filename=str(png_path)))
    except Exception:
        pass


def _disc(radius_px):
    n = int(np.ceil(radius_px))
    yy, xx = np.mgrid[-n:n + 1, -n:n + 1]
    return xx * xx + yy * yy <= radius_px * radius_px + 1e-8


def _adjust_p(df):
    df = df.copy()
    df["p_adj"] = np.nan
    if "p_raw" in df and len(df):
        valid = df["p_raw"].notna() & np.isfinite(df["p_raw"])
        if valid.any():
            df.loc[valid, "p_adj"] = multipletests(df.loc[valid, "p_raw"], method="fdr_bh")[1]
    return df


def _sig_star(p):
    if pd.isna(p):
        return "ns"
    if p < 0.001:
        return "***"
    if p < 0.01:
        return "**"
    if p < 0.05:
        return "*"
    return "ns"


def _safe_group(adata, cols):
    tab = adata.obs[cols].astype("string").apply(lambda x: x.str.strip())
    ok = tab.notna().all(axis=1) & tab.ne("").all(axis=1)
    positions = np.flatnonzero(ok.to_numpy())
    groups = []
    for name, idx in tab.loc[ok].groupby(cols, observed=True, sort=False).indices.items():
        values = name if isinstance(name, tuple) else (name,)
        groups.append((dict(zip(cols, map(str, values))), positions[idx]))
    return groups, int((~ok).sum())


def _normalize_target_specs(target_specs):
    """将 {'myoCAF': ['myoCAF'], 'iCAF': 'iCAF'} 标准化为 {safe_key: set(UPPER_LABELS)}。"""
    if not isinstance(target_specs, dict) or not target_specs:
        raise ValueError("target_specs 必须是非空字典，例如 {'myoCAF': ['myoCAF'], 'iCAF': ['iCAF']}")
    out = {}
    for name, labels in target_specs.items():
        safe = re.sub(r"[^A-Za-z0-9_]+", "_", str(name)).strip("_")
        if not safe or safe in out:
            raise ValueError(f"target_specs 键名无效或清洗后冲突: {name!r}")
        raw_list = [labels] if isinstance(labels, str) else list(labels)
        norm_set = {str(x).strip().upper() for x in raw_list if str(x).strip()}
        if not norm_set:
            raise ValueError(f"target_specs[{name!r}] 不能为空")
        out[safe] = norm_set
    return out


# %% 1. Tumor Boundary Analysis (Decoupled Epithelial & Target Keys + Dynamic Targets)
def analyze_tumor_boundary(
    adata,
    sample_key="orig.ident",
    group_key="class",
    patient_key=None,
    epithelial_celltype_key="leiden2_l1",   # 定义肿瘤团块上皮细胞的注释列（与 reference_mask_col 一致）
    epithelial_type="EPITHELIAL",
    target_celltype_key="cellanno_l2",      # 统计边界分布的亚群注释列（如 myoCAF / iCAF / T/NK）
    target_specs=None,                      # 例如 {"myoCAF": ["myoCAF"], "iCAF": ["iCAF"]}
    coverage_target=None,                   # 用于计算边界包绕覆盖率的目标键名；默认取 target_specs 第一项
    spatial_key="spatial_um",
    tech_key="tech",
    partition_key="auto",
    reference_mask_col=None,
    dbscan_eps_um=30.0,
    dbscan_min_samples=4,
    dbscan_min_cluster_cells=15,
    grid_um=5.0,
    tumor_radius_um=10.0,
    tumor_close_um=0.0,
    tissue_support_um=25.0,
    fill_tumor_holes=False,
    boundary_tissue_margin_um=20.0,
    bands_um=((-100, -50), (-50, -20), (-20, 0), (0, 20), (20, 50), (50, 100)),
    coverage_radius_um=30.0,
    coverage_min_cells=3,
    boundary_sample_stride=3,
    min_band_area_mm2=0.001,
    max_grid_pixels=20_000_000,
    n_example_maps=6,
    out_dir="GNEC_tumor_boundary",
    attach_to_obs=True,
    show_plots=False,
):
    if target_specs is None:
        target_specs = {"FIBRO": ["FIBRO"], "TNK": ["T/NK"]}
    specs = _normalize_target_specs(target_specs)
    target_keys = list(specs.keys())
    cov_key = target_keys[0] if coverage_target is None else re.sub(r"[^A-Za-z0-9_]+", "_", str(coverage_target)).strip("_")
    if cov_key not in specs:
        raise ValueError(f"coverage_target={coverage_target!r} 不在 target_specs 中: {target_keys}")

    for key in [sample_key, epithelial_celltype_key, target_celltype_key] + [x for x in (group_key, patient_key) if x]:
        if key not in adata.obs:
            raise KeyError(f"Missing obs[{key!r}]")
    if spatial_key not in adata.obsm:
        raise KeyError(f"Missing obsm[{spatial_key!r}]")
    coords = np.asarray(adata.obsm[spatial_key], dtype=float)[:, :2]
    if not np.isfinite(coords).all():
        raise ValueError("Spatial coordinates contain NaN / Inf")

    if partition_key == "auto":
        partition_key = "spatial_group" if "spatial_group" in adata.obs else None
    if partition_key is None and tech_key in adata.obs and adata.obs[tech_key].astype("string").str.lower().eq("cosmx").any():
        raise ValueError("CosMx 必须提供 spatial_group 以免混并 FOV。")

    group_cols = list(dict.fromkeys([c for c in (tech_key, sample_key, partition_key) if c and c in adata.obs]))
    groups, n_missing = _safe_group(adata, group_cols)

    epi_types = adata.obs[epithelial_celltype_key].astype("string").str.strip().str.upper().fillna("UNKNOWN").to_numpy(dtype=str)
    tgt_types = adata.obs[target_celltype_key].astype("string").str.strip().str.upper().fillna("UNKNOWN").to_numpy(dtype=str)
    epi_label = str(epithelial_type).strip().upper()
    if epi_label not in set(epi_types):
        raise ValueError(f"在 {epithelial_celltype_key} 中找不到 {epi_label}")

    avail_tgt = set(tgt_types)
    for tk, lbl_set in specs.items():
        if not (lbl_set & avail_tgt):
            warnings.warn(f"target_specs[{tk!r}]={sorted(lbl_set)} 在 {target_celltype_key} 中未匹配到任何细胞！")

    if reference_mask_col is not None:
        if reference_mask_col not in adata.obs:
            raise KeyError(reference_mask_col)
        if not pd.api.types.is_bool_dtype(adata.obs[reference_mask_col]):
            raise TypeError("reference_mask_col 必须是布尔列")
        ref_existing = adata.obs[reference_mask_col].fillna(False).to_numpy(dtype=bool)
        if np.any(ref_existing & (epi_types != epi_label)):
            raise ValueError(f"reference_mask_col 包含非 {epi_label} 细胞（已检查 {epithelial_celltype_key}）")
    else:
        ref_existing = None

    bands = [tuple(map(float, x)) for x in bands_um]
    for req in ((-100, -50), (-50, -20), (-20, 0), (0, 20), (20, 50), (50, 100)):
        if req not in bands:
            raise ValueError("bands_um 必须包含默认 6 个距离带")

    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    sd_all = np.full(adata.n_obs, np.nan, dtype=np.float32)
    refs_all = np.zeros(adata.n_obs, dtype=bool)
    band_rows, qc_rows, coverage_rows = [], [], []
    n_images = 0

    for partition, positions in groups:
        ids = np.asarray(positions, dtype=np.int64)
        extra_meta = {}
        for attr in (group_key, patient_key):
            if attr is None or attr in partition:
                continue
            gs = adata.obs.iloc[ids][attr].dropna().astype(str).unique()
            if len(gs) > 1:
                raise ValueError(f"{attr} 在空间分区 {partition} 内不唯一")
            extra_meta[attr] = gs[0] if len(gs) else np.nan
        meta = {**partition, **extra_meta}

        epi_ids = ids[epi_types[ids] == epi_label]
        n_clusters = 0
        if ref_existing is not None:
            kept_epi = epi_ids[ref_existing[epi_ids]]
        elif len(epi_ids) >= dbscan_min_samples:
            pred = DBSCAN(eps=dbscan_eps_um, min_samples=dbscan_min_samples, algorithm="kd_tree", n_jobs=1).fit_predict(coords[epi_ids])
            labs = pred[pred >= 0]
            if len(labs):
                good = np.flatnonzero(np.bincount(labs) >= dbscan_min_cluster_cells)
                kept_epi = epi_ids[np.isin(pred, good)]
                n_clusters = len(good)
            else:
                kept_epi = np.empty(0, dtype=np.int64)
        else:
            kept_epi = np.empty(0, dtype=np.int64)
        refs_all[kept_epi] = True

        qc = {
            **meta, "n_cells": len(ids), "n_epi_raw": len(epi_ids),
            "n_epi_kept": len(kept_epi), "n_epi_excluded": len(epi_ids) - len(kept_epi),
            "n_dbscan_clusters": n_clusters,
            "reference_source": "precomputed_mask" if ref_existing is not None else "dbscan",
            "status": "ok",
        }
        if len(kept_epi) < dbscan_min_cluster_cells:
            qc.update(status="no_qualified_tumor_cluster", n_region_components=0, tissue_area_proxy_mm2=np.nan, tumor_area_proxy_mm2=np.nan)
            qc_rows.append(qc)
            continue

        pad = max(tissue_support_um, tumor_radius_um) + 2 * grid_um
        minxy = np.floor((coords[ids].min(axis=0) - pad) / grid_um) * grid_um
        maxxy = np.ceil((coords[ids].max(axis=0) + pad) / grid_um) * grid_um
        wh = np.ceil((maxxy - minxy) / grid_um).astype(int) + 1
        nx, ny = int(wh[0]), int(wh[1])
        if nx * ny > max_grid_pixels:
            raise MemoryError(f"Raster {partition} 尺寸 {nx}x{ny} 超过上限，请增大 grid_um。")

        ix = np.clip(np.floor((coords[ids, 0] - minxy[0]) / grid_um).astype(int), 0, nx - 1)
        iy = np.clip(np.floor((coords[ids, 1] - minxy[1]) / grid_um).astype(int), 0, ny - 1)
        epix = np.clip(np.floor((coords[kept_epi, 0] - minxy[0]) / grid_um).astype(int), 0, nx - 1)
        epiy = np.clip(np.floor((coords[kept_epi, 1] - minxy[1]) / grid_um).astype(int), 0, ny - 1)

        tissue_seeds = np.zeros((ny, nx), dtype=bool)
        tissue_seeds[iy, ix] = True
        tissue = ndi.distance_transform_edt(~tissue_seeds) * grid_um <= tissue_support_um

        tumor_seeds = np.zeros((ny, nx), dtype=bool)
        tumor_seeds[epiy, epix] = True
        tumor = ndi.distance_transform_edt(~tumor_seeds) * grid_um <= tumor_radius_um
        if tumor_close_um > 0:
            tumor = ndi.binary_closing(tumor, structure=_disc(tumor_close_um / grid_um))
        if fill_tumor_holes:
            tumor = ndi.binary_fill_holes(tumor)
        tumor = tumor & tissue
        _, n_regions = ndi.label(tumor)
        qc["n_region_components"] = int(n_regions)
        if tumor.sum() < 10:
            qc["status"] = "tumor_mask_too_small"
            qc_rows.append(qc)
            continue

        signed = ndi.distance_transform_edt(~tumor) * grid_um
        signed[tumor] = -ndi.distance_transform_edt(tumor)[tumor] * grid_um
        sd_all[ids] = signed[iy, ix].astype(np.float32)

        qc["tissue_area_proxy_mm2"] = float(tissue.sum() * grid_um ** 2 / 1e6)
        qc["tumor_area_proxy_mm2"] = float(tumor.sum() * grid_um ** 2 / 1e6)
        qc["tumor_fraction_proxy"] = float(tumor.sum() / tissue.sum()) if tissue.any() else np.nan
        tgt_sub = tgt_types[ids]
        for tk, lbl_set in specs.items():
            qc[f"n_{tk}_inside_mask"] = int(np.sum(np.isin(tgt_sub, list(lbl_set)) & (sd_all[ids] < 0)))

        for lo, hi in bands:
            last = (lo, hi) == bands[-1]
            pix_sel = tissue & (signed >= lo) & (signed <= hi if last else signed < hi)
            cell_sel = (sd_all[ids] >= lo) & (sd_all[ids] <= hi if last else sd_all[ids] < hi)
            c_tgt = tgt_sub[cell_sel]
            row = {**meta, "band": f"{lo:g}..{hi:g}", "lo_um": lo, "hi_um": hi,
                   "area_mm2": float(pix_sel.sum() * grid_um ** 2 / 1e6), "n_all": int(cell_sel.sum())}
            for tk, lbl_set in specs.items():
                row[f"n_{tk}"] = int(np.sum(np.isin(c_tgt, list(lbl_set))))
            band_rows.append(row)

        # Boundary coverage proxy for cov_key
        raw_border = tumor & ~ndi.binary_erosion(tumor)
        if boundary_tissue_margin_um > 0:
            border = raw_border & ndi.binary_erosion(tissue, structure=_disc(boundary_tissue_margin_um / grid_um))
        else:
            border = raw_border
        qc["n_boundary_pixels_raw"] = int(raw_border.sum())
        qc["n_boundary_pixels_valid"] = int(border.sum())
        by, bx = np.where(border)
        bx, by = bx[::boundary_sample_stride], by[::boundary_sample_stride]
        bd_xy = minxy + np.column_stack([bx, by]) * grid_um
        cov_ids = ids[np.isin(tgt_sub, list(specs[cov_key])) & (sd_all[ids] >= 0)]
        if len(bd_xy) and len(cov_ids):
            counts = cKDTree(coords[cov_ids]).query_ball_point(bd_xy, r=coverage_radius_um, return_length=True)
            covered = int(np.sum(counts >= coverage_min_cells))
        else:
            covered = 0
        coverage_rows.append({
            **meta, "n_boundary_samples": len(bd_xy), "n_covered_samples": covered,
            f"{cov_key}_boundary_coverage_proxy": covered / len(bd_xy) if len(bd_xy) else np.nan,
        })
        qc_rows.append(qc)

        if n_images < max(0, int(n_example_maps)):
            fig, axes = plt.subplots(1, 2, figsize=(12, 5), layout="constrained")
            ext = [minxy[0], minxy[0] + nx * grid_um, minxy[1], minxy[1] + ny * grid_um]
            axes[0].imshow(tumor, origin="lower", extent=ext, cmap="Greys", alpha=0.45, interpolation="nearest")
            axes[0].scatter(coords[epi_ids, 0], coords[epi_ids, 1], s=1.5, alpha=0.45, c="#cc5533", label=epi_label, rasterized=True)
            pal = ["#009e73", "#377eb8", "#984ea3", "#e69f00"]
            for ci, (tk, lbl_set) in enumerate(specs.items()):
                sid = ids[np.isin(tgt_sub, list(lbl_set))]
                if len(sid):
                    axes[0].scatter(coords[sid, 0], coords[sid, 1], s=2.2, alpha=0.75, c=pal[ci % len(pal)], label=tk, rasterized=True)
            axes[0].legend(markerscale=4, fontsize=8, loc="best")
            axes[0].set_title("Tumor mask + target populations")
            im = axes[1].imshow(signed, origin="lower", vmin=-100, vmax=100, cmap="coolwarm", extent=ext)
            axes[1].contour(tumor, levels=[0.5], colors="black", linewidths=0.5, extent=ext, origin="lower")
            fig.colorbar(im, ax=axes[1], label="Signed distance (μm)", shrink=0.85)
            axes[1].set_title("Signed distance field")
            for ax in axes:
                ax.set_aspect("equal")
                ax.set(xlabel="X (μm)", ylabel="Y (μm)")
            sn = str(meta.get(sample_key, "sample")).replace("/", "_")
            pp = str(meta.get(partition_key, "ALL")).replace("/", "_") if partition_key else "ALL"
            fig.suptitle(f"{sample_key}: {sn} / {pp}")
            img_path = out / f"boundary_map_{n_images:03d}_{sn}_{pp}.png"
            fig.savefig(img_path, dpi=180, bbox_inches="tight")
            if show_plots:
                _show_saved_plot_inline(img_path)
            plt.close(fig)
            n_images += 1

    def _add_rates(tab):
        res = tab.copy()
        for tk in target_keys:
            res[f"{tk}_density_proxy_mm2"] = res[f"n_{tk}"] / res["area_mm2"].replace(0, np.nan)
            res[f"{tk}_fraction"] = res[f"n_{tk}"] / res["n_all"].replace(0, np.nan)
        return res

    qc_df = pd.DataFrame(qc_rows)
    part = _add_rates(pd.DataFrame(band_rows))
    cover = pd.DataFrame(coverage_rows)
    if part.empty:
        raise ValueError("未检测到合格肿瘤团块，请检查 QC 或调低 DBSCAN 阈值。")

    idx = [sample_key] + ([group_key] if group_key and group_key != sample_key else [])
    if patient_key and patient_key not in idx:
        idx.append(patient_key)
    num_cols = ["area_mm2", "n_all"] + [f"n_{tk}" for tk in target_keys]
    spot_bands = _add_rates(part.groupby(idx + ["band", "lo_um", "hi_um"], observed=True, dropna=False, as_index=False)[num_cols].sum())

    cov_col = f"{cov_key}_boundary_coverage_proxy"
    coverage_spot = cover.groupby(idx, observed=True, dropna=False, as_index=False)[["n_boundary_samples", "n_covered_samples"]].sum()
    coverage_spot[cov_col] = coverage_spot["n_covered_samples"] / coverage_spot["n_boundary_samples"].replace(0, np.nan)

    metric_rows = []
    for s, tab in spot_bands.groupby(idx, dropna=False, observed=True, sort=False):
        d = dict(zip(idx, s if isinstance(s, tuple) else (s,)))
        def agg(bounds):
            t = tab[tab["lo_um"].ge(bounds[0]) & tab["hi_um"].le(bounds[1])]
            out_d = {"area": t["area_mm2"].sum(), "all": t["n_all"].sum()}
            for tk in target_keys:
                out_d[tk] = t[f"n_{tk}"].sum()
            return out_d

        inside, outside, edge, far = agg((-100, 0)), agg((0, 100)), agg((0, 50)), agg((50, 100))
        d.update({
            "inside_area_proxy_mm2": inside["area"], "outside_area_proxy_mm2": outside["area"],
            "n_all_inside": inside["all"], "n_all_outside": outside["all"],
        })
        for tk in target_keys:
            tin = float(inside[tk] / inside["area"]) if inside["area"] >= min_band_area_mm2 else np.nan
            tout = float(outside[tk] / outside["area"]) if outside["area"] >= min_band_area_mm2 else np.nan
            fe = float(edge[tk] / edge["area"]) if edge["area"] >= min_band_area_mm2 else np.nan
            ff = float(far[tk] / far["area"]) if far["area"] >= min_band_area_mm2 else np.nan
            d.update({
                f"{tk}_inside_density_proxy_mm2": tin,
                f"{tk}_outside_density_proxy_mm2": tout,
                f"{tk}_exclusion_index_log2": float(np.log2((tout + 1) / (tin + 1))) if np.isfinite(tin) and np.isfinite(tout) else np.nan,
                f"{tk}_edge_density_proxy_mm2": fe,
                f"{tk}_far_density_proxy_mm2": ff,
                f"{tk}_edge_enrichment_log2": float(np.log2((fe + 1) / (ff + 1))) if np.isfinite(fe) and np.isfinite(ff) else np.nan,
                f"n_{tk}_inside": inside[tk], f"n_{tk}_outside": outside[tk],
            })
        metric_rows.append(d)

    spot_metrics = pd.DataFrame(metric_rows).merge(
        coverage_spot[idx + [cov_col, "n_boundary_samples"]], on=idx, how="left", validate="1:1"
    )
    for df, name in [(part, "partition_bands"), (spot_bands, "spot_bands"), (spot_metrics, "spot_metrics"), (qc_df, "qc"), (cover, "boundary_coverage")]:
        df.to_csv(out / f"{name}.csv", index=False)

    if attach_to_obs:
        adata.obs["tumor_signed_boundary_um"] = sd_all
        adata.obs["tumor_cluster_reference"] = refs_all
        adata.uns["tumor_boundary_analysis"] = {
            "epithelial_celltype_key": epithelial_celltype_key,
            "target_celltype_key": target_celltype_key,
            "target_keys": target_keys, "coverage_target": cov_key,
            "grid_um": grid_um, "n_unassigned_partition_cells": n_missing,
        }
    return {
        "partition_bands": part, "spot_bands": spot_bands, "spot_metrics": spot_metrics,
        "qc": qc_df, "boundary_coverage": cover, "target_keys": target_keys,
    }


# %% 2. Newly Implemented: compare_boundary_groups()
def compare_boundary_groups(
    spot_metrics,
    group_key="class",
    sample_key="orig.ident",
    patient_key=None,
    metrics=None,
    group_order=None,
    summary="median",
    min_replicates=3,
    alpha=0.05,
    show_ns=False,
    plot=True,
    show_plots=True,
    out_dir="GNEC_tumor_boundary/group_comparisons",
):
    """在 spot 或 patient 级别比较各边界指标（排除指数、边缘富集指数、边界覆盖率、内外密度）的临床组间差异。"""
    df = spot_metrics.copy()
    if group_key not in df.columns:
        raise KeyError(f"spot_metrics 缺少 {group_key}")
    df[group_key] = df[group_key].astype("string").str.strip()
    df = df.dropna(subset=[group_key]).copy()

    if metrics is None:
        suffixes = ("_density_proxy_mm2", "_exclusion_index_log2", "_edge_enrichment_log2", "_boundary_coverage_proxy")
        metrics = [c for c in df.columns if c.endswith(suffixes)]
    if not metrics:
        raise ValueError("未找到可比较的数值边界指标。")

    unit_col = patient_key if (patient_key is not None and patient_key in df.columns) else sample_key
    if df.groupby(unit_col)[group_key].nunique().gt(1).any():
        raise ValueError(f"同一 {unit_col} 对应多个临床组。")
    unit_df = df.groupby([unit_col, group_key], observed=True, as_index=False)[metrics].agg(summary)

    seen = sorted(unit_df[group_key].astype(str).unique())
    g_order = seen if group_order is None else [str(x) for x in group_order]
    assert set(g_order) == set(seen), f"group_order 与实际组不匹配: {seen}"

    omni_rows, pair_rows = [], []
    for m in metrics:
        vecs = {g: unit_df.loc[unit_df[group_key] == g, m].dropna().to_numpy(dtype=float) for g in g_order}
        p_omni = np.nan
        if all(len(vecs[g]) >= min_replicates for g in g_order):
            vals = np.concatenate(list(vecs.values()))
            if np.allclose(vals, vals[0]):
                p_omni = 1.0
            elif len(g_order) == 2:
                p_omni = float(mannwhitneyu(vecs[g_order[0]], vecs[g_order[1]], alternative="two-sided").pvalue)
            else:
                p_omni = float(kruskal(*(vecs[g] for g in g_order)).pvalue)
        omni_rows.append({
            "metric": m, "unit": unit_col,
            "test": "Kruskal-Wallis" if len(g_order) > 2 else "Mann-Whitney U",
            **{f"n_{g}": len(vecs[g]) for g in g_order}, "p_raw": p_omni,
        })
        for g1, g2 in combinations(g_order, 2):
            a, b = vecs[g1], vecs[g2]
            p = np.nan
            if min(len(a), len(b)) >= min_replicates:
                p = 1.0 if np.allclose(np.r_[a, b], a[0]) else float(mannwhitneyu(a, b, alternative="two-sided").pvalue)
            pair_rows.append({
                "metric": m, "group1": g1, "group2": g2, "n1": len(a), "n2": len(b),
                "median1": float(np.median(a)) if len(a) else np.nan,
                "median2": float(np.median(b)) if len(b) else np.nan,
                "delta_median": float(np.median(b) - np.median(a)) if len(a) and len(b) else np.nan,
                "p_raw": p,
            })

    omnibus = _adjust_p(pd.DataFrame(omni_rows))
    omnibus["significance"] = omnibus["p_adj"].map(_sig_star)
    pairwise = _adjust_p(pd.DataFrame(pair_rows))
    pairwise["significance"] = pairwise["p_adj"].map(_sig_star)

    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    unit_df.to_csv(out / "boundary_unit_metrics.csv", index=False)
    omnibus.to_csv(out / "Boundary_Omnibus_FDR.csv", index=False)
    pairwise.to_csv(out / "Boundary_Pairwise_FDR.csv", index=False)

    if plot:
        pal = dict(zip(g_order, ["#AAB5A8", "#B88A8D", "#9EAFC2", "#C9B5D1"][:len(g_order)]))
        ncols = min(3, len(metrics))
        nrows = int(np.ceil(len(metrics) / ncols))
        with mpl.rc_context({"pdf.fonttype": 42, "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"]}):
            fig, axes = plt.subplots(nrows, ncols, figsize=(4.5 * ncols, 4.3 * nrows), squeeze=False)
            for i, m in enumerate(metrics):
                ax = axes.flat[i]
                sub = unit_df[[group_key, m]].dropna()
                if len(sub):
                    sns.boxplot(
                        data=sub, x=group_key, y=m, order=g_order,
                        hue=group_key, hue_order=g_order, palette=pal, dodge=False, legend=False,
                        showfliers=False, width=0.5, lw=1.1, boxprops={"alpha": 0.65}, ax=ax,
                    )
                    sns.stripplot(data=sub, x=group_key, y=m, order=g_order, color="#253241", size=4, jitter=0.15, alpha=0.8, ax=ax)
                    ymax, ymin = float(sub[m].max()), float(sub[m].min())
                    step = max((ymax - ymin) * 0.12, 0.2)
                    cur = ymax + step
                    ann = pairwise[(pairwise["metric"] == m) & ((pairwise["p_adj"] < alpha) | show_ns)]
                    for _, row in ann.iterrows():
                        x1, x2 = g_order.index(row["group1"]), g_order.index(row["group2"])
                        ax.plot([x1, x1, x2, x2], [cur, cur + step * 0.25, cur + step * 0.25, cur], c="black", lw=1.0)
                        ax.text((x1 + x2) / 2, cur + step * 0.3, f"{row['significance']} q={row['p_adj']:.2g}", ha="center", va="bottom", fontsize=8)
                        cur += step * 1.6
                    ax.set_ylim(bottom=ymin - step * 0.5, top=max(cur + step * 0.4, ymax + step))
                q = omnibus.loc[omnibus["metric"] == m, "p_adj"].iloc[0]
                ax.set_title(f"{m}\nFDR = {q:.2e}" if pd.notna(q) else f"{m}\nFDR = NA", fontsize=9.5, fontweight="bold")
                ax.set(xlabel="", ylabel="")
                ax.tick_params(axis="x", rotation=25)
                ax.spines[["top", "right"]].set_visible(False)
            for ax in axes.flat[len(metrics):]:
                ax.set_visible(False)
            fig.tight_layout()
            pdf_path = out / "Boundary_Metrics_Group_Comparison.pdf"
            fig.savefig(pdf_path, bbox_inches="tight")
            if show_plots:
                png_path = pdf_path.with_suffix(".png")
                fig.savefig(png_path, dpi=150, bbox_inches="tight")
                _show_saved_plot_inline(png_path)
            plt.close(fig)

    return {"unit_metrics": unit_df, "omnibus": omnibus, "pairwise": pairwise}


# %% 3. Multi-Celltype Signed Distance Comparison & Boundary Density Profiles
def compare_celltypes_to_tumor(
    adata, source_types=("iCAF", "myoCAF"),
    distance_col="tumor_signed_boundary_um",
    celltype_key="cellanno_l2", sample_key="orig.ident", group_key="class",
    patient_key=None, tech_key="tech", stratify_key=None,
    distance_mode="signed", summary="median",
    group_order=("AC", "NEC", "Stemness"),
    min_source_cells=10, min_replicates=3,
    plot=True, show_plots=True, out_dir="GNEC_celltypes_to_tumor",
):
    labels = [str(t).strip().upper() for t in ([source_types] if isinstance(source_types, str) else list(source_types))]
    if distance_mode not in ("signed", "outside_zero", "outside_only", "absolute", "raw"):
        raise ValueError("Invalid distance_mode")
    if distance_mode != "raw" and distance_col != "tumor_signed_boundary_um":
        raise ValueError("非 raw 模式需要 tumor_signed_boundary_um")

    all_label = adata.obs[celltype_key].astype("string").str.strip().str.upper()
    sel = all_label.isin(labels).fillna(False).to_numpy(dtype=bool)
    obs = adata.obs.iloc[np.flatnonzero(sel)]
    data = pd.DataFrame({
        "source_type": all_label.iloc[np.flatnonzero(sel)].to_numpy(dtype=str),
        "sample": obs[sample_key].astype("string").str.strip().to_numpy(),
        "group": obs[group_key].astype("string").str.strip().to_numpy(),
        "raw_distance": pd.to_numeric(obs[distance_col], errors="coerce").to_numpy(dtype=float),
    })
    data["spot"] = (obs[tech_key].astype("string").str.strip().to_numpy() + "__" + data["sample"]) if (tech_key and tech_key in obs) else data["sample"]
    data["patient_id"] = obs[patient_key].astype("string").str.strip().to_numpy() if patient_key else data["spot"]
    data["niche"] = "ALL" if stratify_key is None else obs[stratify_key].astype("string").str.strip().to_numpy()
    for c in ("sample", "spot", "patient_id", "group", "niche"):
        data[c] = data[c].mask(data[c].astype("string").eq(""))
    data = data.dropna(subset=["sample", "spot", "patient_id", "group", "niche"])

    raw = data["raw_distance"].to_numpy(dtype=float)
    data["distance_um"] = {
        "signed": raw, "raw": raw,
        "outside_zero": np.maximum(raw, 0.0),
        "outside_only": np.where(raw > 0, raw, np.nan),
        "absolute": np.abs(raw),
    }[distance_mode]

    spot = data.groupby(["spot", "patient_id", "group", "niche", "source_type"], observed=True)["distance_um"].agg(
        n_source="size", n_valid="count", median_um="median", mean_um="mean"
    ).reset_index()
    spot["pass_qc"] = (spot["n_source"] >= min_source_cells) & (spot["n_valid"] >= min_source_cells)
    accepted = spot[spot["pass_qc"]].copy()
    metric = "median_um" if summary == "median" else "mean_um"
    patient = accepted.groupby(["patient_id", "group", "niche", "source_type"], observed=True).agg(
        distance_um=(metric, summary), n_spots=("spot", "nunique"), n_source=("n_source", "sum"), n_valid=("n_valid", "sum")
    ).reset_index()

    g_order = sorted(patient["group"].dropna().unique().tolist()) if group_order is None else [str(x) for x in group_order]
    niches = sorted(patient["niche"].unique().tolist())
    klin, clin_pair, src_omni, src_pair = [], [], [], []
    for niche in niches:
        for src in labels:
            sub = patient[(patient["niche"] == niche) & (patient["source_type"] == src)]
            vecs = {g: sub.loc[sub["group"] == g, "distance_um"].to_numpy(dtype=float) for g in g_order}
            enough = [g for g in g_order if len(vecs[g]) >= min_replicates]
            p = np.nan
            if len(enough) >= 2:
                ary = [vecs[g] for g in enough]
                p = 1.0 if np.allclose(np.concatenate(ary), ary[0][0]) else float(
                    kruskal(*ary).pvalue if len(ary) > 2 else mannwhitneyu(*ary, alternative="two-sided").pvalue
                )
            klin.append({"niche": niche, "source_type": src, "p_raw": p, **{f"n_{g}": len(vecs[g]) for g in g_order}})
            for g1, g2 in combinations(g_order, 2):
                x, y = vecs[g1], vecs[g2]
                pp = float(mannwhitneyu(x, y, alternative="two-sided").pvalue) if min(len(x), len(y)) >= min_replicates else np.nan
                clin_pair.append({"niche": niche, "source_type": src, "group1": g1, "group2": g2, "n1": len(x), "n2": len(y), "p_raw": pp})
        for g in g_order:
            sub = patient[(patient["niche"] == niche) & (patient["group"] == g)]
            piv = sub.pivot(index="patient_id", columns="source_type", values="distance_um").reindex(columns=labels)
            comp = piv.dropna()
            p = np.nan
            if len(labels) >= 2 and len(comp) >= min_replicates:
                mat = comp.to_numpy(dtype=float)
                p = 1.0 if np.allclose(mat, mat[:, [0]]) else float(
                    wilcoxon(mat[:, 0], mat[:, 1]).pvalue if len(labels) == 2 else friedmanchisquare(*(comp[s].to_numpy() for s in labels)).pvalue
                )
            src_omni.append({"niche": niche, "group": g, "n_complete": len(comp), "p_raw": p})
            for s1, s2 in combinations(labels, 2):
                pr = piv[[s1, s2]].dropna()
                x, y = pr[s1].to_numpy(dtype=float), pr[s2].to_numpy(dtype=float)
                p2 = np.nan if len(pr) < min_replicates else (1.0 if np.allclose(x, y) else float(wilcoxon(x, y).pvalue))
                src_pair.append({"niche": niche, "group": g, "source1": s1, "source2": s2, "n_paired": len(pr),
                                 "median_diff_s2_minus_s1": float(np.median(y - x)) if len(x) else np.nan, "p_raw": p2})

    res = {
        "spot": spot, "patient": patient,
        "clinical_omnibus": _adjust_p(pd.DataFrame(klin)),
        "clinical_pairwise": _adjust_p(pd.DataFrame(clin_pair)),
        "celltype_omnibus": _adjust_p(pd.DataFrame(src_omni)),
        "celltype_pairwise": _adjust_p(pd.DataFrame(src_pair)),
    }
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    for name, frame in res.items():
        frame.to_csv(out / f"{name}.csv", index=False)

    if plot:
        pal = dict(zip(labels, sns.color_palette("Set2", n_colors=len(labels))))
        with PdfPages(out / "celltype_to_tumor_comparison.pdf") as pdf:
            for niche in niches:
                d = patient.loc[patient["niche"] == niche]
                if d.empty:
                    continue
                fig, ax = plt.subplots(figsize=(max(7, 2.4 * len(g_order) + 1), 5))
                sns.boxplot(data=d, x="group", y="distance_um", hue="source_type", order=g_order, hue_order=labels, palette=pal, showfliers=False, width=0.72, ax=ax)
                sns.stripplot(data=d, x="group", y="distance_um", hue="source_type", order=g_order, hue_order=labels, dodge=True, palette={n: "#253241" for n in labels}, alpha=0.55, size=3, ax=ax)
                h, l = ax.get_legend_handles_labels()
                ax.legend(h[:len(labels)], l[:len(labels)], frameon=False, title="Cell type")
                if distance_mode == "signed":
                    ax.axhline(0, ls="--", color="gray", lw=1)
                ax.set(title=f"{niche} | {distance_col} ({distance_mode})", xlabel="Clinical subtype", ylabel="Distance (μm)")
                ax.spines[["top", "right"]].set_visible(False)
                fig.tight_layout()
                pdf.savefig(fig, bbox_inches="tight")
                if show_plots:
                    display(fig)
                plt.close(fig)
    return res


def plot_boundary_density_profiles(
    spot_bands, group_key="class",
    group_order=("AC", "NEC", "Stemness"),
    metrics=("myoCAF_density_proxy_mm2", "iCAF_density_proxy_mm2"),
    out_pdf="GNEC_tumor_boundary/boundary_density_profiles.pdf",
    min_area_mm2=0.001, show_plots=False,
):
    df = spot_bands.loc[spot_bands["area_mm2"] >= min_area_mm2].copy()
    df["mid_um"] = (df["lo_um"] + df["hi_um"]) / 2.0
    colors = ["#3e9a79", "#ca8163", "#718cb7", "#8e7cc3"]
    with mpl.rc_context({"pdf.fonttype": 42, "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"]}):
        fig, axes = plt.subplots(1, len(metrics), figsize=(6 * len(metrics), 4.5), squeeze=False)
        for ax, metric in zip(axes[0], metrics):
            if metric not in df.columns:
                raise KeyError(f"spot_bands 中找不到列 {metric!r}；可用列: {list(df.columns)}")
            for color, g in zip(colors, group_order):
                sub = df.loc[df[group_key] == g]
                if sub.empty:
                    continue
                agg = sub.groupby("mid_um")[metric].agg(
                    med="median", q25=lambda v: v.quantile(0.25), q75=lambda v: v.quantile(0.75)
                ).sort_index()
                x = agg.index.to_numpy(dtype=float)
                ax.plot(x, agg["med"].to_numpy(dtype=float), "-o", label=str(g), color=color)
                ax.fill_between(x, agg["q25"].to_numpy(dtype=float), agg["q75"].to_numpy(dtype=float), color=color, alpha=0.17)
            ax.axvline(0, ls="--", lw=1, color="#777777")
            ax.set(
                xlabel="Signed distance to tumor footprint (μm)",
                ylabel="Cells / mm² (cell-supported proxy)",
                title=metric.replace("_density_proxy_mm2", ""),
            )
            ax.spines[["top", "right"]].set_visible(False)
            ax.legend(frameon=False)
        fig.suptitle("Tumor boundary: spot medians and IQR", y=1.03)
        fig.tight_layout()
        out = Path(out_pdf)
        out.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(out, bbox_inches="tight")
        if show_plots:
            png_path = out.with_suffix(".png")
            fig.savefig(png_path, dpi=150, bbox_inches="tight")
            _show_saved_plot_inline(png_path)
        plt.close(fig)
    return out


# %% 4. Run Tumor Boundary Analysis (myoCAF & iCAF — Cleanly Labeled)
PATIENT_KEY = "patient_id" if "patient_id" in adata.obs else None

result = analyze_tumor_boundary(
    adata,
    sample_key="orig.ident",
    group_key="class",
    patient_key=PATIENT_KEY,
    epithelial_celltype_key="leiden2_l1",
    epithelial_type="EPITHELIAL",
    target_celltype_key="cellanno_l2",
    target_specs={"myoCAF": ["myoCAF"], "iCAF": ["iCAF"]},  # 可直接追加如 "CD8T": ["CD8_T"]
    coverage_target="myoCAF",
    spatial_key="spatial_um",
    reference_mask_col="distance_to_EPITHELIAL_k3_mean_dbscan_um_reference_mask",
    n_example_maps=8,
    show_plots=True,
    out_dir="GNEC_tumor_boundary",
)
display(result["qc"].head())
display(result["spot_metrics"].head())

stats = compare_boundary_groups(
    result["spot_metrics"],
    group_key="class",
    sample_key="orig.ident",
    patient_key=PATIENT_KEY,
    group_order=["AC", "NEC", "Stemness"],
    plot=True,
    show_plots=True,
    out_dir="GNEC_tumor_boundary/group_comparisons",
)
display(stats["omnibus"])
display(stats["pairwise"])

profile_path = plot_boundary_density_profiles(
    result["spot_bands"],
    group_key="class",
    group_order=("AC", "NEC", "Stemness"),
    metrics=("myoCAF_density_proxy_mm2", "iCAF_density_proxy_mm2"),
    show_plots=True,
    out_pdf="GNEC_tumor_boundary/boundary_density_profiles.pdf",
)
print("分带密度曲线已保存:", profile_path)

# 可选：直接比较 myoCAF vs iCAF 到肿瘤边界的有符号距离（全肿瘤或按 Niche 分层）
signed_cmp = compare_celltypes_to_tumor(
    adata,
    source_types=("iCAF", "myoCAF"),
    distance_col="tumor_signed_boundary_um",
    celltype_key="cellanno_l2",
    sample_key="orig.ident",
    group_key="class",
    patient_key=PATIENT_KEY,
    stratify_key=None,
    distance_mode="signed",
    out_dir="GNEC_tumor_boundary/myoCAF_vs_iCAF_signed_distance",
)
