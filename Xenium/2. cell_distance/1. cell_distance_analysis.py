# %% 0. Imports & Helpers
from pathlib import Path
from itertools import combinations
import re
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.spatial import cKDTree
from scipy.stats import kruskal, friedmanchisquare, mannwhitneyu, wilcoxon
from sklearn.cluster import DBSCAN
from statsmodels.stats.multitest import multipletests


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


# %% 1. Distance Calculation (Raw & Optional DBSCAN Cluster Filtering)
def calculate_distance_to_types(
    adata, reference_types="all", sample_key="orig.ident",
    celltype_key="celltype", spatial_key="spatial_um",
    tech_key="tech", partition_key="auto", k=1, qc_csv=None,
    dbscan_filter=False, dbscan_eps_um=30.0,
    dbscan_min_samples=4, dbscan_min_cluster_cells=15,
    dbscan_core_only=False, dbscan_save_mask=True,
):
    if not isinstance(k, (int, np.integer)) or k < 1:
        raise ValueError("k must be a positive integer")
    if not adata.obs_names.is_unique:
        raise ValueError("obs_names must be unique")
    for col in (sample_key, celltype_key):
        if col not in adata.obs:
            raise KeyError(f"Missing obs[{col!r}]")
    if spatial_key not in adata.obsm:
        raise KeyError(f"Missing obsm[{spatial_key!r}]")
    coords = np.asarray(adata.obsm[spatial_key], dtype=np.float64)
    if coords.ndim != 2 or coords.shape[0] != adata.n_obs or coords.shape[1] < 2:
        raise ValueError("Spatial coordinates must have shape (n_cells, >=2)")
    coords = coords[:, :2]
    if not np.isfinite(coords).all():
        raise ValueError("Spatial coordinates contain NaN or Inf")
    if dbscan_filter and (
        not np.isfinite(dbscan_eps_um) or dbscan_eps_um <= 0
        or dbscan_min_samples < 2 or dbscan_min_cluster_cells < dbscan_min_samples
    ):
        raise ValueError("DBSCAN needs eps>0 and min_cluster_cells >= min_samples >= 2")

    types = _cell_labels(adata.obs[celltype_key]).fillna("UNKNOWN").replace("", "UNKNOWN").to_numpy(dtype=str)
    all_types = sorted(pd.unique(types).tolist())
    if isinstance(reference_types, str) and reference_types.strip().lower() == "all":
        refs = [x for x in all_types if x not in ("<NA>", "UNKNOWN", "NAN", "NONE", "")]
    else:
        refs = [reference_types] if isinstance(reference_types, str) else list(reference_types)
        refs = [str(x).strip().upper() for x in refs]
    invalid = set(refs) - set(all_types)
    if not refs or len(set(refs)) != len(refs) or invalid:
        raise ValueError(f"Invalid reference_types; missing={sorted(invalid)}, available={all_types}")
    sanitized = [re.sub(r"[^A-Za-z0-9_]+", "_", x).strip("_") for x in refs]

    if partition_key == "auto":
        partition_key = "spatial_group" if "spatial_group" in adata.obs else None
    if partition_key is None and tech_key in adata.obs and adata.obs[tech_key].astype("string").str.lower().eq("cosmx").any():
        raise ValueError("CosMx 存在局部 FOV 坐标，请提供 partition_key='spatial_group'。")

    group_cols = [c for c in (tech_key, sample_key, partition_key) if c is not None and c in adata.obs]
    group_cols = list(dict.fromkeys(group_cols))
    key_data = adata.obs[group_cols].astype("string").apply(lambda s: s.str.strip())
    valid_pos = np.flatnonzero((key_data.notna().all(axis=1) & key_data.ne("").all(axis=1)).to_numpy())
    grouping = key_data.iloc[valid_pos]
    groups = [(lbl, valid_pos[pos]) for lbl, pos in grouping.groupby(group_cols, sort=False, observed=True).indices.items()]

    qc_rows, columns = [], {}
    metadata = adata.uns.setdefault("distance_to_metadata", {})
    for ref, ref_safe in zip(refs, sanitized):
        stem = f"distance_to_{ref_safe}" if k == 1 else f"distance_to_{ref_safe}_k{k}_mean"
        col = f"{stem}_dbscan_um" if dbscan_filter else f"{stem}_um"
        dest = np.full(adata.n_obs, np.nan, dtype=np.float32)
        kept_mask = np.zeros(adata.n_obs, dtype=bool) if dbscan_filter else None
        mask_col = f"{col}_reference_mask" if dbscan_filter and dbscan_save_mask else None

        for label, ids in groups:
            ids = np.asarray(ids, dtype=np.int64)
            all_ref_ids = ids[types[ids] == ref]
            query_ids = ids[types[ids] != ref]
            dest[all_ref_ids] = 0.0
            reference_ids = all_ref_ids
            n_clusters_kept = np.nan

            if dbscan_filter:
                reference_ids = np.empty(0, dtype=np.int64)
                n_clusters_kept = 0
                if len(all_ref_ids) >= dbscan_min_samples:
                    db = DBSCAN(eps=dbscan_eps_um, min_samples=int(dbscan_min_samples), algorithm="kd_tree", n_jobs=1)
                    labels = db.fit_predict(coords[all_ref_ids])
                    nonnoise = labels >= 0
                    if nonnoise.any():
                        sizes = np.bincount(labels[nonnoise])
                        good_labels = np.flatnonzero(sizes >= dbscan_min_cluster_cells)
                        keep = np.isin(labels, good_labels)
                        n_clusters_kept = len(good_labels)
                        if dbscan_core_only:
                            core = np.zeros(len(all_ref_ids), dtype=bool)
                            core[db.core_sample_indices_] = True
                            keep &= core
                        reference_ids = all_ref_ids[keep]
                        if dbscan_save_mask:
                            kept_mask[reference_ids] = True

            n_computed = 0
            if len(reference_ids) >= k and len(query_ids):
                tree = cKDTree(coords[reference_ids])
                distances, _ = tree.query(coords[query_ids], k=int(k), workers=1)
                values = distances if k == 1 else np.asarray(distances).mean(axis=1)
                dest[query_ids] = np.asarray(values, dtype=np.float32)
                n_computed = len(query_ids)

            sample_label = label if isinstance(label, tuple) else (label,)
            qc_rows.append({
                **dict(zip(group_cols, map(str, sample_label))),
                "reference_type": ref, "dbscan_filter": dbscan_filter,
                "n_reference_raw": len(all_ref_ids), "n_reference_kept": len(reference_ids),
                "n_reference_excluded": len(all_ref_ids) - len(reference_ids),
                "n_clusters_kept": n_clusters_kept,
                "n_query": len(query_ids), "n_query_with_distance": n_computed,
                "status": "ok" if len(reference_ids) >= k else "too_few_reference",
            })

        adata.obs[col] = dest
        if mask_col is not None:
            adata.obs[mask_col] = kept_mask
        metadata[col] = {
            "reference_type": ref, "k": int(k), "units": "um",
            "dbscan_filter": bool(dbscan_filter), "celltype_key": celltype_key,
            "reference_mask_col": mask_col,
        }
        columns[ref] = col
        n_fin = np.count_nonzero(np.isfinite(dest) & (types != ref))
        print(f"{ref} -> {col}: valid non-reference distances = {n_fin:,}")

    qc = pd.DataFrame(qc_rows)
    if qc_csv is not None:
        Path(qc_csv).parent.mkdir(parents=True, exist_ok=True)
        qc.to_csv(qc_csv, index=False)
    return columns, qc


# %% 2. Compare Distances Across Clinical Groups & Between Source Subtypes
def compare_distance_groups(
    adata, source_type, distance_col, group_key="class",
    sample_key="orig.ident", celltype_key="cellanno_l2",
    patient_key=None, tech_key="tech", stratify_key=None,
    summary="median", min_source_cells=10, min_replicates=3,
    paired=False, group_order=None, alpha=0.05,
    show_ns=False, out_dir="Distance_results", plot=True,
    compare_sources_within_group=True,
):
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
        raise ValueError("无通过 QC 的 spot，请检查 min_source_cells 或距离列有效值。")

    patient_res = accepted.groupby(["source_type", "patient_id", "group", "niche"], observed=True).agg(
        distance_um=(f"{summary}_distance_um", summary),
        n_spots=("spot", "nunique"), n_source=("n_source", "sum"), n_valid=("n_valid", "sum"),
    ).reset_index()

    seen_groups = sorted(patient_res["group"].astype(str).unique())
    group_order = seen_groups if group_order is None else list(map(str, group_order))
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
                if min(map(len, vectors.values())) < min_replicates:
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
    pairwise = _fdr(pd.DataFrame(group_pair_rows))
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
        colors = dict(zip(group_order, sns.color_palette("Set2", len(group_order))))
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
                        showfliers=False, width=0.55, linewidth=1.1, boxprops={"alpha": 0.65}, ax=ax,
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
                fig.suptitle(f"{source} → {distance_col}", y=1.01, fontsize=13)
                fig.tight_layout()
                fname = "Distance_group_boxplots.pdf" if len(sources) == 1 else f"Distance_group_boxplots_{_safe_ref_name(source)}.pdf"
                fig.savefig(out / fname, bbox_inches="tight")
                plt.show()
                plt.close(fig)

    return {"spot": spot_res, "patient": patient_res, "omnibus": omnibus, "pairwise": pairwise, "source_pairwise": source_pairwise}


# %% 3. Run Both Raw & DBSCAN Distances + Group Comparisons (Isolated Output Dirs)
PATIENT_KEY = "patient_id" if "patient_id" in adata.obs else None

# 同时生成 raw 和 DBSCAN 过滤距离列（避免后续 KeyError）
colmap_raw, qc_raw = calculate_distance_to_types(
    adata, reference_types="Epithelial", k=3,
    celltype_key="leiden2_l1", sample_key="orig.ident", spatial_key="spatial_um",
    dbscan_filter=False, qc_csv="Distance_results/qc_epithelial_k3_raw.csv",
)
colmap_db, qc_db = calculate_distance_to_types(
    adata, reference_types="Epithelial", k=3,
    celltype_key="leiden2_l1", sample_key="orig.ident", spatial_key="spatial_um",
    dbscan_filter=True, dbscan_eps_um=20.0, dbscan_min_samples=4, dbscan_min_cluster_cells=15,
    dbscan_core_only=False, qc_csv="Distance_results/qc_epithelial_k3_dbscan.csv",
)

# 1) 3 分类 (AC / NEC / Stemness) — 分 Niche 与不分 Niche
res_class_niche = compare_distance_groups(
    adata, source_type=["iCAF", "myoCAF"],
    distance_col=colmap_raw["EPITHELIAL"],
    sample_key="orig.ident", group_key="class", celltype_key="cellanno_l2",
    patient_key=PATIENT_KEY, stratify_key="NICHES",
    summary="median", min_source_cells=10, min_replicates=3,
    out_dir="Distance_results/class_raw_By_Niche",
)
res_class_all = compare_distance_groups(
    adata, source_type=["iCAF", "myoCAF"],
    distance_col=colmap_raw["EPITHELIAL"],
    sample_key="orig.ident", group_key="class", celltype_key="cellanno_l2",
    patient_key=PATIENT_KEY, stratify_key=None,
    summary="median", min_source_cells=10, min_replicates=3,
    out_dir="Distance_results/class_raw_No_Niche",
)

# 2) 2 分类 (NE vs non_NE) — 使用 DBSCAN 过滤距离，写入独立目录避免覆盖
neuro_map = {"NEC": "NE", "AC": "non_NE", "Stemness": "non_NE"}
adata.obs["neuroendocrine_type"] = adata.obs["class"].astype(str).map(neuro_map).astype("category")
print(adata.obs["neuroendocrine_type"].value_counts(dropna=False))

res_ne_niche = compare_distance_groups(
    adata, source_type=["iCAF", "myoCAF"],
    distance_col=colmap_db["EPITHELIAL"],
    sample_key="orig.ident", group_key="neuroendocrine_type", celltype_key="cellanno_l2",
    patient_key=PATIENT_KEY, stratify_key="NICHES",
    summary="median", min_source_cells=10, min_replicates=3,
    out_dir="Distance_results/NE_dbscan_By_Niche",
)
