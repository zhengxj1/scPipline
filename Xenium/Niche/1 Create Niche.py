# %% 0. Imports & Parameters
from pathlib import Path
import inspect
import numpy as np
import pandas as pd
import scanpy as sc
import anndata as ad
import squidpy as sq
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
import seaborn as sns
from scipy import sparse
from scipy.spatial import cKDTree
from scipy.cluster.hierarchy import linkage, dendrogram
from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA
from sklearn.cluster import MiniBatchKMeans
from sklearn.metrics import silhouette_score
from threadpoolctl import threadpool_limits
import matplotlib as mpl
if hasattr(ad.settings, "allow_write_nullable_strings"):
    ad.settings.allow_write_nullable_strings = True

mpl.rcParams["pdf.fonttype"] = 42
mpl.rcParams["ps.fonttype"] = 42
mpl.rcParams["font.sans-serif"] = ["Arial", "Helvetica", "DejaVu Sans"]

INPUT_H5AD = Path("/media/jing/6925d280-b75f-4b1b-8820-c188dfe9f7cf/home/jing/ALL data/project/GNEC/6. Xenium/spanalysis/adata_sp20261024_subtypes_level6B.h5ad")
OUT = Path("/media/jing/6925d280-b75f-4b1b-8820-c188dfe9f7cf/home/jing/ALL data/project/GNEC/6. Xenium/spanalysis/neighbors_neighborhood/tumor_niche_step_by_step")
OUT.mkdir(parents=True, exist_ok=True)
GRAPH_FILE = OUT / "tumor_spatial_graphs_20_40_60_80um.h5ad"

TECH_KEY = "tech"
SAMPLE_KEY = "orig.ident"
CELLTYPE_KEY = "leiden2_l1"

XENIUM_SPATIAL_KEY = "spatial"
COSMX_SPATIAL_KEY = "spatial_fov"
XENIUM_UM_PER_UNIT = 1.0
COSMX_UM_PER_UNIT = 0.12
COSMX_GLOBAL = False
COSMX_FOV_KEY = "fov"

RADII = np.array([20.0, 40.0, 60.0, 80.0])
MIN_TOTAL_NEIGHBORS = 3
TRAIN_MAX_CELLS = 100_000
PCA_COMPONENTS = 25
K_ALL = 8
RANDOM_SEED = 42
N_PERMS = 200
COLOR_MAPPING =color_maping.copy()
K_CANDIDATES = list(range(1, 20))
SILHOUETTE_MAX_CELLS = 1000
RANK_MAX_CELLS_PER_NICHE = 2500
UMAP_MAX_CELLS = 100_000

# 查看 Step 5C/5D 结果后更新此字典，再单独重跑 Step 5F 即可同步所有注释结果与图表
NICHES_NAME_MAP = {
    "CN_00": "Epithelial-dominant",
    "CN_01": "Myeloid-lymphoid mixed",
    "CN_02": "Plasma cell-enriched",
    "CN_03": "B cell-enriched",
    "CN_04": "Vascular-stromal",
    "CN_05": "Epithelial-stromal mixed",
    "CN_06": "Fibroblast-enriched",
    "CN_07": "Epithelial-immune mixed",
}

# 后半部分快捷距离统计参数（不影响前面的 NICHES）
CENTER_TYPES = ["FIBRO"]
TARGET_TYPES = ["T", "MYELOID", "EPITHELIAL"]
DISTANCE_RADIUS = 80
SAVE_ALL_PAIR_DISTANCES = False
PAIR_BATCH_SIZE = 1000
def apply_categorical_colors(adata_obj, col, preferred_map=None, fallback_cmap="tab20"):
    """
    为 adata_obj.obs[col] 绑定与类别顺序严格对齐的十六进制颜色列表，
    写入标准 Scanpy 槽位 adata_obj.uns[f'{col}_colors']，并返回 (resolved_dict, color_list)。
    """
    if not isinstance(adata_obj.obs[col].dtype, pd.CategoricalDtype):
        adata_obj.obs[col] = pd.Categorical(adata_obj.obs[col])
    cats = [str(c) for c in adata_obj.obs[col].cat.categories]
    pref = {str(k): str(v) for k, v in (preferred_map or {}).items()}
    pool = [mpl.colors.to_hex(c) for c in plt.get_cmap(fallback_cmap).colors]
    used = set(pref.values())
    extra_pool = [c for c in pool if c not in used] + pool

    resolved = {}
    extra_idx = 0
    for cat in cats:
        if cat in pref:
            resolved[cat] = pref[cat]
        else:
            resolved[cat] = extra_pool[extra_idx % len(extra_pool)]
            extra_idx += 1

    color_list = [resolved[cat] for cat in cats]
    adata_obj.uns[f"{col}_colors"] = color_list
    return resolved, color_list

# %% 1. Load metadata & standardize coordinates (μm)
adata_raw = sc.read_h5ad(INPUT_H5AD, backed="r")
obs = adata_raw.obs.copy()
assert obs.index.is_unique, "obs_names 必须唯一"
for col in [TECH_KEY, SAMPLE_KEY, CELLTYPE_KEY]:
    assert col in obs.columns, f"缺少 obs 列: {col}"

obs["celltype"] = pd.Categorical(
    obs[CELLTYPE_KEY].astype("string")
    .fillna("UNKNOWN").str.strip()
    .replace("", "UNKNOWN").astype(str)
)
celltype_names = list(obs["celltype"].cat.categories)
print("细胞类型数量:", len(celltype_names))
print(obs["celltype"].value_counts())

tech = obs[TECH_KEY].astype("string").str.strip().str.casefold()
sample = obs[SAMPLE_KEY].astype("string").str.strip()
assert tech.notna().all() and sample.notna().all()
assert tech.isin(["xenium", "cosmx"]).all(), "tech 必须为 Xenium 或 CosMx"

N = len(obs)
xy_um = np.full((N, 2), np.nan, dtype=np.float64)
for platform, key, scale in [
    ("xenium", XENIUM_SPATIAL_KEY, XENIUM_UM_PER_UNIT),
    ("cosmx", COSMX_SPATIAL_KEY, COSMX_UM_PER_UNIT),
]:
    m = tech.to_numpy(dtype=str) == platform
    if not m.any():
        continue
    assert key in adata_raw.obsm, f"找不到 obsm[{key!r}]"
    raw = np.asarray(adata_raw.obsm[key])
    assert raw.shape[0] == N and raw.shape[1] >= 2
    xy_um[m] = raw[m, :2] * scale

assert np.isfinite(xy_um).all(), "空间坐标存在 NaN 或无穷大"
print("μm 坐标范围:", xy_um.min(axis=0), xy_um.max(axis=0))


# %% 2. Build spatial partitions (tech x sample x CosMx FOV)
partition = np.full(N, "GLOBAL", dtype=object)
cosmx_mask = tech.to_numpy(dtype=str) == "cosmx"
if cosmx_mask.any() and not COSMX_GLOBAL:
    assert COSMX_FOV_KEY in obs.columns, f"没有 CosMx FOV 列: {COSMX_FOV_KEY}"
    assert obs.loc[cosmx_mask, COSMX_FOV_KEY].notna().all()
    partition[cosmx_mask] = obs.loc[cosmx_mask, COSMX_FOV_KEY].astype(str).to_numpy()

group_table = pd.DataFrame({
    "tech": tech.astype(str).to_numpy(),
    "sample": sample.astype(str).to_numpy(),
    "partition": partition,
}, index=obs.index)
group_codes, _ = pd.factorize(pd.MultiIndex.from_frame(group_table), sort=False)
obs["spatial_group"] = pd.Categorical([f"G{x:06d}" for x in group_codes])
obs["tech_std"] = tech.astype(str).to_numpy()
obs["sample_std"] = sample.astype(str).to_numpy()

adata_sp = ad.AnnData(obs=obs)
adata_sp.obsm["spatial_um"] = xy_um
# 绑定细胞类型配色
celltype_color_map, celltype_color_list = apply_categorical_colors(
    adata_sp, "celltype", COLOR_MAPPING.get("CELLTYPE"), fallback_cmap="tab20"
)
COLOR_MAPPING["CELLTYPE"] = celltype_color_map

print("空间组数量:", adata_sp.obs["spatial_group"].nunique())
print(adata_sp.obs.groupby("spatial_group", observed=True).size().describe())
adata_raw.file.close()
del adata_raw


# %% 3. Build Squidpy multi-radius spatial graphs
for r in RADII:
    key = f"r{int(r)}um"
    print("建立空间图:", key)
    if hasattr(sq.gr, "spatial_neighbors_radius"):
        sq.gr.spatial_neighbors_radius(
            adata_sp, radius=float(r), spatial_key="spatial_um",
            library_key="spatial_group", key_added=key, set_diag=False,
        )
    else:
        sq.gr.spatial_neighbors(
            adata_sp, radius=float(r), coord_type="generic",
            spatial_key="spatial_um", library_key="spatial_group",
            key_added=key, set_diag=False,
        )
    A = adata_sp.obsp[f"{key}_connectivities"]
    D = adata_sp.obsp[f"{key}_distances"]
    assert A.shape == (N, N) and D.shape == (N, N)
    assert not np.any(A.diagonal()), "连接矩阵对角线应为 0"
    print("  edges:", A.nnz, "distances:", D.nnz)

adata_sp.write_h5ad(GRAPH_FILE, compression="gzip")
print("空间图已保存:", GRAPH_FILE)

adata_sp = sc.read_h5ad(GRAPH_FILE)

print(adata_sp)
print(adata_sp.obsp.keys())
# %% 4. Compute 4-ring concentric neighborhood compositions
celltype_names = list(adata_sp.obs["celltype"].cat.categories)
codes = adata_sp.obs["celltype"].cat.codes.to_numpy()
assert (codes >= 0).all(), "发现未编码的细胞类型"
N = adata_sp.n_obs
C, R = len(celltype_names), len(RADII)
onehot = sparse.csr_matrix(
    (np.ones(N, dtype=np.float32), (np.arange(N), codes)),
    shape=(N, C),
)

previous = np.zeros((N, C), dtype=np.float32)
ring_counts = np.zeros((N, R), dtype=np.int32)
X_neighborhood = np.zeros((N, R * C), dtype=np.float32)
ring_names = []
prev_r = 0

for k, r in enumerate(RADII):
    A = adata_sp.obsp[f"r{int(r)}um_connectivities"]
    cumulative = (A @ onehot).toarray().astype(np.float32)
    counts = cumulative - previous
    assert np.all(counts >= -1e-5), "不同半径的累计邻居数不单调"
    counts = np.maximum(counts, 0)
    totals = counts.sum(axis=1)
    ring_counts[:, k] = totals.astype(np.int32)
    X_neighborhood[:, k * C:(k + 1) * C] = np.divide(
        counts, totals[:, None],
        out=np.zeros_like(counts), where=totals[:, None] > 0,
    )
    ring_names.append(f"{int(prev_r)}_{int(r)}um")
    previous = cumulative
    prev_r = r

feature_names = [f"{ct}__{ring}" for ring in ring_names for ct in celltype_names]
adata_sp.obsm["X_niche_features"] = X_neighborhood
adata_sp.uns["niche_feature_names"] = feature_names
for i, ring in enumerate(ring_names):
    adata_sp.obs[f"n_neighbors_{ring}"] = ring_counts[:, i]
adata_sp.obs["n_neighbors_total"] = ring_counts.sum(axis=1)
valid = adata_sp.obs["n_neighbors_total"].to_numpy() >= MIN_TOTAL_NEIGHBORS

sums = X_neighborhood.reshape(N, R, C).sum(axis=2)
assert np.allclose(sums[ring_counts > 0], 1.0, atol=1e-5)
assert np.all(sums[ring_counts == 0] == 0.0)
print("邻域特征矩阵:", X_neighborhood.shape, "| 有效中心细胞:", valid.sum(), "/", N)


# %% 5. PCA + Elbow / Silhouette evaluation
chosen = np.flatnonzero(valid)
assert len(chosen) > K_ALL, "有效细胞数不足以执行 KMeans"
X = X_neighborhood[chosen]

rng = np.random.default_rng(RANDOM_SEED)
train = rng.choice(len(chosen), size=min(len(chosen), TRAIN_MAX_CELLS), replace=False)
scaler = StandardScaler().fit(X[train])
X_scaled = scaler.transform(X).astype(np.float32)

n_pcs = min(PCA_COMPONENTS, X_scaled.shape[1], len(train) - 1)
assert n_pcs >= 2
pca = PCA(n_components=n_pcs, svd_solver="randomized", random_state=RANDOM_SEED)
pca.fit(X_scaled[train])
PCs = pca.transform(X_scaled)
print(f"PCA ({n_pcs} PCs) 累计解释方差: {pca.explained_variance_ratio_.sum():.3f}")
del X_scaled

eval_n = min(SILHOUETTE_MAX_CELLS, len(chosen))
eval_pos = rng.choice(len(chosen), size=eval_n, replace=False)
K_results = []
for k_test in K_CANDIDATES:
    if k_test < 1 or k_test > len(train):
        continue
    model_test = MiniBatchKMeans(
        n_clusters=int(k_test), random_state=RANDOM_SEED, batch_size=2048, n_init=3
    )
    model_test.fit(PCs[train])
    sil = np.nan
    if 2 <= k_test < eval_n:
        eval_labels = model_test.predict(PCs[eval_pos])
        if 2 <= len(np.unique(eval_labels)) < eval_n:
            sil = float(silhouette_score(PCs[eval_pos], eval_labels))
    K_results.append({"K": int(k_test), "inertia": float(model_test.inertia_), "silhouette": sil})

K_evaluation = pd.DataFrame(K_results).sort_values("K")
K_evaluation.to_csv(OUT / "NICHES_K_elbow_silhouette.csv", index=False)

fig, axes = plt.subplots(1, 2, figsize=(12, 4.5))
axes[0].plot(K_evaluation["K"], K_evaluation["inertia"], "o-")
axes[0].axvline(K_ALL, color="tab:red", linestyle="--", label=f"Selected K={K_ALL}")
axes[0].set(xlabel="K", ylabel="Inertia", title="NICHES Elbow")
axes[0].legend()
axes[1].plot(K_evaluation["K"], K_evaluation["silhouette"], "o-")
axes[1].axvline(K_ALL, color="tab:red", linestyle="--", label=f"Selected K={K_ALL}")
axes[1].set(xlabel="K", ylabel="Silhouette (sampled)", title="NICHES Silhouette")
axes[1].legend()
fig.tight_layout()
fig.savefig(OUT / "NICHES_Elbow_Silhouette.png", dpi=250)
plt.show()
plt.close(fig)


# %% 5B. Fit final KMeans (K_ALL) & diagnostic summaries (using COLOR_MAPPING)
print(f"参与聚类的细胞数: {len(chosen):,} | K={K_ALL}", flush=True)
km = MiniBatchKMeans(
    n_clusters=K_ALL, random_state=RANDOM_SEED, batch_size=2048, n_init=10
)
with threadpool_limits(limits=2):
    labels = km.fit_predict(PCs)

niche_codes = np.full(adata_sp.n_obs, -1, dtype=np.int32)
niche_codes[chosen] = labels
niche_names = [f"CN_{i:02d}" for i in range(K_ALL)]
adata_sp.obs["NICHES"] = pd.Categorical.from_codes(niche_codes, categories=niche_names)

# 绑定 NICHES 配色（写入 adata_sp.uns["NICHES_colors"]）
niche_color_map, niche_color_list = apply_categorical_colors(
    adata_sp, "NICHES", COLOR_MAPPING.get("NICHES"), fallback_cmap="tab20"
)
COLOR_MAPPING["NICHES"] = niche_color_map
print(adata_sp.obs["NICHES"].value_counts(dropna=False))

# 4-ring neighbor profile
profile = pd.DataFrame(X, index=adata_sp.obs_names[chosen], columns=feature_names)
profile["NICHES"] = adata_sp.obs["NICHES"].iloc[chosen].to_numpy()
cluster_profiles = profile.groupby("NICHES", observed=True).mean().sort_index()
cluster_profiles.to_csv(OUT / "NICHES_neighbor_profiles_4rings.csv")

plt.figure(figsize=(max(13, C * R * 0.35), max(5, K_ALL * 0.38)))
sns.heatmap(cluster_profiles, cmap="viridis", vmin=0, vmax=1)
plt.title("NICHES: neighbor composition by distance ring")
plt.ylabel("NICHES")
plt.xlabel("Neighbor cell type / distance ring")
plt.tight_layout()
plt.savefig(OUT / "NICHES_neighbor_profiles_4rings.png", dpi=250, bbox_inches="tight")
plt.show()
plt.close()

# Center cell composition（使用 CELLTYPE 统一配色）
obs_niche = adata_sp.obs.loc[adata_sp.obs["NICHES"].notna()].copy()
niche_cell_counts = pd.crosstab(obs_niche["NICHES"], obs_niche["celltype"])
niche_cell_fraction = niche_cell_counts.div(niche_cell_counts.sum(axis=1), axis=0)
niche_cell_counts.to_csv(OUT / "NICHES_center_celltype_counts.csv")
niche_cell_fraction.to_csv(OUT / "NICHES_center_celltype_fraction.csv")

ax = niche_cell_fraction.plot(
    kind="bar", stacked=True, figsize=(11, 5.5),
    color=[celltype_color_map[c] for c in niche_cell_fraction.columns],
    edgecolor="white", linewidth=0.4,
)
ax.set(xlabel="NICHES", ylabel="Center-cell type fraction", title="Center-cell composition per Niche")
ax.spines[["top", "right"]].set_visible(False)
ax.legend(bbox_to_anchor=(1.02, 1), loc="upper left", frameon=False, title="Cell type")
plt.tight_layout()
plt.savefig(OUT / "NICHES_center_celltype_composition.pdf", bbox_inches="tight")
plt.show()
plt.close()

# Sample niche abundance（使用 NICHES 统一配色）
sample_niche_counts = pd.crosstab([obs_niche["tech_std"], obs_niche["sample_std"]], obs_niche["NICHES"])
sample_niche_fraction = sample_niche_counts.div(sample_niche_counts.sum(axis=1), axis=0)
sample_niche_counts.to_csv(OUT / "NICHES_sample_counts.csv")
sample_niche_fraction.to_csv(OUT / "NICHES_sample_fraction.csv")

ax = sample_niche_fraction.plot(
    kind="bar", stacked=True, figsize=(max(12, 0.38 * len(sample_niche_fraction)), 5.5),
    color=[niche_color_map[c] for c in sample_niche_fraction.columns],
    edgecolor="none",
)
ax.set(xlabel="Technology / sample", ylabel="Fraction of included cells", title="Niche composition across samples")
ax.spines[["top", "right"]].set_visible(False)
ax.legend(bbox_to_anchor=(1.02, 1), loc="upper left", frameon=False, title="NICHES")
plt.tight_layout()
plt.savefig(OUT / "NICHES_sample_fraction.pdf", bbox_inches="tight")
plt.show()
plt.close()


# %% 5C. Ward dendrogram & spatial preview (top 6 groups, using COLOR_MAPPING)
ward_features = StandardScaler().fit_transform(cluster_profiles.to_numpy())
ward_matrix = linkage(ward_features, method="ward")
pd.DataFrame(ward_matrix, columns=["cluster_1", "cluster_2", "height", "n_members"]).to_csv(
    OUT / "NICHES_Ward_linkage.csv", index=False
)
plt.figure(figsize=(max(9, K_ALL * 0.8), 5.5))
dendrogram(ward_matrix, labels=cluster_profiles.index.astype(str).tolist(), leaf_rotation=45)
plt.title("Ward clustering of mean niche composition")
plt.ylabel("Ward distance (standardized means)")
plt.tight_layout()
plt.savefig(OUT / "NICHES_Ward_dendrogram.png", dpi=250, bbox_inches="tight")
plt.show()
plt.close()

xy_plot = np.asarray(adata_sp.obsm["spatial_um"])
niche_codes_plot = adata_sp.obs["NICHES"].cat.codes.to_numpy()
cmap = ListedColormap(niche_color_list)
norm = BoundaryNorm(np.arange(-0.5, K_ALL + 0.5, 1), K_ALL)
rng_plot = np.random.default_rng(RANDOM_SEED)

group_indices = adata_sp.obs.groupby("spatial_group", observed=True).indices
sorted_groups = sorted(
    group_indices.items(),
    key=lambda item: np.sum(niche_codes_plot[np.asarray(item[1])] >= 0),
    reverse=True,
)

for n_plotted, (group_name, ids) in enumerate(sorted_groups[:6], 1):
    ids = np.asarray(ids, dtype=int)
    plot_ids = ids[(niche_codes_plot[ids] >= 0) & np.isfinite(xy_plot[ids]).all(axis=1)]
    if len(plot_ids) < 10:
        continue
    if len(plot_ids) > 100_000:
        plot_ids = rng_plot.choice(plot_ids, 100_000, replace=False)
    fig, ax = plt.subplots(figsize=(7.5, 6.5))
    sc_plot = ax.scatter(
        xy_plot[plot_ids, 0], xy_plot[plot_ids, 1],
        c=niche_codes_plot[plot_ids], s=1.5, cmap=cmap, norm=norm, linewidths=0, rasterized=True
    )
    cb = fig.colorbar(sc_plot, ax=ax, ticks=np.arange(K_ALL), fraction=0.05, pad=0.03)
    cb.ax.set_yticklabels(niche_names)
    ax.set_aspect("equal", adjustable="box")
    ax.set(xlabel="X (μm)", ylabel="Y (μm)", title=f"NICHES / {group_name}")
    fig.tight_layout()
    fig.savefig(OUT / f"NICHES_spatial_{group_name}.png", dpi=220, bbox_inches="tight")
    plt.show()
    plt.close(fig)


# %% 5D. Exploratory neighbor-feature ranking & UMAP
rank_positions = np.concatenate([
    rng.choice(np.flatnonzero(labels == lid), size=min(np.sum(labels == lid), RANK_MAX_CELLS_PER_NICHE), replace=False)
    for lid in np.unique(labels)
])
niche_feature_adata = ad.AnnData(
    X=np.log1p(X[rank_positions]).astype(np.float32),
    obs=pd.DataFrame(
        {"NICHES": pd.Categorical([f"CN_{x:02d}" for x in labels[rank_positions]], categories=niche_names)},
        index=adata_sp.obs_names[chosen[rank_positions]],
    ),
    var=pd.DataFrame(index=pd.Index(feature_names, name="spatial_feature")),
)
sc.tl.rank_genes_groups(
    niche_feature_adata, groupby="NICHES", method="wilcoxon",
    pts=True, use_raw=False, key_added="rank_neighbor_features",
)
feature_ranking = sc.get.rank_genes_groups_df(niche_feature_adata, group=None, key="rank_neighbor_features")
feature_ranking = feature_ranking.drop(columns=["logfoldchanges"], errors="ignore")
feature_ranking["mean_neighbor_fraction"] = [
    cluster_profiles.loc[str(g), str(n)]
    for g, n in zip(feature_ranking["group"], feature_ranking["names"])
]
feature_ranking.to_csv(OUT / "NICHES_ranked_neighbor_features.csv", index=False)
feature_ranking.sort_values(["group", "scores"], ascending=[True, False]).groupby("group", observed=True).head(10).to_csv(
    OUT / "NICHES_top10_neighbor_features.csv", index=False
)

umap_positions = rng.choice(len(chosen), size=min(len(chosen), UMAP_MAX_CELLS), replace=False)
umap_ids = chosen[umap_positions]
niche_umap_adata = ad.AnnData(
    X=np.zeros((len(umap_ids), 1), dtype=np.float32),
    obs=adata_sp.obs.iloc[umap_ids][["NICHES", "celltype", "sample_std"]].copy(),
    var=pd.DataFrame(index=["placeholder"]),
)
niche_umap_adata.obsm["X_pca"] = PCs[umap_positions].astype(np.float32)
sc.pp.neighbors(niche_umap_adata, n_neighbors=min(30, len(umap_ids) - 1), use_rep="X_pca", random_state=RANDOM_SEED)
umap_seed_arg = {"rng": RANDOM_SEED} if "rng" in inspect.signature(sc.tl.umap).parameters else {"random_state": RANDOM_SEED}
sc.tl.umap(niche_umap_adata, **umap_seed_arg)
sc.tl.umap(niche_umap_adata)
adata_sp.obsm["X_umap_niche"] = np.full((N, 2), np.nan, dtype=np.float32)
adata_sp.obsm["X_umap_niche"][umap_ids] = niche_umap_adata.obsm["X_umap"]
adata_sp.obs["NICHES_umap_included"] = False
adata_sp.obs.iloc[umap_ids, adata_sp.obs.columns.get_loc("NICHES_umap_included")] = True


# %% 5F. Apply NICHES_NAME_MAP & sync COLOR_MAPPING (safe to edit map & re-run alone)
all_cn = list(adata_sp.obs["NICHES"].cat.categories.astype(str))
assert set(NICHES_NAME_MAP).issubset(set(all_cn)), f"无效 CN: {set(NICHES_NAME_MAP) - set(all_cn)}"
assert all(isinstance(v, str) and v.strip() for v in NICHES_NAME_MAP.values())

# 按原始 CN 顺序构造注释类别顺序与继承颜色映射（确保 CN_00 与其注释名颜色完全一致）
annotated_order = []
annotated_pref_colors = {}
for cn in all_cn:
    ann_name = NICHES_NAME_MAP.get(cn, f"Unannotated_{cn}")
    if ann_name not in annotated_pref_colors:
        annotated_order.append(ann_name)
        annotated_pref_colors[ann_name] = niche_color_map[cn]

manual_names = pd.Series(pd.NA, index=adata_sp.obs_names, dtype="string")
non_missing = adata_sp.obs["NICHES"].notna()
manual_names.loc[non_missing] = [
    NICHES_NAME_MAP.get(c, f"Unannotated_{c}")
    for c in adata_sp.obs.loc[non_missing, "NICHES"].astype(str)
]
adata_sp.obs["NICHES_annotated"] = pd.Categorical(manual_names, categories=annotated_order)
adata_sp.uns["NICHES_name_map"] = dict(NICHES_NAME_MAP)

annotated_color_map, annotated_color_list = apply_categorical_colors(
    adata_sp, "NICHES_annotated", annotated_pref_colors, fallback_cmap="tab20"
)
COLOR_MAPPING["NICHES_annotated"] = annotated_color_map

# 将总配色表保存至 adata_sp.uns（全为 str: str 字典，h5ad 写入安全）
adata_sp.uns["color_mapping"] = {
    k: {str(kk): str(vv) for kk, vv in v.items()}
    for k, v in COLOR_MAPPING.items()
}

map_df = pd.DataFrame({"NICHES": all_cn})
map_df["NICHES_annotated"] = map_df["NICHES"].map(lambda x: NICHES_NAME_MAP.get(x, f"Unannotated_{x}"))
map_df["hex_color"] = map_df["NICHES"].map(niche_color_map)
map_df.to_csv(OUT / "NICHES_manual_annotation_map.csv", index=False)
print(pd.crosstab(adata_sp.obs["NICHES"], adata_sp.obs["NICHES_annotated"]))

annotated_profiles = profile[feature_names].groupby(
    adata_sp.obs["NICHES_annotated"].iloc[chosen].to_numpy()
).mean().reindex(annotated_order)
annotated_profiles.index.name = "NICHES_annotated"
annotated_profiles.to_csv(OUT / "NICHES_annotated_neighbor_profiles.csv")

plt.figure(figsize=(max(13, C * R * 0.35), max(5, len(annotated_profiles) * 0.45)))
sns.heatmap(annotated_profiles, cmap="viridis", vmin=0, vmax=1)
plt.title("Manually annotated / merged niche composition")
plt.xlabel("Neighbor cell type / distance ring")
plt.tight_layout()
plt.savefig(OUT / "NICHES_annotated_neighbor_profiles.png", dpi=250, bbox_inches="tight")
plt.show()
plt.close()

valid_ann = adata_sp.obs.loc[non_missing]
pd.crosstab(valid_ann["NICHES_annotated"], valid_ann["celltype"], normalize="index").to_csv(
    OUT / "NICHES_annotated_center_celltype_fraction.csv"
)
pd.crosstab([valid_ann["tech_std"], valid_ann["sample_std"]], valid_ann["NICHES_annotated"], normalize="index").to_csv(
    OUT / "NICHES_annotated_sample_fraction.csv"
)

# UMAP 严格复用 adata_sp 的类别顺序与颜色槽位
niche_umap_adata.obs["NICHES"] = pd.Categorical(
    adata_sp.obs.loc[niche_umap_adata.obs_names, "NICHES"],
    categories=adata_sp.obs["NICHES"].cat.categories,
)
niche_umap_adata.obs["NICHES_annotated"] = pd.Categorical(
    adata_sp.obs.loc[niche_umap_adata.obs_names, "NICHES_annotated"],
    categories=adata_sp.obs["NICHES_annotated"].cat.categories,
)
niche_umap_adata.obs["celltype"] = pd.Categorical(
    adata_sp.obs.loc[niche_umap_adata.obs_names, "celltype"],
    categories=adata_sp.obs["celltype"].cat.categories,
)
niche_umap_adata.uns["NICHES_colors"] = list(adata_sp.uns["NICHES_colors"])
niche_umap_adata.uns["NICHES_annotated_colors"] = list(adata_sp.uns["NICHES_annotated_colors"])
niche_umap_adata.uns["celltype_colors"] = list(adata_sp.uns["celltype_colors"])
niche_umap_adata.uns["color_mapping"] = adata_sp.uns["color_mapping"]

sc.pl.umap(niche_umap_adata, color=["NICHES", "NICHES_annotated", "celltype"], size=5, show=False, wspace=0.4)
plt.gcf().savefig(OUT / "NICHES_annotated_UMAP.pdf", bbox_inches="tight")
plt.gcf().savefig(OUT / "NICHES_annotated_UMAP.png", dpi=250, bbox_inches="tight")
plt.close("all")
niche_umap_adata.write_h5ad(OUT / "NICHES_UMAP_sample.h5ad", compression="gzip")


# %% 6. Squidpy neighborhood enrichment across 4 radii
seed_arg = (
    {"rng": RANDOM_SEED}
    if "rng" in inspect.signature(sq.gr.nhood_enrichment).parameters
    else {"seed": RANDOM_SEED}
)
for r in RADII:
    r_int = int(r)
    print(f"Nhood enrichment: {r_int} μm")
    enr = sq.gr.nhood_enrichment(
        adata_sp, cluster_key="celltype", library_key="spatial_group",
        connectivity_key=f"r{r_int}um_connectivities",
        n_perms=N_PERMS, copy=True, n_jobs=1, **seed_arg,
    )
    Z = np.asarray(enr.zscore, dtype=float)
    adata_sp.uns[f"nhood_r{r_int}um"] = {"zscore": Z, "count": np.asarray(enr.counts)}
    zdf = pd.DataFrame(Z, index=celltype_names, columns=celltype_names)
    zdf.to_csv(OUT / f"nhood_zscore_{r_int}um.csv")
    plt.figure(figsize=(8, 6))
    sns.heatmap(zdf, cmap="RdBu_r", center=0)
    plt.title(f"Cell type neighborhood enrichment ({r_int} μm)")
    plt.tight_layout()
    plt.savefig(OUT / f"nhood_heatmap_{r_int}um.png", dpi=250)
    plt.show()
    plt.close()

adata_sp.write_h5ad(GRAPH_FILE, compression="gzip")
print("完整空间图 + NICHES + COLOR_MAPPING + nhood_enrichment 已保存:", GRAPH_FILE)


# %% 7. Quick center-to-target distance check (optional; no Niche recomputation)
CENTER_TYPES = [str(x).strip().upper() for x in CENTER_TYPES]
TARGET_TYPES = [str(x).strip().upper() for x in TARGET_TYPES]
ctype = adata_sp.obs["celltype"].astype(str).str.strip().str.upper().to_numpy()
known = set(np.unique(ctype))
assert set(CENTER_TYPES).issubset(known) and set(TARGET_TYPES).issubset(known), f"已有类型: {sorted(known)}"

xy_um = np.asarray(adata_sp.obsm["spatial_um"], dtype=np.float64)
center_ids = np.flatnonzero(np.isin(ctype, CENTER_TYPES))
nearest = pd.DataFrame(index=adata_sp.obs_names[center_ids])
nearest["center_type"] = ctype[center_ids]
nearest["sample"] = adata_sp.obs["sample_std"].to_numpy()[center_ids]
nearest["spatial_group"] = adata_sp.obs["spatial_group"].astype(str).to_numpy()[center_ids]
nearest["NICHES"] = adata_sp.obs["NICHES"].astype("string").to_numpy()[center_ids]
for target in TARGET_TYPES:
    nearest[f"nearest_{target}_um"] = np.nan

for _, ids in adata_sp.obs.groupby("spatial_group", observed=True, sort=False).indices.items():
    ids = np.asarray(ids, dtype=int)
    cen = ids[np.isin(ctype[ids], CENTER_TYPES)]
    if len(cen) == 0:
        continue
    for target in TARGET_TYPES:
        tar = ids[ctype[ids] == target]
        if len(tar) == 0:
            continue
        tree = cKDTree(xy_um[tar])
        k = min(2, len(tar))
        d, j = tree.query(xy_um[cen], k=k)
        d = np.asarray(d).reshape(len(cen), k)
        j = np.asarray(j).reshape(len(cen), k)
        d = np.where((tar[j] != cen[:, None]) & np.isfinite(d), d, np.inf).min(axis=1)
        d[~np.isfinite(d)] = np.nan
        nearest.loc[adata_sp.obs_names[cen], f"nearest_{target}_um"] = d

nearest.to_csv(OUT / "center_to_nearest_targets_um.csv")


# %% 8. Sync spatial Niche results & color_mapping back to full AnnData (with counts)
def sync_spatial_niche_to_full_adata(full_adata, sp_adata):
    """将 adata_sp 的 NICHES、spatial_um、X_niche_features、r80um 图及全套配色同步回完整 adata。"""
    assert full_adata.obs_names.equals(sp_adata.obs_names), (
        "full_adata 与 adata_sp 的 obs_names 顺序不一致，请先 reindex 对齐。"
    )
    cols_to_copy = [
        "celltype", "spatial_group", "tech_std", "sample_std",
        "NICHES", "NICHES_annotated", "n_neighbors_total",
    ]
    for col in cols_to_copy:
        if col in sp_adata.obs:
            full_adata.obs[col] = sp_adata.obs[col]
    for key in ["spatial_um", "X_niche_features", "X_umap_niche"]:
        if key in sp_adata.obsm:
            full_adata.obsm[key] = sp_adata.obsm[key]
    for key in [
        "niche_feature_names", "NICHES_name_map",
        "color_mapping", "NICHES_colors", "NICHES_annotated_colors", "celltype_colors",
    ]:
        if key in sp_adata.uns:
            full_adata.uns[key] = sp_adata.uns[key]
    for key in ["r80um_connectivities"]:
        if key in sp_adata.obsp:
            full_adata.obsp[key] = sp_adata.obsp[key]
    print("同步完成: full_adata 已包含 NICHES、spatial_um、邻域特征与统一 color_mapping。")
    return full_adata



# %% 8D. Publication-Grade Side-by-Side Spatial PDFs (Celltype | NICHES) per Sample
from pathlib import Path
import ast
import json
import re
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.backends.backend_pdf import PdfPages


def _fallback_parse_color_string(text):
    """独立内核下的轻量 color_mapping 解析器，返回 {'FLAT': {label: hex}}。"""
    store = {"FLAT": {}}
    if text is None:
        return store
    if isinstance(text, dict):
        if "FLAT" in text and isinstance(text["FLAT"], dict):
            return text
        for k, v in text.items():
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

    s = str(text).strip()
    if not s:
        return store
    if s.startswith("{") and s.endswith("}"):
        try:
            return _fallback_parse_color_string(json.loads(s))
        except json.JSONDecodeError:
            try:
                return _fallback_parse_color_string(ast.literal_eval(s))
            except (ValueError, SyntaxError):
                pass

    cur_sec = None
    for raw_line in s.splitlines():
        line = raw_line.strip()
        if not line or line.startswith("#"):
            continue
        m = re.fullmatch(r"\[(.+?)\]", line)
        if m:
            cur_sec = m.group(1).strip().upper()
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


def _resolve_categorical_palette(
    adata_obj, col, color_mapping_override=None,
    section=None, case_insensitive=True, fallback_cmap="tab20",
):
    """
    统一解析指定 obs 分类列的配色：
    优先级：color_mapping_override > adata.uns[f'{col}_colors'] > adata.uns['color_mapping'] > tab20 自动补齐。
    """
    if isinstance(adata_obj.obs[col].dtype, pd.CategoricalDtype):
        cats = [str(c) for c in adata_obj.obs[col].cat.categories]
    else:
        cats = sorted(adata_obj.obs[col].dropna().astype(str).str.strip().unique().tolist())

    color_dict = {}
    sec_key = str(section or col).strip().upper()

    # 1. Scanpy 标准颜色槽位
    uns_key = f"{col}_colors"
    if uns_key in adata_obj.uns and len(adata_obj.uns[uns_key]) >= len(cats):
        for c, hx in zip(cats, adata_obj.uns[uns_key]):
            color_dict[c] = mpl.colors.to_hex(hx)

    # 2. adata.uns["color_mapping"]
    if "color_mapping" in adata_obj.uns and isinstance(adata_obj.uns["color_mapping"], dict):
        cm_uns = adata_obj.uns["color_mapping"]
        merged_uns = {}
        for k in ("FLAT", col, sec_key):
            if k in cm_uns and isinstance(cm_uns[k], dict):
                merged_uns.update(cm_uns[k])
        ci_uns = {str(k).strip().upper(): mpl.colors.to_hex(v) for k, v in merged_uns.items()} if case_insensitive else {}
        for c in cats:
            if c not in color_dict:
                if c in merged_uns:
                    color_dict[c] = mpl.colors.to_hex(merged_uns[c])
                elif case_insensitive and c.strip().upper() in ci_uns:
                    color_dict[c] = ci_uns[c.strip().upper()]

    # 3. 显式传入的 color_mapping（最高优先级）
    if color_mapping_override is not None:
        parser = globals().get("parse_color_mapping", _fallback_parse_color_string)
        parsed = parser(color_mapping_override) if isinstance(color_mapping_override, str) else _fallback_parse_color_string(color_mapping_override)
        merged = dict(parsed.get("FLAT", {}))
        merged.update(parsed.get(sec_key, {}))
        merged.update(parsed.get(col.upper(), {}))
        ci_ov = {str(k).strip().upper(): mpl.colors.to_hex(v) for k, v in merged.items()} if case_insensitive else {}
        for c in cats:
            if c in merged:
                color_dict[c] = mpl.colors.to_hex(merged[c])
            elif case_insensitive and c.strip().upper() in ci_ov:
                color_dict[c] = ci_ov[c.strip().upper()]

    # 4. 自动补齐未匹配类别
    pool = [mpl.colors.to_hex(c) for c in plt.get_cmap(fallback_cmap).colors]
    extra = [c for c in pool if c not in set(color_dict.values())] + pool
    ei = 0
    for c in cats:
        if c not in color_dict:
            color_dict[c] = extra[ei % len(extra)]
            ei += 1

    return cats, color_dict


def _add_dual_scalebar(ax, x_min, x_max, y_min, y_max, invert_y=False):
    span_x = max(x_max - x_min, 1.0)
    span_y = max(y_max - y_min, 1.0)
    candidates = [50, 100, 200, 250, 500, 1000, 2000]
    bar_um = min(candidates, key=lambda v: abs(v - span_x * 0.18))

    margin_x = span_x * 0.04
    margin_y = span_y * 0.045
    x1 = x_max - margin_x
    x0 = x1 - bar_um
    y_bar = (y_max - margin_y) if invert_y else (y_min + margin_y)
    text_offset = -span_y * 0.02 if invert_y else span_y * 0.02

    ax.plot([x0, x1], [y_bar, y_bar], color="#1F2933", lw=2.0, solid_capstyle="butt", zorder=10)
    ax.text(
        (x0 + x1) / 2.0, y_bar + text_offset, f"{bar_um} μm",
        ha="center", va="bottom", fontsize=8.5, fontweight="bold", color="#1F2933", zorder=10,
    )


def _draw_spatial_panel(
    ax, coords, codes, cats, color_dict, palette_arr,
    draw_order, s_val, alpha, show_unassigned,
    x_min, x_max, y_min, y_max, pad_x, pad_y,
    panel_title, clean_axes, invert_y,
):
    """在指定 axes 上绘制单个空间分布面板并返回图例 handles。"""
    un_mask = codes < 0
    if show_unassigned and un_mask.any():
        ax.scatter(
            coords[un_mask, 0], coords[un_mask, 1],
            s=s_val * 0.8, c="#ECEFF1", alpha=0.65,
            linewidths=0, rasterized=True, zorder=1,
        )

    valid_order = draw_order[~un_mask[draw_order]]
    if len(valid_order):
        ax.scatter(
            coords[valid_order, 0], coords[valid_order, 1],
            s=s_val, c=palette_arr[codes[valid_order]], alpha=alpha,
            linewidths=0, rasterized=True, zorder=2,
        )

    ax.set_xlim(x_min - pad_x, x_max + pad_x)
    ax.set_ylim(y_min - pad_y, y_max + pad_y)
    if invert_y:
        ax.invert_yaxis()
    ax.set_aspect("equal", adjustable="box")
    ax.set_title(panel_title, fontsize=11, fontweight="bold", pad=8)

    if clean_axes:
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(False)
        _add_dual_scalebar(ax, x_min, x_max, y_min, y_max, invert_y=invert_y)
    else:
        ax.set(xlabel="X (μm)", ylabel="Y (μm)")
        ax.spines[["top", "right"]].set_visible(False)

    # 构造带当前样本百分比的图例句柄
    present_counts = np.bincount(codes[valid_order], minlength=len(cats)) if len(valid_order) else np.zeros(len(cats), dtype=int)
    denom = max(len(valid_order), 1)
    handles = [
        Line2D(
            [0], [0], marker="o", linestyle="none",
            markerfacecolor=color_dict[cname], markeredgecolor="#253241",
            markeredgewidth=0.35, markersize=6.8,
            label=f"{cname} ({100.0 * present_counts[ci] / denom:.1f}%)",
        )
        for ci, cname in enumerate(cats)
    ]
    if show_unassigned and un_mask.any():
        handles.append(
            Line2D(
                [0], [0], marker="o", linestyle="none",
                markerfacecolor="#ECEFF1", markeredgecolor="#9AA5B1",
                markeredgewidth=0.35, markersize=6.0,
                label=f"Unassigned ({int(un_mask.sum()):,})",
            )
        )
    return handles


def export_sample_dual_spatial_pdfs(
    adata_obj,
    out_root,
    subfolder="spatial_dual_maps_by_sample",
    sample_key="orig.ident",
    celltype_key="celltype",           # 左图：可填 "celltype" / "leiden2_l1" / "cellanno_l2"
    niche_key="NICHES",                # 右图：可填 "NICHES" / "NICHES_annotated"
    group_key="class",
    spatial_key="spatial_um",
    partition_key="spatial_group",
    tech_key="tech",
    tech_filter=None,                  # 例如 "xenium" 或 None
    samples=None,                      # 可指定部分样本列表，None 导出全部
    color_mapping_override=None,       # 传入 color_mapping 字符串或字典
    legend_layout="bottom",            # "bottom"（推荐，两图紧邻）或 "outer"（左右外侧）
    legend_ncol=2,                     # bottom 模式下图例列数
    point_size="auto",
    alpha=0.92,
    show_unassigned=True,
    clean_axes=True,
    invert_y=False,
    max_plot_cells=250_000,
    dpi=300,
    save_combined_pdf=True,
    preview_first_n=2,
    random_seed=42,
):
    """按 orig.ident 导出左右并排双图（左：celltype，右：NICHES）发表级 PDF。"""
    for req in (sample_key, celltype_key, niche_key):
        if req not in adata_obj.obs:
            raise KeyError(f"adata.obs 缺少 {req!r}")
    if spatial_key not in adata_obj.obsm:
        raise KeyError(f"adata.obsm 缺少 {spatial_key!r}")
    if legend_layout not in ("bottom", "outer"):
        raise ValueError("legend_layout 必须为 'bottom' 或 'outer'")

    save_dir = Path(out_root) / subfolder
    save_dir.mkdir(parents=True, exist_ok=True)

    xy = np.asarray(adata_obj.obsm[spatial_key], dtype=np.float64)[:, :2]
    sample_vec = adata_obj.obs[sample_key].astype("string").str.strip()
    ct_vec = adata_obj.obs[celltype_key].astype("string").str.strip()
    niche_vec = adata_obj.obs[niche_key].astype("string").str.strip()

    has_group = group_key is not None and group_key in adata_obj.obs
    has_part = partition_key is not None and partition_key in adata_obj.obs
    has_tech = tech_key is not None and tech_key in adata_obj.obs

    keep_mask = sample_vec.notna().to_numpy() & sample_vec.ne("").fillna(False).to_numpy()
    keep_mask &= np.isfinite(xy).all(axis=1)
    if tech_filter is not None:
        if not has_tech:
            raise KeyError(f"指定了 tech_filter={tech_filter!r}，但 obs 缺少 {tech_key!r}")
        tf = str(tech_filter).strip().casefold()
        keep_mask &= adata_obj.obs[tech_key].astype("string").str.strip().str.casefold().eq(tf).fillna(False).to_numpy()
    if samples is not None:
        target_set = {str(s).strip() for s in samples}
        keep_mask &= sample_vec.isin(target_set).fillna(False).to_numpy()

    valid_idx = np.flatnonzero(keep_mask)
    if len(valid_idx) == 0:
        raise ValueError("过滤后无有效细胞，请检查 sample_key / tech_filter / samples。")

    # 分别解析左图（celltype，大小写不敏感）与右图（NICHES）的统一配色
    ct_cats, ct_colors = _resolve_categorical_palette(
        adata_obj, celltype_key, color_mapping_override,
        section="CELLTYPE", case_insensitive=True,
    )
    ni_cats, ni_colors = _resolve_categorical_palette(
        adata_obj, niche_key, color_mapping_override,
        section=niche_key.upper(), case_insensitive=False,
    )

    ct_codes_all = ct_vec.map({c: i for i, c in enumerate(ct_cats)}).fillna(-1).to_numpy(dtype=np.int32)
    ni_codes_all = niche_vec.map({c: i for i, c in enumerate(ni_cats)}).fillna(-1).to_numpy(dtype=np.int32)
    ct_pal_arr = np.array([ct_colors[c] for c in ct_cats], dtype=object)
    ni_pal_arr = np.array([ni_colors[c] for c in ni_cats], dtype=object)

    rng = np.random.default_rng(random_seed)
    index_rows = []
    combined_path = save_dir / f"ALL_samples_Dual_{celltype_key}_vs_{niche_key}.pdf"
    pdf_ctx = PdfPages(combined_path) if save_combined_pdf else None

    sample_groups = pd.Series(valid_idx).groupby(sample_vec.iloc[valid_idx].to_numpy(), sort=True)

    n_done = 0
    try:
        with mpl.rc_context({
            "pdf.fonttype": 42, "ps.fonttype": 42,
            "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
            "axes.facecolor": "white", "figure.facecolor": "white",
        }):
            for sample_name, id_series in sample_groups:
                ids_sample = id_series.to_numpy(dtype=np.int64)

                # 防多 FOV 重叠
                if has_part:
                    parts = adata_obj.obs[partition_key].iloc[ids_sample].astype("string").str.strip()
                    uniq_parts = parts.dropna().unique().tolist()
                else:
                    uniq_parts = []

                if len(uniq_parts) > 1:
                    sub_batches = [
                        (f"{sample_name}__{p}", ids_sample[parts.eq(p).fillna(False).to_numpy()], str(p))
                        for p in sorted(uniq_parts)
                    ]
                else:
                    p_lbl = str(uniq_parts[0]) if len(uniq_parts) == 1 else "ALL"
                    sub_batches = [(str(sample_name), ids_sample, p_lbl)]

                for tag_name, ids, part_label in sub_batches:
                    n_total = len(ids)
                    n_niche_assigned = int((ni_codes_all[ids] >= 0).sum())
                    n_ct_assigned = int((ct_codes_all[ids] >= 0).sum())
                    if n_total < 10 or n_niche_assigned < 10:
                        index_rows.append({
                            "sample": str(sample_name), "partition": part_label,
                            "n_total_cells": n_total, "n_celltype_assigned": n_ct_assigned,
                            "n_niche_assigned": n_niche_assigned,
                            "status": "skipped_too_few_cells", "pdf_file": "",
                        })
                        continue

                    # 左右面板共用完全一致的细胞抽样与打乱顺序
                    plot_ids = ids if show_unassigned else ids[(ct_codes_all[ids] >= 0) | (ni_codes_all[ids] >= 0)]
                    if len(plot_ids) > max_plot_cells:
                        plot_ids = rng.choice(plot_ids, max_plot_cells, replace=False)

                    coords = xy[plot_ids]
                    x_min, y_min = coords.min(axis=0)
                    x_max, y_max = coords.max(axis=0)
                    x_span = max(x_max - x_min, 1.0)
                    y_span = max(y_max - y_min, 1.0)
                    if x_span < 1.0 and y_span < 1.0:
                        continue
                    pad_x, pad_y = x_span * 0.04, y_span * 0.04

                    draw_order = np.arange(len(plot_ids))
                    rng.shuffle(draw_order)

                    if point_size == "auto":
                        s_val = float(np.clip(15000.0 / max(len(plot_ids), 1000), 0.3, 3.0))
                    else:
                        s_val = float(point_size)

                    aspect = float(np.clip(x_span / y_span, 0.6, 1.65))
                    panel_h = 5.4
                    panel_w = panel_h * aspect
                    if legend_layout == "bottom":
                        max_leg_rows = max(
                            int(np.ceil((len(ct_cats) + 1) / max(legend_ncol, 1))),
                            int(np.ceil((len(ni_cats) + 1) / max(legend_ncol, 1))),
                        )
                        fig_w = 2.0 * panel_w + 0.9
                        fig_h = panel_h + 0.8 + max_leg_rows * 0.28
                    else:
                        fig_w = 2.0 * panel_w + 4.8
                        fig_h = panel_h + 0.9

                    fig, (ax_left, ax_right) = plt.subplots(
                        1, 2, figsize=(fig_w, fig_h),
                        gridspec_kw={"wspace": 0.08 if legend_layout == "bottom" else 0.12},
                    )

                    # 左图：Celltype
                    h_left = _draw_spatial_panel(
                        ax_left, coords, ct_codes_all[plot_ids], ct_cats, ct_colors, ct_pal_arr,
                        draw_order, s_val, alpha, show_unassigned,
                        x_min, x_max, y_min, y_max, pad_x, pad_y,
                        panel_title=f"Cell type ({celltype_key})",
                        clean_axes=clean_axes, invert_y=invert_y,
                    )

                    # 右图：NICHES
                    h_right = _draw_spatial_panel(
                        ax_right, coords, ni_codes_all[plot_ids], ni_cats, ni_colors, ni_pal_arr,
                        draw_order, s_val, alpha, show_unassigned,
                        x_min, x_max, y_min, y_max, pad_x, pad_y,
                        panel_title=f"Spatial niche ({niche_key})",
                        clean_axes=clean_axes, invert_y=invert_y,
                    )

                    # 图例摆放
                    if legend_layout == "bottom":
                        ax_left.legend(
                            handles=h_left, ncol=legend_ncol, frameon=False, fontsize=8.3,
                            loc="upper center", bbox_to_anchor=(0.5, -0.03),
                            columnspacing=1.0, handletextpad=0.4,
                        )
                        ax_right.legend(
                            handles=h_right, ncol=legend_ncol, frameon=False, fontsize=8.3,
                            loc="upper center", bbox_to_anchor=(0.5, -0.03),
                            columnspacing=1.0, handletextpad=0.4,
                        )
                    else:
                        ax_left.legend(
                            handles=h_left, title=celltype_key, title_fontsize=9.5,
                            frameon=False, fontsize=8.4,
                            loc="center right", bbox_to_anchor=(-0.03, 0.5),
                        )
                        ax_right.legend(
                            handles=h_right, title=niche_key, title_fontsize=9.5,
                            frameon=False, fontsize=8.4,
                            loc="center left", bbox_to_anchor=(1.03, 0.5),
                        )

                    # 总标题：样本名 + 亚型 + 细胞量
                    grp_str = ""
                    if has_group:
                        gs = adata_obj.obs[group_key].iloc[ids].dropna().astype(str).unique()
                        if len(gs) == 1:
                            grp_str = f" | {gs[0]}"
                    part_str = f" ({part_label})" if len(uniq_parts) > 1 else ""
                    fig.suptitle(
                        f"{sample_name}{part_str}{grp_str}   "
                        f"(total n = {n_total:,}; niche-assigned n = {n_niche_assigned:,})",
                        fontsize=12.5, fontweight="bold", y=0.99,
                    )

                    safe_fname = re.sub(r"[^A-Za-z0-9._-]+", "_", tag_name).strip("_")
                    out_pdf = save_dir / f"Spatial_Dual_{safe_fname}.pdf"
                    fig.savefig(out_pdf, dpi=dpi, bbox_inches="tight")
                    if pdf_ctx is not None:
                        pdf_ctx.savefig(fig, dpi=dpi, bbox_inches="tight")
                    if n_done < preview_first_n:
                        plt.show()
                    plt.close(fig)

                    n_done += 1
                    index_rows.append({
                        "sample": str(sample_name), "partition": part_label,
                        "group": grp_str.replace(" | ", ""),
                        "n_total_cells": n_total, "n_celltype_assigned": n_ct_assigned,
                        "n_niche_assigned": n_niche_assigned,
                        "x_span_um": round(x_span, 1), "y_span_um": round(y_span, 1),
                        "status": "ok", "pdf_file": out_pdf.name,
                    })
                    print(f"[{n_done}] 已导出双图: {out_pdf.name} (n={n_total:,})", flush=True)
    finally:
        if pdf_ctx is not None:
            pdf_ctx.close()

    index_df = pd.DataFrame(index_rows)
    index_df.to_csv(save_dir / f"Spatial_Dual_{celltype_key}_vs_{niche_key}_index.csv", index=False)
    print(f"\n双图导出完成：共 {n_done} 张发表级 PDF -> {save_dir}")
    if save_combined_pdf and n_done > 0:
        print(f"汇总多页 PDF -> {combined_path}")
    return index_df


# %% 8E. Execute Dual-Panel Spatial Export by orig.ident
dual_index_df = export_sample_dual_spatial_pdfs(
    adata_sp,                                   # 也可直接传同步后的完整 adata
    out_root=OUT,
    subfolder="spatial_dual_maps_by_sample",    # 单独存放在 OUT 下的子文件夹
    sample_key="orig.ident",
    celltype_key="celltype",                    # 左图：大类细胞类型（可改为 "cellanno_l2"）
    niche_key="NICHES",                         # 右图：Niche 聚类（可改为 "NICHES_annotated"）
    group_key="class",
    spatial_key="spatial_um",
    partition_key="spatial_group",
    tech_key="tech",
    tech_filter=None,                           # 仅导出 Xenium 样本可填 "xenium"
    color_mapping_override=color_mapping if "color_mapping" in globals() else None,
    legend_layout="bottom",                     # "bottom" 两图紧邻对照；"outer" 左右外侧图例
    legend_ncol=2,
    point_size="auto",
    show_unassigned=True,
    clean_axes=True,
    invert_y=False,                             # 若与 H&E 上下颠倒设为 True
    dpi=300,
    save_combined_pdf=True,
    preview_first_n=2,
)
# 示例（需要生成带完整表达矩阵 + Niche + 统一配色的主 h5ad 时取消注释）：
# adata = sc.read_h5ad(INPUT_H5AD)
# adata = sync_spatial_niche_to_full_adata(adata, adata_sp)
# adata.write_h5ad(INPUT_H5AD.with_name("adata_full_with_niche.h5ad"), compression="gzip")
