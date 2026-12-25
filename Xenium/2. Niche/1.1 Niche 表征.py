# %% 3.1  直接接第二部分的 adata_sp 和 color_maping，检查标签和空间分区
from pathlib import Path
import platform
import json
import inspect
import warnings
from importlib import metadata
from tempfile import TemporaryDirectory

import anndata as ad
import numpy as np
import pandas as pd
import squidpy as sq
from scipy import sparse
from matplotlib.colors import is_color_like

# 若重启过内核，只需执行第二部分的 2.1c 配色段，另用下一行读回空间对象。
# adata_sp = ad.read_h5ad(".../01_Niche_build/tumor_spatial_graphs_20_40_60_80um.h5ad")
if "adata_sp" not in globals() or "color_maping" not in globals():
    raise NameError("需要第二部分的 adata_sp 和 color_maping。请在同一内核运行，或按上方注释读回。")
adata_sp = globals()["adata_sp"]
color_maping = globals()["color_maping"]
if adata_sp.is_view or adata_sp.isbacked:
    raise ValueError("请使用第二部分完整的内存对象，切片会与已有的四环特征不一致。")

OUT_M3 = Path(globals().get("OUT", ".")) / "02_Niche_characterization"
TABLE_DIR = OUT_M3 / "composition"
COLOC_DIR = OUT_M3 / "colocalization"
for folder in [TABLE_DIR, COLOC_DIR]:
    folder.mkdir(parents=True, exist_ok=True)

obs = adata_sp.obs
N = adata_sp.n_obs
if not N or not obs.index.is_unique or N != int(adata_sp.uns["niche_run"]["n_input"]):
    raise ValueError("细胞集合与第二部分不符。请用未抽样、未过滤的完整 adata_sp。")
for col in ["NICHES", "celltype", "spatial_group"]:
    if not isinstance(obs[col].dtype, pd.CategoricalDtype):
        raise TypeError(f"{col} 须保留第二部分的分类顺序")
if obs[["celltype", "spatial_group", "tech_std", "sample_std"]].isna().any().any():
    raise ValueError("细胞类型、技术平台、样本号或分区缺失，请检查第二部分")

niche_names = obs["NICHES"].cat.categories.tolist()
celltype_names = obs["celltype"].cat.categories.tolist()
assigned = obs["NICHES"].notna().to_numpy()
if not assigned.any() or not np.array_equal(assigned, obs["NICHES_eligible"].to_numpy()):
    raise ValueError("CN 赋值与第二部分纳入标记不一致")
if assigned.sum() != adata_sp.uns["niche_run"]["n_eligible"]:
    raise ValueError("已分配中心总数发生变化，请重查 2.5–2.6")
if "Unassigned" in niche_names:
    raise ValueError("沿用第二部分的缺失值表示未分配中心，Unassigned 只在汇总时使用")
K, C = len(niche_names), len(celltype_names)
RADII = np.asarray(adata_sp.uns["niche_run"]["radii_um"], dtype=int)
if len(RADII) != 4 or (np.diff(np.r_[0, RADII]) <= 0).any():
    raise ValueError("请核对第二部分的四个累计半径")
ring_names = [f"{lo}_{hi}um" for lo, hi in zip(np.r_[0, RADII[:-1]], RADII)]


# %% 3.1a  项目色表与分类顺序。兼容 EPITHELIAL / Epithelial 的取色，原始统计标签不变。
color_keys = {str(k).strip().casefold(): k for k in color_maping}
if len(color_keys) != len(color_maping):
    raise ValueError("color_maping 中有仅空格或大小写不同的重复类别")
for col, names in [("celltype", celltype_names), ("NICHES", niche_names)]:
    missing = [s for s in names if s.strip().casefold() not in color_keys]
    if missing:
        raise KeyError(f"请在第二部分的 color_maping 补齐 {missing}")
    keys = [color_keys[s.strip().casefold()] for s in names]
    colors = [color_maping[k] for k in keys]
    if not all(is_color_like(v) for v in colors):
        raise ValueError(f"请核对 {col} 色值")
    if globals().get("STRICT_COLORS", False) and set(keys).intersection(globals().get("_auto_color_labels", set())):
        raise ValueError("仍有暂定色，请在 color_maping 确认")
    adata_sp.uns[f"{col}_colors"] = colors
celltype_color_list = list(adata_sp.uns["celltype_colors"])
niche_color_list = list(adata_sp.uns["NICHES_colors"])
print("总细胞", N, "已分配", int(assigned.sum()), "未分配", int((~assigned).sum()))
print("CN 数", K, "细胞类型数", C, "半径 µm", RADII, "输出", OUT_M3)


# %% 3.2  以中心细胞为单位计算同一张原始计数表，再分别做行归一化和列归一化
# 行为 CN，列为细胞类型。未赋值的中心不进入主表，UNKNOWN 保留为原始类别。
obs_niche = obs.loc[assigned, ["NICHES", "celltype"]]
niche_cell_counts = pd.crosstab(obs_niche["NICHES"], obs_niche["celltype"], dropna=False)
niche_cell_counts = niche_cell_counts.reindex(index=niche_names, columns=celltype_names, fill_value=0)
niche_cell_counts.index = pd.Index(niche_names, name="NICHES")
niche_cell_counts.columns = pd.Index(celltype_names, name="celltype")

n_niche = niche_cell_counts.sum(axis=1)
n_type_assigned = niche_cell_counts.sum(axis=0)
n_type_all = obs["celltype"].value_counts(sort=False).reindex(celltype_names, fill_value=0)
n_type_all.index = n_type_assigned.index

# A. 每个 CN 里面有哪些细胞？行和为 1。
niche_cell_fraction = niche_cell_counts.div(n_niche.replace(0, np.nan), axis=0)
# B. 同一细胞类型主要分布在哪些 CN？在已分配中心中计算，列和为 1。
cell_niche_fraction = niche_cell_counts.div(n_type_assigned.replace(0, np.nan), axis=1)

# C. 分母包含该类型的所有细胞。额外一行表示其中未进入聚类的比例。
counts_all = niche_cell_counts.copy()
counts_all.loc["Unassigned"] = n_type_all - n_type_assigned
cell_niche_fraction_all = counts_all.div(n_type_all.replace(0, np.nan), axis=1)
celltype_qc = pd.DataFrame({
    "n_all": n_type_all, "n_assigned": n_type_assigned,
    "n_unassigned": n_type_all - n_type_assigned,
    "assigned_fraction": n_type_assigned / n_type_all.replace(0, np.nan),
})
if niche_cell_counts.to_numpy().sum() != assigned.sum() or counts_all.to_numpy().sum() != N:
    raise ValueError("中心细胞计数不守恒")
for fraction, axis, denominator in [(niche_cell_fraction, 1, n_niche),
    (cell_niche_fraction, 0, n_type_assigned), (cell_niche_fraction_all, 0, n_type_all)]:
    if not np.allclose(fraction.sum(axis=axis)[denominator > 0], 1):
        raise ValueError("条件比例校验失败")

print("A  每个 CN 内的细胞构成（%）")
print((niche_cell_fraction * 100).round(1).to_string())
print("B  每种已分配细胞的 CN 分布（%）")
print((cell_niche_fraction * 100).round(1).to_string())
print(celltype_qc.to_string())


# %% 3.3  每个方向的主要类别及占比。并列保留，未出现的组合仍保留在完整表里
TOP_N = 3
composition_long = pd.DataFrame({
    "NICHES": np.repeat(niche_names, C), "celltype": np.tile(celltype_names, K),
    "n_cells": niche_cell_counts.to_numpy().ravel(),
    "n_niche": np.repeat(n_niche.to_numpy(), C),
    "n_type_assigned": np.tile(n_type_assigned.to_numpy(), K),
    "n_type_all": np.tile(n_type_all.to_numpy(), K),
    "type_in_niche": niche_cell_fraction.to_numpy().ravel(),
    "niche_in_type": cell_niche_fraction.to_numpy().ravel(),
    "niche_in_type_all": cell_niche_fraction_all.loc[niche_names].to_numpy().ravel(),
})
for by, name in [("NICHES", "rank_type_in_niche"), ("celltype", "rank_niche_in_type")]:
    rank = composition_long.groupby(by)["n_cells"].rank(method="min", ascending=False)
    composition_long[name] = rank.where(composition_long["n_cells"] > 0).astype("Int64")

top_types_by_niche = composition_long.loc[composition_long["rank_type_in_niche"] <= TOP_N].sort_values(
    ["NICHES", "rank_type_in_niche", "celltype"])
top_niches_by_type = composition_long.loc[composition_long["rank_niche_in_type"] <= TOP_N].sort_values(
    ["celltype", "rank_niche_in_type", "NICHES"])
print(top_types_by_niche[["NICHES", "celltype", "n_cells", "n_niche", "type_in_niche"]].round(4).to_string(index=False))
print(top_niches_by_type[["celltype", "NICHES", "n_cells", "n_type_assigned", "niche_in_type"]].round(4).to_string(index=False))


# %% 3.3a  总表按细胞合并。另按平台 × 样本核查，避免跨平台同名样本串在一起。
# 有患者 ID 时另给平台内患者表。不同平台的同一患者不能重复作为独立生物学单位。
for level, unit in [("sample", "sample_std"), ("patient", "patient_id")]:
    if unit not in obs:
        continue
    unit_ids = obs[unit].astype("string").str.strip()
    keep = unit_ids.notna() & unit_ids.ne("")
    if not keep.all():
        print(level, "本层缺失 ID 的细胞数", int((~keep).sum()))
    if not keep.any():
        if level == "sample":
            raise ValueError("没有可用的样本 ID")
        continue
    units = pd.DataFrame({"tech_std": obs.loc[keep, "tech_std"], unit: unit_ids[keep]})
    group_index = pd.MultiIndex.from_frame(units)
    unit_codes, unit_names = pd.factorize(group_index, sort=False)
    # 最后一行给未分配细胞，完整保留各单位内的零计数组合。
    cn_codes = obs.loc[keep, "NICHES"].cat.codes.to_numpy().astype(np.int64)
    cn_codes[cn_codes < 0] = K
    ct_codes = obs.loc[keep, "celltype"].cat.codes.to_numpy()
    cube = np.bincount((unit_codes * (K + 1) + cn_codes) * C + ct_codes,
                       minlength=len(unit_names) * (K + 1) * C).reshape(-1, K + 1, C)
    assigned_cube = cube[:, :K, :]
    unit_table = unit_names.to_frame(index=False).iloc[np.repeat(np.arange(len(cube)), K * C)].reset_index(drop=True)
    unit_table.columns = ["tech_std", unit]
    unit_table["NICHES"] = np.tile(np.repeat(niche_names, C), len(cube))
    unit_table["celltype"] = np.tile(celltype_names, len(cube) * K)
    unit_table["n_cells"] = assigned_cube.ravel()
    unit_table["n_niche"] = np.repeat(assigned_cube.sum(axis=2).ravel(), C)
    unit_table["n_type_assigned"] = np.tile(assigned_cube.sum(axis=1), (1, K)).ravel()
    unit_table["n_type_all"] = np.tile(cube.sum(axis=1), (1, K)).ravel()
    for measure, denominator_col in [("type_in_niche", "n_niche"), ("niche_in_type", "n_type_assigned"),
                                      ("niche_in_type_all", "n_type_all")]:
        unit_table[measure] = unit_table["n_cells"] / unit_table[denominator_col].replace(0, np.nan)
    unit_table.to_csv(TABLE_DIR / f"NICHES_{level}_composition.csv", index=False)
    if level == "sample":
        sample_composition = unit_table
        sample_niche_counts = pd.DataFrame(assigned_cube.sum(axis=2), index=unit_names, columns=niche_names)
        sample_niche_counts.index.names = ["tech_std", "sample_std"]
        sample_niche_fraction = sample_niche_counts.div(sample_niche_counts.sum(axis=1).replace(0, np.nan), axis=0)
    else:
        patient_composition = unit_table


# %% 3.4  四环邻居谱。原始四环特征按中心等权取均值，空环按第二部分的 0 保留
feature_names = list(adata_sp.uns["niche_feature_names"])
X_neighborhood = adata_sp.obsm["X_niche_features"]
if feature_names != [f"{ct}__{ring}" for ring in ring_names for ct in celltype_names]:
    raise ValueError("特征名或顺序与第二部分不符，请先检查细胞类型、环顺序")
ring_counts = obs[[f"n_neighbors_{ring}" for ring in ring_names]].to_numpy()
if X_neighborhood.shape != (N, 4 * C) or (ring_counts < 0).any():
    raise ValueError("四环矩阵尺寸或计数异常")
# membership 每列对应一个中心。未分配中心的列全为零，其作为邻居的身份仍保留。
chosen = np.flatnonzero(assigned)
membership = sparse.csr_matrix(
    (np.ones(len(chosen)), (obs["NICHES"].cat.codes.to_numpy()[chosen], chosen)), shape=(K, N))
cluster_profiles = pd.DataFrame(membership @ X_neighborhood, index=niche_names, columns=feature_names)
cluster_profiles = cluster_profiles.div(n_niche.replace(0, np.nan), axis=0)
cluster_profiles.index.name = "NICHES"
ring_n_occupied = pd.DataFrame((membership @ (ring_counts > 0)).astype(np.int64), index=niche_names, columns=ring_names)
ring_occupancy = ring_n_occupied.div(n_niche.replace(0, np.nan), axis=0)
ring_occupancy.index.name = "NICHES"

ring_profiles = {}
ring_rows = []
for i, ring in enumerate(ring_names):
    matrix = cluster_profiles.iloc[:, i * C:(i + 1) * C].copy()
    matrix.columns = celltype_names
    if not np.allclose(matrix.sum(axis=1, min_count=1), ring_occupancy[ring], atol=1e-5, equal_nan=True):
        raise ValueError(f"{ring} 的平均组成之和与非空环覆盖率不符")
    ring_profiles[ring] = matrix
    # 补充口径只对该环有邻居的中心取平均，零分母保持 NA。
    occupied_only = matrix.div(ring_occupancy[ring].replace(0, np.nan), axis=0)
    ring_rows.append(pd.DataFrame({
        "ring": ring, "NICHES": np.repeat(niche_names, C), "neighbor": np.tile(celltype_names, K),
        "n_centers": np.repeat(n_niche.to_numpy(), C),
        "n_occupied": np.repeat(ring_n_occupied[ring].to_numpy(), C),
        "mean_fraction": matrix.to_numpy().ravel(),
        "mean_fraction_occupied_only": occupied_only.to_numpy().ravel()}))
ring_long = pd.concat(ring_rows, ignore_index=True)
print("四环非空覆盖率（%）")
print((ring_occupancy * 100).round(1).to_string())
print("第一环的平均邻居组成（%）")
print((ring_profiles[ring_names[0]] * 100).round(1).to_string())

# 补充口径。合并最外层累计图中的所有邻接边，邻居多的中心权重更大。
# 不把四个环的均值简单相加。每个邻居可被多个中心计入。
A_max = adata_sp.obsp[f"r{RADII[-1]}um_connectivities"].tocsr()
if not np.array_equal(np.diff(A_max.indptr), ring_counts.sum(axis=1)):
    raise ValueError("四环计数与最大半径图不匹配")
onehot = sparse.csr_matrix((np.ones(N, np.int64), (np.arange(N), obs["celltype"].cat.codes.to_numpy())), shape=(N, C))
neighbor_counts = pd.DataFrame((membership @ A_max @ onehot).toarray().astype(np.int64),
                               index=niche_names, columns=celltype_names)
neighbor_counts.index.name = "NICHES"
neighbor_fraction = neighbor_counts.div(neighbor_counts.sum(axis=1).replace(0, np.nan), axis=0)


# %% 3.5  保存组成表。小矩阵写入 uns，细胞行、CN 标签和图保持不变
for name, table in [
    ("center_celltype_counts", niche_cell_counts), ("center_celltype_fraction", niche_cell_fraction),
    ("cell_niche_fraction", cell_niche_fraction), ("cell_niche_fraction_all", cell_niche_fraction_all),
    ("celltype_qc", celltype_qc), ("neighbor_profiles_4rings", cluster_profiles),
    ("ring_occupancy", ring_occupancy), ("neighbor_counts", neighbor_counts),
    ("neighbor_fraction", neighbor_fraction), ("sample_counts", sample_niche_counts), ("sample_fraction", sample_niche_fraction),
]:
    table.to_csv(TABLE_DIR / f"NICHES_{name}.csv")
for name, table in [("composition_long", composition_long), ("top_types_by_niche", top_types_by_niche),
                   ("top_niches_by_type", top_niches_by_type), ("neighbor_rings_long", ring_long)]:
    table.to_csv(TABLE_DIR / f"NICHES_{name}.csv", index=False)

adata_sp.uns["NICHES_summary"] = dict(
    niche_names=niche_names, all_niche_names=[*niche_names, "Unassigned"], celltypes=celltype_names,
    ring_names=ring_names, feature_names=feature_names, n_assigned=int(assigned.sum()), n_unassigned=int((~assigned).sum()),
    niche_cell_counts=niche_cell_counts.to_numpy(), niche_cell_fraction=niche_cell_fraction.to_numpy(),
    cell_niche_fraction=cell_niche_fraction.to_numpy(), cell_niche_fraction_all=cell_niche_fraction_all.to_numpy(),
    cluster_profiles=cluster_profiles.to_numpy(), ring_occupancy=ring_occupancy.to_numpy(),
    neighbor_counts=neighbor_counts.to_numpy(), neighbor_fraction=neighbor_fraction.to_numpy(),
    ring_n_occupied=ring_n_occupied.to_numpy(), n_by_niche=n_niche.to_numpy(),
    n_type_assigned=n_type_assigned.to_numpy(), n_type_all=n_type_all.to_numpy(),
    primary_denominator="assigned centers", empty_ring_rule="zero",
)
print("组成表已保存", TABLE_DIR)


# %% 3.6  Squidpy 共定位。沿用四张累计图，按 spatial_group 在分区内打乱细胞类型
# 四个累计半径分别计算。所有细胞都参与，CN 是否已分配不影响共定位。
# 这里只看 celltype 之间的邻接富集，不使用 NICHES 置换，也不计算定向最近邻距离。
N_PERMS = 200
RANDOM_SEED = int(adata_sp.uns["niche_run"]["seed"])
args = inspect.signature(sq.gr.nhood_enrichment).parameters
if "library_key" not in args:
    raise RuntimeError("请使用支持 library_key 的 Squidpy 版本以保留分区内置换")
if C < 2 or not isinstance(N_PERMS, int) or N_PERMS < 2:
    raise ValueError("至少两种细胞类型，置换次数须为不小于 2 的整数")
rng_arg = {"rng" if "rng" in args else "seed": RANDOM_SEED}
group_codes = obs["spatial_group"].cat.codes.to_numpy()
z_by_radius, count_by_radius = {}, {}
pair_tables = []

for i, r in enumerate(RADII.tolist()):
    prefix = f"r{r}um"
    A = adata_sp.obsp[f"{prefix}_connectivities"].tocsr()
    if max(N, A.nnz) > np.iinfo(np.uint32).max:
        raise OverflowError("图超过 Squidpy 的 uint32 索引范围")
    if A.diagonal().any() or (A.nnz and (A.data.min() != 1 or A.data.max() != 1)) or (A != A.T).nnz:
        raise ValueError(f"{r} µm 需要无自环的二值对称图")
    degree = np.diff(A.indptr)
    if not np.array_equal(degree, ring_counts[:, :i + 1].sum(axis=1)):
        raise ValueError(f"{r} µm 累计邻居数与四环记录不一致")
    # 分块核查，避免一次为全图生成每条边的分区标签。
    for start in range(0, N, 10000):
        end = min(start + 10000, N)
        targets = A.indices[A.indptr[start]:A.indptr[end]]
        if not np.array_equal(np.repeat(group_codes[start:end], degree[start:end]), group_codes[targets]):
            raise ValueError(f"{prefix} 发现跨空间分区的边")

    if A.nnz == 0:
        # 整张图无边时，置换方差也为零，保留半径并给出 NA，继续计算其他半径。
        z, count = np.full((C, C), np.nan), np.zeros((C, C), dtype=np.int64)
        warnings.warn(f"{r} µm 图没有边，跳过置换，该半径 Z 全部未定义")
    else:
        with np.errstate(divide="ignore", invalid="ignore"):
            result = sq.gr.nhood_enrichment(
                adata_sp, cluster_key="celltype", connectivity_key=prefix,
                library_key="spatial_group", n_perms=N_PERMS, n_jobs=1, copy=True, **rng_arg,
            )
        z, count = (result.zscore, result.counts) if hasattr(result, "zscore") else result[:2]
    z = np.asarray(z, dtype=float)
    count = np.asarray(count, dtype=np.int64)
    if (z.shape != (C, C) or count.shape != (C, C) or not np.array_equal(count, count.T)
            or count.sum() != A.nnz or not np.allclose(z, z.T, equal_nan=True)):
        raise ValueError(f"{r} µm 的类别顺序、矩阵对称性或边数异常")
    # 置换方差为零时 Z 未定义。保留为空值，不改成 0。上下三角互为镜像。
    z = np.where(np.isfinite(z), z, np.nan)
    adata_sp.uns[f"nhood_{prefix}"] = dict(
        zscore=z, count=count, celltype_names=celltype_names, radius_um=r, n_cells=N,
        n_perms=N_PERMS if A.nnz else 0, seed=RANDOM_SEED, library_key="spatial_group", cluster_key="celltype")
    z_by_radius[r] = pd.DataFrame(z, index=celltype_names, columns=celltype_names)
    count_by_radius[r] = pd.DataFrame(count, index=celltype_names, columns=celltype_names)
    for name, table in [("zscore", z_by_radius[r]), ("count", count_by_radius[r])]:
        table.to_csv(COLOC_DIR / f"nhood_{name}_{r}um.csv", index_label="celltype", na_rep="NA")

    # 单独列出异型细胞对，每对只取上三角一次。完整矩阵保留同型对角线。
    a, b = np.triu_indices(C, k=1)
    pairs = pd.DataFrame(dict(radius_um=r, celltype_1=np.array(celltype_names)[a],
        celltype_2=np.array(celltype_names)[b], n_edges=count[a, b], zscore=z[a, b]))
    pairs = pairs.sort_values("zscore", ascending=False, na_position="last")
    pair_tables.append(pairs)
    print(f"≤ {r} µm，{A.nnz // 2:,} 条无向边，Z 为正的前 {TOP_N} 个异型组合")
    print(pairs.loc[pairs.zscore > 0].head(TOP_N).round(3).to_string(index=False))

coloc_pairs = pd.concat(pair_tables, ignore_index=True)
coloc_pairs.to_csv(COLOC_DIR / "nhood_heterotypic_pairs.csv", index=False, na_rep="NA")
# Squidpy 标准槽默认指向最大半径。每个半径的完整结果另存，绘图时逐个切换。
rec = adata_sp.uns[f"nhood_r{RADII[-1]}um"]
adata_sp.uns["celltype_nhood_enrichment"] = {k: rec[k] for k in ["zscore", "count", "radius_um"]}


# %% 3.7  单独保存第三部分的 H5AD，保留第二部分的原文件

PROFILE_FILE = OUT_M3 / "tumor_spatial_niche_characterized.h5ad"
versions_m3 = {"python": platform.python_version(), **{p: metadata.version(p) for p in
               ["squidpy", "anndata", "numpy", "pandas", "scipy", "matplotlib", "numba", "h5py"]}}
run_m3 = dict(versions=versions_m3, n_cells=int(N), n_assigned=int(assigned.sum()),
    n_unassigned=int((~assigned).sum()), n_by_niche=n_niche.astype(int).to_dict(),
    n_by_type_assigned=n_type_assigned.astype(int).to_dict(), n_by_type_all=n_type_all.astype(int).to_dict(),
    n_by_spatial_group=obs["spatial_group"].value_counts(sort=False).to_dict(),
    n_tech_sample=int(len(sample_niche_counts)), top_n=TOP_N, radii_um=RADII.tolist(),
    ring_weight="equal center, empty ring = 0", permutations=N_PERMS, seed=RANDOM_SEED,
    permutation_block="spatial_group", colocalization="all cells, cumulative adjacency",
    group_tests="none", correction="none")
# 细胞类型名可能包含斜杠，避免将其当作 HDF5 的键。各类别的 n 已按顺序保存在 NICHES_summary。
adata_sp.uns["niche_profile_run"] = {k: v for k, v in run_m3.items() if not k.startswith("n_by_")}
with TemporaryDirectory(dir=OUT_M3) as tmp:
    tmp_path = Path(tmp) / PROFILE_FILE.name
    if hasattr(getattr(ad, "settings", None), "allow_write_nullable_strings"):
        with ad.settings.override(allow_write_nullable_strings=True):
            adata_sp.write_h5ad(tmp_path, compression="gzip")
    else:
        adata_sp.write_h5ad(tmp_path, compression="gzip")
    tmp_path.replace(PROFILE_FILE)
PROFILE_FILE.with_suffix(".json").write_text(json.dumps(run_m3, ensure_ascii=False, indent=2), encoding="utf-8")
print("保存完成", PROFILE_FILE)


# %% 3.8  本节的图形设置。只画组成和邻居谱时可从 3.5 直接到这里
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import FormatStrFormatter

# 快调。可在这里填入已授权的 Arial 常规、粗体文件路径。无投稿字体时单独输出校样。
FONT_FILES = globals().get("FONT_FILES", ())
SHOW_PLOTS = globals().get("SHOW_PLOTS", True)   # 只在屏幕显示拼版，所有单图也会导出
for font_path in FONT_FILES:
    font_manager.fontManager.addfont(str(Path(font_path).expanduser()))
installed = {f.name for f in font_manager.fontManager.ttflist}
face = next(f for f in ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"] if f in installed)
draft_font = face not in ("Arial", "Helvetica")
FIG_DIR = OUT_M3 / ("figures_draft" if draft_font else "figures")
FIG_DIR.mkdir(parents=True, exist_ok=True)
if draft_font:
    warnings.warn(f"未找到 Arial 或 Helvetica，{face} 校样仅写入 figures_draft。设置 FONT_FILES 后重跑 3.8 起的绘图段。")

TICK_PT = 6.5
mpl.rcParams.update({
    "font.family": face, "font.size": TICK_PT, "axes.labelsize": 7.5, "axes.titlesize": 7.5,
    "axes.linewidth": .5, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": False,
    "xtick.labelsize": TICK_PT, "ytick.labelsize": TICK_PT, "xtick.direction": "out", "ytick.direction": "out",
    "xtick.major.size": 2.5, "ytick.major.size": 2.5, "xtick.major.width": .5, "ytick.major.width": .5,
    "legend.fontsize": 6.25, "legend.frameon": False, "figure.facecolor": "white", "axes.facecolor": "white",
    "pdf.fonttype": 42, "ps.fonttype": 42, "pdf.use14corefonts": False,
    "savefig.transparent": False, "savefig.facecolor": "white", "savefig.bbox": None,
})
CMAP_SEQ = LinearSegmentedColormap.from_list("GNEC_sequential", ["#F5F5F5", "#FCAE91", "#A50F15"], N=256)
CMAP_DIV = LinearSegmentedColormap.from_list("GNEC_diverging", ["#2166AC", "#FFFFFF", "#B2182B"], N=257)
for cmap in [CMAP_SEQ, CMAP_DIV]:
    cmap.set_bad("#BDBDBD")  # 灰色表示分母为零或 Z 无定义，与数值 0 区分
print("图形目录", FIG_DIR, "字体", face)


# %% 3.8a  唯一的本地函数。集中保存图与逐图质检，不在内部计算生物学指标
def save_niche_figure(fig, stem, source, method, *, combined=False):
    path = FIG_DIR / stem
    # 使用 Agg 做物理边界检查，兼容 Jupyter、Qt 和非 Agg 的交互后端。
    from matplotlib.backends.backend_agg import RendererAgg
    renderer = RendererAgg(int(fig.bbox.width), int(fig.bbox.height), fig.dpi)
    fig.draw(renderer)
    labels = [t for t in fig.findobj(mpl.text.Text) if t.get_visible() and t.get_text().strip()
              and t.get_window_extent(renderer).width > 0]
    risks = []
    for t in [*labels, *fig.findobj(mpl.legend.Legend)]:
        rect = t.get_window_extent(renderer)
        if min(rect.xmin, rect.ymin) < -1 or rect.xmax > fig.bbox.xmax + 1 or rect.ymax > fig.bbox.ymax + 1:
            risks.append("检查文字或图例是否出界")
    for ax in fig.axes:
        for ticks in [ax.get_xticklabels(), ax.get_yticklabels()]:
            boxes = [t.get_window_extent(renderer) for t in ticks if t.get_visible() and t.get_text()]
            if any(a.overlaps(b) for a, b in zip(boxes, boxes[1:])):
                risks.append("检查相邻刻度重叠")
    pts = [t.get_fontsize() for t in labels]
    qc = dict(size_mm=(fig.get_size_inches() * 25.4).round(3).tolist(), font_pt=[min(pts), max(pts)],
              font=face, draft_font=draft_font, png_dpi=600, source_rows=len(source),
              rotations_deg=sorted({float(t.get_rotation()) for t in labels if t.get_rotation()}),
              layout_warnings=sorted(set(risks)), method=method, correction="无组间检验或 P 值，不做 FDR",
              n_all=int(N), n_assigned=int(assigned.sum()), n_unassigned=int((~assigned).sum()),
              n_by_niche=n_niche.to_dict(), n_by_type_assigned=n_type_assigned.to_dict(),
              n_by_type_all=n_type_all.to_dict(), n_samples=int(len(sample_niche_counts)),
              n_spatial_groups=int(obs["spatial_group"].nunique()), outlier_removal="none",
              missing_labels="保留 UNKNOWN，CN 未赋值者只进入全体分母补充表和共定位")
    if "zscore" in source:
        qc.update(n_undefined=int(source.zscore.isna().sum()), n_color_clipped=int(
            (source.zscore.abs() > source.plot_limit).sum()), absolute_limit=float(source.plot_limit.iloc[0]))
    else:
        qc.update(n_undefined=int(source.percent.isna().sum()), n_color_clipped=0)
    if risks:
        warnings.warn(stem + " / " + " / ".join(qc["layout_warnings"]))
    # 保持物理画幅。所有图均为汇总条形或矩阵，没有逐细胞散点。
    fig.savefig(path.with_suffix(".pdf"), dpi=600, bbox_inches=None)
    fig.savefig(path.with_suffix(".png"), dpi=600, bbox_inches=None)
    source.to_csv(path.with_suffix(".csv"), index=False, na_rep="NA")
    path.with_suffix(".qc.json").write_text(json.dumps(qc, indent=2, ensure_ascii=False), encoding="utf-8")
    print(stem, qc["size_mm"], "mm", qc["font_pt"], "pt", "未定义", qc["n_undefined"], "颜色饱和", qc["n_color_clipped"])
    if SHOW_PLOTS and combined:
        plt.show()
    plt.close(fig)


# %% 3.9  双向 100% 堆叠条形图。n 为该条形的真实分母，颜色取自 color_maping
profiles = [niche_cell_fraction, cell_niche_fraction.T]
denominators = [n_niche, n_type_assigned]
segment_colors = [celltype_color_list, niche_color_list]
xlabels = ["Cell type within niche (%)", "Niche within cell type (%)"]
direction_names = ["type_in_niche", "niche_in_type"]
bar_labels = [[f"{key} (n={int(value):,})" for key, value in d.items()] for d in denominators]
# 快调。类别很长时增大 left_mm，或把图例改成两列。
max_len = max(map(len, niche_names + celltype_names))
legend_cols = 3 if max_len <= 15 else (2 if max_len <= 25 else 1)
left_mm = max(22, 1.19 * max(len(label) for group in bar_labels for label in group) + 2)
bottom_mm = 11 + 3.5 * np.ceil(max(C, K) / legend_cols)
chart_mm = max(39, 4.3 * max(K, C))
height = bottom_mm + chart_mm + 5
if left_mm > 47:
    raise ValueError("标签过长，请在 bar_labels 中提供简短显示名，保留原始数据标签")

for panels in [[0], [1], [0, 1]]:
    combined = len(panels) > 1
    panel_width = 90 if combined else 88
    width = panel_width * len(panels)
    fig = plt.figure(figsize=(width / 25.4, height / 25.4), layout="none")
    sources = []
    for pos, j in enumerate(panels):
        x0 = pos * panel_width
        ax = fig.add_axes([(x0 + left_mm) / width, bottom_mm / height,
                           (panel_width - left_mm - 5) / width, chart_mm / height])
        values = profiles[j] * 100
        y = np.arange(len(values))
        left = np.zeros(len(y))
        for label, color in zip(values.columns, segment_colors[j]):
            portion = values[label].fillna(0).to_numpy()
            ax.barh(y, portion, left=left, height=.78, label=label, color=color, edgecolor="none")
            left += portion
        for idx in np.flatnonzero(denominators[j].to_numpy() == 0):
            ax.text(50, idx, "NA", ha="center", va="center", fontsize=6)
        ax.set(ylim=(len(y) - .5, -.5), xlim=(0, 100), xticks=[0, 25, 50, 75, 100], xlabel=xlabels[j])
        ax.set_yticks(y, labels=bar_labels[j])
        ax.tick_params(axis="y", length=0, pad=2)
        ax.tick_params(axis="x", pad=1.5)
        ax.legend(loc="lower center", bbox_to_anchor=((x0 + panel_width / 2) / width, 1 / height),
                  bbox_transform=fig.transFigure, ncol=legend_cols, handlelength=1.05, handletextpad=.4,
                  borderaxespad=0, columnspacing=1.2, labelspacing=.38)
        if combined:
            fig.text((x0 + 1) / width, 1 - .6 / height, chr(65 + j), weight="bold", fontsize=8.5, va="top")
        src = composition_long[["NICHES", "celltype", "n_cells"]].copy()
        src["direction"] = direction_names[j]
        denom_key = ["n_niche", "n_type_assigned"][j]
        src["denominator"] = composition_long[denom_key]
        src["percent"] = composition_long[direction_names[j]] * 100
        segment_key = ["celltype", "NICHES"][j]
        src["segment_color"] = src[segment_key].map(dict(zip(values.columns, segment_colors[j])))
        sources.append(src)
    stem = "01_bars_" + ("both" if combined else direction_names[panels[0]])
    save_niche_figure(fig, stem, pd.concat(sources, ignore_index=True),
                      "已分配中心按 CN 或细胞类型分别归一化，按细胞合并", combined=combined)


# %% 3.10  准备双向比例和四环热图的数据，行是细胞类型，列是 CN
center_tables = [niche_cell_fraction, cell_niche_fraction]
center_sources = []
for key, denom in [("type_in_niche", "n_niche"), ("niche_in_type", "n_type_assigned")]:
    src = composition_long[["NICHES", "celltype", "n_cells", denom]].rename(columns={denom: "denominator"})
    src["direction"] = key
    src["percent"] = 100 * composition_long[key]
    center_sources.append(src)

ring_sources = []
for ring in ring_names:
    src = ring_long.loc[ring_long.ring == ring].copy()
    src["percent"] = 100 * src["mean_fraction"]
    src["occupied_fraction"] = src["n_occupied"] / src["n_centers"].replace(0, np.nan)
    ring_sources.append(src)

heat_sets = [
    ("02_centers", ["type_in_niche", "niche_in_type"], ["Within niche", "Within cell type"],
     center_tables, center_sources, "已分配中心的条件百分比，左图每列合计 100%，右图每个有效行合计 100%"),
    ("03_rings", ring_names, [name[:-2].replace("_", "–") + " µm" for name in ring_names],
     list(ring_profiles.values()), ring_sources, "各 CN 内中心等权，空环为 0，每列合计为该环非空覆盖率的百分数"),
]


# %% 3.10a  绘制热图。每组共用一个色域，按 10 个百分点上取整。原始比例不截断
# 快调。标签很长时增大 pad，数字过密时关闭 ANNOTATE。
ANNOTATE = True
pad = max(17, 1.25 * max(map(len, celltype_names)) + 2)
body_h = max(42, 4.1 * C)
height = body_h + 18
single_w = 88 if 88 - pad - 13 >= max(35, 3 * K) else 178
if single_w - pad - 13 < 3 * K:
    raise ValueError("列数太多，请拆图，避免缩小字体")

for group, names, titles, tables, sources, method in heat_sets:
    upper = max(10., 10 * np.ceil(10 * np.nanmax([df.to_numpy() for df in tables])))
    ids = list(range(len(names)))
    for panels in [[j] for j in ids] + [ids]:
        combined = len(panels) > 1
        ncols = 2 if combined and single_w <= 89 else 1
        nrows = len(panels) // ncols
        pw = 90 if ncols == 2 else single_w
        fw, fh = ncols * pw, nrows * height
        fig = plt.figure(figsize=(fw / 25.4, fh / 25.4), layout="none")
        for pos, j in enumerate(panels):
            x0, y0 = (pos % ncols) * pw, (nrows - 1 - pos // ncols) * height
            x, y, w = x0 + pad, y0 + 11, pw - pad - 13
            ax = fig.add_axes([x / fw, y / fh, w / fw, body_h / fh])
            data = tables[j].to_numpy().T * 100
            mesh = ax.pcolormesh(np.ma.masked_invalid(data), vmin=0, vmax=upper, cmap=CMAP_SEQ,
                                 edgecolors="white", linewidth=.22, shading="flat")
            ax.set(xlim=(0, K), ylim=(C, 0))
            ax.set_xticks(np.arange(K) + .5, labels=niche_names, rotation=90)
            ax.set_yticks(np.arange(C) + .5, labels=celltype_names)
            ax.tick_params(length=0, pad=2)
            ax.set_title(titles[j], pad=3, fontsize=7.5)
            for spine in ax.spines.values():
                spine.set_visible(True)
                spine.set_linewidth(.35)
            # 一位小数，0 与 NA 分开显示。确切未四舍五入的比例见同名 CSV。
            if ANNOTATE and w / K >= 5.2 and body_h / C >= 3.1:
                for (row, col), v in np.ndenumerate(data):
                    label = "NA" if np.isnan(v) else ("<0.1" if 0 < v < .05 else f"{v:.1f}")
                    ax.text(col + .5, row + .5, label, ha="center", va="center", fontsize=5.5,
                            color="white" if v > upper * .74 else "#171717")
            cax = fig.add_axes([(x + w + 2.4) / fw, (y + .19 * body_h) / fh, 1.9 / fw, .62 * body_h / fh])
            cb = fig.colorbar(mesh, cax=cax, ticks=np.linspace(0, upper, 5), format="%g")
            cb.solids.set_rasterized(False)
            cb.outline.set_linewidth(.35)
            cax.tick_params(labelsize=6, length=2, pad=1.5)
            cax.set_title("%", fontsize=7, pad=3)
            if combined:
                fig.text((x0 + 1) / fw, (y0 + height - 1) / fh, chr(65 + j), weight="bold", fontsize=8.5, va="top")
        stem = group + "_" + ("all" if combined else names[panels[0]])
        source = pd.concat([sources[j] for j in panels], ignore_index=True)
        source["scale_max_percent"] = upper
        save_niche_figure(fig, stem, source, method, combined=combined)


# %% 3.11  共定位图的共同色限。保留同型对角线，按四张图的异型对确定显示范围
# 快调。Z_CAP 可固定为任意正数。默认仅在着色时将色限设为异型 |Z| 的 95% 分位数向上取整。
Z_CAP = None
rs = RADII.tolist()
records = [adata_sp.uns[f"nhood_r{r}um"] for r in rs]
for rec in records:
    if adata_sp.n_obs != rec["n_cells"] or list(rec["celltype_names"]) != celltype_names:
        raise ValueError("细胞数或类型顺序已改变，请重跑第三部分")
off = np.concatenate([np.abs(rec["zscore"][np.triu_indices(C, 1)]) for rec in records])
off = off[np.isfinite(off)]
limit = Z_CAP
if limit is None:
    limit = max(2., float(np.ceil(np.quantile(off, .95)))) if len(off) else 2.
if not np.isfinite(limit) or limit <= 0:
    raise ValueError("色阶上限须为有限正数")
print(f"共同色限 ±{limit:g}，颜色饱和的格数（含对角线与镜像）")
print({r: int((np.abs(rec["zscore"]) > limit).sum()) for r, rec in zip(rs, records)})


# %% 3.11a  原生 sq.pl.nhood_enrichment 共定位热图。蓝色为低于置换背景，红色为高于背景
# 快调。长标签增加 pad。分类色条使用 adata_sp.uns["celltype_colors"]，未聚类重排。
pad = max(17., max(map(len, celltype_names)) * 1.22 + 3)
single_w = 85 if C <= 15 and pad <= 26 else 178
side = min(single_w - pad - 14, max(52, C * 3.5))
if side < max(28, C * 2.7):
    raise ValueError("标签过多，请采用简短显示名或拆图")
height = side + pad + 9

for panels in [[r] for r in rs] + [rs]:
    combined = len(panels) > 1
    ncols = 2 if single_w <= 89 and combined else 1
    nrows = len(panels) // ncols
    pw = 90 if ncols == 2 else single_w
    fw, fh = ncols * pw, nrows * height
    fig = plt.figure(figsize=(fw / 25.4, fh / 25.4), layout="none")
    sources = []
    for pos, r in enumerate(panels):
        rec = adata_sp.uns[f"nhood_r{r}um"]
        adata_sp.uns["celltype_nhood_enrichment"] = {k: rec[k] for k in ["zscore", "count", "radius_um"]}
        x0, y0 = (pos % ncols) * pw, (nrows - 1 - pos // ncols) * height
        x, y = x0 + (pw - side - pad - 13) / 2 + pad, y0 + pad
        rects = np.array([[x, y, side, side], [x - 1.6, y, 1.25, side], [x, y + side + .35, side, 1.25],
                          [x + side + 2.2, y + side * .21, 1.8, side * .58]]) / [fw, fh, fw, fh]
        ax = fig.add_axes(rects[0])
        before = len(fig.axes)
        sq.pl.nhood_enrichment(adata_sp, cluster_key="celltype", mode="zscore", annotate=False,
                               method=None, title="", ax=ax, cmap=CMAP_DIV.copy(), vmin=-limit, vmax=limit)
        # Squidpy 1.8.4 的原生图包含行、列类别条和右侧色标。仅调整版式和矢量存储。
        extra = fig.axes[before:]
        if len(extra) != 3 or len(ax.images) != 1:
            raise RuntimeError("Squidpy 图层结构有变化，请核对当前版本。原始矩阵已保存在 3.6。")
        row, col, cbar = extra
        for each, rect in zip([ax, row, col, cbar], rects):
            each.set_axes_locator(None)
            each.set_position(rect)
            for spine in each.spines.values():
                spine.set_linewidth(.35)
        for strip in (row, col):
            strip.tick_params(axis="both", which="both", length=0)
        row.set_ylabel("")
        row.tick_params(axis="y", labelsize=TICK_PT, length=0, pad=2)
        col.set_title(f"≤ {r} µm", fontsize=7.5, pad=3)
        cbar.set_yticks(np.linspace(-limit, limit, 5))
        cbar.yaxis.set_major_formatter(FormatStrFormatter("%g"))
        cbar.set_title("Z", fontsize=7, pad=2)
        cbar.tick_params(labelsize=6, length=2, width=.5, pad=1)
        for bar in (row, col, cbar):
            for artist in bar.collections:
                artist.set_rasterized(False)
        # 将 Squidpy 的位图矩阵按同一网格改为矢量单元，不改变顺序或数值。
        im = ax.images[0]
        z = np.ma.filled(im.get_array(), np.nan)
        if not np.allclose(z, rec["zscore"], equal_nan=True):
            raise ValueError("展示顺序与原始 Z 矩阵不一致")
        im.remove()
        edges = np.arange(C + 1) - .5
        ax.pcolormesh(edges, edges, np.ma.masked_invalid(z), shading="flat", cmap=CMAP_DIV, norm=im.norm)
        for spine in ax.spines.values():
            spine.set_visible(True)
        ax.set(xlim=(-.5, C - .5), ylim=(C - .5, -.5))
        ax.set_xticks(np.arange(C), labels=celltype_names, rotation=90)
        ax.tick_params(labelbottom=True, length=0, labelsize=TICK_PT, pad=2)
        if combined:
            fig.text((x0 + 1) / fw, (y0 + height - 1) / fh, chr(65 + pos), fontsize=8.5, weight="bold", va="top")
        sources.append(pd.DataFrame(dict(radius_um=r, celltype_1=np.repeat(celltype_names, C),
            celltype_2=np.tile(celltype_names, C), count=rec["count"].ravel(), zscore=rec["zscore"].ravel(),
            plot_limit=limit, n_perms=rec["n_perms"], seed=rec["seed"], n_cells=N)))
    stem = "04_Squidpy_" + ("all" if combined else f"{panels[0]}um")
    save_niche_figure(fig, stem, pd.concat(sources, ignore_index=True),
        "Squidpy 邻接富集，所有细胞按 spatial_group 分区内置换，分数仅作描述", combined=combined)
