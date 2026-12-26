# %% 4A.1  只需要完整细胞的物理坐标和空间身份。可接 03，也可先于生物学注释运行
"""4A 建立组织底图。原对象的其他内容原样携带，计算过程不读取生物学标签或配色。"""
from io import BytesIO
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
from importlib import metadata
from uuid import uuid4
import json
import platform
import warnings

import anndata as ad
import numpy as np
import pandas as pd
from scipy import ndimage as ndi
from scipy.spatial import cKDTree

# 重启时按需设置下两行。也可读入仅有空间信息的完整 AnnData。
# OUT = Path("项目输出根目录")
# adata_sp = ad.read_h5ad(OUT / "02_Niche_characterization/tumor_spatial_niche_characterized.h5ad")
if "adata_sp" not in globals():
    raise NameError("请准备完整 adata_sp，含 obsm['spatial_um'] 和 4A.2 所列的分区字段")
adata_sp = globals()["adata_sp"]
obs = adata_sp.obs
N = adata_sp.n_obs
if (adata_sp.is_view or adata_sp.isbacked or not N or not obs.index.is_unique
        or obs.index.hasnans or (obs.index.astype(str).str.strip() == "").any()):
    raise ValueError("请使用完整内存对象，细胞 ID 须唯一且非空。不可先筛选细胞再估算组织面积")
if (any(k in adata_sp.uns for k in ("spatial_regions", "spatial_distance", "spatial_nn",
                                    "spatial_nn_regions", "spatial_caf_t"))
        or "sa_niche" in obs or adata_sp.uns.get("spatial_grid", {}).get("stage", "4A") != "4A"):
    raise ValueError("对象已有标注网格或后续结果。重建底图请载入完整的建网格前对象或 4A 存档，避免混用")
if "spatial_um" not in adata_sp.obsm:
    raise KeyError("须先确认物理单位并设置 obsm['spatial_um']。本节不自动换算原始坐标")
xy_um = np.asarray(adata_sp.obsm["spatial_um"], dtype=np.float64)
if xy_um.shape != (N, 2) or not np.isfinite(xy_um).all():
    raise ValueError("每个细胞必须具有有限的 x、y 两列坐标，单位 µm")
print("纳入全部细胞", N, "请确认坐标已换算为 µm，且未按细胞类型筛选")


# %% 4A.2  确认 core 与独立坐标分区。同一 core 允许多个互不共用坐标的 FOV
CORE_KEY = "sample_std"  # 第二部分从 orig.ident 清洗得到。若每个样本有多个芯，改成真实芯号列。
TMA_KEY = None           # 不同玻片可能复用芯号时，填入原始玻片 ID 列名

# core_uid 对应平台 × 玻片 × 芯号。每个空间分区在本地坐标系中独立建网格。
keys = pd.DataFrame(index=obs.index)
for dest, src in [("tech_std", "tech_std"), ("tma_id", TMA_KEY), ("core_id", CORE_KEY),
                  ("spatial_group", "spatial_group"), ("sample_std", "sample_std"),
                  ("partition", "spatial_partition")]:
    if src is None:
        if dest != "tma_id":
            raise ValueError("CORE_KEY 必须指定单芯身份列")
        keys[dest] = ""
        continue
    if src not in obs:
        raise KeyError(f"缺少空间身份列 {src}。请先准备 tech_std、sample_std、spatial_group、spatial_partition 和芯号")
    value = obs[src].astype("string").str.strip()
    if value.isna().any() or value.eq("").any():
        raise ValueError(f"空间标识 {src} 有缺失，请先核实")
    keys[dest] = pd.Categorical(value)
for dest, src in [("patient_id", "patient_id"), ("group", "class")]:
    keys[dest] = obs[src].astype("string").str.strip().fillna("") if src in obs else ""

core_keys = ["tech_std", "tma_id", "core_id"]
core_codes, core_ids = pd.factorize(pd.MultiIndex.from_frame(keys[core_keys]), sort=True)
keys["core_uid"] = pd.Categorical.from_codes(core_codes, [f"C{i + 1:06d}" for i in range(len(core_ids))])
for field in ["sample_std", "patient_id", "group"]:
    varying = keys.loc[keys[field].ne("")].groupby("core_uid", observed=True)[field].nunique()
    if (varying > 1).any():
        raise ValueError(f"同一 core 对应多个 {field}，请核实 CORE_KEY 和 TMA_KEY，避免合并不同组织")
if keys.groupby("spatial_group", observed=True)["core_uid"].nunique().max() > 1:
    warnings.warn("已有空间组内包含多芯。本节会按芯拆开，请回查第二部分是否存在跨芯邻接边")
part_groups = keys.groupby(["core_uid", "spatial_group"], observed=True, sort=True).indices
partition_rows = {}
records = []
for num, ((uid, sg), ids) in enumerate(part_groups.items(), 1):
    pid = f"P{num:06d}"
    partition_rows[pid] = ids
    sub = keys.iloc[ids]
    if sub["partition"].nunique() != 1:
        raise ValueError(f"{sg} 含有多个局部坐标分区")
    rec = {k: str(sub[k].iloc[0]) for k in [*core_keys, "sample_std", "partition"]}
    for k in ["patient_id", "group"]:
        present = sub.loc[sub[k].ne(""), k]
        rec[k] = str(present.iloc[0]) if len(present) else ""
    records.append(dict(partition_id=pid, core_uid=str(uid), spatial_group=str(sg), n_input=len(ids), **rec))
part_info = pd.DataFrame(records)
print(part_info.to_string(index=False, max_rows=30))
print("core 总数", len(core_ids), "独立网格数", len(part_info))
print("多分区 core", part_info.loc[part_info.duplicated("core_uid", keep=False), core_keys].drop_duplicates())


# %% 4A.3  网格、组织支持与外部掩膜。保留原参数
GRID_UM = 5.0
TISSUE_SUPPORT_UM = 25.0
MASK_DIR = None  # 可选。每个分区对应 Pxxxxxx.npz，字段见 4A.4。
MAX_GRID_PIXELS = 20_000_000  # 单个分区上限，防止坐标单位或分区错误导致内存溢出

if not np.isfinite([GRID_UM, TISSUE_SUPPORT_UM]).all() or GRID_UM <= 0 or TISSUE_SUPPORT_UM < 0:
    raise ValueError("网格步长应为正，组织支持半径应为非负数，单位均为 µm")
pixel_mm2 = GRID_UM**2 / 1_000_000
mask_source = "cell_support" if MASK_DIR is None else "registered_mask"
OUT_M4 = Path(globals().get("OUT", ".")) / "03_Spatial_grid"
print("单像素面积", pixel_mm2, "mm²，组织来源", mask_source)
print("输出根目录", OUT_M4)


# %% 4A.4  本节的几何计算函数。分区内建网格一次，保留未量化的细胞质心
def build_partition_grid(xy, cell_ids, info, grid_um, support_um, mask_dir, max_pixels):
    """返回底图与落格索引。owner 存局部细胞序号，按细胞 ID 字典序排列，-1 表示无来源。"""
    pid = info.partition_id
    # A. 默认使用细胞支持范围。若有外部组织标注，完全沿用其原点、范围和空洞。
    if mask_dir is None:
        pad = support_um + 2 * grid_um
        origin = np.floor((xy.min(axis=0) - pad) / grid_um) * grid_um
        upper = np.ceil((xy.max(axis=0) + pad) / grid_um) * grid_um
        nx, ny = map(int, np.ceil((upper - origin) / grid_um) + 1)
    else:
        with np.load(Path(mask_dir) / f"{pid}.npz", allow_pickle=False) as m:
            origin = np.asarray(m["origin_xy_um"], dtype=float)
            if (origin.shape != (2,) or not np.isfinite(origin).all()
                    or not np.isclose(m["grid_um"].item(), grid_um, rtol=0, atol=1e-9)):
                raise ValueError(f"{pid} 外部掩膜的原点或步长不符")
            for key in ["tech_std", "core_id", "tma_id", "spatial_group", "sample_std", "partition"]:
                if str(m[key].item()) != getattr(info, key):
                    raise ValueError(f"{pid} 的 {key} 与外部掩膜不一致")
            tissue = m["tissue"]
            if tissue.ndim != 2 or not np.isin(tissue, [0, 1]).all():
                raise ValueError("外部 tissue 必须为二维布尔或 0/1 数组")
            tissue = tissue.astype(bool, copy=False)
            ny, nx = tissue.shape

    if min(nx, ny) < 1 or nx * ny > max_pixels:
        raise MemoryError(f"{pid} 网格尺寸 {nx}×{ny} 异常，请核实芯号、分区和坐标单位")
    ix, iy = np.floor((xy - origin) / grid_um).astype(np.int64).T
    if np.any((ix < 0) | (ix >= nx) | (iy < 0) | (iy >= ny)):
        raise ValueError(f"{pid} 网格画布没有容纳全部质心。请扩展外部掩膜画布，不要把细胞裁到边界")
    inside = np.ones(len(xy), dtype=bool) if mask_dir is None else tissue[iy, ix]

    # B. 组织内全部细胞平等参与。空白、孔洞不自动填满。
    seed = np.zeros((ny, nx), dtype=bool)
    seed[iy[inside], ix[inside]] = True
    if seed.any():
        support = ndi.distance_transform_edt(~seed, sampling=grid_um) <= support_um
    else:
        support = np.zeros_like(seed)
    if mask_dir is None:
        tissue = support.copy()
    if not np.array_equal(inside, tissue[iy, ix]):
        raise ValueError(f"{pid} 质心与掩膜未对齐")

    # C. 保存与标签无关的最近质心。外部掩膜以外的细胞不作为来源。
    # 用有序 ID 与精确坐标核对复用条件。单个细胞在同一像素内移动也可能改变最近归属。
    if len(xy) > np.iinfo(np.int32).max:
        raise OverflowError("单分区行号超出 int32 范围")
    order = np.argsort(cell_ids, kind="stable")
    digest = sha256("\0".join(cell_ids[order]).encode("utf-8"))
    digest.update(np.ascontiguousarray(xy[order], dtype="<f8").tobytes())
    owner = np.full(tissue.shape, -1, dtype=np.int32)
    ranks = np.flatnonzero(inside[order])
    if len(ranks):
        tree = cKDTree(xy[order[ranks]])
        supported = (tissue & support).ravel()
        # 逐块取像素中心，不创建全队列坐标表或距离矩阵。
        for start in range(0, supported.size, 200_000):
            idx = np.flatnonzero(supported[start:start + 200_000]) + start
            if not len(idx):
                continue
            yy, xx = np.unravel_index(idx, tissue.shape)
            centers = origin + (np.column_stack([xx, yy]) + 0.5) * grid_um
            ds, nn = tree.query(centers, k=2)
            winner = nn[:, 0].copy()
            # 等距时沿用原规则，采用 ID 字典序最小的细胞。
            ties = np.flatnonzero(ds[:, 0] == ds[:, 1])
            if len(ties):
                candidates = tree.query_ball_point(centers[ties], np.nextafter(ds[ties, 0], np.inf))
                winner[ties] = [min(pool) for pool in candidates]
            owner.flat[idx] = ranks[winner]
    if not np.array_equal(owner >= 0, tissue & support):
        raise ValueError(f"{pid} 的组织支持与像素来源不一致")

    # 地图中的 ij 按分区内 ID 排序，返回给 obs 的 ix、iy 保留原细胞行序。
    base_map = dict(origin_xy_um=origin, grid_um=grid_um, pixel_mm2=grid_um**2 / 1e6,
                    tissue=tissue, owner=owner, xy_id_sha256=digest.hexdigest(),
                    cell_ij=np.column_stack((ix[order], iy[order])).astype(np.int32))
    _, occupancy = np.unique(iy[inside] * nx + ix[inside], return_counts=True)
    qc = dict(partition_id=pid, nx=int(nx), ny=int(ny), x0_um=origin[0], y0_um=origin[1],
              n_pixels=int(tissue.sum()), n_cells=int(inside.sum()), n_outside=int((~inside).sum()),
              n_multi_cell_pixels=int((occupancy > 1).sum()),
              n_unsupported_pixels=int(np.count_nonzero(tissue & (owner < 0))), map_file=f"maps/{pid}.npz")
    return base_map, qc, ix, iy, inside


# %% 4A.5  逐分区运行。写出组织掩膜、像素来源与细胞索引，不给像素分配 Niche
if (not np.isclose(pixel_mm2, GRID_UM**2 / 1e6, rtol=0, atol=1e-16)
        or not keys.index.equals(adata_sp.obs_names)
        or not np.array_equal(xy_um, adata_sp.obsm["spatial_um"])):
    raise ValueError("输入顺序、坐标或参数变化，请从 4A.1 重新执行")
geometry_id = uuid4().hex
OUT_GRID_A = OUT_M4 / f"base_{GRID_UM:g}um_{mask_source}_{geometry_id[:8]}"
MAP_DIR_A = OUT_GRID_A / "maps"
MAP_DIR_A.mkdir(parents=True, exist_ok=False)
part_info.to_csv(OUT_GRID_A / "partition_index.csv", index=False)
base_maps, qc_rows = {}, []
ix_all = np.full(N, -1, np.int32)
iy_all = np.full(N, -1, np.int32)
part_all = np.full(N, -1, np.int32)
inside_all = np.zeros(N, bool)
for p, info in enumerate(part_info.itertuples(index=False)):
    pid = info.partition_id
    ids = partition_rows[pid]
    base_map, qc, ix, iy, inside = build_partition_grid(
        xy_um[ids], obs.index[ids].to_numpy(dtype=str), info,
        GRID_UM, TISSUE_SUPPORT_UM, MASK_DIR, MAX_GRID_PIXELS,
    )
    ix_all[ids], iy_all[ids], part_all[ids], inside_all[ids] = ix, iy, p, inside
    qc_rows.append(qc)
    with BytesIO() as buf:
        np.savez_compressed(buf, geometry_id=geometry_id, grid_id=geometry_id,
            partition_id=pid, core_uid=info.core_uid, core_id=info.core_id, tma_id=info.tma_id,
            tech_std=info.tech_std, spatial_group=info.spatial_group, sample_std=info.sample_std,
            partition=info.partition, mask_source=mask_source, **base_map)
        payload = buf.getvalue()
    (MAP_DIR_A / f"{pid}.npz").write_bytes(payload)
    base_maps[pid] = np.frombuffer(payload, dtype=np.uint8)
    del base_map
if np.any(part_all < 0) or sum(len(v) for v in partition_rows.values()) != N:
    raise ValueError("细胞未唯一归属空间分区")
partition_area = part_info.merge(pd.DataFrame(qc_rows), on="partition_id", validate="one_to_one")
partition_area["tissue_mm2"] = partition_area["n_pixels"] * pixel_mm2
partition_area["density_cells_mm2"] = partition_area["n_cells"] / partition_area["tissue_mm2"].replace(0, np.nan)
partition_area["coverage_status"] = "partition"
partition_area["mask_source"] = mask_source
print(partition_area[["partition_id", "core_uid", "n_cells", "n_outside",
                      "n_pixels", "tissue_mm2", "density_cells_mm2"]].round(6).to_string(index=False, max_rows=25))


# %% 4A.6  分区汇总到 core。多分区仅在明确确认不重叠后求和
# 仅多分区芯需要填写。按 (tech_std, tma_id, core_id) 指定，未设玻片列时中间填 ""。
# 示例：CONFIRMED_DISJOINT = {("cosmx", "", "T01")}。请依据真实采集记录确认。
CONFIRMED_DISJOINT = set()

# 保留原稿的质控阈值作标记，同时输出未筛选密度。不会删掉低细胞数或低面积的区域。
MIN_SPOT_CELLS_AREA = 50

meta_cols = ["core_uid", *core_keys, "sample_std", "patient_id", "group"]
core_meta = partition_area[meta_cols].copy()
for key in ["patient_id", "group"]:
    core_meta[key] = core_meta[key].replace("", np.nan)
core_area = core_meta.groupby("core_uid", sort=True, as_index=False).first().fillna("")
core_numbers = partition_area.groupby("core_uid", sort=True).agg(
    n_partitions=("partition_id", "size"), n_input=("n_input", "sum"),
    n_outside=("n_outside", "sum"), sum_n_pixels=("n_pixels", "sum"), sum_n_cells=("n_cells", "sum"))
core_area = core_area.join(core_numbers, on="core_uid", validate="one_to_one")
core_area["mask_source"] = mask_source
verified = core_area[core_keys].apply(tuple, axis=1).isin(CONFIRMED_DISJOINT)
if not set(CONFIRMED_DISJOINT).issubset(set(core_area[core_keys].itertuples(index=False, name=None))):
    raise ValueError("已确认分区列表中存在找不到的芯，请核对平台、玻片号和芯号")
single = core_area.n_partitions.eq(1)
can_pool = single | verified
core_area["coverage_status"] = np.select([single, verified], ["single_partition", "confirmed_disjoint"],
                                         default="check_overlap")
core_area["sum_partition_mm2"] = core_area.sum_n_pixels * pixel_mm2
core_area["tissue_mm2"] = core_area.sum_partition_mm2.where(can_pool)
core_area["n_cells"] = core_area.sum_n_cells.where(can_pool)
core_area["density_cells_mm2"] = core_area.n_cells / core_area.tissue_mm2.replace(0, np.nan)
core_area["core_qc_pass"] = can_pool & core_area.tissue_mm2.gt(0) & core_area.n_cells.ge(MIN_SPOT_CELLS_AREA)
if not can_pool.all():
    print("以下 core 仅列各分区结果和原始合计，未确认无重叠，不报告合并面积与密度")
    print(core_area.loc[~can_pool, core_keys + ["n_partitions", "sum_partition_mm2"]].to_string(index=False))
print(core_area[["core_uid", "tech_std", "core_id", "coverage_status", "tissue_mm2",
                 "n_cells", "density_cells_mm2", "core_qc_pass"]].round(6).to_string(index=False, max_rows=30))


# %% 4A.7  保存独立底图和两个总表。原始输入保留，4B 可以只带 H5AD 重启
if (int(core_area.sum_n_cells.sum()) != int(inside_all.sum())
        or int(core_area.sum_n_pixels.sum()) != int(partition_area.n_pixels.sum())
        or int(core_area.sum_n_cells.sum() + core_area.n_outside.sum()) != N):
    raise ValueError("总细胞数、组织内外计数或像素数不守恒")
obs["sa_core_uid"] = keys["core_uid"]
obs["sa_partition"] = pd.Categorical.from_codes(part_all, categories=part_info.partition_id.tolist())
obs["sa_ix"], obs["sa_iy"] = ix_all, iy_all
obs["sa_in_tissue"] = inside_all
settings4a = dict(stage="4A", geometry_id=geometry_id, grid_id=geometry_id,
    core_key=CORE_KEY, tma_key=TMA_KEY or "", spatial_key="spatial_um", n_input=int(N),
    grid_um=GRID_UM, pixel_mm2=pixel_mm2, tissue_support_um=TISSUE_SUPPORT_UM, mask_source=mask_source,
    mask_directory=str(Path(MASK_DIR).resolve()) if MASK_DIR is not None else "",
    coordinate_rule="floor((xy - origin) / grid_um), array[iy, ix], center at index + 0.5",
    owner_rule="rank among ALL partition cells sorted by ID, nearest in-mask centroid, ties by ID, -1 no source",
    area_denominator="all tissue pixels", cell_count_rule="centroid in the same mask",
    confirmed_disjoint=sorted([list(v) for v in CONFIRMED_DISJOINT]), min_core_cells=MIN_SPOT_CELLS_AREA,
    versions={"python": platform.python_version(), **{p: metadata.version(p)
              for p in ["anndata", "numpy", "pandas", "scipy", "h5py"]}})
manifest_a = json.dumps(settings4a, ensure_ascii=False, indent=2)
base_grid = dict(stage="4A", geometry_id=geometry_id, grid_id=geometry_id,
                 grid_um=GRID_UM, pixel_mm2=pixel_mm2, maps_npz=base_maps, manifest_json=manifest_a)
for name, frame in {"partition_area": partition_area, "core_area": core_area}.items():
    frame.to_csv(OUT_GRID_A / f"{name}.csv", index=False, na_rep="NA")
    save_df = frame.copy()
    save_df.index = save_df.index.astype(str)
    for col in save_df.select_dtypes(include=["object", "string"]).columns:
        save_df[col] = pd.Categorical(save_df[col])
    base_grid[name] = save_df
adata_sp.uns["spatial_grid"] = base_grid
(OUT_GRID_A / "manifest.json").write_text(manifest_a, encoding="utf-8")
GRID_FILE_A = OUT_GRID_A / "tumor_spatial_grid_base.h5ad"
with TemporaryDirectory(dir=OUT_GRID_A) as tmp:
    tmp_file = Path(tmp) / GRID_FILE_A.name
    if hasattr(getattr(ad, "settings", None), "allow_write_nullable_strings"):
        with ad.settings.override(allow_write_nullable_strings=True):
            adata_sp.write_h5ad(tmp_file, compression="gzip")
    else:
        adata_sp.write_h5ad(tmp_file, compression="gzip")
    tmp_file.replace(GRID_FILE_A)
print("底图编号", geometry_id, "已保存", GRID_FILE_A)
print("已有细胞类型和 Niche 标注时，直接运行 4B。重新注释时可在 4B.1 指定这份文件。")
