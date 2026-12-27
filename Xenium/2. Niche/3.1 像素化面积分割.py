# %% 4A.0  运行设置｜只需在这里改输入、输出和分析参数
from pathlib import Path

# ① 输入  ·  默认接内存中的完整 adata_sp。填入路径后优先读文件。固定副本路径专用于覆盖保存。
INPUT_H5AD = None       # 例：Path(r"D:/Xenium/02_Niche_characterization/tumor_spatial_niche_characterized.h5ad")
CORE_KEY = "sample_std" # 每个样本只有一芯时适用。一个样本多芯时，改为真实芯号列
TMA_KEY = None          # 不同玻片会复用芯号时，填玻片 ID 列名，如 "slide_id"
MASK_DIR = None         # 默认用细胞估计组织范围。外部配准掩膜目录应含 P000001.npz 等

# 固定输入  ·  obsm["spatial_um"] 为 N × 2 的 x、y 坐标，单位 µm
# obs 必需  ·  tech_std、sample_std、spatial_group、spatial_partition 及上面指定的身份列
# obs 可选  ·  patient_id、class。无需 celltype、NICHES 或 color_maping

# ② 输出  ·  沿用项目 OUT，未设置时用当前目录。也可直接把下行右侧改成 Path(r"D:/Xenium")
OUT = Path(globals().get("OUT", ".")).expanduser()
OUT_M4 = OUT / "03_Spatial_grid"  # 每次在此目录下新建 base_* 子目录，保留历次结果
GRID_FILE_A_LATEST = OUT / "adata_sp.h5ad"  # 固定副本，只在成功保存后替换
# 从 4B 或 5A 重启时，直接在相应脚本开头读取，跳过 4A 建图。
# import anndata as ad
# adata_sp = ad.read_h5ad(Path(OUT) / "adata_sp_4A.h5ad")
# OUT_GRID_A  本次结果目录，含 core_area.csv、partition_area.csv、partition_index.csv
# GRID_FILE_A 本次 H5AD，可接 4B 或 5A。manifest.json 存参数，maps/ 存各分区网格

# ③ 分析参数  ·  保留原稿默认值
GRID_UM = 5.0               # 像素边长，µm。面积为 GRID_UM ** 2 / 1e6 mm²
TISSUE_SUPPORT_UM = 25.0    # 细胞支持半径，µm。外部掩膜模式下仅限制像素来源
MIN_SPOT_CELLS_AREA = 50    # core 质控标记的最低组织内细胞数，保留未达标的行
MAX_GRID_PIXELS = 20_000_000  # 单分区最大画布像素数，用于内存保护
CONFIRMED_DISJOINT = set()  # 仅确认同芯多个分区不重叠才合并，如 {("cosmx", "", "T01")}
# 上述元组依次是 (tech_std, tma_id, core_id)。未设 TMA_KEY 时用空字符串。

# 重建请顺序执行 4A.0 至 4A.7。只查看上次结果，直接运行 4A.0 和 4A.8。
print("计划输入", "内存 adata_sp" if INPUT_H5AD is None else Path(INPUT_H5AD).expanduser().resolve())
print("历史目录", OUT_M4.resolve())
print("最新 4A", GRID_FILE_A_LATEST.absolute())
print(f"芯号 {CORE_KEY}    玻片 {TMA_KEY}    掩膜 {MASK_DIR if MASK_DIR is not None else '细胞支持范围'}")
print(f"步长 {GRID_UM:g} µm    支持半径 {TISSUE_SUPPORT_UM:g} µm    core 质控 ≥ {MIN_SPOT_CELLS_AREA} 个细胞")


# %% 4A.1  读取完整对象并检查微米坐标。仅在 4A.7 保存成功后更新 adata_sp
from copy import copy as _shallow_copy4a
from io import BytesIO
from hashlib import sha256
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

if INPUT_H5AD is None:
    if "adata_sp" not in globals() or adata_sp is None:
        raise NameError("未找到 adata_sp。请先运行上游分析，或在 4A.0 将 INPUT_H5AD 设为完整 H5AD 的路径。")
    source4a = adata_sp
    input_path4a = None
else:
    input_path4a = Path(INPUT_H5AD).expanduser().resolve()
    if not input_path4a.is_file():
        raise FileNotFoundError(f"未找到输入文件 {input_path4a}，请检查 4A.0 的 INPUT_H5AD")
    source4a = ad.read_h5ad(input_path4a)

obs = source4a.obs
N = source4a.n_obs
if (source4a.is_view or source4a.isbacked or not N or not obs.index.is_unique
        or obs.index.hasnans or (obs.index.astype(str).str.strip() == "").any()):
    raise ValueError("请使用完整内存对象，细胞 ID 须唯一且非空。不可先筛选细胞再估算组织面积")
# 已有 4A、4B 或后续结果均可重建。这里不删除任何数据，统一在 4A.7 提交。
if "spatial_grid" in source4a.uns:
    print("已有空间底图。本轮保存成功后自动覆盖内存中的底图，并清理旧网格的下游结果。")
    old_grid4a = source4a.uns["spatial_grid"]
    old_part4a = old_grid4a.get("partition_area") if isinstance(old_grid4a, dict) else None
    if isinstance(old_part4a, pd.DataFrame) and "n_input" in old_part4a:
        if pd.to_numeric(old_part4a["n_input"], errors="coerce").sum() != N:
            warnings.warn("当前细胞数与旧底图不符。请确认使用的是完整组织，按细胞类型筛选会改变面积分母。")
    del old_part4a, old_grid4a
if "spatial_um" not in source4a.obsm:
    raise KeyError("须先确认物理单位并设置 obsm['spatial_um']。本节不自动换算原始坐标")
xy_um = np.array(source4a.obsm["spatial_um"], dtype=np.float64, copy=True)  # 保留本轮坐标快照
if xy_um.shape != (N, 2) or not np.isfinite(xy_um).all():
    raise ValueError("每个细胞必须具有有限的 x、y 两列坐标，单位 µm")
print("纳入全部细胞", N, "请确认坐标已换算为 µm，且未按细胞类型筛选")


# %% 4A.2  核对芯号和独立分区。一个 core 可包含多个独立坐标系
required4a = ["tech_std", "sample_std", "spatial_group", "spatial_partition", CORE_KEY, TMA_KEY]
missing4a = [k for k in dict.fromkeys(required4a) if k is not None and k not in obs]
if missing4a:
    raise KeyError(f"adata_sp.obs 缺少列 {missing4a}，请检查 4A.0 的列名和上游空间身份信息")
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
if part_info.core_uid.duplicated().any():
    print("多分区 core", part_info.loc[part_info.duplicated("core_uid", keep=False), core_keys].drop_duplicates())


# %% 4A.3  建网格前核对。这里只读取 4A.0 的设置，不重新赋默认值
if not np.isfinite([GRID_UM, TISSUE_SUPPORT_UM]).all() or GRID_UM <= 0 or TISSUE_SUPPORT_UM < 0:
    raise ValueError("网格步长应为正，组织支持半径应为非负数，单位均为 µm")
if not isinstance(MAX_GRID_PIXELS, (int, np.integer)) or MAX_GRID_PIXELS < 1:
    raise ValueError("MAX_GRID_PIXELS 应为正整数")
if not isinstance(MIN_SPOT_CELLS_AREA, (int, np.integer)) or MIN_SPOT_CELLS_AREA < 0:
    raise ValueError("MIN_SPOT_CELLS_AREA 应为非负整数")
if MASK_DIR is not None:
    MASK_DIR = Path(MASK_DIR).expanduser().resolve()
    missing_maps4a = [f"{p}.npz" for p in part_info.partition_id if not (MASK_DIR / f"{p}.npz").is_file()]
    if missing_maps4a:
        raise FileNotFoundError(f"{MASK_DIR} 缺少 {len(missing_maps4a)} 份外部掩膜，前 5 个为 {missing_maps4a[:5]}")
pixel_mm2 = GRID_UM**2 / 1_000_000
mask_source = "cell_support" if MASK_DIR is None else "registered_mask"
print("组织来源", mask_source, "单像素面积", pixel_mm2, "mm²")
print("分区像素上限", MAX_GRID_PIXELS, "已确认可合并的芯", CONFIRMED_DISJOINT or "无")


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
        or not keys.index.equals(source4a.obs_names)
        or not np.array_equal(xy_um, source4a.obsm["spatial_um"])):
    raise ValueError("输入顺序、坐标或参数变化，请从 4A.0 重新执行")
geometry_id = uuid4().hex
OUT_GRID_A = OUT_M4 / f"base_{GRID_UM:g}um_{mask_source}_{geometry_id[:8]}"
MAP_DIR_A = OUT_GRID_A / "maps"
GRID_FILE_A = OUT_GRID_A / "tumor_spatial_grid_base.h5ad"
MAP_DIR_A.mkdir(parents=True, exist_ok=False)
print("本次目录", OUT_GRID_A.resolve())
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
meta_cols = ["core_uid", *core_keys, "sample_std", "patient_id", "group"]
core_meta = partition_area[meta_cols].copy()
for key in ["patient_id", "group"]:
    core_meta[key] = core_meta[key].mask(core_meta[key].eq(""))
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


# %% 4A.7  保存历史版本，更新项目根目录的固定副本和内存对象
import shutil

if (int(core_area.sum_n_cells.sum()) != int(inside_all.sum())
        or int(core_area.sum_n_pixels.sum()) != int(partition_area.n_pixels.sum())
        or int(core_area.sum_n_cells.sum() + core_area.n_outside.sum()) != N):
    raise ValueError("总细胞数、组织内外计数或像素数不守恒")
if (not keys.index.equals(source4a.obs_names)
        or not np.array_equal(xy_um, source4a.obsm["spatial_um"])):
    raise ValueError("运行期间细胞顺序或坐标已改变，请从 4A.0 重新运行")

# 新网格有独立的 grid_id。只清理本流程产生的字段，不按 sa_ 或 spatial_ 前缀批量删除。
# sa_niche 是 4B 的像素落点标签。细胞本身的 NICHES、celltype、原始参考列及邻接图保留。
derived_obs4a = [
    "sa_niche",                                                         # 4B
    "sa_tumor_reference", "sa_compartment", "sa_region_id", "sa_region_uid",  # 5A、5B
    "sa_in_distance_scope",                                              # 6B
]
# 外部输入也可能有同名距离。仅在有本流程测距记录时移除，保留 *_original 备份。
if "spatial_signed_distance" in source4a.uns or "spatial_distance" in source4a.uns:
    derived_obs4a.append("tumor_signed_boundary_um")
if "spatial_distance" in source4a.uns or "sa_in_distance_scope" in source4a.obs:
    derived_obs4a.append("tumor_boundary_band")
derived_uns4a = [
    "spatial_segmentation", "spatial_regions",                         # 5A、5B
    "spatial_signed_distance", "spatial_distance",                     # 6A、6B
    "spatial_nn", "spatial_nn_regions", "spatial_caf_t",               # 07、08、09
    *[f"{col}_colors" for col in derived_obs4a],                       # 含 sa_niche_colors、sa_compartment_colors
]
removed_obs4a = [col for col in derived_obs4a if col in source4a.obs]
removed_uns4a = [key for key in derived_uns4a if key in source4a.uns]

settings4a = dict(stage="4A", geometry_id=geometry_id, grid_id=geometry_id,
    input_source="memory" if input_path4a is None else "h5ad",
    input_h5ad="" if input_path4a is None else str(input_path4a),
    output_dir=str(OUT_GRID_A.resolve()), archive_subdir=OUT_GRID_A.name,
    latest_filename=GRID_FILE_A_LATEST.name, max_grid_pixels=int(MAX_GRID_PIXELS),
    core_key=CORE_KEY, tma_key=TMA_KEY or "", spatial_key="spatial_um", n_input=int(N),
    grid_um=GRID_UM, pixel_mm2=pixel_mm2, tissue_support_um=TISSUE_SUPPORT_UM, mask_source=mask_source,
    mask_directory=str(Path(MASK_DIR).resolve()) if MASK_DIR is not None else "",
    coordinate_rule="floor((xy - origin) / grid_um), array[iy, ix], center at index + 0.5",
    owner_rule="rank among ALL partition cells sorted by ID, nearest in-mask centroid, ties by ID, -1 no source",
    area_denominator="all tissue pixels", cell_count_rule="centroid in the same mask",
    confirmed_disjoint=sorted([list(v) for v in CONFIRMED_DISJOINT]), min_core_cells=int(MIN_SPOT_CELLS_AREA),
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
# 在临时对象上准备本轮结果。只改列和字典的顶层键，不复制 X、layers、原始表达矩阵或邻接图。
new_obs4a = source4a.obs.copy(deep=False)
for col in removed_obs4a:
    del new_obs4a[col]
new_obs4a["sa_core_uid"] = keys["core_uid"]
new_obs4a["sa_partition"] = pd.Categorical.from_codes(part_all, categories=part_info.partition_id.tolist())
new_obs4a["sa_ix"], new_obs4a["sa_iy"] = ix_all, iy_all
new_obs4a["sa_in_tissue"] = inside_all
new_uns4a = {key: value for key, value in source4a.uns.items() if key not in removed_uns4a}
new_uns4a["spatial_grid"] = base_grid

(OUT_GRID_A / "manifest.json").write_text(manifest_a, encoding="utf-8")
# AnnData 写文件时可能自动把重复的字符串转成分类。隔离这些表，避免改变输入对象的列类型。
draft4a = _shallow_copy4a(source4a)
try:
    draft4a.obs = new_obs4a.copy(deep=False)
    draft4a.uns = new_uns4a
    draft4a.var = source4a.var.copy(deep=False)
    if source4a.raw is not None:
        draft4a.raw = ad.AnnData(X=source4a.raw.X, obs=pd.DataFrame(index=source4a.obs_names),
                                 var=source4a.raw.var.copy(deep=False), varm=dict(source4a.raw.varm))
    with TemporaryDirectory(dir=OUT_GRID_A) as tmp:
        tmp_file = Path(tmp) / GRID_FILE_A.name
        if hasattr(getattr(ad, "settings", None), "allow_write_nullable_strings"):
            with ad.settings.override(allow_write_nullable_strings=True):
                draft4a.write_h5ad(tmp_file, compression="gzip")
        else:
            draft4a.write_h5ad(tmp_file, compression="gzip")
        tmp_file.replace(GRID_FILE_A)  # ① 每次运行的独立历史文件

        # ② 在项目根目录生成独立副本。只压缩一次，不复制到内存，不依赖链接。
        # 临时文件与目标同盘。复制失败时保留上一版固定文件、索引和内存对象。
        with TemporaryDirectory(dir=GRID_FILE_A_LATEST.parent) as tmp_root4a:
            new_latest4a = Path(tmp_root4a) / GRID_FILE_A_LATEST.name
            shutil.copyfile(GRID_FILE_A, new_latest4a)
            if new_latest4a.stat().st_size != GRID_FILE_A.stat().st_size:
                raise OSError("4A 副本大小与历史文件不一致，未替换项目根目录的存档")
            new_latest4a.replace(GRID_FILE_A_LATEST)

        # ③ 保留旧目录索引供其他脚本查表。更新失败不影响两份完整 H5AD。
        try:
            latest4a = Path(tmp) / "latest_4A.txt"
            latest4a.write_text(OUT_GRID_A.name, encoding="utf-8")
            latest4a.replace(OUT_M4 / "latest_4A.txt")
        except OSError as exc:
            warnings.warn(f"底图已保存，最近运行索引更新失败。请用本次目录查看。{exc}")
    # 内存输入保持原对象身份。文件输入仅在本轮成功后替换当前 adata_sp。
    source4a.obs = new_obs4a
    source4a.uns = new_uns4a
    adata_sp = source4a
    obs = adata_sp.obs
finally:
    del draft4a, new_obs4a, new_uns4a

print("4A 已完成", geometry_id)
print("本次历史存档", GRID_FILE_A.resolve())
print("下游固定读取", GRID_FILE_A_LATEST.resolve())
if removed_obs4a or removed_uns4a:
    print("已移除旧网格衍生列", removed_obs4a, "已移除旧结果", removed_uns4a)
print("当前 adata_sp 可直接接 4B 或 5A。重建后请从所需下游模块的首段重新运行。")


# %% 4A.8  只读查看｜重启后运行 4A.0 和本段即可，不重建、不覆盖 adata_sp
from pathlib import Path
import json
import pandas as pd

# 默认查看项目根目录的固定副本。若要查历史，填入对应的 base_* 文件夹路径。
VIEW_DIR_4A = None
if VIEW_DIR_4A is None and GRID_FILE_A_LATEST.is_file():
    # 不读取表达矩阵或像素地图。即使仅保留根目录副本，仍能查看两张表并恢复分析。
    import h5py
    try:
        from anndata.io import read_elem as read_elem4a
    except ImportError:
        from anndata.experimental import read_elem as read_elem4a

    view_h5ad4a = GRID_FILE_A_LATEST.resolve()
    with h5py.File(view_h5ad4a, "r") as file4a:
        group4a = file4a["uns/spatial_grid"]
        view_params4a = json.loads(read_elem4a(group4a["manifest_json"]))
        if view_params4a["stage"] != "4A" or view_params4a["grid_id"] != read_elem4a(group4a["grid_id"]):
            raise ValueError("固定存档的 4A 阶段或网格编号不符，请核对文件")
        view_core4a = read_elem4a(group4a["core_area"]).reset_index(drop=True)
        view_part4a = read_elem4a(group4a["partition_area"]).reset_index(drop=True)
    view_dir4a = (OUT_M4 / view_params4a.get("archive_subdir", Path(view_params4a["output_dir"]).name)).resolve()
else:
    # 显式选择历史目录，或兼容尚未生成固定副本的旧项目。
    if VIEW_DIR_4A is not None:
        view_dir4a = Path(VIEW_DIR_4A).expanduser()
    elif ("GRID_FILE_A" in globals() and Path(GRID_FILE_A).is_file()
          and Path(GRID_FILE_A).resolve().parent.parent == OUT_M4.resolve()):
        view_dir4a = Path(GRID_FILE_A).parent
    else:
        index4a = OUT_M4 / "latest_4A.txt"
        if not index4a.is_file():
            raise FileNotFoundError("未找到最近运行的索引。请设置 VIEW_DIR_4A，或先执行 4A.0–4A.7。")
        view_dir4a = OUT_M4 / index4a.read_text(encoding="utf-8").strip()

    # 此处只读 JSON 和两张小表。使用独立变量，查看旧批次不会改写当前分析结果。
    view_dir4a = view_dir4a.resolve()
    view_h5ad4a = view_dir4a / "tumor_spatial_grid_base.h5ad"
    view_params4a = json.loads((view_dir4a / "manifest.json").read_text(encoding="utf-8"))
    view_core4a = pd.read_csv(view_dir4a / "core_area.csv", dtype=str, keep_default_na=False)
    view_part4a = pd.read_csv(view_dir4a / "partition_area.csv", dtype=str, keep_default_na=False)
    # 保留芯号等标识符的前导零，数值列恢复为数值型。未确认无重叠的 core 合并结果为缺失值。
    for table4a in (view_core4a, view_part4a):
        for col4a in table4a.columns:
            if col4a.startswith(("n_", "sum_")) or col4a in ("nx", "ny", "x0_um", "y0_um", "tissue_mm2", "density_cells_mm2"):
                table4a[col4a] = pd.to_numeric(table4a[col4a].replace("NA", pd.NA), errors="raise")
    view_core4a["core_qc_pass"] = view_core4a["core_qc_pass"].map({"True": True, "False": False})

print("已保存的运行", view_params4a["grid_id"], "组织来源", view_params4a["mask_source"])
print("实际输入", view_params4a.get("input_h5ad") or
      ("内存 adata_sp" if view_params4a.get("input_source") == "memory" else "旧版未记录"))
print("历史目录", view_dir4a, "" if view_dir4a.is_dir() else "（该目录未随副本迁移）")
print("对象", view_h5ad4a, "" if view_h5ad4a.is_file() else "（未找到 H5AD，仅查看表格）")
if view_dir4a.is_dir():
    print("表格  core_area.csv · partition_area.csv · partition_index.csv    参数  manifest.json    网格  maps/")
# 显示保存时的实参。即使 4A.0 改过，仍能直接核对这一批底图的参数。
for label4a, key4a in [
    ("CORE_KEY", "core_key"), ("TMA_KEY", "tma_key"), ("MASK_DIR", "mask_directory"),
    ("GRID_UM", "grid_um"), ("TISSUE_SUPPORT_UM", "tissue_support_um"),
    ("MIN_SPOT_CELLS_AREA", "min_core_cells"), ("MAX_GRID_PIXELS", "max_grid_pixels"),
    ("CONFIRMED_DISJOINT", "confirmed_disjoint"), ("pixel_mm2", "pixel_mm2"),
]:
    value4a = view_params4a.get(key4a, "旧版未记录")
    print(f"{label4a:<22} {value4a if value4a != '' else None}")
print(f"细胞 {view_params4a['n_input']:,}    core {len(view_core4a)}    分区 {len(view_part4a)}")
print(view_core4a[["core_id", "coverage_status", "tissue_mm2", "n_cells",
                   "density_cells_mm2", "core_qc_pass"]].head(8).to_string(index=False))
# 确定需要恢复这次结果时，再手动执行以下两行，随后进入 4B 或 5A。
# import anndata as ad
# adata_sp = ad.read_h5ad(view_h5ad4a)
