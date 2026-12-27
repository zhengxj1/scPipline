# %% 5A.0  输入、输出和分割参数｜计算运行 5A.0–5A.7，只查结果运行 5A.0 和 5A.8
from pathlib import Path

# ① 输入。优先使用当前完整 adata_sp。若重启，则读取项目根目录的通用存档。
OUT = Path(globals().get("OUT", ".")).expanduser()  # 或填 Path(r"D:/Xenium")
MAIN_H5AD = OUT / "adata_sp.h5ad"
INPUT_H5AD = None         # 填 MAIN_H5AD 强制读盘，或指定任意完整 4A / 4B / 后续 H5AD

# ② 输出。每轮另存完整历史目录，成功后更新通用存档。原 4A、4B 历史及固定副本均保留。
OUT_M5 = OUT / "04_Spatial_regions"
SEGMENTATION_FILE_LATEST = MAIN_H5AD  # 按项目习惯，根目录不再多放一个带小节号的 H5AD
UPDATE_MAIN_5A = True                 # False 仅存历史并更新内存，保留原通用存档

# ③ 上皮与参考细胞。全程不依赖 NICHES、sa_niche 或色表。
EPITHELIAL_KEY = "leiden2_l1"     # 如用 celltype，请同时核对下方标签
EPITHELIAL_TYPE = "EPITHELIAL"    # 忽略大小写、首尾空白
REFERENCE_MASK_COL = "auto"       # "auto" 沿用已有布尔参考列，None 强制重算 DBSCAN，也可指定列名
# auto 优先使用 distance_to_EPITHELIAL_k3_mean_dbscan_um_reference_mask，其次 tumor_cluster_reference。
# 两列均无才运行 DBSCAN。绝不自动把上次 5A 产生的 sa_tumor_reference 当成本次输入。
DBSCAN_EPS_UM = 30.0
DBSCAN_MIN_SAMPLES = 4
MIN_CLUSTER_CELLS = 15            # DBSCAN 每簇下限。采用任一参考来源时也要求分区参考总数达到该值

# ④ 分割。沿用 4A 的步长、组织掩膜及像素原点。四邻接独立标记癌巢和间质。
TUMOR_RADIUS_UM = 10.0
TUMOR_CLOSE_UM = 0.0
FILL_TUMOR_HOLES = False
MIN_TUMOR_PIXELS = 10             # 整个分区的候选癌巢总像素下限，不用于逐巢过滤

# ⑤ 快速查看。仅读取元数据、分区质控和连通区索引，不加载表达矩阵。
VIEW_H5AD_5A = None               # None 读取最新 5A，或填写某轮历史 H5AD 的路径
VIEW_ROWS_5A = 8                  # 每张表预览行数

print("输入", INPUT_H5AD if INPUT_H5AD is not None else
      ("内存 adata_sp" if globals().get("adata_sp") is not None else MAIN_H5AD))
print("历史目录", OUT_M5.absolute(), "  通用文件", SEGMENTATION_FILE_LATEST.absolute(),
      "5A.7 成功后更新" if UPDATE_MAIN_5A else "保持原样")
print("上皮列及标签", EPITHELIAL_KEY, EPITHELIAL_TYPE, "  参考列设置", REFERENCE_MASK_COL)
print("DBSCAN 半径 µm", DBSCAN_EPS_UM, "  最少邻域细胞数", DBSCAN_MIN_SAMPLES, "  最小簇", MIN_CLUSTER_CELLS)
print("扩张 / 闭合 µm", TUMOR_RADIUS_UM, TUMOR_CLOSE_UM, "  填孔", FILL_TUMOR_HOLES, "  最少像素", MIN_TUMOR_PIXELS)


# %% 5A.1  只取 4A 的几何、组织掩膜、质心索引和分区。已经做完 4B 也可以从这里开始
"""单独运行本节时，准备完整的 4A 对象和一列上皮身份。计算不需要 Niche 或色表。"""
from hashlib import sha256
from pathlib import Path
from io import BytesIO
from tempfile import TemporaryDirectory
from importlib import metadata
from uuid import uuid4
import json
import platform
import warnings

import numpy as np
import pandas as pd
import anndata as ad
from scipy import ndimage as ndi
from sklearn.cluster import DBSCAN

# 保存前不修改 adata_sp。可以从含旧分割、旧距离或其他下游结果的完整对象重跑。
from copy import copy as _copy5a
import shutil

input_path5a = None
if INPUT_H5AD is None and globals().get("adata_sp") is not None:
    source5a = adata_sp
else:
    input_path5a = MAIN_H5AD if INPUT_H5AD is None else Path(INPUT_H5AD).expanduser()
    if INPUT_H5AD is None and not input_path5a.is_file():
        # 兼容仅保留分节文件的项目。已有通用存档时，绝不静默切换到旧网格。
        input_path5a = next((p for p in (OUT / "adata_sp_4B.h5ad", OUT / "adata_sp_4A.h5ad")
                             if p.is_file()), MAIN_H5AD)
    if not input_path5a.is_file():
        raise FileNotFoundError(f"未找到 {input_path5a}，请在 5A.0 核对 OUT、INPUT_H5AD 或准备内存 adata_sp")
    print("读取完整对象", input_path5a.resolve())
    source5a = ad.read_h5ad(input_path5a)

if source5a.uns.get("spatial_grid", {}).get("stage") not in ("4A", "4B"):
    raise ValueError("缺少 4A 底图，请读取含同一底图的完整 4A、4B 或后续对象")
if source5a.is_view or source5a.isbacked:
    raise ValueError("5A 需要完整的内存对象，请在 5A.0 指定完整 H5AD")
obs = source5a.obs.copy(deep=False)
N = source5a.n_obs
sg4 = source5a.uns["spatial_grid"]
need5a = {"sa_ix", "sa_iy", "sa_core_uid", "sa_partition", "sa_in_tissue"}
if not need5a.issubset(obs) or "spatial_um" not in source5a.obsm:
    raise KeyError(f"请核对 4A 的 obsm['spatial_um'] 及缺失列 {sorted(need5a.difference(obs))}")
if (not pd.api.types.is_bool_dtype(obs["sa_in_tissue"]) or obs["sa_in_tissue"].isna().any()
        or any(not pd.api.types.is_integer_dtype(obs[k]) or obs[k].isna().any() for k in ("sa_ix", "sa_iy"))):
    raise ValueError("4A 的 sa_in_tissue 必须为布尔列，sa_ix、sa_iy 必须是无缺失的整数索引")
grid_id4 = str(sg4["grid_id"])
grid_um = float(sg4["grid_um"])
pixel_mm2 = float(sg4["pixel_mm2"])
part4 = sg4["partition_area"].reset_index(drop=True).copy()
core4 = sg4["core_area"].reset_index(drop=True).copy()
if (not obs.index.is_unique or N != part4.n_input.sum()
        or not part4.partition_id.is_unique or not core4.core_uid.is_unique):
    raise ValueError("请用第四部分的完整内存对象，不要先筛选细胞")

grid_config = json.loads(sg4["manifest_json"])
if (not N or obs.index.hasnans or not np.isfinite(grid_um) or grid_um <= 0
        or pixel_mm2 != grid_um**2 / 1e6 or grid_id4 != grid_config["geometry_id"]
        or grid_id4 != grid_config["grid_id"] or grid_um != grid_config["grid_um"] or set(part4.core_uid) != set(core4.core_uid)):
    raise ValueError("底图版本、芯号或像素面积不一致")
xy = np.array(source5a.obsm["spatial_um"], dtype=float, copy=True)
ix_all = obs["sa_ix"].to_numpy(dtype=np.int64, copy=True)
iy_all = obs["sa_iy"].to_numpy(dtype=np.int64, copy=True)
inside = obs["sa_in_tissue"].to_numpy(dtype=bool, copy=True)
part_rows = obs.groupby("sa_partition", observed=True, sort=False).indices
if (set(part_rows) != set(part4.partition_id) or set(part_rows) != set(sg4["maps_npz"])
        or xy.shape != (N, 2) or not np.isfinite(xy).all() or obs.sa_partition.isna().any()):
    raise ValueError("空间坐标或分区集合已改变")
# 一次核对原始芯号、平台、样本、FOV。每个分区内还要核对 ID 与精确微米坐标。
part_index = pd.Index(part4.partition_id).get_indexer(obs.sa_partition)
for field, src in [("core_uid", "sa_core_uid"), ("core_id", grid_config["core_key"]),
                   ("tech_std", "tech_std"), ("sample_std", "sample_std"),
                   ("spatial_group", "spatial_group"), ("partition", "spatial_partition"),
                   ("tma_id", grid_config["tma_key"])]:
    if src and not np.array_equal(obs[src].astype("string").str.strip().to_numpy(), part4[field].to_numpy()[part_index]):
        raise ValueError(f"当前 {src} 与 4A 存档不符，请先核对空间身份")
print("网格版本", grid_id4, "步长 µm", grid_um, "单像素 mm²", pixel_mm2)
print("core", len(core4), "分区", len(part4), "组织内细胞", int(inside.sum()), "组织外", int((~inside).sum()))


# %% 5A.2  定义上皮参考细胞。优先沿用已有布尔参考列，否则在每一空间分区内运行 DBSCAN
# 原稿以聚集的上皮细胞作为癌巢代理。正式病理解释需结合已验证的恶性标记或组织图像。
if not isinstance(EPITHELIAL_TYPE, str) or not EPITHELIAL_TYPE.strip():
    raise ValueError("请在 5A.0 指定非空的 EPITHELIAL_TYPE")
settings_ep5a = (EPITHELIAL_KEY, EPITHELIAL_TYPE, REFERENCE_MASK_COL,
                 DBSCAN_EPS_UM, DBSCAN_MIN_SAMPLES, MIN_CLUSTER_CELLS)
if EPITHELIAL_KEY not in obs:
    raise KeyError("请将 EPITHELIAL_KEY 设为当前上皮注释列，如 leiden2_l1 或 celltype")
epi = obs[EPITHELIAL_KEY].astype("string").str.strip().str.upper().eq(
    EPITHELIAL_TYPE.strip().upper()).fillna(False).to_numpy(dtype=bool, copy=True)
ref_col = REFERENCE_MASK_COL
if ref_col == "auto":
    ref_col = next((k for k in ["distance_to_EPITHELIAL_k3_mean_dbscan_um_reference_mask",
                                  "tumor_cluster_reference"] if k in obs), None)
if ref_col is not None:
    if ref_col not in obs or not pd.api.types.is_bool_dtype(obs[ref_col]):
        raise TypeError(f"{ref_col} 必须为已存在的布尔上皮参考列，不应直接转换字符串")
    existing_ref = obs[ref_col].fillna(False).to_numpy(dtype=bool, copy=True)
    if np.any(existing_ref & ~epi):
        raise ValueError("已有参考列包含非指定上皮的细胞。请核对参考列和 EPITHELIAL_KEY")
    print("已跳过 DBSCAN。若要使用新的聚类参数，请在 5A.0 设 REFERENCE_MASK_COL = None。")
    print("沿用参考列", ref_col, "缺失按原稿记为 False", int(obs[ref_col].isna().sum()))
else:
    print("使用本分区内的上皮 DBSCAN。参数", DBSCAN_EPS_UM, DBSCAN_MIN_SAMPLES, MIN_CLUSTER_CELLS)
if not epi.any():
    warnings.warn("未匹配到任何上皮标签，请核对注释列与标签。本轮将保留未判定组织")
if not all(isinstance(v, (int, np.integer)) for v in (DBSCAN_MIN_SAMPLES, MIN_CLUSTER_CELLS)):
    raise ValueError("DBSCAN 最少细胞数和最小簇大小应为正整数")
if not np.isfinite(DBSCAN_EPS_UM) or DBSCAN_EPS_UM <= 0 or min(DBSCAN_MIN_SAMPLES, MIN_CLUSTER_CELLS) < 1:
    raise ValueError("请核查 DBSCAN 参数")


# %% 5A.3  原始质心分区内检索，保留原有 DBSCAN、簇大小过滤及参考列优先级
# 本节用原始行序，独立处理每个 sa_partition。复用已有参考时不额外聚类。
reference = np.zeros(N, dtype=bool)
reference_rows = []
for row in part4.itertuples(index=False):
    pid = row.partition_id
    ids = part_rows[pid]
    if (len(ids) != row.n_input or inside[ids].sum() != row.n_cells
            or not obs["sa_core_uid"].iloc[ids].eq(row.core_uid).all()
            or not obs["spatial_group"].iloc[ids].astype("string").str.strip().eq(row.spatial_group).all()):
        raise ValueError(f"{pid} 芯号、分区或细胞计数与第四部分不符")
    eids = ids[inside[ids] & epi[ids]]
    n_clusters = np.nan
    if ref_col is not None:
        reference[eids] = existing_ref[eids]
    else:
        n_clusters = 0
        if len(eids) >= DBSCAN_MIN_SAMPLES:
            pred = DBSCAN(eps=DBSCAN_EPS_UM, min_samples=DBSCAN_MIN_SAMPLES,
                          algorithm="kd_tree", n_jobs=1).fit_predict(xy[eids])
            good = np.flatnonzero(np.bincount(pred[pred >= 0]) >= MIN_CLUSTER_CELLS)
            reference[eids] = np.isin(pred, good)
            n_clusters = len(good)
    reference_rows.append(dict(partition_id=pid, n_epi_raw=len(eids), n_epi_kept=int(reference[eids].sum()),
        n_dbscan_clusters=n_clusters, reference_source=ref_col or "DBSCAN"))
reference_qc = pd.DataFrame(reference_rows)
reference_qc["n_epi_excluded"] = reference_qc.n_epi_raw - reference_qc.n_epi_kept
print(reference_qc.to_string(index=False, max_rows=25))


# %% 5A.4  只在 4A 的既有网格内操作。默认核半径 10 µm，四连通分区
settings_mask5a = (TUMOR_RADIUS_UM, TUMOR_CLOSE_UM, FILL_TUMOR_HOLES, MIN_TUMOR_PIXELS)
if not isinstance(FILL_TUMOR_HOLES, (bool, np.bool_)):
    raise TypeError("FILL_TUMOR_HOLES 必须为 True 或 False")
if (not isinstance(MIN_TUMOR_PIXELS, (int, np.integer)) or not np.isfinite([TUMOR_RADIUS_UM, TUMOR_CLOSE_UM]).all()
        or min(TUMOR_RADIUS_UM, TUMOR_CLOSE_UM) < 0 or MIN_TUMOR_PIXELS < 1):
    raise ValueError("请核查癌巢扩张、闭合半径和最小像素数")
# 欧氏圆盘扩张对应原稿的 EDT 半径阈值。步长只从 sg4 读取。
discs = []
for radius in [TUMOR_RADIUS_UM, TUMOR_CLOSE_UM]:
    half = int(np.ceil(radius / grid_um))
    dy, dx = np.mgrid[-half:half + 1, -half:half + 1]
    discs.append((dx**2 + dy**2) * grid_um**2 <= radius**2 + 1e-10)
connect4 = ndi.generate_binary_structure(2, 1)  # 与原稿 ndi.label 的默认四邻接一致
comp_names = ["nest_proxy", "stroma_proxy", "unresolved"]


# %% 5A.5  分割及连通区编号。每轮独立存档，复用同一个 grid_id
segmentation_id = uuid4().hex
# 组织外编码 0，癌巢 1，间质 2，未判定 3。region_id=0 表示没有可报告的连通区域。
comp_all = np.zeros(N, dtype=np.int8)
region_all = np.zeros(N, dtype=np.int32)
maps5a, mask_rows = {}, []
region_frames = []
for row in part4.itertuples(index=False):
    pid = row.partition_id
    ids = part_rows[pid]
    ix, iy = ix_all[ids], iy_all[ids]
    # 按 4A 的 ID 排序约定校验，允许同一批细胞在新对象中的行序不同。
    sorted_ids = ids[np.argsort(obs.index[ids].to_numpy(dtype=str), kind="stable")]
    digest = sha256("\0".join(obs.index[sorted_ids].to_numpy(dtype=str)).encode("utf-8"))
    digest.update(np.ascontiguousarray(xy[sorted_ids], dtype="<f8").tobytes())
    with np.load(BytesIO(sg4["maps_npz"][pid].tobytes()), allow_pickle=False) as m:
        if (m["grid_id"].item() != grid_id4 or m["partition_id"].item() != pid
                or m["core_uid"].item() != row.core_uid or m["grid_um"].item() != grid_um
                or m["xy_id_sha256"].item() != digest.hexdigest()
                or not np.array_equal(m["cell_ij"], np.column_stack([ix_all[sorted_ids], iy_all[sorted_ids]]))):
            raise ValueError(f"{pid} 底图版本、细胞 ID、精确坐标或落格索引已改变，请核对 4A")
        tissue, origin = m["tissue"], m["origin_xy_um"]
    if (tissue.shape != (row.ny, row.nx) or int(tissue.sum()) != row.n_pixels
            or not np.array_equal(origin, [row.x0_um, row.y0_um])
            or not np.array_equal(np.floor((xy[ids] - origin) / grid_um), np.column_stack([ix, iy]))
            or np.any((ix < 0) | (iy < 0) | (ix >= row.nx) | (iy >= row.ny))
            or not np.array_equal(tissue[iy, ix], inside[ids])):
        raise ValueError(f"{pid} 组织掩膜、质心或像素计数与 4A 不一致")

    # A. 仅参考细胞参与癌巢识别。稍后计算密度时使用区域内的所有有效细胞。
    ref = reference[ids]
    tumor = np.zeros_like(tissue, dtype=bool)
    status = "ok"
    if not tissue.any():
        status = "empty_tissue"
    elif ref.sum() < MIN_CLUSTER_CELLS:
        status = "no_qualified_tumor_cluster"
    else:
        tumor[iy[ref], ix[ref]] = True
        tumor = ndi.binary_dilation(tumor, structure=discs[0])
        if TUMOR_CLOSE_UM > 0:
            tumor = ndi.binary_closing(tumor, structure=discs[1])
        if FILL_TUMOR_HOLES:
            tumor = ndi.binary_fill_holes(tumor)
        tumor &= tissue
        if tumor.sum() < MIN_TUMOR_PIXELS:
            status = "tumor_mask_too_small"

    # B. 未达判定要求的分区保留完整组织。不能将其自动补为间质。
    comp = np.zeros_like(tissue, dtype=np.int8)
    if status == "ok":
        comp[tumor] = 1
        comp[tissue & ~tumor] = 2
    else:
        comp[tissue] = 3
    comp_all[ids] = comp[iy, ix]
    if not np.array_equal(comp > 0, tissue):
        raise ValueError(f"{pid} 分割没有覆盖所有组织像素")

    # C. 在本分区分别标记两种连通区域。图上相邻的 DBSCAN 簇可能合并，单簇也可能分成多个巢。
    regions, n_nests = ndi.label(comp == 1, structure=connect4)
    stroma_id, n_stroma = ndi.label(comp == 2, structure=connect4)
    regions[stroma_id > 0] = stroma_id[stroma_id > 0] + n_nests
    del stroma_id
    region_all[ids] = regions[iy, ix]
    n_regions = n_nests + n_stroma
    # ID 在分区内唯一。跨分区合并时使用 region_uid，不跨越局部 FOV 连接区域。
    region_ids = np.arange(1, n_regions + 1)
    uids = [f"{pid}_R{j:06d}" for j in region_ids]
    n_pixels = np.bincount(regions.ravel(), minlength=n_regions + 1)[1:]
    n_cells = np.bincount(region_all[ids], minlength=n_regions + 1)[1:]
    fragment = pd.DataFrame(dict(partition_id=pid, region_id=region_ids, region_uid=np.asarray(uids, dtype=str),
        compartment=np.where(region_ids <= n_nests, comp_names[0], comp_names[1]),
        n_pixels=n_pixels, n_cells=n_cells))
    region_frames.append(fragment)
    mask_rows.append(dict(partition_id=pid, status=status, n_nest_pixels=int((comp == 1).sum()),
        n_stroma_pixels=int((comp == 2).sum()), n_unresolved_pixels=int((comp == 3).sum()),
        n_nests=n_nests, n_stroma_regions=n_stroma, map_file5=f"maps/{pid}.npz"))


    # D. 分割层仅保存区域栅格和参考细胞身份。检查点已携带 4A 原图，不再复制组织。
    with BytesIO() as buf:
        np.savez_compressed(buf, grid_id=grid_id4, run_id=segmentation_id, partition_id=pid, core_uid=row.core_uid,
            origin_xy_um=origin, grid_um=grid_um, compartment=comp, region_id=regions,
            xy_id_sha256=digest.hexdigest(), epithelial_sorted=epi[sorted_ids],
            reference_sorted=reference[sorted_ids], compartment_labels=np.asarray(["outside", *comp_names]))
        raw = buf.getvalue()
    maps5a[pid] = np.frombuffer(raw, dtype=np.uint8)
    del tissue, comp, tumor, regions, raw


# %% 5A.6  审核分区和区域编号。按质心落点回写，未判定组织不生成虚假连通区
meta_cols = ["core_uid", "tech_std", "tma_id", "core_id", "sample_std", "patient_id", "group"]
part_cols = ["partition_id", "spatial_group", "partition", *meta_cols]
partition_qc = part4[part_cols + ["n_input", "n_cells", "n_outside", "n_pixels", "tissue_mm2"]].merge(
    reference_qc, on="partition_id", validate="one_to_one").merge(
    pd.DataFrame(mask_rows), on="partition_id", validate="one_to_one")
print(partition_qc[["partition_id", "core_uid", "status", "n_epi_kept", "n_nests", "n_stroma_regions",
                    "n_nest_pixels", "n_stroma_pixels", "n_unresolved_pixels"]].to_string(index=False, max_rows=30))

region_index = pd.concat(region_frames, ignore_index=True)
if (not np.array_equal(comp_all > 0, inside)
        or not np.array_equal(partition_qc[["n_nest_pixels", "n_stroma_pixels", "n_unresolved_pixels"]].sum(axis=1),
                              partition_qc.n_pixels)):
    raise ValueError("组织掩膜与分割不守恒")
n_each = (partition_qc.n_nests + partition_qc.n_stroma_regions).to_numpy(dtype=np.int64)
offsets = np.cumsum(n_each) - n_each
region_row = np.full(N, -1, dtype=np.int64)
assigned_region = region_all > 0
region_row[assigned_region] = offsets[part_index[assigned_region]] + region_all[assigned_region] - 1
if not np.array_equal(assigned_region, np.isin(comp_all, [1, 2])):
    raise ValueError("区域编号与癌巢间质掩膜不符")
if not np.array_equal(np.bincount(region_row[assigned_region], minlength=len(region_index)), region_index.n_cells):
    raise ValueError("实例表行序与细胞区域编号不符")

if not np.array_equal(
    region_index.groupby("partition_id", observed=True).n_pixels.sum().reindex(partition_qc.partition_id, fill_value=0),
    partition_qc.n_nest_pixels + partition_qc.n_stroma_pixels,
):
    raise ValueError("连通区总面积与已判定组织不符")
# 先写入工作表 obs。成功保存后才将以下四列同步到 adata_sp.obs。
obs["sa_tumor_reference"] = reference
obs["sa_compartment"] = pd.Categorical.from_codes(comp_all - 1, categories=comp_names)
obs["sa_region_id"] = region_all  # 0 只表示没有有效区域编号，不能将其当作一个癌巢或间质
obs["sa_region_uid"] = pd.Categorical.from_codes(region_row, categories=region_index.region_uid.tolist())

print("参考细胞", int(reference.sum()), "独立癌巢", int(partition_qc.n_nests.sum()),
      "间质区域", int(partition_qc.n_stroma_regions.sum()), "未判定像素", int(partition_qc.n_unresolved_pixels.sum()))


# %% 5A.6a  只标记需要更新的旧结果。5A.7 保存成功后才提交到内存
# 新分割具有独立的 run_id。5B、6A、6B 和后续整合表不能再引用旧版区域或边界。
# 4A、4B、原始注释、用户参考列、*_original 和其他用户字段全部保留。
replace_obs5a = ["sa_tumor_reference", "sa_compartment", "sa_region_id", "sa_region_uid"]
derived_obs5a = ["sa_in_distance_scope"]
if "spatial_signed_distance" in source5a.uns or "spatial_distance" in source5a.uns:
    derived_obs5a.append("tumor_signed_boundary_um")
if "spatial_distance" in source5a.uns or "sa_in_distance_scope" in source5a.obs:
    derived_obs5a.append("tumor_boundary_band")
derived_uns5a = [
    "spatial_regions", "spatial_signed_distance", "spatial_distance",
    "spatial_nn", "spatial_nn_regions", "spatial_caf_t",
    *[f"{k}_colors" for k in replace_obs5a + derived_obs5a],
]
removed_obs5a = [k for k in derived_obs5a if k in source5a.obs]
removed_uns5a = [k for k in derived_uns5a if k in source5a.uns]
if set([EPITHELIAL_KEY, ref_col]).intersection(removed_obs5a):
    raise ValueError("上皮或参考输入使用了依赖旧分割的列，请选择原始注释列")
print("将更新的分割列", replace_obs5a)
print("保存后清除的旧分析列", removed_obs5a, "旧结果", removed_uns5a)


# %% 5A.7  保存本轮独立存档，覆盖根目录 adata_sp.h5ad，最后更新内存对象
# 分节运行时防止中途改动了坐标、参考身份或参数，却将旧掩膜保存成新结果。
if (input_path5a is None and globals().get("adata_sp") is not source5a
        or source5a.uns.get("spatial_grid") is not sg4 or str(sg4["grid_id"]) != grid_id4
        or not obs.index.equals(source5a.obs_names) or not np.array_equal(xy, source5a.obsm["spatial_um"])
        or not np.array_equal(inside, source5a.obs["sa_in_tissue"].to_numpy())
        or not np.array_equal(ix_all, source5a.obs["sa_ix"].to_numpy())
        or not np.array_equal(iy_all, source5a.obs["sa_iy"].to_numpy())
        or not np.array_equal(part_index, pd.Index(part4.partition_id).get_indexer(source5a.obs["sa_partition"]))
        or settings_ep5a != (EPITHELIAL_KEY, EPITHELIAL_TYPE, REFERENCE_MASK_COL,
                             DBSCAN_EPS_UM, DBSCAN_MIN_SAMPLES, MIN_CLUSTER_CELLS)
        or settings_mask5a != (TUMOR_RADIUS_UM, TUMOR_CLOSE_UM, FILL_TUMOR_HOLES, MIN_TUMOR_PIXELS)):
    raise ValueError("输入或参数在运行期间发生变化，请从 5A.0 重新执行")
check_epi5a = source5a.obs[EPITHELIAL_KEY].astype("string").str.strip().str.upper().eq(
    EPITHELIAL_TYPE.strip().upper()).fillna(False).to_numpy(bool)
if not np.array_equal(check_epi5a, epi) or (ref_col is not None and (
        not pd.api.types.is_bool_dtype(source5a.obs[ref_col]) or
        not np.array_equal(source5a.obs[ref_col].fillna(False).to_numpy(bool), existing_ref))):
    raise ValueError("上皮身份或参考列已改变，请从 5A.0 重新执行")
# 单独再次执行保存段时仍保留上轮文件，分割编号不变。修改任何分析参数后请重跑 5A.0–5A.7。
OUT_SEGMENTATION = OUT_M5 / f"segmentation_{segmentation_id[:8]}"
if OUT_SEGMENTATION.exists():
    OUT_SEGMENTATION = OUT_M5 / f"segmentation_{segmentation_id[:8]}_{uuid4().hex[:8]}"
MAP_DIR5A = OUT_SEGMENTATION / "maps"
SEGMENTATION_FILE = OUT_SEGMENTATION / "tumor_spatial_segmentation.h5ad"
manifest5a = dict(stage="5A", run_id=segmentation_id, grid_id=grid_id4, grid_um=grid_um, pixel_mm2=pixel_mm2,
    input_5a="memory" if input_path5a is None else str(input_path5a.resolve()),
    input_stage=sg4["stage"], input_grid_run_id=sg4.get("run_id", ""),
    output_5a=str(OUT_SEGMENTATION.resolve()), archive_subdir=OUT_SEGMENTATION.name,
    latest_filename=SEGMENTATION_FILE_LATEST.name, update_main_5a=bool(UPDATE_MAIN_5A),
    previous_segmentation_id=source5a.uns.get("spatial_segmentation", {}).get("run_id", ""),
    removed_obs_5a=removed_obs5a, removed_uns_5a=removed_uns5a, reference_mask_setting=REFERENCE_MASK_COL,
    epithelial_key=EPITHELIAL_KEY, epithelial_type=EPITHELIAL_TYPE, reference_source=ref_col or "DBSCAN",
    dbscan_eps_um=float(DBSCAN_EPS_UM), dbscan_min_samples=int(DBSCAN_MIN_SAMPLES), min_cluster_cells=int(MIN_CLUSTER_CELLS),
    tumor_radius_um=float(TUMOR_RADIUS_UM), tumor_close_um=float(TUMOR_CLOSE_UM), fill_tumor_holes=bool(FILL_TUMOR_HOLES),
    minimum_pixels_per_partition=int(MIN_TUMOR_PIXELS), connectivity=4, reference_column=ref_col or "",
    compartment_labels=["outside", *comp_names], n_reference=int(reference.sum()), n_in_tissue=int(inside.sum()),
    method="Epithelial aggregation proxy. Unresolved tissue remains separate. No distance analysis.",
    versions={"python": platform.python_version(), **{p: metadata.version(p) for p in
             ["anndata", "numpy", "pandas", "scipy", "scikit-learn", "h5py"]}})

manifest_json5a = json.dumps(manifest5a, ensure_ascii=False, indent=2)
seg5 = dict(stage="5A", run_id=segmentation_id, grid_id=grid_id4,
            manifest_json=manifest_json5a, maps_npz=maps5a)
for name, table in {"partition_qc": partition_qc, "region_index": region_index}.items():
    frame = table.copy()
    frame.index = frame.index.astype(str)
    for col in frame.select_dtypes(include=["object", "string"]).columns:
        frame[col] = pd.Categorical(frame[col])
    seg5[name] = frame
# 只改顶层键和整列。原始表达矩阵、layers、邻接图、4A/4B 网格无需复制到另一份内存。
new_obs5a = source5a.obs.copy(deep=False)
for key5a in removed_obs5a:
    del new_obs5a[key5a]
for key5a in replace_obs5a:
    new_obs5a[key5a] = obs[key5a]
new_uns5a = {k: v for k, v in source5a.uns.items() if k not in removed_uns5a}
new_uns5a["spatial_segmentation"] = seg5

# 写入临时目录。H5AD 只压缩一次。先存完整历史版本，再同盘替换根目录文件。
# 磁盘写入失败或中断时，可继续使用此前的根目录文件和内存对象。
OUT_M5.mkdir(parents=True, exist_ok=True)
draft5a = _copy5a(source5a)
try:
    draft5a.obs = new_obs5a.copy(deep=False)
    draft5a.uns = new_uns5a
    draft5a.var = source5a.var.copy(deep=False)
    if source5a.raw is not None:
        draft5a.raw = ad.AnnData(X=source5a.raw.X, obs=pd.DataFrame(index=source5a.obs_names),
                                 var=source5a.raw.var.copy(deep=False), varm=dict(source5a.raw.varm))
    with TemporaryDirectory(dir=OUT_M5) as tmp5a:
        pending5a = Path(tmp5a) / OUT_SEGMENTATION.name
        (pending5a / "maps").mkdir(parents=True)
        for pid, raw5a in maps5a.items():
            (pending5a / "maps" / f"{pid}.npz").write_bytes(raw5a.tobytes())
        partition_qc.to_csv(pending5a / "partition_qc.csv", index=False, na_rep="NA")
        region_index.to_csv(pending5a / "region_index.csv", index=False, na_rep="NA")
        (pending5a / "manifest.json").write_text(manifest_json5a, encoding="utf-8")
        pending_file5a = pending5a / SEGMENTATION_FILE.name
        if hasattr(getattr(ad, "settings", None), "allow_write_nullable_strings"):
            with ad.settings.override(allow_write_nullable_strings=True):
                draft5a.write_h5ad(pending_file5a, compression="gzip")
        else:
            draft5a.write_h5ad(pending_file5a, compression="gzip")
        pending5a.rename(OUT_SEGMENTATION)
        if UPDATE_MAIN_5A:
            with TemporaryDirectory(dir=SEGMENTATION_FILE_LATEST.parent) as tmp_root5a:
                new_latest5a = Path(tmp_root5a) / SEGMENTATION_FILE_LATEST.name
                shutil.copyfile(SEGMENTATION_FILE, new_latest5a)
                if new_latest5a.stat().st_size != SEGMENTATION_FILE.stat().st_size:
                    raise OSError("复制不完整，未替换根目录文件。完整历史文件位于 " + str(SEGMENTATION_FILE))
                new_latest5a.replace(SEGMENTATION_FILE_LATEST)
        # 仅记录历史目录名称。其他小节覆盖通用文件后，5A.8 仍可找到上一次分割。
        try:
            index5a = Path(tmp5a) / "latest_5A.txt"
            index5a.write_text(OUT_SEGMENTATION.name, encoding="utf-8")
            index5a.replace(OUT_M5 / "latest_5A.txt")
        except OSError as exc:
            warnings.warn(f"5A 已保存，最新目录索引更新失败。查看历史请直接指定 VIEW_H5AD_5A。{exc}")
    source5a.obs = new_obs5a
    source5a.uns = new_uns5a
    adata_sp = source5a
    obs = adata_sp.obs
finally:
    del draft5a, new_obs5a, new_uns5a

print("本次 5A 分割", segmentation_id, "复用网格", grid_id4)
print("历史文件", SEGMENTATION_FILE.resolve())
print("已更新通用存档" if UPDATE_MAIN_5A else "未改动通用存档", SEGMENTATION_FILE_LATEST.resolve())
if sg4["stage"] == "4B":
    print("已有 4B，核对注释后可直接运行 5B 或 6A。")
else:
    print("可直接运行 6A。需进行 Niche 交叉分析时，在本对象上完成 4B 后再运行 5B。")


# %% 5A.8  快速只读查看｜重启后只运行 5A.0 和本段，不计算分割、不改写 adata_sp
import json
from pathlib import Path
import h5py
try:
    from anndata.io import read_elem as _read5a
except ImportError:
    from anndata.experimental import read_elem as _read5a

# 优先查询指定文件。默认优先由 latest_5A.txt 找到最近一次历史存档，其次读取通用文件。
view_file5a = SEGMENTATION_FILE_LATEST
if VIEW_H5AD_5A is not None:
    view_file5a = Path(VIEW_H5AD_5A).expanduser()
elif (OUT_M5 / "latest_5A.txt").is_file():
    subdir5a = (OUT_M5 / "latest_5A.txt").read_text(encoding="utf-8").strip()
    archive5a = OUT_M5 / subdir5a / "tumor_spatial_segmentation.h5ad"
    if archive5a.is_file():
        view_file5a = archive5a
if not view_file5a.is_file():
    raise FileNotFoundError(f"未找到 5A 存档 {view_file5a}，请检查 OUT 和 VIEW_H5AD_5A")
with h5py.File(view_file5a, "r") as f5a:
    if "uns/spatial_segmentation" not in f5a or "uns/spatial_grid" not in f5a:
        raise ValueError("该文件缺少 5A 分割或 4A 网格，请指定已完成 5A 的 H5AD")
    layer5a = f5a["uns/spatial_segmentation"]
    view_params5a = json.loads(_read5a(layer5a["manifest_json"]))
    if (view_params5a["stage"] != "5A" or _read5a(layer5a["stage"]) != "5A"
            or view_params5a["run_id"] != _read5a(layer5a["run_id"])
            or not (view_params5a["grid_id"] == _read5a(layer5a["grid_id"]) == _read5a(f5a["uns/spatial_grid/grid_id"]))):
        raise ValueError("分割和网格编号不匹配，请核对历史存档")
    view_qc5a = _read5a(layer5a["partition_qc"]).reset_index(drop=True)
    view_regions5a = _read5a(layer5a["region_index"]).reset_index(drop=True)

print("已读取", view_file5a.resolve())
print("原始输入", view_params5a.get("input_5a", "旧版未记录"))
print("历史输出", view_params5a.get("output_5a", "旧版未记录"))
print("分割参数")
for k5a in ["grid_id", "run_id", "grid_um", "pixel_mm2", "epithelial_key", "epithelial_type", "reference_source",
            "dbscan_eps_um", "dbscan_min_samples", "min_cluster_cells", "tumor_radius_um", "tumor_close_um",
            "fill_tumor_holes", "minimum_pixels_per_partition", "connectivity"]:
    print(f"  {k5a} = {view_params5a[k5a]}")
print("独立分区数", len(view_qc5a), "  各判定状态", view_qc5a["status"].value_counts().to_dict())
print("癌巢数", int(view_qc5a.n_nests.sum()), "  间质区域数", int(view_qc5a.n_stroma_regions.sum()))
print(view_qc5a[["core_id", "partition_id", "status", "n_epi_kept", "n_nests", "n_stroma_regions",
                 "n_nest_pixels", "n_stroma_pixels", "n_unresolved_pixels"]].head(VIEW_ROWS_5A).to_string(index=False))
print(view_regions5a.head(VIEW_ROWS_5A).to_string(index=False))
# 查看完整分区表、区域表或参数，可以在交互内核直接输入 view_qc5a、view_regions5a、view_params5a。
# 若需要从本轮恢复分析，可另行执行以下两行。
# import anndata as ad
# adata_sp = ad.read_h5ad(view_file5a)
