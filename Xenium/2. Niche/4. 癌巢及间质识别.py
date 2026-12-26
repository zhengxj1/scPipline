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

# 若已重启，用实际路径读回同一 4A 底图或含该底图的 4B 对象。
# OUT = Path("项目输出根目录")
# adata_sp = ad.read_h5ad(".../tumor_spatial_grid_base.h5ad")
if "adata_sp" not in globals():
    raise NameError("请先准备 4A 或 4B 的完整 adata_sp")
adata_sp = globals()["adata_sp"]
if any(k in adata_sp.uns for k in ("spatial_regions", "spatial_distance", "spatial_nn",
                                    "spatial_nn_regions", "spatial_caf_t")):
    raise ValueError("当前对象已有 5B 或后续结果。请从 4A、4B 或 5A 存档开始，避免混入旧区域和距离")
if adata_sp.uns.get("spatial_grid", {}).get("stage") not in ("4A", "4B"):
    raise ValueError("请使用拆分版 4A 或 4B 的底图")
obs = adata_sp.obs
N = adata_sp.n_obs
sg4 = adata_sp.uns["spatial_grid"]
grid_id4 = str(sg4["grid_id"])
grid_um = float(sg4["grid_um"])
pixel_mm2 = float(sg4["pixel_mm2"])
part4 = sg4["partition_area"].reset_index(drop=True).copy()
core4 = sg4["core_area"].reset_index(drop=True).copy()
if (adata_sp.is_view or adata_sp.isbacked or not obs.index.is_unique or N != part4.n_input.sum()
        or not part4.partition_id.is_unique or not core4.core_uid.is_unique):
    raise ValueError("请用第四部分的完整内存对象，不要先筛选细胞")

grid_config = json.loads(sg4["manifest_json"])
if (not N or obs.index.hasnans or not np.isfinite(grid_um) or grid_um <= 0
        or pixel_mm2 != grid_um**2 / 1e6 or grid_id4 != grid_config["geometry_id"]
        or grid_um != grid_config["grid_um"] or set(part4.core_uid) != set(core4.core_uid)):
    raise ValueError("底图版本、芯号或像素面积不一致")
xy = np.asarray(adata_sp.obsm["spatial_um"], dtype=float)
ix_all = obs["sa_ix"].to_numpy(dtype=np.int64)
iy_all = obs["sa_iy"].to_numpy(dtype=np.int64)
inside = obs["sa_in_tissue"].to_numpy(dtype=bool)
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
# 若标注列为 celltype，修改下行。EPITHELIAL_TYPE 需匹配真实标签，不区分大小写。
# 此处保留原上皮聚集代理方法。正式病理解释前应对照已验证的恶性标记或组织图像。
EPITHELIAL_KEY = "leiden2_l1"     # 识别上皮。若有经过验证的恶性上皮注释，可明确更换列和标签
EPITHELIAL_TYPE = "EPITHELIAL"
REFERENCE_MASK_COL = "auto"       # 指定已有布尔参考列，或设为 None 明确重新运行 DBSCAN
DBSCAN_EPS_UM = 30.0
DBSCAN_MIN_SAMPLES = 4
MIN_CLUSTER_CELLS = 15

if EPITHELIAL_KEY not in obs:
    raise KeyError("请将 EPITHELIAL_KEY 设为当前上皮注释列，如 leiden2_l1 或 celltype")
epi = obs[EPITHELIAL_KEY].astype("string").str.strip().str.upper().eq(
    EPITHELIAL_TYPE.strip().upper()).fillna(False).to_numpy(dtype=bool)
ref_col = REFERENCE_MASK_COL
if ref_col == "auto":
    ref_col = next((k for k in ["distance_to_EPITHELIAL_k3_mean_dbscan_um_reference_mask",
                                  "tumor_cluster_reference"] if k in obs), None)
if ref_col is not None:
    if ref_col not in obs or not pd.api.types.is_bool_dtype(obs[ref_col]):
        raise TypeError(f"{ref_col} 必须为已存在的布尔上皮参考列，不应直接转换字符串")
    existing_ref = obs[ref_col].fillna(False).to_numpy(dtype=bool)
    if np.any(existing_ref & ~epi):
        raise ValueError("已有参考列包含非指定上皮的细胞。请核对参考列和 EPITHELIAL_KEY")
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
            or not obs["spatial_group"].iloc[ids].eq(row.spatial_group).all()):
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
TUMOR_RADIUS_UM = 10.0
TUMOR_CLOSE_UM = 0.0
FILL_TUMOR_HOLES = False
MIN_TUMOR_PIXELS = 10       # 原代码对整个分区的癌巢掩膜做这个判断，不能逐巢套用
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
OUT_SEGMENTATION = Path(globals().get("OUT", ".")) / "04_Spatial_regions" / f"segmentation_{segmentation_id[:8]}"
MAP_DIR5A = OUT_SEGMENTATION / "maps"
MAP_DIR5A.mkdir(parents=True, exist_ok=False)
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
    (MAP_DIR5A / f"{pid}.npz").write_bytes(raw)
    del tissue, comp, tumor, regions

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
obs["sa_tumor_reference"] = reference
obs["sa_compartment"] = pd.Categorical.from_codes(comp_all - 1, categories=comp_names)
obs["sa_region_id"] = region_all  # 0 只表示没有有效区域编号，不能将其当作一个癌巢或间质
obs["sa_region_uid"] = pd.Categorical.from_codes(region_row, categories=region_index.region_uid.tolist())

print("参考细胞", int(reference.sum()), "独立癌巢", int(partition_qc.n_nests.sum()),
      "间质区域", int(partition_qc.n_stroma_regions.sum()), "未判定像素", int(partition_qc.n_unresolved_pixels.sum()))


# %% 5A.7  独立保存空间分割。原来的 4A 或 4B 检查点不变，后续可以离线读取
manifest5a = dict(stage="5A", run_id=segmentation_id, grid_id=grid_id4, grid_um=grid_um, pixel_mm2=pixel_mm2,
    epithelial_key=EPITHELIAL_KEY, epithelial_type=EPITHELIAL_TYPE, reference_source=ref_col or "DBSCAN",
    dbscan_eps_um=DBSCAN_EPS_UM, dbscan_min_samples=DBSCAN_MIN_SAMPLES, min_cluster_cells=MIN_CLUSTER_CELLS,
    tumor_radius_um=TUMOR_RADIUS_UM, tumor_close_um=TUMOR_CLOSE_UM, fill_tumor_holes=FILL_TUMOR_HOLES,
    minimum_pixels_per_partition=MIN_TUMOR_PIXELS, connectivity=4, reference_column=ref_col or "",
    compartment_labels=["outside", *comp_names], n_reference=int(reference.sum()), n_in_tissue=int(inside.sum()),
    method="Epithelial aggregation proxy. Unresolved tissue remains separate. No distance analysis.",
    versions={"python": platform.python_version(), **{p: metadata.version(p) for p in
             ["anndata", "numpy", "pandas", "scipy", "scikit-learn", "h5py"]}})

manifest_json5a = json.dumps(manifest5a, ensure_ascii=False, indent=2)
seg5 = dict(stage="5A", run_id=segmentation_id, grid_id=grid_id4,
            manifest_json=manifest_json5a, maps_npz=maps5a)
for name, table in {"partition_qc": partition_qc, "region_index": region_index}.items():
    table.to_csv(OUT_SEGMENTATION / f"{name}.csv", index=False, na_rep="NA")
    frame = table.copy()
    frame.index = frame.index.astype(str)
    for col in frame.select_dtypes(include=["object", "string"]).columns:
        frame[col] = pd.Categorical(frame[col])
    seg5[name] = frame
adata_sp.uns["spatial_segmentation"] = seg5
(OUT_SEGMENTATION / "manifest.json").write_text(manifest_json5a, encoding="utf-8")
SEGMENTATION_FILE = OUT_SEGMENTATION / "tumor_spatial_segmentation.h5ad"
with TemporaryDirectory(dir=OUT_SEGMENTATION) as tmp:
    target = Path(tmp) / SEGMENTATION_FILE.name
    if hasattr(getattr(ad, "settings", None), "allow_write_nullable_strings"):
        with ad.settings.override(allow_write_nullable_strings=True):
            adata_sp.write_h5ad(target, compression="gzip")
    else:
        adata_sp.write_h5ad(target, compression="gzip")
    target.replace(SEGMENTATION_FILE)
print("保存完成", SEGMENTATION_FILE)

print("若已完成 4B，可直接进入 5B。若先分割，请准备标注并运行 4B，再进入 5B。")
