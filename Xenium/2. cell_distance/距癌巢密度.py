# %% 6B.1  合并 5B 中的 Niche 与 6A 的原始有符号距离。本节不重新做 EDT
from pathlib import Path
from io import BytesIO
from hashlib import sha256
from tempfile import TemporaryDirectory
from importlib import metadata
from uuid import uuid4
import json
import platform
import warnings

import numpy as np
import pandas as pd
import anndata as ad

# 同一内核依次完成 5B → 6A，或 5A → 6A → 4B → 5B 时，保持 None。
# 若分开运行，请把最新版 5B 读为 adata_sp，并把下一行改为原 6A 文件的路径。
SIGNED_INPUT_6B = None
# OUT = Path("项目输出根目录")
# adata_sp = ad.read_h5ad("实际路径/tumor_spatial_regions.h5ad")
# SIGNED_INPUT_6B = Path("实际路径/tumor_spatial_signed_distance.h5ad")
if "adata_sp" not in globals():
    raise NameError("请先准备拆分版 5B 完整对象，另需同一套网格和分割产生的 6A 距离")
adata_sp = globals()["adata_sp"]
if any(k in adata_sp.uns for k in ("spatial_nn", "spatial_nn_regions", "spatial_caf_t")):
    raise ValueError("已有 07–09 结果，请从 5B、6A 或 6B 存档重跑分带，以免旧结果与新带宽混用")
sg4 = adata_sp.uns.get("spatial_grid", {})
sg5 = adata_sp.uns.get("spatial_regions", {})
seg5 = adata_sp.uns.get("spatial_segmentation", {})
if sg4.get("stage") != "4B" or seg5.get("stage") != "5A" or sg5.get("stage") != "5B":
    raise ValueError("请先使用同一底图的 4B 和 5A 完成 5B，再整合 6A。无需重算已保存的距离")
if SIGNED_INPUT_6B is None:
    signed6 = adata_sp.uns.get("spatial_signed_distance", {})
else:
    # 不加载旧注释、旧样本信息和表达矩阵。只提取 6A 的距离层。
    import h5py
    with h5py.File(Path(SIGNED_INPUT_6B).expanduser(), "r") as f6:
        if "uns/spatial_signed_distance" not in f6:
            raise ValueError("文件中缺少 6A 独立距离层")
        signed6 = ad.io.read_elem(f6["uns/spatial_signed_distance"])
if signed6.get("stage") != "6A":
    raise ValueError("请先运行 6A 或在 SIGNED_INPUT_6B 中填入该次 6A 存档路径")
obs, N = adata_sp.obs, adata_sp.n_obs
grid_id4, run_id4b = str(sg4["grid_id"]), str(sg4["run_id"])
segmentation_id, run_id5 = str(seg5["run_id"]), str(sg5["run_id"])
signed_run_id = str(signed6["run_id"])
grid_um, pixel_mm2 = float(sg4["grid_um"]), float(sg4["pixel_mm2"])
cfg4 = json.loads(sg4["manifest_json"])
cfg6a = json.loads(signed6["manifest_json"])
if (not (grid_id4 == cfg4["geometry_id"] == seg5["grid_id"] == sg5["grid_id"]
         == signed6["grid_id"] == cfg6a["grid_id"])
        or not (segmentation_id == sg5["segmentation_id"] == signed6["segmentation_id"] == cfg6a["segmentation_id"])
        or not (run_id4b == sg5["niche_run_id"] == cfg4["run_id"]) or signed_run_id != cfg6a["run_id"]
        or not np.isfinite(grid_um) or grid_um <= 0 or grid_um != cfg6a["grid_um"]
        or pixel_mm2 != grid_um**2 / 1e6 or pixel_mm2 != cfg6a["pixel_mm2"]):
    raise ValueError("网格、5A 分割、4B 标注或 6A 版本不匹配。只改 Niche 时须沿用同一份 4A 和 5A")
print("4A", grid_id4, "5A", segmentation_id, "6A", signed_run_id)
print("4B", run_id4b, "5B", run_id5)


# %% 6B.2  读取当前标注及 5B 的有效分区和 core 信息。按分区 ID 对齐，不依赖原始行序
niche_labels = list(sg4["niche_labels"])
part5 = sg5["partition_qc"].reset_index(drop=True).copy()
core5 = sg5["core_summary"].reset_index(drop=True).copy()
geometry_qc = signed6["geometry_qc"].reset_index(drop=True).copy()
for frame in (part5, core5, geometry_qc):
    for col in frame.select_dtypes(include="category"):
        frame[col] = frame[col].astype(object)
if (not N or adata_sp.is_view or adata_sp.isbacked or not obs.index.is_unique or obs.index.hasnans
        or N != part5.n_input.sum() or N != cfg6a["n_obs"] or not part5.partition_id.is_unique
        or not core5.core_uid.is_unique or set(part5.core_uid) != set(core5.core_uid)
        or not geometry_qc.partition_id.is_unique or set(geometry_qc.partition_id) != set(part5.partition_id)):
    raise ValueError("请载入完整对象，核对 5B、6A 的细胞、core 和分区集合")
geometry_qc = geometry_qc.set_index("partition_id").loc[part5.partition_id.tolist()].reset_index()
xy = np.asarray(adata_sp.obsm["spatial_um"], dtype=float)
ix_all, iy_all = (obs[k].to_numpy(dtype=np.int64) for k in ("sa_ix", "sa_iy"))
# 重排 AnnData 后，未使用的类别可能被自动删去。按原名称恢复分类顺序，避免错解整数编码。
# 新增标签或实际改值仍会触发下面的名称、身份或地图核对。原始缺失值保持不变。
for key, expected_names in [("sa_compartment", ["nest_proxy", "stroma_proxy", "unresolved"]),
                            ("sa_niche", niche_labels), ("NICHES", niche_labels[:-1]),
                            ("celltype", cfg4["celltype_labels"])]:
    if not set(obs[key].dropna().unique()).issubset(expected_names):
        raise ValueError(f"{key} 含 4B/5B 未登记的新标签，请更新上游标注")
    if not isinstance(obs[key].dtype, pd.CategoricalDtype) or obs[key].cat.categories.tolist() != expected_names:
        obs[key] = pd.Categorical(obs[key], categories=expected_names)
cn_all = obs.sa_niche.cat.codes.to_numpy(dtype=np.int32)
comp_all = obs.sa_compartment.cat.codes.to_numpy(dtype=np.int16) + 1
inside = obs.sa_in_tissue.to_numpy(dtype=bool)
part_rows = obs.groupby("sa_partition", observed=True, sort=False).indices
if (obs.sa_partition.isna().any() or xy.shape != (N, 2) or not np.isfinite(xy).all()
        or not (set(part_rows) == set(part5.partition_id) == set(sg4["maps_npz"])
                == set(sg5["maps_npz"]) == set(signed6["maps_npz"]))
        or not np.array_equal(inside, comp_all > 0) or not np.array_equal(inside, cn_all >= 0)
        or niche_labels[-1] != "Unassigned" or "all_tissue" in niche_labels or obs.celltype.isna().any()):
    raise ValueError("分区、质心、Niche、主细胞类型或组织编码与 4B、5B 不符")
part_index = pd.Index(part5.partition_id).get_indexer(obs.sa_partition)
for field, src in [("core_uid", "sa_core_uid"), ("core_id", cfg4["core_key"]), ("tech_std", "tech_std"),
                   ("sample_std", "sample_std"), ("spatial_group", "spatial_group"),
                   ("partition", "spatial_partition"), ("tma_id", cfg4["tma_key"])]:
    if src and not np.array_equal(obs[src].astype("string").str.strip().to_numpy(), part5[field].to_numpy()[part_index]):
        raise ValueError(f"{src} 与 5B 的空间身份不符")
for key, src in [("patient_id", "patient_id"), ("group", "class")]:
    if src in obs:
        current = obs[src].astype("string").str.strip().fillna("")
        saved = part5[key].fillna("").to_numpy()[part_index]
        if (current.ne("") & current.ne(saved)).any():
            raise ValueError(f"{src} 与 5B 冲突。请先更新 4B 和 5B 再复用本次 6A")
source_cn = obs.NICHES.cat.codes.to_numpy(dtype=np.int32, copy=True)
source_cn[source_cn < 0] = len(niche_labels) - 1
source_ct = obs.celltype.cat.codes.to_numpy(dtype=np.int64)
print("主注释", cfg4["celltype_labels"], "Niche", niche_labels)
print("有效组织细胞", int(inside.sum()), "可测距细胞", int(geometry_qc.n_defined_cells.sum()))


# %% 6B.3  分带和分析范围。只改带宽、绘图面积门槛或主表的 Niche 范围时从这里重跑，无需重算距离
BAND_EDGES_UM = np.array([-100, -50, -20, 0, 20, 50, 100], dtype=float)  # 也可试 np.arange(-100,101,10)
MIN_BAND_AREA_MM2 = 0.001  # 原稿绘图阈值。保留所有原始计数、面积和可计算的密度
PROFILE_NICHE = None       # 如 "CN_01"。只限制分子和分母，距离仍基于完整分区的所有癌巢

edges = np.asarray(BAND_EDGES_UM, dtype=float)
if (edges.ndim != 1 or len(edges) < 3 or not np.isfinite(edges).all() or np.any(np.diff(edges) <= 0)
        or not edges[0] < 0 < edges[-1] or 0 not in edges or len(edges) > 32766
        or not np.isfinite(MIN_BAND_AREA_MM2) or MIN_BAND_AREA_MM2 < 0):
    raise ValueError("端点须递增、含零、覆盖两侧。面积阈值须为非负有限值")
if PROFILE_NICHE is not None and PROFILE_NICHE not in niche_labels:
    raise ValueError(f"可选 Niche 为 {niche_labels}")
scope_name = "all_tissue" if PROFILE_NICHE is None else str(PROFILE_NICHE)
scope_code = None if PROFILE_NICHE is None else niche_labels.index(PROFILE_NICHE)
# 编码 0 和最后一项是尾部，只用于守恒及查数。主带左闭右开，最后一带含右端点。
B = len(edges) + 1
band_labels = [f"<{edges[0]:g}"]
for j, (lo, hi) in enumerate(zip(edges[:-1], edges[1:]), 1):
    band_labels.append(f"[{lo:g},{hi:g}" + ("]" if j == B - 2 else ")"))
band_labels.append(f">{edges[-1]:g}")
band_def = pd.DataFrame(dict(band_id=np.arange(B), band=band_labels,
    lo_um=np.r_[np.nan, edges], hi_um=np.r_[edges, np.nan],
    mid_um=np.r_[np.nan, (edges[1:] + edges[:-1]) / 2, np.nan],
    main_band=(np.arange(B) > 0) & (np.arange(B) < B - 1)))
print(band_def.to_string(index=False, max_rows=26))
print("分析范围", scope_name, "密度曲线最小面积 mm²", MIN_BAND_AREA_MM2)


# %% 6B.4  只给像素分带一次，再让细胞查表。按相同空间范围计数、计算有效面积
run_id6 = uuid4().hex
OUT_DISTANCE = Path(globals().get("OUT", ".")) / "05_Boundary_distance" / f"distance_{run_id6[:8]}"
MAP_DIR6 = OUT_DISTANCE / "maps"
MAP_DIR6.mkdir(parents=True, exist_ok=False)
maps6 = {}
cell_band = np.full(N, -1, dtype=np.int16)
cell_scope = np.zeros(N, dtype=bool)
part_pixels = np.zeros((len(part5), B), dtype=np.int64)
part_cells = np.zeros_like(part_pixels)

sd_all = np.full(N, np.nan, dtype=np.float64)
nc6x = len(niche_labels)
shape6x = (len(part5), nc6x, B)
px6x = np.zeros(shape6x, dtype=np.int64)
for p, row in enumerate(part5.itertuples(index=False)):
    pid = row.partition_id
    ids = part_rows[pid]
    ix, iy = ix_all[ids], iy_all[ids]
    # 同时核对 4B 的坐标及细胞标注，5B 的癌巢掩膜，6A 的距离。可接另一内核产生的 6A。
    sorted_ids = ids[np.argsort(obs.index[ids].to_numpy(dtype=str), kind="stable")]
    digest = sha256("\0".join(obs.index[sorted_ids].to_numpy(dtype=str)).encode("utf-8"))
    digest.update(np.ascontiguousarray(xy[sorted_ids], dtype="<f8").tobytes())
    labels_hash = sha256(np.ascontiguousarray(source_cn[sorted_ids], dtype="<i4").tobytes())
    labels_hash.update(np.ascontiguousarray(source_ct[sorted_ids], dtype="<i8").tobytes())
    with np.load(BytesIO(sg4["maps_npz"][pid].tobytes()), allow_pickle=False) as m4, \
         np.load(BytesIO(sg5["maps_npz"][pid].tobytes()), allow_pickle=False) as m5, \
         np.load(BytesIO(signed6["maps_npz"][pid].tobytes()), allow_pickle=False) as m6a:
        origin = m4["origin_xy_um"]
        for layer, version in [(m4, run_id4b), (m5, run_id5), (m6a, signed_run_id)]:
            if (layer["grid_id"].item() != grid_id4 or layer["partition_id"].item() != pid
                    or layer["core_uid"].item() != row.core_uid or layer["grid_um"].item() != grid_um
                    or layer["run_id"].item() != version or not np.array_equal(layer["origin_xy_um"], origin)):
                raise ValueError(f"{pid} 的分区、版本、原点或像素边长不一致")
        tissue, cn, comp = m4["tissue"], m4["cn"], m5["compartment"]
        signed = m6a["signed_um"]
        if (not (digest.hexdigest() == m4["xy_id_sha256"].item() == m6a["xy_id_sha256"].item())
                or m4["labels_sha256"].item() != labels_hash.hexdigest() or m4["niche_labels"].tolist() != niche_labels
                or not (segmentation_id == m5["segmentation_id"].item() == m6a["segmentation_id"].item())
                or m6a["compartment_sha256"].item() != sha256(np.ascontiguousarray(comp, dtype=np.int8)).hexdigest()
                or m5["niche_run_id"].item() != run_id4b):
            raise ValueError(f"{pid} ID、精确坐标、细胞类型、Niche 赋值或 5A 掩膜已改变")
        status6 = str(m6a["distance_status"].item())
        region_id = m5["region_id"]
    ny, nx = tissue.shape
    valid = np.isfinite(signed)
    if (not (tissue.shape == signed.shape == cn.shape == comp.shape == region_id.shape)
            or len(ids) != row.n_input or tissue.sum() != row.n_pixels
            or not np.array_equal(np.floor((xy[ids] - origin) / grid_um), np.column_stack([ix, iy]))
            or np.any((ix < 0) | (iy < 0) | (ix >= nx) | (iy >= ny))
            or not np.array_equal(region_id[iy, ix], obs.sa_region_id.iloc[ids].to_numpy())
            or not np.array_equal(tissue, comp > 0) or not np.array_equal(tissue, cn >= 0) or cn.max() >= len(niche_labels)
            or not np.array_equal(comp[iy, ix], comp_all[ids]) or not np.array_equal(cn[iy, ix], cn_all[ids])
            or not np.array_equal(valid, ((comp == 1) | (comp == 2)) & (status6 == "ok"))
            or np.isinf(signed).any() or np.any(signed[comp == 1] >= 0) or np.any(signed[comp == 2] <= 0)
            or status6 != geometry_qc.at[p, "distance_status"] or valid.sum() != geometry_qc.at[p, "n_defined_pixels"]
            or valid[iy, ix].sum() != geometry_qc.at[p, "n_defined_cells"]):
        raise ValueError(f"{pid} 像素、质心或距离不一致")
    del region_id
    sd_all[ids] = signed[iy, ix]
    band_id = np.full(signed.shape, -1, dtype=np.int16)
    band_id[valid] = np.searchsorted(edges, signed[valid], side="right")
    band_id[signed == edges[-1]] = B - 2
    cell_band[ids] = band_id[iy, ix]
    scope_px = valid.copy()
    if scope_code is not None:
        scope_px &= cn == scope_code
    # 同时累计每个 Niche × 距离带的面积，避免为每个 Niche 重复载入全部图像。
    joint_code = cn[valid].astype(np.int64) * B + band_id[valid]
    px6x[p] = np.bincount(joint_code, minlength=nc6x * B).reshape(nc6x, B)
    cell_scope[ids] = scope_px[iy, ix]
    part_pixels[p] = np.bincount(band_id[scope_px], minlength=B)
    chosen_ids = ids[cell_scope[ids]]
    part_cells[p] = np.bincount(cell_band[chosen_ids], minlength=B)
    if (part_pixels[p].sum() != scope_px.sum() or part_cells[p].sum() != len(chosen_ids)
            or not np.array_equal(cell_band[ids] >= 0, np.isfinite(sd_all[ids]))):
        raise ValueError(f"{pid} 像素与细胞分带不一致")
    # 保存完整距离、完整分带及本次统计的有效范围。无须复制组织和癌巢图层。
    with BytesIO() as buf:
        np.savez_compressed(buf, grid_id=grid_id4, region_run_id=run_id5, run_id=run_id6, partition_id=pid,
            core_uid=row.core_uid, origin_xy_um=origin, grid_um=grid_um, signed_um=signed, band_id=band_id,
            segmentation_id=segmentation_id, signed_run_id=signed_run_id, niche_run_id=run_id4b,
            edges_um=edges, band_labels=np.asarray(band_labels), in_scope=scope_px, scope=scope_name)
        data = buf.getvalue()
    maps6[pid] = np.frombuffer(data, dtype=np.uint8)
    (MAP_DIR6 / f"{pid}.npz").write_bytes(data)
    del signed, cn, tissue, comp, valid, band_id, scope_px, joint_code
if (SIGNED_INPUT_6B is None and "tumor_signed_boundary_um" in obs
        and not np.array_equal(sd_all, obs.tumor_signed_boundary_um.to_numpy(float), equal_nan=True)):
    raise ValueError("当前细胞距离与 6A 距离图不一致。请先核对原始存档")
partition_qc6 = part5.merge(geometry_qc, on="partition_id", validate="one_to_one")
partition_qc6["scope"] = scope_name
partition_qc6["n_scope_pixels"] = part_pixels.sum(axis=1)
partition_qc6["n_scope_cells"] = part_cells.sum(axis=1)
partition_qc6["n_main_pixels"] = part_pixels[:, 1:-1].sum(axis=1)
partition_qc6["n_main_cells"] = part_cells[:, 1:-1].sum(axis=1)
partition_qc6["map_file6"] = "maps/" + partition_qc6.partition_id.astype(str) + ".npz"
print(partition_qc6[["partition_id", "distance_status", "n_scope_pixels", "n_scope_cells",
                     "n_main_pixels", "n_main_cells"]].to_string(index=False, max_rows=25))


# %% 6B.5  分区 → core → 平台内患者。各层先累加有效像素和细胞数，之后计算密度
# 沿用原稿，只对曲线使用分带面积门槛。保留第四部分 core_qc_pass 标记，不额外删除小芯。
meta6 = ["core_uid", "tech_std", "tma_id", "core_id", "sample_std", "patient_id", "group"]
part_meta = partition_qc6[["partition_id", "partition", *meta6, "distance_status"]].copy()
core_meta = core5[meta6 + ["coverage_status", "assessment", "core_qc_pass", "n_partitions"]].copy()
for meta in [part_meta, core_meta]:
    for col in ["patient_id", "group"]:
        meta[col] = meta[col].fillna("").astype(str).str.strip()
p_to_c = pd.Index(core_meta.core_uid).get_indexer(part_meta.core_uid)
ok_part = part_meta.distance_status.eq("ok").to_numpy()
core_meta["n_parts_used"] = np.bincount(p_to_c[ok_part], minlength=len(core_meta))
pool_ok = core_meta.coverage_status.isin(["single_partition", "confirmed_disjoint"]).to_numpy()
ok_core = pool_ok & core_meta.n_parts_used.gt(0).to_numpy()
core_meta["distance_status"] = np.select([~pool_ok, ~ok_core, core_meta.n_parts_used < core_meta.n_partitions],
    ["check_overlap", "no_distance", "partial"], default="ok")
core_pixels = np.zeros((len(core_meta), B), dtype=np.int64)
core_cells = np.zeros_like(core_pixels)
np.add.at(core_pixels, p_to_c, part_pixels)
np.add.at(core_cells, p_to_c, part_cells)

# 空患者号绝不合并。组别在同一平台、同一患者内不一致时保留 core 结果，单独标记，防止重复分组。
pat_keys = ["tech_std", "patient_id"]
identified = core_meta.patient_id.ne("")
n_groups = core_meta.groupby(pat_keys, observed=True)["group"].transform("nunique")
conflict = identified & n_groups.gt(1)
core_meta["patient_status"] = np.select([~identified, conflict, ~ok_core],
    ["missing_id", "conflicting_groups", "no_pooled_distance"], default="ok")
use_core = core_meta.patient_status.eq("ok").to_numpy()
patient_meta = core_meta.loc[use_core].groupby(pat_keys + ["group"], observed=True, as_index=False, sort=True).agg(
    n_cores=("core_uid", "size"), n_parts_used=("n_parts_used", "sum"),
    n_cores_qc_pass=("core_qc_pass", "sum"), partial=("distance_status", lambda v: v.eq("partial").any()))
patient_meta["distance_status"] = np.where(patient_meta.partial, "partial", "ok")
pidx = pd.MultiIndex.from_frame(patient_meta[pat_keys])
c_to_patient = pidx.get_indexer(pd.MultiIndex.from_frame(core_meta.loc[use_core, pat_keys]))
if (c_to_patient < 0).any():
    raise ValueError("患者与芯号未一一对应到汇总行")
patient_pixels = np.zeros((len(patient_meta), B), dtype=np.int64)
patient_cells = np.zeros_like(patient_pixels)
np.add.at(patient_pixels, c_to_patient, core_pixels[use_core])
np.add.at(patient_cells, c_to_patient, core_cells[use_core])
print(core_meta[["core_uid", "patient_id", "group", "distance_status", "patient_status",
                 "n_parts_used", "core_qc_pass"]].to_string(index=False, max_rows=30))
if (identified.any() and (~identified).any()) or conflict.any():
    warnings.warn("患者号不全或同一患者分组冲突，相关 core 不进入患者统计，详见 core_qc")

# 每个层级每带只有一个面积分母。无法判定的分区和不能合并的芯为 NA。已测量但未覆盖的带面积为 0。
band_tables = {}
for level, base, px, cnt, defined in [
    ("partition", part_meta, part_pixels, part_cells, ok_part),
    ("core", core_meta, core_pixels, core_cells, ok_core),
    ("patient", patient_meta, patient_pixels, patient_cells, np.ones(len(patient_meta), bool)),
]:
    t = base.merge(band_def, how="cross")
    t["scope"] = scope_name
    t["n_pixels"] = np.where(np.repeat(defined, B), px.ravel(), np.nan)
    t["area_mm2"] = t.n_pixels * pixel_mm2
    t["n_all"] = np.where(np.repeat(defined, B), cnt.ravel(), np.nan)
    t["density_all_cells_mm2"] = t.n_all / t.area_mm2.where(t.area_mm2 > 0)
    t["pass_area"] = t.area_mm2.gt(0) & t.area_mm2.ge(MIN_BAND_AREA_MM2)
    t["use_for_curve"] = t.main_band & t.pass_area
    band_tables[level] = t
partition_bands = band_tables["partition"]
core_bands = band_tables["core"]
patient_bands = band_tables["patient"]
print(core_bands.loc[core_bands.core_uid.eq(core_meta.core_uid.iloc[0]),
      ["core_uid", "band", "area_mm2", "n_all", "density_all_cells_mm2", "use_for_curve"]].round(6).to_string(index=False))


# %% 6B.6  各类细胞在每个距离带的计数、密度和构成比例。不同注释列分别统计
CELLTYPE_KEYS = ["celltype"] + (["cellanno_l2"] if "cellanno_l2" in obs else [])
# 需要额外注释层级时可在上行追加列名。空值或空字符串记作 UNKNOWN。
part_index = pd.Index(part_meta.partition_id).get_indexer(obs.sa_partition)
band_index = part_index[cell_scope] * B + cell_band[cell_scope]
density_frames = {level: [] for level in band_tables}
for annotation in CELLTYPE_KEYS:
    types = obs[annotation].astype("string").str.strip().replace("", pd.NA).fillna("UNKNOWN")
    type_names = (obs.celltype.cat.categories.tolist() if annotation == "celltype" else sorted(types.unique().tolist()))
    codes = pd.Categorical(types, categories=type_names).codes.astype(np.int64)
    nt = len(type_names)
    if (codes < 0).any():
        raise ValueError(f"请核查 {annotation} 的缺失值和分类编码")
    # 同一像素中的多个质心分别计数。分母仍是该像素贡献的一份有效面积。
    part_counts = np.bincount(band_index * nt + codes[cell_scope], minlength=len(part_meta) * B * nt).reshape(len(part_meta), B, nt)
    core_counts = np.zeros((len(core_meta), B, nt), dtype=np.int64)
    patient_counts = np.zeros((len(patient_meta), B, nt), dtype=np.int64)
    np.add.at(core_counts, p_to_c, part_counts)
    np.add.at(patient_counts, c_to_patient, core_counts[use_core])
    for level, cube, total in [("partition", part_counts, part_cells), ("core", core_counts, core_cells),
                              ("patient", patient_counts, patient_cells)]:
        if not np.array_equal(cube.sum(axis=2), total):
            raise ValueError(f"{annotation} 的 {level} 分类型计数未守恒")
        t = band_tables[level]
        d = t.iloc[np.repeat(np.arange(len(t)), nt)].reset_index(drop=True)
        d["annotation"] = annotation
        d["celltype"] = np.tile(type_names, len(t))
        d["n_cells"] = np.where(d.n_pixels.notna(), cube.ravel(), np.nan)
        d["density_cells_mm2"] = d.n_cells / d.area_mm2.where(d.area_mm2 > 0)
        d["fraction"] = d.n_cells / d.n_all.where(d.n_all > 0)
        d["curve_density"] = d.density_cells_mm2.where(d.use_for_curve)
        density_frames[level].append(d)
partition_density, core_density, patient_density = [
    pd.concat(density_frames[k], ignore_index=True) for k in ["partition", "core", "patient"]]
print("各注释分别计算", CELLTYPE_KEYS, "平台内患者数", len(patient_meta), "主带+尾部", B)


# 与原稿同名的 spot_bands 只列六个主带（带宽可改），每行一个 core × 分带。
# 若有原稿 CAF 亚型，另保留原列名。其余类型从长表随取，避免不同注释层级同名。
spot_bands = core_bands.loc[core_bands.main_band].copy()
spot_bands["orig.ident"] = spot_bands.sample_std
spot_bands["class"] = spot_bands.group
spot_bands["band"] = [f"{lo:g}..{hi:g}" for lo, hi in zip(spot_bands.lo_um, spot_bands.hi_um)]
for ct in ["myoCAF", "iCAF"]:
    subset = core_density.loc[core_density.main_band & core_density.celltype.eq(ct)]
    if subset.empty:
        continue
    chosen = "cellanno_l2" if subset.annotation.eq("cellanno_l2").any() else "celltype"
    keep = subset.loc[subset.annotation.eq(chosen), ["core_uid", "band_id", "n_cells", "density_cells_mm2", "fraction"]]
    keep = keep.rename(columns={"n_cells": f"n_{ct}", "density_cells_mm2": f"{ct}_density_proxy_mm2",
                                "fraction": f"{ct}_fraction"})
    spot_bands = spot_bands.merge(keep, on=["core_uid", "band_id"], how="left", validate="one_to_one")


# %% 6B.7  分平台、分组、分带汇总。优先使用患者，原稿按 core 的描述曲线也可随时切换
PROFILE_UNIT = "patient" if identified.any() else "core"  # 改成 "core" 可恢复原稿的统计单位
if PROFILE_UNIT not in ("patient", "core"):
    raise ValueError("PROFILE_UNIT 应为 patient 或 core")
if PROFILE_UNIT == "core":
    warnings.warn("曲线 n 为 core 数，同一患者多个 core 可能相关。此图仅供描述")
summary_tables = []
for level, d in [("patient", patient_density), ("core", core_density)]:
    main = d.loc[d.main_band & d.n_pixels.notna()].copy()
    key = ["tech_std", "group", "annotation", "celltype", "band_id"]
    g = main.groupby(key, observed=True, sort=True, dropna=False)["curve_density"]
    stat = g.agg(n_units="size", n="count", median="median")
    stat["q25"] = g.quantile(0.25)
    stat["q75"] = g.quantile(0.75)
    stat = stat.reset_index().merge(band_def, on="band_id", how="left", validate="many_to_one")
    stat["unit"] = level
    stat["scope"] = scope_name
    stat.loc[stat.n < 2, ["q25", "q75"]] = np.nan
    summary_tables.append(stat)
profiles = pd.concat(summary_tables, ignore_index=True)
profile_n = profiles[["unit", "tech_std", "group", "band_id", "band", "n_units", "n"]].drop_duplicates()
print(profile_n.loc[profile_n.unit == PROFILE_UNIT].to_string(index=False, max_rows=48))


# %% 6B.8  守恒核验。包括主带和尾部，按第五部分癌巢及间质分别回查
if (not np.array_equal(np.isfinite(sd_all), cell_band >= 0)
        or np.any((sd_all < 0) & (comp_all != 1)) or np.any((sd_all > 0) & (comp_all != 2))
        or np.any(np.isfinite(sd_all) & ~inside) or np.any((part_cells > 0) & (part_pixels == 0))):
    raise ValueError("距离符号、组织掩膜、细胞和像素分带不一致")
expected_cells = np.isfinite(sd_all)
if scope_code is not None:
    expected_cells &= cn_all == scope_code
if not np.array_equal(cell_scope, expected_cells):
    raise ValueError("分母与分子选择的 Niche 不一致")
if scope_code is None:
    expected = part5
else:
    q5 = sg5["partition_niche_overlap"]
    expected = q5.loc[q5.niche.eq(PROFILE_NICHE)].set_index("partition_id").reindex(part5.partition_id)
neg_bands = band_def.hi_um.le(0).to_numpy()
for name, mask, side in [("nest", neg_bands, sd_all < 0), ("stroma", ~neg_bands, sd_all > 0)]:
    actual = part_pixels[:, mask].sum(axis=1) * pixel_mm2
    if not np.allclose(actual[ok_part], expected[f"{name}_mm2"].to_numpy()[ok_part], atol=1e-12, rtol=1e-10):
        raise ValueError(f"与第五部分的 {name} 面积不一致")
    independent = np.bincount(part_index[cell_scope & side], minlength=len(part5))
    if not np.array_equal(part_cells[:, mask].sum(axis=1), independent):
        raise ValueError(f"{name} 细胞分带计数不一致")
if (not np.array_equal(patient_pixels.sum(axis=0), core_pixels[use_core].sum(axis=0))
        or not np.array_equal(patient_cells.sum(axis=0), core_cells[use_core].sum(axis=0))):
    raise ValueError("患者层汇总不守恒")
print("校验通过。按可合并的 core 计，含尾部", int(core_pixels[ok_core].sum()), "像素，",
      int(core_cells[ok_core].sum()), "细胞。非有限距离", int(np.isnan(sd_all).sum()))


# %% 6B.8a  全部 Niche × 分带的交集。沿用 6A 的完整距离，包含未分配 Niche 和两端尾带
# PROFILE_NICHE 只决定上面主表的范围。这里一次性保留所有 Niche，换曲线时不必重算距离或分带。
# 细胞沿用质心所在像素的 sa_niche。每格只贡献一次面积，多个质心分别计数。
keep6x = cell_band >= 0
loc6x = (part_index[keep6x] * nc6x + cn_all[keep6x]) * B + cell_band[keep6x]
cells6x = np.bincount(loc6x, minlength=px6x.size).reshape(shape6x)
if np.any((cells6x > 0) & (px6x == 0)):
    raise ValueError("发现无有效像素却有细胞的 Niche 分带")
for cube6x, target6x in [(px6x, part_pixels), (cells6x, part_cells)]:
    total6x = cube6x.sum(axis=1) if scope_code is None else cube6x[:, scope_code, :]
    if not np.array_equal(total6x, target6x):
        raise ValueError("Niche 分带与主表的像素或细胞数不一致")
# 含尾带的负侧、正侧，应分别重现 5B 每个可测分区内 Niche 与癌巢、间质的交叠面积。
idx6x = pd.MultiIndex.from_product([part_meta.partition_id, niche_labels], names=["partition_id", "niche"])
areas6x = sg5["partition_niche_overlap"].set_index(["partition_id", "niche"]).reindex(idx6x)
for col6x, side6x in [("nest_mm2", neg_bands), ("stroma_mm2", ~neg_bands)]:
    check6x = areas6x[col6x].to_numpy(dtype=float).reshape(len(part_meta), nc6x)
    area6x = px6x[:, :, side6x].sum(axis=2) * pixel_mm2
    if not np.allclose(area6x[ok_part], check6x[ok_part], atol=1e-12, rtol=1e-10):
        raise ValueError(f"Niche 分带与 5B 的 {col6x} 不一致")


# %% 6B.8b  按芯、平台内患者汇总。先加像素和细胞数，再除以各自交集的 mm²
# 行序固定为单位 × Niche × 分带。不能合并的芯或无有效距离时保留 NA。
niche_band_tables6 = {}
for level6x, base6x, ok6x in [
    ("core", core_meta, ok_core), ("patient", patient_meta, np.ones(len(patient_meta), bool))
]:
    table6x = base6x.merge(pd.DataFrame({"niche": niche_labels}), how="cross").merge(band_def, how="cross")
    table6x["scope"] = table6x.niche
    for key6x in table6x.select_dtypes(include=["object", "string"]):
        table6x[key6x] = pd.Categorical(table6x[key6x])
    for col6x, part6x in [("n_pixels", px6x), ("n_all", cells6x)]:
        pooled6x = np.zeros((len(base6x), nc6x, B), dtype=np.int64)
        if level6x == "core":
            np.add.at(pooled6x, p_to_c, part6x)
        else:
            # 只汇入芯级可用且患者身份一致的分区。
            pat6x = np.full(len(core_meta), -1, dtype=np.int64)
            pat6x[use_core] = c_to_patient
            use6x = use_core[p_to_c]
            np.add.at(pooled6x, pat6x[p_to_c[use6x]], part6x[use6x])
        table6x[col6x] = np.where(np.repeat(ok6x, nc6x * B), pooled6x.ravel(), np.nan)
    table6x["area_mm2"] = table6x.n_pixels * pixel_mm2
    table6x["density_all_cells_mm2"] = table6x.n_all / table6x.area_mm2.where(table6x.area_mm2 > 0)
    table6x["pass_area"] = table6x.area_mm2.gt(0) & table6x.area_mm2.ge(MIN_BAND_AREA_MM2)
    table6x["use_for_curve"] = table6x.main_band & table6x.pass_area
    niche_band_tables6[level6x] = table6x
core_niche_bands = niche_band_tables6["core"]
patient_niche_bands = niche_band_tables6["patient"]

# 只对小型计数矩阵做汇总。字符串列用分类编码，避免每行重复存放样本编号和类型名。
type_cols6x, core_parts6x = [], []
core_loc6x = (p_to_c[part_index[keep6x]] * nc6x + cn_all[keep6x]) * B + cell_band[keep6x]
for ann6x in CELLTYPE_KEYS:
    types6x = obs[ann6x].astype("string").str.strip().replace("", pd.NA).fillna("UNKNOWN")
    names6x = obs.celltype.cat.categories.tolist() if ann6x == "celltype" else sorted(types6x.unique().tolist())
    codes6x = pd.Categorical(types6x, categories=names6x).codes
    nt6x = len(names6x)
    index6x = core_loc6x * nt6x + codes6x[keep6x]
    counts6x = np.bincount(index6x, minlength=len(core_niche_bands) * nt6x).reshape(len(core_meta), nc6x, B, nt6x)
    if not np.array_equal(counts6x.sum(axis=-1)[ok_core].ravel(), core_niche_bands.n_all.dropna()):
        raise ValueError(f"{ann6x} 的芯级交集计数不守恒")
    core_parts6x.append(counts6x)
    type_cols6x.extend((ann6x, name6x) for name6x in names6x)
core_counts6x = np.concatenate(core_parts6x, axis=-1)
patient_counts6x = np.zeros((len(patient_meta), nc6x, B, len(type_cols6x)), dtype=np.int64)
np.add.at(patient_counts6x, c_to_patient, core_counts6x[use_core])
del core_parts6x, counts6x, types6x, codes6x, index6x, loc6x, core_loc6x

niche_density_tables6 = {}
for level6x, counts6x in [("core", core_counts6x), ("patient", patient_counts6x)]:
    table6x = niche_band_tables6[level6x]
    den6x = table6x.iloc[np.repeat(np.arange(len(table6x)), len(type_cols6x))].reset_index(drop=True)
    for j6x, col6x in enumerate(["annotation", "celltype"]):
        labels6x = pd.Categorical([pair6x[j6x] for pair6x in type_cols6x])
        den6x[col6x] = pd.Categorical.from_codes(np.tile(labels6x.codes, len(table6x)), categories=labels6x.categories)
    den6x["n_cells"] = np.where(den6x.n_pixels.notna(), counts6x.ravel(), np.nan)
    den6x["density_cells_mm2"] = den6x.n_cells / den6x.area_mm2.where(den6x.area_mm2 > 0)
    den6x["fraction"] = den6x.n_cells / den6x.n_all.where(den6x.n_all > 0)
    den6x["curve_density"] = den6x.density_cells_mm2.where(den6x.use_for_curve)
    niche_density_tables6[level6x] = den6x
core_niche_density = niche_density_tables6["core"]
patient_niche_density = niche_density_tables6["patient"]
del counts6x, core_counts6x, patient_counts6x, cube6x, pooled6x, part6x, cells6x, px6x
print("全部 Niche（含未分配）", nc6x, "每个 Niche 分带", B,
      "芯级密度行数", len(core_niche_density), "患者级密度行数", len(patient_niche_density))


# %% 6B.9  结果写回 adata_sp，并在本次目录另存 H5AD、地图、CSV 和参数
# 有原稿的同名距离列时先备份一次。重新运行本节会刷新本次距离字段，不覆盖第五部分文件。
if "tumor_signed_boundary_um" in obs and "spatial_signed_distance" not in adata_sp.uns and "spatial_distance" not in adata_sp.uns:
    if "tumor_signed_boundary_um_original" in obs:
        raise ValueError("已存在两列旧距离，请先为旧结果选定唯一列名")
    obs["tumor_signed_boundary_um_original"] = obs["tumor_signed_boundary_um"].copy()
adata_sp.uns["spatial_signed_distance"] = signed6
obs["tumor_signed_boundary_um"] = sd_all
obs["tumor_boundary_band"] = pd.Categorical.from_codes(cell_band, categories=band_labels, ordered=True)
obs["sa_in_distance_scope"] = cell_scope
tables6 = dict(bands=band_def, partition_qc=partition_qc6, core_qc=core_meta, patient_qc=patient_meta,
    partition_bands=partition_bands, core_bands=core_bands, patient_bands=patient_bands, spot_bands=spot_bands,
    partition_density=partition_density, core_density=core_density, patient_density=patient_density,
    profiles=profiles, profile_n=profile_n)
tables6.update(core_niche_bands=core_niche_bands, patient_niche_bands=patient_niche_bands,
               core_niche_density=core_niche_density, patient_niche_density=patient_niche_density)
manifest6 = dict(run_id=run_id6, grid_id=grid_id4, region_run_id=run_id5, grid_um=grid_um, pixel_mm2=pixel_mm2,
    stage="6B", signed_run_id=signed_run_id, segmentation_id=segmentation_id, niche_run_id=run_id4b,
    niche_tables="All pixel niches including Unassigned and tails. Same area rule as the primary tables.",
    scope=scope_name, celltype_keys=CELLTYPE_KEYS, band_edges_um=edges.tolist(), band_labels=band_labels,
    min_band_area_mm2=MIN_BAND_AREA_MM2, profile_unit=PROFILE_UNIT,
    method=cfg6a["method"], cell_rule=cfg6a["cell_rule"],
    endpoint_rule="Left-closed right-open, last main band includes upper endpoint. Tails excluded from plots.",
    aggregation="Sum counts and area before density within platform and unit. Median, IQR for n>=2. No tests.",
    n_obs=N, n_defined_cells=int(np.isfinite(sd_all).sum()), n_in_scope=int(cell_scope.sum()),
    versions={"python": platform.python_version(), **{p: metadata.version(p) for p in
              ["anndata", "numpy", "pandas", "scipy", "matplotlib", "h5py"]}})
manifest_json6 = json.dumps(manifest6, ensure_ascii=False, indent=2)
sg6 = dict(grid_id=grid_id4, region_run_id=run_id5, run_id=run_id6, manifest_json=manifest_json6,
    stage="6B", signed_run_id=signed_run_id, segmentation_id=segmentation_id, niche_run_id=run_id4b,
    scope=scope_name, profile_unit=PROFILE_UNIT, grid_um=grid_um, pixel_mm2=pixel_mm2,
    min_band_area_mm2=float(MIN_BAND_AREA_MM2), band_edges_um=edges, maps_npz=maps6)
for name, table in tables6.items():
    table.to_csv(OUT_DISTANCE / f"{name}.csv", index=False, na_rep="NA")
    frame = table.copy(deep=False)
    frame.index = frame.index.astype(str)
    for col in frame.select_dtypes(include=["object", "string"]).columns:
        frame[col] = pd.Categorical(frame[col])
    sg6[name] = frame
adata_sp.uns["spatial_distance"] = sg6
(OUT_DISTANCE / "manifest.json").write_text(manifest_json6, encoding="utf-8")
DISTANCE_FILE = OUT_DISTANCE / "tumor_spatial_distance.h5ad"
with TemporaryDirectory(dir=OUT_DISTANCE) as tmp:
    target = Path(tmp) / DISTANCE_FILE.name
    if hasattr(getattr(ad, "settings", None), "allow_write_nullable_strings"):
        with ad.settings.override(allow_write_nullable_strings=True):
            adata_sp.write_h5ad(target, compression="gzip")
    else:
        adata_sp.write_h5ad(target, compression="gzip")
    target.replace(DISTANCE_FILE)
print("已保存", DISTANCE_FILE)


# %% 6B.10  本节绘图设置。只改图时，可从已保存的第六部分 adata_sp 和项目 color_maping 开始
from io import BytesIO
from pathlib import Path
import json
import warnings
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.backends.backend_agg import RendererAgg
from matplotlib.lines import Line2D

# 已重启时，先将 6B 的 tumor_spatial_distance.h5ad 读入 adata_sp 并恢复 color_maping。
# 仅人工示例在本段前设 SIMULATED6 = True。运行到第六部分保存后可直接作图。
if "adata_sp" not in globals() or "color_maping" not in globals():
    raise NameError("请先载入 6B 结果并恢复项目 color_maping")
adata_sp, color_maping = globals()["adata_sp"], globals()["color_maping"]
simulated6 = bool(globals().get("SIMULATED6", False))
grid6 = adata_sp.uns["spatial_grid"]
regions6 = adata_sp.uns["spatial_regions"]
s6 = adata_sp.uns["spatial_distance"]
if (s6["region_run_id"] != regions6["run_id"] or s6["grid_id"] != grid6["grid_id"]
        or regions6["niche_run_id"] != grid6["run_id"] or s6["grid_id"] != regions6["grid_id"]
        or adata_sp.n_obs != s6["partition_qc"]["n_input"].sum()):
    raise ValueError("请使用同一轮未筛选的 4B、5B 和 6B 完整结果")

FONT_FILES = globals().get("FONT_FILES", ())  # 可填入本机授权的 Arial 常规、粗体文件
SHOW_PLOTS = globals().get("SHOW_PLOTS", True)
for file in FONT_FILES:
    font_manager.fontManager.addfont(str(Path(file).expanduser()))
fonts = {f.name for f in font_manager.fontManager.ttflist}
face = next(f for f in ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"] if f in fonts)
draft = face not in ("Arial", "Helvetica")
# 已重新读回第六部分 H5AD 时，允许设定独立目录。默认接在计算目录，空白内核写入当前路径的 06_redraw。
RENDER_DIR = Path(globals().get("OUT_DISTANCE", "06_redraw"))  # 可改成 Path(".../new_figures")
FIG_DISTANCE = RENDER_DIR / ("figures_draft" if draft else "figures")
FIG_DISTANCE.mkdir(parents=True, exist_ok=True)
if draft:
    warnings.warn(f"未找到 Arial/Helvetica，{face} 仅用于校样。设置 FONT_FILES 后从 6B.10 重画")
rc_distance6 = {"font.family": face, "font.size": 6.5, "axes.labelsize": 7.5, "axes.titlesize": 7.5,
    "axes.grid": False, "axes.linewidth": .5, "axes.spines.top": False, "axes.spines.right": False,
    "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "xtick.direction": "out", "ytick.direction": "out",
    "xtick.major.size": 2.5, "ytick.major.size": 2.5, "xtick.major.width": .5, "ytick.major.width": .5,
    "figure.facecolor": "white", "axes.facecolor": "white", "savefig.facecolor": "white",
    "savefig.transparent": False, "savefig.bbox": None, "legend.frameon": False, "legend.fontsize": 6.25,
    "pdf.fonttype": 42, "ps.fonttype": 42, "pdf.use14corefonts": False,
    "text.usetex": False, "text.parse_math": False, "axes.labelpad": 1.7,
    "xtick.major.pad": 2, "ytick.major.pad": 2, "figure.dpi": 144}


# %% 6B.10a  仅封装本节共用的导出和质检
def save_distance_figure(fig, stem, source, qc, combined):
    out = FIG_DISTANCE / stem
    if simulated6:
        fig.text(1 - 1.5 / (fig.get_figwidth() * 25.4), 1 - .7 / (fig.get_figheight() * 25.4),
                 "Simulated", color="#515151", fontsize=6, ha="right", va="top")
    source = source.copy(deep=False)
    source["simulated"] = simulated6
    renderer = RendererAgg(int(fig.bbox.width), int(fig.bbox.height), fig.dpi)
    fig.draw(renderer)
    texts, risks, legends = list(fig.texts), [], list(fig.legends)
    for ax in fig.axes:
        texts.extend([ax.title, *ax.texts])
        if ax.get_legend() is not None:
            legends.append(ax.get_legend())
        if not ax.axison:
            continue
        texts.extend([ax.xaxis.label, ax.yaxis.label])
        for axis in [ax.xaxis, ax.yaxis]:
            low, high = sorted(axis.get_view_interval())
            ticks = [t.label1 for t in axis.get_major_ticks() if low - 1e-9 <= t.get_loc() <= high + 1e-9
                     and t.label1.get_visible() and t.label1.get_text()]
            texts.extend(ticks)
            boxes = [t.get_window_extent(renderer) for t in ticks]
            if any(a.overlaps(b) for a, b in zip(boxes, boxes[1:])):
                risks.append("相邻刻度重叠")
    for legend in legends:
        texts.extend(legend.get_texts())
    boxes = [t.get_window_extent(renderer) for t in legends]
    if any(a.overlaps(b) for i, a in enumerate(boxes) for b in boxes[i + 1:]):
        risks.append("图例之间重叠")
    texts = [t for t in texts if t.get_visible() and t.get_text()]
    # 同一行图题与有效样本量的重叠风险，尤其留意长分组名称。
    labels = [t.get_window_extent(renderer) for t in fig.texts if t.get_visible() and t.get_text()]
    if any(a.overlaps(b) for i, a in enumerate(labels) for b in labels[i + 1:]):
        risks.append("图题、组名或样本数重叠，请缩短显示名或调整位置")
    pts = [t.get_fontsize() for t in texts]
    for t in [*texts, *legends]:
        box = t.get_window_extent(renderer)
        if min(box.xmin, box.ymin) < -1 or box.xmax > fig.bbox.xmax + 1 or box.ymax > fig.bbox.ymax + 1:
            risks.append("检查文字或图例出界")
    for legend in legends:
        bb = legend.get_window_extent(renderer)
        if any(bb.overlaps(t.get_window_extent(renderer)) for t in texts if t not in legend.get_texts()):
            risks.append("检查图例和图中文字间距")
    grid = adata_sp.uns["spatial_grid"]
    report = dict(qc, grid_id=str(grid["grid_id"]), run_id=str(adata_sp.uns["spatial_distance"]["run_id"]),
        simulated=simulated6, region_run_id=str(regions6["run_id"]), niche_run_id=str(grid["run_id"]),
        segmentation_id=str(regions6["segmentation_id"]),
        signed_run_id=str(adata_sp.uns.get("spatial_signed_distance", {}).get("run_id", "")),
        source_rows=len(source), grid_um=float(grid["grid_um"]),
        size_mm=(fig.get_size_inches() * 25.4).round(3).tolist(), font=face, font_pt=[min(pts), max(pts)],
        draft_font=draft, png_dpi=600, outliers_removed=0, layout_warnings=sorted(set(risks)),
        rotations_deg=sorted({float(t.get_rotation()) for t in texts if t.get_rotation()}),
        method="描述性空间表征，未做组间检验或 FDR 校正")
    if risks:
        warnings.warn(stem + " / " + str(report["layout_warnings"]))
    for suffix in [".pdf", ".png"]:
        fig.savefig(out.with_suffix(suffix), dpi=600, bbox_inches=None)
    source.to_csv(out.with_suffix(".csv"), index=False, na_rep="NA")
    out.with_suffix(".qc.json").write_text(json.dumps(report, ensure_ascii=False, indent=2, default=str), encoding="utf-8")
    print(stem, report["size_mm"], "mm", report["font_pt"], "pt", report["layout_warnings"])
    if combined and SHOW_PLOTS:
        plt.show()
    plt.close(fig)


# %% 6B.11  曲线选项。绘图仅读取已保存的结果。改 PLOT_NICHE6、PROFILE_UNIT6 或 PLOT_TYPES 后运行 6B.11 和 6B.11a
import re
from matplotlib.ticker import MaxNLocator
PLOT_NICHE6 = None  # 默认沿用 6B 的 PROFILE_NICHE。另填 "CN_02" 等直接切换曲线，不会改变 07–09 的输入
PROFILE_UNIT6 = str(s6["profile_unit"])  # "patient" 或 "core"
PLOT_ANNOTATION = None  # 自动优先原稿的 cellanno_l2 中的 myoCAF / iCAF。也可指定 "celltype"
PLOT_TYPES = None       # 例如 ["myoCAF","iCAF"]，或 ["T_cell","Myeloid"]。只影响展示
GROUP_ORDER = ["AC", "NEC", "Stemness"]
if PROFILE_UNIT6 not in ("patient", "core"):
    raise ValueError("请选择 patient 或 core")
if PLOT_NICHE6 is None:
    dens6 = s6[PROFILE_UNIT6 + "_density"]
    plot_scope6 = str(s6["scope"])
else:
    labels6 = list(grid6["niche_labels"])
    if PLOT_NICHE6 not in labels6:
        raise ValueError(f"请从 4B 的 Niche 名称中选择，当前可选 {labels6}")
    table6 = PROFILE_UNIT6 + "_niche_density"
    if table6 not in s6:
        raise KeyError(f"未保存 {table6}，请先完成 6B 的 Niche 分带统计")
    dens6 = s6[table6].loc[s6[table6].niche.eq(PLOT_NICHE6)]
    plot_scope6 = str(PLOT_NICHE6)
if isinstance(PLOT_TYPES, str):
    PLOT_TYPES = [PLOT_TYPES]
types6 = dens6[["annotation", "celltype"]].drop_duplicates()
caf6 = [t for t in ["myoCAF", "iCAF"] if t in types6.loc[types6.annotation.eq("cellanno_l2"), "celltype"].tolist()]
auto6 = PLOT_ANNOTATION is None
ann6 = ("cellanno_l2" if caf6 else "celltype") if auto6 else PLOT_ANNOTATION
available6 = types6.loc[types6.annotation.eq(ann6), "celltype"].tolist()
if PLOT_TYPES is None:
    plot_types6 = caf6 if auto6 and caf6 else [t for t in available6 if str(t).upper() != "UNKNOWN"]
    plot_types6 = plot_types6 or available6
else:
    plot_types6 = list(dict.fromkeys(PLOT_TYPES))
if len(dens6) and (not plot_types6 or not set(plot_types6).issubset(available6)):
    raise ValueError(f"请指定匹配的注释层级和名称。{ann6} 可用类型为 {available6}")
# 默认按原表顺序。不同平台独立作图，同一类型的纵轴范围对齐。
raw6 = dens6.loc[dens6.main_band & dens6.n_pixels.notna() & dens6.annotation.eq(ann6)
                 & dens6.celltype.isin(plot_types6)].copy()
join6 = ["tech_std", "group", "annotation", "celltype", "band_id"]
if PLOT_NICHE6 is None:
    group6 = s6["profiles"]
    group6 = group6.loc[group6.unit.eq(PROFILE_UNIT6) & group6.annotation.eq(ann6) & group6.celltype.isin(plot_types6)]
else:
    # 与 6B.7 的汇总规则一致。每个独立样本在每个分带贡献最多一条密度记录。
    g6 = raw6.groupby(join6, observed=True, sort=True, dropna=False)["curve_density"]
    group6 = g6.agg(n_units="size", n="count", median="median")
    group6["q25"], group6["q75"] = g6.quantile(.25), g6.quantile(.75)
    group6.loc[group6.n < 2, ["q25", "q75"]] = np.nan
    group6 = group6.reset_index()
raw6 = raw6.merge(group6[join6 + ["median", "q25", "q75", "n", "n_units"]],
                  on=join6, how="left", validate="many_to_one")
if raw6["n"].isna().any():
    raise ValueError("密度与分带汇总匹配失败，请核对 6B 的分析单位、注释及版本")
raw6["unit"] = PROFILE_UNIT6
techs6 = sorted(raw6.tech_std.unique().tolist())
levels6 = raw6.group.unique().tolist()
groups6 = [k for k in GROUP_ORDER if k in levels6] + sorted(set(levels6) - set(GROUP_ORDER))
name6 = {g: g or ("All" if len(groups6) == 1 else "Unknown") for g in groups6}
palette6 = {str(k).strip().casefold(): v for k, v in color_maping.items()}
if len(palette6) != len(color_maping):
    raise ValueError("color_maping 含忽略大小写或空白后重复的键")
# 缺少分组时只画一个总体。部分缺失则以 Unknown 单列，颜色均取项目原表。
colors6 = {}
for label in groups6:
    key6 = label.strip().casefold() if label else ("other" if len(groups6) == 1 else "unknown")
    if key6 not in palette6:
        raise KeyError(f"请在 color_maping 补充分组 {label!r} 的项目配色后重画")
    colors6[label] = palette6[key6]
print("绘图单位", PROFILE_UNIT6, "范围", plot_scope6, "注释", ann6, "展示类型", plot_types6)
print("平台", techs6, "分组配色", colors6)
if raw6.empty or not raw6.use_for_curve.any():
    print("没有达到面积门槛的主带，跳过曲线。请查阅 partition_qc、core_qc 和各层的分带表")


# %% 6B.11a  绝对密度曲线。点为带中点，线为组中位数，阴影为 IQR。原始样本点不做水平抖动
edges6 = np.asarray(s6["band_edges_um"], dtype=float)
mid6 = (edges6[:-1] + edges6[1:]) / 2
lo6, hi6 = edges6[0], edges6[-1]
span6 = hi6 - lo6
unit6 = "patients" if PROFILE_UNIT6 == "patient" else "cores"
tech_label6 = {"cosmx": "CosMx", "xenium": "Xenium"}
# 单图宽 88 mm，拼版宽 180 mm。按细胞类型再按平台排列。每页最多四图。
shown6 = raw6.loc[raw6.curve_density.notna(), ["celltype", "tech_std"]]
panels = [(ct, tech) for ct in plot_types6 for tech in techs6
          if ((shown6.celltype == ct) & (shown6.tech_std == tech)).any()]
pages = [[v] for v in panels] + [panels[i:i + 4] for i in range(0, len(panels), 4)]
with mpl.rc_context(rc_distance6):
    for page_no, items in enumerate(pages):
        combined = page_no >= len(panels)
        if combined and len(items) == 1:
            continue
        nc6 = 2 if len(items) > 1 else 1
        nr6 = (len(items) + nc6 - 1) // nc6
        width6 = 180 if nc6 == 2 else 88
        pw6 = width6 / nc6
        ph6 = 60.5 + 3.45 * max(2, max(raw6.groupby("tech_std", observed=True).group.nunique()))  # 微调每行高度。下方为各组有效 n
        height6 = nr6 * ph6 + (3 if simulated6 else 0)
        fig = plt.figure(figsize=(width6 / 25.4, height6 / 25.4), layout="none")
        sources6, details6 = [], []
        for q, (ct, tech) in enumerate(items):
            x0, y0 = (q % nc6) * pw6, (nr6 - 1 - q // nc6) * ph6
            left6, aw6 = x0 + 15.5, pw6 - 18.5
            bottom6, ah6 = y0 + ph6 - 47.5, 39
            ax = fig.add_axes([left6 / width6, bottom6 / height6, aw6 / width6, ah6 / height6])
            s = raw6.loc[raw6.celltype.eq(ct) & raw6.tech_std.eq(tech)].copy()
            s["panel"] = "ABCD"[q]
            s["color"] = s.group.astype(str).map(colors6)
            sources6.append(s)
            title6 = str(ct).replace("_", " ")
            ttl = tech_label6.get(str(tech).lower(), str(tech)) + "  ·  " + unit6
            if plot_scope6 != "all_tissue":
                ttl += "  ·  " + plot_scope6
            if combined:
                fig.text((x0 + 1) / width6, (y0 + ph6 - 1.2) / height6, "ABCD"[q], va="top", weight="bold", fontsize=8.5)
            fig.text(left6 / width6, (y0 + ph6 - 1.6) / height6, title6, va="top", fontsize=7.5, weight="bold")
            fig.text((left6 + aw6) / width6, (y0 + ph6 - 1.8) / height6, ttl, ha="right", va="top", fontsize=6.5, color="#474747")
            ax.axvline(0, color="#676767", ls=(0, (3, 2.4)), lw=.35, zorder=0)
            ax.set_xlim(lo6, hi6)
            # 默认六带使用真实中点刻度和逐带 n。更细的分带使用稀疏刻度，精确 n 仍见 CSV。
            ticks6 = np.sort(np.r_[mid6, 0.])
            exact6 = (len(mid6) <= 10 and np.diff(ticks6).min() * aw6 / span6 >= 3.35
                      and (mid6[0] - lo6) * aw6 / span6 >= 5)
            if exact6:
                ax.set_xticks(ticks6)
            else:
                ax.xaxis.set_major_locator(MaxNLocator(nbins=6))
            ax.set_xlabel("Signed distance to nest boundary (µm)", labelpad=2)
            ax.set_ylabel("Cell density (cells/mm²)", labelpad=2)
            ax.tick_params(pad=1.8)
            ax.yaxis.set_major_locator(MaxNLocator(nbins=4, min_n_ticks=2))
            upper = raw6.loc[raw6.celltype.eq(ct), "curve_density"].max()
            peak6 = float(upper) if pd.notna(upper) and upper > 0 else 1.
            # 轴下方留出标记半径，避免真实零点被横轴覆盖。计数和密度均不作偏移。
            ax.set_ylim(-.035 * peak6, 1.08 * peak6)
            # n=1 时只显示观测值。缺失带以 NaN 断开，禁止跨带插补或平滑。
            band_n = {}
            for j, g in enumerate([k for k in groups6 if k in s.group.values]):
                r = s.loc[s.group.eq(g)]
                stats6 = r.drop_duplicates("band_id").set_index("band_id").reindex(np.arange(1, len(mid6) + 1))
                c = colors6[g]
                med = stats6["median"].where(stats6.n >= 2).to_numpy(float)
                n6 = stats6.n.fillna(0).to_numpy(int)
                band_n[name6[g]] = n6.tolist()
                lower, upper_q = stats6.q25.to_numpy(float), stats6.q75.to_numpy(float)
                ax.fill_between(mid6, lower, upper_q, color=c, alpha=.16, linewidth=0, zorder=1)
                pts = r.loc[r.curve_density.notna()]
                if len(pts):
                    ax.scatter(pts.mid_um, pts.curve_density, s=6, color=c, alpha=.45, lw=0, clip_on=False,
                               rasterized=len(s) > 5000, zorder=2)
                marker = ["o", "s", "^", "D", "v"][groups6.index(g) % 5]
                ax.plot(mid6, med, marker=marker, lw=.85, ms=3.3, color=c, mec="#333333", mew=.22,
                        solid_capstyle="round", clip_on=False, zorder=3)
                # 每个 n 与带中点对齐。保留零样本列，避免把无可测组织解读为密度 0。
                yy = (bottom6 - 13.0 - j * 3.45) / height6
                fig.add_artist(Line2D([(x0 + 1.5) / width6, (x0 + 6) / width6], [yy, yy], color=c, lw=.85, transform=fig.transFigure))
                fig.add_artist(Line2D([(x0 + 3.75) / width6], [yy], marker=marker, ms=3.1, color=c, mec="#333333",
                                      mew=.22, transform=fig.transFigure))
                text6 = name6[g] + (", n" if exact6 else f"  (n = {n6.min()}–{n6.max()} across bands)")
                fig.text((x0 + 7) / width6, yy, text6, fontsize=6.2, va="center")
                if exact6:
                    for m, nval in zip(mid6, n6):
                        fig.text((left6 + aw6 * (m - lo6) / span6) / width6, yy, str(nval), va="center", ha="center",
                                 fontsize=6.2, color="#202020" if nval else "#808080")
            details6.append(dict(tech_std=str(tech), celltype=str(ct), n=band_n))
        source6 = pd.concat(sources6, ignore_index=True)
        source6 = source6[[k for k in ["panel", "tech_std", "unit", "patient_id", "core_uid", "core_id", "n_cores", "group",
            "distance_status", "scope", "niche", "color", "annotation", "celltype", "band_id", "band", "lo_um", "hi_um", "mid_um", "n_pixels",
            "area_mm2", "n_all", "n_cells", "density_cells_mm2", "use_for_curve", "curve_density", "n", "n_units",
            "median", "q25", "q75"] if k in source6]]
        key6 = re.sub(r"[^\w-]+", "_", f"{plot_scope6}_{ann6}_{PROFILE_UNIT6}")
        tag6 = f"page{page_no - len(panels) + 1:02d}_all" if combined else f"{page_no + 1:02d}_{tech}_{ct}"
        stem6 = f"Fig6B_01_{key6}_" + re.sub(r"[^\w-]+", "_", tag6)
        qc6 = dict(unit=PROFILE_UNIT6, scope=plot_scope6, annotation=ann6, panels=details6,
            mid_um=mid6.tolist(), min_band_area_mm2=float(s6["min_band_area_mm2"]),
            encoding="All measured sample dots. Median line and IQR for n>=2 only. No smoothing. Gaps stay open.",
            colors={name6[g]: mpl.colors.to_hex(v) for g, v in colors6.items()},
            n_not_used=int((~source6.use_for_curve).sum()), n_zero_area=int(source6.area_mm2.eq(0).sum()))
        save_distance_figure(fig, stem6, source6, qc6, combined or (len(panels) % 4 == 1 and page_no == len(panels) - 1))


# %% 6B.12  可选空间质检。在同一分区对照像素距离与细胞距离，直接读回第四至六部分的结果
from matplotlib.collections import LineCollection
from matplotlib.patches import Patch

distance6 = s6
parts6 = regions6["partition_qc"]
dqc6 = distance6["partition_qc"]
ok6 = dqc6.loc[dqc6["distance_status"].eq("ok"), "partition_id"]
parts6 = parts6.loc[parts6["status"].eq("ok") & parts6["n_nest_pixels"].gt(0) & parts6["partition_id"].isin(ok6)]
SHOW_PART6 = str(parts6.nlargest(1, "n_nest_pixels").iloc[0].partition_id) if len(parts6) else None  # 可指定 "P000001"
LIMIT6 = 100.0       # µm，仅调整地图色标，不影响分带、曲线及导出的原值
FADE_FAR6 = True     # 超出 ±LIMIT6 的远端区域以灰色保留组织形状。改 False 则统一截为两端颜色
with mpl.rc_context(rc_distance6):
    if SHOW_PART6 is None:
        print("本次没有可计算癌巢距离的分区，跳过空间质检图。")
    else:
        if SHOW_PART6 not in parts6["partition_id"].values or not 0 < LIMIT6 < np.inf:
            raise ValueError("请选含癌巢的有效分区，并设置有限正数 LIMIT6")
        print(parts6.loc[parts6.partition_id.eq(SHOW_PART6),
            ["partition_id", "tech_std", "core_id", "partition", "n_nests", "n_nest_pixels"]].to_string(index=False))
        if distance6["grid_id"] != grid6["grid_id"] or distance6["region_run_id"] != regions6["run_id"]:
            raise ValueError("距离结果与当前网格或区域版本不符")
        with np.load(BytesIO(grid6["maps_npz"][SHOW_PART6].tobytes()), allow_pickle=False) as m:
            if m["grid_id"].item() != grid6["grid_id"] or m["partition_id"].item() != SHOW_PART6:
                raise ValueError("第四部分分区或网格版本不符")
            origin6, g6, tissue6 = m["origin_xy_um"], float(m["grid_um"].item()), m["tissue"].astype(bool)
        with np.load(BytesIO(regions6["maps_npz"][SHOW_PART6].tobytes()), allow_pickle=False) as m:
            if (m["grid_id"].item() != grid6["grid_id"] or m["partition_id"].item() != SHOW_PART6
                    or m["run_id"].item() != regions6["run_id"]):
                raise ValueError("第五部分分区、网格或区域版本不符")
            comp6 = m["compartment"]
        with np.load(BytesIO(distance6["maps_npz"][SHOW_PART6].tobytes()), allow_pickle=False) as m:
            if m["partition_id"].item() != SHOW_PART6 or any(m[k].item() != distance6[k] for k in ("grid_id", "region_run_id", "run_id")):
                raise ValueError("第六部分分区或距离版本不符")
            dmap6 = m["signed_um"]
        if (not np.array_equal(tissue6, comp6 > 0) or dmap6.shape != tissue6.shape
                or np.any(np.isfinite(dmap6[~tissue6])) or not (dmap6[comp6 == 1] < 0).all()
                or not (dmap6[comp6 == 2] > 0).all()):
            raise ValueError("地图形状、组织掩膜或癌巢内外符号不一致")
        obs6 = adata_sp.obs
        selected6 = obs6["sa_partition"].eq(SHOW_PART6)
        if int(selected6.sum()) != int(parts6.loc[parts6.partition_id.eq(SHOW_PART6), "n_input"].iloc[0]):
            raise ValueError("该分区细胞数已改变，请使用未筛选的 adata_sp")
        selected6 &= obs6["sa_in_tissue"]
        xy6 = adata_sp.obsm["spatial_um"][selected6.to_numpy()]
        dcell6 = obs6.loc[selected6, "tumor_signed_boundary_um"].to_numpy(dtype=float, na_value=np.nan)
        ij6 = (obs6.loc[selected6, "sa_iy"].to_numpy(dtype=int), obs6.loc[selected6, "sa_ix"].to_numpy(dtype=int))
        if (not tissue6[ij6].all() or not np.allclose(dcell6, dmap6[ij6], rtol=1e-6, atol=1e-8, equal_nan=True)):
            raise ValueError("细胞距离与其第四部分归属像素的距离不符，请核对 adata_sp 版本及行顺序")
        ny6, nx6 = tissue6.shape
        x06, y06 = origin6
        extent6 = [x06, x06 + nx6 * g6, y06, y06 + ny6 * g6]

        # 黑线逐边复现第五部分原始像素外轮廓（包括紧邻空白的部分），不平滑、不重画掩膜。
        y, x = np.nonzero(np.diff(np.pad(comp6 == 1, ((0, 0), (1, 1))), axis=1))
        v6 = np.column_stack([x, y])
        y, x = np.nonzero(np.diff(np.pad(comp6 == 1, ((1, 1), (0, 0))), axis=0))
        h6 = np.column_stack([x, y])
        outline6 = origin6 + g6 * np.concatenate([np.stack([v6, v6 + [0, 1]], 1), np.stack([h6, h6 + [1, 0]], 1)])

        # Source Data。每个组织像素记录行列号和未截断值，像素中心为 origin + (index + 0.5) × grid_um。
        iy6, ix6 = np.nonzero(tissue6)
        src_px6 = pd.DataFrame(dict(layer="pixels", iy=iy6, ix=ix6, compartment=comp6[iy6, ix6], signed_um=dmap6[iy6, ix6]))
        src_cell6 = pd.DataFrame(dict(layer="cells", cell_id=obs6.index[selected6], x_um=xy6[:, 0], y_um=xy6[:, 1], signed_um=dcell6))
        src_edge6 = pd.DataFrame(dict(layer="outline", x_um=outline6[:, 0, 0], y_um=outline6[:, 0, 1],
                                      x_end_um=outline6[:, 1, 0], y_end_um=outline6[:, 1, 1]))
        # 对称增强调色板靠近边界的浅色段，0 严格纯白。数值、色条坐标和刻度保持线性。
        base6 = mpl.colors.LinearSegmentedColormap.from_list("GNEC_diverging", ["#2166AC", "#FFFFFF", "#B2182B"], N=1025)
        t6 = np.linspace(-1, 1, 257)
        cmap6 = mpl.colors.ListedColormap(base6(.5 + .5 * np.sign(t6) * np.sqrt(np.abs(t6))))
        norm6 = mpl.colors.Normalize(-LIMIT6, LIMIT6, clip=not FADE_FAR6)
        far6 = "#DEDEDE"
        if FADE_FAR6:
            cmap6.set_under(far6)
            cmap6.set_over(far6)
        cmap6.set_bad("white")
        size6 = 4 if len(xy6) <= 5000 else .6  # 快调，细胞散点面积 pt²
        scale6 = 100 if nx6 * g6 >= 300 else (25 if nx6 * g6 >= 75 else 0.2 * nx6 * g6)
        items6 = [Line2D([], [], color="#252525", lw=.45, label="Nest outline")]
        if FADE_FAR6:
            items6.append(Patch(facecolor=far6, label=f"|d| > {LIMIT6:g} µm"))
        for panels6 in [[0], [1], [0, 1]]:
            paired6 = len(panels6) == 2
            pw6 = 90 if paired6 else 88
            width6 = pw6 * len(panels6)
            mh6 = min((pw6 - 5) * ny6 / nx6, pw6)
            height6 = mh6 + (28 if simulated6 else 25)
            fig = plt.figure(figsize=(width6 / 25.4, height6 / 25.4), layout="none")
            for pos, j in enumerate(panels6):
                ax = fig.add_axes([(pos * pw6 + 2.5) / width6, 19 / height6, (pw6 - 5) / width6, mh6 / height6])
                if j == 0:
                    ax.imshow(dmap6, origin="lower", extent=extent6, interpolation="none", cmap=cmap6, norm=norm6)
                else:
                    ax.scatter(*xy6.T, c=dcell6, cmap=cmap6, norm=norm6, s=size6, linewidths=.12,
                               edgecolors="#ADADAD", rasterized=len(xy6) > 5000)
                ax.add_collection(LineCollection(outline6, colors="#252525", linewidths=.35, rasterized=len(outline6) > 5000))
                ax.set(xlim=extent6[:2], ylim=extent6[2:], aspect="equal")
                ax.set_axis_off()
                ax.set_title(["Tissue pixels", "Cell centroids"][j], pad=2)
                ax.plot([.01, .01 + scale6 / (nx6 * g6)], [-2.5 / mh6] * 2, transform=ax.transAxes, color="black",
                        lw=1, solid_capstyle="butt", clip_on=False)
                ax.text(.025 + scale6 / (nx6 * g6), -2.5 / mh6, f"{scale6:g} µm", transform=ax.transAxes, va="center", fontsize=6.5)
                if paired6:
                    fig.text((pos * pw6 + 1) / width6, 1 - .8 / height6, "AB"[j], weight="bold", fontsize=8.5, va="top")
                fig.legend(handles=items6, loc="center right", bbox_to_anchor=(((pos + 1) * pw6 - 2.5) / width6, 16.5 / height6),
                           ncol=2, handlelength=1.1, handletextpad=.45, borderaxespad=0)
            cax = fig.add_axes([.5 - 23 / width6, 6 / height6, 46 / width6, 2.5 / height6])
            cb = fig.colorbar(mpl.cm.ScalarMappable(norm=norm6, cmap=cmap6), cax=cax, orientation="horizontal",
                              ticks=np.linspace(-LIMIT6, LIMIT6, 5), extend="neither" if FADE_FAR6 else "both")
            cb.outline.set_linewidth(.35)
            cb.solids.set_rasterized(False)
            cb.solids.set_edgecolor("face")
            cb.solids.set_linewidth(.20)
            cb.ax.set_title("Signed distance to nest boundary (µm)", pad=2)
            layers6 = [src_px6 if j == 0 else src_cell6 for j in panels6]
            src6 = pd.concat([*layers6, src_edge6], ignore_index=True)
            src6["partition_id"], src6["grid_um"] = SHOW_PART6, g6
            src6["x0_um"], src6["y0_um"], src6["nx"], src6["ny"] = x06, y06, nx6, ny6
            src6["scale_bar_um"] = scale6
            stem6 = "Fig6B_02_" + SHOW_PART6 + "_" + ("both" if paired6 else ["pixels", "cells"][panels6[0]])
            qc6 = dict(partition_id=SHOW_PART6, n_tissue_pixels=len(iy6), n_tissue_cells=len(xy6),
                       n_missing_pixels=int(np.isnan(dmap6[tissue6]).sum()), n_missing_cells=int(np.isnan(dcell6).sum()),
                       n_beyond_pixels=int((abs(dmap6) > LIMIT6).sum()), n_beyond_cells=int((abs(dcell6) > LIMIT6).sum()),
                       palette="symmetric square-root RGB ramp, blue-white-red, 257 colors", color_limit_um=LIMIT6, beyond_limit="grey" if FADE_FAR6 else "clipped", scale_bar_um=float(scale6),
                       raster_map=0 in panels6, rasterized_cells=bool(1 in panels6 and len(xy6) > 5000))
            save_distance_figure(fig, stem6, src6, qc6, paired6)
