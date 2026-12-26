# %% 6A.1  只读 4A 底图和 5A 分割。也可直接承接已完成 5B 的 adata_sp
"""计算有符号距离并单独存档。独立运行无需 Niche、细胞类型、患者组别或色表。"""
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
from scipy import ndimage as ndi

# 重启时读入 5A 的完整 H5AD。若已有 5B，则可改为该轮的 tumor_spatial_regions.h5ad。
# OUT = Path("项目输出根目录")
# adata_sp = ad.read_h5ad("实际路径/tumor_spatial_segmentation.h5ad")
if "adata_sp" not in globals():
    raise NameError("请先准备拆分版 5A 或 5B 的完整 adata_sp")
adata_sp = globals()["adata_sp"]
if any(k in adata_sp.uns for k in ("spatial_distance", "spatial_nn", "spatial_nn_regions", "spatial_caf_t")):
    raise ValueError("当前对象已有 6B 或后续结果。只改分带请重跑 6B，重算距离请从 5A 或 5B 读入")
sg4 = adata_sp.uns.get("spatial_grid", {})
seg5 = adata_sp.uns.get("spatial_segmentation", {})
if sg4.get("stage") not in ("4A", "4B") or seg5.get("stage") != "5A":
    raise ValueError("需要 4A 的原网格与 5A 的癌巢掩膜。5A 检查点已同时保存这两层")
obs, N = adata_sp.obs, adata_sp.n_obs
grid_id4, segmentation_id = str(sg4["grid_id"]), str(seg5["run_id"])
grid_um, pixel_mm2 = float(sg4["grid_um"]), float(sg4["pixel_mm2"])
cfg4 = json.loads(sg4["manifest_json"])
cfg5a = json.loads(seg5["manifest_json"])
if (not np.isfinite(grid_um) or grid_um <= 0 or pixel_mm2 != grid_um**2 / 1e6
        or not (cfg4["geometry_id"] == grid_id4 == seg5["grid_id"] == cfg5a["grid_id"])
        or not (cfg4["grid_um"] == grid_um == cfg5a["grid_um"]) or segmentation_id != cfg5a["run_id"]):
    raise ValueError("4A 与 5A 的网格版本、掩膜版本或像素大小不一致")
part4 = sg4["partition_area"].reset_index(drop=True).copy()
part5a = seg5["partition_qc"].reset_index(drop=True).copy()
if (not N or adata_sp.is_view or adata_sp.isbacked or not obs.index.is_unique or obs.index.hasnans
        or N != part5a.n_input.sum() or not part4.partition_id.is_unique or not part5a.partition_id.is_unique
        or set(part5a.partition_id) != set(part4.partition_id)):
    raise ValueError("请使用 5A 或 5B 未筛选的完整内存对象，细胞 ID 须与底图一致")
part4 = part4.set_index("partition_id").loc[part5a.partition_id.tolist()].reset_index()
part_rows = obs.groupby("sa_partition", observed=True, sort=False).indices
xy = np.asarray(adata_sp.obsm["spatial_um"], dtype=float)
ix_all, iy_all = (obs[k].to_numpy(dtype=np.int64) for k in ("sa_ix", "sa_iy"))
inside = obs.sa_in_tissue.to_numpy(dtype=bool)
# AnnData 切片重排有时会删去未使用的分类（如本批恰好没有 unresolved）。
# 只还原 5A 约定的类别字典，不填补缺失值，不用新的顺序解释旧的整数编码。
comp_names = ["nest_proxy", "stroma_proxy", "unresolved"]
if not set(obs.sa_compartment.dropna().unique()).issubset(comp_names):
    raise ValueError("区域标签与 5A 不符")
if not isinstance(obs.sa_compartment.dtype, pd.CategoricalDtype) or obs.sa_compartment.cat.categories.tolist() != comp_names:
    obs["sa_compartment"] = pd.Categorical(obs.sa_compartment, categories=comp_names)
comp_all = obs.sa_compartment.cat.codes.to_numpy(dtype=np.int16) + 1
if (xy.shape != (N, 2) or not np.isfinite(xy).all() or obs.sa_partition.isna().any()
        or not (set(part_rows) == set(part5a.partition_id) == set(sg4["maps_npz"]) == set(seg5["maps_npz"]))
        or not np.array_equal(inside, comp_all > 0)):
    raise ValueError("分区、坐标、有效组织或区域编码与 4A、5A 不符")
part_index = pd.Index(part5a.partition_id).get_indexer(obs.sa_partition)
for field, src in [("core_uid", "sa_core_uid"), ("core_id", cfg4["core_key"]), ("tech_std", "tech_std"),
                   ("sample_std", "sample_std"), ("spatial_group", "spatial_group"),
                   ("partition", "spatial_partition"), ("tma_id", cfg4["tma_key"])]:
    if src and (not np.array_equal(part4[field].to_numpy(), part5a[field].to_numpy()) or
                not np.array_equal(obs[src].astype("string").str.strip().to_numpy(), part5a[field].to_numpy()[part_index])):
        raise ValueError(f"{src} 与原空间身份不符")
print("步长 µm", grid_um, "单像素 mm²", pixel_mm2, "独立分区", len(part5a), "细胞", N)


# %% 6A.2  分区内双向 EDT。直接读取癌巢并集，不新建网格、不分带、不裁切特定组织亚群
# 延续原版的离散距离定义。到最近异类像素中心的距离以 µm 计，内负、外正。
# 5 µm 网格在平直边界两侧相邻中心通常是 -5 和 +5 µm。0 代表概念边界。
# 细胞使用质心所在像素的值，同格共享距离。第七部分细胞间距离仍用原始微米质心。
signed_run_id = uuid4().hex
sd_all = np.full(N, np.nan, dtype=np.float64)
signed_maps6, geometry_rows = {}, []
for p, row in enumerate(part5a.itertuples(index=False)):
    pid = row.partition_id
    ids = part_rows[pid]
    ix, iy = ix_all[ids], iy_all[ids]
    # 与 4A 一致，按 ID 排序核对精确质心。输入行序可以改变。
    sorted_ids = ids[np.argsort(obs.index[ids].to_numpy(dtype=str), kind="stable")]
    digest = sha256("\0".join(obs.index[sorted_ids].to_numpy(dtype=str)).encode("utf-8"))
    digest.update(np.ascontiguousarray(xy[sorted_ids], dtype="<f8").tobytes())
    with np.load(BytesIO(sg4["maps_npz"][pid].tobytes()), allow_pickle=False) as m4, \
         np.load(BytesIO(seg5["maps_npz"][pid].tobytes()), allow_pickle=False) as m5:
        for m in (m4, m5):
            if (m["grid_id"].item() != grid_id4 or m["partition_id"].item() != pid
                    or m["core_uid"].item() != row.core_uid or m["grid_um"].item() != grid_um
                    or m["xy_id_sha256"].item() != digest.hexdigest()):
                raise ValueError(f"{pid} 芯号、网格、细胞 ID 或精确坐标与 4A、5A 不符")
        origin = m4["origin_xy_um"]
        if (m5["run_id"].item() != segmentation_id or not np.array_equal(origin, m5["origin_xy_um"])
                or not np.array_equal(origin, part4.loc[p, ["x0_um", "y0_um"]].to_numpy(float))):
            raise ValueError(f"{pid} 分割编号或原点已变")
        tissue, comp = m4["tissue"], m5["compartment"]
    ny, nx = tissue.shape
    if (comp.shape != tissue.shape or not np.array_equal(tissue, comp > 0)
            or (ny, nx) != (part4.at[p, "ny"], part4.at[p, "nx"]) or comp.min() < 0 or comp.max() > 3
            or tissue.sum() != row.n_pixels or row.n_pixels != part4.at[p, "n_pixels"]
            or len(ids) != row.n_input or int(inside[ids].sum()) != row.n_cells
            or not np.array_equal(np.floor((xy[ids] - origin) / grid_um), np.column_stack([ix, iy]))
            or np.any((ix < 0) | (iy < 0) | (ix >= nx) | (iy >= ny))
            or not np.array_equal(tissue[iy, ix], inside[ids]) or not np.array_equal(comp[iy, ix], comp_all[ids])):
        raise ValueError(f"{pid} 组织、分割、细胞位置或落格索引不一致")
    # 原稿的内侧 EDT 可找到组织外背景。组织外像素本身不参与分带或统计。
    tumor, stroma = comp == 1, comp == 2
    if (tumor.sum(), stroma.sum(), (comp == 3).sum()) != (row.n_nest_pixels, row.n_stroma_pixels, row.n_unresolved_pixels):
        raise ValueError(f"{pid} 分割计数与第五部分不符")
    status6 = str(row.status)
    if status6 == "ok" and not tumor.any():
        status6 = "no_nest"
    if status6 == "ok" and tumor.all():
        status6 = "no_background_in_raster"
    if status6 == "ok":
        signed = ndi.distance_transform_edt(~tumor) * grid_um
        signed[tumor] = -ndi.distance_transform_edt(tumor)[tumor] * grid_um
        signed[~(tissue & (tumor | stroma))] = np.nan
        if not ((signed[tumor] < 0).all() and (signed[stroma] > 0).all()):
            raise ValueError(f"{pid} 距离符号异常")
    else:
        signed = np.full(tissue.shape, np.nan)
    sd_all[ids] = signed[iy, ix]  # 同格细胞分别计数，距离一致。不会对细胞间距离做二次计算。
    # 邻近组织边缘可能受切片缺损影响。八邻域标记仅供复核，不默认删除。
    edge_px = tumor & ~ndi.binary_erosion(tissue, structure=np.ones((3, 3), bool), border_value=0)
    geometry_rows.append(dict(partition_id=pid, distance_status=status6,
        n_nest_edge_pixels=int(edge_px.sum()), n_defined_pixels=int(np.isfinite(signed).sum()),
        n_defined_cells=int(np.isfinite(sd_all[ids]).sum()),
        min_um=float(np.nanmin(signed)) if status6 == "ok" else np.nan,
        max_um=float(np.nanmax(signed)) if status6 == "ok" else np.nan))
    # 保存单个分区的完整图，并绑定网格、掩膜和坐标。无需建立逐像素长表。
    comp_hash = sha256(np.ascontiguousarray(comp, dtype=np.int8)).hexdigest()
    with BytesIO() as buf:
        np.savez_compressed(buf, signed_um=signed, origin_xy_um=origin, grid_um=grid_um, grid_id=grid_id4,
            run_id=signed_run_id, segmentation_id=segmentation_id, core_uid=row.core_uid, partition_id=pid,
            xy_id_sha256=digest.hexdigest(), compartment_sha256=comp_hash, distance_status=status6)
        signed_maps6[pid] = np.frombuffer(buf.getvalue(), dtype=np.uint8)
    del signed, tissue, comp, tumor, stroma, edge_px


# %% 6A.3  距离与组织外缘质检。无合格癌巢、全图无背景、未判定区域和组织外均保留 NA
geometry_qc = pd.DataFrame(geometry_rows)
ok6a = geometry_qc.distance_status.eq("ok").to_numpy()
if (not np.array_equal(np.isfinite(sd_all), ok6a[part_index] & np.isin(comp_all, [1, 2]))
        or (sd_all[comp_all == 1] >= 0).any() or (sd_all[comp_all == 2] <= 0).any()
        or not np.array_equal(geometry_qc.n_defined_pixels,
                              np.where(ok6a, part5a.n_nest_pixels + part5a.n_stroma_pixels, 0))
        or geometry_qc.n_defined_cells.sum() != np.isfinite(sd_all).sum()):
    raise ValueError("细胞距离符号、有效像素或细胞计数与 5A 不一致")
print(geometry_qc.to_string(index=False, max_rows=25))
if geometry_qc.n_nest_edge_pixels.sum():
    warnings.warn("部分癌巢紧邻组织外缘。原稿 EDT 可测到组织外侧背景，请结合分割图复核")
print("已定义距离的像素", int(geometry_qc.n_defined_pixels.sum()), "细胞", int(np.isfinite(sd_all).sum()),
      "无距离的细胞", int(np.isnan(sd_all).sum()))


# %% 6A.4  写入细胞距离与独立距离层。只改 Niche、带宽、分组或细胞亚型时复用这个存档
OUT_SIGNED = Path(globals().get("OUT", ".")) / "05_Boundary_distance" / f"signed_{signed_run_id[:8]}"
MAP_DIR6A = OUT_SIGNED / "maps"
MAP_DIR6A.mkdir(parents=True, exist_ok=False)
for pid, raw in signed_maps6.items():
    (MAP_DIR6A / f"{pid}.npz").write_bytes(raw.tobytes())
if "tumor_signed_boundary_um" in obs and "spatial_signed_distance" not in adata_sp.uns:
    if "tumor_signed_boundary_um_original" in obs:
        raise ValueError("检测到两列已有距离，请先核对原始数据的列名")
    obs["tumor_signed_boundary_um_original"] = obs["tumor_signed_boundary_um"].copy()
obs["tumor_signed_boundary_um"] = sd_all
cfg6a = dict(stage="6A", run_id=signed_run_id, grid_id=grid_id4, segmentation_id=segmentation_id,
    grid_um=grid_um, pixel_mm2=pixel_mm2, n_obs=N, n_defined_cells=int(np.isfinite(sd_all).sum()),
    n_defined_pixels=int(geometry_qc.n_defined_pixels.sum()),
    method="Per-partition union mask. Signed EDT to opposite pixel centers, inside negative, outside positive. "
           "Full-raster background for inner EDT. Evaluate only assigned tissue. No half-pixel correction.",
    cell_rule="Assign distance of the centroid-containing pixel, not a continuous point-to-contour distance.",
    versions={"python": platform.python_version(), **{p: metadata.version(p) for p in
              ["anndata", "numpy", "pandas", "scipy", "h5py"]}})
geometry_qc.to_csv(OUT_SIGNED / "geometry_qc.csv", index=False, na_rep="NA")
qc6a = geometry_qc.copy()
qc6a.index = qc6a.index.astype(str)
for col in ["partition_id", "distance_status"]:
    qc6a[col] = pd.Categorical(qc6a[col])
manifest6a = json.dumps(cfg6a, ensure_ascii=False, indent=2)
(OUT_SIGNED / "manifest.json").write_text(manifest6a, encoding="utf-8")
signed6 = dict(stage="6A", run_id=signed_run_id, grid_id=grid_id4, segmentation_id=segmentation_id,
               grid_um=grid_um, pixel_mm2=pixel_mm2, manifest_json=manifest6a,
               geometry_qc=qc6a, maps_npz=signed_maps6)
adata_sp.uns["spatial_signed_distance"] = signed6
DISTANCE_FILE_A = OUT_SIGNED / "tumor_spatial_signed_distance.h5ad"
with TemporaryDirectory(dir=OUT_SIGNED) as tmp:
    target = Path(tmp) / DISTANCE_FILE_A.name
    if hasattr(getattr(ad, "settings", None), "allow_write_nullable_strings"):
        with ad.settings.override(allow_write_nullable_strings=True):
            adata_sp.write_h5ad(target, compression="gzip")
    else:
        adata_sp.write_h5ad(target, compression="gzip")
    target.replace(DISTANCE_FILE_A)
print("6A 已保存", DISTANCE_FILE_A)
print("已经完成 5B 可直接进入 6B。若从 5A 提前做了测距，先完成 4B 和 5B，再进入 6B。")
