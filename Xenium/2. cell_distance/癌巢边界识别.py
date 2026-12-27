# %% 6A.0  癌巢边界有符号距离｜输入、输出、参数与运行导航
# ────────────────────────────────────────────────────────────────────────
# 本节回答“细胞或像素在癌巢的哪一侧，离边界多少 µm”。本节图片数为 0。
# 计算并保存    运行 6A.0 到 6A.4 的全部代码块，含 6A.1a 和 6A.3a。
# 快速查结果    重启后只运行 6A.0 和 6A.5，无需加载整份 adata_sp。
# 仅改分带      保留当前距离，转到 6B 设置 BAND_EDGES_UM。6A 不设置带宽。
# ────────────────────────────────────────────────────────────────────────
from pathlib import Path

# ① 输入。需要完整 4A 网格与 5A 分割，允许已经完成 4B、5B 或后续分析。
OUT = Path(globals().get("OUT", ".")).expanduser()  # 或直接填 Path(r"D:/Xenium")
MAIN_H5AD = OUT / "adata_sp.h5ad"
INPUT_H5AD = None           # None 优先接内存 adata_sp，重启后读 MAIN_H5AD。强制读盘可填 MAIN_H5AD

# ② 输出。每轮单独归档。仅在 6A.4 成功后才更新内存及根目录通用文件。
OUT_M6 = OUT / "05_Boundary_distance"
UPDATE_MAIN_6A = True       # False 只写历史并更新内存，保留原通用文件

# ③ 快速查表。只影响 6A.5，不影响测距或保存。
VIEW_H5AD_6A = None         # 默认查看最新 6A 历史存档。可填 MAIN_H5AD 或任意 6A 历史文件
VIEW_ROWS_6A = 12           # 分区质控表预览行数
VIEW_PART6A = None          # 例 "P000001"。填写后额外读取该分区的二维距离矩阵，不画图

# ④ 计算定义由上游决定，无需重设参数。步长、原点及组织范围继承 4A，癌巢掩膜继承 5A。
# 使用每个独立分区的全部癌巢并集，网格内双向欧氏距离变换（EDT），不作半像素校正。
# 负值为癌巢内，正值为间质。质心落在同一像素的细胞共享距离。0 是概念边界。
# 未判定组织、组织外、无合格癌巢或整张栅格均为癌巢时，对应距离为 NaN。

print("计算输入", INPUT_H5AD if INPUT_H5AD is not None else
      ("内存 adata_sp" if globals().get("adata_sp") is not None else MAIN_H5AD.resolve()))
print("历史目录", OUT_M6.resolve())
print("根目录文件", MAIN_H5AD.resolve(), "6A.4 完成后同步更新" if UPDATE_MAIN_6A else "保持原样")
print("分析内容    核对几何和分割 → 逐像素测距 → 质心取值 → 分区质控")
print("图片数量    0 张。maps/*.npz 是数值矩阵。分带统计和绘图在 6B 完成。")

# ── 分析与输出清单 ─────────────────────────────────────────────────────
# 6A.1–1a   核对网格编号、分割编号、芯号、空间身份、坐标和分区。
# 6A.2      计算像素有符号距离 signed_um[iy, ix]，再按质心所在像素赋给细胞。
# 6A.3      检查正负号、有效像素和细胞数、距离范围，以及癌巢是否接触组织外缘。
# 6A.3a–4   只替换本轮距离并移除失效的下游结果，保留 4A–5B 和历史文件。
# 6A.5      只读查看参数、geometry_qc 和指定分区的距离矩阵。
#
# 细胞距离   adata_sp.obs["tumor_signed_boundary_um"]
# 距离图层   adata_sp.uns["spatial_signed_distance"]，内含 geometry_qc、maps_npz、manifest_json
# 归档文件   signed_*/tumor_spatial_signed_distance.h5ad、geometry_qc.csv、manifest.json、maps/*.npz
#
# ── 与下节的分工（以下图件不由本脚本生成）─────────────────────────────
# 原版 6B.3–4   设距离分带端点，将像素和细胞映射到同一距离带。
# 原版 6B.5–9   统计各带面积、细胞计数和密度，并汇总 Niche × 距离带。
# 原版 6B.11a   细胞密度随有符号距离变化的曲线，文件名前缀 Fig6B_01_。
# 原版 6B.12    像素与细胞距离空间质检图、拼图，文件名前缀 Fig6B_02_。


# %% 6A.1  读取完整对象｜核对 4A 网格与 5A 分割
from copy import copy as _copy6a
from hashlib import sha256
from importlib import metadata
from io import BytesIO
from tempfile import TemporaryDirectory
from uuid import uuid4
import json
import platform
import shutil
import warnings

import anndata as ad
import numpy as np
import pandas as pd
from scipy import ndimage as ndi

input_path6a = None
if INPUT_H5AD is None and globals().get("adata_sp") is not None:
    source6a = adata_sp
else:
    input_path6a = MAIN_H5AD if INPUT_H5AD is None else Path(INPUT_H5AD).expanduser()
    if not input_path6a.is_file():
        raise FileNotFoundError(f"未找到 {input_path6a}，请核对 6A.0 的 OUT 和 INPUT_H5AD")
    print("读取完整对象", input_path6a.resolve())
    source6a = ad.read_h5ad(input_path6a)
if source6a.is_view or source6a.isbacked:
    raise ValueError("请在 6A.0 指定未筛选的完整 H5AD，避免在视图或磁盘映射对象上重算")
sg4 = source6a.uns.get("spatial_grid", {})
seg5 = source6a.uns.get("spatial_segmentation", {})
if sg4.get("stage") not in ("4A", "4B") or seg5.get("stage") != "5A":
    raise ValueError("需要 4A 的原网格和 5A 的癌巢掩膜，请核对输入对象")
obs, N = source6a.obs.copy(deep=False), source6a.n_obs
grid_id4, segmentation_id = str(sg4["grid_id"]), str(seg5["run_id"])
grid_um, pixel_mm2 = float(sg4["grid_um"]), float(sg4["pixel_mm2"])
cfg4 = json.loads(sg4["manifest_json"])
cfg5a = json.loads(seg5["manifest_json"])
if (not np.isfinite(grid_um) or grid_um <= 0 or pixel_mm2 != grid_um**2 / 1e6
        or not (cfg4["geometry_id"] == grid_id4 == seg5["grid_id"] == cfg5a["grid_id"])
        or not (cfg4["grid_um"] == grid_um == cfg5a["grid_um"]) or segmentation_id != cfg5a["run_id"]):
    raise ValueError("4A 与 5A 的网格版本、掩膜版本或像素大小不一致")
# 是否已具备 6B 的上游条件。该判断不要求 6A 输入必须含 Niche。
regions6a = source6a.uns.get("spatial_regions", {})
ready6b = (sg4.get("stage") == "4B" and regions6a.get("stage") == "5B"
           and regions6a.get("grid_id") == grid_id4 and regions6a.get("segmentation_id") == segmentation_id
           and regions6a.get("niche_run_id") == sg4.get("run_id"))
if regions6a and not ready6b:
    raise ValueError("已有 5B 与 4B 或 5A 版本冲突，请核对输入或先从配套的 5A 存档继续")
print("网格编号", grid_id4, "分割编号", segmentation_id, "含匹配的 5B", ready6b)


# %% 6A.1a  对齐分区、组织掩膜、像素索引和细胞身份
part4 = sg4["partition_area"].reset_index(drop=True).copy()
part5a = seg5["partition_qc"].reset_index(drop=True).copy()
if (not N or not obs.index.is_unique or obs.index.hasnans
        or N != part5a.n_input.sum() or not part4.partition_id.is_unique or not part5a.partition_id.is_unique
        or set(part5a.partition_id) != set(part4.partition_id)):
    raise ValueError("请使用 5A 或 5B 未筛选的完整内存对象，细胞 ID 须与底图一致")
part4 = part4.set_index("partition_id").loc[part5a.partition_id.tolist()].reset_index()
part_rows = obs.groupby("sa_partition", observed=True, sort=False).indices
xy = np.array(source6a.obsm["spatial_um"], dtype=float, copy=True)
if (not pd.api.types.is_bool_dtype(obs.sa_in_tissue) or obs.sa_in_tissue.isna().any()
        or any(not pd.api.types.is_integer_dtype(obs[k]) or obs[k].isna().any() for k in ("sa_ix", "sa_iy"))):
    raise ValueError("sa_in_tissue 应为无缺失的布尔型，sa_ix 和 sa_iy 应为无缺失的整数索引")
ix_all, iy_all = (obs[k].to_numpy(dtype=np.int64, copy=True) for k in ("sa_ix", "sa_iy"))
inside = obs.sa_in_tissue.to_numpy(dtype=bool, copy=True)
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
    # 保存单个分区的完整距离矩阵，并绑定网格、掩膜和坐标。无需建立逐像素长表。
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


# %% 6A.3a  重跑检查｜标记旧分带和后续结果，暂不修改 adata_sp
# 旧 6B 及 07–09 引用先前的距离或整合版本。保留全部原始空间字段及已有的 *_original 备份。
drop_uns6a = ["spatial_distance", "spatial_nn", "spatial_nn_regions", "spatial_caf_t"]
drop_obs6a = ["sa_in_distance_scope"]
if "spatial_distance" in source6a.uns or "sa_in_distance_scope" in source6a.obs:
    drop_obs6a.append("tumor_boundary_band")
drop_uns6a += [k + "_colors" for k in drop_obs6a]
removed_obs6a = [k for k in drop_obs6a if k in source6a.obs]
removed_uns6a = [k for k in drop_uns6a if k in source6a.uns]

# 如果同名列来自另一个流程，首次写入前备份。原始备份已有内容时不覆盖它。
distance_key6a = "tumor_signed_boundary_um"
backup6a = ""
if (distance_key6a in source6a.obs and "spatial_signed_distance" not in source6a.uns
        and "spatial_distance" not in source6a.uns):
    backup6a = distance_key6a + "_original"
    if backup6a in source6a.obs:
        backup6a += "_" + signed_run_id
    print("保留外部同名距离列，备份至", backup6a)
print("本轮测距编号", signed_run_id)
print("保存成功后移除的旧结果", removed_uns6a, "旧列", removed_obs6a)


# %% 6A.4  写入 AnnData｜保存本轮历史，更新项目根目录 adata_sp.h5ad
# 分节运行时若换过输入或调整上游坐标，请重新计算，避免把旧距离写入其他细胞。
if ((input_path6a is None and globals().get("adata_sp") is not source6a)
        or source6a.uns.get("spatial_grid") is not sg4 or sg4["grid_id"] != grid_id4
        or source6a.uns.get("spatial_segmentation") is not seg5 or seg5["run_id"] != segmentation_id
        or not source6a.obs_names.equals(obs.index)
        or not np.array_equal(xy, source6a.obsm["spatial_um"])
        or not np.array_equal(ix_all, source6a.obs["sa_ix"].to_numpy())
        or not np.array_equal(iy_all, source6a.obs["sa_iy"].to_numpy())
        or not np.array_equal(inside, source6a.obs["sa_in_tissue"].to_numpy())
        or not np.array_equal(part_index, pd.Index(part5a.partition_id).get_indexer(source6a.obs.sa_partition))
        or not np.array_equal(comp_all, pd.Categorical(source6a.obs.sa_compartment,
                              categories=comp_names).codes.astype(np.int16) + 1)):
    raise ValueError("运行中输入、分割或坐标发生变化，请从 6A.0 重新运行")

OUT_SIGNED = OUT_M6 / f"signed_{signed_run_id[:8]}"
if OUT_SIGNED.exists():
    OUT_SIGNED = OUT_M6 / f"signed_{signed_run_id[:8]}_{uuid4().hex[:8]}"
MAP_DIR6A = OUT_SIGNED / "maps"
DISTANCE_FILE_A = OUT_SIGNED / "tumor_spatial_signed_distance.h5ad"
cfg6a = dict(stage="6A", run_id=signed_run_id, grid_id=grid_id4, segmentation_id=segmentation_id,
    grid_um=grid_um, pixel_mm2=pixel_mm2, n_obs=N, n_defined_cells=int(np.isfinite(sd_all).sum()),
    n_defined_pixels=int(geometry_qc.n_defined_pixels.sum()),
    input_6a="memory" if input_path6a is None else str(input_path6a.resolve()),
    output_6a=str(OUT_SIGNED.resolve()), archive_subdir=OUT_SIGNED.name,
    latest_filename=MAIN_H5AD.name, update_main_6a=bool(UPDATE_MAIN_6A), ready_for_6b=bool(ready6b),
    removed_obs_6a=removed_obs6a, removed_uns_6a=removed_uns6a, original_distance_backup=backup6a,
    n_inside_cells=int((sd_all < 0).sum()), n_outside_cells=int((sd_all > 0).sum()),
    n_missing_cells=int(np.isnan(sd_all).sum()), distance_unit="um", n_figures=0,
    method="Per-partition union mask. Signed EDT to opposite pixel centers, inside negative, outside positive. "
           "Full-raster background for inner EDT. Evaluate only assigned tissue. No half-pixel correction.",
    cell_rule="Assign distance of the centroid-containing pixel, not a continuous point-to-contour distance.",
    versions={"python": platform.python_version(), **{p: metadata.version(p) for p in
              ["anndata", "numpy", "pandas", "scipy", "h5py"]}})
qc6a = geometry_qc.copy()
qc6a.index = qc6a.index.astype(str)
for col in ["partition_id", "distance_status"]:
    qc6a[col] = pd.Categorical(qc6a[col])
manifest6a = json.dumps(cfg6a, ensure_ascii=False, indent=2)
signed6 = dict(stage="6A", run_id=signed_run_id, grid_id=grid_id4, segmentation_id=segmentation_id,
               grid_um=grid_um, pixel_mm2=pixel_mm2, manifest_json=manifest6a,
               geometry_qc=qc6a, maps_npz=signed_maps6)
# 将新距离写入独立工作表，直至写盘完成再替换内存对象。表达矩阵和邻接图无需整份复制。
new_obs6a = source6a.obs.copy(deep=False)
for col6a in removed_obs6a:
    del new_obs6a[col6a]
if backup6a:
    new_obs6a[backup6a] = source6a.obs[distance_key6a].copy()
new_obs6a["sa_compartment"] = obs["sa_compartment"]
new_obs6a[distance_key6a] = sd_all
new_uns6a = {k: v for k, v in source6a.uns.items() if k not in removed_uns6a}
new_uns6a["spatial_signed_distance"] = signed6

# 写入临时目录。H5AD 只压缩一次。先存完整历史版本，再同盘替换根目录文件。
# 磁盘写入失败或中断时，可继续使用此前的根目录文件和内存对象。
OUT_M6.mkdir(parents=True, exist_ok=True)
draft6a = _copy6a(source6a)
try:
    draft6a.obs = new_obs6a.copy(deep=False)
    draft6a.uns = new_uns6a
    draft6a.var = source6a.var.copy(deep=False)
    if source6a.raw is not None:
        draft6a.raw = ad.AnnData(X=source6a.raw.X, obs=pd.DataFrame(index=source6a.obs_names),
                                 var=source6a.raw.var.copy(deep=False), varm=dict(source6a.raw.varm))
    with TemporaryDirectory(dir=OUT_M6) as tmp6a:
        pending6a = Path(tmp6a) / OUT_SIGNED.name
        (pending6a / "maps").mkdir(parents=True)
        for pid, raw6a in signed_maps6.items():
            (pending6a / "maps" / f"{pid}.npz").write_bytes(raw6a.tobytes())
        geometry_qc.to_csv(pending6a / "geometry_qc.csv", index=False, na_rep="NA")
        (pending6a / "manifest.json").write_text(manifest6a, encoding="utf-8")
        pending_file6a = pending6a / DISTANCE_FILE_A.name
        if hasattr(getattr(ad, "settings", None), "allow_write_nullable_strings"):
            with ad.settings.override(allow_write_nullable_strings=True):
                draft6a.write_h5ad(pending_file6a, compression="gzip")
        else:
            draft6a.write_h5ad(pending_file6a, compression="gzip")
        pending6a.rename(OUT_SIGNED)
        if UPDATE_MAIN_6A:
            with TemporaryDirectory(dir=MAIN_H5AD.parent) as tmp_root6a:
                new_latest6a = Path(tmp_root6a) / MAIN_H5AD.name
                shutil.copyfile(DISTANCE_FILE_A, new_latest6a)
                if new_latest6a.stat().st_size != DISTANCE_FILE_A.stat().st_size:
                    raise OSError("复制不完整，未替换根目录文件。完整历史文件位于 " + str(DISTANCE_FILE_A))
                new_latest6a.replace(MAIN_H5AD)
        # 仅记录历史目录名称。其他小节覆盖通用文件后，6A.5 仍可找到上一次测距。
        try:
            index6a = Path(tmp6a) / "latest_6A.txt"
            index6a.write_text(OUT_SIGNED.name, encoding="utf-8")
            index6a.replace(OUT_M6 / "latest_6A.txt")
        except OSError as exc:
            warnings.warn(f"6A 已保存，最新目录索引更新失败。查看历史请直接指定 VIEW_H5AD_6A。{exc}")
    source6a.obs = new_obs6a
    source6a.uns = new_uns6a
    adata_sp = source6a
    obs = adata_sp.obs
finally:
    del draft6a, new_obs6a, new_uns6a

print("历史文件", DISTANCE_FILE_A.resolve())
print("已更新通用文件" if UPDATE_MAIN_6A else "未修改通用文件", MAIN_H5AD.resolve())
print("6A 生成 0 张图片，已保存像素距离矩阵和分区质控表。")
print("可直接进入 6B。" if ready6b else "请在本对象上补齐 4B、5B，再进入 6B。")


# %% 6A.5  独立只读查询｜先运行 6A.0，再运行本段，不重算、不写盘、不加载表达矩阵
import json
from io import BytesIO
from pathlib import Path
import h5py
import numpy as np
try:
    from anndata.io import read_elem as _read6a
except ImportError:
    from anndata.experimental import read_elem as _read6a

view_file6a = MAIN_H5AD
if VIEW_H5AD_6A is not None:
    view_file6a = Path(VIEW_H5AD_6A).expanduser()
elif (OUT_M6 / "latest_6A.txt").is_file():
    subdir6a = (OUT_M6 / "latest_6A.txt").read_text(encoding="utf-8").strip()
    history6a = OUT_M6 / subdir6a / "tumor_spatial_signed_distance.h5ad"
    if history6a.is_file():
        view_file6a = history6a
if not view_file6a.is_file():
    raise FileNotFoundError(f"未找到 {view_file6a}，请在 6A.0 指定已有 6A 文件")
view_signed6a = None
with h5py.File(view_file6a, "r") as hf6a:
    if "uns/spatial_signed_distance" not in hf6a:
        raise ValueError("文件没有 6A 距离层，请核对 VIEW_H5AD_6A 或先完成 6A.0–6A.4")
    layer6a = hf6a["uns/spatial_signed_distance"]
    view_params6a = json.loads(_read6a(layer6a["manifest_json"]))
    if (view_params6a["stage"] != "6A" or _read6a(layer6a["stage"]) != "6A"
            or any(view_params6a[k] != _read6a(layer6a[k]) for k in ("grid_id", "run_id", "segmentation_id"))
            or view_params6a["grid_id"] != _read6a(hf6a["uns/spatial_grid/grid_id"])
            or view_params6a["segmentation_id"] != _read6a(hf6a["uns/spatial_segmentation/run_id"])):
        raise ValueError("6A 距离层和 4A 网格或 5A 掩膜的版本不一致")
    view_qc6a = _read6a(layer6a["geometry_qc"]).reset_index(drop=True)
    if VIEW_PART6A is not None:
        pid6a = str(VIEW_PART6A)
        if pid6a not in layer6a["maps_npz"]:
            raise KeyError("请从 view_qc6a 的 partition_id 中选择已保存的分区")
        with np.load(BytesIO(_read6a(layer6a["maps_npz"][pid6a]).tobytes()), allow_pickle=False) as mv6a:
            if (mv6a["partition_id"].item() != pid6a or any(mv6a[k].item() != view_params6a[k]
                    for k in ("grid_id", "segmentation_id", "run_id"))):
                raise ValueError("分区距离矩阵的编号与 6A 记录不一致")
            view_signed6a = mv6a["signed_um"]

print("读取存档", view_file6a.resolve())
print("本轮输入", view_params6a.get("input_6a", "旧版未记录"))
print("本轮历史目录", view_params6a.get("output_6a", str(view_file6a.parent)))
print("4A 网格", view_params6a["grid_id"], "5A 分割", view_params6a["segmentation_id"], "6A 距离", view_params6a["run_id"])
print("网格步长 µm", view_params6a["grid_um"], "可测距细胞", view_params6a["n_defined_cells"], "/", view_params6a["n_obs"])
print("分区状态", view_qc6a.distance_status.value_counts().to_dict())
print(view_qc6a.head(VIEW_ROWS_6A).to_string(index=False))
if view_signed6a is not None:
    print("分区", VIEW_PART6A, "距离矩阵形状 [ny, nx]", view_signed6a.shape,
          "有效像素", int(np.isfinite(view_signed6a).sum()))
# 查看完整质控表可输入 view_qc6a。指定分区后可用 view_signed6a[iy, ix] 取某个像素的距离。
# 如要从此存档继续 6B，请另行执行以下两行。
# import anndata as ad
# adata_sp = ad.read_h5ad(view_file6a)
