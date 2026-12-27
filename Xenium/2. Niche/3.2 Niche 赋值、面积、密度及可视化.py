# %% 4B.0  输入、输出及常用参数｜重建运行 4B.0–4B.8，只查表运行 4B.0 和 4B.14
from pathlib import Path

# ① 项目路径及输入。顺序分析时保持默认即可。显式路径优先于内存对象。
OUT = Path(globals().get("OUT", ".")).expanduser()   # 可改成 Path(r"D:/Xenium")
MAIN_H5AD = OUT / "adata_sp.h5ad"                    # 全流程通用文件
INPUT_H5AD = None        # None 优先用内存 adata_sp，否则读 MAIN_H5AD。填 MAIN_H5AD 可强制读盘
GRID_INPUT_4B = None     # 独立网格文件，仅当注释对象与 4A 底图分开时才填。只取 uns["spatial_grid"]
# 完整对象须含 obs["celltype"]、obs["NICHES"]、4A 空间身份列和 obsm["spatial_um"]。
# 使用项目 color_maping，至少包含全部 Niche 及 Unassigned。首次运行请先执行项目配色段。

# ② 输出。每轮建立独立历史目录，两个根目录文件分别用于通用续跑和固定回到 4B。
OUT_M4 = OUT / "03_Spatial_grid"
GRID_FILE_B_LATEST = OUT / "adata_sp_4B.h5ad"
UPDATE_MAIN_4B = True    # True 同步覆盖 MAIN_H5AD。若要保留其当前内容，改成 False
# 本轮 OUT_GRID 下保留 tumor_spatial_grid.h5ad、maps/、8 张结果表、分区索引、参数和图件。

# ③ 分析参数。沿用 4A 的网格步长、掩膜和组织面积。下列阈值仅标注 QC，不删除数据。
MIN_NICHE_CELLS_PER_SPOT = 10
MIN_NICHE_AREA_MM2 = 0.0005   # mm²，等于 500 µm²

# ④ 查看和绘图。4B.9–4B.13 可单独重绘，4B.14 可仅读表，均不写回 adata_sp。
VIEW_H5AD_4B = None      # None 用最新 4B。只看历史时指定某轮 H5AD，避免同时运行重建段
SHOW_PART = None         # None 选组织面积最大的分区，或填 "P000001"
SHOW_NICHE = None        # None 选第一个 Niche，或填 "CN_01"
SHOW_TYPE4 = "T_cell"    # 4B.13 的目标细胞，按真实 celltype 精确匹配，找不到则跳过
MAKE_PLOTS_4B = True     # False 跳过 4B.9–4B.13，仍保存全部统计结果
SHOW_PLOTS = globals().get("SHOW_PLOTS", True)  # 是否在交互界面显示拼版，关闭仍会导出图件
FONT_FILES = globals().get("FONT_FILES", ())    # 可填本机 Arial / Helvetica 字体文件列表
CORES_PER_PAGE = 16
HEAT_ROWS4 = 36
HEAT_COLS4 = 24
POINT_SIZE4 = None       # 空间散点面积，单位 pt²。None 根据细胞数自动调节
SIMULATED4 = bool(globals().get("SIMULATED4", False))  # 仅人工示例用 True，标注于图件及源数据
VIEW_TABLES4B = ("core_area", "core_niche_area")  # 4B.14 按需加 "core_niche_celltype_density" 等

print("输入", INPUT_H5AD if INPUT_H5AD is not None else
      ("内存 adata_sp" if globals().get("adata_sp") is not None else MAIN_H5AD))
print("底图", GRID_INPUT_4B if GRID_INPUT_4B is not None else "使用输入对象的空间网格")
print("历史目录", OUT_M4.absolute(), "  固定 4B", GRID_FILE_B_LATEST.absolute())
print("通用存档", MAIN_H5AD.absolute(), "运行 4B.8 时同步更新" if UPDATE_MAIN_4B else "保持原样")
print(f"Niche QC ≥ {MIN_NICHE_CELLS_PER_SPOT} 个细胞，≥ {MIN_NICHE_AREA_MM2:g} mm²")


# %% 4B.1  读取完整输入。可沿用已赋值的 4B 底图，保留 grid_id，每轮生成新 run_id
from copy import copy as _shallow_copy4b
from io import BytesIO
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
from importlib import metadata
from uuid import uuid4
import json
import os
import platform
import shutil
import warnings

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from matplotlib.colors import is_color_like, to_hex

if (not isinstance(MIN_NICHE_CELLS_PER_SPOT, (int, np.integer)) or MIN_NICHE_CELLS_PER_SPOT < 0
        or not np.isfinite(MIN_NICHE_AREA_MM2) or MIN_NICHE_AREA_MM2 < 0):
    raise ValueError("请在 4B.0 设置非负整数细胞数和非负有限面积")
input_path4b = None
if INPUT_H5AD is None and globals().get("adata_sp") is not None:
    source4b = adata_sp
else:
    input_path4b = MAIN_H5AD if INPUT_H5AD is None else Path(INPUT_H5AD).expanduser()
    if INPUT_H5AD is None and not input_path4b.is_file() and (OUT / "adata_sp_4A.h5ad").is_file():
        input_path4b = OUT / "adata_sp_4A.h5ad"  # 兼容旧版 4A 的命名
    if not input_path4b.is_file():
        raise FileNotFoundError(f"未找到 {input_path4b}，请核对 4B.0 的 OUT、INPUT_H5AD 或准备内存 adata_sp")
    print("读取完整对象", input_path4b.absolute())
    source4b = ad.read_h5ad(input_path4b)

N = source4b.n_obs
if (source4b.is_view or source4b.isbacked or not N or not source4b.obs_names.is_unique
        or source4b.obs_names.hasnans or (source4b.obs_names.astype(str).str.strip() == "").any()):
    raise ValueError("请用细胞 ID 唯一且非空的完整内存对象，不要按细胞类型筛选后估算面积")
obs = source4b.obs.copy(deep=False)  # 仅替换整列，保存成功前不改原对象
grid_path4b = None if GRID_INPUT_4B is None else Path(GRID_INPUT_4B).expanduser()
if grid_path4b is None:
    base4 = source4b.uns.get("spatial_grid", {})
else:
    try:
        from anndata.io import read_elem as _read4b
    except ImportError:
        from anndata.experimental import read_elem as _read4b
    with h5py.File(grid_path4b, "r") as f4:
        if "uns/spatial_grid" not in f4:
            raise KeyError(f"文件 {grid_path4b} 缺少 4A 底图 uns/spatial_grid")
        base4 = _read4b(f4["uns/spatial_grid"])
if base4.get("stage") not in ("4A", "4B"):
    raise ValueError("需要拆分版 4A 底图。旧版 04 未保存最近细胞索引，请从完整 03 对象运行一次 4A")
settings_a = json.loads(base4["manifest_json"])
grid_id = str(base4["grid_id"])
GRID_UM = float(base4["grid_um"])
pixel_mm2 = float(base4["pixel_mm2"])
mask_source = settings_a["mask_source"]
CORE_KEY, TMA_KEY = settings_a["core_key"], settings_a["tma_key"] or None
xy_um = np.array(source4b.obsm["spatial_um"], dtype=np.float64, copy=True)
partition_area = base4["partition_area"].reset_index(drop=True).copy()
core_area = base4["core_area"].reset_index(drop=True).copy()
for table4 in (partition_area, core_area):
    for col in table4.select_dtypes(include="category"):
        table4[col] = table4[col].astype(object)
if (N != settings_a["n_input"] or N != partition_area.n_input.sum()
        or xy_um.shape != (N, 2) or not np.isfinite(xy_um).all()
        or grid_id != settings_a["geometry_id"] or grid_id != settings_a["grid_id"]
        or GRID_UM <= 0 or GRID_UM != settings_a["grid_um"] or pixel_mm2 != GRID_UM**2 / 1e6
        or not partition_area.partition_id.is_unique or not core_area.core_uid.is_unique
        or set(partition_area.partition_id) != set(base4["maps_npz"])):
    raise ValueError("底图信息、组织分区或细胞总数不一致。禁止在子集上套用面积")
print("复用底图", grid_id, "步长 µm", GRID_UM, "分区数", len(partition_area), "core 数", len(core_area))


# %% 4B.2  只在这里检查生物学注释。保留上游分类顺序及原 NICHES
for col in ["celltype", "NICHES"]:
    if col not in obs:
        raise KeyError(f"缺少 {col}。请读入带注释的 03 对象，并在 4B.0 指定底图文件")
    if not isinstance(obs[col].dtype, pd.CategoricalDtype):
        obs[col] = pd.Categorical(obs[col])
    labels = obs[col].cat.categories.tolist()
    if not labels or any(not isinstance(s, str) or not s.strip() or s.strip() != s for s in labels):
        raise ValueError(f"{col} 的类别须为非空且没有首尾空格的字符串，请在注释来源处修正")
niche_names = obs["NICHES"].cat.categories.tolist()
celltype_names = obs["celltype"].cat.categories.tolist()
if obs["celltype"].isna().any() or any(s.casefold() == "unassigned" for s in niche_names):
    raise ValueError("缺失细胞类型需先核查，NICHES 用缺失值表示未分配，保留 Unassigned 作面积汇总")
if ("NICHES_eligible" in obs and not np.array_equal(obs.NICHES.notna(), obs.NICHES_eligible)):
    raise ValueError("NICHES 与纳入状态不一致，请回查 2.3–2.6")
niche_labels = niche_names + ["Unassigned"]
K, C = len(niche_names), len(celltype_names)
cn_source = obs["NICHES"].cat.codes.to_numpy(dtype=np.int32, copy=True)
cn_source[cn_source < 0] = K
type_codes = obs["celltype"].cat.codes.to_numpy(dtype=np.int64)
# 按项目 02–03 运行时，旧汇总不能与新标注混用。独立的外部标注可以没有这两个 uns。
if "niche_run" in source4b.uns:
    run2 = source4b.uns["niche_run"]
    if run2["spatial_unit"] != "um" or N != run2["n_input"] or K != run2["k"]:
        raise ValueError("当前细胞集合、坐标单位或 K 与 02 不符，请核对最新注释")
if "NICHES_summary" in source4b.uns:
    summary3 = source4b.uns["NICHES_summary"]
    check_counts = np.bincount(cn_source * C + type_codes, minlength=(K + 1) * C).reshape(K + 1, C)
    if (niche_names != list(summary3["niche_names"]) or celltype_names != list(summary3["celltypes"])
            or not np.array_equal(check_counts[:K], summary3["niche_cell_counts"])):
        raise ValueError("当前注释与 03 汇总不一致。先更新上游，再用原 4A 存档运行 4B")
# 当前项目色表始终优先。独立重启可恢复上一次 4B 保存的色表，不随机生成新颜色。
if globals().get("color_maping") is None:
    color_maping = source4b.uns.get("color_maping") or settings_a.get("color_maping")
if not color_maping:
    raise NameError("首次使用 4A 对象时，请先运行项目配色段，恢复含各 CN 和 Unassigned 的 color_maping")
color_keys = {str(key).strip().casefold(): key for key in color_maping}
if len(color_keys) != len(color_maping) or len(set(v.casefold() for v in niche_labels)) != len(niche_labels):
    raise ValueError("请检查 color_maping 或 Niche 标签中的大小写重复项")
missing = [v for v in niche_labels if v.casefold() not in color_keys]
if missing:
    raise KeyError(f"请在 color_maping 中补齐 {missing}")
niche_colors_grid = [color_maping[color_keys[v.casefold()]] for v in niche_labels]
if not all(is_color_like(v) for v in niche_colors_grid):
    raise ValueError("请检查 color_maping 的 Niche 色值")
# 保留原来的十六进制字符串。RGB(A) 元组转成等价十六进制以便 H5AD 存储。
niche_colors_grid = [v if isinstance(v, str) else to_hex(v, keep_alpha=True) for v in niche_colors_grid]
palette_snapshot4b = {str(k): (v if isinstance(v, str) else to_hex(v, keep_alpha=True))
                      for k, v in color_maping.items() if is_color_like(v)}
print(N, "个细胞，", K, "个 CN，", C, "类细胞，未分配", int((cn_source == K).sum()))


# %% 4B.3  按空间身份对齐原分区。允许改变细胞的行序，不能改变所属芯、分区、ID 或坐标
core_keys = ["tech_std", "tma_id", "core_id"]
meta_cols = ["core_uid", *core_keys, "sample_std", "patient_id", "group"]
keys = pd.DataFrame(index=obs.index)
for dest, src in [("tech_std", "tech_std"), ("tma_id", TMA_KEY), ("core_id", CORE_KEY),
                  ("spatial_group", "spatial_group"), ("sample_std", "sample_std"),
                  ("partition", "spatial_partition")]:
    keys[dest] = "" if src is None else pd.Categorical(obs[src].astype("string").str.strip())
part_codes = pd.MultiIndex.from_frame(partition_area[list(keys)]).get_indexer(pd.MultiIndex.from_frame(keys))
if (part_codes < 0).any() or not np.array_equal(
        np.bincount(part_codes, minlength=len(partition_area)), partition_area.n_input):
    raise ValueError("空间身份或分区细胞数与 4A 不一致，请检查芯号、FOV 与细胞筛选")
part_id4 = pd.Categorical.from_codes(part_codes, categories=partition_area.partition_id.tolist())
partition_rows = obs.groupby(part_id4, observed=True, sort=False).indices
core_pos4b = pd.Index(core_area.core_uid).get_indexer(partition_area.core_uid)
if (core_pos4b < 0).any() or set(partition_area.core_uid) != set(core_area.core_uid):
    raise ValueError("分区与 core 未对齐")
core_id4 = pd.Categorical.from_codes(core_pos4b[part_codes], categories=core_area.core_uid.tolist())

# 患者和分组可以在 4A 后补入，不能让一个芯对应多名患者或分组。
for dest, src in [("patient_id", "patient_id"), ("group", "class")]:
    if src not in obs:
        continue
    current = obs[src].astype("string").str.strip().replace("", pd.NA)
    if current.groupby(core_id4, observed=True).nunique().gt(1).any():
        raise ValueError(f"同一 core 对应多个 {src}")
    for table4, ids4, key4 in [(partition_area, part_id4, "partition_id"), (core_area, core_id4, "core_uid")]:
        new_values = current.groupby(ids4, observed=True).first().reindex(table4[key4]).fillna("").to_numpy()
        old_values = table4[dest].fillna("").to_numpy()
        if np.any((old_values != "") & (new_values != old_values)):
            raise ValueError(f"{src} 与 4A 存档冲突，请先核实分区和样本对应关系")
        table4[dest] = new_values
print("已对齐分区", len(partition_rows), "已登记患者的 core", int(core_area.patient_id.ne("").sum()))


# %% 4B.4  复用组织掩膜和像素来源。按最近细胞的当前 Niche 给像素赋值，再按质心计数
# 保留 4A 的 grid_id。每轮赋值单独生成 run_id 和新目录，不覆盖上一轮标注。
run_id4b = uuid4().hex
OUT_GRID = OUT_M4 / f"grid_{GRID_UM:g}um_{mask_source}_{grid_id[:8]}_cn_{run_id4b[:8]}"
MAP_DIR = OUT_GRID / "maps"
MAP_DIR.mkdir(parents=True, exist_ok=False)
ix_all, iy_all = np.full(N, -1, np.int32), np.full(N, -1, np.int32)
cn_all = np.full(N, -1, np.int32)
pixel_hist, cell_hist, cn_qc, grid_maps = [], [], [], {}
for info in partition_area.itertuples(index=False):
    pid = info.partition_id
    ids = partition_rows[pid]
    cell_ids = obs.index[ids].to_numpy(dtype=str)
    order = np.argsort(cell_ids, kind="stable")
    sorted_ids = ids[order]
    digest = sha256("\0".join(cell_ids[order]).encode("utf-8"))
    digest.update(np.ascontiguousarray(xy_um[sorted_ids], dtype="<f8").tobytes())
    with np.load(BytesIO(base4["maps_npz"][pid].tobytes()), allow_pickle=False) as m:
        # 若是重跑 4B，只取底图字段，旧的标签和上次 run_id 不进入此次赋值。
        geo = {k: m[k] for k in m.files if k not in {"cn", "niche_labels", "run_id", "labels_sha256"}}
    if (geo["xy_id_sha256"].item() != digest.hexdigest() or geo["grid_id"].item() != grid_id
            or geo["geometry_id"].item() != grid_id or geo["grid_um"].item() != GRID_UM
            or geo["pixel_mm2"].item() != pixel_mm2
            or any(geo[k].item() != getattr(info, k) for k in
                   ["core_uid", "partition_id", *core_keys, "sample_std", "spatial_group", "partition"])):
        raise ValueError(f"{pid} 底图、细胞 ID 或原始坐标已经改变，请检查输入或重做 4A")
    tissue, owner, ij = geo["tissue"], geo["owner"], geo["cell_ij"]
    origin = geo["origin_xy_um"]
    if (tissue.shape != (info.ny, info.nx) or owner.shape != tissue.shape or tissue.sum() != info.n_pixels
            or not np.array_equal(origin, [info.x0_um, info.y0_um]) or ij.shape != (len(ids), 2)
            or not np.array_equal(ij, np.floor((xy_um[sorted_ids] - origin) / GRID_UM))
            or (ij < 0).any() or (ij[:, 0] >= info.nx).any() or (ij[:, 1] >= info.ny).any()
            or owner.min() < -1 or owner.max() >= len(ids) or np.any((owner >= 0) & ~tissue)
            or np.count_nonzero(tissue & (owner < 0)) != info.n_unsupported_pixels):
        raise ValueError(f"{pid} 的像素来源、组织范围或细胞落格不一致")
    ix, iy = ij.T
    ix_all[sorted_ids], iy_all[sorted_ids] = ix, iy
    inside = tissue[iy, ix]
    if inside.sum() != info.n_cells or np.any(owner[iy[inside], ix[inside]] < 0):
        raise ValueError(f"{pid} 的组织内细胞数或落点无效")
    # 组织外 -1。组织内无来源或其来源没有 Niche 时记为 Unassigned，仍保留在组织面积分母。
    cn = np.full(tissue.shape, -1, dtype=np.int32)
    cn[tissue] = K
    for start in range(0, owner.size, 200_000):
        local = owner.ravel()[start:start + 200_000]
        valid_px = local >= 0
        ranks = local[valid_px]
        if not inside[ranks].all():
            raise ValueError(f"{pid} 存在指向组织外细胞的像素")
        cn_block = cn.ravel()[start:start + 200_000]
        cn_block[valid_px] = cn_source[sorted_ids[ranks]]

    # 某个细胞的原始 NICHES 可与其落点 sa_niche 不同。区域计数始终使用后者。
    landing = cn[iy, ix]
    cn_all[sorted_ids] = landing
    counts_px = np.bincount(cn[tissue], minlength=K + 1)
    counts_ct = np.bincount(landing[inside] * C + type_codes[sorted_ids[inside]],
                            minlength=(K + 1) * C).reshape(K + 1, C)
    if not np.array_equal(cn >= 0, tissue) or counts_ct.sum() != info.n_cells:
        raise ValueError(f"{pid} 组织面积或细胞数不守恒")
    pixel_hist.append(counts_px)
    cell_hist.append(counts_ct)
    cn_qc.append(dict(n_niche_disagree=int(np.count_nonzero(inside & (landing != cn_source[sorted_ids]))),
                      n_unassigned_pixels=int(counts_px[K]), n_unassigned_cells=int(counts_ct[K].sum()),
                      n_source_unassigned=int((cn_source[ids] == K).sum())))
    label_digest = sha256(np.ascontiguousarray(cn_source[sorted_ids], dtype="<i4").tobytes())
    label_digest.update(np.ascontiguousarray(type_codes[sorted_ids], dtype="<i8").tobytes())
    with BytesIO() as buf:
        np.savez_compressed(buf, **geo, run_id=run_id4b, cn=cn, labels_sha256=label_digest.hexdigest(),
                            niche_labels=np.asarray(niche_labels, dtype=str))
        payload = buf.getvalue()
    (MAP_DIR / f"{pid}.npz").write_bytes(payload)
    grid_maps[pid] = np.frombuffer(payload, dtype=np.uint8)
    del geo, tissue, owner, cn, cn_block, local

pixel_hist = np.stack(pixel_hist)
cell_hist = np.stack(cell_hist)
for field, values in pd.DataFrame(cn_qc).items():
    partition_area[field] = values
partition_area["pct_cn_disagree"] = 100 * partition_area.n_niche_disagree / partition_area.n_cells.replace(0, np.nan)
partition_area["pct_unassigned_area"] = 100 * partition_area.n_unassigned_pixels / partition_area.n_pixels.replace(0, np.nan)
print(partition_area[["partition_id", "core_uid", "tissue_mm2", "pct_cn_disagree",
                      "pct_unassigned_area"]].round(5).to_string(index=False, max_rows=25))


# %% 4B.5  在 4A 既有的组织面积和合并状态上汇总 Niche 计数
core_px = np.zeros((len(core_area), K + 1), dtype=np.int64)
core_ct = np.zeros((len(core_area), K + 1, C), dtype=np.int64)
np.add.at(core_px, core_pos4b, pixel_hist)
np.add.at(core_ct, core_pos4b, cell_hist)
core_area["n_disagree"] = partition_area.groupby("core_uid")["n_niche_disagree"].sum().reindex(core_area.core_uid).to_numpy()
core_area["sum_unassigned_pixels"] = core_px[:, K]
print("分区与 core 的组织总面积沿用 4A，未确认无重叠的多分区芯不报告整芯面积。")


# %% 4B.6  每个 core 和分区的 Niche 面积、面积占比、区域内总细胞及分类型密度
# area_fraction 分母是全部有效组织，含 Unassigned。空区域保留，面积为 0 时密度为 NA。
# 分区总表始终可用。多分区芯待确认时，只在 sum_ 前缀列保留原始合计。
partition_area["coverage_status"] = "partition"
partition_area["mask_source"] = mask_source
for level, base, px, ct in [
    ("partition", partition_area, pixel_hist, cell_hist),
    ("core", core_area, core_px, core_ct),
]:
    id_cols = (["partition_id", "spatial_group", "partition"] if level == "partition" else []) + meta_cols
    base_info = base[id_cols + ["coverage_status", "tissue_mm2"]].copy()
    within = base_info.loc[base_info.index.repeat(K + 1)].reset_index(drop=True)
    within["niche"] = np.tile(niche_labels, len(base))
    within["sum_n_pixels"] = px.ravel()
    within["sum_n_cells"] = ct.sum(axis=2).ravel()
    within["sum_partition_mm2"] = within.sum_n_pixels * pixel_mm2
    ok = within.tissue_mm2.notna()
    within["niche_area_mm2"] = within.sum_partition_mm2.where(ok)
    within["n_niche_cells"] = within.sum_n_cells.where(ok)
    within["area_fraction"] = within.niche_area_mm2 / within.tissue_mm2.replace(0, np.nan)
    within["area_fraction_percent"] = 100 * within.area_fraction
    within["density_cells_mm2"] = within.n_niche_cells / within.niche_area_mm2.replace(0, np.nan)
    within["niche_qc_pass"] = (within.niche.ne("Unassigned") &
        within.n_niche_cells.ge(MIN_NICHE_CELLS_PER_SPOT) & within.niche_area_mm2.ge(MIN_NICHE_AREA_MM2))

    # 细胞类型 A 在整芯的密度。
    overall = base_info.loc[base_info.index.repeat(C)].reset_index(drop=True)
    overall["celltype"] = np.tile(celltype_names, len(base))
    overall["sum_n_cells"] = ct.sum(axis=1).ravel()
    overall["n_cells"] = overall.sum_n_cells.where(overall.tissue_mm2.notna())
    overall["density_cells_mm2"] = overall.n_cells / overall.tissue_mm2.replace(0, np.nan)

    # 同一类型 A 在某个 CN 内的局部密度，以及该部分细胞对整芯密度的贡献。
    keep_cols = [*base_info.columns, "niche", "niche_area_mm2", "n_niche_cells", "niche_qc_pass"]
    by_type = within.loc[within.index.repeat(C), keep_cols].reset_index(drop=True)
    by_type["celltype"] = np.tile(celltype_names, len(within))
    by_type["sum_n_cells"] = ct.ravel()
    by_type["n_cells"] = by_type.sum_n_cells.where(by_type.tissue_mm2.notna())
    by_type["density_within_niche_cells_mm2"] = by_type.n_cells / by_type.niche_area_mm2.replace(0, np.nan)
    by_type["density_per_core_mm2" if level == "core" else "density_per_partition_mm2"] = (
        by_type.n_cells / by_type.tissue_mm2.replace(0, np.nan))
    if level == "core":
        by_type["core_qc_pass"] = np.repeat(core_area.core_qc_pass.to_numpy(), (K + 1) * C)
        by_type["density_qc_cells_mm2"] = by_type.density_within_niche_cells_mm2.where(
            by_type.core_qc_pass & by_type.niche_qc_pass)
        core_niche_area = within
        core_celltype_density = overall
        core_niche_celltype_density = by_type
    else:
        partition_niche_area = within
        partition_celltype_density = overall
        partition_niche_celltype_density = by_type

show_cols = ["core_uid", "niche", "niche_area_mm2", "area_fraction_percent", "n_niche_cells", "density_cells_mm2"]
print(core_niche_area[show_cols].round(5).to_string(index=False, max_rows=24))


# %% 4B.7  守恒校验。用真实质心回查原图，逐分区、逐芯、逐类型核对
for level, base, px, ct, detail in [
    ("partition", partition_area, pixel_hist, cell_hist, partition_niche_area),
    ("core", core_area, core_px, core_ct, core_niche_area),
]:
    total_pixels = base["n_pixels" if level == "partition" else "sum_n_pixels"]
    if (not np.array_equal(px.sum(axis=1), total_pixels)
            or not np.array_equal(ct.sum(axis=(1, 2)) + base.n_outside.to_numpy(), base.n_input.to_numpy())
            or np.any((px == 0) & (ct.sum(axis=2) > 0))):
        raise ValueError(f"{level} 内组织像素或质心计数不守恒")
    measured = base.tissue_mm2.gt(0).to_numpy()
    shares = detail.area_fraction.to_numpy().reshape(len(base), K + 1)
    areas = detail.niche_area_mm2.to_numpy().reshape(len(base), K + 1)
    if (not np.allclose(shares[measured].sum(axis=1), 1)
            or not np.isnan(shares[~measured]).all()
            or not np.allclose(areas.sum(axis=1), base.tissue_mm2, equal_nan=True)):
        raise ValueError(f"{level} 的 Niche 面积或占比核对失败")

contribution = core_niche_celltype_density.density_per_core_mm2.to_numpy().reshape(core_ct.shape)
if not np.allclose(contribution.sum(axis=1).ravel(), core_celltype_density.density_cells_mm2, equal_nan=True):
    raise ValueError("各 Niche 内同一类型细胞对整芯的密度贡献之和不等于整芯密度")
for pid, ids in partition_rows.items():
    with np.load(BytesIO(grid_maps[pid].tobytes()), allow_pickle=False) as m:
        ij = np.column_stack([ix_all[ids], iy_all[ids]])
        centers = m["origin_xy_um"] + (ij + .5) * m["grid_um"].item()
        if (str(m["grid_id"].item()) != grid_id or str(m["partition_id"].item()) != pid
                or not np.array_equal(m["cn"][iy_all[ids], ix_all[ids]], cn_all[ids])
                or np.any(np.abs(xy_um[ids] - centers) > GRID_UM / 2 + 1e-7)):
            raise ValueError(f"{pid} 地图与质心索引未对齐")
print("已核对各分区、core、Niche 和细胞类型。有效质心数", int((cn_all >= 0).sum()),
      "掩膜外", int((cn_all < 0).sum()), "原 CN 与所在像素 CN 不同", int(partition_area.n_niche_disagree.sum()))


# %% 4B.7a  重跑时核对独立的 5A 和 6A。只改 Niche 时无需重复计算癌巢及边界距离
# 核对同一底图、原上皮身份、参考细胞及分割版本。不能核实的旧分支不带入新对象。
seg4b = source4b.uns.get("spatial_segmentation", {})
sd4b = source4b.uns.get("spatial_signed_distance", {})
seg_cols4b = ["sa_tumor_reference", "sa_compartment", "sa_region_id", "sa_region_uid"]
keep5a = (seg4b.get("stage") == "5A" and seg4b.get("grid_id") == grid_id
          and set(seg4b.get("maps_npz", {})) == set(partition_rows)
          and all(c in obs for c in seg_cols4b) and "partition_qc" in seg4b and "region_index" in seg4b)
keep6a = (keep5a and sd4b.get("stage") == "6A" and sd4b.get("grid_id") == grid_id
          and sd4b.get("segmentation_id") == seg4b.get("run_id") and "tumor_signed_boundary_um" in obs
          and set(sd4b.get("maps_npz", {})) == set(partition_rows))
if keep5a:
    cfg5 = json.loads(seg4b["manifest_json"])
    ep_key, ref_key = cfg5["epithelial_key"], cfg5["reference_column"]
    keep5a = (cfg5["grid_id"] == grid_id and cfg5["run_id"] == seg4b["run_id"]
              and ep_key in obs and (not ref_key or (ref_key in obs and pd.api.types.is_bool_dtype(obs[ref_key]))))
if keep5a:
    now_epi4b = obs[ep_key].astype("string").str.strip().str.upper().eq(
        cfg5["epithelial_type"].strip().upper()).fillna(False).to_numpy(bool)
    now_ref4b = obs["sa_tumor_reference"].to_numpy(bool)
    if ref_key:
        keep5a = np.array_equal(now_ref4b, obs[ref_key].fillna(False).to_numpy(bool) & (cn_all >= 0))
    now_comp4b = pd.Categorical(obs["sa_compartment"], categories=cfg5["compartment_labels"][1:]).codes + 1
    for pid, ids in partition_rows.items():
        if not keep5a:
            break
        sids = ids[np.argsort(obs.index[ids].to_numpy(dtype=str), kind="stable")]
        at4b = (iy_all[ids], ix_all[ids])
        with np.load(BytesIO(seg4b["maps_npz"][pid].tobytes()), allow_pickle=False) as m5:
            keep5a = (m5["grid_id"].item() == grid_id and m5["run_id"].item() == seg4b["run_id"]
                      and m5["partition_id"].item() == pid
                      and np.array_equal(m5["epithelial_sorted"], now_epi4b[sids])
                      and np.array_equal(m5["reference_sorted"], now_ref4b[sids])
                      and np.array_equal(m5["compartment"][at4b], now_comp4b[ids])
                      and np.array_equal(m5["region_id"][at4b], obs["sa_region_id"].to_numpy()[ids]))
        if keep5a and keep6a:
            with np.load(BytesIO(sd4b["maps_npz"][pid].tobytes()), allow_pickle=False) as m6:
                keep6a = (m6["grid_id"].item() == grid_id and m6["run_id"].item() == sd4b["run_id"]
                          and m6["segmentation_id"].item() == seg4b["run_id"] and m6["partition_id"].item() == pid
                          and np.array_equal(m6["signed_um"][at4b],
                                             obs["tumor_signed_boundary_um"].to_numpy()[ids], equal_nan=True))
keep6a = bool(keep5a and keep6a)
# 旧 5B、6B、07–09 引用旧 run_id。精确清理，保留用户字段、原始注释和 *_original 备份。
drop_uns4b = ["spatial_regions", "spatial_distance", "spatial_nn", "spatial_nn_regions", "spatial_caf_t"]
drop_obs4b = ["sa_in_distance_scope"]
if "spatial_distance" in source4b.uns or "sa_in_distance_scope" in obs:
    drop_obs4b.append("tumor_boundary_band")
if not keep5a:
    drop_uns4b.append("spatial_segmentation")
    drop_obs4b.extend(seg_cols4b)
if not keep6a:
    drop_uns4b.append("spatial_signed_distance")
    if "spatial_signed_distance" in source4b.uns or "spatial_distance" in source4b.uns:
        drop_obs4b.append("tumor_signed_boundary_um")
drop_uns4b += [f"{k}_colors" for k in drop_obs4b]
removed_obs4b = [k for k in drop_obs4b if k in obs]
removed_uns4b = [k for k in drop_uns4b if k in source4b.uns]
if seg4b or sd4b or removed_obs4b or removed_uns4b:
    print("保留匹配的 5A", keep5a, "保留匹配的 6A", keep6a)
    print("保存成功后移除的旧结果", removed_uns4b, removed_obs4b)


# %% 4B.8  写入与 05–09 相同的字段。保留原始 NICHES，像素归属另存 sa_niche
# 按计算时的分类编码比对，避免把 pd.NA 和 np.nan 的表示差异误报为注释变化。
if (not obs.index.equals(source4b.obs_names) or not np.array_equal(xy_um, source4b.obsm["spatial_um"])
        or not np.array_equal(source4b.obs["NICHES"].isna().to_numpy(), cn_source == K)
        or not np.array_equal(pd.Categorical(source4b.obs["NICHES"], categories=niche_names).codes,
                              np.where(cn_source == K, -1, cn_source))
        or not np.array_equal(pd.Categorical(source4b.obs["celltype"], categories=celltype_names).codes, type_codes)):
    raise ValueError("在执行期间输入对象有变化，请重新从 4B.0 运行")
write_obs4b = obs.copy(deep=False)
for col in removed_obs4b:
    del write_obs4b[col]
write_obs4b["sa_core_uid"], write_obs4b["sa_partition"] = core_id4, part_id4
write_obs4b["sa_ix"], write_obs4b["sa_iy"] = ix_all, iy_all
write_obs4b["sa_in_tissue"] = cn_all >= 0
write_obs4b["sa_niche"] = pd.Categorical.from_codes(cn_all, categories=niche_labels)


# 和旧版逐列对齐，便于原有 CSV、H5AD 及下游脚本继续按同一顺序取列。
partition_area = partition_area[[
    "partition_id", "core_uid", "spatial_group", "n_input", *core_keys, "sample_std", "partition",
    "patient_id", "group", "nx", "ny", "x0_um", "y0_um", "n_pixels", "n_cells", "n_outside",
    "n_multi_cell_pixels", "n_niche_disagree", "n_unsupported_pixels", "n_unassigned_pixels",
    "n_unassigned_cells", "n_source_unassigned", "map_file", "tissue_mm2", "density_cells_mm2",
    "pct_cn_disagree", "pct_unassigned_area", "coverage_status", "mask_source",
]]
core_area = core_area[[
    *meta_cols, "n_partitions", "n_input", "n_outside", "sum_n_pixels", "sum_n_cells", "n_disagree",
    "sum_unassigned_pixels", "mask_source", "coverage_status", "sum_partition_mm2", "tissue_mm2",
    "n_cells", "density_cells_mm2", "core_qc_pass",
]]
area_tables = {
    "partition_area": partition_area, "partition_niche_area": partition_niche_area,
    "partition_celltype_density": partition_celltype_density,
    "partition_niche_celltype_density": partition_niche_celltype_density,
    "core_area": core_area, "core_niche_area": core_niche_area,
    "core_celltype_density": core_celltype_density, "core_niche_celltype_density": core_niche_celltype_density,
}

settings4 = dict(settings_a, stage="4B", run_id=run_id4b,
    input_4b="memory" if input_path4b is None else str(input_path4b.resolve()),
    grid_input_4b="embedded" if grid_path4b is None else str(grid_path4b.resolve()),
    output_4b=str(OUT_GRID.resolve()), archive_4b=OUT_GRID.name,
    latest_4b=GRID_FILE_B_LATEST.name, update_main_4b=bool(UPDATE_MAIN_4B), main_4b=MAIN_H5AD.name,
    color_maping=palette_snapshot4b, reused_5a=bool(keep5a), reused_6a=bool(keep6a),
    removed_obs_4b=removed_obs4b, removed_uns_4b=removed_uns4b,
    assignment="nearest in-mask cell to pixel center in partition; ties by cell ID",
    outside_code=-1, unassigned_code=K, niche_labels=niche_labels, celltype_labels=celltype_names,
    area_denominator="all tissue pixels including Unassigned",
    min_niche_cells=int(MIN_NICHE_CELLS_PER_SPOT), min_niche_mm2=float(MIN_NICHE_AREA_MM2),
    versions_4b={"python": platform.python_version(), **{p: metadata.version(p) for p in
                 ["anndata", "numpy", "pandas", "matplotlib", "h5py"]}})
manifest_json = json.dumps(settings4, ensure_ascii=False, indent=2)
stored_grid = dict(stage="4B", grid_id=grid_id, geometry_id=grid_id, run_id=run_id4b,
                   grid_um=GRID_UM, pixel_mm2=pixel_mm2, niche_labels=niche_labels,
                   manifest_json=manifest_json, maps_npz=grid_maps)
partition_area[["partition_id", "core_uid", "spatial_group", "n_input", *core_keys,
                "sample_std", "partition", "patient_id", "group"]].to_csv(OUT_GRID / "partition_index.csv", index=False)
for name, frame in area_tables.items():
    frame.to_csv(OUT_GRID / f"{name}.csv", index=False, na_rep="NA")
    save_df = frame.copy()
    save_df.index = save_df.index.astype(str)
    for col in save_df.select_dtypes(include=["object", "string"]).columns:
        save_df[col] = pd.Categorical(save_df[col])
    stored_grid[name] = save_df
# 在临时对象上作整列替换，不复制 X、layers 和邻接图，也不提前清空旧结果。
next_uns4b = {k: v for k, v in source4b.uns.items() if k not in removed_uns4b}
next_uns4b["spatial_grid"] = stored_grid
next_uns4b["sa_niche_colors"] = niche_colors_grid
(OUT_GRID / "manifest.json").write_text(manifest_json, encoding="utf-8")
GRID_FILE = OUT_GRID / "tumor_spatial_grid.h5ad"
draft4b = _shallow_copy4b(source4b)
try:
    draft4b.obs = write_obs4b.copy(deep=False)
    draft4b.var = source4b.var.copy(deep=False)
    draft4b.uns = next_uns4b
    if source4b.raw is not None:
        draft4b.raw = ad.AnnData(X=source4b.raw.X, obs=pd.DataFrame(index=source4b.obs_names),
                                 var=source4b.raw.var.copy(deep=False), varm=dict(source4b.raw.varm))
    # 压缩一次，保存完整历史记录。
    with TemporaryDirectory(dir=OUT_GRID) as tmp:
        tmp_file = Path(tmp) / GRID_FILE.name
        if hasattr(getattr(ad, "settings", None), "allow_write_nullable_strings"):
            with ad.settings.override(allow_write_nullable_strings=True):
                draft4b.write_h5ad(tmp_file, compression="gzip")
        else:
            draft4b.write_h5ad(tmp_file, compression="gzip")
        tmp_file.replace(GRID_FILE)

    # 两份根目录存档分开复制，互不依赖。全部准备成功后才切换，通用文件最后更新。
    targets4b = [GRID_FILE_B_LATEST] + ([MAIN_H5AD] if UPDATE_MAIN_4B else [])
    with TemporaryDirectory(dir=OUT) as tmp:
        stage4b = Path(tmp)
        for target4b in targets4b:
            pending4b = stage4b / target4b.name
            shutil.copyfile(GRID_FILE, pending4b)
            if pending4b.stat().st_size != GRID_FILE.stat().st_size:
                raise OSError(f"{target4b.name} 复制不完整，保留原来的根目录文件")
        # 临时保留旧 4B，便于第二次替换失败时恢复。仅临时备份尝试使用硬链接。
        backup4b = stage4b / "previous_4B.h5ad"
        if UPDATE_MAIN_4B and GRID_FILE_B_LATEST.is_file():
            try:
                os.link(GRID_FILE_B_LATEST, backup4b)
            except OSError:
                shutil.copyfile(GRID_FILE_B_LATEST, backup4b)
        (stage4b / GRID_FILE_B_LATEST.name).replace(GRID_FILE_B_LATEST)
        if UPDATE_MAIN_4B:
            try:
                (stage4b / MAIN_H5AD.name).replace(MAIN_H5AD)
            except OSError:
                if backup4b.exists():
                    backup4b.replace(GRID_FILE_B_LATEST)
                else:
                    GRID_FILE_B_LATEST.unlink(missing_ok=True)
                raise
    source4b.obs = write_obs4b
    source4b.uns = next_uns4b
    adata_sp = source4b
    obs = adata_sp.obs
finally:
    del draft4b, write_obs4b, next_uns4b

print("本轮历史存档", GRID_FILE.resolve())
print("固定 4B", GRID_FILE_B_LATEST.resolve())
if UPDATE_MAIN_4B:
    print("后续直接读", MAIN_H5AD.resolve())
print("grid_id", grid_id, "run_id", run_id4b, "结果表", len(area_tables))
print("如需重算已失效的汇总，请从相应下游模块首段开始。")


# %% 4B.9  选择分区和 ROI。仅重绘时运行 4B.0、4B.9–4B.13，不写回 adata_sp
if MAKE_PLOTS_4B:
    from io import BytesIO
    from pathlib import Path
    from hashlib import sha256
    import anndata as ad
    import json
    import numpy as np
    import pandas as pd

    # 默认优先本会话刚算完的对象。重启后读取固定 4B，指定 VIEW_H5AD_4B 时读取该历史版本。
    if VIEW_H5AD_4B is not None:
        plot_obj4b = ad.read_h5ad(Path(VIEW_H5AD_4B).expanduser())
    elif (globals().get("adata_sp") is not None and adata_sp.uns.get("spatial_grid", {}).get("stage") == "4B"
          and (not GRID_FILE_B_LATEST.is_file() or
               (globals().get("GRID_FILE") is not None and Path(GRID_FILE).resolve().parent.parent == OUT_M4.resolve()
                and adata_sp.uns["spatial_grid"]["run_id"] == globals().get("run_id4b")))):
        plot_obj4b = adata_sp
    else:
        plot_obj4b = ad.read_h5ad(GRID_FILE_B_LATEST if GRID_FILE_B_LATEST.is_file() else MAIN_H5AD)
    sg4 = plot_obj4b.uns["spatial_grid"]
    if sg4.get("stage") != "4B":
        raise ValueError("需读入完成 4B 的对象，请核对 4B.0 的 VIEW_H5AD_4B")
    grid_id, run_id4b = str(sg4["grid_id"]), str(sg4["run_id"])
    GRID_UM, pixel_mm2 = float(sg4["grid_um"]), float(sg4["pixel_mm2"])
    plot_cfg4b = json.loads(sg4["manifest_json"])
    mask_source = plot_cfg4b["mask_source"]
    if globals().get("color_maping") is None:
        color_maping = plot_cfg4b.get("color_maping")
    if not color_maping:
        raise NameError("请运行项目配色段以恢复 color_maping")
    # 独立重绘与历史回查不改写 OUT_GRID。重绘时按 run_id 独立保存图件。
    plot_dir4b = OUT_M4 / f"redraw_{run_id4b[:8]}"
    if VIEW_H5AD_4B is None and "GRID_FILE" in globals() and Path(GRID_FILE).parent.name == plot_cfg4b.get("archive_4b") and Path(GRID_FILE).resolve().parent.parent == OUT_M4.resolve():
        plot_dir4b = Path(GRID_FILE).parent
    plot_obs4b = plot_obj4b.obs
    plot_xy4b = np.asarray(plot_obj4b.obsm["spatial_um"], dtype=float)
    core_keys = ["tech_std", "tma_id", "core_id"]
    meta_cols = ["core_uid", *core_keys, "sample_std", "patient_id", "group"]
    core_area = sg4["core_area"].reset_index(drop=True).copy()
    core_niche_area = sg4["core_niche_area"].reset_index(drop=True).copy()
    for table4 in (core_area, core_niche_area):
        for col in table4.select_dtypes(include="category"):
            table4[col] = table4[col].astype(object)
    niche_labels = list(sg4["niche_labels"])
    K = len(niche_labels) - 1
    if (plot_obs4b.NICHES.cat.categories.tolist() != niche_labels[:-1]
            or plot_obs4b.celltype.cat.categories.tolist() != json.loads(sg4["manifest_json"])["celltype_labels"]):
        raise ValueError("原始 Niche 分类与本次底图不一致")
    cn_source = plot_obs4b.NICHES.cat.codes.to_numpy(dtype=np.int32, copy=True)
    cn_source[cn_source < 0] = K
    cn_all = plot_obs4b.sa_niche.cat.codes.to_numpy(dtype=np.int32)
    grid_index = sg4["partition_area"]
    if plot_obj4b.n_obs != grid_index["n_input"].sum():
        raise ValueError("请从完整对象取图和分母，选目标细胞时仅在计数步骤筛选")
    # 快调。默认取组织面积最大的分区，可改成任意有效 partition_id。
    part4b = (str(grid_index.loc[grid_index.tissue_mm2.idxmax(), "partition_id"])
              if SHOW_PART is None else str(SHOW_PART))
    niche4b = niche_labels[0] if SHOW_NICHE is None else str(SHOW_NICHE)
    if part4b not in sg4["maps_npz"] or niche4b not in niche_labels:
        raise ValueError(f"请检查 4B.0 的 SHOW_PART 和 SHOW_NICHE。分区见 grid_index，可用 Niche 为 {niche_labels}")
    with np.load(BytesIO(sg4["maps_npz"][part4b].tobytes()), allow_pickle=False) as m:
        tissue = m["tissue"]
        cn = m["cn"]
        origin_xy_um = m["origin_xy_um"]
        grid_um = m["grid_um"].item()
        labels_grid = m["niche_labels"].tolist()
        xy_check4, label_check4 = m["xy_id_sha256"].item(), m["labels_sha256"].item()
        if m["grid_id"].item() != grid_id or m["run_id"].item() != run_id4b or m["partition_id"].item() != part4b:
            raise ValueError("网格版本或分区不符")
    ids = np.flatnonzero(plot_obj4b.obs["sa_partition"].eq(part4b).to_numpy())
    order4 = ids[np.argsort(plot_obs4b.index[ids].to_numpy(dtype=str), kind="stable")]
    digest4 = sha256("\0".join(plot_obs4b.index[order4].to_numpy(dtype=str)).encode("utf-8"))
    digest4.update(np.ascontiguousarray(plot_xy4b[order4], dtype="<f8").tobytes())
    label4 = sha256(np.ascontiguousarray(cn_source[order4], dtype="<i4").tobytes())
    label4.update(np.ascontiguousarray(plot_obs4b.celltype.cat.codes.to_numpy()[order4], dtype="<i8").tobytes())
    if digest4.hexdigest() != xy_check4 or label4.hexdigest() != label_check4:
        raise ValueError("指定分区的细胞 ID、坐标或原始标签与存档不符。请使用匹配的 4B 存档")
    ix = plot_obj4b.obs["sa_ix"].to_numpy()[ids]
    iy = plot_obj4b.obs["sa_iy"].to_numpy()[ids]
    qrow = grid_index.loc[grid_index["partition_id"] == part4b].iloc[0]
    actual_ij = np.floor((np.asarray(plot_obj4b.obsm["spatial_um"])[ids]-origin_xy_um)/grid_um).astype(np.int64)
    if (len(ids) != qrow["n_input"] or int(tissue.sum()) != qrow["n_pixels"]
            or not np.array_equal(actual_ij, np.column_stack([ix, iy]))):
        raise ValueError("细胞数、坐标或组织范围已改变，请核对原始 H5AD 和本次网格")
    if (list(plot_obj4b.obs["sa_niche"].cat.categories) != labels_grid
            or not np.array_equal(cn[iy, ix], plot_obj4b.obs["sa_niche"].cat.codes.to_numpy()[ids])):
        raise ValueError("当前细胞索引与所选地图不匹配")

    roi = tissue & (cn == labels_grid.index(niche4b))
    roi_cells = ids[roi[iy, ix]]
    roi_area_mm2 = int(roi.sum()) * sg4["pixel_mm2"]
    roi_density = len(roi_cells) / roi_area_mm2 if roi_area_mm2 > 0 else np.nan
    print(part4b, niche4b, "面积 mm²", roi_area_mm2, "细胞数", len(roi_cells), "密度 cells/mm²", roi_density)
    print(plot_obj4b.obs.iloc[roi_cells]["celltype"].value_counts())
    # 如需具体像素坐标，仅将选定 ROI 展平。无需为全部样本创建庞大的像素 DataFrame。
    roi_iy, roi_ix = np.nonzero(roi)
    roi_xy_um = origin_xy_um + (np.column_stack((roi_ix, roi_iy)) + .5) * grid_um


# %% 4B.10  读取 4B.0 的绘图设置、色表和期刊版式
if MAKE_PLOTS_4B:
    import json
    import warnings
    from pathlib import Path

    import matplotlib as mpl
    import matplotlib.pyplot as plt
    from matplotlib import font_manager
    from matplotlib.colors import ListedColormap
    from matplotlib.collections import LineCollection
    from matplotlib.patches import Patch
    from matplotlib.ticker import MaxNLocator
    from matplotlib.backends.backend_agg import RendererAgg
    from matplotlib.figure import Figure

    if min(CORES_PER_PAGE, HEAT_ROWS4, HEAT_COLS4) < 1:
        raise ValueError("4B.0 的分页数必须为正整数")
    simulated4 = SIMULATED4
    for file in FONT_FILES:
        font_manager.fontManager.addfont(str(Path(file).expanduser()))
    fonts = {f.name for f in font_manager.fontManager.ttflist}
    face = next(f for f in ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"] if f in fonts)
    draft = face not in ("Arial", "Helvetica")
    FIG_GRID = plot_dir4b / ("figures_draft" if draft else "figures")
    FIG_GRID.mkdir(parents=True, exist_ok=True)
    if draft:
        warnings.warn(f"未找到 Arial/Helvetica，{face} 仅用于校样，设置 FONT_FILES 后从 4B.10 重新绘图")
    rc_grid4 = {"font.family": face, "font.size": 6.5, "axes.labelsize": 7.5, "axes.titlesize": 7.5,
        "axes.grid": False, "axes.linewidth": .5, "axes.spines.top": False, "axes.spines.right": False,
        "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "xtick.direction": "out", "ytick.direction": "out",
        "xtick.major.size": 2.5, "ytick.major.size": 2.5, "xtick.major.width": .5, "ytick.major.width": .5,
        "figure.facecolor": "white", "axes.facecolor": "white", "savefig.facecolor": "white",
        "savefig.transparent": False, "savefig.bbox": None, "legend.frameon": False, "legend.fontsize": 6.25,
        "pdf.fonttype": 42, "ps.fonttype": 42, "pdf.use14corefonts": False,
        "text.usetex": False, "text.parse_math": False, "axes.labelpad": 1.7, "xtick.major.pad": 2.0,
        "ytick.major.pad": 2.0, "figure.dpi": 144}

    # 重新读取唯一色表，便于只改配色时直接重跑绘图段。保持 4B 的类别次序。
    palette4 = {str(k).strip().casefold(): v for k, v in color_maping.items()}
    if len(palette4) != len(color_maping):
        raise ValueError("color_maping 存在大小写或前后空格导致的重复项")
    plot_colors4 = [palette4[str(n).strip().casefold()] for n in niche_labels]
    # CN_07 和 Unassigned 的原色相近。只给 Unassigned 增加轮廓，不改动色值。
    outlines = ["none"] * K + ["#414141"]
    # 按 88 mm 单图实测图例尺寸。超长 Niche 名只在图例中缩写，在 CSV 保留完整标签。
    with mpl.rc_context(rc_grid4):
        probe4 = Figure(figsize=(88 / 25.4, 1), dpi=300)
        metric4 = RendererAgg(1050, 300, 300)
        font4 = font_manager.FontProperties(family=face, size=6.5)
        names4 = list(niche_labels)
        if any(metric4.get_text_width_height_descent(n, font4, False)[0] * 25.4 / 300 > 47
               or "\n" in n for n in names4):
            names4 = [f"CN_{i+1:02d}" for i in range(K)] + ["Unassigned"]
            print("长标签使用图例简写，完整映射见 CSV", dict(zip(names4, niche_labels)))
        legend_labels4 = dict(zip(niche_labels, names4))
        handles = [Patch(facecolor=c, edgecolor=e, linewidth=.45, label=n)
                   for n, c, e in zip(names4, plot_colors4, outlines)]
        # 快调：最多 6 列，自动减少列数以适配长标签。
        max_columns4 = int(np.ceil(len(handles) / np.ceil(len(handles) / 6)))
        for legend_cols in range(max_columns4, 0, -1):
            # Matplotlib 按列填充图例，将名字按行排列，便于按编号阅读。
            legend_handles4 = [h for c in range(legend_cols) for h in handles[c::legend_cols]]
            legend_kw = dict(handles=legend_handles4, ncol=legend_cols, loc="lower center", columnspacing=1.05,
                             handlelength=1, handletextpad=.35, labelspacing=.35, borderaxespad=0, borderpad=.1)
            probe_legend4 = probe4.legend(**legend_kw)
            probe_box4 = probe_legend4.get_window_extent(metric4)
            probe_legend4.remove()
            if probe_box4.width * 25.4 / 300 <= 84:
                break
        legend_mm = np.ceil(probe_box4.height * 25.4 / 300) + 3.0
        del probe4, probe_legend4


# %% 4B.10a  唯一的本地函数。只负责导出和版式检查
if MAKE_PLOTS_4B:
    def save_grid_figure(fig, stem, source, qc, combined):
        out = FIG_GRID / stem
        if simulated4:
            fig.text(1 - 2 / (fig.get_figwidth() * 25.4), 1 - 1 / (fig.get_figheight() * 25.4),
                     "Simulated", color="#515151", fontsize=6, va="top", ha="right")
        source = source.copy(deep=False)
        source["simulated"] = simulated4
        if "niche" in source:
            source["legend_label"] = source["niche"].map(legend_labels4)
        renderer = RendererAgg(int(fig.bbox.width), int(fig.bbox.height), fig.dpi)
        fig.draw(renderer)
        texts = list(fig.texts)
        risks = []
        for ax in fig.axes:
            texts.extend([ax.title, *ax.texts])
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
        for legend in fig.legends:
            texts.extend(legend.get_texts())
        texts = [t for t in texts if t.get_visible() and t.get_text()]
        pts = [t.get_fontsize() for t in texts]
        for t in [*texts, *fig.legends]:
            box = t.get_window_extent(renderer)
            if min(box.xmin, box.ymin) < -1 or box.xmax > fig.bbox.xmax + 1 or box.ymax > fig.bbox.ymax + 1:
                risks.append("检查文字或图例出界")
        for leg in fig.legends:
            legbox = leg.get_window_extent(renderer)
            if any(t.get_window_extent(renderer).overlaps(legbox) for t in texts if t not in leg.get_texts()):
                risks.append("检查图例和图中文字间距")
        report = dict(qc, simulated=simulated4, rotations_deg=sorted({t.get_rotation() for t in texts}),
            scale=qc.get("color_scale", "分类色，未截断"), missing="分母为零的密度保持 NA，空间图保留未分配区域",
            grid_id=grid_id, run_id=run_id4b, source_rows=len(source), mask_source=mask_source,
            grid_um=GRID_UM, pixel_mm2=pixel_mm2, size_mm=(fig.get_size_inches() * 25.4).round(3).tolist(),
            font=face, font_pt=[min(pts), max(pts)], draft_font=draft, png_dpi=600,
            method="描述性面积、计数与密度，无组间检验或 FDR", outliers_removed=0,
            n_outside_mask_total=int((cn_all < 0).sum()), layout_warnings=sorted(set(risks)))
        if risks:
            warnings.warn(stem + " / " + str(report["layout_warnings"]))
        for suffix in [".pdf", ".png"]:
            fig.savefig(out.with_suffix(suffix), dpi=600, bbox_inches=None)
        source.to_csv(out.with_suffix(".csv"), index=False, na_rep="NA")
        out.with_suffix(".qc.json").write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
        print(stem, report["size_mm"], "mm", report["font_pt"], "pt", report["layout_warnings"])
        if combined and SHOW_PLOTS:
            plt.show()
        plt.close(fig)


# %% 4B.11  逐分区核对细胞与像素。在 4B.0 更换 SHOW_PART 后重跑 4B.9–4B.11
if MAKE_PLOTS_4B:
    # 左侧为原始细胞 CN，右侧为有效组织内的像素 CN。两图同坐标、同朝向、同一色表。
    point_size = POINT_SIZE4 if POINT_SIZE4 is not None else (6.0 if len(ids) <= 1000 else (2.3 if len(ids) <= 5000 else .45))
    ny, nx = tissue.shape
    x0, y0 = origin_xy_um
    extent = [x0, x0 + nx * grid_um, y0, y0 + ny * grid_um]
    w_um, h_um = nx * grid_um, ny * grid_um
    scale_options = np.array([1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000])
    scale_um = scale_options[np.argmin(np.abs(scale_options - .14 * w_um))]
    if scale_um > w_um / 2:
        scale_um = w_um / 5
    colors_np = np.asarray(plot_colors4)
    cell_src = pd.DataFrame(dict(layer="cell", cell_id=plot_obs4b.index[ids], x_um=plot_xy4b[ids, 0], y_um=plot_xy4b[ids, 1],
        ix=ix, iy=iy, niche=np.asarray(niche_labels)[cn_source[ids]], in_tissue=cn_all[ids] >= 0))
    # 地图 CSV 按行程编码存储。每行是一段同色像素，ix_start 含端点，ix_stop 不含端点。
    edges = np.diff(np.pad(cn, ((0, 0), (1, 1)), constant_values=-1), axis=1)
    ry, rx = np.nonzero(edges)
    start = np.flatnonzero((rx < nx) & (cn[ry, np.minimum(rx, nx - 1)] >= 0))
    map_src = pd.DataFrame(dict(layer="pixel_run", iy=ry[start], ix_start=rx[start], ix_stop=rx[start + 1],
        niche=np.asarray(niche_labels)[cn[ry[start], rx[start]]]))
    if (map_src.ix_stop - map_src.ix_start).sum() != tissue.sum():
        raise ValueError("地图 Source Data 与有效组织像素不一致")
    for tab in [cell_src, map_src]:
        tab["partition_id"] = part4b
        tab["scale_bar_um"] = scale_um
        tab["grid_um"] = grid_um
        tab["x0_um"], tab["y0_um"] = x0, y0
        tab["nx"], tab["ny"] = nx, ny
        tab["color"] = tab["niche"].map(dict(zip(niche_labels, plot_colors4)))
    plot_cmap = ListedColormap(plot_colors4)
    plot_cmap.set_bad("white")
    # 用像素边界标出未分配区域，轮廓不掩盖真实的填充色。
    unassigned = cn == K
    uy, ux = np.nonzero(np.diff(np.pad(unassigned, ((0, 0), (1, 1))), axis=1))
    v = np.column_stack([ux, uy])
    uy, ux = np.nonzero(np.diff(np.pad(unassigned, ((1, 1), (0, 0))), axis=0))
    h = np.column_stack([ux, uy])
    segments = np.concatenate([np.stack([v, v + [0, 1]], axis=1), np.stack([h, h + [1, 0]], axis=1)])
    segments = origin_xy_um + segments * grid_um
    map_height = min(85, max(34, 80 * h_um / w_um))
    height = map_height + legend_mm + 11
    with mpl.rc_context(rc_grid4):
        for panels in [[0], [1], [0, 1]]:
            combined = len(panels) > 1
            pw = 90 if combined else 88
            width = pw * len(panels)
            fig = plt.figure(figsize=(width / 25.4, height / 25.4), layout="none")
            for pos, j in enumerate(panels):
                ax = fig.add_axes([(pos * pw + 3) / width, (legend_mm + 5) / height, (pw - 6) / width, map_height / height])
                if j == 0:
                    for group_ids, edge in [(ids[cn_source[ids] < K], "none"), (ids[cn_source[ids] == K], outlines[-1])]:
                        if len(group_ids):
                            ax.scatter(*plot_xy4b[group_ids].T, c=colors_np[cn_source[group_ids]], s=point_size,
                                       edgecolors=edge, linewidths=.35, rasterized=len(ids) > 5000)
                else:
                    ax.imshow(np.ma.masked_less(cn, 0), origin="lower", extent=extent, interpolation="nearest",
                              vmin=-.5, vmax=K + .5, cmap=plot_cmap)
                    if len(segments):
                        ax.add_collection(LineCollection(segments, colors=outlines[-1], linewidths=.3,
                                                         rasterized=len(segments) > 5000))
                ax.set(xlim=extent[:2], ylim=extent[2:], aspect="equal")
                ax.set_axis_off()
                ax.set_title(["Niche labels by cell", "Niche territories"][j], pad=2)
                ax.plot([.015, .015 + scale_um / w_um], [-2.1 / map_height] * 2, transform=ax.transAxes,
                        lw=1, color="black", solid_capstyle="butt", clip_on=False)
                ax.annotate(f"{scale_um:g} µm", (.015 + scale_um / w_um, -2.1 / map_height),
                            xycoords=ax.transAxes, xytext=(3, 0), textcoords="offset points",
                            ha="left", va="center", annotation_clip=False, fontsize=6.5)
                if combined:
                    fig.text((pos * pw + 1) / width, 1 - 1 / height, chr(65 + j), weight="bold", fontsize=8.5, va="top")
            fig.legend(bbox_to_anchor=(.5, .7 / height), **legend_kw)
            src = pd.concat([[cell_src, map_src][j] for j in panels], ignore_index=True)
            stem = "01_" + part4b + "_" + ("both" if combined else ["cells", "pixels"][panels[0]])
            qc = dict(n_pixels_by_niche=dict(zip(niche_labels, np.bincount(cn[tissue], minlength=K+1).tolist())),
                      n_outside_mask=int((cn_all[ids] < 0).sum()), partition_id=part4b,
                      n_cells=int(len(ids)), n_in_tissue=int((cn_all[ids] >= 0).sum()),
                      n_pixels=int(tissue.sum()), n_by_source_niche=dict(zip(niche_labels,
                      np.bincount(cn_source[ids], minlength=K + 1).tolist())), scale_bar_um=float(scale_um),
                      rasterized_cells=bool(0 in panels and len(ids) > 5000), raster_map=bool(1 in panels))
            save_grid_figure(fig, stem, src, qc, combined)


# %% 4B.12  按 core 比较绝对面积、面积百分比和总细胞密度。每页按原芯号顺序对齐
if MAKE_PLOTS_4B:
    # 不凭未知覆盖关系拼接 FOV。低于 QC 阈值的芯仍保留在描述图，待核实和零面积的芯单列。
    plot_cores = core_area.loc[core_area.tissue_mm2.gt(0)].copy()
    omitted = core_area.loc[~core_area.tissue_mm2.gt(0), "core_uid"].tolist()
    if omitted:
        print("未在整芯图中展示的 core（重叠待确认或有效面积为 0）", omitted)
    plot_cores["display"] = [" / ".join(str(t) for t in values if str(t))
                             for values in plot_cores[core_keys].itertuples(index=False, name=None)]
    # 统一全图左边距。过长或不唯一时，图上显示唯一芯号，源表保留原身份列。
    label_mm4 = max((metric4.get_text_width_height_descent(t, font4, False)[0] * 25.4 / 300
                     for t in plot_cores["display"]), default=0)
    if not plot_cores["display"].is_unique or label_mm4 > 35 or any("\n" in t for t in plot_cores["display"]):
        plot_cores["display"] = plot_cores.core_uid.astype(str)
        label_mm4 = 16
        print("已改用唯一 core_uid 显示，完整芯号见 Source Data")
    left_mm = max(15, np.ceil(label_mm4) + 4)
    with mpl.rc_context(rc_grid4):
        for first in range(0, len(plot_cores), CORES_PER_PAGE):
            cores = plot_cores.iloc[first:first + CORES_PER_PAGE]
            detail = core_niche_area.loc[core_niche_area.core_uid.isin(cores.core_uid)]
            y = np.arange(len(cores))
            body = max(20, 4.4 * len(cores))
            for panels in [[0], [1], [2], [0, 1, 2]]:
                combined = len(panels) > 1
                with_legend = panels != [2]
                width = 180 if combined else 88
                bottom = 9 + (legend_mm if with_legend else 1)
                height = bottom + body + 5
                gap = 9
                axis_w = (width - left_mm - 6 - gap * (len(panels) - 1)) / len(panels)
                fig = plt.figure(figsize=(width / 25.4, height / 25.4), layout="none")
                for pos, j in enumerate(panels):
                    left = left_mm + pos * (axis_w + gap)
                    ax = fig.add_axes([left / width, bottom / height, axis_w / width, body / height])
                    if j in [0, 1]:
                        metric = ["niche_area_mm2", "area_fraction_percent"][j]
                        matrix = detail.pivot(index="core_uid", columns="niche", values=metric).loc[cores.core_uid, niche_labels]
                        stacked = np.zeros(len(cores))
                        for name, color, edge in zip(niche_labels, plot_colors4, outlines):
                            values = matrix[name].to_numpy()
                            use = values > 0  # 零面积不绘制，避免 Unassigned 留下假轮廓线。
                            ax.barh(y[use], values[use], left=stacked[use], height=.70,
                                    color=color, edgecolor=edge, linewidth=.4)
                            stacked += values
                        if j == 0:
                            ax.set_xlim(0, plot_cores.tissue_mm2.max() * 1.05)
                        else:
                            ax.set(xlim=(0, 100), xticks=[0, 25, 50, 75, 100])
                    else:
                        ax.barh(y, cores.density_cells_mm2, height=.70, linewidth=0, color="#48515A")
                        ax.set_xlim(0, max(1., plot_cores.density_cells_mm2.max() * 1.05))
                    if j != 1:
                        ax.xaxis.set_major_locator(MaxNLocator(nbins=3 if combined else 4, min_n_ticks=2))
                    ax.set_yticks(y, labels=cores.display)
                    ax.set_ylim(len(y) - .5, -.5)
                    ax.tick_params(axis="y", length=0, labelleft=pos == 0, pad=2)
                    ax.tick_params(axis="x", pad=1.5)
                    ax.set_xlabel(["Niche area (mm²)", "Share of tissue (%)", "Cell density (cells/mm²)"][j])
                    if combined:
                        fig.text((1 if pos == 0 else left - 2) / width, 1 - .7 / height, chr(65 + j),
                                 weight="bold", fontsize=8.5, va="top")
                if with_legend:
                    fig.legend(bbox_to_anchor=(.5, .6 / height), **legend_kw)
                if panels == [2]:
                    src = cores[[*meta_cols, "display", "n_cells", "tissue_mm2", "density_cells_mm2", "core_qc_pass"]].copy()
                else:
                    src = detail.merge(cores[["core_uid", "display", "n_cells", "density_cells_mm2", "core_qc_pass"]].rename(
                        columns={"density_cells_mm2": "core_density_cells_mm2"}), on="core_uid", validate="many_to_one")
                    src["color"] = src["niche"].map(dict(zip(niche_labels, plot_colors4)))
                stem = f"02_core_{first // CORES_PER_PAGE + 1:02d}_" + ("all" if combined else ["area", "percent", "density"][panels[0]])
                qc = dict(n_cells=int(cores.n_cells.sum()), n_cores=len(cores), n_cells_by_core=cores.set_index("core_uid").n_cells.astype(int).to_dict(),
                          omitted=omitted, n_below_qc=int((~cores.core_qc_pass).sum()))
                save_grid_figure(fig, stem, src, qc, combined)


# %% 4B.13  可选：按芯查看某一种细胞在各 Niche 内的局部密度。只读 4B.8 的结果
if MAKE_PLOTS_4B:
    # 先执行 4B.9、4B.10 和 4B.10a。可改成 celltype 中的其他标签。这里不把 T/NK 混合群当作 T。
    import re

    density4 = sg4["core_niche_celltype_density"].reset_index(drop=True)
    metric4b = "density_within_niche_cells_mm2"
    heat4 = density4.loc[density4.celltype.eq(SHOW_TYPE4) & density4.tissue_mm2.gt(0)].copy()
    if heat4.empty or not heat4[metric4b].notna().any():
        print("没有可展示的整芯密度，跳过该图。可选类型", list(density4.celltype.unique()))
    else:
        # 按原始范围展示，不截断。白色为有面积但无该类细胞，灰色为无面积。保留低 QC 记录。
        cmap4b = mpl.colors.LinearSegmentedColormap.from_list("cn_density", ["#FFFFFF", "#FCA98F", "#99000D"])
        cmap4b.set_bad("#D0D0D0")
        vmax4 = float(heat4[metric4b].max()) or 1.0
        heat_order = core_area.loc[core_area.tissue_mm2.gt(0), "core_uid"].tolist()
        type_file4 = re.sub(r"[^\w-]", "_", SHOW_TYPE4)
        # 以编号标示列，上方细条沿用 Niche 颜色。完整标签、对应芯号及低面积标记写入 CSV。
        is_cn4 = all(re.fullmatch(r"CN_\d{1,3}", v) for v in niche_labels[:-1])
        col_ids4 = ([v[3:] for v in niche_labels[:-1]] if is_cn4 else [f"{i+1:02d}" for i in range(K)]) + ["U"]
        if not is_cn4:
            print("列为 Niche 顺序编号，映射见 Source Data", dict(zip(col_ids4, niche_labels)))
        alias4 = dict(zip(niche_labels, col_ids4))
        with mpl.rc_context(rc_grid4):
            for i4 in range(0, len(heat_order), HEAT_ROWS4):
                row4 = heat_order[i4:i4 + HEAT_ROWS4]
                for j4 in range(0, len(niche_labels), HEAT_COLS4):
                    cols4 = niche_labels[j4:j4 + HEAT_COLS4]
                    src = heat4.loc[heat4.core_uid.isin(row4) & heat4.niche.isin(cols4)].copy()
                    src["column_id"] = src.niche.map(alias4)
                    src["niche_color"] = src.niche.map(dict(zip(niche_labels, plot_colors4)))
                    z4 = src.pivot(index="core_uid", columns="niche", values=metric4b).loc[row4, cols4]
                    width = 88 if len(cols4) <= 12 else 180
                    body = max(12, 3.2 * len(row4))
                    height = body + 32
                    fig = plt.figure(figsize=(width/25.4, height/25.4), layout="none")
                    ax = fig.add_axes([15/width, 24/height, (width-18)/width, body/height])
                    mesh = ax.pcolormesh(np.ma.masked_invalid(z4.to_numpy(float)), cmap=cmap4b, vmin=0, vmax=vmax4,
                                         edgecolors="#ECECEC", linewidth=.22, rasterized=False)
                    ax.invert_yaxis()
                    ax.set_yticks(np.arange(len(row4)) + .5, labels=row4)
                    ax.set_xticks(np.arange(len(cols4)) + .5, labels=[alias4[c] for c in cols4])
                    ax.tick_params(length=0)
                    ax.set_xlabel(("Niche" if is_cn4 else "Niche index") + " (U = unassigned)")
                    ax.bar(np.arange(len(cols4)) + .5, 1.6/body, bottom=1+.6/body, width=.99,
                           transform=ax.get_xaxis_transform(), clip_on=False,
                           color=plot_colors4[j4:j4+len(cols4)], edgecolor=outlines[j4:j4+len(cols4)], linewidth=.35)
                    ax.set_xlim(0, len(cols4))
                    ax.set_ylim(len(row4), 0)
                    cax = fig.add_axes([15/width, 8/height, 41/width, 2.1/height])
                    bar = fig.colorbar(mesh, cax=cax, orientation="horizontal", ticks=np.linspace(0, vmax4, 3),
                                       format=mpl.ticker.StrMethodFormatter("{x:,.0f}") if 10 <= vmax4 < 1e6 else "%.3g")
                    bar.solids.set_rasterized(False)
                    bar.outline.set_linewidth(.35)
                    bar.ax.tick_params(length=2, labelsize=6)
                    cax.set_title(f"{SHOW_TYPE4.replace('_', ' ')} density (cells/mm²)", fontsize=7, loc="left", pad=1.5)
                    fig.text(62/width, 9/height, "No area", fontsize=6.5, ha="left", va="center",
                             bbox=dict(facecolor="#D0D0D0", edgecolor="none", pad=1.4))
                    stem = f"03_{type_file4}_density_{i4//HEAT_ROWS4+1:02d}_{j4//HEAT_COLS4+1:02d}"
                    qc = dict(celltype=SHOW_TYPE4, n_cores=len(row4), n_cells=int(src.n_cells.sum()),
                              n_zero_area=int(z4.isna().sum().sum()), n_zero_density=int((z4 == 0).sum().sum()),
                              n_clipped=0, color_scale=[0, vmax4], metric=metric4b, column_ids=alias4)
                    save_grid_figure(fig, stem, src, qc, True)


# %% 4B.14  快速只读查询｜重启后运行 4B.0 和本段，无需载入整份表达矩阵或 color_maping
import json
import h5py
from pathlib import Path
try:
    from anndata.io import read_elem as _read4b
except ImportError:
    from anndata.experimental import read_elem as _read4b

view_h5ad4b = GRID_FILE_B_LATEST if VIEW_H5AD_4B is None else Path(VIEW_H5AD_4B).expanduser()
if VIEW_H5AD_4B is None and not view_h5ad4b.is_file():
    view_h5ad4b = MAIN_H5AD
if not view_h5ad4b.is_file():
    raise FileNotFoundError("请检查 4B.0 的 OUT 或 VIEW_H5AD_4B，或先完成 4B.0–4B.8")
with h5py.File(view_h5ad4b, "r") as f4b:
    if "uns/spatial_grid" not in f4b or _read4b(f4b["uns/spatial_grid/stage"]) != "4B":
        raise ValueError(f"{view_h5ad4b} 不含 4B 结果，先运行 4B 或指定已有 4B 存档")
    v4 = f4b["uns/spatial_grid"]
    view_params4b = json.loads(_read4b(v4["manifest_json"]))
    if (view_params4b["run_id"] != _read4b(v4["run_id"]) or view_params4b["grid_id"] != _read4b(v4["grid_id"])):
        raise ValueError("4B 参数与网格编号不一致")
    available4b = [k for k in v4 if k.startswith(("core_", "partition_"))]
    if not set(VIEW_TABLES4B).issubset(available4b):
        raise KeyError(f"VIEW_TABLES4B 只能选用以下表名 {available4b}")
    view_tables4b = {k: _read4b(v4[k]).reset_index(drop=True) for k in VIEW_TABLES4B}

print("已读取", view_h5ad4b.resolve())
print("分析输入", view_params4b.get("input_4b", "旧版未记录"))
print("历史目录", view_params4b.get("output_4b", "旧版未记录"))
print("底图编号", view_params4b["grid_id"], "标注编号", view_params4b["run_id"])
print("步长 µm", view_params4b["grid_um"], "像素面积 mm²", view_params4b["pixel_mm2"],
      "组织来源", view_params4b["mask_source"])
print("Niche 质控下限", view_params4b["min_niche_cells"], "个细胞，", view_params4b["min_niche_mm2"], "mm²")
print("可用表", available4b)
for name4b, table4b in view_tables4b.items():
    preview4b = [k for k in ("core_id", "partition_id", "niche", "celltype", "tissue_mm2", "niche_area_mm2",
                 "area_fraction_percent", "n_niche_cells", "n_cells", "density_cells_mm2",
                 "density_within_niche_cells_mm2", "niche_qc_pass") if k in table4b]
    print(name4b, len(table4b), "行")
    print(table4b[preview4b].head(6).to_string(index=False))
# 查看整表：view_tables4b["core_niche_area"]。需要继续 5A/5B 时再读整个对象。
# import anndata as ad
# adata_sp = ad.read_h5ad(view_h5ad4b)
