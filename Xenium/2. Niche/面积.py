# %% 4.1  接第三部分的完整 adata_sp。只检查输入，不重复建图或聚类
from io import BytesIO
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
from matplotlib.colors import is_color_like

# 重启内核时，可先运行第二部分 2.1c 的项目配色，再取消下面两行注释。
# OUT = Path("请改为原来的输出根目录")
# adata_sp = ad.read_h5ad(OUT / "02_Niche_characterization/tumor_spatial_niche_characterized.h5ad")
if "adata_sp" not in globals() or "color_maping" not in globals():
    raise NameError("需要第三部分的 adata_sp 和项目 color_maping")
adata_sp = globals()["adata_sp"]
color_maping = globals()["color_maping"]
obs = adata_sp.obs
N = adata_sp.n_obs
run2 = adata_sp.uns["niche_run"]
if adata_sp.is_view or adata_sp.isbacked or N == 0 or N != run2["n_input"] or not obs.index.is_unique:
    raise ValueError("请使用未筛选的完整空间对象，不能只对目标细胞亚群重建组织面积")
xy_um = np.asarray(adata_sp.obsm["spatial_um"], dtype=np.float64)
if run2["spatial_unit"] != "um" or xy_um.shape != (N, 2) or not np.isfinite(xy_um).all():
    raise ValueError("需要已校准的两列微米坐标 x、y，请返回第二部分检查")
summary3 = adata_sp.uns["NICHES_summary"]
niche_names = obs["NICHES"].cat.categories.tolist()
celltype_names = obs["celltype"].cat.categories.tolist()
if (niche_names != list(summary3["niche_names"]) or celltype_names != list(summary3["celltypes"])
        or not np.array_equal(obs["NICHES"].notna(), obs["NICHES_eligible"])
        or obs["celltype"].isna().any() or "Unassigned" in niche_names):
    raise ValueError("请检查第三部分的 Niche、细胞注释和类别顺序")
niche_labels = niche_names + ["Unassigned"]  # 最后一类占用组织面积，组织外另记 -1
K, C = len(niche_names), len(celltype_names)
cn_source = obs["NICHES"].cat.codes.to_numpy(dtype=np.int32, copy=True)
cn_source[cn_source < 0] = K
type_codes = obs["celltype"].cat.codes.to_numpy(dtype=np.int64)
check_counts = np.bincount(cn_source * C + type_codes, minlength=(K + 1) * C).reshape(K + 1, C)
if not np.array_equal(check_counts[:K], summary3["niche_cell_counts"]):
    raise ValueError("细胞成员与第三部分不一致，请检查是否在中途修改过标签")
color_keys = {str(key).strip().casefold(): key for key in color_maping}
if len(color_keys) != len(color_maping):
    raise ValueError("color_maping 有仅空格或大小写不同的重复项")
missing = [v for v in niche_labels if v.strip().casefold() not in color_keys]
if missing:
    raise KeyError(f"请在 color_maping 中补齐 {missing}")
niche_colors_grid = [color_maping[color_keys[v.strip().casefold()]] for v in niche_labels]
if not all(is_color_like(v) for v in niche_colors_grid):
    raise ValueError("请检查 color_maping 的 Niche 色值")
print(N, "个细胞，", K, "个 CN，", C, "类细胞，未分配", int((cn_source == K).sum()))


# %% 4.2  确认 core 与独立坐标分区。先查看下表，再开始像素化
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


# %% 4.3  本节网格。原边界代码的 5 µm 像素、25 µm 组织支持范围
GRID_UM = 5.0
TISSUE_SUPPORT_UM = 25.0
MASK_DIR = None  # 可选，已配准的外部组织掩膜目录。格式见 Notebook，未提供时由细胞位置估算。
MAX_GRID_PIXELS = 20_000_000  # 单个分区上限，防止坐标单位或分区错误导致内存溢出

if not np.isfinite([GRID_UM, TISSUE_SUPPORT_UM]).all() or GRID_UM <= 0 or TISSUE_SUPPORT_UM < 0:
    raise ValueError("网格步长应为正，组织支持半径应为非负数，单位均为 µm")
pixel_mm2 = GRID_UM**2 / 1_000_000
mask_source = "cell_support" if MASK_DIR is None else "registered_mask"
OUT_M4 = Path(globals().get("OUT", ".")) / "03_Spatial_grid"
print("单像素面积", pixel_mm2, "mm²，组织来源", mask_source)
print("输出根目录", OUT_M4)


# %% 4.4  按分区逐一建图。只在这里定义一次原点、像素、有效组织和空间 Niche
# x 对应列 ix，y 对应行 iy。数组统一按 [iy, ix] 访问。负坐标同样采用 floor。
# 网格编号仅在本次运行内有效。每次重跑本段都会生成新编号，不覆盖上一次地图。
grid_id = uuid4().hex
OUT_GRID = OUT_M4 / f"grid_{GRID_UM:g}um_{mask_source}_{grid_id[:8]}"
MAP_DIR = OUT_GRID / "maps"
MAP_DIR.mkdir(parents=True, exist_ok=False)
part_info.to_csv(OUT_GRID / "partition_index.csv", index=False)
grid_maps, qc_rows = {}, []
ix_all = np.full(N, -1, np.int32)
iy_all = np.full(N, -1, np.int32)
part_all = np.full(N, -1, np.int32)
cn_all = np.full(N, -1, np.int32)
pixel_hist, cell_hist = [], []

# 建图前核对行序，避免重排细胞后沿用旧行号。
if not keys.index.equals(obs.index) or not obs.index.equals(adata_sp.obs_names):
    raise ValueError("细胞顺序发生变化，请重新运行 4.1 和 4.2")
for p, info in enumerate(part_info.itertuples(index=False)):
    pid = info.partition_id
    ids = partition_rows[pid]
    xy = xy_um[ids]

    # A. 默认使用细胞支持范围。若有外部组织标注，完全沿用其原点、范围和空洞。
    if MASK_DIR is None:
        pad = TISSUE_SUPPORT_UM + 2 * GRID_UM
        origin = np.floor((xy.min(axis=0) - pad) / GRID_UM) * GRID_UM
        upper = np.ceil((xy.max(axis=0) + pad) / GRID_UM) * GRID_UM
        nx, ny = map(int, np.ceil((upper - origin) / GRID_UM) + 1)
    else:
        with np.load(Path(MASK_DIR) / f"{pid}.npz", allow_pickle=False) as m:
            origin = np.asarray(m["origin_xy_um"], dtype=float)
            if (origin.shape != (2,) or not np.isfinite(origin).all()
                    or not np.isclose(m["grid_um"].item(), GRID_UM, rtol=0, atol=1e-9)):
                raise ValueError(f"{pid} 外部掩膜的原点或步长不符")
            for key in ["tech_std", "core_id", "tma_id", "spatial_group", "sample_std", "partition"]:
                if str(m[key].item()) != getattr(info, key):
                    raise ValueError(f"{pid} 的 {key} 与外部掩膜不一致")
            tissue = m["tissue"]
            if tissue.ndim != 2 or not np.isin(tissue, [0, 1]).all():
                raise ValueError("外部 tissue 必须为二维布尔或 0/1 数组")
            tissue = tissue.astype(bool, copy=False)
            ny, nx = tissue.shape

    if min(nx, ny) < 1 or nx * ny > MAX_GRID_PIXELS:
        raise MemoryError(f"{pid} 网格尺寸 {nx}×{ny} 异常，请核实芯号、分区和坐标单位")
    ix, iy = np.floor((xy - origin) / GRID_UM).astype(np.int64).T
    if np.any((ix < 0) | (ix >= nx) | (iy < 0) | (iy >= ny)):
        raise ValueError(f"{pid} 网格画布没有容纳全部质心。请扩展外部掩膜画布，不要把细胞裁到边界")
    ix_all[ids], iy_all[ids], part_all[ids] = ix, iy, p
    inside = np.ones(len(ids), dtype=bool) if MASK_DIR is None else tissue[iy, ix]

    # B. 全部有效细胞（含 CN 未分配和 UNKNOWN）参与。空白、孔洞不自动填满。
    seed = np.zeros((ny, nx), dtype=bool)
    seed[iy[inside], ix[inside]] = True
    if seed.any():
        support = ndi.distance_transform_edt(~seed, sampling=GRID_UM) <= TISSUE_SUPPORT_UM
    else:
        support = np.zeros_like(seed)
    if MASK_DIR is None:
        tissue = support.copy()
    if not np.array_equal(inside, tissue[iy, ix]):
        raise ValueError(f"{pid} 质心与掩膜未对齐")

    # C. 有效组织内每个像素恰有一个归属。外部标注内缺少细胞支持的区域保持 Unassigned。
    # 从实际质心向像素中心转移已有标签，不做平滑、不重新聚类、不做定向细胞距离分析。
    cn = np.full(tissue.shape, -1, dtype=np.int32)
    cn[tissue] = K
    pixels = np.flatnonzero(tissue & support)
    if len(pixels):
        eligible_ids = ids[inside]
        order = np.argsort(obs.index[eligible_ids].to_numpy(dtype=str), kind="stable")
        source_ids = eligible_ids[order]
        tree = cKDTree(xy_um[source_ids])
        for start in range(0, len(pixels), 200_000):
            idx = pixels[start:start + 200_000]
            yy, xx = np.unravel_index(idx, tissue.shape)
            centers = origin + (np.column_stack([xx, yy]) + .5) * GRID_UM
            ds, nn = tree.query(centers, k=2)
            winner = nn[:, 0].copy()
            # 等距时按细胞 ID 字典序定归属，保持换行序后结果一致。
            ties = np.flatnonzero(ds[:, 0] == ds[:, 1])
            if len(ties):
                candidates = tree.query_ball_point(centers[ties], np.nextafter(ds[ties, 0], np.inf))
                winner[ties] = [min(pool) for pool in candidates]
            cn.flat[idx] = cn_source[source_ids[winner]]
        del tree
    if not np.array_equal(cn >= 0, tissue):
        raise ValueError(f"{pid} 组织与 Niche 图不一致")

    # D. 面积按像素计数，细胞按质心逐个计数。同一像素可有多个细胞。
    landing = cn[iy, ix]
    cn_all[ids] = landing
    counts_px = np.bincount(cn[tissue], minlength=K + 1)
    counts_ct = np.bincount(landing[inside] * C + type_codes[ids[inside]],
                            minlength=(K + 1) * C).reshape(K + 1, C)
    if counts_px.sum() != tissue.sum() or counts_ct.sum() != inside.sum():
        raise ValueError(f"{pid} 像素数或细胞数不守恒")
    pixel_hist.append(counts_px)
    cell_hist.append(counts_ct)
    _, occupancy = np.unique(iy[inside] * nx + ix[inside], return_counts=True)
    n_diff = np.count_nonzero(inside & (landing != cn_source[ids]))
    n_tissue = int(tissue.sum())
    qc_rows.append(dict(partition_id=pid, nx=nx, ny=ny, x0_um=origin[0], y0_um=origin[1],
        n_pixels=n_tissue, n_cells=int(inside.sum()), n_outside=int((~inside).sum()),
        n_multi_cell_pixels=int((occupancy > 1).sum()), n_niche_disagree=int(n_diff),
        n_unsupported_pixels=int(n_tissue - len(pixels)), n_unassigned_pixels=int(counts_px[K]),
        n_unassigned_cells=int(counts_ct[K].sum()), n_source_unassigned=int((cn_source[ids] == K).sum()),
        map_file=f"maps/{pid}.npz"))

    # E. 一张图同时写入压缩文件和 H5AD 的压缩字节，后续可只携带 H5AD。
    # 不将数百万像素伪装成细胞加入 obs，不存整张重复坐标表。
    with BytesIO() as buf:
        np.savez_compressed(buf, grid_id=grid_id, partition_id=pid, core_uid=info.core_uid,
            core_id=info.core_id, tma_id=info.tma_id, tech_std=info.tech_std,
            spatial_group=info.spatial_group, sample_std=info.sample_std, partition=info.partition, origin_xy_um=origin,
            grid_um=GRID_UM, pixel_mm2=pixel_mm2, tissue=tissue, cn=cn,
            niche_labels=np.asarray(niche_labels, dtype=str), mask_source=mask_source)
        payload = buf.getvalue()
    (MAP_DIR / f"{pid}.npz").write_bytes(payload)
    grid_maps[pid] = np.frombuffer(payload, dtype=np.uint8)
    del tissue, cn, seed, support, pixels

if np.any(part_all < 0) or sum(len(v) for v in partition_rows.values()) != N:
    raise ValueError("细胞未唯一归属空间分区")
pixel_hist = np.stack(pixel_hist)     # 分区 × 地域 Niche
cell_hist = np.stack(cell_hist)       # 分区 × 地域 Niche × 细胞类型
partition_area = part_info.merge(pd.DataFrame(qc_rows), on="partition_id", validate="one_to_one")
partition_area["tissue_mm2"] = partition_area["n_pixels"] * pixel_mm2
partition_area["density_cells_mm2"] = partition_area["n_cells"] / partition_area["tissue_mm2"].replace(0, np.nan)
partition_area["pct_cn_disagree"] = 100 * partition_area["n_niche_disagree"] / partition_area["n_cells"].replace(0, np.nan)
partition_area["pct_unassigned_area"] = 100 * partition_area["n_unassigned_pixels"] / partition_area["n_pixels"].replace(0, np.nan)
print(partition_area[["partition_id", "core_uid", "n_cells", "n_outside", "tissue_mm2", "density_cells_mm2",
                      "pct_cn_disagree", "pct_unassigned_area"]].round(5).to_string(index=False, max_rows=30))


# %% 4.5  从分区汇总到 core。只合并已确认细胞和组织覆盖均不重复的分区
# 仅多分区芯需要填写。按 (tech_std, tma_id, core_id) 指定，未设玻片列时中间填 ""。
# 示例：CONFIRMED_DISJOINT = {("cosmx", "", "T01")}。请依据真实采集记录确认。
CONFIRMED_DISJOINT = set()

# 保留原稿的质控阈值作标记，同时输出未筛选密度。不会删掉低细胞数或低面积的区域。
MIN_SPOT_CELLS_AREA = 50
MIN_NICHE_CELLS_PER_SPOT = 10
MIN_NICHE_AREA_MM2 = 0.0005

meta_cols = ["core_uid", *core_keys, "sample_std", "patient_id", "group"]
core_meta = partition_area[meta_cols].copy()
for key in ["patient_id", "group"]:
    core_meta[key] = core_meta[key].replace("", np.nan)
core_area = core_meta.groupby("core_uid", sort=True, as_index=False).first().fillna("")
core_numbers = partition_area.groupby("core_uid", sort=True).agg(
    n_partitions=("partition_id", "size"), n_input=("n_input", "sum"),
    n_outside=("n_outside", "sum"), sum_n_pixels=("n_pixels", "sum"), sum_n_cells=("n_cells", "sum"),
    n_disagree=("n_niche_disagree", "sum"), sum_unassigned_pixels=("n_unassigned_pixels", "sum"))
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

# 同一 core 先加像素数和细胞数，最后再算面积、比例和密度。不能平均各 FOV 的比例或密度。
pos = pd.Index(core_area.core_uid).get_indexer(partition_area.core_uid)
if (pos < 0).any():
    raise ValueError("分区与 core 未对齐")
core_px = np.zeros((len(core_area), K + 1), dtype=np.int64)
core_ct = np.zeros((len(core_area), K + 1, C), dtype=np.int64)
np.add.at(core_px, pos, pixel_hist)
np.add.at(core_ct, pos, cell_hist)
print(core_area[["core_uid", "tech_std", "core_id", "coverage_status", "tissue_mm2",
                 "n_cells", "density_cells_mm2", "core_qc_pass"]].round(6).to_string(index=False, max_rows=30))


# %% 4.6  每个 core 和分区的 Niche 面积、面积占比、区域内总细胞及分类型密度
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


# %% 4.7  守恒校验。用真实质心回查原图，逐分区、逐芯、逐类型核对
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


# %% 4.8  在原空间对象上新增 sa_ 列和独立的 spatial_grid，不改写第三部分的 NICHES
# 重新执行本段会更新第四部分字段。原第三部分 H5AD 和此前的网格目录保持不变。
obs["sa_core_uid"] = keys["core_uid"]
obs["sa_partition"] = pd.Categorical.from_codes(part_all, categories=part_info.partition_id.tolist())
obs["sa_ix"], obs["sa_iy"] = ix_all, iy_all
obs["sa_in_tissue"] = cn_all >= 0
obs["sa_niche"] = pd.Categorical.from_codes(cn_all, categories=niche_labels)
adata_sp.uns["sa_niche_colors"] = niche_colors_grid

area_tables = {
    "partition_area": partition_area, "partition_niche_area": partition_niche_area,
    "partition_celltype_density": partition_celltype_density,
    "partition_niche_celltype_density": partition_niche_celltype_density,
    "core_area": core_area, "core_niche_area": core_niche_area,
    "core_celltype_density": core_celltype_density, "core_niche_celltype_density": core_niche_celltype_density,
}
settings4 = dict(grid_id=grid_id, core_key=CORE_KEY, tma_key=TMA_KEY or "", spatial_key="spatial_um",
    grid_um=GRID_UM, tissue_support_um=TISSUE_SUPPORT_UM, pixel_mm2=pixel_mm2, mask_source=mask_source,
    mask_directory=str(Path(MASK_DIR).resolve()) if MASK_DIR is not None else "",
    coordinate_rule="floor((xy - origin) / grid_um), array[iy, ix], center at index + 0.5",
    assignment="nearest in-mask cell to pixel center in partition; ties by cell ID",
    outside_code=-1, unassigned_code=K, niche_labels=niche_labels, celltype_labels=celltype_names,
    area_denominator="all tissue pixels including Unassigned", cell_count_rule="centroid in the same mask",
    confirmed_disjoint=sorted([list(v) for v in CONFIRMED_DISJOINT]),
    min_core_cells=MIN_SPOT_CELLS_AREA, min_niche_cells=MIN_NICHE_CELLS_PER_SPOT, min_niche_mm2=MIN_NICHE_AREA_MM2,
    versions={"python": platform.python_version(), **{p: metadata.version(p) for p in
              ["anndata", "numpy", "pandas", "scipy", "matplotlib", "h5py"]}})
manifest_json = json.dumps(settings4, ensure_ascii=False, indent=2)
stored_grid = dict(grid_id=grid_id, grid_um=GRID_UM, pixel_mm2=pixel_mm2, niche_labels=niche_labels,
                   manifest_json=manifest_json, maps_npz=grid_maps)
for name, frame in area_tables.items():
    frame.to_csv(OUT_GRID / f"{name}.csv", index=False, na_rep="NA")
    save_df = frame.copy()
    save_df.index = save_df.index.astype(str)
    for col in save_df.select_dtypes(include=["object", "string"]).columns:
        save_df[col] = pd.Categorical(save_df[col])
    stored_grid[name] = save_df
adata_sp.uns["spatial_grid"] = stored_grid
(OUT_GRID / "manifest.json").write_text(manifest_json, encoding="utf-8")
GRID_FILE = OUT_GRID / "tumor_spatial_grid.h5ad"
with TemporaryDirectory(dir=OUT_GRID) as tmp:
    tmp_file = Path(tmp) / GRID_FILE.name
    if hasattr(getattr(ad, "settings", None), "allow_write_nullable_strings"):
        with ad.settings.override(allow_write_nullable_strings=True):
            adata_sp.write_h5ad(tmp_file, compression="gzip")
    else:
        adata_sp.write_h5ad(tmp_file, compression="gzip")
    tmp_file.replace(GRID_FILE)
print("已保存含地图和 8 张统计表的空间对象", GRID_FILE)


# %% 4.9  复用示例。从 H5AD 直接取图，在同一掩膜内同时算面积和细胞数
# 重启内核后只需导入 numpy、BytesIO、anndata 并读回第四部分的 adata_sp。
from io import BytesIO
import numpy as np

sg4 = adata_sp.uns["spatial_grid"]
grid_index = sg4["partition_area"]
if adata_sp.n_obs != grid_index["n_input"].sum():
    raise ValueError("请从完整对象取图和分母，选目标细胞时仅在计数步骤筛选")
# 快调。默认取组织面积最大的分区，可改成任意有效 partition_id。
SHOW_PART = str(grid_index.loc[grid_index.tissue_mm2.idxmax(), "partition_id"])
SHOW_NICHE = str(sg4["niche_labels"][0])
with np.load(BytesIO(sg4["maps_npz"][SHOW_PART].tobytes()), allow_pickle=False) as m:
    tissue = m["tissue"]
    cn = m["cn"]
    origin_xy_um = m["origin_xy_um"]
    grid_um = m["grid_um"].item()
    labels_grid = m["niche_labels"].tolist()
    if m["grid_id"].item() != sg4["grid_id"] or m["partition_id"].item() != SHOW_PART:
        raise ValueError("网格版本或分区不符")
ids = np.flatnonzero(adata_sp.obs["sa_partition"].eq(SHOW_PART).to_numpy())
ix = adata_sp.obs["sa_ix"].to_numpy()[ids]
iy = adata_sp.obs["sa_iy"].to_numpy()[ids]
qrow = grid_index.loc[grid_index["partition_id"] == SHOW_PART].iloc[0]
actual_ij = np.floor((np.asarray(adata_sp.obsm["spatial_um"])[ids]-origin_xy_um)/grid_um).astype(np.int64)
if (len(ids) != qrow["n_input"] or int(tissue.sum()) != qrow["n_pixels"]
        or not np.array_equal(actual_ij, np.column_stack([ix, iy]))):
    raise ValueError("细胞数、坐标或组织范围已改变，请核对原始 H5AD 和本次网格")
if (list(adata_sp.obs["sa_niche"].cat.categories) != labels_grid
        or not np.array_equal(cn[iy, ix], adata_sp.obs["sa_niche"].cat.codes.to_numpy()[ids])):
    raise ValueError("当前细胞索引与所选地图不匹配")

roi = tissue & (cn == labels_grid.index(SHOW_NICHE))
roi_cells = ids[roi[iy, ix]]
roi_area_mm2 = int(roi.sum()) * sg4["pixel_mm2"]
roi_density = len(roi_cells) / roi_area_mm2 if roi_area_mm2 > 0 else np.nan
print(SHOW_PART, SHOW_NICHE, "面积 mm²", roi_area_mm2, "细胞数", len(roi_cells), "密度 cells/mm²", roi_density)
print(adata_sp.obs.iloc[roi_cells]["celltype"].value_counts())
# 如需具体像素坐标，仅将选定 ROI 展平。无需为全部样本创建庞大的像素 DataFrame。
roi_iy, roi_ix = np.nonzero(roi)
roi_xy_um = origin_xy_um + (np.column_stack((roi_ix, roi_iy)) + .5) * grid_um


# %% 4.10  可选出图。仅在这里设置本节绘图参数，计算与保存不依赖此段
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.colors import ListedColormap
from matplotlib.collections import LineCollection
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator
from matplotlib.backends.backend_agg import RendererAgg

FONT_FILES = globals().get("FONT_FILES", ())  # 可填本机已授权的 Arial 常规和粗体文件
SHOW_PLOTS = globals().get("SHOW_PLOTS", True)
for file in FONT_FILES:
    font_manager.fontManager.addfont(str(Path(file).expanduser()))
fonts = {f.name for f in font_manager.fontManager.ttflist}
face = next(f for f in ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"] if f in fonts)
draft = face not in ("Arial", "Helvetica")
FIG_GRID = OUT_GRID / ("figures_draft" if draft else "figures")
FIG_GRID.mkdir(exist_ok=True)
if draft:
    warnings.warn(f"未找到 Arial/Helvetica，{face} 仅用于校样，设置 FONT_FILES 后从 4.10 重新绘图")
mpl.rcParams.update({"font.family": face, "font.size": 6.5, "axes.labelsize": 7.5, "axes.titlesize": 7.5,
    "axes.grid": False, "axes.linewidth": .5, "axes.spines.top": False, "axes.spines.right": False,
    "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "xtick.direction": "out", "ytick.direction": "out",
    "xtick.major.size": 2.5, "ytick.major.size": 2.5, "xtick.major.width": .5, "ytick.major.width": .5,
    "figure.facecolor": "white", "axes.facecolor": "white", "savefig.facecolor": "white",
    "savefig.transparent": False, "savefig.bbox": None, "legend.frameon": False, "legend.fontsize": 6.25,
    "pdf.fonttype": 42, "ps.fonttype": 42, "pdf.use14corefonts": False})
# CN_07 和 Unassigned 的原色相近。只给 Unassigned 增加轮廓，不改动色值。
outlines = ["none"] * K + ["#414141"]
handles = [Patch(facecolor=c, edgecolor=e, linewidth=.45, label=n)
           for n, c, e in zip(niche_labels, niche_colors_grid, outlines)]
legend_cols = min(5, len(handles))  # 快调。自定义长名称可改成 3
legend_mm = 4 * np.ceil(len(handles) / legend_cols) + 2
legend_kw = dict(handles=handles, ncol=legend_cols, loc="lower center", columnspacing=1.05,
                 handlelength=1, handletextpad=.35, labelspacing=.35, borderaxespad=0)


# %% 4.10a  唯一的本地函数。只负责导出和版式检查
def save_grid_figure(fig, stem, source, qc, combined):
    out = FIG_GRID / stem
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
    report = dict(qc, grid_id=grid_id, source_rows=len(source), mask_source=mask_source,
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


# %% 4.11  逐分区核对细胞与像素。更换 4.9 中的 SHOW_PART 后重跑 4.9 和本段
# 左侧为原始细胞 CN，右侧为有效组织内的像素 CN。两图同坐标、同朝向、同一色表。
point_size = 2.3 if len(ids) <= 5000 else .45   # 快调，单位 pt²
ny, nx = tissue.shape
x0, y0 = origin_xy_um
extent = [x0, x0 + nx * grid_um, y0, y0 + ny * grid_um]
w_um, h_um = nx * grid_um, ny * grid_um
scale_options = np.array([1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000])
scale_um = scale_options[np.argmin(np.abs(scale_options - .14 * w_um))]
if scale_um > w_um / 2:
    scale_um = w_um / 5
colors_np = np.asarray(niche_colors_grid)
cell_src = pd.DataFrame(dict(layer="cell", cell_id=obs.index[ids], x_um=xy_um[ids, 0], y_um=xy_um[ids, 1],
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
    tab["partition_id"] = SHOW_PART
    tab["grid_um"] = grid_um
    tab["x0_um"], tab["y0_um"] = x0, y0
    tab["nx"], tab["ny"] = nx, ny
    tab["color"] = tab["niche"].map(dict(zip(niche_labels, niche_colors_grid)))
plot_cmap = ListedColormap(niche_colors_grid)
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
height = map_height + legend_mm + 13
for panels in [[0], [1], [0, 1]]:
    combined = len(panels) > 1
    pw = 90 if combined else 88
    width = pw * len(panels)
    fig = plt.figure(figsize=(width / 25.4, height / 25.4), layout="none")
    for pos, j in enumerate(panels):
        ax = fig.add_axes([(pos * pw + 3) / width, (legend_mm + 6) / height, (pw - 6) / width, map_height / height])
        if j == 0:
            for group_ids, edge in [(ids[cn_source[ids] < K], "none"), (ids[cn_source[ids] == K], outlines[-1])]:
                if len(group_ids):
                    ax.scatter(*xy_um[group_ids].T, c=colors_np[cn_source[group_ids]], s=point_size,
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
        ax.plot([.015, .015 + scale_um / w_um], [-.036, -.036], transform=ax.transAxes,
                lw=1, color="black", solid_capstyle="butt", clip_on=False)
        ax.text(.025 + scale_um / w_um, -.036, f"{scale_um:g} µm", ha="left", va="center",
                transform=ax.transAxes, fontsize=6.5)
        if combined:
            fig.text((pos * pw + 1) / width, 1 - 1 / height, chr(65 + j), weight="bold", fontsize=8.5, va="top")
    fig.legend(bbox_to_anchor=(.5, .7 / height), **legend_kw)
    src = pd.concat([[cell_src, map_src][j] for j in panels], ignore_index=True)
    stem = "01_" + SHOW_PART + "_" + ("both" if combined else ["cells", "pixels"][panels[0]])
    qc = dict(partition_id=SHOW_PART, n_cells=int(len(ids)), n_in_tissue=int((cn_all[ids] >= 0).sum()),
              n_pixels=int(tissue.sum()), n_by_source_niche=dict(zip(niche_labels,
              np.bincount(cn_source[ids], minlength=K + 1).tolist())), scale_bar_um=float(scale_um),
              rasterized_cells=bool(0 in panels and len(ids) > 5000), raster_map=bool(1 in panels))
    save_grid_figure(fig, stem, src, qc, combined)


# %% 4.12  按 core 比较绝对面积、面积百分比和总细胞密度。每页按原芯号顺序对齐
# 不凭未知覆盖关系拼接 FOV。低于 QC 阈值的芯仍保留在描述图，待核实和零面积的芯单列。
CORES_PER_PAGE = 16
plot_cores = core_area.loc[core_area.tissue_mm2.gt(0)].copy()
omitted = core_area.loc[~core_area.tissue_mm2.gt(0), "core_uid"].tolist()
if omitted:
    print("未在整芯图中展示的 core（重叠待确认或有效面积为 0）", omitted)
plot_cores["display"] = [" / ".join(str(t) for t in values if str(t))
                         for values in plot_cores[core_keys].itertuples(index=False, name=None)]
for first in range(0, len(plot_cores), CORES_PER_PAGE):
    cores = plot_cores.iloc[first:first + CORES_PER_PAGE]
    detail = core_niche_area.loc[core_niche_area.core_uid.isin(cores.core_uid)]
    y = np.arange(len(cores))
    left_mm = max(23, 1.18 * max(map(len, cores.display)) + 2)   # 快调。长芯号可修改 display
    if left_mm > 46:
        raise ValueError("芯号显示过长，请将 plot_cores['display'] 改为唯一的简写，如 core_uid")
    body = max(20, 4.4 * len(cores))
    for panels in [[0], [1], [2], [0, 1, 2]]:
        combined = len(panels) > 1
        with_legend = panels != [2]
        width = 180 if combined else 88
        bottom = 10 + (legend_mm if with_legend else 1)
        height = bottom + body + 5
        gap = 8
        axis_w = (width - left_mm - 5 - gap * (len(panels) - 1)) / len(panels)
        fig = plt.figure(figsize=(width / 25.4, height / 25.4), layout="none")
        for pos, j in enumerate(panels):
            left = left_mm + pos * (axis_w + gap)
            ax = fig.add_axes([left / width, bottom / height, axis_w / width, body / height])
            if j in [0, 1]:
                metric = ["niche_area_mm2", "area_fraction_percent"][j]
                matrix = detail.pivot(index="core_uid", columns="niche", values=metric).loc[cores.core_uid, niche_labels]
                stacked = np.zeros(len(cores))
                for name, color, edge in zip(niche_labels, niche_colors_grid, outlines):
                    values = matrix[name].to_numpy()
                    ax.barh(y, values, left=stacked, height=.70, color=color, edgecolor=edge, linewidth=.4)
                    stacked += values
                if j == 0:
                    ax.set_xlim(0, plot_cores.tissue_mm2.max() * 1.05)
                else:
                    ax.set(xlim=(0, 100), xticks=[0, 25, 50, 75, 100])
            else:
                ax.barh(y, cores.density_cells_mm2, height=.70, linewidth=0, color="#48515A")
                ax.set_xlim(0, max(1., plot_cores.density_cells_mm2.max() * 1.05))
            if j != 1:
                ax.xaxis.set_major_locator(MaxNLocator(nbins=4, min_n_ticks=2))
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
            src["color"] = src["niche"].map(dict(zip(niche_labels, niche_colors_grid)))
        stem = f"02_core_{first // CORES_PER_PAGE + 1:02d}_" + ("all" if combined else ["area", "percent", "density"][panels[0]])
        qc = dict(n_cores=len(cores), n_cells_by_core=cores.set_index("core_uid").n_cells.astype(int).to_dict(),
                  omitted=omitted, n_below_qc=int((~cores.core_qc_pass).sum()))
        save_grid_figure(fig, stem, src, qc, combined)
