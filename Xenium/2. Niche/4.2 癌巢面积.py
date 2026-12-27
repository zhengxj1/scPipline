# %% 5B.0  输入、输出、统计和绘图参数｜计算 5B.0–5B.9，重绘 5B.0 和 5B.10–5B.14a，查表 5B.0 和 5B.15
from pathlib import Path

# ① 输入。4A → 4B → 5A 以及 4A → 5A → 4B 两种顺序都可直接运行。
OUT = Path(globals().get("OUT", ".")).expanduser()    # 或指定项目根目录，例如 Path(r"D:/Xenium")
MAIN_H5AD = OUT / "adata_sp.h5ad"
INPUT_H5AD = None              # None 优先接内存 adata_sp，重启后读 MAIN_H5AD。强制读盘可填 MAIN_H5AD
SEGMENTATION_INPUT_5B = None   # None 使用同一对象中的 5A。两条分支分开时，仅从此处读取 5A 分割
# 两个存档独立时，可设置 INPUT_H5AD = OUT / "adata_sp_4B.h5ad"，SEGMENTATION_INPUT_5B = MAIN_H5AD。
# 主对象必须已做 4B，两个文件必须来自同一份 4A 底图。请勿先筛选细胞或 core。

# ② 输出。每轮写入新历史目录，再更新项目根目录的通用文件，原 4B 和 5A 独立存档保留。
OUT_M5 = OUT / "04_Spatial_regions"
UPDATE_MAIN_5B = True          # False 仅更新内存并保留本轮历史，根目录文件保持原样

# ③ 统计。主注释固定为 4B 的 celltype，其余层级独立统计，不跨层级相加。
CELLTYPE_KEYS = None           # None 自动加上已有的 cellanno_l2。也可填 ["celltype"] 或增加其他注释列
# 交集密度使用 celltype。无面积时密度为 NA，有面积且无细胞时密度为 0。
# 不重新定义组织或癌巢，不因 core_qc_pass 或 niche_qc_pass 自动删芯、删 Niche。

# ④ 绘图。只使用当前 color_maping 或已保存的项目色表。每张同时写出 PDF、PNG、CSV、qc.json。
MAKE_PLOTS_5B = True
SHOW_PLOTS = globals().get("SHOW_PLOTS", True)  # False 仍然导出文件，只关闭交互显示
FONT_FILES = globals().get("FONT_FILES", ())    # 例如本机 Arial 常规、粗体字体路径列表
SHOW_PART = None              # 如 "P000001"。默认取可判定分区中癌巢像素最多的一张，作分割质检
PLOT_CORE_UID = None          # 如 "C000003"。None 按平台汇总 Niche，指定后聚焦此芯
SHOW_REGION_UID = None        # 如 "P000001_R000001"。默认看所选分区中面积最大的一个癌巢和一个间质区域
DENSITY_KEY5 = "celltype"     # 5B.14 配对图所用注释层级
DENSITY_TYPE5 = "T_cell"      # 按完整标签匹配，如 "myoCAF"。未找到时仅跳过该图
CORES_PER_PAGE5 = 16          # 5B.14a 整芯概览每页最多展示的芯数
POINT_SIZE5 = None            # 5B.11a 参考细胞散点面积，单位 pt²。None 按细胞数自动调节
REGION_POINT_SIZE5 = None     # 5B.13 局部散点面积，单位 pt²
SIMULATED5 = bool(globals().get("SIMULATED5", False))  # 仅模拟数据设为 True
FIGURE_DIR_5B = None          # 默认随本轮归档，独立重绘写入 redraw_5B_*。也可指定图件父目录

# ⑤ 读取已保存的结果。此处只影响重绘、查表。计算新一轮时保持 VIEW_H5AD_5B = None。
VIEW_H5AD_5B = None           # 可填某轮历史 H5AD。默认通过 latest_5B.txt 定位，亦支持仅保留通用文件
VIEW_TABLES5B = ("core_summary", "region_area", "core_niche_overlap")
VIEW_ROWS_5B = 6

print("主输入", INPUT_H5AD if INPUT_H5AD is not None else
      ("内存 adata_sp" if globals().get("adata_sp") is not None else MAIN_H5AD.resolve()))
print("分割输入", SEGMENTATION_INPUT_5B if SEGMENTATION_INPUT_5B is not None else "主输入内的 5A")
print("历史目录", OUT_M5.resolve(), "  通用文件", MAIN_H5AD.resolve(),
      "5B.9 成功后更新" if UPDATE_MAIN_5B else "保持原样")
print("密度注释", CELLTYPE_KEYS or "celltype 及已有的 cellanno_l2", "目标类型", DENSITY_KEY5, DENSITY_TYPE5)


# %% 5B.1  汇合 4B 的 Niche 地图与 5A 的分割。只在同一份 4A 底图上叠加
from pathlib import Path
from io import BytesIO
from tempfile import TemporaryDirectory
from importlib import metadata
from hashlib import sha256
from uuid import uuid4
import json
import platform
import warnings
import numpy as np
import pandas as pd
import anndata as ad
from matplotlib.colors import is_color_like
# 只读取输入。通过 5B.8 各项校验并保存成功后，才更新原对象。
from copy import copy as _copy5b
from matplotlib.colors import to_hex
import shutil
import h5py

input_path5b = None
if INPUT_H5AD is None and globals().get("adata_sp") is not None:
    source5b = adata_sp
else:
    input_path5b = MAIN_H5AD if INPUT_H5AD is None else Path(INPUT_H5AD).expanduser()
    if not input_path5b.is_file():
        raise FileNotFoundError(f"未找到 {input_path5b}，请核对 5B.0 的 OUT 和 INPUT_H5AD")
    print("读取完整对象", input_path5b.resolve())
    source5b = ad.read_h5ad(input_path5b)
if source5b.is_view or source5b.isbacked:
    raise ValueError("请读入包含全部细胞的内存对象，可直接在 5B.0 指定 H5AD")
obs = source5b.obs.copy(deep=False)
N = source5b.n_obs
sg4 = source5b.uns.get("spatial_grid", {})
if sg4.get("stage") != "4B":
    raise ValueError("当前对象缺少 4B。可在此 5A 对象上先补做 4B，或按 5B.0 注释指定两份同网格的存档")
seg_path5b = None if SEGMENTATION_INPUT_5B is None else Path(SEGMENTATION_INPUT_5B).expanduser()
if seg_path5b is None:
    seg5 = source5b.uns.get("spatial_segmentation", {})
else:
    # 主输入提供完整细胞注释和 4B 的面积分母。外部分割文件只读对应分支，避免回退其他元数据。
    try:
        from anndata.io import read_elem as _read5b
    except ImportError:
        from anndata.experimental import read_elem as _read5b
    with h5py.File(seg_path5b, "r") as f5:
        if "uns/spatial_segmentation" not in f5:
            raise ValueError("指定文件不含 5A 的 spatial_segmentation")
        seg5 = _read5b(f5["uns/spatial_segmentation"])
if seg5.get("stage") != "5A":
    raise ValueError("请先完成 5A，或在 SEGMENTATION_INPUT_5B 指定已保存的分割文件")
grid_id4 = str(sg4["grid_id"])
grid_um, pixel_mm2 = float(sg4["grid_um"]), float(sg4["pixel_mm2"])
run_id4b, segmentation_id = str(sg4["run_id"]), str(seg5["run_id"])
cfg4 = json.loads(sg4["manifest_json"])
cfg5a = json.loads(seg5["manifest_json"])
if (grid_id4 != seg5["grid_id"] or grid_id4 != cfg5a["grid_id"] or grid_id4 != cfg4["grid_id"]
        or run_id4b != cfg4["run_id"] or segmentation_id != cfg5a["run_id"]
        or grid_um != cfg5a["grid_um"] or grid_um <= 0
        or pixel_mm2 != grid_um**2 / 1e6 or pixel_mm2 != cfg5a["pixel_mm2"]):
    raise ValueError("4B 和 5A 的版本、4A 网格编号或比例不一致。请从同一份 4A 存档建立两条分支")
print("4A 网格", grid_id4, "4B 标注", run_id4b, "5A 分割", segmentation_id)

# 恢复当前项目的唯一配色。当前内核中的色表优先，不自动生成或猜测类别颜色。
if not globals().get("color_maping"):
    prior_cfg5b = json.loads(source5b.uns.get("spatial_regions", {}).get("manifest_json", "{}"))
    color_maping = (source5b.uns.get("color_maping") or prior_cfg5b.get("color_maping")
                    or cfg4.get("color_maping"))
if not isinstance(color_maping, dict) or not color_maping:
    raise NameError("请运行项目配色段以恢复 color_maping，然后从 5B.1 开始")
qc_colors = {str(k).strip().casefold(): k for k in color_maping}
if len(qc_colors) != len(color_maping):
    raise ValueError("color_maping 存在仅大小写或空白不同的重复键")
for color_name in ["tumor_core", "stromal_region", "unassigned"]:
    if color_name not in qc_colors or not is_color_like(color_maping[qc_colors[color_name]]):
        raise KeyError(f"请在 color_maping 中核对 {color_name} 的配色")
palette5b = {str(k): (v if isinstance(v, str) else to_hex(v, keep_alpha=True))
             for k, v in color_maping.items() if is_color_like(v)}
comp_colors5b = [palette5b[str(qc_colors[k])] for k in ["tumor_core", "stromal_region", "unassigned"]]

if CELLTYPE_KEYS is None:
    CELLTYPE_KEYS = ["celltype"] + (["cellanno_l2"] if "cellanno_l2" in obs else [])
elif isinstance(CELLTYPE_KEYS, (tuple, list)):
    CELLTYPE_KEYS = list(CELLTYPE_KEYS)
else:
    raise TypeError("CELLTYPE_KEYS 请用列表，例如 ['celltype']，或设为 None")
if ("celltype" not in CELLTYPE_KEYS or len(set(CELLTYPE_KEYS)) != len(CELLTYPE_KEYS)
        or not set(CELLTYPE_KEYS).issubset(obs)):
    raise ValueError(f"注释列必须包含 celltype 且不能重复，缺少 {sorted(set(CELLTYPE_KEYS) - set(obs))}")
annotation_keys5b = tuple(CELLTYPE_KEYS)
print("本轮独立统计的注释层级", CELLTYPE_KEYS)


# %% 5B.2  汇总依据为当前 4B 身份和芯合并状态。5A 仅提供区域与参考身份
part4 = sg4["partition_area"].reset_index(drop=True).copy()
core4 = sg4["core_area"].reset_index(drop=True).copy()
qc5a = seg5["partition_qc"].reset_index(drop=True).copy()
if (not N or not obs.index.is_unique or obs.index.hasnans
        or N != part4.n_input.sum() or not part4.partition_id.is_unique or not core4.core_uid.is_unique
        or not qc5a.partition_id.is_unique or set(qc5a.partition_id) != set(part4.partition_id)):
    raise ValueError("请使用完整 4B 内存对象，确认细胞及分区与分割一致")
qc5a = qc5a.set_index("partition_id").loc[part4.partition_id.tolist()].reset_index()
meta_cols = ["core_uid", "tech_std", "tma_id", "core_id", "sample_std", "patient_id", "group"]
part_cols = ["partition_id", "spatial_group", "partition", *meta_cols]
base_cols = part_cols + ["n_input", "n_cells", "n_outside", "n_pixels", "tissue_mm2"]
for col in base_cols:
    if col in ("patient_id", "group"):
        # 允许 4A/5A 时还没有登记的患者元数据在 4B 补入。
        old, current = qc5a[col].astype("string").fillna(""), part4[col].astype("string").fillna("")
        if (old.ne("") & old.ne(current)).any():
            raise ValueError(f"4B 与 5A 的 {col} 冲突，请核对患者及组别")
    elif not np.array_equal(part4[col].to_numpy(), qc5a[col].to_numpy()):
        raise ValueError(f"4B 与 5A 的分区字段 {col} 不一致")
partition_qc = pd.concat([part4[base_cols], qc5a.drop(columns=base_cols)], axis=1)
part_rows = obs.groupby("sa_partition", observed=True, sort=False).indices
part_index = pd.Index(part4.partition_id).get_indexer(obs.sa_partition)
if ((part_index < 0).any() or set(part_rows) != set(part4.partition_id)
        or set(part_rows) != set(sg4["maps_npz"]) or set(part_rows) != set(seg5["maps_npz"])):
    raise ValueError("分区、网格和分割集合不一致")
for field, src in [("core_uid", "sa_core_uid"), ("core_id", cfg4["core_key"]), ("tech_std", "tech_std"),
                   ("sample_std", "sample_std"), ("spatial_group", "spatial_group"),
                   ("partition", "spatial_partition"), ("tma_id", cfg4["tma_key"])]:
    if src and not np.array_equal(obs[src].astype("string").str.strip().to_numpy(), part4[field].to_numpy()[part_index]):
        raise ValueError(f"{src} 与 4B 的空间身份不符")
xy = np.array(source5b.obsm["spatial_um"], dtype=np.float64, copy=True)
ix_all, iy_all = (obs[k].to_numpy(dtype=np.int64, copy=True) for k in ("sa_ix", "sa_iy"))
inside = obs.sa_in_tissue.to_numpy(dtype=bool, copy=True)
niche_labels = list(sg4["niche_labels"])
n_cn = len(niche_labels)
# 核对当前非空患者和分组信息，避免在旧的面积表上悄悄换组。
for field, src in [("patient_id", "patient_id"), ("group", "class")]:
    if src in obs:
        current = obs[src].astype("string").str.strip().fillna("")
        saved = part4[field].astype("string").fillna("").to_numpy()[part_index]
        if (current.ne("") & current.ne(saved)).any():
            raise ValueError(f"{src} 与 4B 信息冲突，请核对患者和分组，更新 4B 后再整合")
# AnnData 重排行时可能自动去掉未出现的类别。按名称恢复 4B 的字典，再逐分区核对真实标注。
for key, labels5b in [("sa_niche", niche_labels), ("NICHES", niche_labels[:-1]),
                      ("celltype", cfg4["celltype_labels"])]:
    if key not in obs or not set(obs[key].dropna().unique()).issubset(labels5b):
        raise ValueError(f"缺少 {key} 或出现新标签，请重新运行 4B")
    if not isinstance(obs[key].dtype, pd.CategoricalDtype) or obs[key].cat.categories.tolist() != labels5b:
        obs[key] = pd.Categorical(obs[key], categories=labels5b)
if obs.celltype.isna().any() or obs.sa_partition.isna().any() or obs.sa_in_tissue.isna().any():
    raise ValueError("主细胞类型、空间分区和组织掩膜列不得缺失，请核对 4A 及 4B")
cn_all = obs.sa_niche.cat.codes.to_numpy(dtype=np.int32, copy=True)
source_cn = obs.NICHES.cat.codes.to_numpy(dtype=np.int32, copy=True)
source_cn[source_cn < 0] = n_cn - 1
source_ct = obs.celltype.cat.codes.to_numpy(dtype=np.int64, copy=True)
comp_names = ["nest_proxy", "stroma_proxy", "unresolved"]
if (niche_labels != obs.sa_niche.cat.categories.tolist() or niche_labels[-1] != "Unassigned"
        or niche_labels[:-1] != obs.NICHES.cat.categories.tolist()
        or cfg4["celltype_labels"] != obs.celltype.cat.categories.tolist()
        or xy.shape != (N, 2) or not np.isfinite(xy).all() or not np.array_equal(cn_all >= 0, inside)):
    raise ValueError("细胞类型、Niche 分类或组织范围与 4B 不一致")
# 复用 5A 的分割，检查决定分割的原始身份。非上皮之间的重新标注不会改变已有分割。
epi_key5 = cfg5a["epithelial_key"]
ref_key5 = cfg5a["reference_column"]
epi_now = None
ref_now = None
if epi_key5 in obs:
    epi_now = obs[epi_key5].astype("string").str.strip().str.upper().eq(
        cfg5a["epithelial_type"].strip().upper()).fillna(False).to_numpy(dtype=bool, copy=True)
else:
    warnings.warn(f"4B 缺少 {epi_key5}，沿用 5A 保存的上皮身份，无法对照当前标注")
if ref_key5:
    if ref_key5 in obs:
        if not pd.api.types.is_bool_dtype(obs[ref_key5]):
            raise TypeError(f"5A 参考列 {ref_key5} 应为布尔型")
        ref_now = obs[ref_key5].fillna(False).to_numpy(dtype=bool, copy=True) & inside
    else:
        warnings.warn(f"4B 缺少参考列 {ref_key5}，按细胞 ID 复用 5A 已保存的参考身份")

# 6A 与 Niche 无关。仅保留能够逐分区验证的旧距离，5B 本身完全不计算距离。
sd5b = source5b.uns.get("spatial_signed_distance", {})
keep6a5b = (sd5b.get("stage") == "6A" and sd5b.get("grid_id") == grid_id4
            and sd5b.get("segmentation_id") == segmentation_id and "tumor_signed_boundary_um" in obs
            and "geometry_qc" in sd5b and set(sd5b.get("maps_npz", {})) == set(part_rows))
if keep6a5b:
    cfg6check = json.loads(sd5b.get("manifest_json", "{}"))
    keep6a5b = (cfg6check.get("run_id") == sd5b.get("run_id") and cfg6check.get("grid_id") == grid_id4
                and cfg6check.get("segmentation_id") == segmentation_id and cfg6check.get("n_obs") == N
                and cfg6check.get("grid_um") == grid_um and cfg6check.get("pixel_mm2") == pixel_mm2
                and sd5b["geometry_qc"].partition_id.is_unique
                and set(sd5b["geometry_qc"].partition_id) == set(part_rows))


# %% 5B.3  逐分区合并组织、Niche 和连通区域。每个组织像素只计入一次
# 不运行 DBSCAN，不扩张图像，不重新定义任何边界。新 run_id 专供 06–09 检查本轮整合版本。
run_id5 = uuid4().hex
comp_all = np.zeros(N, np.int8)
region_all = np.zeros(N, np.int32)
reference = np.zeros(N, bool)
pixel_overlap = np.zeros((len(part4), n_cn, 3), dtype=np.int64)
region_frames, region_cn_frames, maps5 = [], [], {}
for p, row in enumerate(partition_qc.itertuples(index=False)):
    pid = row.partition_id
    ids = part_rows[pid]
    ix, iy = ix_all[ids], iy_all[ids]
    sorted_ids = ids[np.argsort(obs.index[ids].to_numpy(dtype=str), kind="stable")]
    digest = sha256("\0".join(obs.index[sorted_ids].to_numpy(dtype=str)).encode("utf-8"))
    digest.update(np.ascontiguousarray(xy[sorted_ids], dtype="<f8").tobytes())
    labels_digest = sha256(np.ascontiguousarray(source_cn[sorted_ids], dtype="<i4").tobytes())
    labels_digest.update(np.ascontiguousarray(source_ct[sorted_ids], dtype="<i8").tobytes())
    with np.load(BytesIO(sg4["maps_npz"][pid].tobytes()), allow_pickle=False) as m4, \
         np.load(BytesIO(seg5["maps_npz"][pid].tobytes()), allow_pickle=False) as m5:
        for layer, version in [(m4, run_id4b), (m5, segmentation_id)]:
            if (layer["grid_id"].item() != grid_id4 or layer["run_id"].item() != version
                    or layer["partition_id"].item() != pid or layer["core_uid"].item() != row.core_uid
                    or layer["grid_um"].item() != grid_um or layer["xy_id_sha256"].item() != digest.hexdigest()):
                raise ValueError(f"{pid} 版本、ID 或坐标不一致。请从同一底图生成 4B 和 5A")
        if (m4["niche_labels"].tolist() != niche_labels or m4["labels_sha256"].item() != labels_digest.hexdigest()
                or m5["compartment_labels"].tolist() != ["outside", *comp_names]):
            raise ValueError(f"{pid} 的细胞标注已改变，先更新 4B 或 5A 后再整合")
        origin, tissue, cn = m4["origin_xy_um"], m4["tissue"], m4["cn"]
        comp, regions = m5["compartment"], m5["region_id"]
        if not np.array_equal(origin, m5["origin_xy_um"]):
            raise ValueError(f"{pid} 两个分支的原点不同")
        reference[sorted_ids] = m5["reference_sorted"]
        epi_saved = m5["epithelial_sorted"]
    if ((epi_now is not None and not np.array_equal(epi_saved, epi_now[sorted_ids]))
            or (ref_now is not None and not np.array_equal(reference[ids], ref_now[ids]))):
        raise ValueError(f"{pid} 的上皮或参考身份有变。复用 4A 网格重跑 5A 后再整合")
    if (len(ids) != row.n_input or not np.array_equal(origin, part4.loc[p, ["x0_um", "y0_um"]].to_numpy(float))
            or not np.array_equal(np.floor((xy[ids] - origin) / grid_um), np.column_stack([ix, iy]))
            or tissue.shape != (part4.at[p, "ny"], part4.at[p, "nx"]) or tissue.sum() != row.n_pixels
            or not (comp.shape == tissue.shape == cn.shape == regions.shape)
            or np.any((ix < 0) | (iy < 0) | (ix >= tissue.shape[1]) | (iy >= tissue.shape[0]))
            or not np.array_equal(tissue[iy, ix], inside[ids]) or not np.array_equal(cn[iy, ix], cn_all[ids])
            or not np.array_equal(cn >= 0, tissue) or not np.array_equal(comp > 0, tissue)
            or cn.min() < -1 or cn.max() >= n_cn or comp.min() < 0 or comp.max() > 3
            or not np.array_equal((regions > 0), (comp == 1) | (comp == 2))
            or not np.array_equal((regions > 0) & (regions <= row.n_nests), comp == 1)
            or int(reference[ids].sum()) != row.n_epi_kept or np.any(reference[sorted_ids] & ~epi_saved)
            or np.any(reference[ids] & ~inside[ids])):
        raise ValueError(f"{pid} 的组织、质心、分割、参考细胞或像素编码不匹配")
    comp_all[ids] = comp[iy, ix]
    region_all[ids] = regions[iy, ix]
    n_nests, n_stroma = int(row.n_nests), int(row.n_stroma_regions)
    if (regions.min() < 0 or regions.max() != n_nests + n_stroma
            or not np.array_equal(np.bincount(comp.ravel(), minlength=4)[1:],
                                  [row.n_nest_pixels, row.n_stroma_pixels, row.n_unresolved_pixels])):
        raise ValueError(f"{pid} 掩膜像素计数或连通区编号与 5A 存档不符")
    if keep6a5b:
        with np.load(BytesIO(sd5b["maps_npz"][pid].tobytes()), allow_pickle=False) as m6:
            keep6a5b = (m6["grid_id"].item() == grid_id4 and m6["run_id"].item() == sd5b["run_id"]
                        and m6["segmentation_id"].item() == segmentation_id
                        and m6["partition_id"].item() == pid and m6["core_uid"].item() == row.core_uid
                        and m6["grid_um"].item() == grid_um and np.array_equal(m6["origin_xy_um"], origin)
                        and m6["xy_id_sha256"].item() == digest.hexdigest()
                        and m6["compartment_sha256"].item() == sha256(np.ascontiguousarray(comp, dtype=np.int8)).hexdigest())
            if keep6a5b:
                signed5b = m6["signed_um"]
                keep6a5b = (signed5b.shape == comp.shape and np.array_equal(
                    signed5b[iy, ix], obs["tumor_signed_boundary_um"].to_numpy()[ids], equal_nan=True))
                del signed5b
    # 行为 Niche，列依次为癌巢、间质、未判定。每个组织像素只贡献一次。
    flat_code = cn[tissue].astype(np.int64) * 3 + comp[tissue] - 1
    pixel_overlap[p] = np.bincount(flat_code, minlength=n_cn * 3).reshape(n_cn, 3)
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
    # 稀疏长表只存有交叠的区域 × Niche，避免生成巨大的空组合表。
    on = regions > 0
    pair, n_pair = np.unique((regions[on].astype(np.int64) - 1) * n_cn + cn[on], return_counts=True)
    region_cn_frames.append(pd.DataFrame(dict(
        region_uid=np.asarray(uids, dtype=str)[pair // n_cn],
        niche=np.asarray(niche_labels)[pair % n_cn], n_overlap_pixels=n_pair)))

    # 沿用 06–09 的地图字段。直接取已保存的 comp 和 regions，记录其分割版本和 Niche 版本。
    with BytesIO() as buf:
        np.savez_compressed(buf, grid_id=grid_id4, run_id=run_id5, partition_id=pid, core_uid=row.core_uid,
            origin_xy_um=origin, grid_um=grid_um, compartment=comp, region_id=regions,
            segmentation_id=segmentation_id, niche_run_id=run_id4b,
            compartment_labels=np.asarray(["outside", *comp_names]))
        raw = buf.getvalue()
    maps5[pid] = np.frombuffer(raw, dtype=np.uint8)
    del raw
    del tissue, cn, comp, regions, flat_code, on


# %% 5B.4  每一个癌巢、每一个间质区域的面积及总密度，另给单个区域内的 Niche 构成
region_area = pd.concat(region_frames, ignore_index=True).merge(
    part4[part_cols], on="partition_id", how="left", validate="many_to_one")
region_area["area_mm2"] = region_area.n_pixels * pixel_mm2
region_area["density_cells_mm2"] = region_area.n_cells / region_area.area_mm2
region_niche_overlap = pd.concat(region_cn_frames, ignore_index=True).merge(
    region_area[["core_uid", "partition_id", "region_uid", "region_id", "compartment", "area_mm2"]],
    on="region_uid", how="left", validate="many_to_one")
region_niche_overlap["overlap_mm2"] = region_niche_overlap.n_overlap_pixels * pixel_mm2
region_niche_overlap["pct_of_region"] = 100 * region_niche_overlap.overlap_mm2 / region_niche_overlap.area_mm2
print(region_area[["core_uid", "region_uid", "compartment", "area_mm2", "n_cells", "density_cells_mm2"]].head(10))

# 逐区域复核 5A 中的 ID、类型、像素与质心数，防止区域对换。
saved_index = seg5["region_index"].set_index("region_uid")
if not saved_index.index.is_unique or not region_area.region_uid.is_unique or len(saved_index) != len(region_area):
    raise ValueError("区域编号缺失或重复")
saved_index = saved_index.reindex(region_area.region_uid)
for field in ["region_id", "partition_id", "compartment", "n_cells", "n_pixels"]:
    if not np.array_equal(saved_index[field].to_numpy(), region_area[field].to_numpy()):
        raise ValueError(f"区域 {field} 与 5A 不符")


# %% 5B.5  按分区、core 及平台汇总。只有第四部分允许合并的芯才给出整芯结果
# 同一芯的不同 FOV 只汇总计数和面积，不跨 FOV 合并连通区域。
aggregate_cols = ["n_nests", "n_stroma_regions", "n_epi_raw", "n_epi_kept"]
totals = partition_qc.groupby("core_uid", observed=True)[aggregate_cols].sum()
core_summary = core4[meta_cols + ["coverage_status", "n_partitions", "n_cells", "tissue_mm2", "core_qc_pass"]].copy()
core_summary = core_summary.join(totals, on="core_uid", validate="one_to_one")
core_summary["density_cells_mm2"] = core_summary.n_cells / core_summary.tissue_mm2.replace(0, np.nan)
partition_qc["density_cells_mm2"] = partition_qc.n_cells / partition_qc.tissue_mm2.replace(0, np.nan)
pool_ok = core_summary.coverage_status.isin(["single_partition", "confirmed_disjoint"]).to_numpy()
if not np.array_equal(pool_ok, core_summary.tissue_mm2.notna()):
    raise ValueError("第四部分的多视野合并状态与有效面积不匹配")
core_summary.loc[~pool_ok, aggregate_cols] = np.nan
p_to_c = pd.Index(core_summary.core_uid).get_indexer(part4.core_uid)
if (p_to_c < 0).any():
    raise ValueError("部分空间分区在第四部分找不到对应的 core")
core_pixels = np.zeros((len(core_summary), n_cn, 3), dtype=np.int64)
np.add.at(core_pixels, p_to_c, pixel_overlap)
# 在每个分区内给该区所有细胞同一行号，用于后面的计数。
part_index = pd.Index(part4.partition_id).get_indexer(obs.sa_partition)
if (part_index < 0).any():
    raise ValueError("有细胞未对应到第四部分的空间分区")
pcell = np.bincount((part_index[inside] * 3 + comp_all[inside] - 1),
                    minlength=len(part4) * 3).reshape(len(part4), 3)
ccell = np.zeros((len(core_summary), 3), dtype=np.int64)
np.add.at(ccell, p_to_c, pcell)

# 像素、质心都分为三类。不可判定的组织面积单列，避免把未判定误解成生物学上的 0。
for level, base, px, counts, valid in [
    ("partition", partition_qc, pixel_overlap, pcell, np.ones(len(part4), bool)),
    ("core", core_summary, core_pixels, ccell, pool_ok),
]:
    sums = px.sum(axis=1)
    assessed = sums[:, :2].sum(axis=1)
    base["assessed_mm2"] = np.where(valid, assessed * pixel_mm2, np.nan)
    base["pct_assessed"] = 100 * base.assessed_mm2 / base.tissue_mm2.replace(0, np.nan)
    for j, label in enumerate(["nest", "stroma", "unresolved"]):
        defined = valid & ((assessed > 0) | (j == 2))
        base[f"{label}_mm2"] = np.where(defined, sums[:, j] * pixel_mm2, np.nan)
        base[f"n_cells_{label}"] = np.where(defined, counts[:, j], np.nan)
        base[f"density_{label}_cells_mm2"] = base[f"n_cells_{label}"] / base[f"{label}_mm2"].replace(0, np.nan)
    base["assessment"] = np.select(
        [~valid, base.tissue_mm2.eq(0), assessed == 0, sums[:, 2] > 0],
        ["check_overlap", "empty_tissue", "unresolved", "partial"], default="complete")
    if not np.allclose(base.loc[valid, "tissue_mm2"], px.sum(axis=(1, 2))[valid] * pixel_mm2):
        raise ValueError(f"{level} 的面积与第四部分不符")
    if not np.array_equal(base.loc[valid, "n_cells"].to_numpy(), counts[valid].sum(axis=1)):
        raise ValueError(f"{level} 的细胞数与第四部分不符")
print(core_summary[["core_uid", "tech_std", "core_id", "assessment", "tissue_mm2", "nest_mm2",
                    "stroma_mm2", "unresolved_mm2", "n_nests", "n_stroma_regions"]].to_string(index=False, max_rows=24))


# %% 5B.6  每个 Niche 有多少面积位于癌巢和间质内？保留绝对面积、两个方向的百分比和未判定面积
# 平台表按面积合并，不平均各芯百分比，不跨平台混合。每种平台仅汇入可合并的非空芯。
eligible_cores = pool_ok & core_summary.tissue_mm2.gt(0).to_numpy()
tech_names = sorted(core_summary.tech_std[eligible_cores].unique().tolist())
tech_pixels = np.zeros((len(tech_names), n_cn, 3), dtype=np.int64)
tech_rows = []
for i, tech in enumerate(tech_names):
    use = eligible_cores & core_summary.tech_std.eq(tech).to_numpy()
    tech_pixels[i] = core_pixels[use].sum(axis=0)
    tech_rows.append(dict(tech_std=tech, n_cores=int(use.sum()),
        n_excluded=int(core_summary.tech_std.eq(tech).sum() - use.sum()),
        tissue_mm2=tech_pixels[i].sum() * pixel_mm2))
tech_summary = pd.DataFrame(tech_rows, columns=["tech_std", "n_cores", "n_excluded", "tissue_mm2"])

overlaps = {}
for level, base, cols, px, valid in [
    ("partition", partition_qc, part_cols + ["assessment", "tissue_mm2"], pixel_overlap, np.ones(len(part4), bool)),
    ("core", core_summary, meta_cols + ["coverage_status", "assessment", "tissue_mm2"], core_pixels, pool_ok),
    ("platform", tech_summary, tech_summary.columns.tolist(), tech_pixels, np.ones(len(tech_names), bool)),
]:
    table = base[cols].iloc[np.repeat(np.arange(len(base)), n_cn)].reset_index(drop=True)
    table["niche"] = np.tile(niche_labels, len(base))
    table["niche_area_mm2"] = np.repeat(valid, n_cn) * px.sum(axis=2).ravel() * pixel_mm2
    table.loc[~np.repeat(valid, n_cn), "niche_area_mm2"] = np.nan
    table["assessed_mm2"] = px[:, :, :2].sum(axis=2).ravel() * pixel_mm2
    table.loc[~np.repeat(valid, n_cn), "assessed_mm2"] = np.nan
    for j, label in enumerate(["nest", "stroma", "unresolved"]):
        area = pd.Series(px[:, :, j].ravel() * pixel_mm2).where(np.repeat(valid, n_cn))
        # 这个 CN 的面积中，有多少分到该类区域？三列合计 100%，未判单列。
        table[f"pct_{label}_of_niche"] = 100 * area / table.niche_area_mm2.replace(0, np.nan)
        # 该类区域的面积中，这个 CN 占多少？按列对各 CN 求和为 100%。
        denom = pd.Series(np.repeat(px[:, :, j].sum(axis=1) * pixel_mm2, n_cn))
        table[f"pct_niche_of_{label}"] = 100 * area / denom.replace(0, np.nan)
        table[f"{label}_mm2"] = area
        if j != 2:
            table[f"pct_{label}_of_assessed"] = 100 * area / table.assessed_mm2.replace(0, np.nan)
    # 有面积但整个 CN 都未判定时，只报告未判定面积和比例，不能推断癌巢/间质为 0。
    unknown = table.niche_area_mm2.gt(0) & table.assessed_mm2.eq(0)
    table.loc[unknown, ["nest_mm2", "stroma_mm2", "pct_nest_of_niche", "pct_stroma_of_niche"]] = np.nan
    overlaps[level] = table
partition_niche_overlap = overlaps["partition"]
core_niche_overlap = overlaps["core"]
platform_niche_overlap = overlaps["platform"]
print(platform_niche_overlap[["tech_std", "n_cores", "niche", "niche_area_mm2", "nest_mm2", "stroma_mm2",
    "unresolved_mm2", "pct_nest_of_niche", "pct_stroma_of_niche", "pct_niche_of_nest"]].round(5).to_string(index=False))

# 对单个连通区也给出反向比例。pct_of_region 是区域内部的构成，下面两列用该 Niche 的总面积作分母。
# 原表为稀疏长表，只记录实际相交的组合。整芯覆盖未确认时，按整芯计算的百分比为 NA。
for scale5b, unit5b, ref5b in [("partition", "partition_id", partition_niche_overlap),
                                ("core", "core_uid", core_niche_overlap)]:
    den5b = ref5b.set_index([unit5b, "niche"]).niche_area_mm2
    idx5b = pd.MultiIndex.from_frame(region_niche_overlap[[unit5b, "niche"]])
    area5b = den5b.reindex(idx5b).to_numpy(float)
    region_niche_overlap[f"pct_of_niche_in_{scale5b}"] = np.divide(
        100 * region_niche_overlap.overlap_mm2.to_numpy(float), area5b,
        out=np.full(len(area5b), np.nan), where=area5b > 0)


# %% 5B.7  各细胞类型在每个 core、每类组织及每个独立区域内的密度
# 与第四部分对齐的主注释为 celltype。若原始细分列存在，则额外独立计算其密度。
# 每个区域只在本分区编号。将局部编号一次性映射为 region_area 的连续行号。
n_each = (partition_qc.n_nests + partition_qc.n_stroma_regions).to_numpy(dtype=np.int64)
offsets = np.cumsum(n_each) - n_each
region_row = np.full(N, -1, dtype=np.int64)
assigned_region = region_all > 0
region_row[assigned_region] = offsets[part_index[assigned_region]] + region_all[assigned_region] - 1
if not np.array_equal(assigned_region, np.isin(comp_all, [1, 2])):
    raise ValueError("区域编号与癌巢间质掩膜不符")
if not np.array_equal(np.bincount(region_row[assigned_region], minlength=len(region_area)), region_area.n_cells):
    raise ValueError("实例表行序与细胞区域编号不符")

density_frames = {k: [] for k in ["partition", "core", "region", "whole_core"]}
for annotation in CELLTYPE_KEYS:
    types = obs[annotation].astype("string").str.strip().replace("", pd.NA).fillna("UNKNOWN")
    type_names = (obs.celltype.cat.categories.tolist() if annotation == "celltype"
                  else sorted(types.unique().tolist()))
    codes = pd.Categorical(types, categories=type_names).codes.astype(np.int64)
    nt = len(type_names)
    if (codes < 0).any():
        raise ValueError(f"请核查 {annotation} 注释")
    # 按落格位置计数，保留所有 0 组合。区域内的细胞不限于用于识别的上皮参考细胞。
    flat = (part_index[inside] * 3 + comp_all[inside] - 1) * nt + codes[inside]
    part_counts = np.bincount(flat, minlength=len(part4) * 3 * nt).reshape(len(part4), 3, nt)
    core_counts = np.zeros((len(core4), 3, nt), dtype=np.int64)
    np.add.at(core_counts, p_to_c, part_counts)
    rid = region_row[assigned_region] * nt + codes[assigned_region]
    region_counts = np.bincount(rid, minlength=len(region_area) * nt).reshape(len(region_area), nt)
    if not (np.array_equal(part_counts.sum(axis=2), pcell) and np.array_equal(core_counts.sum(axis=2), ccell)
            and np.array_equal(region_counts.sum(axis=1), region_area.n_cells)):
        raise ValueError(f"{annotation} 分类型计数未守恒")

    for level, base, cols, cube in [("partition", partition_qc, part_cols, part_counts),
                                 ("core", core_summary, meta_cols, core_counts)]:
        rows = base[cols + ["assessment", "tissue_mm2"]].iloc[np.repeat(np.arange(len(base)), 3)].reset_index(drop=True)
        rows["compartment"] = np.tile(comp_names, len(base))
        rows["area_mm2"] = base[["nest_mm2", "stroma_mm2", "unresolved_mm2"]].to_numpy().ravel()
        d = rows.iloc[np.repeat(np.arange(len(rows)), nt)].reset_index(drop=True)
        d["annotation"], d["celltype"] = annotation, np.tile(type_names, len(rows))
        d["n_cells"] = pd.Series(cube.ravel()).where(d.area_mm2.notna())
        d["density_cells_mm2"] = d.n_cells / d.area_mm2.replace(0, np.nan)
        density_frames[level].append(d)

    # 整芯分母仍取第四部分的有效组织面积，保留细分注释的整芯结果。
    whole = core_summary[meta_cols + ["tissue_mm2", "assessment"]].iloc[
        np.repeat(np.arange(len(core4)), nt)].reset_index(drop=True)
    whole["annotation"], whole["celltype"] = annotation, np.tile(type_names, len(core4))
    whole["n_cells"] = pd.Series(core_counts.sum(axis=1).ravel()).where(whole.tissue_mm2.notna())
    whole["density_cells_mm2"] = whole.n_cells / whole.tissue_mm2.replace(0, np.nan)
    density_frames["whole_core"].append(whole)

    # 单区域的密度仅用该区域的面积。大表不重复患者等元数据，可通过 region_uid 关联 region_area。
    r = region_area[["core_uid", "partition_id", "region_uid", "compartment", "area_mm2"]].iloc[
        np.repeat(np.arange(len(region_area)), nt)].reset_index(drop=True)
    r["annotation"] = annotation
    r["celltype"] = pd.Categorical.from_codes(np.tile(np.arange(nt), len(region_area)), categories=type_names)
    r["n_cells"] = region_counts.ravel()
    r["density_cells_mm2"] = r.n_cells / r.area_mm2
    for col in ["core_uid", "partition_id", "region_uid", "compartment", "annotation"]:
        r[col] = r[col].astype("category")
    density_frames["region"].append(r)

partition_compartment_density = pd.concat(density_frames["partition"], ignore_index=True)
core_compartment_density = pd.concat(density_frames["core"], ignore_index=True)
region_celltype_density = pd.concat(density_frames["region"], ignore_index=True)
whole_core_density = pd.concat(density_frames["whole_core"], ignore_index=True)
print("按注释列分别统计，不跨注释层级相加", CELLTYPE_KEYS)
print(region_celltype_density.head(8).to_string(index=False))
# 结果表已合并，不再保留全部中间副本。
del density_frames, region_counts, part_counts, core_counts, flat, rid, r, d, whole


# %% 5B.7a  每个 core × Niche × 癌巢或间质的细胞密度。使用 4B 主注释和交集自身的面积
# 保留可判定区域内的 0 计数，未判定组织单列。未核实重叠的芯不报告合并结果。
types5x = obs.celltype.cat.categories.tolist()
nt5x = len(types5x)
location5x = (p_to_c[part_index[inside]] * n_cn + cn_all[inside]) * 3 + comp_all[inside] - 1
codes5x = location5x * nt5x + source_ct[inside]
cube5x = np.bincount(codes5x, minlength=len(core4)*n_cn*3*nt5x).reshape(len(core4), n_cn, 3, nt5x)
if (not np.array_equal(cube5x.sum(axis=(1, 3)), ccell)
        or np.any((core_pixels == 0) & (cube5x.sum(axis=-1) > 0))):
    raise ValueError("交集的细胞数不守恒，或存在无面积却有细胞的区域")
x5 = core_niche_overlap[["core_uid", "niche", "assessment"]].iloc[
    np.repeat(np.arange(len(core_niche_overlap)), 3)].reset_index(drop=True)
x5["compartment"] = np.tile(comp_names, len(core_niche_overlap))
x5["area_mm2"] = core_niche_overlap[["nest_mm2", "stroma_mm2", "unresolved_mm2"]].to_numpy().ravel()
for col in ["core_uid", "niche", "assessment", "compartment"]:
    x5[col] = x5[col].astype("category")
x5 = x5.iloc[np.repeat(np.arange(len(x5)), nt5x)].reset_index(drop=True)
x5["celltype"] = pd.Categorical.from_codes(np.tile(np.arange(nt5x), len(x5)//nt5x), categories=types5x)
x5["n_cells"] = pd.Series(cube5x.ravel()).where(x5.area_mm2.notna())
x5["density_cells_mm2"] = x5.n_cells / x5.area_mm2.replace(0, np.nan)
core_niche_compartment_density = x5
print(core_niche_compartment_density.head(5).to_string(index=False))
del cube5x, codes5x, location5x, x5


# %% 5B.8  校验每个分区和 core 的组织面积、Niche 交叠及细胞计数
if not np.array_equal(comp_all > 0, inside) or not np.array_equal((region_all > 0), np.isin(comp_all, [1, 2])):
    raise ValueError("有效组织、区域和细胞索引未对齐")
for level, key, base, px, detail in [
    ("partition", "partition_id", part4, pixel_overlap, partition_niche_overlap),
    ("core", "core_uid", core4, core_pixels, core_niche_overlap),
]:
    old = sg4[f"{level}_niche_area"].set_index([key, "niche"])
    index = pd.MultiIndex.from_product([base[key].tolist(), niche_labels], names=[key, "niche"])
    if not old.index.is_unique or not np.array_equal(old.reindex(index).sum_n_pixels, px.sum(axis=2).ravel()):
        raise ValueError(f"{level} 的 Niche 像素与第四部分不一致")
    if not np.allclose(detail.niche_area_mm2, old.reindex(index).niche_area_mm2, equal_nan=True):
        raise ValueError(f"{level} 的 Niche 分母发生变化")
    share = detail[["pct_nest_of_niche", "pct_stroma_of_niche", "pct_unresolved_of_niche"]].sum(axis=1, min_count=1)
    if not np.allclose(share[detail.niche_area_mm2 > 0], 100):
        raise ValueError("Niche 的各类面积占比之和异常")
    amounts = detail[["nest_mm2", "stroma_mm2", "unresolved_mm2"]].sum(axis=1, min_count=1)
    if not np.allclose(amounts, detail.niche_area_mm2, equal_nan=True):
        raise ValueError("Niche 交叠面积之和异常")

if len(region_area):
    cross = region_niche_overlap.groupby("region_uid", observed=True).n_overlap_pixels.sum()
    if not np.array_equal(cross.reindex(region_area.region_uid), region_area.n_pixels):
        raise ValueError("连通区域的 Niche 交叠面积不守恒")
    reg = region_area.groupby(["partition_id", "compartment"], observed=True)[["n_pixels", "n_cells"]].sum()
    expected_index = pd.MultiIndex.from_product([part4.partition_id.tolist(), comp_names[:2]])
    reg = reg.reindex(expected_index, fill_value=0)
    if (not np.array_equal(reg.n_pixels, pixel_overlap.sum(axis=1)[:, :2].ravel())
            or not np.array_equal(reg.n_cells, pcell[:, :2].ravel())):
        raise ValueError("癌巢或间质实例之和与分区不符")
key_cols = ["core_uid", "celltype"]
old_ct = sg4["core_celltype_density"].set_index(key_cols)
now_ct = whole_core_density.loc[whole_core_density.annotation == "celltype"].set_index(key_cols)
if not np.allclose(old_ct.n_cells, now_ct.n_cells.reindex(old_ct.index), equal_nan=True):
    raise ValueError("各类细胞整芯计数未复现第四部分结果")
# 核对两个方向的占比。只有存在对应面积分母时，才要求占比相加为 100%。
for detail5b, unit5b in [(partition_niche_overlap, "partition_id"), (core_niche_overlap, "core_uid"),
                          (platform_niche_overlap, "tech_std")]:
    for label5b in ("nest", "stroma", "unresolved"):
        sums5b = detail5b.groupby(unit5b, observed=True)[f"pct_niche_of_{label5b}"].sum(min_count=1)
        if not np.allclose(sums5b.dropna(), 100):
            raise ValueError(f"{unit5b} 的 {label5b} 内 Niche 构成不守恒")
    use5b = detail5b.assessed_mm2.gt(0)
    if not np.allclose(detail5b.loc[use5b, ["pct_nest_of_assessed", "pct_stroma_of_assessed"]].sum(axis=1), 100):
        raise ValueError(f"{unit5b} 已判定部分的面积占比不守恒")
if not np.allclose(core_summary.density_cells_mm2, core4.density_cells_mm2, equal_nan=True):
    raise ValueError("整芯总密度与 4B 不一致")
if len(region_area):
    frac5b = region_niche_overlap.groupby("region_uid", observed=True).pct_of_region.sum()
    if not np.allclose(frac5b.reindex(region_area.region_uid), 100):
        raise ValueError("单个连通区内各 Niche 的占比不守恒")
# 已判定、未判定和 Unassigned 均保留。对每一芯 × Niche × 主细胞类型复核原 4B 计数。
keys5b = ["core_uid", "niche", "celltype"]
old5b = sg4["core_niche_celltype_density"].set_index(keys5b)["n_cells"]
new5b = core_niche_compartment_density.groupby(keys5b, observed=True).n_cells.sum(min_count=1)
if not old5b.index.is_unique or not np.allclose(old5b, new5b.reindex(old5b.index), equal_nan=True):
    raise ValueError("按 Niche 汇总的分类型交集细胞数与 4B 不符")
print("所有校验通过。按独立分区统计，各类面积 mm²", dict(zip(comp_names, pixel_overlap.sum(axis=(0, 1)) * pixel_mm2)))
print("面积为正、细胞数为零的连通区", int(region_area.n_cells.eq(0).sum()))
print("提示：上皮聚集及其余组织是空间代理分区，仍需结合恶性标记与病理图像核对。")


# %% 5B.8a  识别旧结果。保存成功后才替换分区汇总，保留 4B、5A 以及经核实的独立 6A
# 6B 及之后的结果带旧 5B 编号，必须重新计算。外部原始距离及 *_original 备份不改动。
drop_uns5b = ["spatial_distance", "spatial_nn", "spatial_nn_regions", "spatial_caf_t"]
drop_obs5b = ["sa_in_distance_scope"]
if "spatial_distance" in source5b.uns or "sa_in_distance_scope" in obs:
    drop_obs5b.append("tumor_boundary_band")
if not keep6a5b:
    drop_uns5b.append("spatial_signed_distance")
    if "spatial_signed_distance" in source5b.uns or "spatial_distance" in source5b.uns:
        drop_obs5b.append("tumor_signed_boundary_um")
drop_uns5b.extend([f"{k}_colors" for k in drop_obs5b + ["sa_region_id", "sa_region_uid", "sa_tumor_reference"]])
removed_obs5b = [k for k in drop_obs5b if k in source5b.obs]
removed_uns5b = [k for k in drop_uns5b if k in source5b.uns]
print("保留已核实的 6A", keep6a5b, "保存后移除的旧结果", removed_uns5b, "旧列", removed_obs5b)


# %% 5B.9  保存全部 12 张结果表、像素图层、参数及完整 H5AD，更新通用文件
if ((input_path5b is None and globals().get("adata_sp") is not source5b)
        or source5b.uns.get("spatial_grid") is not sg4 or sg4["run_id"] != run_id4b
        or (seg_path5b is None and source5b.uns.get("spatial_segmentation") is not seg5)
        or seg5["run_id"] != segmentation_id or not obs.index.equals(source5b.obs_names)
        or not np.array_equal(xy, source5b.obsm["spatial_um"]) or tuple(CELLTYPE_KEYS) != annotation_keys5b
        or not np.array_equal(inside, source5b.obs["sa_in_tissue"].to_numpy())
        or not np.array_equal(ix_all, source5b.obs["sa_ix"].to_numpy())
        or not np.array_equal(iy_all, source5b.obs["sa_iy"].to_numpy())
        or not np.array_equal(part_index, pd.Index(part4.partition_id).get_indexer(source5b.obs["sa_partition"]))):
    raise ValueError("输入或注释层级在运行期间发生变化，请从 5B.0 重新执行")
for key5b, expected5b, codes5b in [("sa_niche", niche_labels, cn_all),
        ("NICHES", niche_labels[:-1], np.where(source_cn == n_cn - 1, -1, source_cn)),
        ("celltype", cfg4["celltype_labels"], source_ct)]:
    now5b = source5b.obs[key5b]
    if (not set(now5b.dropna().unique()).issubset(expected5b)
            or not np.array_equal(pd.Categorical(now5b, categories=expected5b).codes, codes5b)):
        raise ValueError(f"{key5b} 在计算中途已改变，请核对 4B")
# 即使重复执行本保存段，也不覆盖已经生成的历史目录。
OUT_REGIONS = OUT_M5 / f"regions_{run_id5[:8]}"
if OUT_REGIONS.exists():
    OUT_REGIONS = OUT_M5 / f"regions_{run_id5[:8]}_{uuid4().hex[:8]}"
MAP_DIR5 = OUT_REGIONS / "maps"
REGION_FILE = OUT_REGIONS / "tumor_spatial_regions.h5ad"
obs["sa_tumor_reference"] = reference
obs["sa_compartment"] = pd.Categorical.from_codes(comp_all - 1, categories=comp_names)
obs["sa_region_id"] = region_all  # 0 只表示没有有效区域编号，不能将其当作一个癌巢或间质
obs["sa_region_uid"] = pd.Categorical.from_codes(region_row, categories=region_area.region_uid.tolist())
tables5 = dict(
    partition_qc=partition_qc, core_summary=core_summary, region_area=region_area,
    whole_core_density=whole_core_density, partition_compartment_density=partition_compartment_density,
    core_compartment_density=core_compartment_density, region_celltype_density=region_celltype_density,
    region_niche_overlap=region_niche_overlap, partition_niche_overlap=partition_niche_overlap,
    core_niche_overlap=core_niche_overlap, platform_niche_overlap=platform_niche_overlap)

tables5["core_niche_compartment_density"] = core_niche_compartment_density
manifest5 = dict(cfg5a, stage="5B", run_id=run_id5, segmentation_id=segmentation_id, niche_run_id=run_id4b,
    input_5b="memory" if input_path5b is None else str(input_path5b.resolve()),
    segmentation_input_5b="embedded" if seg_path5b is None else str(seg_path5b.resolve()),
    output_5b=str(OUT_REGIONS.resolve()), archive_subdir=OUT_REGIONS.name, latest_filename=MAIN_H5AD.name,
    update_main_5b=bool(UPDATE_MAIN_5B), reused_6a=bool(keep6a5b), removed_obs_5b=removed_obs5b,
    removed_uns_5b=removed_uns5b, color_maping=palette5b, tables_5b=list(tables5),
    niche_denominator="all 4B niche pixels, including unresolved tissue",
    assessed_denominator="nest and stroma pixels in the same niche",
    density_rule="centroid count divided by corresponding area in mm2. NA for zero or unknown area",
    celltype_keys=CELLTYPE_KEYS, intersection_annotation="celltype",
    epithelial_flag_verified=epi_now is not None, reference_column_verified=ref_now is not None,
    versions_5b={"python": platform.python_version(), **{p: metadata.version(p) for p in
                  ["anndata", "numpy", "pandas", "matplotlib", "h5py"]}})
manifest_json5 = json.dumps(manifest5, ensure_ascii=False, indent=2)
stored5 = dict(stage="5B", run_id=run_id5, grid_id=grid_id4, segmentation_id=segmentation_id,
               niche_run_id=run_id4b, manifest_json=manifest_json5, maps_npz=maps5)
for name, table in tables5.items():
    frame = table.copy()
    frame.index = frame.index.astype(str)
    for col in frame.select_dtypes(include=["object", "string"]).columns:
        frame[col] = pd.Categorical(frame[col])
    stored5[name] = frame
# 只在临时对象上写入更新后的列和结果，避免复制 X、layers、邻接图等大矩阵。
new_obs5b = source5b.obs.copy(deep=False)
for col5b in removed_obs5b:
    del new_obs5b[col5b]
for col5b in ["NICHES", "celltype", "sa_niche", "sa_tumor_reference", "sa_compartment", "sa_region_id", "sa_region_uid"]:
    new_obs5b[col5b] = obs[col5b]
new_uns5b = {k: v for k, v in source5b.uns.items() if k not in removed_uns5b}
new_uns5b.update(spatial_segmentation=seg5, spatial_regions=stored5, sa_compartment_colors=comp_colors5b)
OUT_M5.mkdir(parents=True, exist_ok=True)
draft5b = _copy5b(source5b)
try:
    draft5b.obs = new_obs5b.copy(deep=False)
    draft5b.var = source5b.var.copy(deep=False)
    draft5b.uns = new_uns5b
    if source5b.raw is not None:
        draft5b.raw = ad.AnnData(X=source5b.raw.X, obs=pd.DataFrame(index=source5b.obs_names),
                                 var=source5b.raw.var.copy(deep=False), varm=dict(source5b.raw.varm))
    with TemporaryDirectory(dir=OUT_M5) as tmp5b:
        pending5b = Path(tmp5b) / OUT_REGIONS.name
        (pending5b / "maps").mkdir(parents=True)
        for pid, raw5b in maps5.items():
            (pending5b / "maps" / f"{pid}.npz").write_bytes(raw5b.tobytes())
        for name, table in tables5.items():
            table.to_csv(pending5b / f"{name}.csv", index=False, na_rep="NA")
        (pending5b / "manifest.json").write_text(manifest_json5, encoding="utf-8")
        file5b = pending5b / REGION_FILE.name
        if hasattr(getattr(ad, "settings", None), "allow_write_nullable_strings"):
            with ad.settings.override(allow_write_nullable_strings=True):
                draft5b.write_h5ad(file5b, compression="gzip")
        else:
            draft5b.write_h5ad(file5b, compression="gzip")
        pending5b.rename(OUT_REGIONS)
        # 先完成历史存档，再用同盘临时副本替换根目录文件。两份独立保存，仅压缩一次。
        if UPDATE_MAIN_5B:
            with TemporaryDirectory(dir=MAIN_H5AD.parent) as tmp_root5b:
                latest5b = Path(tmp_root5b) / MAIN_H5AD.name
                shutil.copyfile(REGION_FILE, latest5b)
                if latest5b.stat().st_size != REGION_FILE.stat().st_size:
                    raise OSError("5B 复制不完整，未替换根目录文件。历史文件位于 " + str(REGION_FILE))
                latest5b.replace(MAIN_H5AD)
        try:
            marker5b = Path(tmp5b) / "latest_5B.txt"
            marker5b.write_text(OUT_REGIONS.name, encoding="utf-8")
            marker5b.replace(OUT_M5 / "latest_5B.txt")
        except OSError as exc:
            warnings.warn(f"已保存 5B，最近目录索引更新失败。请在 VIEW_H5AD_5B 中指定本轮存档。{exc}")
    source5b.obs = new_obs5b
    source5b.uns = new_uns5b
    adata_sp = source5b
    obs = adata_sp.obs
finally:
    del draft5b, new_obs5b, new_uns5b
print("历史文件", REGION_FILE.resolve(), "表格数", len(tables5))
print("已更新通用存档" if UPDATE_MAIN_5B else "未改动通用存档", MAIN_H5AD.resolve())
print("匹配的 6A 已保留，可直接重算 6B。" if keep6a5b else "需要边界距离时请从 6A 开始。")


# %% 5B.10  本节绘图设置。只改图时，可从已保存的第五部分 adata_sp 和项目 color_maping 开始
if MAKE_PLOTS_5B:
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
    from matplotlib.collections import LineCollection
    from matplotlib.colors import ListedColormap
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    from matplotlib.font_manager import FontProperties

    import h5py
    try:
        from anndata.io import read_elem as _read5b
    except ImportError:
        from anndata.experimental import read_elem as _read5b

    # 标记文件只包含本项目内的一层相对目录名。可将整个分析目录迁移至新位置。
    view_file5b = MAIN_H5AD
    if VIEW_H5AD_5B is not None:
        view_file5b = Path(VIEW_H5AD_5B).expanduser()
    elif (OUT_M5 / "latest_5B.txt").is_file():
        archive5b = (OUT_M5 / "latest_5B.txt").read_text(encoding="utf-8").strip()
        history5b = OUT_M5 / archive5b / "tumor_spatial_regions.h5ad"
        if history5b.is_file():
            view_file5b = history5b
    # 计算后直接复用当前结果。独立重绘时只读必要图层和表格，避免加载表达矩阵及所有分区的地图。
    simulated5 = SIMULATED5
    in_memory5 = (VIEW_H5AD_5B is None and globals().get("adata_sp") is not None
                  and adata_sp.uns.get("spatial_regions", {}).get("stage") == "5B"
                  and (not view_file5b.is_file() or (globals().get("REGION_FILE") is not None
                       and Path(REGION_FILE).resolve() == view_file5b.resolve()
                       and adata_sp.uns["spatial_regions"]["run_id"] == globals().get("run_id5"))))
    if in_memory5:
        grid5 = adata_sp.uns["spatial_grid"]
        regions5 = adata_sp.uns["spatial_regions"]
        obs5, plot_xy5 = adata_sp.obs, adata_sp.obsm["spatial_um"]
        plot_seg5 = adata_sp.uns["spatial_segmentation"]["run_id"]
    else:
        if not view_file5b.is_file():
            raise FileNotFoundError(f"请在 5B.0 指定 5B 存档，未找到 {view_file5b}")
        print("重绘读取", view_file5b.resolve())
        with h5py.File(view_file5b, "r") as hf5:
            if not all("uns/" + k in hf5 for k in ("spatial_regions", "spatial_grid", "spatial_segmentation")):
                raise ValueError("该对象不含完整 5B 结果，请核对 VIEW_H5AD_5B")
            grid5 = {k: _read5b(hf5["uns/spatial_grid"][k]) for k in
                     ["grid_id", "run_id", "niche_labels", "grid_um", "partition_area", "manifest_json"]}
            regions5 = {k: _read5b(hf5["uns/spatial_regions"][k]) for k in
                        ["grid_id", "run_id", "stage", "niche_run_id", "segmentation_id", "manifest_json",
                         "partition_qc", "core_summary", "region_area", "core_niche_overlap",
                         "platform_niche_overlap", "region_celltype_density", "core_compartment_density"]}
            plot_seg5 = _read5b(hf5["uns/spatial_segmentation/run_id"])
            obs5 = _read5b(hf5["obs"])
            plot_xy5 = _read5b(hf5["obsm/spatial_um"])
    if (regions5.get("stage") != "5B" or plot_seg5 != regions5["segmentation_id"]
            or len(obs5) != grid5["partition_area"].n_input.sum()):
        raise ValueError("5A 分割版本或 4B 细胞数量与 5B 不符")
    plotcfg5 = json.loads(regions5["manifest_json"])
    if not globals().get("color_maping"):
        color_maping = plotcfg5.get("color_maping") or json.loads(grid5["manifest_json"]).get("color_maping")
    if not color_maping:
        raise NameError("未找到项目色表，请恢复 color_maping 后重跑绘图段")
    # 旧版 5B 可直接重绘。仅给绘图副本补整芯总密度，原对象不变。
    if "density_cells_mm2" not in regions5["core_summary"]:
        regions5 = dict(regions5)
        r5legacy = regions5["core_summary"].copy()
        r5legacy["density_cells_mm2"] = r5legacy.n_cells / r5legacy.tissue_mm2.replace(0, np.nan)
        regions5["core_summary"] = r5legacy
    if (regions5["grid_id"] != grid5["grid_id"] or "niche_labels" not in grid5
            or regions5.get("niche_run_id") != grid5.get("run_id")
            or "core_niche_overlap" not in regions5):
        raise ValueError("请使用同一轮 4B、5B 合并后的完整结果")
    key5 = {str(key).strip().casefold(): key for key in color_maping}
    if len(key5) != len(color_maping):
        raise ValueError("color_maping 有仅大小写或空白不同的重复项")
    from matplotlib.colors import is_color_like, to_hex
    needed5b = ["Tumor_core", "Stromal_region", "Unassigned", "Other", *grid5["niche_labels"]]
    missing5b = [n for n in needed5b if n.strip().casefold() not in key5
                 or not is_color_like(color_maping[key5[n.strip().casefold()]])]
    if missing5b:
        raise KeyError(f"请在 color_maping 补齐色值后从 5B.10 重画 {missing5b}")
    # Matplotlib 同时支持字符串和 RGB 元组。导出前将元组转成等价十六进制颜色。
    plot_palette5b = {k: v if isinstance(v, str) else to_hex(v, keep_alpha=True)
                      for k, v in color_maping.items() if is_color_like(v)}
    comp_colors5 = [plot_palette5b[key5[key]] for key in ["tumor_core", "stromal_region", "unassigned"]]
    comp_labels5 = ["Nest", "Stroma", "Unresolved"]
    names5 = list(grid5["niche_labels"])
    cn_colors5 = [plot_palette5b[key5[n.strip().casefold()]] for n in names5]
    ref_colors5 = [plot_palette5b[key5["other"]], comp_colors5[0]]

    for file in FONT_FILES:
        font_manager.fontManager.addfont(str(Path(file).expanduser()))
    fonts = {f.name for f in font_manager.fontManager.ttflist}
    face = next(f for f in ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"] if f in fonts)
    draft = face not in ("Arial", "Helvetica")
    # 独立重绘与历史回查不写回原 H5AD，重绘文件夹绑定本轮 5B 编号。
    RENDER_DIR = OUT_M5 / f"redraw_5B_{str(regions5['run_id'])[:8]}"
    if in_memory5 and globals().get("OUT_REGIONS") is not None and Path(OUT_REGIONS).name == plotcfg5.get("archive_subdir"):
        RENDER_DIR = Path(OUT_REGIONS)
    if FIGURE_DIR_5B is not None:
        RENDER_DIR = Path(FIGURE_DIR_5B).expanduser()
    FIG_REGIONS = RENDER_DIR / ("figures_draft" if draft else "figures")
    FIG_REGIONS.mkdir(parents=True, exist_ok=True)
    if draft:
        warnings.warn(f"未找到 Arial/Helvetica，{face} 仅用于校样。设置 FONT_FILES 后从 5B.10 重画")
    rc_region5 = {"font.family": face, "font.size": 6.5, "axes.labelsize": 7.5, "axes.titlesize": 7.5,
        "axes.grid": False, "axes.linewidth": .5, "axes.spines.top": False, "axes.spines.right": False,
        "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "xtick.direction": "out", "ytick.direction": "out",
        "xtick.major.size": 2.5, "ytick.major.size": 2.5, "xtick.major.width": .5, "ytick.major.width": .5,
        "figure.facecolor": "white", "axes.facecolor": "white", "savefig.facecolor": "white",
        "savefig.transparent": False, "savefig.bbox": None, "legend.frameon": False, "legend.fontsize": 6.25,
        "pdf.fonttype": 42, "ps.fonttype": 42, "pdf.use14corefonts": False,
        "text.usetex": False, "text.parse_math": False, "axes.labelpad": 1.7,
        "xtick.major.pad": 2, "ytick.major.pad": 2, "figure.dpi": 144}
    # 计算标签所需物理宽度。超长类别用图内编号，原名和编号均写入 Source Data。
    renderer5 = RendererAgg(1200, 400, 300)
    font5 = FontProperties(family=face, size=6.5)
    cn_width5 = max(renderer5.get_text_width_height_descent(n, font5, False)[0] for n in names5) * 25.4 / 300
    cn_show5 = names5.copy()
    if cn_width5 > 24 or any("\n" in n for n in names5):
        cn_show5 = [f"N{i+1:02d}" for i in range(len(names5)-1)] + ["Unassigned"]
        cn_width5 = 14
        print("长标签用图内编号，原名称见 Source Data", dict(zip(cn_show5, names5)))
    cn_alias5 = dict(zip(names5, cn_show5))


# %% 5B.10a  仅封装本节共用的导出和质检
if MAKE_PLOTS_5B:
    def save_region_figure(fig, stem, source, qc, combined):
        out = FIG_REGIONS / stem
        if simulated5:
            fig.text(1 - 1.5 / (fig.get_figwidth() * 25.4), 1 - .7 / (fig.get_figheight() * 25.4),
                     "Simulated", color="#515151", fontsize=6, ha="right", va="top")
        source = source.copy(deep=False)
        source["simulated"] = simulated5
        if "niche" in source:
            source["display_niche"] = source.niche.map(cn_alias5)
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
        pts = [t.get_fontsize() for t in texts]
        for t in [*texts, *legends]:
            box = t.get_window_extent(renderer)
            if min(box.xmin, box.ymin) < -1 or box.xmax > fig.bbox.xmax + 1 or box.ymax > fig.bbox.ymax + 1:
                risks.append("检查文字或图例出界")
        for legend in legends:
            bb = legend.get_window_extent(renderer)
            if any(bb.overlaps(t.get_window_extent(renderer)) for t in texts if t not in legend.get_texts()):
                risks.append("检查图例和图中文字间距")
        grid = grid5
        report = dict(qc, grid_id=str(grid["grid_id"]), run_id=str(regions5["run_id"]),
            segmentation_id=str(regions5["segmentation_id"]), niche_run_id=str(grid["run_id"]),
            simulated=simulated5, source_rows=len(source), grid_um=float(grid["grid_um"]),
            size_mm=(fig.get_size_inches() * 25.4).round(3).tolist(), font=face, font_pt=[min(pts), max(pts)],
            draft_font=draft, png_dpi=600, outliers_removed=0, layout_warnings=sorted(set(risks)),
            rotations_deg=sorted({float(t.get_rotation()) for t in texts if t.get_rotation()}),
            method="描述性空间表征，未做组间检验或 FDR 校正",
            missing_policy="未判定组织单列，零面积密度为 NA，正面积零计数保留 0")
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


# %% 5B.11  选取一个独立空间分区。默认展示癌巢像素最多的可判定分区，仅用作分割质检
if MAKE_PLOTS_5B:
    plot_qc = regions5["partition_qc"]
    scope5b = plot_qc
    if PLOT_CORE_UID is not None:
        scope5b = scope5b.loc[scope5b.core_uid.eq(PLOT_CORE_UID)]
        if scope5b.empty:
            raise KeyError(f"找不到 {PLOT_CORE_UID}，请查看 core_summary 中的 core_uid")
    if SHOW_REGION_UID is not None:
        table5b = regions5["region_area"]
        requested5b = table5b.loc[table5b.region_uid.eq(SHOW_REGION_UID), "partition_id"]
        if len(requested5b) != 1:
            raise KeyError("SHOW_REGION_UID 在本轮 5B 中不存在或不唯一，请核对 region_area")
        scope5b = scope5b.loc[scope5b.partition_id.eq(requested5b.iloc[0])]
    if SHOW_PART is not None:
        scope5b = scope5b.loc[scope5b.partition_id.eq(SHOW_PART)]
    if scope5b.empty:
        raise ValueError("SHOW_PART、SHOW_REGION_UID 和 PLOT_CORE_UID 无共同分区，请在 5B.0 核对或设为 None")
    ok_parts = scope5b.loc[scope5b["status"].eq("ok")]
    part_plot5 = str(ok_parts.nlargest(1, "n_nest_pixels").iloc[0].partition_id if len(ok_parts)
                     else scope5b.nlargest(1, "n_pixels").iloc[0].partition_id)
    if in_memory5:
        grid_bytes5 = grid5["maps_npz"][part_plot5].tobytes()
        seg_bytes5 = regions5["maps_npz"][part_plot5].tobytes()
    else:
        with h5py.File(view_file5b, "r") as hf5:
            grid_bytes5 = _read5b(hf5["uns/spatial_grid/maps_npz"][part_plot5]).tobytes()
            seg_bytes5 = _read5b(hf5["uns/spatial_regions/maps_npz"][part_plot5]).tobytes()
    print(plot_qc.loc[plot_qc.partition_id.eq(part_plot5),
        ["partition_id", "tech_std", "core_id", "partition", "status", "n_epi_kept", "n_nests", "n_stroma_regions"]].to_string(index=False))
    with np.load(BytesIO(grid_bytes5), allow_pickle=False) as m:
        if (m["grid_id"].item() != grid5["grid_id"] or m["partition_id"].item() != part_plot5
                or m["run_id"].item() != grid5["run_id"]):
            raise ValueError("第四部分网格编号或分区与所选对象不符")
        cn_plot, origin5, g5 = m["cn"], m["origin_xy_um"], float(m["grid_um"].item())
        if m["niche_labels"].tolist() != names5:
            raise ValueError("当前分区的 Niche 标签与 4B 不一致")
    with np.load(BytesIO(seg_bytes5), allow_pickle=False) as m:
        if (m["grid_id"].item() != grid5["grid_id"] or m["run_id"].item() != regions5["run_id"]
                or m["partition_id"].item() != part_plot5 or m["segmentation_id"].item() != plot_seg5
                or m["niche_run_id"].item() != grid5["run_id"] or not np.array_equal(m["origin_xy_um"], origin5)):
            raise ValueError("第五部分所选分区、网格或分割版本不符")
        comp_plot, region_plot = m["compartment"], m["region_id"]
    if not np.array_equal(cn_plot >= 0, comp_plot > 0) or region_plot.shape != cn_plot.shape:
        raise ValueError("请核对第四部分的原网格与第五部分的区域分割")

    part5 = obs5["sa_partition"].eq(part_plot5)
    ij5 = (obs5.loc[part5, "sa_iy"].to_numpy(), obs5.loc[part5, "sa_ix"].to_numpy())
    n4 = grid5["partition_area"].set_index("partition_id").loc[part_plot5, "n_input"]
    if (int(part5.sum()) != n4 or not np.array_equal(region_plot[ij5], obs5.loc[part5, "sa_region_id"])
            or not np.array_equal(comp_plot[ij5] > 0, obs5.loc[part5, "sa_in_tissue"])
            or not np.array_equal(cn_plot[ij5], obs5.loc[part5, "sa_niche"].cat.codes.to_numpy())):
        raise ValueError("空间分割与质心不一致，请检查是否在绘图前筛选了细胞")
    sel5 = part5 & obs5["sa_in_tissue"]
    xy5 = plot_xy5[sel5.to_numpy()]
    refs5 = obs5.loc[sel5, "sa_tumor_reference"].to_numpy(dtype=bool)
    ny5, nx5 = cn_plot.shape
    x0, y0 = origin5
    width_um, height_um = nx5 * g5, ny5 * g5
    extent5 = [x0, x0 + width_um, y0, y0 + height_um]
    # 直接按像素边界画癌巢轮廓，无平滑或插值。地图与散点共用同一微米坐标、相同比例尺。
    # CN_07 与 Unassigned 原色接近。浅灰细边只标记未分配区域，黑线标记癌巢边缘。
    outlines5 = []
    for mask5 in [cn_plot == names5.index("Unassigned"), comp_plot == 1]:
        y, x = np.nonzero(np.diff(np.pad(mask5, ((0, 0), (1, 1))), axis=1))
        v = np.column_stack([x, y])
        y, x = np.nonzero(np.diff(np.pad(mask5, ((1, 1), (0, 0))), axis=0))
        h = np.column_stack([x, y])
        lines5 = np.concatenate([np.stack([v, v + [0, 1]], axis=1), np.stack([h, h + [1, 0]], axis=1)])
        outlines5.append(origin5 + lines5 * g5)

    # 单细胞层按质心导出。地图同时编码区域、实例与 CN，每行代表像素区间 [ix_start, ix_stop)。
    src5 = pd.DataFrame(dict(layer="cells", cell_id=obs5.index[sel5], celltype=obs5.loc[sel5, "celltype"].to_numpy(),
        x_um=xy5[:, 0], y_um=xy5[:, 1], reference=refs5, color=np.asarray(ref_colors5)[refs5.astype(int)]))
    changes = np.zeros((ny5, nx5 + 1), dtype=bool)
    for raster in [cn_plot, region_plot, comp_plot]:
        changes[:, 1:-1] |= raster[:, 1:] != raster[:, :-1]
    changes[:, [0, -1]] = True
    yy, xx = np.nonzero(changes)
    i = np.flatnonzero((xx < nx5) & (comp_plot[yy, np.minimum(xx, nx5 - 1)] > 0))
    at = yy[i], xx[i]
    runs5 = pd.DataFrame(dict(layer="pixel_run", iy=yy[i], ix_start=xx[i], ix_stop=xx[i + 1],
        compartment=np.asarray(comp_labels5)[comp_plot[at] - 1], region_id=region_plot[at],
        niche=np.asarray(names5)[cn_plot[at]], compartment_color=np.asarray(comp_colors5)[comp_plot[at] - 1],
        niche_color=np.asarray(cn_colors5)[cn_plot[at]]))
    if (runs5.ix_stop - runs5.ix_start).sum() != np.count_nonzero(comp_plot):
        raise ValueError("地图 Source Data 像素数与第四部分有效组织不符")
    for tab in [src5, runs5]:
        tab["partition_id"], tab["grid_um"] = part_plot5, g5
        tab["x0_um"], tab["y0_um"], tab["nx"], tab["ny"] = x0, y0, nx5, ny5


# %% 5B.11a  参考细胞、癌巢与间质、Niche 和癌巢轮廓。单张与拼版均保存
if MAKE_PLOTS_5B:
    scale_choices = np.array([1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000])
    scale5 = min(scale_choices[np.argmin(abs(scale_choices - .14 * width_um))], width_um / 4)
    size5 = POINT_SIZE5 if POINT_SIZE5 is not None else (5.8 if len(xy5) <= 1000 else (2.0 if len(xy5) <= 5000 else .38))   # 快调，质心散点面积 pt²
    edge5 = "#262626"
    for tab in [src5, runs5]:
        tab["scale_bar_um"] = scale5
    legends5 = [
        [Line2D([], [], marker="o", linestyle="none", markersize=3, markeredgewidth=0, color=c, label=n)
         for c, n in zip(ref_colors5[::-1], ["Reference cells", "Other cells"])],
        [Patch(facecolor=c, label=n) for c, n in zip(comp_colors5, comp_labels5)],
        [Patch(facecolor=c, label=n, edgecolor="#777777" if n == "Unassigned" else "none", linewidth=.4)
         for c, n in zip(cn_colors5, cn_show5)] + [Line2D([], [], color=edge5, lw=.5, label="Nest edge")],
    ]
    with mpl.rc_context(rc_region5):
        for panels in [[0], [1], [2], [0, 1, 2]]:
            combined = len(panels) > 1
            pw = 60 if combined else 88
            width = pw * len(panels)
            # 快调。长分类名时根据实测宽度自动减少列数。
            cols5 = [2, 3, min(3 if combined else 5, max(1, int((pw - 3) / (cn_width5 + 6))))]
            legend_h = 3.6 * max(np.ceil(len(legends5[k]) / cols5[k]) for k in panels) + 1
            map_h = np.clip((pw - 5) * height_um / width_um, 24, pw)
            height = map_h + legend_h + (15 if simulated5 else 13)
            fig = plt.figure(figsize=(width / 25.4, height / 25.4), layout="none")
            for pos, j in enumerate(panels):
                ax = fig.add_axes([(pos * pw + 2.5) / width, (legend_h + 6) / height, (pw - 5) / width, map_h / height])
                if j == 0:
                    for selected in [False, True]:
                        points = xy5[refs5 == selected]
                        ax.scatter(*points.T, c=ref_colors5[int(selected)], s=size5 * (.78 if combined else 1) * (1.3 if selected else 1),
                                   linewidths=0, rasterized=len(xy5) > 5000)
                else:
                    data5, colors5 = (comp_plot.astype(int) - 1, comp_colors5) if j == 1 else (cn_plot, cn_colors5)
                    cmap5 = ListedColormap(colors5)
                    cmap5.set_bad("white")
                    ax.imshow(np.ma.masked_less(data5, 0), origin="lower", extent=extent5, interpolation="nearest",
                              vmin=-.5, vmax=len(colors5) - .5, cmap=cmap5)
                    if j == 2:
                        for line_set, col, lw in zip(outlines5, ["#777777", edge5], [.3, .4]):
                            if len(line_set):
                                ax.add_collection(LineCollection(line_set, colors=col, linewidths=lw,
                                                                 rasterized=len(line_set) > 5000))
                ax.set(xlim=extent5[:2], ylim=extent5[2:], aspect="equal")
                ax.set_axis_off()
                ax.set_title(["Epithelial reference cells", "Tissue compartments", "Niche territories"][j], pad=2)
                ax.plot([.02, .02 + scale5 / width_um], [-2.5 / map_h] * 2, transform=ax.transAxes,
                        color="black", lw=1, solid_capstyle="butt", clip_on=False)
                ax.annotate(f"{scale5:g} µm", (.02 + scale5 / width_um, -2.5 / map_h), xycoords=ax.transAxes,
                            xytext=(3, 0), textcoords="offset points", annotation_clip=False, va="center", fontsize=6.5)
                if combined:
                    fig.text((pos * pw + 1) / width, 1 - .8 / height, chr(65 + j), weight="bold", fontsize=8.5, va="top")
                fig.legend(handles=legends5[j], loc="upper center", bbox_to_anchor=((pos + .5) * pw / width, legend_h / height),
                           ncol=cols5[j], columnspacing=1.0, handlelength=1, handletextpad=.35, labelspacing=.35, borderaxespad=0)
            src = pd.concat([src5, runs5], ignore_index=True) if combined else (src5 if panels == [0] else runs5)
            stem = "01_" + part_plot5 + "_" + ("all" if combined else ["cells", "regions", "niches"][panels[0]])
            qc = dict(status=str(plot_qc.loc[plot_qc.partition_id.eq(part_plot5), "status"].iloc[0]),
                      partition_id=part_plot5, n_in_tissue=len(xy5), n_reference=int(refs5.sum()),
                      n_other=int((~refs5).sum()), n_pixels_by_compartment=dict(zip(comp_labels5, np.bincount(
                          comp_plot.ravel(), minlength=4)[1:].tolist())), scale_bar_um=float(scale5),
                      rasterized_cells=bool(0 in panels and len(xy5) > 5000), raster_map=bool(1 in panels or 2 in panels))
            save_region_figure(fig, stem, src, qc, combined)


# %% 5B.12  每个 Niche 在癌巢、间质及未判定组织中的绝对面积和占比
if MAKE_PLOTS_5B:
    # 快调。默认按平台分别合计可汇总的芯。若只看某个芯，填入本轮的 core_uid，如 "C000003"。
    if PLOT_CORE_UID is None:
        cn_plot_table = regions5["platform_niche_overlap"]
        plot_by = "tech_std"
    else:
        per_core = regions5["core_niche_overlap"]
        cn_plot_table = per_core.loc[per_core.core_uid.eq(PLOT_CORE_UID)]
        plot_by = "core_uid"
    if cn_plot_table.empty:
        print("没有可汇总的芯或未找到指定芯号，可先查看分区结果")
    units5 = [] if cn_plot_table.empty else cn_plot_table.groupby(plot_by, observed=True, sort=False)
    with mpl.rc_context(rc_region5):
        for unit, subset in units5:
            if not subset.tissue_mm2.gt(0).any():
                print(unit, "组织面积为零或待核实重叠，跳过整芯图")
                continue
            data5 = subset.set_index("niche").reindex(names5).reset_index()
            source5 = data5.copy()
            # 未判定面积独立显示为灰色。不能将缺少分母的行解释为 0%。
            for key, col in zip(["nest", "stroma", "unresolved"], comp_colors5):
                source5[f"{key}_color"] = col
            y5 = np.arange(len(data5))
            pad5 = max(18, np.ceil(cn_width5) + 4)
            body5 = max(38, 4.25 * len(data5))
            height5 = body5 + (27 if simulated5 else 25)
            legend5 = [Patch(facecolor=c, label=n) for c, n in zip(comp_colors5, comp_labels5)]
            if PLOT_CORE_UID is None:
                count5 = int(data5.n_cores.iloc[0])
                tech_label = {"xenium": "Xenium", "cosmx": "CosMx"}.get(str(unit), str(unit))
                scope = f"{tech_label} · {count5} " + ("core" if count5 == 1 else "cores")
            else:
                scope = str(unit)
            for panels in [[0], [1], [0, 1]]:
                combined = len(panels) == 2
                pw5 = 90 if combined else 88
                width5 = pw5 * len(panels)
                fig = plt.figure(figsize=(width5 / 25.4, height5 / 25.4), layout="none")
                for pos, j in enumerate(panels):
                    left5 = pos * pw5 + pad5
                    ax = fig.add_axes([left5 / width5, 17 / height5, (pw5 - pad5 - 12) / width5, body5 / height5])
                    start5 = np.zeros(len(data5))
                    for k, col in zip(["nest", "stroma", "unresolved"], comp_colors5):
                        metric = f"{k}_mm2" if j == 0 else f"pct_{k}_of_niche"
                        vals = data5[metric].fillna(0).to_numpy()
                        ax.barh(y5, vals, left=start5, height=.74, color=col, linewidth=0)
                        start5 += vals
                    ax.set_yticks(y5, labels=cn_show5)
                    ax.tick_params(axis="y", length=0, pad=2)
                    ax.tick_params(axis="x", pad=1.5)
                    ax.set_ylim(len(data5) - .5, -.5)
                    ax.set_title(scope, fontsize=7.5, pad=3)
                    if j == 0:
                        ax.set_xlim(0, start5.max() * 1.04)
                        ax.xaxis.set_major_locator(mpl.ticker.MaxNLocator(nbins=4))
                        ax.set_xlabel("Area (mm²)")
                    else:
                        ax.set(xlim=(0, 100), xticks=[0, 25, 50, 75, 100], xlabel="Share of niche area (%)")
                        ax.text(1.02, 1.015, "Nest", fontsize=6, ha="left", transform=ax.transAxes)
                        for yy, pct in enumerate(data5.pct_nest_of_niche):
                            label = "NA" if pd.isna(pct) else ("<0.1%" if 0 < pct < .05 else f"{pct:.1f}%")
                            ax.text(1.02, yy, label, transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=6)
                    if combined:
                        fig.text((pos * pw5 + 1) / width5, 1 - .6 / height5, chr(65 + j), weight="bold", fontsize=8.5, va="top")
                fig.legend(handles=legend5, loc="lower center", ncol=3, bbox_to_anchor=(.5, .3 / height5),
                           handlelength=1, handletextpad=.4, columnspacing=1.1)
                unit_name5 = "".join(c if c.isalnum() or c in "_-" else "_" for c in str(unit))
                stem = f"02_{unit_name5}_" + ("both" if combined else ["area", "fraction"][panels[0]])
                qc = dict(unit=str(unit), unit_level=plot_by, n_cores=int(data5.n_cores.iloc[0]) if plot_by == "tech_std" else 1,
                          tissue_mm2=float(data5.tissue_mm2.iloc[0]), n_niches=len(names5) - 1, raster_map=False,
                          n_absent=int(data5.niche_area_mm2.eq(0).sum()), n_undefined=int(data5.pct_nest_of_niche.isna().sum()))
                save_region_figure(fig, stem, source5, qc, combined)


# %% 5B.13  可选。查看单个癌巢或间质连通区域。切换分区时先重跑 5B.11
if MAKE_PLOTS_5B:
    from matplotlib.ticker import MaxNLocator

    region5 = regions5["region_area"]
    options5 = region5.loc[region5.partition_id.eq(part_plot5)].sort_values("area_mm2", ascending=False)
    print(options5[["region_uid", "compartment", "area_mm2", "n_cells"]].to_string(index=False, max_rows=20))
    if SHOW_REGION_UID is None:
        choice5 = options5.drop_duplicates("compartment").sort_values("compartment")
    else:
        choice5 = options5.loc[options5.region_uid.eq(SHOW_REGION_UID)]
    if choice5.empty:
        print("本分区没有匹配的癌巢或间质区域，跳过局部图")
    with mpl.rc_context(rc_region5):
        for reg5 in choice5.itertuples(index=False):
            mask5 = region_plot == reg5.region_id
            ink5 = comp_colors5[0 if reg5.compartment == "nest_proxy" else 1]
            pick5 = sel5 & obs5["sa_region_id"].eq(reg5.region_id)
            pts5 = plot_xy5[pick5.to_numpy()]
            types5 = obs5.loc[pick5, "celltype"].astype(str).to_numpy()
            tab5 = regions5["region_celltype_density"]
            bars5 = tab5.loc[tab5.region_uid.eq(reg5.region_uid) & tab5.annotation.eq("celltype"),
                             ["celltype", "n_cells", "density_cells_mm2"]].copy()
            bars5 = bars5.sort_values("density_cells_mm2", ascending=False, kind="stable")
            if len(bars5) != len(obs5["celltype"].cat.categories):
                raise ValueError("请保留本区域的全部细胞类型，包括零计数")
            if not mask5.any() or len(pts5) != reg5.n_cells or int(bars5.n_cells.sum()) != len(pts5):
                raise ValueError("区域 ID、细胞数或分区不一致，请重跑 5B.11")
            missing5 = [t for t in bars5.celltype if key5.get(t.strip().casefold()) not in plot_palette5b]
            if missing5:
                warnings.warn(f"已保留区域密度表。请在项目 color_maping 补齐 {missing5}，从 5B.10 重画。本次跳过局部图。")
                break
            bars5["color"] = [plot_palette5b[key5[n.strip().casefold()]] for n in bars5.celltype]
            bars5["layer"] = "density"
            bars5["celltype"] = bars5["celltype"].astype(str)
            points5 = pd.DataFrame(dict(layer="cells", cell_id=obs5.index[pick5], celltype=types5,
                x_um=pts5[:, 0], y_um=pts5[:, 1], color=[plot_palette5b[key5[n.strip().casefold()]] for n in types5]))
            pixels5 = runs5.loc[runs5.region_id.eq(reg5.region_id)].copy()
            # 保留原始微米坐标。只裁剪视窗，不改动像素、细胞位置和区域面积。
            y5, x5 = np.nonzero(mask5)
            side5 = 1.12 * g5 * max(np.ptp(x5) + 1, np.ptp(y5) + 1)
            center5 = origin5 + g5 * np.array([x5.min() + x5.max() + 1, y5.min() + y5.max() + 1]) / 2
            ticks5 = np.array([.5, 1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000])
            ruler5 = min(ticks5[np.argmin(np.abs(ticks5 - .18 * side5))], side5 / 3)
            y, x = np.nonzero(np.diff(np.pad(mask5, ((0, 0), (1, 1))), axis=1))
            v = np.column_stack([x, y])
            y, x = np.nonzero(np.diff(np.pad(mask5, ((1, 1), (0, 0))), axis=0))
            h = np.column_stack([x, y])
            border5 = np.concatenate([np.stack([v, v + [0, 1]], axis=1), np.stack([h, h + [1, 0]], axis=1)])
            border5 = origin5 + border5 * g5
            area_label = "Nest" if reg5.compartment == "nest_proxy" else "Stroma"
            size_pt2 = REGION_POINT_SIZE5 if REGION_POINT_SIZE5 is not None else (8 if len(pts5) < 500 else (2 if len(pts5) <= 5000 else .4))  # 快调。质心面积 pt²
            name_w5 = max(renderer5.get_text_width_height_descent(n, font5, False)[0] for n in bars5.celltype) * 25.4 / 300
            type_display5 = bars5.celltype.tolist()
            if name_w5 > 33 or any("\n" in n for n in type_display5):
                type_display5 = [f"Type {i+1}" for i in range(len(bars5))]
                name_w5 = 14
                print("超长类型名使用图内编号，完整映射见 Source Data")
            bars5["display_type"] = type_display5
            legend_cols = min(4, max(1, int(83 / (name_w5 + 7))))
            legend_mm = 3.7 * np.ceil(len(bars5) / legend_cols) + 1
            for panels in [[0], [1], [0, 1]]:
                combined = len(panels) > 1
                width = 180 if combined else 88
                body = max(52 if combined else 42, 4.3 * len(bars5))
                height = body + 19
                if panels == [0]:
                    body, height = 72, 72 + legend_mm + 13
                height += 2 if simulated5 else 0
                fig = plt.figure(figsize=(width / 25.4, height / 25.4), layout="none")
                if 0 in panels:
                    bottom = 12 if combined else legend_mm + 6
                    ax = fig.add_axes([2 / width, bottom / height, (85 if combined else 84) / width, body / height])
                    ax.imshow(np.ma.masked_where(~mask5, mask5), origin="lower", extent=extent5, interpolation="nearest",
                              cmap=ListedColormap([ink5]), alpha=.18, vmin=0, vmax=1)
                    ax.add_collection(LineCollection(border5, colors=ink5, linewidths=.45, rasterized=len(border5) > 5000))
                    ax.scatter(*pts5.T, c=points5.color.tolist(), s=size_pt2, linewidths=0, rasterized=len(pts5) > 5000)
                    ax.set(xlim=center5[0] + side5 * np.array([-.5, .5]), ylim=center5[1] + side5 * np.array([-.5, .5]), aspect="equal")
                    ax.set_axis_off()
                    ax.set_title(f"{area_label} {int(reg5.region_id)}  ·  {reg5.area_mm2:.4g} mm²", pad=3)
                    ax.plot([.015, .015 + ruler5 / side5], [-.042] * 2, transform=ax.transAxes, color="black", lw=1, clip_on=False)
                    ax.annotate(f"{ruler5:g} µm", (.015 + ruler5 / side5, -.042), xycoords=ax.transAxes,
                                xytext=(3, 0), textcoords="offset points", annotation_clip=False, va="center", fontsize=6.5)
                    if not combined:
                        fig.legend(handles=[Patch(facecolor=r.color, label=r.display_type) for r in bars5.itertuples()],
                            ncol=legend_cols, loc="lower center", bbox_to_anchor=(.5, 0), columnspacing=1, handlelength=1, handletextpad=.4)
                if 1 in panels:
                    left = (89 if combined else 0) + max(18, np.ceil(name_w5) + 4)
                    ax = fig.add_axes([left / width, 12 / height, (width - left - 6) / width, body / height])
                    ax.barh(np.arange(len(bars5)), bars5.density_cells_mm2, color=bars5.color, height=.72, linewidth=0)
                    ax.set_yticks(np.arange(len(bars5)), labels=type_display5)
                    ax.set(ylim=(len(bars5) - .5, -.5), xlim=(0, max(1., bars5.density_cells_mm2.max() * 1.06)), xlabel="Cell density (cells/mm²)")
                    ax.tick_params(axis="y", length=0, pad=2)
                    ax.xaxis.set_major_locator(MaxNLocator(nbins=4))
                    ax.set_title(f"{int(reg5.n_cells):,} cells", pad=3)
                if combined:
                    for x, letter in [(1, "A"), (90, "B")]:
                        fig.text(x / width, 1 - .7 / height, letter, fontsize=8.5, weight="bold", va="top")
                src = pd.concat([pixels5, points5, bars5] if 0 in panels else [bars5], ignore_index=True)
                src["x0_um"], src["y0_um"], src["grid_um"] = x0, y0, g5
                src["partition_id"], src["region_uid"], src["area_mm2"] = part_plot5, reg5.region_uid, reg5.area_mm2
                src["scale_bar_um"] = ruler5 if 0 in panels else np.nan
                src["compartment"] = area_label
                qc = dict(region_uid=str(reg5.region_uid), n_cells=int(reg5.n_cells), n_by_type=bars5.set_index("celltype").n_cells.astype(int).to_dict(),
                          rasterized_cells=bool(0 in panels and len(pts5) > 5000), raster_map=0 in panels, scale_bar_um=float(ruler5))
                stem = f"03_{reg5.region_uid}_" + ("all" if combined else ["map", "density"][panels[0]])
                save_region_figure(fig, stem, src, qc, combined)


# %% 5B.14  可选。各平台分别画每芯目标细胞在癌巢与间质中的局部密度。先执行 5B.10、5B.10a
if MAKE_PLOTS_5B:
    # 快调：改注释列和精确类型名，例如 "cellanno_l2" 与 "myoCAF"。每条线连接同一芯的两点。
    import re
    from matplotlib.collections import LineCollection

    den5 = regions5["core_compartment_density"]
    sides5 = ["nest_proxy", "stroma_proxy"]
    choose5 = (den5.annotation.eq(DENSITY_KEY5) & den5.celltype.eq(DENSITY_TYPE5)
               & den5.compartment.isin(sides5))
    if not choose5.any():
        print("跳过密度图。该注释列可选类型", den5.loc[den5.annotation.eq(DENSITY_KEY5), "celltype"].unique())
    for tech5, sub5 in den5.loc[choose5].groupby("tech_std", observed=True, sort=True):
        # 全部芯保留在 Source Data，整芯禁止合并或面积无效时不画该点。有效面积内的 0 计数按 0 显示。
        dsrc5 = sub5[["tech_std", "core_uid", "core_id", "tma_id", "patient_id", "group", "assessment",
                     "annotation", "celltype", "compartment", "area_mm2", "n_cells", "density_cells_mm2"]].copy()
        dsrc5["shown"] = (dsrc5.assessment.isin(["complete", "partial"]) & dsrc5.area_mm2.gt(0)
                         & np.isfinite(dsrc5.density_cells_mm2))
        wide5 = dsrc5.assign(value=dsrc5.density_cells_mm2.where(dsrc5.shown)).pivot(
            index="core_uid", columns="compartment", values="value").reindex(columns=sides5).sort_index()
        y5 = wide5.to_numpy(dtype=float)
        ok5 = np.isfinite(y5)
        n_side5 = ok5.sum(axis=0)
        both5 = ok5.all(axis=1)
        n_single5 = int((ok5.sum(axis=1) == 1).sum())
        n_none5 = int((~ok5.any(axis=1)).sum())
        print(tech5, DENSITY_TYPE5, "癌巢和间质均有面积的芯", int(both5.sum()), "仅单侧", n_single5, "两侧均缺", n_none5)
        if not ok5.any():
            print("此平台无可估计区域密度，跳过图件，不用零填补。")
            continue

        # 仅在水平方向错开相邻点。优先占用中心空位，固定芯号顺序解决同值，无随机抽样。
        ymax5 = max(float(np.nanmax(y5)), 1.0)
        x5 = np.full_like(y5, np.nan)
        lanes5 = .032 * np.array([0, -1, 1, -2, 2, -3, 3, -4, 4, -5, 5, -6, 6])
        for j in range(2):
            recent5 = np.full(len(lanes5), -np.inf)
            for k in np.argsort(y5[:, j], kind="stable")[:n_side5[j]]:
                vacant5 = np.flatnonzero(y5[k, j] - recent5 > .032 * ymax5)
                lane5 = vacant5[0] if len(vacant5) else recent5.argmin()
                x5[k, j], recent5[lane5] = j + lanes5[lane5], y5[k, j]
        i5 = wide5.index.get_indexer(dsrc5.core_uid)
        j5 = pd.Index(sides5).get_indexer(dsrc5.compartment)
        dsrc5["paired"] = both5[i5]
        dsrc5["x_plot"] = np.where(dsrc5.shown, x5[i5, j5], np.nan)
        dsrc5["color"] = np.asarray(comp_colors5[:2])[j5]
        tag5 = re.sub(r"[^\w-]+", "_", f"{tech5}_{DENSITY_KEY5}_{DENSITY_TYPE5}")
        raster5 = int(n_side5.sum()) > 5000
        with mpl.rc_context(rc_region5):
            fig = plt.figure(figsize=(88/25.4, 64/25.4), layout="none")
            ax = fig.add_axes([.19, .16, .76, .68])
            if both5.any():
                links5 = np.stack([x5[both5], y5[both5]], axis=-1)
                ax.add_collection(LineCollection(links5, colors="#98A0A7", linewidths=.35, alpha=.55,
                                                 rasterized=raster5, zorder=1))
            for j in range(2):
                valid5 = ok5[:, j]
                ax.scatter(x5[valid5, j], y5[valid5, j], s=9, color=comp_colors5[j],
                           edgecolors="#353535", linewidths=.25, rasterized=raster5, zorder=2)
            ax.set_xlim(-.35, 1.35)
            ax.set_ylim(-.04 * ymax5, 1.08 * ymax5)
            ax.set_xticks([0, 1], [f"{comp_labels5[j]} (n = {n_side5[j]})" for j in range(2)])
            ax.set_ylabel(f"{DENSITY_TYPE5.replace('_', ' ')} density (cells/mm²)")
            ax.yaxis.set_major_locator(mpl.ticker.MaxNLocator(nbins=5))
            ax.text(.5, 1.055, f"{tech5}    Paired cores = {both5.sum()}    One side = {n_single5}    Neither = {n_none5}",
                    transform=ax.transAxes, ha="center", va="bottom", fontsize=6.5)
            dqc5 = dict(annotation=DENSITY_KEY5, celltype=DENSITY_TYPE5, tech_std=str(tech5), n_cores=len(wide5),
                       n_nest=int(n_side5[0]), n_stroma=int(n_side5[1]), n_pairs=int(both5.sum()),
                       n_one_side=n_single5, n_neither=n_none5, n_zero=int((y5 == 0).sum()),
                       n_cells=int(dsrc5.loc[dsrc5.shown, "n_cells"].sum()), rasterized=raster5, x_offset="deterministic lanes by density and core ID",
                       missing="No measurable area or unverified coverage: omit point, retain measurable side.")
            save_region_figure(fig, f"04_{tag5}_density", dsrc5, dqc5, True)


# %% 5B.14a  各平台每芯的面积构成与总细胞密度。仅需 5B.10 和 5B.10a 的绘图环境
if MAKE_PLOTS_5B:
    # 图 A 的灰色为未判定组织。图 B 各点使用各自的分母，空心点在 NA 列表示无法估计，实心点可落在 0。
    # 各页共享本平台的坐标范围。行距、散点大小可在 body5c 和 s=10 处微调。
    if not isinstance(CORES_PER_PAGE5, (int, np.integer)) or CORES_PER_PAGE5 < 1:
        raise ValueError("请在 5B.0 将 CORES_PER_PAGE5 设为正整数")
    area_cols5c = ["nest_mm2", "stroma_mm2", "unresolved_mm2"]
    den_cols5c = ["density_cells_mm2", "density_nest_cells_mm2", "density_stroma_cells_mm2"]
    den_colors5c = ["#363636", *comp_colors5[:2]]
    for tech5c, tab5c in regions5["core_summary"].groupby("tech_std", observed=True, sort=True):
        tab5c = tab5c.sort_values("core_uid", kind="stable")
        # 排除未定义值仅用于确定轴限，保留所有 core 的原始记录及缺失状态。
        xmax5c = []
        for fields5c in [["tissue_mm2"], den_cols5c]:
            vals5c = tab5c[fields5c].to_numpy(dtype=float)
            xmax5c.append(float(np.max(vals5c, where=np.isfinite(vals5c), initial=0)) * 1.06 or 1.)
        tag5c = "".join(c if c.isalnum() or c in "_-" else "_" for c in str(tech5c))
        for start5c in range(0, len(tab5c), CORES_PER_PAGE5):
            page5c = 1 + start5c // CORES_PER_PAGE5
            src5c = tab5c.iloc[start5c:start5c + CORES_PER_PAGE5].copy().reset_index(drop=True)
            n5c = len(src5c)
            y5c = np.arange(n5c)
            body5c = max(29, 5.6 * n5c)
            height5c = body5c + (25 if simulated5 else 23)
            for label5c, col5c in zip(["nest", "stroma", "unresolved"], comp_colors5):
                src5c[f"{label5c}_color"] = col5c
            src5c["whole_color"] = den_colors5c[0]
            with mpl.rc_context(rc_region5):
                for panels5c in [[0], [1], [0, 1]]:
                    both5c = len(panels5c) > 1
                    pw5c = 90 if both5c else 88
                    w5c = pw5c * len(panels5c)
                    fig5c = plt.figure(figsize=(w5c / 25.4, height5c / 25.4), layout="none")
                    for pos5c, j5c in enumerate(panels5c):
                        offset5c = pw5c * pos5c
                        ax5c = fig5c.add_axes([(offset5c + 15) / w5c, 12 / height5c,
                                               (pw5c - 24) / w5c, body5c / height5c])
                        ax5c.set_yticks(y5c, labels=src5c.core_uid.tolist())
                        ax5c.set_ylim(n5c - .5, -.5)
                        ax5c.set_xlim(0, xmax5c[j5c])
                        ax5c.tick_params(axis="y", length=0, pad=2)
                        ax5c.xaxis.set_major_locator(mpl.ticker.MaxNLocator(nbins=4))
                        if j5c == 0:
                            left5c = np.zeros(n5c)
                            for field5c, col5c, name5c in zip(area_cols5c, comp_colors5, comp_labels5):
                                val5c = src5c[field5c].to_numpy(float)
                                use5c = np.isfinite(val5c)
                                ax5c.barh(y5c[use5c], val5c[use5c], left=left5c[use5c], height=.70,
                                         linewidth=0, color=col5c, label=name5c)
                                left5c[use5c] += val5c[use5c]
                            for idx5c, t5c in enumerate(src5c.tissue_mm2):
                                if pd.isna(t5c) or t5c == 0:
                                    ax5c.text(.02, idx5c, "NA" if pd.isna(t5c) else "0", fontsize=6.25,
                                              va="center", transform=ax5c.get_yaxis_transform())
                            ax5c.set_xlabel("Tissue area (mm²)")
                        else:
                            for k5c, (key5c, col5c, name5c) in enumerate(zip(
                                    den_cols5c, den_colors5c, ["Whole core", "Nest", "Stroma"])):
                                val5c = src5c[key5c].to_numpy(float)
                                use5c = np.isfinite(val5c)
                                row5c = y5c + (k5c - 1) * .24
                                ax5c.scatter(val5c[use5c], row5c[use5c], s=10, c=col5c, linewidths=0,
                                             clip_on=False, zorder=3, label=name5c, rasterized=3*n5c > 5000)
                                if (~use5c).any():
                                    ax5c.scatter(np.full((~use5c).sum(), 1.075), row5c[~use5c], s=8,
                                                 facecolors="none", edgecolors=col5c, linewidths=.55,
                                                 transform=ax5c.get_yaxis_transform(), clip_on=False)
                            if src5c[den_cols5c].isna().any().any():
                                ax5c.text(1.075, 1.015, "NA", ha="center", va="bottom", fontsize=6,
                                          transform=ax5c.transAxes)
                            ax5c.set_xlabel("Cell density (cells/mm²)")
                        ax5c.legend(loc="lower center", bbox_to_anchor=(.5, 1.01), ncol=3,
                                    handlelength=1, handletextpad=.4, columnspacing=1)
                        if both5c:
                            fig5c.text((offset5c + 1) / w5c, 1 - 1 / height5c, "AB"[j5c],
                                       weight="bold", fontsize=8.5, va="top")
                    stem5c = f"05_{tag5c}_cores_{page5c:02d}_" + ("both" if both5c else ["area", "density"][panels5c[0]])
                    qc5c = dict(tech_std=str(tech5c), page=page5c, n_cores=n5c, n_total_cores=len(tab5c),
                                n_with_area=int(src5c.tissue_mm2.gt(0).sum()),
                                n_defined=src5c[den_cols5c].count().to_dict(),
                                n_zero=src5c[den_cols5c].eq(0).sum().to_dict(),
                                n_by_assessment=src5c.assessment.value_counts().to_dict())
                    save_region_figure(fig5c, stem5c, src5c, qc5c, both5c)


# %% 5B.15  快速查看已保存参数与结果表｜只需先运行 5B.0，无需表达矩阵、色表或像素图
from pathlib import Path
import json
import h5py
try:
    from anndata.io import read_elem as _read5b
except ImportError:
    from anndata.experimental import read_elem as _read5b

# 标记文件只包含本项目内的一层相对目录名。可将整个分析目录迁移至新位置。
view_file5b = MAIN_H5AD
if VIEW_H5AD_5B is not None:
    view_file5b = Path(VIEW_H5AD_5B).expanduser()
elif (OUT_M5 / "latest_5B.txt").is_file():
    archive5b = (OUT_M5 / "latest_5B.txt").read_text(encoding="utf-8").strip()
    history5b = OUT_M5 / archive5b / "tumor_spatial_regions.h5ad"
    if history5b.is_file():
        view_file5b = history5b
if not view_file5b.is_file():
    raise FileNotFoundError(f"未找到 {view_file5b}，请在 5B.0 核对 OUT、VIEW_H5AD_5B")
with h5py.File(view_file5b, "r") as hv5:
    if "uns/spatial_regions" not in hv5 or "uns/spatial_segmentation" not in hv5:
        raise ValueError("请先完成 5B，或在 VIEW_H5AD_5B 中指定已有 5B 文件")
    v5 = hv5["uns/spatial_regions"]
    view_params5b = json.loads(_read5b(v5["manifest_json"]))
    if (_read5b(v5["stage"]) != "5B" or view_params5b["stage"] != "5B"
            or any(view_params5b[k] != _read5b(v5[k]) for k in ("grid_id", "run_id", "niche_run_id", "segmentation_id"))
            or view_params5b["grid_id"] != _read5b(hv5["uns/spatial_grid/grid_id"])
            or view_params5b["niche_run_id"] != _read5b(hv5["uns/spatial_grid/run_id"])
            or view_params5b["segmentation_id"] != _read5b(hv5["uns/spatial_segmentation/run_id"])):
        raise ValueError("5B 的网格、Niche 或分割版本不一致")
    available5b = [key for key in v5 if v5[key].attrs.get("encoding-type", "") == "dataframe"]
    if isinstance(VIEW_TABLES5B, str) or not set(VIEW_TABLES5B).issubset(available5b):
        raise KeyError(f"VIEW_TABLES5B 请填写表名列表，可选 {available5b}")
    view_tables5b = {k: _read5b(v5[k]).reset_index(drop=True) for k in VIEW_TABLES5B}

print("读取存档", view_file5b.resolve())
print("原始输入", view_params5b.get("input_5b", "旧版未记录"), "5A 来源", view_params5b.get("segmentation_input_5b", "旧版未记录"))
print("历史目录", view_params5b.get("output_5b", str(view_file5b.parent)))
print("4A 网格", view_params5b["grid_id"], "4B 标注", view_params5b["niche_run_id"],
      "5A 分割", view_params5b["segmentation_id"], "5B 汇总", view_params5b["run_id"])
print("网格步长 µm", view_params5b["grid_um"], "单像素 mm²", view_params5b["pixel_mm2"],
      "注释层级", view_params5b["celltype_keys"])
print("可用表", available5b)
for key5b, tab5b in view_tables5b.items():
    preview5b = [col for col in ("core_uid", "core_id", "tech_std", "partition_id", "region_uid", "assessment",
                  "niche", "compartment", "annotation", "celltype", "n_nests", "n_stroma_regions",
                  "tissue_mm2", "niche_area_mm2", "nest_mm2", "stroma_mm2", "unresolved_mm2",
                  "area_mm2", "n_cells", "density_cells_mm2", "overlap_mm2", "pct_of_region",
                  "pct_nest_of_niche", "pct_stroma_of_niche", "pct_unresolved_of_niche") if col in tab5b]
    print(key5b, len(tab5b), "行")
    print(tab5b[preview5b].head(VIEW_ROWS_5B).to_string(index=False))
# 查看整张表可输入 view_tables5b["core_niche_overlap"]。查看保存时参数可输入 view_params5b。
# 如要从此轮恢复整个对象，可另行执行以下两行。
# import anndata as ad
# adata_sp = ad.read_h5ad(view_file5b)
