# %% 6B.0  癌巢边界距离带｜输入、输出、参数、分析内容与出图清单
# ────────────────────────────────────────────────────────────────────────
# 从 6A 继续         依次运行 6B.0–6B.9 计算保存，再运行 6B.10–6B.12b 出图，含字母小节。
# 只改带宽或范围     修改本段后从头运行 6B。沿用 6A 的距离矩阵，无需重算 EDT。
# 只改图或切换 Niche 运行 6B.0、6B.10–6B.12b。仅查结果运行 6B.0、6B.13。
# ────────────────────────────────────────────────────────────────────────
# 依赖 anndata、numpy、pandas、matplotlib、scipy、h5py。完整计算不需要 scanpy 或 squidpy。
from pathlib import Path
import numpy as np

# ① 输入。主对象需有同一份 4A 网格、4B 像素 Niche、5A 癌巢分割及 5B 区域结果。
OUT = Path(globals().get("OUT", ".")).expanduser()  # 可直接指定项目根目录，例如 Path(r"D:/Xenium")
MAIN_H5AD = OUT / "adata_sp.h5ad"
INPUT_H5AD = None            # None 优先使用内存 adata_sp，重启后读 MAIN_H5AD。强制从根目录读时填 MAIN_H5AD
SIGNED_INPUT_6B = None       # None 沿用主对象中的 6A。若分支分开，只从此处指定的 6A 历史 H5AD 读取距离层
# 若 6A 只做过 4A → 5A → 6A，可在该对象上补做 4B、5B。不要先删掉部分细胞或 core。

# ② 输出。每轮独立归档，通用文件仅保留最新完整对象。
OUT_M6 = OUT / "05_Boundary_distance"
UPDATE_MAIN_6B = True        # False 仅更新历史与内存，根目录文件保持原样
# 历史目录 distance_<编号>/ 内有 tumor_spatial_distance.h5ad、17 张 CSV 表、manifest.json 和 maps/*.npz
# latest_6B.txt 仅记录子目录名。其他小节更新根目录通用文件后，也能直接定位最近一轮 6B。

# ③ 分带与汇总。以下设置影响计算，修改后请从 6B.0 重新执行。
BAND_EDGES_UM = np.array(
    [-200, -100, -50, -20, 0, 20, 50, 100, 200, 500], dtype=float
)  # µm。只改此处即可调整像素和细胞共用的分带。调整后重跑 6B.0–6B.9。
MIN_BAND_AREA_MM2 = 0.001    # ≥ 此值且面积 > 0 才用于曲线，所有原始面积、计数及可定义密度均保留
PROFILE_NICHE = None         # None 全部可测组织。例 "CN_01" 仅限制主表的分子和分母。所有 Niche 交集另存
CELLTYPE_KEYS = None         # 自动统计 celltype 和已有的 cellanno_l2。也可填 ["celltype"] 或增补其他注释列
PROFILE_UNIT = None          # 有患者编号时用 "patient"。均缺失时用 "core"。也可明确指定二者之一
# 负值为癌巢内，正值为间质。当前 9 个主带，间距不等，曲线用真实带中点。
# 癌巢内   [-200,-100)  [-100,-50)  [-50,-20)  [-20,0)
# 癌巢外   [0,20)  [20,50)  [50,100)  [100,200)  [200,500]
# +100 归入 [100,200)，+200 和 +500 均归入 [200,500]。另存 <−200 与 >500 两尾，不纳入主曲线。
# 面积 = 有效像素数 × 4A 单像素面积。密度 = 本带该类细胞数 / 同一范围的有效面积（cells/mm²）。
# 有面积且该类型计数为 0 时密度为 0。无面积时密度为 NA。不可测距的组织不进入任何分带。
# 平台内分别合并同一患者各可用 core 的计数及面积，再相除。不同注释层级分开统计。
# 多分区 core 仅在 4B 已确认分区互不重叠时合并。缺失患者编号或分组冲突的 core 不进入患者表。
# 距离继承 6A 的像素中心 EDT，质心按所在像素取值，未作半像素校正。癌巢为 5A 识别的代理区域。

# ④ 绘图。只影响图件，不改变 07–09 的输入。分类配色沿用 color_maping，重启后可从对象的参数记录恢复。
MAKE_PLOTS_6B = True         # False 跳过全部绘图小节
SHOW_PLOTS = globals().get("SHOW_PLOTS", True)  # False 仍导出文件，只关闭交互显示
FONT_FILES = globals().get("FONT_FILES", ())    # 可传入本机 Arial 常规、粗体文件路径列表
FIGURE_DIR_6B = None         # 默认随本轮归档。独立重绘写入 redraw_6B_<编号>，也可指定图件父目录
SIMULATED6 = bool(globals().get("SIMULATED6", False))  # 模拟测试时设为 True，保存标记并在图中注明
PLOT_NICHE6 = None           # 默认沿用已存主表范围。填 "CN_02" 可直接使用交集表重画该 Niche
PROFILE_UNIT6 = None         # 默认沿用已存 PROFILE_UNIT，可临时切换 "patient" 或 "core"
PLOT_ANNOTATION = None       # 自动优先 cellanno_l2 中的 CAF 亚型，否则用 celltype。可明确指定注释列
PLOT_TYPES = None            # 默认优先 myoCAF、iCAF 细分注释，否则展示主注释各类型。示例 ["T_cell"]
GROUP_ORDER = ["AC", "NEC", "Stemness"]
SHOW_PART6 = None            # 空间图分区，如 "P000001"。默认选可测距分区中癌巢像素最多的一张
LIMIT6 = float(np.max(np.abs(BAND_EDGES_UM)))  # Fig6B_02 用零中心对称色标，当前 ±500 µm。仅影响连续图
FADE_FAR6 = True             # True 将超范围像素、细胞显示为灰色，False 截到两端颜色
POINT_SIZE6 = None           # 空间细胞点面积 pt²，None 按细胞数调整
# 空间图始终展示整个选中分区。PLOT_NICHE6 只影响曲线。真实像素距离与细胞距离不截断。

# ⑤ 只读查看。计算新一轮时保持 VIEW_H5AD_6B = None。可指定任何一轮历史文件来重绘和查表。
VIEW_H5AD_6B = None
VIEW_TABLES6B = ("bands", "core_bands", "patient_density", "profile_n")  # 可加 "patient_niche_density" 等
VIEW_ROWS_6B = len(BAND_EDGES_UM) + 1  # 默认可同时查看 9 个主带和两个尾带

# ── 分析内容及存储位置 ───────────────────────────────────────────────────
# 6B.1–2      检查批次编号、坐标、Niche、分区、注释及患者身份。
# 6B.3–4      直接对 6A 的 signed_um 分带。细胞按质心所在像素取带，不重建网格或癌巢。
# 6B.5–7      分区、core、平台内患者的面积、计数、绝对密度、构成比例及分组描述统计。
# 6B.8–8b     核对 5B 癌巢和间质面积，计算每个 core 和患者的全部 Niche × 距离带交集。
# 6B.9        归档后更新内存与通用文件。重跑会替换 6B 并清除引用旧分带版本的 07–09 结果。
# 6B.13       快速查看已存参数及所选表格，不加载表达矩阵。完整结果见 adata_sp.uns["spatial_distance"]。
# obs         tumor_signed_boundary_um（6A 原距离）、tumor_boundary_band（含两尾）、sa_in_distance_scope
# uns         spatial_signed_distance 保留 6A。spatial_distance 内含 17 张表、maps_npz 及 manifest_json。
#
# ── 出图清单。每张图同名导出 PDF、600 dpi PNG、Source Data CSV 及 .qc.json ──
# 6B.10–10a   恢复 color_maping、准备输出和质检。Arial / Helvetica 缺失时保存至 figures_draft。
# 6B.11–11a   Fig6B_01  各细胞类型随距离变化的密度曲线，单图及每页至多 4 图的拼版。
#                      点为样本，n≥2 显示组中位数及四分位区间。无平滑或跨缺失带插值，无组间检验。
# 6B.11b–11c  不分临床组的密度曲线，含 myoCAF 与 iCAF 同图比较。沿用已存主带。
# 6B.12–12a   Fig6B_02  同一分区的像素距离图、细胞质心距离图与双图拼版，叠加 5A 癌巢轮廓。
# 6B.12b      Fig6B_03  距离带空间图，保留两端尾带，按真实分带显示。分带很细时图例仅标部分端点。
print("主输入", INPUT_H5AD if INPUT_H5AD is not None else
      ("内存 adata_sp" if globals().get("adata_sp") is not None else MAIN_H5AD.resolve()))
print("距离输入", SIGNED_INPUT_6B if SIGNED_INPUT_6B is not None else "主输入中的 6A 距离层")
print("历史目录", OUT_M6.resolve(), "通用文件", MAIN_H5AD.resolve(), "保存后更新" if UPDATE_MAIN_6B else "保持原样")
print("分带端点 µm", BAND_EDGES_UM, "主表范围", PROFILE_NICHE or "全部可测组织", "曲线最小面积 mm²", MIN_BAND_AREA_MM2)
print("分析内容    分带 → 面积、计数与密度 → 患者汇总 → Niche 交集与守恒检查")
print("出图清单    01 密度曲线    02 像素与细胞有符号距离    03 距离带分布" if MAKE_PLOTS_6B else "本次仅计算，不出图")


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
from copy import copy as _copy6b
import h5py
import shutil
from matplotlib.colors import is_color_like, to_hex
try:
    from anndata.io import read_elem as _read6b
except ImportError:
    from anndata.experimental import read_elem as _read6b

input_path6b = None
if INPUT_H5AD is None and globals().get("adata_sp") is not None:
    source6b = adata_sp
else:
    input_path6b = MAIN_H5AD if INPUT_H5AD is None else Path(INPUT_H5AD).expanduser()
    if not input_path6b.is_file():
        raise FileNotFoundError(f"未找到 {input_path6b}，请在 6B.0 核对 OUT 或 INPUT_H5AD")
    print("读取完整对象", input_path6b.resolve())
    source6b = ad.read_h5ad(input_path6b)
if source6b.is_view or source6b.isbacked:
    raise ValueError("需要未筛选的完整内存对象。请在 6B.0 指定完整 H5AD")
# 随附的练习文件与其派生结果保留模拟标记，重启内核后也会标注在图中。
SIMULATED6 = bool(SIMULATED6 or source6b.uns.get("simulated_6b_example", False)
                  or json.loads(source6b.uns.get("spatial_distance", {}).get("manifest_json", "{}")).get("simulated", False))
signed_path6b = None if SIGNED_INPUT_6B is None else Path(SIGNED_INPUT_6B).expanduser()
sg4 = source6b.uns.get("spatial_grid", {})
sg5 = source6b.uns.get("spatial_regions", {})
seg5 = source6b.uns.get("spatial_segmentation", {})
if sg4.get("stage") != "4B" or seg5.get("stage") != "5A" or sg5.get("stage") != "5B":
    raise ValueError("请先使用同一底图的 4B 和 5A 完成 5B，再整合 6A。无需重算已保存的距离")
if SIGNED_INPUT_6B is None:
    signed6 = source6b.uns.get("spatial_signed_distance", {})
else:
    # 不加载旧注释、旧样本信息和表达矩阵。只提取 6A 的距离层。
    with h5py.File(signed_path6b, "r") as f6:
        if "uns/spatial_signed_distance" not in f6:
            raise ValueError("文件中缺少 6A 独立距离层")
        signed6 = _read6b(f6["uns/spatial_signed_distance"])
if signed6.get("stage") != "6A":
    raise ValueError("请先运行 6A 或在 SIGNED_INPUT_6B 中填入该次 6A 存档路径")
obs, N = source6b.obs.copy(deep=False), source6b.n_obs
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
# 需绘图时才要求分类配色齐全。沿用项目原名，保留当前色表快照以便重启后重画。
if not globals().get("color_maping"):
    color_maping = (source6b.uns.get("color_maping") or json.loads(sg5["manifest_json"]).get("color_maping")
                    or cfg4.get("color_maping") or {})
if not isinstance(color_maping, dict):
    raise TypeError("color_maping 应为项目的颜色字典")
palette6b = {str(k): (v if isinstance(v, str) else to_hex(v, keep_alpha=True))
             for k, v in color_maping.items() if is_color_like(v)}
if CELLTYPE_KEYS is None:
    CELLTYPE_KEYS = ["celltype"] + (["cellanno_l2"] if "cellanno_l2" in obs else [])
elif isinstance(CELLTYPE_KEYS, (tuple, list)):
    CELLTYPE_KEYS = list(CELLTYPE_KEYS)
else:
    raise TypeError("CELLTYPE_KEYS 请用列表，例如 ['celltype']，或设为 None")
if ("celltype" not in CELLTYPE_KEYS or len(set(CELLTYPE_KEYS)) != len(CELLTYPE_KEYS)
        or not set(CELLTYPE_KEYS).issubset(obs)):
    raise ValueError(f"注释列必须包含 celltype 且不能重复，缺少 {sorted(set(CELLTYPE_KEYS) - set(obs))}")

checked_cols6b = list(dict.fromkeys([k for k in [
    "sa_partition", "sa_region_id", "sa_compartment", "sa_niche", "NICHES", "patient_id", "class",
    "tech_std", "sample_std", "spatial_group", "spatial_partition", *CELLTYPE_KEYS] if k in obs]))
obs_snapshot6b = pd.util.hash_pandas_object(source6b.obs[checked_cols6b], index=True)
print("本轮独立统计的注释层级", CELLTYPE_KEYS)


# %% 6B.2  读取当前标注及 5B 的有效分区和 core 信息。按分区 ID 对齐，不依赖原始行序
niche_labels = list(sg4["niche_labels"])
part5 = sg5["partition_qc"].reset_index(drop=True).copy()
core5 = sg5["core_summary"].reset_index(drop=True).copy()
geometry_qc = signed6["geometry_qc"].reset_index(drop=True).copy()
for frame in (part5, core5, geometry_qc):
    for col in frame.select_dtypes(include="category"):
        frame[col] = frame[col].astype(object)
if (not N or source6b.is_view or source6b.isbacked or not obs.index.is_unique or obs.index.hasnans
        or N != part5.n_input.sum() or N != cfg6a["n_obs"] or not part5.partition_id.is_unique
        or not core5.core_uid.is_unique or set(part5.core_uid) != set(core5.core_uid)
        or not geometry_qc.partition_id.is_unique or set(geometry_qc.partition_id) != set(part5.partition_id)):
    raise ValueError("请载入完整对象，核对 5B、6A 的细胞、core 和分区集合")
geometry_qc = geometry_qc.set_index("partition_id").loc[part5.partition_id.tolist()].reset_index()
xy = np.array(source6b.obsm["spatial_um"], dtype=float, copy=True)
if (not pd.api.types.is_bool_dtype(obs.sa_in_tissue) or obs.sa_in_tissue.isna().any()
        or any(not pd.api.types.is_integer_dtype(obs[k]) or obs[k].isna().any() for k in ("sa_ix", "sa_iy"))):
    raise ValueError("sa_in_tissue 应为无缺失的布尔型，sa_ix 和 sa_iy 应为无缺失的整数索引")
ix_all, iy_all = (obs[k].to_numpy(dtype=np.int64, copy=True) for k in ("sa_ix", "sa_iy"))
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
inside = obs.sa_in_tissue.to_numpy(dtype=bool, copy=True)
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


# %% 6B.3  校验 6B.0 的带宽和 Niche 范围，生成统一带编号与端点表
analysis_spec6b = (tuple(BAND_EDGES_UM), MIN_BAND_AREA_MM2, PROFILE_NICHE, tuple(CELLTYPE_KEYS))
edges = np.array(BAND_EDGES_UM, dtype=float, copy=True)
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
if len(set(band_labels)) != B:
    raise ValueError("带端点过于接近导致显示名称重复，请调整端点精度")
band_def = pd.DataFrame(dict(band_id=np.arange(B), band=band_labels,
    lo_um=np.r_[np.nan, edges], hi_um=np.r_[edges, np.nan],
    mid_um=np.r_[np.nan, (edges[1:] + edges[:-1]) / 2, np.nan],
    main_band=(np.arange(B) > 0) & (np.arange(B) < B - 1)))
print(band_def.to_string(index=False, max_rows=26))
print("分析范围", scope_name, "密度曲线最小面积 mm²", MIN_BAND_AREA_MM2)


# %% 6B.4  只给像素分带一次，再让细胞查表。按相同空间范围计数、计算有效面积
run_id6 = uuid4().hex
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
# 附加注释的缺失值与空字符串单列为 UNKNOWN。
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


# 与原稿同名的 spot_bands 仅列主带（带宽可改），每行一个 core × 分带。
# 若有原稿 CAF 亚型，另保留原列名。其余类型从长表随取，避免不同注释层级同名。
spot_bands = core_bands.loc[core_bands.main_band].copy()
spot_bands["orig.ident"] = spot_bands.sample_std
spot_bands["class"] = spot_bands.group
spot_bands["band"] = [f"{lo:g}..{hi:g}" for lo, hi in zip(spot_bands.lo_um, spot_bands.hi_um)]
for ct in ["myoCAF", "iCAF"]:
    subset = core_density.loc[core_density.main_band & core_density.celltype.eq(ct)]
    if subset.empty:
        continue
    chosen = "cellanno_l2" if subset.annotation.eq("cellanno_l2").any() else (
        "celltype" if subset.annotation.eq("celltype").any() else subset.annotation.iloc[0])
    keep = subset.loc[subset.annotation.eq(chosen), ["core_uid", "band_id", "n_cells", "density_cells_mm2", "fraction"]]
    keep = keep.rename(columns={"n_cells": f"n_{ct}", "density_cells_mm2": f"{ct}_density_proxy_mm2",
                                "fraction": f"{ct}_fraction"})
    spot_bands = spot_bands.merge(keep, on=["core_uid", "band_id"], how="left", validate="one_to_one")


# %% 6B.7  分平台、分组、分带汇总。优先使用患者，也保留按 core 汇总的描述曲线
if PROFILE_UNIT is None:
    PROFILE_UNIT = "patient" if identified.any() else "core"
profile_unit_used6b = PROFILE_UNIT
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


# %% 6B.9  保存 17 张表和像素分带｜先完成历史存档，再更新根目录和内存
# 分段运行防错。4B 及 5B 标签已在 6B.4 核对，此处检查计算期间是否换了对象、坐标或注释。
if ((input_path6b is None and globals().get("adata_sp") is not source6b)
        or source6b.uns.get("spatial_grid") is not sg4 or sg4["run_id"] != run_id4b
        or source6b.uns.get("spatial_segmentation") is not seg5 or seg5["run_id"] != segmentation_id
        or source6b.uns.get("spatial_regions") is not sg5 or sg5["run_id"] != run_id5
        or (signed_path6b is None and source6b.uns.get("spatial_signed_distance") is not signed6)
        or signed6["run_id"] != signed_run_id or not source6b.obs_names.equals(obs.index)
        or not np.array_equal(xy, source6b.obsm["spatial_um"])
        or not np.array_equal(ix_all, source6b.obs["sa_ix"].to_numpy())
        or not np.array_equal(iy_all, source6b.obs["sa_iy"].to_numpy())
        or not np.array_equal(inside, source6b.obs["sa_in_tissue"].to_numpy())
        or not np.array_equal(part_index, pd.Index(part5.partition_id).get_indexer(source6b.obs.sa_partition))
        or analysis_spec6b != (tuple(BAND_EDGES_UM), MIN_BAND_AREA_MM2, PROFILE_NICHE, tuple(CELLTYPE_KEYS))
        or PROFILE_UNIT != profile_unit_used6b):
    raise ValueError("计算期间更换了输入或统计参数，请从 6B.0 重新运行")
if not obs_snapshot6b.equals(pd.util.hash_pandas_object(source6b.obs[checked_cols6b], index=True)):
    raise ValueError("中途更改了细胞类型、空间标签或患者身份，请核对上游后重跑 6B")

# 新分带版本会使绑定旧版本的下游汇总失效。保留 4A–6A、其他分析及所有 *_original。
drop_uns6b = ["spatial_distance", "spatial_nn", "spatial_nn_regions", "spatial_caf_t",
              "tumor_boundary_band_colors", "sa_in_distance_scope_colors"]
removed_uns6b = [k for k in drop_uns6b if k in source6b.uns]
print("本轮保存后替换或移除的旧结果", removed_uns6b)
OUT_DISTANCE = OUT_M6 / f"distance_{run_id6[:8]}"
if OUT_DISTANCE.exists():
    OUT_DISTANCE = OUT_M6 / f"distance_{run_id6[:8]}_{uuid4().hex[:8]}"
MAP_DIR6 = OUT_DISTANCE / "maps"
DISTANCE_FILE = OUT_DISTANCE / "tumor_spatial_distance.h5ad"
new_obs6b = source6b.obs.copy(deep=False)
for key6b in ("sa_compartment", "sa_niche", "NICHES", "celltype"):
    new_obs6b[key6b] = obs[key6b]
backups6b = {}
for field6b, owner6b in [("tumor_signed_boundary_um", "spatial_signed_distance"),
                         ("tumor_boundary_band", "spatial_distance"), ("sa_in_distance_scope", "spatial_distance")]:
    if field6b in new_obs6b and owner6b not in source6b.uns and "spatial_distance" not in source6b.uns:
        backup6b = field6b + "_original"
        if backup6b in new_obs6b:
            backup6b += "_" + uuid4().hex[:8]
        new_obs6b[backup6b] = new_obs6b[field6b].copy()
        backups6b[field6b] = backup6b
new_obs6b["tumor_signed_boundary_um"] = sd_all
new_obs6b["tumor_boundary_band"] = pd.Categorical.from_codes(cell_band, categories=band_labels, ordered=True)
new_obs6b["sa_in_distance_scope"] = cell_scope
tables6 = dict(bands=band_def, partition_qc=partition_qc6, core_qc=core_meta, patient_qc=patient_meta,
    partition_bands=partition_bands, core_bands=core_bands, patient_bands=patient_bands, spot_bands=spot_bands,
    partition_density=partition_density, core_density=core_density, patient_density=patient_density,
    profiles=profiles, profile_n=profile_n)
tables6.update(core_niche_bands=core_niche_bands, patient_niche_bands=patient_niche_bands,
               core_niche_density=core_niche_density, patient_niche_density=patient_niche_density)
manifest6 = dict(run_id=run_id6, grid_id=grid_id4, region_run_id=run_id5, grid_um=grid_um, pixel_mm2=pixel_mm2,
    stage="6B", signed_run_id=signed_run_id, segmentation_id=segmentation_id, niche_run_id=run_id4b,
    niche_tables="All pixel niches including Unassigned and tails. Same area rule as the primary tables.",
    input_6b="memory" if input_path6b is None else str(input_path6b.resolve()),
    signed_input_6b="embedded" if signed_path6b is None else str(signed_path6b.resolve()),
    output_6b=str(OUT_DISTANCE.resolve()), archive_subdir=OUT_DISTANCE.name, update_main_6b=bool(UPDATE_MAIN_6B),
    removed_uns_6b=removed_uns6b, original_backups=backups6b, tables_6b=list(tables6), color_maping=palette6b,
    simulated=bool(SIMULATED6), code_base="zhengxj1/scPipline@cefc5dc",
    scope=scope_name, celltype_keys=CELLTYPE_KEYS, band_edges_um=edges.tolist(), band_labels=band_labels,
    min_band_area_mm2=float(MIN_BAND_AREA_MM2), profile_unit=PROFILE_UNIT,
    method=cfg6a["method"], cell_rule=cfg6a["cell_rule"],
    endpoint_rule="Left-closed right-open, last main band includes upper endpoint. Tails included in maps and excluded from curves.",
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
    frame = table.copy(deep=False)
    frame.index = frame.index.astype(str)
    for col in frame.select_dtypes(include=["object", "string"]).columns:
        frame[col] = pd.Categorical(frame[col])
    sg6[name] = frame
new_uns6b = {k: v for k, v in source6b.uns.items() if k not in drop_uns6b}
new_uns6b.update(spatial_signed_distance=signed6, spatial_distance=sg6)
# 与 6A 一致。临时对象共享只读表达矩阵，单独写入 obs、var、uns。压缩一次后同盘替换通用文件。
OUT_M6.mkdir(parents=True, exist_ok=True)
draft6b = _copy6b(source6b)
try:
    draft6b.obs = new_obs6b.copy(deep=False)
    draft6b.var = source6b.var.copy(deep=False)
    draft6b.uns = new_uns6b
    if source6b.raw is not None:
        draft6b.raw = ad.AnnData(X=source6b.raw.X, obs=pd.DataFrame(index=source6b.obs_names),
                                var=source6b.raw.var.copy(deep=False), varm=dict(source6b.raw.varm))
    with TemporaryDirectory(dir=OUT_M6) as tmp6b:
        pending6b = Path(tmp6b) / OUT_DISTANCE.name
        (pending6b / "maps").mkdir(parents=True)
        for pid6b, raw6b in maps6.items():
            (pending6b / "maps" / f"{pid6b}.npz").write_bytes(raw6b.tobytes())
        for name6b, table6b in tables6.items():
            table6b.to_csv(pending6b / f"{name6b}.csv", index=False, na_rep="NA")
        (pending6b / "manifest.json").write_text(manifest_json6, encoding="utf-8")
        pending_file6b = pending6b / DISTANCE_FILE.name
        if hasattr(getattr(ad, "settings", None), "allow_write_nullable_strings"):
            with ad.settings.override(allow_write_nullable_strings=True):
                draft6b.write_h5ad(pending_file6b, compression="gzip")
        else:
            draft6b.write_h5ad(pending_file6b, compression="gzip")
        with h5py.File(pending_file6b, "r") as hf6b:
            if (_read6b(hf6b["uns/spatial_distance/run_id"]) != run_id6
                    or _read6b(hf6b["uns/spatial_signed_distance/run_id"]) != signed_run_id
                    or not set(tables6).issubset(hf6b["uns/spatial_distance"])):
                raise OSError("临时 H5AD 校验失败，未更新根目录文件")
        pending6b.rename(OUT_DISTANCE)
        if UPDATE_MAIN_6B:
            with TemporaryDirectory(dir=MAIN_H5AD.parent) as tmp_root6b:
                new_latest6b = Path(tmp_root6b) / MAIN_H5AD.name
                shutil.copyfile(DISTANCE_FILE, new_latest6b)
                if new_latest6b.stat().st_size != DISTANCE_FILE.stat().st_size:
                    raise OSError(f"复制不完整，未替换通用文件。完整历史存档位于 {DISTANCE_FILE}")
                new_latest6b.replace(MAIN_H5AD)
        try:
            index6b = Path(tmp6b) / "latest_6B.txt"
            index6b.write_text(OUT_DISTANCE.name, encoding="utf-8")
            index6b.replace(OUT_M6 / "latest_6B.txt")
        except OSError as exc:
            warnings.warn(f"6B 已存档，最新目录索引更新失败。请直接指定 VIEW_H5AD_6B。{exc}")
    source6b.obs = new_obs6b
    source6b.uns = new_uns6b
    adata_sp = source6b
    obs = adata_sp.obs
finally:
    del draft6b, new_obs6b, new_uns6b
print("历史文件", DISTANCE_FILE.resolve(), "结果表", len(tables6), "分区地图", len(maps6))
print("已更新通用文件" if UPDATE_MAIN_6B else "通用文件保持不变", MAIN_H5AD.resolve())
print("分带结果已保存。后续可独立重绘或查看，不必重算距离。")


# %% 6B.10  恢复 6B 表格、版本和 color_maping｜只重绘时先运行 6B.0
if MAKE_PLOTS_6B:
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

    import h5py
    try:
        from anndata.io import read_elem as _read6b
    except ImportError:
        from anndata.experimental import read_elem as _read6b

    view_file6b = MAIN_H5AD
    if VIEW_H5AD_6B is not None:
        view_file6b = Path(VIEW_H5AD_6B).expanduser()
    elif (OUT_M6 / "latest_6B.txt").is_file():
        subdir6b = (OUT_M6 / "latest_6B.txt").read_text(encoding="utf-8").strip()
        history6b = OUT_M6 / subdir6b / "tumor_spatial_distance.h5ad"
        if history6b.is_file():
            view_file6b = history6b

    # 紧接计算时复用内存。重启后只读取必要表和所选分区的地图，不读 X、raw 或全部像素图。
    in_memory6 = (VIEW_H5AD_6B is None and globals().get("adata_sp") is not None
                  and adata_sp.uns.get("spatial_distance", {}).get("stage") == "6B"
                  and (not view_file6b.is_file() or (globals().get("DISTANCE_FILE") is not None
                       and Path(DISTANCE_FILE).resolve() == view_file6b.resolve()
                       and adata_sp.uns["spatial_distance"]["run_id"] == globals().get("run_id6"))))
    if in_memory6:
        grid6 = adata_sp.uns["spatial_grid"]
        regions6 = adata_sp.uns["spatial_regions"]
        s6 = adata_sp.uns["spatial_distance"]
        plot_seg6 = adata_sp.uns["spatial_segmentation"]["run_id"]
        plot_signed6 = adata_sp.uns["spatial_signed_distance"]["run_id"]
        plot_n6 = adata_sp.n_obs
    else:
        if not view_file6b.is_file():
            raise FileNotFoundError(f"未找到 {view_file6b}。可在 6B.0 指定 VIEW_H5AD_6B")
        print("重绘读取", view_file6b.resolve())
        with h5py.File(view_file6b, "r") as hf6:
            if "uns/spatial_distance" not in hf6:
                raise ValueError("指定文件中缺少 6B，请先计算或改选已完成的历史存档")
            grid6 = {k: _read6b(hf6["uns/spatial_grid"][k]) for k in
                     ("grid_id", "run_id", "niche_labels", "grid_um", "manifest_json")}
            regions6 = {k: _read6b(hf6["uns/spatial_regions"][k]) for k in
                        ("grid_id", "run_id", "niche_run_id", "segmentation_id", "manifest_json", "partition_qc")}
            s6 = {k: _read6b(hf6["uns/spatial_distance"][k]) for k in
                  ("stage", "grid_id", "run_id", "region_run_id", "segmentation_id", "niche_run_id", "signed_run_id",
                   "manifest_json", "profile_unit", "scope", "band_edges_um", "bands", "min_band_area_mm2", "partition_qc")}
            plot_seg6 = _read6b(hf6["uns/spatial_segmentation/run_id"])
            plot_signed6 = _read6b(hf6["uns/spatial_signed_distance/run_id"])
            plot_n6 = hf6["obs"][hf6["obs"].attrs["_index"]].shape[0]
    if (s6["stage"] != "6B" or plot_signed6 != s6["signed_run_id"] or s6["region_run_id"] != regions6["run_id"]
            or not (s6["segmentation_id"] == regions6["segmentation_id"] == plot_seg6)
            or not (s6["grid_id"] == grid6["grid_id"] == regions6["grid_id"])
            or not (regions6["niche_run_id"] == grid6["run_id"] == s6["niche_run_id"])
            or plot_n6 != s6["partition_qc"]["n_input"].sum()):
        raise ValueError("请使用同一轮未筛选的 4B、5A、5B、6A 和 6B 结果")
    plotcfg6 = json.loads(s6["manifest_json"])
    print("本次绘图使用的已存分带端点 µm", np.asarray(s6["band_edges_um"]))
    if not np.array_equal(s6["band_edges_um"], BAND_EDGES_UM):
        warnings.warn("已存结果与 6B.0 设置的切点不同。本次按存档绘图。若要使用新分带，请先运行 6B.0–6B.9")
    simulated6 = bool(SIMULATED6 or plotcfg6.get("simulated", False))
    if not globals().get("color_maping"):
        color_maping = (plotcfg6.get("color_maping") or json.loads(regions6["manifest_json"]).get("color_maping")
                        or json.loads(grid6["manifest_json"]).get("color_maping") or {})
    if not isinstance(color_maping, dict):
        raise TypeError("请恢复项目字典 color_maping 后重跑绘图段")

    for file in FONT_FILES:
        font_manager.fontManager.addfont(str(Path(file).expanduser()))
    fonts = {f.name for f in font_manager.fontManager.ttflist}
    face = next(f for f in ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"] if f in fonts)
    draft = face not in ("Arial", "Helvetica")
    if FIGURE_DIR_6B is not None:
        RENDER_DIR = Path(FIGURE_DIR_6B).expanduser()
    elif in_memory6 and globals().get("DISTANCE_FILE") is not None and s6["run_id"] == globals().get("run_id6"):
        RENDER_DIR = Path(DISTANCE_FILE).parent
    else:
        RENDER_DIR = OUT_M6 / f"redraw_6B_{str(s6['run_id'])[:8]}"
    FIG_DISTANCE = RENDER_DIR / ("figures_draft" if draft else "figures")
    FIG_DISTANCE.mkdir(parents=True, exist_ok=True)
    print("绘图目录", FIG_DISTANCE.resolve(), "6B 版本", s6["run_id"])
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
if MAKE_PLOTS_6B:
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
        grid = grid6
        report = dict(qc, grid_id=str(grid["grid_id"]), run_id=str(s6["run_id"]),
            simulated=simulated6, region_run_id=str(regions6["run_id"]), niche_run_id=str(grid["run_id"]),
            segmentation_id=str(regions6["segmentation_id"]),
            signed_run_id=str(plot_signed6),
            source_rows=len(source), grid_um=float(grid["grid_um"]),
            size_mm=(fig.get_size_inches() * 25.4).round(3).tolist(), font=face, font_pt=[min(pts), max(pts)],
            draft_font=draft, png_dpi=600, pdf_fonttype=42, outliers_removed=0, layout_warnings=sorted(set(risks)),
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


# %% 6B.11  曲线选项。绘图仅读取已保存的结果。改 PLOT_NICHE6、PROFILE_UNIT6 或 PLOT_TYPES 后运行 6B.0、6B.10–6B.11a
if MAKE_PLOTS_6B:
    import re
    from matplotlib.ticker import MaxNLocator
    if PROFILE_UNIT6 is None:
        PROFILE_UNIT6 = str(s6["profile_unit"])
    if PROFILE_UNIT6 not in ("patient", "core"):
        raise ValueError("请选择 patient 或 core")
    if PROFILE_UNIT6 == "core":
        warnings.warn("本图 n 为 core 数。同一患者可有多个 core，仅作描述。")
    table_to_read6 = PROFILE_UNIT6 + ("_density" if PLOT_NICHE6 is None else "_niche_density")
    if not in_memory6:
        with h5py.File(view_file6b, "r") as hf6:
            archive6 = hf6["uns/spatial_distance"]
            if _read6b(archive6["run_id"]) != s6["run_id"]:
                raise ValueError("计算版本已更换，请重新运行 6B.10")
            s6[table_to_read6] = _read6b(archive6[table_to_read6])
            if PLOT_NICHE6 is None:
                s6["profiles"] = _read6b(archive6["profiles"])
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
    # 若手动给定的类型只在另一个层级完整匹配，自动使用这个唯一匹配的层级。
    if auto6 and PLOT_TYPES is not None and len(PLOT_TYPES) and not types6.empty:
        matches6 = [a for a, t in types6.groupby("annotation", observed=True) if set(PLOT_TYPES).issubset(t.celltype.tolist())]
        if len(matches6) == 1:
            ann6 = matches6[0]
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
        if key6 not in palette6 or not mpl.colors.is_color_like(palette6[key6]):
            raise KeyError(f"请在 color_maping 补充分组 {label!r} 的项目配色后重画")
        colors6[label] = palette6[key6]
    print("绘图单位", PROFILE_UNIT6, "范围", plot_scope6, "注释", ann6, "展示类型", plot_types6)
    print("平台", techs6, "分组配色", colors6)
    if raw6.empty or not raw6.use_for_curve.any():
        print("没有达到面积门槛的主带，跳过曲线。请查阅 partition_qc、core_qc 和各层的分带表")


# %% 6B.11a  绝对密度曲线。点为带中点，线为组中位数，阴影为 IQR。原始样本点不做水平抖动
if MAKE_PLOTS_6B:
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
                # 距离中点间距足够时逐带标 n，密集时横轴用稀疏刻度，精确 n 仍见 CSV。
                ticks6 = np.sort(np.r_[mid6, 0.])
                exact6 = (len(mid6) <= 10 and np.diff(ticks6).min() * aw6 / span6 >= 3.35
                          and (mid6[0] - lo6) * aw6 / span6 >= 5)
                if exact6:
                    ax.set_xticks(ticks6)
                else:
                    ax.xaxis.set_major_locator(MaxNLocator(nbins=7))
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

# %% 6B.11b  不分临床组的密度曲线｜运行 6B.0、6B.10、6B.10a、6B.11 后可直接运行本段
# 在每个平台内保留每位患者（或每个 core）每带一个观测值，不按 AC、NEC、Stemness 拆分。
# 直接使用 6B 已保存的样本密度。先合并同一患者各可用芯的计数与面积得到患者密度，再跨患者取中位数。
# 只读绘图，兼容旧版 6B.11。可用 PLOT_TYPES、PLOT_NICHE6、PLOT_ANNOTATION 和 PROFILE_UNIT6 选择范围。
if MAKE_PLOTS_6B and globals().get("PLOT_OVERALL6", True):
    import re
    from matplotlib.ticker import MaxNLocator

    id_all6 = "patient_id" if PROFILE_UNIT6 == "patient" else "core_uid"
    label_all6 = "patients" if PROFILE_UNIT6 == "patient" else "cores"
    key_all6 = ["tech_std", "annotation", "celltype", "band_id"]
    # dens6 已限定主表范围或指定 Niche。尾带没有真实中点，不进入曲线。
    raw_all6 = dens6.loc[dens6.main_band & dens6.n_pixels.notna() & dens6.annotation.eq(ann6)
                         & dens6.celltype.isin(plot_types6)].copy()
    raw_all6["unit"] = PROFILE_UNIT6  # 保留 group 仅供源数据追溯，不用作汇总、着色或筛选键
    if (raw_all6[id_all6].astype("string").fillna("").str.strip().eq("").any()
            or raw_all6.duplicated(key_all6 + [id_all6]).any()):
        raise ValueError("每个平台、类型和距离带内须有唯一的患者或芯编号，请核对 6B 的密度表")
    # 面积不足记为缺失。面积达标且细胞数为 0 时，密度 0 是有效观测。
    raw_all6["curve_density"] = raw_all6.density_cells_mm2.where(raw_all6.use_for_curve)
    g_all6 = raw_all6.groupby(key_all6, observed=True, sort=True)["curve_density"]
    profiles_overall6 = g_all6.agg(n_units="size", n="count", median="median")
    profiles_overall6["q25"] = g_all6.quantile(.25)
    profiles_overall6["q75"] = g_all6.quantile(.75)
    profiles_overall6.loc[profiles_overall6.n < 2, ["q25", "q75"]] = np.nan
    profiles_overall6 = profiles_overall6.reset_index()
    raw_all6 = raw_all6.merge(profiles_overall6, on=key_all6, how="left", validate="many_to_one")
    band_all6 = s6["bands"].loc[s6["bands"].main_band, ["band_id","band","lo_um","hi_um","mid_um"]]
    band_all6 = band_all6.sort_values("band_id").reset_index(drop=True)
    profiles_overall6 = profiles_overall6.merge(band_all6, on="band_id", how="left", validate="many_to_one")
    profiles_overall6["unit"] = PROFILE_UNIT6
    profiles_overall6["scope"] = plot_scope6
    profiles_overall6["min_band_area_mm2"] = float(s6["min_band_area_mm2"])
    profiles_overall6["run_id"] = str(s6["run_id"])
    profiles_overall6["simulated"] = bool(simulated6)
    stem_all6 = "Fig6B_01b_" + re.sub(r"[^\w-]+", "_", f"{plot_scope6}_{ann6}_{PROFILE_UNIT6}")
    file_all6 = FIG_DISTANCE / f"{stem_all6}_summary.csv"
    profiles_overall6.to_csv(file_all6, index=False, na_rep="NA")
    print("不分组密度汇总", file_all6.resolve())
    print(profiles_overall6[["tech_std", "celltype", "band", "n", "n_units", "median", "q25", "q75"]]
          .round(2).to_string(index=False, max_rows=32))

    # 颜色按细胞类型取自 color_maping。不同平台不混合，同一类型在各平台对齐纵轴。
    palette_all6 = {str(k).strip().casefold(): v for k, v in color_maping.items()}
    if len(palette_all6) != len(color_maping):
        raise ValueError("请检查 color_maping 中仅大小写或空白不同的重复键")
    gsize_all6 = raw_all6.groupby(["celltype","tech_std"], observed=True)["curve_density"].count()
    panels_all6 = [(ct, tech) for ct in plot_types6 for tech in sorted(raw_all6.tech_std.unique())
                   if gsize_all6.get((ct,tech), 0) > 0]
    colors_all6 = {}
    for ct, tech in panels_all6:
        value_all6 = palette_all6.get(str(ct).strip().casefold())
        if not mpl.colors.is_color_like(value_all6):
            raise KeyError(f"请在 color_maping 补充细胞类型 {ct!r} 的颜色，再运行 6B.11b")
        colors_all6[ct] = mpl.colors.to_hex(value_all6)
    if not panels_all6:
        print("所选范围内没有满足面积要求的密度值，已导出汇总表，跳过绘图。")
    pages_all6 = [[v] for v in panels_all6] + [panels_all6[i:i+4] for i in range(0, len(panels_all6), 4)
                                               if len(panels_all6[i:i+4]) > 1]
    mid_all6 = band_all6.mid_um.to_numpy(float)
    lo_all6, hi_all6 = float(band_all6.lo_um.iloc[0]), float(band_all6.hi_um.iloc[-1])
    ticks_all6 = np.unique(np.r_[mid_all6, 0.])
    with mpl.rc_context(rc_distance6):
        for page_all6, items_all6 in enumerate(pages_all6):
            combined_all6 = len(items_all6) > 1
            cols_all6 = 2 if combined_all6 else 1
            rows_all6 = (len(items_all6) + cols_all6 - 1) // cols_all6
            width_all6 = 180 if combined_all6 else 88      # 微调单图与拼版宽度，单位 mm
            row_h6 = 64.0                                # 微调每行高度，单位 mm
            height_all6 = rows_all6 * row_h6 + 3 * simulated6
            pw_all6 = width_all6 / cols_all6
            fig = plt.figure(figsize=(width_all6 / 25.4, height_all6 / 25.4), layout="none")
            parts_all6, details_all6 = [], []
            raster_all6 = sum(int(gsize_all6.get((ct,tech), 0)) for ct,tech in items_all6) > 5000
            for q, (ct, tech) in enumerate(items_all6):
                left = (q % cols_all6) * pw_all6 + 15.5
                ybase = (rows_all6 - 1 - q // cols_all6) * row_h6
                aw = pw_all6 - 18.5
                ax = fig.add_axes([left/width_all6, (ybase+16.5)/height_all6, aw/width_all6, 39/height_all6])
                obs_all6 = raw_all6.loc[raw_all6.celltype.eq(ct) & raw_all6.tech_std.eq(tech)].copy()
                stats_all6 = profiles_overall6.loc[profiles_overall6.celltype.eq(ct)
                    & profiles_overall6.tech_std.eq(tech)].set_index("band_id").reindex(band_all6.band_id)
                n_all6 = stats_all6.n.fillna(0).to_numpy(int)
                med_all6 = stats_all6["median"].where(n_all6 >= 2).to_numpy(float)
                pts_all6 = obs_all6.loc[obs_all6.curve_density.notna()]
                hue_all6 = colors_all6[ct]
                obs_all6["panel"] = "ABCD"[q]
                obs_all6["color"] = hue_all6
                parts_all6.append(obs_all6)
                details_all6.append(dict(tech_std=str(tech), celltype=str(ct), n=n_all6.tolist(),
                                         color=hue_all6, n_distinct=int(pts_all6[id_all6].nunique())))
                # 每个点都是一个有效样本，横轴严格位于带中点。n=1 只画点，n=0 断线。
                ax.axvline(0, color="#676767", ls=(0,(3,2.4)), lw=.35, zorder=0)
                ax.fill_between(mid_all6, stats_all6.q25.to_numpy(float), stats_all6.q75.to_numpy(float),
                                color=hue_all6, alpha=.18, lw=0, zorder=1)
                ax.scatter(pts_all6.mid_um, pts_all6.curve_density, s=6, color=hue_all6, alpha=.44,
                           lw=0, clip_on=False, rasterized=raster_all6, zorder=2)
                ax.plot(mid_all6, med_all6, "o-", lw=1, ms=3.5, color=hue_all6, mec="#303030",
                        mew=.25, solid_capstyle="round", clip_on=False, zorder=3)
                peak_all6 = float(raw_all6.loc[raw_all6.celltype.eq(ct), "curve_density"].max())
                peak_all6 = peak_all6 if peak_all6 > 0 else 1.
                ax.set(xlim=(lo_all6, hi_all6), ylim=(-.035*peak_all6, 1.08*peak_all6),
                       xlabel="Signed distance to nest boundary (µm)", ylabel="Cell density (cells/mm²)")
                ax.yaxis.set_major_locator(MaxNLocator(nbins=4, min_n_ticks=2))
                space_all6 = aw/(hi_all6-lo_all6)
                exact_all6 = (len(mid_all6) <= 10 and np.diff(ticks_all6).min()*space_all6 >= 3.35
                             and (mid_all6[0]-lo_all6)*space_all6 >= 3.0
                             and (hi_all6-mid_all6[-1])*space_all6 >= 2.5)
                if exact_all6:
                    ax.set_xticks(ticks_all6)
                else:
                    ax.xaxis.set_major_locator(MaxNLocator(nbins=7))
                title_y = (ybase+row_h6-1.6)/height_all6
                if combined_all6:
                    fig.text((left-14.5)/width_all6, title_y, "ABCD"[q], va="top", fontsize=8.5, weight="bold")
                fig.text(left/width_all6, title_y, str(ct).replace("_", " "), fontsize=7.5, weight="bold", va="top")
                caption_all6 = {"cosmx":"CosMx","xenium":"Xenium"}.get(str(tech).lower(), str(tech))
                caption_all6 += "  ·  All " + label_all6
                if plot_scope6 != "all_tissue":
                    caption_all6 += "  ·  " + str(plot_scope6)
                fig.text((left+aw)/width_all6, title_y, caption_all6, fontsize=6.5, va="top", ha="right", color="#474747")
                ny = (ybase+3.1)/height_all6
                if exact_all6:
                    fig.text((left-2.5)/width_all6, ny, "n", ha="right", va="center", fontsize=6.5, style="italic")
                    for x, count in zip(mid_all6, n_all6):
                        fig.text((left+aw*(x-lo_all6)/(hi_all6-lo_all6))/width_all6, ny, str(count),
                                 fontsize=6.3, ha="center", va="center", color="#202020" if count else "#808080")
                else:
                    fig.text((left+aw/2)/width_all6, ny, f"n = {n_all6.min()}–{n_all6.max()} {label_all6} per band",
                             va="center", ha="center", fontsize=6.3)
            src_all6 = pd.concat(parts_all6, ignore_index=True)
            src_all6 = src_all6[[k for k in ["panel","tech_std","unit","patient_id","core_uid","core_id","n_cores","group",
                "scope","niche","annotation","celltype","color","band_id","band","lo_um","hi_um","mid_um","n_pixels",
                "area_mm2","n_cells","density_cells_mm2","use_for_curve","curve_density","n","n_units","median","q25","q75"]
                if k in src_all6]]
            tag_all6 = (f"page{page_all6-len(panels_all6)+1:02d}_all" if combined_all6
                        else f"{page_all6+1:02d}_{items_all6[0][1]}_{items_all6[0][0]}")
            name_all6 = stem_all6 + "_" + re.sub(r"[^\w-]+", "_", tag_all6)
            qc_all6 = dict(unit=PROFILE_UNIT6, scope=plot_scope6, annotation=ann6, panels=details_all6,
                group_by_clinical_class=False, rasterized_points=raster_all6, mid_um=mid_all6.tolist(), min_band_area_mm2=float(s6["min_band_area_mm2"]),
                encoding="One dot per eligible unit. Median and IQR across units for n >= 2. No smoothing or gap filling.",
                n_not_used=int((~src_all6.use_for_curve).sum()), n_zero_area=int(src_all6.area_mm2.eq(0).sum()))
            save_distance_figure(fig, name_all6, src_all6, qc_all6,
                combined_all6 or (len(panels_all6) % 4 == 1 and page_all6 == len(panels_all6)-1))

# %% 6B.11c  不分临床组｜多种细胞在同一坐标轴上的绝对密度曲线
# 放在 6B.11b 后、6B.12 前。已有 6B 结果时只需先运行 6B.0、6B.10、6B.10a、6B.11。
# 只改下列参数时直接重跑本格。使用 6B.11 已选的患者/core 层级与组织/Niche 范围。
PLOT_OVERLAY6 = True
OVERLAY_TYPES6 = ["myoCAF", "iCAF"]   # 按图例顺序指定同一注释层级内的类型，可增加，例如 "T_cell"
OVERLAY_POINTS6 = True                # 每个浅色点为一个有效患者或 core，横坐标为真实带中点
OVERLAY_IQR6 = True                   # 阴影为第 25–75 百分位数。曲线较多时可关闭

if MAKE_PLOTS_6B and PLOT_OVERLAY6:
    import re
    from matplotlib.ticker import MaxNLocator

    # dens6 已限定组织范围。类型名单可独立于 6B.11a/b 的 PLOT_TYPES，沿用 6B.11 的注释层级 ann6。
    types_cmp6 = [OVERLAY_TYPES6] if isinstance(OVERLAY_TYPES6, str) else list(OVERLAY_TYPES6)
    types_cmp6 = [str(t).strip() for t in types_cmp6]
    if not types_cmp6 or not all(types_cmp6) or len({t.casefold() for t in types_cmp6}) != len(types_cmp6):
        raise ValueError("OVERLAY_TYPES6 需要非空且不重复的细胞类型")
    available_cmp6 = dens6.loc[dens6.annotation.eq(ann6), "celltype"].drop_duplicates().tolist()
    missing_cmp6 = [t for t in types_cmp6 if t not in available_cmp6]
    if missing_cmp6:
        raise ValueError(f"{ann6} 缺少 {missing_cmp6}。可选 {available_cmp6}。如需换层级，改 PLOT_ANNOTATION 后重跑 6B.11")
    palette_cmp6 = {str(k).strip().casefold(): v for k,v in color_maping.items()}
    if len(palette_cmp6) != len(color_maping):
        raise ValueError("color_maping 中有仅大小写或空白不同的重复键")
    colors_cmp6 = {}
    for ct6 in types_cmp6:
        hue6 = palette_cmp6.get(ct6.casefold())
        if not mpl.colors.is_color_like(hue6):
            raise KeyError(f"请在 color_maping 中补充 {ct6!r} 的颜色")
        colors_cmp6[ct6] = mpl.colors.to_hex(hue6)

    # 只读已经按单位汇总的密度。原表中每个单位、类型、带各有一行，包括真实的零计数。
    id_cmp6 = "patient_id" if PROFILE_UNIT6 == "patient" else "core_uid"
    unit_cmp6 = "patients" if PROFILE_UNIT6 == "patient" else "cores"
    raw_cmp6 = dens6.loc[dens6.main_band & dens6.n_pixels.notna() & dens6.annotation.eq(ann6)
                         & dens6.celltype.isin(types_cmp6)].copy()
    sample_cmp6 = ["tech_std", id_cmp6, "band_id"]
    if (raw_cmp6[id_cmp6].astype("string").fillna("").str.strip().eq("").any()
            or raw_cmp6.duplicated(sample_cmp6 + ["celltype"]).any()):
        raise ValueError("同一平台的每个类型、单位和距离带应只有一个观测，请核对 6B 表")
    align_cmp6 = raw_cmp6.groupby(sample_cmp6, observed=True).agg(
        n_types=("celltype","nunique"), n_pixels=("n_pixels","nunique"),
        n_areas=("area_mm2","nunique"), n_flags=("use_for_curve","nunique"))
    if (align_cmp6.n_types.ne(len(types_cmp6)) | align_cmp6.n_pixels.ne(1)
            | align_cmp6.n_areas.ne(1) | align_cmp6.n_flags.ne(1)).any():
        raise ValueError("所选细胞类型的样本、面积或分带资格不一致，请核对 6B 的密度表")
    raw_cmp6["curve_density"] = raw_cmp6.density_cells_mm2.where(raw_cmp6.use_for_curve)
    if not np.isfinite(raw_cmp6.loc[raw_cmp6.use_for_curve, "curve_density"].to_numpy(float)).all():
        raise ValueError("合格面积下出现缺失或无穷密度，请核对 6B 表")
    raw_cmp6["unit"] = PROFILE_UNIT6
    raw_cmp6["color"] = raw_cmp6.celltype.astype(object).map(colors_cmp6)

    # 和 6B.11b 相同，每位患者在每个带只贡献一次。按平台、类型、带汇总，忽略临床组。
    keys_cmp6 = ["tech_std", "celltype", "band_id"]
    g_cmp6 = raw_cmp6.groupby(keys_cmp6, observed=True, sort=True)["curve_density"]
    profiles_overlay6 = g_cmp6.agg(n_units="size", n="count", median="median")
    profiles_overlay6["q25"] = g_cmp6.quantile(.25)
    profiles_overlay6["q75"] = g_cmp6.quantile(.75)
    profiles_overlay6.loc[profiles_overlay6.n < 2, ["q25","q75"]] = np.nan
    profiles_overlay6 = profiles_overlay6.reset_index()
    raw_cmp6 = raw_cmp6.merge(profiles_overlay6, on=keys_cmp6, how="left", validate="many_to_one")
    bands_cmp6 = s6["bands"].loc[s6["bands"].main_band, ["band_id","band","lo_um","hi_um","mid_um"]].sort_values("band_id")
    profiles_overlay6 = profiles_overlay6.merge(bands_cmp6, on="band_id", how="left", validate="many_to_one")
    profiles_overlay6 = profiles_overlay6.assign(annotation=ann6, unit=PROFILE_UNIT6, scope=plot_scope6,
        run_id=str(s6["run_id"]), simulated=bool(simulated6), min_band_area_mm2=float(s6["min_band_area_mm2"]))
    x_cmp6 = bands_cmp6.mid_um.to_numpy(float)
    xmin6, xmax6 = float(bands_cmp6.lo_um.iloc[0]), float(bands_cmp6.hi_um.iloc[-1])
    # 文件名含范围、注释层级、单位与细胞类型，相同选择可重复覆盖。
    tag_cmp6 = re.sub(r"[^\w-]+", "_", "_".join([str(plot_scope6), str(ann6), PROFILE_UNIT6, *types_cmp6]))
    if len(tag_cmp6) > 105:
        from hashlib import sha256
        tag_cmp6 = tag_cmp6[:88] + "_" + sha256(tag_cmp6.encode()).hexdigest()[:10]
    stem_cmp6 = "Fig6B_01c_" + tag_cmp6
    profiles_overlay6.to_csv(FIG_DISTANCE / (stem_cmp6+"_summary.csv"), index=False, na_rep="NA")
    print("叠加曲线", plot_scope6, ann6, PROFILE_UNIT6, types_cmp6, "输出", FIG_DISTANCE.resolve())
    print(profiles_overlay6[["tech_std","celltype","band","n","median","q25","q75"]].round(2).to_string(index=False,max_rows=36))
    if not raw_cmp6.curve_density.notna().any():
        print("所选范围没有达到面积门槛的主带，已保存汇总表。")

    # 同一平台的一张图共用绝对密度纵轴。区分类型同时使用项目颜色、点形及线型。
    marks_cmp6 = ["o","^","s","D","v","P","X"]
    lines_cmp6 = ["-", (0,(3,1.4)), (0,(1,1.2)), (0,(4,1.3,1,1.3))]
    with mpl.rc_context(rc_distance6):
        for tech6, sub_cmp6 in raw_cmp6.groupby("tech_std", observed=True, sort=True):
            if not sub_cmp6.curve_density.notna().any():
                print(tech6, "没有达到面积门槛的主带，跳过该平台")
                continue
            # 微调入口。单栏 88 mm，细胞类型多或名称较长时自动加宽。图例与图体分开。
            wide_cmp6 = len(types_cmp6) > 4 or max(map(len, types_cmp6)) > 16
            w_cmp6 = 180 if wide_cmp6 else 88
            ncol_cmp6 = min(len(types_cmp6), max(1, int((w_cmp6-8)/(10+1.25*max(map(len,types_cmp6))))))
            rows_cmp6 = (len(types_cmp6)+ncol_cmp6-1)//ncol_cmp6
            ncol_cmp6 = (len(types_cmp6)+rows_cmp6-1)//rows_cmp6
            h_cmp6 = 62 + 4.2 * rows_cmp6 + 3 * simulated6
            left_cmp6, bottom_cmp6 = 15.5, 15.5
            aw_cmp6 = w_cmp6-left_cmp6-3.5
            fig = plt.figure(figsize=(w_cmp6/25.4,h_cmp6/25.4), layout="none")
            ax = fig.add_axes([left_cmp6/w_cmp6, bottom_cmp6/h_cmp6, aw_cmp6/w_cmp6, 39/h_cmp6])
            ax.axvline(0, color="#656565", lw=.35, ls=(0,(3,2.4)), zorder=0)
            handles_cmp6, details_cmp6 = [], []
            raster_cmp6 = int(sub_cmp6.curve_density.count()) > 5000
            for j6, ct6 in enumerate(types_cmp6):
                d6c = sub_cmp6.loc[sub_cmp6.celltype.eq(ct6)]
                st6c = d6c.drop_duplicates("band_id").set_index("band_id").reindex(bands_cmp6.band_id)
                n6c = st6c.n.fillna(0).to_numpy(int)
                med6c = st6c["median"].where(n6c >= 2).to_numpy(float)
                c6c, mk6c, ls6c = colors_cmp6[ct6], marks_cmp6[j6 % len(marks_cmp6)], lines_cmp6[j6 % len(lines_cmp6)]
                if OVERLAY_IQR6:
                    q1_6c, q3_6c = st6c.q25.to_numpy(float), st6c.q75.to_numpy(float)
                    ax.fill_between(x_cmp6, q1_6c, q3_6c, color=c6c, alpha=.13, lw=0, zorder=1)
                    # 孤立的有效带无法形成阴影，改用竖线表示同一 IQR。
                    ok6c = n6c >= 2
                    isolated6c = ok6c & ~np.r_[False,ok6c[:-1]] & ~np.r_[ok6c[1:],False]
                    if isolated6c.any():
                        ax.vlines(x_cmp6[isolated6c], q1_6c[isolated6c], q3_6c[isolated6c],
                                  color=c6c, lw=.8, alpha=.65, zorder=1)
                # n=1 始终显示单个真实点。n=0 断线，不跨缺失带插补。
                pts6c = d6c.loc[d6c.curve_density.notna() & (bool(OVERLAY_POINTS6) | d6c.n.eq(1))]
                ax.scatter(pts6c.mid_um, pts6c.curve_density, s=6.5, marker=mk6c, color=c6c,
                           alpha=.34, lw=0, clip_on=False, rasterized=raster_cmp6, zorder=2)
                line6c, = ax.plot(x_cmp6, med6c, color=c6c, marker=mk6c, ls=ls6c, lw=1.05, ms=3.7,
                                 mec="#242424", mew=.25, clip_on=False, label=ct6, zorder=3)
                handles_cmp6.append(line6c)
                details_cmp6.append(dict(celltype=ct6, color=c6c, marker=mk6c, linestyle=ls6c,
                    n=n6c.tolist(), n_distinct=int(d6c.loc[d6c.curve_density.notna(),id_cmp6].nunique())))
            fig.legend(handles=handles_cmp6, loc="lower center", bbox_to_anchor=(.5,55.5/h_cmp6),
                       ncol=ncol_cmp6, borderaxespad=0, borderpad=0, columnspacing=1.5, handlelength=2.2,
                       handletextpad=.5, fontsize=6.5)
            platform6c = {"xenium":"Xenium", "cosmx":"CosMx"}.get(str(tech6).lower(), str(tech6))
            scope6c = "" if plot_scope6 == "all_tissue" else "  ·  " + str(plot_scope6)
            fig.text(.5,(h_cmp6-1.1-3*simulated6)/h_cmp6, platform6c+"  ·  All "+unit_cmp6+scope6c,
                     fontsize=6.5, color="#474747", va="top", ha="center")
            peak6c = float(sub_cmp6.curve_density.max()) or 1.
            ax.set(xlim=(xmin6,xmax6), ylim=(-.035*peak6c,1.07*peak6c),
                   xlabel="Signed distance to nest boundary (µm)", ylabel="Cell density (cells/mm²)")
            ax.yaxis.set_major_locator(MaxNLocator(nbins=4,min_n_ticks=2))
            ticks6c = np.unique(np.r_[x_cmp6,0.])
            dx6c = aw_cmp6/(xmax6-xmin6)
            exact6c = (len(x_cmp6) <= 10 and (len(ticks6c) == 1 or np.diff(ticks6c).min()*dx6c >= 3.35)
                        and min(x_cmp6[0]-xmin6,xmax6-x_cmp6[-1])*dx6c >= 3)
            # 所有类型先核对单位、面积及有效性，故可共用一行逐带 n。
            if exact6c:
                ax.set_xticks(ticks6c)
                fig.text((left_cmp6-2.5)/w_cmp6,3.2/h_cmp6,"n",fontsize=6.5,style="italic",ha="right",va="center")
                for mid6c, nv6c in zip(x_cmp6,n6c):
                    fig.text((left_cmp6+(mid6c-xmin6)*dx6c)/w_cmp6,3.2/h_cmp6,str(nv6c),
                             fontsize=6.3,ha="center",va="center")
            else:
                ax.xaxis.set_major_locator(MaxNLocator(nbins=7))
                n_label6c = str(n6c.min()) if n6c.min() == n6c.max() else f"{n6c.min()}–{n6c.max()}"
                fig.text(.5,3.2/h_cmp6,f"n = {n_label6c} {unit_cmp6} per band",
                         fontsize=6.3,ha="center",va="center")
            src6c = sub_cmp6[[k for k in ["tech_std","unit","patient_id","core_uid","n_cores","group","scope","niche",
                "annotation","celltype","color","band_id","band","lo_um","hi_um","mid_um","n_pixels","area_mm2",
                "n_cells","density_cells_mm2","use_for_curve","curve_density","n","n_units","median","q25","q75"]
                if k in sub_cmp6]].copy()
            src6c["point_shown"] = src6c.curve_density.notna() & (bool(OVERLAY_POINTS6) | src6c.n.eq(1))
            src6c["line_shown"] = src6c.n.ge(2)
            qc6c = dict(unit=PROFILE_UNIT6, scope=plot_scope6, annotation=ann6, tech_std=str(tech6),
                group_by_clinical_class=False, celltypes=details_cmp6, mid_um=x_cmp6.tolist(),
                min_band_area_mm2=float(s6["min_band_area_mm2"]), show_iqr=bool(OVERLAY_IQR6),
                show_points=bool(OVERLAY_POINTS6), rasterized_points=raster_cmp6, n_not_used=int((~src6c.use_for_curve).sum()),
                encoding="Shared axes. One density per unit and band. Median and optional IQR for n >= 2. No smoothing.")
            save_distance_figure(fig, stem_cmp6+"_"+re.sub(r"[^\w-]+","_",str(tech6)), src6c, qc6c, True)

# %% 6B.12  准备空间图｜读取指定分区的像素、质心、癌巢轮廓及已保存分带
if MAKE_PLOTS_6B:
    from matplotlib.collections import LineCollection
    from matplotlib.patches import Patch

    distance6 = s6
    parts6 = regions6["partition_qc"]
    dqc6 = distance6["partition_qc"]
    ok6 = dqc6.loc[dqc6["distance_status"].eq("ok"), "partition_id"]
    parts6 = parts6.loc[parts6["status"].eq("ok") & parts6["n_nest_pixels"].gt(0) & parts6["partition_id"].isin(ok6)]
    if SHOW_PART6 is None:
        SHOW_PART6 = str(parts6.nlargest(1, "n_nest_pixels").iloc[0].partition_id) if len(parts6) else None
    if SHOW_PART6 is None:
        print("本轮没有可测距分区，跳过空间图。")
    else:
        if SHOW_PART6 not in parts6.partition_id.values or not np.isfinite(LIMIT6) or LIMIT6 <= 0:
            raise ValueError("请选择含癌巢的有效分区，并设置有限正数 LIMIT6")
        if in_memory6:
            m4_in6, m5_in6, m6_in6 = [layer["maps_npz"][SHOW_PART6] for layer in (grid6, regions6, distance6)]
            obs6, all_xy6 = adata_sp.obs, adata_sp.obsm["spatial_um"]
        else:
            # 仅读取指定分区的三张地图和必要的细胞字段。
            with h5py.File(view_file6b, "r") as hf6:
                if _read6b(hf6["uns/spatial_distance/run_id"]) != s6["run_id"]:
                    raise ValueError("计算版本已更换，请重新运行 6B.10")
                m4_in6, m5_in6, m6_in6 = [_read6b(hf6[f"uns/{key}/maps_npz/{SHOW_PART6}"])
                                          for key in ("spatial_grid", "spatial_regions", "spatial_distance")]
                osrc6 = hf6["obs"]
                obs6 = pd.DataFrame({key: _read6b(osrc6[key]) for key in
                    ["sa_partition", "sa_in_tissue", "sa_ix", "sa_iy", "tumor_signed_boundary_um",
                     "tumor_boundary_band", "sa_in_distance_scope"]}, index=_read6b(osrc6[osrc6.attrs["_index"]]))
                all_xy6 = _read6b(hf6["obsm/spatial_um"])
        print(parts6.loc[parts6.partition_id.eq(SHOW_PART6),
            ["partition_id", "tech_std", "core_id", "partition", "n_nests", "n_nest_pixels"]].to_string(index=False))
        if distance6["grid_id"] != grid6["grid_id"] or distance6["region_run_id"] != regions6["run_id"]:
            raise ValueError("距离结果与当前网格或区域版本不符")
        with np.load(BytesIO(m4_in6.tobytes()), allow_pickle=False) as m:
            if (m["grid_id"].item() != grid6["grid_id"] or m["partition_id"].item() != SHOW_PART6
                    or m["run_id"].item() != grid6["run_id"]):
                raise ValueError("第四部分分区或网格版本不符")
            origin6, g6, tissue6 = m["origin_xy_um"], float(m["grid_um"].item()), m["tissue"].astype(bool)
        with np.load(BytesIO(m5_in6.tobytes()), allow_pickle=False) as m:
            if (m["grid_id"].item() != grid6["grid_id"] or m["partition_id"].item() != SHOW_PART6
                    or m["run_id"].item() != regions6["run_id"]):
                raise ValueError("第五部分分区、网格或区域版本不符")
            comp6 = m["compartment"]
        with np.load(BytesIO(m6_in6.tobytes()), allow_pickle=False) as m:
            if m["partition_id"].item() != SHOW_PART6 or any(m[k].item() != distance6[k] for k in ("grid_id", "region_run_id", "run_id")):
                raise ValueError("第六部分分区或距离版本不符")
            dmap6, bmap6, in_scope6 = m["signed_um"], m["band_id"], m["in_scope"]
            blabels6 = m["band_labels"].astype(str)
            if (m["signed_run_id"].item() != plot_signed6 or not np.array_equal(m["edges_um"], s6["band_edges_um"])
                    or not np.array_equal(blabels6, s6["bands"].sort_values("band_id").band.astype(str).to_numpy())
                    or bmap6.shape != tissue6.shape or not np.array_equal(bmap6 >= 0, np.isfinite(dmap6))
                    or np.any(bmap6 >= len(blabels6))):
                raise ValueError("分区的分带图与 6B 版本或距离矩阵不一致")
        if (not np.array_equal(tissue6, comp6 > 0) or dmap6.shape != tissue6.shape
                or np.any(np.isfinite(dmap6[~tissue6])) or not (dmap6[comp6 == 1] < 0).all()
                or not (dmap6[comp6 == 2] > 0).all()):
            raise ValueError("地图形状、组织掩膜或癌巢内外符号不一致")
        selected6 = obs6["sa_partition"].eq(SHOW_PART6)
        if int(selected6.sum()) != int(parts6.loc[parts6.partition_id.eq(SHOW_PART6), "n_input"].iloc[0]):
            raise ValueError("该分区细胞数已改变，请使用未筛选的 adata_sp")
        selected6 &= obs6["sa_in_tissue"]
        xy6 = np.asarray(all_xy6)[selected6.to_numpy()]
        dcell6 = obs6.loc[selected6, "tumor_signed_boundary_um"].to_numpy(dtype=float, na_value=np.nan)
        ij6 = (obs6.loc[selected6, "sa_iy"].to_numpy(dtype=int), obs6.loc[selected6, "sa_ix"].to_numpy(dtype=int))
        if (not tissue6[ij6].all() or not np.allclose(dcell6, dmap6[ij6], rtol=1e-6, atol=1e-8, equal_nan=True)):
            raise ValueError("细胞距离与其第四部分归属像素的距离不符，请核对 adata_sp 版本及行顺序")
        if (not np.array_equal(np.floor((xy6 - origin6) / g6), np.column_stack([ij6[1], ij6[0]]))
                or not np.array_equal(obs6.loc[selected6, "sa_in_distance_scope"].to_numpy(), in_scope6[ij6])
                or not np.array_equal(obs6.loc[selected6, "tumor_boundary_band"].astype(str).to_numpy(),
                                      blabels6[bmap6[ij6]])):
            raise ValueError("细胞坐标、统计范围或分带与像素地图不一致")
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
        for src_layer6, loc6 in ((src_px6, (iy6, ix6)), (src_cell6, ij6)):
            src_layer6["band_id"] = bmap6[loc6]
            src_layer6["band"] = pd.Categorical.from_codes(bmap6[loc6], categories=blabels6, ordered=True)
            src_layer6["in_scope"] = in_scope6[loc6]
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
        # 单个散点面积根据细胞数调节，避免跨过 5000 个细胞时点大小突变。
        auto_size6 = np.clip(20000 / max(1, len(xy6)), .6, 4.)
        size6 = float(auto_size6 if POINT_SIZE6 is None else POINT_SIZE6)
        if not (np.isfinite(size6) and size6 > 0):
            raise ValueError("POINT_SIZE6 应为有限正数或 None")
        scale6 = 100 if nx6 * g6 >= 300 else (25 if nx6 * g6 >= 75 else 0.2 * nx6 * g6)
        items6 = [Line2D([], [], color="#252525", lw=.45, label="Nest outline")]
        if FADE_FAR6:
            items6.append(Patch(facecolor=far6, label=f"|d| > {LIMIT6:g} µm"))


# %% 6B.12a  连续有符号距离图｜像素、细胞质心与拼版。蓝负、白零、红正
if MAKE_PLOTS_6B and SHOW_PART6 is not None:
    with mpl.rc_context(rc_distance6):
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
                       point_size_pt2=size6 if 1 in panels6 else None, raster_map=0 in panels6, rasterized_cells=bool(1 in panels6 and len(xy6) > 5000))
            save_distance_figure(fig, stem6, src6, qc6, paired6)


# %% 6B.12b  离散距离带空间分布｜沿用 6B.4 的 band_id，按实际区间显示两端尾带
if MAKE_PLOTS_6B and SHOW_PART6 is not None:
    # 有符号距离属于数值变量。以 0 为白色中心，主带按真实中点采样，两个尾带用最深两端。
    # 空间图显示整个分区，in_scope 列保留本轮主表使用的像素。黑线为原始癌巢边界。
    band_tab6 = s6["bands"].sort_values("band_id").reset_index(drop=True)
    nband6 = len(band_tab6)
    band_limit6 = float(np.abs(np.asarray(s6["band_edges_um"])).max())
    samples6 = np.r_[-band_limit6, band_tab6.mid_um.iloc[1:-1].to_numpy(float), band_limit6] / band_limit6
    band_colors6 = base6(.5 + .5 * np.sign(samples6) * np.sqrt(np.abs(samples6)))
    band_cmap6 = mpl.colors.ListedColormap(band_colors6)
    band_cmap6.set_bad("white")
    band_norm6 = mpl.colors.BoundaryNorm(np.arange(nband6 + 1) - .5, nband6)
    with mpl.rc_context(rc_distance6):
        width6 = 88
        mh6 = min(83 * ny6 / nx6, 88)
        height6 = mh6 + (28 if simulated6 else 25)
        fig = plt.figure(figsize=(width6 / 25.4, height6 / 25.4), layout="none")
        ax = fig.add_axes([2.5 / width6, 19 / height6, 83 / width6, mh6 / height6])
        ax.imshow(np.ma.masked_less(bmap6, 0), origin="lower", extent=extent6,
                  interpolation="none", cmap=band_cmap6, norm=band_norm6)
        ax.add_collection(LineCollection(outline6, colors="#252525", linewidths=.35, rasterized=len(outline6) > 5000))
        ax.set(xlim=extent6[:2], ylim=extent6[2:], aspect="equal")
        ax.set_axis_off()
        ax.set_title("Distance bands", pad=2)
        ax.plot([.01, .01 + scale6 / (nx6 * g6)], [-2.5 / mh6] * 2, transform=ax.transAxes,
                color="black", lw=1, solid_capstyle="butt", clip_on=False)
        ax.text(.025 + scale6 / (nx6 * g6), -2.5 / mh6, f"{scale6:g} µm", transform=ax.transAxes,
                va="center", fontsize=6.5)
        fig.legend(handles=items6[:1], loc="center right", bbox_to_anchor=(.965, 16.5 / height6),
                   handlelength=1.1, handletextpad=.45, borderaxespad=0)
        # 色块等宽，每条刻度是两个分带之间的端点。首末色块对应两端开区间。
        cax = fig.add_axes([6 / width6, 6 / height6, 76 / width6, 2.8 / height6])
        label_edges6 = np.asarray(s6["band_edges_um"], dtype=float)
        edge_i6 = np.arange(len(label_edges6))
        # 优先两端及 0，细分带避免长标签重叠。
        tick_i6 = [0, len(label_edges6) - 1]
        for i6 in [int(np.searchsorted(label_edges6, 0)), *edge_i6.tolist()]:
            if all(abs(i6 - j6) * 76 / nband6 >= 6.5 for j6 in tick_i6):  # 当前色条可显示全部 10 个切点
                tick_i6.append(i6)
        tick_i6.sort()
        cb = fig.colorbar(mpl.cm.ScalarMappable(norm=band_norm6, cmap=band_cmap6), cax=cax,
                          orientation="horizontal", ticks=np.asarray(tick_i6) + .5)
        cb.ax.set_xticklabels([f"{label_edges6[i]:g}".replace("-", "−") for i in tick_i6])
        cb.outline.set_linewidth(.35)
        cb.solids.set_rasterized(nband6 > 256)
        cb.solids.set_edgecolor("face")
        cb.solids.set_linewidth(.15)
        cb.ax.set_title("Band boundaries (µm)", pad=2)
        src6 = pd.concat([src_px6, src_edge6], ignore_index=True)
        src6["partition_id"], src6["grid_um"] = SHOW_PART6, g6
        src6["x0_um"], src6["y0_um"], src6["nx"], src6["ny"] = x06, y06, nx6, ny6
        src6["scale_bar_um"] = scale6
        color_hex6 = [mpl.colors.to_hex(c) for c in band_colors6]
        src6["band_color"] = src6.band_id.map(dict(enumerate(color_hex6)))
        qc6 = dict(partition_id=SHOW_PART6, n_tissue_pixels=len(iy6), n_tissue_cells=len(xy6),
                   band_labels=band_tab6.band.tolist(), band_colors=color_hex6, edges_um=label_edges6.tolist(),
                   pixels_per_band=np.bincount(bmap6[bmap6 >= 0], minlength=nband6).tolist(),
                   cells_per_band=np.bincount(bmap6[ij6][bmap6[ij6] >= 0], minlength=nband6).tolist(),
                   pixel_area_mm2=g6**2 / 1e6, n_missing_pixels=int(np.isnan(dmap6[tissue6]).sum()),
                   scale_bar_um=float(scale6), raster_map=True, scope="Full partition including both tails")
        save_distance_figure(fig, "Fig6B_03_" + SHOW_PART6 + "_bands", src6, qc6, True)


# %% 6B.13  独立快速查表｜只需 6B.0 与本段，读取指定表格和参数，不重算、不改文件
import json
import h5py
try:
    from anndata.io import read_elem as _read6b
except ImportError:
    from anndata.experimental import read_elem as _read6b

view_file6b = MAIN_H5AD
if VIEW_H5AD_6B is not None:
    view_file6b = Path(VIEW_H5AD_6B).expanduser()
elif (OUT_M6 / "latest_6B.txt").is_file():
    subdir6b = (OUT_M6 / "latest_6B.txt").read_text(encoding="utf-8").strip()
    history6b = OUT_M6 / subdir6b / "tumor_spatial_distance.h5ad"
    if history6b.is_file():
        view_file6b = history6b
if not view_file6b.is_file():
    raise FileNotFoundError(f"未找到 {view_file6b}。请核对 6B.0 的 VIEW_H5AD_6B 或先计算")
view_tables6b = {}
with h5py.File(view_file6b, "r") as hf6b:
    if "uns/spatial_distance" not in hf6b:
        raise ValueError("文件没有 6B 分带表，请核对 VIEW_H5AD_6B 或先完成 6B.0–6B.9")
    layer6b = hf6b["uns/spatial_distance"]
    view_params6b = json.loads(_read6b(layer6b["manifest_json"]))
    if (_read6b(layer6b["stage"]) != "6B" or view_params6b["run_id"] != _read6b(layer6b["run_id"])
            or any(view_params6b[k] != _read6b(layer6b[k]) or view_params6b[k] != _read6b(hf6b["uns/" + path])
                   for k, path in [
                       ("grid_id", "spatial_grid/grid_id"), ("niche_run_id", "spatial_grid/run_id"),
                       ("segmentation_id", "spatial_segmentation/run_id"), ("region_run_id", "spatial_regions/run_id"),
                       ("signed_run_id", "spatial_signed_distance/run_id")])):
        raise ValueError("存档中的网格、分割、Niche、距离或分带版本不一致")
    available6b = [k for k in layer6b if layer6b[k].attrs.get("encoding-type") == "dataframe"]
    requested6b = [VIEW_TABLES6B] if isinstance(VIEW_TABLES6B, str) else list(VIEW_TABLES6B)
    if not set(requested6b).issubset(available6b):
        raise KeyError(f"请在 6B.0 选择有效表名。可用表为 {available6b}")
    for name6b in requested6b:
        view_tables6b[name6b] = _read6b(layer6b[name6b]).reset_index(drop=True)
print("读取存档", view_file6b.resolve(), "（模拟数据）" if view_params6b.get("simulated", False) else "")
print("主输入", view_params6b.get("input_6b", "旧版未记录"), "距离输入", view_params6b.get("signed_input_6b", "旧版未记录"))
print("6A 距离编号", view_params6b["signed_run_id"], "6B 分带编号", view_params6b["run_id"])
print("主表范围", view_params6b["scope"], "端点 µm", view_params6b["band_edges_um"],
      "最小绘图面积 mm²", view_params6b["min_band_area_mm2"], "默认单位", view_params6b["profile_unit"])
print("可测距细胞", view_params6b["n_defined_cells"], "/", view_params6b["n_obs"], "所选范围内", view_params6b["n_in_scope"])
print("可选表", available6b)
for name6b, table6b in view_tables6b.items():
    print(f"\n{name6b}  共 {len(table6b)} 行")
    print(table6b.head(VIEW_ROWS_6B).to_string(index=False))
# 完整结果示例。下面几行需要先把相应表名列入 VIEW_TABLES6B。
# t6b = view_tables6b["patient_density"]
# t6b.loc[t6b.annotation.eq("celltype") & t6b.celltype.eq("T_cell") & t6b.main_band,
#         ["tech_std", "patient_id", "group", "band", "n_cells", "area_mm2", "density_cells_mm2", "use_for_curve"]]
# 从该轮历史继续后续分析可另行运行下两行。
# import anndata as ad
# adata_sp = ad.read_h5ad(view_file6b)
