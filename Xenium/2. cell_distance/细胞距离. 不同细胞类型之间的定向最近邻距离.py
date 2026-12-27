# %% 7A.0  细胞类型之间的定向最近邻及 K 近邻平均距离｜输入、输出、参数、分析内容与出图清单
# ────────────────────────────────────────────────────────────────────────
# 完整计算并保存     依次运行 7A.0–7A.7。接着运行 7A.8–7A.12 提取配对和绘图，含带字母的代码段。
# 只看某对细胞      运行 7A.0、7A.8、7A.8a。只重画图运行 7A.0、7A.8、7A.9–7A.12（含 7A.9a）。
# 只查统计表        只需 7A.0 和 7A.13。可从任一轮历史存档查看参数和结果。
# 下一步            完成 7A.7 后可直接进入 7B。7B、7C 独立于通用邻居矩阵。第八部分始终读取 K1。
# 修改注释或目标    在本段调整后从头运行 7A。完成后按需重新执行第八、九部分。
# 依赖              anndata、numpy、pandas、scipy、matplotlib、h5py。用 6B 的 Python 环境即可。
# ────────────────────────────────────────────────────────────────────────
from pathlib import Path

# ① 输入。保持完整的细胞集合。只想分析少数类型时，用下方名单指定，勿先切片 adata_sp。
OUT = Path(globals().get("OUT", ".")).expanduser()  # 也可直接指定项目根目录，例如 Path(r"D:/Xenium")
MAIN_H5AD = OUT / "adata_sp.h5ad"
INPUT_H5AD = None             # None 优先使用内存 adata_sp，重启后读 MAIN_H5AD。强制读盘时填 MAIN_H5AD

# ② 输出。每轮计算均写独立历史目录，再同步通用文件。不额外创建带编号的根目录 H5AD。
OUT_M7 = OUT / "06_Directed_NN"
UPDATE_MAIN_7A = True          # False 只保存本轮历史并更新内存，根目录 H5AD 保持原样
EXPORT_WIDE7 = True           # 导出中心细胞宽表及内存 nearest。大样本可关闭，所有 obsm 矩阵始终保留
EXPORT_LINKS7 = True          # 7A.8a 导出一个方向的细胞 ID、坐标、距离及两端的空间注释
LINK_PAIR7 = None             # 可填 ("myoCAF", "T_cell")。None 自动选有匹配的方向，优先 CAF → T
# 每轮 nn_<编号>/ 下有 tumor_spatial_nn.h5ad、8 张基础表及每个额外 K 的 5 张表、manifest.json，及可选宽表、links/ 和图件。
# latest_7A.txt 只记录本轮目录名。后续小节覆盖通用文件后，仍可独立查询和重画 7A。

# ③ 计算参数。本节按同一列中的真实标签计算所有指定的中心 × 目标组合。
CELLTYPE_KEY7 = "celltype"    # 也可选 "cellanno_l2"。若 CAF 亚型和 T 大类分属两列，跨层级方向留给 8.2
CENTER_TYPES = None           # None 为全部具名中心。示例 ["myoCAF", "iCAF", "T_cell"]
TARGET_TYPES = None           # None 为全部具名目标。若只填 ["T_cell"]，只计算到 T_cell 的方向
K_VALUES7A = (1, 3)           # 默认 K1 与 K3，也可设 (1,) 或 (1, 3, 5)。始终保留 K1 给第八、九部分
QUERY_BATCH7A = 50000         # 只控制临时查询矩阵的批量大小，不改变距离
DISTANCE_RADIUS = 80.0        # µm，仅计算有效匹配中距离 ≤ 此值的百分比，搜索本身没有上限
NN_UNIT = None                # 自动优先 "patient"。完全无患者编号时以 "core" 作描述。两个层级始终单独统计
# 同一独立分区的全部有效组织参与搜索，包括无癌巢、无边界距离和位于两端尾带的细胞。
# K > 1 计算前 K 个不同目标的欧氏距离算术平均。目标不足 K 个时该次均值记缺失，保留可用的 K1。
# K1 是最短距离。K3 均值描述三个最近邻到中心的平均距离。
# A → B 表示每个 A 到最近 B 的质心欧氏距离。按细胞 ID 排除自身，保留不同 ID 同坐标的真实零距离。
# 缺失或 UNKNOWN 不作为中心或目标。无合格邻居记 NaN，目标行号为 -1，不能用它直接索引 obs。
# 不跨分区检索。按患者汇总时只合并已测得的距离，先算患者内中位数，再按平台和分组等权汇总。
# 组织边缘、靶细胞密度及分区大小均可影响观测距离。短距离本身不足以证明细胞互作。

# ④ 绘图参数。分类颜色只从 color_maping 取得，重启后可从存档恢复。
MAKE_PLOTS_7A = True
SHOW_PLOTS = globals().get("SHOW_PLOTS", True)     # False 仍导出文件，只关闭交互显示
FONT_FILES = globals().get("FONT_FILES", ())       # 可传入本机 Arial 常规、粗体文件路径列表
FIGURE_DIR_7A = None           # 默认随计算归档，独立重绘写入 redraw_7A_<编号>。也可指定输出父目录
SIMULATED7 = False            # 人工数据可设 True。附带示例会自动标记
PLOT_K7A = 1                 # 热图和分组散点用哪个 K。空间连线和指定方向细胞 ID 始终使用 K1
PLOT_UNIT7 = None             # 默认沿用已保存的 NN_UNIT，可换成 "patient" 或 "core"
GROUP_ORDER = ["AC", "NEC", "Stemness"]
DISPLAY_NAMES7 = {}           # 仅缩短图中长标签，如 {"T_cell": "T cell"}。原表中的类别名与配色键不变

# Fig7A_01　定向距离热图。行是中心，列是目标。色阶上限仅改变显示，不修改原始距离。
HEAT_CENTERS7 = None          # 默认全部已计算的中心，可改为 ["myoCAF", "iCAF"]
HEAT_TARGETS7 = None          # 默认全部已计算的目标，可改为 ["T_cell", "Epithelial"]
HEAT_MAX7 = None              # µm，自动按平台中位数的最大值向上取整。灰格表示缺失
# Fig7A_02　分组散点图。只改变展示顺序和方向。精确 n 标在右侧，点代表患者或 core。
FOCUS_PAIRS7 = None           # 例 [("myoCAF", "T_cell"), ("iCAF", "T_cell"), ("T_cell", "myoCAF")]
# Fig7A_03　同一空间视野的配对连线图。单向计算只展示该方向，反向已有结果时同时输出对照拼版。
MAP_PAIR7 = None              # 例 ("myoCAF", "T_cell")，默认优先选择 CAF → T 的有效异型配对
SHOW_PART7 = None             # 例 "P000001"。默认优先双向匹配较多的分区
MAP_ZOOM7 = None              # 可填 (中心 x, 中心 y, 正方形边长)，单位 µm。只放大既有配对，建议同时指定 SHOW_PART7
MAX_LINKS7 = 24               # 每个方向最多显示的非零距离连线数。所有有效匹配均用于统计
MAP_POINT_SCALE7 = None       # None 随细胞数自动调整，或指定正值作为点面积的乘数

# ⑤ 独立查表和重绘。计算新一轮请保持 VIEW_H5AD_7A = None。
VIEW_H5AD_7A = None            # 可指定某轮已完成7A 的历史文件，默认先找 latest_7A.txt，再找通用文件
VIEW_TABLES7A = ("patient_qc", "patient_pairs", "group_pairs")
VIEW_ROWS_7A = 6

# ── 分析清单与数据位置 ──────────────────────────────────────────────────
# 7A.1–2    核对 4B–6B 版本、物理坐标、组织与细胞标签，确定哪些中心和目标参与。
# 7A.3–4    每分区、每目标各建一次 KD 树。计算精确 1-NN 与可选 K 近邻均值，并检查并列、同坐标、自身及跨区误配。
# 7A.5–6    分区、core、患者的方向表与质控表，平台及分组汇总。保留计数、匹配率、距离和目标密度。
# 7A.7      保存本轮 H5AD、CSV 与参数。成功后更新根目录和内存，清理旧版衍生的第八、九部分结果。
# 7A.8–7A.8a   恢复已存结果并按需导出一个方向的细胞配对。7A.13 独立查表，无需加载表达矩阵。
# obs      sa_nn_type、sa_nn_center、sa_nn_target
# obsm     nearest_um、nearest_target_row。行对齐 obs，列顺序由 uns["spatial_nn"]["target_types"] 决定。
# uns      spatial_nn 保留 cell_ids、注释、版本、partition/core/patient_qc 及五张 K1 *_pairs 表。
# K3 例    obsm["nearest_k3_mean_um"] 和 uns["spatial_nn"]["patient_pairs_k3"]。更高 K 同理。
#          每层各方向重新计算有效匹配数、K 均值的分位数与阈值内比例。7A 保留原 7 的患者内合并细胞口径。
#          7C 的上皮专项组间比较按上传原稿先汇总 core，再按患者等权汇总合格 core。
# 本节不按 Niche、癌巢、间质或距离带限制目标。第八部分基于这些结果继续分层，第九部分进行患者建模。
#
# ── 出图清单。每张同名导出可编辑 PDF、600 dpi PNG、Source Data CSV 及 .qc.json ──
# 7A.9–7A.9a   恢复字体、项目色表和绘图环境，准备共用导出及版式检查。
# 7A.10     Fig7A_01  各平台定向距离热图。单平台单图，多个平台另出对照拼版。
# 7A.11     Fig7A_02  重点方向的患者或 core 散点、组中位数及四分位区间。描述性展示，不做推断检验。
# 7A.12     Fig7A_03  同一分区的正向、反向配对及拼版。连线只用于核查，不改变统计结果。
print("主输入", INPUT_H5AD if INPUT_H5AD is not None else
      ("内存 adata_sp" if globals().get("adata_sp") is not None else MAIN_H5AD.resolve()))
print("历史目录", OUT_M7.resolve(), "通用文件", MAIN_H5AD.resolve(), "7A.7 保存后更新" if UPDATE_MAIN_7A else "保持原样")
print("注释", CELLTYPE_KEY7, "中心", CENTER_TYPES if CENTER_TYPES is not None else "全部具名类型",
      "目标", TARGET_TYPES if TARGET_TYPES is not None else "全部具名类型", "补充比例半径 µm", DISTANCE_RADIUS)
print("计算 K", K_VALUES7A, "始终保留 K1")
print("分析内容    分区内有向最近邻 → 匹配核验 → 分区、core、患者汇总 → 平台和分组描述")
print("出图清单    Fig7A_01 距离热图    Fig7A_02 方向散点图    Fig7A_03 空间配对图" if MAKE_PLOTS_7A else "本次跳过绘图")


# %% 7A.1  接续第六部分的完整 adata_sp，检查物理坐标、网格与分区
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
from scipy.spatial import cKDTree

from copy import copy as _copy7
from hashlib import sha256
import h5py
import shutil
from matplotlib.colors import is_color_like, to_hex
try:
    from anndata.io import read_elem as _read7
except ImportError:
    from anndata.experimental import read_elem as _read7

# 只在 7A.7 完成写盘和校验后更新内存。已运行过第七至九部分的完整对象也可重算。
input_path7 = None
if INPUT_H5AD is None and globals().get("adata_sp") is not None:
    source7 = adata_sp
else:
    input_path7 = MAIN_H5AD if INPUT_H5AD is None else Path(INPUT_H5AD).expanduser()
    if not input_path7.is_file():
        raise FileNotFoundError(f"未找到 {input_path7}，请核对 7A.0 的 OUT 和 INPUT_H5AD")
    print("读取完整对象", input_path7.resolve())
    source7 = ad.read_h5ad(input_path7)
if source7.is_view or source7.isbacked:
    raise ValueError("请从 7A.0 读取未筛选、未以 backed 模式打开的完整对象")
obs, N = source7.obs, source7.n_obs
sg4, sg5, sg6 = [source7.uns.get(k, {}) for k in ("spatial_grid", "spatial_regions", "spatial_distance")]
seg7 = source7.uns.get("spatial_segmentation", {})
signed7 = source7.uns.get("spatial_signed_distance", {})
if [s.get("stage") for s in (sg4, seg7, sg5, signed7, sg6)] != ["4B", "5A", "5B", "6A", "6B"]:
    raise ValueError("需要完整的 6B 对象，包含 4B、5A、5B、6A 和 6B。请检查 7A.0 的 INPUT_H5AD")
if (not all(s["grid_id"] == sg4["grid_id"] for s in (sg5, sg6, seg7, signed7))
        or not all(s["segmentation_id"] == seg7["run_id"] for s in (sg5, sg6, signed7))
        or not (sg4["run_id"] == sg5["niche_run_id"] == sg6["niche_run_id"])
        or sg6["region_run_id"] != sg5["run_id"] or sg6["signed_run_id"] != signed7["run_id"]):
    raise ValueError("网格、分割、Niche、边界距离或分带版本不一致")
cfg4_7 = json.loads(sg4["manifest_json"])
cfg6_7 = json.loads(sg6["manifest_json"])
versions_in7 = tuple(s["run_id"] for s in (sg4, seg7, sg5, signed7, sg6))
sim_input7 = bool(SIMULATED7 or cfg6_7.get("simulated", False) or source7.uns.get("demo9", False))
if not globals().get("color_maping"):
    color_maping = (cfg6_7.get("color_maping") or source7.uns.get("color_maping")
                    or json.loads(sg5["manifest_json"]).get("color_maping") or cfg4_7.get("color_maping") or {})
if not isinstance(color_maping, dict):
    raise TypeError("color_maping 应为项目颜色字典")
palette_saved7 = {str(k): (v if isinstance(v, str) else to_hex(v, keep_alpha=True))
                  for k, v in color_maping.items() if is_color_like(v)}
if CELLTYPE_KEY7 not in obs:
    raise KeyError(f"缺少注释列 {CELLTYPE_KEY7}。请在 7A.0 核对 CELLTYPE_KEY7")
if (not N or obs.index.hasnans or obs.sa_partition.isna().any()
        or not pd.api.types.is_bool_dtype(obs.sa_in_tissue) or obs.sa_in_tissue.isna().any()
        or any(not pd.api.types.is_integer_dtype(obs[k]) or obs[k].isna().any() for k in ("sa_ix", "sa_iy"))):
    raise ValueError("请检查细胞 ID、分区、组织掩膜及 4A 的整数像素索引")

cols7 = ["core_uid", "tech_std", "tma_id", "core_id", "sample_std", "patient_id", "group"]
part7 = sg6["partition_qc"][["partition_id", "partition", "spatial_group", *cols7,
                              "n_input", "n_cells", "tissue_mm2", "distance_status"]].reset_index(drop=True).copy()
core7 = sg5["core_summary"][cols7 + ["n_partitions", "coverage_status", "tissue_mm2", "core_qc_pass"]].reset_index(drop=True).copy()
for frame in (part7, core7):
    for col in frame.select_dtypes(include="category"):
        frame[col] = frame[col].astype(object)
    for col in ("patient_id", "group"):
        frame[col] = frame[col].fillna("").astype(str).str.strip()
cell_ids7 = obs.index.to_numpy(dtype=object, copy=True)
xy_um = np.array(source7.obsm["spatial_um"], dtype=np.float64, copy=True)
inside7 = obs["sa_in_tissue"].to_numpy(dtype=bool, copy=True)
part_rows7 = obs.groupby("sa_partition", sort=False, observed=True).indices
if (source7.is_view or source7.isbacked or not obs.index.is_unique or N != part7.n_input.sum()
        or xy_um.shape != (N, 2) or not np.isfinite(xy_um).all() or not part7.partition_id.is_unique
        or not core7.core_uid.is_unique or set(part7.core_uid) != set(core7.core_uid)
        or set(part_rows7) != set(part7.partition_id) or set(part_rows7) != set(sg4["maps_npz"])):
    raise ValueError("请使用完整、未筛选的内存对象并核对坐标、细胞 ID 和分区")
# 技术平台、core 与患者身份按 5B、6B 已登记的分区匹配。只剔除不能安全合并的汇总，不删原始配对。
part_code7 = pd.Index(part7.partition_id).get_indexer(obs.sa_partition)
if (part_code7 < 0).any():
    raise ValueError("有细胞未进入已登记的分区")
for col7, field7 in [("sa_core_uid", "core_uid"), ("sample_std", "sample_std"), ("tech_std", "tech_std"),
                     ("spatial_group", "spatial_group"), ("spatial_partition", "partition"),
                     ("patient_id", "patient_id"), ("class", "group")]:
    if col7 not in obs and col7 in ("patient_id", "class"):
        continue
    now7 = obs[col7].astype("string").str.strip().fillna("")
    saved7 = part7[field7].fillna("").astype(str).to_numpy()[part_code7]
    mismatch7 = now7.ne(saved7)
    if col7 in ("patient_id", "class"):
        mismatch7 &= now7.ne("")  # 允许同一分区的缺失项沿用上游已核实的患者与组别
    if mismatch7.any():
        raise ValueError(f"{col7} 与 6B 的分区信息冲突，请先更新上游")
checked7 = list(dict.fromkeys(k for k in [CELLTYPE_KEY7, "celltype", "NICHES", "sa_niche", "sa_partition",
    "sa_core_uid", "sa_in_tissue", "sa_ix", "sa_iy", "spatial_group", "spatial_partition", "sample_std",
    "tech_std", "class", "patient_id", "sa_compartment", "sa_region_uid", "tumor_signed_boundary_um",
    "tumor_boundary_band"] if k in obs))
obs_hash7 = pd.util.hash_pandas_object(obs[checked7], index=True)
cn_names7 = list(sg4["niche_labels"])
cn7 = pd.Categorical(obs.NICHES, categories=cn_names7[:-1]).codes.astype(np.int32)
ct7 = pd.Categorical(obs.celltype, categories=cfg4_7["celltype_labels"]).codes.astype(np.int64)
if ((cn7 < 0) & obs.NICHES.notna().to_numpy()).any() or (ct7 < 0).any():
    raise ValueError("主注释或 Niche 已更改，请先更新 4B 及其汇总")
cn7[cn7 < 0] = len(cn_names7) - 1
cell_niche7 = pd.Categorical(obs.sa_niche, categories=cn_names7).codes
# 这里只核对已有的落格关系。后面的 cKDTree 始终使用原始微米质心，不按像素中心测距。
ix7, iy7 = (obs[k].to_numpy(dtype=np.int64) for k in ("sa_ix", "sa_iy"))
for row in part7.itertuples(index=False):
    pid = row.partition_id
    ids = part_rows7[pid]
    ix, iy = ix7[ids], iy7[ids]
    # 同一像素内移动质心也会改变最近邻距离。核对 4B 的原始细胞 ID、精确坐标和主注释摘要。
    sorted_ids7 = ids[np.argsort(cell_ids7[ids].astype(str), kind="stable")]
    digest7 = sha256("\0".join(cell_ids7[sorted_ids7].astype(str)).encode("utf-8"))
    digest7.update(np.ascontiguousarray(xy_um[sorted_ids7], dtype="<f8").tobytes())
    label_digest7 = sha256(np.ascontiguousarray(cn7[sorted_ids7], dtype="<i4").tobytes())
    label_digest7.update(np.ascontiguousarray(ct7[sorted_ids7], dtype="<i8").tobytes())
    with np.load(BytesIO(sg4["maps_npz"][pid].tobytes()), allow_pickle=False) as m:
        tissue7 = m["tissue"]
        ij = np.floor((xy_um[ids] - m["origin_xy_um"]) / float(sg4["grid_um"]))
        if (m["xy_id_sha256"].item() != digest7.hexdigest() or m["labels_sha256"].item() != label_digest7.hexdigest()
                or m["run_id"].item() != sg4["run_id"]):
            raise ValueError(f"{pid} 的精确质心、ID、主注释或 Niche 已变化，请检查上游")
        if (m["grid_id"].item() != sg4["grid_id"] or m["partition_id"].item() != pid
                or m["core_uid"].item() != row.core_uid or m["grid_um"].item() != sg4["grid_um"]
                or len(ids) != row.n_input or inside7[ids].sum() != row.n_cells
                or not obs.sa_core_uid.iloc[ids].eq(row.core_uid).all()
                or not obs.spatial_group.iloc[ids].eq(row.spatial_group).all()
                or not np.array_equal(ij, np.column_stack([ix, iy]))
                or np.any((ix < 0) | (iy < 0) | (ix >= tissue7.shape[1]) | (iy >= tissue7.shape[0]))
                or not np.array_equal(inside7[ids], tissue7[iy, ix])
                or not np.array_equal(cell_niche7[ids], m["cn"][iy, ix])):
            raise ValueError(f"{pid} 的芯号、质心落格或有效组织发生变化")
print("细胞", N, "有效组织内", int(inside7.sum()), "独立坐标分区", len(part7), "core", len(core7))
print("当前注释", CELLTYPE_KEY7)
print(obs[CELLTYPE_KEY7].value_counts(dropna=False).to_string())


# %% 7A.2  指定细胞注释、出发类型和目标类型。None 表示所有具名类型，包括同型非自身最近邻
raw7 = obs[CELLTYPE_KEY7]
labels7 = raw7.astype("string").str.strip().replace("", pd.NA).fillna("UNKNOWN")
ctype = labels7.to_numpy(dtype=object)
observed7 = set(labels7.unique())
order7 = ([str(v).strip() for v in raw7.cat.categories] if isinstance(raw7.dtype, pd.CategoricalDtype)
          else sorted(observed7))
known7 = [v for v in dict.fromkeys(order7) if v in observed7 and v.casefold() != "unknown"]
lookup7 = {v.casefold(): v for v in known7}
if not known7 or len(lookup7) != len(known7):
    raise ValueError("没有具名注释，或存在仅大小写不同的类型，请先核对")
selected7 = []
for requested in (CENTER_TYPES, TARGET_TYPES):
    if requested is None:
        requested = known7
    if isinstance(requested, str):
        requested = [requested]
    keys7 = [str(t).strip().casefold() for t in requested]
    if not keys7 or not set(keys7).issubset(lookup7) or len(set(keys7)) != len(keys7):
        raise ValueError(f"请填写不重复且匹配的类型。当前注释可选 {known7}")
    selected7.append([lookup7[t] for t in keys7])
CENTER_TYPES, TARGET_TYPES = selected7
if not np.isfinite(DISTANCE_RADIUS) or DISTANCE_RADIUS <= 0:
    raise ValueError("DISTANCE_RADIUS 须为正的有限微米值")
# 全有效组织是本节母集，不要求有癌巢，也不继承第六部分的带宽或单个 Niche 筛选。
is_center7 = inside7 & labels7.isin(CENTER_TYPES).to_numpy()
is_target7 = inside7 & labels7.isin(TARGET_TYPES).to_numpy()
center_ids = np.flatnonzero(is_center7)
nt7 = len(TARGET_TYPES)
if (not isinstance(K_VALUES7A, (list, tuple, np.ndarray)) or len(K_VALUES7A) == 0
        or any(not isinstance(v, (int, np.integer)) or isinstance(v, (bool, np.bool_)) or v < 1 for v in K_VALUES7A)
        or isinstance(QUERY_BATCH7A, (bool, np.bool_)) or not isinstance(QUERY_BATCH7A, (int, np.integer)) or QUERY_BATCH7A < 1):
    raise ValueError("K_VALUES7A 需为正整数序列，QUERY_BATCH7A 须为正整数")
k_values7a = sorted({1, *map(int, K_VALUES7A)})
print("中心", CENTER_TYPES, "目标", TARGET_TYPES, "K", k_values7a)
print("有效中心", len(center_ids), "候选目标", int(is_target7.sum()), "组织内未知", int((inside7 & ~labels7.isin(known7)).sum()))
print(f"距离与行号矩阵预计占 {N * nt7 * (4 + 8 * len(k_values7a)) / 1024**2:.1f} MiB。大对象可缩小 TARGET_TYPES 或 K_VALUES7A")
if not len(center_ids) or not is_target7.any():
    warnings.warn("有效组织中没有选定的中心或目标。保留完整缺失状态，不生成虚假距离")
spec7 = (CELLTYPE_KEY7, tuple(CENTER_TYPES), tuple(TARGET_TYPES), float(DISTANCE_RADIUS))


# %% 7A.3  中心 → 目标，欧氏最近邻。在每个独立分区、每种目标上各建一次 KD 树
# 距离矩阵行与 obs 完全一致，列顺序为 TARGET_TYPES。目标行号以本次全对象行序为准。
if N > np.iinfo(np.int32).max:
    raise ValueError("细胞总数超出 int32 行号范围，请将 nearest_target_row 改用 int64")
matrix_keys7a = {k: ("nearest_um" if k == 1 else f"nearest_k{k}_mean_um") for k in k_values7a}
distances7a = {k: np.full((N, nt7), np.nan, dtype=np.float64) for k in k_values7a}
nearest_um = distances7a[1]
nearest_target_row = np.full((N, nt7), -1, dtype=np.int32)
part7["n_centers"] = 0
part7["n_targets"] = 0
part7["n_tied_queries"] = 0
part7["n_zero_distances"] = 0
for p, pid in enumerate(part7.partition_id):
    ids = part_rows7[pid]
    cen = ids[is_center7[ids]]
    candidates = ids[is_target7[ids]]
    part7.loc[p, ["n_centers", "n_targets"]] = [len(cen), len(candidates)]
    if not len(cen):
        continue
    for j, target in enumerate(TARGET_TYPES):
        tar = candidates[ctype[candidates] == target]
        if not len(tar):
            continue
        tree = cKDTree(xy_um[tar])
        # 为排除自身和识别 K1 的等距候选，多查一个位置。分批执行不改变搜索范围。
        k_query7a = min(len(tar), max(3, max(k_values7a) + 1))
        batch7a = min(QUERY_BATCH7A, max(1, 2_000_000 // k_query7a))  # 大 K 时限制临时数组
        for start7a in range(0, len(cen), batch7a):
            q7a = cen[start7a:start7a + batch7a]
            d, loc = tree.query(xy_um[q7a], k=k_query7a, p=2, eps=0)
            d = np.asarray(d).reshape(len(q7a), k_query7a)
            rows = tar[np.asarray(loc).reshape(len(q7a), k_query7a)]
            d[rows == q7a[:, None]] = np.inf
            winner = d.argmin(axis=1)
            best = d[np.arange(len(q7a)), winner]
            hit = rows[np.arange(len(q7a)), winner]
            valid = np.isfinite(best)
            tied = np.flatnonzero(valid & ((d == best[:, None]).sum(axis=1) > 1))
            for u in tied:
                near = tar[tree.query_ball_point(xy_um[q7a[u]], r=np.nextafter(best[u], np.inf))]
                near = near[near != q7a[u]]
                delta = xy_um[near] - xy_um[q7a[u]]
                sq = np.sum(delta * delta, axis=1)
                equal = near[sq == sq.min()]
                hit[u] = equal[cell_ids7[equal].argmin()]
            nearest_um[q7a[valid], j] = best[valid]
            nearest_target_row[q7a[valid], j] = hit[valid]
            part7.loc[p, "n_tied_queries"] += len(tied)
            part7.loc[p, "n_zero_distances"] += int((best == 0).sum())
            # 只保留各 K 的均值。排除自身之后重新排序，避免自身占用一个邻居位置。
            if len(k_values7a) > 1:
                d.sort(axis=1)
                for kk7a in k_values7a[1:]:
                    if kk7a <= k_query7a:
                        enough7a = np.isfinite(d[:, kk7a - 1])
                        distances7a[kk7a][q7a[enough7a], j] = d[enough7a, :kk7a].mean(axis=1)
print(part7[["partition_id", "core_uid", "n_centers", "n_targets", "n_tied_queries",
             "n_zero_distances"]].to_string(index=False, max_rows=25))


# %% 7A.4  检查匹配身份、分区、零距离、缺失状态和物理长度
part_code7 = pd.Index(part7.partition_id).get_indexer(obs.sa_partition)
if (part_code7 < 0).any():
    raise ValueError("有细胞未进入已登记的分区")
for j, target in enumerate(TARGET_TYPES):
    # 该分区有目标，且同型检索时至少还有第二个细胞，才应有可计算的最近邻距离。
    eligible = is_target7 & (ctype == target)
    counts = np.bincount(part_code7[eligible], minlength=len(part7))
    required = is_center7 & (counts[part_code7] > eligible.astype(int))
    matched = nearest_target_row[:, j] >= 0
    if not np.array_equal(matched, required) or not np.array_equal(matched, np.isfinite(nearest_um[:, j])):
        raise ValueError(f"{target} 缺失状态或可用目标数不一致")
    a = np.flatnonzero(matched)
    b = nearest_target_row[a, j]
    lengths = np.linalg.norm(xy_um[a] - xy_um[b], axis=1)
    if ((a == b).any() or not eligible[b].all() or np.any(part_code7[a] != part_code7[b])
            or not np.allclose(nearest_um[a, j], lengths, rtol=1e-12, atol=1e-10)):
        raise ValueError(f"{target} 发现自身匹配、跨分区连接、目标类型或距离异常")
    previous7a = nearest_um[:, j]
    for kk7a in k_values7a[1:]:
        current7a = distances7a[kk7a][:, j]
        expect7a = is_center7 & (counts[part_code7] - eligible.astype(int) >= kk7a)
        if (not np.array_equal(np.isfinite(current7a), expect7a)
                or (current7a[expect7a] + 1e-10 < previous7a[expect7a]).any()):
            raise ValueError(f"{target} 的 K={kk7a} 邻居数或距离异常")
        previous7a = current7a
print("有效有向匹配", int((nearest_target_row >= 0).sum()), "缺失", int(len(center_ids) * nt7 - (nearest_target_row >= 0).sum()))


# %% 7A.5  把各分区内已经量好的细胞距离，按分区、core、平台内患者分别汇总
# 合并层级只影响汇总，永远不跨 FOV 重找邻居。是否存在癌巢也不影响本节资格。
p2c7 = pd.Index(core7.core_uid).get_indexer(part7.core_uid)
pool7 = core7.coverage_status.isin(["single_partition", "confirmed_disjoint"]).to_numpy()
ok_core7 = pool7 & core7.tissue_mm2.gt(0).to_numpy()
if (not np.array_equal(np.bincount(p2c7, minlength=len(core7)), core7.n_partitions)
        or not np.allclose(np.bincount(p2c7, weights=part7.tissue_mm2)[pool7], core7.tissue_mm2[pool7])):
    raise ValueError("分区数量或整芯组织面积与上游不一致")
pat_keys7 = ["tech_std", "patient_id"]
has_id7 = core7.patient_id.ne("")
conflict7 = has_id7 & core7.groupby(pat_keys7, observed=True).group.transform("nunique").gt(1)
core7["patient_status"] = np.select([~pool7, ~ok_core7, ~has_id7, conflict7],
    ["check_overlap", "empty_tissue", "missing_id", "conflicting_groups"], default="ok")
use_core7 = core7.patient_status.eq("ok").to_numpy()
patient7 = core7.loc[use_core7].groupby(pat_keys7 + ["group"], sort=True, observed=True, as_index=False).agg(
    n_cores=("core_uid", "size"), n_partitions=("n_partitions", "sum"), tissue_mm2=("tissue_mm2", "sum"),
    n_core_qc_pass=("core_qc_pass", "sum"))
c2patient7 = np.full(len(core7), -1, dtype=int)
c2patient7[use_core7] = pd.MultiIndex.from_frame(patient7[pat_keys7]).get_indexer(
    pd.MultiIndex.from_frame(core7.loc[use_core7, pat_keys7]))
if (c2patient7[use_core7] < 0).any():
    raise ValueError("患者行号匹配失败")
if (ok_core7 & ~use_core7).any():
    warnings.warn("部分芯的患者号为空或同一患者分组冲突，仅保留分区和 core 结果。请核对 core_qc")

# 每个方向保留无中心、无目标、同型仅一细胞和只有部分分区有匹配的情况。
# 对每一列目标分别操作，避免生成所有细胞两两距离的稠密矩阵。
pair_by_k7a = {}
for kk7a, mat7a in distances7a.items():
    pair_tables7 = {}
    nc7 = len(CENTER_TYPES)
    center_code7 = pd.Index(CENTER_TYPES).get_indexer(ctype)
    for level, base, part_unit, can_report in [
        ("partition", part7, np.arange(len(part7)), np.ones(len(part7), bool)),
        ("core", core7, p2c7, ok_core7),
        ("patient", patient7, c2patient7[p2c7], np.ones(len(patient7), bool)),
    ]:
        unit = part_unit[part_code7]
        rows = center_ids[unit[center_ids] >= 0]
        by = unit[rows] * nc7 + center_code7[rows]
        nu = len(base)
        index7 = np.arange(nu * nc7)
        row7 = base.iloc[np.repeat(np.arange(nu), nc7)].reset_index(drop=True)
        row7["center_type"] = np.tile(CENTER_TYPES, nu)
        row7["n_center"] = np.bincount(by, minlength=nu * nc7)
        row7["reportable"] = np.repeat(can_report, nc7)
        frames7 = []
        for j, target in enumerate(TARGET_TYPES):
            tab = row7.copy()
            tab["target_type"] = target
            sel = (unit >= 0) & is_target7 & (ctype == target)
            tab["n_target"] = np.repeat(np.bincount(unit[sel], minlength=nu), nc7)
            vals = mat7a[rows, j]
            ok = np.isfinite(vals)
            g = pd.Series(vals[ok], dtype=float).groupby(by[ok], sort=False)
            quant = g.agg(median_um="median", mean_um="mean")
            quant["q25_um"] = g.quantile(.25)
            quant["q75_um"] = g.quantile(.75)
            tab = tab.join(quant.reindex(index7))
            tab["n_valid"] = np.bincount(by[ok], minlength=nu * nc7)
            tab["n_within"] = np.bincount(by[vals <= DISTANCE_RADIUS], minlength=nu * nc7)
            tab["n_zero"] = np.bincount(by[vals == 0], minlength=nu * nc7)
            if tab.n_valid.gt(tab.n_center).any() or tab.n_within.gt(tab.n_valid).any():
                raise ValueError(f"{level} 汇总计数不一致")
            tab["status"] = np.select([~tab.reportable, tab.n_center.eq(0), tab.n_target.eq(0),
                tab.n_valid.eq(0), tab.n_valid.lt(tab.n_center)],
                ["not_poolable", "no_center", "no_target", "no_eligible_neighbor", "partial"], default="ok")
            for key in ["n_center", "n_target", "n_valid", "n_within", "n_zero", "mean_um", "median_um", "q25_um", "q75_um"]:
                tab.loc[~tab.reportable, key] = np.nan
            tab["n_missing"] = tab.n_center - tab.n_valid
            tab["pct_matched"] = 100 * tab.n_valid / tab.n_center.where(tab.n_center > 0)
            tab["radius_um"] = DISTANCE_RADIUS
            tab["pct_within_valid"] = 100 * tab.n_within / tab.n_valid.where(tab.n_valid > 0)
            tab["target_density_mm2"] = tab.n_target / tab.tissue_mm2.where(tab.tissue_mm2 > 0)
            if kk7a > 1:
                tab["k"] = kk7a
            frames7.append(tab)
        pair_tables7[level] = pd.concat(frames7, ignore_index=True)
    pair_by_k7a[kk7a] = pair_tables7
pair_tables7 = pair_by_k7a[1]
partition_pairs = pair_tables7["partition"]
core_pairs = pair_tables7["core"]
patient_pairs = pair_tables7["patient"]
print(core7[["core_uid", "tech_std", "patient_id", "group", "coverage_status", "patient_status"]].to_string(index=False, max_rows=25))
print(partition_pairs.status.value_counts().to_string())
print(patient_pairs[["tech_std", "patient_id", "center_type", "target_type", "n_center", "n_valid", "median_um",
                     "pct_within_valid"]].head(10).round(2).to_string(index=False))


# %% 7A.6  每位患者贡献一个中位距离。并行保存按 core 展示的版本，不用单细胞数作为生物学 n
if NN_UNIT is None:
    NN_UNIT = "patient" if has_id7.any() else "core"
unit_used7 = NN_UNIT
if NN_UNIT not in ["patient", "core"]:
    raise ValueError("NN_UNIT 应为 patient 或 core")
if NN_UNIT == "core":
    warnings.warn("当前按芯作描述性统计，n 是 core 数，存在同一患者多芯时不能视为独立患者")
summaries7a = {}
for kk7a, pair_tables7 in pair_by_k7a.items():
    # 回查各层应纳入的有向距离数，包含同型排除自身后的匹配。
    for level, keep in [("partition", np.ones(len(part7), bool)), ("core", ok_core7[p2c7]), ("patient", use_core7[p2c7])]:
        table = pair_tables7[level]
        included = keep[part_code7] & is_center7
        if (table.n_center.sum() != int(included.sum()) * nt7
                or table.n_valid.sum() != sum(int(np.isfinite(distances7a[kk7a][included, j]).sum()) for j in range(nt7))):
            raise ValueError(f"{level} 的有效查询或中心数未守恒")
    summary7 = {"platform": [], "group": []}
    for level, pairs in [("patient", pair_tables7["patient"]), ("core", pair_tables7["core"])]:
        pairs = pairs.loc[pairs.reportable]
        for scope, extra in [("platform", []), ("group", ["group"])]:
            keys = ["tech_std", *extra, "center_type", "target_type"]
            g = pairs.groupby(keys, observed=True, sort=True, dropna=False)["median_um"]
            s = g.agg(n_units="size", n="count", median_um="median")
            s["q25_um"] = g.quantile(.25)
            s["q75_um"] = g.quantile(.75)
            s.loc[s.n < 2, ["q25_um", "q75_um"]] = np.nan
            s["unit"] = level
            if kk7a > 1:
                s["k"] = kk7a
            summary7[scope].append(s.reset_index())
    platform_pairs = pd.concat(summary7["platform"], ignore_index=True)
    group_pairs = pd.concat(summary7["group"], ignore_index=True)
    summaries7a[kk7a] = {"platform": platform_pairs, "group": group_pairs}
pair_tables7 = pair_by_k7a[1]
platform_pairs = summaries7a[1]["platform"]
group_pairs = summaries7a[1]["group"]
print("按方向报告可用单位数，当前绘图单位", NN_UNIT)
print(group_pairs.loc[group_pairs.unit.eq(NN_UNIT)].groupby(["tech_std", "group"], observed=True).n.agg(["min", "max"]))


# %% 7A.7  保存矩阵、统计表和可选宽表｜独立归档后再更新通用文件与内存
# 中途更换输入、注释或坐标时，不把旧目标行号写回新对象。
if ((input_path7 is None and globals().get("adata_sp") is not source7)
        or not np.array_equal(source7.obs_names.to_numpy(), cell_ids7)
        or not np.array_equal(source7.obsm["spatial_um"], xy_um)
        or not obs_hash7.equals(pd.util.hash_pandas_object(source7.obs[checked7], index=True))
        or any(source7.uns.get(k) is not layer for k, layer in [
            ("spatial_grid", sg4), ("spatial_segmentation", seg7), ("spatial_regions", sg5),
            ("spatial_signed_distance", signed7), ("spatial_distance", sg6)])
        or versions_in7 != tuple(s["run_id"] for s in (sg4, seg7, sg5, signed7, sg6))
        or spec7 != (CELLTYPE_KEY7, tuple(CENTER_TYPES), tuple(TARGET_TYPES), float(DISTANCE_RADIUS))
        or NN_UNIT != unit_used7 or sorted({1, *K_VALUES7A}) != k_values7a):
    raise ValueError("输入、行序、上游结果或参数在计算期间改变，请从 7A.0 重跑")
run_id7 = uuid4().hex
OUT_NN = OUT_M7 / f"nn_{run_id7[:8]}"
if OUT_NN.exists():
    OUT_NN = OUT_M7 / f"nn_{run_id7[:8]}_{uuid4().hex[:8]}"
NN_FILE = OUT_NN / "tumor_spatial_nn.h5ad"
drop_uns7 = ["spatial_nn", "spatial_nn_regions", "spatial_caf_t",
             "sa_nn_type_colors", "sa_nn_center_colors", "sa_nn_target_colors"]
removed_uns7 = [k for k in drop_uns7 if k in source7.uns]
print("本轮保存后替换或移除", removed_uns7)
new_obs7 = source7.obs.copy(deep=False)
new_obs7["sa_nn_type"] = pd.Categorical(ctype)
new_obs7["sa_nn_center"] = is_center7
new_obs7["sa_nn_target"] = is_target7
# 新建映射以隔离旧 obsm，避免临时对象在写盘失败时改动原来的距离矩阵。
# 重跑时移除上轮生成且已停用的 K 均值矩阵。保留自有的其他嵌入与表达数据。
import re
old_keys7a = json.loads(source7.uns.get("spatial_nn", {}).get("manifest_json", "{}")).get("matrix_keys", {})
unused_knn7a = [key for key in old_keys7a.values() if key in source7.obsm and re.fullmatch(r"nearest_k[1-9][0-9]*_mean_um", key)
                and key not in matrix_keys7a.values()]
new_obsm7 = {key: val for key, val in source7.obsm.items() if key not in unused_knn7a}
for kk7a, key7a in matrix_keys7a.items():
    new_obsm7[key7a] = distances7a[kk7a]
new_obsm7.update(nearest_um=nearest_um, nearest_target_row=nearest_target_row)
nearest = None
if EXPORT_WIDE7:
    # 宽表一行一个中心，附原始 Niche、像素 Niche、癌巢归属和边界距离。原始矩阵仍保留全部行。
    nearest = new_obs7.iloc[center_ids][["sa_nn_type", "sample_std", "spatial_group", "tech_std", "sa_core_uid", "sa_partition",
        "NICHES", "sa_niche", "sa_compartment", "sa_region_uid", "tumor_signed_boundary_um", "tumor_boundary_band"]].copy()
    nearest = nearest.rename(columns={"sa_nn_type": "center_type", "sample_std": "sample"})
    nearest = nearest.join(core7.set_index("core_uid")[["patient_id", "group"]], on="sa_core_uid", validate="many_to_one")
    nearest.index.name = "cell_id"
    for j, target in enumerate(TARGET_TYPES):
        nearest[f"nearest_{target}_um"] = nearest_um[center_ids, j]
        for kk7a in k_values7a[1:]:
            nearest[f"nearest_{target}_k{kk7a}_mean_um"] = distances7a[kk7a][center_ids, j]

tables7 = dict(partition_qc=part7, core_qc=core7, patient_qc=patient7, partition_pairs=partition_pairs,
    core_pairs=core_pairs, patient_pairs=patient_pairs, platform_pairs=platform_pairs, group_pairs=group_pairs)
for kk7a in k_values7a[1:]:
    for level7a, table7a in {**pair_by_k7a[kk7a], **summaries7a[kk7a]}.items():
        tables7[f"{level7a}_pairs_k{kk7a}"] = table7a
manifest7 = dict(stage="7A", k_values=k_values7a, matrix_keys={str(k): v for k, v in matrix_keys7a.items()},
    knn_summary="Arithmetic mean of the first K non-self neighbors. Fewer than K yields NaN.",
    query_batch=int(QUERY_BATCH7A), removed_knn=unused_knn7a, input_7="memory" if input_path7 is None else str(input_path7.resolve()),
    output_7=str(OUT_NN.resolve()), archive_subdir=OUT_NN.name, update_main_7=bool(UPDATE_MAIN_7A),
    removed_uns_7=removed_uns7, tables_7=list(tables7), color_maping=palette_saved7,
    export_wide=bool(EXPORT_WIDE7), simulated=sim_input7, grid_um=float(sg4["grid_um"]),
    niche_run_id=str(sg4["run_id"]), segmentation_id=str(seg7["run_id"]), signed_run_id=str(signed7["run_id"]),
    run_id=run_id7, grid_id=str(sg4["grid_id"]), region_run_id=str(sg5["run_id"]),
    distance_run_id=str(sg6["run_id"]), annotation=CELLTYPE_KEY7, center_types=CENTER_TYPES, target_types=TARGET_TYPES,
    n_obs=N, n_centers=len(center_ids), n_targets=int(is_target7.sum()), n_valid=int(partition_pairs.n_valid.sum()),
    n_ties=int(part7.n_tied_queries.sum()), n_zero=int(part7.n_zero_distances.sum()), radius_um=float(DISTANCE_RADIUS),
    unit=NN_UNIT, partition="sa_partition", coordinate="spatial_um", scope="sa_in_tissue",
    method="Directed Euclidean 1-NN. No search cap. Exclude self by row. Resolve exact ties by string cell ID.",
    missing="NaN distance and target row -1. Use saved cell_ids for target lookup. UNKNOWN excluded.",
    aggregation="Per-unit median of valid center distances, then unweighted median of units within platform.",
    versions={"python": platform.python_version(), **{p: metadata.version(p) for p in
              ["anndata", "numpy", "pandas", "scipy", "matplotlib", "h5py"]}})
manifest_json7 = json.dumps(manifest7, ensure_ascii=False, indent=2)
sg7 = dict(stage="7A", k_values=np.asarray(k_values7a, dtype=int), run_id=run_id7, grid_id=sg4["grid_id"], region_run_id=sg5["run_id"], distance_run_id=sg6["run_id"],
    annotation=CELLTYPE_KEY7, center_types=CENTER_TYPES, target_types=TARGET_TYPES, cell_ids=cell_ids7,
    radius_um=float(DISTANCE_RADIUS), unit=NN_UNIT, manifest_json=manifest_json7)
for key, table in tables7.items():
    frame = table.copy()
    frame.index = frame.index.astype(str)
    for col in frame.select_dtypes(include=["object", "string"]).columns:
        frame[col] = pd.Categorical(frame[col])
    sg7[key] = frame
new_uns7 = {k: v for k, v in source7.uns.items() if k not in drop_uns7}
new_uns7["spatial_nn"] = sg7
if sim_input7:
    new_uns7["demo9"] = True  # 原版第九部分据此给模拟结果加标记
# 临时对象共享只读表达矩阵，隔离元数据和 obsm。成功压缩及核验后，再将历史副本同盘替换到根目录。
OUT_M7.mkdir(parents=True, exist_ok=True)
draft7 = _copy7(source7)
try:
    draft7.obs = new_obs7.copy(deep=False)
    draft7.var = source7.var.copy(deep=False)
    draft7.obsm = new_obsm7
    draft7.uns = new_uns7
    if source7.raw is not None:
        draft7.raw = ad.AnnData(X=source7.raw.X, obs=pd.DataFrame(index=source7.obs_names),
                                var=source7.raw.var.copy(deep=False), varm=dict(source7.raw.varm))
    with TemporaryDirectory(dir=OUT_M7) as tmp7:
        pending7 = Path(tmp7) / OUT_NN.name
        pending7.mkdir()
        for field7, table7 in tables7.items():
            table7.to_csv(pending7 / f"{field7}.csv", index=False, na_rep="NA")
        if EXPORT_WIDE7:
            nearest.to_csv(pending7 / "center_to_nearest_targets_um.csv", na_rep="NA", chunksize=25000)
        (pending7 / "manifest.json").write_text(manifest_json7, encoding="utf-8")
        pending_file7 = pending7 / NN_FILE.name
        if hasattr(getattr(ad, "settings", None), "allow_write_nullable_strings"):
            with ad.settings.override(allow_write_nullable_strings=True):
                draft7.write_h5ad(pending_file7, compression="gzip")
        else:
            draft7.write_h5ad(pending_file7, compression="gzip")
        with h5py.File(pending_file7, "r") as hf7:
            if (not all(hf7["obsm"][key7a].shape == (N, nt7) for key7a in matrix_keys7a.values())
                    or _read7(hf7["uns/spatial_nn/run_id"]) != run_id7 or not set(tables7).issubset(hf7["uns/spatial_nn"])
                    or _read7(hf7["uns/spatial_distance/run_id"]) != sg6["run_id"]
                    or not (hf7["obsm/nearest_um"].shape == hf7["obsm/nearest_target_row"].shape == (N, nt7))
                    or not np.array_equal(_read7(hf7["uns/spatial_nn/cell_ids"]), cell_ids7)):
                raise OSError("临时存档的版本、矩阵或行序校验失败，未替换根目录文件")
        pending7.rename(OUT_NN)
        if UPDATE_MAIN_7A:
            with TemporaryDirectory(dir=MAIN_H5AD.parent) as tmp_root7:
                tmp_main7 = Path(tmp_root7) / MAIN_H5AD.name
                shutil.copyfile(NN_FILE, tmp_main7)
                if tmp_main7.stat().st_size != NN_FILE.stat().st_size:
                    raise OSError(f"复制不完整。原主文件未替换，本轮历史文件位于 {NN_FILE}")
                tmp_main7.replace(MAIN_H5AD)
        try:
            index_file7 = Path(tmp7) / "latest_7A.txt"
            index_file7.write_text(OUT_NN.name, encoding="utf-8")
            index_file7.replace(OUT_M7 / "latest_7A.txt")
        except OSError as exc:
            warnings.warn(f"历史已存，最新目录索引未能更新。请在 VIEW_H5AD_7A 直接指定历史文件。{exc}")
    source7.obs = new_obs7
    source7.obsm = new_obsm7
    source7.uns = new_uns7
    adata_sp = source7
    obs = adata_sp.obs
finally:
    del draft7, new_obs7, new_obsm7, new_uns7
print("历史文件", NN_FILE.resolve(), "统计表", len(tables7), "矩阵维度", nearest_um.shape)
print("已同步更新" if UPDATE_MAIN_7A else "保持原样", MAIN_H5AD.resolve())
if nearest is not None:
    print(nearest.head(3).to_string(max_cols=12))


# %% 7A.8  读取 7A 结果｜刚完成计算时复用内存，重启后从指定文件或最近存档恢复
if MAKE_PLOTS_7A or EXPORT_LINKS7:
    import json
    import h5py
    import numpy as np
    import pandas as pd
    from pathlib import Path
    try:
        from anndata.io import read_elem as _read7
    except ImportError:
        from anndata.experimental import read_elem as _read7

    view_file7 = MAIN_H5AD
    if VIEW_H5AD_7A is not None:
        view_file7 = Path(VIEW_H5AD_7A).expanduser()
    elif (OUT_M7 / "latest_7A.txt").is_file():
        subdir7 = (OUT_M7 / "latest_7A.txt").read_text(encoding="utf-8").strip()
        history7 = OUT_M7 / subdir7 / "tumor_spatial_nn.h5ad"
        if history7.is_file():
            view_file7 = history7

    # 刚完成计算时复用内存。指定文件或重启后，只读绘图用的表、细胞字段和目标列，不加载 X 或 raw。
    in_memory7 = (VIEW_H5AD_7A is None and globals().get("adata_sp") is not None and "spatial_nn" in adata_sp.uns
                  and (not view_file7.is_file() or (globals().get("NN_FILE") is not None
                       and Path(NN_FILE).resolve() == view_file7.resolve()
                       and adata_sp.uns["spatial_nn"]["run_id"] == globals().get("run_id7"))))
    obs_cols7 = ["sa_nn_type", "sa_nn_center", "sa_nn_target", "sa_partition", "sa_core_uid", "sa_in_tissue"]
    if EXPORT_LINKS7:
        obs_cols7 += ["NICHES", "sa_niche", "sa_compartment", "sa_region_uid", "tumor_signed_boundary_um", "tumor_boundary_band"]
    if in_memory7:
        plot_obj7 = adata_sp
        s7 = plot_obj7.uns["spatial_nn"]
        obs7 = plot_obj7.obs
        xy7 = np.asarray(plot_obj7.obsm["spatial_um"], dtype=float)
        shape_d7 = plot_obj7.obsm["nearest_um"].shape
        shape_r7 = plot_obj7.obsm["nearest_target_row"].shape
        grid_plot7 = plot_obj7.uns["spatial_grid"]
        upstream7 = [grid_plot7["grid_id"], plot_obj7.uns["spatial_regions"]["run_id"],
                     plot_obj7.uns["spatial_distance"]["run_id"]]
        prev_cfg7 = json.loads(plot_obj7.uns["spatial_distance"]["manifest_json"])
        saved_step7 = plot_obj7.uns.get("color_maping")
    else:
        if not view_file7.is_file():
            raise FileNotFoundError(f"请在 7A.0 指定已完成7A 的存档，未找到 {view_file7}")
        print("读取绘图和配对输入", view_file7.resolve())
        with h5py.File(view_file7, "r") as hf7:
            if "uns/spatial_nn" not in hf7:
                raise ValueError("未找到 7A，请先计算或核对 VIEW_H5AD_7A")
            layer7_in = hf7["uns/spatial_nn"]
            s7 = {k: _read7(layer7_in[k]) for k in ("run_id", "grid_id", "region_run_id", "distance_run_id", "unit",
                "annotation", "center_types", "target_types", "cell_ids", "manifest_json", "partition_pairs",
                "core_pairs", "patient_pairs", "platform_pairs", "group_pairs")}
            osrc7 = hf7["obs"]
            obs7 = pd.DataFrame({k: _read7(osrc7[k]) for k in obs_cols7}, index=_read7(osrc7[osrc7.attrs["_index"]]))
            xy7 = np.asarray(_read7(hf7["obsm/spatial_um"]), dtype=float)
            shape_d7 = hf7["obsm/nearest_um"].shape
            shape_r7 = hf7["obsm/nearest_target_row"].shape
            grid_plot7 = {k: _read7(hf7["uns/spatial_grid"][k]) for k in ("grid_id", "grid_um", "manifest_json")}
            upstream7 = [grid_plot7["grid_id"], _read7(hf7["uns/spatial_regions/run_id"]), _read7(hf7["uns/spatial_distance/run_id"])]
            prev_cfg7 = json.loads(_read7(hf7["uns/spatial_distance/manifest_json"]))
            saved_step7 = _read7(hf7["uns/color_maping"]) if "uns/color_maping" in hf7 else None

    if (upstream7 != [s7["grid_id"], s7["region_run_id"], s7["distance_run_id"]]
            or not np.array_equal(obs7.index.to_numpy(), s7["cell_ids"])
            or not (shape_d7 == shape_r7 == (len(obs7), len(s7["target_types"]))) or xy7.shape != (len(obs7), 2)):
        raise ValueError("细胞行序或上游版本已改变，目标行号不能直接套用。请读取完整 7A.7 存档")
    cfg_plot7 = json.loads(s7["manifest_json"])
    simulated7 = bool(SIMULATED7 or cfg_plot7.get("simulated", False) or prev_cfg7.get("simulated", False))
    centers7, targets7 = list(s7["center_types"]), list(s7["target_types"])
    if FIGURE_DIR_7A is not None:
        RENDER_DIR = Path(FIGURE_DIR_7A).expanduser()
    elif in_memory7 and globals().get("NN_FILE") is not None and s7["run_id"] == globals().get("run_id7"):
        RENDER_DIR = Path(NN_FILE).parent
    else:
        RENDER_DIR = OUT_M7 / f"redraw_7A_{str(s7['run_id'])[:8]}"
    print("结果版本", s7["run_id"], "注释", s7["annotation"], "输出父目录", RENDER_DIR.resolve())
    print("中心", centers7, "目标", targets7)

    # 配对导出和空间图共用。按列读取距离和目标，避免再加载全部目标类型的矩阵。
    def read_nn_column7(target):
        j = targets7.index(target)
        if in_memory7:
            if (plot_obj7.uns["spatial_nn"]["run_id"] != s7["run_id"]
                    or not np.array_equal(plot_obj7.obs_names.to_numpy(), s7["cell_ids"])):
                raise ValueError("内存结果已变化，请重跑 7A.8")
            return plot_obj7.obsm["nearest_um"][:, j], plot_obj7.obsm["nearest_target_row"][:, j]
        with h5py.File(view_file7, "r") as hf:
            if _read7(hf["uns/spatial_nn/run_id"]) != s7["run_id"]:
                raise ValueError("文件已更换，请重跑 7A.8")
            return hf["obsm/nearest_um"][:, j], hf["obsm/nearest_target_row"][:, j]

    # 自动展示仅按真实名称选择。既不合并 CAF 亚型，也不把 T/NK 当作 T 细胞。
    all_labels7 = list(dict.fromkeys(centers7 + targets7))
    caf_labels7 = [t for key in ("myocaf", "icaf", "caf", "fibroblast", "fibro")
                   for t in all_labels7 if t.casefold() == key]
    t_labels7 = [t for t in all_labels7 if t.casefold() in ("t", "t_cell", "t cell", "tcell", "t_cells", "t cells", "tcells")]


# %% 7A.8a  提取一个方向的配对 ID、质心、Niche 及癌巢信息｜先运行 7A.8
if EXPORT_LINKS7:
    from pathlib import Path
    import re
    import pandas as pd
    import numpy as np

    pairs7 = s7["partition_pairs"][["center_type", "target_type", "n_valid"]]
    if LINK_PAIR7 is None:
        preferred = (pairs7.center_type.isin(caf_labels7) & pairs7.target_type.isin(t_labels7))
        pref_rank7 = pairs7.center_type.astype(str).map({k: j for j, k in enumerate(caf_labels7)}).fillna(len(caf_labels7))
        hetero7 = pairs7.center_type.astype(str).ne(pairs7.target_type.astype(str))
        options7 = pairs7.assign(preferred=preferred, pref_rank=pref_rank7, hetero=hetero7, has_match=pairs7.n_valid.gt(0))
        first7 = options7.sort_values(["has_match", "hetero", "preferred", "pref_rank"], ascending=[False, False, False, True], kind="stable").iloc[0]
        LINK_PAIR7 = (first7.center_type, first7.target_type)
    a7, b7 = LINK_PAIR7
    if a7 not in s7["center_types"] or b7 not in s7["target_types"]:
        raise ValueError("请按已计算方向指定中心及目标类型")
    col_dist7, col_hit7 = read_nn_column7(b7)
    src7 = np.flatnonzero(obs7.sa_nn_center & obs7.sa_nn_type.eq(a7))
    dst7 = col_hit7[src7]
    ok7 = dst7 >= 0
    if (not np.array_equal(ok7, np.isfinite(col_dist7[src7]))
            or (dst7[ok7] >= len(obs7)).any() or (dst7[ok7] == src7[ok7]).any()
            or not obs7.sa_nn_type.iloc[dst7[ok7]].eq(b7).all()
            or not np.array_equal(obs7.sa_partition.iloc[src7[ok7]].to_numpy(), obs7.sa_partition.iloc[dst7[ok7]].to_numpy())
            or not np.allclose(col_dist7[src7[ok7]], np.linalg.norm(xy7[src7[ok7]] - xy7[dst7[ok7]], axis=1))):
        raise ValueError("配对、分区或质心距离与7A结果不一致")
    links7 = pd.DataFrame(dict(center_id=obs7.index[src7], center_type=a7, target_type=b7,
        partition_id=obs7.sa_partition.iloc[src7].to_numpy(), core_uid=obs7.sa_core_uid.iloc[src7].to_numpy(),
        distance_um=col_dist7[src7]))
    # 仅将有效目标映射到细胞 ID，永远不能直接用 -1 索引最后一行。
    links7["target_id"] = pd.Series(pd.NA, index=links7.index, dtype="string")
    links7.loc[ok7, "target_id"] = obs7.index[dst7[ok7]].to_numpy()
    for prefix, ids in [("center", src7), ("target", dst7)]:
        keep = ids >= 0
        fields = ["NICHES", "sa_niche", "sa_compartment", "sa_region_uid", "tumor_signed_boundary_um", "tumor_boundary_band"]
        sub = obs7.iloc[ids[keep]][fields].copy()
        sub["x_um"], sub["y_um"] = xy7[ids[keep]].T
        sub.index = np.flatnonzero(keep)
        links7 = links7.join(sub.add_prefix(prefix + "_"))
    links7["simulated"] = simulated7
    link_dir7 = RENDER_DIR / "links"
    link_dir7.mkdir(exist_ok=True, parents=True)
    tag7 = re.sub(r"[^\w-]+", "_", f"{a7}_to_{b7}")
    links7.to_csv(link_dir7 / f"{tag7}.csv", index=False, na_rep="NA")
    print(LINK_PAIR7, "中心", len(src7), "有效配对", int(ok7.sum()))
    print(links7[["center_id", "target_id", "partition_id", "distance_um", "center_sa_niche",
                  "target_sa_niche", "center_sa_compartment", "target_sa_compartment"]].head().to_string(index=False))


# %% 7A.9  绘图设置｜单独重绘先运行 7A.0、7A.8，再运行本段和 7A.9a
if MAKE_PLOTS_7A:
    from pathlib import Path
    import json
    import warnings
    import re
    import numpy as np
    import pandas as pd
    import matplotlib as mpl
    import matplotlib.pyplot as plt
    from matplotlib import font_manager
    from matplotlib.lines import Line2D
    from matplotlib.backends.backend_agg import RendererAgg

    for file in FONT_FILES:
        font_manager.fontManager.addfont(str(Path(file).expanduser()))
    fonts = {f.name for f in font_manager.fontManager.ttflist}
    face = next(f for f in ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"] if f in fonts)
    draft = face not in ("Arial", "Helvetica")
    FIG_NN = RENDER_DIR / ("figures_draft" if draft else "figures")
    FIG_NN.mkdir(parents=True, exist_ok=True)
    if draft:
        warnings.warn(f"未找到 Arial/Helvetica，{face} 仅用于校样。设置 FONT_FILES 后从 7A.9 重画")
    rc_nn7 = {"font.family": face, "font.size": 6.5, "axes.labelsize": 7.5, "axes.titlesize": 7.5,
        "axes.grid": False, "axes.linewidth": .5, "axes.spines.top": False, "axes.spines.right": False,
        "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "xtick.direction": "out", "ytick.direction": "out",
        "xtick.major.size": 2.5, "ytick.major.size": 2.5, "xtick.major.width": .5, "ytick.major.width": .5,
        "figure.facecolor": "white", "axes.facecolor": "white", "savefig.facecolor": "white",
        "savefig.transparent": False, "savefig.bbox": None, "legend.frameon": False, "legend.fontsize": 6.25,
        "pdf.fonttype": 42, "ps.fonttype": 42, "pdf.use14corefonts": False, "figure.dpi": 144,
        "text.usetex": False, "text.parse_math": False, "xtick.major.pad": 2, "ytick.major.pad": 2}


    if not globals().get("color_maping"):
        color_maping = (cfg_plot7.get("color_maping") or saved_step7 or prev_cfg7.get("color_maping")
                        or json.loads(grid_plot7["manifest_json"]).get("color_maping") or {})
    if not isinstance(color_maping, dict) or not color_maping:
        raise NameError("请恢复项目 color_maping 后重新运行 7A.9。已保存的统计结果不会受影响")
    palette7 = {str(k).strip().casefold(): v for k, v in color_maping.items()}
    if len(palette7) != len(color_maping):
        raise ValueError("color_maping 存在忽略大小写或空白后重复的键")
    if PLOT_UNIT7 is None:
        PLOT_UNIT7 = str(s7["unit"])
    if PLOT_UNIT7 not in ("patient", "core"):
        raise ValueError("PLOT_UNIT7 须为 patient 或 core")
    unit_text7 = "patients" if PLOT_UNIT7 == "patient" else "cores"
    tech_names7 = {"cosmx": "CosMx", "xenium": "Xenium"}
    centers7, targets7 = list(s7["center_types"]), list(s7["target_types"])
    if PLOT_UNIT7 == "core":
        warnings.warn("当前按 core 描述，每组 n 为 core 数，同一患者的多个 core 可能相关")
    display7 = {v: str(DISPLAY_NAMES7.get(v, v.replace("_", " "))) for v in centers7 + targets7}
    print("图件目录", FIG_NN.resolve(), "绘图层级", PLOT_UNIT7)
    if not isinstance(PLOT_K7A, (int, np.integer)) or PLOT_K7A not in cfg_plot7.get("k_values", [1]):
        raise ValueError(f"请设置已计算的 PLOT_K7A，当前可选 {cfg_plot7.get('k_values', [1])}")
    suffix_k7a = "" if PLOT_K7A == 1 else f"_k{PLOT_K7A}"
    if suffix_k7a and not in_memory7:
        with h5py.File(view_file7, "r") as hf7:
            if _read7(hf7["uns/spatial_nn/run_id"]) != s7["run_id"]:
                raise ValueError("文件已更换，请重跑 7A.8")
            for field7a in (PLOT_UNIT7, "platform", "group"):
                key7a = field7a + "_pairs" + suffix_k7a
                s7[key7a] = _read7(hf7["uns/spatial_nn"][key7a])
    xlabel7a = ("Median nearest-neighbor distance (µm)" if PLOT_K7A == 1
                else f"Median of mean {PLOT_K7A}-NN distances (µm)")
    pair_data7 = s7[PLOT_UNIT7 + "_pairs" + suffix_k7a]
    pair_data7 = pair_data7.loc[pair_data7.reportable].copy()
    techs7 = sorted(pair_data7.tech_std.unique().tolist())
    if not techs7:
        print("本层级无可用单位，请查看 core_qc 或选择另一展示层级")


# %% 7A.9a  仅封装本节共用的导出和质检
if MAKE_PLOTS_7A:
    def save_nn_figure(fig, stem, source, qc, combined):
        stem = re.sub(r"[^\w.-]+", "_", stem)
        out = FIG_NN / stem
        if simulated7:
            fig.text(1 - 1.5 / (fig.get_figwidth() * 25.4), 1 - .6 / (fig.get_figheight() * 25.4),
                     "Simulated", color="#515151", fontsize=6, ha="right", va="top")
        source = source.copy(deep=False)
        source["simulated"] = simulated7
        source["k"] = 1 if stem.startswith("Fig7A_03_") else int(PLOT_K7A)
        qc["k"] = 1 if stem.startswith("Fig7A_03_") else int(PLOT_K7A)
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
                risks.append("请检查图例与其他文字的距离")
        grid = grid_plot7
        report = dict(qc, grid_id=str(grid["grid_id"]), run_id=str(s7["run_id"]),
            annotation=str(s7["annotation"]), distance_run_id=str(s7["distance_run_id"]),
            simulated=simulated7, pdf_fonttype=42, source_rows=len(source), grid_um=float(grid["grid_um"]),
            size_mm=(fig.get_size_inches() * 25.4).round(3).tolist(), font=face, font_pt=[min(pts), max(pts)],
            draft_font=draft, png_dpi=600, outliers_removed=0, layout_warnings=sorted(set(risks)),
            rotations_deg=sorted({float(t.get_rotation()) for t in texts if t.get_rotation()}),
            method="描述性空间表征，未做组间检验或 FDR 校正")
        if risks:
            warnings.warn(stem + " / " + str(report["layout_warnings"]))
        for suffix in [".pdf", ".png"]:
            fig.savefig(Path(f"{out}{suffix}"), dpi=600, bbox_inches=None)
        source.to_csv(Path(f"{out}.csv"), index=False, na_rep="NA")
        Path(f"{out}.qc.json").write_text(json.dumps(report, ensure_ascii=False, indent=2, default=str), encoding="utf-8")
        print(stem, report["size_mm"], "mm", report["font_pt"], "pt", report["layout_warnings"])
        if combined and SHOW_PLOTS:
            plt.show()
        plt.close(fig)


# %% 7A.10  定向距离矩阵。每行是中心，每列是目标，数值越小表示观察到的距离越近
if MAKE_PLOTS_7A:
    with mpl.rc_context(rc_nn7):
        from matplotlib.patches import Rectangle

        if HEAT_CENTERS7 is None:
            HEAT_CENTERS7 = centers7
        if HEAT_TARGETS7 is None:
            HEAT_TARGETS7 = targets7
        missing7 = [t for t in dict.fromkeys(list(HEAT_CENTERS7) + list(HEAT_TARGETS7))
                    if not mpl.colors.is_color_like(palette7.get(t.strip().casefold()))]
        if missing7:
            raise KeyError(f"请在 color_maping 补齐热图的类别配色并重跑 7A.9–7A.10。缺少 {missing7}")
        if (not HEAT_CENTERS7 or not HEAT_TARGETS7 or len(set(HEAT_CENTERS7)) != len(HEAT_CENTERS7)
                or len(set(HEAT_TARGETS7)) != len(HEAT_TARGETS7) or not set(HEAT_CENTERS7).issubset(centers7)
                or not set(HEAT_TARGETS7).issubset(targets7)):
            raise ValueError("请核对热图所选中心和目标是否已计算")
        heat7 = s7["platform_pairs" + suffix_k7a]
        heat7 = heat7.loc[heat7.unit.eq(PLOT_UNIT7) & heat7.center_type.isin(HEAT_CENTERS7)
                          & heat7.target_type.isin(HEAT_TARGETS7)].copy()
        top7 = heat7.median_um.max()
        if HEAT_MAX7 is None:
            HEAT_MAX7 = float(max(5, 5 * np.ceil(top7 / 5))) if pd.notna(top7) else 5.
        if not np.isfinite(HEAT_MAX7) or HEAT_MAX7 <= 0:
            raise ValueError("热图上限必须为有限正数")
        reds7 = mpl.colors.LinearSegmentedColormap.from_list("distance_um", ["#FFF9F5", "#FDD0B7", "#EF785E", "#C63136", "#760E21"])
        reds7.set_bad("#E4E4E4")
        # 分类条贴合矩阵，不对行列做独立聚类。分块仅为保持印刷字号。长标签可在 7A.0 的 DISPLAY_NAMES7 缩写，不改变数据。
        pages7 = [[t] for t in techs7] + [techs7[k:k + 2] for k in range(0, len(techs7) - 1, 2)]
        for ri in range(0, len(HEAT_CENTERS7), 12):
            rr = HEAT_CENTERS7[ri:ri + 12]
            for ci in range(0, len(HEAT_TARGETS7), 10):
                cc = HEAT_TARGETS7[ci:ci + 10]
                for page, plats in enumerate(pages7):
                    both = len(plats) > 1
                    pw = 90 if both else 88
                    width = pw * len(plats)
                    mh = max(8, min(7.4 * len(rr), 78))
                    # 短名称优先水平排布。较长的名称斜排并留足边距，颜色依据原始键。
                    col_width7 = (pw - 26) / len(cc)
                    label_width7 = max(len(display7[t]) for t in cc) * 1.18
                    rotate7 = 0 if label_width7 <= col_width7 - 1 else (55 if col_width7 >= 8 else 70)
                    bottom7 = 19 if not rotate7 else 17 + max(10, label_width7)
                    height = mh + bottom7 + 10 + (3 if simulated7 else 0)
                    fig = plt.figure(figsize=(width / 25.4, height / 25.4), layout="none")
                    source, summary = [], []
                    for i, tech in enumerate(plats):
                        left, bottom, mw = i * pw + 23, bottom7, pw - 26
                        data = heat7.loc[heat7.tech_std.eq(tech) & heat7.center_type.isin(rr) & heat7.target_type.isin(cc)].copy()
                        data["panel"] = "AB"[i]
                        data["center_label"] = data.center_type.astype(str).map(display7)
                        data["target_label"] = data.target_type.astype(str).map(display7)
                        data["center_color"] = [mpl.colors.to_hex(palette7[t.casefold()]) for t in data.center_type]
                        data["target_color"] = [mpl.colors.to_hex(palette7[t.casefold()]) for t in data.target_type]
                        source.append(data)
                        mat = data.pivot(index="center_type", columns="target_type", values="median_um").reindex(index=rr, columns=cc)
                        val = mat.to_numpy(dtype=float)
                        ax = fig.add_axes([left / width, bottom / height, mw / width, mh / height])
                        pc = ax.pcolormesh(val, cmap=reds7, vmin=0, vmax=HEAT_MAX7, edgecolors="white", linewidth=.28)
                        ax.set(xlim=(0, len(cc)), ylim=(len(rr), 0))
                        for spine in ax.spines.values():
                            spine.set_visible(False)
                        ax.set_xticks(np.arange(len(cc)) + .5, [display7[t] for t in cc], rotation=rotate7, ha="right" if rotate7 else "center", rotation_mode="anchor")
                        ax.set_yticks(np.arange(len(rr)) + .5, [display7[t] for t in rr])
                        ax.tick_params(length=0, pad=6.5, labelsize=6.25)
                        ax.set_ylabel("Center cell type", labelpad=2)
                        for y, c in enumerate(rr):
                            ax.add_patch(Rectangle((-1.4 / mw, 1 - (y + 1) / len(rr)), 1.05 / mw, 1 / len(rr), transform=ax.transAxes,
                                facecolor=palette7[c.casefold()], clip_on=False, edgecolor="none"))
                            for x, t in enumerate(cc):
                                v = val[y, x]
                                text7 = "–" if np.isnan(v) else (f"{v:.1f}" if v < 1000 else f"{v:.0f}")
                                ax.text(x + .5, y + .5, text7, ha="center", va="center", fontsize=5.85,
                                        color="white" if v > .62 * HEAT_MAX7 else "#222222")
                        for x, t in enumerate(cc):
                            ax.add_patch(Rectangle((x / len(cc), -1.4 / mh), 1 / len(cc), 1.05 / mh, transform=ax.transAxes,
                                facecolor=palette7[t.casefold()], clip_on=False, edgecolor="none"))
                        low, high = int(data.n.min()), int(data.n.max())
                        caption = str(low) if low == high else f"{low}–{high}"
                        name = tech_names7.get(tech.lower(), tech)
                        fig.text((left + mw / 2) / width, 1 - (4.1 if simulated7 else 1.1) / height, f"{name}    ·    {unit_text7} per pair, n = {caption}",
                                 ha="center", va="top", fontsize=7.5)
                        fig.text((left + mw / 2) / width, 1 - (8.2 if simulated7 else 5.2) / height, ("Nearest target cell type" if PLOT_K7A == 1 else "Target cell type"), ha="center", va="top", fontsize=7.25)
                        if both:
                            fig.text((i * pw + 1) / width, 1 - (4.1 if simulated7 else 1.1) / height, "AB"[i], fontsize=8.5, weight="bold", va="top")
                        summary.append(dict(tech=tech, n_min=low, n_max=high, n_na=int(np.isnan(val).sum())))
                    bar = fig.add_axes([.5 - 20 / width, 6.1 / height, 40 / width, 2.6 / height])
                    n_clip = int(sum(d.median_um.gt(HEAT_MAX7).sum() for d in source))
                    cb = fig.colorbar(pc, cax=bar, orientation="horizontal", ticks=np.linspace(0, HEAT_MAX7, 5),
                                      extend="max" if n_clip else "neither")
                    cb.outline.set_linewidth(.3)
                    cb.solids.set_rasterized(False)
                    cb.solids.set_edgecolor("face")
                    cb.solids.set_linewidth(.15)
                    cb.ax.set_title(xlabel7a, pad=2)
                    tag = f"p{page - len(techs7) + 1}_both" if both else plats[0]
                    stem = f"Fig7A_01_k{PLOT_K7A}_{PLOT_UNIT7}_r{ri + 1:02d}_c{ci + 1:02d}_{tag}"
                    qc = dict(unit=PLOT_UNIT7, panels=summary, vmin=0, vmax=HEAT_MAX7, n_clipped=n_clip,
                              missing="Grey dash", estimate="Median of within-unit median distances", axis="Rows=center, columns=target")
                    save_nn_figure(fig, stem, pd.concat(source, ignore_index=True), qc, both or (len(techs7) % 2 == 1 and page == len(techs7) - 1))


# %% 7A.11  重点方向的绝对距离。每个小点是一个患者或 core 的中位数，组内至少两例时叠加中位数和 IQR
if MAKE_PLOTS_7A:
    with mpl.rc_context(rc_nn7):
        from matplotlib.ticker import MaxNLocator

        # 保持原有类型，不跨层级合并。已有 CAF 亚型时首先显示其与 T 细胞的正反方向。
        if FOCUS_PAIRS7 is None:
            all7 = list(dict.fromkeys(centers7 + targets7))
            focus7 = [k for k in caf_labels7 if k.casefold() in ("myocaf", "icaf", "caf")]
            target7 = list(t_labels7)
            if not focus7:
                focus7 = caf_labels7
                target7 += [k for label in ("myeloid", "epithelial") for k in all7 if k.casefold() == label]
            pairs7 = [(a, b) for a in centers7 for b in targets7 if a != b]
            FOCUS_PAIRS7 = [v for a in focus7 for b in target7 for v in [(a, b), (b, a)] if v in pairs7]
            if not FOCUS_PAIRS7:
                FOCUS_PAIRS7 = pairs7[:6] or [(a, b) for a in centers7 for b in targets7][:6]
        if not FOCUS_PAIRS7:
            raise ValueError("FOCUS_PAIRS7 请选择至少一个方向或保留 None")
        if any(a not in centers7 or b not in targets7 for a, b in FOCUS_PAIRS7):
            raise ValueError("重点方向尚未计算，请核对 CENTER_TYPES、TARGET_TYPES 和注释标签")
        print("展示的有向细胞对", FOCUS_PAIRS7)
        ord7 = pd.DataFrame(FOCUS_PAIRS7, columns=["center_type", "target_type"]).drop_duplicates().reset_index(drop=True)
        ord7["direction"] = ord7.index
        unit_pairs7 = pair_data7.merge(ord7, on=["center_type", "target_type"], validate="many_to_one")
        stat7 = s7["group_pairs" + suffix_k7a]
        stat7 = stat7.loc[stat7.unit.eq(PLOT_UNIT7)].rename(columns={"median_um": "group_median_um",
                     "q25_um": "group_q25_um", "q75_um": "group_q75_um"})
        keys7 = ["tech_std", "group", "center_type", "target_type"]
        dot7 = unit_pairs7.merge(stat7, on=keys7, validate="many_to_one")
        grp7 = dot7.group.unique().tolist()
        grp7 = [v for v in GROUP_ORDER if v in grp7] + sorted(set(grp7) - set(GROUP_ORDER))
        colors7, names7 = {}, {}
        for g in grp7:
            names7[g] = g or ("All" if len(grp7) == 1 else "Unknown")
            key = g.casefold() if g else ("other" if len(grp7) == 1 else "unknown")
            if key not in palette7 or not mpl.colors.is_color_like(palette7[key]):
                raise KeyError(f"请在 color_maping 中补充分组 {g!r}")
            colors7[g] = palette7[key]
        # 同一页左右平台使用相同的距离范围。每组的准确 n 另列在绘图区右侧。
        dot_pages7 = [[t] for t in techs7] + [techs7[k:k + 2] for k in range(0, len(techs7) - 1, 2)]
        for start in range(0, len(ord7), 8):
            labels = [display7[a] + " → " + display7[b]
                      for a, b in ord7.iloc[start:start + 8][["center_type", "target_type"]].itertuples(index=False, name=None)]
            dat = dot7.loc[dot7.direction.between(start, start + len(labels) - 1)].copy()
            cap = dat.median_um.max()
            xmax = max(5, 5 * np.ceil(1.07 * cap / 5)) if pd.notna(cap) else 5
            for page, plats in enumerate(dot_pages7):
                both = len(plats) > 1
                pw = 90 if both else 88
                width = pw * len(plats)
                ng = max(len(dat.loc[dat.tech_std.eq(t), "group"].unique()) for t in plats)
                pitch = max(8.0, ng * 3.2 + 1.7)
                ah = max(12, pitch * len(labels))
                height = ah + 26 + (3 if simulated7 else 0)
                fig = plt.figure(figsize=(width / 25.4, height / 25.4), layout="none")
                sources, report = [], []
                for i, tech in enumerate(plats):
                    df = dat.loc[dat.tech_std.eq(tech)].copy()
                    df["panel"] = "AB"[i]
                    names = [g for g in grp7 if g in df.group.values]
                    margin7 = min(39, max(26, 1.17 * max(map(len, labels)) + 4))  # 长标签在 7A.0 调整 DISPLAY_NAMES7
                    left = i * pw + margin7
                    aw = pw - margin7 - 7
                    ax = fig.add_axes([left / width, 12 / height, aw / width, ah / height])
                    ax.set_xlim(0, xmax)
                    ax.xaxis.set_major_locator(MaxNLocator(nbins=5))
                    ax.set_ylim(len(labels) - .5, -.5)
                    ax.set_yticks(range(len(labels)), labels)
                    ax.tick_params(axis="y", length=0, pad=3, labelsize=6.3)
                    ax.set_xlabel(xlabel7a, labelpad=2)
                    ax.text(1.072, 1.015, "n", transform=ax.transAxes, ha="center", va="bottom", style="italic", fontsize=6.5)
                    if both:
                        fig.text((i * pw + 1) / width, 1 - (4 if simulated7 else 1) / height, "AB"[i], fontsize=8.5, weight="bold", va="top")
                    fig.text((i + .5) / len(plats), 1 - (4 if simulated7 else 1) / height, tech_names7.get(tech.lower(), tech) + "   ·   " + unit_text7,
                             ha="center", va="top", fontsize=7.5)
                    handles = []
                    for j, g in enumerate(names):
                        color = colors7[g]
                        marker = ["o", "s", "^", "D", "v"][grp7.index(g) % 5]
                        handles.append(Line2D([], [], color=color, marker=marker, lw=0, ms=3.8, mec="#303030", mew=.25, label=names7[g]))
                        for k in range(len(labels)):
                            sub = df.loc[df.group.eq(g) & df.direction.eq(start + k)]
                            sub = sub.sort_values("patient_id" if PLOT_UNIT7 == "patient" else "core_uid")
                            vals = sub.loc[sub.median_um.notna(), "median_um"]
                            n = len(vals)
                            row = sub.iloc[0]
                            if n != row.n:
                                raise ValueError("组内有效样本量与保存的方向汇总表不一致")
                            y = k + (j - (len(names) - 1) / 2) * 3.15 / pitch
                            yy = y + (np.linspace(-.85, .85, n) / pitch if n > 1 else np.zeros(n))
                            df.loc[vals.index, "plot_y"] = yy
                            if n >= 2:
                                ax.plot([row.group_q25_um, row.group_q75_um], [y, y], lw=.8, c=color, zorder=2)
                                ax.plot(row.group_median_um, y, "|", c="#222222", mew=.75, ms=5, zorder=4)
                            ax.scatter(vals, yy, c=color, marker=marker, edgecolors="#303030", linewidths=.25, s=14 if n < 10 else 8,
                                       alpha=1 if n < 10 else .7, clip_on=False, rasterized=len(df) > 5000, zorder=3)
                            ax.text(1.072, y, str(n), transform=ax.get_yaxis_transform(), ha="center", va="center", fontsize=6.3)
                            report.append(dict(tech=tech, group=names7[g], direction=labels[k], n=n))
                    fig.legend(handles=handles, loc="center", bbox_to_anchor=((i + .5) / len(plats), 1 - (10.5 if simulated7 else 7.5) / height),
                               handlelength=.7, ncol=len(names), handletextpad=.5, columnspacing=1.6)
                    sources.append(df)
                source = pd.concat(sources, ignore_index=True)
                source = source[[k for k in ["panel", "tech_std", "group", "unit", "patient_id", "core_uid", "n_cores", "direction",
                    "center_type", "target_type", "n_center", "n_valid", "n_target", "target_density_mm2", "status", "median_um",
                    "plot_y", "n", "n_units", "group_median_um", "group_q25_um", "group_q75_um"] if k in source]]
                source["group_color"] = [mpl.colors.to_hex(colors7[g]) for g in source.group]
                tag = f"p{page - len(techs7) + 1}_both" if both else plats[0]
                stem = f"Fig7A_02_k{PLOT_K7A}_{PLOT_UNIT7}_{start + 1:02d}_{tag}"
                qc = dict(unit=PLOT_UNIT7, counts=report, missing=int(source.median_um.isna().sum()),
                          estimate="One median per unit. Group median and IQR for n>=2. No hypothesis testing.")
                save_nn_figure(fig, stem, source, qc, both or (len(techs7) % 2 == 1 and page == len(techs7) - 1))


# %% 7A.12  可选空间质检。相同分区、相同视野对照两个方向。仅读取已保存的最近邻配对
if MAKE_PLOTS_7A:
    with mpl.rc_context(rc_nn7):
        from matplotlib.collections import LineCollection

        nn_map7 = s7
        if not isinstance(MAX_LINKS7, int) or MAX_LINKS7 < 0:
            raise ValueError("MAX_LINKS7 应为非负整数")
        if not np.array_equal(obs7.index.to_numpy(), np.asarray(nn_map7["cell_ids"])):
            raise ValueError("配对后细胞行序已变化，请用本轮未筛选的 adata_sp")
        pairs_map7 = nn_map7["partition_pairs"][["partition_id", "center_type", "target_type", "n_valid"]].copy()
        for col7 in ["partition_id", "center_type", "target_type"]:
            pairs_map7[col7] = pairs_map7[col7].astype(str)
        pairs_map7 = pairs_map7.loc[pairs_map7.center_type.ne(pairs_map7.target_type) & pairs_map7.n_valid.gt(0)].copy()
        if SHOW_PART7 is not None:
            pairs_map7 = pairs_map7.loc[pairs_map7.partition_id.eq(SHOW_PART7)].copy()
        rev_map7 = pairs_map7.rename(columns={"center_type": "target_type", "target_type": "center_type", "n_valid": "n_reverse"})
        pairs_map7 = pairs_map7.merge(rev_map7, how="left", validate="one_to_one")
        pairs_map7["both"] = np.minimum(pairs_map7.n_valid, pairs_map7.n_reverse.fillna(0))
        pairs_map7["preferred"] = pairs_map7.center_type.isin(caf_labels7) & pairs_map7.target_type.isin(t_labels7)
        pairs_map7["rank"] = pairs_map7.center_type.map({name:i for i, name in enumerate(caf_labels7)}).fillna(len(caf_labels7))
        if MAP_PAIR7 is not None:
            pairs_map7 = pairs_map7.loc[pairs_map7.center_type.eq(MAP_PAIR7[0]) & pairs_map7.target_type.eq(MAP_PAIR7[1])]
        if pairs_map7.empty:
            print("所选范围无可显示的异类配对，跳过空间连线图。请检查 MAP_PAIR7、SHOW_PART7 及已计算的方向。")
        else:
            selected_map7 = pairs_map7.sort_values(["preferred", "rank", "both", "n_valid", "partition_id"], ascending=[False, True, False, False, True]).iloc[0]
            partition_map7 = selected_map7.partition_id
            directions_map7 = [(selected_map7.center_type, selected_map7.target_type)]
            if selected_map7.both > 0:
                directions_map7.append(directions_map7[0][::-1])
            for t7 in directions_map7[0]:
                if not mpl.colors.is_color_like(palette7.get(t7.casefold())):
                    raise KeyError(f"请先在 color_maping 补齐 {t7} 后重跑 7A.9 和 7A.12")
            obs_map7 = obs7
            rows_map7 = np.flatnonzero((obs_map7.sa_partition.eq(partition_map7) & obs_map7.sa_in_tissue).to_numpy())
            xy_map7 = xy7
            pos7 = xy_map7[rows_map7]
            type_map7 = obs_map7.sa_nn_type.iloc[rows_map7].to_numpy()
            src_map7 = obs_map7.sa_nn_center.iloc[rows_map7].to_numpy(bool)
            dst_map7 = obs_map7.sa_nn_target.iloc[rows_map7].to_numpy(bool)
            ids_map7 = obs_map7.index.to_numpy()
            print("展示分区", partition_map7, "有向配对", directions_map7, "有效组织内质心", len(rows_map7))
            # 等比例坐标，原点方向与 4–6 部分一致。两图使用完全相同的范围。
            mid7 = (pos7.min(axis=0) + pos7.max(axis=0)) / 2
            span7 = np.ptp(pos7, axis=0)
            w7 = max(span7[0], span7[1] * .85, 1) * 1.05
            h7 = max(span7[1] * 1.05, .36 * w7)
            # 可选局部放大。先按完整分区核对匹配，再只画两端都在窗口中的连线，不在窗口内重找邻居。
            visible7 = np.ones(len(pos7), dtype=bool)
            zoom_tag7 = ""
            if MAP_ZOOM7 is not None:
                zoom7 = np.asarray(MAP_ZOOM7, dtype=float)
                if zoom7.shape != (3,) or not np.isfinite(zoom7).all() or zoom7[2] <= 0:
                    raise ValueError("MAP_ZOOM7 应为 (中心 x, 中心 y, 正方形边长)，单位 µm")
                mid7, w7, h7 = zoom7[:2], zoom7[2], zoom7[2]
                visible7 = (np.abs(pos7 - mid7) <= w7 / 2).all(axis=1)
                if not visible7.any():
                    raise ValueError("窗口内无组织细胞，请根据坐标检查 SHOW_PART7 和 MAP_ZOOM7")
                zoom_tag7 = "_zoom_" + "_".join(f"{v:g}" for v in zoom7)
            marks7 = np.array([1, 2, 5]) * 10.**np.floor(np.log10(w7 / 5))
            bar7 = marks7[marks7 <= w7 / 5 * (1 + 1e-12)].max()
            raster7 = visible7.sum() > 5000
            point_scale7 = float(np.clip(2400 / max(1, int(visible7.sum())), .08, 1)) if MAP_POINT_SCALE7 is None else float(MAP_POINT_SCALE7)
            if not 0 < point_scale7 < np.inf:
                raise ValueError("MAP_POINT_SCALE7 应为有限正数或 None")
            # 同一批细胞重复导出单张与拼图。箭头只取距离非零的匹配，按中心 ID 排序后等序位选取。
            views7 = [[p] for p in directions_map7] + ([directions_map7] if len(directions_map7) == 2 else [])
            for panels7 in views7:
                both7 = len(panels7) == 2
                pw7 = 90 if both7 else 88
                width7 = pw7 * len(panels7)
                ah7 = (pw7 - 5) * h7 / w7
                height7 = ah7 + 19 + (3 if simulated7 else 0)
                fig = plt.figure(figsize=(width7 / 25.4, height7 / 25.4), layout="none")
                layers7, details7 = [], []
                for i7, (a7, b7) in enumerate(panels7):
                    dist_col7, row_col7 = read_nn_column7(b7)
                    target_row_map7 = row_col7[rows_map7]
                    dist_map7 = dist_col7[rows_map7]
                    is_src7, is_dst7 = (type_map7 == a7) & src_map7, (type_map7 == b7) & dst_map7
                    valid_map7 = is_src7 & (target_row_map7 >= 0) & np.isfinite(dist_map7)
                    nbr7 = target_row_map7[valid_map7]
                    if (not np.isin(nbr7, rows_map7[is_dst7]).all()
                            or not np.allclose(np.linalg.norm(pos7[valid_map7] - xy_map7[nbr7], axis=1), dist_map7[valid_map7])):
                        raise ValueError("最近邻目标或距离与当前分区的原始细胞坐标不符")
                    local_links7 = valid_map7 & visible7 & np.isin(target_row_map7, rows_map7[visible7])
                    ix_map7 = np.flatnonzero(local_links7 & (dist_map7 > 0))
                    ix_map7 = ix_map7[np.argsort(ids_map7[rows_map7[ix_map7]])]
                    take7 = ix_map7[np.linspace(0, len(ix_map7) - 1, min(len(ix_map7), MAX_LINKS7), dtype=int)]
                    # 线段、箭头和高亮质心保持可编辑。每个箭头从来源细胞指向目标细胞。
                    ax = fig.add_axes([(i7 * pw7 + 2.5) / width7, 12 / height7, (pw7 - 5) / width7, ah7 / height7])
                    ax.set(xlim=mid7[0] + np.array([-.5, .5]) * w7, ylim=mid7[1] + np.array([-.5, .5]) * h7, aspect="equal")
                    ax.set_axis_off()
                    ax.set_title(f"{display7[a7]} → {display7[b7]}", pad=2)
                    if both7:
                        fig.text((i7 * pw7 + 1) / width7, 1 - (4 if simulated7 else 1) / height7, "AB"[i7], weight="bold", fontsize=8.5, va="top")
                    ca7, cb7 = palette7[a7.strip().casefold()], palette7[b7.strip().casefold()]
                    for mask7, color7, size7 in [(~(is_src7 | is_dst7), "#D8D8D8", 3), (is_src7, ca7, 7), (is_dst7, cb7, 7)]:
                        ax.scatter(*pos7[mask7 & visible7].T, color=color7, s=size7 * point_scale7, linewidths=0, rasterized=raster7)
                    p7, z7 = pos7[take7], xy_map7[target_row_map7[take7]]
                    v7 = z7 - p7
                    tip7 = p7 + .65 * v7
                    head7 = v7 * np.minimum(.40, 1.15 * w7 / (pw7 - 5) / dist_map7[take7])[:, None]
                    flank7 = head7[:, ::-1] * np.array([-.45, .45])
                    line7 = np.stack([p7, z7], axis=1)
                    arrow7 = np.stack([tip7 - head7 - flank7, tip7, tip7 - head7 + flank7], axis=1)
                    for seg7 in (line7, arrow7):
                        ax.add_collection(LineCollection(seg7, colors="#252525", linewidths=.5, zorder=3))
                    for pts7, col7 in [(p7, ca7), (z7, cb7)]:
                        ax.scatter(*pts7.T, color=col7, s=7, edgecolors="#252525", linewidths=.35, zorder=4)
                    ax.plot([.01, .01 + bar7 / w7], [-2.7 / ah7] * 2, transform=ax.transAxes, color="black", lw=1,
                            solid_capstyle="butt", clip_on=False)
                    ax.text(.025 + bar7 / w7, -2.7 / ah7, f"{bar7:g} µm", transform=ax.transAxes, va="center", fontsize=6.5)
                    ax.text(.99, -2.7 / ah7, f"{len(take7)} of {int(local_links7.sum())} links shown", transform=ax.transAxes,
                            fontsize=6.25, ha="right", va="center")
                    items7 = [Line2D([], [], color=col7, marker="o", markersize=3.6, lw=0, label=name7) for col7, name7 in
                              [(ca7, "Center"), (cb7, "Target"), ("#D8D8D8", "Other cells")]]
                    fig.legend(handles=items7, loc="center", bbox_to_anchor=((i7 + .5) * pw7 / width7, 3.6 / height7),
                               ncol=3, handlelength=.7, handletextpad=.45, borderaxespad=0)
                    layer7 = pd.DataFrame(dict(partition_id=partition_map7, center_type=a7, target_type=b7, cell_id=ids_map7[rows_map7],
                        x_um=pos7[:, 0], y_um=pos7[:, 1], celltype=type_map7, role=np.select([is_src7, is_dst7], ["center", "target"], "other"),
                        target_id=pd.NA, distance_um=np.where(valid_map7, dist_map7, np.nan), link_shown=False))
                    layer7.loc[valid_map7, "target_id"] = ids_map7[nbr7]
                    layer7.loc[take7, "link_shown"] = True
                    layer7["color"] = np.select([is_src7, is_dst7], [mpl.colors.to_hex(ca7), mpl.colors.to_hex(cb7)], "#D8D8D8")
                    layer7["both_endpoints_in_view"] = local_links7
                    layer7["target_x_um"], layer7["target_y_um"] = np.nan, np.nan
                    layer7.loc[valid_map7, ["target_x_um", "target_y_um"]] = xy_map7[nbr7]
                    layers7.append(layer7.loc[visible7].copy())
                    details7.append(dict(center=a7, target=b7, n_center=int(is_src7.sum()), n_target=int(is_dst7.sum()),
                        n_valid=int(valid_map7.sum()), n_cells_in_view=int(visible7.sum()),
                        n_center_in_view=int((is_src7 & visible7).sum()), n_target_in_view=int((is_dst7 & visible7).sum()),
                        n_links_in_view=int(local_links7.sum()), n_zero=int((valid_map7 & (dist_map7 == 0)).sum()), n_shown=len(take7)))
                tag7 = re.sub(r"[^\w-]+", "_", directions_map7[0][0] + "_to_" + directions_map7[0][1])
                stem7 = f"Fig7A_03_{partition_map7}_{tag7}{zoom_tag7}_" + ("both" if both7 else ("forward" if panels7[0] == directions_map7[0] else "reverse"))
                qc7 = dict(partition_id=partition_map7, panels=details7, scale_bar_um=float(bar7), rasterized_cells=bool(raster7), point_scale=point_scale7,
                    center_xy_um=mid7.tolist(), window_wh_um=[float(w7), float(h7)],
                    selection="Full partition search. Arrows show positive distances with both endpoints in view. "
                              "Even ranks by center ID. CSV includes every visible cell and its original match, if any.")
                save_nn_figure(fig, stem7, pd.concat(layers7, ignore_index=True), qc7, both7 or len(directions_map7) == 1)


# %% 7A.13  只读查看已保存的参数和统计表｜仅需先运行 7A.0，无需 X、距离矩阵或颜色表
import json
import h5py
import numpy as np
import pandas as pd
from pathlib import Path
try:
    from anndata.io import read_elem as _read7
except ImportError:
    from anndata.experimental import read_elem as _read7

view_file7 = MAIN_H5AD
if VIEW_H5AD_7A is not None:
    view_file7 = Path(VIEW_H5AD_7A).expanduser()
elif (OUT_M7 / "latest_7A.txt").is_file():
    subdir7 = (OUT_M7 / "latest_7A.txt").read_text(encoding="utf-8").strip()
    history7 = OUT_M7 / subdir7 / "tumor_spatial_nn.h5ad"
    if history7.is_file():
        view_file7 = history7

if not view_file7.is_file():
    raise FileNotFoundError(f"未找到 {view_file7}，请在 7A.0 指定已有的7A文件")
view_tables7 = {}
with h5py.File(view_file7, "r") as hf7:
    if "uns/spatial_nn" not in hf7:
        raise ValueError("文件没有7A结果，请核对 VIEW_H5AD_7A 或先完成 7A.0–7A.7")
    layer7_in = hf7["uns/spatial_nn"]
    view_params7 = json.loads(_read7(layer7_in["manifest_json"]))
    if (view_params7["run_id"] != _read7(layer7_in["run_id"])
            or any(view_params7[k] != _read7(layer7_in[k]) or view_params7[k] != _read7(hf7["uns/" + path])
                   for k, path in [("grid_id", "spatial_grid/grid_id"), ("region_run_id", "spatial_regions/run_id"),
                                   ("distance_run_id", "spatial_distance/run_id")])):
        raise ValueError("7A与上游结果版本不一致")
    view_shape7 = hf7["obsm/nearest_um"].shape
    if not (view_shape7 == hf7["obsm/nearest_target_row"].shape == (view_params7["n_obs"], len(view_params7["target_types"]))):
        raise ValueError("矩阵维度异常，请读取未筛选的存档")
    available_tables7 = [k for k in layer7_in if layer7_in[k].attrs.get("encoding-type") == "dataframe"]
    requested_tables7 = [VIEW_TABLES7A] if isinstance(VIEW_TABLES7A, str) else list(VIEW_TABLES7A)
    if not set(requested_tables7).issubset(available_tables7):
        raise KeyError(f"请在 VIEW_TABLES7A 中指定可用表名 {available_tables7}")
    for key7 in requested_tables7:
        view_tables7[key7] = _read7(layer7_in[key7]).reset_index(drop=True)
print("读取存档", view_file7.resolve(), "（模拟数据）" if view_params7.get("simulated", False) else "")
print("本轮输入", view_params7.get("input_7", "旧版未记录"), "本轮编号", view_params7["run_id"])
print("注释", view_params7["annotation"], "中心", view_params7["center_types"], "目标", view_params7["target_types"])
print("已计算 K", view_params7.get("k_values", [1]))
print("矩阵维度", view_shape7, "有效配对", view_params7["n_valid"], "零距离", view_params7["n_zero"],
      "并列", view_params7["n_ties"], "补充比例半径 µm", view_params7["radius_um"])
print("可选表", available_tables7)
for key7, frame7 in view_tables7.items():
    print(f"\n{key7}  共 {len(frame7)} 行")
    print(frame7.head(VIEW_ROWS_7A).to_string(index=False))
# 示例。只读查看两种 CAF → T 细胞的患者表。请按真实标签调整。
# p7 = view_tables7["patient_pairs"]
# p7.loc[p7.center_type.isin(["myoCAF", "iCAF"]) & p7.target_type.eq("T_cell"),
#        ["tech_std", "patient_id", "group", "center_type", "n_valid", "median_um", "target_density_mm2"]]
# 从指定历史文件继续第八部分时，请另行执行以下两行。
# import anndata as ad
# adata_sp = ad.read_h5ad(view_file7)
