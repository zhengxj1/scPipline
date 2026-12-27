# %% 7C.0  上皮距离的患者水平比较与细胞分布｜输入、输出、参数、分析内容及出图清单
# ───────────────────────────────────────────────────────────────────────
# 运行顺序   6B → 7A → 7B → 7C。7C.0–7C.5（含 7C.0a）算表并存档。继续运行 7C.6–7C.11 作图，含 7C.7a。
# 只改图     运行 7C.0、7C.0a、7C.6、7C.7、7C.7a 及所需图段。只查表用 7C.0、7C.0a 和 7C.12。
# 单独 CSV   指定 VLN_INPUT 和 FIGURES7C = ("violin",)，按只改图流程运行到 7C.7a，跳至 7C.11。
# 只改统计   修改本段后从 7C.0 开始，沿用 7B 的三列距离，无须重新找邻居。
# 依赖       与 7B 相同，另推荐 statsmodels。无 statsmodels 时使用 scipy.stats.false_discovery_control。
from pathlib import Path

# ① 输入。OUT 是分析项目根目录。独立运行时把它指向含 adata_sp.h5ad 的文件夹。
OUT = Path(globals().get("OUT", ".")).expanduser()
MAIN_H5AD = OUT / "adata_sp.h5ad"
INPUT_H5AD = None             # 优先内存 adata_sp，否则 MAIN_H5AD。强制读文件可填 MAIN_H5AD 或 7B 存档路径

# ② 输出。历史目录为 06_Directed_NN/stats_<编号>/。更改参数后从 7C.0 开始即可重复运行。
OUT_M7 = OUT / "06_Directed_NN"
UPDATE_MAIN_7C = True         # 成功后用本轮 H5AD 替换根目录通用文件。False 只存历史并更新内存
EXPORT_LEGACY_7C = True       # 附加 Distance_results/ 下按原稿方案命名的各套 CSV
VIEW_H5AD_7C = None           # 指定某轮 7C 存档用于重画或查表。默认按 latest_7C.txt 找最新 7C，再回退至主文件
VIEW_TABLES7C = ("comparison_qc", "patient", "pairwise")
VIEW_ROWS_7C = 6
FIGURE_DIR_7C = None          # 本轮默认随统计存档。独立重绘写入 redraw_7C_<编号>，也可另指定父目录

# ③ 统计参数。保留原始细胞大小写。CELLTYPE_KEY 只用于概览，三类上皮距离的定义已在 7B 固定。
CELLTYPE_KEY = None           # 自动选 celltype，若无则用 leiden2_l1
DISPLAY_KEY = None            # 默认 cellanno_l2，否则 CELLTYPE_KEY。请确认该列含所需的 CAF 亚型
TARGET_TYPES = ("myoCAF", "iCAF")  # 沿用原稿命名。这里是待比较的中心类型，参考为上皮
GROUP_ORDER = ["AC", "NEC", "Stemness"]
NICHE_KEY = "NICHES"          # 原始中心细胞 Niche。用像素标签时改为 "sa_niche"。None 只做总体比较
NE_MAPPING7C = {"AC": "non_NE", "NEC": "NE", "Stemness": "non_NE"}  # 只在缺 neuroendocrine_type 列时使用
RUN_CAF_COMPARISONS = True
MIN_SOURCE_CELLS = 10         # 每芯、中心类型、分层至少有这么多有效距离，原稿默认 10
MIN_REPLICATES = 3            # 每个比较组或完整配对的最少独立患者数
SUMMARY7C = "median"          # 原稿先取每个 core 的中位数，再取同一患者各合格 core 中位数。可选 mean
PAIRED7C = False              # AC、NEC、Stemness 默认独立。仅真实重复测量设计才置 True
COMPARE_SOURCES7C = True      # 各组内按同一患者配对比较两种来源细胞
SIMULATED7C = False           # 示例自动继承上游标记

# ④ 分析清单与输出。仅在中心细胞上分层，各层沿用 7B 同分区的上皮参考池。
# 7C.1    校验 7B 行序、距离、上皮身份、5A 掩膜、5B core 及临床信息。保留既有 NE 标注。
# 7C.2–4  class_nearest 用全部上皮 K1，class_raw 用全部上皮 K3 均值。
#         class_dbscan 和 NE_dbscan 用 5A 参考 K3 均值。dbscan 是兼容名称，以 5A 实际来源为准。
#         每方案按平台分别计算总体和分 Niche 结果。空 Niche 仅排除于分层，具名 Unassigned 单列。
#         组间默认 Kruskal–Wallis / 双侧 Mann–Whitney U，组内来源双侧配对 Wilcoxon。
#         按平台 × 方案 × 分层方式 × 检验类别进行 BH 校正，同一类的所有来源和 Niche 共同校正。
# 7C.5    保存 tumor_spatial_distance_stats.h5ad、manifest.json 及以下同名 CSV 表。
#         uns["spatial_distance_stats"] 含 spot、patient、omnibus、pairwise、source_pairwise、comparison_qc。
#         保留 7A、7B 结果，供第八、九部分使用。7C.12 可单独查表。
# ⑤ 出图清单。每图输出 PDF、600 dpi PNG、Source Data CSV 及 .qc.json。仅改图时无需重算统计。
# 7C.8    Fig7C_01 各类细胞的患者概览。无可用患者编号时仅描述 core。
# 7C.9    Fig7C_02 分组箱线图叠加患者点。7C.10 Fig7C_03 同组内来源亚型的配对患者图。
# 7C.11   Fig7C_04 逐细胞距离小提琴。仅描述分布，无细胞水平显著性检验。
MAKE_PLOTS_7C = True
SHOW_PLOTS = globals().get("SHOW_PLOTS", True)
FONT_FILES = globals().get("FONT_FILES", ())  # 如本机未安装 Arial / Helvetica，可填常规和粗体字体文件路径


# 7C.7–7C.11 图件参数。调整后仅读取已算好的 7B 距离和 7C 检验表，不改变统计结果。
FIGURES7C = ("overview", "groups", "paired", "violin")  # 仅重画小提琴图可设 ("violin",)
LABELS7C = {}                 # 仅缩短展示名，例如 {"T_cell": "T cell"}。取色仍用原始名称
SEED_PLOT7C = 42              # 控制散点横向抖动与小提琴图展示点抽样
# Fig7C_01 患者概览。默认分别展示原始上皮 K1 和 K3，保留原稿概览每芯门槛 1，与正式检验门槛独立。
OVERVIEW_KEYS7C = None        # 默认 CELLTYPE_KEY 和 DISPLAY_KEY 去重。可只填 ["celltype"]
OVERVIEW_METRICS7C = (0, 1)   # 0 全上皮 K1，1 全上皮 K3，2 仅 5A 参考上皮 K3
OVERVIEW_TYPES7C = "all"      # 也可指定 ["myoCAF", "iCAF"]，请同时选择匹配的注释列
OVERVIEW_STRATA7C = None      # 例 "NICHES" 或 "sa_niche"，按中心细胞标签分层
OVERVIEW_MIN7C = 1            # 每芯每种类型的最少有效细胞数
# Fig7C_02 组间箱线及散点图，Fig7C_03 同组内配对来源图。按所选方案展示已保存的 BH 结果。
STAT_SCHEMES7C = None         # None 全部方案。也可选 ["class_nearest", "class_raw", "class_dbscan", "NE_dbscan"]
STAT_NICHES7C = []            # 默认仅总体。None 附加所有 Niche，或 ["CN_01", "CN_02"] 附加指定层
SHOW_NS7C = False             # True 同时展示未达 0.05 的两两 BH 调整值。完整 p、q 在统计表中
# Fig7C_04 逐细胞小提琴。图内 n 为细胞数，不以单细胞作独立样本检验。
VLN_INPUT = None              # 默认使用 7C 存档。只画小提琴可指定原逐细胞 CSV / CSV.GZ、DataFrame 或 AnnData
VLN_DISTANCE = "distance_to_EPITHELIAL_um"  # 也可填另外两列的完整列名
VLN_TYPES = "all"             # 或 ["myoCAF", "iCAF"]
VLN_ANNOTATION = None         # 默认 DISPLAY_KEY，外部 CSV 可显式指定原注释列
VLN_GROUP = "class"           # None 合并临床组，按细胞类型展示
VLN_STRATIFY = None           # 例 "NICHES"、"sa_niche"，只改变中心细胞的分层
VLN_NICHES = None             # 例 ["CN_01"]。有名单且未填 VLN_STRATIFY 时使用 NICHES
VLN_SHOW_POINTS = False
VLN_MAX_POINTS = 800          # 每把琴最多展示的散点，None 显示全部。密度、四分位数按全部有效细胞计算
VLN_LOG1P = False             # True 在 log1p 空间绘制，刻度仍用 µm


print("输入", INPUT_H5AD if INPUT_H5AD is not None else
      ("内存 adata_sp" if globals().get("adata_sp") is not None else MAIN_H5AD.resolve()))
print("历史目录", OUT_M7.resolve(), "运行 7C.5 时更新根目录", UPDATE_MAIN_7C, MAIN_H5AD.resolve())
print("统计", TARGET_TYPES, GROUP_ORDER, "分层", NICHE_KEY, "芯内及患者内", SUMMARY7C)
print("出图清单", FIGURES7C if MAKE_PLOTS_7C else "跳过")


# %% 7C.0a  本节共用的读档和核对工具，所有常改参数集中在 7C.0
from hashlib import sha256
from importlib import metadata
from copy import copy as _copy7c
from tempfile import TemporaryDirectory
from uuid import uuid4
import json
import platform
import warnings
import shutil
import anndata as ad
import h5py
import numpy as np
import pandas as pd
from matplotlib.colors import is_color_like, to_hex
try:
    from anndata.io import read_elem as _read7c
except ImportError:
    from anndata.experimental import read_elem as _read7c

def _archive7c():
    if VIEW_H5AD_7C is not None:
        return Path(VIEW_H5AD_7C).expanduser()
    index_file = OUT_M7 / "latest_7C.txt"
    if index_file.is_file():
        f = OUT_M7 / index_file.read_text(encoding="utf-8").strip() / "tumor_spatial_distance_stats.h5ad"
        if f.is_file():
            return f
    return MAIN_H5AD

def _frame7c(obs, xy, cores, epi, distance_run, region_run, grid_id, ne_map, paired):
    # 计算与重画共用相同的细胞、参考池与患者判定。只复制实际用到的 obs 列。
    if (epi.get("stage") != "7B" or epi["distance_run_id"] != distance_run or epi["region_run_id"] != region_run
            or epi["grid_id"] != grid_id or not obs.index.is_unique or not np.array_equal(epi["cell_ids"], obs.index)):
        raise ValueError("7B 的上游版本或细胞顺序已变化。请载入完整 7B 存档，或用当前 6B 重算 7B")
    cfg = json.loads(epi["manifest_json"])
    cols = list(epi["distance_cols"])
    if len(cols) != 3 or not set(cols).issubset(obs.columns):
        raise KeyError("7B 三列上皮距离不完整")
    ref = obs[cfg["epithelial_key"]].astype("string").str.strip().str.upper().eq(
        str(cfg["epithelial_type"]).strip().upper()).fillna(False).to_numpy(dtype=bool)
    h = sha256(np.ascontiguousarray(xy, dtype="<f8").tobytes())
    h.update(pd.util.hash_pandas_object(obs[["sa_partition", "sa_in_tissue", "sa_tumor_reference"]],
        index=True).to_numpy(dtype="<u8").tobytes())
    h.update(ref.tobytes())
    dist_hash = sha256(pd.util.hash_pandas_object(obs[cols], index=True).to_numpy(dtype="<u8").tobytes()).hexdigest()
    if (h.hexdigest() != cfg["spatial_sha256"] or dist_hash != cfg["distance_sha256"]
            or not np.array_equal(obs["sa_tumor_reference"], obs[cols[2] + "_reference_mask"])):
        raise ValueError("7B 的坐标、分区、组织、上皮身份、5A 掩膜或距离列已变更。请先核对并重算 7B")
    fields = ["sa_partition", "sa_core_uid", "tech_std", "patient_id", "class", "neuroendocrine_type",
              "sa_in_tissue", "NICHES", "sa_niche", CELLTYPE_KEY, DISPLAY_KEY, NICHE_KEY, *cols,
              *(OVERVIEW_KEYS7C or []), OVERVIEW_STRATA7C, VLN_GROUP, VLN_ANNOTATION, VLN_STRATIFY]
    d = obs[list(dict.fromkeys(k for k in fields if k in obs))].copy(deep=False)
    core = cores.set_index("core_uid", verify_integrity=True)
    order = core.index.get_indexer(d.sa_core_uid)
    if np.any(order < 0):
        raise ValueError("存在 5B 未登记的 core")
    for key, saved in (("tech_std", "tech_std"), ("patient_id", "patient_id"), ("class", "group")):
        values = core[saved].astype("string").fillna("").str.strip().to_numpy(dtype=object)[order]
        if key in d:
            current = d[key].astype("string").fillna("").str.strip().to_numpy(dtype=object)
            if np.any((current != "") & (current != values)):
                raise ValueError(f"{key} 与 5B 的 core 信息不一致，请先核实上游临床信息")
        d[key] = values
    if "neuroendocrine_type" not in d:
        d["neuroendocrine_type"] = d["class"].map(ne_map)
    d["neuroendocrine_type"] = d.neuroendocrine_type.astype("string").str.strip().fillna("").astype(object)
    d["poolable7c"] = (core.coverage_status.isin(["single_partition", "confirmed_disjoint"])
                       & core.tissue_mm2.gt(0)).fillna(False).to_numpy(dtype=bool)[order]
    d["patient_ok7c"] = d.poolable7c & d.patient_id.ne("")
    if not paired:
        by_id = [d.tech_std, d.patient_id]
        for key in ("class", "neuroendocrine_type"):
            conflict = d[key].replace("", np.nan).groupby(by_id, observed=True).transform("nunique").gt(1)
            d["patient_ok7c"] = d.patient_ok7c & ~conflict
    return d, cols, cfg

def _signature7c(frame, keys):
    # 统一类别型和字符串的存储形式，使写盘前后的标签指纹可比较。
    hash_obj = sha256()
    for key in dict.fromkeys(keys):
        if key:
            col = frame[key].astype("string").fillna("").str.strip().astype(object)
            hash_obj.update(pd.util.hash_pandas_object(col, index=True).to_numpy(dtype="<u8").tobytes())
    return hash_obj.hexdigest()


# %% 7C.1  从 7B 接续，核对临床分组、5A 参考细胞和分区版本
input_path7c = None
if INPUT_H5AD is None and globals().get("adata_sp") is not None:
    source7c = adata_sp
else:
    input_path7c = MAIN_H5AD if INPUT_H5AD is None else Path(INPUT_H5AD).expanduser()
    if not input_path7c.is_file():
        raise FileNotFoundError(f"未找到 {input_path7c}，请在 7C.0 核对 OUT 或 INPUT_H5AD")
    source7c = ad.read_h5ad(input_path7c)
if source7c.is_view or source7c.isbacked:
    raise ValueError("请使用完整的非 backed 内存对象")
if "spatial_epithelial" not in source7c.uns:
    raise ValueError("当前对象还没有 7B。请先运行 7B.0–7B.5")
epi7c = source7c.uns["spatial_epithelial"]
reg7c = source7c.uns["spatial_regions"]
bands7c = source7c.uns["spatial_distance"]
nn7c = source7c.uns.get("spatial_nn")
if nn7c is None:
    warnings.warn("未发现 7A。可独立完成 7C，进入第八、九部分前需在同一对象补跑 7A")
elif (nn7c["distance_run_id"] != bands7c["run_id"] or not np.array_equal(nn7c["cell_ids"], source7c.obs_names)):
    raise ValueError("7A 已与当前 6B 或细胞行序不一致，请核实输入")
CELLTYPE_KEY = CELLTYPE_KEY or ("celltype" if "celltype" in source7c.obs else "leiden2_l1")
DISPLAY_KEY = DISPLAY_KEY or ("cellanno_l2" if "cellanno_l2" in source7c.obs else CELLTYPE_KEY)
for field7c in (CELLTYPE_KEY, DISPLAY_KEY, NICHE_KEY):
    if field7c and field7c not in source7c.obs:
        raise KeyError(f"找不到 {field7c}，请检查 7C.0 中的注释列名")
d7c, distance_cols7c, cfg7b_7c = _frame7c(source7c.obs, source7c.obsm["spatial_um"], reg7c["core_summary"],
    epi7c, bands7c["run_id"], reg7c["run_id"], source7c.uns["spatial_grid"]["grid_id"], NE_MAPPING7C, PAIRED7C)
simulated7c = bool(SIMULATED7C or cfg7b_7c.get("simulated") or source7c.uns.get("demo9", False))
if not globals().get("color_maping"):
    color_maping = cfg7b_7c.get("color_maping") or source7c.uns.get("color_maping") or {}
if not isinstance(color_maping, dict):
    raise TypeError("color_maping 需为项目中的类别颜色字典")
palette7c_saved = {str(k): (v if isinstance(v, str) else to_hex(v, keep_alpha=True))
                   for k, v in color_maping.items() if is_color_like(v)}
used_keys7c = ["sa_core_uid", "tech_std", "patient_id", "class", "neuroendocrine_type", CELLTYPE_KEY,
               DISPLAY_KEY, NICHE_KEY, "poolable7c", "patient_ok7c"]
signature7c = _signature7c(d7c, used_keys7c)
input_versions7c = (epi7c["run_id"], reg7c["run_id"], bands7c["run_id"])
print("中心注释", DISPLAY_KEY, "原始上皮定义", cfg7b_7c["epithelial_key"], cfg7b_7c["epithelial_type"],
      "5A 参考来源", cfg7b_7c["reference_source"])
print("core 及患者可用性", d7c.drop_duplicates("sa_core_uid").groupby(
      ["tech_std", "class"], observed=True).agg(cores=("sa_core_uid", "size"),
      poolable=("poolable7c", "sum"), core_with_patient=("patient_ok7c", "sum")).to_string())
settings7c = (CELLTYPE_KEY, DISPLAY_KEY, tuple(TARGET_TYPES), tuple(GROUP_ORDER), NICHE_KEY, MIN_SOURCE_CELLS,
              MIN_REPLICATES, SUMMARY7C, PAIRED7C, COMPARE_SOURCES7C, RUN_CAF_COMPARISONS, dict(NE_MAPPING7C))


# %% 7C.2  比较设计｜保留原稿四种比较及不分层、按 Niche 分层两个范围
from itertools import combinations
import json
import warnings
from scipy.stats import kruskal, mannwhitneyu, wilcoxon, friedmanchisquare
try:
    from statsmodels.stats.multitest import multipletests as _multipletests7c
except ImportError:
    from scipy.stats import false_discovery_control as _bh7c
    _multipletests7c = None

# 旧标签 dbscan 仅用于兼容。第三列严格沿用 7B 已核实的 5A 上皮参考集合。
design7c = [
    ("class_nearest", distance_cols7c[0], "class"),
    ("class_raw",     distance_cols7c[1], "class"),
    ("class_dbscan",  distance_cols7c[2], "class"),
    ("NE_dbscan",     distance_cols7c[2], "neuroendocrine_type"),
]
if any(isinstance(v, (bool, np.bool_)) or not isinstance(v, (int, np.integer)) or v < 1
       for v in (MIN_SOURCE_CELLS, MIN_REPLICATES)):
    raise ValueError("每芯最少有效中心数、每组或每对最少患者数均须为正整数")
if SUMMARY7C not in ("median", "mean"):
    raise ValueError("SUMMARY7C 可选 median 或 mean")
groups7c = [str(g).strip() for g in GROUP_ORDER]
if len(groups7c) < 2 or not all(groups7c) or len(set(groups7c)) != len(groups7c):
    raise ValueError("GROUP_ORDER 至少应含两个不重复且非空的临床组名")
if NICHE_KEY is not None and NICHE_KEY not in d7c:
    raise KeyError(f"找不到 {NICHE_KEY}，请指定实际 Niche 列，或将 NICHE_KEY 设为 None 只做总体分析")
if PAIRED7C:
    warnings.warn("已选择跨组配对设计。仅重复测量同一患者时适用，各检验均按患者 ID 取完整配对。")
for key7c in ("sa_in_tissue", "poolable7c", "patient_ok7c"):
    if not pd.api.types.is_bool_dtype(d7c[key7c]) or d7c[key7c].isna().any():
        raise ValueError(f"{key7c} 必须是无缺失的布尔列")
for col7c in distance_cols7c:
    if pd.api.types.is_bool_dtype(d7c[col7c]) or not pd.api.types.is_numeric_dtype(d7c[col7c]):
        raise TypeError(f"{col7c} 必须为数值距离列")
    z7c = d7c[col7c].to_numpy(dtype=float, na_value=np.nan)
    if np.isinf(z7c).any() or (z7c < 0).any():
        raise ValueError(f"{col7c} 含无穷大或负值，请核对 7B")
del z7c

# 沿用原注释的大小写和 TARGET_TYPES 的顺序。缺少 CAF 亚型时跳过该项，绝不把 Fibroblast 改作 CAF。
requested7c = [TARGET_TYPES] if isinstance(TARGET_TYPES, str) else list(TARGET_TYPES)
requested7c = [str(v).strip().casefold() for v in requested7c]
if len(set(requested7c)) != len(requested7c) or not all(requested7c):
    raise ValueError("TARGET_TYPES 有空名或重复名称")
labels7c = d7c[DISPLAY_KEY].astype("string").str.strip().fillna("")
present7c = [v for v in labels7c.unique() if v and v.casefold() != "unknown"]
lookup7c = {v.casefold(): v for v in present7c}
if len(lookup7c) != len(present7c):
    raise ValueError(f"{DISPLAY_KEY} 含仅大小写不同的细胞类型，请先核对")
sources7c = [lookup7c[k] for k in requested7c if k in lookup7c]
if RUN_CAF_COMPARISONS and len(sources7c) < len(requested7c):
    warnings.warn(f"{DISPLAY_KEY} 中未匹配 {sorted(set(requested7c) - set(lookup7c))}，这些类型不会进入比较")
# 每个 core 必须对应唯一患者和分组。配对设计只允许同一个患者有分属不同组的多个 core。
identity7c = d7c[["tech_std", "sa_core_uid", "patient_id", "class", "neuroendocrine_type"]].drop_duplicates().copy()
for k7c in identity7c:
    identity7c[k7c] = identity7c[k7c].astype("string").fillna("").str.strip()
identity7c = identity7c.drop_duplicates()
if identity7c[["tech_std", "sa_core_uid"]].eq("").any().any() or identity7c.duplicated(["tech_std", "sa_core_uid"]).any():
    raise ValueError("同一平台的 core 编号缺失，或同一个 core 存在冲突的患者编号或组别")
other_groups7c = sorted(set(identity7c["class"]) - set(groups7c) - {""})
if RUN_CAF_COMPARISONS and other_groups7c:
    warnings.warn(f"临床组比较只包含 GROUP_ORDER 中的组别，已标记其他组 {other_groups7c}。请核对 7C.0")
platforms7c = sorted(identity7c["tech_std"].unique())
# 摘取一次待分析中心，后续不重复扫描完整表达矩阵。每个平台独立分析。
select7c = d7c["sa_in_tissue"].to_numpy() & labels7c.isin(sources7c).to_numpy() & bool(RUN_CAF_COMPARISONS)
cols7c = ["tech_std", "sa_core_uid", "patient_id", "class", "neuroendocrine_type", "poolable7c", "patient_ok7c",
          *distance_cols7c] + ([NICHE_KEY] if NICHE_KEY is not None else [])
source_cells7c = d7c.loc[select7c, cols7c].copy()
source_cells7c["source_type"] = labels7c.loc[select7c].to_numpy(dtype=object)
for k7c in ("poolable7c", "patient_ok7c"):
    source_cells7c[k7c] = source_cells7c[k7c].astype(bool)
for k7c in ["tech_std", "sa_core_uid", "patient_id", "class", "neuroendocrine_type"] + ([NICHE_KEY] if NICHE_KEY else []):
    source_cells7c[k7c] = source_cells7c[k7c].astype("string").str.strip().fillna("").astype(object)
print("专项比较", RUN_CAF_COMPARISONS, "注释", DISPLAY_KEY, "中心", sources7c, "平台", platforms7c)
print("每芯最少有效细胞", MIN_SOURCE_CELLS, "最少患者数", MIN_REPLICATES, "芯内与患者内汇总", SUMMARY7C)


# %% 7C.3  复用原稿的患者水平比较｜逐方向汇总，按实际配对 ID 检验并分别校正
# 每个 source、core、分层内须同时满足中心数和有效距离数下限。患者内各合格 core 等权。
# 组间非配对检验用 Kruskal–Wallis 或双侧 Mann–Whitney U。配对用 Friedman 或双侧 Wilcoxon。
# 同组两个来源亚型始终仅用同一患者的匹配数据。未满足门槛的 p 及校正 p 均保留缺失。
def compare_distance_groups(data, distance_col, group_key, stratify_key, group_order, sources,
                            min_source_cells, min_replicates, summary="median", paired=False,
                            compare_sources_within_group=True):
    frame = data[["source_type", "sa_core_uid", "patient_id", "poolable7c", "patient_ok7c", group_key, distance_col]].copy()
    frame = frame.rename(columns={"sa_core_uid": "spot", group_key: "group", distance_col: "distance_um"})
    frame["niche"] = data[stratify_key] if stratify_key else "ALL"
    frame = frame.loc[frame.niche.ne("")]  # 原稿分层时排除空 Niche。总体分析保留这些中心
    spot = frame.groupby(["source_type", "spot", "patient_id", "group", "niche"], observed=True, sort=True).agg(
        n_source=("distance_um", "size"), n_valid=("distance_um", "count"),
        median_distance_um=("distance_um", "median"), mean_distance_um=("distance_um", "mean"),
        poolable=("poolable7c", "all"), patient_ok=("patient_ok7c", "all")).reset_index()
    # 若显式指定配对设计，允许同一患者的不同合格芯来自不同组。患者 ID 不能缺失。
    spot["status"] = np.select([
        ~spot.poolable, spot.patient_id.eq(""), spot.group.eq(""), ~spot.group.isin(group_order),
        ~spot.patient_ok & (not paired), spot.n_source.lt(min_source_cells), spot.n_valid.lt(min_source_cells)],
        ["not_poolable", "missing_patient", "missing_group", "unplanned_group", "patient_conflict",
         "too_few_source", "too_few_valid"], default="ok")
    spot["pass_qc"] = spot.status.eq("ok")
    passed = spot.loc[spot.pass_qc]
    patient = passed.groupby(["source_type", "patient_id", "group", "niche"], observed=True, sort=True).agg(
        distance_um=(f"{summary}_distance_um", summary), n_spots=("spot", "nunique"),
        n_source=("n_source", "sum"), n_valid=("n_valid", "sum")).reset_index()
    if not paired and patient.groupby("patient_id", observed=True).group.nunique().gt(1).any():
        raise ValueError(f"同一患者跨多个 {group_key} 组，请先核对分组与配对设计")
    if patient.duplicated(["source_type", "patient_id", "group", "niche"]).any():
        raise ValueError("同一患者在一个来源类型、临床组及 Niche 内出现重复记录")

    omnibus, pairwise, source_pairwise = [], [], []
    for (source, niche), d in patient.groupby(["source_type", "niche"], sort=True, observed=True):
        vectors = {g: d.loc[d.group.eq(g), "distance_um"].to_numpy(float) for g in group_order}
        wide = d.pivot(index="patient_id", columns="group", values="distance_um").reindex(columns=group_order)
        counts = {g: len(v) for g, v in vectors.items()}
        n_comp = np.nan
        p = np.nan
        if paired:
            test = "Friedman paired" if len(group_order) > 2 else "Wilcoxon paired"
            full = wide.dropna().to_numpy(float)
            n_comp = len(full)
            if n_comp >= min_replicates:
                if (np.ptp(full, axis=1) == 0).all():
                    p = 1.0
                elif len(group_order) == 2:
                    p = float(wilcoxon(full[:, 1] - full[:, 0], alternative="two-sided").pvalue)
                else:
                    p = float(friedmanchisquare(*full.T).pvalue)
        else:
            test = "Kruskal-Wallis" if len(group_order) > 2 else "Mann-Whitney U"
            if min(counts.values()) >= min_replicates:
                if np.ptp(np.concatenate(list(vectors.values()))) == 0:
                    p = 1.0
                elif len(group_order) == 2:
                    p = float(mannwhitneyu(*vectors.values(), alternative="two-sided").pvalue)
                else:
                    p = float(kruskal(*vectors.values()).pvalue)
        # 保留预先声明的全部组。若某组未达门槛，三组总体检验不会被改作两组检验。
        omnibus.append(dict(source_type=source, niche=niche, test=test, n_complete=n_comp, p_raw=p,
                            n_by_group_json=json.dumps(counts, ensure_ascii=False),
                            **{f"n_{g}": n for g, n in counts.items() if "/" not in g and g != "complete"}))
        for g1, g2 in combinations(group_order, 2):
            if paired:
                x, y = wide[[g1, g2]].dropna().to_numpy(float).T
            else:
                x, y = vectors[g1], vectors[g2]
            p = np.nan
            if min(len(x), len(y)) >= min_replicates:
                if paired:
                    p = 1.0 if np.all(y == x) else float(wilcoxon(y - x, alternative="two-sided").pvalue)
                else:
                    p = 1.0 if np.ptp(np.r_[x, y]) == 0 else float(mannwhitneyu(x, y, alternative="two-sided").pvalue)
            m1 = float(np.median(x)) if len(x) else np.nan
            m2 = float(np.median(y)) if len(y) else np.nan
            pairwise.append(dict(source_type=source, niche=niche, group1=g1, group2=g2, n1=len(x), n2=len(y),
                                 median1=m1, median2=m2, delta_median_um=m2 - m1,
                                 median_paired_delta_um=float(np.median(y - x)) if paired and len(x) else np.nan,
                                 test="Wilcoxon paired" if paired else "Mann-Whitney U", p_raw=p))
    if compare_sources_within_group and len(sources) > 1:
        for niche, d in patient.groupby("niche", observed=True, sort=True):
            for group in group_order:
                wide = d.loc[d.group.eq(group)].pivot(index="patient_id", columns="source_type", values="distance_um")
                for s1, s2 in combinations(sources, 2):
                    x, y = wide.reindex(columns=[s1, s2]).dropna().to_numpy(float).T
                    p = np.nan
                    if len(x) >= min_replicates:
                        p = 1.0 if np.all(y == x) else float(wilcoxon(y - x, alternative="two-sided").pvalue)
                    source_pairwise.append(dict(niche=niche, group=group, source1=s1, source2=s2,
                        n_matched_patients=len(x), median_source1_um=float(np.median(x)) if len(x) else np.nan,
                        median_source2_um=float(np.median(y)) if len(y) else np.nan,
                        median_paired_delta_um=float(np.median(y - x)) if len(x) else np.nan,
                        test="Wilcoxon paired", p_raw=p))

    results = dict(spot=spot, patient=patient,
        omnibus=pd.DataFrame(omnibus, columns=["source_type", "niche", "test", "n_complete", "p_raw", "n_by_group_json",
            *[f"n_{g}" for g in group_order if "/" not in g and g != "complete"]]),
        pairwise=pd.DataFrame(pairwise, columns=["source_type", "niche", "group1", "group2", "n1", "n2", "median1",
            "median2", "delta_median_um", "median_paired_delta_um", "test", "p_raw"]),
        source_pairwise=pd.DataFrame(source_pairwise, columns=["niche", "group", "source1", "source2", "n_matched_patients",
            "median_source1_um", "median_source2_um", "median_paired_delta_um", "test", "p_raw"]))
    # 每个平台 × 分析方案内，总体、组间两两、组内亚型三类检验分别 BH 校正。
    # 与原稿相同，同一表内全部 Niche 与来源共同校正，仅使用有效 p。
    for tab in (results["omnibus"], results["pairwise"], results["source_pairwise"]):
        raw = tab.p_raw.to_numpy(dtype=float)
        valid = np.isfinite(raw)
        adjusted = np.full(len(tab), np.nan)
        if valid.any():
            adjusted[valid] = (_multipletests7c(raw[valid], method="fdr_bh")[1] if _multipletests7c is not None
                               else _bh7c(raw[valid], method="bh"))
        tab["fdr_n"] = int(valid.sum())
        tab["p_adj"] = adjusted
        tab["status"] = np.where(valid, "ok", "insufficient_n")
        tab["significance"] = np.select([~valid, adjusted < .001, adjusted < .01, adjusted < .05],
                                        ["NA", "***", "**", "*"], default="ns")
    return results


# %% 7C.4  分平台运行各方案，合并质控表、患者表、三类检验表与执行记录
# 方向约定为第二项减第一项。delta_median_um 是两组中位数之差，median_paired_delta_um 是配对差值的中位数。
frames7c = {k: [] for k in ("spot", "patient", "omnibus", "pairwise", "source_pairwise")}
qc_rows7c = []
for tech7c in platforms7c:
    cells7c = source_cells7c.loc[source_cells7c.tech_std.eq(tech7c)]
    for tag7c, dist7c, gkey7c in design7c:
        order7c = groups7c if gkey7c == "class" else ["NE", "non_NE"]
        for strat7c in ([None, NICHE_KEY] if NICHE_KEY is not None else [None]):
            name7c = tag7c + ("_By_Niche" if strat7c else "_No_Niche")
            info7c = dict(analysis=name7c, tech_std=tech7c, distance_col=dist7c, group_key=gkey7c,
                          stratify_key=strat7c or "", annotation=DISPLAY_KEY)
            result7c = compare_distance_groups(cells7c, dist7c, gkey7c, strat7c, order7c, sources7c,
                MIN_SOURCE_CELLS, MIN_REPLICATES, SUMMARY7C, PAIRED7C, COMPARE_SOURCES7C)
            for key7c, tab7c in result7c.items():
                for col7c, value7c in reversed(list(info7c.items())):
                    tab7c.insert(0, col7c, value7c)
                frames7c[key7c].append(tab7c)
            spot7c, patient7c = result7c["spot"], result7c["patient"]
            status7c = ("disabled" if not RUN_CAF_COMPARISONS else "no_source" if cells7c.empty
                        else "no_eligible_patient" if patient7c.empty else "ok")
            qc_rows7c.append(dict(**info7c, status=status7c, n_cells=len(cells7c),
                n_missing_niche=int(cells7c[strat7c].eq("").sum()) if strat7c else 0,
                n_spot_strata=len(spot7c), n_passing=int(spot7c.pass_qc.sum()), n_patients=patient7c.patient_id.nunique(),
                n_omnibus=int(result7c["omnibus"].p_raw.notna().sum()),
                n_pairwise=int(result7c["pairwise"].p_raw.notna().sum()),
                n_source_pairwise=int(result7c["source_pairwise"].p_raw.notna().sum())))
tables7c = {}
for key7c, chunks7c in frames7c.items():
    filled7c = [tab for tab in chunks7c if not tab.empty]
    tables7c[key7c] = pd.concat(filled7c or chunks7c, ignore_index=True)
tables7c["comparison_qc"] = pd.DataFrame(qc_rows7c)
print(tables7c["comparison_qc"][["analysis", "tech_std", "status", "n_patients", "n_omnibus",
      "n_pairwise", "n_source_pairwise"]].to_string(index=False))
print("患者级比较保留全部可用观测，不移除离群值。各检验的有效人数与校正检验数详见对应结果表。")


# %% 7C.5  六张统计表写入 adata_sp 与本轮目录，回读检查后再更新根目录
if (input_versions7c != tuple(source7c.uns[k]["run_id"] for k in ("spatial_epithelial", "spatial_regions", "spatial_distance"))
        or settings7c != (CELLTYPE_KEY, DISPLAY_KEY, tuple(TARGET_TYPES), tuple(GROUP_ORDER), NICHE_KEY, MIN_SOURCE_CELLS,
              MIN_REPLICATES, SUMMARY7C, PAIRED7C, COMPARE_SOURCES7C, RUN_CAF_COMPARISONS, dict(NE_MAPPING7C))):
    raise ValueError("参数或上游版本已改变，请从 7C.0 重新运行")
check_d7c, _, _ = _frame7c(source7c.obs, source7c.obsm["spatial_um"], reg7c["core_summary"],
    epi7c, bands7c["run_id"], reg7c["run_id"], source7c.uns["spatial_grid"]["grid_id"], NE_MAPPING7C, PAIRED7C)
if _signature7c(check_d7c, used_keys7c) != signature7c:
    raise ValueError("临床信息或细胞标签已改变，请从 7C.0 重新运行")
del check_d7c
run_id7c = uuid4().hex
OUT_7C = OUT_M7 / f"stats_{run_id7c[:8]}"
if OUT_7C.exists():
    OUT_7C = OUT_M7 / f"stats_{run_id7c[:8]}_{uuid4().hex[:8]}"
NN_FILE_7C = OUT_7C / "tumor_spatial_distance_stats.h5ad"
new_obs7c = source7c.obs.copy(deep=False)
derived_ne7c = "neuroendocrine_type" not in new_obs7c
if derived_ne7c:
    new_obs7c["neuroendocrine_type"] = pd.Categorical(d7c.neuroendocrine_type.replace("", np.nan))
layer7c = dict(stage="7C", run_id=run_id7c, epithelial_run_id=epi7c["run_id"], grid_id=epi7c["grid_id"],
    segmentation_id=epi7c["segmentation_id"], region_run_id=reg7c["run_id"], distance_run_id=bands7c["run_id"])
manifest7c = dict(**layer7c, input_7c="memory" if input_path7c is None else str(input_path7c.resolve()),
    output_7c=str(OUT_7C.resolve()), archive_subdir=OUT_7C.name, update_main_7c=bool(UPDATE_MAIN_7C),
    nn_run_id=None if nn7c is None else nn7c["run_id"], export_legacy=bool(EXPORT_LEGACY_7C),
    n_obs=source7c.n_obs, annotation=DISPLAY_KEY, celltype_key=CELLTYPE_KEY, sources=sources7c,
    target_types=[TARGET_TYPES] if isinstance(TARGET_TYPES, str) else list(TARGET_TYPES),
    group_order=groups7c, niche_key=NICHE_KEY, ne_mapping=NE_MAPPING7C, derived_ne=derived_ne7c,
    min_source_cells=int(MIN_SOURCE_CELLS), min_replicates=int(MIN_REPLICATES), summary=SUMMARY7C,
    paired=bool(PAIRED7C), compare_sources=bool(COMPARE_SOURCES7C), comparisons=bool(RUN_CAF_COMPARISONS),
    analysis_plan=design7c, reference_source=cfg7b_7c["reference_source"], distance_cols=distance_cols7c,
    statistics="Independent KW/MWU or paired Friedman/Wilcoxon. Source comparisons paired within patient.",
    adjustment="BH by technology, analysis (including overall vs stratified), and table across valid p-values.",
    aggregation="Within core first, then equal-weight eligible cores within patient, separately per platform.",
    missing="No distance imputation. No outlier removal. Insufficient patient counts give missing p and q.",
    checked_fields=used_keys7c, labels_sha256=signature7c, tables=list(tables7c), rows={k: len(v) for k,v in tables7c.items()},
    color_maping=palette7c_saved, simulated=simulated7c,
    versions={"python": platform.python_version(), **{p: metadata.version(p) for p in
        ["anndata","numpy","pandas","scipy","matplotlib","h5py"] + (["statsmodels"] if _multipletests7c is not None else [])}})
manifest_json7c = json.dumps(manifest7c, ensure_ascii=False, indent=2)
layer7c["manifest_json"] = manifest_json7c
for key7c, table7c in tables7c.items():
    tmp_table7c = table7c.copy()
    tmp_table7c.index = tmp_table7c.index.astype(str)
    for col7c in tmp_table7c.select_dtypes(include=["object","string"]):
        tmp_table7c[col7c] = pd.Categorical(tmp_table7c[col7c])
    layer7c[key7c] = tmp_table7c
new_uns7c = dict(source7c.uns)
new_uns7c["spatial_distance_stats"] = layer7c
if simulated7c:
    new_uns7c["demo9"] = True
legacy7c = dict(spot="spot_distances_QC.csv", patient="patient_distances.csv", omnibus="Distance_KW_FDR.csv",
                pairwise="Distance_group_pairwise_FDR.csv", source_pairwise="Distance_source_pairwise_FDR.csv")
# 兼容原稿中的交互结果名。分平台的结果通过 tech_std 区分。
comparisons7c = {name: {k: tables7c[k].loc[tables7c[k].analysis.eq(name)].reset_index(drop=True)
                        for k in legacy7c} for name in tables7c["comparison_qc"].analysis.unique()}
res_class_niche = comparisons7c.get("class_raw_By_Niche")
res_class_all = comparisons7c.get("class_raw_No_Niche")
res_ne_niche = comparisons7c.get("NE_dbscan_By_Niche")
cell_distance_results = dict(nearest={"EPITHELIAL":distance_cols7c[0]}, raw={"EPITHELIAL":distance_cols7c[1]},
    dbscan={"EPITHELIAL":distance_cols7c[2]}, qc_near=epi7c["qc_epithelial_k1_raw"],
    qc_raw=epi7c["qc_epithelial_k3_raw"], qc_db=epi7c["qc_epithelial_k3_dbscan"], views={}, comparisons=comparisons7c)
colmap_raw, colmap_db = cell_distance_results["raw"], cell_distance_results["dbscan"]
qc_raw, qc_db = cell_distance_results["qc_raw"], cell_distance_results["qc_db"]

OUT_M7.mkdir(parents=True, exist_ok=True)
draft7c = _copy7c(source7c)
try:
    draft7c.obs = new_obs7c.copy(deep=False)
    draft7c.var = source7c.var.copy(deep=False)
    draft7c.uns = new_uns7c
    if source7c.raw is not None:
        draft7c.raw = ad.AnnData(X=source7c.raw.X, obs=pd.DataFrame(index=source7c.obs_names),
                                var=source7c.raw.var.copy(deep=False), varm=dict(source7c.raw.varm))
    with TemporaryDirectory(dir=OUT_M7) as tmp7c:
        pending7c = Path(tmp7c) / OUT_7C.name
        pending7c.mkdir()
        for key7c, tab7c in tables7c.items():
            tab7c.to_csv(pending7c / f"{key7c}.csv", index=False, na_rep="NA")
        if EXPORT_LEGACY_7C:
            for name7c, result7c in comparisons7c.items():
                folder7c = pending7c / "Distance_results" / name7c
                folder7c.mkdir(parents=True)
                for key7c, tab7c in result7c.items():
                    tab7c.to_csv(folder7c / legacy7c[key7c], index=False, na_rep="NA")
        (pending7c / "manifest.json").write_text(manifest_json7c, encoding="utf-8")
        saved7c = pending7c / NN_FILE_7C.name
        if hasattr(getattr(ad, "settings", None), "allow_write_nullable_strings"):
            with ad.settings.override(allow_write_nullable_strings=True):
                draft7c.write_h5ad(saved7c, compression="gzip")
        else:
            draft7c.write_h5ad(saved7c, compression="gzip")
        with h5py.File(saved7c, "r") as hf7c:
            check7c = hf7c["uns/spatial_distance_stats"]
            if (_read7c(check7c["run_id"]) != run_id7c
                    or _read7c(hf7c["uns/spatial_epithelial/run_id"]) != epi7c["run_id"]
                    or any(len(_read7c(check7c[k])) != len(v) for k,v in tables7c.items())
                    or (nn7c is not None and (_read7c(hf7c["uns/spatial_nn/run_id"]) != nn7c["run_id"]
                        or hf7c["obsm/nearest_um"].shape != hf7c["obsm/nearest_target_row"].shape))):
                raise OSError("统计表或上游校验失败，未更新根目录文件")
        pending7c.rename(OUT_7C)
        if UPDATE_MAIN_7C:
            with TemporaryDirectory(dir=MAIN_H5AD.parent) as tmp_root7c:
                tmp_main7c = Path(tmp_root7c) / MAIN_H5AD.name
                shutil.copyfile(NN_FILE_7C, tmp_main7c)
                if tmp_main7c.stat().st_size != NN_FILE_7C.stat().st_size:
                    raise OSError(f"复制不完整，原主文件未替换。本轮存档位于 {NN_FILE_7C}")
                tmp_main7c.replace(MAIN_H5AD)
        try:
            index7c = Path(tmp7c) / "latest_7C.txt"
            index7c.write_text(OUT_7C.name, encoding="utf-8")
            index7c.replace(OUT_M7 / "latest_7C.txt")
        except OSError as exc:
            warnings.warn(f"历史已保存。索引写入失败，可在 VIEW_H5AD_7C 指定 {NN_FILE_7C}。{exc}")
    source7c.obs = new_obs7c
    source7c.uns = new_uns7c
    adata_sp = source7c
finally:
    del draft7c, new_obs7c, new_uns7c
print("历史文件", NN_FILE_7C.resolve(), "统计表行数", manifest7c["rows"])
print("已同步更新" if UPDATE_MAIN_7C else "保持原样", MAIN_H5AD.resolve())


# %% 7C.6  恢复已有距离与统计表｜独立重画先运行 7C.0、7C.0a，再运行本节。只读，不加载表达矩阵
if MAKE_PLOTS_7C and VLN_INPUT is not None:
    if list(FIGURES7C) != ["violin"]:
        raise ValueError('单独使用 VLN_INPUT 时请设 FIGURES7C = ("violin",)，以免混入其他批次的统计图')
    # 外部输入独立写图，不借用另一轮患者结果的编号。优先沿用传入的项目色表。
    csv_cfg7c = {}
    if isinstance(VLN_INPUT, (str, Path)):
        d7c = Path(VLN_INPUT).expanduser()
        cfg_file7c = d7c.parent / "manifest.json"
        if cfg_file7c.is_file():
            csv_cfg7c = json.loads(cfg_file7c.read_text(encoding="utf-8"))
    else:
        d7c = VLN_INPUT
        csv_cfg7c = json.loads(getattr(d7c, "uns", {}).get("spatial_epithelial", {}).get("manifest_json", "{}"))
    if not globals().get("color_maping"):
        color_maping = csv_cfg7c.get("color_maping", {})
    distance_cols7c = csv_cfg7c.get("distance_cols", ["distance_to_EPITHELIAL_um",
        "distance_to_EPITHELIAL_k3_mean_um", "distance_to_EPITHELIAL_k3_mean_dbscan_um"])
    simulated7c = bool(SIMULATED7C or csv_cfg7c.get("simulated", False))
    run_plot7c = "vln_" + uuid4().hex[:8]
    RENDER_DIR_7C = Path(FIGURE_DIR_7C).expanduser() if FIGURE_DIR_7C is not None else OUT_M7 / run_plot7c
    print("独立小提琴图", RENDER_DIR_7C.resolve())
elif MAKE_PLOTS_7C:
    view7c = _archive7c()
    if not view7c.is_file():
        raise FileNotFoundError(f"未找到 {view7c}。请指定 VIEW_H5AD_7C，或先完成 7C.0–7C.5")
    with h5py.File(view7c, "r") as hf7c:
        if "uns/spatial_distance_stats" not in hf7c:
            raise ValueError("文件尚无 7C 结果，请核对 VIEW_H5AD_7C")
        read_layer7c = _read7c(hf7c["uns/spatial_distance_stats"])
        plot_params7c = json.loads(read_layer7c["manifest_json"])
        read_epi7c = _read7c(hf7c["uns/spatial_epithelial"])
        read_obs7c = _read7c(hf7c["obs"])
        run_plot7c = read_layer7c["run_id"]
        if (read_layer7c["stage"] != "7C" or read_epi7c["run_id"] != read_layer7c["epithelial_run_id"]
                or run_plot7c != plot_params7c["run_id"]):
            raise ValueError("统计存档与 7B 版本不一致，请核对所选 H5AD")
        # 已做好的统计沿用保存时的注释和分组。可用 OVERVIEW_KEYS7C 和 VLN_ANNOTATION 定制展示。
        DISPLAY_KEY = plot_params7c["annotation"]
        CELLTYPE_KEY = plot_params7c["celltype_key"]
        GROUP_ORDER = plot_params7c["group_order"]
        d7c, distance_cols7c, cfg7b_plot = _frame7c(read_obs7c, _read7c(hf7c["obsm/spatial_um"]),
            _read7c(hf7c["uns/spatial_regions/core_summary"]), read_epi7c,
            _read7c(hf7c["uns/spatial_distance/run_id"]), _read7c(hf7c["uns/spatial_regions/run_id"]),
            _read7c(hf7c["uns/spatial_grid/grid_id"]), plot_params7c["ne_mapping"], plot_params7c["paired"])
        custom_key7c = plot_params7c["niche_key"]
        if custom_key7c and custom_key7c not in d7c:
            d7c[custom_key7c] = read_obs7c[custom_key7c]
        del read_obs7c, read_epi7c
    if _signature7c(d7c, plot_params7c["checked_fields"]) != plot_params7c["labels_sha256"]:
        raise ValueError("细胞注释或临床分组与统计版本不一致。请读取该轮原始归档或重新运行 7C")
    tables7c = {}
    for name7c in plot_params7c["tables"]:
        tab7c = read_layer7c[name7c].reset_index(drop=True)
        for field7c in tab7c.select_dtypes(include="category"):
            tab7c[field7c] = tab7c[field7c].astype(object)
        tables7c[name7c] = tab7c
    if not globals().get("color_maping"):
        color_maping = plot_params7c["color_maping"]
    simulated7c = bool(plot_params7c["simulated"] or SIMULATED7C)
    current_plot7c = (VIEW_H5AD_7C is None and run_plot7c == globals().get("run_id7c")
                      and view7c.resolve() == Path(globals().get("NN_FILE_7C", ".")).resolve())
    if FIGURE_DIR_7C is not None:
        RENDER_DIR_7C = Path(FIGURE_DIR_7C).expanduser()
    elif current_plot7c:
        RENDER_DIR_7C = view7c.parent
    else:
        RENDER_DIR_7C = OUT_M7 / f"redraw_7C_{run_plot7c[:8]}"
    print("重画来源", view7c.resolve(), "统计注释", DISPLAY_KEY, "本轮输出", RENDER_DIR_7C.resolve())


# %% 7C.7  恢复绘图环境｜只改图时先运行 7C.0、7C.0a 和 7C.6
if MAKE_PLOTS_7C:
    import json, re, warnings, textwrap
    from pathlib import Path
    from hashlib import sha256
    import numpy as np
    import pandas as pd
    import matplotlib as mpl
    import matplotlib.pyplot as plt
    from matplotlib import font_manager
    from matplotlib.backends.backend_agg import RendererAgg
    from matplotlib.lines import Line2D
    from matplotlib.ticker import MaxNLocator, FuncFormatter
    from scipy.stats import gaussian_kde

    for file7c in ((FONT_FILES,) if isinstance(FONT_FILES,(str,Path)) else (FONT_FILES or ())):
        font_manager.fontManager.addfont(str(Path(file7c).expanduser()))
    faces7c = {f.name for f in font_manager.fontManager.ttflist}
    face7c = next(k for k in ("Arial", "Helvetica", "Liberation Sans", "DejaVu Sans") if k in faces7c)
    draft7c = face7c not in ("Arial", "Helvetica")
    FIG7C = Path(RENDER_DIR_7C) / ("figures_draft" if draft7c else "figures")
    FIG7C.mkdir(exist_ok=True, parents=True)
    if draft7c:
        warnings.warn(f"本机缺少 Arial / Helvetica。当前 {face7c} 用于校样，设置 FONT_FILES 后重画。")
    rc7c = {"font.family": face7c, "font.size": 6.5, "axes.labelsize": 7.5, "axes.titlesize": 7.5,
            "axes.grid": False, "axes.linewidth": .5, "axes.spines.top": False, "axes.spines.right": False,
            "xtick.labelsize": 6.3, "ytick.labelsize": 6.5, "xtick.direction": "out", "ytick.direction": "out",
            "xtick.major.size": 2.5, "ytick.major.size": 2.5, "xtick.major.width": .5, "ytick.major.width": .5,
            "figure.facecolor": "white", "axes.facecolor": "white", "savefig.facecolor": "white",
            "savefig.transparent": False, "savefig.bbox": None, "legend.frameon": False, "legend.fontsize": 6.5,
            "pdf.fonttype": 42, "ps.fonttype": 42, "pdf.use14corefonts": False, "figure.dpi": 144,
            "text.usetex": False, "text.parse_math": False, "xtick.major.pad": 2, "ytick.major.pad": 2}
    if not isinstance(color_maping, dict) or not color_maping:
        raise ValueError("请恢复项目 color_maping 后重跑 7C.7")
    palette7c = {str(k).strip().casefold(): v for k, v in color_maping.items()}
    if len(palette7c) != len(color_maping):
        raise ValueError("color_maping 存在仅大小写或空白不同的重复键")
    titles7c = dict(zip(distance_cols7c, ["Epithelial K1", "Epithelial K3", "5A reference K3"]))
    print("图件目录", FIG7C.resolve(), "绘图项目", FIGURES7C)

    def _hue7c(label):
        key = str(label).strip().casefold()
        if key not in palette7c or not mpl.colors.is_color_like(palette7c[key]):
            raise KeyError(f"请在 color_maping 中补充 {label!r}，再从 7C.7 重画。已保存的统计结果不受影响。")
        return mpl.colors.to_hex(palette7c[key])

    def _save7c(fig, folder, stem, source, report, show):
        # 读取绘制后的文字边界。保存原始物理尺寸，不使用 bbox_inches='tight' 改变印刷宽度。
        stem = re.sub(r"[^\w.-]+", "_", stem)
        out = Path(folder) / stem
        out.parent.mkdir(exist_ok=True, parents=True)
        source = source.copy(deep=False)
        source["simulated"] = bool(simulated7c)
        if simulated7c:
            fig.text(.985, 1 - .5 / (fig.get_figheight()*25.4), "Simulated", color="#555555", fontsize=6, va="top", ha="right")
        renderer = RendererAgg(int(fig.bbox.width), int(fig.bbox.height), fig.dpi)
        fig.draw(renderer)
        labels, risks = [*fig.texts], set()
        for ax in fig.axes:
            labels.extend([ax.title, ax.xaxis.label, ax.yaxis.label, *ax.texts])
            for axis in (ax.xaxis, ax.yaxis):
                lo, hi = sorted(axis.get_view_interval())
                labels.extend(t.label1 for t in axis.get_major_ticks() if lo - 1e-9 <= t.get_loc() <= hi + 1e-9)
        for lg in fig.legends:
            labels.extend(lg.get_texts())
        labels = [t for t in labels if t.get_visible() and t.get_text()]
        boxes = [t.get_window_extent(renderer) for t in labels]
        if any(a.overlaps(b) for j, a in enumerate(boxes) for b in boxes[j+1:]):
            risks.add("检查相邻文字，长标签可在 LABELS7C 中缩写")
        for b in boxes + [lg.get_window_extent(renderer) for lg in fig.legends]:
            if min(b.xmin,b.ymin) < -1 or b.xmax > fig.bbox.width+1 or b.ymax > fig.bbox.height+1:
                risks.add("检查文字或图例是否出界")
        pts = [t.get_fontsize() for t in labels]
        report.update(run_id=str(run_plot7c), size_mm=(fig.get_size_inches()*25.4).round(3).tolist(),
            simulated=bool(simulated7c), font=face7c, font_pt=[min(pts), max(pts)], draft_font=draft7c,
            png_dpi=600, pdf_fonttype=42, source_rows=len(source), outliers_removed=0,
            rotations_deg=sorted({float(t.get_rotation()) for t in labels if t.get_rotation()}), layout_warnings=sorted(risks))
        if risks:
            warnings.warn(stem + " / " + str(sorted(risks)))
        for suffix in (".pdf", ".png"):
            fig.savefig(str(out)+suffix, dpi=600, bbox_inches=None)
        source.to_csv(str(out)+".csv", index=False, na_rep="NA")
        Path(str(out)+".qc.json").write_text(json.dumps(report, ensure_ascii=False, indent=2, default=str), encoding="utf-8")
        print(stem, report["size_mm"], "mm", report["font_pt"], "pt", report["layout_warnings"])
        if show:
            plt.show()
        plt.close(fig)
        return Path(str(out)+".pdf")


# %% 7C.7a  通用取值、箱线图和患者比较面板｜与 7C.7 一起运行一次
if MAKE_PLOTS_7C:
    def _values7c(obj, distance_col, celltype_key, cell_types, group_key, stratify_key, sample_key, patient_key, tech_key):
        # 兼容原稿的 AnnData、逐细胞 DataFrame 或 CSV。细胞级图不以患者编号缺失作为排除条件。
        if isinstance(obj, (str, Path)):
            obs = pd.read_csv(obj, keep_default_na=False, na_values=["", "NA"], dtype=str)
        else:
            obs = obj if isinstance(obj, pd.DataFrame) else obj.obs
        if not celltype_key:
            celltype_key = next((k for k in [DISPLAY_KEY, "cellanno_l2", CELLTYPE_KEY, "celltype", "leiden2_l1"] if k in obs), None)
        if group_key not in (None, "class") and group_key not in obs:
            raise KeyError(f"分组列 {group_key!r} 不存在")
        if distance_col not in obs or str(distance_col).endswith("_mask") or pd.api.types.is_bool_dtype(obs[distance_col]):
            raise ValueError("请选择 7B 保存的距离数值列")
        if not celltype_key or celltype_key not in obs:
            raise KeyError("缺少所选细胞注释列")
        # CSV 的 "False" 是非空字符串，不能直接 astype(bool)。
        def flag(key):
            v = obs[key]
            if pd.api.types.is_bool_dtype(v):
                return v.fillna(False).to_numpy(bool)
            return v.astype("string").str.strip().str.casefold().isin(["true","1","1.0"]).to_numpy(bool)
        if "sa_in_tissue" in obs:
            obs = obs.loc[flag("sa_in_tissue")]
        if sample_key not in obs:
            sample_key = next((k for k in ("sa_core_uid", "orig.ident", "sample_std", "core_id") if k in obs), None)
        if tech_key not in obs:
            tech_key = next((k for k in ("tech_std", "tech") if k in obs), None)
        if patient_key == "auto":
            patient_key = "patient_id"
        def clean(key):
            return obs[key].astype("string").str.strip().replace("", pd.NA).reset_index(drop=True)
        x = pd.to_numeric(obs[distance_col], errors="coerce").to_numpy(dtype=float, na_value=np.nan)
        if (x < 0).any():
            raise ValueError("上皮质心距离应非负，请勿传入癌巢边界有符号距离")
        data = pd.DataFrame(dict(cell_id=obs.cell_id.to_numpy() if "cell_id" in obs else obs.index.to_numpy(),
            celltype=clean(celltype_key).fillna("Unknown"), distance_um=np.where(np.isfinite(x), x, np.nan),
            group=clean(group_key) if group_key and group_key in obs else "ALL", niche=clean(stratify_key) if stratify_key else "ALL",
            spot=clean(sample_key) if sample_key else pd.NA, patient=clean(patient_key) if patient_key in obs else pd.NA,
            tech_std=clean(tech_key) if tech_key else "All", poolable=flag("poolable7c") if "poolable7c" in obs else True,
            patient_ok=flag("patient_ok7c") if "patient_ok7c" in obs else True))
        if data.group.isna().all():
            data["group"] = "ALL"
        lut = {str(t).casefold(): str(t) for t in data.celltype.unique()}
        if len(lut) != data.celltype.nunique():
            raise ValueError(f"{celltype_key} 出现仅大小写不同的标签，请先核对")
        if cell_types is None or (isinstance(cell_types, str) and cell_types.casefold() == "all"):
            types = sorted(lut.values(), key=str.casefold)
        else:
            names = [cell_types] if isinstance(cell_types, str) else list(cell_types)
            types = list(dict.fromkeys(lut.get(str(t).strip().casefold()) for t in names))
            if not types or None in types:
                raise ValueError(f"请核对 {celltype_key} 的展示名单，当前可选 {list(lut.values())}")
        data = data.loc[data.celltype.isin(types)].dropna(subset=["group","niche","tech_std"]).copy()
        data["annotation"], data["distance_col"] = celltype_key, distance_col
        return data, types, celltype_key

    def _box7c(ax, values, x, w, hue, dots, raster=False):
        if len(values) >= 2:
            line = dict(color="#303030", linewidth=.5)
            ax.boxplot(values, positions=[x], widths=.8*w, manage_ticks=False, patch_artist=True,
                       showfliers=False, boxprops=dict(facecolor=mpl.colors.to_rgba(hue,.24), edgecolor="#303030", linewidth=.5),
                       medianprops=dict(color="#222222", linewidth=.75), whiskerprops=line, capprops=line)
        # 所有有效样本均绘制一次，箱线图不额外重复标记离群值。
        ax.scatter(dots, values, color=hue, s=10 if len(values)<25 else 6, edgecolors="#333333",
                   lw=.22, alpha=.90, clip_on=False, rasterized=raster, zorder=3)

    def _ordered7c(order, available):
        order = list(order) if order is not None else []
        avail = set(available)
        return list(dict.fromkeys([g for g in (order or []) if g in avail] + sorted(avail)))


    def _stats_plot7c(within):
        # 两类面板共用坐标和导出。组间图保留各组全部合格患者，配对图只连同一患者的两次观测。
        names = ["analysis","tech_std","niche"]
        pdfs = []
        theme = "Fig7C_03" if within else "Fig7C_02"
        rng = np.random.default_rng(SEED_PLOT7C)
        for (design,tech,niche), patients in tables7c["patient"].groupby(names,observed=True):
            scheme = re.sub("_(No|By)_Niche$","",design)
            if STAT_SCHEMES7C is not None and scheme not in STAT_SCHEMES7C:
                continue
            if design.endswith("_By_Niche") and STAT_NICHES7C is not None and niche not in STAT_NICHES7C:
                continue
            def tests(key):
                t = tables7c[key]
                return t.loc[t.analysis.eq(design)&t.tech_std.eq(tech)&t.niche.eq(niche)]
            panels = []
            if within:
                for _,r in tests("source_pairwise").iterrows():
                    if not r.n_matched_patients:
                        continue
                    order = [r.source1,r.source2]
                    sub = patients.loc[patients.group.eq(r.group)&patients.source_type.isin(order)]
                    sub = sub.loc[sub.duplicated("patient_id",keep=False)].copy()
                    if sub.patient_id.nunique()!=r.n_matched_patients:
                        raise ValueError("患者表与配对结果计数不符，请核对 7C.6 的存档")
                    panels.append((r.group,order,sub,r,pd.DataFrame()))
            else:
                pw = tests("pairwise")
                for _,r in tests("omnibus").iterrows():
                    sub = patients.loc[patients.source_type.eq(r.source_type)].copy()
                    order = list(json.loads(r.n_by_group_json))
                    if len(sub):
                        panels.append((r.source_type,order,sub,r,pw.loc[pw.source_type.eq(r.source_type)]))
            if not panels:
                continue
            dim = "source_type" if within else "group"
            metric = titles7c.get(patients.distance_col.iloc[0],patients.distance_col.iloc[0])
            context = f"{tech}   ·   {metric}" + ("" if niche=="ALL" else f"   ·   {niche}")
            # 保持单图、拼版中同一患者的散点位置及显示数据一致。
            for _,order,sub,r,_ in panels:
                paired = "paired" in r.test
                jitter_ids = sub.patient_id.astype(object) if paired else sub.index
                jitter = {k:rng.uniform(-.15,.15) for k in sorted(set(jitter_ids))}
                sub["x"] = sub[dim].astype(object).map(order.index).astype(float)+jitter_ids.map(jitter)
                sub["color"] = sub[dim].astype(object).map(_hue7c)
            cell_w = max(60,16+14*len(panels[0][1]))
            step = max(1,180//cell_w)
            for start in range(0,len(panels),step):
                ids = list(range(start,min(start+step,len(panels))))
                pages = [[i] for i in ids] + ([ids] if len(ids)>1 else [])
                # 同一拼版中预留相同的括号高度，未展示两两比较时收紧标题区。
                levels = 0
                for i in ids:
                    for_q = panels[i][4]
                    if len(for_q):
                        levels = max(levels,int((for_q.p_adj.notna() & (SHOW_NS7C | for_q.p_adj.lt(.05))).sum()))
                top = 61+5.1*levels
                y_max = max(1,1.09*max(panels[i][2].distance_um.max() for i in ids))
                for page in pages:
                    width,height = cell_w*len(page), top + 3*simulated7c
                    fig = plt.figure(figsize=(width/25.4,height/25.4),layout="none")
                    src, info = [], []
                    raster = sum(len(panels[i][2]) for i in page)>5000
                    for j,i in enumerate(page):
                        name,order,sub,r,comparisons = panels[i]
                        paired = "paired" in r.test
                        ax = fig.add_axes([(cell_w*j+13)/width,12/height,(cell_w-16)/width,34/height])
                        if paired:
                            for _,p in sub.groupby("patient_id",observed=True):
                                p = p.sort_values("x")
                                if len(p)>1:
                                    ax.plot(p.x,p.distance_um,lw=.35,c="#929292",alpha=.77,zorder=1,rasterized=raster)
                        ns, ticks = {}, []
                        for pos,g in enumerate(order):
                            ss = sub.loc[sub[dim].eq(g)]
                            ns[g] = len(ss)
                            ticks.append(textwrap.fill(LABELS7C.get(g,g),11)+f"\nn = {len(ss)}")
                            if len(ss):
                                _box7c(ax,ss.distance_um.to_numpy(float),pos,.72,_hue7c(g),ss.x,raster)
                        ax.set_xticks(range(len(order)),ticks)
                        ax.set(xlim=(-.5,len(order)-.5),ylim=(0,y_max),ylabel="Distance (µm)")
                        ax.yaxis.set_major_locator(MaxNLocator(nbins=5))
                        cx = (cell_w*j+cell_w/2)/width
                        if len(page)>1:
                            fig.text((j*cell_w+1)/width,(top-1.5)/height,chr(65+j),fontsize=8.5,weight="bold",va="top")
                        fig.text(cx,(top-2)/height,LABELS7C.get(name,name),ha="center",va="top",weight="bold",fontsize=7.5)
                        fig.text(cx,(top-6)/height,context,ha="center",va="top",fontsize=6.2)
                        main_test = r.test.removesuffix(" paired")
                        q = f"q = {r.p_adj:.3g}" if pd.notna(r.p_adj) else "not tested"
                        if paired and not within:
                            q += f"  (n = {int(r.n_complete)})"
                        fig.text(cx,(top-10)/height,f"{main_test}   {q}",ha="center",va="top",fontsize=6.25)
                        brackets = []
                        for row in comparisons.itertuples():
                            if pd.notna(row.p_adj) and (SHOW_NS7C or row.p_adj<.05):
                                a,b = order.index(row.group1),order.index(row.group2)
                                brackets.append((b-a,a,b,row.p_adj,int(row.n1)))
                        # 多组时逐层画括号。2 组的两两检验与总体检验可能属不同校正族。
                        for k,(_,a,b,val,n) in enumerate(sorted(brackets)):
                            y = 1.04 + .15*k
                            label = f"q = {val:.3g}"+(f"  (n = {n})" if paired else "")
                            ax.plot([a,a,b,b],[y-.02,y,y,y-.02],transform=ax.get_xaxis_transform(),lw=.5,
                                    color="#171717",clip_on=False)
                            ax.text((a+b)/2,y+.007,label,ha="center",va="bottom",fontsize=6,transform=ax.get_xaxis_transform())
                        panel = dict(panel=chr(65+j),name=name,n=ns,main=json.loads(r.to_json(double_precision=15)),
                                     pairs=json.loads(comparisons.to_json(orient="records",double_precision=15)))
                        info.append(panel)
                        part = sub.assign(panel=panel["panel"],tests_json="")
                        part.loc[part.index[0],"tests_json"] = json.dumps(panel,ensure_ascii=False)
                        src.append(part)
                    key = f"{theme}_{design}_{tech}_{niche}_"+("-".join(f"{i+1:02d}" for i in page))
                    report = dict(unit="patient",panels=info,rasterized_points=raster,
                        correction="BH within each analysis, technology and test table. Only eligible comparisons.",
                        missing="Only QC-passing units. Matched IDs for paired tests. An unavailable q is not zero.")
                    pdfs.append(_save7c(fig,FIG7C,key,pd.concat(src),report,SHOW_PLOTS))
        if not pdfs:
            print(theme, "没有可绘制的合格患者或配对，详见 comparison_qc、spot 和检验表")
        return pdfs


# %% 7C.8  Fig7C_01　各类细胞的患者概览｜先按芯取中位数，再对同一患者的芯中位数取中位数
if MAKE_PLOTS_7C:
    def plot_cell_distances(adata, distance_col, celltype_key=None, cell_types="all",
            group_key="class", group_order=("AC","NEC","Stemness"), sample_key="sa_core_uid", patient_key="auto",
            tech_key="tech_std", stratify_key=None, min_cells=1, out_dir=None, show_plots=False):
        cells, types, ann = _values7c(adata, distance_col, celltype_key, cell_types, group_key,
                                     stratify_key, sample_key, patient_key, tech_key)
        if not isinstance(min_cells,(int,np.integer)) or min_cells < 1:
            raise ValueError("每芯有效细胞门槛至少 1")
        who = "patient" if cells.patient.notna().any() else "core"
        cells["unit_id"] = cells.patient if who == "patient" else cells.spot
        cells = cells.loc[cells.poolable & (cells.patient_ok if who == "patient" else True)].dropna(subset=["spot","unit_id"])
        if cells.groupby(["tech_std","spot"], observed=True)[["unit_id","group"]].nunique().gt(1).any().any():
            raise ValueError("同一芯出现不同患者号或临床组")
        keys = ["tech_std","niche","celltype","group"]
        spot = cells.groupby(keys+["spot","unit_id"], observed=True).distance_um.agg(
            n_source="size", n_valid="count", median_um="median").reset_index()
        spot["pass_qc"] = spot.n_valid.ge(min_cells)
        unit = spot.loc[spot.pass_qc].groupby(keys+["unit_id"], observed=True).agg(
            distance_um=("median_um","median"), n_spots=("spot","size"), n_valid=("n_valid","sum")).reset_index()
        summary = spot.groupby(keys, observed=True).agg(n_spots=("spot","size"), n_spots_pass=("pass_qc","sum"),
            n_source=("n_source","sum"), n_valid=("n_valid","sum")).join(unit.groupby(keys, observed=True).distance_um.agg(
            n_units="size", median_um="median", q25_um=lambda v:v.quantile(.25), q75_um=lambda v:v.quantile(.75))).reset_index()
        summary["n_units"] = summary.n_units.fillna(0).astype(int)
        folder = Path(out_dir) if out_dir else FIG7C
        folder.mkdir(exist_ok=True, parents=True)
        tag = sha256(repr((types,group_key,stratify_key,min_cells,who)).encode()).hexdigest()[:8]
        label = re.sub(r"[^\w.-]+","_",f"Fig7C_01_{ann}_{distance_col}_{tag}")
        for key, frame in [("spot",spot),("unit",unit),("summary",summary)]:
            frame["annotation"], frame["distance_col"], frame["unit"] = ann, distance_col, who
            frame.to_csv(folder/f"{label}_{key}.csv", index=False, na_rep="NA")
        if unit.empty:
            warnings.warn(f"{label} 无合格患者或芯，请查看对应汇总表")
        pdfs = []
        rng = np.random.default_rng(SEED_PLOT7C)
        with mpl.rc_context(rc7c):
            for (tech,niche), u in unit.groupby(["tech_std","niche"], observed=True):
                groups = _ordered7c(group_order,u.group.unique())
                names = [t for t in types if t in set(u.celltype)]
                step = min(7, max(1, 25//len(groups)))
                for start in range(0,len(names),step):
                    shown = names[start:start+step]
                    df = u.loc[u.celltype.isin(shown)].copy()
                    width = 88 if len(shown)<=3 and len(groups)<=3 else 180
                    height = 75 + 3 * simulated7c
                    fig = plt.figure(figsize=(width/25.4,height/25.4),layout="none")
                    ax = fig.add_axes([14/width,18/height,(width-17)/width,43/height])
                    ticks, ns = [], []
                    w = .84/len(groups)
                    for i,ct in enumerate(shown):
                        counts = []
                        for j,g in enumerate(groups):
                            sub = df.loc[df.celltype.eq(ct)&df.group.eq(g)].sort_values("unit_id")
                            counts.append(str(len(sub)))
                            ns.append(dict(celltype=ct,group=g,n=len(sub)))
                            if sub.empty:
                                continue
                            x = i+(j-(len(groups)-1)/2)*w
                            dots = x+rng.uniform(-.22,.22,len(sub))*w
                            c = _hue7c(ct if g=="ALL" else g)
                            _box7c(ax,sub.distance_um.to_numpy(float),x,w,c,dots,len(df)>5000)
                            df.loc[sub.index,"x"] = dots
                            df.loc[sub.index,"color"] = c
                        ticks.append(textwrap.fill(LABELS7C.get(ct,ct.replace("_"," ")),14)+"\nn = "+" / ".join(counts))
                        ax.plot(i,0,marker="s",ms=3.2,color=_hue7c(ct),transform=ax.get_xaxis_transform(),clip_on=False)
                    ax.set_xticks(range(len(shown)),ticks)
                    ax.tick_params(axis="x",length=0,pad=5)
                    ax.set(xlim=(-.5,len(shown)-.5),ylabel="Median distance (µm)")
                    ax.set_ylim(0,max(1,df.distance_um.max()*1.08))
                    ax.yaxis.set_major_locator(MaxNLocator(nbins=5))
                    context = f"{tech}   ·   {titles7c.get(distance_col,distance_col)}   ·   {ann}"
                    if niche!="ALL": context += "   ·   "+niche
                    fig.text(.5,73/height,context,va="top",ha="center",fontsize=7.2)
                    fig.text(.5,1.6/height,f"One point per {who}"+("   ·   n in legend order" if groups!=["ALL"] else ""),
                             va="bottom",ha="center",fontsize=6.25)
                    if groups!=["ALL"]:
                        handles = [Line2D([],[],lw=0,marker="o",ms=3.5,color=_hue7c(g),label=LABELS7C.get(g,g)) for g in groups]
                        fig.legend(handles=handles,ncol=len(groups),loc="center",bbox_to_anchor=(.5,66/height),handlelength=.7)
                    report = dict(unit=who,counts=ns,min_cells=int(min_cells),method="Median of core medians. Descriptive only.",
                                  rasterized_points=len(df)>5000)
                    pdfs.append(_save7c(fig,folder,f"{label}_{tech}_{niche}_{start+1:02d}",df,report,show_plots))
        return dict(spot=spot, unit=unit, summary=summary, pdf=pdfs[0] if pdfs else None, pdfs=pdfs)

    if "overview" in FIGURES7C:
        views7c = {}
        for ann7c in dict.fromkeys(OVERVIEW_KEYS7C or [CELLTYPE_KEY, DISPLAY_KEY]):
            for metric7c in OVERVIEW_METRICS7C:
                col7c = distance_cols7c[metric7c]
                views7c[(ann7c,col7c)] = plot_cell_distances(d7c,col7c,celltype_key=ann7c,cell_types=OVERVIEW_TYPES7C,
                    group_order=GROUP_ORDER,stratify_key=OVERVIEW_STRATA7C,min_cells=OVERVIEW_MIN7C,show_plots=SHOW_PLOTS)
        if globals().get("run_id7c")==run_plot7c and isinstance(globals().get("cell_distance_results"),dict):
            cell_distance_results["views"] = views7c


# %% 7C.9  Fig7C_02　同一来源跨临床组比较｜直接取 7C.4 的检验结果，筛图不会重算 BH
if MAKE_PLOTS_7C and "groups" in FIGURES7C:
    with mpl.rc_context(rc7c):
        group_pdfs7c = _stats_plot7c(within=False)


# %% 7C.10  Fig7C_03　同一临床组内两个来源的患者配对｜每条线对应一位患者
if MAKE_PLOTS_7C and "paired" in FIGURES7C:
    with mpl.rc_context(rc7c):
        paired_pdfs7c = _stats_plot7c(within=True)


# %% 7C.11  Fig7C_04　逐细胞分布｜原始距离或 log1p，按平台和可选 Niche 分页，不做细胞水平检验
if MAKE_PLOTS_7C:
    def plot_cell_distance_vln(adata=None, cell_types="all", distance_col="distance_to_EPITHELIAL_um",
            celltype_key=None, group_key="class", group_order=("AC","NEC","Stemness"), stratify_key=None,
            niches=None, sample_key="sa_core_uid", patient_key="patient_id", tech_key="tech_std",
            show_points=False, max_points=800, log1p=False, out_dir=None, show_plots=True, seed=42, figure_note=None):
        """输入 AnnData、逐细胞表或 CSV 路径。每把琴等宽，展示范围为实际观测范围。"""
        if niches is not None and not stratify_key:
            stratify_key = "NICHES"
        if max_points is not None and (not isinstance(max_points,(int,np.integer)) or max_points<1):
            raise ValueError("max_points 应为正整数或 None")
        data,types,ann = _values7c(d7c if adata is None else adata,distance_col,celltype_key,cell_types,
                                     group_key,stratify_key,sample_key,patient_key,tech_key)
        if niches is not None and not (isinstance(niches,str) and niches.casefold()=="all"):
            lut = {str(n).casefold():n for n in data.niche.unique()}
            pages = [lut[str(n).strip().casefold()] for n in ([niches] if isinstance(niches,str) else niches)]
            data = data.loc[data.niche.isin(pages)]
        keys = ["tech_std","niche","celltype","group"]
        sizes = data.groupby(keys,observed=True).size().rename("n_source")
        data = data.dropna(subset=["distance_um"])
        grouped = data.groupby(keys,observed=True)
        summary = sizes.to_frame().join(grouped.agg(n_cells=("distance_um","size"),median_um=("distance_um","median"),
            mean_um=("distance_um","mean"),n_spots=("spot","nunique"),n_patients=("patient","nunique"),
            q25_um=("distance_um",lambda s:s.quantile(.25)),q75_um=("distance_um",lambda s:s.quantile(.75)))).reset_index()
        for col in ("n_cells","n_spots","n_patients"):
            summary[col] = summary[col].fillna(0).astype(int)
        summary["distance_col"],summary["annotation"] = distance_col,ann
        folder = Path(out_dir) if out_dir else FIG7C
        folder.mkdir(parents=True,exist_ok=True)
        tag = sha256(repr((types,niches,group_key,stratify_key,group_order,log1p,show_points,max_points,seed)).encode()).hexdigest()[:8]
        stem = re.sub(r"[^\w.-]+","_",f"Fig7C_04_{ann}_{distance_col}_{tag}")
        csv = folder/(stem+"_summary.csv")
        summary.to_csv(csv,index=False,na_rep="NA")
        if data.empty:
            warnings.warn(f"{stem} 所选范围没有有效的细胞距离，跳过小提琴图")
        pdfs = []
        rng = np.random.default_rng(seed)
        with mpl.rc_context(rc7c):
            for (tech,niche),raw in data.groupby(["tech_std","niche"],observed=True):
                groups = _ordered7c(group_order,raw.group.unique())
                split = groups!=["ALL"]
                seen = set(raw.celltype)
                names = [ct for ct in types if ct in seen]
                cell_w = max(60,16+14*len(groups))
                step = max(1,180//cell_w) if split else 7
                context = f"{tech}   ·   {titles7c.get(distance_col,distance_col)}" + ("" if niche=="ALL" else f"   ·   {niche}")
                for start in range(0,len(names),step):
                    chosen = names[start:start+step]
                    # 每一页只保存当前细胞及 KDE 曲线。单图与拼版复用相同的核密度和抽样点。
                    block = raw.loc[raw.celltype.isin(chosen),["cell_id","tech_std","niche","spot","patient","celltype",
                                                          "group","distance_um","annotation","distance_col"]].copy()
                    block["point_x"] = np.nan
                    block["color"] = ""
                    block["y"] = np.log1p(block.distance_um) if log1p else block.distance_um
                    ymax = max(1,block.y.max()*1.06)
                    curves = {}
                    for (ct,g),s in block.groupby(["celltype","group"],observed=True):
                        x = groups.index(g) if split else chosen.index(ct)
                        block.loc[s.index,"color"] = _hue7c(g if split else ct)
                        y = s.y.to_numpy(float)
                        if np.ptp(y)>0:
                            grid = np.linspace(y.min(),y.max(),256)
                            dens = gaussian_kde(y)(grid)
                            half = .385*dens/dens.max()
                        else:
                            grid,half = np.array([y[0]]),np.array([.14])
                        q = np.quantile(s.distance_um,[.25,.5,.75])
                        curves[ct,g] = grid,half,(np.log1p(q) if log1p else q)
                        if show_points:
                            ids = s.index if max_points is None or len(s)<=max_points else rng.choice(s.index,max_points,replace=False)
                            jitter = np.interp(block.loc[ids,"y"],grid,half)*rng.uniform(-.88,.88,len(ids))
                            block.loc[ids,"point_x"] = x+jitter
                    pages = [[ct] for ct in chosen]+([chosen] if len(chosen)>1 else []) if split else [chosen]
                    for page in pages:
                        count = len(page) if split else 1
                        width = cell_w*count if split else (88 if len(page)<=3 else 180)
                        height = 70 + 3*simulated7c + 4*bool(figure_note)
                        fig = plt.figure(figsize=(width/25.4,height/25.4),layout="none")
                        source = block.loc[block.celltype.isin(page)].copy()
                        stats = summary.loc[summary.tech_std.eq(tech)&summary.niche.eq(niche)&summary.celltype.isin(page)]
                        raster = show_points and len(source)>5000
                        for i in range(count):
                            ax = fig.add_axes([i/count+13/width,19/height,1/count-16/width,38/height])
                            title = LABELS7C.get(page[i],page[i]) if split else ann
                            cx = (i+.5)/count
                            if count>1:
                                fig.text(i/count+1/width,68/height,chr(65+i),fontsize=8.5,weight="bold",va="top")
                            fig.text(cx,68/height,title,ha="center",va="top",weight="bold",fontsize=7.5)
                            fig.text(cx,64/height,context,ha="center",va="top",fontsize=6.3)
                            entries = [(page[i],g,g) for g in groups] if split else [(t,"ALL",t) for t in page]
                            ticks = []
                            for x,(ct,g,label) in enumerate(entries):
                                s = source.loc[source.celltype.eq(ct)&source.group.eq(g)]
                                ticks.append(textwrap.fill(LABELS7C.get(label,label),11 if split else 15)+f"\nn = {len(s):,}")
                                if s.empty:
                                    continue
                                grid,half,(lo,mid,hi) = curves[ct,g]
                                hue = s.color.iloc[0]
                                if len(grid)>1:
                                    ax.fill_betweenx(grid,x-half,x+half,facecolor=mpl.colors.to_rgba(hue,.82),
                                                     linewidth=.5,edgecolor="#333333")
                                else:
                                    ax.plot([x-.14,x+.14],[mid,mid],lw=2.3,c=hue,clip_on=False)
                                if show_points:
                                    dots = s.dropna(subset=["point_x"])
                                    ax.scatter(dots.point_x,dots.y,color="#202020",s=1.9,lw=0,alpha=.24,rasterized=raster)
                                ax.plot([x,x],[lo,hi],lw=1.5,c="#262626",zorder=3)
                                ax.plot(x,mid,marker="o",mfc="white",mec="#262626",ms=2.8,mew=.5,zorder=4,clip_on=False)
                            ax.set_xticks(range(len(entries)),ticks)
                            ax.set(xlim=(-.5,len(entries)-.5),ylim=(0,ymax),ylabel="Distance (µm)"+(" · log1p" if log1p else ""))
                            ax.yaxis.set_major_locator(MaxNLocator(nbins=5))
                            if log1p:
                                ax.yaxis.set_major_formatter(FuncFormatter(lambda y,p:f"{np.expm1(y):.2g}"))
                        if figure_note:
                            fig.text(.5,72/height,str(figure_note),ha="center",va="top",fontsize=6.25)
                        fig.text(.5,3/height,"n = cells   ·   White dot, median   ·   Bar, IQR",fontsize=6.25,ha="center")
                        report = dict(unit="cell",counts=json.loads(stats.to_json(orient="records")),
                            method="All valid cells. Gaussian KDE within observed range. Descriptive only.",
                            rasterized_points=raster,points_shown=int(source.point_x.notna().sum()),log1p=log1p,seed=int(seed))
                        num = "-".join(f"{names.index(t)+1:02d}" for t in page)
                        pdfs.append(_save7c(fig,folder,f"{stem}_{tech}_{niche}_{num}",source,report,show_plots))
        return dict(pdf=pdfs[0] if pdfs else None,pdfs=pdfs,summary=summary,csv=csv)

    if "violin" in FIGURES7C:
        vln_result = plot_cell_distance_vln(d7c,cell_types=VLN_TYPES,distance_col=VLN_DISTANCE,celltype_key=VLN_ANNOTATION,
            group_key=VLN_GROUP,group_order=GROUP_ORDER,stratify_key=VLN_STRATIFY,niches=VLN_NICHES,
            show_points=VLN_SHOW_POINTS,max_points=VLN_MAX_POINTS,log1p=VLN_LOG1P,show_plots=SHOW_PLOTS,seed=SEED_PLOT7C)
        print(vln_result["summary"].head(30).to_string(index=False))


# %% 7C.12  独立查看参数和统计表｜仅需先运行 7C.0 和 7C.0a。不会改动当前 adata_sp
view_file7c = _archive7c()
with h5py.File(view_file7c, "r") as hf7c:
    if "uns/spatial_distance_stats" not in hf7c:
        raise ValueError("指定的文件没有 7C 结果，请检查 VIEW_H5AD_7C")
    group7c = hf7c["uns/spatial_distance_stats"]
    view_params7c = json.loads(_read7c(group7c["manifest_json"]))
    if _read7c(hf7c["uns/spatial_epithelial/run_id"]) != view_params7c["epithelial_run_id"]:
        raise ValueError("统计与 7B 版本不匹配")
    if not set(VIEW_TABLES7C).issubset(view_params7c["tables"]):
        raise KeyError(f"可选表名 {view_params7c['tables']}")
    view_tables7c = {k: _read7c(group7c[k]) for k in VIEW_TABLES7C}
print("读取", view_file7c.resolve(), "统计编号", view_params7c["run_id"], "模拟数据", view_params7c["simulated"])
print("中心", view_params7c["sources"], "分层", view_params7c["niche_key"], "汇总", view_params7c["summary"],
      "每芯最少有效细胞", view_params7c["min_source_cells"], "最少患者", view_params7c["min_replicates"])
for key7c, table7c in view_tables7c.items():
    print(key7c, table7c.shape)
    print(table7c.head(VIEW_ROWS_7C).to_string(index=False))
# 如需确实将某个历史版本用于第八部分，取消下行注释，先核对其是否含 spatial_nn。
# adata_sp = ad.read_h5ad(view_file7c)
