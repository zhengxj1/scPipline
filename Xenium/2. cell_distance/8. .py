# %% 8.0  分区域定向最近邻 K1 与 K3 均距｜输入、输出、参数、分析内容及出图清单
# ───────────────────────────────────────────────────────────────────────
# 从 7C 接续     准备完整 adata_sp，执行 8.0–8.8（含 8.5），随后 8.9、8.9a、8.10–8.13。
# 只查表         8.0 → 8.14。仅重画运行 8.0 → 8.9 → 8.9a，再选 8.10、8.10b、8.11–8.12 或 8.13。
# 改分析方向     修改本节，重新运行 8.0–8.8。每次计算独立存档，旧历史保留。
# 依赖           anndata、numpy、pandas、scipy、h5py、matplotlib。沿用前七部分的 Python 环境。
from pathlib import Path

# ① 输入。内存中使用第七部分的完整对象，不预先按细胞类型、core 或临床分组筛选。
OUT = Path(globals().get("OUT", ".")).expanduser()   # 项目根目录，如 Path(r"D:/Xenium")
MAIN_H5AD = OUT / "adata_sp.h5ad"
INPUT_H5AD = None       # 自动优先内存 adata_sp，否则 MAIN_H5AD。可指定第七部分任一完整存档
SIMULATED8 = False      # 上游已标记的模拟数据自动识别

# ② 输出。历史文件名兼容旧 8.8 与新版 9.1，根目录始终只用 adata_sp.h5ad。
OUT_M8 = OUT / "07_Regional_NN"
UPDATE_MAIN_8 = True    # True 同步覆盖根目录文件，False 仅写本轮历史和内存
VIEW_H5AD_8 = None      # 独立查询或重绘指定任意一轮 tumor_spatial_nn_regions.h5ad
VIEW_TABLES8 = ("pair_definitions", "patient_pairs", "band_profiles")  # 8.14 查看哪些表
VIEW_ROWS_8 = 6
FIGURE_DIR_8 = None     # 随当轮存档。独立重绘用 redraw_8_<编号>，也可指定图件父目录

# ③ K 与节省内存的设置。第八部分保留 K1 供现版 9.1 直接读取，K3 单独存到 *_k3。
K_VALUES8 = (1, 3)        # 始终保留 K1，(1,) 可只做 K1。K3 是排除自身后最近三个不同目标的距离算术平均
QUERY_BATCH8 = 50000      # 只控制查询临时数组。方向很多时优先缩减 OTHER_PAIRS8
EXPORT_CELL_CSV8 = None   # None 在总细胞数 ≤20 万时导出逐细胞 CSV。True 强制导出，False 只存 H5AD
# 7A 如只存 K1，或某方向不满足复用条件，8.6 仅补算未覆盖的行。不会修改任何 7A 矩阵。
# 完整分区复用 7A，受限搜索需同区的 3 个合格邻居。少于 3 个返回 NA，不降阶、不填零。
# 同一目标下每轮共用 KD 树，一次查询同时取得 K1 与 K3，按层分开汇总。避免展开 5 倍细胞长表。
# 8.8 当前存档目录为 OUT / "07_Regional_NN" / "regional_<编号>"。分析结果与旧版同名，保留历次文件。
# 8.10–13 图件分开写到 figures/K1、figures/K3。缺少指定字体时改写到 figures_draft 并提醒。

# ④ 重点方向。两亚型同列时默认只做 myoCAF 和 iCAF。T 集合可来自另一列。
CENTER_SETS8 = None
TARGET_SET8 = None
OTHER_PAIRS8 = []         # 默认仅重点方向，适合约 90 万细胞。None 增加 7A 全部异型方向，可能很大
# CENTER_SETS8 = {"myoCAF": ("cellanno_l2", ["myoCAF"]), "iCAF": ("cellanno_l2", ["iCAF"])}
# TARGET_SET8 = ("T_cell", "celltype", ["T_cell"])
# TARGET_SET8 = ("T", "cellanno_l2", ["CD4_T", "CD8_T"])  # 9.0 的 T_MEMBERS9 与此同步
# OTHER_PAIRS8 = [("T_cell","myoCAF")]  # 非重点方向须已列入 7A 的中心和目标
# 只有重点方向保留逐细胞距离、独立连通区和完整空带。其他方向仅在有中心的区域汇总。
MIN_VALID8 = 1             # 各 K 的最少有效中心数。原始统计仍保存
MIN_BAND_AREA8 = 0.0       # mm²，仅限分带层。始终要求正面积。9.0 默认继承两项门槛

# ⑤ 分析清单及结果。只复用已有 4A–6B 网格、面积、分带与 7A 原始 µm 质心。
# 8.1–4  检查 7A–7C、细胞、上游版本和方向。分 Niche、组织、带、Niche×组织、Niche×带。
# 8.5–6  重点方向另做同一连通癌巢或间质。主结果按中心分层，局部结果额外限制目标的区域。
# 8.7    分区、core、平台内患者分别取中心距离中位数，统计目标密度、分带剖面及相邻带变化。
#        K3 表另存 k1_on_valid3_um 和 within_k1_on_valid3_um，使用与相应 K3 完全相同的中心计算 K1。
# 8.8    写入 uns["spatial_nn_regions"]。共享面积、成员与分层表。K1 沿用旧键名，K3 加 _k3。
#        先核验历史文件再更新主文件，并清除当前对象中过期的第九部分结果。原有历史不变。
# 8.14   按 PLOT_K8 查表。现版第九部分读 patient_pairs（K1）。patient_pairs_k3 为同结构独立表。
#        不做检验或密度调整。每位患者权重相同，跨平台分开显示。

# ⑥ 绘图设置。切换 K 只改 PLOT_K8，运行 8.9 → 8.9a，再选图。无需更改 8.1–8.8。
PLOT_K8 = 1               # 1 或 3。两套 PDF、PNG、Source Data CSV、QC JSON 分开保存
MAKE_PLOTS_8 = True
PAGES8 = ["A","B","C","D"]   # A 包括 8.10 及 8.10b。仅看曲线填 ["A"] 可免读逐细胞表
FOCUS8 = None             # 默认两个 CAF 方向各出单图。可指定 "iCAF"、"D001" 或方向名单
PLOT_UNIT8 = None         # 默认继承 7A 的汇总单位。可指定 "patient" 或 "core"
GROUP_ORDER = ["AC","NEC","Stemness"]
LABELS8 = {}              # 仅替换显示名，分类配色始终读取 color_maping
CURVE_NICHE8 = None       # 图 A 可填 "CN_01"，同带模式同时要求目标与中心同 Niche
# Fig8A     8.10  按临床组展示各方向，分别输出同分区与同带的曲线。
# Fig8Ab    8.10b 不分临床组，将多种中心到同一目标的距离画在一张图上。
PLOT_OVERLAY8 = True
CENTERS8B = None          # 默认同 FOCUS8，或 ["myoCAF", "iCAF"]
TARGET8B = None           # 默认同首个重点方向，或 "T_cell"。必须有已保存的方向
SEARCH8B = "partition"    # "partition" 或 "same_band"
COMMON8B = False          # True 只在当前 K 每带保留各方向都有值的患者或 core
POINTS8B = False          # 是否叠加各单位真实观测
# Fig8B、C  8.11–12 各中心到同一目标的区域热图、按 Niche 拆分的组织和分带热图。
HEAT_GROUP8 = None
HEAT_SEARCH8 = "partition"    # "partition" 或 "same_zone"
HEAT_TARGET_PAIR8 = None
HEAT_PAIRS8 = None
# Fig8D     8.13 同一视野、同一批中心，比较全分区及同带配对。K3 每个有效中心显示三个目标。
SHOW_PART8 = None
MAX_LINKS8 = 18           # 仅控制高亮中心数。K3 连线密集时可调至 6–10
SHOW_PLOTS = globals().get("SHOW_PLOTS", True)
FONT_FILES = globals().get("FONT_FILES", ())  # 本机 Arial 或 Helvetica 常规与粗体文件路径

print("输入", INPUT_H5AD if INPUT_H5AD is not None else
      ("内存 adata_sp" if globals().get("adata_sp") is not None else MAIN_H5AD.resolve()))
print("存档", OUT_M8.resolve(), "更新根目录", UPDATE_MAIN_8, "图件", PAGES8 if MAKE_PLOTS_8 else [])
ready8 = False
loaded_k8 = heat_context8 = None

# ── 只读查表与重绘共用，以下无需修改 ──────────────────────────────────
import json
import warnings
import h5py
import numpy as np
import pandas as pd
try:
    from anndata.io import read_elem as _read8
except ImportError:
    from anndata.experimental import read_elem as _read8

def _view8(keys):
    obj = globals().get("adata_sp")
    path = None
    meta = {"grid_id","run_id","unit","region_run_id","distance_run_id","nn_run_id",
            "manifest_json","min_valid","min_band_area_mm2"}
    upstream = ("spatial_grid","spatial_regions","spatial_distance","spatial_nn")
    if VIEW_H5AD_8 is None and obj is not None and "spatial_nn_regions" in obj.uns:
        saved = dict(obj.uns["spatial_nn_regions"])
        if set(keys).difference(saved):
            raise KeyError(f"未保存这些表 {set(keys).difference(saved)}。请核对所选 K 和 8.8 的存档")
        a,b,c,d = [obj.uns[k] for k in upstream]
        ids = [a["grid_id"],b["run_id"],c["run_id"],d["run_id"]]
        grid = {k:a[k] for k in ("grid_id","grid_um","niche_labels")}
        grid["bands"] = c["bands"]
        prev = json.loads(d["manifest_json"])
        if not np.array_equal(d["cell_ids"], obj.obs_names.to_numpy()):
            raise ValueError("内存对象已筛选或顺序改变，请指定完整 VIEW_H5AD_8")
    else:
        path = MAIN_H5AD
        index = OUT_M8 / "latest_8.txt"
        if VIEW_H5AD_8 is not None:
            path = Path(VIEW_H5AD_8).expanduser()
        elif index.is_file():
            hist = OUT_M8 / index.read_text(encoding="utf-8").strip() / "tumor_spatial_nn_regions.h5ad"
            if hist.is_file():
                path = hist
        if not path.is_file():
            raise FileNotFoundError(f"未找到 {path}，请在 8.0 指定 VIEW_H5AD_8")
        with h5py.File(path,"r") as h:
            if "uns/spatial_nn_regions" not in h:
                raise KeyError("尚无第八部分结果。先运行至 8.8 或指定 VIEW_H5AD_8")
            group = h["uns/spatial_nn_regions"]
            if set(keys).difference(group):
                raise KeyError(f"未保存这些表 {set(keys).difference(group)}。请核对所选 K 和 8.8 的存档")
            saved = {k:_read8(group[k]) for k in meta.union(keys)}
            a,b,c,d = [h["uns/" + k] for k in upstream]
            ids = [_read8(a["grid_id"]),_read8(b["run_id"]),_read8(c["run_id"]),_read8(d["run_id"])]
            grid = {k:_read8(a[k]) for k in ("grid_id","grid_um","niche_labels")}
            grid["bands"] = _read8(c["bands"])
            prev = json.loads(_read8(d["manifest_json"]))
    cfg = json.loads(saved["manifest_json"])
    if (cfg["run_id"] != saved["run_id"] or
            ids != [saved[k] for k in ("grid_id","region_run_id","distance_run_id","nn_run_id")]):
        raise ValueError("上游结果和第八部分不是同一版本，请核对存档")
    if not cfg.get("color_maping"):
        cfg["color_maping"] = prev.get("color_maping", {})
    cfg["simulated"] = bool(cfg.get("simulated") or prev.get("simulated"))
    print("读取", path or "内存 adata_sp", "版本", saved["run_id"])
    return saved, cfg, grid, path


# %% 8.1  承接 7C 的完整对象。核对 7A 目标行号及 4B–7C 版本
from copy import copy as _copy8
from hashlib import sha256
from importlib import metadata
from io import BytesIO
from tempfile import TemporaryDirectory
from uuid import uuid4
import platform
import shutil
import anndata as ad
from matplotlib.colors import is_color_like, to_hex
from scipy.spatial import cKDTree

ready8 = False
input_path8 = None
if INPUT_H5AD is None and globals().get("adata_sp") is not None:
    source8 = adata_sp
else:
    input_path8 = MAIN_H5AD if INPUT_H5AD is None else Path(INPUT_H5AD).expanduser()
    if not input_path8.is_file():
        raise FileNotFoundError(f"未找到 {input_path8}，请在 8.0 指定 INPUT_H5AD")
    source8 = ad.read_h5ad(input_path8)
print("实际输入", input_path8.resolve() if input_path8 is not None else "内存 adata_sp")
obs = source8.obs
N = len(obs)
up8 = ("spatial_grid","spatial_regions","spatial_distance","spatial_nn")
missing8 = [k for k in up8 if k not in source8.uns]
if missing8 or not {"spatial_um","nearest_um","nearest_target_row"}.issubset(source8.obsm):
    raise ValueError(f"请读取保留 7A 距离、目标行号及全部上游表的对象，缺失表 {missing8}")
s4,s5,s6,s7 = [source8.uns[k] for k in up8]
seg8 = source8.uns.get("spatial_segmentation",{})
signed_layer8 = source8.uns.get("spatial_signed_distance",{})
epi8 = source8.uns.get("spatial_epithelial",{})
clin8 = source8.uns.get("spatial_distance_stats",{})
cfg4_8,cfg7a8,cfg7c8 = [json.loads(v.get("manifest_json","{}")) for v in (s4,s7,clin8)]
if s7.get("stage") != "7A":
    raise ValueError("请使用新版 7A 生成的 K1 矩阵，7B 的上皮距离不能替代")
if (not all(t["grid_id"] == s4["grid_id"] for t in (s5,s6,s7,seg8,signed_layer8))
        or not (s5["segmentation_id"] == seg8["run_id"] == signed_layer8["segmentation_id"] ==
                s6["segmentation_id"] == cfg7a8["segmentation_id"])
        or not (s4["run_id"] == s5["niche_run_id"] == s6["niche_run_id"] == cfg7a8["niche_run_id"])
        or not (signed_layer8["run_id"] == s6["signed_run_id"] == cfg7a8["signed_run_id"])):
    raise ValueError("上游底图、标注、分割或距离版本发生改变。请从同一轮 7C 完整存档开始")
# 7B/C 是随对象保留的独立上皮分析。仅使用 7A 的项目不依赖 7B 或 7C 的衍生列。
for layer8 in (epi8,clin8):
    if layer8 and (layer8["region_run_id"] != s5["run_id"] or layer8["grid_id"] != s4["grid_id"]
                   or layer8["distance_run_id"] != s6["run_id"]):
        raise ValueError("当前 7B 或 7C 关联了其他空间版本")
if clin8 and (clin8["epithelial_run_id"] != epi8.get("run_id") or cfg7c8.get("nn_run_id") not in (None,s7["run_id"])):
    raise ValueError("7C 与 7A 或 7B 的版本不匹配，请核对第七部分存档")
ids8 = obs.index.to_numpy(dtype=object,copy=True)
xy8 = np.asarray(source8.obsm["spatial_um"],dtype=np.float64)
if (not N or obs.index.hasnans or obs.sa_partition.isna().any() or obs.sa_in_tissue.isna().any()
        or not pd.api.types.is_bool_dtype(obs.sa_in_tissue) or not np.issubdtype(np.asarray(source8.obsm["nearest_target_row"]).dtype, np.signedinteger)):
    raise ValueError("请核对完整细胞 ID、空间分区、组织掩膜和目标行号类型")
inside8 = obs.sa_in_tissue.to_numpy(bool)
version_keys8 = [*up8, "spatial_segmentation","spatial_signed_distance","spatial_epithelial","spatial_distance_stats"]
versions8 = {k:source8.uns.get(k,{}).get("run_id") for k in version_keys8}
demo8 = bool(SIMULATED8 or source8.uns.get("demo9",False) or cfg7a8.get("simulated") or cfg7c8.get("simulated"))
if demo8:
    warnings.warn("人工模拟数据，仅用于核验流程")
if not globals().get("color_maping"):
    color_maping = (source8.uns.get("color_maping") or cfg7c8.get("color_maping") or cfg7a8.get("color_maping")
                    or cfg4_8.get("color_maping") or {})
if not isinstance(color_maping,dict):
    raise TypeError("请恢复项目颜色字典 color_maping")
if (source8.is_view or source8.isbacked or not obs.index.is_unique or not np.array_equal(ids8, s7["cell_ids"])
        or xy8.shape != (N, 2) or not np.isfinite(xy8).all()
        or not all(s["grid_id"] == s4["grid_id"] for s in [s5, s6, s7])
        or s5["run_id"] != s6["region_run_id"] or s5["run_id"] != s7["region_run_id"]
        or s6["run_id"] != s7["distance_run_id"]):
    raise ValueError("对象已筛选、重排或上游版本变化，请用完整第七部分结果")
part8, core8, pat8 = [s7[k + "_qc"].reset_index(drop=True).copy() for k in ("partition", "core", "patient")]
for t in [part8, core8, pat8]:
    for col in t.select_dtypes(include="category"):
        t[col] = t[col].astype(object)
p8 = pd.Index(part8.partition_id).get_indexer(obs.sa_partition)
p_to_c8 = pd.Index(core8.core_uid).get_indexer(part8.core_uid)
ok_core8 = core8.coverage_status.isin(["single_partition", "confirmed_disjoint"]) & core8.tissue_mm2.gt(0)
pat_keys = ["tech_std", "patient_id"]
c_to_pat8 = pd.MultiIndex.from_frame(pat8[pat_keys]).get_indexer(pd.MultiIndex.from_frame(core8[pat_keys]))
c_to_pat8[~core8.patient_status.eq("ok").to_numpy()] = -1
if ((p8 < 0).any() or (p_to_c8 < 0).any() or not np.array_equal(part8.core_uid.to_numpy()[p8], obs.sa_core_uid)
        or not np.array_equal(np.bincount(p8, minlength=len(part8)), part8.n_input)
        or not np.array_equal(c_to_pat8 >= 0, core8.patient_status.eq("ok"))):
    raise ValueError("细胞、分区、芯或患者编号与第七部分不匹配")
d7 = np.asarray(source8.obsm["nearest_um"])
hit7 = np.asarray(source8.obsm["nearest_target_row"])
if d7.shape != hit7.shape or d7.shape != (N, len(s7["target_types"])):
    raise ValueError("第七部分距离矩阵或目标行号异常")
# 确认身份仍符合 7A 的分区表。允许已有登记的患者或分组在个别细胞行为空。
for col8, field8 in [("sample_std","sample_std"),("tech_std","tech_std"),("spatial_group","spatial_group"),
                     ("spatial_partition","partition"),("patient_id","patient_id"),("class","group")]:
    if col8 not in obs and col8 in ("patient_id","class"):
        continue
    now8 = obs[col8].astype("string").str.strip().fillna("")
    diff8 = now8.ne(part8[field8].fillna("").astype(str).to_numpy()[p8])
    if col8 in ("patient_id","class"):
        diff8 &= now8.ne("")
    if diff8.any():
        raise ValueError(f"{col8} 与 7A 登记的分区不一致")
if (not part8.partition_id.is_unique or not core8.core_uid.is_unique or pat8.duplicated(pat_keys).any()
        or ((c_to_pat8 >= 0) & ~ok_core8.to_numpy()).any()
        or not np.array_equal(np.bincount(c_to_pat8[c_to_pat8 >= 0],minlength=len(pat8)),pat8.n_cores)):
    raise ValueError("分区、芯或患者身份不唯一，或已登记的合格芯数不一致")
if not isinstance(QUERY_BATCH8,int) or QUERY_BATCH8<1:
    raise ValueError("QUERY_BATCH8 须为正整数")
print("分区",len(part8),"core",len(core8),"平台内患者",len(pat8),"7C 编号",clin8.get("run_id","未使用"))
print("平台", part8.tech_std.unique(), "第七部分注释", s7["annotation"], "细胞", N)
for col in dict.fromkeys([s7["annotation"], "cellanno_l2", "celltype", "leiden2_l1"]):
    if col in obs:
        print(col, obs[col].dropna().unique().tolist())
if (not isinstance(K_VALUES8,(tuple,list)) or not K_VALUES8 or
        any(isinstance(v,bool) or not isinstance(v,(int,np.integer)) or v not in (1,3) for v in K_VALUES8)):
    raise ValueError("K_VALUES8 请填 (1,) 或 (1, 3)")
ks8 = tuple(sorted({1,*map(int,K_VALUES8)}))
do3_8 = 3 in ks8
if EXPORT_CELL_CSV8 is not None and not isinstance(EXPORT_CELL_CSV8,bool):
    raise TypeError("EXPORT_CELL_CSV8 请填 None、True 或 False")
export_cells8 = N<=200000 if EXPORT_CELL_CSV8 is None else EXPORT_CELL_CSV8
d3_7 = None
if do3_8:
    recorded3_8 = 3 in set(map(int,s7.get("k_values",cfg7a8.get("k_values",[1]))))
    key3_8 = cfg7a8.get("matrix_keys",{}).get("3","nearest_k3_mean_um")
    if recorded3_8:
        if key3_8 not in source8.obsm or source8.obsm[key3_8].shape!=d7.shape:
            raise ValueError("7A 声明做过 K3，但矩阵缺失或列数与 K1 不符。请核对 7A 存档")
        d3_7 = np.asarray(source8.obsm[key3_8])
    else:
        warnings.warn("本轮 7A 没有保存 K3，8.6 将对指定目标补算 K3，K1 仍匹配后复用")
print("本轮 K",ks8,"7A 存有 K3 并已载入",d3_7 is not None,"导出逐细胞 CSV",export_cells8)
configuration8 = tuple(K_VALUES8)


# %% 8.2  确定重点方向，真实成员优先。第九部分需要两个独立中心标签、同一列以及同一 T 目标定义
ready8 = False
ann7 = str(s7["annotation"])
columns8 = list(dict.fromkeys(k for k in ["cellanno_l2",ann7,"celltype","leiden2_l1"] if k in obs))
if CENTER_SETS8 is not None:
    if not isinstance(CENTER_SETS8,dict) or any(not isinstance(v,(tuple,list)) or len(v)!=2 for v in CENTER_SETS8.values()):
        raise ValueError("CENTER_SETS8 的每个值请用 (注释列, [真实成员])")
    columns8 += [v[0] for v in CENTER_SETS8.values()]
if TARGET_SET8 is not None:
    if not isinstance(TARGET_SET8,(tuple,list)) or len(TARGET_SET8)!=3:
        raise ValueError("TARGET_SET8 请用 (显示名, 注释列, [真实成员])")
    columns8.append(TARGET_SET8[1])
columns8 = list(dict.fromkeys(columns8))
annotations8,actual8 = {},{}
for k in columns8:
    if k not in obs:
        raise KeyError(f"找不到注释列 {k}，请在 8.0 修改")
    v = obs[k].astype("string").str.strip().fillna("")
    names = [s for s in v.unique() if s and s.casefold() != "unknown"]
    actual8[k] = {s.casefold():s for s in names}
    if len(names) != len(actual8[k]):
        raise ValueError(f"{k} 有仅大小写不同的类别，请先核对")
    annotations8[k] = v.to_numpy(dtype=object)
if (not np.array_equal(np.where(annotations8[ann7]=="","UNKNOWN",annotations8[ann7]),obs.sa_nn_type.to_numpy())
        or not np.array_equal(inside8 & np.isin(annotations8[ann7],s7["center_types"]),obs.sa_nn_center.to_numpy(bool))):
    raise ValueError("7A 原始注释或中心资格发生改变，请先更新 7A")
centers8 = CENTER_SETS8
target8 = TARGET_SET8
if centers8 is None:
    centers8 = {}
    common8 = next((k for k in columns8 if {"myocaf","icaf"}.issubset(actual8[k])),None)
    # 亚型完整时避免同时保存重叠的 CAF 总类。若需要总类，可显式补进 CENTER_SETS8。
    for name in (["myocaf","icaf"] if common8 is not None else ["caf","myocaf","icaf"]):
        key = common8 if common8 is not None and name!="caf" else next((k for k in columns8 if name in actual8[k]),None)
        if key is not None:
            label = actual8[key][name]
            centers8[label] = (key,[label])
    if not centers8:
        for key in dict.fromkeys([ann7,*columns8]):
            label = next((actual8[key][v] for v in ("fibroblast","fibro") if v in actual8[key]),None)
            if label is not None:
                centers8[label] = (key,[label])
                warnings.warn(f"未检测到已标注的 CAF，沿用原注释 {label} 进行描述，不能用于第九部分亚型检验")
                break
if target8 is None:
    for key in dict.fromkeys([ann7,"celltype",*columns8]):
        label = next((actual8[key][v] for v in ("t","t_cell","t cell","tcell","t_cells","t cells","tcells")
                      if v in actual8.get(key,{})),None)
        if label is not None:
            target8 = (label,key,[label])
            break
if not centers8 or target8 is None:
    raise ValueError("请按 8.1 的实际标签在 8.0 指定 CENTER_SETS8 和 TARGET_SET8。混合 T/NK 不自动视为 T")
target_label,target_key,target_members = target8
focus_defs = [(a,k,aa,target_label,target_key,target_members) for a,(k,aa) in centers8.items()]
pairs7 = [(a, b) for a in s7["center_types"] for b in s7["target_types"] if a != b]
if OTHER_PAIRS8 is not None:
    if any(not isinstance(x,(list,tuple)) or len(x)!=2 for x in OTHER_PAIRS8):
        raise ValueError("OTHER_PAIRS8 请填方向元组列表，或 []")
    pairs7 = list(dict.fromkeys(tuple(x) for x in OTHER_PAIRS8))
    if any(a not in s7["center_types"] or b not in s7["target_types"] for a, b in pairs7):
        raise ValueError("OTHER_PAIRS8 请选择第七部分实际计算的方向")
definitions8 = []
for number, (a, ak, aa, b, bk, bb) in enumerate(focus_defs + [(a, ann7, [a], b, ann7, [b]) for a, b in pairs7]):
    for label, key, members in [(a, ak, aa), (b, bk, bb)]:
        if (not isinstance(label,str) or not label.strip() or not isinstance(members, (list, tuple)) or not members or len(set(members)) != len(members)
                or not set(members).issubset(actual8[key].values())):
            raise ValueError(f"请核对 {label} 在 {key} 中的真实成员 {members}")
    definitions8.append(dict(center_type=str(a), target_type=str(b), center_key=ak, target_key=bk,
        center_members=json.dumps(sorted(aa), ensure_ascii=False), target_members=json.dumps(sorted(bb), ensure_ascii=False),
        focus=number < len(focus_defs)))
pair_defs8 = pd.DataFrame(definitions8).drop_duplicates(
    ["center_key", "center_members", "target_key", "target_members"]).reset_index(drop=True)
pair_defs8.insert(0, "pair_id", [f"D{i + 1:03d}" for i in range(len(pair_defs8))])
print(pair_defs8.loc[pair_defs8.focus].to_string(index=False))
print("总方向数", len(pair_defs8), "第六部分分带", list(s6["bands"].band))
# 汇报默认 9.2 是否具备两条所需方向。自定义目标时请同步指定 T_MEMBERS9。
src_meta8 = [(k, str(mm[0]).casefold()) for k,mm in centers8.values() if len(mm)==1]
common_keys8 = [k for k in columns8 if (k,"myocaf") in src_meta8 and (k,"icaf") in src_meta8]
if not common_keys8:
    warnings.warn("当前重点方向不含同一列的 myoCAF 和 iCAF。可在 8.0 明确两亚型后重算，或在 9.0 指定一对已计算的亚型")
if len(target_members)!=1 or str(target_members[0]).casefold() not in {"t","tcell","tcells","t_cell","t_cells","t cell","t cells"}:
    print("非默认 T 集合。第九部分使用前须确认这些标签均为目标 T 细胞，并指定 T_MEMBERS9",target_members)
if not len(pat8):
    warnings.warn("无合格患者，保留分区和 core 描述。第九部分需要有效患者 ID")
setup8 = json.dumps([CENTER_SETS8,TARGET_SET8,OTHER_PAIRS8],ensure_ascii=False)
checked8 = list(dict.fromkeys([*columns8,"sa_partition","sa_in_tissue","sa_ix","sa_iy","sa_core_uid","sa_niche",
              "sa_compartment","sa_region_uid","sa_region_id","tumor_boundary_band","tumor_signed_boundary_um",
              "sa_nn_center","sa_nn_type",*[k for k in ("class","patient_id","tech_std","NICHES") if k in obs]]))
obs_hash8 = pd.util.hash_pandas_object(obs[checked8],index=True)
xy_hash8 = sha256(np.ascontiguousarray(xy8,dtype="<f8")).hexdigest()


# %% 8.3  复用同一张图上的像素 Niche、组织分区和完整距离带。逐分区核对第五、六部分面积
niches8 = list(s4["niche_labels"])
comps8 = ["nest_proxy", "stroma_proxy", "unresolved"]
bands8 = s6["bands"].sort_values("band_id").reset_index(drop=True).copy()
K8, B8 = len(niches8), len(bands8)
pixel8 = float(s4["pixel_mm2"])
if (list(obs.sa_niche.cat.categories) != niches8 or list(obs.sa_compartment.cat.categories) != comps8
        or list(obs.tumor_boundary_band.cat.categories) != bands8.band.tolist()
        or not np.array_equal(bands8.band_id, np.arange(B8))):
    raise ValueError("Niche、区域或距离带的分类顺序变化")
cn8 = obs.sa_niche.cat.codes.to_numpy(dtype=np.int32)
comp8 = obs.sa_compartment.cat.codes.to_numpy(dtype=np.int32)
band8 = obs.tumor_boundary_band.cat.codes.to_numpy(dtype=np.int32)
signed8 = obs.tumor_signed_boundary_um.to_numpy(float)
region8 = s5["region_area"].reset_index(drop=True).copy()
rid8 = pd.Index(region8.region_uid).get_indexer(obs.sa_region_uid)
ix8, iy8 = (obs[k].to_numpy(int) for k in ["sa_ix", "sa_iy"])
px_nc = np.zeros((len(part8), K8, 3), dtype=np.int64)
px_nb = np.zeros((len(part8), K8, B8), dtype=np.int64)
part_rows8 = obs.groupby("sa_partition", observed=True).indices
# 即便质心仍落在原像素，亚像素位移也会改变真实最近邻。核对 4B 保存的坐标与主注释摘要。
cn_raw8 = pd.Categorical(obs.NICHES,categories=niches8[:-1]).codes.astype(np.int32)
ct_raw8 = pd.Categorical(obs.celltype,categories=cfg4_8["celltype_labels"]).codes.astype(np.int64)
if ((cn_raw8<0) & obs.NICHES.notna().to_numpy()).any() or (ct_raw8<0).any():
    raise ValueError("主注释或 Niche 已变化，需先更新 4B")
cn_raw8[cn_raw8<0] = K8-1
if not np.isclose(pixel8,float(s4["grid_um"])**2/1e6,atol=1e-15,rtol=1e-12):
    raise ValueError("像素面积与 4A 步长不符")
for p, pid in enumerate(part8.partition_id):
    rows = part_rows8[pid]
    ij = (iy8[rows], ix8[rows])
    order8 = rows[np.argsort(ids8[rows].astype(str),kind="stable")]
    checkxy8 = sha256("\0".join(ids8[order8].astype(str)).encode("utf-8"))
    checkxy8.update(np.ascontiguousarray(xy8[order8],dtype="<f8"))
    checklabel8 = sha256(np.ascontiguousarray(cn_raw8[order8],dtype="<i4"))
    checklabel8.update(np.ascontiguousarray(ct_raw8[order8],dtype="<i8"))
    with np.load(BytesIO(s4["maps_npz"][pid].tobytes()), allow_pickle=False) as m4, \
         np.load(BytesIO(s5["maps_npz"][pid].tobytes()), allow_pickle=False) as m5, \
         np.load(BytesIO(s6["maps_npz"][pid].tobytes()), allow_pickle=False) as m6:
        if (m4["xy_id_sha256"].item() != checkxy8.hexdigest() or m4["labels_sha256"].item() != checklabel8.hexdigest()
                or m4["run_id"].item()!=s4["run_id"] or m5["niche_run_id"].item()!=s4["run_id"]
                or m6["signed_run_id"].item()!=signed_layer8["run_id"]
                or any(m["segmentation_id"].item()!=seg8["run_id"] for m in (m5,m6))):
            raise ValueError(f"{pid} 的原始质心、细胞 ID、Niche、主注释或空间版本不一致")
        if (any(m["partition_id"].item() != pid or m["grid_id"].item() != s4["grid_id"] for m in (m4, m5, m6))
                or m5["run_id"].item() != s5["run_id"] or m6["run_id"].item() != s6["run_id"]
                or m6["region_run_id"].item() != s5["run_id"]):
            raise ValueError(f"{pid} 像素版本或分区不对应")
        mask, cn, comp, bb = m4["tissue"], m4["cn"].astype(np.int32), m5["compartment"].astype(np.int16), m6["band_id"]
        expected_xy = np.floor((xy8[rows] - m4["origin_xy_um"]) / s4["grid_um"])
        if (not (mask.shape==cn.shape==comp.shape==bb.shape)
                or ((ix8[rows]<0)|(iy8[rows]<0)|(ix8[rows]>=mask.shape[1])|(iy8[rows]>=mask.shape[0])).any()
                or not np.array_equal(expected_xy, np.column_stack([ij[1], ij[0]]))
                or not np.array_equal(mask[ij], inside8[rows]) or not np.array_equal(cn[ij], cn8[rows])
                or not np.array_equal(comp[ij] - 1, comp8[rows]) or not np.array_equal(bb[ij], band8[rows])
                or not np.array_equal(m6["signed_um"][ij], signed8[rows], equal_nan=True)
                or not np.array_equal(m5["region_id"][ij], obs.sa_region_id.iloc[rows].to_numpy())):
            raise ValueError(f"{pid} 的细胞与像素标签或有符号距离不一致")
    if (np.any((cn[mask]<0)|(cn[mask]>=K8)) or np.any((comp[mask]<1)|(comp[mask]>3))
            or np.any((bb>=0)&(~mask | (bb>=B8)))):
        raise ValueError(f"{pid} 的像素类别编码越界")
    px_nc[p] = np.bincount(cn[mask] * 3 + comp[mask] - 1, minlength=K8 * 3).reshape(K8, 3)
    good = mask & (bb >= 0)
    px_nb[p] = np.bincount(cn[good] * B8 + bb[good], minlength=K8 * B8).reshape(K8, B8)
del cn_raw8,ct_raw8
cell_reg = np.flatnonzero(rid8 >= 0)
if (not np.array_equal(region8.partition_id.to_numpy()[rid8[cell_reg]], obs.sa_partition.to_numpy()[cell_reg])
        or not np.array_equal(region8.region_id.to_numpy()[rid8[cell_reg]], obs.sa_region_id.to_numpy()[cell_reg])):
    raise ValueError("区域唯一编号与分区内连通区域编号不一致")
if (not np.array_equal(inside8, cn8 >= 0) or not np.array_equal(rid8 >= 0, np.isin(comp8, [0, 1]))
        or not np.array_equal(band8 >= 0, np.isfinite(signed8)) or ((signed8 < 0) & (comp8 != 0)).any()
        or ((signed8 > 0) & (comp8 != 1)).any() or not np.allclose(px_nc.sum(axis=(1, 2)) * pixel8, part8.tissue_mm2)):
    raise ValueError("组织、连通区域、距离符号或面积不守恒")
idx_nc = pd.MultiIndex.from_product([part8.partition_id, niches8])
v5 = s5["partition_niche_overlap"].set_index(["partition_id", "niche"]).reindex(idx_nc)
if not np.allclose(px_nc.sum(axis=2).ravel() * pixel8, v5.niche_area_mm2):
    raise ValueError("Niche 面积与第五部分不符")
if not np.allclose(px_nc.reshape(-1, 3) * pixel8, v5[["nest_mm2", "stroma_mm2", "unresolved_mm2"]].fillna(0)):
    raise ValueError("Niche 的分区面积与第五部分不符")
idx_b = pd.MultiIndex.from_product([part8.partition_id, range(B8)])
v6 = s6["partition_bands"].set_index(["partition_id", "band_id"]).reindex(idx_b)
scope6 = str(s6["scope"])
compare6 = px_nb.sum(axis=1) if scope6 == "all_tissue" else px_nb[:, niches8.index(scope6), :]
if not np.array_equal(compare6.ravel(), v6.n_pixels.fillna(0).to_numpy()):
    raise ValueError("距离带面积与第六部分不符")
print("第六部分统计范围", scope6, "本节使用存储的完整距离层，按各 Niche 分别统计")
print("可分带的组织像素", int(px_nb.sum()), "可分带细胞", int((band8 >= 0).sum()))


# %% 8.4  给每个空间层级统一编号。不同层级相互重叠，切勿跨层级相加
# 未分配 Niche、未判定组织分别保留，作为质控类别。单个连通癌巢或间质另按 region_uid 统计。
unit_cn = pd.DataFrame({"niche": niches8})
unit_comp = pd.DataFrame({"compartment": comps8})
unit_b = bands8.copy()
unit_b["compartment"] = np.where(unit_b.hi_um.le(0), "nest_proxy", "stroma_proxy")
zone_tables = {"niche": unit_cn, "compartment": unit_comp, "band": unit_b,
               "niche_compartment": unit_cn.merge(unit_comp, how="cross"),
               "niche_band": unit_cn.merge(unit_b, how="cross")}
local8 = dict(niche=cn8, compartment=comp8, band=band8, niche_compartment=np.where(inside8, cn8 * 3 + comp8, -1),
              niche_band=np.where(band8 >= 0, cn8 * B8 + band8, -1))
zone_offsets = {}
zone_frames = []
for scope, frame in zone_tables.items():
    zone_offsets[scope] = sum(map(len, zone_frames))
    zone_frames.append(frame.assign(scope=scope))
zones8 = pd.concat(zone_frames, ignore_index=True)
zones8["zone_id"] = np.arange(len(zones8))
zones8["band_id"] = zones8.band_id.fillna(-1).astype(int)
zones8["main_band"] = zones8.main_band.eq(True)
for col in ["band", "niche", "compartment"]:
    zones8[col] = zones8[col].astype("string").fillna("")
Z8 = len(zones8)
pp8 = np.column_stack([px_nc.sum(axis=2), px_nc.sum(axis=1), px_nb.sum(axis=1),
                       px_nc.reshape(len(part8), -1), px_nb.reshape(len(part8), -1)])
# 同一平台的同一患者合并所有允许合并的芯。缺失或冲突患者不进入患者层级。
meta8 = ["tech_std", "patient_id", "group"]
levels8 = {
    "partition": (part8[["partition_id", "core_uid", "core_id", *meta8]], np.arange(len(part8))),
    "core": (core8[["core_uid", "core_id", "coverage_status", "core_qc_pass", *meta8]],
            np.where(ok_core8.to_numpy()[p_to_c8], p_to_c8, -1)),
    "patient": (pat8[[*meta8, "n_cores"]], c_to_pat8[p_to_c8])}
areas8 = {}
for level, (meta, p_to_unit) in levels8.items():
    keep = p_to_unit >= 0
    pixels = np.zeros((len(meta), Z8), dtype=np.int64)
    np.add.at(pixels, p_to_unit[keep], pp8[keep])
    area = meta.merge(zones8, how="cross")
    area["n_pixels"] = pixels.ravel().astype(float)
    if level == "core":
        area.loc[~np.repeat(ok_core8.to_numpy(), Z8), "n_pixels"] = np.nan
    # 与第五部分一致。某 Niche 有组织，但全部未判定时，其癌巢和间质面积均缺失。
    for key, nc in [("compartment", 1), ("niche_compartment", K8)]:
        offset = zone_offsets[key]
        counts = pixels[:, offset:offset + nc * 3].reshape(-1, nc, 3) if len(meta) else np.zeros((0, nc, 3))
        unknown_only = (counts[:, :, 2] > 0) & (counts[:, :, :2].sum(axis=2) == 0)
        iu, ic = np.nonzero(unknown_only)
        for cls in (0, 1):
            area.loc[iu * Z8 + offset + ic * 3 + cls, "n_pixels"] = np.nan
    # 整个单位均没有可定义边界时分带面积留空。可测单位内未覆盖某带为 0。
    measurable = np.bincount(p_to_unit[keep], weights=px_nb.sum(axis=(1, 2))[keep], minlength=len(meta)) > 0
    area.loc[area.band_id.ge(0) & ~np.repeat(measurable, Z8), "n_pixels"] = np.nan
    area["area_mm2"] = area.n_pixels * pixel8
    areas8[level] = area
print("每个统计单位的分层组合数", Z8, "连通区域数", len(region8))


# %% 8.5  共用的分区检索函数。输入输出均按本轮中心行排列，不构造细胞两两矩阵
# block 已包含分区 ID。known1、known3 是全分区结果。K1 原目标在本区即可沿用。
# 7A 没有保存三个目标的身份。若缩小候选区域，须重新找三个不同目标，不能只检查第一个。
def nearest_in_zone8(src, tar, block, known1=None, known3=None):
    want3 = do3_8
    hit = np.full(len(src), -1, np.int32)
    mean3 = np.full(len(src), np.nan) if want3 else None
    ok = block[src] >= 0
    if known1 is not None:
        ok &= known1 >= 0
        have = np.flatnonzero(ok)
        same = have[block[src[have]] == block[known1[have]]]
        hit[same] = known1[same]
        need3 = np.isfinite(known3) if want3 else False
        ok &= (hit < 0) | need3
    pos = np.flatnonzero(ok)
    if not len(pos) or not len(tar):
        return hit, mean3
    # 逐分区、逐区域建树。一个空间层仅对当前目标集合建树，供多个中心类型共用。
    targets = pd.Series(block[tar]).groupby(block[tar], sort=False).indices
    batches = pd.Series(block[src[pos]]).groupby(block[src[pos]], sort=False).indices
    for code, group in batches.items():
        if code not in targets:
            continue
        idx = pos[group]
        dest = tar[targets[code]]
        if known1 is not None and want3:
            # 同一区域包含该分区的全部目标时，局部与全分区为同一个搜索问题。
            if len(dest) == n_by_part[p8[dest[0]]]:
                hit[idx], mean3[idx] = known1[idx], known3[idx]
                continue
            if len(dest)<3:
                idx = idx[hit[idx]<0]
                if not len(idx):
                    continue
        tree = cKDTree(xy8[dest])
        count = min(len(dest), 4 if want3 else 3)   # 多取一个邻居供排除自身
        for start in range(0,len(idx),QUERY_BATCH8):
            local = idx[start:start+QUERY_BATCH8]
            rows = src[local]
            d, col = tree.query(xy8[rows], k=count, p=2, eps=0)
            d = np.asarray(d).reshape(len(rows),count)
            candidate = dest[np.asarray(col).reshape(len(rows),count)]
            d[candidate==rows[:,None]] = np.inf
            j = d.argmin(axis=1)
            best = d[np.arange(len(rows)),j]
            pick = candidate[np.arange(len(rows)),j]
            valid = np.isfinite(best) & (hit[local] < 0)
            # 与 7A 相同。不同细胞同坐标保留零距离，等距时按真实细胞 ID 决定 K1。
            for i in np.flatnonzero(valid & ((d==best[:,None]).sum(axis=1)>1)):
                near = dest[tree.query_ball_point(xy8[rows[i]],np.nextafter(best[i],np.inf))]
                near = near[near!=rows[i]]
                sq = np.sum((xy8[near]-xy8[rows[i]])**2,axis=1)
                tied = near[sq==sq.min()]
                pick[i] = tied[ids8[tied].argmin()]
            hit[local[valid]] = pick[valid]
            if want3 and count>=3:
                d.sort(axis=1)
                enough = np.isfinite(d[:,2])
                mean3[local[enough]] = d[enough,:3].mean(axis=1)
    return hit, mean3


# %% 8.6  同一目标集合只处理一次。每次汇总一层，不拼接 5 倍的细胞长表
ready8 = False
if configuration8!=tuple(K_VALUES8) or setup8!=json.dumps([CENTER_SETS8,TARGET_SET8,OTHER_PAIRS8],ensure_ascii=False):
    raise ValueError("设置已改变。请从 8.0 开始重新运行")
calculation8 = (configuration8,setup8)
pair_parts8 = {lev:[] for lev in levels8}
region_parts8, checks8, member_parts8 = [],[],[]
links8 = {k:[] for k in ks8}
s7_targets = list(s7["target_types"])
# 先共同聚合 K1 与 K3，避免同一个目标、方向、空间层分别建树和分组两次。
agg8 = dict(n_center=("d","size"),n_valid=("d","count"),median_um=("d","median"),
    within_n_valid=("within","count"),within_median_um=("within","median"),
    matched_base_um=("paired","median"),median_shift_um=("shift","median"),n_changed=("changed","sum"))
if do3_8:
    agg8.update(n_valid_k3=("d3","count"),median_um_k3=("d3","median"),
        within_n_valid_k3=("local3","count"),within_median_um_k3=("local3","median"),
        matched_base_um_k3=("paired3","median"),median_shift_um_k3=("shift3","median"),
        k1_on_valid3_um=("k1common","median"),within_k1_on_valid3_um=("local1common","median"))
for (tkey,tset),defs in pair_defs8.groupby(["target_key","target_members"],sort=False,observed=True):
    tg = inside8 & np.isin(annotations8[tkey],json.loads(tset))
    tar8 = np.flatnonzero(tg)
    centers = np.zeros(N,bool)
    for pair in defs.itertuples():
        centers |= inside8 & np.isin(annotations8[pair.center_key],json.loads(pair.center_members))
    src8_all = np.flatnonzero(centers)
    n_by_part = np.bincount(p8[tar8],minlength=len(part8))
    # 以实际成员判断能否复用，不凭显示名。跨注释列也可精确匹配 7A 的 T 列。
    choices = pd.unique(annotations8[ann7][tar8])
    j8 = s7_targets.index(choices[0]) if len(choices)==1 and choices[0] in s7_targets else None
    can_reuse = j8 is not None and np.array_equal(tg, inside8 & (annotations8[ann7]==s7_targets[j8]))
    reuse1 = obs.sa_nn_center.to_numpy(bool)[src8_all] & can_reuse
    reuse3 = reuse1 & (d3_7 is not None)
    base_hit = np.full(len(src8_all),-1,np.int32)
    base_dist = np.full(len(src8_all),np.nan)
    base3 = np.full(len(src8_all),np.nan) if do3_8 else None
    if reuse1.any():
        rr8 = src8_all[reuse1]
        existing8 = hit7[rr8,j8]
        if (existing8 < -1).any() or (existing8 >= N).any():
            raise ValueError("7A 目标行号越界")
        base_hit[reuse1],base_dist[reuse1] = existing8,d7[rr8,j8]
        if reuse3.any():
            base3[reuse3] = d3_7[src8_all[reuse3],j8]
    todo8 = (~reuse3 if do3_8 else ~reuse1)
    if todo8.any():
        ix_do8 = np.flatnonzero(todo8)
        calc1,calc3 = nearest_in_zone8(src8_all[ix_do8],tar8,p8)
        new1 = ~reuse1[ix_do8]
        base_hit[ix_do8[new1]] = calc1[new1]
        if do3_8:
            base3[ix_do8] = calc3
        del calc1,calc3
    avail8 = n_by_part[p8[src8_all]] - tg[src8_all].astype(int)
    if not np.array_equal(base_hit>=0,avail8>=1):
        raise ValueError("7A 的 K1 缺失状态与分区可用目标数不一致")
    take8 = np.flatnonzero(base_hit>=0)
    for offset8 in range(0,len(take8),QUERY_BATCH8):
        rr8 = take8[offset8:offset8+QUERY_BATCH8]
        from8,to8 = src8_all[rr8],base_hit[rr8]
        actual8_um = np.linalg.norm(xy8[from8]-xy8[to8],axis=1)
        fresh8 = ~reuse1[rr8]
        base_dist[rr8[fresh8]] = actual8_um[fresh8]
        if ((to8==from8).any() or not tg[to8].all() or np.any(p8[to8]!=p8[from8])
                or not np.allclose(base_dist[rr8],actual8_um,rtol=1e-12,atol=1e-10)):
            raise ValueError("7A 配对与目标、分区或原始质心不符")
    if (not np.array_equal(np.isfinite(base_dist),avail8>=1) or np.isinf(base_dist).any()
            or np.any(base_dist<0)):
        raise ValueError("K1 数值异常")
    if do3_8 and (not np.array_equal(np.isfinite(base3),avail8>=3) or np.isinf(base3).any()
            or np.any(base3<0) or np.any(base3+1e-9<base_dist)):
        raise ValueError("K3 均距与分区内可用目标数或 K1 不一致")
    print("目标",tset,"中心并集",len(src8_all),"7A 直接复用 K1",int(reuse1.sum()),"K3",int(reuse3.sum()))

    hits8,means8,counts8 = {},{},{}
    for scope,z8 in {**local8,"region":rid8}.items():
        if scope=="region" and not defs.focus.any():
            continue
        # band 和 niche_band 的缺失带不参与受限搜索，严禁把 -1 当作一个有效带。
        zsize8 = len(region8) if scope=="region" else len(zone_tables[scope])
        block8 = rid8 if scope=="region" else np.where(z8>=0,p8*zsize8+z8,-1)
        h8,d38 = nearest_in_zone8(src8_all,tar8,block8,base_hit,base3)
        hits8[scope] = h8
        if do3_8:
            means8[scope] = d38
        # 独立按实际块中目标数核对两种 K 的缺失。空区域、不足 K 和真实零距离分开。
        src_code8,tar_code8 = block8[src8_all],block8[tar8]
        freq8 = np.bincount(tar_code8[tar_code8>=0],minlength=1)
        limit8 = np.zeros(len(src_code8),np.int64)
        take8 = (src_code8>=0)&(src_code8<len(freq8))
        limit8[take8] = freq8[src_code8[take8]]-tg[src8_all[take8]].astype(int)
        rr8 = np.flatnonzero(h8>=0)
        src_ok8,dst_ok8 = src8_all[rr8],h8[rr8]
        if (not np.array_equal(h8>=0,limit8>=1) or not tg[dst_ok8].all()
            or np.any(dst_ok8==src_ok8) or np.any(p8[src_ok8]!=p8[dst_ok8])
            or np.any(block8[src_ok8]!=block8[dst_ok8])):
            raise ValueError(f"{scope} 的受限目标身份、区域或数量不符")
        if do3_8 and (not np.array_equal(np.isfinite(d38),limit8>=3) or np.isinf(d38).any()
                or np.any(d38+1e-9<base3)):
            raise ValueError(f"{scope} 的受限 K3 数量或距离异常")
        if scope=="region":
            region_targets8 = np.bincount(tar_code8[tar_code8>=0],minlength=zsize8)
        else:
            # 同一目标的细胞数只数一次，不随有效中心数或 K 改变。
            for lev8,(meta_unit8,p_to_unit8) in levels8.items():
                if lev8 not in counts8:
                    counts8[lev8] = np.zeros(len(meta_unit8)*Z8,np.int64)
                units8 = p_to_unit8[p8[tar8]]
                use8 = (units8>=0)&(z8[tar8]>=0)
                np.add.at(counts8[lev8],units8[use8]*Z8+zone_offsets[scope]+z8[tar8[use8]],1)
        del block8,src_code8,tar_code8,limit8,freq8,h8,d38,src_ok8,dst_ok8

    for pair in defs.itertuples():
        sel8 = np.flatnonzero(np.isin(annotations8[pair.center_key][src8_all],json.loads(pair.center_members)))
        src = src8_all[sel8]
        d0 = base_dist[sel8]
        if do3_8:
            d03 = base3[sel8]
        checks8.append(dict(pair_id=pair.pair_id,n_center=len(src),n_target=len(tar8),
            reuse_part7=bool(len(src) and reuse1[sel8].all()),n_reused=int(reuse1[sel8].sum()),
            n_valid=int(np.isfinite(d0).sum()),n_defined_band=int((band8[src]>=0).sum()),
            n_reused_k3=int(reuse3[sel8].sum()),n_valid_k3=int(np.isfinite(d03).sum()) if do3_8 else 0))
        if pair.focus:
            for role,which8 in [("center",src),("target",tar8)]:
                member_parts8.append(pd.DataFrame(dict(pair_id=pair.pair_id,role=role,cell_id=ids8[which8])))
            info_link8 = pd.DataFrame(dict(pair_id=pair.pair_id,center_id=ids8[src],center_type=pair.center_type,
                target_type=pair.target_type,partition_id=obs.sa_partition.to_numpy()[src],
                core_uid=obs.sa_core_uid.to_numpy()[src],niche=obs.sa_niche.to_numpy()[src],
                compartment=obs.sa_compartment.to_numpy()[src],region_uid=obs.sa_region_uid.to_numpy()[src],
                signed_um=signed8[src],band_id=band8[src],main_band=np.isin(band8[src],bands8.loc[bands8.main_band,"band_id"])))
            info_link8 = info_link8.join(core8.set_index("core_uid")[meta8],on="core_uid",validate="many_to_one")
            for cc8 in info_link8.select_dtypes(include=["object","string"]):
                if cc8!="center_id":
                    info_link8[cc8] = pd.Categorical(info_link8[cc8])
            link1 = info_link8.copy(deep=False)
            link1["from_part7"],link1["distance_um"] = reuse1[sel8],d0
            target_ids8 = np.full(len(src),"",object)
            good8 = base_hit[sel8]>=0
            target_ids8[good8] = ids8[base_hit[sel8[good8]]]
            link1["target_id"] = target_ids8
            if do3_8:
                link3 = info_link8.copy(deep=False)
                link3["from_part7"],link3["distance_um"] = reuse3[sel8],d03
                # K3 是三个目标的均距，不伪造一个 target_id。Fig8D 只在指定视野恢复三个端点。
        by_level8 = {lev8:[] for lev8 in levels8}
        for scope,h8 in hits8.items():
            if scope=="region" and not pair.focus:
                continue
            h_loc8 = h8[sel8]
            exist8 = h_loc8>=0
            dl = np.full(len(src),np.nan)
            dl[exist8] = np.linalg.norm(xy8[src[exist8]]-xy8[h_loc8[exist8]],axis=1)
            if np.any(dl+1e-9<d0) or np.any(exist8 & ~np.isfinite(d0)):
                raise ValueError(f"{scope} 受限 K1 短于全分区 K1")
            data8 = dict(d=d0,within=dl,paired=np.where(exist8,d0,np.nan),shift=dl-d0,
                         changed=exist8 & (h_loc8!=base_hit[sel8]))
            if do3_8:
                local3 = means8[scope][sel8]
                if np.any(local3+1e-9<dl):
                    raise ValueError(f"{scope} 受限 K3 短于受限 K1")
                data8.update(d3=d03,local3=local3,paired3=np.where(np.isfinite(local3),d03,np.nan),
                    shift3=local3-d03,k1common=np.where(np.isfinite(d03),d0,np.nan),
                    local1common=np.where(np.isfinite(local3),dl,np.nan))
            x8 = pd.DataFrame(data8,copy=False)
            if pair.focus:
                target_ids8 = np.full(len(src),"",object)
                target_ids8[exist8] = ids8[h_loc8[exist8]]
                link1[scope+"_target_id"],link1[scope+"_distance_um"] = target_ids8,dl
                if do3_8:
                    link3[scope+"_distance_um"] = local3
            if scope=="region":
                reg = region8[["region_uid","partition_id","core_uid","compartment","area_mm2",*meta8]].copy()
                reg["pair_id"] = pair.pair_id
                rr8 = rid8[src]
                reg = reg.join(x8.loc[rr8>=0].groupby(rr8[rr8>=0],sort=False).agg(**agg8))
                for name8 in ["n_center","n_valid","within_n_valid","n_changed","n_valid_k3","within_n_valid_k3"]:
                    if name8 in reg:
                        reg[name8] = reg[name8].fillna(0).astype(int)
                reg["n_target"] = region_targets8
                region_parts8.append(reg)
            else:
                zones_src8 = local8[scope][src]
                for lev8,(_,map_unit8) in levels8.items():
                    unit8 = map_unit8[p8[src]]
                    keep8 = (unit8>=0)&(zones_src8>=0)
                    code8 = unit8[keep8]*Z8+zone_offsets[scope]+zones_src8[keep8]
                    stat8 = x8.loc[keep8].groupby(code8,sort=False).agg(**agg8)
                    by_level8[lev8].append(stat8)
            del x8,data8
        if pair.focus:
            links8[1].append(link1)
            if do3_8:
                links8[3].append(link3)
        for lev8 in levels8:
            stat8 = pd.concat(by_level8[lev8]).sort_index()
            if pair.focus:
                stat8 = stat8.reindex(areas8[lev8].index)
            stat8 = stat8.join(areas8[lev8][["zone_id","n_pixels","area_mm2"]])
            for name8 in ["n_center","n_valid","within_n_valid","n_changed","n_valid_k3","within_n_valid_k3"]:
                if name8 in stat8:
                    stat8[name8] = stat8[name8].fillna(0).where(stat8.n_pixels.notna())
            stat8["n_target"] = np.where(stat8.n_pixels.notna(),counts8[lev8][stat8.index],np.nan)
            stat8["target_density_mm2"] = stat8.n_target/stat8.area_mm2.where(stat8.area_mm2>0)
            stat8["pair_id"],stat8["unit_row"] = pair.pair_id,stat8.index//Z8
            pair_parts8[lev8].append(stat8.reset_index(drop=True))
    del hits8,means8,counts8,by_level8,base_hit,base_dist,base3,h8
    print("完成",tset,"方向数",len(defs))

focus_membership = pd.concat(member_parts8,ignore_index=True)
region_raw8 = pd.concat(region_parts8,ignore_index=True)
links_by_k8 = {k:pd.concat(links8[k],ignore_index=True) for k in ks8}
focus_links = links_by_k8[1]
qc_raw8 = pair_defs8.merge(pd.DataFrame(checks8),on="pair_id",validate="1:1")
raw_by_level8 = {lev8:pd.concat(lst8,ignore_index=True) for lev8,lst8 in pair_parts8.items()}
del links8,member_parts8,region_parts8,pair_parts8,link1,info_link8,reg
if do3_8:
    del link3
print(qc_raw8.loc[qc_raw8.focus].to_string(index=False))


# %% 8.7  分开保存 K1、K3。选择门槛只影响 plot_um 等展示列，未筛选计数和中位数仍保留
if isinstance(MIN_VALID8,bool) or not isinstance(MIN_VALID8,int) or MIN_VALID8<1 or not 0<=MIN_BAND_AREA8<np.inf:
    raise ValueError("请核对有效中心数和面积门槛")
if (calculation8!=(tuple(K_VALUES8),setup8)
        or setup8!=json.dumps([CENTER_SETS8,TARGET_SET8,OTHER_PAIRS8],ensure_ascii=False)):
    raise ValueError("改变 K 或方向后请从 8.0 重新计算")
ready8 = False
tables8 = dict(zones=zones8,focus_membership=focus_membership)
for level8,area8 in areas8.items():
    tables8[level8+"_area"] = area8
# K1 的 target_id 可以逐一核对。7A 未保存全部三邻居 ID，故 K3 的 n_changed 留空。
rename3_8 = {c+"_k3":c for c in ("n_valid","median_um","within_n_valid","within_median_um",
                                   "matched_base_um","median_shift_um")}
paired_cols8 = ["k1_on_valid3_um","within_k1_on_valid3_um"]
for stat_k8 in ks8:
    suffix8 = "" if stat_k8==1 else "_k3"
    qc8k = qc_raw8.drop(columns=["n_reused_k3","n_valid_k3"]).copy()
    if stat_k8==3:
        qc8k["n_reused"],qc8k["n_valid"] = qc_raw8.n_reused_k3,qc_raw8.n_valid_k3
        qc8k["reuse_part7"] = qc8k.n_center.gt(0)&qc8k.n_reused.eq(qc8k.n_center)
    tables8["pair_definitions"+suffix8] = qc8k
    tables8["focus_links"+suffix8] = links_by_k8[stat_k8]
    res8 = {}
    for level8,raw8 in {**raw_by_level8,"region":region_raw8}.items():
        if stat_k8==1:
            t = raw8.drop(columns=[*rename3_8,*paired_cols8],errors="ignore")
        else:
            if (raw8.n_valid_k3.gt(raw8.n_valid).any() or raw8.within_n_valid_k3.gt(raw8.within_n_valid).any()
                    or (raw8.median_um_k3+1e-9<raw8.k1_on_valid3_um).any()
                    or (raw8.within_median_um_k3+1e-9<raw8.within_k1_on_valid3_um).any()):
                raise ValueError("K3 与同一批中心的 K1 距离或可用数量不一致")
            t = raw8.drop(columns=list(rename3_8.values())).rename(columns=rename3_8)
            t["n_changed"] = np.nan
        if level8=="region":
            t["target_density_mm2"] = t.n_target/t.area_mm2.where(t.area_mm2>0)
            tables8["region_pairs"+suffix8] = t
            continue
        t = t.join(levels8[level8][0],on="unit_row",validate="many_to_one").drop(columns="unit_row")
        t = t.join(zones8.drop(columns="zone_id"),on="zone_id",validate="many_to_one")
        t = t.join(pair_defs8[["pair_id","center_type","target_type","focus"]].set_index("pair_id"),
                   on="pair_id",validate="many_to_one")
        t["pct_matched"] = 100*t.n_valid/t.n_center.where(t.n_center>0)
        t["pct_within_matched"] = 100*t.within_n_valid/t.n_center.where(t.n_center>0)
        t["status"] = np.select([t.area_mm2.isna(), t.n_pixels.eq(0), t.n_center.eq(0), t.n_valid.eq(0),
            t.n_valid.lt(t.n_center)],["not_assessed","zero_area","no_center","no_match","partial"],default="ok")
        t["within_status"] = np.select([t.n_valid.isna()|t.n_valid.eq(0),t.within_n_valid.eq(0),
            t.within_n_valid.lt(t.n_center)],[t.status.to_numpy(object),"no_local_match","partial"],default="ok")
        # matched_base_um 与 within_median_um 在完全相同的中心集合上计算，可以配对比较。
        if (t.n_valid.gt(t.n_center).any() or t.within_n_valid.gt(t.n_valid).any()
                or t.n_changed.gt(t.within_n_valid).any() or (t.median_shift_um < -1e-9).any()
                or (t.within_median_um + 1e-9 < t.matched_base_um).any() or (t.n_center.gt(0) & t.n_pixels.eq(0)).any()):
            raise ValueError(f"{level8} 匹配数量、面积或受限距离不一致")
        t["pass_area6"] = t.area_mm2.ge(float(s6["min_band_area_mm2"])) & t.area_mm2.gt(0)
        area_pass = t.area_mm2.gt(0) & (t.band_id.lt(0) | t.area_mm2.ge(MIN_BAND_AREA8))
        t["plot_um"] = t.median_um.where(area_pass & t.n_valid.ge(MIN_VALID8))
        t["within_plot_um"] = t.within_median_um.where(area_pass & t.within_n_valid.ge(MIN_VALID8))
        for col in t.select_dtypes(include=["object", "string"]):
            t[col] = pd.Categorical(t[col])
        res8[level8] = t
        tables8[level8+"_pairs"+suffix8] = t
    part_tmp8,core_tmp8,patient_tmp8 = (res8[key] for key in ("partition","core","patient"))
    # 单一层内按分区回查全分区原始匹配的计数。缺少距离的中心仍参与 Niche 和组织分区表。
    for scope in local8:
        check = part_tmp8.loc[part_tmp8.scope.eq(scope)].groupby("pair_id", observed=True).n_center.sum()
        expected = qc8k.n_defined_band if "band" in scope else qc8k.n_center
        if not np.array_equal(check.reindex(qc8k.pair_id, fill_value=0), expected.to_numpy()):
            raise ValueError(f"{scope} 中心细胞计数不守恒")
    # 对重点方向显式保留无中心与无面积的距离带。跨平台不合并。
    profiles8, steps8 = [], []
    for unit, table in [("patient", patient_tmp8), ("core", core_tmp8)]:
        if unit=="patient" and table.empty:
            continue
        core_key = "patient_id" if unit == "patient" else "core_uid"
        focus = table.loc[table.focus & table.scope.isin(["band", "niche_band"]) & table.main_band].copy()
        if unit == "core":
            focus = focus.loc[focus.coverage_status.isin(["single_partition", "confirmed_disjoint"])]
        keys = ["tech_std", "group", "pair_id", "scope", "niche"]
        focus = focus.sort_values([*keys, core_key, "band_id"])
        for method, col, ncol in [("partition", "plot_um", "n_valid"), ("same_band", "within_plot_um", "within_n_valid")]:
            z = focus[[*keys, core_key, "band_id", "band", "mid_um", "n_center", col, ncol]].copy()
            z = z.rename(columns={col: "value_um", ncol: "n_used"})
            g = z.groupby([*keys, "band_id"], observed=True)["value_um"]
            prof = g.agg(n="count", median_um="median")
            prof["q25_um"], prof["q75_um"] = g.quantile(.25), g.quantile(.75)
            prof.loc[prof.n < 2, ["q25_um", "q75_um"]] = np.nan
            prof = prof.reset_index().merge(bands8[["band_id", "mid_um", "band"]], on="band_id", validate="many_to_one")
            profiles8.append(prof.assign(method=method, unit=unit))
            prev = z.groupby([*keys, core_key], observed=True)[["band_id", "mid_um", "value_um", "n_used"]].shift()
            z["from_mid_um"], z["from_value_um"], z["from_n_used"] = prev.mid_um, prev.value_um, prev.n_used
            z["delta_um"] = z.value_um - prev.value_um
            z = z.loc[z.band_id.sub(prev.band_id).eq(1)].rename(columns={core_key: "unit_id"})
            steps8.append(z.assign(method=method, unit=unit))
    full_profiles8 = pd.concat(profiles8, ignore_index=True)
    full_changes8 = pd.concat(steps8, ignore_index=True)
    # 单独存表，避免把同一中心在全部组织及其所属 Niche 重复计入。
    band_profiles8 = full_profiles8.loc[full_profiles8.scope.eq("band")].reset_index(drop=True)
    band_changes8 = full_changes8.loc[full_changes8.scope.eq("band")].reset_index(drop=True)
    niche_profiles8 = full_profiles8.loc[full_profiles8.scope.eq("niche_band")].reset_index(drop=True)
    niche_changes8 = full_changes8.loc[full_changes8.scope.eq("niche_band")].reset_index(drop=True)
    for t in (niche_profiles8, niche_changes8):
        t["method"] = t.method.replace("same_band", "same_niche_band")
    for name8,frame8 in [("band_profiles",band_profiles8),("band_changes",band_changes8),
            ("niche_band_profiles",niche_profiles8),("niche_band_changes",niche_changes8)]:
        tables8[name8+suffix8] = frame8
    # 第九部分只使用按患者汇总的重点方向。每位已登记患者每带保留一行，包括空带与无匹配情形。
    n_main8 = int(bands8.main_band.sum())
    sub9_8 = patient_tmp8.loc[patient_tmp8.focus & patient_tmp8.scope.eq("band") & patient_tmp8.main_band]
    keys9_8 = ["tech_std","patient_id","band_id","pair_id"]
    if (len(sub9_8) != len(pat8)*n_main8*int(qc8k.focus.sum()) or sub9_8.duplicated(keys9_8).any()
            or sub9_8.groupby(keys9_8[:-1],observed=True).n_target.nunique(dropna=False).gt(1).any()):
        raise ValueError("重点方向的患者分带表不完整、重复或目标数不一致，请检查 8.2 和 8.6")
    print("K",stat_k8,"第九部分可读的重点患者带记录",len(sub9_8),"复用 7A 的中心×方向数",int(qc8k.n_reused.sum()))

# 保留旧版 K1 变量名。新增表可通过 tables8 或第 8.14 节按 K 读取。
pair_qc8,partition_pairs8,core_pairs8,patient_pairs8,region_pairs8 = (
    tables8[t] for t in ("pair_definitions","partition_pairs","core_pairs","patient_pairs","region_pairs"))
band_profiles8,band_changes8,niche_profiles8,niche_changes8 = (
    tables8[t] for t in ("band_profiles","band_changes","niche_band_profiles","niche_band_changes"))
patient_pairs8_k3 = tables8.get("patient_pairs_k3")
if do3_8:
    # 同一 K3 可用中心集的 K1 便于判断缺失目标带来的选择效应。全分区、同一带分别匹配。
    cols8 = ["tech_std","patient_id","group","pair_id","center_type","target_type","band_id","band",
             "mid_um","area_mm2","n_target","n_center","n_valid","within_n_valid","k1_on_valid3_um",
             "median_um","within_k1_on_valid3_um","within_median_um","plot_um","within_plot_um"]
    common8 = patient_pairs8_k3.loc[patient_pairs8_k3.focus & patient_pairs8_k3.scope.eq("band") &
                           patient_pairs8_k3.main_band,cols8].copy()
    common8["k1_on_valid3_plot_um"] = common8.k1_on_valid3_um.where(common8.plot_um.notna())
    common8["within_k1_on_valid3_plot_um"] = common8.within_k1_on_valid3_um.where(common8.within_plot_um.notna())
    tables8["patient_band_common"] = common8.rename(columns={"median_um":"k3_um","within_median_um":"within_k3_um",
        "n_valid":"n_valid3","within_n_valid":"within_n_valid3","plot_um":"k3_plot_um","within_plot_um":"within_k3_plot_um"})
print("患者或芯内变化为右侧带减左侧带。任意一带缺失则不计算差值。")
ready8 = True
limits8 = (MIN_VALID8,MIN_BAND_AREA8)


# %% 8.8  独立历史归档、回读核验和根目录更新。只在写入成功后提交内存
if (not ready8 or calculation8!=(tuple(K_VALUES8),setup8) or limits8 != (MIN_VALID8,MIN_BAND_AREA8)
        or setup8 != json.dumps([CENTER_SETS8,TARGET_SET8,OTHER_PAIRS8],ensure_ascii=False)
        or (input_path8 is None and globals().get("adata_sp") is not source8)
        or versions8 != {k:source8.uns.get(k,{}).get("run_id") for k in version_keys8}
        or not np.array_equal(source8.obs_names.to_numpy(),ids8)
        or not obs_hash8.equals(pd.util.hash_pandas_object(source8.obs[checked8],index=True))
        or xy_hash8 != sha256(np.ascontiguousarray(source8.obsm["spatial_um"],dtype="<f8")).hexdigest()):
    raise ValueError("本轮尚未完成或中途改变了上游结果、注释、位置或参数。请从 8.0 重新运行")
if not isinstance(UPDATE_MAIN_8,bool):
    raise TypeError("UPDATE_MAIN_8 请用 True 或 False")
run8 = uuid4().hex
OUT_REGION_NN = OUT_M8 / f"regional_{run8[:8]}"
REGION_NN_FILE = OUT_REGION_NN / "tumor_spatial_nn_regions.h5ad"
export_cells8 = N<=200000 if EXPORT_CELL_CSV8 is None else EXPORT_CELL_CSV8
csv8 = [k for k in tables8 if export_cells8 or k not in ("focus_membership","focus_links","focus_links_k3")]
# 8.8 保留原接口，part8_run_id 将在 9.8 记为本轮 run_id。
info8 = dict(stage="8",run_id=run8,grid_id=s4["grid_id"],region_run_id=s5["run_id"],distance_run_id=s6["run_id"],
    nn_run_id=s7["run_id"],unit=str(s7["unit"]),min_valid=int(MIN_VALID8),min_band_area_mm2=float(MIN_BAND_AREA8),
    niche_run_id=s4["run_id"],segmentation_id=seg8["run_id"],signed_run_id=signed_layer8["run_id"],simulated=demo8)
palette_saved8 = {str(k):v if isinstance(v,str) else to_hex(v,keep_alpha=True)
                  for k,v in color_maping.items() if is_color_like(v)}
removed8 = [k for k in ("spatial_nn_regions","spatial_caf_t") if k in source8.uns]
manifest8 = dict(info8, k_values=list(ks8), csv_tables=csv8,
    metric_by_k={str(k):("nearest" if k==1 else "mean_of_3_nearest") for k in ks8},
    shared_tables=["zones","focus_membership","partition_area","core_area","patient_area"],
    k3_missing="Do not substitute K1 or K2 when fewer than three distinct targets remain.",
    k3_links="Distances only. Fig8D reconstructs three endpoints for selected centers. n_changed is not evaluated.",
    reuse_by_k={str(k):int(tables8["pair_definitions"+("" if k==1 else "_k3")].n_reused.sum()) for k in ks8},
    index_by_k={str(k):"patient_pairs"+("" if k==1 else "_k3") for k in ks8},
    input_8="memory" if input_path8 is None else str(input_path8.resolve()),
    output_8=str(OUT_REGION_NN.resolve()), archive_subdir=OUT_REGION_NN.name, update_main=UPDATE_MAIN_8,
    upstream=versions8, replaced=removed8, color_maping=palette_saved8,
    grid_um=float(s4["grid_um"]),pixel_mm2=pixel8,n_cells=N,query_batch=int(QUERY_BATCH8),
    scope="Full tissue by center. Band summaries use tissue with a defined signed distance. Tails stored separately.",
    target="K1 nearest. K3 mean of the first three distinct eligible targets per center, NA when fewer. Restricted search within the same partition and zone.",
    aggregation="Patient medians within each platform. No imputation, outlier removal or inference.",
    nearest="Euclidean distance of cell centroids in micrometers. Exclude self. Resolve exact ties by cell ID.",
    min_valid_rule="Applied to valid centers per reporting unit and zone. Positive area required.",
    band_edges_um=np.asarray(s6["band_edges_um"]).tolist(),focus=pair_defs8.loc[pair_defs8.focus].to_dict("records"),
    other_pairs=None if OTHER_PAIRS8 is None else [list(x) for x in OTHER_PAIRS8],
    n_pairs=len(pair_qc8),n_reused=int(pair_qc8.n_reused.sum()),rows={k:len(v) for k,v in tables8.items()},
    versions={"python":platform.python_version(),**{k:metadata.version(k) for k in
              ["anndata","numpy","pandas","scipy","matplotlib","h5py"]}})
s8 = dict(info8,k_values=np.asarray(ks8,dtype=np.int32),manifest_json=json.dumps(manifest8,ensure_ascii=False,indent=2,allow_nan=False))
for key8,table8 in tables8.items():
    frame8 = table8.copy(deep=False)
    frame8.index = frame8.index.astype(str)
    for col8 in frame8.select_dtypes(include=["object","string"]):
        frame8[col8] = pd.Categorical(frame8[col8])
    s8[key8] = frame8

# 共享原表达矩阵，隔离本次准备写入的元数据。失败时不替换已有主文件或 adata_sp。
new_uns8 = {k:v for k,v in source8.uns.items() if k not in removed8}
new_uns8["spatial_nn_regions"] = s8
if demo8:
    new_uns8["demo9"] = True
OUT_M8.mkdir(parents=True,exist_ok=True)
draft8 = _copy8(source8)
try:
    draft8.obs = source8.obs.copy(deep=False)
    draft8.var = source8.var.copy(deep=False)
    draft8.uns = new_uns8
    if source8.raw is not None:
        draft8.raw = ad.AnnData(X=source8.raw.X,obs=pd.DataFrame(index=source8.obs_names),
                                var=source8.raw.var.copy(deep=False),varm=dict(source8.raw.varm))
    with TemporaryDirectory(dir=OUT_M8) as tmp8:
        pending8 = Path(tmp8) / OUT_REGION_NN.name
        pending8.mkdir()
        for key8,table8 in tables8.items():
            if key8 not in csv8:
                continue
            table8.to_csv(pending8 / f"{key8}.csv",index=False,na_rep="NA",chunksize=20000)
        (pending8/"manifest.json").write_text(s8["manifest_json"],encoding="utf-8")
        h5temp8 = pending8 / REGION_NN_FILE.name
        if hasattr(getattr(ad,"settings",None),"allow_write_nullable_strings"):
            with ad.settings.override(allow_write_nullable_strings=True):
                draft8.write_h5ad(h5temp8,compression="gzip")
        else:
            draft8.write_h5ad(h5temp8,compression="gzip")
        with h5py.File(h5temp8,"r") as hf8:
            g8 = hf8["uns/spatial_nn_regions"]
            if (_read8(g8["run_id"]) != run8 or "uns/spatial_caf_t" in hf8
                    or any(_read8(hf8["uns/"+k+"/run_id"]) != v for k,v in versions8.items() if v is not None)
                    or any(g8[k][g8[k].attrs["_index"]].shape[0] != len(v) for k,v in tables8.items())
                    or (d3_7 is not None and hf8["obsm/"+key3_8].shape != d7.shape)
                    or hf8["obsm/nearest_um"].shape != d7.shape or hf8["obsm/nearest_target_row"].shape != hit7.shape):
                raise OSError("临时文件回读不一致，保留原主文件和内存")
        pending8.rename(OUT_REGION_NN)
        if UPDATE_MAIN_8:
            MAIN_H5AD.parent.mkdir(parents=True,exist_ok=True)
            with TemporaryDirectory(dir=MAIN_H5AD.parent) as tmp_root8:
                new_main8 = Path(tmp_root8) / MAIN_H5AD.name
                shutil.copyfile(REGION_NN_FILE,new_main8)
                if new_main8.stat().st_size != REGION_NN_FILE.stat().st_size:
                    raise OSError(f"复制不完整，原主文件未替换。本轮存档位于 {REGION_NN_FILE}")
                new_main8.replace(MAIN_H5AD)
        try:
            index8 = Path(tmp8)/"latest_8.txt"
            index8.write_text(OUT_REGION_NN.name,encoding="utf-8")
            index8.replace(OUT_M8/"latest_8.txt")
        except OSError as exc:
            warnings.warn(f"存档已保存，最新索引更新失败。可直接指定 VIEW_H5AD_8 为 {REGION_NN_FILE}。{exc}")
finally:
    del draft8
source8.uns = new_uns8
adata_sp = source8
loaded_k8 = heat_context8 = None
print("保存完成",REGION_NN_FILE.resolve(), "各表行数",manifest8["rows"])
print("已更新根目录" if UPDATE_MAIN_8 else "根目录未改写",MAIN_H5AD.resolve())
if "spatial_caf_t" in removed8:
    print("第八部分已重新计算，当前对象已清除旧版第九部分统计。原第九部分历史文件不变。")


# %% 8.9  重绘时恢复方向、平台、原始分带与项目配色。只重画 A–C 不加载表达矩阵
loaded_k8 = None
if MAKE_PLOTS_8:
    if isinstance(PLOT_K8,bool) or not isinstance(PLOT_K8,(int,np.integer)) or PLOT_K8 not in (1,3):
        raise ValueError("PLOT_K8 应为 1 或 3")
    plot_suffix8 = "" if PLOT_K8==1 else "_k3"
    from io import BytesIO
    import matplotlib as mpl
    import matplotlib.pyplot as plt
    from matplotlib import font_manager
    from matplotlib.lines import Line2D
    from matplotlib.backends.backend_agg import RendererAgg
    if isinstance(PAGES8, str):
        PAGES8 = list(PAGES8)
    if not set(PAGES8).issubset(set("ABCD")):
        raise ValueError("PAGES8 可选 A、B、C、D")
    # _view8 返回独立的浅层字典。保留保存的原键名，选择 K3 不会改写 K1 或第九部分的输入。
    cat_key8 = "pair_definitions" + plot_suffix8
    view_plot8, cfg8_plot, grid8_plot, view8_path = _view8((cat_key8,))
    if PLOT_K8 not in cfg8_plot.get("k_values",[1]) or cat_key8 not in view_plot8:
        raise ValueError("本轮未保存该 K。请指定含该 K 的 VIEW_H5AD_8，或从 8.0 重算")
    print("K1 最近单目标距离" if PLOT_K8==1 else "K3 最近三个不同目标的平均距离")
    demo8 = bool(cfg8_plot.get("simulated", False))
    niche_labels8 = list(grid8_plot["niche_labels"])
    catalog8 = view_plot8[cat_key8]
    focus8 = catalog8.loc[catalog8.focus].copy()
    print(focus8[["pair_id","center_type","target_type","n_center","n_valid","n_reused"]].to_string(index=False))
    if focus8.empty:
        raise ValueError("当前存档没有重点方向。请检查 8.2")
    # A、C、D 可一次导出多个方向。B 的目标相同时只画一次。
    if FOCUS8 is None:
        wanted8 = [a for a in ("myocaf","icaf") if a in focus8.center_type.astype(str).str.casefold().values]
        wanted8 = wanted8 or [str(focus8.pair_id.iloc[0])]
    else:
        wanted8 = [FOCUS8] if isinstance(FOCUS8,str) else list(FOCUS8)
    plot_pairs8 = {}
    for requested8 in wanted8:
        match8 = focus8.loc[focus8.pair_id.eq(requested8)]
        if match8.empty:
            match8 = focus8.loc[focus8.center_type.astype(str).str.casefold().eq(str(requested8).strip().casefold())]
        if len(match8)!=1:
            raise ValueError(f"{requested8} 未唯一匹配，请从上表选择重点方向编号")
        row8 = match8.iloc[0]
        plot_pairs8[str(row8.pair_id)] = (str(row8.center_type),str(row8.target_type))
    if not plot_pairs8:
        raise ValueError("至少选择一个重点方向")
    titles8 = {k:" → ".join(str(LABELS8.get(n,n)).replace("_"," ") for n in v) for k,v in plot_pairs8.items()}
    if PLOT_UNIT8 is None:
        PLOT_UNIT8 = str(view_plot8["unit"])
    if PLOT_UNIT8 not in ("patient","core"):
        raise ValueError("PLOT_UNIT8 请选择 patient 或 core")
    if PLOT_UNIT8 == "core":
        warnings.warn("当前 n 为 core 数，同一患者可有多个 core。仅作描述。")
    need_tables8 = []
    if any(p in PAGES8 for p in "ABC"):
        need_tables8.append(PLOT_UNIT8 + "_pairs" + plot_suffix8)
    if "D" in PAGES8:
        need_tables8 += ["focus_links"+plot_suffix8, "focus_membership"]
    if view8_path is not None:
        with h5py.File(view8_path, "r") as h8:
            g8 = h8["uns/spatial_nn_regions"]
            if _read8(g8["run_id"]) != view_plot8["run_id"]:
                raise ValueError("文件已换版，请重跑 8.9")
            view_plot8.update({k:_read8(g8[k]) for k in need_tables8})
    if not globals().get("color_maping"):
        color_maping = cfg8_plot.get("color_maping") or {}
    if not isinstance(color_maping,dict):
        raise TypeError("请恢复项目颜色字典 color_maping")
    palette8 = {str(k).strip().casefold(): v for k,v in color_maping.items()}
    if len(palette8) != len(color_maping):
        raise ValueError("color_maping 中存在仅大小写或空白不同的重复键")
    tech_labels8 = {"cosmx":"CosMx","xenium":"Xenium"}
    unit_name8 = "patient_id" if PLOT_UNIT8 == "patient" else "core_uid"
    main8 = grid8_plot["bands"].loc[grid8_plot["bands"].main_band].sort_values("band_id")
    if any(p in PAGES8 for p in "ABC"):
        plot_table8 = view_plot8[PLOT_UNIT8 + "_pairs"+plot_suffix8]
        if PLOT_UNIT8 == "core":
            plot_table8 = plot_table8.loc[plot_table8.coverage_status.isin(["single_partition","confirmed_disjoint"])]
        techs8 = sorted(plot_table8.tech_std.unique().tolist())
        pages8 = [[t] for t in techs8] + [techs8[k:k+2] for k in range(0,len(techs8)-1,2)]
        if not techs8:
            print("当前层级无可汇总单位。请检查 7A 的 patient_qc 或 core_qc")
    for file in FONT_FILES:
        font_manager.fontManager.addfont(str(Path(file).expanduser()))
    fonts = {f.name for f in font_manager.fontManager.ttflist}
    face = next(f for f in ["Arial","Helvetica","Liberation Sans","DejaVu Sans"] if f in fonts)
    draft = face not in ("Arial","Helvetica")
    if draft:
        warnings.warn(f"未找到 Arial/Helvetica，{face} 仅用于校样。可指定 FONT_FILES 后从 8.9 重画")
    RENDER_DIR = OUT_M8 / ("redraw_8_" + str(view_plot8["run_id"])[:8])
    if (view8_path is None and globals().get("run8") == view_plot8["run_id"]
            and globals().get("OUT_REGION_NN") is not None and Path(OUT_REGION_NN).parent.resolve() == OUT_M8.resolve()):
        RENDER_DIR = Path(OUT_REGION_NN)
    if FIGURE_DIR_8 is not None:
        RENDER_DIR = Path(FIGURE_DIR_8).expanduser()
    FIG_REGION_NN = RENDER_DIR / ("figures_draft" if draft else "figures") / f"K{PLOT_K8}"
    FIG_REGION_NN.mkdir(parents=True,exist_ok=True)
    print("当前方向", titles8, "汇总单位", PLOT_UNIT8, "输出", FIG_REGION_NN.resolve())
    rc8 = {"font.family": face, "font.size": 6.5, "axes.labelsize": 7.5, "axes.titlesize": 7.5,
        "axes.grid": False, "axes.linewidth": .5, "axes.spines.top": False, "axes.spines.right": False,
        "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "xtick.direction": "out", "ytick.direction": "out",
        "xtick.major.size": 2.5, "ytick.major.size": 2.5, "xtick.major.width": .5, "ytick.major.width": .5,
        "figure.facecolor": "white", "axes.facecolor": "white", "savefig.facecolor": "white",
        "savefig.transparent": False, "savefig.bbox": None, "legend.frameon": False, "legend.fontsize": 6.25,
        "pdf.fonttype": 42, "ps.fonttype": 42, "pdf.use14corefonts": False}
    loaded_k8 = int(PLOT_K8)
    heat_context8 = None  # 每次重新选择数据后，先运行 8.11 再绘制 8.12


# %% 8.9a  本节共用出图与质检｜只保存图件，不更新分析对象
if MAKE_PLOTS_8:
    from urllib.parse import quote

    def save_region_nn_figure(fig, stem, source, qc, combined):
        if loaded_k8!=PLOT_K8:
            raise ValueError("切换 K 后先重跑 8.9、8.9a")
        stem = f"{stem}_K{loaded_k8}"
        distance_definition = "nearest" if loaded_k8==1 else "mean_of_3_nearest"
        out = FIG_REGION_NN / quote(str(stem),safe="._-")
        source = source.copy()
        source["k"],source["distance_definition"] = loaded_k8,distance_definition
        source["simulated"], source["run_id"] = demo8, str(view_plot8["run_id"])
        renderer = RendererAgg(int(fig.bbox.width),int(fig.bbox.height),fig.dpi)
        fig.draw(renderer)
        texts, risks, legends = list(fig.texts), set(), list(fig.legends)
        for ax in fig.axes:
            texts.extend([ax.title, *ax.texts])
            if ax.get_legend() is not None:
                legends.append(ax.get_legend())
            if not ax.axison:
                continue
            for axis in [ax.xaxis, ax.yaxis]:
                texts.extend([axis.label,axis.get_offset_text()])
                low,high = sorted(axis.get_view_interval())
                texts.extend(t.label1 for t in axis.get_major_ticks() if low-1e-9 <= t.get_loc() <= high+1e-9)
        for legend in legends:
            texts.extend(legend.get_texts())
        texts = [t for t in texts if t.get_visible() and t.get_text()]
        boxes = [t.get_window_extent(renderer) for t in texts]
        if any(a.overlaps(b) for i,a in enumerate(boxes) for b in boxes[i+1:]):
            risks.add("检查文字重叠，可缩短 LABELS8 或调整该图边距")
        for box in boxes + [lg.get_window_extent(renderer) for lg in legends]:
            if min(box.xmin,box.ymin)<-1 or box.xmax>fig.bbox.width+1 or box.ymax>fig.bbox.height+1:
                risks.add("检查文字或图例出界")
        pts = [t.get_fontsize() for t in texts]
        report = dict(qc, k=loaded_k8,distance_definition=distance_definition,grid_id=str(grid8_plot["grid_id"]), grid_um=float(grid8_plot["grid_um"]),
            run_id=str(view_plot8["run_id"]), nn_run_id=str(view_plot8["nn_run_id"]), simulated=demo8,
            source_rows=len(source), size_mm=(fig.get_size_inches()*25.4).round(3).tolist(),
            font=face, font_pt=[min(pts),max(pts)], draft_font=draft, png_dpi=600, pdf_fonttype=42,
            outliers_removed=0, layout_warnings=sorted(risks),
            rotations_deg=sorted({float(t.get_rotation()) for t in texts if t.get_rotation()}),
            inference="描述性空间分析，不做组间检验或 FDR 校正")
        if risks:
            warnings.warn(stem+" / "+str(report["layout_warnings"]))
        for suffix in (".pdf",".png"):
            fig.savefig(str(out)+suffix,dpi=600,bbox_inches=None)
        source.to_csv(str(out)+".csv",index=False,na_rep="NA")
        Path(str(out)+".qc.json").write_text(json.dumps(report,ensure_ascii=False,indent=2,
            default=lambda x: x.item() if isinstance(x,np.generic) else str(x)),encoding="utf-8")
        print(stem,report["size_mm"],"mm",report["font_pt"],"pt",report["layout_warnings"])
        if combined and SHOW_PLOTS:
            plt.show()
        plt.close(fig)


# %% 8.10  A｜分带曲线。先运行 8.0、8.9、8.9a，使用存档中的 plot_table8、main8 和项目配色
# 仅限制中心的带，或进一步要求目标也符合相同区域条件。每位患者或每个芯在同一带只贡献一个中位数。
if MAKE_PLOTS_8 and "A" in PAGES8:
    if loaded_k8 != PLOT_K8 or unit_name8 != {"patient":"patient_id","core":"core_uid"}.get(PLOT_UNIT8):
        raise ValueError("更改 PLOT_K8 或 PLOT_UNIT8 后请先运行 8.9、8.9a，再重画")
    ylabel8a = "K1 · Nearest distance (µm)" if PLOT_K8==1 else "K3 · Mean of 3 nearest (µm)"
    from matplotlib.ticker import MaxNLocator
    from textwrap import fill as _wrap8
    for focus_id8,pair_title8 in titles8.items():
        curve_scope = "band" if CURVE_NICHE8 is None else "niche_band"
        curve_label, curve_tag = "", ""
        mask8a = plot_table8.pair_id.eq(focus_id8) & plot_table8.scope.eq(curve_scope) & plot_table8.main_band
        if CURVE_NICHE8 is not None:
            if CURVE_NICHE8 not in niche_labels8:
                raise ValueError(f"请核对 CURVE_NICHE8，可选 {list(niche_labels8)}")
            curve_label = "  ·  " + str(LABELS8.get(CURVE_NICHE8, CURVE_NICHE8))
            curve_tag = f"_niche{list(niche_labels8).index(CURVE_NICHE8):02d}"
            mask8a &= plot_table8.niche.eq(CURVE_NICHE8)
        band_data8 = plot_table8.loc[mask8a].copy()
        del mask8a
        if band_data8.duplicated(["tech_std",unit_name8,"band_id"]).any():
            raise ValueError("同一平台、统计单位及距离带出现重复记录，请核对 8.7")
        # 空缺组单列显示为 Unlabelled，不加入任一已命名临床组。
        band_data8["group"] = band_data8.group.astype("string").fillna("")
        groups8 = band_data8.group.unique().tolist()
        groups8 = list(dict.fromkeys(g for g in GROUP_ORDER if g in groups8)) + sorted(set(groups8)-set(GROUP_ORDER))
        colors8, gnames8 = {}, {}
        for g in groups8:
            key = g.strip().casefold()
            if not key:
                warnings.warn("存在未填写临床组的观测，单独标记为 Unlabelled")
                key = "unknown" if "unknown" in palette8 else "other"
            if not mpl.colors.is_color_like(palette8.get(key)):
                raise KeyError(f"请在 color_maping 中补充分组 {key!r}")
            colors8[g] = mpl.colors.to_hex(palette8[key])
            gnames8[g] = str(LABELS8.get(g,g)) if g.strip() else "Unlabelled"
        xx = main8.mid_um.to_numpy(float)
        left_edge, right_edge = float(main8.lo_um.min()), float(main8.hi_um.max())
        ticks = np.unique(np.r_[xx,0.])
        unit_desc = "patients" if PLOT_UNIT8 == "patient" else "cores"
        title8a = _wrap8(pair_title8 + curve_label, 24)
        with mpl.rc_context(rc8):
            for mode,metric,valid_col,caption in [
                ("partition","plot_um","n_valid","Target anywhere in partition"),
                ("same_band","within_plot_um","within_n_valid","Target in the same band")]:
                if curve_scope == "niche_band" and mode == "same_band":
                    mode, caption = "same_niche_band", "Same niche and band"
                usable8 = band_data8.loc[band_data8[metric].notna()]
                if usable8.empty:
                    print(focus_id8, mode, "无主带可用于曲线，保留缺失表")
                    continue
                # 各平台独立成图，并按相同坐标范围拼版。无有效观测的平台不生成空面板。
                y_max = max(1.,float(usable8[metric].max())*1.09)
                platforms8a = [t for t in techs8 if usable8.tech_std.eq(t).any()]
                layouts8a = [[t] for t in platforms8a]+[platforms8a[k:k+2] for k in range(0,len(platforms8a)-1,2)]
                for page,plats in enumerate(layouts8a):
                    both = len(plats)>1
                    pw = 90 if both else 88
                    # 微调入口。独立图宽 88 mm，拼版 180 mm。顶部按标题行数留白，底部按组数留白。
                    width, bottom = pw*len(plats), 17+3.8*len(groups8)
                    height = bottom+52+3.6*title8a.count("\n")
                    fig = plt.figure(figsize=(width/25.4,height/25.4),layout="none")
                    sources,details = [],[]
                    raster = int(usable8.tech_std.isin(plats).sum())>5000
                    for i,tech in enumerate(plats):
                        x0 = i*pw
                        left,aw,ah = x0+15,pw-18,40
                        ax = fig.add_axes([left/width,bottom/height,aw/width,ah/height])
                        ax.set(xlim=(left_edge,right_edge),ylim=(0,y_max))
                        ax.axvline(0,c="#626262",lw=.35,ls=(0,(3,2.5)))
                        ax.set_ylabel(ylabel8a,labelpad=2)
                        ax.set_xlabel("Signed distance to nest boundary (µm)",labelpad=2)
                        ax.tick_params(pad=1.5)
                        ax.yaxis.set_major_locator(MaxNLocator(nbins=5,min_n_ticks=2))
                        step_mm = np.diff(ticks)*aw/(right_edge-left_edge)
                        tick_mm = np.array([1.36*len(f"{t:g}") for t in ticks])
                        if len(ticks)<=10 and np.all(step_mm>=(tick_mm[:-1]+tick_mm[1:])/2+.5):
                            ax.set_xticks(ticks)
                        else:
                            ax.xaxis.set_major_locator(MaxNLocator(nbins=7))
                        if both:
                            fig.text((x0+1)/width,1-1.2/height,"AB"[i],weight="bold",fontsize=8.5,va="top")
                        fig.text(left/width,1-1.2/height,title8a,weight="bold",fontsize=7.5,va="top")
                        title_tech = tech_labels8.get(str(tech).lower(),str(tech))+"  ·  "+unit_desc+("  ·  Simulated" if demo8 else "")
                        fig.text((left+aw)/width,1-1.4/height,title_tech,ha="right",va="top",fontsize=6.25)
                        note_y = (bottom+46.2)/height
                        fig.text(left/width,note_y,caption,fontsize=6.25,va="top",color="#474747")
                        fig.text((left+aw)/width,note_y,"Open marker = 1 center",fontsize=6.1,ha="right",va="top",color="#474747")
                        # 主带不等宽，曲线横坐标仍用物理距离。下方的 n 表按带中点等列排列。
                        start_mm8a = max(22,11+1.35*max(map(len,gnames8.values())))
                        cell_mm8a = (pw-start_mm8a-1)/len(xx)
                        col_x8a = x0+start_mm8a+(np.arange(len(xx))+.5)*cell_mm8a
                        mid_text8a = [f"{t:g}".replace("-","−") for t in xx]
                        exact = cell_mm8a >= max(5.8,1.25*max(map(len,mid_text8a))+.5,
                                                1.25*len(str(len(band_data8)))+.5)
                        if exact:
                            fig.text((x0+1.2)/width,(bottom-13)/height,"Midpoint (µm)",color="#484848",fontsize=6.1,va="center")
                            for mm8a,lab8a in zip(col_x8a,mid_text8a):
                                fig.text(mm8a/width,(bottom-13)/height,lab8a,color="#484848",fontsize=6.1,ha="center",va="center")
                        else:
                            fig.text((x0+1.2)/width,(bottom-13)/height,"n per band in Source Data",color="#484848",fontsize=6.1,va="center")
                        view = band_data8.loc[band_data8.tech_std.eq(tech)]
                        for j,g in enumerate(groups8):
                            s = view.loc[view.group.eq(g)].copy()
                            # 等权取各单位中位数的中位数和 IQR。保留 0 µm，缺失带断线，不补零。
                            wide = s.pivot(index=unit_name8,columns="band_id",values=metric).reindex(columns=main8.band_id)
                            ag = s.groupby("band_id",observed=True)[metric].agg(n="count",group_median_um="median").reindex(main8.band_id)
                            ag["n"] = ag.n.fillna(0).astype(int)
                            ag["group_q25_um"] = wide.quantile(.25).where(ag.n>=2)
                            ag["group_q75_um"] = wide.quantile(.75).where(ag.n>=2)
                            ag["group_n_centers"] = s.loc[s[metric].notna()].groupby("band_id",observed=True)[valid_col].sum().reindex(main8.band_id,fill_value=0)
                            med,n = ag.group_median_um.to_numpy(float),ag.n.to_numpy(int)
                            q1,q3 = ag.group_q25_um.to_numpy(float),ag.group_q75_um.to_numpy(float)
                            c,marker = colors8[g],["o","s","^","D","v","P","X"][j%7]
                            if len(wide)>1:
                                if raster:
                                    # 大样本使用一组折线图元。NaN 处断线，文字和中位数仍保留矢量。
                                    from matplotlib.collections import LineCollection
                                    traces8a = np.stack((np.broadcast_to(xx,wide.shape),wide.to_numpy(float)),axis=-1)
                                    ax.add_collection(LineCollection(traces8a,colors=c,lw=.32,alpha=.24,zorder=1,rasterized=True))
                                    del traces8a
                                else:
                                    ax.plot(xx,wide.to_numpy(float).T,c=c,lw=.32,alpha=.24,zorder=1)
                                ax.scatter(s.mid_um,s[metric],s=4.5,marker=marker,color=c,lw=0,alpha=.43,
                                           rasterized=raster,zorder=2,clip_on=False)
                            ax.fill_between(xx,q1,q3,color=c,lw=0,alpha=.14)
                            valid = n>=2
                            single_band = valid & ~np.r_[False,valid[:-1]] & ~np.r_[valid[1:],False]
                            ax.vlines(xx[single_band],q1[single_band],q3[single_band],color=c,lw=.6)
                            ax.plot(xx,np.where(valid,med,np.nan),color=c,marker=marker,ms=3.4,lw=.85,
                                    mec="#333333",mew=.22,zorder=3,clip_on=False)
                            # n=1 仅标真实点。仅由一个有效中心细胞贡献时，再以空心提示。
                            for flag,fill in [(n==1,c),(ag.group_n_centers.eq(1).to_numpy(),"white")]:
                                ax.plot(xx[flag],med[flag],ls="none",marker=marker,ms=3.4,mfc=fill,mec=c,
                                        mew=.75,zorder=4,clip_on=False)
                            yy = (bottom-16.8-j*3.8)/height
                            fig.add_artist(Line2D([(x0+1.2)/width,(x0+5.6)/width],[yy,yy],lw=.85,c=c,transform=fig.transFigure))
                            fig.add_artist(Line2D([(x0+3.4)/width],[yy],marker=marker,ms=3.1,c=c,mec="#333333",mew=.22,transform=fig.transFigure))
                            note = gnames8[g]+(", n" if exact else f"  (n = {n.min()}–{n.max()})")
                            fig.text((x0+6.5)/width,yy,note,fontsize=6.2,va="center")
                            if exact:
                                for x_mm8,count in zip(col_x8a,n):
                                    fig.text(x_mm8/width,yy,str(count),fontsize=6.2,ha="center",va="center",color="#222222" if count else "#868686")
                            details.append(dict(tech=str(tech),group=gnames8[g],n=n.tolist()))
                            if s.empty:
                                continue
                            s["panel"],s["method"],s["value_um"],s["n_used"] = "AB"[i],mode,s[metric],s[valid_col]
                            s["marker"],s["color"],s["unit"] = marker,c,PLOT_UNIT8
                            sources.append(s.join(ag,on="band_id",validate="many_to_one"))
                    src = pd.concat(sources,ignore_index=True)
                    src = src[["panel","method","tech_std","group","unit",unit_name8,"pair_id","center_type","target_type",
                               "marker","color","niche","band_id","band","lo_um","hi_um","mid_um","area_mm2","n_center",
                               "n_target","n_used","target_density_mm2","value_um","n","group_n_centers","group_median_um",
                               "group_q25_um","group_q75_um",*(["n_changed"] if PLOT_K8==1 else []),"matched_base_um","median_shift_um","status","within_status"]]
                    suffix = f"p{page-len(platforms8a)+1}_both" if both else plats[0]
                    stem = f"Fig8A_{focus_id8}_{PLOT_UNIT8}_{mode}{curve_tag}_{suffix}"
                    qc = dict(mode=mode,niche=CURVE_NICHE8,pair=pair_title8,unit=PLOT_UNIT8,panels=details,
                              midpoints_um=xx.tolist(),n_missing=int(src.value_um.isna().sum()),rasterized_points=raster,
                              statistic=ylabel8a+". One median per unit. Group median and IQR for n >= 2. Open marker for a single center.")
                    save_region_nn_figure(fig,stem,src,qc,both or (len(platforms8a)%2==1 and page==len(platforms8a)-1))


# %% 8.10b  A｜不分临床组，多种中心细胞到同一目标。可独立运行 8.0 → 8.9 → 8.9a → 本节
# 使用 8.0 中的 CENTERS8B、TARGET8B、SEARCH8B、COMMON8B、POINTS8B。仅改这些绘图设置时直接重跑本段。
# COMMON8B 限定同一带中不同中心类型共同可用的患者或 core。K1 与 K3 各自统计，不跨 K 配对。
if MAKE_PLOTS_8 and "A" in PAGES8 and PLOT_OVERLAY8:
    if loaded_k8 != PLOT_K8 or unit_name8 != {"patient":"patient_id","core":"core_uid"}.get(PLOT_UNIT8):
        raise ValueError("更改 PLOT_K8 或 PLOT_UNIT8 后请先运行 8.9、8.9a，再重画")
    from matplotlib.ticker import MaxNLocator
    from textwrap import fill as _wrap8b
    ylabel8b = "K1 · Nearest distance (µm)" if PLOT_K8==1 else "K3 · Mean of 3 nearest (µm)"
    if SEARCH8B not in ("partition","same_band"):
        raise ValueError("SEARCH8B 请选择 partition 或 same_band")
    # 默认沿用重点方向。使用自定义名单时可选择已计算的非重点方向，按名称匹配及核对真实成员。
    first8b = next(iter(plot_pairs8))
    target8b = str(plot_pairs8[first8b][1] if TARGET8B is None else TARGET8B).strip().casefold()
    if CENTERS8B is None:
        names8b = list(dict.fromkeys(v[0] for v in plot_pairs8.values()
                                     if TARGET8B is not None or str(v[1]).strip().casefold()==target8b))
    else:
        names8b = [CENTERS8B] if isinstance(CENTERS8B,str) else list(CENTERS8B)
    keys8b = [str(v).strip().casefold() for v in names8b]
    if not keys8b or len(set(keys8b))!=len(keys8b):
        raise ValueError("请在 8.0 的 CENTERS8B 填写不重复的中心细胞类型")
    cat8b = catalog8.set_index("pair_id",drop=False)
    candidates8b = cat8b.loc[cat8b.target_type.astype(str).str.strip().str.casefold().eq(target8b)]
    ids8b = []
    for key8b in keys8b:
        match8b = candidates8b.loc[candidates8b.center_type.astype(str).str.strip().str.casefold().eq(key8b)]
        active8b = match8b.loc[match8b.index.isin(plot_pairs8)]
        if len(active8b)==1:
            match8b = active8b
        elif match8b.focus.sum()==1:
            match8b = match8b.loc[match8b.focus]
        if len(match8b)!=1:
            print(catalog8[["pair_id","center_type","target_type","center_key","target_key","target_members"]].to_string(index=False))
            raise ValueError(f"方向 {key8b} → {target8b} 缺失或有重名。核对 8.0 的绘图设置，新增方向请重算 8.0–8.8")
        ids8b.append(match8b.index[0])
    pairs8b = cat8b.loc[ids8b].reset_index(drop=True)
    if len(pairs8b[["target_key","target_members"]].drop_duplicates())!=1:
        raise ValueError("所选方向的目标注释列或成员不同，请先统一目标定义")
    colors8b = {str(k).strip().casefold():v for k,v in color_maping.items()}
    for name_key8b in keys8b:
        if not mpl.colors.is_color_like(colors8b.get(name_key8b)):
            raise KeyError(f"请在 color_maping 补充中心细胞 {name_key8b} 的颜色")
    labels8b = [str(LABELS8.get(n,n)).replace("_"," ") for n in pairs8b.center_type]
    if len(set(labels8b)) != len(labels8b):
        raise ValueError("图例名称重复，请核对 LABELS8")
    label_t8b = str(pairs8b.target_type.iloc[0])
    title8b = "Center → " + str(LABELS8.get(label_t8b,label_t8b)).replace("_"," ")
    scope8b = "band" if CURVE_NICHE8 is None else "niche_band"
    mode8b, tag8b = SEARCH8B, ""
    metric8b, used8b = ("plot_um","n_valid") if SEARCH8B=="partition" else ("within_plot_um","within_n_valid")
    mask8b = plot_table8.scope.eq(scope8b) & plot_table8.main_band & plot_table8.pair_id.isin(ids8b)
    if CURVE_NICHE8 is not None:
        if CURVE_NICHE8 not in niche_labels8:
            raise ValueError(f"请核对 CURVE_NICHE8，可选 {niche_labels8}")
        mask8b &= plot_table8.niche.eq(CURVE_NICHE8)
        title8b += " · " + str(LABELS8.get(CURVE_NICHE8,CURVE_NICHE8))
        tag8b = f"_niche{niche_labels8.index(CURVE_NICHE8):02d}"
        if SEARCH8B=="same_band":
            mode8b = "same_niche_band"
    bands_data8b = plot_table8.loc[mask8b,["tech_std",unit_name8,"band_id","pair_id","group","area_mm2",
        "n_center","n_target",used8b,metric8b,"status","within_status"]].copy()
    del mask8b
    # 不在这里按 group 分组。临床标签只留在 Source Data 供追溯。
    unit_keys8b = ["tech_std",unit_name8,"band_id"]
    if bands_data8b[unit_keys8b].isna().any().any() or bands_data8b.duplicated(unit_keys8b+["pair_id"]).any():
        raise ValueError("统计单位缺失或同一单位在同一方向和距离带重复，请检查 8.7")

    # ② 合并临床组。先前已按患者合并其合格 core，不能再按细胞数或临床组加权。
    bands_data8b["n_used"] = bands_data8b[used8b]
    bands_data8b["unit_median_um"] = bands_data8b[metric8b]
    bands_data8b["all_centers_available"] = bands_data8b.groupby(unit_keys8b,observed=True)[metric8b].transform("count").eq(len(ids8b))
    bands_data8b["value_um"] = bands_data8b.unit_median_um.where(bands_data8b.all_centers_available | (not COMMON8B))
    if bands_data8b.value_um.notna().sum()==0:
        warnings.warn(f"K{PLOT_K8} 所选方向没有可绘制的距离，跳过同图曲线。请核查区域、门槛及共同样本条件")
    platforms8b = [t for t in techs8 if bands_data8b.loc[bands_data8b.tech_std.eq(t),"value_um"].notna().any()]
    dropped8b = [t for t in techs8 if t not in platforms8b]
    if dropped8b:
        warnings.warn(f"以下平台没有可用观测，未出图 {dropped8b}")
    band8b = main8[["band_id","band","lo_um","hi_um","mid_um"]].copy()
    band_keys8b = ["tech_std","pair_id","band_id"]
    grid8b = pd.MultiIndex.from_product([techs8,ids8b,band8b.band_id],names=band_keys8b)
    grouped8b = bands_data8b.groupby(band_keys8b,observed=True).value_um
    summary8b = grouped8b.agg(n="count",median_um="median").reindex(grid8b)
    summary8b["n"] = summary8b.n.fillna(0).astype(int)
    for q8b,col8b in [(0.25,"q25_um"),(0.75,"q75_um")]:
        summary8b[col8b] = grouped8b.quantile(q8b).reindex(grid8b).where(summary8b.n>=2)
    summary8b = summary8b.reset_index().merge(band8b,on="band_id",validate="m:1")
    summary8b = summary8b.merge(pairs8b[["pair_id","center_type","target_type"]],on="pair_id",validate="m:1")
    summary8b["method"],summary8b["unit"],summary8b["common_only"] = mode8b,PLOT_UNIT8,COMMON8B
    summary8b["niche"],summary8b["k"] = CURVE_NICHE8,PLOT_K8
    source8b = summary8b.merge(bands_data8b[band_keys8b+[unit_name8,"group","area_mm2","n_center","n_target","n_used",
        "unit_median_um","all_centers_available","value_um","status","within_status"]],on=band_keys8b,how="left",validate="1:m")
    empty8b = summary8b.groupby(["tech_std","center_type"],observed=True).n.sum()
    if empty8b.eq(0).any():
        warnings.warn(f"以下方向没有可用观测，保留 n=0 {empty8b[empty8b.eq(0)].index.tolist()}")
    print(summary8b[["k","tech_std","center_type","target_type","mid_um","n","median_um","q25_um","q75_um"]].round(3).to_string(index=False))

    # ③ 每个平台单独出图。线为单位中位数的中位数，阴影为 IQR。缺带断线，n=1 只画点。
    mid8b = band8b.mid_um.to_numpy(float)
    lo8b,hi8b = float(band8b.lo_um.min()),float(band8b.hi_um.max())
    ymax8b = max(1.,1.10*float(bands_data8b.value_um.max() if POINTS8B else summary8b[["median_um","q75_um"]].max().max()))
    ticks8b = np.unique(np.r_[mid8b,0.])
    note8b = {"partition":"Within partition","same_band":"Same band","same_niche_band":"Same niche and band"}[mode8b]
    unit8b = "patients" if PLOT_UNIT8=="patient" else "cores"
    styles8b = [("o","-"),("s",(0,(3,1.8))),("^","-"),("D","-."),("v",":"),("P","-"),("X","--")]
    title8b = _wrap8b(title8b,26)
    pages8b = [[t] for t in platforms8b]+[platforms8b[i:i+2] for i in range(0,len(platforms8b)-1,2)]
    with mpl.rc_context(rc8):
        for page8b,plats8b in enumerate(pages8b):
            # 微调入口。单栏宽 88 mm，双平台拼版 180 mm，下方预留图例及各带 n。
            both8b = len(plats8b)>1
            panel_mm8b = 90 if both8b else 88
            width8b,bottom8b = panel_mm8b*len(plats8b),17+4*len(ids8b)
            height8b = bottom8b+52+3.6*title8b.count("\n")
            fig8b = plt.figure(figsize=(width8b/25.4,height8b/25.4),layout="none")
            page_data8b = source8b.loc[source8b.tech_std.isin(plats8b)].copy()
            page_data8b[["color","marker","panel"]] = ""
            raster8b = bool(POINTS8B and page_data8b.value_um.count()>5000)
            counts8b = []
            for i8b,tech8b in enumerate(plats8b):
                offset8b = i8b*panel_mm8b
                left8b,plot_mm8b = offset8b+15,panel_mm8b-18
                ax8b = fig8b.add_axes([left8b/width8b,bottom8b/height8b,plot_mm8b/width8b,40/height8b])
                ax8b.set(xlim=(lo8b,hi8b),ylim=(0,ymax8b))
                ax8b.axvline(0,c="#666666",lw=.35,ls=(0,(3,2.5)),zorder=0)
                ax8b.set_xlabel("Signed distance to nest boundary (µm)",labelpad=2)
                ax8b.set_ylabel(ylabel8b,labelpad=2)
                ax8b.tick_params(pad=1.5)
                ax8b.yaxis.set_major_locator(MaxNLocator(nbins=5,min_n_ticks=2))
                dx8b = np.diff(ticks8b)*plot_mm8b/(hi8b-lo8b)
                tick_width8b = np.array([1.36*len(f"{t:g}") for t in ticks8b])
                exact8b = len(ticks8b)<=10 and np.all(dx8b>=(tick_width8b[:-1]+tick_width8b[1:])/2+.5)
                if exact8b:
                    ax8b.set_xticks(ticks8b)
                else:
                    ax8b.xaxis.set_major_locator(MaxNLocator(nbins=7))
                # n 另按带中点等列显示，避免 9 个不等宽分带在边界处重叠。曲线仍用真实中点坐标。
                start_mm8b = max(22,12.5+1.35*max(map(len,labels8b)))
                cell_mm8b = (panel_mm8b-start_mm8b-1)/len(mid8b)
                x_mm8b = offset8b+start_mm8b+(np.arange(len(mid8b))+.5)*cell_mm8b
                mid_text8b = [f"{t:g}".replace("-","−") for t in mid8b]
                exact8b = cell_mm8b>=max(5.8,1.25*max(map(len,mid_text8b))+.5,
                                          1.25*len(str(len(bands_data8b)))+.5)
                if exact8b:
                    fig8b.text((offset8b+1)/width8b,(bottom8b-13)/height8b,"Midpoint (µm)",color="#484848",fontsize=6.1,va="center")
                    for mm8b,lab8b in zip(x_mm8b,mid_text8b):
                        fig8b.text(mm8b/width8b,(bottom8b-13)/height8b,lab8b,color="#484848",fontsize=6.1,ha="center",va="center")
                else:
                    fig8b.text((offset8b+1)/width8b,(bottom8b-13)/height8b,"n per band in Source Data",color="#484848",fontsize=6.1,va="center")
                if both8b:
                    fig8b.text((offset8b+1)/width8b,1-1.2/height8b,"AB"[i8b],fontsize=8.5,weight="bold",va="top")
                techname8b = tech_labels8.get(str(tech8b).lower(),str(tech8b))+(" · Simulated" if demo8 else "")
                fig8b.text(left8b/width8b,1-1.2/height8b,title8b,fontsize=7.5,weight="bold",va="top")
                fig8b.text((left8b+plot_mm8b)/width8b,1-1.4/height8b,techname8b,fontsize=6.4,ha="right",va="top")
                fig8b.text(left8b/width8b,(bottom8b+46)/height8b,note8b,fontsize=6.25,color="#484848",va="top")
                pop8b = ("Matched " if COMMON8B else "")+unit8b
                fig8b.text((left8b+plot_mm8b)/width8b,(bottom8b+46)/height8b,"Median and IQR across "+pop8b.lower(),
                           fontsize=6.25,color="#484848",va="top",ha="right")
                for j8b,pid8b in enumerate(ids8b):
                    curve8b = summary8b.loc[summary8b.tech_std.eq(tech8b)&summary8b.pair_id.eq(pid8b)].sort_values("mid_um")
                    rows8b = page_data8b.tech_std.eq(tech8b)&page_data8b.pair_id.eq(pid8b)
                    n8b = curve8b.n.to_numpy(int)
                    med8b,p25_8b,p75_8b = (curve8b[c].to_numpy(float) for c in ["median_um","q25_um","q75_um"])
                    color8b = mpl.colors.to_hex(colors8b[keys8b[j8b]])
                    marker8b,line8b = styles8b[j8b%len(styles8b)]
                    # 开放方块和实心圆在两条曲线接近时仍能辨认。可调点大小、线宽及阴影透明度。
                    fill8b = "none" if j8b%2 else color8b
                    style8b = dict(color=color8b,ls=line8b,lw=1.,marker=marker8b,ms=4.4 if j8b%2 else 2.9,
                                   mfc=fill8b,mec=color8b,mew=.7 if j8b%2 else .25)
                    if POINTS8B:
                        ax8b.scatter(page_data8b.loc[rows8b,"mid_um"],page_data8b.loc[rows8b,"value_um"],s=4,c=color8b,
                                     lw=0,alpha=.30,zorder=1,rasterized=raster8b,clip_on=False)
                    ax8b.fill_between(mid8b,p25_8b,p75_8b,color=color8b,lw=0,alpha=.14,zorder=1)
                    enough8b = n8b>=2
                    single8b = enough8b & ~np.r_[False,enough8b[:-1]] & ~np.r_[enough8b[1:],False]
                    ax8b.vlines(mid8b[single8b],p25_8b[single8b],p75_8b[single8b],color=color8b,lw=.65)
                    ax8b.plot(mid8b,np.where(enough8b,med8b,np.nan),**style8b,zorder=3,clip_on=False)
                    ax8b.plot(mid8b[n8b==1],med8b[n8b==1],**dict(style8b,ls="none"),zorder=3,clip_on=False)
                    legend_y8b = (bottom8b-17-4*j8b)/height8b
                    fig8b.add_artist(Line2D((offset8b+np.array([1,4,7]))/width8b,[legend_y8b]*3,markevery=[1],
                                           transform=fig8b.transFigure,**style8b))
                    legend8b = labels8b[j8b]+(", n" if exact8b else f"  (n = {n8b.min()}–{n8b.max()})")
                    fig8b.text((offset8b+8)/width8b,legend_y8b,legend8b,va="center",fontsize=6.25)
                    if exact8b:
                        for mm8b,count8b in zip(x_mm8b,n8b):
                            fig8b.text(mm8b/width8b,legend_y8b,str(count8b),fontsize=6.25,ha="center",va="center")
                    counts8b.append(dict(tech=str(tech8b),pair=pid8b,center=names8b[j8b],n=n8b.tolist()))
                    page_data8b.loc[rows8b,["color","marker","panel"]] = [color8b,marker8b,"AB"[i8b]]
            suffix8b = f"p{page8b-len(platforms8b)+1}_both" if both8b else str(plats8b[0])
            stem8b = f"Fig8Ab_{'-'.join(ids8b)}_{PLOT_UNIT8}_{mode8b}{tag8b}_{'common' if COMMON8B else 'all'}_{suffix8b}"
            qc8b = dict(method=mode8b,target=label_t8b,unit=PLOT_UNIT8,midpoints_um=mid8b.tolist(),panels=counts8b,
                target_key=str(pairs8b.target_key.iloc[0]),target_members=json.loads(pairs8b.target_members.iloc[0]),
                niche=CURVE_NICHE8,common_only=COMMON8B,show_points=POINTS8B,rasterized_points=raster8b,
                n_missing=int(page_data8b.value_um.isna().sum()),statistic=ylabel8b+". Clinical groups pooled. Median and IQR of unit medians.",
                missing="No imputation. Missing bands break lines. n=1 shown as a point without IQR.")
            show8b = both8b or (len(platforms8b)%2==1 and page8b==len(platforms8b)-1)
            save_region_nn_figure(fig8b,stem8b,page_data8b,qc8b,show8b)


# %% 8.11  B、C｜准备热图矩阵。8.9 提供方向目录、统计单位表及原始 Niche 顺序
# B 各中心类型到同一目标。C 重点方向在每个 Niche 内按组织、距离带拆分。按平台独立、统计单位等权。
if MAKE_PLOTS_8 and ("B" in PAGES8 or "C" in PAGES8):
    if loaded_k8 != PLOT_K8 or unit_name8 != {"patient":"patient_id","core":"core_uid"}.get(PLOT_UNIT8):
        raise ValueError("更改 PLOT_K8 或 PLOT_UNIT8 后请先运行 8.9、8.9a，再重画")
    heat_context8 = None
    if HEAT_SEARCH8 not in ("partition","same_zone"):
        raise ValueError("HEAT_SEARCH8 请使用 partition 或 same_zone")
    hm_metric = {"partition":"plot_um","same_zone":"within_plot_um"}[HEAT_SEARCH8]
    hm_pair8 = HEAT_TARGET_PAIR8 if "B" in PAGES8 and HEAT_TARGET_PAIR8 is not None else next(iter(plot_pairs8))
    if hm_pair8 not in catalog8.pair_id.values:
        raise ValueError("请根据 8.9 的方向编号核对 HEAT_TARGET_PAIR8")
    hm_target = catalog8.set_index("pair_id").loc[hm_pair8]
    hm_def = catalog8.loc[catalog8.target_key.eq(hm_target.target_key) & catalog8.target_members.eq(hm_target.target_members)]
    if "B" in PAGES8 and HEAT_PAIRS8 is not None:
        ids_hm8 = [HEAT_PAIRS8] if isinstance(HEAT_PAIRS8,str) else list(dict.fromkeys(HEAT_PAIRS8))
        if not set(ids_hm8).issubset(hm_def.pair_id):
            raise ValueError(f"图 B 只能比较相同目标。该目标可用的 HEAT_PAIRS8 为 {hm_def.pair_id.tolist()}")
        hm_def = hm_def.set_index("pair_id",drop=False).loc[ids_hm8]
    hm_names = dict(zip(hm_def.pair_id,hm_def.center_type))
    hm_nc = [n for n in niche_labels8 if str(n).casefold()!="unassigned"]
    hm_comp = ["nest_proxy","stroma_proxy"]
    hm_band = main8.band.tolist()
    hm_lab = {"nest_proxy":"Nest","stroma_proxy":"Stroma",
              **dict(zip(hm_band,[f"{v:+g}".replace("-","−") for v in main8.mid_um]))}
    hm_scope = {"B":("compartment","niche"),"C":("niche_compartment","niche_band")}
    hm_rows = {"B":list(hm_names),"C":hm_nc}
    hm_cols = {"B":hm_comp+hm_nc,"C":hm_comp+hm_band}
    mask8h = (plot_table8.scope.isin(hm_scope["B"]) & plot_table8.pair_id.isin(hm_names)
               if "B" in PAGES8 else pd.Series(False,index=plot_table8.index))
    if "C" in PAGES8:
        mask8h |= plot_table8.scope.isin(hm_scope["C"]) & plot_table8.pair_id.isin(plot_pairs8)
    if HEAT_GROUP8 is not None:
        mask8h &= plot_table8.group.eq(HEAT_GROUP8)
    hm_view = plot_table8.loc[mask8h,["pair_id","tech_std","scope","niche","compartment","band","main_band",unit_name8,hm_metric]]
    del mask8h
    if hm_view.empty:
        print("当前筛选条件内没有可用记录，跳过热图")
    matrices8 = {}
    heat_tasks8 = [("B",hm_pair8)] + [("C",k) for k in plot_pairs8]
    for letter,focus_id8 in heat_tasks8:
        broad,fine = hm_scope[letter]
        if letter=="C":
            center_name8,target_name8 = plot_pairs8[focus_id8]
        if letter not in PAGES8:
            continue
        pick = hm_view.pair_id.isin(hm_names) if letter=="B" else hm_view.pair_id.eq(focus_id8)
        sub = hm_view.loc[pick & ((hm_view.scope.eq(broad) & hm_view.compartment.isin(hm_comp)) |
                          (hm_view.scope.eq(fine) & (hm_view.niche.isin(hm_nc) if letter=="B" else hm_view.main_band)))].copy()
        if letter=="C":
            sub = sub.loc[sub.niche.isin(hm_nc)].copy()
        sub["row"] = sub.pair_id if letter=="B" else sub.niche
        sub["column"] = np.where(sub.scope.eq(broad),sub.compartment,sub.niche if letter=="B" else sub.band)
        heat_keys8 = ["tech_std","row","column"]
        if sub.duplicated([*heat_keys8,unit_name8]).any():
            raise ValueError("同一统计单位重复贡献，请核对分层")
        heat_grid8 = pd.MultiIndex.from_product([techs8,hm_rows[letter],hm_cols[letter]],names=heat_keys8)
        ag = sub.groupby(heat_keys8,observed=True)[hm_metric].agg(n="count",median_um="median").reindex(heat_grid8).reset_index()
        del sub, pick, heat_grid8
        ag["n"] = ag.n.fillna(0).astype(int)
        ag["scope"] = np.where(ag.column.isin(hm_comp),broad,fine)
        ag["pair_id"] = ag.row if letter=="B" else focus_id8
        ag["center_type"] = ag.pair_id.map(hm_names) if letter=="B" else center_name8
        ag["target_type"] = hm_target.target_type if letter=="B" else target_name8
        ag["method"],ag["unit"],ag["group_filter"] = HEAT_SEARCH8,PLOT_UNIT8,HEAT_GROUP8 if HEAT_GROUP8 is not None else "All"
        ag["mid_um"] = ag.column.map(main8.set_index("band").mid_um) if letter=="C" else np.nan
        matrices8[letter,focus_id8] = ag
    del hm_view
    heat_context8 = (view_plot8["run_id"],loaded_k8,PLOT_UNIT8,HEAT_SEARCH8,HEAT_GROUP8,tuple(plot_pairs8),tuple(PAGES8))


# %% 8.12  B、C｜矩阵显示中位距离和有效患者或芯数。空格以灰色短横线表示，不代入 0
if MAKE_PLOTS_8 and ("B" in PAGES8 or "C" in PAGES8):
    if loaded_k8 != PLOT_K8 or unit_name8 != {"patient":"patient_id","core":"core_uid"}.get(PLOT_UNIT8):
        raise ValueError("更改 PLOT_K8 或 PLOT_UNIT8 后请先运行 8.9、8.9a，再重画")
    if heat_context8 != (view_plot8["run_id"],loaded_k8,PLOT_UNIT8,HEAT_SEARCH8,HEAT_GROUP8,tuple(plot_pairs8),tuple(PAGES8)):
        raise ValueError("更改 K、统计单位或热图设置后请重新运行 8.11 准备矩阵")
    legend_k8 = "K1 · Nearest distance (µm)" if PLOT_K8==1 else "K3 · Mean of 3 nearest (µm)"
    from matplotlib.colors import LinearSegmentedColormap
    from matplotlib.patches import Rectangle
    from textwrap import fill as _wrap8
    from itertools import product
    hm_cmap = LinearSegmentedColormap.from_list("nn_distance",["#fff9f5","#fdd0b7","#ef785e","#c63136","#760e21"])
    hm_cmap.set_bad("#e7e8ea")
    hm_strip = {"nest_proxy":"Tumor_core","stroma_proxy":"Stromal_region"}
    with mpl.rc_context(rc8):
        for (letter,focus_id8),mat in matrices8.items():
            if mat.empty or not mat.n.gt(0).any():
                print("矩阵",letter,"无符合条件的结果，跳过")
                continue
            maximum8 = max(float(t.median_um.max()) for (q,k),t in matrices8.items() if q==letter and t.n.gt(0).any())
            step = max(1,10.**np.floor(np.log10(max(maximum8,1)/3)))
            top = max(step,np.ceil(maximum8/step)*step)
            caption = ("Center → "+str(LABELS8.get(hm_target.target_type,hm_target.target_type)).replace("_"," ")) if letter=="B" else titles8[focus_id8]
            caption = _wrap8(caption,29)
            search_label = "Partition" if HEAT_SEARCH8=="partition" else "Same zone"
            pop = "All" if HEAT_GROUP8 is None else str(LABELS8.get(HEAT_GROUP8,HEAT_GROUP8) or "Unlabelled")
            # 同类矩阵各页共用从 0 起的色标。行数、列数较多时分页，保持实际字号及每格样本数。
            rows8h = hm_rows[letter]
            cols8h = hm_cols[letter]
            raw_labels8 = [str(hm_names[r]) if letter=="B" else str(r) for r in rows8h]
            r_names8 = [str(LABELS8.get(s,s.replace("_"," ") if letter=="B" else s)) for s in raw_labels8]
            r_names8 = [_wrap8((r+" "+s if r_names8.count(s)>1 and letter=="B" else s),19)
                        for r,s in zip(rows8h,r_names8)]
            row_mm = max(6.5,2.65*max(s.count("\n")+1 for s in r_names8))
            left = max(15,5+1.29*max(len(t) for name in r_names8 for t in name.splitlines()))
            missing8h = [s for s in dict.fromkeys(raw_labels8+["Tumor_core","Stromal_region"]+(hm_nc if letter=="B" else []))
                         if not mpl.colors.is_color_like(palette8.get(s.strip().casefold()))]
            if missing8h:
                warnings.warn(f"color_maping 缺少以下类别，其注释色条留空，距离数值仍显示 {missing8h}")
            nrow8h = max(1,int(145/row_mm))
            tile_mm = max(6.1,1.12*max(2+len(str(int(mat.n.max()))),len(f"{maximum8:.0f}"))+.5)
            ncol8h = max(2,int((86-left)/tile_mm))
            row_pages8 = [rows8h[j:j+nrow8h] for j in range(0,len(rows8h),nrow8h)]
            col_pages8 = [list(x) for x in np.array_split(cols8h,int(np.ceil(len(cols8h)/ncol8h)))]
            platforms8h = [t for t in techs8 if mat.loc[mat.tech_std.eq(t),"n"].gt(0).any()]
            layouts8h = [[t] for t in platforms8h]+[platforms8h[k:k+2] for k in range(0,len(platforms8h)-1,2)]
            for tile8,(rr,cc) in enumerate(product(row_pages8,col_pages8),1):
                nr,nc = len(rr),len(cc)
                rlab = [r_names8[rows8h.index(v)] for v in rr]
                clab = [str(hm_lab.get(v,LABELS8.get(v,v))) for v in cc]
                rotate8 = 90 if max(map(len,clab))*1.3+1>(86-left)/nc else 0
                foot = max(15,11.5+1.35*max(map(len,clab))) if rotate8 else 15
                ah = nr*row_mm
                height = ah+13+foot+caption.count("\n")*3.6
                for page,plats in enumerate(layouts8h):
                    both = len(plats)>1
                    pw = 90 if both else 88
                    width,aw = pw*len(plats),pw-left-2
                    fig = plt.figure(figsize=(width/25.4,height/25.4),layout="none")
                    sources = []
                    for i,tech in enumerate(plats):
                        x0 = pw*i
                        ax = fig.add_axes([(x0+left)/width,foot/height,aw/width,ah/height])
                        view = mat.loc[mat.tech_std.eq(tech) & mat.row.isin(rr) & mat.column.isin(cc)].copy()
                        view["panel"] = "AB"[i]
                        sources.append(view)
                        values,ns = [view[k].to_numpy().reshape(nr,nc) for k in ["median_um","n"]]
                        mesh = ax.pcolormesh(np.arange(nc+1),np.arange(nr+1),values,edgecolors="white",linewidth=.34,
                                             cmap=hm_cmap,vmin=0,vmax=top,rasterized=False)
                        ax.set(xlim=(0,nc),ylim=(nr,0))
                        if cc[0]==hm_comp[0] and nc>2:
                            ax.axvline(2,c="white",lw=1.4)
                        ax.set_yticks(np.arange(nr)+.5,rlab)
                        ax.set_xticks(np.arange(nc)+.5,clab,rotation=rotate8)
                        ax.tick_params(axis="x",length=0,pad=2,labelsize=6.2)
                        ax.tick_params(axis="y",length=0,pad=5,labelsize=6.2)
                        for side in ax.spines.values():
                            side.set_visible(False)
                        for r,row in enumerate(rr):
                            label = raw_labels8[rows8h.index(row)]
                            if label not in missing8h:
                                ax.add_patch(Rectangle((-1.25*nc/aw,r),.95*nc/aw,1,fc=palette8[label.strip().casefold()],
                                                       lw=.25,ec="white",clip_on=False))
                            for c,v in enumerate(values[r]):
                                ink = "white" if np.isfinite(v) and v/top>.61 else "#202020"
                                if not ns[r,c]:
                                    txt,ink = "–","#888888"
                                else:
                                    txt = (f"{v:.1f}" if v<100 else f"{v:.0f}")+f"\nn={ns[r,c]}"
                                ax.text(c+.5,r+.5,txt,fontsize=5.4,ha="center",va="center",color=ink,linespacing=1.05)
                        for j,label in enumerate(cc):
                            cat = hm_strip.get(label,label)
                            if label not in hm_band and cat not in missing8h:
                                ax.add_patch(Rectangle((j,-1.25/row_mm),1,.95/row_mm,fc=palette8[cat.strip().casefold()],
                                                       lw=.25,ec="white",clip_on=False))
                        if letter=="C" and any(v in hm_band for v in cc):
                            start = sum(v in hm_comp for v in cc)
                            text = "Band midpoint (µm)" if (nc-start)*aw/nc>24 else "µm"
                            ax.text((start+nc)/2,-.25/row_mm,text,ha="center",va="bottom",fontsize=6)
                        if both:
                            fig.text((x0+1)/width,1-1.2/height,"AB"[i],weight="bold",fontsize=8.5,va="top")
                        fig.text((x0+6)/width,1-1.3/height,caption,weight="bold",fontsize=7.5,va="top")
                        tech_txt = tech_labels8.get(str(tech).lower(),str(tech))+("  ·  Simulated" if demo8 else "")
                        fig.text((x0+pw-2)/width,1-1.5/height,tech_txt,ha="right",fontsize=6.25,va="top")
                        note = pop+"   ·   "+search_label+"   ·   Median of "+PLOT_UNIT8+" medians"
                        fig.text((x0+6)/width,(foot+ah+7.7)/height,note,fontsize=6.2,va="top")
                        cax = fig.add_axes([(x0+pw-33)/width,6.5/height,30/width,1.8/height])
                        cb = fig.colorbar(mesh,cax=cax,orientation="horizontal",ticks=[0,top/2,top])
                        cb.solids.set_rasterized(False)
                        cb.outline.set_visible(False)
                        cb.ax.tick_params(length=1.5,width=.4,labelsize=6,pad=1)
                        fig.text((x0+pw-35.5)/width,7.4/height,legend_k8,fontsize=6.5,ha="right",va="center")
                        fig.text((x0+2)/width,7.4/height,"–  No data",fontsize=6.2,va="center",color="#444444")
                    src = pd.concat(sources,ignore_index=True)
                    tag = f"p{page-len(platforms8h)+1}_both" if both else plats[0]
                    shown_id = hm_pair8 if letter=="B" else focus_id8
                    subset_id = "" if HEAT_GROUP8 is None else "_g"+str(HEAT_GROUP8)
                    if len(row_pages8)*len(col_pages8)>1:
                        subset_id += f"_page{tile8:02d}"
                    stem = f"Fig8{letter}_{shown_id}_{PLOT_UNIT8}_{HEAT_SEARCH8}{subset_id}_{tag}"
                    qc = dict(mode=HEAT_SEARCH8,unit=PLOT_UNIT8,group_filter=pop,n_by_cell=src.n.tolist(),
                              n_missing=int(src.n.eq(0).sum()),limits_um=[0,float(top)],n_clipped=0,
                              uncolored_labels=missing8h,statistic=legend_k8+". Median of available unit medians. Exact n per tile in CSV.")
                    save_region_nn_figure(fig,stem,src,qc,both or (len(platforms8h)%2==1 and page==len(platforms8h)-1))


# %% 8.13  D｜同一视野、同一批中心，比较同分区和同带配对。坐标为原始微米质心
if MAKE_PLOTS_8 and "D" in PAGES8:
    if loaded_k8!=PLOT_K8 or "focus_links"+plot_suffix8 not in view_plot8:
        raise ValueError("请选中 D 并先运行 8.9、8.9a")
    from matplotlib.collections import LineCollection
    with mpl.rc_context(rc8):
        for focus_id8 in plot_pairs8:
            if not isinstance(MAX_LINKS8, int) or MAX_LINKS8 < 1:
                raise ValueError("MAX_LINKS8 须为正整数")
            map8 = view_plot8["focus_links"+plot_suffix8]
            link_cols8 = ["partition_id","center_id","center_type","target_type","band_id","distance_um","band_distance_um"]
            if loaded_k8==1:
                link_cols8 += ["target_id","band_target_id"]
            map8 = map8.loc[map8.pair_id.eq(focus_id8) & map8.main_band,link_cols8]
            if SHOW_PART8 is not None:
                map8 = map8.loc[map8.partition_id.eq(SHOW_PART8)]
            if not map8.distance_um.notna().any():
                print("主带中心在所选范围找不到目标，跳过空间连线图。")
            else:
                pid8 = map8.loc[map8.distance_um.notna(), "partition_id"].astype(str).value_counts().sort_index().idxmax()
                map8 = map8.loc[map8.partition_id.eq(pid8)].sort_values("center_id", key=lambda x: x.astype(str)).reset_index(drop=True)
                map_cn8, map_tn8 = map8.loc[0, ["center_type", "target_type"]]
                missing_ink8 = [k for k in (map_cn8,map_tn8) if not mpl.colors.is_color_like(palette8.get(k.strip().casefold()))]
                if missing_ink8:
                    warnings.warn(f"请在 color_maping 补齐 {missing_ink8} 的配色。当前跳过该空间图，可单独重画")
                    continue
                c8, t8 = palette8[map_cn8.strip().casefold()], palette8[map_tn8.strip().casefold()]
                print("配对视野", pid8, map_cn8, "→", map_tn8, "主带中心", len(map8))
                # 使用完整分区的候选。显示窗口只影响绘制，不改变邻居。
                mem8 = view_plot8["focus_membership"]
                # 只抽取同一分区的细胞、坐标和轮廓。文件路径模式仅读取必要列，不加载表达矩阵。
                if view8_path is None:
                    if adata_sp.uns["spatial_nn_regions"]["run_id"] != view_plot8["run_id"]:
                        raise ValueError("内存分析版本改变，先重跑 8.9")
                    obs8 = adata_sp.obs
                    rows8 = np.flatnonzero((obs8.sa_partition.eq(pid8) & obs8.sa_in_tissue).to_numpy())
                    map_ids8 = obs8.index[rows8]
                    pos8 = np.asarray(adata_sp.obsm["spatial_um"])[rows8]
                    map_band8 = obs8.tumor_boundary_band.cat.codes.to_numpy()[rows8]
                    contour8 = adata_sp.uns["spatial_regions"]["maps_npz"][pid8]
                else:
                    with h5py.File(view8_path,"r") as h8:
                        if _read8(h8["uns/spatial_nn_regions/run_id"]) != view_plot8["run_id"]:
                            raise ValueError("存档已更新，请先重跑 8.9")
                        opt8 = h8["obs"]
                        rows8 = np.flatnonzero((np.asarray(_read8(opt8["sa_partition"]))==pid8) & np.asarray(_read8(opt8["sa_in_tissue"]),bool))
                        map_ids8 = pd.Index(_read8(opt8[opt8.attrs["_index"]]))[rows8]
                        map_band8 = np.asarray(_read8(opt8["tumor_boundary_band"]).codes)[rows8]
                        pos8 = h8["obsm/spatial_um"][rows8,:]
                        contour8 = _read8(h8["uns/spatial_regions/maps_npz/"+str(pid8)])
                mem8 = mem8.loc[mem8.pair_id.eq(focus_id8)]
                aa8, bb8 = [map_ids8.isin(mem8.loc[mem8.role.eq(role), "cell_id"]) for role in ("center", "target")]
                src8 = map_ids8.get_indexer(map8.center_id)
                if (src8 < 0).any() or not aa8[src8].all() or not np.array_equal(map_band8[src8], map8.band_id):
                    raise ValueError("主带中心与分区、分带不一致")
                take8 = np.linspace(0,len(map8)-1,min(len(map8),MAX_LINKS8),dtype=int)
                trace8 = map8.drop(columns=["partition_id","center_type","target_type"]).copy()
                trace8["layer"],trace8["center_selected"] = "match",trace8.index.isin(take8)
                pos8 = np.asarray(pos8,dtype=np.float64)
                map_hits8,arrows8 = [],[]
                for key8 in ["","band_"]:
                    map_d8 = map8[key8+"distance_um"].to_numpy(float)
                    dst8 = np.full((len(map8),loaded_k8),-1,np.int32)
                    if loaded_k8==1:
                        dst8[:,0] = map_ids8.get_indexer(map8[key8+"target_id"])
                        if not np.array_equal(dst8[:,0]>=0,np.isfinite(map_d8)):
                            raise ValueError("已存 K1 配对与分区不符")
                    else:
                        # 只给图中选中的中心恢复三个端点。等距时按细胞 ID 排序。若不足 3 个不画部分邻居。
                        all_tar8 = np.flatnonzero(bb8)
                        for j8 in take8:
                            center8 = src8[j8]
                            cand8 = all_tar8[all_tar8!=center8]
                            if key8:
                                cand8 = cand8[map_band8[cand8]==map_band8[center8]]
                            if (len(cand8)>=3)!=np.isfinite(map_d8[j8]):
                                raise ValueError("K3 可用目标数和存档不符")
                            if len(cand8)>=3:
                                dc8 = np.linalg.norm(pos8[cand8]-pos8[center8],axis=1)
                                nearest8 = np.flatnonzero(dc8<=np.partition(dc8,2)[2])
                                order8 = np.lexsort((map_ids8.to_numpy()[cand8[nearest8]],dc8[nearest8]))
                                dst8[j8] = cand8[nearest8[order8[:3]]]
                    ok8 = dst8[:,0]>=0
                    end8 = dst8[ok8]
                    length8 = np.linalg.norm(pos8[src8[ok8],None,:]-pos8[end8],axis=2)
                    if (not bb8[end8].all() or np.any(src8[ok8,None]==end8)
                            or (key8 and np.any(map_band8[src8[ok8],None]!=map_band8[end8]))
                            or not np.allclose(length8.mean(axis=1),map_d8[ok8],atol=1e-9,rtol=1e-10)):
                        raise ValueError("连线目标、分带或重建均距与已存距离不符")
                    for r8 in range(loaded_k8):
                        if loaded_k8==3:
                            # 未选中心有 K3 均距，但不为出图补算或储存三端点。
                            ids_rank8 = np.full(len(map8),None,dtype=object)
                            ids_rank8[ok8] = map_ids8.to_numpy()[end8[:,r8]]
                            trace8[key8+"target_id_"+str(r8+1)] = ids_rank8
                        trace8.loc[ok8,key8+"edge_um_"+str(r8+1)] = length8[:,r8]
                    row8,rank8 = np.nonzero((length8>0)&trace8.center_selected.to_numpy()[ok8,None])
                    selected8 = np.flatnonzero(ok8)[row8]
                    arrows8.append((selected8,end8[row8,rank8]))
                    trace8[key8+"link_shown"] = trace8.index.isin(selected8)
                    map_hits8.append(dst8)
                # 原始像素边缘。取主带中心与所有有效端点的包围框，两个面板共用原点、轴向及比例尺。
                with np.load(BytesIO(contour8.tobytes()), allow_pickle=False) as m8:
                    if m8["run_id"].item() != view_plot8["region_run_id"] or m8["partition_id"].item() != pid8:
                        raise ValueError("癌巢轮廓与当前分区版本不一致")
                    mask8, origin8, step8 = m8["compartment"] == 1, m8["origin_xy_um"], float(m8["grid_um"].item())
                v8 = np.argwhere(np.diff(np.pad(mask8, ((0, 0), (1, 1))), axis=1))[:, ::-1]
                map_h8 = np.argwhere(np.diff(np.pad(mask8, ((1, 1), (0, 0))), axis=0))[:, ::-1]
                edge8 = origin8 + step8 * np.concatenate([np.stack([v8, v8 + [0, 1]], 1), np.stack([map_h8, map_h8 + [1, 0]], 1)])
                ends8 = pos8[np.concatenate([src8] + [x[x >= 0] for x in map_hits8])]
                mid8 = (ends8.min(0) + ends8.max(0)) / 2
                dx8, dy8 = np.ptp(ends8, axis=0) + 8 * step8
                w8 = max(dx8, dy8 * .84)
                size8 = np.array([w8, max(dy8, .44 * w8)])
                frame8 = mid8 + np.array([[-.5], [.5]]) * size8
                edge8 = edge8[(edge8.min(1) <= frame8[1]).all(1) & (edge8.max(1) >= frame8[0]).all(1)]
                map_region8 = pd.DataFrame(dict(layer="outline", x_um=edge8[:, 0, 0], y_um=edge8[:, 0, 1], x_end_um=edge8[:, 1, 0], y_end_um=edge8[:, 1, 1]))
                show8 = (abs(pos8 - mid8) <= size8 / 2).all(1) & (aa8 | bb8)
                cells8 = pd.DataFrame(dict(layer="cell", cell_id=map_ids8[show8], x_um=pos8[show8, 0], y_um=pos8[show8, 1],
                                           is_center=aa8[show8], is_target=bb8[show8], band_id=map_band8[show8]))
                raster8 = int(show8.sum()) > 5000
                marks8 = np.array([1, 2, 5]) * 10.**np.floor(np.log10(w8 / 5))
                scale8 = marks8[marks8 <= w8 / 5 * (1 + 1e-12)].max()
                src_map8 = pd.concat([cells8, trace8, map_region8], ignore_index=True)
                src_map8["partition_id"], src_map8["pair_id"], src_map8["center_type"], src_map8["target_type"] = pid8, focus_id8, map_cn8, map_tn8
                # 两图高亮同一批中心。各自仅画有正距离的箭头，保留同带目标缺失或距离为零的中心。
                for panels8 in [[0], [1], [0, 1]]:
                    both8 = len(panels8) == 2
                    pw8 = 90 if both8 else 88
                    width8, ah8 = pw8 * len(panels8), (pw8 - 5) * size8[1] / w8
                    height8 = ah8 + 19
                    fig = plt.figure(figsize=(width8 / 25.4, height8 / 25.4), layout="none")
                    for i8, k8 in enumerate(panels8):
                        ax = fig.add_axes([(i8 * pw8 + 2.5) / width8, 12 / height8, (pw8 - 5) / width8, ah8 / height8])
                        ax.set(xlim=frame8[:, 0], ylim=frame8[:, 1], aspect="equal")
                        ax.set_axis_off()
                        ax.set_title(f"K{loaded_k8} · "+["Partition","Same band"][k8],pad=4)
                        if demo8:
                            fig.text(((i8+1)*pw8-2)/width8,1-1.75/height8,"Simulated",fontsize=6.2,ha="right",va="top",color="#505050")
                        if both8:
                            fig.text((i8 * pw8 + 1) / width8, 1 - 1 / height8, "AB"[k8], weight="bold", fontsize=8.5, va="top")
                        ax.add_collection(LineCollection(edge8, colors="#888888", linewidths=.35, zorder=0))
                        for who8, col8 in [(aa8, c8), (bb8, t8)]:
                            ax.scatter(*pos8[show8 & who8].T, c=col8, s=1 if raster8 else 8, alpha=.45, lw=0, rasterized=raster8)
                        drawn8,endpoints8 = arrows8[k8]
                        a8, b8 = pos8[src8[drawn8]], pos8[endpoints8]
                        delta8 = b8 - a8
                        tip8 = a8 + .68 * delta8
                        head8 = delta8 * np.minimum(.36, 1.3 * w8 / (pw8 - 5) / np.linalg.norm(delta8, axis=1))[:, None]
                        side8 = head8[:, ::-1] * [-.45, .45]
                        for path8 in [np.stack([a8, b8], 1), np.stack([tip8 - head8 - side8, tip8, tip8 - head8 + side8], 1)]:
                            ax.add_collection(LineCollection(path8, colors="#252525", linewidths=.5, zorder=2))
                        for points8, col8 in [(pos8[src8[take8]], c8), (b8, t8)]:
                            ax.scatter(*points8.T, c=col8, s=12, lw=.35, edgecolor="#252525", zorder=3)
                        ax.plot([.01, .01 + scale8 / w8], [-2.6 / ah8] * 2, transform=ax.transAxes, lw=1, c="black", clip_on=False, solid_capstyle="butt")
                        ax.text(.025 + scale8 / w8, -2.6 / ah8, f"{scale8:g} µm", transform=ax.transAxes, fontsize=6.5, va="center")
                        ax.text(.99, -2.6 / ah8, f"{len(take8)} of {len(map8)} centers selected    ·    {len(drawn8)} links", transform=ax.transAxes, ha="right", va="center", fontsize=6.25)
                        items8 = [Line2D([], [], color=c8, lw=0, marker="o", ms=3.5, label=str(LABELS8.get(map_cn8,map_cn8)).replace("_"," ")),
                                  Line2D([], [], color=t8, lw=0, marker="o", ms=3.5, label=str(LABELS8.get(map_tn8,map_tn8)).replace("_"," ")),
                                  Line2D([], [], color="#888888", lw=.5, label="Nest outline")]
                        fig.legend(handles=items8, loc="center", bbox_to_anchor=((i8 + .5) / len(panels8), 3.6 / height8), ncol=3,
                                   handlelength=1, handletextpad=.5, columnspacing=1.4, borderaxespad=0)
                    tag8 = "both" if both8 else ["partition", "band"][panels8[0]]
                    qc8 = dict(partition_id=str(pid8), pair_id=str(focus_id8), view=tag8, n_main=len(map8), n_selected=len(take8),
                               n_valid=[int(map8[k].notna().sum()) for k in ["distance_um","band_distance_um"]],
                               n_links=[len(x[0]) for x in arrows8],
                               frame_um=frame8.tolist(), scale_bar_um=float(scale8), rasterized_cells=raster8,
                               selection="Main bands, even ranks by center ID. Draw positive distances only. Keep unmatched centers.")
                    src_map8["panel_set"] = tag8
                    src_map8["center_color"],src_map8["target_color"] = mpl.colors.to_hex(c8),mpl.colors.to_hex(t8)
                    save_region_nn_figure(fig, f"Fig8D_{focus_id8}_{pid8}_{tag8}", src_map8, qc8, both8)


# %% 8.14  快速查看第八部分结果。仅需先运行 8.0，无需加载表达矩阵和最近邻矩阵
names8_view = [VIEW_TABLES8] if isinstance(VIEW_TABLES8,str) else list(VIEW_TABLES8)
if isinstance(PLOT_K8,bool) or not isinstance(PLOT_K8,(int,np.integer)) or PLOT_K8 not in (1,3):
    raise ValueError("PLOT_K8 应为 1 或 3")
# 共享表不加后缀。也可在 VIEW_TABLES8 直接写带 _k3 的具体表名。
by_k8 = {"pair_definitions","partition_pairs","core_pairs","patient_pairs","region_pairs","focus_links",
         "band_profiles","band_changes","niche_band_profiles","niche_band_changes"}
if PLOT_K8==3:
    names8_view = [k+"_k3" if k in by_k8 else k for k in names8_view]
view8, params8, _, _ = _view8(names8_view)
print("当前选择",PLOT_K8,"可用 K",params8.get("k_values",[1]),"实际表名",names8_view)
print("本轮各 K 复用的中心×方向数",params8.get("reuse_by_k",params8.get("n_reused")))
print("平台内默认汇总单位",view8["unit"],"最少有效中心",view8["min_valid"],"最小带面积 mm²",view8["min_band_area_mm2"])
print("第七部分距离编号",view8["nn_run_id"],"模拟",params8["simulated"])
print("各表行数",params8.get("rows","旧版存档未记录行数"))
for name8 in names8_view:
    table_view8 = view8[name8]
    if not isinstance(table_view8,pd.DataFrame):
        raise TypeError(f"{name8} 不是表名，请修改 VIEW_TABLES8")
    print(name8, "总行数",len(table_view8))
    print(table_view8.head(VIEW_ROWS_8).to_string(index=False))
