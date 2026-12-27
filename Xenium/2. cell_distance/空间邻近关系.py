# %% 9.0  CAF → T 随癌巢边界距离的变化｜输入、输出、分析参数与出图清单
# ──────────────────────────────────────────────────────────────────────
# 首次计算   已完成 8.8，运行 9.0–9.8。保存后运行 9.9、9.9a、9.10–9.12 出图。
# 仅重绘     9.0 → 9.9 → 9.9a → 9.10 → 9.11（A–E）或 9.12（F）。不写 H5AD。
# 仅查表     9.0 → 9.13。可直接读历史文件，无须加载表达矩阵或重拟合。
# 改统计     在这里调整后重跑 9.0–9.8。若新增方向未在第八部分计算，请先在 8.2 指定并运行至 8.8。
# 依赖       anndata、h5py、numpy、pandas、scipy、statsmodels、matplotlib。
from pathlib import Path

# ① 输入。主对象须保留第八部分完整的空间分区、有效患者和重点方向。
OUT = Path(globals().get("OUT", ".")).expanduser()   # 也可填 Path(r"D:/Xenium")
MAIN_H5AD = OUT / "adata_sp.h5ad"
INPUT_H5AD = None         # 自动优先内存 adata_sp，再看主文件。显式指定路径时只用该文件
# 旧版 8.8 可能只写入历史目录。没有可用主对象时，9.1 仅自动读取唯一相符的第八部分存档。
# 若有多轮可选，请直接在 INPUT_H5AD 选择一份 tumor_spatial_nn_regions.h5ad。
SIMULATED9 = False        # 已在上游标记的模拟对象会自动识别

# ② 输出。历史与主文件分开。每次运行 9.8 新建一个目录，保留之前所有轮次。
OUT_M9 = OUT / "08_CAF_T_patient"
UPDATE_MAIN_9 = True      # True 核验历史存档后更新根目录 adata_sp.h5ad。False 只写历史与内存
VIEW_H5AD_9 = None        # 只重画或查表时可指定任意一轮 tumor_spatial_caf_t_patient.h5ad
VIEW_TABLES9 = ("model_qc", "tests", "contrasts")  # 9.13 还可查看 patient_band、t_density 等
VIEW_ROWS_9 = 8
FIGURE_DIR_9 = None       # 默认随本轮存档。独立重绘用 redraw_9_<编号>，也可指定图件父目录

# ③ 方向、分组和分带。填写实际组名、细胞标签，顺序决定图例、两两对比和配对差的正负。
groups9 = ["AC", "NEC", "Stemness"]  # 本设计比较三组，第一组是整体检验的参照
caf9 = ["myoCAF", "iCAF"]            # 同一注释列的两个独立亚型。paired = 第一个 − 第二个
T_MEMBERS9 = None        # 自动匹配 T_cell 等单一标签。多亚型并集示例 ["CD4_T", "CD8_T"]
PAIR_IDS9 = None         # 同名方向有多个时核对 9.1 后指定，如 {"myoCAF":"D003", "iCAF":"D008"}
SEARCH9 = "partition"    # partition 按 CAF 落带，在同分区找 T。same_band 要求 T 也在同带
MIN_VALID9 = None        # None 沿用 8.7 的最少有效 CAF 数，每患者、每带、每亚型
MIN_AREA9 = None         # None 沿用 8.7 的最小带面积（mm²）。零面积始终排除
MIN_N9 = 10              # 三组每组每带的有效患者下限，亦用于各组有重复带观测的患者数
MIN_TOTAL9 = 30          # 每平台、每结局的独立入模患者总数下限
MIN_LINK9 = 5            # 每组相邻两个入模带至少有这么多相同患者
# 保留原稿的分析门槛。样本不足时保留真实观测和跳过原因，无自动放宽或把 core 当作患者。

# ④ 分析内容与结果。全程分平台，不合并平台内身份不明的患者。
# 9.1–2  核对 4–8 版本、患者和两个方向。复用 8 的患者层最近邻中位数，无须重新搜索。
# 9.3–4  核对面积与 T 数。密度 = 同一患者同带 T 总数 / 有效总面积。建立配对差及外侧减内侧差值。
# 9.5–6  复核每组每带 n。按平台拟合组别 × 分类带 OLS，患者聚类稳健协方差 CR1。
#        对照未调整与调整模型。调整项为 log2(1 + T 密度) 的患者间和患者内分量，共用斜率。
# 9.7    主检验 adjusted_interaction。Wald F、逐带双侧 t、逐点 95% CI。BH 分模型及检验族校正。
# 9.8    adata_sp.uns["spatial_caf_t"]、15 张同名 CSV、manifest.json、完整 H5AD、latest_9.txt。
# 9.13   只读查询参数、入模状态、检验与样本量等。模型描述统计关联，不能据此判断因果或物理接触。

# ⑤ 出图清单。各图分别保存 PDF、600 dpi PNG、Source Data CSV、.qc.json 及适用的拼版。
# A  真实患者距离和组中位数       B  未调整的模型均值及置信区间
# C  调整 T 密度后的模型均值      D  同一患者同一距离带的两亚型差值（原始与调整模型）
# E  患者分带 T 细胞密度          F  跨界配对变化（紧邻 0 的外侧带减内侧带）
MAKE_PLOTS_9 = True
PAGES9 = ["A", "B", "C", "D", "E", "F"]   # 按需选择，例如 ["A", "C", "E"]
T_LABEL9 = None                       # 默认沿用存档中的简称或 "T"。改变目标成员须改 T_MEMBERS9
SEED_PLOT9 = 900                      # 仅控制散点横向抖动
SHOW_PLOTS = globals().get("SHOW_PLOTS", True)
FONT_FILES = globals().get("FONT_FILES", ())  # 本机 Arial / Helvetica 字体文件路径列表

print("输入", INPUT_H5AD if INPUT_H5AD is not None else "内存或 " + str(MAIN_H5AD.resolve()))
print("存档", OUT_M9.resolve(), "更新通用文件", UPDATE_MAIN_9)
print("统计", groups9, caf9, "检索", SEARCH9, "图件", PAGES9 if MAKE_PLOTS_9 else [])
# ── 以下为只读查表和重绘共用的读取代码，无需调参 ──────────────────────────
fit_token9 = None  # 重置当前会话的保存状态，避免把上次结果按新参数写出
import json
import warnings
import h5py
import numpy as np
import pandas as pd
try:
    from anndata.io import read_elem as _read9
except ImportError:
    from anndata.experimental import read_elem as _read9

def _view9(keys):
    obj = globals().get("adata_sp")
    use_mem = (VIEW_H5AD_9 is None and obj is not None and "spatial_caf_t" in obj.uns)
    if use_mem:
        src, address = obj.uns["spatial_caf_t"], "内存"
        prev = obj.uns["spatial_nn_regions"]["run_id"]
        grid = {k: obj.uns["spatial_grid"][k] for k in ("grid_id", "grid_um")}
        saved = dict(src)  # 同一内核保留所有统计表的可交互访问
        colors = (obj.uns.get("color_maping") or json.loads(obj.uns["spatial_nn"].get("manifest_json","{}")).get("color_maping", {}))
    else:
        address = MAIN_H5AD
        index = OUT_M9 / "latest_9.txt"
        if VIEW_H5AD_9 is not None:
            address = Path(VIEW_H5AD_9).expanduser()
        elif index.is_file():
            hist = OUT_M9 / index.read_text(encoding="utf-8").strip() / "tumor_spatial_caf_t_patient.h5ad"
            if hist.is_file():
                address = hist
        if not address.is_file():
            raise FileNotFoundError(f"未找到第九部分存档 {address}。请在 9.0 设置 VIEW_H5AD_9")
        with h5py.File(address, "r") as h:
            if "uns/spatial_caf_t" not in h:
                raise KeyError("该对象未保存第九部分，请先计算至 9.8 或指定 VIEW_H5AD_9")
            src = h["uns/spatial_caf_t"]
            prev = _read9(h["uns/spatial_nn_regions/run_id"])
            grid = {k: _read9(h["uns/spatial_grid/" + k]) for k in ("grid_id", "grid_um")}
            if set(keys).difference(src):
                raise KeyError(f"未找到 {sorted(set(keys).difference(src))}，请核对 9.0 的表名或选择完整存档")
            saved = {k: _read9(src[k]) for k in set(keys) | {"run_id","part8_run_id","manifest_json","grid_id","search","simulated"}}
            colors = _read9(h["uns/color_maping"]) if "uns/color_maping" in h else {}
            if not colors and "uns/spatial_nn/manifest_json" in h:
                colors = json.loads(_read9(h["uns/spatial_nn/manifest_json"])).get("color_maping", {})
    if saved["part8_run_id"] != prev or saved["grid_id"] != grid["grid_id"]:
        raise ValueError("第八部分或网格已经变化，请选择同一轮的完整存档，或重新运行 9.1–9.8")
    absent = set(keys).difference(saved)
    if absent:
        raise KeyError(f"未找到 {sorted(absent)}，请核对 9.0 的表名或选择完整第九部分存档")
    config = json.loads(saved["manifest_json"])
    if config["run_id"] != saved["run_id"]:
        raise ValueError("第九部分参数与结果版本不符")
    print("读取", address, "运行编号", saved["run_id"])
    return saved, config, grid, config.get("color_maping") or colors


# %% 9.1  获取第八部分完整对象，先核对版本、患者及可用方向
from copy import copy as _copy9
from itertools import combinations
from importlib import metadata
from tempfile import TemporaryDirectory
from uuid import uuid4
import platform
import re
import shutil
import anndata as ad
from scipy import stats
from statsmodels.regression.linear_model import OLS
from statsmodels.stats.multitest import multipletests
from matplotlib.colors import is_color_like, to_hex

# 若第八部分只写过独立存档，先用 HDF5 检查版本，匹配后才读单份完整对象。
fit_token9 = None
input_path9 = None
memory9 = globals().get("adata_sp")
if INPUT_H5AD is not None:
    input_path9 = Path(INPUT_H5AD).expanduser()
elif memory9 is not None and "spatial_nn_regions" in memory9.uns:
    source9 = memory9
else:
    expected7_9 = None if memory9 is None else memory9.uns.get("spatial_nn", {}).get("run_id")
    if memory9 is not None and expected7_9 is None:
        raise ValueError("内存对象尚未完成 7A 和 8.8。若已有完整文件，请在 9.0 指定 INPUT_H5AD")
    if MAIN_H5AD.is_file():
        with h5py.File(MAIN_H5AD, "r") as h9:
            root7_9 = _read9(h9["uns/spatial_nn/run_id"]) if "uns/spatial_nn/run_id" in h9 else None
            if expected7_9 is None and root7_9 is None:
                raise ValueError("主文件尚无 7A。请提供完整第八部分存档，或完成 7A 和 8.8")
            if expected7_9 is None:
                expected7_9 = root7_9
            if "uns/spatial_nn_regions" in h9 and root7_9 == expected7_9:
                input_path9 = MAIN_H5AD
    if input_path9 is None:
        candidates9 = []
        for f9 in sorted((OUT / "07_Regional_NN").glob("regional_*/tumor_spatial_nn_regions.h5ad")):
            with h5py.File(f9, "r") as h9:
                if ("uns/spatial_nn_regions/nn_run_id" in h9 and (expected7_9 is None
                        or _read9(h9["uns/spatial_nn_regions/nn_run_id"]) == expected7_9)):
                    candidates9.append(f9)
        if len(candidates9) != 1:
            print("候选路径", *candidates9, sep="\n")
            raise ValueError(f"匹配到 {len(candidates9)} 份第八部分存档。请在 9.0 设置 INPUT_H5AD，或先运行 8.8")
        input_path9 = candidates9[0]
        print("自动衔接旧版 8.8 独立存档", input_path9)
if input_path9 is not None:
    if not input_path9.is_file():
        raise FileNotFoundError(input_path9)
    source9 = ad.read_h5ad(input_path9)
print("当前输入", "内存 adata_sp" if input_path9 is None else input_path9.resolve())
del memory9
if source9.is_view or source9.isbacked or not source9.obs_names.is_unique:
    raise ValueError("请用完整、未切片、细胞 ID 唯一的内存对象或 H5AD")
upstream9 = ("spatial_grid", "spatial_regions", "spatial_distance", "spatial_nn", "spatial_nn_regions")
missing9 = [k for k in upstream9 if k not in source9.uns]
if missing9:
    raise KeyError(f"缺少 {missing9}。请读入保存到 8.8 的完整对象")
s4, s5, s6, s7, s8 = [source9.uns[k] for k in upstream9]
if (not np.array_equal(s7["cell_ids"], source9.obs_names.to_numpy())
        or any(s["grid_id"] != s4["grid_id"] for s in (s5, s6, s7, s8))
        or any(s["region_run_id"] != s5["run_id"] for s in (s6, s7, s8))
        or any(s["distance_run_id"] != s6["run_id"] for s in (s7, s8))
        or s8["nn_run_id"] != s7["run_id"]):
    raise ValueError("上游版本或细胞行序不匹配，请重新读入同一轮完整的第八部分结果")
if s6.get("stage") == "6B":
    seg9 = source9.uns.get("spatial_segmentation", {})
    signed9 = source9.uns.get("spatial_signed_distance", {})
    if (not (s6["segmentation_id"] == s5["segmentation_id"] == seg9.get("run_id") == signed9.get("segmentation_id"))
            or not (s4["run_id"] == s5["niche_run_id"] == s6["niche_run_id"])
            or s6["signed_run_id"] != signed9.get("run_id")):
        raise ValueError("4B、5A、5B、6A 和 6B 版本不一致")
versions9 = tuple(str(s[k]) for s, k in zip((s4,s5,s6,s7,s8), ("grid_id","run_id","run_id","run_id","run_id")))
configs9 = [json.loads(s.get("manifest_json", "{}")) for s in (s8, s7, s6, s5, s4)]
demo9 = bool(SIMULATED9 or source9.uns.get("demo9", False) or any(d.get("simulated") for d in configs9))
if demo9:
    warnings.warn("本轮为模拟数据，仅供验证代码和绘图")
if not globals().get("color_maping"):
    color_maping = source9.uns.get("color_maping") or next((d["color_maping"] for d in configs9 if d.get("color_maping")), {})
if not isinstance(color_maping, dict):
    raise TypeError("color_maping 应为项目颜色字典")
if any(not isinstance(v, (tuple, list)) or len(v) != size
       or any(not isinstance(x, str) or not x.strip() or x != x.strip() for x in v)
       or len({x.casefold() for x in v}) != size for v, size in [(groups9, 3), (caf9, 2)]):
    raise ValueError("groups9 填三个不同的临床组名，caf9 填两个不同的亚型标签，均按真实名称填写")
if set(caf9) & {"paired", "density", "tech_std", "patient_id", "band_id", "group", "n_target", "area_mm2", "band"}:
    raise ValueError("caf9 名称与输出字段冲突，请使用明确的亚型标签")
if any(k not in s8 for k in ("pair_definitions", "patient_area", "patient_pairs")):
    raise KeyError("第八部分缺少患者表或方向定义，请核对 8.2 和 8.8。不会以 core 代替患者")
endpoints9 = [*caf9, "paired"]
uk9 = ["tech_std", "patient_id"]
pk9 = [*uk9, "band_id"]
patients9 = s7["patient_qc"].reset_index(drop=True).copy()
defs9 = s8["pair_definitions"].reset_index(drop=True).copy()
bands9 = s6["bands"].loc[s6["bands"].main_band].sort_values("band_id").reset_index(drop=True).copy()
for tab9 in (patients9, defs9, bands9):
    for col9 in tab9.select_dtypes(include="category"):
        tab9[col9] = tab9[col9].astype(object)
if not defs9.pair_id.is_unique or defs9.focus.isna().any():
    raise ValueError("第八部分方向编号重复或重点方向标志缺失")
if (patients9.empty or patients9.duplicated(uk9).any()
        or any(patients9[k].astype("string").fillna("").str.strip().eq("").any() for k in uk9)):
    raise ValueError("缺少有效患者或患者主键重复。请核对第七部分 patient_qc，不自动降级为 core 分析")
if (len(bands9) < 2 or not bands9.band_id.is_unique
        or not np.isfinite(bands9[["lo_um", "hi_um"]].to_numpy(float)).all()
        or (bands9.hi_um <= bands9.lo_um).any()
        or not np.allclose(bands9.mid_um, (bands9.lo_um + bands9.hi_um) / 2) or not np.isfinite(bands9.mid_um).all()
        or not np.allclose(bands9.lo_um.iloc[1:], bands9.hi_um.iloc[:-1])
        or not bands9.hi_um.eq(0).any() or not bands9.lo_um.eq(0).any()):
    raise ValueError("第六部分的主距离带或零边界异常")
print("所有已登记的患者。纳入组", groups9)
print(pd.crosstab(patients9.tech_std, patients9.group, dropna=False))
print(defs9.loc[defs9.focus, ["pair_id", "center_type", "center_key", "center_members",
                              "target_type", "target_key", "target_members"]].to_string(index=False))
print(bands9[["band_id", "band", "mid_um"]].to_string(index=False))


# %% 9.2  匹配实际中心与目标成员，编号可跨轮变化。面积和有效中心门槛默认继承 8.7
min_valid9 = int(s8["min_valid"]) if MIN_VALID9 is None else MIN_VALID9
min_area9 = float(s8["min_band_area_mm2"]) if MIN_AREA9 is None else MIN_AREA9
if (SEARCH9 not in ("partition", "same_band") or isinstance(min_valid9, bool)
        or not isinstance(min_valid9, (int, np.integer)) or min_valid9 < 1
        or not np.isfinite(min_area9) or min_area9 < 0):
    raise ValueError("核对检索范围、最少有效中心数和最小面积")
if PAIR_IDS9 is not None and (not isinstance(PAIR_IDS9, dict) or set(PAIR_IDS9) != set(caf9)):
    raise ValueError(f"请同时指定 {caf9} 的方向编号")
if T_MEMBERS9 is not None:
    if (not isinstance(T_MEMBERS9, (list, tuple)) or not T_MEMBERS9
            or any(not isinstance(x, str) or not x.strip() for x in T_MEMBERS9)
            or len(set(x.strip().casefold() for x in T_MEMBERS9)) != len(T_MEMBERS9)):
        raise ValueError("T_MEMBERS9 请填写非空且不重复的真实成员列表，例如 ['CD4_T', 'CD8_T']")
print("检索范围", SEARCH9, "最低有效中心数", min_valid9, "最小面积 mm²", min_area9)
t_names9 = {"t", "tcell", "tcells", "t_cell", "t_cells", "t cell", "t cells"}
selection9 = []
for caf in caf9:
    choices = []
    for r in defs9.loc[defs9.focus].itertuples():
        cm = [str(x).strip().casefold() for x in json.loads(r.center_members)]
        tm = [str(x).strip().casefold() for x in json.loads(r.target_members)]
        if cm != [caf.casefold()] or not tm:
            continue
        if T_MEMBERS9 is None and (len(tm) != 1 or tm[0] not in t_names9):
            continue
        if T_MEMBERS9 is not None and sorted(tm) != sorted(str(x).strip().casefold() for x in T_MEMBERS9):
            continue
        if PAIR_IDS9 is not None and r.pair_id != PAIR_IDS9[caf]:
            continue
        if any(re.sub(r"[^a-z0-9]", "", x) in
               {"tnk", "tnkcell", "tnkcells", "nk", "nkcell", "nkcells", "naturalkiller", "naturalkillercells"}
               for x in tm):
            raise ValueError("请明确区分 T 与 NK，不能选用混合 T/NK 集合")
        choices.append(r.Index)
    if len(choices) != 1:
        raise ValueError(f"{caf} → T 未唯一匹配。先核对 T_MEMBERS9 和 PAIR_IDS9。若仅有 Fibroblast 或合并 CAF，"
            "请在第八部分 8.2 分别指定两个亚型为重点中心，使用同一 T 集合，运行到 8.8。")
    selection9.append(choices[0])
pairs9 = defs9.loc[selection9].copy().reset_index(drop=True)
pairs9["endpoint"] = caf9
if any(pairs9[k].nunique() != 1 for k in ["center_key", "target_key", "target_members"]):
    raise ValueError("两种 CAF 请用同一互斥注释列，且两条方向须有完全相同的 T 目标定义")
print(pairs9[["pair_id", "endpoint", "center_key", "target_key", "target_members"]].to_string(index=False))
# 原 8.8 会记录重点方向的真实细胞 ID。核对两方向共用同一 T 集合，且两个中心互斥。
if "focus_membership" in s8:
    mem9 = s8["focus_membership"]
    inside9 = source9.obs["sa_in_tissue"].to_numpy(bool)
    previous_center9 = previous_target9 = None
    for pair9 in pairs9.itertuples():
        selected9 = mem9.loc[mem9.pair_id.eq(pair9.pair_id)]
        for role9 in ("center", "target"):
            col9 = getattr(pair9, role9 + "_key")
            members9 = json.loads(getattr(pair9, role9 + "_members"))
            mask9 = inside9 & source9.obs[col9].astype("string").str.strip().isin(members9).to_numpy(bool)
            ids9 = selected9.loc[selected9.role.eq(role9), "cell_id"]
            ids_pos9 = source9.obs_names.get_indexer(ids9)
            if (not ids9.is_unique or (ids_pos9 < 0).any() or len(ids9) != mask9.sum() or not mask9[ids_pos9].all()):
                raise ValueError(f"{pair9.pair_id} 的 {role9} 成员与当前注释不符，请重新检查 8.2–8.8")
            if role9 == "center":
                if previous_center9 is not None and (previous_center9 & mask9).any():
                    raise ValueError("两个中心亚型出现重叠")
                previous_center9 = mask9
            else:
                if ((previous_center9 & mask9).any()
                        or (previous_target9 is not None and not np.array_equal(mask9, previous_target9))):
                    raise ValueError("两条方向的 T 目标不同，或中心与目标有重叠")
                previous_target9 = mask9
    del selected9, inside9, ids_pos9, ids9, mask9, previous_center9, previous_target9
else:
    warnings.warn("旧档未提供 focus_membership，只能核对成员定义和分带计数")
patients9["included_group"] = patients9.group.isin(groups9)
cohort9 = patients9.loc[patients9.included_group, [*uk9, "group", "n_cores"]].copy()
if cohort9.empty:
    raise ValueError("未发现三组的具名患者，检查 patient_qc 的 group")
techs9 = sorted(cohort9.tech_std.unique())
ncol9, ycol9 = ("n_valid", "median_um") if SEARCH9 == "partition" else ("within_n_valid", "within_median_um")
if not set(groups9).issubset(set(cohort9.group)):
    warnings.warn("部分指定组没有登记患者。请核对大小写，该组无样本时仅保留可用的描述结果")
# 防止跨单元修改设置后把旧结果标为新配置。
pair_config9 = (tuple(groups9), tuple(caf9), tuple(T_MEMBERS9 or []), dict(PAIR_IDS9 or {}), SEARCH9, MIN_VALID9, MIN_AREA9)


# %% 9.3  逐患者逐带核对组织面积与 T 细胞数。即使该带没有 CAF，也保留有面积的密度观测
pa = s8["patient_area"]
pp = s8["patient_pairs"]
m = pa.scope.eq("band") & pa.main_band
areas = pa.loc[m, [*pk9, "group", "n_pixels", "area_mm2", "mid_um", "band"]].copy()
m = pp.scope.eq("band") & pp.main_band & pp.pair_id.isin(pairs9.pair_id)
values = pp.loc[m, [*pk9, "pair_id", "group", "n_cores", "n_center", "n_valid", "within_n_valid",
    "median_um", "within_median_um", "area_mm2", "n_target", "target_density_mm2", "status", "within_status"]].copy()
for frame in [areas, values]:
    for col in frame.select_dtypes(include="category"):
        frame[col] = frame[col].astype(object)
grid9 = cohort9.merge(bands9[["band_id", "lo_um", "hi_um", "mid_um", "band"]], how="cross")
density9 = grid9.merge(areas, on=[*pk9, "group", "mid_um", "band"], how="left", validate="one_to_one", indicator=True)
# n_cores 是 7A 登记的患者芯数，不能解释成每带贡献面积的芯数。
if (not np.isfinite(float(s4["pixel_mm2"])) or float(s4["pixel_mm2"]) <= 0
        or np.isinf(density9[["n_pixels","area_mm2"]].to_numpy(float)).any()
        or (density9.n_pixels.dropna() % 1 != 0).any() or density9._merge.ne("both").any() or density9.area_mm2.lt(0).any()
        or not np.allclose(density9.n_pixels * float(s4["pixel_mm2"]), density9.area_mm2, equal_nan=True)):
    raise ValueError("患者面积表不完整或像素分母不一致")
density9 = density9.drop(columns="_merge")
panel9 = density9.merge(pairs9[["pair_id", "endpoint"]], how="cross").merge(
    values, on=[*pk9, "pair_id", "group", "n_cores"], how="left", suffixes=("", "_pair"),
    validate="one_to_one", indicator=True)
count_fields9 = ["n_target", "n_center", "n_valid", "within_n_valid"]
counts9 = panel9[count_fields9].to_numpy(float)
if (np.isinf(counts9).any() or (counts9[np.isfinite(counts9)] % 1 != 0).any()
        or np.isinf(panel9[ycol9].to_numpy(float)).any()
        or panel9._merge.ne("both").any() or not np.allclose(panel9.area_mm2, panel9.area_mm2_pair, equal_nan=True)
        or panel9.groupby(pk9, observed=True).n_target.nunique(dropna=False).gt(1).any()
        or panel9.n_target.lt(0).any() or panel9.n_center.lt(0).any() or panel9.n_valid.lt(0).any()
        or panel9.within_n_valid.lt(0).any() or (panel9.n_target.eq(0) & panel9.within_n_valid.gt(0)).any()
        or panel9.n_valid.gt(panel9.n_center).any()
        or panel9.within_n_valid.gt(panel9.n_valid).any() or panel9[ycol9].lt(0).any()
        or panel9.loc[panel9.area_mm2.gt(0), ["n_target", "n_valid", "n_center", "within_n_valid"]].isna().any().any()
        or not np.array_equal(panel9[ncol9].gt(0), np.isfinite(panel9[ycol9]))):
    raise ValueError("方向、分组、面积、目标数或匹配状态不一致，请重新检查 8.2–8.8")
panel9 = panel9.drop(columns=["_merge", "area_mm2_pair"])
density9 = density9.merge(panel9.loc[panel9.endpoint.eq(caf9[0]), [*pk9, "n_target"]], on=pk9, validate="one_to_one")
density9["t_density_mm2"] = density9.n_target / density9.area_mm2.where(density9.area_mm2.gt(0))
density9["area_ok"] = density9.area_mm2.gt(0) & density9.area_mm2.ge(min_area9)
density9["log_t"] = np.log2(1 + density9.t_density_mm2.where(density9.area_ok))
# 先计算与 CAF 是否存在无关的患者平均 log 密度。每个有面积的合格主带等权，每名患者仅贡献一次参考值。
density9["mean_log_t"] = density9.groupby(uk9, observed=True).log_t.transform("mean")
density9["n_density_bands"] = density9.groupby(uk9, observed=True).log_t.transform("count")
ref9 = density9.drop_duplicates(uk9).groupby("tech_std", observed=True).mean_log_t.median()
density9["ref_log_t"] = density9.tech_std.map(ref9)
density9["t_between"] = density9.mean_log_t - density9.ref_log_t
density9["t_within"] = density9.log_t - density9.mean_log_t
panel9 = panel9.merge(density9[[*pk9, "t_density_mm2", "area_ok", "log_t", "mean_log_t", "ref_log_t",
                              "t_between", "t_within", "n_density_bands"]], on=pk9, validate="many_to_one")
if not np.allclose(panel9.target_density_mm2, panel9.t_density_mm2, equal_nan=True):
    raise ValueError("T 细胞密度与第八部分不符")
print("每个平台共同参考 T 密度，cells/mm²", (2 ** ref9 - 1).round(2).to_dict())
print("正面积、零 T 的合格患者带数", int((density9.area_ok & density9.n_target.eq(0)).sum()))


# %% 9.4  一位患者、一个主距离带、一个亚型只有一个结局。另算同一患者同一带内的亚型差
# 单独重跑 9.4 时先去除上一次执行产生的派生列。
panel9 = panel9.drop(columns=["reason", "n_used", "value_um"], errors="ignore")
panel9["n_used"] = panel9[ncol9]
panel9["reason"] = np.select([panel9.area_mm2.isna(), panel9.area_mm2.eq(0), ~panel9.area_ok,
    panel9.n_center.eq(0), panel9.n_used.eq(0), panel9.n_used.lt(min_valid9)],
    ["unmeasured", "zero_area", "small_area", "no_center", "no_match", "few_centers"], default="ok")
panel9["value_um"] = panel9[ycol9].where(panel9.reason.eq("ok"))
if panel9.loc[panel9.value_um.notna(), ["t_between", "t_within"]].isna().any().any():
    raise ValueError("可用结局的密度项缺失")
wide9 = panel9.pivot(index=pk9, columns="endpoint", values="value_um").reset_index()
paired9 = density9.merge(wide9, on=pk9, validate="one_to_one")
paired9["value_um"] = paired9[caf9[0]] - paired9[caf9[1]]
paired9["endpoint"] = "paired"
paired9["reason"] = np.where(paired9.value_um.notna(), "ok", "unpaired")
row_cols9 = [*pk9, "group", "endpoint", "band", "mid_um", "area_mm2", "n_target",
             "t_density_mm2", "ref_log_t", "t_between", "t_within", "value_um", "reason"]
rows9 = pd.concat([panel9[row_cols9], paired9[row_cols9]], ignore_index=True)
rows9 = rows9.sort_values(["tech_std", "endpoint", "group", "patient_id", "band_id"]).reset_index(drop=True)
# 只配对紧挨 0 的两带，外侧减内侧。患者在任一侧缺失就不做差，不替换成更远的带。
inner9 = int(bands9.loc[bands9.hi_um.eq(0), "band_id"].item())
outer9 = int(bands9.loc[bands9.lo_um.eq(0), "band_id"].item())
ecols = [*uk9, "group", "endpoint", "band", "value_um", "t_density_mm2"]
edge9 = rows9.loc[rows9.band_id.eq(inner9), ecols].merge(rows9.loc[rows9.band_id.eq(outer9), ecols],
    on=[*uk9, "group", "endpoint"], suffixes=("_inside", "_outside"), validate="one_to_one")
edge9["delta_um"] = edge9.value_um_outside - edge9.value_um_inside
print(pd.crosstab(panel9.endpoint, panel9.reason))
print("可直接配对的跨界患者数")
print(edge9.groupby(["tech_std", "endpoint", "group"], observed=True).delta_um.count().unstack(fill_value=0))


# %% 9.5  描述统计和三组共同可估计的距离带。样本量门槛统一见 9.0
model_config9 = (MIN_N9, MIN_TOTAL9, MIN_LINK9)
if any(not isinstance(v, int) or v < 2 for v in [MIN_N9, MIN_TOTAL9, MIN_LINK9]):
    raise ValueError("检查患者门槛")
band_ids9 = bands9.band_id.tolist()
strata9 = ["tech_std", "endpoint", "group", "band_id"]
idx = pd.MultiIndex.from_product([techs9, endpoints9, groups9, band_ids9], names=strata9)
g9 = rows9.groupby(strata9, observed=True).value_um
summary9 = g9.agg(n="count", mean_um="mean", median_um="median").reindex(idx)
summary9["q25_um"] = g9.quantile(.25)
summary9["q75_um"] = g9.quantile(.75)
summary9["n"] = summary9.n.fillna(0).astype(int)
summary9.loc[summary9.n.lt(2), ["q25_um", "q75_um"]] = np.nan
summary9["common"] = summary9.groupby(level=["tech_std", "endpoint", "band_id"]).n.transform("min").ge(MIN_N9)
summary9 = summary9.reset_index().merge(bands9, on="band_id", validate="many_to_one")
rows9 = rows9.drop(columns=["common", "in_model", "in_adjusted"], errors="ignore").merge(
    summary9[strata9 + ["common"]], on=strata9, how="left", validate="many_to_one")
rows9["in_model"] = False
rows9["in_adjusted"] = False
print("有效患者数。三组均达标的带才进入模型")
print(summary9.pivot(index=strata9[:-1], columns="band_id", values="n").to_string())


# %% 9.6  按平台和结局拟合。同一患者的重复观测使用患者聚类稳健协方差，未调整和调整使用相同观测
# 每组每带一个均值项，等价于组别 × 分类带的饱和模型，不假定距离随中点线性变化。
fit_token9 = None
fits9, qc_list9, bridges9 = {}, [], []
rows9[["in_model", "in_adjusted"]] = False
for tech in techs9:
    for ep in endpoints9:
        part = rows9.loc[rows9.tech_std.eq(tech) & rows9.endpoint.eq(ep)]
        dat = part.loc[part.common & part.value_um.notna()].copy()
        b = sorted(dat.band_id.unique().tolist())
        n_pat = dat.patient_id.nunique()
        rep = dat.groupby(["group", "patient_id"], observed=True).size().ge(2)
        counts = rep.groupby(level=0).sum().reindex(groups9, fill_value=0)
        link_n = []
        for g in groups9:
            one = dat.loc[dat.group.eq(g)]
            for left, right in zip(b[:-1], b[1:]):
                ids = set(one.loc[one.band_id.eq(left), "patient_id"]) & set(one.loc[one.band_id.eq(right), "patient_id"])
                link_n.append(len(ids))
                bridges9.append([tech, ep, g, left, right, len(ids)])
        reason = "ok"
        if len(b) < 2:
            reason = "fewer_than_two_common_bands"
        elif n_pat < MIN_TOTAL9 or counts.min() < MIN_N9:
            reason = "too_few_independent_or_repeated_patients"
        elif min(link_n) < MIN_LINK9:
            reason = "too_few_paired_patients_across_bands"
        # label 只描述进入本次模型的实际范围，不能用只有间质的带推论癌巢内部。
        span = "none" if not b else ("nest" if max(b) <= inner9 else "stroma" if min(b) >= outer9 else "both_sides")
        cells = [(g, j) for g in groups9 for j in b]
        for model in ["raw", "adjusted"]:
            qc = dict(tech_std=tech, endpoint=ep, model=model, status=reason, n_patients=n_pat,
                n_rows=len(dat), n_bands=len(b), band_ids=json.dumps(b), span=span,
                min_repeated=int(counts.min()), min_bridge=min(link_n, default=0),
                ref_density_mm2=2 ** ref9.loc[tech] - 1, rank=np.nan, n_parameters=np.nan,
                condition_number=np.nan, max_leverage=np.nan)
            qc_list9.append(qc)
            if reason != "ok":
                continue
            cell_index = pd.MultiIndex.from_tuples(cells).get_indexer(pd.MultiIndex.from_frame(dat[["group", "band_id"]]))
            if (cell_index < 0).any():
                raise ValueError("三组带编码失败")
            X = np.eye(len(cells))[cell_index]
            if model == "adjusted":
                X = np.column_stack([X, dat.t_between, dat.t_within])
            y = dat.value_um.to_numpy(float)
            k = X.shape[1]
            qc.update(rank=int(np.linalg.matrix_rank(X)), n_parameters=k, condition_number=float(np.linalg.cond(X)))
            if qc["rank"] < k or len(dat) <= k or qc["condition_number"] > 1e8:
                qc["status"] = "rank_or_condition_failure"
                continue
            # CR1 小样本因子。t 检验和 Wald F 的分母自由度按患者簇数减一。
            codes = pd.factorize(dat.patient_id)[0]
            fit = OLS(y, X).fit(cov_type="cluster", cov_kwds=dict(groups=codes,
                                  use_correction=True, df_correction=True), use_t=True)
            beta, cov = np.asarray(fit.params), np.asarray(fit.cov_params())
            qc["max_leverage"] = float(np.square(np.linalg.qr(X, mode="reduced")[0]).sum(axis=1).max())
            if (not np.isfinite(cov).all() or not np.isfinite(beta).all()
                    or np.any(np.diag(cov) <= 0) or qc["max_leverage"] > 1 - 1e-9
                    or np.linalg.norm(fit.resid) <= 1e-10 * max(1., np.linalg.norm(y))):
                qc["status"] = "degenerate_fit"
                continue
            if qc["max_leverage"] > .5:
                warnings.warn(f"{tech} {ep} {model} 有高杠杆患者带。保留原始观测并检查密度与系数稳定性")
            fits9[tech, ep, model] = (dat, b, cells, beta, cov, n_pat - 1)
            rows9.loc[dat.index, "in_model" if model == "raw" else "in_adjusted"] = True
qc9 = pd.DataFrame(qc_list9)
bridges_table9 = pd.DataFrame(bridges9, columns=["tech_std", "endpoint", "group", "left_band", "right_band", "n_paired"])
print(qc9[["tech_std", "endpoint", "model", "n_patients", "band_ids", "span", "status"]].to_string(index=False))


# %% 9.7  模型均值、逐带差异、三组曲线形状检验及组内变化。所有方向明确为前者减后者
# 主要检验 interaction。检验每组相对第一个可估带的变化量是否相同，不强加固定斜率。
pred_list9, test_list9, contrast_list9, coef_list9 = [], [], [], []
for (tech, ep, model), (dat, b, cells, beta, cov, df) in fits9.items():
    k = len(beta)
    design = np.eye(k)
    vec = {(g, j): design[i] for i, (g, j) in enumerate(cells)}
    key = [tech, ep, model]
    # 以组×距离带均值项的协方差为尺度，避免相减后只剩浮点噪声时仍报告显著性。
    cov_scale9 = np.linalg.norm(cov[:len(cells), :len(cells)], 2)
    var_tol9 = 100 * np.finfo(float).eps * k * cov_scale9
    critical = stats.t.ppf(.975, df)
    # 将患者间平均密度固定到平台共同参考值，带内密度偏差取 0。CI 是逐点置信区间。
    for i, (g, j) in enumerate(cells):
        sample = dat.loc[dat.group.eq(g) & dat.band_id.eq(j)]
        outside = model == "adjusted" and any(
            sample[col].min() > 0 or sample[col].max() < 0 for col in ["t_between", "t_within"])
        se = np.sqrt(cov[i, i])
        pred_list9.append([*key, g, j, len(sample), beta[i], se, beta[i] - critical * se,
                           beta[i] + critical * se, outside])
    if model == "adjusted":
        for i, term in [(-2, "t_between"), (-1, "t_within")]:
            se = np.sqrt(cov[i, i])
            coef_list9.append([*key, term, beta[i], se, beta[i] - critical * se, beta[i] + critical * se])
    # 组间形状、跨所有共同带等权的平均水平、各组内变化是不同假设。
    changes = {g: np.stack([vec[g, j] - vec[g, b[0]] for j in b[1:]]) for g in groups9}
    means = {g: np.mean([vec[g, j] for j in b], axis=0) for g in groups9}
    hypotheses = [
        ("interaction", "all", np.vstack([changes[g] - changes[groups9[0]] for g in groups9[1:]])),
        ("mean_level", "all", np.stack([means[g] - means[groups9[0]] for g in groups9[1:]])),
    ]
    for g in groups9:
        hypotheses.append(("within_group", g, changes[g]))
    for a, c in combinations(groups9, 2):
        hypotheses.append(("pair_shape", a + " vs " + c, changes[a] - changes[c]))
        for j in b:
            L = vec[a, j] - vec[c, j]
            eff = float(L @ beta)
            var = float(L @ cov @ L)
            se = np.sqrt(var) if var > var_tol9 * (L @ L) else np.nan
            p = 2 * stats.t.sf(abs(eff / se), df) if np.isfinite(se) else np.nan
            contrast_list9.append([*key, j, a, c, eff, se, eff - critical * se, eff + critical * se, df, p])
    for test, comparison, L in hypotheses:
        v = L @ cov @ L.T
        v = (v + v.T) / 2
        vtol9 = var_tol9 * np.linalg.norm(L, 2)**2
        effect = L @ beta
        df1 = len(L)
        fvalue, p, status = np.nan, np.nan, "singular_contrast"
        if (df1 < df and np.linalg.matrix_rank(v) == df1 and np.linalg.cond(v) < 1e10
                and np.linalg.eigvalsh(v).min() > vtol9):
            fvalue = float(effect @ np.linalg.solve(v, effect) / df1)
            p, status = stats.f.sf(fvalue, df1, df), "ok"
        test_list9.append([*key, test, comparison, df1, df, fvalue, p, status])
head9 = ["tech_std", "endpoint", "model"]
est9 = ["estimate_um", "se_um", "ci_low_um", "ci_high_um"]
pred9 = pd.DataFrame(pred_list9, columns=[*head9, "group", "band_id", "n", *est9, "outside_range"])
tests9 = pd.DataFrame(test_list9, columns=[*head9, "test", "comparison", "df1", "df2", "F", "p", "status"])
contrasts9 = pd.DataFrame(contrast_list9, columns=[*head9, "band_id", "group_a", "group_b", *est9, "df", "p"])
coefs9 = pd.DataFrame(coef_list9, columns=[*head9, "term", *est9])
for tbl in [pred9, contrasts9]:
    tbl["band"] = tbl.band_id.map(bands9.set_index("band_id").band)
    tbl["mid_um"] = tbl.band_id.map(bands9.set_index("band_id").mid_um)
# 每个模型口径和假设类型单独成族，跨全部平台与三个结局一起校正。逐带两两差全部归为一个探索族。
for tbl in [tests9, contrasts9]:
    tbl["family"] = tbl.model.astype(str) + "_" + (tbl.test.astype(str) if "test" in tbl else "band_pair")
    tbl["q"] = np.nan
    tbl["family_n"] = tbl.groupby("family", observed=True).p.transform("count").astype(int)
    for fam, part in tbl.loc[tbl.p.notna()].groupby("family", observed=True):
        tbl.loc[part.index, "q"] = multipletests(part.p.to_numpy(float), method="fdr_bh")[1]
contrasts9["status"] = np.where(contrasts9.p.notna(), "ok", "singular_contrast")
# 沿用原稿的逐协变量检查。两项均落在各自范围内也不能保证共同参考点有充分支持。
if not pred9.empty and pred9.outside_range.any():
    warnings.warn(f"{int(pred9.outside_range.sum())} 个调整后预测至少有一个密度项超出该组该带实测范围。"
                  "查看 predictions.outside_range，谨慎解释外推结果")
if tests9.status.ne("ok").any() or contrasts9.status.ne("ok").any():
    warnings.warn("有不可估计或数值退化的对比。保留记录，p、q 留空，不计入 BH 有效检验数")
print("主检验为 adjusted_interaction。paired 检验同一患者、同一带的亚型差值曲线。")
print("有效模型数", len(fits9), "目标模型数", len(qc9))
print(tests9.loc[tests9.test.eq("interaction")].to_string(index=False))
if qc9.status.ne("ok").any():
    print("部分模型不满足条件。保留描述性资料及原因，跳过不可估计的推断。")


fit_token9 = (versions9, pair_config9, model_config9, id(source9))


# %% 9.8  保存 15 张统计表、参数和完整 H5AD。校验通过后再更新项目根目录与内存
current9 = tuple(str(source9.uns[k][field]) for k, field in zip(upstream9, ("grid_id","run_id","run_id","run_id","run_id")))
settings_now9 = (tuple(groups9), tuple(caf9), tuple(T_MEMBERS9 or []), dict(PAIR_IDS9 or {}),
                 SEARCH9, MIN_VALID9, MIN_AREA9)
if (fit_token9 is None or fit_token9 != (current9, settings_now9, (MIN_N9, MIN_TOTAL9, MIN_LINK9), id(source9))
        or not np.array_equal(source9.uns["spatial_nn"]["cell_ids"], source9.obs_names.to_numpy())
        or (input_path9 is None and source9 is not globals().get("adata_sp"))):
    raise ValueError("数据、上游版本或参数已改变，请从 9.0 重新运行")
if not isinstance(UPDATE_MAIN_9, bool):
    raise ValueError("UPDATE_MAIN_9 请使用 True 或 False")
run9 = uuid4().hex
OUT_CAF9 = OUT_M9 / f"{SEARCH9}_{run9[:8]}"
CAF_T_FILE = OUT_CAF9 / "tumor_spatial_caf_t_patient.h5ad"
tables9 = dict(directions=pairs9, patients=patients9, bands=bands9, t_density=density9, patient_band=panel9,
    paired_band=paired9, boundary_changes=edge9, model_rows=rows9, descriptive=summary9, support=bridges_table9,
    model_qc=qc9, predictions=pred9, tests=tests9, contrasts=contrasts9, density_terms=coefs9)
s9 = dict(stage="9", run_id=run9, part8_run_id=versions9[4], grid_id=versions9[0],
    region_run_id=versions9[1], distance_run_id=versions9[2], nn_run_id=versions9[3], simulated=demo9,
    search=SEARCH9, min_valid=int(min_valid9), min_area_mm2=float(min_area9), min_n=int(MIN_N9),
    min_total=int(MIN_TOTAL9), min_bridge=int(MIN_LINK9))
palette_saved9 = {str(k): to_hex(v)
                  for k, v in color_maping.items() if is_color_like(v)}
manifest9 = dict(s9, groups=list(groups9), endpoints=list(endpoints9), patient_key=uk9, distance_unit="um",
    input_9="memory" if input_path9 is None else str(input_path9.resolve()),
    output_9=str(OUT_CAF9.resolve()), update_main=UPDATE_MAIN_9,
    n_obs=int(source9.n_obs), grid_um=float(s4["grid_um"]), pixel_mm2=float(s4["pixel_mm2"]),
    direction_ids=pairs9.set_index("endpoint").pair_id.to_dict(), target_members=json.loads(pairs9.target_members.iloc[0]),
    target_label=T_LABEL9 or "T", center_key=str(pairs9.center_key.iloc[0]), target_key=str(pairs9.target_key.iloc[0]),
    inherited_min_valid=MIN_VALID9 is None, inherited_min_area=MIN_AREA9 is None,
    source_min_valid=int(s8["min_valid"]), source_min_area_mm2=float(s8["min_band_area_mm2"]),
    density="T count / band area in mm2. z=log2(1+density). Patient mean z over eligible main bands.",
    reference="Platform median of patient mean z. Between = mean z - reference. Within = z - mean z.",
    extrapolation="outside_range checks each density term against its observed marginal range by group and band.",
    adjusted_formula="value_um ~ 0 + cell(group, band) + t_between + t_within. Common density slopes.",
    paired=f"{caf9[0]} minus {caf9[1]} for the same patient and band", boundary="outer minus inner, closest to zero",
    inference="OLS, patient-clustered CR1. Wald F, two-sided t. Separate platforms. Pointwise 95% CI.",
    primary="adjusted_interaction", multiplicity="BH per model and test type, across platforms and endpoints",
    missing="No imputation or outlier removal. Ineligible observations and non-estimable contrasts retained.",
    tolerance="100 * eps * number of parameters * spectral norm of cell covariance * squared contrast norm",
    tables=list(tables9), rows={k:len(v) for k,v in tables9.items()}, color_maping=palette_saved9,
    versions={"python": platform.python_version(), **{pkg: metadata.version(pkg) for pkg in
              ["numpy", "scipy", "pandas", "statsmodels", "anndata", "h5py", "matplotlib"]}})
s9["manifest_json"] = json.dumps(manifest9, indent=2, ensure_ascii=False, allow_nan=False)
for name9, tab9 in tables9.items():
    frame9 = tab9.copy()
    frame9.index = np.arange(len(frame9)).astype(str)
    for col9 in frame9.select_dtypes(include=["object", "string"]):
        frame9[col9] = pd.Categorical(frame9[col9])
    s9[name9] = frame9

# 浅复制 AnnData 的容器，仅替换当前分析层。避免重复分配 X、obsm、layers 与像素矩阵。
OUT_M9.mkdir(parents=True, exist_ok=True)
draft9 = _copy9(source9)
try:
    draft9.obs = source9.obs.copy(deep=False)
    draft9.var = source9.var.copy(deep=False)
    draft9.uns = {**source9.uns, "spatial_caf_t": s9}
    if source9.raw is not None:
        draft9.raw = ad.AnnData(X=source9.raw.X, obs=pd.DataFrame(index=source9.obs_names),
                                var=source9.raw.var.copy(deep=False), varm=dict(source9.raw.varm))
    with TemporaryDirectory(dir=OUT_M9) as tmp9:
        pending9 = Path(tmp9) / OUT_CAF9.name
        pending9.mkdir()
        for name9, tab9 in tables9.items():
            tab9.to_csv(pending9 / f"{name9}.csv", index=False, na_rep="NA")
        (pending9 / "manifest.json").write_text(s9["manifest_json"], encoding="utf-8")
        saved9 = pending9 / CAF_T_FILE.name
        if hasattr(getattr(ad, "settings", None), "allow_write_nullable_strings"):
            with ad.settings.override(allow_write_nullable_strings=True):
                draft9.write_h5ad(saved9, compression="gzip")
        else:
            draft9.write_h5ad(saved9, compression="gzip")
        with h5py.File(saved9, "r") as h9:
            check9 = h9["uns/spatial_caf_t"]
            if (_read9(check9["run_id"]) != run9 or _read9(h9["uns/spatial_nn_regions/run_id"]) != versions9[4]
                    or any(len(_read9(check9[k])) != len(v) for k,v in tables9.items())):
                raise OSError("运行编号或统计表回读检查失败，保留原主文件与内存对象")
        pending9.rename(OUT_CAF9)
        if UPDATE_MAIN_9:
            MAIN_H5AD.parent.mkdir(parents=True, exist_ok=True)
            with TemporaryDirectory(dir=MAIN_H5AD.parent) as root_tmp9:
                replacement9 = Path(root_tmp9) / MAIN_H5AD.name
                shutil.copyfile(CAF_T_FILE, replacement9)
                if replacement9.stat().st_size != CAF_T_FILE.stat().st_size:
                    raise OSError(f"复制不完整，保留原主文件。新存档位于 {CAF_T_FILE}")
                replacement9.replace(MAIN_H5AD)
        try:
            latest9 = Path(tmp9) / "latest_9.txt"
            latest9.write_text(OUT_CAF9.name, encoding="utf-8")
            latest9.replace(OUT_M9 / "latest_9.txt")
        except OSError as exc:
            warnings.warn(f"历史已保存。索引更新失败，可在 VIEW_H5AD_9 直接指定 {CAF_T_FILE}。{exc}")
finally:
    del draft9
source9.uns["spatial_caf_t"] = s9
adata_sp = source9
print("完整历史存档", CAF_T_FILE.resolve())
print("已更新" if UPDATE_MAIN_9 else "未修改", MAIN_H5AD.resolve())
print("各结果表行数", manifest9["rows"])


# %% 9.9  恢复统计结果与配色。只改图先运行 9.0，无须重新拟合
if MAKE_PLOTS_9:
    import matplotlib as mpl
    import matplotlib.pyplot as plt
    from matplotlib import font_manager
    from matplotlib.backends.backend_agg import RendererAgg
    from matplotlib.lines import Line2D
    from matplotlib.ticker import MaxNLocator
    if isinstance(PAGES9, str):
        PAGES9 = list(PAGES9)
    if not set(PAGES9).issubset(set("ABCDEF")):
        raise ValueError("PAGES9 只接受 A 至 F")
    s9, plotcfg9, GRID_9_META, saved_colors9 = _view9(
        ("bands", "model_rows", "predictions", "tests", "boundary_changes", "t_density", "model_qc", "descriptive"))
    if s9["run_id"] != globals().get("run9"):
        fit_token9 = None  # 阻止不同历史轮次的数据混写
    T_LABEL9 = T_LABEL9 or plotcfg9.get("target_label") or "T"
    # 重绘以当轮存档为准。保留内存中的项目颜色，缺失时从参数清单恢复。
    groups9 = list(plotcfg9["groups"])
    endpoints9 = list(plotcfg9["endpoints"])
    caf9 = endpoints9[:2]
    if not globals().get("color_maping"):
        color_maping = saved_colors9
    if not isinstance(color_maping, dict):
        raise TypeError("请恢复项目颜色字典 color_maping")
    palette9 = {str(k).strip().casefold(): v for k, v in color_maping.items()}
    if len(palette9) != len(color_maping):
        raise ValueError("color_maping 中有仅大小写或空白不同的重复键")
    missing9 = [g for g in groups9 if not mpl.colors.is_color_like(palette9.get(g.casefold()))]
    if missing9:
        raise ValueError(f"请在 color_maping 中补充或修正 {missing9} 的颜色后重跑 9.9")
    col9 = {g: mpl.colors.to_hex(palette9[g.casefold()]) for g in groups9}
    symbols9 = dict(zip(groups9, ["o", "s", "^"]))
    demo9 = bool(s9["simulated"])
    label9 = "Simulated" if demo9 else ""
    techs9 = sorted(s9["model_rows"].tech_std.unique())
    techname9 = {t: {"cosmx":"CosMx", "xenium":"Xenium"}.get(str(t).lower(), str(t))
                 + (" · Simulated" if demo9 else "") for t in techs9}
    for file in FONT_FILES:
        font_manager.fontManager.addfont(str(Path(file).expanduser()))
    fonts = {f.name for f in font_manager.fontManager.ttflist}
    face = next(f for f in ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"] if f in fonts)
    draft = face not in ("Arial", "Helvetica")
    if draft:
        warnings.warn(f"当前使用 {face} 校样。请在 9.0 设置 FONT_FILES，重画时从 9.9 开始")
    rc9 = {"font.family": face, "font.size": 6.5, "axes.labelsize": 7.5,
        "axes.grid": False, "axes.linewidth": .5, "axes.spines.top": False, "axes.spines.right": False,
        "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "xtick.direction": "out", "ytick.direction": "out",
        "xtick.major.size": 2.5, "ytick.major.size": 2.5, "xtick.major.width": .5, "ytick.major.width": .5,
        "figure.facecolor": "white", "axes.facecolor": "white", "savefig.facecolor": "white",
        "savefig.transparent": False, "savefig.bbox": None, "legend.frameon": False, "legend.fontsize": 6.25,
        "pdf.fonttype": 42, "ps.fonttype": 42, "pdf.use14corefonts": False}
    PLOT_DIR9 = OUT_M9 / ("redraw_9_" + str(s9["run_id"])[:8])
    if globals().get("run9") == s9["run_id"] and globals().get("OUT_CAF9") is not None and VIEW_H5AD_9 is None:
        if Path(OUT_CAF9).parent.resolve() == OUT_M9.resolve():
            PLOT_DIR9 = Path(OUT_CAF9)
    if FIGURE_DIR_9 is not None:
        PLOT_DIR9 = Path(FIGURE_DIR_9).expanduser()
    FIG9 = PLOT_DIR9 / ("figures_draft" if draft else "figures")
    FIG9.mkdir(parents=True, exist_ok=True)
    bands9 = s9["bands"].sort_values("band_id")
    xx9 = bands9.mid_um.to_numpy(float)
    lo9, hi9 = float(bands9.lo_um.min()), float(bands9.hi_um.max())
    titles9 = {c: f"{c} → {T_LABEL9}" for c in caf9}
    titles9.update(paired=f"{caf9[0]} − {caf9[1]}", density=f"{T_LABEL9} cell density")
    scope9 = "same band" if s9["search"] == "same_band" else "full field"
    print("配对范围", scope9, "平台", techs9, "目标", plotcfg9["target_members"], "输出", FIG9.resolve())


# %% 9.9a  共用导出与质检｜PDF、600 dpi PNG、实际作图 CSV 和同名 .qc.json
if MAKE_PLOTS_9:
    from urllib.parse import quote
    from textwrap import fill as _wrap9

    def save_caf_figure9(fig, stem, source, qc, combined):
        # 保留平台、细胞名中的 "."，路径分隔符编码，防止不同图覆盖同名文件。
        out = FIG9 / quote(stem, safe="._-")
        source = source.copy()
        source["simulated"], source["search"] = bool(demo9), str(s9["search"])
        source["run_id"] = str(s9["run_id"])
        source["target_label"] = T_LABEL9
        source["target_members"] = json.dumps(plotcfg9["target_members"],ensure_ascii=False)
        source["color"] = source.group.astype(object).map({g: mpl.colors.to_hex(col9[g]) for g in groups9})
        source["marker"] = source.group.astype(object).map(symbols9)
        renderer = RendererAgg(int(fig.bbox.width), int(fig.bbox.height), fig.dpi)
        fig.draw(renderer)
        texts, risks, legends = list(fig.texts), set(), list(fig.legends)
        for ax in fig.axes:
            texts.extend([ax.title, *ax.texts])
            if ax.get_legend() is not None:
                legends.append(ax.get_legend())
            if not ax.axison:
                continue
            for axis in (ax.xaxis, ax.yaxis):
                texts.extend([axis.label, axis.get_offset_text()])
                low, high = sorted(axis.get_view_interval())
                texts.extend(t.label1 for t in axis.get_major_ticks() if low-1e-9 <= t.get_loc() <= high+1e-9)
        for legend in legends:
            texts.extend(legend.get_texts())
        texts = [t for t in texts if t.get_visible() and t.get_text()]
        boxes = [t.get_window_extent(renderer) for t in texts]
        if any(a.overlaps(b) for i,a in enumerate(boxes) for b in boxes[i+1:]):
            risks.add("检查图题、组名、刻度与逐带 n 的重叠，可调整 9.11 或 9.12 边距")
        for b in boxes + [lg.get_window_extent(renderer) for lg in legends]:
            if min(b.xmin,b.ymin)<-1 or b.xmax>fig.bbox.width+1 or b.ymax>fig.bbox.height+1:
                risks.add("检查文字或图例是否出界")
        pts = [t.get_fontsize() for t in texts]
        report = dict(qc, grid_id=str(GRID_9_META["grid_id"]), grid_um=float(GRID_9_META["grid_um"]),
            run_id=str(s9["run_id"]), part8_run_id=str(s9["part8_run_id"]), source_rows=len(source),
            size_mm=(fig.get_size_inches()*25.4).round(3).tolist(), font=face, font_pt=[min(pts),max(pts)],
            draft_font=draft, pdf_fonttype=42, png_dpi=600, outliers_removed=0, layout_warnings=sorted(risks),
            rotations_deg=sorted({float(t.get_rotation()) for t in texts if t.get_rotation()}),
            simulated=bool(demo9), search=str(s9["search"]), target_label=T_LABEL9,
            color_maping={g: mpl.colors.to_hex(col9[g]) for g in groups9})
        if risks:
            warnings.warn(stem+" / "+str(report["layout_warnings"]))
        for suffix in (".pdf",".png"):
            fig.savefig(str(out)+suffix, dpi=600, bbox_inches=None)
        source.to_csv(str(out)+".csv", index=False, na_rep="NA")
        Path(str(out)+".qc.json").write_text(json.dumps(report, ensure_ascii=False, indent=2, allow_nan=False),
                                              encoding="utf-8")
        print(stem,report["size_mm"],"mm",report["font_pt"],"pt",report["layout_warnings"])
        if combined and SHOW_PLOTS:
            plt.show()
        plt.close(fig)


# %% 9.10  曲线源数据｜A 患者观测，B 未调整，C 调整，D 患者内亚型差，E 目标密度
# 图 F 仅用 boundary_changes，可从 9.9、9.9a 直接跳到 9.12。
if MAKE_PLOTS_9 and any(p in PAGES9 for p in "ABCDE"):
    names9 = {"A":"observed", "B":"unadjusted", "C":"adjusted", "D":"paired", "E":"density"}
    spec9 = {"A":[(ep,"observed") for ep in caf9], "B":[(ep,"raw") for ep in caf9],
             "C":[(ep,"adjusted") for ep in caf9], "D":[("paired","raw"),("paired","adjusted")],
             "E":[("density","observed")]}
    # 只用通过原质控的患者值。零密度属于有效观测，未测量面积或不合格面积不补零。
    keys9 = ["tech_std","patient_id","group","band_id"]
    obs9 = s9["model_rows"][[*keys9,"endpoint","value_um","reason"]].copy()
    obs9 = obs9.loc[obs9.endpoint.isin(caf9)]
    dt9 = s9["t_density"][[*keys9,"area_ok","n_target","area_mm2","t_density_mm2"]].copy()
    obs9["value_um"] = pd.to_numeric(obs9.value_um,errors="raise")
    dt9["t_density_mm2"] = pd.to_numeric(dt9.t_density_mm2,errors="raise")
    valid9 = dt9.area_ok.eq(True) & np.isfinite(dt9.t_density_mm2)
    dt9["value_um"] = dt9.t_density_mm2.where(valid9)
    dt9["reason"] = np.where(valid9,"ok",np.where(dt9.area_ok.eq(True),"missing_density","ineligible_area"))
    dt9["endpoint"] = "density"
    obs9 = pd.concat([obs9,dt9.drop(columns="area_ok")],ignore_index=True)
    if obs9.duplicated(["tech_std","endpoint","patient_id","band_id"]).any():
        raise ValueError("同一平台、结局、患者和距离带出现多条记录，请核对 9.4")
    band_info9 = bands9[["band_id","band","lo_um","hi_um","mid_um"]]
    obs9 = obs9.merge(band_info9,on="band_id",how="left",validate="many_to_one")
    obs9["value_um"] = obs9.value_um.where(obs9.reason.eq("ok") & np.isfinite(obs9.value_um))
    grouped9 = obs9.groupby(["tech_std","endpoint","group","band_id"],observed=True).value_um
    obs9["estimate_um"] = grouped9.transform("median")
    obs9["n"] = grouped9.transform("count")
    obs9["lower"] = grouped9.transform("quantile",q=.25).where(obs9.n.ge(2))
    obs9["upper"] = grouped9.transform("quantile",q=.75).where(obs9.n.ge(2))
    obs9["model"],obs9["outside_range"] = "observed",False
    # 旧存档可能没有任何模型预测。仍可画 A、E 和 F，不拿原始中位数代替模型曲线。
    model9 = s9["predictions"].rename(columns={"ci_low_um":"lower","ci_high_um":"upper"}).copy()
    if not model9.empty:
        fit_keys9 = ["tech_std","endpoint","model"]
        if model9.duplicated([*fit_keys9,"group","band_id"]).any():
            raise ValueError("模型预测出现重复组别和距离带，请核对 9.7")
        test9 = s9["tests"]
        shape9 = test9.loc[test9.test.eq("interaction"),[*fit_keys9,"p","q","status","family","family_n"]]
        support9 = s9["model_qc"][[*fit_keys9,"ref_density_mm2","n_patients","status"]].rename(columns={"status":"fit_status"})
        model9 = model9.drop(columns=["band","mid_um","lo_um","hi_um"],errors="ignore")
        model9 = model9.merge(band_info9,on="band_id",how="left",validate="many_to_one")
        model9 = model9.merge(shape9,on=fit_keys9,how="left",validate="many_to_one")
        model9 = model9.merge(support9,on=fit_keys9,how="left",validate="many_to_one")
        model9 = model9.loc[model9.fit_status.eq("ok")].copy()
        model9.loc[model9.model.eq("raw"),"ref_density_mm2"] = np.nan
        model9["outside_range"] = model9.model.eq("adjusted") & model9.outside_range.eq(True)
        for key9 in ("estimate_um","lower","upper","p","q"):
            model9[key9] = pd.to_numeric(model9[key9],errors="coerce")
            model9[key9] = model9[key9].where(np.isfinite(model9[key9]))
    for data9 in (obs9,model9):
        if len(data9) and (data9.mid_um.isna().any() or (~data9.group.isin(groups9)).any()):
            raise ValueError("存在未登记的距离带或分组，请核对 9.9 所读存档")


# %% 9.11  A–E 独立单图与双图拼版｜保留真实带中点，缺带断线，空心点标记外推
if MAKE_PLOTS_9 and any(p in PAGES9 for p in "ABCDE"):
    with mpl.rc_context(rc9):
        for tech in techs9:
            for page in (p for p in PAGES9 if p in spec9):
                panels = []
                for ep,method in spec9[page]:
                    frame = obs9 if method=="observed" else model9
                    if not frame.empty:
                        v = frame.loc[frame.tech_std.eq(tech) & frame.endpoint.eq(ep) & frame.model.eq(method)]
                        if v.estimate_um.notna().any():
                            panels.append((ep,method,v))
                            continue
                    if method=="observed":
                        print(tech,page,ep,"无有效患者观测，跳过该面板")
                    else:
                        tab = s9["model_qc"]
                        why = tab.loc[tab.tech_std.eq(tech) & tab.endpoint.eq(ep) & tab.model.eq(method),"status"]
                        print(tech,page,ep,method,"无可用预测，跳过该面板。model_qc",why.tolist())
                if not panels:
                    continue
                # B、C 在同一平台共用全部均值和 CI 的范围。D 对称于 0。A、E 包含所有患者点。
                if page in ("A","E"):
                    bound = np.concatenate([v.value_um.dropna().to_numpy(float) for _,_,v in panels])
                else:
                    scale = model9.loc[model9.tech_std.eq(tech) & model9.endpoint.eq("paired").eq(page=="D")]
                    bound = scale[["estimate_um","lower","upper"]].to_numpy(float,na_value=np.nan).ravel()
                bound = bound[np.isfinite(bound)]
                if not len(bound):
                    print(tech,page,"缺少有限观测，跳过")
                    continue
                top = max(1.,float(np.max(np.abs(bound)))*1.08)
                low = -top if page=="D" else min(0.,float(bound.min())*1.08)
                if page in ("B","C"):
                    pad = max(1.,float(np.ptp(bound))*.12)
                    low = max(0.,float(bound.min())-pad) if bound.min()>=0 else float(bound.min())-pad
                    top = float(bound.max())+pad
                layouts = [[one] for one in panels]+([panels] if len(panels)>1 else [])
                for layout in layouts:
                    both = len(layout)>1
                    pw,height = (90 if both else 88),78   # mm。边距微调见下方 left、bottom、aw、ah
                    width = pw*len(layout)
                    fig = plt.figure(figsize=(width/25.4,height/25.4),layout="none")
                    sources,counts,inference = [],[],[]
                    raster = page in ("A","E") and sum(v.value_um.notna().sum() for _,_,v in layout)>5000
                    for i,(ep,method,v) in enumerate(layout):
                        start = i*pw
                        left,bottom,aw,ah = start+15,25,pw-18,40
                        ax = fig.add_axes([left/width,bottom/height,aw/width,ah/height])
                        ax.set(xlim=(lo9,hi9),ylim=(low,top))
                        ax.yaxis.set_major_locator(MaxNLocator(nbins=5,min_n_ticks=2))
                        ax.tick_params(pad=1.6)
                        ticks = np.unique(np.r_[xx9,0.])
                        # 留足相邻两格实际标签宽度，尽量标出带中点和边界 0。
                        step_mm = np.diff(ticks)*aw/(hi9-lo9)
                        tick_mm = np.array([1.36*len(f"{x:g}") for x in ticks])
                        exact = len(ticks)<=10 and np.all(step_mm>=(tick_mm[:-1]+tick_mm[1:])/2+.5)
                        if exact:
                            ax.set_xticks(ticks)
                        else:
                            ax.xaxis.set_major_locator(MaxNLocator(nbins=6))
                        ax.axvline(0,lw=.35,color="#686868",ls=(0,(3,2)))
                        if page=="D":
                            ax.axhline(0,lw=.35,color="#686868")
                        ax.set_xlabel("Signed distance to nest boundary (µm)",labelpad=2)
                        ylabel = {"D":"Paired distance difference (µm)","E":f"{T_LABEL9} cells per mm²"}.get(
                            page,f"Nearest {T_LABEL9} cell distance (µm)")
                        ax.set_ylabel(ylabel,labelpad=2)
                        # 顶部第一行写平台、搜索范围，第二行写估计量，模型图第三行仅写交互检验。
                        if both:
                            fig.text((start+1)/width,1-1.2/height,"AB"[i],va="top",weight="bold",fontsize=8.5)
                        fig.text(left/width,1-1.2/height,titles9[ep],va="top",weight="bold",fontsize=7.5)
                        tag = techname9[tech]+("" if page=="E" else "   ·   "+scope9)
                        fig.text((left+aw)/width,1-1.4/height,tag,ha="right",va="top",fontsize=6.25)
                        if method=="observed":
                            note = "Median and IQR   ·   One dot per patient per band"
                            fig.text(left/width,1-6.1/height,note,fontsize=6.3,va="top",color="#434343")
                        else:
                            p0,q0 = v.iloc[0][["p","q"]]
                            note = "Group × band   "
                            note += f"P = {p0:.3g}" if pd.notna(p0) else "Interaction not estimable"
                            if pd.notna(q0):
                                note += f"   q = {q0:.3g}"
                            caption = "Density-adjusted mean" if method=="adjusted" else "Unadjusted mean"
                            fig.text(left/width,1-5.1/height,caption+"   ·   95% CI",fontsize=6.3,va="top",color="#434343")
                            fig.text(left/width,1-8.5/height,note,fontsize=6.3,va="top",color="#434343")
                            if v.outside_range.any():
                                fig.text((left+aw)/width,1-5.1/height,"Open marks indicate extrapolation",
                                         fontsize=6.15,va="top",ha="right")
                            inference.append(dict(endpoint=ep,model=method,n_patients=int(v.n_patients.iloc[0]),
                                p=float(p0) if pd.notna(p0) else None,q=float(q0) if pd.notna(q0) else None,
                                n_extrapolated=int(v.outside_range.sum())))
                        v = v.copy()
                        v["panel"],v["display_x_um"] = "AB"[i],v.mid_um.astype(float)
                        v["plotted"] = v.value_um.notna() if method=="observed" else v.estimate_um.notna()
                        # 密集分带或较长组名时，改用来源表和 QC 报告中的逐带 n，避免挤在一起。
                        x_mm = left+aw*(xx9-lo9)/(hi9-lo9)
                        available_mm = x_mm[0]-start-6.6
                        names_fit = max(len(str(g)) for g in groups9)*1.28+5.8 <= available_mm
                        show_n = names_fit and len(xx9)<=10 and (len(xx9)==1 or np.diff(x_mm).min()>=5.5)
                        for j,group in enumerate(groups9):
                            col,sym = col9[group],symbols9[group]
                            s = v.loc[v.group.eq(group)]
                            arr = s.drop_duplicates("band_id").set_index("band_id").reindex(bands9.band_id)
                            mu,ll,hh,n = (arr[k].to_numpy(float,na_value=np.nan) for k in ["estimate_um","lower","upper","n"])
                            if method=="observed":
                                # 仅为患者点轻微错位，不移动估计量。组内没有患者时计为 0。
                                n = np.nan_to_num(n,nan=0.)
                                shift = (j-1)*min(1.9,float(np.min(bands9.hi_um-bands9.lo_um))*.12)
                                valid = s.loc[s.plotted]
                                v.loc[valid.index,"display_x_um"] = valid.mid_um+shift
                                ax.scatter(valid.mid_um+shift,valid.value_um,s=3.2,color=col,marker=sym,
                                           alpha=.35,lw=0,rasterized=bool(raster),zorder=1,clip_on=False)
                            finite = np.isfinite(mu) & np.isfinite(ll) & np.isfinite(hh)
                            ax.fill_between(xx9,ll,hh,where=finite,color=col,alpha=.12,lw=0)
                            # 孤立距离带无法铺出阴影，改画竖线保留可用区间。缺失带不插值。
                            isolated = finite & ~np.r_[False,finite[:-1]] & ~np.r_[finite[1:],False]
                            if isolated.any():
                                ax.vlines(xx9[isolated],ll[isolated],hh[isolated],color=col,lw=.55)
                            # n=1 的观测只显示实际点，避免把单人数据连入组趋势。
                            if method == "observed":
                                mu = np.where(n >= 2, mu, np.nan)
                            ax.plot(xx9,mu,c=col,marker=sym,lw=.85,ms=3.4,mec="#333333",mew=.23,zorder=3,clip_on=False)
                            flag = arr.outside_range.eq(True).fillna(False).to_numpy(bool) & np.isfinite(mu)
                            if flag.any():
                                ax.plot(xx9[flag],mu[flag],ls="none",marker=sym,ms=3.6,mfc="white",mec=col,mew=.8,zorder=4)
                            yy = (bottom-13-j*3.8)/height
                            fig.add_artist(Line2D([(start+1.4)/width,(start+5.6)/width],[yy,yy],c=col,
                                                  lw=.85,transform=fig.transFigure))
                            fig.add_artist(Line2D([(start+3.5)/width],[yy],marker=sym,c=col,mec="#333333",
                                                  ms=3.1,mew=.22,transform=fig.transFigure))
                            nlabel = group+(", n" if show_n else "   (n by band in Source Data)")
                            fig.text((start+6.6)/width,yy,nlabel,fontsize=6.2,va="center")
                            if show_n:
                                for x,nt in zip(x_mm,n):
                                    text9 = str(int(nt)) if np.isfinite(nt) else "–"
                                    fig.text(x/width,yy,text9,fontsize=6.2,ha="center",va="center")
                            counts.append(dict(endpoint=ep,model=method,group=group,
                                n=[int(a) if np.isfinite(a) else None for a in n]))
                        v.loc[~v.plotted,"display_x_um"] = np.nan
                        v["curve_shown"] = v["estimate_um"].notna() & (v["n"].ge(2) | (method != "observed"))
                        v["unit"] = "cells/mm2" if ep=="density" else "um"
                        if ep=="density":
                            v = v.rename(columns={"estimate_um":"median_cells_mm2","value_um":"observed_cells_mm2"})
                        elif method=="observed":
                            v = v.drop(columns=["n_target","area_mm2","t_density_mm2"])
                        sources.append(v)
                    suffix = "both" if both else (method if ep=="paired" else ep)
                    stem = f"Fig9{page}_{tech}_{names9[page]}"+("" if ep=="density" else "_"+suffix)
                    src = pd.concat(sources,ignore_index=True)
                    details = dict(platform=tech,n_by_band=counts,x_um=xx9.tolist(),y_limits=[low,top],n_clipped=0,
                        rasterized_points=bool(raster),n_plotted=int(src.plotted.sum()),n_missing=int((~src.plotted).sum()),
                        interval="IQR if at least two patients" if method=="observed" else "Pointwise 95% CI",
                        analysis="Descriptive only" if method=="observed" else
                            "OLS, patient-clustered CR1, Wald F interaction. BH by model and test across platforms and endpoints.",
                        model_tests=inference,open_markers="Adjusted estimate at a covariate value beyond the observed range." if inference else None)
                    save_caf_figure9(fig,stem,src,details,both or len(panels)==1)


# %% 9.12  F 跨界配对变化｜每个点为同一患者紧邻边界两带的外侧减内侧，不引用整条曲线的检验
if MAKE_PLOTS_9 and "F" in PAGES9:
    edge_plot9 = s9["boundary_changes"].copy()
    if edge_plot9.duplicated(["tech_std","endpoint","patient_id"]).any():
        raise ValueError("跨界差值表存在重复患者，请回到 9.4 核对")
    with mpl.rc_context(rc9):
        for tech in techs9:
            local = edge_plot9.loc[edge_plot9.tech_std.eq(tech) & edge_plot9.endpoint.isin(caf9)].copy()
            local["plotted"] = np.isfinite(local[["value_um_inside","value_um_outside","delta_um"]].to_numpy(
                dtype=float,na_value=np.nan)).all(axis=1)
            if not np.allclose(local.delta_um,local.value_um_outside-local.value_um_inside,equal_nan=True):
                raise ValueError("跨界差值与两侧原始观测不一致，请核对 9.4")
            endpoints = [e for e in caf9 if local.loc[local.endpoint.eq(e),"plotted"].any()]
            if not endpoints:
                print(tech,"没有患者在紧邻边界的两带同时有可用观测，跳过图 F")
                continue
            limit = max(1.,float(local.loc[local.plotted,"delta_um"].abs().max())*1.09)
            layouts = [[ep] for ep in endpoints]+([endpoints] if len(endpoints)==2 else [])
            for layout in layouts:
                both = len(layout)==2
                pw,height = (90 if both else 88),63
                width = pw*len(layout)
                fig = plt.figure(figsize=(width/25.4,height/25.4),layout="none")
                sources,counts = [],[]
                raster = int((local.plotted & local.endpoint.isin(layout)).sum())>5000
                for i,ep in enumerate(layout):
                    left = i*pw+15
                    ax = fig.add_axes([left/width,11/height,(pw-18)/width,39/height])
                    ax.set(xlim=(.5,len(groups9)+.5),ylim=(-limit,limit))
                    ax.axhline(0,ls=(0,(3,2)),lw=.35,c="#686868")
                    ax.yaxis.set_major_locator(MaxNLocator(nbins=5,symmetric=True))
                    ax.set_ylabel("Outside − inside distance (µm)",labelpad=2)
                    if both:
                        fig.text((i*pw+1)/width,1-1.2/height,"AB"[i],fontsize=8.5,weight="bold",va="top")
                    fig.text(left/width,1-1.2/height,titles9[ep],fontsize=7.5,weight="bold",va="top")
                    fig.text((i*pw+pw-3)/width,1-1.5/height,techname9[tech]+"   ·   Paired patients",
                             fontsize=6.3,va="top",ha="right")
                    v = local.loc[local.endpoint.eq(ep)].sort_values(["group","patient_id"]).copy()
                    v["panel"],v["dot_x"] = "AB"[i],np.nan
                    note = f"{v.band_outside.iloc[0]} − {v.band_inside.iloc[0]} µm   ·   {scope9}"
                    fig.text(left/width,1-6/height,note.replace("-","−"),va="top",fontsize=6.4,color="#444444")
                    labels = []
                    for j,g in enumerate(groups9,1):
                        vals = v.loc[v.group.eq(g) & v.plotted,"delta_um"]
                        n = len(vals)
                        labels.append(_wrap9(g,16)+f"\nn = {n}")
                        counts.append(dict(endpoint=ep,group=g,n=n,n_missing=int(v.group.eq(g).sum())-n))
                        if not n:
                            continue
                        c = col9[g]
                        # 与原稿一致。1–4 人仅画患者点与中位线，达到 5 人才显示箱体。
                        jitter = np.random.default_rng(SEED_PLOT9+j).uniform(-.17,.17,n) if n>1 else np.zeros(1)
                        x = j+jitter
                        v.loc[vals.index,"dot_x"] = x
                        if n>=5:
                            line = dict(color="#383838",linewidth=.5)
                            ax.boxplot(vals,positions=[j],widths=.48,whis=1.5,patch_artist=True,
                                showfliers=False,manage_ticks=False,boxprops=dict(facecolor=mpl.colors.to_rgba(c,.1),
                                edgecolor="#383838",linewidth=.5),whiskerprops=line,capprops=line,
                                medianprops=dict(color="black",linewidth=.8))
                        else:
                            ax.plot([j-.19,j+.19],[vals.median()]*2,c="black",lw=.65)
                        ax.scatter(x,vals,s=7,color=c,marker=symbols9[g],alpha=.78,edgecolor="#303030",
                                   linewidth=.22,rasterized=raster,zorder=3)
                    ax.set_xticks(range(1,len(groups9)+1),labels)
                    sources.append(v)
                stem = f"Fig9F_{tech}_boundary_"+("both" if both else layout[0])
                details = dict(platform=tech,n_paired=counts,y_limits=[-limit,limit],n_clipped=0,
                    seed=int(SEED_PLOT9),rasterized_points=raster,analysis="Paired adjacent bands. Descriptive only.",
                    interval="Median. IQR and whiskers at 1.5 IQR for n >= 5. All complete pairs shown.")
                save_caf_figure9(fig,stem,pd.concat(sources,ignore_index=True),details,both or len(endpoints)==1)


# %% 9.13  快速查表｜只需先运行 9.0。不会读取表达矩阵或改写 H5AD
table_names9 = [VIEW_TABLES9] if isinstance(VIEW_TABLES9, str) else list(VIEW_TABLES9)
view9, params9, _, _ = _view9(table_names9)
print("检索范围", params9["search"], "方向", params9["direction_ids"], "T 目标", params9["target_members"])
print("临床分组", params9["groups"], "模拟", params9["simulated"])
print("门槛", {k:params9[k] for k in ("min_valid","min_area_mm2","min_n","min_total","min_bridge")})
print("表名和行数", params9.get("rows", "原版存档，未记录行数"))
for name9 in table_names9:
    tab9 = view9[name9]
    if not isinstance(tab9, pd.DataFrame):
        raise TypeError(f"{name9} 不是统计表，请检查 VIEW_TABLES9")
    print(name9, "总行数", len(tab9))
    if name9 == "tests":
        print("主检验（全部平台和结局）")
        print(tab9.loc[tab9.family.eq("adjusted_interaction")].to_string(index=False))
    print(tab9.head(VIEW_ROWS_9).to_string(index=False))
