# %% 7B.0  到上皮参考细胞的距离｜输入、输出、参数、分析内容与出图清单
# ────────────────────────────────────────────────────────────────────────────
# 完整流程   建议 6B → 7A → 7B → 7C。计算与保存运行 7B.0–7B.5。只查历史表运行 7B.0 和 7B.6。
# 可选扩展   7B.7 保留 calculate_distance_to_types 自定义调用。只定义函数。筛选上皮始终复用 5A。
#            仅显式要求对其他类型 DBSCAN 时需 scikit-learn。其参数保留上传稿默认值，详见 7B.7。
# 独立计算   可直接接完整 6B。跳过 7A 时不生成细胞类型间的方向矩阵，第八、九部分前需另跑 7A。
# 重算       修改本段后从 7B.0 重新运行。不要先对 adata_sp 切片。只改统计或图形时，直接去 7C。
# 依赖       使用 6B 的 Python 环境，需 anndata、h5py、numpy、pandas、scipy、matplotlib。
from pathlib import Path

# ① 输入。OUT 为分析项目根目录。重启内核后在项目目录运行，或把 OUT 改为绝对路径。
OUT = Path(globals().get("OUT", ".")).expanduser()
MAIN_H5AD = OUT / "adata_sp.h5ad"
INPUT_H5AD = None              # 自动优先用内存 adata_sp，其次 MAIN_H5AD。可指定 6B 或 7A 以后任一完整存档

# ② 输出。每轮新建 epithelial_<编号>/，含 tumor_spatial_epithelial.h5ad、manifest.json 和下列文件。
OUT_M7 = OUT / "06_Directed_NN"
UPDATE_MAIN_7B = True          # 校验本轮历史文件后替换根目录 adata_sp.h5ad。False 仅存历史并更新内存
EXPORT_CELLS_7B = True         # 01_cell_distance_all_cells.csv.gz。大项目可关，H5AD 始终保留全部细胞
# 原稿 3 张 QC 表仍为 qc_epithelial_k1_raw.csv、qc_epithelial_k3_raw.csv、qc_epithelial_k3_dbscan.csv。
# 另存 partition_qc.csv。latest_7B.txt 指向最近一轮目录。重算清除对象内过期的 7C 结果，保留历史。

# ③ 参数。默认以 5A 记录的注释列及标签定义上皮。切换列时，仅接受与 5A 有效组织内身份一致的定义。
EPITHELIAL_KEY_7B = None       # 例 "celltype" 或 "leiden2_l1"。None 沿用 5A 的 epithelial_key
EPITHELIAL_TYPE_7B = None      # 例 "Epithelial"。去标签首尾空格，忽略大小写。None 沿用 5A 的 epithelial_type
BATCH_SIZE_7B = 100000         # 正整数。每批查询的最大中心数，只影响内存
SIMULATED7B = False            # 上游已标记的模拟数据会自动继承。color_maping 原样沿用项目色表
# 如要更换上皮身份或更新 DBSCAN，先回 5A，并按需设 REFERENCE_MASK_COL = None 后重跑 5A–6B。
# 5A 的 auto 会优先读取已有兼容掩膜。本节绝不按原稿旧参数重新聚类。

# ④ 只读查表。VIEW_H5AD_7B 不改变计算输入。
VIEW_H5AD_7B = None            # 可指定历史 H5AD。None 优先用 latest_7B.txt，未找到时读 MAIN_H5AD
VIEW_TABLES7B = ("partition_qc", "qc_epithelial_k3_dbscan")
VIEW_ROWS_7B = 6

# ── 分析内容及保存位置 ─────────────────────────────────────────────────────
# 7B.1–2   核对 4B–6B 版本、分区、质心、组织及 5A 逐细胞参考身份。保留原 cellanno_l2 等列。
# 7B.3     每个 sa_partition 独立检索。中心为有效组织内全部细胞，含未注释、未判定及无边界距离者。
#          参考取同分区有效组织内全部上皮或 5A 的 sa_tumor_reference。没有 Niche 或边界带限制。
#          计算 spatial_um 质心欧氏距离，排除同一 ID，保留不同 ID 同位置的 0。少于 k 个邻居记 NaN。
#          k=3 为前三个距离的算术均值。这里测量到细胞的非负距离，有符号边界距离仍由 6A 提供。
# 7B.4     按分区核对覆盖率、缺失及零距离。可比时交叉核对 7A 到同一批上皮的 k=1、3。
# 7B.5     保存四张表及兼容字段，保留已有 7A 和不依赖本节的 8、9 结果。7B.6 独立查表。
# obs      前两列到全部上皮，第三列到 5A 参考。dbscan 为原稿兼容名，实际来源以 reference_source 为准。
DISTANCE_COLS_7B = ("distance_to_EPITHELIAL_um", "distance_to_EPITHELIAL_k3_mean_um",
                    "distance_to_EPITHELIAL_k3_mean_dbscan_um")
MASK_COL_7B = DISTANCE_COLS_7B[2] + "_reference_mask"  # 与 obs.sa_tumor_reference 一致的旧名布尔列
# uns      spatial_epithelial（各表、细胞 ID、版本及方法），原稿 distance_to_metadata、tumor_reference_masks。
# 出图清单 0 张。细胞分布、分层小提琴图和患者水平组间比较统一在 7C 中运行。
print("输入", INPUT_H5AD if INPUT_H5AD is not None else
      ("内存 adata_sp" if globals().get("adata_sp") is not None else MAIN_H5AD.resolve()))
print("历史目录", OUT_M7.resolve(), "同步主文件" if UPDATE_MAIN_7B else "保持主文件原样", MAIN_H5AD.resolve())
print("分析内容    同分区全部上皮 k=1、3 及 5A 参考 k=3，随后核对距离与覆盖率")
print("出图清单    0 张，统计和可视化见 7C")


# %% 7B.1  读取完整数据，核对上游版本，沿用 color_maping
from copy import copy as _copy7b
from hashlib import sha256
from importlib import metadata
from io import BytesIO
from tempfile import TemporaryDirectory
from uuid import uuid4
import gzip
import json
import platform
import shutil
import warnings
import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from matplotlib.colors import is_color_like, to_hex
try:
    from anndata.io import read_elem as _read7b
except ImportError:
    from anndata.experimental import read_elem as _read7b

input_path7b = None
if INPUT_H5AD is None and globals().get("adata_sp") is not None:
    source7b = adata_sp
else:
    input_path7b = MAIN_H5AD if INPUT_H5AD is None else Path(INPUT_H5AD).expanduser()
    if not input_path7b.is_file():
        raise FileNotFoundError(f"未找到 {input_path7b}，请在 7B.0 核对 OUT 和 INPUT_H5AD")
    source7b = ad.read_h5ad(input_path7b)
if source7b.is_view or source7b.isbacked:
    raise ValueError("请载入完整内存对象，勿传视图或 backed 对象")
obs7b, n7b = source7b.obs, source7b.n_obs
layers7b = {k: source7b.uns.get(k, {}) for k in ("spatial_grid", "spatial_segmentation",
             "spatial_regions", "spatial_signed_distance", "spatial_distance")}
grid7b, seg7b, region7b, signed7b, band7b = layers7b.values()
if [s.get("stage") for s in layers7b.values()] != ["4B", "5A", "5B", "6A", "6B"]:
    raise ValueError("7B 需要完整的 6B 对象，含 4B、5A、5B 及 6A")
versions7b = tuple(s["run_id"] for s in layers7b.values())
if (not all(s["grid_id"] == grid7b["grid_id"] for s in layers7b.values())
        or not all(s["segmentation_id"] == seg7b["run_id"] for s in (region7b, signed7b, band7b))
        or not (grid7b["run_id"] == region7b["niche_run_id"] == band7b["niche_run_id"])
        or band7b["region_run_id"] != region7b["run_id"] or band7b["signed_run_id"] != signed7b["run_id"]):
    raise ValueError("网格、分割、Niche、边界距离或分带版本冲突，请检查 6B 输入")
cfg4_7b, cfg5a_7b, cfg6_7b = [json.loads(s["manifest_json"]) for s in (grid7b, seg7b, band7b)]
nn7b = source7b.uns.get("spatial_nn")
ids7b = obs7b.index.to_numpy(dtype=object, copy=True)
if nn7b is not None and (nn7b.get("stage") not in ("7A", "7")
        or nn7b.get("distance_run_id") != band7b["run_id"] or nn7b.get("grid_id") != grid7b["grid_id"]
        or nn7b.get("region_run_id") != region7b["run_id"] or not np.array_equal(nn7b.get("cell_ids"), ids7b)):
    raise ValueError("已有 7A 与当前 6B 或行序不符。请先更新 7A，或直接从 6B 原存档运行 7B")
cfg7a_7b = {} if nn7b is None else json.loads(nn7b["manifest_json"])
sim7b = bool(SIMULATED7B or source7b.uns.get("demo9", False) or cfg6_7b.get("simulated") or cfg7a_7b.get("simulated"))
if not globals().get("color_maping"):
    color_maping = (cfg7a_7b.get("color_maping") or cfg6_7b.get("color_maping") or source7b.uns.get("color_maping")
                    or json.loads(region7b["manifest_json"]).get("color_maping") or cfg4_7b.get("color_maping") or {})
if not isinstance(color_maping, dict):
    raise TypeError("color_maping 应为项目颜色字典")
palette7b = {str(k): (v if isinstance(v, str) else to_hex(v, keep_alpha=True))
             for k, v in color_maping.items() if is_color_like(v)}
print("细胞数", n7b, "5A 版本", seg7b["run_id"], "6B 版本", band7b["run_id"])
print("保留已有 7A 结果" if nn7b is not None else "输入仅含 6B。第八、九部分前请补跑 7A。")


# %% 7B.2  逐分区验证 5A 上皮及参考身份，核对精确质心与共享像素位置
if isinstance(BATCH_SIZE_7B, bool) or not isinstance(BATCH_SIZE_7B, (int, np.integer)) or BATCH_SIZE_7B < 1:
    raise ValueError("BATCH_SIZE_7B 应为正整数")
settings7b = (EPITHELIAL_KEY_7B, EPITHELIAL_TYPE_7B, BATCH_SIZE_7B, tuple(DISTANCE_COLS_7B), MASK_COL_7B)
key5a_7b, type5a_7b = cfg5a_7b["epithelial_key"], cfg5a_7b["epithelial_type"]
key7b = key5a_7b if EPITHELIAL_KEY_7B is None else EPITHELIAL_KEY_7B
type7b = type5a_7b if EPITHELIAL_TYPE_7B is None else EPITHELIAL_TYPE_7B
ref_src7b, ref_col7b = cfg5a_7b["reference_source"], cfg5a_7b["reference_column"]
dbscan7b = not ref_col7b and ref_src7b == "DBSCAN"
if (cfg5a_7b["run_id"] != seg7b["run_id"] or cfg5a_7b["grid_id"] != grid7b["grid_id"]
        or not (dbscan7b or (ref_col7b and ref_src7b == ref_col7b))):
    raise ValueError("5A 的来源记录与分割版本或参考列不符")
if key7b not in obs7b or key5a_7b not in obs7b or not isinstance(type7b, str) or not type7b.strip():
    raise ValueError("请核对 5A 及 7B.0 的上皮注释列和标签")
if (not n7b or obs7b.index.hasnans or not obs7b.index.is_unique or not obs7b.columns.is_unique
        or obs7b.sa_partition.isna().any()
        or any(not pd.api.types.is_bool_dtype(obs7b[k]) or obs7b[k].isna().any()
               for k in ("sa_in_tissue", "sa_tumor_reference"))
        or any(not pd.api.types.is_integer_dtype(obs7b[k]) or obs7b[k].isna().any() for k in ("sa_ix", "sa_iy"))):
    raise ValueError("请检查细胞 ID、列名、分区、像素索引、有效组织及 5A 参考布尔列")
xy7b = np.array(source7b.obsm["spatial_um"], dtype=np.float64, copy=True)
inside7b = obs7b.sa_in_tissue.to_numpy(dtype=bool, copy=True)
ref7b = obs7b.sa_tumor_reference.to_numpy(dtype=bool, copy=True)
epi5a_7b = obs7b[key5a_7b].astype("string").str.strip().str.upper().eq(
    type5a_7b.strip().upper()).fillna(False).to_numpy(dtype=bool)
epi7b = obs7b[key7b].astype("string").str.strip().str.upper().eq(
    type7b.strip().upper()).fillna(False).to_numpy(dtype=bool)
raw7b = inside7b & epi7b
if (not np.array_equal(raw7b, inside7b & epi5a_7b) or np.any(ref7b & ~raw7b)
        or int(ref7b.sum()) != cfg5a_7b["n_reference"] or int(inside7b.sum()) != cfg5a_7b["n_in_tissue"]):
    raise ValueError("上皮定义或参考集合与 5A 不兼容。请恢复原定义，或从 5A 更新上游")
# 只读检查归档的 5A 参考身份。不会要求每个参考都落在癌巢像素，也不按 6B 范围或某个 Niche 截断查询。
part_fields7b = ["partition_id", "spatial_group", "partition", "core_uid", "tech_std", "tma_id", "core_id",
                 "sample_std", "patient_id", "group", "n_input", "n_cells", "n_outside", "tissue_mm2", "distance_status"]
part7b = band7b["partition_qc"][part_fields7b].reset_index(drop=True).copy()
qc5a_7b = seg7b["partition_qc"][["partition_id", "core_uid", "n_epi_raw", "n_epi_kept", "n_epi_excluded",
                                 "n_dbscan_clusters", "reference_source", "status"]].rename(columns={"status":"segmentation_status"})
part7b = part7b.merge(qc5a_7b, on=["partition_id", "core_uid"], validate="one_to_one", how="inner")
part_rows7b = obs7b.groupby("sa_partition", sort=False, observed=True).indices
if (xy7b.shape != (n7b, 2) or not np.isfinite(xy7b).all() or not part7b.partition_id.is_unique
        or not len(part7b) == len(qc5a_7b) == len(band7b["partition_qc"]) or n7b != part7b.n_input.sum()
        or set(part_rows7b) != set(part7b.partition_id)
        or any(set(part_rows7b) != set(s["maps_npz"]) for s in (grid7b, seg7b, band7b))):
    raise ValueError("分区、坐标或细胞总数异常，请使用 6B 的完整未切片对象")
parts_idx7b = pd.Index(part7b.partition_id).get_indexer(obs7b.sa_partition)
for col, field in [("sa_core_uid","core_uid"), ("sample_std","sample_std"), ("tech_std","tech_std"),
                   ("spatial_group","spatial_group"), ("spatial_partition","partition"),
                   ("patient_id","patient_id"), ("class","group")]:
    if col not in obs7b and col in ("patient_id", "class"):
        continue
    observed7b = obs7b[col].astype("string").str.strip().fillna("")
    mismatch7b = observed7b.ne(part7b[field].astype("string").fillna("").to_numpy()[parts_idx7b])
    if col in ("patient_id","class"):
        mismatch7b &= observed7b.ne("")
    if mismatch7b.any():
        raise ValueError(f"{col} 与 6B 的分区记录冲突，请先核实上游")
# 原稿 QC 的 tech、orig.ident 优先保留原值。新版对象缺列时由标准平台及样本名补足，仅写输出表。
for col, field in [("tech", "tech_std"), ("orig.ident", "sample_std")]:
    if col in obs7b:
        labels7b = obs7b[col].astype("string").str.strip().replace("", pd.NA).groupby(obs7b.sa_partition, observed=True)
        if (labels7b.nunique() > 1).any():
            raise ValueError(f"同一 sa_partition 对应多个 {col}，请核查空间分区，避免跨样本检索")
        part7b[col] = labels7b.first().reindex(part7b.partition_id).to_numpy()
    else:
        part7b[col] = part7b[field]

cn_names7b = list(grid7b["niche_labels"])
cn7b = pd.Categorical(obs7b.NICHES, categories=cn_names7b[:-1]).codes.astype(np.int32)
ct7b = pd.Categorical(obs7b.celltype, categories=cfg4_7b["celltype_labels"]).codes.astype(np.int64)
if ((cn7b < 0) & obs7b.NICHES.notna().to_numpy()).any() or (ct7b < 0).any():
    raise ValueError("4B 主注释或 Niche 有变化，请先更新上游")
cn7b[cn7b < 0] = len(cn_names7b)-1
niche7b = pd.Categorical(obs7b.sa_niche, categories=cn_names7b).codes
comp7b = pd.Categorical(obs7b.sa_compartment, categories=cfg5a_7b["compartment_labels"][1:]).codes + 1
bands7b = pd.Categorical(obs7b.tumor_boundary_band, categories=cfg6_7b["band_labels"]).codes
ix7b, iy7b = (obs7b[k].to_numpy(dtype=np.int64) for k in ("sa_ix", "sa_iy"))
for row in part7b.itertuples(index=False):
    pid = row.partition_id
    ids = part_rows7b[pid]
    ix, iy = ix7b[ids], iy7b[ids]
    ordered = ids[np.argsort(ids7b[ids].astype(str), kind="stable")]
    digest = sha256("\0".join(ids7b[ordered].astype(str)).encode("utf-8"))
    digest.update(np.ascontiguousarray(xy7b[ordered], dtype="<f8").tobytes())
    labels_hash = sha256(np.ascontiguousarray(cn7b[ordered], dtype="<i4").tobytes())
    labels_hash.update(np.ascontiguousarray(ct7b[ordered], dtype="<i8").tobytes())
    with np.load(BytesIO(grid7b["maps_npz"][pid].tobytes()), allow_pickle=False) as m4, \
         np.load(BytesIO(seg7b["maps_npz"][pid].tobytes()), allow_pickle=False) as m5a, \
         np.load(BytesIO(band7b["maps_npz"][pid].tobytes()), allow_pickle=False) as m6:
        origin = m4["origin_xy_um"]
        for m, layer in [(m4, grid7b), (m5a, seg7b), (m6, band7b)]:
            if (m["grid_id"].item() != grid7b["grid_id"] or m["run_id"].item() != layer["run_id"]
                    or m["partition_id"].item() != pid or m["core_uid"].item() != row.core_uid
                    or m["grid_um"].item() != grid7b["grid_um"] or not np.array_equal(m["origin_xy_um"], origin)):
                raise ValueError(f"{pid} 分区、网格、芯号或版本不一致")
        if (not digest.hexdigest() == m4["xy_id_sha256"].item() == m5a["xy_id_sha256"].item()
                or labels_hash.hexdigest() != m4["labels_sha256"].item()
                or not np.array_equal(m5a["epithelial_sorted"], epi5a_7b[ordered])
                or not np.array_equal(m5a["reference_sorted"], ref7b[ordered])
                or row.reference_source != ref_src7b or len(ids) != row.n_input or inside7b[ids].sum() != row.n_cells
                or raw7b[ids].sum() != row.n_epi_raw or ref7b[ids].sum() != row.n_epi_kept):
            raise ValueError(f"{pid} 质心、ID、主注释、上皮或 5A 参考身份已变化")
        tissue = m4["tissue"]
        if (not np.array_equal(np.floor((xy7b[ids]-origin)/grid7b["grid_um"]), np.column_stack([ix, iy]))
                or np.any((ix < 0) | (iy < 0) | (ix >= tissue.shape[1]) | (iy >= tissue.shape[0]))
                or not np.array_equal(tissue[iy, ix], inside7b[ids])
                or not np.array_equal(m4["cn"][iy, ix], niche7b[ids])
                or not np.array_equal(m5a["compartment"][iy, ix], comp7b[ids])
                or not np.array_equal(m5a["region_id"][iy, ix], obs7b.sa_region_id.iloc[ids].to_numpy())
                or not np.array_equal(m6["band_id"][iy, ix], bands7b[ids])
                or not np.array_equal(m6["signed_um"][iy, ix], obs7b.tumor_signed_boundary_um.iloc[ids].to_numpy(), equal_nan=True)):
            raise ValueError(f"{pid} 的落格、组织、区域、Niche 或边界距离带与上游不一致")
del tissue
checked_cols7b = list(dict.fromkeys(k for k in [key7b, key5a_7b, "celltype", "cellanno_l2", "sa_partition", "sa_core_uid",
    "sample_std", "tech_std", "orig.ident", "tech", "spatial_group", "spatial_partition", "patient_id", "class",
    "sa_ix", "sa_iy", "sa_in_tissue", "sa_tumor_reference", "NICHES", "sa_niche", "sa_region_id", "sa_region_uid",
    "sa_compartment", "tumor_signed_boundary_um", "tumor_boundary_band", MASK_COL_7B] if k in obs7b))
obs_hash7b = pd.util.hash_pandas_object(obs7b[checked_cols7b], index=True)
spatial_hash7b = sha256(np.ascontiguousarray(xy7b, dtype="<f8").tobytes())
spatial_hash7b.update(pd.util.hash_pandas_object(obs7b[["sa_partition", "sa_in_tissue", "sa_tumor_reference"]],
                     index=True).to_numpy(dtype="<u8").tobytes())
spatial_hash7b.update(epi7b.tobytes())
print("有效组织内中心", int(inside7b.sum()), "上皮定义", key7b, "=", type7b, "共", int(raw7b.sum()))
print("5A 参考来源", ref_src7b, "保留", int(ref7b.sum()), "个细胞。7B 不重新聚类。")
if not raw7b.any() or not ref7b.any():
    warnings.warn("全部上皮或 5A 参考为空，相关距离保留 NaN，请先确认 5A 的来源及标签。")


# %% 7B.3  两棵树分别检索全上皮与 5A 参考，前三个距离取均值
# 仅查询同一分区的质心。按唯一行号剔除自身，总是多取一位候选以供替补。
# 树在分区内重复使用。先以 float64 求均值，最后按原稿存为 float32，避免生成细胞数平方矩阵。
dist7b = np.full((n7b, 3), np.nan, dtype=np.float32)
for pid, ids in part_rows7b.items():
    centers = ids[inside7b[ids]]
    for chosen, j in ((raw7b, 1), (ref7b, 2)):
        targets = ids[chosen[ids]]
        if not len(targets) or (j == 2 and len(targets) < 3):
            continue
        tree = cKDTree(xy7b[targets])
        take = min(4, len(targets))
        for start in range(0, len(centers), BATCH_SIZE_7B):
            q = centers[start:start+BATCH_SIZE_7B]
            ds, position = tree.query(xy7b[q], k=take, eps=0, p=2, workers=1)
            ds, position = ds.reshape(len(q), take), position.reshape(len(q), take)
            ds[targets[position] == q[:, None]] = np.inf
            ds.sort(axis=1)
            if j == 1:
                valid1 = np.isfinite(ds[:, 0])
                dist7b[q[valid1], 0] = ds[valid1, 0]
            if take >= 3:
                valid3 = np.isfinite(ds[:, 2])
                dist7b[q[valid3], j] = ds[valid3, :3].mean(axis=1)
        del tree
if np.isinf(dist7b).any() or (dist7b < 0).any() or np.isfinite(dist7b[~inside7b]).any():
    raise ValueError("发现无限、负值或组织外距离，请核查坐标和组织掩膜")
print("有效中心数", dict(zip(DISTANCE_COLS_7B, np.isfinite(dist7b).sum(axis=0).tolist())))


# %% 7B.4  逐分区核对每个中心的邻居数与距离，生成原稿三张 QC 表
# 目标池只有三个参考时，池外的中心可得到 k=3，参考自身仅余两位，必须为 NaN。
# 5A 参考是全上皮的子集。在两者均有值时，必有全上皮 k=1 ≤ 全上皮 k=3 ≤ 筛选后 k=3。
if (np.any(dist7b[:, 0] > dist7b[:, 1]) or np.any(dist7b[:, 1] > dist7b[:, 2])
        or np.any(np.isfinite(dist7b[:, 1:]) & ~np.isfinite(dist7b[:, :2]))):
    raise ValueError("距离或缺失关系异常，请从 7B.2 重跑")
tables7b = {}
names7b = ("qc_epithelial_k1_raw", "qc_epithelial_k3_raw", "qc_epithelial_k3_dbscan")
for j, (name, k, selected) in enumerate(zip(names7b, (1, 3, 3), (raw7b, raw7b, ref7b))):
    records = []
    for row in part7b.itertuples(index=False):
        ids = part_rows7b[row.partition_id]
        q = ids[inside7b[ids]]
        n_ref = int(selected[q].sum())
        d = dist7b[q, j]
        valid = np.isfinite(d)
        if not np.array_equal(valid, (n_ref - selected[q].astype(np.int64)) >= k):
            raise ValueError(f"{row.partition_id} 的 {name} 有效距离数与邻居数不符")
        n_valid = int(valid.sum())
        status = ("no_query" if not len(q) else "ok" if n_valid == len(q)
                  else "partial" if n_valid else "too_few_reference")
        records.append(dict(reference_type=type7b.strip().upper(), dbscan_filter=(j == 2 and dbscan7b),
            k=k, n_reference_raw=row.n_epi_raw, n_reference_kept=n_ref, n_reference_excluded=row.n_epi_raw-n_ref,
            n_clusters_kept=row.n_dbscan_clusters if j == 2 and dbscan7b else np.nan,
            n_query=len(q), n_query_with_distance=n_valid, status=status, n_zero=int((d == 0).sum()),
            n_missing=len(q)-n_valid, pct_valid=100*n_valid/len(q) if len(q) else np.nan,
            median_um=float(np.median(d[valid])) if n_valid else np.nan, units="um", distance_col=DISTANCE_COLS_7B[j],
            reference_source=ref_src7b if j == 2 else "all_epithelial", use_5a_reference=(j == 2)))
    part_base = part7b[["tech","orig.ident","spatial_group","partition_id","core_uid","tech_std","sample_std",
                         "patient_id","group","n_input","n_outside"]]
    qc = pd.concat([part_base.reset_index(drop=True), pd.DataFrame(records)], axis=1)
    suffix = ("k1_raw", "k3_raw", "k3_5a")[j]
    part7b[f"n_valid_{suffix}"] = qc.n_query_with_distance
    part7b[f"n_zero_{suffix}"] = qc.n_zero
    tables7b[name] = qc
tables7b["partition_qc"] = part7b
qc_near, qc_raw, qc_db = (tables7b[k] for k in names7b)
# 核对 7A 时必须同时匹配完整目标身份及参与查询的中心。不同目标定义不作数值比较。
n_check7b = 0
checked_k7b = []
if nn7b is not None and raw7b.any():
    for j, label in enumerate(nn7b["target_types"]):
        target7b = obs7b.sa_nn_target.to_numpy(dtype=bool) & obs7b.sa_nn_type.eq(label).to_numpy(dtype=bool)
        if not np.array_equal(target7b, raw7b):
            continue
        common7b = obs7b.sa_nn_center.to_numpy(dtype=bool) & inside7b
        n_check7b = int(common7b.sum())
        for k, key, dcol in [(1, "nearest_um", 0), (3, "nearest_k3_mean_um", 1)]:
            if k not in nn7b.get("k_values", [1]):
                continue
            if not np.allclose(np.asarray(source7b.obsm[key])[common7b, j], dist7b[common7b, dcol],
                               rtol=1e-6, atol=1e-6, equal_nan=True):
                raise ValueError(f"7A 相同目标集合的 k={k} 与 7B 不符，请检查 7A")
            checked_k7b.append(k)
        break
print("与 7A 相同上皮目标交叉核对的中心数", n_check7b, "k", checked_k7b, "（0 表示无可比结果）")
print(part7b[["partition_id", "core_uid", "n_cells", "n_epi_raw", "n_epi_kept",
              "n_valid_k1_raw", "n_valid_k3_raw", "n_valid_k3_5a"]].to_string(index=False, max_rows=20))


# %% 7B.5  写入距离和原稿兼容列，保存历史，校验后更新主文件及内存
if ((input_path7b is None and globals().get("adata_sp") is not source7b)
        or not np.array_equal(source7b.obs_names.to_numpy(), ids7b)
        or not np.array_equal(source7b.obsm["spatial_um"], xy7b)
        or not obs_hash7b.equals(pd.util.hash_pandas_object(source7b.obs[checked_cols7b], index=True))
        or any(source7b.uns.get(k) is not layer for k, layer in layers7b.items())
        or versions7b != tuple(s["run_id"] for s in layers7b.values())
        or settings7b != (EPITHELIAL_KEY_7B, EPITHELIAL_TYPE_7B, BATCH_SIZE_7B, tuple(DISTANCE_COLS_7B), MASK_COL_7B)):
    raise ValueError("输入、行序、上游结果或参数在计算期间改变，请从 7B.0 重跑")
run_id7b = uuid4().hex
OUT_7B = OUT_M7 / f"epithelial_{run_id7b[:8]}"
if OUT_7B.exists():
    OUT_7B = OUT_M7 / f"epithelial_{run_id7b[:8]}_{uuid4().hex[:8]}"
NN_FILE_7B = OUT_7B / "tumor_spatial_epithelial.h5ad"
new_obs7b = source7b.obs.copy(deep=False)
for j, name in enumerate(DISTANCE_COLS_7B):
    new_obs7b[name] = dist7b[:, j]
# 若旧兼容列包含组织外或其他来源的参考，先留存差异。真实 5A 输入及旧元数据仍可回溯。
backup7b = ""
if MASK_COL_7B in obs7b and not obs7b[MASK_COL_7B].equals(obs7b.sa_tumor_reference):
    backup7b = f"{MASK_COL_7B}_before_7B_{run_id7b[:8]}"
    new_obs7b[backup7b] = obs7b[MASK_COL_7B].copy()
    print("原兼容列与 5A 不同，旧值备份为", backup7b)
new_obs7b[MASK_COL_7B] = ref7b
distance_hash7b = sha256(pd.util.hash_pandas_object(new_obs7b[list(DISTANCE_COLS_7B)],
                       index=True).to_numpy(dtype="<u8").tobytes()).hexdigest()
drop7b = ["spatial_epithelial", "spatial_distance_stats", MASK_COL_7B + "_colors"]
new_uns7b = {k: v for k, v in source7b.uns.items() if k not in drop7b}
metadata7b = dict(source7b.uns.get("distance_to_metadata", {}))
masks7b = dict(source7b.uns.get("tumor_reference_masks", {}))
if backup7b and MASK_COL_7B in masks7b:
    masks7b[backup7b] = masks7b[MASK_COL_7B]
for j, name in enumerate(DISTANCE_COLS_7B):
    metadata7b[name] = dict(reference_type=type7b.strip().upper(), k=(1,3,3)[j], units="um", self_excluded=True,
        dbscan_filter=(j == 2 and dbscan7b), celltype_key=key7b, reference_mask_col=MASK_COL_7B if j == 2 else "",
        reference_source=ref_src7b if j == 2 else "all_epithelial", use_5a_reference=(j == 2), run_id=run_id7b)
# 只在 5A 实际执行 DBSCAN 时填写聚类参数。外部参考没有可推断的簇数及半径。
record7b = dict(reference_source=ref_src7b, reference_column=ref_col7b, source_mask="sa_tumor_reference",
    segmentation_id=seg7b["run_id"], version=spatial_hash7b.hexdigest(), partition_id=part7b.partition_id.tolist(),
    counts=qc_db.n_clusters_kept.to_numpy(dtype=float))
if dbscan7b:
    record7b.update(eps_um=float(cfg5a_7b["dbscan_eps_um"]), min_samples=int(cfg5a_7b["dbscan_min_samples"]),
                    min_cluster=int(cfg5a_7b["min_cluster_cells"]), core_only=False)
masks7b[MASK_COL_7B] = record7b
new_uns7b.update(distance_to_metadata=metadata7b, tumor_reference_masks=masks7b)
if sim7b:
    new_uns7b["demo9"] = True
ep7b = dict(stage="7B", run_id=run_id7b, grid_id=grid7b["grid_id"], niche_run_id=grid7b["run_id"],
    segmentation_id=seg7b["run_id"], region_run_id=region7b["run_id"], signed_run_id=signed7b["run_id"],
    distance_run_id=band7b["run_id"], distance_cols=list(DISTANCE_COLS_7B), reference_mask_col=MASK_COL_7B,
    reference_source=ref_src7b, reference_column=ref_col7b, epithelial_key=key7b, epithelial_type=type7b)
manifest7b = dict(**ep7b, input_7b="memory" if input_path7b is None else str(input_path7b.resolve()),
    output_7b=str(OUT_7B.resolve()), archive_subdir=OUT_7B.name, update_main_7b=bool(UPDATE_MAIN_7B),
    export_cells_7b=bool(EXPORT_CELLS_7B), simulated=sim7b, color_maping=palette7b, tables_7b=list(tables7b),
    removed_uns_7b=[k for k in drop7b if k in source7b.uns], backup_mask=backup7b,
    epithelial_key_5a=key5a_7b, epithelial_type_5a=type5a_7b, source_mask="sa_tumor_reference",
    dbscan_in_5a=dbscan7b, dbscan_in_7b=False, dbscan_parameters_5a={k: record7b[k] for k in
    ("eps_um", "min_samples", "min_cluster", "core_only") if k in record7b},
    distance_sha256=distance_hash7b, spatial_sha256=spatial_hash7b.hexdigest(),
    n_obs=n7b, n_query=int(inside7b.sum()), n_reference_raw=int(raw7b.sum()), n_reference_kept=int(ref7b.sum()),
    n_valid=np.isfinite(dist7b).sum(axis=0).tolist(), n_zero=(dist7b == 0).sum(axis=0).tolist(),
    n_checked_7a=n_check7b, checked_k_7a=checked_k7b, batch_size=int(BATCH_SIZE_7B), units="um",
    partition="sa_partition", coordinate="spatial_um",
    scope="sa_in_tissue", method="Euclidean distance, no cap. All epithelial k=1 and mean k=3. 5A reference mean k=3.",
    missing="Exclude self by unique row. Keep coincident neighbors. Outside tissue or fewer than k targets gives NaN.",
    versions={"python": platform.python_version(), **{p: metadata.version(p) for p in
              ["anndata", "numpy", "pandas", "scipy", "matplotlib", "h5py"]}})
manifest_json7b = json.dumps(manifest7b, ensure_ascii=False, indent=2)
ep7b.update(cell_ids=ids7b, manifest_json=manifest_json7b, distance_sha256=distance_hash7b,
            spatial_sha256=spatial_hash7b.hexdigest())
for field, table in tables7b.items():
    frame = table.copy()
    frame.index = frame.index.astype(str)
    for col in frame.select_dtypes(include=["object", "string"]).columns:
        frame[col] = pd.Categorical(frame[col])
    ep7b[field] = frame
new_uns7b["spatial_epithelial"] = ep7b

# 先将历史目录整体写入临时位置，回读关键结果。主文件用同盘临时副本替换，避免未完成的写入覆盖原件。
OUT_M7.mkdir(parents=True, exist_ok=True)
draft7b = _copy7b(source7b)
try:
    draft7b.obs = new_obs7b.copy(deep=False)
    draft7b.var = source7b.var.copy(deep=False)
    draft7b.uns = new_uns7b
    if source7b.raw is not None:
        draft7b.raw = ad.AnnData(X=source7b.raw.X, obs=pd.DataFrame(index=source7b.obs_names),
                                 var=source7b.raw.var.copy(deep=False), varm=dict(source7b.raw.varm))
    with TemporaryDirectory(dir=OUT_M7) as tmp7b:
        pending7b = Path(tmp7b) / OUT_7B.name
        pending7b.mkdir()
        for name, table in tables7b.items():
            table.to_csv(pending7b / f"{name}.csv", index=False, na_rep="NA")
        if EXPORT_CELLS_7B:
            fields7b = list(dict.fromkeys(k for k in ["orig.ident", "tech", "sample_std", "tech_std", "sa_core_uid",
                "sa_partition", "spatial_group", "patient_id", "class", "NICHES", "sa_niche", "sa_compartment",
                "sa_region_uid", "tumor_signed_boundary_um", "tumor_boundary_band", "sa_in_tissue", "celltype",
                "leiden2_l1", "cellanno_l2", key5a_7b, key7b, "sa_tumor_reference", *DISTANCE_COLS_7B, MASK_COL_7B]
                if k in new_obs7b))
            with gzip.open(pending7b / "01_cell_distance_all_cells.csv.gz", "wt", encoding="utf-8", newline="") as fh:
                for start in range(0, n7b, BATCH_SIZE_7B):
                    sl = slice(start, start+BATCH_SIZE_7B)
                    fragment = new_obs7b.iloc[sl][fields7b].copy()
                    for dst, src in [("tech","tech_std"), ("orig.ident","sample_std")]:
                        if dst not in fragment:
                            fragment[dst] = fragment[src]
                    fragment["x_um"], fragment["y_um"] = xy7b[sl, 0], xy7b[sl, 1]
                    fragment.to_csv(fh, header=(start == 0), index_label="cell_id", na_rep="NA")
                del fragment
        (pending7b / "manifest.json").write_text(manifest_json7b, encoding="utf-8")
        pending_file7b = pending7b / NN_FILE_7B.name
        if hasattr(getattr(ad, "settings", None), "allow_write_nullable_strings"):
            with ad.settings.override(allow_write_nullable_strings=True):
                draft7b.write_h5ad(pending_file7b, compression="gzip")
        else:
            draft7b.write_h5ad(pending_file7b, compression="gzip")
        with h5py.File(pending_file7b, "r") as hf:
            saved = hf["uns/spatial_epithelial"]
            if (_read7b(saved["run_id"]) != run_id7b or not set(tables7b).issubset(saved)
                    or _read7b(hf["uns/spatial_distance/run_id"]) != band7b["run_id"]
                    or not np.array_equal(_read7b(saved["cell_ids"]), ids7b)
                    or not np.array_equal(_read7b(hf["obs/" + MASK_COL_7B]), ref7b)
                    or any(not np.array_equal(_read7b(hf["obs/" + k]), dist7b[:, j], equal_nan=True)
                           for j, k in enumerate(DISTANCE_COLS_7B))
                    or (nn7b is not None and _read7b(hf["uns/spatial_nn/run_id"]) != nn7b["run_id"])):
                raise OSError("临时文件核验失败，未替换主文件")
        pending7b.rename(OUT_7B)
        if UPDATE_MAIN_7B:
            with TemporaryDirectory(dir=MAIN_H5AD.parent) as root_tmp:
                staged_main = Path(root_tmp) / MAIN_H5AD.name
                shutil.copyfile(NN_FILE_7B, staged_main)
                if staged_main.stat().st_size != NN_FILE_7B.stat().st_size:
                    raise OSError(f"复制不完整，原主文件未替换。历史文件位于 {NN_FILE_7B}")
                staged_main.replace(MAIN_H5AD)
        try:
            index_file = Path(tmp7b) / "latest_7B.txt"
            index_file.write_text(OUT_7B.name, encoding="utf-8")
            index_file.replace(OUT_M7 / "latest_7B.txt")
        except OSError as exc:
            warnings.warn(f"历史已存，索引更新失败。请将 VIEW_H5AD_7B 设为 {NN_FILE_7B}。{exc}")
    source7b.obs = new_obs7b
    source7b.uns = new_uns7b
    adata_sp = source7b
    obs7b = adata_sp.obs
finally:
    del draft7b, new_obs7b, new_uns7b
print("历史存档", NN_FILE_7B.resolve(), "保留 7A" if nn7b is not None else "本轮仅有 7B")
print("已同步更新" if UPDATE_MAIN_7B else "保持原样", MAIN_H5AD.resolve())


# %% 7B.6  独立只读查表｜先运行 7B.0，无需载入表达矩阵或重算
import json
import h5py
from pathlib import Path
try:
    from anndata.io import read_elem as _read7b
except ImportError:
    from anndata.experimental import read_elem as _read7b

view_file7b = MAIN_H5AD
if VIEW_H5AD_7B is not None:
    view_file7b = Path(VIEW_H5AD_7B).expanduser()
elif (OUT_M7 / "latest_7B.txt").is_file():
    subdir7b = (OUT_M7 / "latest_7B.txt").read_text(encoding="utf-8").strip()
    history7b = OUT_M7 / subdir7b / "tumor_spatial_epithelial.h5ad"
    if history7b.is_file():
        view_file7b = history7b
if not view_file7b.is_file():
    raise FileNotFoundError(f"未找到 {view_file7b}，请在 7B.0 指定已完成 7B 的文件")
view_tables7b = {}
with h5py.File(view_file7b, "r") as hf:
    if "uns/spatial_epithelial" not in hf:
        raise ValueError("文件没有 7B 结果，请核对 VIEW_H5AD_7B 或先完成 7B.0–7B.5")
    layer7b_in = hf["uns/spatial_epithelial"]
    view_params7b = json.loads(_read7b(layer7b_in["manifest_json"]))
    checks7b = {"grid_id": "spatial_grid/grid_id", "niche_run_id": "spatial_grid/run_id",
                "segmentation_id": "spatial_segmentation/run_id", "region_run_id": "spatial_regions/run_id",
                "signed_run_id": "spatial_signed_distance/run_id", "distance_run_id": "spatial_distance/run_id"}
    if (view_params7b["run_id"] != _read7b(layer7b_in["run_id"])
            or any(view_params7b[k] != _read7b(layer7b_in[k]) or view_params7b[k] != _read7b(hf["uns/" + path])
                   for k, path in checks7b.items())
            or any(hf["obs/" + k].shape != (view_params7b["n_obs"],) for k in view_params7b["distance_cols"])):
        raise ValueError("7B 与上游存档版本或细胞总数不一致")
    available7b = [k for k in layer7b_in if layer7b_in[k].attrs.get("encoding-type") == "dataframe"]
    requested7b = [VIEW_TABLES7B] if isinstance(VIEW_TABLES7B, str) else list(VIEW_TABLES7B)
    if not set(requested7b).issubset(available7b):
        raise KeyError(f"请在 VIEW_TABLES7B 中指定可用表名 {available7b}")
    for k in requested7b:
        view_tables7b[k] = _read7b(layer7b_in[k]).reset_index(drop=True)
print("读取存档", view_file7b.resolve(), "（模拟数据）" if view_params7b["simulated"] else "")
print("本轮编号", view_params7b["run_id"], "上皮定义", view_params7b["epithelial_key"], "=", view_params7b["epithelial_type"])
print("5A 参考来源", view_params7b["reference_source"], "保留", view_params7b["n_reference_kept"],
      "有效组织中心", view_params7b["n_query"], "可查表", available7b)
for k, table in view_tables7b.items():
    print(f"\n{k}  共 {len(table)} 行")
    print(table.head(VIEW_ROWS_7B).to_string(index=False))
# 只有希望基于此历史版本继续 7C 时，才执行以下两行。
# import anndata as ad
# adata_sp = ad.read_h5ad(view_file7b)


# %% 7B.7  可选｜保留原稿自定义 K 和参考类型的入口。本段只定义函数，不执行分析或写文件
# 常规方向矩阵优先用 7A。需要少数额外 obs 列时，先运行本段，再在 7C.1 后按需调用，随 7C.5 保存。
# columns, qc = calculate_distance_to_types(source7c, ["myoCAF", "iCAF"], celltype_key="celltype", k=5)
# columns, qc = calculate_distance_to_types(source7c, "Epithelial", k=3, dbscan_filter=True)  # 复用 7B
# print(columns, qc.head())    # 如 columns["MYOCAF"] 给出 obs 列名。仅显式指定 qc_csv 时另写 CSV。
def calculate_distance_to_types(
    adata, reference_types="all", sample_key="orig.ident", celltype_key=None, spatial_key="spatial_um",
    tech_key="tech", partition_key="auto", k=1, qc_csv=None, dbscan_filter=False, dbscan_eps_um=20.0,
    dbscan_min_samples=4, dbscan_min_cluster_cells=15, dbscan_core_only=False, dbscan_save_mask=True,
):
    """适用于完整 7B 对象。返回大写标签至距离列名的字典以及分区 QC 表。只更新内存中的自定义结果。
    上皮标签 EPITHELIAL 和 5A 登记标签均指该项目的上皮池。筛选时直接用 5A 参考，无视传入聚类参数。
    其他类型取 celltype_key，默认 celltype。只有主动指定 dbscan_filter=True 才逐分区运行原稿 DBSCAN。
    """
    from hashlib import sha256
    from pathlib import Path
    import json, re
    import numpy as np
    import pandas as pd
    from scipy.spatial import cKDTree

    if isinstance(k, bool) or not isinstance(k, (int, np.integer)) or k < 1:
        raise ValueError("k 应为正整数")
    k = int(k)
    if (spatial_key != "spatial_um" or partition_key not in (None, "auto", "sa_partition", "spatial_group")
            or sample_key not in ("orig.ident", "sample_std") or tech_key not in ("tech", "tech_std")):
        raise ValueError("7B 的空间坐标和分区固定为 spatial_um、sa_partition。样本与平台按上游登记信息读取")
    obs, ep = adata.obs, adata.uns.get("spatial_epithelial", {})
    if (adata.is_view or adata.isbacked or ep.get("stage") != "7B" or not obs.index.is_unique
            or not np.array_equal(ep["cell_ids"], obs.index)
            or ep["segmentation_id"] != adata.uns["spatial_segmentation"]["run_id"]
            or ep["distance_run_id"] != adata.uns["spatial_distance"]["run_id"]):
        raise ValueError("请传入完整、同版本的 7B 内存对象")
    cfg = json.loads(ep["manifest_json"])
    base = list(ep["distance_cols"])
    xy = np.asarray(adata.obsm["spatial_um"], dtype=np.float64)
    inside = obs.sa_in_tissue.to_numpy(dtype=bool)
    kept = obs.sa_tumor_reference.to_numpy(dtype=bool)
    epi = str(cfg["epithelial_type"]).strip().upper()
    raw = obs[cfg["epithelial_key"]].astype("string").str.strip().str.upper().eq(epi).fillna(False).to_numpy(bool)
    h = sha256(np.ascontiguousarray(xy, dtype="<f8").tobytes())
    h.update(pd.util.hash_pandas_object(obs[["sa_partition","sa_in_tissue","sa_tumor_reference"]],
                                      index=True).to_numpy(dtype="<u8").tobytes())
    h.update(raw.tobytes())
    hd = sha256(pd.util.hash_pandas_object(obs[base], index=True).to_numpy(dtype="<u8").tobytes())
    if (h.hexdigest() != cfg["spatial_sha256"] or hd.hexdigest() != cfg["distance_sha256"]
            or base != cfg["distance_cols"] or not np.array_equal(obs[base[2] + "_reference_mask"], kept)):
        raise ValueError("分区、质心、参考身份或已存距离已改变，请先核对并重跑 7B")
    celltype_key = celltype_key or "celltype"
    labels = obs[celltype_key].astype("string").str.strip().str.upper().fillna("UNKNOWN")
    if isinstance(reference_types, str) and reference_types.strip().casefold() == "all":
        refs = sorted(set(labels[inside]) - {"<NA>", "UNKNOWN", "NAN", "NONE", ""})
    else:
        items = [reference_types] if isinstance(reference_types, str) else list(reference_types)
        refs = [str(r).strip().upper() for r in items]
    safe = ["EPITHELIAL" if r in ("EPITHELIAL", epi) else re.sub("[^0-9A-Z]+", "_", r).strip("_") for r in refs]
    if not refs or not all(safe) or len(set(safe)) != len(refs):
        raise ValueError("无参考类型或清洗后名称重复，请逐个指定")
    groups = obs.groupby("sa_partition", observed=True, sort=False).indices
    part = ep["partition_qc"].set_index("partition_id")
    meta = dict(adata.uns.get("distance_to_metadata", {}))
    columns, results, tables = {}, {}, []
    for ref, name in zip(refs, safe):
        is_epi = ref in ("EPITHELIAL", epi)
        if name == "EPITHELIAL" and not is_epi:
            raise ValueError("参考名清洗后与 7B 保留上皮名称冲突")
        # 既有三列及其 QC 直接复用，不重新查询或覆盖。其余上皮 K 同样沿用 5A 身份。
        if is_epi and (k, bool(dbscan_filter)) in ((1, False), (3, False), (3, True)):
            j = 2 if dbscan_filter else int(k == 3)
            columns[ref] = base[j]
            tables.append(ep[("qc_epithelial_k1_raw","qc_epithelial_k3_raw","qc_epithelial_k3_dbscan")[j]].copy())
            continue
        stem = f"distance_to_{name}" + ("" if k == 1 else f"_k{k}_mean")
        col = stem + ("_dbscan_um" if dbscan_filter else "_um")
        mask_col = col + "_reference_mask" if dbscan_filter and dbscan_save_mask else ""
        previous = meta.get(col, {})
        if (col in base or col in results or ((col in obs or (mask_col and mask_col in obs))
                and (previous.get("origin") != "7B.7" or previous.get("reference_type") != ref
                     or previous.get("k") != k or previous.get("reference_mask_col") != mask_col))):
            raise ValueError(f"{col} 或其掩膜与已有结果重名，未覆盖。请核对标签和参数")
        use_db = bool(dbscan_filter and not is_epi)
        from_db = use_db or bool(is_epi and dbscan_filter and cfg["dbscan_in_5a"])
        if use_db:
            from sklearn.cluster import DBSCAN
            if (not np.isfinite(dbscan_eps_um) or dbscan_eps_um <= 0 or dbscan_min_samples < 2
                    or dbscan_min_cluster_cells < dbscan_min_samples
                    or any(not isinstance(v, (int, np.integer)) for v in (dbscan_min_samples, dbscan_min_cluster_cells))):
                raise ValueError("DBSCAN 要求 eps > 0，最小团块细胞数 ≥ min_samples ≥ 2，计数须为整数")
        belongs = raw if is_epi else labels.eq(ref).to_numpy(bool)
        dest, mask = np.full(len(obs), np.nan, np.float32), np.zeros(len(obs), bool)
        source = cfg["reference_source"] if is_epi and dbscan_filter else ("DBSCAN" if use_db else "all_cells_of_type")
        rows = []
        for pid, ids in groups.items():
            q = ids[inside[ids]]
            targets = q[belongs[q]]
            n_raw, clusters = len(targets), np.nan
            if is_epi and dbscan_filter:
                targets = q[kept[q]]
                clusters = part.at[pid, "n_dbscan_clusters"]
            elif use_db:
                take, clusters = np.zeros(n_raw, bool), 0
                if n_raw >= dbscan_min_samples:
                    model = DBSCAN(eps=dbscan_eps_um, min_samples=int(dbscan_min_samples),
                                   algorithm="kd_tree", n_jobs=1).fit(xy[targets])
                    lab = model.labels_
                    good = np.flatnonzero(np.bincount(lab[lab >= 0]) >= dbscan_min_cluster_cells)
                    take, clusters = np.isin(lab, good), len(good)
                    if dbscan_core_only:
                        core = np.zeros(n_raw, bool)
                        core[model.core_sample_indices_] = True
                        take &= core
                targets = targets[take]
            mask[targets] = True
            if len(targets) >= k:
                tree = cKDTree(xy[targets])
                width = min(k + 1, len(targets))
                batch = max(1, min(100000, 1000000 // width))
                for i in range(0, len(q), batch):
                    centers = q[i:i+batch]
                    d, pos = tree.query(xy[centers], k=width, workers=1)
                    d, pos = d.reshape(-1, width), pos.reshape(-1, width)
                    d[targets[pos] == centers[:, None]] = np.inf
                    d.sort(axis=1)
                    ok = np.isfinite(d[:, k-1])
                    dest[centers[ok]] = d[ok, :k].mean(axis=1)
            valid = int(np.isfinite(dest[q]).sum())
            status = "no_query" if not len(q) else "ok" if valid == len(q) else "partial" if valid else "too_few_reference"
            rows.append({**part.loc[pid, ["tech","orig.ident","spatial_group","core_uid"]].to_dict(),
                "partition_id":pid, "reference_type":ref, "k":k, "dbscan_filter":from_db,
                "reference_source":source, "use_5a_reference":bool(is_epi and dbscan_filter), "distance_col":col,
                "n_reference_raw":n_raw, "n_reference_kept":len(targets), "n_reference_excluded":n_raw-len(targets),
                "n_clusters_kept":clusters, "n_query":len(q), "n_query_with_distance":valid, "status":status})
        columns[ref], results[col] = col, dest
        if mask_col:
            results[mask_col] = mask
        tables.append(pd.DataFrame(rows))
        meta[col] = dict(origin="7B.7", run_id=ep["run_id"], reference_type=ref, k=k, units="um",
            self_excluded=True, dbscan_filter=from_db, reference_source=source, reference_mask_col=mask_col,
            use_5a_reference=bool(is_epi and dbscan_filter), celltype_key=cfg["epithelial_key"] if is_epi else celltype_key)
        if use_db:
            meta[col].update(eps_um=float(dbscan_eps_um), min_samples=int(dbscan_min_samples),
                             min_cluster=int(dbscan_min_cluster_cells), core_only=bool(dbscan_core_only))
    qc = pd.concat(tables, ignore_index=True)
    if qc_csv is not None:
        Path(qc_csv).parent.mkdir(parents=True, exist_ok=True)
        qc.to_csv(qc_csv, index=False, na_rep="NA")
    if results:
        for col, values in results.items():
            adata.obs[col] = values
        adata.uns["distance_to_metadata"] = meta
    return columns, qc
