
# ============================================================
# snRNA-seq -> Xenium cell type label transfer
#
# workflow:
# Xenium + snRNA
#      ↓
# common genes
#      ↓
# scVI integration
#      ↓
# KNN seed labeling (optional but follows original workflow)
#      ↓
# scANVI semi-supervised learning
#      ↓
# cell type prediction
#      ↓
# prediction confidence + distance QC
#
# Input:
#   xeniumdata : AnnData
#   sndata     : AnnData
#
# Output:
#   xenium_mapped : Xenium AnnData with transferred cell types
# ============================================================


# ------------------------------------------------------------
# 0. Import packages
# ------------------------------------------------------------

import os
import gc
import numpy as np
import pandas as pd
import scanpy as sc
import anndata as ad
import scvi
import torch
import rapids_singlecell as rsc
from sklearn.neighbors import NearestNeighbors
from pathlib import Path
ad.settings.allow_write_nullable_strings = True

PROJECT_DIR = Path(os.environ.get(
    "GNEC_PROJECT_DIR",
    "/media/jing/6925d280-b75f-4b1b-8820-c188dfe9f7cf/home/jing/ALL data/project/GNEC",
)).expanduser()

SNRNA_DIR = PROJECT_DIR / "2. snRNA" / "2.0 数据"
XENIUM_DIR = PROJECT_DIR / "6. Xenium" / "results"
save_dir = Path(
    "/media/jing/6925d280-b75f-4b1b-8820-c188dfe9f7cf/home/jing/"
    "ALL data/project/GNEC/2. snRNA/2.0 数据/epithelial/labeltrans"
)

xenium=sc.read('/home/jing/Desktop/project/GNEC/6. Xenium/results/adata_xenium_hvg_2026-09-16.h5ad')
adata=sc.read('/home/jing/Desktop/project/GNEC/6. Xenium/results/adata_xenium_filter.h5ad')
adata.write('/home/jing/Desktop/project/GNEC/6. Xenium/results/adata_xenium_filter.h5ad')
xeniumdata=sc.read('//media/jing/6925d280-b75f-4b1b-8820-c188dfe9f7cf/home/jing/ALL data/project/GNEC/6. Xenium/results/adata_xenium_filter.h5ad')
sndata = sc.read_h5ad("/home/jing/Desktop/project/GNEC/2. snRNA/2.0 数据/sndataraw.h5ad")
# 3. 载入之前在 R 里做好的元数据 (这一步最关键，保留你的样本分组信息)
meta= pd.read_csv("/home/jing/Desktop/project/GNEC/2. snRNA/2.0 数据/epithelial/labeltrans/metadata.csv", index_col=0)
print("sndata cells:", sndata.n_obs)
print("meta cells:", meta.shape[0])
common_cells = sndata.obs_names.intersection(meta.index)
print("matched cells:", len(common_cells))
print("match fraction:", len(common_cells) / sndata.n_obs)
meta_aligned = meta.reindex(sndata.obs_names)
# 把 meta 中所有列加入 sndata.obs
for col in meta_aligned.columns:
    sndata.obs[col] = meta_aligned[col]

sndata.obs.head()
sndata = sndata[sndata.obs["level5"].notna()].copy()
sndata.obs["level3"] = sndata.obs["level3"].astype(str)
sndata.obs["level4"] = sndata.obs["level4"].astype(str)

# 2. 找到 level5 中为 Pericyte 的细胞索引
if "Fibro" not in sndata.obs["level4"].cat.categories:
    sndata.obs["level4"] = sndata.obs["level4"].cat.add_categories(["Fibro"])

# 2. 如果存在待合并的旧分类，直接修改分类字典重命名
# 比如将 Pericyte 映射到 Fibro
if "Pericyte" in sndata.obs["level4"].cat.categories:
    sndata.obs["level4"] = sndata.obs["level4"].cat.rename_categories({"Pericyte": "Fibro"})

# 3. 清理掉没有细胞的空类别（至关重要）
sndata.obs["level4"] = sndata.obs["level4"].cat.remove_unused_categories()



sndata.write('/home/jing/Desktop/project/GNEC/2. snRNA/2.0 数据/epithelial/labeltrans/alldata_20260923.h5ad')
sndata=sc.read('/home/jing/Desktop/project/GNEC/2. snRNA/2.0 数据/epithelial/labeltrans/alldata_20260923.h5ad')
sndata=exclude_celltypes(sndata,'level6',['Ambiguous'])
sndata=exclude_celltypes(sndata,'level6',['Unknown'])
sndata.write('/home/jing/Desktop/project/GNEC/2. snRNA/2.0 数据/epithelial/labeltrans/alldatareference_20260923.h5ad')
sndata=sc.read('//media/jing/6925d280-b75f-4b1b-8820-c188dfe9f7cf/home/jing/ALL data/project/GNEC/2. snRNA/2.0 数据/epithelial/labeltrans/alldatareference_20260923.h5ad')
sndata.obs['level3'].value_counts()
sndata.obs['level4'].value_counts()
sndata.obs['level5'].value_counts()
# ------------------------------------------------------------

# ------------------------------------------------------------
# 1. Basic settings
# ------------------------------------------------------------
# 设置随机种子，保证尽可能可重复
SEED = 10

np.random.seed(SEED)
torch.manual_seed(SEED)
scvi.settings.seed = SEED

# 如果有 GPU
# os.environ["CUDA_VISIBLE_DEVICES"] = "0"
# 新版 NVIDIA GPU 可以提高矩阵运算效率
if not torch.cuda.is_available():
    raise RuntimeError(
        "当前 Python 环境无法使用 CUDA。"
        "请检查 NVIDIA 驱动及 PyTorch 是否为 CUDA 版本。"
    )

print("GPU:", torch.cuda.get_device_name(0))
# 你已有这一行，保留即可
torch.set_float32_matmul_precision("high")
# ------------------------------------------------------------
# 2. Parameters
# ------------------------------------------------------------
# snRNA 中已有的 cell type annotation
# snRNA 的 cell type 注释列
CELLTYPE_KEY = "level4"
# Xenium 的 sample 列
XENIUM_SAMPLE_KEY = "tma_core"
# snRNA 的 sample / donor 列
SNRNA_SAMPLE_KEY = "orig.ident"
# KNN 参数
N_NEIGHBORS = 10
SEED_DISTANCE_PERCENTILE = 10
SEED_MIN_VOTE_FRACTION = 0.6
FINAL_DISTANCE_PERCENTILE = 95
MIN_SCANVI_CONFIDENCE = 0.5

# ------------------------------------------------------------
# 3. Copy data
# ------------------------------------------------------------
xenium = xeniumdata.copy()
sn = sndata.copy()
print("Xenium:")
print(xenium)
print("\nsnRNA:")
print(sn)
# ------------------------------------------------------------
# 4. Check annotation
# ------------------------------------------------------------
if CELLTYPE_KEY not in sn.obs.columns:
    raise ValueError(
        f"snRNA 缺少注释列：{CELLTYPE_KEY}"
    )

# 保留缺失值语义，同时去掉标签两侧空格
labels = sn.obs[CELLTYPE_KEY].astype("string").str.strip()
# 检查真正的缺失值和空字符串
missing_label = labels.isna() | labels.fillna("").eq("")
n_total = sn.n_obs
n_missing = int(missing_label.sum())
if n_total == 0:
    raise ValueError("snRNA 数据为空")

print(
    f"未注释 snRNA 细胞：{n_missing}/{n_total} "
    f"({n_missing / n_total:.2%})"
)

# 排除未注释细胞，并按相同顺序写回清理后的标签
keep = ~missing_label.to_numpy()
clean_labels = labels[keep].astype(str).to_numpy()
sn = sn[keep].copy()
sn.obs[CELLTYPE_KEY] = clean_labels

if sn.n_obs < N_NEIGHBORS:
    raise ValueError(
        f"过滤后只有 {sn.n_obs} 个参考细胞，"
        f"不足以使用 {N_NEIGHBORS} 个邻居"
    )

if sn.obs[CELLTYPE_KEY].eq("Unknown").any():
    raise ValueError(
        "参考标签中还有 'Unknown'，请核实并排除未注释细胞"
    )

if sn.obs[CELLTYPE_KEY].nunique() < 2:
    raise ValueError("过滤后参考细胞类型少于两种")

print("\n过滤后的 snRNA cell types:")
print(sn.obs[CELLTYPE_KEY].value_counts())
# ------------------------------------------------------------
# 5. Make gene names unique
# ------------------------------------------------------------
xenium.var_names_make_unique()
sn.var_names_make_unique()
# ------------------------------------------------------------
# 6. Make cell IDs unique
# ------------------------------------------------------------
# 这一点非常重要：
# snRNA 和 Xenium 的 cell barcode 不能重复
xenium.obs_names = "XENIUM_" + xenium.obs_names.astype(str)
sn.obs_names = "SNRNA_" + sn.obs_names.astype(str)
# ------------------------------------------------------------
# 7. Make sure raw counts exist
# ------------------------------------------------------------
# scVI 应该使用 raw counts，而不是 log-normalized expression
if "counts" not in xenium.layers:
  print("Xenium 没有 counts layer，使用 X 作为 counts。")
xenium.layers["counts"] = xenium.X.copy()

if "counts" not in sn.layers:
  print("snRNA 没有 counts layer，使用 X 作为 counts。")
sn.layers["counts"] = sn.X.copy()
# ------------------------------------------------------------
# 8. Define technology
# ------------------------------------------------------------
xenium.obs["tech"] = "Xenium"
sn.obs["tech"] = "SN_SEQ"
# ------------------------------------------------------------
# 9. Define labels
# ------------------------------------------------------------
# Xenium 全部未知
xenium.obs["transfer_label"] = "Unknown"
# snRNA 使用已知 annotation
sn.obs["transfer_label"] = sn.obs[CELLTYPE_KEY].astype(str)
# 是否需要 mapping
xenium.obs["needs_mapping"] = "Yes"
sn.obs["needs_mapping"] = "No"
# ------------------------------------------------------------
# 10. Sample information
# ------------------------------------------------------------
# scVI 很适合把 sample/donor 当 categorical covariate
# 统一创建 sample_id
xenium.obs["sample_id"] = (
    xenium.obs[XENIUM_SAMPLE_KEY]
    .astype(str)
)

sn.obs["sample_id"] = (
    sn.obs[SNRNA_SAMPLE_KEY]
    .astype(str)
)

xenium.obs["sample_id"] = (
    "XENIUM_" + xenium.obs["sample_id"]
)

sn.obs["sample_id"] = (
    "SNRNA_" + sn.obs["sample_id"]
)


print("\nXenium samples:")
print(xenium.obs["sample_id"].value_counts())
print("\nsnRNA samples:")
print(sn.obs["sample_id"].value_counts())
# ------------------------------------------------------------
# 11. Use common genes
# ------------------------------------------------------------
# 非常重要：
#
# snRNA 有两三万个基因
# Xenium 可能只有几百个基因
#
# integration 必须基于二者共同存在的 genes
is_gene = ~xenium.var_names.str.startswith(("BLANK_", "NegControlProbe_", "NegControlCodeword_", "antisense_"))
xenium = xenium[:, is_gene].copy()
common_genes = xenium.var_names.intersection(sn.var_names)
print("\nNumber of common genes:", len(common_genes))
if len(common_genes) < 50:
  raise ValueError(
    "Xenium 和 snRNA 的共同基因太少。"
    "请检查 gene symbol / Ensembl ID 是否一致。"
  )

# 保持 Xenium gene 顺序
common_genes = [
  gene
  for gene in xenium.var_names
  if gene in common_genes
]

xenium = xenium[:, common_genes].copy()
sn = sn[:, common_genes].copy()
print("Xenium after common genes:", xenium.shape)
print("snRNA after common genes:", sn.shape)
# ------------------------------------------------------------
# 12. Combine Xenium + snRNA
# ------------------------------------------------------------
adata = ad.concat(
  [xenium, sn],
  join="inner",
  index_unique=None,
  merge="same"
)
print("\nCombined AnnData:")
print(adata)
print("\nTechnology:")
print(adata.obs["tech"].value_counts())
print("\nLabels before mapping:")
print(adata.obs["transfer_label"].value_counts())
# ------------------------------------------------------------
# 13. Make sure label is categorical/string
# ------------------------------------------------------------
adata.obs["transfer_label"] = (
  adata.obs["transfer_label"]
  .astype(str)
  .astype("category")
)
adata.obs["tech"] = adata.obs["tech"].astype("category")
adata.obs["sample_id"] = (
  adata.obs["sample_id"]
  .astype(str)
  .astype("category")
)

adata.write('//media/jing/6925d280-b75f-4b1b-8820-c188dfe9f7cf/home/jing/ALL data/project/GNEC/2. snRNA/2.0 数据/epithelial/labeltrans/combinedreference.h5ad')
adata=sc.read('//media/jing/6925d280-b75f-4b1b-8820-c188dfe9f7cf/home/jing/ALL data/project/GNEC/2. snRNA/2.0 数据/epithelial/labeltrans/combinedreference.h5ad')
# ============================================================
# PART A
# scVI integration
# ============================================================
# ------------------------------------------------------------
# 14. Setup scVI
# ------------------------------------------------------------
# counts:
#     原始 count
#
# batch_key="tech":
#     显式告诉 scVI Xenium 和 snRNA 是两个不同技术平台
#
# sample_id:
#     donor/sample level batch information

scvi.model.SCVI.setup_anndata(
  adata,
  layer="counts",
  batch_key="tech",
  categorical_covariate_keys=["sample_id"]
)

# ------------------------------------------------------------
# 15. Build scVI
# ------------------------------------------------------------
vae = scvi.model.SCVI(
  adata,
  n_layers=4,
  n_latent=30,
  gene_likelihood="nb",
  dropout_rate=0.1
)

print(vae)
# ------------------------------------------------------------
# 16. Train scVI
# ------------------------------------------------------------
import sys
import subprocess
from importlib.metadata import version, PackageNotFoundError
packages = ["torch==2.11.0+cu126"]

for spec in (
    "torchvision==0.26.0+cu126",
    "torchaudio==2.11.0+cu126",
):
    name = spec.split("==")[0]
    try:
        version(name)
    except PackageNotFoundError:
        continue
    packages.append(spec)

print("安装到：", sys.executable)

subprocess.check_call([
    sys.executable, "-m", "pip", "install",
    *packages,
    "--index-url", "https://download.pytorch.org/whl/cu126",
])

subprocess.check_call([
    sys.executable, "-m", "pip", "check",
])

vae.train(
    max_epochs=500,
    accelerator="gpu",
    devices=[0],
    batch_size=2048,
    early_stopping=True,
    early_stopping_patience=30,
    plan_kwargs={"lr": 0.001},
)

print("scVI device:", vae.device)
# 建议先保存一下训好的 scVI 模型，防止后续意外崩溃需要重训 500 个 epoch
vae.save("//media/jing/6925d280-b75f-4b1b-8820-c188dfe9f7cf/home/jing/ALL data/project/GNEC2. snRNA/2.0 数据/epithelial/labeltrans/scvi_model_backup", overwrite=True)
vae = scvi.model.SCVI.load("//media/jing/6925d280-b75f-4b1b-8820-c188dfe9f7cf/home/jing/ALL data/project/GNEC/2. snRNA/2.0 数据/epithelial/labeltrans/scvi_model_backup", adata=adata)
# ------------------------------------------------------------
# 17. Obtain scVI latent representation
# ------------------------------------------------------------
adata.obsm["X_scVI"] = vae.get_latent_representation()
print(
  "X_scVI shape:",
  adata.obsm["X_scVI"].shape
)

# ------------------------------------------------------------
# 18. UMAP based on scVI
# ------------------------------------------------------------
sc.pp.neighbors(
  adata,
  use_rep="X_scVI"
)

sc.tl.umap(adata)
# 看技术平台是否能够合理 mixing
sc.pl.umap(
  adata,
  color=[
    "tech",
    "transfer_label",
    "sample_id"
  ],
  ncols=1
)

# ============================================================
# PART B
# KNN seed labeling
# ============================================================
# 这一部分严格对应你之前代码中的逻辑：
# Xenium cell
#       ↓
# 在 scVI latent space
#       ↓
# 找最近 10 个 snRNA
#       ↓
# 选择距离非常近的一部分 Xenium
#       ↓
# majority voting
#       ↓
# seed label
# 注意：
# 这个步骤并不是 scANVI 必需的。
# 但因为你希望按照原文思路，这里保留。
# ============================================================
# ------------------------------------------------------------
# 19. Define query/reference masks
# ------------------------------------------------------------
xenium_mask = (
  adata.obs["tech"] == "Xenium"
).to_numpy()

sn_mask = (
  adata.obs["tech"] == "SN_SEQ"
).to_numpy()

X_xenium = adata.obsm["X_scVI"][xenium_mask]
X_sn = adata.obsm["X_scVI"][sn_mask]
print("Xenium latent:", X_xenium.shape)
print("snRNA latent:", X_sn.shape)
adata.write('//media/jing/6925d280-b75f-4b1b-8820-c188dfe9f7cf/home/jing/ALL data/project/GNEC/2. snRNA/2.0 数据/epithelial/labeltrans/combinedreference.h5ad')
adata=sc.read('//media/jing/6925d280-b75f-4b1b-8820-c188dfe9f7cf/home/jing/ALL data/project/GNEC/2. snRNA/2.0 数据/epithelial/labeltrans/combinedreference.h5ad')
# ------------------------------------------------------------
# 20. Fit KNN using only snRNA reference
# ------------------------------------------------------------
BATCH_SIZE = 128
nn_scvi = NearestNeighbors(
    n_neighbors=N_NEIGHBORS,
    algorithm="brute",
    metric="euclidean",
    n_jobs=1,
)
nn_scvi.fit(X_sn)

n_xenium = X_xenium.shape[0]

# 提前分配结果数组
distances_scvi = np.empty(
    (n_xenium, N_NEIGHBORS),
    dtype=np.float64,
)
indices_scvi = np.empty(
    (n_xenium, N_NEIGHBORS),
    dtype=np.intp,
)

# 每批 Xenium 查询全部 snRNA reference
with threadpool_limits(limits=1):
    for batch_no, start in enumerate(
        range(0, n_xenium, BATCH_SIZE),
        start=1,
    ):
        stop = min(start + BATCH_SIZE, n_xenium)

        distances_batch, indices_batch = nn_scvi.kneighbors(
            X_xenium[start:stop]
        )

        distances_scvi[start:stop] = distances_batch
        indices_scvi[start:stop] = indices_batch

        del distances_batch, indices_batch

        if (
            batch_no == 1
            or batch_no % 50 == 0
            or stop == n_xenium
        ):
            print(
                f"KNN: {stop:,}/{n_xenium:,} "
                f"({100 * stop / n_xenium:.1f}%)",
                flush=True,
            )

print("Distance matrix:", distances_scvi.shape, flush=True)
print("Index matrix:", indices_scvi.shape, flush=True)
# ------------------------------------------------------------
# 21. Mean distance to 10 nearest snRNA cells
# ------------------------------------------------------------
mean_distance_scvi = distances_scvi.mean(axis=1)
xenium_ids = adata.obs_names[xenium_mask]
# 写回 adata.obs
adata.obs["mean_distance_scvi"] = np.nan
adata.obs.loc[
  xenium_ids,
  "mean_distance_scvi"
] = mean_distance_scvi
# ------------------------------------------------------------
# 22. Get snRNA labels
# ------------------------------------------------------------
sn_labels = (
  adata.obs.loc[
    adata.obs_names[sn_mask],
    "transfer_label"
  ]
  .astype(str)
  .to_numpy()
)
# ------------------------------------------------------------
# 23. Calculate majority-vote label
# ------------------------------------------------------------
def knn_majority_vote(indices, ref_labels):
    predictions = np.empty(indices.shape[0], dtype=object)
    fractions = np.empty(indices.shape[0], dtype=float)

    for i, neighbor_idx in enumerate(indices):
        labels, counts = np.unique(
            ref_labels[neighbor_idx],
            return_counts=True,
        )

        max_count = counts.max()
        winners = labels[counts == max_count]

        # 平票时不按字母顺序静默决定
        predictions[i] = (
            winners[0]
            if len(winners) == 1
            else "Unknown"
        )
        fractions[i] = max_count / len(neighbor_idx)

    return predictions, fractions


seed_labels, vote_fractions = knn_majority_vote(
    indices_scvi,
    sn_labels,
)

# 初始化为合适的数据类型
adata.obs["knn_seed_label"] = pd.Series(
    pd.NA,
    index=adata.obs_names,
    dtype="string",
)

adata.obs["knn_vote_fraction"] = np.nan

adata.obs.loc[xenium_ids,"knn_seed_label",] = seed_labels
adata.obs.loc[xenium_ids,"knn_vote_fraction",] = vote_fractions

print("\nKNN seed labels:")
print(
    adata.obs.loc[
        xenium_ids,
        "knn_seed_label",
    ].value_counts(dropna=False)
)

print("\nKNN vote fractions:")
print(
    adata.obs.loc[
        xenium_ids,
        "knn_vote_fraction",
    ].describe()
)
# ------------------------------------------------------------
# 24. Define high-confidence seed cells
# ------------------------------------------------------------
# 原代码使用：
# mean distance < 10th percentile
# 即最接近 snRNA reference 的约 10% Xenium cells
distance_threshold_seed = np.percentile(
  mean_distance_scvi,
  SEED_DISTANCE_PERCENTILE
)

print("Seed distance threshold:",distance_threshold_seed)

high_conf_seed = (
  (mean_distance_scvi < distance_threshold_seed)
  &
    (vote_fractions >= SEED_MIN_VOTE_FRACTION)
)

print(
  "Number of high-confidence Xenium seeds:",
  high_conf_seed.sum()
)

print(
  "Fraction:",
  high_conf_seed.mean()
)

# ------------------------------------------------------------
# 25. Assign seed labels
# ------------------------------------------------------------
# 首先确保所有 Xenium 都是 Unknown
adata.obs.loc[
  adata.obs["tech"] == "Xenium",
  "transfer_label"
] = "Unknown"

# 找高可信 Xenium cell IDs
high_conf_seed_ids = xenium_ids[high_conf_seed]
# 给 seed cells annotation
adata.obs.loc[
  high_conf_seed_ids,
  "transfer_label"
] = seed_labels[high_conf_seed]

# 重新转成 category
adata.obs["transfer_label"] = (
  adata.obs["transfer_label"]
  .astype(str)
  .astype("category")
)

print("\nLabels after KNN seed labeling:")
print(
  adata.obs["transfer_label"]
  .value_counts()
)


save_dir.mkdir(parents=True, exist_ok=True)
adata.write_h5ad(save_dir / "01_after_scvi.h5ad")
model_dir = save_dir / "scvi_model_checkpoint"
if not model_dir.exists():
    vae.save(str(model_dir))

xen_labels = adata.obs.loc[
    adata.obs["tech"].eq("Xenium"),
    "transfer_label"
].copy()

# 检查索引唯一性，避免错误匹配
assert xen_labels.index.is_unique, "adata 中 Xenium cell ID 重复"
assert xen_obs.index.is_unique, "xen_obs 中 cell ID 重复"

matched = xen_obs.index.isin(xen_labels.index)
print(f"匹配到的 Xenium 细胞：{matched.sum()} / {len(xen_obs)}")

# 按 cell ID 对齐，不按行顺序赋值
xen_obs["transfer_label"] = xen_labels.astype("string").reindex(
    xen_obs.index
)

print(xen_obs["transfer_label"].value_counts(dropna=False))
xen_obs.to_csv(save_dir / "xenium_metadata_with_fine_lineage.csv")
adata.write(save_dir / "01_after_scvi.h5ad")
adata = sc.read_h5ad(save_dir / "01_after_scvi.h5ad")

vae = scvi.model.SCVI.load(
    str(save_dir / "scvi_model_checkpoint"),
    adata=adata,
)

xen_obs = pd.read_csv(
    save_dir / "xenium_metadata_with_fine_lineage.csv",
    index_col=0,
)

plot_data = sc.read_h5ad(
    save_dir / "xenium_fine_lineage_umap.h5ad"
)
# ============================================================
# PART C
# scANVI semi-supervised annotation
# ============================================================
# ------------------------------------------------------------
# 26. Initialize scANVI from trained scVI
# ------------------------------------------------------------
scanvi_model = scvi.model.SCANVI.from_scvi_model(
  vae,
  labels_key="transfer_label",
  unlabeled_category="Unknown"
)

# ------------------------------------------------------------
# 27. Train scANVI
# ------------------------------------------------------------
scanvi_model.train(
    max_epochs=50,
    accelerator="gpu",
    devices=[0],
    n_samples_per_label=100,
    batch_size=512,
    early_stopping=True,
    early_stopping_patience=20,
    plan_kwargs={"lr": 0.001},
)

print("scANVI device:", scanvi_model.device)
scanvi_model.save(str(save_dir / "scanvi_model_backup"), overwrite=True,save_anndata=True)
scanvi_model = scvi.model.SCANVI.load(str(save_dir / "scanvi_model_backup"),adata=adata,accelerator="gpu")
# ------------------------------------------------------------
# 28. Get scANVI latent representation
# ------------------------------------------------------------
adata.obsm["X_scANVI"] = (scanvi_model.get_latent_representation())
# ------------------------------------------------------------
# 29. Predict cell type
# ------------------------------------------------------------
adata.obs["scanvi_prediction"] = (scanvi_model.predict(adata))
print("\nscANVI predictions:")
print(adata.obs.loc[adata.obs["tech"] == "Xenium","scanvi_prediction"].value_counts())
# ------------------------------------------------------------
# 30. Obtain prediction probabilities
# ------------------------------------------------------------
# soft=True 返回每个 cell 对每种 cell type 的概率
prediction_prob = scanvi_model.predict(adata,soft=True)
# 通常返回 pandas DataFrame
print(prediction_prob.head())
# 最大 probability
adata.obs["scanvi_confidence"] = (prediction_prob.max(axis=1).to_numpy())
# 第二高 probability
sorted_prob = np.sort(prediction_prob.to_numpy(),axis=1)
adata.obs["scanvi_second_probability"] = (sorted_prob[:, -2])
# top1 - top2
# margin 越大，说明 classification 越明确
adata.obs["scanvi_margin"] = (adata.obs["scanvi_confidence"]-adata.obs["scanvi_second_probability"])
# ============================================================
# PART D
# scANVI latent-space distance QC
# ============================================================
# ------------------------------------------------------------
# 31. Recalculate KNN in X_scANVI
# ------------------------------------------------------------
xenium_mask = (adata.obs["tech"] == "Xenium").to_numpy()
sn_mask = (adata.obs["tech"] == "SN_SEQ").to_numpy()
X_xenium_scanvi = (adata.obsm["X_scANVI"][xenium_mask])
X_sn_scanvi = (adata.obsm["X_scANVI"][sn_mask])

# 仅使用 snRNA reference 拟合
nn_scanvi = NearestNeighbors(
    n_neighbors=N_NEIGHBORS,
    algorithm="brute",
    metric="euclidean",
    n_jobs=1,
)
nn_scanvi.fit(X_sn_scanvi)

n_xenium_scanvi = X_xenium_scanvi.shape[0]

# 提前分配结果数组
distances_scanvi = np.empty(
    (n_xenium_scanvi, N_NEIGHBORS),
    dtype=np.float64,
)
indices_scanvi = np.empty(
    (n_xenium_scanvi, N_NEIGHBORS),
    dtype=np.intp,
)

# 每批 Xenium 查询全部 snRNA reference
with threadpool_limits(limits=1):
    for batch_no, start in enumerate(
        range(0, n_xenium_scanvi, BATCH_SIZE),
        start=1,
    ):
        stop = min(start + BATCH_SIZE, n_xenium_scanvi)

        distances_batch, indices_batch = nn_scanvi.kneighbors(
            X_xenium_scanvi[start:stop]
        )

        distances_scanvi[start:stop] = distances_batch
        indices_scanvi[start:stop] = indices_batch

        del distances_batch, indices_batch

        if (
            batch_no == 1
            or batch_no % 50 == 0
            or stop == n_xenium_scanvi
        ):
            print(
                f"scANVI KNN: {stop:,}/{n_xenium_scanvi:,} "
                f"({100 * stop / n_xenium_scanvi:.1f}%)",
                flush=True,
            )

print("Distance matrix:", distances_scanvi.shape, flush=True)
print("Index matrix:", indices_scanvi.shape, flush=True)

# ------------------------------------------------------------
# 32. Calculate final mean distance
# ------------------------------------------------------------
mean_distance_scanvi = (distances_scanvi.mean(axis=1))
xenium_ids = (adata.obs_names[xenium_mask])
adata.obs["mean_distance_scanvi"] = np.nan
adata.obs.loc[xenium_ids,"mean_distance_scanvi"] = mean_distance_scanvi

# ------------------------------------------------------------
# 33. Distance threshold
# ------------------------------------------------------------
# 和原代码相同思路：
#
# 去掉距离 snRNA reference 最远的约 5%

final_distance_threshold = np.percentile(
  mean_distance_scanvi,
  FINAL_DISTANCE_PERCENTILE
)

print("Final distance threshold:",final_distance_threshold)
# ------------------------------------------------------------
# 34. Define mapping QC
# ------------------------------------------------------------
xenium_confidence = (
  adata.obs.loc[
    xenium_ids,
    "scanvi_confidence"
  ].to_numpy()
)

mapping_pass = (
  (mean_distance_scanvi < final_distance_threshold)
  &
    (xenium_confidence >= MIN_SCANVI_CONFIDENCE)
)

adata.obs["mapping_pass"] = False

adata.obs.loc[
  xenium_ids,
  "mapping_pass"
] = mapping_pass

print("\nMapping QC:")
print(
  adata.obs.loc[
    xenium_ids,
    "mapping_pass"
  ].value_counts()
)

# ============================================================
# PART E
# Create final annotation
# ============================================================
# ------------------------------------------------------------
# 35. Final transferred cell type
# ------------------------------------------------------------
adata.obs["celltype_transfer"] = (adata.obs["scanvi_prediction"].astype(str))
# 对 QC 没通过的 Xenium cell
# 不强行赋予 cell type
adata.obs.loc[
  (
    (adata.obs["tech"] == "Xenium")
    &
      (~adata.obs["mapping_pass"])
  ),
  "celltype_transfer"
] = "Unknown"


# snRNA 保留原始 annotation
adata.obs.loc[
  adata.obs["tech"] == "SN_SEQ",
  "celltype_transfer"
] = (
  adata.obs.loc[
    adata.obs["tech"] == "SN_SEQ",
    "transfer_label"
  ].astype(str)
)


adata.obs["celltype_transfer"] = (adata.obs["celltype_transfer"].astype("category"))

# ------------------------------------------------------------
# 36. UMAP using scANVI
# ------------------------------------------------------------
sc.pp.neighbors(adata,use_rep="X_scANVI")
sc.tl.umap(adata)
# 将 AnnData 搬移至 GPU 显存
rsc.get.anndata_to_GPU(adata)
# GPU 加速构建邻域图、UMAP 和 Leiden 聚类
rsc.pp.neighbors(adata, use_rep="X_scANVI")
rsc.tl.umap(adata)
rsc.tl.leiden(adata, resolution=0.6, key_added="leiden")

# -----------------------------------------------------------
# 37. Plot integration
# ------------------------------------------------------------

sc.pl.umap(
  adata,
  color=[
    "tech",
    "celltype_transfer",
    "scanvi_confidence",
    "mean_distance_scanvi"
  ],
  ncols=1
)

model_dir = save_dir / ("scanvi_model_backup")
adata.write_h5ad(model_dir / "adata_scanvi.h5ad")
# ------------------------------------------------------------
# 38. Look only at Xenium
# ------------------------------------------------------------

xenium_mapped = (
  adata[
    adata.obs["tech"] == "Xenium"
  ]
  .copy()
)

print("\nFinal Xenium annotation:")
print(
  xenium_mapped.obs[
    "celltype_transfer"
  ].value_counts()
)

# ------------------------------------------------------------
# 39. Save useful KNN information
# ------------------------------------------------------------

# 最近的 10 个 snRNA labels
sn_labels_final = (
  adata.obs.loc[
    adata.obs["tech"] == "SN_SEQ",
    "celltype_transfer"
  ]
  .astype(str)
  .to_numpy()
)

# 最近邻 majority vote，用来和 scANVI prediction 比较

final_knn_labels, final_knn_fraction = knn_majority_vote(
    indices_scanvi,
    sn_labels_final,
)

xenium_mapped.obs["knn_celltype"] = pd.Categorical(
    final_knn_labels
)

xenium_mapped.obs["knn_vote_fraction"] = (
    final_knn_fraction
)

# ------------------------------------------------------------
# 40. Compare scANVI vs KNN
# ------------------------------------------------------------
xenium_mapped.obs["scanvi_knn_agree"] = (
  xenium_mapped.obs[
    "scanvi_prediction"
  ].astype(str)
  ==
    xenium_mapped.obs[
      "knn_celltype"
    ].astype(str)
)

print("\nscANVI vs KNN agreement:")

print(
  xenium_mapped.obs[
    "scanvi_knn_agree"
  ].value_counts(normalize=True)
)

# confusion matrix
comparison_table = pd.crosstab(
  xenium_mapped.obs["scanvi_prediction"],
  xenium_mapped.obs["knn_celltype"],
  normalize="index"
)

print(comparison_table)
# ------------------------------------------------------------
# 41. Final results
# ------------------------------------------------------------
print(
  xenium_mapped.obs[
    [
      "scanvi_prediction",
      "scanvi_confidence",
      "scanvi_margin",
      "knn_celltype",
      "knn_vote_fraction",
      "mean_distance_scanvi",
      "mapping_pass",
      "celltype_transfer"
    ]
  ].head(20)
)

# ------------------------------------------------------------
# 42. Optional save
# ------------------------------------------------------------
xenium_mapped.write_h5ad( "xenium_snRNA_scanvi_mapped.h5ad")
xenium.write_h5ad( "xenium_mapped.h5ad")
adata.write_h5ad("snRNA_xenium_scvi_scanvi_integrated.h5ad")
adata=sc.read("snRNA_xenium_scvi_scanvi_integrated.h5ad")
xenium=sc.read( "xenium_mapped.h5ad")
adata.write_h5ad("xenium_mapped.h5ad")
