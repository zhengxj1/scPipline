# %% 2.1  导入包与原始输入。按顺序执行各段，先核对 INPUT_H5AD
from copy import deepcopy
from pathlib import Path
from importlib import metadata
from tempfile import TemporaryDirectory
import colorsys
import json
import platform
import warnings
import zlib

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import squidpy as sq
from matplotlib.colors import is_color_like, to_hex
from scipy import sparse
from sklearn.cluster import MiniBatchKMeans
from sklearn.decomposition import PCA
from sklearn.metrics import silhouette_score
from sklearn.preprocessing import StandardScaler
from threadpoolctl import threadpool_limits

INPUT_H5AD = Path(
    "/media/jing/6925d280-b75f-4b1b-8820-c188dfe9f7cf/home/jing/ALL data/project/GNEC/6. Xenium/spanalysis/adata_sp20261024_subtypes_level6B.h5ad"
).expanduser()
OUT = INPUT_H5AD.parent / "neighbors_neighborhood" / "tumor_niche_step_by_step"
OUT_NICHE = OUT / "01_Niche_build"
TECH_KEY = "tech"
SAMPLE_KEY = "orig.ident"
CELLTYPE_KEY = "leiden2_l1"
RANDOM_SEED = 42


# %% 2.1a  读取细胞注释，统一坐标到 µm
XENIUM_SPATIAL_KEY, XENIUM_UM_PER_UNIT = "spatial", 1.0
COSMX_SPATIAL_KEY, COSMX_UM_PER_UNIT = "spatial_fov", 0.12  # 按实验元数据核对

# 只读上游文件。只保留 obs 和需要的空间坐标，避免载入完整表达矩阵。
adata_raw = ad.read_h5ad(INPUT_H5AD, backed="r")
try:
    obs = adata_raw.obs.copy()
    N = len(obs)
    if not N or not obs.index.is_unique or obs.index.isna().any() or obs.index.str.strip().isin([""]).any():
        raise ValueError("细胞 ID 必须非空且唯一")
    for col in [TECH_KEY, SAMPLE_KEY, CELLTYPE_KEY]:
        if col not in obs:
            raise KeyError(f"上游数据缺少 obs[{col!r}]")

    # 本轮重新计算。仅对 obs 的副本清理旧 CN 及邻居计数。
    old_cols = [c for c in obs if c == "NICHES" or c.startswith(("NICHES_", "n_neighbors_"))]
    obs = obs.drop(columns=old_cols)
    obs["celltype"] = pd.Categorical(
        obs[CELLTYPE_KEY].astype("string").str.strip().replace("", pd.NA).fillna("UNKNOWN").astype(str)
    )
    tech = obs[TECH_KEY].astype("string").str.strip().str.casefold()
    sample = obs[SAMPLE_KEY].astype("string").str.strip()
    if not tech.isin(["xenium", "cosmx"]).all() or sample.isna().any() or sample.eq("").any():
        raise ValueError("请检查平台名称和样本编号")

    xy_um = np.full((N, 2), np.nan, dtype=np.float64)
    for tech_name, key, scale in [
        ("xenium", XENIUM_SPATIAL_KEY, XENIUM_UM_PER_UNIT),
        ("cosmx", COSMX_SPATIAL_KEY, COSMX_UM_PER_UNIT),
    ]:
        m = tech.eq(tech_name).to_numpy(dtype=bool)
        if not m.any():
            continue
        if key not in adata_raw.obsm:
            raise KeyError(f"{tech_name} 缺少原始坐标 obsm[{key!r}]")
        raw = np.asarray(adata_raw.obsm[key])
        if raw.ndim != 2 or raw.shape[0] != N or raw.shape[1] < 2 or not np.isfinite(scale) or scale <= 0:
            raise ValueError(f"请核对 {key} 坐标维度和比例系数")
        xy_um[m] = raw[m, :2].astype(np.float64) * scale
        del raw
finally:
    adata_raw.file.close()
    del adata_raw

if not np.isfinite(xy_um).all():
    raise ValueError("空间坐标存在 NaN 或无穷大")
celltype_names = list(obs["celltype"].cat.categories)
print(f"{N:,} 个细胞，{len(celltype_names)} 种注释")
print(obs["celltype"].value_counts())
print("坐标范围 µm", xy_um.min(axis=0), xy_um.max(axis=0))


# %% 2.1b  按平台、样本、CosMx 局部 FOV 分区，创建全新的 adata_sp
COSMX_GLOBAL = False  # 仅已配准到同一全局坐标系时才可设为 True
COSMX_FOV_KEY = "fov"

partition = np.full(N, "GLOBAL", dtype=object)
cosmx_mask = tech.eq("cosmx").to_numpy(dtype=bool)
if cosmx_mask.any() and not COSMX_GLOBAL:
    fov = obs.loc[cosmx_mask, COSMX_FOV_KEY].astype("string").str.strip()
    if fov.isna().any() or fov.eq("").any():
        raise ValueError("CosMx 局部坐标必须有有效 FOV")
    partition[cosmx_mask] = fov.to_numpy()

group_table = pd.DataFrame({"tech": tech, "sample": sample, "partition": partition}, index=obs.index)
group_codes, _ = pd.factorize(pd.MultiIndex.from_frame(group_table), sort=False)
obs["spatial_group"] = pd.Categorical.from_codes(
    group_codes, categories=[f"G{i:06d}" for i in range(group_codes.max() + 1)]
)
obs["tech_std"] = pd.Categorical(tech)
obs["sample_std"] = pd.Categorical(sample)
obs["spatial_partition"] = pd.Categorical(partition)

adata_sp = ad.AnnData(obs=obs)
adata_sp.obsm["spatial_um"] = xy_um
print(adata_sp)
print(obs.groupby("spatial_group", observed=True).size().describe())


# %% 2.1c  项目分类配色。运行过第一部分时沿用 color_maping，空白内核载入原始 281 项
if "color_maping" not in globals():
    # fmt: off
    color_maping = {
        'ASCL1': '#E41A1C', 'ASCL2': '#984EA3', 'YAP1': '#377EB8',
        'NEUROD1': '#4DAF4A', 'GNEC': '#0073C2', 'TCGA_STAD': '#EFC000',
        'TCGA_Normal': '#008B45', 'NEC': '#0073C2', 'PRI': '#EFC000',
        'N': '#008B45', 'Stemness': '#EFC000', 'AC': '#008B45',
        'Epithelial': '#1f77b4', 'Stromal': '#ff7f0e', 'Fibroblast': '#ff7f0e',
        'Fibro': '#ff7f0e', 'Endothelial': '#9467bd', 'T_cell': '#2ca02c',
        'Myeloid': '#d62728', 'B_cell': '#8c564b', 'NK_cell': '#e377c2',
        'Neutrophil': '#882E72', 'Immune': '#3B3B3BFF', 'Mast': '#7f7f7f',
        'Pericyte': '#6a3d9a', 'Plasma': '#bcbd22', 'SMC': '#FFFF33',
        'Diffused': '#d62728', 'Intestinal': '#2ca02c', 'MIX': '#ff7f0e',
        'iCAF': '#d62728', 'NF': '#2ca02c', 'myoCAF': '#ff7f0e',
        'mCAF': '#1b5ba4', 'Cycling_CAF': '#2B3D26', 'Ambiguous': '#969696',
        'Unknown': '#D9D9D9', 'B_cell_Mature': '#845447', 'B_cell_Naïve': '#C49C94',
        'EC_Capillary': '#AC9CD2', 'EC_Venous': '#8172B2', 'EC_Arterial': '#4F2C91',
        'EC_Lymphatic': '#C7B5E3', 'EC_Cycling': '#9A41B2', 'CD4+ Tfh/Tph': '#91BF43',
        'CD8+ Tex': '#006D77', 'CD8+ Tem/Trm': '#1B9E77', 'Cycling T/NK': '#355C45',
        'NK cells': '#E377C2', 'Naive/Tcm': '#B2DF8A', 'Tregs': '#006D2C',
        'GPNMB_Mac': '#A50F15', 'LYVE1_Mac': '#D6604D', 'VCAN_Mono': '#F4A582',
        'MKI67_Myeloid': '#67000D', 'C1QC_TAM': '#CB181D', 'CD274_Mac': '#C51B7D',
        'FLT3_DC': '#762A83', 'Epithelial_cell': '#1f77b4', 'Epithelial cells': '#1f77b4',
        'Tumor_cell': '#246AB5', 'Tumor_cells': '#246AB5', 'Malignant': '#246AB5',
        'Malignant_cell': '#246AB5', 'Normal_epithelial': '#6BAED6', 'Neuroendocrine': '#0073C2',
        'NE': '#0073C2', 'non_NE': '#008B45', 'Epithelial_AC': '#008B45',
        'Epithelial_NEC': '#0073C2', 'Epithelial_Stemness': '#EFC000', 'TN': '#7F7F7F',
        'Stem_cell': '#EFC000', 'Cycling_Epithelial': '#08306B', 'EMT_epithelial': '#7E6BA1',
        'T': '#2ca02c', 'CD4_T': '#66A61E', 'CD8_T': '#1B9E77',
        'CD4_Tfh': '#91BF43', 'CD8_Tex': '#006D77', 'CD8_Tem_Trm': '#1B9E77',
        'Treg': '#006D2C', 'Tfh': '#91BF43', 'Tph': '#91BF43',
        'Trm': '#2D6A4F', 'CD8_Cytotoxic': '#008B8B', 'Cytotoxic_T': '#008B8B',
        'Cycling_T': '#00441B', 'NK': '#e377c2', 'NKT': '#DD3497',
        'B': '#8c564b', 'Naive_B': '#C49C94', 'B_cell_Naive': '#C49C94',
        'Memory_B': '#845447', 'Plasma_cell': '#bcbd22', 'Plasmablast': '#E6AB02',
        'IgA_Plasma': '#D9C31A', 'IgG_Plasma': '#9EAD22', 'Monocyte': '#EF6548',
        'Macrophage': '#C62828', 'TAM': '#B2182B', 'SPP1_TAM': '#B2182B',
        'GPNMB_Macrophage': '#A50F15', 'LYVE1_Macrophage': '#D6604D', 'C1QC_Macrophage': '#CB181D',
        'TREM2_TAM': '#7F0000', 'FCN1_Mono': '#EF6548', 'DC': '#9E0142',
        'cDC1': '#C51B7D', 'cDC2': '#DE77AE', 'pDC': '#9970AB',
        'mregDC': '#762A83', 'Mast_cell': '#7f7f7f', 'Neutrophils': '#882E72',
        'CAF': '#E67E22', 'Normal_fibroblast': '#2ca02c', 'apCAF': '#9467bd',
        'vCAF': '#00A087', 'pCAF': '#B17BA6', 'FAP_CAF': '#E76F51',
        'COL1A1_Fibro': '#F4A261', 'ACTA2_CAF': '#D95F02', 'CXCL12_CAF': '#E63946',
        'POSTN_CAF': '#B56576', 'Myofibroblast': '#E76F51', 'Smooth_muscle': '#FFFF33',
        'VSMC': '#D4C500', 'Pericytes': '#6a3d9a', 'EC': '#9467bd',
        'Arterial_EC': '#4F2C91', 'Venous_EC': '#8172B2', 'Capillary_EC': '#AC9CD2',
        'Lymphatic_EC': '#C7B5E3', 'Cycling_EC': '#9A41B2', 'Unassigned': '#BDBDBD',
        'Unclassified': '#BDBDBD', 'Other': '#BDBDBD', 'Doublet': '#444444',
        'External': '#984EA3', 'Internal': '#00A087', 'Primary': '#EFC000',
        'Primary_tumor': '#EFC000', 'Normal': '#008B45', 'Adjacent': '#66C2A5',
        'Adjacent_normal': '#66C2A5', 'Tumor': '#E41A1C', 'Metastasis': '#984EA3',
        'Metastatic': '#984EA3', 'LN': '#4DBBD5', 'Lymph_node': '#4DBBD5',
        'TDLN': '#00A087', 'Non_TDLN': '#8491B4', 'NET': '#4DAF4A',
        'MiNEN': '#984EA3', 'MANEC': '#984EA3', 'GAC': '#008B45',
        'STAD': '#008B45', 'SCNEC': '#0073C2', 'LCNEC': '#4DBBD5',
        'Diffuse': '#d62728', 'Intestinal_type': '#2ca02c', 'Mixed': '#ff7f0e',
        'MSI-H': '#D62728', 'MSI_H': '#D62728', 'MSIH': '#D62728',
        'MSI-L': '#F3B44B', 'MSS': '#1F77B4', 'dMMR': '#D62728',
        'pMMR': '#1F77B4', 'EBV': '#984EA3', 'MSI': '#D62728',
        'GS': '#4DAF4A', 'CIN': '#377EB8', 'CR': '#006D2C',
        'PR': '#33A02C', 'SD': '#EFC000', 'PD': '#D62728',
        'Responder': '#2CA02C', 'Non-responder': '#D62728', 'Non_responder': '#D62728',
        'Response': '#2CA02C', 'Nonresponse': '#D62728', 'R': '#2CA02C',
        'NR': '#D62728', 'Pre_treatment': '#1F77B4', 'Post_treatment': '#D62728',
        'Baseline': '#1F77B4', 'On_treatment': '#EFC000', 'Treated': '#D62728',
        'Untreated': '#1F77B4', 'ICB': '#0073C2', 'Non_ICB': '#BDBDBD',
        'I': '#E0ECF4', 'II': '#9EBCDA', 'III': '#8856A7',
        'IV': '#810F7C', 'Stage I': '#E0ECF4', 'Stage II': '#9EBCDA',
        'Stage III': '#8856A7', 'Stage IV': '#810F7C', 'Early': '#9EBCDA',
        'Advanced': '#810F7C', 'T1': '#EFF3FF', 'T2': '#BDD7E7',
        'T3': '#6BAED6', 'T4': '#2171B5', 'TX': '#BDBDBD',
        'N0': '#F7FCF5', 'N1': '#C7E9C0', 'N2': '#74C476',
        'N3': '#238B45', 'NX': '#BDBDBD', 'M0': '#74C476',
        'M1': '#D62728', 'MX': '#BDBDBD', 'G1': '#FEE8C8',
        'G2': '#FDBB84', 'G3': '#E34A33', 'G4': '#B30000',
        'Well': '#FEE8C8', 'Moderate': '#FDBB84', 'Poor': '#E34A33',
        'HER2+': '#C51B7D', 'HER2-': '#4A90C3', 'EBV+': '#984EA3',
        'EBV-': '#1F77B4', 'PD-L1+': '#D62728', 'PD-L1-': '#1F77B4',
        'Positive': '#D62728', 'Negative': '#1F77B4', 'High': '#D62728',
        'Low': '#1F77B4', 'Intermediate': '#EFC000', 'Alive': '#2CA02C',
        'Dead': '#D62728', 'Event': '#D62728', 'Censored': '#2CA02C',
        'Male': '#377EB8', 'Female': '#E377C2', 'Other/Unknown': '#BDBDBD',
        'Xenium': '#0073C2', 'CosMx': '#E64B35', 'CODEX': '#00A087',
        'Visium': '#7E6148', 'Visium_HD': '#B09C85', 'scRNA-seq': '#3C5488',
        'snRNA-seq': '#8491B4', 'Bulk_RNA': '#F39B7F', 'Tumor_core': '#B2182B',
        'Tumor_boundary': '#EF8A62', 'Tumor_edge': '#EF8A62', 'Invasive_margin': '#D6604D',
        'Intratumoral': '#D6604D', 'Peritumoral': '#4393C3', 'Normal_region': '#5AAE61',
        'Stromal_region': '#FDB863', 'Interface': '#9970AB', 'Necrosis': '#636363',
        'Perivascular': '#00A087', 'Immune_inflamed': '#1A9850', 'Immune_excluded': '#FDAE61',
        'Immune_desert': '#D73027', 'TLS': '#756BB1', 'Mature_TLS': '#54278F',
        'Immature_TLS': '#B3A2D5', 'CN_00': '#66C2A5', 'CN_01': '#FC8D62',
        'CN_02': '#8DA0CB', 'CN_03': '#E78AC3', 'CN_04': '#A6D854',
        'CN_05': '#FFD92F', 'CN_06': '#E5C494', 'CN_07': '#B3B3B3',
        'CN_08': '#1B5BA4', 'CN_09': '#E95217', 'CN_10': '#F7AB56',
        'CN_11': '#269C39', 'CN_12': '#8DC151', 'CN_13': '#DA000E',
        'CN_14': '#D0498A', 'CN_15': '#D3D6E8',
    }
    # fmt: on


# %% 2.2  Squidpy 逐个建立累计半径图，核对每张图的边数和孤立细胞数
RADII = np.array([20.0, 40.0, 60.0, 80.0])
if (RADII.ndim != 1 or not RADII.size or not np.isfinite(RADII).all()
        or (RADII % 1 != 0).any() or (np.diff(np.r_[0, RADII]) <= 0).any()):
    raise ValueError("半径须为严格递增的正整数，单位 µm")

graph_rows = []
for r in RADII:
    key = f"r{int(r)}um"
    print("建立空间图", key)
    if hasattr(sq.gr, "spatial_neighbors_radius"):
        sq.gr.spatial_neighbors_radius(
            adata_sp, radius=float(r), spatial_key="spatial_um",
            library_key="spatial_group", key_added=key, set_diag=False,
        )
    else:
        sq.gr.spatial_neighbors(
            adata_sp, radius=float(r), coord_type="generic", spatial_key="spatial_um",
            library_key="spatial_group", key_added=key, set_diag=False,
        )

    A = adata_sp.obsp[f"{key}_connectivities"].tocsr()
    D = adata_sp.obsp[f"{key}_distances"]
    A.sum_duplicates()
    A.eliminate_zeros()
    if A.shape != (N, N) or D.shape != A.shape or A.diagonal().any() or (A != A.T).nnz:
        raise ValueError(f"{key} 维度、自环或对称性异常")
    if A.nnz and (A.data.min() != 1 or A.data.max() != 1):
        raise ValueError(f"{key} 不是二值邻接图")
    if D.nnz and not 0 <= D.data.min() <= D.data.max() <= r + 1e-5:
        raise ValueError(f"{key} 存在超出半径的图边距离")

    # 按行分块核对边两端的分区，避免一次展开大图的全部边。
    for start in range(0, N, 8192):
        stop = min(start + 8192, N)
        neighbors = A.indices[A.indptr[start]:A.indptr[stop]]
        centers = np.repeat(group_codes[start:stop], np.diff(A.indptr[start:stop + 1]))
        if not np.array_equal(centers, group_codes[neighbors]):
            raise ValueError(f"{key} 存在跨分区连接")
    adata_sp.obsp[f"{key}_connectivities"] = A
    graph_rows.append([int(r), N, len(obs["spatial_group"].cat.categories),
                       A.nnz // 2, int((np.diff(A.indptr) == 0).sum())])

graph_qc = pd.DataFrame(graph_rows, columns=["radius_um", "n_cells", "n_spatial_groups", "n_edges", "n_isolated"])
adata_sp.uns["niche_graph_qc"] = graph_qc.copy()
print(graph_qc.to_string(index=False))


# %% 2.3  相邻累计图做差，计算每个中心细胞的四环组成
MIN_TOTAL_NEIGHBORS = 3
BLOCK_SIZE = 50_000  # 只控制内存。分块不会拆开邻居搜索范围。

codes = adata_sp.obs["celltype"].cat.codes.to_numpy()
if MIN_TOTAL_NEIGHBORS < 1 or BLOCK_SIZE < 1:
    raise ValueError('邻居阈值和分块大小必须为正数')
if (codes < 0).any():
    raise ValueError("存在未编码的细胞类型")
C, R = len(celltype_names), len(RADII)
onehot = sparse.csr_matrix(
    (np.ones(N, dtype=np.float32), (np.arange(N), codes)), shape=(N, C)
)
ring_names = [f"{int(lo)}_{int(hi)}um" for lo, hi in zip(np.r_[0, RADII[:-1]], RADII)]
ring_counts = np.zeros((N, R), dtype=np.int32)
X_neighborhood = np.zeros((N, R * C), dtype=np.float32)

for start in range(0, N, BLOCK_SIZE):
    rows = slice(start, min(start + BLOCK_SIZE, N))
    previous = 0
    for k, r in enumerate(RADII):
        A = adata_sp.obsp[f"r{int(r)}um_connectivities"]
        cumulative = (A[rows] @ onehot).toarray().astype(np.float32, copy=False)
        counts = cumulative - previous
        if (counts < 0).any():
            raise ValueError("累计邻居数随半径增大出现下降")
        totals = counts.sum(axis=1)
        ring_counts[rows, k] = totals
        # 非空环归一化到 1，空环保留初始化时的全零。
        np.divide(counts, totals[:, None], out=X_neighborhood[rows, k*C:(k+1)*C],
                  where=totals[:, None] > 0)
        previous = cumulative

feature_names = [f"{ct}__{ring}" for ring in ring_names for ct in celltype_names]
adata_sp.obsm["X_niche_features"] = X_neighborhood
adata_sp.uns["niche_feature_names"] = feature_names
for i, ring in enumerate(ring_names):
    adata_sp.obs[f"n_neighbors_{ring}"] = ring_counts[:, i]
adata_sp.obs["n_neighbors_total"] = ring_counts.sum(axis=1)
valid = adata_sp.obs["n_neighbors_total"].to_numpy() >= MIN_TOTAL_NEIGHBORS
adata_sp.obs["NICHES_eligible"] = valid

sums = X_neighborhood.reshape(N, R, C).sum(axis=2)
if not np.allclose(sums, ring_counts > 0, atol=1e-5):
    raise ValueError("请检查空环和非空环比例和")
if not np.array_equal(ring_counts.sum(axis=1), np.diff(A.indptr)):
    raise ValueError("四环计数之和与最大半径邻接图不一致")
print("各环", ring_names)
print("邻域特征矩阵", X_neighborhood.shape, "有效中心细胞", int(valid.sum()), "/", N)


# %% 2.4  在训练子集拟合标准化和 PCA，分块投影所有有效中心
TRAIN_MAX_CELLS = 100_000
PCA_COMPONENTS = 25

chosen = np.flatnonzero(valid)
rng = np.random.default_rng(RANDOM_SEED)
train = rng.choice(len(chosen), size=min(len(chosen), TRAIN_MAX_CELLS), replace=False)
n_pcs = min(PCA_COMPONENTS, X_neighborhood.shape[1], len(train) - 1)
if n_pcs < 2:
    raise ValueError("有效中心或邻域特征数量不足，无法拟合 PCA")

# train 是 chosen 内部的位置，chosen[train] 才是原始细胞行号。
X_train = X_neighborhood[chosen[train]]
scaler = StandardScaler().fit(X_train)
if not np.any(scaler.var_ > 0):
    raise ValueError("邻域特征无变异，无法建立 Niche")
pca = PCA(n_components=n_pcs, svd_solver="randomized", random_state=RANDOM_SEED)
pca.fit(scaler.transform(X_train))
del X_train

PCs = np.empty((len(chosen), n_pcs), dtype=np.float32)
for start in range(0, len(chosen), BLOCK_SIZE):
    rows = slice(start, start + BLOCK_SIZE)
    PCs[rows] = pca.transform(scaler.transform(X_neighborhood[chosen[rows]]))
print(f"PCA 保留 {n_pcs} 维，累计解释方差 {pca.explained_variance_ratio_.sum():.3f}")


# %% 2.4b  Elbow 与 Silhouette 评估。只需固定 K 时可将 K_CANDIDATES 改为 []
K_CANDIDATES = list(range(1, 20))
SILHOUETTE_MAX_CELLS = 1000

# 重跑本段仍抽到相同评估细胞，延续源代码先抽训练集、再抽评估集的随机序列。
eval_n = min(SILHOUETTE_MAX_CELLS, len(chosen))
eval_pos = deepcopy(rng).choice(len(chosen), size=eval_n, replace=False)
K_results = []
with threadpool_limits(limits=2):
    for k_test in K_CANDIDATES:
        if not 1 <= k_test <= len(train):
            continue
        model_test = MiniBatchKMeans(n_clusters=k_test, random_state=RANDOM_SEED, batch_size=2048, n_init=3)
        model_test.fit(PCs[train])
        sil = np.nan
        if 2 <= k_test < eval_n:
            eval_labels = model_test.predict(PCs[eval_pos])
            if 2 <= len(np.unique(eval_labels)) < eval_n:
                sil = float(silhouette_score(PCs[eval_pos], eval_labels))
        K_results.append({"K": k_test, "inertia": model_test.inertia_, "silhouette": sil})

K_evaluation = pd.DataFrame(K_results, columns=["K", "inertia", "silhouette"]).sort_values("K")
adata_sp.uns["niche_k_evaluation"] = K_evaluation.copy()
print(K_evaluation.to_string(index=False))


# %% 2.5  在全部有效中心上生成 NICHES。仅调整 K 时从本段开始重跑
K_ALL = 8
if not 2 <= K_ALL < len(chosen):
    raise ValueError("K 至少为 2，且必须小于有效细胞数")
if not adata_sp.obs_names.equals(obs.index) or not np.array_equal(
    chosen, np.flatnonzero(adata_sp.obs["NICHES_eligible"].to_numpy())
):
    raise ValueError("细胞顺序或纳入条件发生变化，请从输入重新运行")

km = MiniBatchKMeans(n_clusters=K_ALL, random_state=RANDOM_SEED, batch_size=2048, n_init=10)
with threadpool_limits(limits=2):
    labels = km.fit_predict(PCs)
if len(np.unique(labels)) != K_ALL:
    raise ValueError("出现空簇，请核查特征和 K。本段不自动改变 K")

niche_codes = np.full(N, -1, dtype=np.int32)
niche_codes[chosen] = labels
niche_names = [f"CN_{i:02d}" for i in range(K_ALL)]
adata_sp.obs["NICHES"] = pd.Categorical.from_codes(niche_codes, categories=niche_names)
adata_sp.uns["niche_kmeans_centers"] = km.cluster_centers_

# 颜色只用于展示。按实际类别顺序写入 AnnData，原始注释及 CN 编号保持不变。
color_keys = {str(k).strip().casefold(): k for k in color_maping}
if len(color_keys) != len(color_maping):
    raise ValueError("请核对 color_maping 中仅大小写或空白不同的重复键")
for col in ["celltype", "NICHES"]:
    colors = []
    for label in adata_sp.obs[col].cat.categories:
        key = label.strip().casefold()
        if key not in color_keys:
            if globals().get("STRICT_COLORS", False):
                raise KeyError(f"请在 color_maping 中确认 {label} 的颜色")
            # 新类别沿用第一部分的稳定建议色，避免类别顺序改变颜色。
            code = zlib.crc32(key.encode("utf-8"))
            hue = (code % 3600) / 3600
            lightness = .40 + ((code >> 20) % 20) / 100
            saturation = .43 + ((code >> 13) % 19) / 100
            color_maping[label] = to_hex(colorsys.hls_to_rgb(hue, lightness, saturation))
            color_keys[key] = label
            if "_auto_color_labels" in globals():
                globals()["_auto_color_labels"].add(label)
            warnings.warn(f"请确认 {label} 的暂定色 {color_maping[label]}")
        color = color_maping[color_keys[key]]
        if not is_color_like(color):
            raise ValueError(f"无效色值 {label} {color}")
        colors.append(color)
    adata_sp.uns[f"{col}_colors"] = colors

print(adata_sp.obs["NICHES"].value_counts(dropna=False))


# %% 2.6  核对每个 CN 的细胞数，保存空间对象与参数
assigned = adata_sp.obs["NICHES"].notna().to_numpy()
if not np.array_equal(assigned, valid) or adata_sp.obs["NICHES"].nunique() != K_ALL:
    raise ValueError("当前 CN 数或中心细胞与聚类设置不一致，请检查 2.3–2.5")
cluster_sizes = pd.DataFrame({
    "NICHES": niche_names + ["Unassigned"],
    "n_cells": [*np.bincount(labels, minlength=K_ALL), int((~assigned).sum())],
})
print(cluster_sizes.to_string(index=False))

# PCs 的行号对应 chosen。写入 obsm 时恢复全体细胞顺序，未分配中心保留 NaN。
adata_sp.obsm["X_niche_pca"] = np.full((N, n_pcs), np.nan, dtype=np.float32)
adata_sp.obsm["X_niche_pca"][chosen] = PCs
adata_sp.uns["niche_pca"] = {
    "mean": scaler.mean_, "scale": scaler.scale_, "center": pca.mean_, "components": pca.components_
}
adata_sp.uns["niche_run"] = dict(
    source=str(INPUT_H5AD.resolve()), n_input=N, seed=RANDOM_SEED,
    tech_key=TECH_KEY, sample_key=SAMPLE_KEY, celltype_key=CELLTYPE_KEY,
    spatial_unit="um", xenium_key=XENIUM_SPATIAL_KEY, xenium_scale=XENIUM_UM_PER_UNIT,
    cosmx_key=COSMX_SPATIAL_KEY, cosmx_scale=COSMX_UM_PER_UNIT,
    cosmx_fov_key=COSMX_FOV_KEY, cosmx_global=COSMX_GLOBAL,
    radii_um=RADII.astype(int).tolist(), min_total_neighbors=MIN_TOTAL_NEIGHBORS,
    n_eligible=int(valid.sum()), empty_ring_rule="zero", include_self=False,
    train_n=len(train), eval_n=eval_n, n_pcs=n_pcs, pca_seed=RANDOM_SEED,
    k_candidates=K_evaluation["K"].tolist(), pca_variance_ratio=pca.explained_variance_ratio_.tolist(),
    k=K_ALL, kmeans_seed=RANDOM_SEED, kmeans_n_init=km.n_init,
    kmeans_batch_size=km.batch_size, fit_n=len(labels),
)
packages = ["squidpy", "anndata", "numpy", "pandas", "scikit-learn", "scipy",
            "matplotlib", "numba", "threadpoolctl", "h5py"]
versions = {"python": platform.python_version(), **{p: metadata.version(p) for p in packages}}
adata_sp.uns["niche_versions"] = versions
report = dict(versions=versions, settings=adata_sp.uns["niche_run"],
              n_assigned=int(assigned.sum()), n_unassigned=int((~assigned).sum()),
              n_spatial_groups=obs["spatial_group"].nunique())

# 同一路径重跑会更新同名结果。保留不同 K 的结果时，先把 OUT_NICHE 指向新目录。
OUT_NICHE.mkdir(parents=True, exist_ok=True)
GRAPH_FILE = OUT_NICHE / ("tumor_spatial_graphs_" + "_".join(map(str, RADII.astype(int))) + "um.h5ad")
if GRAPH_FILE.resolve() == INPUT_H5AD.resolve():
    raise ValueError("输出不能覆盖上游输入文件")

# 临时文件写完后再替换结果，避免写入中断破坏上一份 H5AD。
with TemporaryDirectory(dir=OUT_NICHE) as folder:
    temp_file = Path(folder) / GRAPH_FILE.name
    if hasattr(getattr(ad, "settings", None), "allow_write_nullable_strings"):
        with ad.settings.override(allow_write_nullable_strings=True):
            adata_sp.write_h5ad(temp_file, compression="gzip")
    else:
        adata_sp.write_h5ad(temp_file, compression="gzip")
    with h5py.File(temp_file, "r") as saved:
        if "obs/NICHES" not in saved or saved["obsm/X_niche_features"].shape != (N, R*C):
            raise IOError("空间对象写入不完整")
    temp_file.replace(GRAPH_FILE)

graph_qc.to_csv(OUT_NICHE / "graph_qc.csv", index=False)
K_evaluation.to_csv(OUT_NICHE / "NICHES_K_elbow_silhouette.csv", index=False)
cluster_sizes.to_csv(OUT_NICHE / "NICHES_cluster_sizes.csv", index=False)
GRAPH_FILE.with_suffix(".json").write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
print("已保存", GRAPH_FILE)

