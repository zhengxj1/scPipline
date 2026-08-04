import diopy
import scanpy as sc
import numpy as np 
import pandas as pd 
from glob import glob
import re
import seaborn as sns
import matplotlib.pyplot as plt 
from tqdm import tqdm
import os
from collections import Counter
import time
import cosg as cosg
%matplotlib inline
import pickle
from scipy.stats import median_abs_deviation as mad
import scipy
import rapids_singlecell as rsc
import scvi

np.object = object
np.bool = bool
np.int = int
np.float = float

sc.pp.filter_cells(adata, min_genes=200)
sc.pp.filter_genes(adata, min_cells=30)
sc.pp.calculate_qc_metrics(adata, inplace=True)
sc.pl.highest_expr_genes(adata, n_top=20 )
adata
adata.X.max()
print(adata.X.sum(axis=1)[:100])

sc.set_figure_params(
    scanpy=True, 
    dpi=150,             # 屏幕显示清晰度
    dpi_save=300,        # 保存图片的高清度 (出版要求)
    frameon=False,       # 【关键】去掉丑陋的方框
    vector_friendly=True,# 方便后期在 AI 里编辑
    fontsize=12,
    facecolor='white'    # 避免背景是透明的
)

os.makedirs("1-DataPre",exist_ok=True)
adata.write('./1-DataPre/adata_raw.h5ad')
adata=sc.read('./1-DataPre/adata_raw.h5ad')

#%%Quality Control
# mitochondrial genes, "MT-" for human, "Mt-" for mouse
sc.settings.figdir = 'qc'
adata.var["mt"] = adata.var_names.str.startswith("MT-")
# ribosomal genes
adata.var["ribo"] = adata.var_names.str.startswith(("RPS", "RPL"))
# hemoglobin genes
adata.var["hb"] = adata.var_names.str.contains("^HB[^(P)]")
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt", "ribo", "hb"], inplace=True, log1p=False)
if not os.path.isdir('qc'):
    os.mkdir('qc')
sc.pl.violin(adata,keys=['n_genes_by_counts','total_counts'],groupby='orig.ident',save='_vlnplot1.png')
sc.pl.violin(adata,keys=['pct_counts_mt','pct_counts_ribo','pct_counts_hb'],groupby='orig.ident',save='_vlnplot2.png')
sc.pl.scatter(adata,x='total_counts', y='n_genes_by_counts',color='orig.ident',legend_loc='none',save='scatter.pdf')
sc.pl.highest_expr_genes(adata,n_top=20,show = False,save='TOP20_most_expressed_gene.pdf')

def basic_qc(adata):
    print('过滤前：',adata.shape)
    adata = adata[adata.obs.n_genes_by_counts < 7500, :]
    adata = adata[adata.obs.pct_counts_mt < 20, :]
    adata = adata[adata.obs.pct_counts_ribo > 3, :]
    adata = adata[adata.obs.pct_counts_ribo < 60, :]
    adata = adata[adata.obs.pct_counts_hb < 1, :]
    print('过滤后：',adata.shape)
    # 可视化过滤后的结果
    sc.pl.violin(adata,keys=['n_genes_by_counts','total_counts'],groupby='orig.ident',show = False)
    plt.savefig('qc/vlnplot1_filtered.pdf')
    sc.pl.violin(adata,keys=['pct_counts_mt','pct_counts_rp','pct_counts_hb'],groupby='orig.ident',show = False)
    plt.savefig('qc/vlnplot2_filtered.pdf')
    adata.write('./1-DataPre/qc/adata_qc.h5ad')
    return adata

adata=basic_qc(adata)

#%%Doublet detection####
sc.pp.scrublet(adata, batch_key="orig.ident")

#%%Normalization####
adata.layers["counts"] = adata.X.copy()
# Normalizing to median total counts
sc.pp.normalize_total(adata)
# Logarithmize the data
sc.pp.log1p(adata)
s_genes = [
"MCM5", "PCNA", "TYMS", "FEN1", "MCM2", "MCM4", "RRM1",
"UNG", "GINS2", "MCM6", "CDCA7", "DTL", "PRIM1", "UHRF1",
"HELLS", "RFC2", "RPA2", "NASP", "RAD51AP1", "GMNN", "WDR76",
"SLBP", "CCNE2", "UBR7", "POLD3", "MSH2", "ATAD2", "RAD51",
"RRM2", "CDC45", "CDC6", "EXO1", "TIPIN", "DSCC1", "BLM",
"CASP8AP2", "USP1", "CLSPN", "POLA1", "CHAF1B", "BRIP1", "E2F8"]
g2m_genes = [
"HMGB2", "CDK1", "NUSAP1", "UBE2C", "BIRC5", "TPX2", "TOP2A", "NDC80",
"CKS2", "NUF2", "CKS1B", "MKI67", "TMPO", "CENPF", "TACC3", "SMC4",
"CCNB2", "CKAP2L", "CKAP2", "AURKB", "BUB1", "KIF11", "ANP32E", "TUBB4B",
"GTSE1", "KIF20B", "HJURP", "CDCA3", "CDC20", "TTK", "CDC25C", "KIF2C",
"RANGAP1", "NCAPD2", "DLGAP5", "CDCA2", "CDCA8", "ECT2", "KIF23", "HMMR",
"AURKA", "PSRC1", "ANLN", "LBR", "CKAP5", "CENPE", "CTCF", "NEK2",
"G2E3", "GAS2L3", "CBX5", "CENPA"]
sc.tl.score_genes_cell_cycle(adata, s_genes=s_genes, g2m_genes=g2m_genes)
    
adata.raw = adata
sc.pp.highly_variable_genes(adata, n_top_genes=2000, batch_key="orig.ident")
sc.pl.highly_variable_genes(adata)
adata.layers["scaled"] = adata.X.toarray()
sc.pp.regress_out(adata, ["total_counts", "pct_counts_mt"], layer="scaled")
adata_hvg = adata[:, adata.var.highly_variable].copy()
sc.pp.scale(adata_hvg, max_value=10, layer="scaled")
adata_hvg.write('./1-DataPre/adata_hvg.h5ad')
adata_hvg=sc.read('./1-DataPre/adata_hvg.h5ad')

#%%Dimensionality Reduction and Nearest neighbor graph construction and visualization
sc.pp.pca(adata_hvg, layer="scaled", svd_solver="arpack")
sc.pl.pca_variance_ratio(adata_hvg, n_pcs=50, log=True)
sc.pl.pca(
    adata_hvg,
    color=["orig.ident", "orig.ident", "pct_counts_mt", "pct_counts_mt"],
    dimensions=[(0, 1), (2, 3), (0, 1), (2, 3)],
    ncols=2,
    size=2,
)
sc.pp.neighbors(adata_hvg)
sc.tl.umap(adata_hvg)
# 传回 PCA 坐标
adata.obsm['X_pca'] = adata_hvg.obsm['X_pca']
# 传回 UMAP 坐标
adata.obsm['X_umap'] = adata_hvg.obsm['X_umap']
# 传回邻接矩阵信息（绘图和轨迹分析需要）
adata.uns['neighbors'] = adata_hvg.uns['neighbors']
adata.obsp['distances'] = adata_hvg.obsp['distances']
adata.obsp['connectivities'] = adata_hvg.obsp['connectivities']

sc.settings.figdir = 'intergrate'
sc.pl.umap(adata,color="orig.ident",size=2)
sc.pl.umap(adata, color = ['orig.ident','Platform','tech'],save="_orig.pdf",title="Orig.ident")
 
#%%Integrating data
os.mkdir('intergrate')

def signature_score_robust(adata, genes, score_name='score'):
    """
    模拟 R 中的 signatureScore_zscore_robust
    公式: z = (x - median) / (0.5 * std + 0.5 * mad)
    """
    # 过滤不在矩阵中的基因
    valid_genes = [g for g in genes if g in adata.var_names]
    
    # 提取表达矩阵 (假设已经过 log 标准化)
    mtx = adata[:, valid_genes].X.toarray() if scipy.sparse.issparse(adata.X) else adata[:, valid_genes].X
    
    def rzscore(x):
        std_val = np.std(x)
        mad_val = mad(x)
        sd_robust = std_val / 2 + mad_val / 2
        if sd_robust <= 0:
            return x - np.median(x)
        return (x - np.median(x)) / sd_robust

    # 对每个基因进行鲁棒 Z-score 转换
    z_mtx = np.apply_along_axis(rzscore, 0, mtx)
    # 计算细胞平均分
    scores = np.mean(z_mtx, axis=1)
    adata.obs[score_name] = scores
    return adata

# --- 模块二：Gini 系数计算 (用于过滤病人特异基因) ---
def calculate_gini(x):
    """计算数组的基尼系数"""
    # 将 pandas Series 转换为 numpy array
    # 使用 .values 获取数据，它本质上就是 1D 的，不需要 flatten
    array = np.array(x).astype(float) 
    
    if np.amin(array) < 0:
        array -= np.amin(array)
    
    array += 0.0000001 # 避免除以 0
    array = np.sort(array)
    n = array.shape[0]
    index = np.arange(1, n + 1)
    
    # 基尼系数计算公式
    return ((np.sum((2 * index - n - 1) * array)) / (n * np.sum(array)))

def run_harmony(adata, batch_key, n_neighbors=15, n_pcs=30):
    sc.external.pp.harmony_integrate(adata,key=batch_key)
    sc.pp.neighbors(adata, n_neighbors=n_neighbors,n_pcs=n_pcs,use_rep='X_pca_harmony')
    sc.tl.umap(adata)
    return adata


def run_bbknn(adata, batch_key, n_neighbors=15, n_pcs=30):
    sc.external.pp.bbknn(
        adata, 
        batch_key=batch_key,
        n_pcs=n_pcs,
        neighbors_within_batch=n_neighbors  # 设置每个批次内的邻居数
    )
    sc.tl.umap(adata) 
    adata.write('intergrate/adata_bbknn.h5ad')   
    return adata

##patient specicfic gene
patient_expr = pd.DataFrame(index=adata.var_names)
for pt in adata.obs['orig.ident'].unique():
    patient_expr[pt] = np.ravel(adata[adata.obs['orig.ident'] == pt].X.sum(axis=0))

gini_scores = patient_expr.apply(calculate_gini, axis=1)
pt_specific_genes = gini_scores[gini_scores > 0.8].index.tolist()

##other gene
var_regex = (
    r"TR[ABDG][VDJ]|^IG[HJKL]|^HLA-|"  # 免疫重排与多态性
    r"^MT-|^RP[SL]|^HB[AB]|"           # 线粒体、核糖体、血红蛋白
    r"^AC[0-9]|^AL[0-9]|^AP[0-9]|"     # 无名克隆 (BAC/PAC)
    r"^BX[0-9]|^FP[0-9]|^LINC[0-9]|"   # 其他测序中心克隆与泛表达 LincRNA
    r"PLCG2"                           # 特定排除基因
)
# 识别匹配正则的基因
blacklist_mask = adata.var_names.str.contains(var_regex, regex=True)
# 识别应激基因 (你提供的 stress_sig 列表)
stress_genes = ["JUNB", "JUN", "FOS", "FOSB", "DNAJB1", "HSPA1A", "HSPA1B", "CXCL8", 
                "CXCL1", "HMOX1", "SAT1", "SOD2", "CXCL3", "AKR1C1", "GAPDH", "TXN", 
                "CXCL2", "EDNRB", "MEDAG", "CD59", "EIF5A", "CLEC2B", "TXNRD1", "TPI1", 
                "SERPINE1", "SLC43A3", "PRDX1", "PGAM1", "WTAP", "ADRM1", "EIF3I", 
                "PRELID1", "RAD23A", "TUBB", "PSMB2", "ATP1A1", "MPZL1", "NEAT1", 
                "PIM3", "AKR1C2", "HSPA5"]
stress_mask = adata.var_names.isin(stress_genes)

sc.pp.highly_variable_genes(adata, n_top_genes=3000, subset=False, batch_key="orig.ident")
# 剔除那些高基尼系数的基因
adata.var['highly_variable'] = (
    adata.var['highly_variable'] &    # 必须原本是高变基因
    ~blacklist_mask &                 # 且不在正则黑名单中
    ~stress_mask &                    # 且不是应激基因
    ~adata.var_names.isin(pt_specific_genes) # 且不是病人特异基因
)
print(f"剔除样本特异基因后，剩余 HVG 数量: {adata.var['highly_variable'].sum()}")
# 提取过滤后的高变基因数据
adata_hvg = adata[:, adata.var.highly_variable].copy()
sc.pp.scale(adata_hvg, max_value=10)
sc.tl.pca(adata_hvg, svd_solver='arpack')

#bbknn
batch_key = "orig.ident"
adata_hvg=run_bbknn(adata_hvg,batch_key=batch_key)
adata.obsm['X_umap_bbknn'] = adata_hvg.obsm['X_umap'].copy()
adata.uns['neighbors_bbknn'] = adata_hvg.uns['neighbors'].copy()
adata_hvg.write('./1-DataPre/intergrate/adata_bbknn_hvg.h5ad')

#harmony
batch_key = ["orig.ident"]
adata_hvg = run_harmony(adata_hvg, batch_key=batch_key)
sc.pl.umap(adata_hvg,color=['orig.ident', 'Platform'])
adata.obsm['X_pca_harmony'] = adata_hvg.obsm['X_pca_harmony'].copy()
adata.obsm['X_umap_harmony'] = adata_hvg.obsm['X_umap'].copy()
# 查看 Harmony 的结果
sc.pl.embedding(adata, basis='X_umap_harmony', color=['orig.ident', 'batch1', 'batch2'], title='Harmony Integration')
# 查看 BBKNN 的结果
sc.pl.embedding(adata, basis='X_umap_bbknn',  color=['orig.ident', 'batch1', 'batch2'], title='BBKNN Integration')

#sure intergration method,such as harmony
resolutions = [0.1]
for res in resolutions:
    key_name = f'leiden_{res}'
    sc.tl.leiden(adata_hvg, resolution=res, key_added=key_name)
    # 可视化每个分辨率的结果
    sc.pl.umap(adata_hvg, color=key_name, 
               title=f"Leiden Resolution {res}", 
               show=False, save=f"_leiden_{res}.png")

# 5. 将结果传回原始 adata (可选)
for res in resolutions:
    adata.obs[f'leiden_harmony_{res}'] = adata_hvg.obs[f'leiden_{res}']

# 1.SCVI
adata_for_scvi = adata[:, adata.var.highly_variable].copy()
# 2. 设置 scVI 运行环境
# 指定 'orig.ident' 作为批次键，解决 52 个样本间的差异 
# 如果想进一步消除平台差异，可以同时指定 'Platform' 
scvi.model.SCVI.setup_anndata(adata_for_scvi, batch_key="orig.ident")
model = scvi.model.SCVI(adata_for_scvi, n_layers=2, n_latent=10, gene_likelihood="nb")
# 4. 训练模
# 如果有 GPU，设置 accelerate=True。在大数据集上建议增加训练轮数
model.train(max_epochs=None, check_val_every_n_epoch=1)
adata.obsm["X_scVI"] = model.get_latent_representation()
# 6. 基于 scVI 空间计算邻居和 UMAP
# 这里的 n_neighbors 调大（如 50-100）可以让宏观结构（NEC/AC/Stemness）更聚拢
sc.pp.neighbors(adata, use_rep="X_scVI", n_neighbors=50)
sc.tl.umap(adata) # min_dist 较小时，群内部会更紧凑
sc.pl.umap(adata) 
sc.tl.leiden(adata, resolution=0.1) #


# 保存最终结果
adata.X=adata.layers["counts"].copy()
os.makedirs('./1-DataPre/intergrate', exist_ok=True)
adata_hvg.write('./1-DataPre/intergrate/adata_harmony_hvg.h5ad')
adata_hvg=sc.read('./1-DataPre/intergrate/adata_harmony_hvg.h5ad')
adata.write('./1-DataPre/intergrate/adata_harmony_bbknn.h5ad')
sc.pl.embedding(adata, basis='X_umap_harmony', color=['orig.ident', 'Platform', 'tech'], title='Harmony Integration')
sc.pl.embedding(adata, basis='X_umap_bbknn', color=['orig.ident', 'Platform', 'tech'], title='BBKNN Integration')
adata=sc.read('./1-DataPre/intergrate/adata_harmony_bbknn.h5ad')

#%%
adata.obsm['X_umap'] = adata.obsm['X_umap_harmony']
sc.pl.umap(adata, color = ['leiden_harmony_0.1'],save="_celltypes.pdf",title="Celltypes")
adata.obs["leiden"] = adata.obs["leiden_harmony_0.1"].copy()
sc.tl.rank_genes_groups(adata, "leiden", mask_var="highly_variable", method="t-test")
sc.pl.rank_genes_groups(adata, n_genes=25, sharey=False)
with pd.option_context('display.max_rows', 50, 'display.max_columns', None):
    display(pd.DataFrame(adata.uns["rank_genes_groups"]["names"]).head(50))
    
pd.DataFrame(adata.uns["rank_genes_groups"]["names"]).head(20)
qc_summary = adata.obs.groupby('leiden_harmony_0.1')[['pct_counts_mt', 'n_genes_by_counts']].mean()
print(qc_summary)

