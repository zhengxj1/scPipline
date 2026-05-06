import scanpy as sc
import matplotlib.pyplot as plt
from matplotlib import rc_context
import pandas as pd
import numpy as np
from matplotlib import rcParams


# 1. 设置绘图参数
sc.set_figure_params(
    scanpy=True, 
    dpi=100,               # 屏幕显示：刚好
    dpi_save=300,          # 保存质量：出版级
    vector_friendly=True,  # 重点：防止 PDF 导出后卡顿
    fontsize=12,           # 字体：适中，AI里好调
    figsize=(5, 5),        # 尺寸：正方形，美观
    format='pdf',          # 默认保存为 pdf 矢量图
    facecolor='white',     # 背景：纯白
    ipython_format='retina'# 高清渲染
)


batch_key="majority_voting"
def setlevel(adata, batch_key, min_cells=10):
    celltype_counts = adata.obs[batch_key].value_counts()
    ordered_celltypes = celltype_counts.sort_values(ascending=False).index.tolist()
    adata.obs[batch_key] = pd.Categorical(adata.obs[batch_key], categories=ordered_celltypes, ordered=True)
    return adata
adata=setlevel(adata, "maintype")

marker_genes
result_file="osteosarcomaall.h5ad"
adata=sc.read(result_file)

Cal_col=color_mapping

sc.pl.umap(adata, color = ['orig.ident'],save="_orig.pdf",title="Orig.ident")


sc.pl.umap(adata, color = ['level3'],save="_celltypes.pdf",title="Celltypes",palette=Cal_col)

rcParams['figure.figsize']=(3,3)
sc.pl.umap(adata, color = ['maintype'],save="_celltypes.pdf",title="Celltypes",palette=Cal_col)

marker_genes_to_keep = [gene for gene in marker_genes if gene in adata.raw.var_names]
marker_genes=marker_genes_to_keep
rcParams['figure.figsize']=(5,5)
sc.pl.dotplot(adata, marker_genes, groupby='celltypes', use_raw=True, save='celltypes.pdf')
sc.pl.stacked_violin(adata, marker_genes, groupby='celltypes', use_raw=True,swap_axes=False,save="_celltypes.pdf")
sc.pl.tracksplot(adata, marker_genes, groupby='celltypes',use_raw=True, save="_celltypes.pdf")
sc.pl.heatmap(adata, marker_genes, groupby='celltypes', use_raw=True,cmap='RdBu_r', dendrogram=False,save="_heatmap.pdf")
sc.pl.matrixplot(adata, marker_genes, 'celltypes', dendrogram=True, use_raw=True,colorbar_title='mean z-score', layer='scaled', vmin=-2, vmax=2, cmap='RdBu_r')

os.makedirs("figures/feature/")
sc.settings.figdir="figures/feature/"
if not os.path.exists(sc.settings.figdir):
    os.makedirs(sc.settings.figdir)
    
for gene in marker_genes:
    # 1. 检查是否存在
    if gene not in adata.var_names and (adata.raw is None or gene not in adata.raw.var_names):
        continue
    
    # 2. 原地解决冲突：改名
    has_conflict = gene in adata.obs.columns
    if has_conflict:
        # 将 obs 里的同名列临时改名，几乎不耗时
        adata.obs.rename(columns={gene: f"{gene}_tmp_obs"}, inplace=True)

    try:
        # 3. 绘图（此时 obs 里已经没有这个名字了，Scanpy 只能去 var/raw 找）
        sc.pl.umap(
            adata, 
            color=gene, 
            use_raw=True, 
            show=False, 
            frameon=False, 
            title=gene,
            save=f"_{gene}.png"
        )
        print(f"⚡ 快速保存完成: {gene}")

    except Exception as e:
        print(f"❌ 错误 {gene}: {e}")
    
    finally:
        # 4. 还原现场
        if has_conflict:
            adata.obs.rename(columns={f"{gene}_tmp_obs": gene}, inplace=True)

    

        
#热图
sc.tl.rank_genes_groups(adata, 'celltypes', method='logreg') 
groups = adata.uns['rank_genes_groups']['names'].dtype.names
top_genes = {group: adata.uns['rank_genes_groups']['names'][group][:10] for group in groups}
gene_list = list(set([gene for sublist in top_genes.values() for gene in sublist]))
sc.tl.dendrogram(adata, groupby='celltypes', var_names=gene_list)
sc.pl.matrixplot(adata, var_names=gene_list, groupby='celltypes', cmap='RdBu_r', swap_axes=True, figsize=(5,15),save="06-Heatmaps_scaled.pdf")



adata=adata.raw.to_adata()
adata.write("osteosarcoma.h5ad")



marker_genes=["CD3D","CD3E", ##T
  "CD4","IL7R",#part CD4 T
  "CD8A",#part CD8 T
  "SELL", "TGF7", "CCR7", "LEF1",#Naive T
  "CTLA4", "CD274", "TIGIT", "LAG3", "TIM3",#Exhausted T CD274是PD1
  "NKG7", "GNLY", "PRF1", "GZMK", "GZMH",#Cytotoxic T
  'KLRB1',#Cytotoxic,但弱于"GZMK", "GZMH"
  'FOXP3',"CTLA4","TIGIT","IKZF2", "IL2RA",#Regulatory Treg
  "TRDC", "TRDV2", "KLRC2",#γδ T 依据GZMK分2型
  "HSPA1A","HSPA1B",##T细胞应激状态（TSTR）在原发性肿瘤或转移瘤中高度富集，主要定位于肿瘤缺氧微环境。尤其是多种癌症类型中的侵袭性表型
  "CXCL13",#CXCL13T Dysfunctional T
"NCAM1", "FCGR3A",
"TOP2A","MKI67"]

adata.obs.loc[adata.obs['leiden_0.5'].isin(['1', '0','6','7','11']), 'level3'] = 'T_cell'
adata.obs.loc[adata.obs['leiden_0.5'].isin(['8', '4']), 'level3'] = 'Myeloid'
adata.obs.loc[adata.obs['leiden_0.5'].isin(['2', '3','5','13','15','16','17','19']), 'level3'] = 'Epithelial'
adata.obs.loc[adata.obs['leiden_0.5'].isin(['9', '12']), 'level3'] = 'Neutrophil'
adata.obs.loc[adata.obs['leiden_0.5'].isin(['10']), 'level3'] = 'B_cell'
adata.obs.loc[adata.obs['leiden_0.5'].isin(['14']), 'level3'] = 'Plasma'
adata.obs.loc[adata.obs['leiden_0.5'].isin(['18']), 'level3'] = 'Stromal'
adata.obs.loc[adata.obs['leiden_0.5'].isin(['20']), 'level3'] = 'Endothelial'
adata.obs.loc[adata.obs['leiden_0.5'].isin(['21']), 'level3'] = 'Mast'

sc.pl.umap(adata, color = ['level3'])
