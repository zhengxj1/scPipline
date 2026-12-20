# %% 0. Imports
from pathlib import Path
import warnings
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
import scanpy as sc
from scipy import sparse
from scipy.stats import wilcoxon, mannwhitneyu
from statsmodels.stats.multitest import multipletests
import gseapy as gp


# %% 1. Paired Pseudobulk DEG Function
def run_niche_pseudobulk_deg(
    adata,
    target_celltype,
    group1,
    group2="OTHER",
    celltype_col="leiden2_l1",
    niche_col="NICHES",
    sample_col="orig.ident",      # 若有 patient_id 强烈建议传 "patient_id"
    layer="counts",               # 原始 UMI counts 层；若在 adata.X 填 None
    min_cells_per_sample=10,
    min_paired_samples=5,
    method="paired_wilcoxon",     # 'paired_wilcoxon' | 'pydeseq2' | 'unpaired_wilcoxon'
    output_dir="Niche_DEG_Results",
):
    """
    计算特定细胞类型在 Niche1 vs Niche2 (或 OTHER) 中的 Pseudobulk DEG。
    - 默认 paired_wilcoxon：在同一患者/样本内配对比较两个 Niche 的 log2(CPM+1)，消除患者间基线差异。
    - 支持 pydeseq2（需安装 pydeseq2）：使用负二项 GLM (~ sample + DE_group) 对原始 counts 建模。
    """
    out_path = Path(output_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    ct_vec = adata.obs[celltype_col].astype("string").str.strip().str.upper()
    target_upper = str(target_celltype).strip().upper()
    cell_mask = ct_vec.eq(target_upper).fillna(False).to_numpy()
    if not cell_mask.any():
        raise ValueError(f"在 {celltype_col} 中找不到细胞类型 {target_celltype!r}")

    adata_sub = adata[cell_mask].copy()
    niche_vec = adata_sub.obs[niche_col].astype("string").str.strip()
    valid_niche = niche_vec.notna().to_numpy()
    adata_sub = adata_sub[valid_niche].copy()
    niche_vec = adata_sub.obs[niche_col].astype("string").str.strip()

    if str(group2).upper() == "OTHER":
        adata_sub.obs["DE_group"] = np.where(niche_vec == group1, group1, "OTHER_NICHES")
        actual_group2 = "OTHER_NICHES"
    else:
        keep = niche_vec.isin([group1, group2]).to_numpy()
        adata_sub = adata_sub[keep].copy()
        adata_sub.obs["DE_group"] = adata_sub.obs[niche_col].astype(str).str.strip()
        actual_group2 = group2

    print(f"开始分析: {target_celltype} in [{group1}] vs [{actual_group2}] | method={method}")

    # 聚合为样本 × 分组 counts 矩阵
    pb_counts, pb_meta = [], []
    for (sample, grp), df_idx in adata_sub.obs.groupby([sample_col, "DE_group"], observed=True):
        if len(df_idx) < min_cells_per_sample:
            continue
        mat = adata_sub[df_idx.index].X if layer is None else adata_sub[df_idx.index].layers[layer]
        summed = np.asarray(mat.sum(axis=0)).ravel().astype(np.float64)
        pb_counts.append(summed)
        pb_meta.append({
            "pseudo_sample": f"{sample}__{grp}",
            "sample": str(sample),
            "DE_group": str(grp),
            "n_cells": len(df_idx),
        })

    if not pb_counts:
        raise ValueError("过滤后没有剩余 Pseudobulk 样本，请降低 min_cells_per_sample。")

    pb_meta = pd.DataFrame(pb_meta).set_index("pseudo_sample")
    pb_matrix = np.vstack(pb_counts)
    genes = np.asarray(adata_sub.var_names, dtype=str)

    if np.any(pb_matrix < 0):
        raise ValueError("检测到负值，请确认传入的是原始非负 counts。")
    if not np.allclose(pb_matrix, np.round(pb_matrix)):
        warnings.warn("检测到非整数矩阵，请确认 layer/X 确为原始 UMI counts 而非 log-normalized 数据。")

    # 过滤至少在 3 个伪样本中表达的基因
    keep_genes = (pb_matrix > 0).sum(axis=0) >= 3
    pb_matrix = pb_matrix[:, keep_genes]
    genes = genes[keep_genes]
    print(f"Pseudobulk 完成: {len(pb_meta)} 个伪样本, {len(genes)} 个基因")
    print(pb_meta["DE_group"].value_counts())

    # 计算 CPM 与 log2(CPM + 1)
    lib_sizes = np.maximum(pb_matrix.sum(axis=1, keepdims=True), 1.0)
    log2_cpm = np.log2((pb_matrix / lib_sizes) * 1e6 + 1.0)

    # 识别同时拥有 group1 与 actual_group2 的配对样本
    g1_meta = pb_meta.loc[pb_meta["DE_group"] == group1]
    g2_meta = pb_meta.loc[pb_meta["DE_group"] == actual_group2]
    paired_samples = sorted(set(g1_meta["sample"]) & set(g2_meta["sample"]))

    if method == "pydeseq2":
        try:
            from pydeseq2.dds import DeseqDataSet
            from pydeseq2.ds import DeseqStats
        except ImportError as exc:
            raise ImportError("未安装 pydeseq2，请先 pip install pydeseq2 或改用 method='paired_wilcoxon'") from exc
        if len(paired_samples) < min_paired_samples:
            raise ValueError(f"配对样本数 {len(paired_samples)} 少于 {min_paired_samples}")
        keep_rows = pb_meta["sample"].isin(paired_samples).to_numpy()
        counts_df = pd.DataFrame(
            np.round(pb_matrix[keep_rows]).astype(int),
            index=pb_meta.index[keep_rows],
            columns=genes,
        )
        meta_df = pb_meta.loc[keep_rows, ["sample", "DE_group"]].copy()
        meta_df["sample"] = pd.Categorical(meta_df["sample"])
        meta_df["DE_group"] = pd.Categorical(meta_df["DE_group"], categories=[actual_group2, group1])
        dds = DeseqDataSet(counts=counts_df, metadata=meta_df, design="~ sample + DE_group", refit_cooks=True)
        dds.deseq2()
        ds = DeseqStats(dds, contrast=["DE_group", group1, actual_group2])
        ds.summary()
        res = ds.results_df.reset_index().rename(columns={
            "index": "Gene", "log2FoldChange": "Log2FC", "pvalue": "P_value", "padj": "FDR"
        })
        result_df = res[["Gene", "Log2FC", "P_value", "FDR", "baseMean"]].copy()
        result_df["n_paired_samples"] = len(paired_samples)

    elif method == "paired_wilcoxon":
        if len(paired_samples) < min_paired_samples:
            raise ValueError(
                f"同时包含 {group1} 与 {actual_group2} 的配对样本仅 {len(paired_samples)} 个（低于 {min_paired_samples}）；"
                "可调低 min_cells_per_sample 或改用 method='unpaired_wilcoxon'。"
            )
        idx_map = {name: i for i, name in enumerate(pb_meta.index)}
        g1_rows = [idx_map[f"{s}__{group1}"] for s in paired_samples]
        g2_rows = [idx_map[f"{s}__{actual_group2}"] for s in paired_samples]
        X1, X2 = log2_cpm[g1_rows], log2_cpm[g2_rows]
        diffs = X1 - X2

        pvals = np.full(len(genes), np.nan, dtype=float)
        for j in range(len(genes)):
            d = diffs[:, j]
            if np.allclose(d, 0.0):
                pvals[j] = 1.0
            else:
                pvals[j] = float(wilcoxon(d, alternative="two-sided").pvalue)
        fdr = np.full_like(pvals, np.nan)
        valid_p = np.isfinite(pvals)
        if valid_p.any():
            fdr[valid_p] = multipletests(pvals[valid_p], method="fdr_bh")[1]

        result_df = pd.DataFrame({
            "Gene": genes,
            "Log2FC": diffs.mean(axis=0),
            "Median_Paired_Log2FC": np.median(diffs, axis=0),
            "P_value": pvals,
            "FDR": fdr,
            f"MeanLog2CPM_{group1}": X1.mean(axis=0),
            f"MeanLog2CPM_{actual_group2}": X2.mean(axis=0),
            "n_paired_samples": len(paired_samples),
        }).sort_values(["FDR", "P_value"], na_position="last").reset_index(drop=True)

    elif method == "unpaired_wilcoxon":
        g1_rows = np.flatnonzero(pb_meta["DE_group"].eq(group1).to_numpy())
        g2_rows = np.flatnonzero(pb_meta["DE_group"].eq(actual_group2).to_numpy())
        X1, X2 = log2_cpm[g1_rows], log2_cpm[g2_rows]
        pvals = np.array([
            1.0 if np.allclose(np.r_[X1[:, j], X2[:, j]], X1[0, j])
            else float(mannwhitneyu(X1[:, j], X2[:, j], alternative="two-sided").pvalue)
            for j in range(len(genes))
        ])
        fdr = multipletests(pvals, method="fdr_bh")[1]
        result_df = pd.DataFrame({
            "Gene": genes,
            "Log2FC": X1.mean(axis=0) - X2.mean(axis=0),
            "P_value": pvals,
            "FDR": fdr,
            f"MeanLog2CPM_{group1}": X1.mean(axis=0),
            f"MeanLog2CPM_{actual_group2}": X2.mean(axis=0),
            "n_group1": len(g1_rows),
            "n_group2": len(g2_rows),
        }).sort_values(["FDR", "P_value"]).reset_index(drop=True)
    else:
        raise ValueError(f"不支持的 method: {method}")

    csv_name = out_path / f"DEG_{target_celltype}_{group1}_vs_{actual_group2}_{method}.csv"
    result_df.to_csv(csv_name, index=False)
    print(f"DEG 结果已保存: {csv_name}")
    return result_df, actual_group2


# %% 2. CNS Volcano Plot
def plot_cns_volcano(
    deg_df, target_celltype, group1, group2,
    lfc_thresh=0.5, fdr_thresh=0.05, top_n_labels=20,
    output_dir="Niche_DEG_Results",
):
    out_path = Path(output_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    df = deg_df.dropna(subset=["Log2FC", "FDR"]).copy()
    pos_fdr = df.loc[df["FDR"] > 0, "FDR"]
    min_pos = float(pos_fdr.min()) * 0.1 if len(pos_fdr) else 1e-300
    df["FDR_plot"] = df["FDR"].clip(lower=min_pos)
    df["-log10(FDR)"] = -np.log10(df["FDR_plot"])

    up_label = f"Up in {group1}"
    down_label = f"Up in {group2}"
    df["Significance"] = "Not Sig"
    df.loc[(df["Log2FC"] > lfc_thresh) & (df["FDR"] < fdr_thresh), "Significance"] = up_label
    df.loc[(df["Log2FC"] < -lfc_thresh) & (df["FDR"] < fdr_thresh), "Significance"] = down_label

    print(f"显著上调 ({up_label}): {(df['Significance'] == up_label).sum()} | 显著下调 ({down_label}): {(df['Significance'] == down_label).sum()}")

    color_map = {"Not Sig": "#D3D3D3", up_label: "#B88A8D", down_label: "#8C9A9E"}
    with mpl.rc_context({
        "pdf.fonttype": 42, "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "axes.facecolor": "white", "figure.facecolor": "white", "axes.linewidth": 1.3,
    }):
        fig, ax = plt.subplots(figsize=(7, 6.5))
        for status, color in color_map.items():
            sub = df[df["Significance"] == status]
            ax.scatter(
                sub["Log2FC"], sub["-log10(FDR)"], c=color,
                label=f"{status} ({len(sub)})", alpha=0.85,
                edgecolors="white", linewidths=0.3,
                s=45 if status != "Not Sig" else 22,
            )
        ax.axvline(lfc_thresh, color="black", linestyle="--", lw=0.8, alpha=0.4)
        ax.axvline(-lfc_thresh, color="black", linestyle="--", lw=0.8, alpha=0.4)
        ax.axhline(-np.log10(fdr_thresh), color="black", linestyle="--", lw=0.8, alpha=0.4)

        texts = []
        for lbl, asc, col in [(up_label, False, "#722F37"), (down_label, True, "#2F4F4F")]:
            top_sub = df[df["Significance"] == lbl].sort_values("Log2FC", ascending=asc).head(top_n_labels)
            for _, row in top_sub.iterrows():
                texts.append(ax.text(
                    row["Log2FC"], row["-log10(FDR)"], row["Gene"],
                    fontsize=8.5, fontweight="bold", style="italic", color=col,
                ))
        if texts:
            try:
                from adjustText import adjust_text
                adjust_text(
                    texts, ax=ax,
                    arrowprops={"arrowstyle": "-", "color": "gray", "lw": 0.5, "alpha": 0.7},
                    expand_points=(1.3, 1.3), force_text=(0.7, 0.7),
                )
            except ImportError:
                print("提示：未安装 adjustText，使用默认标签位置。")

        ax.set(
            xlabel=f"Log2 Fold Change (Positive = Enriched in {group1})",
            ylabel="-log10(FDR)",
            title=f"{target_celltype} States: {group1} vs {group2}",
        )
        ax.spines[["top", "right"]].set_visible(False)
        ax.legend(frameon=False, loc="upper right", fontsize=9)
        fig.tight_layout()
        save_file = out_path / f"Volcano_{target_celltype}_{group1}_vs_{group2}_top{top_n_labels}.pdf"
        fig.savefig(save_file, bbox_inches="tight")
        plt.show()
        plt.close(fig)
    print(f"火山图已保存: {save_file}")


# %% 3. Background-Corrected Enrichment (Xenium Panel Universe) & Dotplots
def run_niche_enrichment(
    deg_result_df,
    background_genes,          # 必传：adata.var_names.tolist()，校正 Xenium 靶向 panel 背景偏倚
    group1="CN_06",
    lfc_thresh=0.2,
    fdr_thresh=0.05,
    gene_sets=("GO_Biological_Process_2023", "KEGG_2021_Human"),
    output_dir="Niche_Enrichment_Results",
):
    """使用 gseapy.enrich + 自定义 panel 背景基因集执行超几何富集检验。"""
    out_path = Path(output_dir)
    out_path.mkdir(parents=True, exist_ok=True)
    bg = sorted({str(g).strip() for g in background_genes if pd.notna(g) and str(g).strip()})
    if len(bg) < 50:
        raise ValueError("background_genes 数量过少，请传入完整 Xenium panel 基因列表 (adata.var_names)。")

    df = deg_result_df.dropna(subset=["Log2FC", "FDR"]).copy()
    up_genes = df.loc[(df["Log2FC"] > lfc_thresh) & (df["FDR"] < fdr_thresh), "Gene"].dropna().unique().tolist()
    print(f"在 {group1} 中提取到 {len(up_genes)} 个显著上调基因 | 背景基因集大小 = {len(bg)}")
    if len(up_genes) < 5:
        print("警告：显著上调基因少于 5 个，跳过富集分析。")
        return {}

    enr_results = {}
    for gset in gene_sets:
        print(f"运行背景校正富集: {gset} ...")
        enr = gp.enrich(
            gene_list=up_genes,
            gene_sets=gset,
            background=bg,
            outdir=None,
            no_plot=True,
        )
        if enr.results is not None and not enr.results.empty:
            res_df = enr.results.sort_values("Adjusted P-value", ascending=True).reset_index(drop=True)
            enr_results[gset] = res_df
            csv_file = out_path / f"Enrichment_{group1}_{gset}_panelBG.csv"
            res_df.to_csv(csv_file, index=False)
            print(f"已保存: {csv_file}")
    return enr_results


def plot_cns_enrichment_dotplot(
    enr_df, title="Pathway Enrichment", top_n=12,
    cmap="Reds", clean_kegg_suffix=False,
    output_path="pathway_dotplot.pdf",
):
    """统一 GO / KEGG CNS 级气泡图（修复缩进并自动清理 KEGG 后缀）。"""
    if enr_df is None or enr_df.empty:
        print("富集结果为空，跳过绘图。")
        return
    df = enr_df.head(top_n).copy()
    if clean_kegg_suffix and "Term" in df.columns:
        df["Term"] = df["Term"].str.split(" - Homo sapiens").str[0]
        df["Term"] = df["Term"].str.replace(r"\s*\(hsa\d+\)", "", regex=True)
    df["Adjusted P-value"] = pd.to_numeric(df["Adjusted P-value"], errors="coerce").fillna(1.0)
    df["-log10(FDR)"] = -np.log10(df["Adjusted P-value"].clip(lower=1e-20))
    if "Overlap" in df.columns:
        df["Gene_Ratio"] = df["Overlap"].apply(lambda x: int(str(x).split("/")[0]) / max(int(str(x).split("/")[1]), 1))
    else:
        df["Gene_Ratio"] = 0.1
    df = df.sort_values("Adjusted P-value", ascending=False)

    with mpl.rc_context({
        "pdf.fonttype": 42, "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "axes.facecolor": "white", "figure.facecolor": "white", "axes.linewidth": 1.2,
    }):
        fig, ax = plt.subplots(figsize=(7.5, max(4.0, len(df) * 0.42)))
        sc_plot = ax.scatter(
            x=df["Gene_Ratio"], y=df["Term"],
            s=np.clip(df["-log10(FDR)"] * 28, 30, 350),
            c=df["-log10(FDR)"], cmap=cmap, alpha=0.85,
            edgecolors="black", linewidths=0.5,
        )
        cbar = fig.colorbar(sc_plot, ax=ax, shrink=0.8, pad=0.03)
        cbar.set_label("-log10(Adjusted P-value)", fontsize=10, fontweight="bold")
        ax.set(xlabel="Gene Ratio (Overlap in Panel)", ylabel="", title=title)
        ax.spines[["top", "right"]].set_visible(False)
        fig.tight_layout()
        Path(output_path).parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(output_path, bbox_inches="tight")
        plt.show()
        plt.close(fig)
    print(f"气泡图已保存: {output_path}")


# %% 4. Run DEG + Volcano + Panel-Background Enrichment
DEG_SAMPLE_COL = "patient_id" if "patient_id" in adata.obs else "orig.ident"

deg_results_all, actual_group2_all = run_niche_pseudobulk_deg(
    adata=adata,
    target_celltype="Fibro",
    group1="CN_06",
    group2="OTHER",
    celltype_col="leiden2_l1",
    niche_col="NICHES",
    sample_col=DEG_SAMPLE_COL,
    layer="counts",
    method="paired_wilcoxon",  # 如已安装 pydeseq2 可改为 "pydeseq2"
    output_dir="Niche_DEG_Results",
)

plot_cns_volcano(
    deg_df=deg_results_all,
    target_celltype="Fibro",
    group1="CN_06",
    group2=actual_group2_all,
    lfc_thresh=0.5,
    fdr_thresh=0.05,
    top_n_labels=25,
    output_dir="Niche_DEG_Results",
)

enrichment_results = run_niche_enrichment(
    deg_result_df=deg_results_all,
    background_genes=adata.var_names.tolist(),
    group1="CN_06",
    lfc_thresh=0.2,
    fdr_thresh=0.05,
    gene_sets=("GO_Biological_Process_2023", "KEGG_2021_Human"),
    output_dir="Niche_Enrichment_Results",
)

if "GO_Biological_Process_2023" in enrichment_results:
    plot_cns_enrichment_dotplot(
        enrichment_results["GO_Biological_Process_2023"],
        title="CN_06 Fibroblast Pathways (GO BP, Panel BG)",
        top_n=12, cmap="Reds",
        output_path="Niche_Enrichment_Results/CN_06_GO_DotPlot_panelBG.pdf",
    )
if "KEGG_2021_Human" in enrichment_results:
    plot_cns_enrichment_dotplot(
        enrichment_results["KEGG_2021_Human"],
        title="CN_06 Fibroblast Pathways (KEGG, Panel BG)",
        top_n=10, cmap="Spectral_r", clean_kegg_suffix=True,
        output_path="Niche_Enrichment_Results/CN_06_KEGG_DotPlot_panelBG.pdf",
    )
