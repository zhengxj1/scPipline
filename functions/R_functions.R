#1. load packages####
library(tidyverse)
library(biomaRt)
library(qs)
library(pacman)
library(reticulate)
library(Seurat,SeuratWrappers)
library(dplyr)
library(Matrix)
library(pacman)
library(future)
library(glue)
library(Seurat)
library(ComplexHeatmap)
library(circlize)
library(harmony)
library(SoupX)
library(scDblFinder)
library(celldex)
library(SingleR)
library(BiocParallel)
library(Seurat)
library(SeuratData)
library(patchwork)
library(mclust)      # 用于计算 ARI
library(aricode)    # 用于计算 NMI (速度比其他包快)
library(vcd)        # 用于计算 Cramer's V
library(pheatmap)   # 用于热图可视化
library(dplyr)
library(tidyverse)
library(biomaRt)
library(qs)
library(pacman)
library(reticulate)
library(Seurat,SeuratWrappers)
library(dplyr)
library(Matrix)
library(pacman)
library(future)
p_load(params, tidyverse, glue, janitor, yarrr)
p_load(RColorBrewer)
library("wesanderson");library("yarrr");library("rcartocolor")

#2. color####
color_maping <- c(
  # ---- 核心类型与已有固定颜色 ----
  "ASCL1" = "#E41A1C", "ASCL2" = "#984EA3", "YAP1" = "#377EB8",
  "NEUROD1" = "#4DAF4A", "GNEC" = "#0073C2", "TCGA_STAD" = "#EFC000",
  "TCGA_Normal" = "#008B45", "NEC" = "#0073C2", "PRI" = "#EFC000",
  "N" = "#008B45", "Stemness" = "#EFC000", "AC" = "#008B45",
  "Epithelial" = "#1f77b4", "Stromal" = "#ff7f0e", "Fibroblast" = "#ff7f0e",
  "Fibro" = "#ff7f0e", "Endothelial" = "#9467bd", "T_cell" = "#2ca02c",
  "Myeloid" = "#d62728", "B_cell" = "#8c564b", "NK_cell" = "#e377c2",
  "Neutrophil" = "#882E72", "Immune" = "#3B3B3BFF", "Mast" = "#7f7f7f",
  "Pericyte" = "#6a3d9a", "Plasma" = "#bcbd22", "SMC" = "#FFFF33",
  "Diffused" = "#d62728", "Intestinal" = "#2ca02c", "MIX" = "#ff7f0e",
  "iCAF" = "#d62728", "NF" = "#2ca02c", "myoCAF" = "#ff7f0e",
  "mCAF" = "#1b5ba4", "Cycling_CAF" = "#2B3D26",
  
  # ---- 当前 level1–level6 实际出现的精细注释 ----
  "Ambiguous" = "#969696", "Unknown" = "#D9D9D9", "B_cell_Mature" = "#845447",
  "B_cell_Naïve" = "#C49C94", "EC_Capillary" = "#AC9CD2", "EC_Venous" = "#8172B2",
  "EC_Arterial" = "#4F2C91", "EC_Lymphatic" = "#C7B5E3", "EC_Cycling" = "#9A41B2",
  "CD4+ Tfh/Tph" = "#91BF43", "CD8+ Tex" = "#006D77", "CD8+ Tem/Trm" = "#1B9E77",
  "Cycling T/NK" = "#355C45", "NK cells" = "#E377C2", "Naive/Tcm" = "#B2DF8A",
  "Tregs" = "#006D2C", "GPNMB_Mac" = "#A50F15", "LYVE1_Mac" = "#D6604D",
  "VCAN_Mono" = "#F4A582", "MKI67_Myeloid" = "#67000D", "C1QC_TAM" = "#CB181D",
  "CD274_Mac" = "#C51B7D", "FLT3_DC" = "#762A83",
  
  # ---- 常见细胞细分及命名别名 ----
  "Epithelial_cell" = "#1f77b4", "Epithelial cells" = "#1f77b4", "Tumor_cell" = "#246AB5",
  "Tumor_cells" = "#246AB5", "Malignant" = "#246AB5", "Malignant_cell" = "#246AB5",
  "Normal_epithelial" = "#6BAED6", "Neuroendocrine" = "#0073C2", "NE" = "#0073C2",
  "non_NE" = "#008B45", "Epithelial_AC" = "#008B45", "Epithelial_NEC" = "#0073C2",
  "Epithelial_Stemness" = "#EFC000", "TN" = "#7F7F7F", "Stem_cell" = "#EFC000",
  "Cycling_Epithelial" = "#08306B", "EMT_epithelial" = "#7E6BA1", "T" = "#2ca02c",
  "CD4_T" = "#66A61E", "CD8_T" = "#1B9E77", "CD4_Tfh" = "#91BF43",
  "CD8_Tex" = "#006D77", "CD8_Tem_Trm" = "#1B9E77", "Treg" = "#006D2C",
  "Tfh" = "#91BF43", "Tph" = "#91BF43", "Trm" = "#2D6A4F",
  "CD8_Cytotoxic" = "#008B8B", "Cytotoxic_T" = "#008B8B", "Cycling_T" = "#00441B",
  "NK" = "#e377c2", "NKT" = "#DD3497", "B" = "#8c564b",
  "Naive_B" = "#C49C94", "B_cell_Naive" = "#C49C94", "Memory_B" = "#845447",
  "Plasma_cell" = "#bcbd22", "Plasmablast" = "#E6AB02", "IgA_Plasma" = "#D9C31A",
  "IgG_Plasma" = "#9EAD22", "Monocyte" = "#EF6548", "Macrophage" = "#C62828",
  "TAM" = "#B2182B", "SPP1_TAM" = "#B2182B", "GPNMB_Macrophage" = "#A50F15",
  "LYVE1_Macrophage" = "#D6604D", "C1QC_Macrophage" = "#CB181D", "TREM2_TAM" = "#7F0000",
  "FCN1_Mono" = "#EF6548", "DC" = "#9E0142", "cDC1" = "#C51B7D",
  "cDC2" = "#DE77AE", "pDC" = "#9970AB", "mregDC" = "#762A83",
  "Mast_cell" = "#7f7f7f", "Neutrophils" = "#882E72", "CAF" = "#E67E22",
  "Normal_fibroblast" = "#2ca02c", "apCAF" = "#9467bd", "vCAF" = "#00A087",
  "pCAF" = "#B17BA6", "FAP_CAF" = "#E76F51", "COL1A1_Fibro" = "#F4A261",
  "ACTA2_CAF" = "#D95F02", "CXCL12_CAF" = "#E63946", "POSTN_CAF" = "#B56576",
  "Myofibroblast" = "#E76F51", "Smooth_muscle" = "#FFFF33", "VSMC" = "#D4C500",
  "Pericytes" = "#6a3d9a", "EC" = "#9467bd", "Arterial_EC" = "#4F2C91",
  "Venous_EC" = "#8172B2", "Capillary_EC" = "#AC9CD2", "Lymphatic_EC" = "#C7B5E3",
  "Cycling_EC" = "#9A41B2", "Unassigned" = "#BDBDBD", "Unclassified" = "#BDBDBD",
  "Other" = "#BDBDBD", "Doublet" = "#444444",
  
  # ---- 临床分组、队列来源、疾病分型及平台 ----
  "External" = "#984EA3", "Internal" = "#00A087", "Primary" = "#EFC000",
  "Primary_tumor" = "#EFC000", "Normal" = "#008B45", "Adjacent" = "#66C2A5",
  "Adjacent_normal" = "#66C2A5", "Tumor" = "#E41A1C", "Metastasis" = "#984EA3",
  "Metastatic" = "#984EA3", "LN" = "#4DBBD5", "Lymph_node" = "#4DBBD5",
  "TDLN" = "#00A087", "Non_TDLN" = "#8491B4", "NET" = "#4DAF4A",
  "MiNEN" = "#984EA3", "MANEC" = "#984EA3", "GAC" = "#008B45",
  "STAD" = "#008B45", "SCNEC" = "#0073C2", "LCNEC" = "#4DBBD5",
  "Diffuse" = "#d62728", "Intestinal_type" = "#2ca02c", "Mixed" = "#ff7f0e",
  "MSI-H" = "#D62728", "MSI_H" = "#D62728", "MSIH" = "#D62728",
  "MSI-L" = "#F3B44B", "MSS" = "#1F77B4", "dMMR" = "#D62728",
  "pMMR" = "#1F77B4", "EBV" = "#984EA3", "MSI" = "#D62728",
  "GS" = "#4DAF4A", "CIN" = "#377EB8", "CR" = "#006D2C",
  "PR" = "#33A02C", "SD" = "#EFC000", "PD" = "#D62728",
  "Responder" = "#2CA02C", "Non-responder" = "#D62728", "Non_responder" = "#D62728",
  "Response" = "#2CA02C", "Nonresponse" = "#D62728", "R" = "#2CA02C",
  "NR" = "#D62728", "Pre_treatment" = "#1F77B4", "Post_treatment" = "#D62728",
  "Baseline" = "#1F77B4", "On_treatment" = "#EFC000", "Treated" = "#D62728",
  "Untreated" = "#1F77B4", "ICB" = "#0073C2", "Non_ICB" = "#BDBDBD",
  "I" = "#E0ECF4", "II" = "#9EBCDA", "III" = "#8856A7",
  "IV" = "#810F7C", "Stage I" = "#E0ECF4", "Stage II" = "#9EBCDA",
  "Stage III" = "#8856A7", "Stage IV" = "#810F7C", "Early" = "#9EBCDA",
  "Advanced" = "#810F7C", "T1" = "#EFF3FF", "T2" = "#BDD7E7",
  "T3" = "#6BAED6", "T4" = "#2171B5", "TX" = "#BDBDBD",
  "N0" = "#F7FCF5", "N1" = "#C7E9C0", "N2" = "#74C476",
  "N3" = "#238B45", "NX" = "#BDBDBD", "M0" = "#74C476",
  "M1" = "#D62728", "MX" = "#BDBDBD", "G1" = "#FEE8C8",
  "G2" = "#FDBB84", "G3" = "#E34A33", "G4" = "#B30000",
  "Well" = "#FEE8C8", "Moderate" = "#FDBB84", "Poor" = "#E34A33",
  "HER2+" = "#C51B7D", "HER2-" = "#4A90C3", "EBV+" = "#984EA3",
  "EBV-" = "#1F77B4", "PD-L1+" = "#D62728", "PD-L1-" = "#1F77B4",
  "Positive" = "#D62728", "Negative" = "#1F77B4", "High" = "#D62728",
  "Low" = "#1F77B4", "Intermediate" = "#EFC000", "Alive" = "#2CA02C",
  "Dead" = "#D62728", "Event" = "#D62728", "Censored" = "#2CA02C",
  "Male" = "#377EB8", "Female" = "#E377C2", "Other/Unknown" = "#BDBDBD",
  "Xenium" = "#0073C2", "CosMx" = "#E64B35", "CODEX" = "#00A087",
  "Visium" = "#7E6148", "Visium_HD" = "#B09C85", "scRNA-seq" = "#3C5488",
  "snRNA-seq" = "#8491B4", "Bulk_RNA" = "#F39B7F",
  
  # ---- 空间区域及免疫状态 ----
  "Tumor_core" = "#B2182B", "Tumor_boundary" = "#EF8A62", "Tumor_edge" = "#EF8A62",
  "Invasive_margin" = "#D6604D", "Intratumoral" = "#D6604D", "Peritumoral" = "#4393C3",
  "Normal_region" = "#5AAE61", "Stromal_region" = "#FDB863", "Interface" = "#9970AB",
  "Necrosis" = "#636363", "Perivascular" = "#00A087", "Immune_inflamed" = "#1A9850",
  "Immune_excluded" = "#FDAE61", "Immune_desert" = "#D73027", "TLS" = "#756BB1",
  "Mature_TLS" = "#54278F", "Immature_TLS" = "#B3A2D5",
  
  # ---- 空间生态位编号（仅用于同一聚类定义的生态位） ----
  "CN_00" = "#66C2A5", "CN_01" = "#FC8D62", "CN_02" = "#8DA0CB",
  "CN_03" = "#E78AC3", "CN_04" = "#A6D854", "CN_05" = "#FFD92F",
  "CN_06" = "#E5C494", "CN_07" = "#B3B3B3", "CN_08" = "#1B5BA4",
  "CN_09" = "#E95217", "CN_10" = "#F7AB56", "CN_11" = "#269C39",
  "CN_12" = "#8DC151", "CN_13" = "#DA000E", "CN_14" = "#D0498A",
  "CN_15" = "#D3D6E8"
)


colorlist <- list(
  color_qualitative = list(
    C_5=c("#89c8e8","#caa2f4","#1f78b4","#6a3d9a","#8acc72"),
    C_Set1_9=c("#E41A1C","#377EB8","#4DAF4A","#984EA3","#FF7F00",
               "#FFFF33","#A65628","#F781BF","#999999"),
    C_Set2_8=c("#66C2A5", "#FC8D62", "#8DA0CB", "#E78AC3", "#A6D854",
               "#FFD92F", "#E5C494", "#B3B3B3"),
    C_Set3_12=c("#8DD3C7", "#FFFFB3", "#BEBADA", "#FB8072", 
                "#80B1D3", "#FDB462", "#B3DE69", "#FCCDE5",
                "#D9D9D9", "#BC80BD", "#CCEBC5", "#FFED6F"),
    C_9=c("#ebd57c","#e18748","#ed4437","#fe9e37","#b24646",
          "#96873b","#b49d99","#b37557","#fc9a9a"),
    C_12=c("#ea5c6f","#f7905a","#e187cb","#fb948d","#e2b159",
           "#ebed6f","#b2db87","#7ee7bb","#64cccf","#a9dce6",
           "#a48cbe","#e4b7d6"),
    C_13 = c('#1f77b4', '#ff7f0e', '#2ca02c', '#d62728', '#9467bd',
             '#8c564b', '#e377c2', '#7f7f7f', '#bcbd22', "#3B3B3BFF",
             '#17becf', "#FFFF33", "#882E72"),
    C_12_2=c("#1b5ba4","#e95217","#f7ab56","#269c39","#8dc151",
             "#da000e","#d0498a","#d3d6e8","#ed6b89","#69348d",
             "#cfb0d3","#8d180c"),
    C_30=c("#a4cde1","#67a4cc","#277fb8","#549da3","#96cb8f",
           "#8bc96d","#4dae47","#5c9e43","#b79973","#f38989",
           "#ec5051","#e32427","#ef6a45","#f9b769","#f9a341",
           "#f48521","#ee8e46","#d4a6a8","#af93c4","#8660a8",
           "#815e99","#c6b598","#f6f28f","#d4a55b","#b05a28"),
    color=c('#00FFFF', '#222222', '#F3C300', '#875692', '#F38400', '#A1CAF1',
            '#BE0032', '#C2B280', '#848482', '#008856', '#E68FAC', '#0067A5', '#F99379', '#604E97', '#F6A600',
            '#B3446C', '#DCD300', '#882D17', '#8DB600', '#654522', '#E25822', '#2B3D26'),
    C_36 = c('#E5D2DD', '#53A85F', '#F1BB72', '#F3B1A0', '#D6E7A3',
             '#57C3F3', '#476D87', '#E95C59', '#E59CC4', '#AB3282',
             '#23452F', '#BD956A', '#8C549C', '#585658', '#9FA3A8',
             '#E0D4CA', '#5F3D69', '#C5DEBA', '#58A4C3', '#E4C755',
             '#F7F398', '#AA9A59', '#E63863', '#E39A35', '#C1E6F3',
             '#6778AE', '#91D0BE', '#B53E2B', '#712820', '#DCC1DD',
             '#CCE0F5', '#CCC9E6', '#625D9E', '#68A180', '#3A6963',
             '#968175'),
    color29 = c("#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#FF7F00",
                "#FFFF33", "#A65628", "#F781BF", "#999999", "#BC8F8F",
                "#20B2AA", "#00F5FF", "#FF34B3", "#000000", "#FFA500",
                "#ADFF2F", "#FF6A6A", "#7FFFD4", "#AB82FF", "#90EE90",
                "#00CD00", "#008B8B", "#6495ED", "#FFC1C1", "#CD5C5C",
                "#8B008B", "#FF3030", "#7CFC00", "#708090"),
    color18 = c('#eb4b3a', "#48bad0", "#1a9781", "#882E72", "#91D1C2FF",
                "#7E6148FF", "#8491B4FF", "#3C5488FF", "#ef9a80", '#E5D2DD',
                "#E64B35FF", "#350048", "#355783", "#4DBBD5FF", "#00A087FF",
                "#F39B7FFF", "#DC0000FF", "#B09C85FF"),
    colorcell_30 = c("#DC050C", "#1965B0", "#882E72", "#E7298A", "#E78AC3",
                     "#B17BA6", "#FF7F00", "#FB8072", "#7BAFDE", "#FDB462",
                     "#33A02C", "#B2DF8A", "#55A1B1", "#8DD3C7", "#A6761D",
                     "#E6AB02", "#7570B3", "#BEAED4", "#666666", "#999999",
                     "#aa8282", "#d4b7b7", "#8600bf", "#ba5ce3", "#808000",
                     "#aeae5c", "#1e90ff", "#00bfff", "#56ff0d", "#ffff00"),
    color9 = c("#00468BFF", "#ED0000FF", "#42B540FF", "#0099B4FF", "#925E9FFF",
               "#FDAF91FF", "#AD002AFF", "#ADB6B6FF", "#1B1919FF"),
    color19 = c("#E6AB02", "#E7298A", "#7570B3", "#D95F02", "#1B9E77",
                "#CAB2D6", "#FDBF6F", "#F7AEB3", "#B2DF8A", "#A6CEE3",
                "#999999", "#F780BF", "#D6372E", "#FADD4B", "#70B460",
                "#E690C1", "#985EA8", "#A3A3A3", "#B7D3E5"),
    color22 = c("#374E55FF", "#DF8F44FF", "#00A1D5FF", "#B24745FF", "#79AF97FF",
                "#6A6599FF", "#80796BFF", "#3B3B3BFF", "#F39B7FFF"),
    color10 = c("#0073C2FF", "#EFC000FF", "#868686FF", "#CD534CFF", "#7AA6DCFF",
                "#003C67FF", "#8F7700FF", "#3B3B3BFF", "#A73030FF", "#4A6990FF")
  ),
  color_group = list(
    C_2_1=c("#350048", "#FCE51D"),
    C_2_2=c("#D62728", "#1F77B4"),
    C_2_3=c('#E64B35FF','#4DBBD5FF'),
    C_2_3=c("#E7B800", "#2E9FDF"),
    C_3=c("#f29600","#4974a4","#b81316"),
    C_5 = c('#eb4b3a', "#48bad0", "#1a9781",
            "#355783", "#ef9a80"), # 5 种颜色
    C_4 = c('#1f77b4', '#ff7f0e', '#2ca02c', '#d62728') # 4 种颜色
  ),
  color_gradient = list(
    color_gradient1 = c("#350048", "#FCE51D"), # 简单的深紫到亮黄
    color_gradient3 = colorRampPalette(c("#3288BD", "white", "#D53E4F"))(50), # 蓝-白-红 渐变（50级）
    color_gradient4 = "viridis_magma_dark_high", # Placeholder for scCustomize or a specific R color palette
    color_gradient5 =c('#330066','#336699','#66CC66','#FFCC33')
  )
)
#genesets####


#3. functions数据处理####
calculate_group_consistency <- function(df, category_cols) {
  # 确保列名存在并剔除缺失值
  data <- df %>%
    dplyr::select(all_of(category_cols)) %>%
    tidyr::drop_na()
  
  # 1. 计算成对的一致性矩阵
  n <- length(category_cols)
  ari_matrix <- matrix(1, n, n, dimnames = list(category_cols, category_cols))
  nmi_matrix <- matrix(1, n, n, dimnames = list(category_cols, category_cols))
  
  for (i in 1:(n - 1)) {
    for (j in (i + 1):n) {
      col1 <- as.character(data[[category_cols[i]]])
      col2 <- as.character(data[[category_cols[j]]])
      
      # 计算 ARI 和 NMI
      ari_val <- mclust::adjustedRandIndex(col1, col2)
      nmi_val <- aricode::NMI(col1, col2)
      
      ari_matrix[i, j] <- ari_matrix[j, i] <- ari_val
      nmi_matrix[i, j] <- nmi_matrix[j, i] <- nmi_val
    }
  }
  
  # 2. 打印卡方检验 P 值 (仅针对前两列作为演示，或者循环输出)
  cat("--- Pairwise Association Tests (Chi-square) ---\n")
  if(n >= 2) {
    tab <- table(data[[category_cols[1]]], data[[category_cols[2]]])
    chi <- chisq.test(tab)
    cat(paste0("Comparison: ", category_cols[1], " vs ", category_cols[2], "\n"))
    cat(paste0("P-value: ", format.pval(chi$p.value), "\n\n"))
  }
  
  # 3. 返回结果列表
  return(list(ARI = ari_matrix, NMI = nmi_matrix))
}

plot_sankey=function(df, sample_col, category_cols, title = "Sankey Diagram") {
  # 1. 数据清洗：选择需要的列并去除含 NA 的行
  df_clean <- df %>%
    dplyr::select(all_of(c(sample_col, category_cols))) %>%
    tidyr::drop_na()
  
  # 2. 统计频数
  # 我们需要计算每一条“路径”上的样本总数
  sankey_data <- df_clean %>%
    dplyr::group_by(across(all_of(category_cols))) %>%
    dplyr::summarise(Freq = n(), .groups = "drop")
  
  # 3. 构造映射关系
  # ggalluvial 在处理多列时，aes(axis1=..., axis2=...) 需要明确指定
  # 为了动态处理，我们将数据转换为长格式（lodes）
  data_long <- to_lodes_form(
    as.data.frame(sankey_data),
    key = "Survey",
    value = "Response",
    id = "Cohort",
    axes = 1:length(category_cols)
  )
  
  # 4. 绘图
  p <- ggplot(data_long,
              aes(x = Survey, stratum = Response, alluvium = Cohort, y = Freq)) +
    # 绘制流向（连线）
    geom_alluvium(aes(fill = Response), width = 1/4, alpha = 0.5) +
    # 绘制矩形块（柱子）
    geom_stratum(width = 1/4, fill = "white", color = "grey") +
    # 添加文字标签
    geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 3) +
    # 调整坐标轴
    scale_x_discrete(limits = category_cols, expand = c(.05, .05)) +
    theme_minimal() +
    labs(title = title, y = "Sample Count", x = "") +
    theme(panel.grid = element_blank(), 
          legend.position = "none") # 类别多时建议关闭图例，直接看柱子上的标签
  
  return(p)
}

run_gene_heatplot <- function(scdata, 
                              gene_sets, 
                              patient_col = "orig.ident", 
                              group_col = NULL,           # 若传 NULL，则只按 patient_col 聚合绘图
                              group_order = NULL,         # 自定义列排列顺序
                              celltype_filter = NULL,
                              assay = "RNA",
                              color_mapping = NULL,       # 顶部注释颜色映射 (命名向量)
                              cap_limit = 2,              # Z-score 截断上下限 (默认 [-2, 2])
                              save_path = "./Allmarkers_and_GSEA",
                              file_name = "Gene_Heatmap") {
  
  dir.create(save_path, recursive = TRUE, showWarnings = FALSE)
  
  # 1. 过滤特定细胞亚群
  scdata_sub <- scdata
  if (!is.null(celltype_filter)) {
    message(glue(">>> Filtering for cell type: {celltype_filter}"))
    scdata_sub <- subset(scdata, subset = celltypes == celltype_filter)
  }
  
  # 2. 构建 Pseudobulk 平均表达矩阵
  message(glue(">>> Generating Pseudobulk matrix by {patient_col}..."))
  
  # 兼容 Seurat V4 (slot) 与 V5 (layer)
  pb_matrix <- tryCatch({
    AverageExpression(scdata_sub, group.by = patient_col, assays = assay, layer = "data")[[1]]
  }, error = function(e) {
    AverageExpression(scdata_sub, group.by = patient_col, assays = assay, slot = "data")[[1]]
  })
  
  # 修复 Seurat 前缀与命名字符
  pb_matrix <- as.matrix(pb_matrix)
  colnames(pb_matrix) <- gsub(paste0("^", assay, "\\."), "", colnames(pb_matrix))
  colnames(pb_matrix) <- gsub("\\.\\.", "_", colnames(pb_matrix))
  
  # 3. 对齐基因与模块 (严格保持 list 传入顺序)
  rownames(pb_matrix) <- toupper(rownames(pb_matrix))
  gene_sets_upper <- lapply(gene_sets, toupper)
  
  valid_genes <- c()
  gene_pathway_map <- data.frame(Gene = character(), Pathway = character(), stringsAsFactors = FALSE)
  
  for (pw in names(gene_sets_upper)) {
    intersect_g <- gene_sets_upper[[pw]][gene_sets_upper[[pw]] %in% rownames(pb_matrix)]
    intersect_g <- setdiff(intersect_g, valid_genes) # 避免重复
    
    if (length(intersect_g) > 0) {
      valid_genes <- c(valid_genes, intersect_g)
      tmp_df <- data.frame(Gene = intersect_g, Pathway = pw, stringsAsFactors = FALSE)
      gene_pathway_map <- rbind(gene_pathway_map, tmp_df)
    }
  }
  
  if (length(valid_genes) == 0) stop("Error: 提供的基因在矩阵中均未检测到表达！")
  
  pb_matrix <- pb_matrix[valid_genes, , drop = FALSE]
  gene_pathway_map$Pathway <- factor(gene_pathway_map$Pathway, levels = names(gene_sets_upper))
  
  # 4. 排序样本/亚群列
  if (!is.null(group_col) && group_col != patient_col) {
    # 存在独立父级分组 (如 Group + Patient)
    meta_info <- scdata_sub@meta.data %>%
      dplyr::select(all_of(c(patient_col, group_col))) %>%
      distinct() %>%
      filter(!!sym(patient_col) %in% colnames(pb_matrix))
    
    if (!is.null(group_order)) {
      meta_info[[group_col]] <- factor(meta_info[[group_col]], levels = group_order)
    }
    meta_info <- meta_info %>% arrange(!!sym(group_col), !!sym(patient_col))
    ordered_cols <- as.character(meta_info[[patient_col]])
    
    # 顶部注释条
    anno_col_df <- data.frame(Group = meta_info[[group_col]])
    rownames(anno_col_df) <- ordered_cols
    colnames(anno_col_df) <- group_col
    
    if (is.null(color_mapping)) {
      top_ha <- HeatmapAnnotation(df = anno_col_df)
    } else {
      top_ha <- HeatmapAnnotation(df = anno_col_df, col = list(color_mapping))
    }
  } else {
    # 单纯按细胞亚型 (level5) 排列
    if (!is.null(group_order)) {
      ordered_cols <- group_order[group_order %in% colnames(pb_matrix)]
    } else {
      ordered_cols <- colnames(pb_matrix)
    }
    
    # 自动生成离散色彩注释
    if (is.null(color_mapping)) {
      col_pal <- scales::hue_pal()(length(ordered_cols))
      names(col_pal) <- ordered_cols
    } else {
      col_pal <- color_mapping
    }
    top_ha <- HeatmapAnnotation(
      Cluster = ordered_cols,
      col = list(Cluster = col_pal),
      show_legend = TRUE
    )
  }
  
  pb_matrix <- pb_matrix[, ordered_cols, drop = FALSE]
  
  # 5. 行 Z-score 标准化与极值截断 (强化视觉对比度)
  mat_scaled <- t(scale(t(pb_matrix)))
  mat_scaled[mat_scaled > cap_limit] <- cap_limit
  mat_scaled[mat_scaled < -cap_limit] <- -cap_limit
  
  # 6. 设置高对比度颜色映射 (Classic Navy-White-Red)
  col_fun <- colorRamp2::colorRamp2(
    c(-cap_limit, 0, cap_limit), 
    c("#0099CC", "white", "#CC0033")
  )
  
  # 7. 绘制 ComplexHeatmap
  message(">>> Generating ComplexHeatmap...")
  
  ph <- Heatmap(
    mat_scaled,
    name = "Z-Score",
    col = col_fun,
    top_annotation = top_ha,
    row_split = gene_pathway_map$Pathway, # 按通路分块展示
    cluster_rows = F,                # 保持传入 list 的基因顺序
    cluster_columns = T,             # 保持指定的分群顺序
    row_title_rot = 0,
    row_title_gp = gpar(fontsize = 10, fontface = "bold"),
    row_names_gp = gpar(fontsize = 9, fontface = "italic"),
    column_names_gp = gpar(fontsize = 10),
    column_names_rot = 90,
    column_names_side = "bottom",
    rect_gp = gpar(col = "white", lwd = 1), # 白色网格线
    border = TRUE
  )
  
  # 动态计算尺寸并保存
  plot_width <- max(7, length(ordered_cols) * 0.45 + 3)
  plot_height <- max(6, length(valid_genes) * 0.16 + 2)
  
  pdf(file.path(save_path, paste0(file_name, ".pdf")), width = plot_width, height = plot_height)
  draw(ph)
  dev.off()
  
  png(file.path(save_path, paste0(file_name, ".png")), width = plot_width, height = plot_height, units = "in", res = 300)
  draw(ph)
  dev.off()
  
  message(glue(">>> Heatmap 已成功保存至: {save_path}/{file_name}.pdf"))
  return(list(plot = ph, matrix = mat_scaled))
}
run_gsva_heatplot <- function(scdata, 
                              gene_sets, 
                              patient_col = "orig.ident", 
                              group_col = NULL,           # 若传 NULL，则只按 patient_col 聚合绘图
                              group_order = NULL,         # 自定义列排列顺序
                              celltype_filter = NULL,
                              assay = "RNA",
                              kcdf = "Gaussian",          # 连续型表达量用 Gaussian
                              color_mapping = NULL,       # 顶部注释颜色映射
                              cap_limit = 2,              # Z-score 截断上下限 (默认 [-2, 2])
                              cluster_rows = TRUE,        # GSVA 通路通常建议开启行聚类
                              cluster_columns = FALSE,    # 是否对列进行聚类
                              save_path = "./GSVA_results",
                              file_name = "GSVA_Heatmap") {
  
  dir.create(save_path, recursive = TRUE, showWarnings = FALSE)
  
  # 1. 过滤特定细胞亚群
  scdata_sub <- scdata
  if (!is.null(celltype_filter)) {
    message(glue(">>> Filtering for cell type: {celltype_filter}"))
    scdata_sub <- subset(scdata, subset = celltypes == celltype_filter)
  }
  
  # 2. 构建 Pseudobulk 平均表达矩阵
  message(glue(">>> Generating Pseudobulk matrix by {patient_col}..."))
  
  # 兼容 Seurat V4 (slot) 与 V5 (layer)
  pb_matrix <- tryCatch({
    AverageExpression(scdata_sub, group.by = patient_col, assays = assay, layer = "data")[[1]]
  }, error = function(e) {
    AverageExpression(scdata_sub, group.by = patient_col, assays = assay, slot = "data")[[1]]
  })
  
  pb_matrix <- as.matrix(pb_matrix)
  colnames(pb_matrix) <- gsub(paste0("^", assay, "\\."), "", colnames(pb_matrix))
  colnames(pb_matrix) <- gsub("\\.\\.", "_", colnames(pb_matrix))
  
  # 清洗基因名并统一大写
  pb_matrix <- pb_matrix[rowSums(pb_matrix) > 0, ]
  rownames(pb_matrix) <- toupper(rownames(pb_matrix))
  gene_sets_upper <- lapply(gene_sets, toupper)
  
  # 3. 运行 GSVA 通路富集分析 (兼容 GSVA 1.50+ 新接口与旧版接口)
  message(">>> Calculating GSVA enrichment scores...")
  gsva_matrix <- tryCatch({
    # GSVA >= 1.50 (新语法)
    param <- gsvaParam(exprData = pb_matrix, geneSets = gene_sets_upper, kcdf = kcdf, minSize = 2)
    gsva(param)
  }, error = function(e) {
    # GSVA 旧版语法
    gsva(expr = pb_matrix, gset.idx.list = gene_sets_upper, kcdf = kcdf, min.sz = 2, verbose = FALSE)
  })
  
  # 4. 排序样本/亚群列
  if (!is.null(group_col) && group_col != patient_col) {
    meta_info <- scdata_sub@meta.data %>%
      dplyr::select(all_of(c(patient_col, group_col))) %>%
      distinct() %>%
      filter(!!sym(patient_col) %in% colnames(gsva_matrix))
    
    if (!is.null(group_order)) {
      meta_info[[group_col]] <- factor(meta_info[[group_col]], levels = group_order)
    }
    meta_info <- meta_info %>% arrange(!!sym(group_col), !!sym(patient_col))
    ordered_cols <- as.character(meta_info[[patient_col]])
    
    anno_col_df <- data.frame(Group = meta_info[[group_col]])
    rownames(anno_col_df) <- ordered_cols
    colnames(anno_col_df) <- group_col
    
    if (is.null(color_mapping)) {
      top_ha <- HeatmapAnnotation(df = anno_col_df)
    } else {
      top_ha <- HeatmapAnnotation(df = anno_col_df, col = list(color_mapping))
    }
  } else {
    if (!is.null(group_order)) {
      ordered_cols <- group_order[group_order %in% colnames(gsva_matrix)]
    } else {
      ordered_cols <- colnames(gsva_matrix)
    }
    
    if (is.null(color_mapping)) {
      col_pal <- scales::hue_pal()(length(ordered_cols))
      names(col_pal) <- ordered_cols
    } else {
      col_pal <- color_mapping
    }
    top_ha <- HeatmapAnnotation(
      Cluster = ordered_cols,
      col = list(Cluster = col_pal),
      show_legend = TRUE
    )
  }
  
  gsva_matrix <- gsva_matrix[, ordered_cols, drop = FALSE]
  
  # 5. 行 Z-score 标准化与极值截断
  mat_scaled <- t(scale(t(gsva_matrix)))
  mat_scaled[mat_scaled > cap_limit] <- cap_limit
  mat_scaled[mat_scaled < -cap_limit] <- -cap_limit
  
  # 6. 设置高对比度颜色映射 (Classic Cyan-White-Red)
  col_fun <- colorRamp2::colorRamp2(
    c(-cap_limit, 0, cap_limit), 
    c("#0099CC", "white", "#CC0033")
  )
  
  # 7. 绘制 ComplexHeatmap
  message(">>> Generating ComplexHeatmap...")
  
  ph <- Heatmap(
    mat_scaled,
    name = "GSVA Z-Score",
    col = col_fun,
    top_annotation = top_ha,
    cluster_rows = cluster_rows,          # 是否对通路进行层级聚类
    cluster_columns = cluster_columns,    # 是否对分群列进行聚类
    row_title = "Pathways",
    row_title_gp = gpar(fontsize = 11, fontface = "bold"),
    row_names_gp = gpar(fontsize = 10, fontface = "plain"),
    column_names_gp = gpar(fontsize = 10),
    column_names_rot = 90,
    column_names_side = "bottom",
    rect_gp = gpar(col = "white", lwd = 1), # 白色细网格线
    border = TRUE
  )
  
  # 动态计算尺寸并保存
  plot_width <- max(7, length(ordered_cols) * 0.45 + 3.5)
  plot_height <- max(5, nrow(mat_scaled) * 0.35 + 2)
  
  pdf(file.path(save_path, paste0(file_name, ".pdf")), width = plot_width, height = plot_height)
  draw(ph)
  dev.off()
  
  png(file.path(save_path, paste0(file_name, ".png")), width = plot_width, height = plot_height, units = "in", res = 300)
  draw(ph)
  dev.off()
  
  message(glue(">>> GSVA Heatmap 已成功保存至: {save_path}/{file_name}.pdf"))
  return(list(plot = ph, gsva_score = gsva_matrix, scaled_matrix = mat_scaled))
}

#Seurat快速数据探索####
degs_by_celltype <- function(seu,
                             celltype_col = "cell.type",
                             group_col    = "group",
                             control_lab  = "Control",
                             treat_lab    = "Treatment",
                             logfc_thr_keep = 0.25,
                             padj_thr_keep  = 0.05) {
  
  if (!celltype_col %in% colnames(seu@meta.data)) {
    stop(sprintf("在 seu@meta.data 中找不到列：%s", celltype_col))
  }
  if (!group_col %in% colnames(seu@meta.data)) {
    stop(sprintf("在 seu@meta.data 中找不到列：%s", group_col))
  }
  grp_vals <- unique(seu@meta.data[[group_col]])
  if (!all(c(control_lab, treat_lab) %in% grp_vals)) {
    stop(sprintf("在 %s 列中找不到指定组别：%s / %s",
                 group_col, control_lab, treat_lab))
  }
  all_res <- data.frame()
  for (ct in unique(seu@meta.data[[celltype_col]])) {
    message("---- 正在分析细胞类型: ", ct)
    
    # 取该 cell type 的细胞条目（以 meta.data 的行名作为细胞名）
    cells_ct <- rownames(seu@meta.data[seu@meta.data[[celltype_col]] == ct, ])
    
    # 如果该 cell type 一个细胞都没有（通常不会发生），跳过
    if (length(cells_ct) == 0) next
    
    # 从原对象中抽取该 cell type 的子集
    seu_ct <- subset(seu, cells = cells_ct)
    
    # 将分组列设置为 Idents，便于后续 FindMarkers 按组比较
    Idents(seu_ct) <- seu_ct@meta.data[[group_col]]
    
    # 保险：如果该 cell type 中有某一组不存在，跳过，避免报错
    n_ctrl <- sum(Idents(seu_ct) == control_lab)
    n_trt  <- sum(Idents(seu_ct) == treat_lab)
    if (n_ctrl == 0 | n_trt == 0) {
      message(sprintf("    跳过：%s 组内某个分组无细胞（%s=%d, %s=%d）",
                      ct, control_lab, n_ctrl, treat_lab, n_trt))
      next
    }
    
    # 做差异分析：Treatment vs Control
    # 说明：
    #   - ident.1 = treat_lab, ident.2 = control_lab
    #   - avg_log2FC > 0 表示 Treatment 表达更高
    #   - logfc.threshold 设 0：不在这里先砍阈值，统一在下游用 logfc_thr_keep 过滤
    res <- FindMarkers(seu_ct,
                       ident.1 = treat_lab,
                       ident.2 = control_lab,
                       test.use = "wilcox",
                       logfc.threshold = 0,
                       min.pct = 0.1,
                       only.pos = FALSE)
    res$group_compare= paste0( treat_lab,"_vs_",control_lab)
    # 如果没有任何基因通过内部筛选（例如 min.pct），则跳过
    if (nrow(res) == 0) next
    
    # 补充“基因名”和“细胞类型”两列，便于跨 cell type 合并
    res$gene <- rownames(res)
    res$cell_type <- ct
    
    # 合并到总表
    all_res <- rbind(all_res, res)
    # 
    
  }
  
  if (nrow(all_res) == 0) {
    warning("没有得到任何差异结果（检查分组、min.pct、细胞数量等设置）。")
    # 同样返回结构，但为空
    all_res$change <- character(0)
    return(list(all = all_res, sig = all_res))
  }
  # 逻辑：
  #   1) 先判断显著性（FDR）：p_val_adj < padj_thr_keep
  #   2) 在显著的前提下，判断 log2FC 大小：>= 阈值（up）、<= -阈值（down）
  #   3) 其他一律记为 "no_change"（含不显著、未达 fold-change、或 p_val_adj 为 NA）
  all_res <- all_res %>%
    mutate(
      change = case_when(
        !is.na(p_val_adj) & p_val_adj < padj_thr_keep & avg_log2FC >=  logfc_thr_keep ~ "up",
        !is.na(p_val_adj) & p_val_adj < padj_thr_keep & avg_log2FC <= -logfc_thr_keep ~ "down",
        TRUE ~ "no_change"
      )
    )
  sig_res <- all_res %>% filter(change %in% c("up", "down"))
  
  # 返回：全部结果（含 change）与显著子集
  return(list(all = all_res, sig = sig_res))
}

add_meta_from_dict_to_seurat <- function(seurat_obj, meta) {
  # Ensure 'meta' is a data frame
  if (!is.data.frame(meta)) {
    stop("The 'meta' argument should be a data frame.")
  }
  
  # Ensure the 'orig.ident' column exists in both meta and Seurat object
  if (!"orig.ident" %in% colnames(meta)) {
    stop("'orig.ident' column not found in meta data.")
  }
  if (!"orig.ident" %in% colnames(seurat_obj@meta.data)) {
    stop("'orig.ident' column not found in Seurat object.")
  }
  # 检查重复的orig.ident
  if (any(duplicated(meta$orig.ident))) {
    warning("Duplicate 'orig.ident' values found in meta. Using first occurrence.")
    meta <- meta[!duplicated(meta$orig.ident), ]
  }
  # Map all columns from meta to Seurat's meta.data
  for (colname in colnames(meta)) {
    if (colname != "orig.ident") {
      # Perform the mapping based on 'orig.ident'
      seurat_obj@meta.data[[colname]] <- meta[[colname]][match(seurat_obj@meta.data$orig.ident, meta$orig.ident)]
    }
  }
  
  return(seurat_obj)
}

func_translabel <- function(seurat_obj, 
                            target_col = "level3", #目标分层
                            source_col = "level2", #来源分层
                            filter_label = "Epithelial") {
  
  # 1. 安全检查：确保列名存在
  if (!all(c(target_col, source_col) %in% colnames(seurat_obj@meta.data))) {
    stop("错误：Seurat 对象的 metadata 中找不到指定的列名。")
  }
  
  # 2. 转换类型：确保 target_col 是字符型，避免 Factor 级别冲突
  seurat_obj@meta.data[[target_col]] <- as.character(seurat_obj@meta.data[[target_col]])
  
  # 3. 执行逻辑替换
  # 将 source_col 为指定标签（Epithelial）的细胞，在 target_col 中统一命名
  mask <- seurat_obj@meta.data[[source_col]] == filter_label
  seurat_obj@meta.data[[target_col]][mask] <- filter_label
  
  # 4. 打印执行摘要
  message("--- 标签转换完成 ---")
  message(paste0("已将所有 ", filter_label, " 细胞的 ", target_col, " 标签统一。"))
  print(table(seurat_obj@meta.data[[target_col]]))
  
  return(seurat_obj)
}
run_seurat <- function(sc) {
  sc <-sc%>% NormalizeData() %>%
    FindVariableFeatures(nfeatures = 3000)%>%
    ScaleData() %>%  
    RunPCA()  %>%
    return(sc)
}

cell_cycle=function(data){
  print("input sp= Human or M")
  sp='Human'
  s.genes <- cc.genes$s.genes
  g2m.genes <- cc.genes$g2m.genes
  if(sp=='Human'){
    s.genes <- cc.genes$s.genes
    g2m.genes <- cc.genes$g2m.genes}else{
      s.genes <- str_to_title(cc.genes$s.genes)
      g2m.genes <-str_to_title (cc.genes$g2m.genes)
    }
  data <- CellCycleScoring(data, s.features = s.genes, g2m.features = g2m.genes, set.ident = TRUE)
  data $CC.Difference <- data$S.Score - data$G2M.Score
  return(data)
}

doublet_detection <- function(scRNA_obj, dbr_threshold =NULL) {
  scRNA_list <- Seurat::SplitObject(scRNA_obj, split.by = "orig.ident")
  for(i in 1:length(scRNA_list)){
    sce <- Seurat::as.SingleCellExperiment(scRNA_list[[i]])
    sce <- scDblFinder::scDblFinder(sce, dbr = dbr_threshold)
    scRNA_list[[i]] <- Seurat::as.Seurat(sce, data = NULL, project = levels(scRNA_list[[i]]))
    scRNA_list[[i]]$ident <- NULL
  }
  sc=merge(scRNA_list[[1]],scRNA_list[-1])
  return(sc)
}


basic_qc_v5 <- function(input_sce, cols = NULL, mt = 20, rb = 50, hb = 1) {
  # 创建QC文件夹（如果不存在）
  qc_dir <- "qc"
  if (!dir.exists(qc_dir)) {
    dir.create(qc_dir)
    message("Created QC directory: ", qc_dir)
  }
  
  # 计算并打印线粒体基因
  mito_genes <- rownames(input_sce)[grep("^MT-", rownames(input_sce), ignore.case = T)] 
  print(mito_genes)
  
  # 更新线粒体基因比例计算
  input_sce[["pct_counts_mt"]] <- PercentageFeatureSet(input_sce, pattern = "^MT-")
  fivenum(input_sce$pct_counts_mt)
  
  # 计算并打印核糖体基因
  ribo_genes <- rownames(input_sce)[grep("^RP[SL]", rownames(input_sce), ignore.case = T)]
  print(ribo_genes)
  
  # 更新核糖体基因比例计算
  input_sce[["pct_counts_rb"]] <- PercentageFeatureSet(input_sce, pattern = "^RP[SL]")
  fivenum(input_sce$pct_counts_rb)
  
  # 计算并打印红血细胞基因
  Hb_genes <- rownames(input_sce)[grep("^HB[^(P)]", rownames(input_sce), ignore.case = T)]
  print(Hb_genes)
  
  # 更新血红蛋白基因比例计算
  input_sce[["pct_counts_hb"]] <- PercentageFeatureSet(input_sce, pattern = "^HB[^(P)]")
  fivenum(input_sce$pct_counts_hb)
  
  # 可视化QC指标
  feats <- c("nFeature_RNA", "nCount_RNA", "pct_counts_mt", "pct_counts_rb", "pct_counts_hb")
  p1 <- VlnPlot(input_sce, group.by = "orig.ident", features = feats, 
                pt.size = 0, ncol = 1, cols = cols) + NoLegend()
  w <- length(unique(input_sce$orig.ident)) / 3 + 5
  
  # 保存到QC文件夹
  ggsave(filename = file.path(qc_dir, "Vlnplot1.pdf"), 
         plot = p1, width = w, height = 20)
  
  # 高表达基因分析
  input_sce.filt <- input_sce
  C <- LayerData(subset(input_sce.filt, downsample = 100), layer = "counts", assay = "RNA")
  C_percent <- Matrix::t(Matrix::t(C) / Matrix::colSums(C)) * 100
  median_expression <- apply(C_percent, 1, median)
  top50_genes <- names(sort(median_expression, decreasing = TRUE)[1:50])
  top50_matrix <- as.matrix(Matrix::t(C_percent[top50_genes, ]))
  # 保存到QC文件夹
  pdf(file.path(qc_dir, "TOP50_most_expressed_gene.pdf"), width = 14)
  boxplot(top50_matrix,
          cex.axis = 0.6, las = 1, 
          col = scales::hue_pal()(50), 
          horizontal = TRUE,
          xlab = "% Total Count per Cell")
  dev.off()
  rm(C)
  
  # 根据QC指标过滤细胞
  input_sce.filt <- subset(input_sce.filt, 
                           subset = pct_counts_mt < mt & 
                             pct_counts_rb < rb & 
                             pct_counts_hb < hb)
  
  # 可视化过滤后的结果
  p1_filtered <- VlnPlot(input_sce.filt, group.by = "orig.ident", 
                         features = feats, pt.size = 0, ncol = 1, cols = cols) + 
    NoLegend()
  w <- length(unique(input_sce.filt$orig.ident)) / 3 + 5
  
  # 保存到QC文件夹
  ggsave(filename = file.path(qc_dir, "Vlnplot1_filtered.pdf"), 
         plot = p1_filtered, width = w, height = 20)  
  
  return(input_sce.filt) 
}

celltype_celltype_table <- function(adata, celltype1, celltype2) {
  if (inherits(adata, "Seurat")) {
    metadata <- adata@meta.data
  } else {
    metadata <- adata
  }  
  # 验证列是否存在
  if (!celltype1 %in% colnames(metadata)) {
    stop(paste("Column", celltype1, "not found in metadata"))
  }
  if (!celltype2 %in% colnames(metadata)) {
    stop(paste("Column", celltype2, "not found in metadata"))
  }
  total_counts <- table(metadata[[celltype1]])
  table_df <- data.frame(
    "Total Cells" = as.numeric(total_counts),
    row.names = names(total_counts),
    check.names = FALSE
  )
  cross_counts <- as.data.frame.matrix(
    table(metadata[[celltype1]], metadata[[celltype2]])
  )
  result_df <- cbind(table_df, cross_counts)
  result_df <- data.frame(
    `Cell Type` = rownames(result_df), 
    result_df,
    row.names = NULL,
    check.names = FALSE
  )
  colnames(result_df)[1] <- celltype1
  return(result_df)
}

compare_cell_proportions <- function(seurat_obj,
                                     celltype_col = "secondtype",
                                     group_col = "Patho",
                                     sample_col = "orig.ident",
                                     test_method = "wilcox.test",
                                     label_type = "p.format",
                                     fill_colors = NULL) {
  
  meta <- seurat_obj@meta.data
  
  # 1. 检查必要列
  required_cols <- c(celltype_col, group_col, sample_col)
  missing_cols <- setdiff(required_cols, colnames(meta))
  if (length(missing_cols) > 0) {
    stop(paste("meta.data 中缺少以下列:", paste(missing_cols, collapse = ", ")))
  }
  
  # 统一提取并清洗
  df_input <- meta %>%
    dplyr::select(
      sample = all_of(sample_col),
      group = all_of(group_col),
      celltype = all_of(celltype_col)
    ) %>%
    filter(!is.na(sample), !is.na(group), !is.na(celltype)) %>%
    mutate(group = as.factor(group))
  
  # 2. 计算每个样本中各类细胞的比例
  prop_df <- df_input %>%
    group_by(sample, group, celltype) %>%
    summarise(n = n(), .groups = "drop") %>%
    group_by(sample) %>%
    mutate(total = sum(n), proportion = n / total) %>%
    ungroup()
  
  # 3. 补齐缺失亚群比例为 0
  prop_complete <- prop_df %>%
    complete(nesting(sample, group), celltype, fill = list(n = 0, proportion = 0))
  
  groups <- levels(prop_complete$group)
  n_groups <- length(groups)
  
  if (n_groups < 2) {
    stop("分组数量小于 2，无法进行组间比较！")
  }
  
  # 4. 统计计算：各组均值 (通过 pivot_wider 避免 across 作用域报错)
  mean_df <- prop_complete %>%
    group_by(celltype, group) %>%
    summarise(mean_prop = mean(proportion), .groups = "drop") %>%
    pivot_wider(names_from = group, values_from = mean_prop, names_prefix = "mean_")
  
  # 计算组间检验 P 值
  pval_df <- prop_complete %>%
    group_by(celltype) %>%
    summarise(
      p_val = suppressWarnings({
        if (n_groups == 2) {
          tryCatch(wilcox.test(proportion ~ group)$p.value, error = function(e) 1)
        } else {
          if (test_method == "anova") {
            tryCatch(summary(aov(proportion ~ group))[[1]][["Pr(>F)"]][1], error = function(e) 1)
          } else {
            tryCatch(kruskal.test(proportion ~ group)$p.value, error = function(e) 1)
          }
        }
      }),
      .groups = "drop"
    )
  
  # 合并统计结果
  stat_res <- left_join(mean_df, pval_df, by = "celltype") %>%
    mutate(
      p_adj = p.adjust(p_val, method = "BH"),
      significance = case_when(
        p_val < 0.001 ~ "***",
        p_val < 0.01  ~ "**",
        p_val < 0.05  ~ "*",
        TRUE          ~ "ns"
      )
    ) %>%
    arrange(p_val)
  
  # 5. 颜色配置
  if (is.null(fill_colors)) {
    if (n_groups == 2) {
      fill_colors <- c("#4E79A7", "#E15759")
    } else if (n_groups == 3) {
      fill_colors <- c("#4E79A7", "#59A14F", "#E15759")
    } else {
      fill_colors <- scales::hue_pal()(n_groups)
    }
  }
  
  # 6. 画图
  method_to_use <- if(n_groups == 2) "wilcox.test" else if(test_method == "anova") "anova" else "kruskal.test"
  
  p <- ggplot(prop_complete, aes(x = celltype, y = proportion, fill = group)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.8, position = position_dodge(0.8), width = 0.6) +
    geom_point(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8),
               size = 1.2, alpha = 0.7, color = "black") +
    stat_compare_means(
      aes(group = group),
      method = method_to_use,
      label = label_type,
      label.y = max(prop_complete$proportion) * 1.05,
      size = 3.2
    ) +
    scale_fill_manual(values = fill_colors) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
    theme_classic() +
    labs(
      title = paste0("Cell Proportion Comparison (", celltype_col, ")"),
      subtitle = paste0("Test: ", ifelse(n_groups == 2, "Wilcoxon test", 
                                         ifelse(test_method == "anova", "One-way ANOVA", "Kruskal-Wallis test"))),
      x = "Cell Types",
      y = "Proportion per Sample",
      fill = group_col
    ) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 13),
      plot.subtitle = element_text(hjust = 0.5, size = 10, color = "grey30"),
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, face = "bold", color = "black"),
      axis.text.y = element_text(color = "black"),
      legend.position = "top"
    )
  print(p)
}
#' 统一患者水平生存分析函数 (支持 Seurat 对象或普通 Metadata 数据框)
#'
#' @param data Seurat 单细胞对象 或 包含临床信息的 data.frame
#' @param patient.col 病人/样本 ID 列名 (默认 "orig.ident")
#' @param time.col 生存时间列名 (数值型，默认 "OS_time")
#' @param status.col 生存状态列名 (0/1 或 FALSE/TRUE，默认 "OS_status")
#' @param by 分析维度: 
#'   - "clinical": 临床分组 (支持 data.frame 和 Seurat)
#'   - "cell_abundance": 细胞类型丰度占比 (仅支持 Seurat)
#'   - "gene": 基因平均表达量 (仅支持 Seurat)
#' @param group.col 当 by = "clinical" 时指定的分组列名 (如 "ANP", "treatment")
#' @param cell.col 当 by = "cell_abundance" 时指定的细胞注释列名 (如 "level5")
#' @param target_cell 当 by = "cell_abundance" 时指定的目标亚群 (如 "myoCAF")
#' @param gene 当 by = "gene" 时指定的目标基因 (如 "CALCA")
#' @param assay 提取表达量时的 Assay (默认 DefaultAssay(data))
#' @param cutoff 连续变量二分类切点: "median", "mean", 或 "surv_cutpoint"
#' @param group_order 指定分组因子顺序 (如 c("Control", "Treatment") 或 c("Low", "High"))
#' @param palette 曲线调色板 (如 "npg", "jco", "Set1" 或自定义颜色向量)
#' @param time_unit 坐标轴时间单位标签 (默认 "Months")
#' @param ... 传递给 survminer::ggsurvplot 的其余参数
#'
#' @return 包含 patient_df, fit, cox_model, cox_summary, plot 的 list
#' @export
RunPatientSurvival <- function(data,
                               patient.col = "orig.ident",
                               time.col = "OS_time",
                               status.col = "OS_status",
                               by = c("clinical", "cell_abundance", "gene"),
                               group.col = NULL,
                               cell.col = "level5",
                               target_cell = NULL,
                               gene = NULL,
                               assay = NULL,
                               cutoff = c("median", "mean", "surv_cutpoint"),
                               group_order = NULL,
                               palette = "npg",
                               time_unit = "Months",
                               ...) {
  # 1. 依赖库检测
  for (pkg in c("survival", "survminer", "dplyr")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop(sprintf("Package '%s' is required. Please install it first.", pkg), call. = FALSE)
    }
  }
  
  by <- match.arg(by)
  cutoff <- match.arg(cutoff)
  
  # 2. 判断输入对象类型并提取元数据
  is_seurat <- inherits(data, "Seurat")
  if (is_seurat) {
    meta <- data@meta.data
  } else if (is.data.frame(data)) {
    meta <- data
    if (by %in% c("cell_abundance", "gene")) {
      stop("When 'data' is a data.frame, only by = 'clinical' is supported.", call. = FALSE)
    }
  } else {
    stop("'data' must be a Seurat object or a data.frame.", call. = FALSE)
  }
  
  # 3. 检查基础生存列
  base_cols <- c(patient.col, time.col, status.col)
  missing_base <- setdiff(base_cols, colnames(meta))
  if (length(missing_base) > 0) {
    stop(paste0("Missing required columns in metadata: ", paste(missing_base, collapse = ", ")), call. = FALSE)
  }
  
  # 提取并清洗去重后的病人级别基础表
  clinical_df <- meta %>%
    dplyr::select(dplyr::all_of(base_cols)) %>%
    dplyr::distinct() %>%
    dplyr::rename(
      patient_id = dplyr::all_of(patient.col),
      time       = dplyr::all_of(time.col),
      status     = dplyr::all_of(status.col)
    )
  
  if (any(duplicated(clinical_df$patient_id))) {
    warning("Duplicate patient IDs found with conflicting clinical records. Keeping the first occurrence.")
    clinical_df <- clinical_df[!duplicated(clinical_df$patient_id), ]
  }
  
  clinical_df$time <- as.numeric(clinical_df$time)
  clinical_df$status <- as.numeric(clinical_df$status)
  
  # 4. 根据模式分支聚合计算指标
  if (by == "clinical") {
    if (is.null(group.col) || !group.col %in% colnames(meta)) {
      stop("Please specify a valid 'group.col' present in metadata when by = 'clinical'.", call. = FALSE)
    }
    feature_title <- paste0("Survival by ", group.col)
    
    group_df <- meta %>%
      dplyr::select(patient_id = dplyr::all_of(patient.col), Group = dplyr::all_of(group.col)) %>%
      dplyr::distinct()
    
    if (any(duplicated(group_df$patient_id))) {
      group_df <- group_df[!duplicated(group_df$patient_id), ]
    }
    
    patient_df <- dplyr::inner_join(clinical_df, group_df, by = "patient_id")
    patient_df <- patient_df %>% dplyr::filter(!is.na(Group) & Group != "" & Group != "NA")
    patient_df$Group <- droplevels(as.factor(patient_df$Group))
    
    if (!is.null(group_order)) {
      valid_order <- intersect(group_order, levels(patient_df$Group))
      patient_df$Group <- factor(patient_df$Group, levels = valid_order)
    }
    
  } else if (by == "cell_abundance") {
    if (is.null(target_cell)) {
      stop("Please specify 'target_cell' when by = 'cell_abundance'.", call. = FALSE)
    }
    if (!cell.col %in% colnames(meta)) {
      stop(sprintf("Column '%s' not found in metadata.", cell.col), call. = FALSE)
    }
    feature_title <- paste0("Cell Abundance: ", target_cell)
    
    agg_df <- meta %>%
      dplyr::group_by(patient_id = .data[[patient.col]]) %>%
      dplyr::summarise(
        value = sum(.data[[cell.col]] == target_cell) / dplyr::n(),
        .groups = "drop"
      )
    
    patient_df <- dplyr::inner_join(clinical_df, agg_df, by = "patient_id")
    
  } else if (by == "gene") {
    if (is.null(gene)) {
      stop("Please specify 'gene' when by = 'gene'.", call. = FALSE)
    }
    if (!requireNamespace("Seurat", quietly = TRUE)) {
      stop("Package 'Seurat' is required for gene expression extraction.", call. = FALSE)
    }
    
    assay <- assay %||% Seurat::DefaultAssay(data)
    if (!gene %in% rownames(data[[assay]])) {
      stop(sprintf("Gene '%s' not found in assay '%s'.", gene, assay), call. = FALSE)
    }
    feature_title <- paste0("Gene Expression: ", gene)
    
    raw_exp <- tryCatch({
      SeuratObject::GetAssayData(data, assay = assay, layer = "data")[gene, ]
    }, error = function(e) {
      SeuratObject::GetAssayData(data, assay = assay, slot = "data")[gene, ]
    })
    meta$temp_exp <- as.numeric(raw_exp)
    
    agg_df <- meta %>%
      dplyr::group_by(patient_id = .data[[patient.col]]) %>%
      dplyr::summarise(
        value = mean(.data[["temp_exp"]], na.rm = TRUE),
        .groups = "drop"
      )
    
    patient_df <- dplyr::inner_join(clinical_df, agg_df, by = "patient_id")
  }
  
  # 5. 对连续变量执行二分类切分
  if (by %in% c("cell_abundance", "gene")) {
    patient_df <- patient_df %>% dplyr::filter(!is.na(time) & !is.na(status) & !is.na(value))
    
    if (cutoff == "median") {
      cut_val <- stats::median(patient_df$value, na.rm = TRUE)
      patient_df$Group <- ifelse(patient_df$value >= cut_val, "High", "Low")
    } else if (cutoff == "mean") {
      cut_val <- mean(patient_df$value, na.rm = TRUE)
      patient_df$Group <- ifelse(patient_df$value >= cut_val, "High", "Low")
    } else if (cutoff == "surv_cutpoint") {
      res_cut <- survminer::surv_cutpoint(patient_df, time = "time", event = "status", variables = "value")
      res_cat <- survminer::surv_categorize(res_cut)
      patient_df$Group <- res_cat$value
    }
    patient_df$Group <- factor(patient_df$Group, levels = c("Low", "High"))
  }
  
  # 6. 数据有效性检查
  patient_df <- patient_df %>% dplyr::filter(!is.na(time) & !is.na(status) & !is.na(Group))
  n_groups <- length(levels(patient_df$Group))
  
  if (nrow(patient_df) < 5) {
    stop("Too few valid patient records remaining after filtering (N < 5).", call. = FALSE)
  }
  
  # 7. 生存建模 (KM + Cox)
  fit <- survival::survfit(survival::Surv(time, status) ~ Group, data = patient_df)
  cox_mod <- survival::coxph(survival::Surv(time, status) ~ Group, data = patient_df)
  cox_sum <- summary(cox_mod)
  
  # 提取二分类 HR
  hr_label <- ""
  if (n_groups == 2) {
    hr <- round(cox_sum$conf.int[1, 1], 2)
    hr_l <- round(cox_sum$conf.int[1, 3], 2)
    hr_h <- round(cox_sum$conf.int[1, 4], 2)
    hr_label <- sprintf(" (HR = %.2f, 95%%CI: %.2f-%.2f)", hr, hr_l, hr_h)
  }
  
  # 调色板自适应
  if (length(palette) > 1 && length(palette) < n_groups) {
    palette <- scales::hue_pal()(n_groups)
  }
  
  # 8. 绘制 KM 曲线
  p <- survminer::ggsurvplot(
    fit,
    data = patient_df,
    pval = TRUE,
    pval.method = TRUE,
    conf.int = FALSE,
    risk.table = TRUE,
    risk.table.col = "strata",
    risk.table.height = 0.25,
    palette = palette,
    legend.title = paste0("Group", hr_label),
    legend.labs = levels(patient_df$Group),
    xlab = paste0("Time (", time_unit, ")"),
    ylab = "Overall Survival Probability",
    title = feature_title,
    ggtheme = ggplot2::theme_classic(base_size = 12),
    ...
  )
  
  print(p)
  
  return(invisible(list(
    patient_df = patient_df,
    fit = fit,
    cox_model = cox_mod,
    cox_summary = cox_sum,
    plot = p
  )))
}
`%||%` <- function(a, b) if (is.null(a)) b else a

run_survival_analysis_logrank <- function(clinical_data, 
                                          time_col = "OS", 
                                          event_col = "EVENT", 
                                          group_col = "Ecotype",
                                          end_time = NULL, 
                                          risk.table = FALSE, 
                                          conf.int = FALSE, 
                                          palette = "Set1", 
                                          title = "") {
  
  df <- clinical_data
  
  # 规范化生存时间截断（Right Censoring 机制，符合统计学规范）
  if (!is.null(end_time)) {
    message(paste0("Censoring OS at time = ", end_time, " months"))
    df <- df %>%
      mutate(
        !!sym(event_col) := ifelse(!!sym(time_col) > end_time, 0, !!sym(event_col)),
        !!sym(time_col)  := pmin(!!sym(time_col), end_time)
      )
    x_limit <- c(0, end_time)
  } else {
    message("Using all available follow-up events")
    x_limit <- NULL
  }
  
  # 构建公式与拟合生存曲线
  surv_formula <- as.formula(paste0("Surv(", time_col, ", ", event_col, ") ~ ", group_col))
  surv_fit <- survfit(surv_formula, data = df)
  
  # 绘制符合论文排版规格的高清图
  surv_plot <- ggsurvplot(
    surv_fit, 
    data = df,  
    title = title, 
    font.title = c(16, "bold", "navy"), 
    pval = TRUE, 
    conf.int = conf.int,
    legend = "top", 
    risk.table = risk.table,
    pval.size = 5.5,
    legend.title = group_col,
    legend.labs = sort(unique(as.character(df[[group_col]]))),
    font.legend = c(12, "bold"),
    font.x = c(13, "bold"),
    font.y = c(13, "bold"),
    font.tickslab = c(11),
    size = 1.1,
    palette = palette,
    ggtheme = theme_bw() + theme(panel.grid = element_blank()),
    xlab = "Overall Survival (Months)", 
    xlim = x_limit,
    break.x.by = 60
  )
  
  return(surv_plot)
}

quickFindMarkers <- function(srt,
                                     group.by = NULL,
                                     celltypes = NULL,
                                     topn = 5,
                                     logfc.threshold = 0.25,
                                     min.pct = 0.25,
                                     only.pos = TRUE,
                                     p_val_cutoff = 0.05) {
  # 1. 依赖检测
  for (pkg in c("Seurat", "dplyr")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop(sprintf("Package '%s' is required. Please install it first.", pkg), call. = FALSE)
    }
  }
  
  # 2. 设置分组并进行子集过滤
  if (!is.null(group.by)) {
    Seurat::Idents(srt) <- srt@meta.data[[group.by]]
  } else {
    group.by <- "ident"
  }
  
  if (!is.null(celltypes)) {
    valid_subgroups <- intersect(celltypes, levels(Seurat::Idents(srt)))
    if (length(valid_subgroups) < 2) {
      stop("Specified 'celltypes' must contain at least 2 valid clusters present in the data.", call. = FALSE)
    }
    srt_sub <- subset(srt, idents = valid_subgroups)
    Seurat::Idents(srt_sub) <- factor(Seurat::Idents(srt_sub), levels = valid_subgroups)
  } else {
    srt_sub <- srt
    valid_subgroups <- levels(Seurat::Idents(srt_sub))
  }
  
  message(sprintf("Calculating markers across %d groups: %s ...", 
                  length(valid_subgroups), paste(valid_subgroups, collapse = ", ")))
  
  # 3. 差异表达计算
  markers_all <- Seurat::FindAllMarkers(
    object = srt_sub,
    only.pos = only.pos,
    min.pct = min.pct,
    logfc.threshold = logfc.threshold,
    verbose = FALSE
  )
  
  if (nrow(markers_all) == 0) {
    warning("No marker genes met the filtering threshold.")
    return(list(all_markers = markers_all, top_markers = NULL, marker_list = NULL))
  }
  
  # 兼容 Seurat v4 (avg_log2FC / avg_logFC)
  fc_col <- intersect(c("avg_log2FC", "avg_logFC"), colnames(markers_all))[1]
  
  # 4. 过滤并提取 TopN 表格
  top_markers_df <- markers_all %>%
    dplyr::filter(p_val_adj < p_val_cutoff) %>%
    dplyr::group_by(cluster) %>%
    dplyr::slice_max(order_by = .data[[fc_col]], n = topn, with_ties = FALSE) %>%
    dplyr::ungroup()
  
  # 转换为命名的 list 便于后续直接调用
  marker_list <- split(top_markers_df$gene, top_markers_df$cluster)
  marker_list <- marker_list[intersect(valid_subgroups, names(marker_list))]
  
  return(top_markers_df)}
#空间组学####
#度量目标细胞群（to）到源细胞群（from）在真实切片物理空间（2D 坐标）中的邻近程度。
measure_distance_parallel <- function(
    sobj,
    from,
    to,
    k = 3,
    cell_pop_var = "cell_annot",
    group_var = "orig.ident",
    ncores = nthreads
) {
  require(dbscan)
  require(pbapply)
  
  coord_list <- base::split(sobj@meta.data, sobj@meta.data[, group_var])
  
  distances <- pbapply::pblapply(coord_list, function(subset) {
    coords_source <- data.frame(
      x = subset$x[subset[, cell_pop_var] %in% from],
      y = subset$y[subset[, cell_pop_var] %in% from]
    )
    coords_target <- data.frame(
      x = subset$x[subset[, cell_pop_var] %in% to],
      y = subset$y[subset[, cell_pop_var] %in% to]
    )
    
    if (nrow(coords_source) == 0 || nrow(coords_target) == 0) {
      return(NA)
    }
    
    knn_res <- dbscan::kNN(
      x = coords_source,
      k = k,
      query = coords_target,
      sort = TRUE
    )
    
    distance <- rowMeans(knn_res$dist)
    names(distance) <- rownames(subset)[subset[, cell_pop_var] %in% to]
    distance
  }, cl = ncores)
  
  distances <- unlist(unname(distances))
  distances
}
##细胞空间邻域 (Cellular Neighborhoods, CN) 识别
find_neighborhoods_V3 <- function(
    sobj,
    k,
    n_neighborhoods,
    cell_pop_var = "cell_annot",
    pop_to_exclude = "NULL",
    group_var = "orig.ident",
    ncores = 10,
    seed = 8
) {
  require(tidyr)
  require(dbscan)
  require(data.table)
  
  sobj$neighborhoods <- NA
  t0 <- Sys.time()
  
  if (any(is.na(sobj@meta.data[, cell_pop_var]))) {
    stop("Cannot have NA in annotation")
  }
  
  coord_list <- split(sobj@meta.data, sobj@meta.data[, group_var])
  neighbors_list <- pbapply::pblapply(coord_list, function(subset) {
    coords <- data.frame(
      x = subset$x,
      y = subset$y,
      cell_pop = subset[, cell_pop_var]
    )
    rownames(coords) <- rownames(subset)
    
    knn_res <- dbscan::kNN(coords[, c("x", "y")], k = k, sort = TRUE)
    neighb <- data.frame(knn_res$id)
    neighb$id <- rownames(knn_res$id)
    
    neighb_m <- suppressMessages(reshape2::melt(neighb, varnames = "id"))
    neighb_m$annot <- coords[neighb_m$value, "cell_pop"]
    
    freq <- table(neighb_m$id, neighb_m$annot)
    freq <- matrix(freq, ncol = ncol(freq), dimnames = dimnames(freq))
    
    if (ncol(freq) != length(unique(sobj@meta.data[, cell_pop_var]))) {
      missing_cat <- setdiff(unique(sobj@meta.data[, cell_pop_var]), colnames(freq))
      missing_mat <- matrix(0, nrow = nrow(freq), ncol = length(missing_cat))
      colnames(missing_mat) <- missing_cat
      freq <- cbind(freq, missing_mat)
    }
    
    if (!is.null(pop_to_exclude)) {
      pop_to_keep <- setdiff(colnames(freq), pop_to_exclude)
      cell_to_keep <- rownames(coords)[!coords[, 3] %in% pop_to_exclude]
      freq <- (
        freq[cell_to_keep, c(pop_to_keep)] /
          rowSums(freq[cell_to_keep, c(pop_to_keep)], na.rm = TRUE) * 100
      )
      freq[is.na(freq)] <- 0
    }
    
    universal_order <- setdiff(unique(sobj@meta.data[, cell_pop_var]), pop_to_exclude)
    freq <- freq[, c(universal_order)]
    freq
  }, cl = ncores)
  
  neihgbors_agg <- do.call(rbind, neighbors_list)
  sobj@misc$nearest_neihgbors <- neihgbors_agg
  
  message(sprintf(
    "Performing neighborhoods identification on %d regions",
    length(neighbors_list)
  ))
  
  set.seed(seed)
  clust <- kmeans(
    x = neihgbors_agg,
    centers = n_neighborhoods,
    iter.max = 300,
    nstart = 25
  )
  
  sobj$neighborhoods[names(clust$cluster)] <- as.character(paste0("CN-", clust$cluster))
  sobj$neighborhoods[is.na(sobj$neighborhoods)] <- "none"
  
  t1 <- Sys.time()
  print(t1 - t0)
  sobj
}

myClip <- function(x, a, b) {
  ifelse(x <= a, a, ifelse(x >= b, b, x))
}

# Predict cluster labels from pre-computed nearest-neighbor graph
predict_labels_nn <- function(umap_test, train_labels, method) {
  k <- ncol(umap_test$nn[[1]]$idx)
  label.mat <- matrix(train_labels[umap_test$nn[[1]]$idx], ncol = k)
  
  knn.prob <- switch(
    method,
    "dist" = {
      sapply(levels(train_labels), function(cl, d, y) {
        rowSums(1 / d * (y == cl)) / rowSums(1 / d)
      },
      d = pmax(umap_test$nn[[1]]$dist, 1e-15),
      y = label.mat,
      simplify = FALSE,
      USE.NAMES = TRUE)
    },
    "vote" = {
      sapply(levels(train_labels), function(cl, y) {
        rowSums(y == cl) / ncol(y)
      },
      y = label.mat,
      simplify = FALSE,
      USE.NAMES = TRUE)
    }
  )
  
  knn.prob <- as.matrix(do.call("cbind.data.frame", knn.prob))
  knn.prob <- sweep(knn.prob, 1, rowSums(knn.prob), "/")
  
  knn.label <- levels(train_labels)[max.col(knn.prob, ties.method = "first")]
  factor(knn.label, levels(train_labels))
}

# Refine labels using UMAP-local neighborhood consensus
refine_labels <- function(
    sobj,
    label_name = "leiden",
    k_neighbors = 200,
    n_threads = 1,
    Kmean_k = 3
) {
  labels <- setNames(sobj@meta.data[, label_name], colnames(sobj))
  
  for (x in levels(labels)) {
    all_coords <- sobj@reductions$umap@cell.embeddings[which(labels == x), ]
    km <- kmeans(all_coords, Kmean_k)
    big_clus <- which.max(table(km$cluster))
    centroid <- km$centers[big_clus, ]
    dists <- raster::pointDistance(all_coords, centroid, lonlat = FALSE)
    ids <- dists > sd(dists)
    labels[names(which(ids))] <- NA
  }
  
  knn_res <- dbscan::kNN(
    x = sobj@reductions$umap@cell.embeddings[which(!is.na(labels)), ],
    query = sobj@reductions$umap@cell.embeddings[which(is.na(labels)), ],
    k = k_neighbors
  )
  
  names_no_na <- rownames(sobj@reductions$umap@cell.embeddings[which(!is.na(labels)), ])[knn_res$id]
  names_na <- rownames(sobj@reductions$umap@cell.embeddings[which(is.na(labels)), ])
  
  label_mat <- matrix(labels[names_no_na], nrow = nrow(knn_res$id), ncol = ncol(knn_res$id))
  new_labels <- setNames(collapse::fmode(t(label_mat), nthreads = n_threads), names_na)
  labels[names(new_labels)] <- new_labels
  
  sobj <- AddMetaData(sobj, labels, col.name = paste0(label_name, "_refined"))
  sobj
}




#数据清洗####
remove_small_batches <- function(seurat_obj, batch_key, min_cells = 10) {
  # 获取每个批次的细胞数
  batch_counts <- table(seurat_obj@meta.data[[batch_key]])
  
  # 找出细胞数大于等于 min_cells 的批次
  valid_batches <- names(batch_counts[batch_counts >= min_cells])
  
  # 过滤掉细胞数小于 min_cells 的批次
  seurat_filtered <- seurat_obj[, seurat_obj@meta.data[[batch_key]] %in% valid_batches]
  
  return(seurat_filtered)
}  

pca_analysis <- function(data, is.log = TRUE) {
  if (!is.log) {
    data <- log2(data + 1)
  }
  
  # 直接使用 prcomp 进行 PCA 计算
  # 假设输入的 data 格式为：行是样本，列是基因
  # prcomp 默认自带 center = TRUE（按列/基因中心化），非常安全
  pca_res <- prcomp(data, scale. = F) 
  
  # 计算方差贡献率
  percent <- round(pca_res$sdev^2 / sum(pca_res$sdev^2) * 100, 1)
  
  return(list(
    pcs = pca_res$x,       # pca_res$x 包含了已经乘以奇异值 D 的真实样本坐标
    variation = percent
  ))
}
plot_pca_scatter <- function(
    pcs, 
    pc.var, 
    group.name, 
    group, 
    color, 
    strokeSize, 
    pointSize, 
    strokeColor,
    alpha,
    title
){
  pair.pcs <- utils::combn(ncol(pcs), 2)
  pList <- list()
  for(i in 1:ncol(pair.pcs)){
    if(i == 1){
      x <- pair.pcs[1,i]
      y <- pair.pcs[2,i]
      p <- ggplot(mapping = aes(
        x = pcs[,x], 
        y = pcs[,y], 
        fill = group)) +
        xlab(paste0('PC', x, ' (', pc.var[x], '%)')) +
        ylab(paste0('PC', y, ' (', pc.var[y], '%)')) +
        geom_point(
          aes(fill = group), 
          pch = 21, 
          color = strokeColor, 
          stroke = strokeSize, 
          size = pointSize,
          alpha = alpha) +
        scale_x_continuous(breaks = scales::pretty_breaks(n = 5)) +
        scale_y_continuous(breaks = scales::pretty_breaks(n = 5)) +
        ggtitle(title) +
        theme(
          legend.position = "right",
          panel.background = element_blank(), 
          axis.line = element_line(colour = "black", size = 1.1),
          legend.background = element_blank(),
          legend.text = element_text(size = 12),
          legend.title = element_text(size = 14),
          legend.key = element_blank(),
          axis.text.x = element_text(size = 10),
          axis.text.y = element_text(size = 10),
          axis.title.x = element_text(size = 14),
          axis.title.y = element_text(size = 14)) +
        guides(fill = guide_legend(override.aes = list(size = 4))) + 
        scale_fill_manual(name = group.name, values = color)
      
      le <- ggpubr::get_legend(p)
    }else{
      x <- pair.pcs[1,i]
      y <- pair.pcs[2,i]
      p <- ggplot(mapping = aes(
        x = pcs[,x], 
        y = pcs[,y], 
        fill = group)) +
        xlab(paste0('PC', x, ' (',pc.var[x],  '%)')) +
        ylab(paste0('PC', y, ' (',pc.var[y], '%)')) +
        geom_point(
          aes(fill = group), 
          pch = 21, 
          color = strokeColor, 
          stroke = strokeSize,
          size = pointSize,
          alpha = alpha) +
        scale_x_continuous(breaks = scales::pretty_breaks(n = 5)) +
        scale_y_continuous(breaks = scales::pretty_breaks(n = 5)) +
        theme(
          panel.background = element_blank(), 
          axis.line = element_line(colour = "black", size = 1.1),
          legend.position = "none",
          axis.text.x = element_text(size = 10),
          axis.text.y = element_text(size = 10),
          axis.title.x = element_text(size = 14),
          axis.title.y = element_text(size = 14)) +
        scale_fill_manual(values = color, name = group.name)
    }
    p <- p + theme(legend.position = "right")
    xdens <- cowplot::axis_canvas(p, axis = "x")+
      geom_density(
        mapping = aes(
          x = pcs[,x], 
          fill = group),
        alpha = 0.7, 
        size = 0.2
      ) +
      theme(legend.position = "none") +
      scale_fill_manual(values = color)
    
    ydens <- cowplot::axis_canvas(
      p, 
      axis = "y", 
      coord_flip = TRUE) +
      geom_density(
        mapping = aes(
          x = pcs[,y],
          fill = group),
        alpha = 0.7,
        size = 0.2) +
      theme(legend.position = "none") +
      scale_fill_manual(name = group.name, values = color) +
      coord_flip()
    
    p1 <- insert_xaxis_grob(
      p,
      xdens,
      grid::unit(.2, "null"),
      position = "top"
    )
    p2 <- insert_yaxis_grob(
      p1,
      ydens,
      grid::unit(.2, "null"),
      position = "right"
    )
    pList[[i]] <- ggdraw(p2)
  }
  pList[[i+1]] <- le
  return(pList)}

pca_analysis_plot <- function(
    data,
    # 数据预处理参数
    is.log = FALSE,
    scale.features = FALSE, # 新增：是否对特征（基因）进行scale（除以标准差）
    # 分组与可视化参数
    group,                   # 必须：分组信息向量
    group.name = "Group",    # 图例名称
    color = NULL,            # 自定义颜色向量，长度需与group水平数一致
    # PCA绘图选择参数
    plot.pc.pairs = 2,       # 绘制前N对PC，可设为数值或向量c(1,2,3)
    title = "PCA Analysis",
    # 图形细节参数
    strokeColor = "black",
    strokeSize = 0.5,
    pointSize = 3,
    alpha = 0.8,
    # 输出控制
    return.type = "plot",    # "plot": 返回图形；"all": 返回列表(包含pca结果和图形)
    verbose = TRUE           # 是否打印解释方差信息
) {
  # 1. 加载必要包（静默加载）
  suppressPackageStartupMessages({
    if(!require(ggplot2, quietly = TRUE)) install.packages("ggplot2")
    if(!require(cowplot, quietly = TRUE)) install.packages("cowplot")
    if(!require(ggpubr, quietly = TRUE)) install.packages("ggpubr")
    library(ggplot2); library(cowplot); library(ggpubr)
  })
  
  # 2. 数据预处理
  if(verbose) message("1. 数据预处理中...")
  if (!is.log) {
    data <- log2(data + 1)
  }
  
  # 数据转置：行变为样本，列变为特征（基因）
  data_t <- t(data)
  
  # 中心化（必须）和可选的标准化
  data_scaled <- scale(data_t, center = TRUE, scale = scale.features)
  
  # 3. PCA计算（使用svd）
  if(verbose) message("2. 进行PCA计算...")
  svd_result <- svd(data_scaled)
  pcs <- svd_result$u %*% diag(svd_result$d)  # 样本的PC得分
  
  # 计算方差贡献百分比
  percent_var <- round((svd_result$d^2) / sum(svd_result$d^2) * 100, 1)
  
  # 设置列名
  colnames(pcs) <- paste0("PC", 1:ncol(pcs))
  
  if(verbose) {
    message(paste0("  前5个主成分解释方差: ", 
                   paste(percent_var[1:5], collapse="%, "), "%"))
    message(paste0("  累计解释方差(PC1-3): ", 
                   sum(percent_var[1:3]), "%"))
  }
  
  # 4. 准备分组信息
  if(length(group) != nrow(pcs)) {
    stop("分组向量长度必须与样本数一致")
  }
  group <- as.factor(group)
  
  # 设置默认颜色（如果未提供）
  if(is.null(color)) {
    n_groups <- length(levels(group))
    color_palette <- c("#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", 
                       "#FF7F00", "#FFFF33", "#A65628", "#F781BF")
    color <- color_palette[1:n_groups]
    names(color) <- levels(group)
  }
  
  # 5. 确定要绘制的PC对
  if(length(plot.pc.pairs) == 1 && is.numeric(plot.pc.pairs)) {
    # 如果输入单个数字N，绘制前N对主成分
    pc_pairs <- combn(min(plot.pc.pairs, ncol(pcs)), 2)
  } else {
    # 如果输入向量，绘制指定主成分对
    pc_pairs <- combn(plot.pc.pairs, 2)
  }
  
  # 6. 创建图形列表
  if(verbose) message("3. 生成可视化图形...")
  plot_list <- list()
  
  # 生成第一个图（包含图例）
  for(i in 1:ncol(pc_pairs)) {
    x_pc <- pc_pairs[1, i]
    y_pc <- pc_pairs[2, i]
    
    # 创建基础散点图
    p <- ggplot(data.frame(pcs), 
                aes(x = .data[[paste0("PC", x_pc)]], 
                    y = .data[[paste0("PC", y_pc)]], 
                    fill = group)) +
      geom_point(pch = 21, color = strokeColor, 
                 stroke = strokeSize, size = pointSize, alpha = alpha) +
      xlab(paste0("PC", x_pc, " (", percent_var[x_pc], "%)")) +
      ylab(paste0("PC", y_pc, " (", percent_var[y_pc], "%)")) +
      ggtitle(ifelse(i == 1, title, "")) +
      scale_fill_manual(name = group.name, values = color) +
      theme_minimal() +
      theme(
        panel.grid = element_blank(),
        panel.border = element_rect(fill = NA, color = "black", size = 0.8),
        plot.title = element_text(hjust = 0.5, size = 14),
        legend.position = ifelse(i == 1, "right", "none"),
        axis.text = element_text(size = 10),
        axis.title = element_text(size = 12)
      )
    
    # 添加边际密度图（仅前3对PC）
    if(i <= 3) {
      # X轴边际密度
      xdens <- axis_canvas(p, axis = "x") +
        geom_density(data = data.frame(pcs, group), 
                     aes(x = .data[[paste0("PC", x_pc)]], fill = group),
                     alpha = 0.5, size = 0.2) +
        scale_fill_manual(values = color)
      
      # Y轴边际密度
      ydens <- axis_canvas(p, axis = "y", coord_flip = TRUE) +
        geom_density(data = data.frame(pcs, group), 
                     aes(x = .data[[paste0("PC", y_pc)]], fill = group),
                     alpha = 0.5, size = 0.2) +
        scale_fill_manual(values = color) +
        coord_flip()
      
      # 组合图形
      p <- insert_xaxis_grob(p, xdens, grid::unit(0.15, "null"), position = "top")
      p <- insert_yaxis_grob(p, ydens, grid::unit(0.15, "null"), position = "right")
    }
    
    plot_list[[i]] <- ggdraw(p)
  }
  
  # 7. 提取图例（仅第一个）
  if(length(plot_list) > 0) {
    first_plot <- ggplot(data.frame(pcs), 
                         aes(x = PC1, y = PC2, fill = group)) +
      geom_point() +
      scale_fill_manual(name = group.name, values = color) +
      theme(legend.position = "right")
    
    legend <- get_legend(first_plot)
    plot_list[["legend"]] <- legend
  }
  
  # 8. 返回结果
  if(return.type == "all") {
    result <- list(
      pca_result = list(
        pc_scores = pcs,
        percent_var = percent_var,
        svd = list(d = svd_result$d, u = svd_result$u, v = svd_result$v)
      ),
      plots = plot_list,
      metadata = list(
        groups = group,
        colors = color,
        n_pcs_plotted = ncol(pc_pairs)
      )
    )
    return(result)
  } else {
    # 如果只画了一对PC，直接返回图形对象
    if(length(plot_list) == 1) {
      return(plot_list[[1]])
    } else {
      return(plot_list)
    }
  }
}


#functions 数据清洗###
# 1. 获取基因注释
filter_genes_matrix <- function(expr_matrix, 
                         protein_coding_only = TRUE,
                         remove_mitochondrial = TRUE,
                         remove_ribosomal = TRUE, 
                         remove_xy = TRUE,
                         min_cpm = 1, 
                         min_samples = 0.1) {
  library(org.Hs.eg.db)
  # 获取基因注释
  detailed_info <- AnnotationDbi::select(org.Hs.eg.db,
                          keys = rownames(expr_matrix),
                          columns = c("SYMBOL", "GENETYPE", "CHR"),
                          keytype = "SYMBOL")
  
  
  # 计算CPM并过滤低表达基因
  cpm_matrix <- apply(expr_matrix, 2, function(x) (x/sum(x)) * 1e6)
  keep_expr <- rowSums(cpm_matrix >= min_cpm) >= (ncol(expr_matrix) * min_samples)
  filtered <- expr_matrix[keep_expr, ]
  # 构建过滤条件
  gene_info=detailed_info
  keep_conditions <- rep(TRUE, nrow(gene_info))
  if(protein_coding_only) {
    keep_conditions <- keep_conditions & (gene_info$GENETYPE == "protein-coding")
  }
  if(remove_ribosomal) {
    keep_conditions <- keep_conditions & !str_detect(gene_info$SYMBOL, "^RPS|^RPL|^MRPS|^MRPL|^MT")
  }
  
  if(remove_xy) {
    keep_conditions <- keep_conditions & !(gene_info$CHR %in% c("X", "Y"))
  }
  
  # 应用过滤
  keep_genes <- gene_info$SYMBOL[keep_conditions]
  final_matrix <- filtered[rownames(filtered) %in% keep_genes, ]
  
  # 输出统计信息
  cat("原始基因:", nrow(expr_matrix), 
      "→ 过滤后:", nrow(final_matrix), 
      "(", round(nrow(final_matrix)/nrow(expr_matrix)*100, 1), "%)\n")
  
  return(final_matrix)
}
filter_genes_gene <- function(gene, 
                         protein_coding_only = TRUE,
                         remove_mitochondrial = TRUE,
                         remove_ribosomal = TRUE, 
                         remove_xy = TRUE) {
  library(org.Hs.eg.db)
  # 获取基因注释
  detailed_info <- AnnotationDbi::select(org.Hs.eg.db,
                          keys = gene,
                          columns = c("SYMBOL", "GENENAME", "GENETYPE", 
                                      "CHR", "CHRLOC", "CHRLOCEND", 
                                      "ENSEMBL", "ENTREZID", "UNIPROT"),
                          keytype = "SYMBOL")
  # 构建过滤条件
  gene_info=detailed_info
  keep_conditions <- rep(TRUE, nrow(gene_info))
  if(protein_coding_only) {
    keep_conditions <- keep_conditions & (gene_info$GENETYPE == "protein-coding")
  }
  if(remove_ribosomal) {
    keep_conditions <- keep_conditions & !str_detect(gene_info$SYMBOL, "^RPS|^RPL|^MRPS|^MRPL|^MT")
  }
  
  if(remove_xy) {
    keep_conditions <- keep_conditions & !(gene_info$CHR %in% c("X", "Y"))
  }
  
  # 应用过滤
  keep_genes <- gene_info$SYMBOL[keep_conditions]
  return(keep_genes)
}
filter_genes_seurat <- function(obj, 
                                assay = "RNA",
                                protein_coding_only = TRUE,
                                remove_mitochondrial = TRUE,
                                remove_ribosomal = TRUE, 
                                remove_xy = TRUE,
                                min_cpm = 0, 
                                min_samples = 0) {
  library(org.Hs.eg.db)
  library(stringr)
  library(Seurat)
  library(Matrix)
  
  # 1. 获取原始矩阵（通常使用 counts 槽位计算 CPM）
  expr_matrix <- GetAssayData(obj, assay = assay,layer = "counts")
  all_genes <- rownames(obj)
  
  # 2. 获取基因注释信息
  # 注意：select 可能会返回一对多的匹配，这里取唯一值
  gene_info <- AnnotationDbi::select(org.Hs.eg.db,
                      keys = all_genes,
                      columns = c("SYMBOL", "GENETYPE", "CHR"),
                      keytype = "SYMBOL")
  # 处理重复匹配，保留第一条
  gene_info <- gene_info[!duplicated(gene_info$SYMBOL), ]
  
  # 3. 构建【生物学类别】过滤条件
  keep_bio <- rep(TRUE, nrow(gene_info))
  
  if(protein_coding_only) {
    keep_bio <- keep_bio & (!is.na(gene_info$GENETYPE) & gene_info$GENETYPE == "protein-coding")
  }
  
  # 移除核糖体及线粒体基因 (按照你之前的逻辑，MT 也放在这里)
  if(remove_ribosomal) {
    # 如果 remove_mitochondrial 也是 TRUE，这里正则匹配 MT 基因
    pattern <- "^RPS|^RPL|^MRPS|^MRPL"
    if(remove_mitochondrial) pattern <- paste0(pattern, "|^MT-")
    keep_bio <- keep_bio & !str_detect(gene_info$SYMBOL, pattern)
  }
  
  if(remove_xy) {
    keep_bio <- keep_bio & !(gene_info$CHR %in% c("X", "Y"))
  }
  
  # 获取通过生物学过滤的基因名
  bio_pass_genes <- gene_info$SYMBOL[keep_bio]
  
  # 4. 构建【表达量】过滤条件 (基于 CPM)
  # 使用 Matrix 库的方法处理稀疏矩阵以节省内存
  cell_sums <- colSums(expr_matrix)
  # 计算哪些基因在至少 min_samples 比例的细胞中 CPM >= min_cpm
  # 这里逻辑：count / cell_sum * 1e6 >= min_cpm  => count >= (min_cpm * cell_sum / 1e6)
  pass_count <- rowSums(expr_matrix >= (min_cpm * cell_sums / 1e6))
  expr_pass_genes <- all_genes[pass_count >= (ncol(obj) * min_samples)]
  
  # 5. 取交集并过滤 Seurat 对象
  final_genes <- intersect(bio_pass_genes, expr_pass_genes)
  
  # 这一步是关键：直接对 Seurat 对象取子集
  filtered_obj <- obj[final_genes, ]
  
  # 输出统计
  cat("--- 过滤统计 ---\n")
  cat("原始基因总数:", length(all_genes), "\n")
  cat("通过生物学过滤:", length(bio_pass_genes), "\n")
  cat("通过表达量过滤:", length(expr_pass_genes), "\n")
  cat("最终保留基因:", length(final_genes), "\n")
  cat("保留比例:", round(length(final_genes)/length(all_genes)*100, 2), "%\n")
  
  return(filtered_obj)
}

filter_patient_specific_genes <- function(obj, threshold = 0.8, whitelist = NULL, assay = "RNA") {
  message("Step 1: Calculating patient-level expression matrix...")
  # 获取 Raw Counts
  counts <- Seurat::GetAssayData(obj, assay = assay, slot = "counts")
  idents <- obj$orig.ident
  # 计算每个病人的 Sum Counts (Pseudobulk)
  freq_pt <- sapply(unique(idents), function(x) {
    return(Matrix::rowSums(counts[, idents == x, drop = FALSE]))
  })
  message("Step 2: Normalizing and calculating Gini coefficients...")
  # CPM 标准化 (Log)
  freq_pt_cpm <- edgeR::cpm(freq_pt, log = TRUE, prior.count = 1)
  # 计算 Gini 系数
  gini_pt <- apply(freq_pt_cpm, 1, reldist::gini)
  # 识别病人特异性基因
  pt_specific_genes <- names(which(gini_pt > threshold))
  # 执行白名单保护
  if (!is.null(whitelist)) {
    protected <- intersect(pt_specific_genes, whitelist)
    if (length(protected) > 0) {
      message(paste("Protecting", length(protected), "genes in whitelist..."))
      pt_specific_genes <- setdiff(pt_specific_genes, whitelist)
    }
  }
  message(paste("Total genes to remove:", length(pt_specific_genes)))
  genes_to_keep <- setdiff(rownames(obj), pt_specific_genes)
  obj_filtered <- subset(obj, features = genes_to_keep)
  return(obj_filtered)
}






mediangene_summary <- function(seurat_obj, sample_column = "orig.ident") {
  if (!sample_column %in% names(seurat_obj@meta.data)) {
    stop("在metadata中找不到列: '", sample_column, "'")
  }
  
  meta_data <- seurat_obj@meta.data
  meta_data$sample <- meta_data[[sample_column]]
  
  summary_table <- meta_data %>%
    group_by(sample) %>%
    summarise(
      cells = n(),
      median_genes = median(nFeature_RNA, na.rm = TRUE),
      median_umi = median(nCount_RNA, na.rm = TRUE)
    ) %>%
    arrange(desc(cells))
  
  cat("=== Seurat对象样本统计 ===\n")
  print(summary_table, n = Inf)
  
  cat("\n总计细胞数:", ncol(seurat_obj), "\n")
  cat("样本数量:", length(unique(meta_data$sample)), "\n")
  
  return(invisible(as.data.frame(summary_table)))
}

select_cell <- function(seurat_obj, identities) {
  # 获取当前激活的细胞标识
  current_idents <- as.character(Idents(seurat_obj))
  
  # 检查输入的细胞群是否存在于数据中
  if (!all(identities %in% current_idents)) {
    stop("部分指定的细胞群在当前的 Idents 中不存在。")
  }
  
  # 选取匹配的细胞
  selected_cells <- WhichCells(seurat_obj, idents = identities)
  
  # 返回子集
  return(subset(seurat_obj, cells = selected_cells))
}

# 选择排除特定细胞群
drop_cell <- function(seurat_obj, identities) {
  # 获取当前激活的细胞标识
  current_idents <- as.character(Idents(seurat_obj))
  
  # 检查输入的细胞群是否存在于数据中
  if (!all(identities %in% current_idents)) {
    stop("部分指定的细胞群在当前的 Idents 中不存在。")
  }
  
  # 获取需要保留的细胞
  keep_idents <- setdiff(unique(current_idents), identities)
  kept_cells <- WhichCells(seurat_obj, idents = keep_idents)
  
  # 返回子集
  return(subset(seurat_obj, cells = kept_cells))
}

func_bar = function(var_df, var_x, var_fill, var_pos, var_cols, celltype) {
  # create barplot
  p1 = ggplot(var_df) +
    geom_bar(aes_string(x = var_x, fill = var_fill), position = var_pos) + 
    xlab("") + ylab("") + scale_fill_manual(values = var_cols) +
    theme(axis.ticks.x = element_blank(), axis.title.y = element_blank(), 
          panel.background = element_blank(),axis.title.x = element_blank(), 
          axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, margin = margin(2,0,0,0, "pt")), axis.ticks = element_blank(), 
          legend.title = element_blank())
  # theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
  #         legend.text = element_text(),
  #         panel.background = element_blank())
  
  # save the plot
  ggsave(p1, file = paste0(save_path, "/p_bar", celltype,"_", var_pos, "_", var_fill, "_", var_x, ".pdf"), width = 4, height = 3) #12, 6.5
  ggsave(p1, file = paste0(save_path, "/p_bar", celltype,"_", var_pos, "_", var_fill, "_", var_x, ".png"), width = 4, height = 3) #12, 6.5
  return(p1)
}

func_cluster_vst = function(tum_int = seu_object, var_split = var_split, dims = dims, k.param = k.param, markers1 = fts1, markers2 = fts2, 
                            markers3 = fts3, markers4 = fts4,
                            var_scale = var_scale,
                            cols = colors_canv,
                            ref_set = NULL,
                            save_path = save_path){
  
  DefaultAssay(tum_int) <- "RNA"
  message("splitting object....1/8")
  tum.sep.list   <- SplitObject(object = tum_int, split.by = var_split)
  reference.list <- tum.sep.list[names(tum.sep.list)]
  
  #var_regex = '^HLA-|^IG[HJKL]|^RNA|^MT|^RP'
  var_regex = "TR[ABDG][VDJ]|^IG[HJKL]|PLCG2"
  stress_sig = list(c("JUNB", "JUN", "FOS","FOSB", "DNAJB1", "HSPA1A", "HSPA1B", "CXCL8","CXCL1","HMOX1","SAT1","SOD2","CXCL3","AKR1C1","GAPDH","TXN","CXCL2","EDNRB","MEDAG","CD59",    
                      "EIF5A","CLEC2B","TXNRD1","TPI1","SERPINE1", "SLC43A3","PRDX1","PGAM1","WTAP","ADRM1","EIF3I","PRELID1","RAD23A",  
                      "TUBB","PSMB2","ATP1A1","MPZL1","NEAT1","PIM3","AKR1C2","HSPA5"))
  
  message("normalizing object....2/8")
  for (i in 1:length(tum.sep.list)) {
    message(i)
    reference.list[[i]] <- NormalizeData(reference.list[[i]])
    reference.list[[i]] <- AddModuleScore(reference.list[[i]], features = stress_sig, assay = "RNA", name = "stress_mod_rna")
    reference.list[[i]] <- FindVariableFeatures(reference.list[[i]], selection.method = "vst", nfeatures = 5000)
    reference.list[[i]]@assays$RNA@var.features = reference.list[[i]]@assays$RNA@var.features[!str_detect(reference.list[[i]]@assays$RNA@var.features, var_regex)]
    reference.list[[i]]@assays$RNA@var.features = reference.list[[i]]@assays$RNA@var.features[!reference.list[[i]]@assays$RNA@var.features %in% stress_sig]
  }}
  
heatmap_patient_custom_color = function(scdata, markers, highlight_genes, 
                                        group_col = "ANPY", 
                                        clinical_cols = c("Stage", "Grade"),
                                        group_custom_colors = NULL) { # 新增参数
  
  # 1. Pseudobulk 聚合
  mean_gene_exp <- AverageExpression(scdata, assays = 'RNA', slot = 'data', 
                                     features = markers, group.by = "orig.ident")$RNA %>% as.matrix()
  colnames(mean_gene_exp) <- gsub("[.-]", "_", colnames(mean_gene_exp))
  htdf <- t(scale(t(mean_gene_exp)))
  
  # 2. 提取临床信息
  patient_meta <- as.data.frame(scdata@meta.data) %>%
    dplyr::select(orig.ident, all_of(group_col), all_of(clinical_cols)) %>%
    # 2. 去重，确保每个病人只有一行
    distinct(orig.ident,.keep_all = T) %>%
    # 3. 核心修复：清除所有潜在的行名/索引
    remove_rownames() %>% 
    # 4. 重新将 orig.ident 设为行名
    column_to_rownames("orig.ident")
  
  patient_meta <- patient_meta[colnames(htdf), , drop = FALSE]
  
  # 3. 动态构建颜色列表
  col_list <- list()
  
  for (col_name in colnames(patient_meta)) {
    vec <- patient_meta[[col_name]]
    
    # 针对主分组 group_col 的特殊处理
    if (col_name == group_col && !is.null(group_custom_colors)) {
      col_list[[col_name]] <- group_custom_colors
    } else if (is.numeric(vec)) {
      # 连续变量渐变色
      col_list[[col_name]] <- colorRamp2(c(min(vec, na.rm=T), max(vec, na.rm=T)), c("white", "orange"))
    } else {
      # 离散变量自动分配颜色
      unique_vals <- sort(unique(as.character(vec)))
      col_list[[col_name]] <- setNames(brewer.pal(max(3, length(unique_vals)), "Pastel1")[1:length(unique_vals)], unique_vals)
    }
  }
  
  # 4. 构建顶部注释
  top_anno = HeatmapAnnotation(
    df = patient_meta,
    col = col_list,
    annotation_name_side = "right",
    simple_anno_size = unit(5, 'mm'),
    gap = unit(1, "mm")
  )
  
  # 5. 右侧基因标记
  gene_idx <- which(rownames(htdf) %in% highlight_genes)
  right_anno = rowAnnotation(
    mark_gene = anno_mark(at = gene_idx, labels = rownames(htdf)[gene_idx], 
                          labels_gp = gpar(fontsize = 10, fontface = "italic"))
  )
  
  # 6. 绘图
  col_fun = circlize::colorRamp2(
    breaks=c(-2, 0, 2), colors=c("navy", "white", "firebrick2"))
  
  p=Heatmap(htdf, name = "Z-score", col = col_fun,
            top_annotation = top_anno, right_annotation = right_anno,
            column_split = patient_meta[[group_col]],
            cluster_columns = TRUE, cluster_rows = TRUE,
            show_row_names = FALSE, show_column_names = F,
            show_row_dend=F,show_column_dend=F,
            column_names_gp = gpar(fontsize = 8),
            rect_gp = gpar(col = "white", lwd = 0.5),
            heatmap_legend_param = list(direction = "horizontal"))
  
  # 7. 保存
  pdf("Manual_Color_Heatmap.pdf", width = 8, height = 9)
  draw(p, heatmap_legend_side = "bottom", annotation_legend_side = "right")
  dev.off()
}
  
#美化作图####
#' 绘制高颜值单细胞分组气泡图 (GroupDotPlot)
#'
#' @param srt Seurat 单细胞对象 (兼容 Seurat v4/v5)
#' @param features 基因向量或命名列表 (传入 list 时自动按组切块展示分面)
#' @param group.by 细胞分组变量 (元数据列名，默认为 NULL 即使用 Idents(srt))
#' @param assay 使用的 Assay (默认 DefaultAssay(srt))
#' @param layer 提取表达量的层/插槽 (默认 "data")
#' @param scale 是否对基因平均表达量进行 Z-score 标准化 (TRUE 或 FALSE)
#' @param scale_min 表达量/Z-score 下限截断值 (默认 -2)
#' @param scale_max 表达量/Z-score 上限截断值 (默认 2)
#' @param dot_min 最小点大小 (默认 0)
#' @param dot_scale 最大点大小 (默认 6)
#' @param col_palette 渐变配色方案 (可选 "RdBu", "Spectral", "Viridis", 或自定义颜色向量)
#' @param flip 是否翻转坐标轴 (默认 FALSE 为 X 轴基因，Y 轴分组；TRUE 为 X 轴分组，Y 轴基因)
#' @param cluster_groups 是否对细胞分组 (Y轴) 进行层次聚类排序 (默认 FALSE)
#'
#' @return ggplot2 对象
#' @export
GroupDotPlot <- function(srt,
                         features,
                         group.by = NULL,
                         assay = NULL,
                         layer = "data",
                         scale = TRUE,
                         scale_min = -2,
                         scale_max = 2,
                         dot_min = 0,
                         dot_scale = 6,
                         col_palette = "RdBu",
                         flip = FALSE,
                         cluster_groups = FALSE) {
  # 1. 依赖库检查
  for (pkg in c("Seurat", "ggplot2", "Matrix", "dplyr", "tidyr", "scales")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop(sprintf("Package '%s' is required. Please install it first.", pkg), call. = FALSE)
    }
  }
  
  if (is.null(assay)) {
    assay <- Seurat::DefaultAssay(srt)
  }
  
  # 2. 解析 features 与 分组信息
  is_feature_list <- is.list(features)
  if (is_feature_list) {
    feature_df <- data.frame(
      Feature = unlist(features, use.names = FALSE),
      FeatureGroup = rep(names(features), times = vapply(features, length, integer(1))),
      stringsAsFactors = FALSE
    )
    feature_names <- feature_df$Feature
  } else {
    feature_names <- as.character(features)
    feature_df <- data.frame(Feature = feature_names, stringsAsFactors = FALSE)
  }
  
  # 3. 提取矩阵数据 (兼容 Seurat v4/v5)
  all_features <- rownames(srt[[assay]])
  valid_idx <- feature_names %in% all_features
  valid_features <- feature_names[valid_idx]
  
  if (length(valid_features) == 0) {
    stop("None of the specified features were found in the assay.", call. = FALSE)
  }
  if (length(valid_features) < length(feature_names)) {
    missing_feats <- feature_names[!valid_idx]
    warning(paste0("Features omitted (not found): ", paste(missing_feats, collapse = ", ")))
    feature_df <- feature_df[feature_df$Feature %in% valid_features, , drop = FALSE]
  }
  
  raw_mat <- tryCatch({
    SeuratObject::GetAssayData(srt, assay = assay, layer = layer)
  }, error = function(e) {
    SeuratObject::GetAssayData(srt, assay = assay, slot = layer)
  })
  
  expr_mat <- raw_mat[valid_features, , drop = FALSE]
  
  # 4. 获取分组向量
  if (is.null(group.by)) {
    group_vec <- Seurat::Idents(srt)
  } else {
    if (!group.by %in% colnames(srt@meta.data)) {
      stop(sprintf("Column '%s' not found in seurat metadata.", group.by), call. = FALSE)
    }
    group_vec <- srt@meta.data[[group.by]]
  }
  group_vec <- as.factor(group_vec)
  group_levels <- levels(group_vec)
  
  # 5. 统计各组平均表达量与表达比例
  plot_data_list <- list()
  
  for (grp in group_levels) {
    cells_idx <- which(group_vec == grp)
    if (length(cells_idx) > 0) {
      sub_mat <- expr_mat[, cells_idx, drop = FALSE]
      avg_exp <- Matrix::rowMeans(sub_mat)
      pct_exp <- Matrix::rowSums(sub_mat > 0) / length(cells_idx) * 100
    } else {
      avg_exp <- rep(0, length(valid_features))
      pct_exp <- rep(0, length(valid_features))
    }
    plot_data_list[[grp]] <- data.frame(
      Feature = valid_features,
      Group = grp,
      AvgExp = avg_exp,
      PctExp = pct_exp,
      stringsAsFactors = FALSE
    )
  }
  
  plot_data <- do.call(rbind, plot_data_list)
  
  # 6. Z-score 标准化与截断
  if (isTRUE(scale)) {
    plot_data <- plot_data %>%
      dplyr::group_by(Feature) %>%
      dplyr::mutate(
        ExpVal = as.vector(scale(AvgExp)),
        ExpVal = ifelse(is.na(ExpVal), 0, ExpVal),
        ExpVal = pmin(pmax(ExpVal, scale_min), scale_max)
      ) %>%
      dplyr::ungroup()
    legend_title <- "Mean Exp\n(Z-score)"
  } else {
    plot_data$ExpVal <- plot_data$AvgExp
    legend_title <- "Mean Exp"
  }
  
  # 7. 合并基因分组信息并设定因子顺序
  if (is_feature_list) {
    plot_data <- dplyr::left_join(plot_data, feature_df, by = "Feature")
    plot_data$Feature <- factor(plot_data$Feature, levels = unique(feature_df$Feature))
    plot_data$FeatureGroup <- factor(plot_data$FeatureGroup, levels = unique(feature_df$FeatureGroup))
  } else {
    plot_data$Feature <- factor(plot_data$Feature, levels = unique(valid_features))
  }
  
  # 聚类分组排序 (可选)
  if (isTRUE(cluster_groups) && length(group_levels) > 2) {
    wide_mat <- plot_data %>%
      dplyr::select(Feature, Group, ExpVal) %>%
      tidyr::pivot_wider(names_from = Feature, values_from = ExpVal) %>%
      tibble::column_to_rownames("Group")
    group_hclust <- stats::hclust(stats::dist(as.matrix(wide_mat)))
    plot_data$Group <- factor(plot_data$Group, levels = group_hclust$labels[group_hclust$order])
  } else {
    plot_data$Group <- factor(plot_data$Group, levels = group_levels)
  }
  
  # 8. 调色板设置
  if (length(col_palette) == 1) {
    if (col_palette == "RdBu") {
      colors <- c("#2166AC", "#67A9CF", "#F7F7F7", "#FDDBC7", "#EF8A62", "#B2182B")
    } else if (col_palette == "Spectral") {
      colors <- rev(c("#9E0142", "#D53E4F", "#F46D43", "#FDAE61", "#FEE08B", "#FFFFBF", "#E6F598", "#ABDDA4", "#66C2A5", "#3288BD", "#5E4FA2"))
    } else if (col_palette == "Viridis") {
      colors <- c("#440154", "#3B528B", "#21908C", "#5DC863", "#FDE725")
    } else {
      colors <- c("#313695", "#FFFFBF", "#A50026")
    }
  } else {
    colors <- col_palette
  }
  
  # 9. ggplot2 绘图
  p <- ggplot2::ggplot(plot_data, ggplot2::aes(x = Feature, y = Group)) +
    ggplot2::geom_point(ggplot2::aes(size = PctExp, color = ExpVal)) +
    ggplot2::scale_size_continuous(
      name = "Percent\nExpressed (%)",
      range = c(dot_min, dot_scale),
      limits = c(0, 100),
      breaks = c(0, 25, 50, 75, 100)
    ) +
    ggplot2::scale_color_gradientn(
      name = legend_title,
      colors = colors,
      guide = ggplot2::guide_colorbar(
        frame.colour = "black",
        ticks.colour = "black",
        barwidth = 0.8,
        barheight = 4
      )
    ) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(
      panel.grid.major = ggplot2::element_line(color = "grey92", linewidth = 0.4),
      panel.grid.minor = ggplot2::element_blank(),
      panel.border = ggplot2::element_rect(colour = "black", fill = NA, linewidth = 0.8),
      axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 1, color = "black", size = 10),
      axis.text.y = ggplot2::element_text(color = "black", size = 10),
      axis.title = ggplot2::element_blank(),
      legend.title = ggplot2::element_text(size = 9, face = "bold"),
      legend.text = ggplot2::element_text(size = 8),
      legend.box.spacing = ggplot2::unit(0.2, "cm"),
      strip.background = ggplot2::element_rect(fill = "grey95", colour = "black", linewidth = 0.6),
      strip.text = ggplot2::element_text(face = "bold", size = 10)
    )
  
  # 10. 分块与轴翻转处理
  if (is_feature_list && !flip) {
    p <- p + ggplot2::facet_grid(~ FeatureGroup, scales = "free_x", space = "free_x")
  } else if (is_feature_list && flip) {
    p <- p + ggplot2::facet_grid(FeatureGroup ~ ., scales = "free_y", space = "free_y")
  }
  
  if (isTRUE(flip)) {
    p <- p + ggplot2::coord_flip()
  }
  
  return(p)
}
VolcanoPlot <- function(allmarkers,project="ALL",combine=T){
  de_df=allmarkers  
  dir.create("./Allmakers and GSEA")
  dir.create("./Allmakers and GSEA/VolcanoPlot")
  x_metric = "diff_pct"
  de_df[, "diff_pct"] <- de_df[, "pct.1"] - de_df[, "pct.2"]
  de_df[, "-log10padj"] <- -log10(de_df[, "p_val_adj"])
  de_df[, "DE"] <- FALSE
  de_df[with(de_df, eval(rlang::parse_expr("p_val_adj < 0.05"))), "DE"] <- TRUE
  
  x_upper <- quantile(de_df[["avg_log2FC"]][is.finite(de_df[["avg_log2FC"]])], c(0.99, 1))
  x_lower <- quantile(de_df[["avg_log2FC"]][is.finite(de_df[["avg_log2FC"]])], c(0.01, 0))
  x_upper <- ifelse(x_upper[1] > 0, x_upper[1],x_upper[2])
  x_lower <- ifelse(x_lower[1] < 0, x_lower[1],x_lower[2])
  if (x_upper > 0 & x_lower < 0) {
    value_range <- min(abs(c(x_upper, x_lower)), na.rm = TRUE)
    x_upper <- value_range
    x_lower <- -value_range
  }
  de_df[, "border"] <- FALSE
  de_df[de_df[["avg_log2FC"]] > x_upper, "border"] <- TRUE
  de_df[de_df[["avg_log2FC"]] < x_lower, "border"] <- TRUE
  de_df[["score"]]=de_df[["avg_log2FC"]]
  de_df[de_df[["score"]] > x_upper, "score"] <- x_upper
  de_df[de_df[["score"]] <x_lower, "score"] <- x_lower
  de_df[, "y"] <- de_df[, "avg_log2FC"]
  de_df[, "x"] <- de_df[, "diff_pct"]
  de_df <- de_df[order(abs(de_df[, "avg_log2FC"]), decreasing = FALSE, na.last = FALSE), , drop = FALSE]
  de_df[, "distance"] <- de_df[, "x"]^2 + de_df[, "y"]^2
  if(!is.null(de_df$cluster)){
    top10 <- de_df%>% group_by(cluster) %>%  filter(avg_log2FC > 0& p_val_adj<0.05) %>%top_n(w =avg_log2FC, n = 10)
    top10_ <- de_df%>% group_by(cluster) %>%  filter(avg_log2FC < 0& p_val_adj<0.05) %>%top_n(w =-avg_log2FC, n = 10)
    top20=rbind(top10,top10_)}else{
      top10=top_n(de_df,w =avg_log2FC, n = 10)
      top10_=top_n(de_df,w =-avg_log2FC, n = 10)
      top20=rbind(top10,top10_)
      top20$cluster="TOP DEGs"
      de_df$cluster="TOP DEGs"
      top20$gene=row.names(top20)
    }
  jitter <- position_jitter(width = 0.002, height = 0.002, seed = 11)
  pt.size=1
  pt.alpha=1
  palette = "RdBu"
  cols.highlight = "black"
  sizes.highlight = 1
  alpha.highlight = 1
  stroke.highlight = 0.5
  nlabel = 5
  label.fg = "black"
  label.bg = "white"
  label.bg.r = 0.1
  label.size = 4
  aspect.ratio = NULL
  xlab =" diff_pct"
  ylab = "log2FC"
  theme_use = "theme_scp"
  theme_args = list()
  combine = TRUE
  nrow = NULL
  ncol = NULL
  byrow = TRUE
  library(ggrepel)
  library(scales)
  library(patchwork)
  rescale <- function(x, from = range(x, na.rm = TRUE, finite = TRUE), to = c(0, 1)) {
    if (zero_range(from) || zero_range(to)) {
      return(ifelse(is.na(x), NA, mean(to)))
    } else {
      return((x - from[1]) / diff(from) * diff(to) + to[1])
    }
  }
  plist <- list()
  if(is.null(de_df$cluster)){
    df <- de_df
    df$gene=row.names(df)
    group="TOP DEGs"}
  for (group in levels(de_df[["cluster"]])) {
    df <- de_df[de_df[["cluster"]] == group, ,drop = FALSE]
    if (nrow(df) == 0) {
      next}
    x_nudge <- diff(range(df$x)) * 0.05
    df[, "label"] <- FALSE
    features_label = dplyr::filter(top20,cluster==group)
    features_label = features_label$gene
    if (is.null(features_label)) {
      df[df[["y"]] >= 0, ][head(order(df[df[["y"]] >= 0, "distance"], decreasing = TRUE), nlabel), "label"] <- TRUE
      df[df[["y"]] < 0, ][head(order(df[df[["y"]] < 0, "distance"], decreasing = TRUE), nlabel), "label"] <- TRUE
    } else {
      df[df[["gene"]] %in% features_label, "label"] <- TRUE
    }
    p <- ggplot2::ggplot() +
      geom_point(data = df[!df[["DE"]] & !df[["border"]], , drop = FALSE], aes(x = x, y = y, color = score), size = pt.size, alpha = pt.alpha) +
      geom_point(data = df[!df[["DE"]] & df[["border"]], , drop = FALSE], aes(x = x, y = y, color = score), size = pt.size, alpha = pt.alpha, position = jitter) +
      geom_point(data = df[df[["DE"]] & !df[["border"]], , drop = FALSE], aes(x = x, y = y), color = cols.highlight, size = sizes.highlight + stroke.highlight, alpha = alpha.highlight) +
      geom_point(data = df[df[["DE"]] & df[["border"]], , drop = FALSE], aes(x = x, y = y), color = cols.highlight, size = sizes.highlight + stroke.highlight, alpha = alpha.highlight, position = jitter) +
      geom_point(data = df[df[["DE"]] & !df[["border"]], , drop = FALSE], aes(x = x, y = y, color =score), size = pt.size, alpha = pt.alpha) +
      geom_point(data = df[df[["DE"]] & df[["border"]], , drop = FALSE], aes(x = x, y = y, color = score), size = pt.size, alpha = pt.alpha, position = jitter) +
      geom_hline(yintercept = 0, color = "black", linetype = 1) +
      geom_vline(xintercept = 0, color = "grey", linetype = 2) +
      geom_text_repel(
        data = df[df[["label"]], , drop = FALSE], aes(x = x, y = y, label = gene),
        min.segment.length = 0, max.overlaps = 100, segment.colour = "grey40",
        color = label.fg, bg.color = label.bg, bg.r = label.bg.r, size = label.size, force = 20,
        nudge_x = ifelse(df[df[["label"]], "y"] >= 0, -x_nudge, x_nudge)
      ) +
      labs(x = xlab, y = ylab) +
      scale_color_gradientn(name = ifelse(x_metric == "diff_pct", "log2FC", "diff_pct"), colors = palette_scp(palette = palette),
                            values =rescale(unique(c(min(c(df[, "score"], 0), na.rm = TRUE), 0, max(df[, "score"], na.rm = TRUE)))),
                            guide = guide_colorbar(frame.colour = "black", ticks.colour = "black", barheight = 4, barwidth = 1, title.hjust = 0, order = 1)
      ) +
      scale_y_continuous(labels = abs) +
      facet_wrap(~cluster) +
      do.call(theme_use, theme_args) +
      theme(aspect.ratio = aspect.ratio)
    ggplot2::ggplot() +
      geom_point(data = df[!df[["DE"]] & !df[["border"]], , drop = FALSE], aes(x = x, y = y, color = score), size = pt.size, alpha = pt.alpha) +
      geom_point(data = df[!df[["DE"]] & df[["border"]], , drop = FALSE], aes(x = x, y = y, color = score), size = pt.size, alpha = pt.alpha, position = jitter) +
      geom_point(data = df[df[["DE"]] & !df[["border"]], , drop = FALSE], aes(x = x, y = y), color = cols.highlight, size = sizes.highlight + stroke.highlight, alpha = alpha.highlight) +
      geom_point(data = df[df[["DE"]] & df[["border"]], , drop = FALSE], aes(x = x, y = y), color = cols.highlight, size = sizes.highlight + stroke.highlight, alpha = alpha.highlight, position = jitter) +
      geom_point(data = df[df[["DE"]] & !df[["border"]], , drop = FALSE], aes(x = x, y = y, color =score), size = pt.size, alpha = pt.alpha) +
      geom_point(data = df[df[["DE"]] & df[["border"]], , drop = FALSE], aes(x = x, y = y, color = score), size = pt.size, alpha = pt.alpha, position = jitter) +
      geom_hline(yintercept = 0, color = "black", linetype = 1) +
      geom_vline(xintercept = 0, color = "grey", linetype = 2) +
      geom_text_repel(
        data = df[df[["label"]], , drop = FALSE], aes(x = x, y = y, label = gene),
        min.segment.length = 0, max.overlaps = 100, segment.colour = "grey40",
        color = label.fg, bg.color = label.bg, bg.r = label.bg.r, size = label.size, force = 20,
        nudge_x = ifelse(df[df[["label"]], "y"] >= 0, -x_nudge, x_nudge)
      ) +
      labs(x = xlab, y = ylab) +
      scale_color_gradientn(name = ifelse(x_metric == "diff_pct", "log2FC", "diff_pct"), colors = palette_scp(palette = palette),
                            values =rescale(unique(c(min(c(df[, "score"], 0), na.rm = TRUE), 0, max(df[, "score"], na.rm = TRUE)))),
                            guide = guide_colorbar(frame.colour = "black", ticks.colour = "black", barheight = 4, barwidth = 1, title.hjust = 0, order = 1)
      ) +
      scale_y_continuous(labels = abs) +
      facet_wrap(~cluster) +
      do.call(theme_use, theme_args) +
      theme(aspect.ratio = aspect.ratio)
    ggsave(file=paste(project,group,".pdf"),path="./Allmakers and GSEA/VolcanoPlot",width =5,height = 5)
    plist[[group]] <- p
  }
  if (isTRUE(combine)) {
    if (length(plist) > 1) {
      wrap_plots(plotlist = plist, nrow = nrow, ncol = ncol, byrow = byrow)
      ggsave(file=paste(project,"_all.pdf"),path="/Allmakers and GSEA/VolcanoPlot",width = 10) 
    }else {
      plot <- plist[[1]]
    }
    return(plot)
  } else {
    return(plist)
  }
}
heatmap_patient_custom_color = function(scdata, markers, highlight_genes, 
                                        group_col = "ANPY", 
                                        clinical_cols = c("Stage", "Grade"),
                                        group_custom_colors = NULL) { # 新增参数
  
  # 1. Pseudobulk 聚合
  mean_gene_exp <- AverageExpression(scdata, assays = 'RNA', slot = 'data', 
                                     features = markers, group.by = "orig.ident")$RNA %>% as.matrix()
  colnames(mean_gene_exp) <- gsub("[.-]", "_", colnames(mean_gene_exp))
  htdf <- t(scale(t(mean_gene_exp)))
  
  # 2. 提取临床信息
  patient_meta <- as.data.frame(scdata@meta.data) %>%
    dplyr::select(orig.ident, all_of(group_col), all_of(clinical_cols)) %>%
    # 2. 去重，确保每个病人只有一行
    distinct(orig.ident,.keep_all = T) %>%
    # 3. 核心修复：清除所有潜在的行名/索引
    remove_rownames() %>% 
    # 4. 重新将 orig.ident 设为行名
    column_to_rownames("orig.ident")
  
  patient_meta <- patient_meta[colnames(htdf), , drop = FALSE]
  
  # 3. 动态构建颜色列表
  col_list <- list()
  
  for (col_name in colnames(patient_meta)) {
    vec <- patient_meta[[col_name]]
    
    # 针对主分组 group_col 的特殊处理
    if (col_name == group_col && !is.null(group_custom_colors)) {
      col_list[[col_name]] <- group_custom_colors
    } else if (is.numeric(vec)) {
      # 连续变量渐变色
      col_list[[col_name]] <- colorRamp2(c(min(vec, na.rm=T), max(vec, na.rm=T)), c("white", "orange"))
    } else {
      # 离散变量自动分配颜色
      unique_vals <- sort(unique(as.character(vec)))
      col_list[[col_name]] <- setNames(brewer.pal(max(3, length(unique_vals)), "Pastel1")[1:length(unique_vals)], unique_vals)
    }
  }
  
  # 4. 构建顶部注释
  top_anno = HeatmapAnnotation(
    df = patient_meta,
    col = col_list,
    annotation_name_side = "right",
    simple_anno_size = unit(5, 'mm'),
    gap = unit(1, "mm")
  )
  
  # 5. 右侧基因标记
  gene_idx <- which(rownames(htdf) %in% highlight_genes)
  right_anno = rowAnnotation(
    mark_gene = anno_mark(at = gene_idx, labels = rownames(htdf)[gene_idx], 
                          labels_gp = gpar(fontsize = 10, fontface = "italic"))
  )
  
  # 6. 绘图
  col_fun = circlize::colorRamp2(
    breaks=c(-2, 0, 2), colors=c("navy", "white", "firebrick2"))
  
  p=Heatmap(htdf, name = "Z-score", col = col_fun,
            top_annotation = top_anno, right_annotation = right_anno,
            column_split = patient_meta[[group_col]],
            cluster_columns = TRUE, cluster_rows = TRUE,
            show_row_names = FALSE, show_column_names = F,
            show_row_dend=F,show_column_dend=F,
            column_names_gp = gpar(fontsize = 8),
            rect_gp = gpar(col = "white", lwd = 0.5),
            heatmap_legend_param = list(direction = "horizontal"))
  
  # 7. 保存
  pdf("Manual_Color_Heatmap.pdf", width = 8, height = 9)
  draw(p, heatmap_legend_side = "bottom", annotation_legend_side = "right")
  dev.off()
}
####theme####
theme_science <- function(base_size = 12, base_family = "sans") {
  theme_classic(base_size = base_size, base_family = base_family) %+replace%
    theme(
      # 1. 坐标轴与刻度线：纯黑，且比默认的稍微粗一点点，显得更有质感
      axis.line = element_line(color = "black", linewidth = 0.6),
      axis.ticks = element_line(color = "black", linewidth = 0.6),
      axis.ticks.length = unit(0.2, "cm"),
      
      # 2. 坐标轴文字：纯黑（ggplot默认是灰色的，顶刊大忌），大小适中
      axis.text = element_text(color = "black", size = base_size),
      axis.text.x = element_text(margin = margin(t = 5),angle = 90, hjust = 1),
      axis.text.y = element_text(margin = margin(r = 5)),
      
      # 3. 坐标轴标题：加粗，显得有分量
      axis.title = element_text(color = "black", face = "bold", size = base_size + 2),
      axis.title.x = element_text(margin = margin(t = 10)),
      axis.title.y = element_text(margin = margin(r = 10), angle = 90),
      
      # 4. 图例设置：去背景，标题加粗
      legend.background = element_blank(),
      legend.key = element_blank(),
      legend.title = element_text(face = "bold", size = base_size),
      legend.text = element_text(size = base_size),
      
      # 5. 分面标签（Facet Strip）：去背景框，文字加粗（针对多面板图）
      strip.background = element_blank(),
      strip.text = element_text(color = "black", face = "bold", size = base_size + 2),
      
      # 6. 画布与网格：绝对干净，不允许任何网格线存在
      panel.background = element_rect(fill = "white", color = NA),
      plot.background = element_rect(fill = "white", color = NA),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      
      # 7. 整体标题：居中加粗
      plot.title = element_text(face = "bold", size = base_size + 4, hjust = 0.5, margin = margin(b = 10)),
      plot.subtitle = element_text(size = base_size, hjust = 0.5, margin = margin(b = 10))
    )
}
theme_dimplot=function(aspect.ratio = NULL, base_size = 12, ...) {
  text_size_scale <- base_size / 12
  args1 <- list(
    aspect.ratio = aspect.ratio,
    text = element_text(size = 12 * text_size_scale, color = "black"),
    plot.title = element_text(size = 14 * text_size_scale, colour = "black", vjust = 1),
    plot.subtitle = element_text(size = 13 * text_size_scale, hjust = 0, margin = margin(b = 3)),
    plot.background = element_rect(fill = "white", color = "white"),
    axis.line = element_blank(),
    axis.title = element_text(size = 13 * text_size_scale, colour = "black"),
    axis.text = element_text(size = 12 * text_size_scale, colour = "black"),
    strip.text = element_text(size = 12.5 * text_size_scale, colour = "black", hjust = 0.5, margin = margin(3, 3, 3, 3)),
    strip.background = element_rect(fill = "transparent", linetype = 0),
    strip.switch.pad.grid = unit(-1, "pt"),
    strip.switch.pad.wrap = unit(-1, "pt"),
    strip.placement = "outside",
    legend.title = element_text(size = 12 * text_size_scale, colour = "black", hjust = 0),
    legend.text = element_text(size = 11 * text_size_scale, colour = "black"),
    legend.key = element_rect(fill = "transparent", color = "transparent"),
    legend.background = element_blank(),
    panel.background = element_rect(fill = "white", color = "white"),
    panel.border = element_rect(fill = "transparent", colour = "black", linewidth = 1),
    complete = TRUE
  )
  args2 <- as.list(match.call())[-1]
  call.envir <- parent.frame(1)
  args2 <- lapply(args2, function(arg) {
    if (is.symbol(arg)) {
      eval(arg, envir = call.envir)
    } else if (is.call(arg)) {
      eval(arg, envir = call.envir)
    } else {
      arg
    }
  })
  for (n in names(args2)) {
    args1[[n]] <- args2[[n]]
  }
  args <- args1[names(args1) %in% formalArgs(theme)]
  out <- do.call(
    what = theme,
    args = args
  )
  return(out)
}
theme_blank <- function(add_coord = TRUE, xlen_npc = 0.15, ylen_npc = 0.15, xlab = "", ylab = "", lab_size = 12, ...) {
  if (isTRUE(add_coord) && isTRUE(xlab != "")) {
    x_space <- lab_size + 2
  } else {
    x_space <- 0
  }
  if (isTRUE(add_coord) && isTRUE(ylab != "")) {
    y_space <- lab_size + 2
  } else {
    y_space <- 0
  }
  library(grid)
  args1 <- list(
    panel.border = element_blank(),
    panel.grid = element_blank(),
    axis.title = element_blank(),
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    axis.text = element_blank(),
    legend.background = element_blank(),
    legend.box.margin = margin(0, 0, 0, 0),
    legend.margin = margin(0, 0, 0, 0),
    plot.margin = margin(0, 0, x_space, y_space, unit = "points"),
    complete = FALSE
  )
  args2 <- as.list(match.call())[-1]
  call.envir <- parent.frame(1)
  args2 <- lapply(args2, function(arg) {
    if (is.symbol(arg)) {
      eval(arg, envir = call.envir)
    } else if (is.call(arg)) {
      eval(arg, envir = call.envir)
    } else {
      arg
    }
  })
  for (n in names(args2)) {
    args1[[n]] <- args2[[n]]
  }
  args <- args1[names(args1) %in% formalArgs(theme)]
  out <- do.call(
    what = theme,
    args = args
  )
  if (isTRUE(add_coord)) {
    g <- grobTree(gList(
      linesGrob(x = unit(c(0, xlen_npc), "npc"), y = unit(c(0, 0), "npc"), arrow = arrow(length = unit(0.02, "npc")), gp = gpar(lwd = 2)),
      textGrob(label = xlab, x = unit(0, "npc"), y = unit(0, "npc"), vjust = 4 / 3, hjust = 0, gp = gpar(fontsize = lab_size)),
      linesGrob(x = unit(c(0, 0), "npc"), y = unit(c(0, ylen_npc), "npc"), arrow = arrow(length = unit(0.02, "npc")), gp = gpar(lwd = 2)),
      textGrob(label = ylab, x = unit(0, "npc"), y = unit(0, "npc"), vjust = -2 / 3, hjust = 0, rot = 90, gp = gpar(fontsize = lab_size))
    ))
    return(list(
      list(annotation_custom(g)),
      list(theme_scp() + out),
      list(coord_cartesian(clip = "off"))
    ))
  } else {
    return(list(
      list(theme_scp() + out)
    ))
  }
}
zxj_theme_light=function(){theme_light(base_size = 15)+labs(title = "TNFA_SIGNALING_VIA_NFKB")+
    theme(panel.border = element_rect(fill=NA,color="black", size=1, linetype="solid"))+
    theme(plot.title = element_text(hjust = 0.5))}

theme_boxplot=function(){theme_bw(base_rect_size = 1)+
    theme(legend.title = element_text(size = 12),
          legend.text = element_text(size = 10),
          legend.position = "right",
          axis.title = element_text(size = 12),
          axis.text = element_text(colour = 'black',size = 10))}
theme_volin=function(){
  theme_bw() +
    theme(
      panel.grid = element_blank(), #移除背景网格线
      axis.text.x = element_text(size = 14), #x轴标签大小调整
      axis.text.y = element_text(size = 16), #y轴标签大小调整
      axis.title.x = element_text(size = 16), #x轴标题大小调整
      axis.title.y = element_blank(), #移除y轴标题
      strip.background = element_blank(), #移除分面外围边框
      strip.text.x = element_text(size = 16, angle = 60), #分面文本标签倾斜60°
      legend.title = element_text(size = 10), #图例标题大小调整
      legend.text = element_text(size = 10) #图例标签大小调整
    )
}
library(ggplot2)
theme_CNS <- function(base_size = 12, base_family = "Times New Roman") {
  theme_minimal(base_size = base_size) +
    theme(
      plot.title = element_text(size = base_size + 2, hjust = 0.5, face = "bold"),
      plot.subtitle = element_text(size = base_size, hjust = 0.5),
      plot.caption = element_text(size = base_size - 2, hjust = 0.5),
      axis.title = element_text(size = base_size, face = "bold"),
      axis.title.x = element_text(margin = margin(t = 10), vjust = 0.5),
      axis.title.y = element_text(margin = margin(r = 10), vjust = 0.5, angle = 90),
      axis.text = element_text(size = base_size - 2),
      axis.line = element_line(size = 0.5),
      legend.position = "right",
      legend.title = element_text(size = base_size, face = "bold"),
      legend.text = element_text(size = base_size - 2),
      panel.grid.major = element_line(size = 0.5),
      panel.grid.minor = element_line(size = 0.25),
      panel.background = element_rect(fill = "white"),
      panel.border = element_rect(color = "black", fill = NA, size = 0.5)
    )
}
theme_CNS_blank <- function(base_size = 12, base_family = "Helvetica") {
  theme_minimal(base_size = base_size) +
    theme(
      plot.title = element_text(size = base_size + 2, hjust = 0.5, face = "bold"),
      plot.subtitle = element_text(size = base_size, hjust = 0.5),
      plot.caption = element_text(size = base_size - 2, hjust = 0.5),
      axis.title = element_text(size = base_size, face = "bold"),
      axis.title.x = element_text(margin = margin(r = 10), vjust = 0.5, angle = 90),
      axis.title.y = element_text(margin = margin(r = 10), vjust = 0.5, angle = 90),
      axis.text = element_text(size = base_size - 2),
      
      axis.ticks = element_blank(),  # 去除坐标轴刻度
      legend.position = "right",
      legend.title = element_text(size = base_size, face = "bold"),
      legend.text = element_text(size = base_size - 2),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.background = element_rect(fill = "white"),
      panel.border = element_rect(color = "black", fill = NA, size = 0.5)
    )
}
theme_angle=function(){
  theme(axis.text.x = element_text(angle = 90, vjust = 1,hjust = 1))
}
theme_coord_flip=function(){
  theme(axis.title.x = element_text(angle = 0, vjust = 0.5))
}
theme_seurat=function(base_size = 12){
  tidydr::theme_dr()+
    theme( text = element_text(size = base_size),
           plot.title = element_text(size = base_size + 2, hjust = 0.5, face = "bold"),
           plot.subtitle = element_text(size = base_size, hjust = 0.5),
           plot.caption = element_text(size = base_size - 2, hjust = 0.5),
           axis.title = element_text(size = base_size, face = "bold"),
           legend.title = element_text(size = base_size, face = "bold"),
           legend.text = element_text(size = base_size - 2),
           panel.grid = element_blank()
    )
}
####SIGTEST####
sig_test <- function(data,factors,values){
  
  compare_list <- unique(data[[factors]]) %>% combn(2) 
  compare_list <- t(compare_list )
  
  wil_test <- data.frame("comp1" = c(), "comp2" = c(), "p.value" = c(), "position" = c() )
  for(i in 1:dim(compare_list)[1] ){
    a = data[data["meta_tissue"] == compare_list[i,][1],values]
    b = data[data["meta_tissue"] == compare_list[i,][2],values]
    
    wilcox_test = wilcox.test(x = a, y = b)
    p.value = round(wilcox_test$p.value, 5)
    
    position = max(a,b, na.rm = T)
    
    tmp = data.frame("comp1" = compare_list[i,][1], "comp2" = compare_list[i,][2], "p.value" = p.value ,  "position" = position)
    
    wil_test = rbind(wil_test, tmp)
  }
  
  return(wil_test)
}  
####Seurat plot####
plot_featureplot=function(scRNA_harmony,features,split.by=NULL){
  scCustomize::FeaturePlot_scCustom(scRNA_harmony, features =features,split.by = split.by, slot = "counts", colors_use = color_gradient4) + NoAxes()
}
plot_dotplot=function(scRNA_harmony,features){
  DotPlot(scRNA_harmony, features = features,assay = "RNA")+theme_bw()+#去除背景，旋转图片  
    theme(panel.grid = element_blank(),  
          axis.text.x=element_text(angle=90,hjust = 1,vjust=0.5))+#文字90度呈现  
    scale_color_gradientn(values = seq(0,1,0.2),colours = c('#330066','#336699','#66CC66','#FFCC33'))+#颜色渐变设置  
    labs(x=NULL,y=NULL)+guides(size=guide_legend(order=3)) 
}
function(aspect.ratio = NULL, base_size = 12, ...) {
  text_size_scale <- base_size / 12
  args1 <- list(
    aspect.ratio = aspect.ratio,
    text = element_text(size = 12 * text_size_scale, color = "black"),
    plot.title = element_text(size = 14 * text_size_scale, colour = "black", vjust = 1),
    plot.subtitle = element_text(size = 13 * text_size_scale, hjust = 0, margin = margin(b = 3)),
    plot.background = element_rect(fill = "white", color = "white"),
    axis.line = element_blank(),
    axis.title = element_text(size = 13 * text_size_scale, colour = "black"),
    axis.text = element_text(size = 12 * text_size_scale, colour = "black"),
    strip.text = element_text(size = 12.5 * text_size_scale, colour = "black", hjust = 0.5, margin = margin(3, 3, 3, 3)),
    strip.background = element_rect(fill = "transparent", linetype = 0),
    strip.switch.pad.grid = unit(-1, "pt"),
    strip.switch.pad.wrap = unit(-1, "pt"),
    strip.placement = "outside",
    legend.title = element_text(size = 12 * text_size_scale, colour = "black", hjust = 0),
    legend.text = element_text(size = 11 * text_size_scale, colour = "black"),
    legend.key = element_rect(fill = "transparent", color = "transparent"),
    legend.background = element_blank(),
    panel.background = element_rect(fill = "white", color = "white"),
    panel.border = element_rect(fill = "transparent", colour = "black", linewidth = 1),
    complete = TRUE
  )
  args2 <- as.list(match.call())[-1]
  call.envir <- parent.frame(1)
  args2 <- lapply(args2, function(arg) {
    if (is.symbol(arg)) {
      eval(arg, envir = call.envir)
    } else if (is.call(arg)) {
      eval(arg, envir = call.envir)
    } else {
      arg
    }
  })
  for (n in names(args2)) {
    args1[[n]] <- args2[[n]]
  }
  args <- args1[names(args1) %in% formalArgs(theme)]
  out <- do.call(
    what = theme,
    args = args
  )
  return(out)
}



