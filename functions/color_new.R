color_maping=c(
  "ASCL1" = "#E41A1C", 
  "ASCL2" = "#984EA3", 
  "YAP1"  = "#377EB8", 
  "NEUROD1"  = "#4DAF4A",
  "GNEC" = "#0073C2", "TCGA_STAD" = "#EFC000", "TCGA_Normal" = "#008B45",
  "NEC" = "#0073C2", "PRI" = "#EFC000", "N" = "#008B45",
  "Epithelial" ='#1f77b4',"Stromal" ='#ff7f0e',"Fibroblast" ='#ff7f0e','Endothelial'='#9467bd',
  'T_cell'='#2ca02c', 'Myeloid'='#d62728','B_cell'='#8c564b','NK_cell'='#e377c2',
  'Neutrophil'="#882E72",'Immune'="#3B3B3BFF", 'Mast'= '#7f7f7f','MAST'= '#7f7f7f',
  'Plasma'='#bcbd22',  "#FFFF33",
  "Diffused" = '#d62728', "Intestinal" = '#2ca02c', "MIX" ='#ff7f0e',
  
  "iCAF" = '#d62728', "NF" = '#2ca02c', "myoCAF" ='#ff7f0e'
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
