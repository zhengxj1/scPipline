#细胞比例差异####
#1 环境设置####
library(rcompanion)
library(tidyr)
library(reshape)
library(ggthemes)
library(rcompanion)
library(GGally)
library(ggrepel)
library(qdapTools)
library(REdaS)
library(rstatix)
library(ggpubr)


save_path='./'
dir.create(save_path)

cal_fraction <- function(SeuratObj, cluster_col, group_col) {
  # 提取指定的列
  meta.temp <- SeuratObj@meta.data[, c(cluster_col, group_col)]
  # 初始化结果列表
  prop.table.error <- list()
  group_levels <- unique(as.character(meta.temp[[group_col]]))
  for (i in seq_along(group_levels)) {
    group_name <- group_levels[i]
    # 取当前组对应的细胞标签向量
    vec.temp <- meta.temp[meta.temp[[group_col]] == group_name, cluster_col]
    # 计算频率和置信区间
    table.temp <- freqCI(vec.temp, level = 0.95)
    # 存入列表
    prop.table.error[[group_name]] <- print(table.temp, percent = TRUE, digits = 3)
  }
  
  # 合并所有组的频率结果为数据框
  tab.1 <- as.data.frame.array(do.call(rbind, prop.table.error))
  
  # 添加 Group 列
  b <- c()
  for(i in names(prop.table.error)){
    a <- rep(i, nrow(prop.table.error[[i]]))
    b <- c(b, a)
  }
  tab.1$Group <- b
  # 清洗 cell 名称
  tab.1$cell <- gsub("\\.[0-9]+", "", row.names(tab.1))
  tab.1$cell <- gsub("\\.", " ", tab.1$cell)
  # 整理列名
  colnames(tab.1)[1] <- "lower"
  colnames(tab.1)[2] <- "Estimate"
  colnames(tab.1)[3] <- "upper"
  # 返回最终数据框
  return(tab.1)
}

#2.计算整体细胞比例####
cluster_col='level1'
group_col='NMFclass'
  
tab.1=cal_fraction(scdata,cluster_col,group_col)
ggplot(tab.1, aes(x=Group, y=Estimate)) +
  geom_bar(stat = "identity", aes(fill=Group)) + facet_grid(cols =  vars(cell)) + 
  labs( x = NULL, y = "Cell Prop") +
  scale_fill_manual(values = color_maping) +
  theme_science()
ggsave(paste0(save_path,"plot_out/Group_celltype1.pdf"),width = 10,height = 5)

ggplot(tab.1, aes(x = Group, y = Estimate, fill = cell)) +
  # position = "fill" 会自动将 Y 轴归一化为 1 (100%)，展示比例
  # position = "stack" 则展示原始数值的累加
  geom_bar(stat = "identity", position = "fill", width = 0.7, color = "white", linewidth = 0.1) +
  labs(x = NULL, y = "Relative Proportion", fill = "Cell Type") +
  scale_fill_manual(values = color_maping) +
  theme_science()
ggsave(paste0(save_path,"plot_out/Group_celltype2.pdf"),,width = 4,height = 5)

#3.1 计算各样本组间细胞比例差异(例如疾病VS对照)####
dir='cell_fraction'
cluster_col='level1'
group_col='NMFclass'
tab.2 <- cal_fraction(scdata,cluster_col,'orig.ident')
colnames(tab.2)[4] <- "Patient_ID"

clin_info <- unique(scdata@meta.data[, c("orig.ident", group_col)])
colnames(clin_info)[1] <- "Patient_ID"
colnames(clin_info)[2] <- "Group"

table.plot <- merge(tab.2, clin_info, by = "Patient_ID")
group_levels <- unique(table.plot$Group)
group_levels <- sort(group_levels)  # 可选：让分组有序
table.plot$Group <- factor(table.plot$Group, levels = group_levels)
patient_order <- unique(table.plot[order(table.plot$Group), "Patient_ID"])
table.plot$Patient_ID <- factor(table.plot$Patient_ID, levels = patient_order)

cell_count_df <- as.data.frame(table(scdata$orig.ident))
colnames(cell_count_df) <- c("Patient_ID", "Total_Cells")
cell_count_df <- merge(cell_count_df, clin_info, by = "Patient_ID")
cell_count_df$Group <- factor(cell_count_df$Group, levels = group_levels)
cell_count_df$Patient_ID <- factor(cell_count_df$Patient_ID, levels = levels(table.plot$Patient_ID))
# --- 1. 左图：细胞比例百分比堆积条形图 (p1_stacked) ---
p1_stacked_flip <-ggplot(table.plot, aes(y = Patient_ID, x = Estimate, fill = cell)) +
  # 绘制堆积条形图，X 轴代表比例，Y 轴代表样本
  geom_bar(stat = "identity", position = "fill", linewidth = 0.2, color = "white") + 
  
  scale_x_continuous(labels = scales::percent) +
  scale_fill_manual(values = color_maping) +
  
  labs(
    title = "", # 标题留给右图
    y = "Patient ID (Ordered by Group)", # 在左图显示 Y 轴标签
    x = "Cell Type Proportion",
    fill = "Cell Type"
  ) +
  theme_science()
p2_count_flip <- ggplot(cell_count_df, aes(y = Patient_ID, x = Total_Cells, fill = Group)) +
  geom_bar(stat = "identity", color = "gray20", linewidth = 0.3) + 
  scale_fill_manual(values = color_maping) +
  labs(
    title = "Sample Cell Count and Composition", # 整个组合图的主标题
    y = "", # 移除 Y 轴标签，由左侧 p1_stacked_flip 显示
    x = "Total Cells (N)",
    fill = "Group"
  ) +theme_science()+  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    # 隐藏 Y 轴的标签和刻度，实现无间距连接
    axis.text.y = element_blank(), 
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(), # 移除 Y 轴线
    # 移除左侧边距，实现无间距连接
    plot.margin = unit(c(0.5, 0.5, 0.5, 0), "cm"),
    legend.position = "bottom" # 调整图例位置
  )
combined_plot_flip <- p1_stacked_flip + p2_count_flip + 
  patchwork::plot_layout(
    widths = c(3, 1), # 设置相对宽度 (比例图占 3/4，计数图占 1/4)
    guides = 'collect' 
  ) 
dir.create(paste(save_path,"plot_out", sep=""))
pdf(paste(save_path,"plot_out/celltype_group.pdf", sep=""), width = 12, height = 16) 
print(combined_plot_flip)
dev.off()

#3.2 细胞亚群差异####

group_levels <- c(unique(table.plot$Group)) # 确保顺序和名称正确
comparison_list <- list()
for (i in 1:(length(group_levels) - 1)) {
  for (j in (i + 1):length(group_levels)) {
    comparison_list <- append(comparison_list, list(c(group_levels[i], group_levels[j])))
  }
}
stat.test <- table.plot %>%
  group_by(cell) %>% 
  wilcox_test(Estimate ~ Group, comparisons = comparison_list) %>%
  adjust_pvalue(method = "none") %>%  # 1. 改为 none (不进行校正)
  add_xy_position(x = "cell", dodge = 0.8) %>% 
  # 2. 将 p.adj 替换为原始 p 值
  mutate(label = format.pval(p, digits = 3, eps = 0.001))

p_final_manual <- ggplot(table.plot, aes(x = cell, y = Estimate)) +
  # 绘制箱线图
  geom_boxplot(
    aes(color = Group, outlier.colour = NA), 
    width = 0.6, 
    position = position_dodge(0.75)
  ) +
  geom_jitter(
    aes(color = Group), 
    size = 1.5, 
    position = position_jitterdodge(dodge.width = 0.75)
  ) +
  stat_pvalue_manual(
    stat.test, 
    label = "label", 
    tip.length = 0.01,
    bracket.size = 0.4,
    size = 4,
    vjust = 0.5,
    hide.ns = FALSE
  ) +
  scale_y_continuous(
    labels = scales::label_percent(scale = 1), # scale=1 意味着不对数据进行乘100的操作
    expand = expansion(mult = c(0.05, 0.15))
  ) +
  scale_color_manual(name = "Group", values =color_maping) +
  theme_science()+xlab("") + ylab("Cellular fraction (%) of all cells") +
  theme(axis.title.y = element_text(size = 15))

pdf(paste0(save_path,"plot_out/celltype_group_pvalue.pdf") ,width = 6,height = 5) 
print(p_final_manual)
dev.off()

#3.3 每个样本类型单独####
stat.test.all <- table.plot %>%
  group_by(cell) %>% # 对每个细胞类型单独进行统计检验
  wilcox_test(Estimate ~ Group, comparisons = comparison_list) %>%
  adjust_pvalue(method = "none") %>% # 多重检验校正
  add_xy_position(x = "Group", dodge = 0.8) %>% # 自动计算支架的 X/Y 轴位置
  # 格式化 P 值，确保它是一个可读的数值标签
  mutate(label = format.pval(p, digits = 3, eps = 0.001))

# --- 2. 循环绘制并保存图表 (使用 stat_pvalue_manual) ---

pdf(paste0(save_path,"plot_out/all_cell_fraction_each_celltype.pdf"), height = 5, width = 4)
for(i in unique(table.plot$cell)){
  stat.temp <- subset(stat.test.all, cell == i)
  p <- ggplot(subset(table.plot, cell == i), aes(x = Group, y = Estimate, color = Group)) +
    geom_boxplot(width = 0.5, position = position_dodge(0.75), outlier.colour = NA) +
    geom_jitter(size = 1.5, position = position_jitterdodge(dodge.width = 0.75)) +
    stat_pvalue_manual(
      stat.temp, 
      label = "label", # 使用预计算的 P 值数值标签
      y.position = stat.temp$y.position, # 使用 rstatix 计算出的 Y 轴位置
      tip.length = 0.01,
      bracket.size = 0.4,
      size = 3,
      vjust = 0.5,
      hide.ns = FALSE # 强制显示所有 P 值，包括不显著的 (NS)
    ) +
    scale_color_manual(name = "Group", values = color_maping) +
    scale_y_continuous(
      labels = scales::label_percent(scale = 1), # scale=1 意味着不对数据进行乘100的操作
      expand = expansion(mult = c(0.05, 0.15))
    ) +
    theme_science()+
    labs(x = "", y = "Cellular fraction of all cells", title = i)
  print(p)
}

dev.off()

# plot
p3<- ggplot(table.plot) +
  geom_boxplot(aes(x=cell, y=Estimate,color=Group,outlier.colour = NA),width = 0.6,position=position_dodge(0.75))+
  geom_jitter(aes(x=cell, y=Estimate,color=Group),size = 1.5, position = position_jitterdodge())+
  scale_color_manual(name="Group",values = color_maping)+
  theme_bw() +  
  theme(axis.text.x = element_text(size=13), axis.text.y = element_text(size=13),axis.ticks.length = unit(0.3,"cm")) + 
  xlab("") + ylab("Cellular fraction (%) of all cells") +
  theme_science()
# Save plot 
ggsave(p3, filename = paste0(save_path,"plot_out/all_cell_across_treatment2.pdf", sep=""),width = 14, height = 6)

# split plot
RNA@meta.data$Group <- factor(RNA@meta.data$Group,levels=c("TN","MPR","NMPR"))
p <- DimPlot(RNA, reduction = "umap", label = F, group.by = "all_cluster_annotation",split.by="Group") + NoLegend()
ggsave("plot_out/all_cell_group_split.png",p,width=9,height=4)
