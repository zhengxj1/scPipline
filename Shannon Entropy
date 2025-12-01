library(dplyr)
library(tibble)
shannon_entropy <- function(labels) {
  # 1. 计算每个标签的计数
  counts <- table(labels)
  
  # 2. 计算概率 (归一化计数)
  probabilities <- counts / sum(counts)
  
  # 3. 计算 Shannon 熵 H = - sum(p * log2(p))
  probabilities <- probabilities[probabilities > 0] 
  H <- -sum(probabilities * log2(probabilities))
  
  return(H)
}

# -----------------------------------------------------------
# II. 参数设置与数据准备
# -----------------------------------------------------------
# 请根据您的 Seurat 对象 @meta.data 调整以下参数
CELL_TYPE_KEY <- "level3"   # 用于计算熵的标签（微环境组成）
GROUP_KEY <- "ANP"          # 您的病理分组
N_SAMPLE <- 100             # 每次抽样的细胞数量
N_ITER <- 100               # 迭代次数
# 提取所需的元数据
meta_df <- scdata@meta.data %>%
  as_tibble() %>%
  select(all_of(c(GROUP_KEY, CELL_TYPE_KEY))) # 此分析不需要 SAMPLE_KEY

# 初始化零分布结果列表
H_null_list <- list()

# -----------------------------------------------------------
# III. 熵值计算与零分布构建
# -----------------------------------------------------------

# 遍历每个 Group
for (group in unique(meta_df[[GROUP_KEY]])) {
  group_data <- meta_df %>% filter(!!sym(GROUP_KEY) == group)
  
  if (nrow(group_data) < N_SAMPLE) {
    warning(paste("Group", group, "细胞数量不足", N_SAMPLE, "，跳过抽样。"))
    next
  }
  
  # 对该 Group 进行 N_ITER 次抽样
  Hs <- replicate(N_ITER, {
    # 随机抽取 N_SAMPLE 个细胞的索引
    sampled_indices <- sample(1:nrow(group_data), N_SAMPLE, replace = FALSE)
    
    # 提取这些细胞的 cell_type 标签
    sampled_cell_types <- group_data[[CELL_TYPE_KEY]][sampled_indices]
    
    # 计算这些抽样细胞的 Shannon 熵 (衡量该 Group 的细胞组成异质性)
    shannon_entropy(sampled_cell_types)
  })
  
  # 存储结果
  H_null_list[[group]] <- tibble(
    Group = group,
    Shannon_Entropy = Hs
  )
}

H_null_df <- bind_rows(H_null_list)
H_null_df$Group <- as.factor(H_null_df$Group)
# 1. 计算平均熵值并排序 (Group 异质性从高到低排序)
H_mean_group_sorted <- H_null_df %>%
  group_by(Group) %>%
  summarise(Mean_Entropy = mean(Shannon_Entropy)) %>%
  arrange(desc(Mean_Entropy))

H_null_df$Group <- factor(H_null_df$Group, levels = H_mean_group_sorted$Group)

# 2. 定义颜色面板
num_groups <- length(unique(H_null_df$Group))
# 使用 Set1 调色板或其他自定义颜色
Group_color_panel <- brewer.pal(max(3, num_groups), "Set1")[1:num_groups]
names(Group_color_panel) <- levels(H_null_df$Group)

# 3. 构造所有两两比较列表
group_levels <- levels(H_null_df$Group)
comparison_list <- combn(group_levels, 2, simplify = FALSE) 

# 4. 绘图并添加统计值
p_entropy_stat <- ggplot(H_null_df, aes(x = Group, y = Shannon_Entropy, fill = Group)) +
  geom_boxplot(width = 0.6, outlier.shape = NA, linewidth = 0.5, alpha = 0.8) +
  geom_jitter(aes(color = Group), width = 0.2, alpha = 0.6, size = 1.5) +
  scale_fill_manual(values = Group_color_panel) +
  scale_color_manual(values = Group_color_panel) +
  stat_compare_means(
    comparisons = comparison_list,
    method = "wilcox.test", 
    label = "p.adj",               # 显示 FDR 校正后的 P 值
    p.adjust.method = "fdr",
    step.increase = 0.1,           # 支架垂直间距
    size = 3.5
  ) +
  theme_bw(base_size = 14) +
  theme(
    plot.subtitle = element_text(hjust = 0.5, size = 12, color = "gray50"),
    axis.title.y = element_text(size = 14, margin = margin(r = 10)),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position = "none",
    axis.line = element_line(color = "black"), 
    plot.margin = unit(c(1.5, 0.5, 0.5, 0.5), "cm") # 增加顶部边距
  )
dir.create('Shannon Entropy')
pdf('Shannon Entropy/Shannon Entropy_TME.pdf')
print(p_entropy_stat)
dev.off()




####识别 Group 或 Cell Type 的患者来源特异性（高异质性####
CLUSTER_KEY <- "level3" # 或 'seurat_clusters' 或其他您要比较的细胞群列
PATIENT_KEY <- "orig.ident" # 您的病人 ID 或样本 ID 列
N_SAMPLE <- 100            # 每次抽样的细胞数量
N_ITER <- 100

shannon_entropy <- function(labels) {
  counts <- table(labels)
  probabilities <- counts / sum(counts)
  probabilities <- probabilities[probabilities > 0] 
  H <- -sum(probabilities * log2(probabilities))
  return(H)
}

# -----------------------------------------------------------
# 3. 数据准备和零分布构建 (H_null)
# -----------------------------------------------------------

# 提取元数据
meta_df <- scdata@meta.data %>%
  as_tibble() %>%
  select(all_of(c(CLUSTER_KEY, PATIENT_KEY)))

# 初始化零分布结果列表
H_null_list <- list()

# 遍历每一个细分细胞群 (Cluster/Cell Type)
for (cluster in unique(meta_df[[CLUSTER_KEY]])) {
  
  # 筛选当前细胞群的数据
  cluster_data <- meta_df %>% filter(!!sym(CLUSTER_KEY) == cluster)
  
  # 确保细胞数量足够进行抽样
  if (nrow(cluster_data) < N_SAMPLE) {
    warning(paste("细胞群:", cluster, "细胞数量不足", N_SAMPLE, "，跳过抽样。"))
    next
  }
  
  # 对该细胞群进行 N_ITER 次抽样
  Hs <- replicate(N_ITER, {
    # 随机抽取 N_SAMPLE 个细胞的索引
    sampled_indices <- sample(1:nrow(cluster_data), N_SAMPLE, replace = FALSE)
    
    # 提取这些细胞的 PATIENT_KEY 标签 (用于计算病人 ID 的熵)
    sampled_patient_ids <- cluster_data[[PATIENT_KEY]][sampled_indices]
    
    # 计算这些抽样细胞的 PATIENT ID 分布的 Shannon 熵
    shannon_entropy(sampled_patient_ids)
  })
  
  # 存储结果：这个 cluster 对应的 100 个熵值
  H_null_list[[cluster]] <- tibble(
    Cluster = cluster,
    Shannon_Entropy = Hs
  )
}

# 合并所有零分布结果
H_null_df <- bind_rows(H_null_list)
H_null_df$Cluster <- as.factor(H_null_df$Cluster)

cat("\n--- 零分布数据 (H_null_df) 头部 ---\n")
print(head(H_null_df))

# -----------------------------------------------------------
# 4. 结果排序和可视化
# 4.1 计算平均熵值并排序 (用于确定高/低异质性)
H_mean_sorted <- H_null_df %>%
  group_by(Cluster) %>%
  summarise(Mean_Entropy = mean(Shannon_Entropy)) %>%
  arrange(Mean_Entropy)

cat("\n--- 细胞群平均 Shannon 熵值 (从低到高) ---\n")
print(H_mean_sorted)

# 4.2 可视化熵值分布和统计比较
# 确保 Cluster 顺序是按熵值从低到高排列的
if (!exists("H_mean_sorted")) {
  H_mean_sorted <- H_null_df %>%
    group_by(Cluster) %>%
    summarise(Mean_Entropy = mean(Shannon_Entropy)) %>%
    arrange(Mean_Entropy)
}
H_null_df$Cluster <- factor(H_null_df$Cluster, levels = H_mean_sorted$Cluster)

cluster_colors <- scales::viridis_pal(option = "D")(length(unique(H_null_df$Cluster)))

# 创建比较列表：参照组与其他所有组进行比较
comparison_list <- list()
all_clusters <- as.character(H_mean_sorted$Cluster)
reference_cluster <-as.character(H_mean_sorted$Cluster[1])
for (cluster in all_clusters) {
  if (cluster != reference_cluster) {
    comparison_list <- append(comparison_list, list(c(reference_cluster, cluster)))
  }
}
p_stat_entropy <- ggplot(H_null_df, aes(x = Cluster, y = Shannon_Entropy, fill = Cluster)) +
  
  # 绘制箱线图
  geom_boxplot(width = 0.6, outlier.shape = NA, linewidth = 0.5, alpha = 0.8) +
  
  # 绘制抖动点
  geom_jitter(aes(color = Cluster), width = 0.2, alpha = 0.6, size = 1.5) +
  
  # 颜色设置
  scale_fill_manual(values = cluster_colors) +
  scale_color_manual(values = cluster_colors) +
  
  # === 关键：添加统计比较 ===
  stat_compare_means(
    comparisons = comparison_list, # 使用我们定义的比较列表
    method = "wilcox.test",        # 使用非参数检验
    label = "p.adj",               # 显示 FDR 校正后的 P 值
    p.adjust.method = "fdr",       # 使用 FDR 校正
    step.increase = 0.08,          # 支架垂直间距
    tip.length = 0.01,
    size = 3.5                     # P 值文本大小
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 16),
    axis.title.y = element_text(size = 14, margin = margin(r = 10)),
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 10, color = "black"),
    legend.position = "none",
    axis.line = element_line(color = "black"),
    panel.grid.major.y = element_line(color = "gray90", linetype = "dotted"),
    # 增加顶部绘图边距，以容纳所有 P 值支架
    plot.margin = unit(c(1.5, 0.5, 0.5, 0.5), "cm") 
  ) +
  
  # 标签设置
  labs(
    y = "Shannon Entropy (bits)")
pdf('Shannon Entropy/Shannon Entropy_Celltype.pdf')
print(p_stat_entropy)
dev.off()

