metadata <- sc@meta.data

# 计算每个sarcoma_type包含的独立样本数（orig.ident）
sample_counts <- metadata %>%
  distinct(sarcoma_type, orig.ident) %>%
  count(sarcoma_type, name = "num_samples") %>%
  mutate(
    percentage = num_samples / sum(num_samples) * 100,  # 计算百分比
    label = paste0(sarcoma_type, "\n", num_samples, " (", round(percentage, 1), "%)")  # 创建标签
  )

#条形图
ggplot(sample_counts, aes(x = sarcoma_type, y = num_samples)) +
  geom_bar(stat = "identity", fill = "skyblue") +
  geom_text(aes(label = num_samples), vjust = -0.5) +  # 在柱子上方显示数字
  labs(title = "Number of Samples per Sarcoma Type",
       x = "Sarcoma Type", y = "Number of Samples") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) 
ggsave('barplot.pdf')

##扇形图

ggplot(sample_counts, aes(x = "", y = num_samples, fill = label)) +
  geom_bar(stat = "identity", width = 1, color = "white") +
  coord_polar("y", start = 0) +
  geom_text(aes(label = label), 
            position = position_stack(vjust = 0.5),
            size = 3.5, color = "white") +
  labs(title = "Sample Distribution by Sarcoma Type",
       fill = "Sarcoma Type",
       caption = paste("Total Samples:", sum(sample_counts$num_samples))) +
  theme_void() +
  theme(legend.position = "none",  # 隐藏图例（标签直接显示在图上）
        plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave('piechartt.pdf')

