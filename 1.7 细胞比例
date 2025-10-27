##绘制不同分组样本的细胞比例差异###
library(rcompanion)
library(tidyr)
library(reshape)
library(ggthemes)
library(rcompanion)
library(GGally)
library(ggrepel)
library(qdapTools)
library(REdaS)
cal_fraction <- function(SeuratObj, cluster_col, group_col) {
  # 提取指定的列
  meta.temp <- SeuratObj@meta.data[, c(cluster_col, group_col)]
  # 初始化结果列表
  prop.table.error <- list()
  group_levels <- unique(meta.temp[[group_col]])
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

###Calculate cell fractions in different groups(和病人无关)
tab.1=cal_fraction(scdata,'level2','Group')
ggplot(tab.1, aes(x=Group, y=Estimate)) +
  geom_bar(stat = "identity", aes(fill=Group)) + facet_grid(cols =  vars(cell)) + 
  theme_bw() +  
  theme(axis.text.x = element_text(size=13,angle = 45, hjust=1, vjust=1), axis.text.y = element_text(size=13),axis.ticks.length = unit(0.3,"cm"),legend.position= "none") + 
  xlab("") + ylab("Cellular fraction (%)") +
  theme(axis.title.y=element_text(size=16),strip.text = element_text(size = 13))+
  geom_errorbar(aes(ymin=lower, ymax=upper), width=.2,position=position_dodge(0.05))


###Calculate cell fractions in different groups(病人样本的比例)
tab.2 <- cal_fraction(scdata,'level2','orig.ident')
colnames(tab.2)[4] <- "Patient_ID"

clin_info <- unique(scdata@meta.data[, c("orig.ident", "Patho")])
colnames(clin_info)[1] <- "Patient_ID"
colnames(clin_info)[2] <- "Group"

table.plot <- merge(tab.2, clin_info, by = "Patient_ID")
group_levels <- unique(table.plot$Group)
group_levels <- sort(group_levels)  # 可选：让分组有序
table.plot$Group <- factor(table.plot$Group, levels = group_levels)
Group_color_panel <- setNames( c("#228B22","#FF4500","#757bc8"),group_levels)

p1<- ggplot(tab.1, aes(x=Group, y=Estimate)) +
  geom_bar(stat = "identity", aes(fill=Group)) +
  scale_fill_manual(name = "Group", values = Group_color_panel) + facet_grid(~ cell) + 
  theme_bw() + 
  theme(axis.text.x = element_text(size=13,angle = 45, hjust=1, vjust=1), axis.text.y = element_text(size=13),axis.ticks.length = unit(0.2,"cm")) + 
  xlab("") + ylab("Cellular fraction (%) of all cells") +
  theme(axis.title.y=element_text(size=13),strip.text = element_text(size = 13))+
  geom_errorbar(aes(ymin=lower, ymax=upper), width=.2,position=position_dodge(0.05))

pdf(paste(dir,"plot_out/all_cell_across_treatment3.pdf", sep=""),width = 16,height = 5)
p1+geom_point(data=table.plot,aes(x=Group, y=Estimate,color=Patient_ID),size = 1.5)
dev.off()


ggplot(table.plot, aes(x=cell, y=Estimate,fill = Group)) +
  stat_summary(fun.y = mean, fun.ymin = mean, fun.ymax = mean, 
               geom = 'bar', width = 0.3, size = 0.3,fill = 'transparent') + 
  stat_summary(fun.data = function(x) median_hilow(x, 0.5), 
               geom = 'errorbar', width = 0.25, size = 0.2) +  
  geom_jitter(size = 1.5, width = 0.2,stat = "identity") +  
  scale_fill_manual(name = "Group", values = Group_color_panel) + facet_grid(~ cell) +
  theme_bw() + 
  theme(axis.text.x = element_text(size=13,angle = 45, hjust=1, vjust=1), axis.text.y = element_text(size=13),axis.ticks.length = unit(0.2,"cm")) + 
  xlab("") + ylab("Cellular fraction (%) of all cells") +
  theme(axis.title.y=element_text(size=13),strip.text = element_text(size = 13))

# plot
p2<- ggplot(table.plot) +
  geom_boxplot(aes(x=cell, y=Estimate,color=Group,outlier.colour = NA),width = 0.6,position=position_dodge(0.75))+
  geom_jitter(aes(x=cell, y=Estimate,color=Group),size = 1.5, position = position_jitterdodge())+
  scale_color_manual(name="Group",values = Group_color_panel)+
  theme_bw() +  
  theme(axis.text.x = element_text(size=13), axis.text.y = element_text(size=13),axis.ticks.length = unit(0.3,"cm")) + 
  xlab("") + ylab("Cellular fraction (%) of all cells") +
  theme(axis.title.y=element_text(size=15),strip.text = element_text(size = 13))
# Save plot 
ggsave(p2, filename = paste(dir,"plot_out/all_cell_across_treatment2.pdf", sep=""),width = 20, height = 6)


library(ggsignif)
compaired <- list(c("Chondro","Mix"),c("Chondro","Osteo"),c("Mix","Osteo"))
ps <- list()
for(i in unique(table.plot$cell)){
  ps[[i]]<- ggplot(subset(table.plot,cell==i),aes(x=Group, y=Estimate,color=Group)) +
    geom_boxplot(width = 0.5,position=position_dodge(0.75),outlier.colour = NA)+
    geom_jitter(size = 1.5, position = position_jitterdodge())+
    scale_color_manual(name="Group",values = Group_color_panel)+
    theme_bw() +  
    theme(axis.text.x = element_text(size=13,angle = 45, hjust=1, vjust=1), axis.text.y = element_text(size=13),axis.ticks.length = unit(0.3,"cm")) + 
    labs(x="",y="Cellular fraction (%) of all cells",title=i) +
    theme(axis.title.y=element_text(size=15),strip.text = element_text(size = 13))+
    geom_signif(comparisons = compaired,step_increase = 0.1,map_signif_level = F,test = wilcox.test)
}

pdf(paste0(dir,"plot_out/all_cell_fraction_each_cell.pdf"),height=5,width=4)
for(i in unique(table.plot$cell)){print(ps[[i]])}
dev.off()


# plot
p3<- ggplot(table.plot) +
  geom_boxplot(aes(x=cell, y=Estimate,color=Group,outlier.colour = NA),width = 0.6,position=position_dodge(0.75))+
  geom_jitter(aes(x=cell, y=Estimate,color=Group),size = 1.5, position = position_jitterdodge())+
  scale_color_manual(name="Group",values = Group_color_panel)+
  theme_bw() +  
  theme(axis.text.x = element_text(size=13), axis.text.y = element_text(size=13),axis.ticks.length = unit(0.3,"cm")) + 
  xlab("") + ylab("Cellular fraction (%) of all cells") +
  theme(axis.title.y=element_text(size=15),strip.text = element_text(size = 13))
# Save plot 
ggsave(p3, filename = paste(dir,"plot_out/all_cell_across_treatment2.pdf", sep=""),width = 14, height = 6)

# split plot
RNA@meta.data$Group <- factor(RNA@meta.data$Group,levels=c("TN","MPR","NMPR"))
p <- DimPlot(RNA, reduction = "umap", label = F, group.by = "all_cluster_annotation",split.by="Group") + NoLegend()
ggsave("plot_out/all_cell_group_split.png",p,width=9,height=4)










