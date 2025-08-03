##绘制不同分组样本的细胞比例差异###















source(paste0(dir,"code/Cal_fraction_patients.R"))
tab.2 <- cal_fraction_patients(RNA,"all_cluster_annotation"，'orig.ident)

colnames(tab.2)[4] <- "Patient_ID"

clin_info <- read.csv("clin_info.csv",header=T,stringsAsFactors=F)
sample_info <- clin_info[,c("Patient_ID","Group")]
table.plot <- merge(tab.2,sample_info,by="Patient_ID")
table.plot$Group <- factor(table.plot$Group,levels=c("TN","MPR","NMPR"))

Group_color_panel <- c("TN"="#228B22","MPR"="#FF4500","NMPR"="#757bc8")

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
    geom = 'bar', width = 0.3, size = 0.3,fill = 'transparents') + 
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
compaired <- list(c("TN","MPR"),c("TN","NMPR"),c("MPR","NMPR"))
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


















