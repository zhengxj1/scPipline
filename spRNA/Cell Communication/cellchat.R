library(Seurat)


##cell2loc 列为细胞，行为基因
cell2location_result <- read.csv("cell2loc_resMAX_all.csv", row.names = 1)
cell2location=t(cell2location_result)

spdata[["predictions"]] <- CreateAssayObject(
  data = as.matrix(cell2location))

assignLabels <- function(object, prediction = "predictions") {
  pred <- object[[prediction]]@data
  pred <- pred[1:(nrow(pred)-1), ]
  # label each spot based on the maximum prediction probability
  labels = rownames(pred)[apply(pred, 2, which.max)]
  names(labels) <- colnames(pred)
  object$labels <- factor(labels)
  Idents(object) <- "labels"
  return(object)
}

##1 表达数据
spdata<- assignLabels(spdata, prediction = "predictions")

#2 spatial.factors
spot.size = 65 
scalefactors1 = jsonlite::fromJSON(txt = file.path("/home/jing/save/1.Sequencing_data/2.spRNA/SP_OS/SP_BS3/spatial", 'scalefactors_json.json'))
scalefactors2 = jsonlite::fromJSON(txt = file.path("/home/jing/save/1.Sequencing_data/2.spRNA/SP_OS/SP_BS5/spatial", 'scalefactors_json.json'))
scalefactors3 = jsonlite::fromJSON(txt = file.path("/home/jing/save/1.Sequencing_data/2.spRNA/SP_OS/SP_BS7/spatial", 'scalefactors_json.json'))

conversion.factor1 = spot.size/scalefactors1$spot_diameter_fullres
spatial.factors1 = data.frame(ratio = conversion.factor1, tol = spot.size/2)
conversion.factor2 = spot.size/scalefactors2$spot_diameter_fullres
spatial.factors2 = data.frame(ratio = conversion.factor2, tol = spot.size/2)
conversion.factor3 = spot.size/scalefactors3$spot_diameter_fullres
spatial.factors3 = data.frame(ratio = conversion.factor3, tol = spot.size/2)

spatial.factors <- rbind(spatial.factors1, spatial.factors2,spatial.factors3)
rownames(spatial.factors) <- c("SPBS3", "SPBS5","SPBS7")


# show the image and annotated spots
color.use <- scPalette(nlevels(spdata)); names(color.use) <- levels(spdata)
p1 <- Seurat::SpatialDimPlot(spdata, label = F, label.size = 3, cols = color.use)
p1

meta=spdata@meta.data
meta$samples=meta$orig.ident
# a factor level should be defined for the `meta$labels` and `meta$samples`
meta$labels <- factor(
  meta$labels, 
  levels = sort(unique(as.character(meta$labels)))
)
meta$samples <- factor(meta$samples, levels = unique(meta$orig.ident))
unique(meta$labels) # check the cell labels
unique(meta$samples) 

cellchat <- createCellChat(object = spdata,meta=meta,group.by = "labels", assay = "SCT",
                           datatype = "spatial", spatial.factors = spatial.factors)
##cellchat@images$coordinates注意是否整数


################################################提取矩阵法##################################
##1 data.input
data.input = Seurat::GetAssayData(spdata, slot = "data", assay = "SCT") # normalized data matrix

#2 spatial.locs
images_to_load <- c("SPBS3", "SPBS5", "SPBS7")
# 循环提取并合并坐标
spatial.locs.list <- lapply(images_to_load, function(img) {
  coords <- Seurat::GetTissueCoordinates(spdata, image = img, scale = NULL)
  return(coords)
})
# 合并为统一数据框
spatial.locs <- do.call(rbind, spatial.locs.list)

meta=spdata@meta.data
meta$samples=meta$orig.ident

cellchat <- createCellChat(object = data.input, meta = meta, group.by = "labels",
                           datatype = "spatial", coordinates = spatial.locs, spatial.factors = spatial.factors)
cellchat <- createCellChat(object = data.input, meta = meta, group.by = "labels",
                           datatype = "spatial", coordinates = as.matrix(spatial.locs), spatial.factors = spatial.factors)
#########################################################################################################                           

CellChatDB <- CellChatDB.human # use CellChatDB.human if running on human data
# use a subset of CellChatDB for cell-cell communication analysis
CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling", key = "annotation") # use Secreted Signaling
# set the used database in the object
cellchat@DB <- CellChatDB.use

cellchat <- subsetData(cellchat) # This step is necessary even if using the whole database
future::plan("multisession", workers = 60) 
options(future.globals.maxSize = 1000000 * 1024^2)
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)

cellchat <- computeCommunProb(cellchat, type = "truncatedMean", trim = 0.1, 
                              distance.use = FALSE, interaction.range = 250, scale.distance = NULL,
                              contact.dependent = TRUE, contact.range = 100)
cellchat <- filterCommunication(cellchat, min.cells = 10)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)


groupSize <- as.numeric(table(cellchat@idents))

pdf('netVisual_circle.pdf',width=6,height=6)
par(mfrow = c(1,1.5), xpd=TRUE)
netVisual_circle(cellchat@net$count, vertex.weight = rowSums(cellchat@net$count), weight.scale = T, label.edge= T, title.name = "Number of interactions")
netVisual_circle(cellchat@net$weight, vertex.weight = rowSums(cellchat@net$weight), weight.scale = T, label.edge= T, title.name = "Interaction weights/strength")
dev.off()


pdf('netVisual_heatmap.pdf',width=6,height=6)
par(mfrow = c(1,1.5), xpd=TRUE)
netVisual_heatmap(cellchat, measure = "count", color.heatmap = "Blues")
netVisual_heatmap(cellchat, measure = "weight", color.heatmap = "Blues")
dev.off()

####细胞亚群受配体######
table(cellchat@idents)
pdf('netVisual_LR.pdf',width=6,height=6)
netVisual_bubble(cellchat, sources.use = 4, targets.use = c(5,9), remove.isolate = FALSE)
dev.off()



cellchat@netP$pathways
dir.create('./cell_cell_imp_pathways')

plot_pathway_interaction <- function(cellchat, 
                                    sender, 
                                    receiver, 
                                    top_pathway_number = 10) {
  all_celltypes <- union(rownames(cellchat@netP$prob), colnames(cellchat@netP$prob))
  if (!sender %in% all_celltypes) {
    stop(paste("发送方类型", sender, "不存在，可用类型:", paste(all_celltypes, collapse = ", ")))
  }
  if (!receiver %in% all_celltypes) {
    stop(paste("接收方类型", receiver, "不存在，可用类型:", paste(all_celltypes, collapse = ", ")))
  }
  # 提取互作强度
  pathway_interaction <- sapply(cellchat@netP$pathways, function(pathway) {
    prob_matrix <- cellchat@netP$prob[, , pathway]
    if (sender %in% rownames(prob_matrix) && receiver %in% colnames(prob_matrix)) {
      prob_matrix[sender, receiver]
    } else {
      NA_real_
    }
  })
  # 构建结果数据框
  result <- data.frame(
    Pathway = cellchat@netP$pathways,
    Interaction_Strength = pathway_interaction,
    stringsAsFactors = FALSE
  ) %>%
    dplyr::filter(!is.na(Interaction_Strength)) %>%
    dplyr::arrange(dplyr::desc(Interaction_Strength))
  # 处理有效通路数不足的情况
  n_valid <- nrow(result)
  if (n_valid == 0) {
    message("未找到", sender, " -> ", receiver, "的显著互作通路")
    return(invisible(NULL))
  }
  top_n <- min(top_pathway_number, n_valid)
  # 提取前N通路
  top_pathways <- head(result, top_n)
  # 可视化
  p <- ggplot(top_pathways, aes(x = reorder(Pathway, Interaction_Strength), 
                y = Interaction_Strength)) +
    geom_bar(stat = "identity", fill = "#4DBBD5", width = 0.7) +
    coord_flip() +
    labs(
      title = paste0(sender, " -> ", receiver, " Signaling Pathways"),
      x = "Pathway",
      y = "Communication Probability"
    ) +
    theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      axis.text.y = element_text(color = "black"),
      panel.grid.major.y = element_blank()
    ) +
    scale_y_continuous(expand = c(0, 0))  # 移除y轴底部空白
  print(p) 
  # 返回结果（静默返回，避免在绘图时重复输出）
  invisible(result)
}

batch_plot_all_pathways <- function(cellchat, 
                                   top_pathway_number = 10,
                                   output_dir = "cell_cell_imp_pathways",
                                   width = 6,
                                   height = 8,
                                   exclude_self = TRUE) {
  # 创建输出目录
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  }
  
  # 获取所有细胞类型
  all_celltypes <- union(
    rownames(cellchat@netP$prob), 
    colnames(cellchat@netP$prob)
  )
  
  # 生成所有组合
  pairs <- expand.grid(
    sender = all_celltypes, 
    receiver = all_celltypes, 
    stringsAsFactors = FALSE
  )
  
  # 过滤自分泌（修正此处）
  if (exclude_self) {  # 删除多余括号
    pairs <- pairs[pairs$sender != pairs$receiver, ]
  }
  
  # 进度条设置
  pb <- txtProgressBar(min = 0, max = nrow(pairs), style = 3)
  
  # 遍历所有组合
  for (i in 1:nrow(pairs)) {
    sender <- pairs$sender[i]
    receiver <- pairs$receiver[i]
    
    # 清理文件名特殊字符
    clean_name <- function(x) gsub("[ /]", "_", x)
    sender_clean <- clean_name(sender)
    receiver_clean <- clean_name(receiver)
    
    # 生成文件名
    fname <- file.path(
      output_dir,
      sprintf("%s_to_%s.pdf", sender_clean, receiver_clean)
    )
    
    # 生成并保存图形
    pdf(fname, width = width, height = height)
    result <- plot_pathway_interaction(
      cellchat = cellchat,
      sender = sender,
      receiver = receiver,
      top_pathway_number = top_pathway_number
    )
    dev.off()
    
    # 删除空结果文件
    if (is.null(result) || nrow(result) == 0) {
      unlink(fname)
    }
    
    # 更新进度条
    setTxtProgressBar(pb, i)
  }
  
  close(pb)
  message("\n已完成所有细胞对的互作分析，结果保存至: ", output_dir)
}



pdf('pathway.pdf',width=6,height=6)
pathways.show <- c("SPP1") 
# Circle plot
par(mfrow=c(1,1), xpd=TRUE)
netVisual_aggregate(cellchat, signaling = pathways.show, layout = "circle")
# Spatial plot
par(mfrow=c(1,1))
netVisual_aggregate(cellchat, signaling = pathways.show, sample.use = "SP_BS3", layout = "spatial", edge.width.max = 2, vertex.size.max = 1, alpha.image = 0.2, vertex.label.cex = 0)

# Compute the network centrality scores
cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP") # the slot 'netP' means the inferred intercellular communication network of signaling pathways
# Visualize the computed centrality scores using heatmap, allowing ready identification of major signaling roles of cell groups
par(mfrow=c(1,1))
pdf(paste(pathways.show,'.pdf',with=5,height=5))
netAnalysis_signalingRole_network(cellchat, signaling = pathways.show, width = 8, height = 2.5, font.size = 10)
netVisual_chord_cell(cellchat, signaling = pathways.show, group = group.cell, title.name = paste0(pathways.show, " signaling network"))
dev.off()

par(mfrow=c(1,1))
netVisual_aggregate(cellchat, signaling = pathways.show, sample.use = "SPBS3", layout = "spatial", edge.width.max = 2, alpha.image = 0.2, vertex.weight = "incoming", vertex.size.max = 6, vertex.label.cex = 0)

pdf(paste(pathways.show,'_LR.pdf',with=5,height=5))
netAnalysis_contribution(cellchat, signaling = pathways.show)
dev.off()

spatialFeaturePlot(cellchat, features = c("AREG","EGFR"), sample.use = "SPBS3", point.size = 0.8, color.heatmap = "Reds", direction = 1)

# Take an input of a ligand-receptor pair
spatialFeaturePlot(cellchat, pairLR.use = "AREG_EGFR", sample.use = "A1", point.size = 0.5, do.binary = FALSE, cutoff = 0.05, enriched.only = F, color.heatmap = "Reds", direction = 1)

# Take an input of a ligand-receptor pair and show expression in binary
spatialFeaturePlot(cellchat, pairLR.use = "AREG_EGFR", sample.use = "A1", point.size = 1.5, do.binary = TRUE, cutoff = 0.05, enriched.only = F, color.heatmap = "Reds", direction = 1)
saveRDS(cellchat, file = "cellchat_human.rds")




￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥￥
data.input = Seurat::GetAssayData(spdata, slot = "data", assay = "SCT") 
meta=spdata@meta.data
meta$samples=meta$orig.ident
Idents(spdata)=spdata$orig.ident
cellchat <- createCellChat(object = spdata,group.by = "labels",
                           datatype = "spatial", spatial.factors = spatial.factors)


CellChatDB <- CellChatDB.human # use CellChatDB.human if running on human data
showDatabaseCategory(CellChatDB)
CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling", key = "annotation")
cellchat@DB <- CellChatDB.use

cellchat <- subsetData(cellchat) # This step is necessary even if using the whole database
future::plan("multisession", workers = 60) 
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat, variable.both = F)
cellchat <- computeCommunProb(cellchat, type = "truncatedMean", trim = 0.1,
                              distance.use = TRUE, interaction.range = 250, scale.distance = 0.01,
                              contact.dependent = TRUE, contact.range = 100)

cellchat <- filterCommunication(cellchat, min.cells = 10)

#df.net <- subsetCommunication(cellchat, sources.use = c(1,2), targets.use = c(4,5))
#df.net <- subsetCommunication(cellchat, signaling = c("WNT", "TGFb"))
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)



######################################################################可视化############################################################
pdf('netVisual_circle.pdf',width=6,height=6)
par(mfrow = c(1,1), xpd=TRUE)
netVisual_circle(cellchat@net$count, vertex.weight = rowSums(cellchat@net$count), weight.scale = T, label.edge= T, title.name = "Number of interactions")
netVisual_circle(cellchat@net$weight, vertex.weight = rowSums(cellchat@net$weight), weight.scale = T, label.edge= T, title.name = "Interaction weights/strength")
mat <- cellchat@net$weight
par(mfrow = c(3,4), xpd=TRUE)
for (i in 1:nrow(mat)) {
  mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  mat2[i, ] <- mat[i, ]
  netVisual_circle(mat2, vertex.weight = groupSize, weight.scale = T, edge.weight.max = max(mat), title.name = rownames(mat)[i])
}
dev.off()

pdf('netVisual_heatmap.pdf',width=6,height=6)
par(mfrow = c(1,1.5), xpd=TRUE)
netVisual_heatmap(cellchat, measure = "count", color.heatmap = "Blues")
netVisual_heatmap(cellchat, measure = "weight", color.heatmap = "Blues")
dev.off()

cellchat@netP$pathways
plot_pathway_interaction <- function(cellchat, 
                                    sender, 
                                    receiver, 
                                    top_pathway_number = 10) {
  all_celltypes <- union(rownames(cellchat@netP$prob), colnames(cellchat@netP$prob))
  if (!sender %in% all_celltypes) {
    stop(paste("发送方类型", sender, "不存在，可用类型:", paste(all_celltypes, collapse = ", ")))
  }
  if (!receiver %in% all_celltypes) {
    stop(paste("接收方类型", receiver, "不存在，可用类型:", paste(all_celltypes, collapse = ", ")))
  }
  # 提取互作强度
  pathway_interaction <- sapply(cellchat@netP$pathways, function(pathway) {
    prob_matrix <- cellchat@netP$prob[, , pathway]
    if (sender %in% rownames(prob_matrix) && receiver %in% colnames(prob_matrix)) {
      prob_matrix[sender, receiver]
    } else {
      NA_real_
    }
  })
  # 构建结果数据框
  result <- data.frame(
    Pathway = cellchat@netP$pathways,
    Interaction_Strength = pathway_interaction,
    stringsAsFactors = FALSE
  ) %>%
    dplyr::filter(!is.na(Interaction_Strength)) %>%
    dplyr::arrange(dplyr::desc(Interaction_Strength))
  # 处理有效通路数不足的情况
  n_valid <- nrow(result)
  if (n_valid == 0) {
    message("未找到", sender, " -> ", receiver, "的显著互作通路")
    return(invisible(NULL))
  }
  top_n <- min(top_pathway_number, n_valid)
  # 提取前N通路
  top_pathways <- head(result, top_n)
  # 可视化
  p <- ggplot(top_pathways, aes(x = reorder(Pathway, Interaction_Strength), 
                y = Interaction_Strength)) +
    geom_bar(stat = "identity", fill = "#4DBBD5", width = 0.7) +
    coord_flip() +
    labs(
      title = paste0(sender, " -> ", receiver, " Signaling Pathways"),
      x = "Pathway",
      y = "Communication Probability"
    ) +
    theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      axis.text.y = element_text(color = "black"),
      panel.grid.major.y = element_blank()
    ) +
    scale_y_continuous(expand = c(0, 0))  # 移除y轴底部空白
  print(p) 
  # 返回结果（静默返回，避免在绘图时重复输出）
  invisible(result)
}

batch_plot_all_pathways <- function(cellchat, 
                                   top_pathway_number = 10,
                                   output_dir = "cell_cell_imp_pathways",
                                   width = 6,
                                   height = 8) {
  # 创建输出目录
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  }
  # 获取所有细胞类型
  all_celltypes <- union(
    rownames(cellchat@netP$prob), 
    colnames(cellchat@netP$prob)
  )
  # 生成所有组合
  pairs <- expand.grid(sender = all_celltypes, 
                      receiver = all_celltypes, 
                      stringsAsFactors = FALSE)
  # 进度条设置
  pb <- txtProgressBar(min = 0, max = nrow(pairs), style = 3)
  # 遍历所有组合
  for (i in 1:nrow(pairs)) {
    sender <- pairs$sender[i]
    receiver <- pairs$receiver[i]
    # 生成文件名
    fname <- file.path(
      output_dir,
      sprintf("%s_to_%s.pdf", sender, receiver)
    )
    # 生成并保存图形
    pdf(fname, width = width, height = height)
    result <- plot_pathway_interaction(
      cellchat = cellchat,
      sender = sender,
      receiver = receiver,
      top_pathway_number = top_pathway_number
    )
    dev.off()   
    # 更新进度条
    setTxtProgressBar(pb, i)
  }
  
  close(pb)
  message("\n已完成所有细胞对的互作分析，结果保存至: ", output_dir)
}

batch_plot_all_pathways(cellchat)

pathways.show <- c("SPP1") 
pdf(paste(pathways.show,'pathway.pdf',width=6,height=6)
# Circle plot
par(mfrow=c(1,1), xpd=TRUE)
netVisual_aggregate(cellchat, signaling = pathways.show, layout = "circle")
dev.off()


# Spatial plot
par(mfrow=c(1,1))
netVisual_aggregate(cellchat, signaling = pathways.show, sample.use = sample, layout = "spatial", 
                    edge.width.max = 2, vertex.size.max = 1, alpha.image = 0.2, vertex.label.cex = 0,
                    title.name = paste(sample,'_','pathways.show ',"Interaction weights/strength")


# Compute the network centrality scores
cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP") # the slot 'netP' means the inferred intercellular communication network of signaling pathways
# Visualize the computed centrality scores using heatmap, allowing ready identification of major signaling roles of cell groups
par(mfrow=c(1,1))
pdf(paste(pathways.show,'.pdf',with=5,height=5))
netAnalysis_signalingRole_network(cellchat, signaling = pathways.show, width = 8, height = 2.5, font.size = 10)
netVisual_aggregate(cellchat, signaling = pathways.show, sample.use = "SPBS3", layout = "spatial", edge.width.max = 2, alpha.image = 0.2, vertex.weight = "incoming", vertex.size.max = 6, vertex.label.cex = 0)
netAnalysis_contribution(cellchat, signaling = pathways.show)
dev.off()



spatialFeaturePlot(cellchat, features = c("SPP1","ITGA5"), point.size = 0.8, color.heatmap = "Reds", direction = 1,sample.use = "SPBS3")
spatialFeaturePlot(cellchat, pairLR.use = "IGF1_IGF1R", point.size = 0.5, do.binary = FALSE, cutoff = 0.05, enriched.only = F, color.heatmap = "Reds", direction = 1)
spatialFeaturePlot(cellchat, pairLR.use = "IGF1_IGF1R", point.size = 1, do.binary = TRUE, cutoff = 0.05, enriched.only = F, color.heatmap = "Reds", direction = 1)
saveRDS(cellchat, file = "cellchat.rds")
