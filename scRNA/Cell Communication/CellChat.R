#Cellchat
#devtools::install_github("sqjin/CellChat")
library(CellChat)
library(patchwork)
library(Seurat)

#Step1. 构建cellchat对象
scdata
cellchat=createCellChat(object =scdata,
                            meta = scdata@meta.data,
                            group.by = "celltypes")

#Step2. 加载CellChatDB数据库
CellChatDB <- CellChatDB.human # use CellChatDB.mouse if running on mouse data
showDatabaseCategory(CellChatDB)
# use a subset of CellChatDB for cell-cell communication analysis
#CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling") # use Secreted Signaling
CellChatDB.use <- CellChatDB # simply use the default CellChatDB
cellchat@DB <- CellChatDB.use

##Step3. 对表达数据进行预处理
### 1.5 对表达数据进行预处理，用于细胞间通讯分析
# subset the expression data of signaling genes for saving computation cost
cellchat <- subsetData(cellchat) # This step is necessary even if using the whole database

cellchat <- identifyOverExpressedGenes(cellchat)
cellchat<- identifyOverExpressedInteractions(cellchat)
# project gene expression data onto PPI (Optional: when running it, USER should set `raw.use = FALSE` in the function `computeCommunProb()` in order to use the projected data)
# cellchat <- projectData(cellchat, PPI.human)

#Step4. 计算通讯概率，推断细胞通讯网络
cellchat  <- computeCommunProb(cellchat ,population.size = F)
cellchat<- filterCommunication(cellchat , min.cells = 10)
saveRDS(cellchat, file = 'cellchat_res.rds')
cellchat = readRDS(file = 'cellchat_res.rds')

#Step5. 提取预测的细胞通讯网络为data frame
### cellchat取子集
#barcode.use = sample(row.names(cellchat@meta),100)
#cellchat.subset = subsetCellChat(cellchat,cells.use = barcode.use)
#作者提供了函数subsetCommunication去提取用户感兴趣的配受体对强度为data.frame：
#获取所有的配受体对以及其通讯概率
df.net <- subsetCommunication(cellchat)
dir.create("./cellchat/")
write.csv(df.net, "./cellchat/cellchat_cell-cell_communications.all.csv")
#以通路为单位提取通讯信息
df.pathway = subsetCommunication(cellchat,slot.name = "netP")

#Step6. 在信号通路水平推断细胞通讯 
###推断出的每个配体-受体对的细胞间通讯网络和每个信号通路分别存储在' net '和' netP '插槽中。
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)
table(cellchat@idents)
head(cellchat@net)
head(cellchat@netP)

#Step7. 计算加和的cell-cell通讯网络 用户还可以通过设置sources.use 和targets.use来计算细胞亚群之间的加和网络

netVisual_bubble(cellchat, sources.use = c(7,9), 
                 targets.use = c(2:4), remove.isolate = FALSE)

pdf('./cellchat/cellchatresnetVisual_circle.pdf',width = 10,height =10)
groupSize <- as.numeric(table(cellchat@idents))
par(mfrow = c(1,2), xpd=TRUE)
netVisual_circle(cellchat@net$count, vertex.weight = groupSize,
                 weight.scale = TRUE, label.edge= F,
                 title.name = "Number of interactions")
netVisual_circle(cellchat@net$weight, vertex.weight = groupSize,
                 weight.scale = TRUE, label.edge= F,
                 title.name = "Interaction weights/strength")
dev.off()
pdf('./cellchat/cellchatresheatmap.pdf',width = 10,height =10)
netVisual_heatmap(cellchat)
dev.off()

#由于细胞间通讯网络的复杂性，我们可以对每个细胞亚群发出的信号进行检测。
#这里我们还控制参数edge.weight.max，以便我们可以比较不同网络之间的边权值：
mat <- cellchat@net$weight
pdf('./cellchat/cellchatnetVisual_circle.pdf',width = 10,height =10)
par(mfrow = c(2,5), xpd=TRUE)
for (i in 1:nrow(mat)) {
  mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  mat2[i, ] <- mat[i, ]
  netVisual_circle(mat2, vertex.weight = groupSize,
                   weight.scale = T, edge.weight.max = max(mat),
                   title.name = rownames(mat)[i])
}
dev.off()



#Step8. 使用层次图（Hierarchical plot），圆圈图（Circle plot）或和弦图（Chord diagram）可视化每个信号通路
pathways.show <- c("CALC") 
pathways.show <- c('CALCR') 
levels(cellchat@idents)
vertex.receiver = seq(3,4)
netVisual_aggregate(cellchat, signaling = pathways.show,  vertex.receiver = vertex.receiver, layout = "hierarchy")

par(mfrow=c(1,1))
netVisual_aggregate(cellchat, signaling = pathways.show, layout = "chord")
netVisual_aggregate(cellchat, signaling = pathways.show, layout = "circle",label.edge= F)
netVisual_heatmap(cellchat, signaling = pathways.show, color.heatmap = "Reds")

#Step9. Compute the contribution of each ligand-receptor pair
netAnalysis_contribution(cellchat, signaling = pathways.show )
pairLR.CXCL <- extractEnrichedLR(cellchat, signaling = pathways.show, geneLR.return = FALSE)
LR.show <- pairLR.CXCL[1,] # show one ligand-receptor pair
# Hierarchy plot
vertex.receiver = seq(1,4) # a numeric vector
netVisual_individual(cellchat, signaling = pathways.show,  pairLR.use = LR.show, vertex.receiver = vertex.receiver)
#> [[1]]
# Circle plot
netVisual_individual(cellchat, signaling = pathways.show, pairLR.use = LR.show, layout = "circle")

netVisual_individual(cellchat, signaling = pathways.show, pairLR.use = LR.show, layout = "chord")





##Step10.Automatically save the plots of the all inferred network for quick exploration
pathways.show.all <- cellchat@netP$pathways
# check the order of cell identity to set suitable vertex.receiver
levels(cellchat@idents)
vertex.receiver = seq(1,4)
for (i in 1:length(pathways.show.all)) {
  # Visualize communication network associated with both signaling pathway and individual L-R pairs
  netVisual(cellchat, signaling = pathways.show.all[i], vertex.receiver = vertex.receiver, layout = "hierarchy")
  # Compute and visualize the contribution of each ligand-receptor pair to the overall signaling pathway
  gg <- netAnalysis_contribution(cellchat, signaling = pathways.show.all[i])
  ggsave(filename=paste0(pathways.show.all[i], "_L-R_contribution.pdf"), plot=gg, width = 3, height = 2, units = 'in', dpi = 300)
}

#Step11.Visualize cell-cell communication mediated by multiple ligand-receptors or signaling pathways
netVisual_bubble(cellchat, sources.use = 9, targets.use = c(2:4), remove.isolate = FALSE)
netVisual_bubble(cellchat, sources.use = c(7,9), targets.use = c(2:4), signaling = c("CALC","CALCR"), remove.isolate = FALSE)
# (3) show all the significant interactions (L-R pairs) based on user's input (defined by `pairLR.use`)
pairLR.use <- extractEnrichedLR(cellchat, signaling = c("CCL","CXCL","FGF"))
netVisual_bubble(cellchat, sources.use = c(3,4), targets.use = c(5:8), pairLR.use = pairLR.use, remove.isolate = TRUE)

#Step12.Plot the signaling gene expression distribution using violin/dot plot
plotGeneExpression(cellchat, signaling = "CALC", enriched.only = TRUE, type = "violin")
plotGeneExpression(cellchat, signaling = "CALC", enriched.only = F, type = "violin")

#Step13.Identify signaling roles (e.g., dominant senders, receivers) of cell groups as well as the major contributing signaling
cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP") # the slot 'netP' means the inferred intercellular communication network of signaling pathways
# Visualize the computed centrality scores using heatmap, allowing ready identification of major signaling roles of cell groups
netAnalysis_signalingRole_network(cellchat, signaling = pathways.show, width = 8, height = 2.5, font.size = 10)
ht1 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "outgoing")
ht2 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "incoming")
ht1 + ht2

gg1 <- netAnalysis_signalingRole_scatter(cellchat)
gg2 <- netAnalysis_signalingRole_scatter(cellchat, signaling =pathways.show)
#> Signaling role analysis on the cell-cell communication network from user's input
gg1 + gg2

#Step14.Identify global communication pattern
library(NMF)
library(ggalluvial)
selectK(cellchat, pattern = "outgoing")
nPatterns = 6
cellchat <- identifyCommunicationPatterns(cellchat, pattern = "outgoing", k = nPatterns)
netAnalysis_river(cellchat, pattern = "outgoing")
netAnalysis_dot(cellchat, pattern = "outgoing")

selectK(cellchat, pattern = "incoming")
nPatterns = 3
cellchat <- identifyCommunicationPatterns(cellchat, pattern = "incoming", k = nPatterns)
netAnalysis_dot(cellchat, pattern = "incoming")

#Step15. Manifold and classification learning analysis of signaling networks
cellchat <- computeNetSimilarity(cellchat, type = "functional")
cellchat <- netEmbedding(cellchat, type = "functional")
#> Manifold learning of the signaling networks for a single dataset
cellchat <- netClustering(cellchat, type = "functional")
#> Classification learning of the signaling networks for a single dataset
# Visualization in 2D-space
netVisual_embedding(cellchat, type = "functional", label.size = 3.5)

cellchat <- computeNetSimilarity(cellchat, type = "structural")
cellchat <- netEmbedding(cellchat, type = "structural")
#> Manifold learning of the signaling networks for a single dataset
cellchat <- netClustering(cellchat, type = "structural")
#> Classification learning of the signaling networks for a single dataset
# Visualization in 2D-space
netVisual_embedding(cellchat, type = "structural", label.size = 3.5)












# Circle plot show L-R pairs
pairLR.CXCL <- extractEnrichedLR(cellchat, signaling = pathways.show, geneLR.return = FALSE)
LR.show <- pairLR.CXCL[1,] # show one ligand-receptor pair
LR.show
#"MIF_CD74_CXCR4"
# Vis
netVisual_individual(cellchat, signaling = pathways.show,  pairLR.use = "MIF_CD74_CXCR4", layout = "circle")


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


