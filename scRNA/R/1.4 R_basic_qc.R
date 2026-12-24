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

basic_qc_v4 <- function(input_sce, cols=NULL,mt=20,rb=50,hb=1){
  #计算线粒体基因比例
  mito_genes=rownames(input_sce)[grep("^Mt-", rownames(input_sce),ignore.case = T)] 
  print(mito_genes) #可能是13个线粒体基因
  input_sce=PercentageFeatureSet(input_sce, "^MT-", col.name = "pct_counts_mt")
  fivenum(input_sce@meta.data$pct_counts_mt)
  
  #计算核糖体基因比例
  ribo_genes=rownames(input_sce)[grep("^Rp[sl]", rownames(input_sce),ignore.case = T)]
  print(ribo_genes)
  input_sce=PercentageFeatureSet(input_sce,  "^RP[SL]", col.name = "pct_counts_rb")#http://127.0.0.1:36549/graphics/plot_zoom_png?width=1184&height=1000
  fivenum(input_sce@meta.data$pct_counts_rb)
  
  #计算红血细胞基因比例
  Hb_genes=rownames(input_sce)[grep("^HB[^(P)]", rownames(input_sce),ignore.case = T)]
  print(Hb_genes)
  input_sce=PercentageFeatureSet(input_sce, "^HB[^(P)]",col.name = "pct_counts_hb")
  fivenum(input_sce@meta.data$pct_counts_hb)
  
  #可视化细胞的上述比例情况
  feats <- c("nFeature_RNA", "nCount_RNA", "pct_counts_mt", "pct_counts_rb", "pct_counts_hb")
  p1=VlnPlot(input_sce, group.by = "orig.ident", features = feats, pt.size = 0, ncol = 1,cols = cols) +NoLegend()
  p1 
  w=length(unique(input_sce$orig.ident))/3+5;w
  ggsave(filename="Vlnplot1.pdf",plot=p1,width = w,height = 20)

  input_sce.filt=input_sce
   C=subset(input_sce.filt,downsample=100)@assays$RNA@counts
  dim(C)
  C=Matrix::t(Matrix::t(C)/Matrix::colSums(C)) * 100

  most_expressed <- order(apply(C, 1, median), decreasing = T)[50:1]
  
  pdf("TOP50_most_expressed_gene.pdf",width=14)
  boxplot(as.matrix(Matrix::t(C[most_expressed, ])),
          cex = 0.1, las = 1, 
          xlab = "% total count per cell", 
          col = (scales::hue_pal())(50)[50:1], 
          horizontal = TRUE)
  dev.off()
  rm(C)
  #根据上述指标，过滤低质量细胞/基因
  #过滤指标1:最少表达基因数的细胞&最少表达细胞数的基因
  # 一般来说，在CreateSeuratObject的时候已经是进行了这个过滤操作
  # 如果后期看到了自己的单细胞降维聚类分群结果很诡异，就可以回过头来看质量控制环节
  # 先走默认流程即可
  #过滤指标2:线粒体/核糖体基因比例(根据上面的violin图)

  selected_mito <- WhichCells(input_sce.filt, expression = pct_counts_mt < mt)
  selected_ribo <- WhichCells(input_sce.filt, expression = pct_counts_rb < rb)
  selected_hb <- WhichCells(input_sce.filt, expression = pct_counts_hb < hb )
  length(selected_hb)
  length(selected_ribo)
  length(selected_mito)
  
  input_sce.filt <- subset(input_sce.filt,subset =pct_counts_mt < mt & pct_counts_rb < rb & pct_counts_hb < hb)
  
  #可视化过滤后的情况
  feats <-  c("nFeature_RNA", "nCount_RNA", "pct_counts_mt", "pct_counts_rb", "pct_counts_hb")
  p1_filtered=VlnPlot(input_sce.filt, group.by = "orig.ident", features = feats, pt.size = 0, ncol = 1,cols =cols) + 
    NoLegend()
  w=length(unique(input_sce.filt$orig.ident))/3+5;w 
  ggsave(filename="Vlnplot1_filtered.pdf",plot=p1_filtered,width = w,height = 20)  
  return(input_sce.filt) 
}
