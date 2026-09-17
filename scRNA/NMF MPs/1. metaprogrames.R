library(reshape2)
library(NMF)
library(ggplot2)
library(scales)
library(RColorBrewer)
library(viridis)
# Custom color palette
library(RColorBrewer)
library(viridis)
library(Rtsne)
library(dbscan)


custom_magma <- c(colorRampPalette(c("white", rev(magma(323, begin = 0.15))[1]))(10), rev(magma(323, begin = 0.18)))
# -------------------------------------------------------------------------------------------
# Function for selecting robust nonnegative matrix factorization (NMF) programs
# ------------------------------------------------------------------------------------------- 

# - nmf_programs = a list; each element contains a matrix with NMF programs (top 50 genes) generated for a specific cell line using different NMF factorization ranks. 
# - intra_min = minimum overlap with a program from the same cell line (for selecting robust programs)
# - intra_max = maximum overlap with a program from the same cell line (for removing redundant programs)
# - inter_filter = logical; indicates whether programs should be filtered based on their similarity to programs of other cell lines
# - inter_min = minimum overlap with a program from another cell line 

# Returns a character vector with the NMF programs selected

robust_nmf_programs <- function(nmf_programs, intra_min = 35, intra_max = 10, inter_filter=T, inter_min = 10) {
  
  # Select NMF programs based on the minimum overlap with other NMF programs from the same cell line
  intra_intersect <- lapply(nmf_programs, function(z) apply(z, 2, function(x) apply(z, 2, function(y) length(intersect(x,y))))) 
  intra_intersect_max <- lapply(intra_intersect, function(x) apply(x, 2, function(y) sort(y, decreasing = T)[2]))             
  nmf_sel <- lapply(names(nmf_programs), function(x) nmf_programs[[x]][,intra_intersect_max[[x]]>=intra_min]) 
  names(nmf_sel) <- names(nmf_programs)
  
  # Select NMF programs based on i) the maximum overlap with other NMF programs from the same cell line and
  # ii) the minimum overlap with programs from another cell line
  nmf_sel_unlist <- do.call(cbind, nmf_sel)
  inter_intersect <- apply(nmf_sel_unlist , 2, function(x) apply(nmf_sel_unlist , 2, function(y) length(intersect(x,y)))) ## calculating intersection between all programs
  
  final_filter <- NULL 
  for(i in names(nmf_sel)) {
    a <- inter_intersect[grep(i, colnames(inter_intersect), invert = T),grep(i, colnames(inter_intersect))]
    b <- sort(apply(a, 2, max), decreasing = T) # for each cell line, ranks programs based on their maximum overlap with programs of other cell lines
    if(inter_filter==T) b <- b[b>=inter_min] # selects programs with a maximum intersection of at least 10
    if(length(b) > 1) {
      c <- names(b[1]) 
      for(y in 2:length(b)) {
        if(max(inter_intersect[c,names(b[y])]) <= intra_max) c <- c(c,names(b[y])) # selects programs iteratively from top-down. Only selects programs that have a intersection smaller than 10 with a previously selected programs
      }
      final_filter <- c(final_filter, c)
    } else {
      final_filter <- c(final_filter, names(b))
    }
  }
  return(final_filter)                                                      
}
nmf_programs <- function(cpm, is.log=F, rank, method="snmf/r", seed=1) {
  
  if(is.log==F) CP100K_log <- log2((cpm/10) + 1) else CP100K_log <- cpm
  CP100K_log <- CP100K_log[apply(CP100K_log, 1, function(x) length(which(x > 3.5)) > ncol(CP100K_log)*0.02),]
  CP100K_log <- CP100K_log - rowMeans(CP100K_log)
  CP100K_log[CP100K_log < 0] <- 0
  
  nmf_programs <- nmf(CP100K_log, rank=rank, method=method, seed=seed)
  
  nmf_programs_scores <- list(w_basis=basis(nmf_programs), h_coef=t(coef(nmf_programs)))
  
  return(nmf_programs_scores)
}


dbscan_programs <- function(cpm, initial_dims=50, perplexity = 35, max_iter=7000, eps = 1.8, minpts=10, min_size= -Inf, max_size = Inf, seed=1) {
  
  # Processing cpm data
  CP100K_log <- log2((cpm/10) + 1)
  CP100K_log <- CP100K_log[apply(CP100K_log, 1, function(x) length(which(x > 3.5)) > ncol(CP100K_log)*0.02),]
  CP100K_log <- CP100K_log - rowMeans(CP100K_log)
    
  if(3*perplexity >= ncol(CP100K_log) - 1) {
    perplexity <- (ncol(CP100K_log) - 2)/3
    warning(paste("perplexity is too large - using ", (ncol(CP100K_log) - 2)/3, sep = ""))
  } 
  
  # Performing tSNE                                       
  set.seed(seed = seed)
  tsne <-  Rtsne(t(CP100K_log), dims = 2, pca = T, max_iter = max_iter, perplexity = perplexity, initial_dims = initial_dims)$Y
  rm(.Random.seed, envir=.GlobalEnv)
  
  # Perfoming density-based clustering 
  ds <-  dbscan(tsne, eps = eps, minPts = minpts)$cluster
  
  # Filtering clusters based on size 
  clusters <- split(colnames(CP100K_log), as.character(ds))
  clusters <- clusters[names(clusters)!="0"]
  
  if(length(clusters) == 0) return(NA) 
  
  clusters_final <- clusters[sapply(clusters, function(x) length(x) > ncol(CP100K_log)*min_size & length(x) < ncol(CP100K_log)*max_size )] 
  
  if(length(clusters_final) == 1) return(NA) 
  
  # Getting differentially expressed genes in each cluster 
  clusters_sig <- list()
  
  for(i in names(clusters_final)) {
    a <- clusters_final[[i]] # gets cells in the cluster
    if(length(a) > (ncol(CP100K_log)-2)) {
      clusters_sig[[i]] <- NA
    } else {
      fc <- rowMeans(CP100K_log[,is.element(colnames(CP100K_log), a)]) - rowMeans(CP100K_log[,!is.element(colnames(CP100K_log), a)])
      p <- apply(CP100K_log, 1, function(x) t.test(x[is.element(colnames(CP100K_log), a)], x[!is.element(colnames(CP100K_log), a)])$p.value)
      clusters_sig[[i]] <- data.frame("log2(FC)" = fc, "ttest_p" =p)
    }
  }
  
  return(list("clusters_cells" = clusters_final, "clusters_sig" = clusters_sig))
}


dbscan_tsne_plot <- function(cpm, initial_dims=50, perplexity = 35, max_iter=7000, eps = 1.8, minpts=10, min_size= -Inf, max_size = Inf, seed=1, save.plot=FALSE, dir=NULL, plot.title=NULL)
 {
  
  ## Processing cpm data
  CP100K_log <- log2((cpm/10) + 1)
  CP100K_log <- CP100K_log[apply(CP100K_log, 1, function(x) length(which(x > 3.5)) > ncol(CP100K_log)*0.02),]
  CP100K_log <- CP100K_log - rowMeans(CP100K_log)
    
  if(3*perplexity >= ncol(CP100K_log) - 1) {
    perplexity <- (ncol(CP100K_log) - 2)/3
    warning(paste("perplexity is too large - using ", (ncol(CP100K_log) - 2)/3, sep = ""))
  } 
  
  # Performing tSNE                               
  set.seed(seed = seed)
  tsne <-  Rtsne(t(CP100K_log), dims = 2, pca = T, max_iter = max_iter, perplexity = perplexity, initial_dims = initial_dims)$Y
  rm(.Random.seed, envir=.GlobalEnv)
  
  # Perfoming density-based clustering 
  ds <-  dbscan(tsne, eps = eps, minPts = minpts)$cluster
  ds <- as.character(ds)
  ds[ds=="0"] <- NA
  
  # Filtering clusters based on size 
  size <- table(ds)
  ds[is.element(ds, names(size)[size > max_size*ncol(CP100K_log) | size < min_size*ncol(CP100K_log)])] <- NA
  
  # Plotting clusters
  tsne_plot <- data.frame("tSNE1"= tsne[,1], "tSNE2"=tsne[,2], "clusters"=ds)
  
  p1 <- ggplot(tsne_plot, aes(x = tSNE1, y = tSNE2, colour = clusters)) + 
    geom_point(alpha = 0.9, size=2.2) + 
    theme(panel.background = element_blank(), panel.border=element_rect(fill=F), axis.line = element_blank(),  axis.text = element_text(size=11), axis.title = element_text(size=12),  plot.title = element_text(size = 13), legend.key=element_blank()) +
    scale_color_brewer(palette = "Set2", name="Discrete\nClusters", na.value = "gray80", breaks=unique(na.omit(tsne_plot$clusters))) +
    labs(x="tSNE 1", y="tSNE 2", title=plot.title) 

  if(save.plot == TRUE) {  
    if(is.null(dir))  {
      pdf(paste0(plot.title, "tsne_clusters.pdf"), width = 3.8, height = 3.2)
      print(p1)
      dev.off()   
    } else {
        pdf(paste0(dir, "/", plot.title, "tsne_clusters.pdf"), width = 3.8, height = 3.2)
        print(p1)
        dev.off()   
    }
  }
  
  return(p1)
}






                                 
#数据准备CPM####
library(Seurat)
library(Matrix)

counts_all <- GetAssayData(scdata, assay = "RNA", layer = "counts")
meta <- scdata@meta.data
min_cells <- 50  # 过滤样本细胞数过少的样本
sample_counts <- table(meta$orig.ident)
valid_samples <- names(sample_counts[sample_counts >= min_cells])
cpm_list <- lapply(valid_samples, function(s) {
  cell_ids <- rownames(meta[meta$orig.ident == s, ])
  sub_counts <- counts_all[, cell_ids]
  # 1. 过滤掉在当前样本内表达全为 0 的基因
  sub_counts <- sub_counts[rowSums(sub_counts) > 0, ]
  # 2. 计算文库总数 (Library size)
  lib_size <- colSums(sub_counts)
  
  # 3. 线性计算 CPM: (Counts / Library size) * 1e6
  # 使用 Matrix 稀疏矩阵乘法加速，避免爆内存
  cpm_mat <- t(t(sub_counts) / lib_size) * 1e6
  
  # 4. 转为普通矩阵 (因为 NMF 包内部不支持 dgCMatrix)
  return(as.matrix(cpm_mat))
})
names(cpm_list) <- valid_samples
dir.create("Data_ready", showWarnings = FALSE)
saveRDS(cpm_list, "Data_ready/tumors_scRNAseq_CPM.RDS")


# Module 1. Identifying Expression Heterogeneity Programs in Single-cell Tumors####
# 1. 基础环境与自定义脚本加载
library(NMF)
library(parallel)
# 2. 创建输出目录结构
out_dir <- "Output/module1"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
# 3. 读取准备好的样本矩阵列表
expr_tumor <- readRDS("Data_ready/tumors_scRNAseq_CPM.RDS")
cat("共载入", length(expr_tumor), "个样本用于异质性程序挖掘。\n")
# 任务 1: DBSCAN 离散异质性聚类 (可选)
cat("--> 开始运行 DBSCAN 离散分群...\n")
discr_clusters <- lapply(names(expr_tumor), function(x) {
  mat <- expr_tumor[[x]]
  # 细胞数太少跳过
  if(ncol(mat) < 30) return(NULL)
  res <- tryCatch({
    dbscan_programs(cpm = mat, eps = 1.8, minpts = 5, min_size = 0.02)
  }, error = function(e) NULL)
  return(res)
})
names(discr_clusters) <- names(expr_tumor)
discr_clusters <- discr_clusters[sapply(discr_clusters, is.list)]
saveRDS(discr_clusters, file.path(out_dir, "discr_clusters_tumors.RDS"))
# 绘制离散分群 tSNE 图
for(x in names(discr_clusters)) {
  tryCatch({
    dbscan_tsne_plot(
      cpm = expr_tumor[[x]], 
      eps = 1.8, 
      minpts = 5, 
      min_size = 0.02, 
      save.plot = TRUE, 
      dir = out_dir, 
      plot.title = x
    )
  }, error = function(e) NULL)
}
# 任务 2: 非负矩阵分解 (NMF) 提取连续/混合程序 (核心步骤)
w_basis_tumor <- list() # 基因权重矩阵 (Gene x Program)
h_coef_tumor  <- list() # 细胞活性矩阵 (Program x Cell)
ranks_to_test <-3:9   # Gavish et al. (Nature 2023) 推荐 4:9；CCLE 原版使用 6:9
for(s_name in names(expr_tumor)) {
  cat(paste0("Processing sample: ", s_name, " (", ncol(expr_tumor[[s_name]]), " cells)...\n"))
  
  mat <- expr_tumor[[s_name]]
  n_cells <- ncol(mat)
  
  w_combined <- NULL
  h_combined <- NULL
  
  for(k in ranks_to_test) {
    # 保护机制：如果当前样本细胞数小于设定的秩 k，则无法分解，跳过
    if(n_cells <= k) {
      cat(paste0("  Skip rank ", k, " (cells <= rank)\n"))
      next
    }
    
    # 运行 NMF: is.log = TRUE 对应已经 log-normalized 过的表达值
    # 注意: nmf_programs.R 内部调用 nmf(..., method='snmf/r')
    nmf_res <- tryCatch({
      nmf_programs(mat, rank = k)
    }, error = function(e) {
      cat("  Error at rank", k, ":", e$message, "\n")
      return(NULL)
    })
    
    if(!is.null(nmf_res)) {
      # 严格对齐作者的命名规范: Sample_Rank.ProgramIndex (如 P653211_6.1)
      prog_names <- paste0(s_name, "_", k, ".", 1:k)
      colnames(nmf_res$w_basis) <- prog_names
      colnames(nmf_res$h_coef)  <- prog_names
      
      w_combined <- cbind(w_combined, nmf_res$w_basis)
      h_combined <- cbind(h_combined, nmf_res$h_coef)
    }
  }
  
  if(!is.null(w_combined)) {
    w_basis_tumor[[s_name]] <- w_combined
    h_coef_tumor[[s_name]]  <- h_combined
  }
}
# 4. 保存生成的标准 NMF 结果文件
saveRDS(w_basis_tumor, file.path(out_dir, "nmf_w_basis_tumor.RDS"))
saveRDS(h_coef_tumor,  file.path(out_dir, "nmf_h_coef_tumor.RDS"))
#多线####
library(future.apply)
library(parallel)
avail_cores <- parallel::detectCores()
workers_to_use <- 5
plan(multisession, workers = workers_to_use)

process_sample_nmf <- function(s_name, mat, ranks_to_test) {
  # 必须在子进程中显式重新加载依赖脚本与库
  source("nmf_programs.R")
  library(NMF)
  
  n_cells <- ncol(mat)
  w_combined <- NULL
  h_combined <- NULL
  
  for (k in ranks_to_test) {
    # 保护机制：样本细胞数小于设定的秩 k 则跳过
    if (n_cells <= k) next
    
    # 运行 NMF：若输入矩阵已做 log 转换，设 is.log = TRUE；未转换设 is.log = FALSE
    nmf_res <- tryCatch({
      nmf_programs(mat, is.log = F, rank = k)
    }, error = function(e) {
      return(NULL)
    })
    
    if (!is.null(nmf_res)) {
      prog_names <- paste0(s_name, "_", k, ".", 1:k)
      colnames(nmf_res$w_basis) <- prog_names
      colnames(nmf_res$h_coef)  <- prog_names
      
      w_combined <- cbind(w_combined, nmf_res$w_basis)
      h_combined <- cbind(h_combined, nmf_res$h_coef)
    }
  }
  
  if (!is.null(w_combined)) {
    return(list(w_basis = w_combined, h_coef = h_combined))
  } else {
    return(NULL)
  }
}
ranks_to_test <- 3:9
nmf_results_list <- future_lapply(names(expr_tumor), function(s_name) {
  mat <- expr_tumor[[s_name]]
  process_sample_nmf(s_name, mat, ranks_to_test)
}, future.seed = TRUE)
names(nmf_results_list) <- names(expr_tumor)
valid_results <- nmf_results_list[!sapply(nmf_results_list, is.null)]

w_basis_tumor <- lapply(valid_results, function(x) x$w_basis)
h_coef_tumor  <- lapply(valid_results, function(x) x$h_coef)

# 5. 关闭后台集群并释放内存
plan(sequential)
saveRDS(w_basis_tumor, file.path(out_dir, "nmf_w_basis_tumor_filter.RDS"))
saveRDS(h_coef_tumor,  file.path(out_dir, "nmf_h_coef_tumor_filter.RDS"))


# Module 2. Select NMF programs####
## Input:
# Genes_nmf_w_basis is a list in which each entry contains NMF gene-scores of a single sample. In our study we ran NMF using ranks 4-9 on the top 7000 genes in each sample. Hence each entry in Genes_nmf_w_basis is a matrix with 7000 rows (genes) X 39 columns (NMF programs)  
# For the code below to run smoothly, please use the following nomenclature:
# 1) End entry names in Genes_nmf_w_basis (i.e. each sample name) with '_rank4_9_nruns10.RDS' 
# 2) End each matrix column name with an extension that represents the NMF rank and program index. for example '_rank4_9_nrun10.RDS.4.1' to represent the first NMF program obtained using rank=4, or '_rank4_9_nrun10.RDS.6.5' to represent the fifth NMF program obtained using rank=6    
# See Genes_nmf_w_basis_example.RDS for an example 
# We define MPs in 2 steps:
# 1) The function robust_nmf_programs.R performs filtering, so that programs selected for defining MPs are:
#    i) Robust                - recur in more that one rank within the sample 
#    ii) Non-redundant        - once a NMF program is selected, other programs within the sample that are similar to it are removed
#    iii) Not sample specific - has similarity to NMF programs in other samples 
# ** Please see https://github.com/gabrielakinker/CCLE_heterogeneity for more details on how to define robust NMF programs 
# 2) Selected NMFs are then clustered iteratively, as described in Figure S1. At the end of the process, each cluster generates a list of the 50 genes (i.e. the MP) that represent the NMF programs that contributed to the cluster. Notably, not all initially selected NMFs end up participating in a cluster  

## Parameters 
intra_min_parameter <- 35
intra_max_parameter <- 10
inter_min_parameter <- 10

Genes_nmf_w_basis=w_basis_tumor
# get top 50 genes for each NMF program 
nmf_programs          <- lapply(Genes_nmf_w_basis, function(x) apply(x, 2, function(y) names(sort(y, decreasing = T))[1:50]))
nmf_programs          <- lapply(nmf_programs,toupper) ## convert all genes to uppercase 

# for each sample, select robust NMF programs (i.e. observed using different ranks in the same sample), remove redundancy due to multiple ranks, and apply a filter based on the similarity to programs from other samples. 
nmf_filter_ccle       <- robust_nmf_programs(nmf_programs, intra_min = intra_min_parameter, intra_max = intra_max_parameter, inter_filter=T, inter_min = inter_min_parameter)  
nmf_programs          <- lapply(nmf_programs, function(x) x[, is.element(colnames(x), nmf_filter_ccle),drop=F])
nmf_programs          <- do.call(cbind, nmf_programs)

# calculate similarity between programs
nmf_intersect         <- apply(nmf_programs , 2, function(x) apply(nmf_programs , 2, function(y) length(intersect(x,y)))) 

# hierarchical clustering of the similarity matrix 
nmf_intersect_hc     <- hclust(as.dist(50-nmf_intersect), method="average") 
nmf_intersect_hc     <- reorder(as.dendrogram(nmf_intersect_hc), colMeans(nmf_intersect))
nmf_intersect        <- nmf_intersect[order.dendrogram(nmf_intersect_hc), order.dendrogram(nmf_intersect_hc)]



# 
# Cluster selected NMF programs to generate MPs
Min_intersect_initial <- 10   # the minimal intersection cutoff for defining the first NMF program in a cluster
Min_intersect_cluster <- 10    # the minimal intersection cutoff for adding a new NMF to the forming cluster 
Min_group_size        <- 5    # the minimal group size to consider for defining the first NMF program in a cluster 
### Parameters for clustering
common_progs  <- intersect(colnames(nmf_intersect), colnames(nmf_programs))
nmf_programs  <- nmf_programs[, common_progs, drop = FALSE]
nmf_intersect <- nmf_intersect[common_progs, common_progs, drop = FALSE]

# 重新计算 Sorted_intersection（此时第一名必定存在于 nmf_programs 中）
Sorted_intersection <- sort(apply(nmf_intersect, 2, function(x) (length(which(x >= Min_intersect_initial)) - 1)), decreasing = TRUE)

Cluster_list <- list()
MP_list      <- list()
k            <- 1
Curr_cluster <- c()
nmf_intersect_original <- nmf_intersect

while (length(Sorted_intersection) > 0 && Sorted_intersection[1] > Min_group_size) {  
  
  seed_prog    <- names(Sorted_intersection[1])
  Curr_cluster <- c(Curr_cluster, seed_prog)
  ### intersection between all remaining NMFs and Genes in MP 
  Genes_MP     <- nmf_programs[, seed_prog]
  # 按名字安全剔除
  nmf_programs <- nmf_programs[, colnames(nmf_programs) != seed_prog, drop = FALSE] 
  if (ncol(nmf_programs) > 0) {
    Intersection_with_Genes_MP <- sort(apply(nmf_programs, 2, function(x) length(intersect(Genes_MP, x))), decreasing = TRUE)
  } else {
    Intersection_with_Genes_MP <- numeric(0)
  }
  NMF_history  <- Genes_MP 
  while (length(Intersection_with_Genes_MP) > 0 && Intersection_with_Genes_MP[1] >= Min_intersect_cluster) {  
    add_prog     <- names(Intersection_with_Genes_MP)[1]
    Curr_cluster <- c(Curr_cluster, add_prog)
    Genes_MP_temp   <- sort(table(c(NMF_history, nmf_programs[, add_prog])), decreasing = TRUE)
    Genes_at_border <- Genes_MP_temp[which(Genes_MP_temp == Genes_MP_temp[50])]
    if (length(Genes_at_border) > 1) {
      Genes_curr_NMF_score <- c()
      for (i in Curr_cluster) {
        # 兼容你的纯样本名（如 "P401712"）
        curr_study <- sub("_[0-9]+\\.[0-9]+$", "", i)
        if (curr_study %in% names(Genes_nmf_w_basis)) {
          w_mat <- Genes_nmf_w_basis[[curr_study]]
          match_g <- match(names(Genes_at_border), toupper(rownames(w_mat)))
          valid_idx <- !is.na(match_g)
          if (any(valid_idx) && i %in% colnames(w_mat)) {
            Q <- w_mat[match_g[valid_idx], i]
            names(Q) <- names(Genes_at_border)[valid_idx]
            Genes_curr_NMF_score <- c(Genes_curr_NMF_score, Q)
          }
        }
      }
      Genes_curr_NMF_score_sort <- sort(Genes_curr_NMF_score, decreasing = TRUE)
      Genes_curr_NMF_score_sort <- Genes_curr_NMF_score_sort[unique(names(Genes_curr_NMF_score_sort))]
      
      Genes_MP_temp <- c(names(Genes_MP_temp[which(Genes_MP_temp > Genes_MP_temp[50])]), names(Genes_curr_NMF_score_sort))
      
    } else {
      Genes_MP_temp <- names(Genes_MP_temp)[1:50] 
    }
    
    NMF_history  <- c(NMF_history, nmf_programs[, add_prog]) 
    Genes_MP     <- Genes_MP_temp[1:50]
    
    # 按名字安全剔除
    nmf_programs <- nmf_programs[, colnames(nmf_programs) != add_prog, drop = FALSE] 
    
    if (ncol(nmf_programs) > 0) {
      Intersection_with_Genes_MP <- sort(apply(nmf_programs, 2, function(x) length(intersect(Genes_MP, x))), decreasing = TRUE)
    } else {
      break
    }
  }
  
  Cluster_list[[paste0("Cluster_", k)]] <- Curr_cluster
  MP_list[[paste0("MP_", k)]]           <- Genes_MP
  k <- k + 1
  
  # 彻底同步剔除当前簇
  remaining_progs <- setdiff(colnames(nmf_intersect), Curr_cluster)
  nmf_intersect   <- nmf_intersect[remaining_progs, remaining_progs, drop = FALSE]
  nmf_programs    <- nmf_programs[, remaining_progs, drop = FALSE]
  
  if (ncol(nmf_intersect) == 0) break
  
  Sorted_intersection <- sort(apply(nmf_intersect, 2, function(x) (length(which(x >= Min_intersect_initial)) - 1)), decreasing = TRUE)
  
  Curr_cluster <- c()
  print(dim(nmf_intersect)[2])
}


####  Sort Jaccard similarity plot according to new clusters:
inds_sorted <- c()

for (j in 1:length(Cluster_list)){
  
  inds_sorted <- c(inds_sorted , match(Cluster_list[[j]] , colnames(nmf_intersect_original)))
  
}
inds_new <- c(inds_sorted   ,   which(is.na( match(1:dim(nmf_intersect_original)[2],inds_sorted)))) ### clustered NMFs will appear first, and the latter are the NMFs that were not clustered

nmf_intersect_meltI_NEW <- reshape2::melt(nmf_intersect_original[inds_new,inds_new]) 

ggplot(data = nmf_intersect_meltI_NEW, aes(x=Var1, y=Var2, fill=100*value/(100-value), color=100*value/(100-value))) + 
  geom_tile() + 
  scale_color_gradient2(limits=c(2,25), low=custom_magma[1:111],  mid =custom_magma[112:222], high = custom_magma[223:333], midpoint = 13.5, oob=squish, name="Similarity\n(Jaccard index)") +                                
  scale_fill_gradient2(limits=c(2,25), low=custom_magma[1:111],  mid =custom_magma[112:222], high = custom_magma[223:333], midpoint = 13.5, oob=squish, name="Similarity\n(Jaccard index)")  +
  theme( axis.ticks = element_blank(), panel.border = element_rect(fill=F), panel.background = element_blank(),  axis.line = element_blank(), axis.text = element_text(size = 11), axis.title = element_text(size = 12), legend.title = element_text(size=11), legend.text = element_text(size = 10), legend.text.align = 0.5, legend.justification = "bottom") + 
  theme(axis.title.x=element_blank(), axis.text.x=element_blank(), axis.ticks.x=element_blank()) + 
  theme(axis.title.y=element_blank(), axis.text.y=element_blank(), axis.ticks.y=element_blank()) + 
  guides(fill = guide_colourbar(barheight = 4, barwidth = 1))


MP_list <-  do.call(cbind, MP_list)
MP_list

inds_sorted <- unlist(lapply(Cluster_list, function(x) match(x, colnames(nmf_intersect_original))))
inds_sorted <- inds_sorted[!is.na(inds_sorted)]
unclustered_inds <- setdiff(1:ncol(nmf_intersect_original), inds_sorted)
inds_new <- c(inds_sorted, unclustered_inds)

# 2. 转换为数值坐标矩阵 (避免字符离散轴对齐偏差)
sim_mat <- nmf_intersect_original[inds_new, inds_new]
jaccard_mat <- 100 * sim_mat / (100 - sim_mat)

df_melt <- reshape2::melt(jaccard_mat)
df_melt$x_idx <- as.numeric(df_melt$Var1)
df_melt$y_idx <- as.numeric(df_melt$Var2)

# 3. 计算每个 Cluster 在图上的边界框与中心点
cluster_sizes <- sapply(Cluster_list, length)
cluster_ends   <- cumsum(cluster_sizes)
cluster_starts <- c(1, cluster_ends[-length(cluster_ends)] + 1)

df_boxes <- data.frame(
  MP_name = paste0("MP_", seq_along(Cluster_list)),
  xmin    = cluster_starts - 0.5,
  xmax    = cluster_ends + 0.5,
  ymin    = cluster_starts - 0.5,
  ymax    = cluster_ends + 0.5,
  x_mid   = (cluster_starts + cluster_ends) / 2,
  y_mid   = (cluster_starts + cluster_ends) / 2
)

# 4. 绘图：热图 + 对角线方框 + MP 标签
p_mp_heatmap <- ggplot() +
  # 基础 Jaccard 热图瓦片
  geom_tile(data = df_melt, aes(x = x_idx, y = y_idx, fill = value)) +
  scale_fill_gradient2(
    limits = c(2, 25),
    low = custom_magma[1:111],
    mid = custom_magma[112:222],
    high = custom_magma[223:333],
    midpoint = 13.5,
    oob = squish,
    name = "Similarity\n(Jaccard index)"
  ) +
  # 沿对角线绘制每个 MP 聚类簇的矩形框
  geom_rect(
    data = df_boxes,
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
    color = "black",
    fill = NA,
    linewidth = 0.6
  ) +
  # 在每个方框中心或右上方标注 MP 名称
  geom_text(
    data = df_boxes,
    aes(x = x_mid, y = y_mid, label = MP_name),
    color = "white",
    fontface = "bold",
    size = 3.8
  ) +
  # 在坐标轴外侧 (上方) 增加清晰的 MP 标尺
  annotate(
    "text",
    x = df_boxes$x_mid,
    y = max(df_melt$y_idx) + (0.03 * max(df_melt$y_idx)),
    label = df_boxes$MP_name,
    size = 3.2,
    fontface = "bold",
    angle = 45,
    hjust = 0
  ) +
  coord_cartesian(clip = "off") +
  theme_classic() +
  theme(
    axis.ticks = element_blank(),
    axis.line = element_blank(),
    axis.title = element_blank(),
    axis.text = element_blank(),
    panel.background = element_blank(),
    plot.margin = margin(t = 25, r = 10, b = 10, l = 10),
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10),
    legend.justification = "bottom"
  ) +
  guides(fill = guide_colourbar(barheight = 5, barwidth = 1.2))

print(p_mp_heatmap)

# Program for depicting the MP distribution of a given cell types across and within samples 
# ------------------------------------------------------------------------------------------- 

# My_study  = a list in which each element represents a sample in the study; the elements are expression matrices of a given cell type (i.e. cell_type below) in CPM or TPM units. Row names in each matrix should be gene symbols, and column names the cell IDs. 
# cell_type = one of the following cell types : "Cancer" , "Endothelial" , "Epithelial" , "Fibroblasts" , "Macrophages" , "CD4_T_cells", "CD8_T_cells" , "B_cells". Here "Cancer" represents malignant cells
# MinGenes  = the min number of MP genes that should exist in the study (default is 25)
# MinScore  = the minimal score for assigning a cell to a MP (default is 1). A cell is assigned to the MP with the maximal score, given that it exceeded MinScore. If the maximal score is below MinScore, the cell is unassigned. 
# MinCells  = the minimal % of cells that should be assigned to a MP in order to account for the MP (default is 0.05)
# MP_list   = a list of the MPs for each cell_type

### Output: 
# (a) Pie chart of the MP distribution across the study
# (b) Bar plot per tumor with the % of cells per MP
# (c) Expression heatmap per tumor 



# ------------------------------------------------------------------------------------------- 


library(ggplot2)
library(scalop)  # see https://rdrr.io/github/jlaffy/scalop/man/sigScores.html
library(gridExtra)
library(ggpubr)

My_study=cpm_list

### Define the following:
# My_study  =
# cell_type = 
# MP_list   = readRDS("MP_list.RDS")   # can be found in the Github repository
# heatCols  = readRDS("heatCols.RDS")  # can be found in the Github repository


Score_cells <- function(L,
                        cell_type,
                        MinGenes = 25,
                        MinScore = 1,
                        MinCells = 0.05,
                        MP_list
) 
{
  
  MP_list <- MP_list[[cell_type]]
  
  L <- lapply(L, function(x) log2((x/10) + 1) ) # Log normalize before scoring 
  
  MP_scores_per_sample    <- lapply(L, function(x)  scalop::sigScores(x, sigs = MP_list, conserved.genes = MinGenes/50 )  )
  
  remove_cells <- function(x,MinScore){         # remove cells whose max score was below MinScore
    max_score <- apply(x, 1, function(y) max(y))
    cells_rm  <- which(max_score < MinScore)
    if (length(cells_rm) > 0 ){
      x <- x[-cells_rm , ]
    }
    return(x)
  }
  MP_scores_per_sample <- lapply(MP_scores_per_sample, function(x) remove_cells(x,MinScore))
  
  Assign_MP_per_cell   <- lapply(MP_scores_per_sample, function(x) apply(x, 1, function(y) colnames(x)[which(y==max(y))] ) ) 
  
  filter_cells <- function(x,MinCells){         # remove MP that were assassin to less than MinCells in each sample
    MP_frequency <- as.numeric(ave(x, x, FUN = length))
    MP_rm        <- which(MP_frequency/length(x) < MinCells)  # MPs to be removed
    if (length(MP_rm)>0){
      x <- x[-MP_rm]
    }
    return(x)
  }
  Assign_MP_per_cell_filtered <- lapply(Assign_MP_per_cell, function(x) filter_cells(x,MinCells)) 
  
  return(Assign_MP_per_cell_filtered)
  
}


Assign_MP_per_cell_filtered <- Score_cells(L = My_study , cell_type = "Cancer" , MP_list=MP_list)



#### Part A: pie chart of MPs across the whole study
MinCells <- 0.05 
df       <- data.frame(MPs = names(table(unlist(Assign_MP_per_cell_filtered)))  ,  frequency = as.vector(table(unlist(Assign_MP_per_cell_filtered))) )
MPs_rm   <- which(df$frequency/sum(df$frequency) < MinCells)  ## remove also MPs that were assassin to less than MinCells from the total  
if (length(MPs_rm > 0)){
  df$MPs[MPs_rm] <- paste0("Other MPs (<", MinCells*100, "%)")
}


blank_theme <- theme_minimal()+
  theme(
    axis.title.x = element_blank(),
    axis.title.y = element_blank(),
    panel.border = element_blank(),
    panel.grid=element_blank(),
    axis.ticks = element_blank(),
    plot.title=element_text(size=14, face="bold")
  )


pie <- ggplot(df, aes(x="", y=frequency, fill=MPs)) + 
  geom_bar(width = 1, stat = "identity") + 
  coord_polar("y", start=0)+
  blank_theme +
  theme(axis.text.x=element_blank())


pie


#### Part B: Bar plot with MP distribution per sample

sample_num <- length(Assign_MP_per_cell_filtered)
nCol       <- floor(sqrt(sample_num))
MPs        <- unique(unlist(Assign_MP_per_cell_filtered))    

### For arranging the full MP names as legend in the plot
MP_list <- MP_list[[cell_type]]
MPs     <- MPs[sort(match(MPs, names(MP_list)),index.return = T)$ix]

Assign_MP_per_cell_filtered_abbrev <- lapply(Assign_MP_per_cell_filtered, function(x) apply(as.data.frame(x) , 1 , function(x)  strsplit(x, "[ ]")[[1]][1]) )

df_list    <- lapply(Assign_MP_per_cell_filtered_abbrev, function(x) data.frame(MPs = names(table(x))  ,  frequency = as.vector(table(x))/sum(as.vector(table(x))) ))
df_list2   <- lapply(Assign_MP_per_cell_filtered, function(x) data.frame(MPs = names(table(x))  ,  frequency = as.vector(table(x))/sum(as.vector(table(x))) ))

P <- lapply(seq_along(df_list), function(I) 
  ggplot(data=df_list[[I]], aes(x=reorder(MPs,-frequency), y=frequency)) +
    geom_bar(stat="identity")+
    theme(axis.title.x=element_blank())+
    ggtitle(names(df_list)[I])
)


P

#### Part C: an expression heatmap for each sample

df_list_ordered  <- lapply(df_list, function(x) x[sort(x$frequency,decreasing = T , index.return = T)$ix,])  ## order MPs in each sample as in the bar plots, in decreasing order
df_list_ordered2 <- lapply(df_list2, function(x) x[sort(x$frequency,decreasing = T , index.return = T)$ix,])  ## order MPs in each sample as in the bar plots, in decreasing order


L1        <- lapply(seq_along(My_study), function(I) My_study[[I]][ , names(Assign_MP_per_cell_filtered[[I]])]) ## extract relevant cells that were assigned to an MP (at least 5%)
names(L1) <- names(My_study)

L1 <- lapply(L1, function(x) log2((x/10) + 1) ) ## Log normalize 
L1 <- lapply(L1, function(x) (x - rowMeans(x)) ) ## center

L2 <- lapply(seq_along(L1), function(I) L1[[I]][ , sort(match(Assign_MP_per_cell_filtered_abbrev[[I]],df_list_ordered[[I]]$MPs), index.return = T)$ix] )  # sort cells according to MPs in df_list_ordered
names(L2) <- names(L1)

MP_genes_per_sample <- lapply(df_list_ordered2, function(x) unlist(MP_list[x$MPs]))  ### MP genes sorted by the MP order in df_list_ordered2

L_plot        <- lapply(seq_along(L2), function(I) L2[[I]][match(MP_genes_per_sample[[I]] , rownames(L2[[I]]))[!is.na(match(MP_genes_per_sample[[I]] , rownames(L2[[I]])))] , ])
names(L_plot) <- names(L2)

color.scheme <- colorRampPalette(c(heatCols))(n=333)

Plot_heatmap <- function(M){ 
  
  M_new2        <- M
  M_new2        <- apply(M_new2, 2, rev)
  M_meltII      <-  reshape2::melt(t(M_new2)) 
  M_meltII$Var2 <- factor(M_meltII$Var2)
  
  G <- ggplot(data = M_meltII, aes(x=Var1, y=Var2, fill=value, color=value)) + 
    geom_tile() + 
    scale_color_gradient2(limits=c(-4,4), low=color.scheme[1:111],  mid =color.scheme[112:222], high = color.scheme[223:333], midpoint = 0, oob=squish, name=NULL) +                                
    scale_fill_gradient2(limits=c(-4,4), low=color.scheme[1:111],  mid =color.scheme[112:222], high = color.scheme[223:333], midpoint = 0, oob=squish, name=NULL)  +
    theme(  panel.border = element_rect(fill=F), panel.background = element_blank(),  axis.line = element_blank(), axis.text = element_text(size = 8), axis.title = element_text(size = 8), legend.title = element_text(size=8), legend.text = element_text(size = 8), legend.text.align = 0.5, legend.justification = "bottom" ) + 
    theme(axis.title.x=element_blank(), axis.text.x=element_blank(), axis.ticks.x=element_blank()) +
    theme(axis.title.y=element_blank(), axis.text.y=element_blank(), axis.ticks.y=element_blank() )
  
  return(G)
}

P1 <- lapply(L_plot, function(x) Plot_heatmap(x))

P_plot <- c()
for (i in 1:length(P)){
  P_plot <- c(P_plot , P[i] , P1[i])
}


P_plot <- do.call("ggarrange", c(P_plot, ncol=2, nrow = 3))

lapply(P_plot, function(x) 
  
  annotate_figure(x, left   = text_grob(paste(MPs , collapse = "\n"), 
                                        color = "red", face = "bold", size = 10))
  
)
