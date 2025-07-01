library(data.table)
library(magrittr)
library(survival)
library(ggplot2)
library(ggsurvfit)
library(ggfortify) ## enable autoplot
library(survminer)
library(RColorBrewer)
library(pheatmap)


#interest_gene	字符串	目标基因名称
#R2_clinical	数据框	临床数据，需包含生存时间(os)、生存状态(os_status)、年龄(age)，可选性别(gender)、MYCN状态(mycn_status)
#R2_rna	矩阵/数据框	基因表达矩阵，行名为基因名，列名为样本ID,类型为matr.x
#surv_cutoff	数值 (默认=0.75)	基因表达分组的百分位阈值（高表达组 > 该分位数）
#regrOutMycn	逻辑值 (默认=FALSE)	是否在Cox模型中校正MYCN状态
#KMPlot	逻辑值 (默认=FALSE)	是否绘制Kaplan-Meier生存曲线

osCoxPerGene <- function(interest_gene, R2_clinical, R2_rna, surv_cutoff = 0.75,
                         regrOutMycn = F, KMPlot = F){
  match(rownames(R2_clinical), colnames(R2_rna))
  R2_clinical$StateScore = ifelse(R2_rna[interest_gene, ] > 
                                    quantile(R2_rna[interest_gene, ], surv_cutoff, na.rm = T), 
                                  'High', 'Low')
  if(var(R2_rna[interest_gene, ], na.rm = T) == 0) {
    coef = 0
    pv = 1
    return(c(pv, coef))
  }
  
  if(length(unique(R2_clinical$age)) > 3){
    R2_clinical$age = as.numeric(R2_clinical$age)
  }
  
  if(regrOutMycn){
    if("age" %in% names(R2_clinical) && "gender" %in% names(R2_clinical)){
      formula <- Surv(os, os_status) ~ StateScore + age + mycn_status + gender
    } else if("age" %in% names(R2_clinical)) {
      formula <- Surv(os, os_status) ~ StateScore + age + mycn_status
    } else if("gender" %in% names(R2_clinical)) {
      formula <- Surv(os, os_status) ~ StateScore + mycn_status + gender
    } else {
      formula <- Surv(os, os_status) ~ StateScore + mycn_status
    }
  } else {
    if("age" %in% names(R2_clinical) && "gender" %in% names(R2_clinical)){
      formula <- Surv(os, os_status) ~ StateScore + age + gender
    } else if("age" %in% names(R2_clinical)) {
      formula <- Surv(os, os_status) ~ StateScore + age
    } else if("gender" %in% names(R2_clinical)) {
      formula <- Surv(os, os_status) ~ StateScore + gender
    } else {
      formula <- Surv(os, os_status) ~ StateScore
    }
  }
  
  # 拟合Cox模型
  s3 <- coxph(formula, data = R2_clinical)

  pv = coef(summary(s3))['StateScoreLow', 5]
  coef = round(coef(summary(s3))['StateScoreLow', 1], 2)
  
  if(KMPlot){
    s2 <- survfit(Surv(os, os_status) ~ StateScore, data = R2_clinical)
    
    gs_plot <- ggsurvplot(
      s2,
      data = R2_clinical,
      censor = F,
      size = 0.5,                 # change line size
      palette =
        c("#E7B800", "#2E9FDF"),# custom color palettes
      conf.int = FALSE,          # Add confidence interval
      pval = paste('pv =', round(pv, 3), '\ncox_coef =',  coef),              # Add p-value
      risk.table = TRUE,        # Add risk table
      risk.table.col = 'strata',# Risk table color by groups
      risk.table.height = 0.25, # Useful to change when you have multiple groups
      xlab = "Time in days",
      title = interest_gene,
      ggtheme = theme_classic()      # Change ggplot2 theme
    ) 
    gs_plot$plot <- gs_plot$plot + theme(legend.title=element_blank()) 
    return(list(pv, coef, gs_plot$plot))
  }else{
    return(c(pv, coef))
  }
  
}

osCoxPerGene(interest_gene, R2_clinical, R2_rna, surv_cutoff = 0.75,
                         regrOutMycn = F, KMPlot = T)



prepSignatures <- function(R2_rna_list, sig_genes, gene_weights = NULL, 
                           sig_name = 'MES-like'){
  for(data_name in names(R2_rna_list)){
    R2_rna = R2_rna_list[[data_name]]
    samples = colnames(R2_rna)
    if(!is.null(gene_weights)) gene_weights = gene_weights[sig_genes %in% rownames(R2_rna)]
    sig_genes = sig_genes[sig_genes %in% rownames(R2_rna)]
    sigs <- sapply(samples, function(x){
      sig0 = mean(R2_rna[sig_genes, x] * gene_weights, na.rm = T)
      sig0[is.na(sig0)] = 0
      return(sig0)
    })
    R2_rna = rbind(R2_rna, sigs)
    rownames(R2_rna)[nrow(R2_rna)] = sig_name
    R2_rna_list[[data_name]] = R2_rna
  }
  return(R2_rna_list)
}



degs[, 'pct.diff' := pct.1 - pct.2]
degs = degs[avg_log2FC > 0.5 & p_val < 0.001 & pct.diff > 0]
prepSignatures <- function(R2_rna_list, sig_genes, gene_weights = NULL, 
                           sig_name = 'MES-like'){
  for(data_name in names(R2_rna_list)){
    R2_rna = R2_rna_list[[data_name]]
    samples = colnames(R2_rna)
    if(!is.null(gene_weights)) gene_weights = gene_weights[sig_genes %in% rownames(R2_rna)]
    sig_genes = sig_genes[sig_genes %in% rownames(R2_rna)]
    sigs <- sapply(samples, function(x){
      sig0 = mean(R2_rna[sig_genes, x] * gene_weights, na.rm = T)
      sig0[is.na(sig0)] = 0
      return(sig0)
    })
    R2_rna = rbind(R2_rna, sigs)
    rownames(R2_rna)[nrow(R2_rna)] = sig_name
    R2_rna_list[[data_name]] = R2_rna
  }
  return(R2_rna_list)
}

for(cellstate in unique(degs$cluster)){
  degs0 = degs[cluster == cellstate]
  degs0 = degs0[order(p_val)]
  genes0 = degs0$gene
  R2_rna_list <- prepSignatures(R2_rna_list, genes0, 
                                gene_weights = degs0$pct.diff * degs0$avg_log2FC,
                                sig_name = cellstate)
}


regrOutMycn = F
for(data_name in c('TARGET')){
  plot_lists = list()
  scutoff = 0.5
  for(state0 in unique(degs$cluster)){
    plot_lists[[state0]] <- osCoxPerGene(state0, R2_clinical_list[[data_name]], R2_rna_list[[data_name]], surv_cutoff = scutoff,
                                         regrOutMycn = regrOutMycn, KMPlot = T)[[3]]
  }
  
  kmplot_file = paste0(data_name, '_cutoff', scutoff, '.pdf')
  if(regrOutMycn) kmplot_file = paste0(data_name, 
                                       '_cutoff', scutoff, '.pdf')
  ggsave(gridExtra::grid.arrange(grobs = plot_lists, ncol = 3), 
         file = kmplot_file,
         device = 'pdf', width = 9, height = 6)
  
  
}
