rm(list = ls())
setwd("/Users/linkun/Single-Cell_Projects/distinct_manuscript-main/muscat simulation and Kang real data/SNAKEMAKES/muscat-batch-simulations")

library(ggplot2)
library(iCOBRA)

pairing = "paired" 
local = 1
min_sim_mean = 0.2
n_cells = 200
n_rep = 5

res_names = list.files("./results/", full.names=TRUE)
res_names = res_names[grep(n_cells, res_names)]

cat("总文件数:", length(res_names), "\n")

# 【修改】正确的匹配模式
orm_methods = c("orm.cpm", "orm.logcounts", "orm.basics")
orm_names = c("ORM.cpm", "ORM.logcounts", "ORM.basics")
orm_colours = c("#E41A1C", "#377EB8", "#4DAF4A")

gg_roc = gg_fdr = list()
types = c("de", "dp", "dm", "db", "dv")

for(i in seq_along(types)){
  cat("\n处理条件:", types[i], "\n")
  res = list()
  
  for(j in seq_along(orm_methods)){
    # 先按type过滤，再按方法过滤
    type_files = grep(paste0(types[i], n_cells), res_names, value = TRUE)
    method_files = grep(orm_methods[j], type_files, value = TRUE)
    
    cat("  ", orm_names[j], "匹配到", length(method_files), "个文件\n")
    
    if(length(method_files) == 0){
      res[[j]] = NULL
      next
    }
    
    RES = list()
    for(rep in 1:n_rep){
      pattern = paste0(",", rep, ",")
      rep_file = grep(pattern, method_files, value = TRUE)
      
      if(length(rep_file) == 0) next
      if(length(rep_file) > 1) rep_file = rep_file[1]
      
      x = tryCatch({
        readRDS(rep_file)$tbl
      }, error = function(e){
        cat("    rep", rep, "读取失败\n")
        return(NULL)
      })
      
      if(is.null(x) || nrow(x) == 0){
        cat("    rep", rep, "空文件\n")
        next
      }
      
      # DB条件处理
      if(i == 4){
        x$sim_mean.A = x$sim_mean.A/5
        x$sim_mean.B = x$sim_mean.B/5
      }
      
      # DV条件处理
      if(i == 5){
        if("A" %in% colnames(x)) x$sim_mean.A = x$A/5
        if("B" %in% colnames(x)){
          x$sim_mean.B = x$B/5
        } else if("B.x" %in% colnames(x)){
          x$sim_mean.B = x$B.x/5
        }
      }
      
      RES[[length(RES)+1]] = data.frame(
        p_val = x$p_val,
        p_adj.loc = x$p_adj.loc,
        p_adj.glb = x$p_adj.glb,
        sim_mean.A = x$sim_mean.A,
        sim_mean.B = x$sim_mean.B,
        is_de = x$is_de
      )
    }
    
    if(length(RES) > 0){
      res[[j]] = do.call(rbind, RES)
      cat("    合并", length(RES), "个重复，共", nrow(res[[j]]), "行\n")
    } else {
      res[[j]] = NULL
    }
  }
  
  # 删除NULL
  valid = !sapply(res, is.null)
  if(sum(valid) == 0){
    cat("  无有效方法，跳过\n")
    next
  }
  
  res = res[valid]
  valid_names = orm_names[valid]
  valid_colours = orm_colours[valid]
  
  cat("  有效方法:", paste(valid_names, collapse=", "), "\n")
  
  # 统一基因过滤
  E = (res[[1]]$sim_mean.A + res[[1]]$sim_mean.B)/2
  sel_genes = E > min_sim_mean
  
  cat("  过滤后基因数:", sum(sel_genes), "\n")
  
  # 提取p值
  p_val = sapply(res, function(x) x$p_val[sel_genes])
  p_adj = sapply(res, function(x) x$p_adj.loc[sel_genes])
  
  p_val = data.frame(p_val)
  p_adj = data.frame(p_adj)
  colnames(p_val) = colnames(p_adj) = valid_names
  
  p_val[is.na(p_val)] = 1
  p_adj[is.na(p_adj)] = 1
  
  # iCOBRA
  cobra = COBRAData(
    pval = p_val,
    padj = p_adj,
    truth = data.frame(status = res[[1]]$is_de[sel_genes])
  )
  
  cobraperf = calculate_performance(cobra, binary_truth = "status",
                                    thrs = c(0.01, 0.05, 0.1, 0.2))
  
  cobraplot = prepare_data_for_plot(cobraperf, 
                                    colorscheme = c(valid_colours, "white"),
                                    facetted = TRUE)
  
  gg_roc[[i]] = plot_roc(cobraplot)
  
  gg_fdr[[i]] = plot_fdrtprcurve(cobraplot, plottype = c("points", "lines"),
                                 pointsize = 4, linewidth = 2) +
    scale_x_sqrt(breaks = c(0.00, 0.01, 0.05, 0.1, 0.2, 0.5, 0.75, 1), 
                 limits = c(0, 1)) +
    theme_bw(base_size = 14) +
    theme(legend.position = "bottom",
          aspect.ratio = 1)
}

# 保存
library(ggpubr)
library(egg)

if(!dir.exists("./plot_result")) dir.create("./plot_result")

if(length(gg_fdr) > 0 && !is.null(gg_fdr[[1]])){
  legend = ggpubr::get_legend(gg_fdr[[1]])
  
  AA = egg::ggarrange(
    plots = list(
      gg_fdr[[1]] + labs(title = "DE") + theme(legend.position = "none"),
      gg_fdr[[2]] + labs(title = "DP") + theme(legend.position = "none"),
      gg_fdr[[3]] + labs(title = "DM") + theme(legend.position = "none"),
      gg_fdr[[4]] + labs(title = "DB") + theme(legend.position = "none"),
      gg_fdr[[5]] + labs(title = "DV") + theme(legend.position = "none")
    ),
    bottom = legend,
    ncol = 3, nrow = 2
  )
  
  ggsave("./plot_result/FDR-ORM-only.pdf", AA, 
         width = 12, height = 8, units = "in")
  
  cat("\nORM方法图形已保存\n")
} else {
  cat("\n没有生成图形\n")
}