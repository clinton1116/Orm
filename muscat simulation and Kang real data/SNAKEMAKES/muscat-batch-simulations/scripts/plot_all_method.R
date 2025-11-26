rm(list = ls())
setwd("/Users/linkun/Single-Cell_Projects/distinct_manuscript-main/muscat simulation and Kang real data/SNAKEMAKES/muscat-batch-simulations")

library(ggplot2)
pairing = "paired" 
local = 1
min_sim_mean = 0.2
n_cells = 200
n_rep = 5

res_names = list.files("./results/", full.names=TRUE)
cat("找到", length(res_names), "个结果文件\n")

source("/Users/linkun/Single-Cell_Projects/distinct_manuscript-main/muscat simulation and Kang real data/plots muscat simulation/all_methods.R")

methods = all_methods_plot
methods_names = methods_names_plot
colours = all_colours_plot
distinct_idx <- grep(",distinct\\.", methods)
if (length(distinct_idx) > 0) {
  methods[distinct_idx] <- paste0(methods[distinct_idx], "1")
}

cat("方法数量:", length(methods), "\n")
cat("方法名数量:", length(methods_names), "\n")
cat("颜色数量:", length(colours), "\n")

shape_border = c(0, 1, 2, 5, 6, 3, 4, 8)
shape_fill = c(15, 16, 17, 23, 25, 3, 4, 8)

normalizations = c("basics", "cpm", "linnorm", "logcounts", "vst", ".counts", "-dream2", "-nbinom")
sel_shape = c()
for(i in 1:length(methods)){
  sel_shape[i] = which(sapply(normalizations, function(norm){
    grepl(norm, methods[i], fixed = TRUE)
  }))[1]
}

gg_roc = gg_fdr = list()

res_names = res_names[grep(n_cells, res_names)]
cat("过滤后剩余", length(res_names), "个文件（n_cells=", n_cells, "）\n")

types = c("de", "dp", "dm", "db", "dv")
RES_keep = list()

for(i in seq_along(types)){
  cat("\n处理条件:", types[i], "\n")
  RES = res = list()
  
  for(j in seq_along(methods)){
    sel_method = grep(methods[j], res_names, ignore.case = TRUE)
    
    if(length(sel_method) == 0){
      cat("  方法", methods[j], "无文件，跳过\n")
      res[[j]] = NULL
      next
    }
    
    RES[[j]] = list()
    valid_reps = 0
    
    for(rep in 1:n_rep){
      pattern = paste0(types[i], n_cells, ",", rep, ",")
      sel_type = grep(pattern, res_names[sel_method], ignore.case = TRUE)
      
      if(length(sel_type) == 0) next
      if(length(sel_type) > 1) sel_type = sel_type[1]
      
      x = tryCatch({
        readRDS(res_names[sel_method][sel_type])$tbl
      }, error = function(e){
        cat("    跳过 rep", rep, "：读取失败\n")
        return(NULL)
      })
      
      if(is.null(x)){
        next
      }
      
      if(!is.data.frame(x) || nrow(x) == 0 || ncol(x) == 0){
        cat("    跳过 rep", rep, "：空文件\n")
        next
      }
      
      required_cols = c("p_val", "p_adj.loc", "p_adj.glb", 
                        "sim_mean.A", "sim_mean.B", "is_de")
      
      if(!all(required_cols %in% colnames(x))){
        cat("    跳过 rep", rep, "：缺少关键列\n")
        next
      }
      
      x = x[order(x$is_de, decreasing = TRUE),]
      
      if(i == grep("db", types)){
        x$sim_mean.A = x$sim_mean.A/5
        x$sim_mean.B = x$sim_mean.B/5
      }
      
      if(i == grep("dv", types)){
        if("A" %in% colnames(x)) x$sim_mean.A = x$A/5
        if("B.x" %in% colnames(x)){
          x$sim_mean.B = x$B.x/5
        } else if("B" %in% colnames(x)){
          x$sim_mean.B = x$B/5
        }
      }
      
      valid_reps = valid_reps + 1
      RES[[j]][[valid_reps]] = data.frame(
        p_val = x$p_val, 
        p_adj.loc = x$p_adj.loc,
        p_adj.glb = x$p_adj.glb,
        sim_mean.A = x$sim_mean.A,
        sim_mean.B = x$sim_mean.B,
        is_de = x$is_de
      )
    }
    
    if(length(RES[[j]]) > 0){
      res[[j]] = do.call(rbind, RES[[j]])
      cat("  方法", methods[j], "有", length(RES[[j]]), "个有效重复\n")
    } else {
      res[[j]] = NULL
      cat("  方法", methods[j], "无有效数据\n")
    }
  }
  
  # 第一次过滤：删除NULL
  valid_methods = !sapply(res, is.null)
  original_indices = which(valid_methods)
  
  if(length(methods_names) != length(res)){
    cat("  警告：methods_names长度", length(methods_names), "与res长度", length(res), "不匹配\n")
    if(length(methods_names) > length(res)){
      methods_names_use = methods_names[1:length(res)]
    } else {
      methods_names_use = c(methods_names, rep("unknown", length(res) - length(methods_names)))
    }
  } else {
    methods_names_use = methods_names
  }
  
  res = res[valid_methods]
  valid_method_names = methods_names_use[valid_methods]
  
  cat("  第一次过滤后:\n")
  cat("    res长度:", length(res), "\n")
  cat("    valid_method_names长度:", length(valid_method_names), "\n")
  
  if(length(res) == 0){
    cat("条件", types[i], "无有效数据，跳过\n")
    next
  }
  
  # 第二次过滤：删除行数不匹配
  row_counts = sapply(res, nrow)
  names(row_counts) = valid_method_names
  
  cat("  各方法行数:", paste(names(row_counts)[1:min(5, length(row_counts))], "=", 
                        row_counts[1:min(5, length(row_counts))], collapse="; "), "...\n")
  
  most_common_rows = as.numeric(names(sort(table(row_counts), decreasing=TRUE)[1]))
  cat("  最常见行数:", most_common_rows, "\n")
  
  keep_methods = row_counts == most_common_rows
  removed_methods = names(row_counts)[!keep_methods]
  
  if(length(removed_methods) > 0){
    cat("  删除行数不匹配的方法:", paste(removed_methods, collapse=", "), "\n")
  }
  
  res = res[keep_methods]
  valid_method_names = valid_method_names[keep_methods]
  original_indices = original_indices[keep_methods]
  
  cat("  第二次过滤后:\n")
  cat("    res长度:", length(res), "\n")
  
  if(length(res) == 0){
    cat("条件", types[i], "无有效方法，跳过\n")
    next
  }
  
  # 【关键修改】统一使用第一个方法的基因过滤标准
  E = (res[[1]]$sim_mean.A + res[[1]]$sim_mean.B)/2
  sel_genes = E > min_sim_mean
  n_genes = sum(sel_genes)
  
  cat("  过滤后基因数:", n_genes, "\n")
  
  # 提取p值，强制使用相同行数
  p_val = sapply(res, function(x){
    if(nrow(x) != nrow(res[[1]])){
      warning("方法行数不匹配，返回NA")
      return(rep(NA, n_genes))
    }
    x$p_val[sel_genes]
  })
  
  if(!is.matrix(p_val) || nrow(p_val) != n_genes){
    cat("  错误：p_val维度不正确，跳过此条件\n")
    next
  }
  
  p_val = data.frame(p_val)
  colnames(p_val) = valid_method_names
  
  # 提取调整后的p值
  if(local == 1){
    p_adj = sapply(res, function(x){
      if(nrow(x) != nrow(res[[1]])){
        return(rep(NA, n_genes))
      }
      x$p_adj.loc[sel_genes]
    })
  } else if(local == 2){
    p_adj = sapply(res, function(x){
      if(nrow(x) != nrow(res[[1]])){
        return(rep(NA, n_genes))
      }
      x$p_adj.glb[sel_genes]
    })
  } else if(local == 3){
    p_adj = apply(p_val, 2, p.adjust, method = "BH")
  }
  
  p_adj = data.frame(p_adj)
  colnames(p_adj) = valid_method_names
  
  p_val[is.na(p_val)] = 1
  p_adj[is.na(p_adj)] = 1
  
  RES_keep[[i]] = data.frame(truth = res[[1]]$is_de[sel_genes], p_val)
  
  # iCOBRA分析
  library(iCOBRA)
  
  valid_colours = colours[original_indices]
  valid_sel_shape = sel_shape[original_indices]
  valid_colours_with_white = c(valid_colours, "white")
  
  cat("  颜色数量:", length(valid_colours), "\n")
  cat("  形状数量:", length(valid_sel_shape), "\n")
  
  cobra = COBRAData(
    pval = p_val,
    padj = p_adj,
    truth = data.frame(status = res[[1]]$is_de[sel_genes]),
    object_to_extend = NULL
  )
  
  cobraperf <- calculate_performance(
    cobra, 
    binary_truth = "status",
    thrs = c(0.01, 0.05, 0.1, 0.2)
  )
  
  cobraplot <- prepare_data_for_plot(
    cobraperf, 
    colorscheme = valid_colours_with_white,
    facetted = TRUE, 
    incloverall = FALSE,
    conditionalfill = FALSE
  )
  
  gg_roc[[i]] = plot_roc(cobraplot)
  
  gg_fdr[[i]] = plot_fdrtprcurve(cobraplot, plottype = c("points"),
                                 pointsize = 0, linewidth = 2) +
    scale_x_sqrt(breaks = c(0.00, 0.01, 0.05, 0.1, 0.2, 0.5, 0.75, 1), 
                 limits = c(0, 0.2)) +
    theme(strip.background = element_blank(),
          strip.text = element_blank(),
          axis.text.x = element_text(angle = 45, hjust=0.5, size = rel(3)),
          axis.text.y = element_text(size=rel(3)),
          axis.title.y = element_text(size=rel(3)),
          axis.title.x = element_text(size=rel(3)),
          legend.title = element_text(size=rel(2)),
          legend.text = element_text(size=rel(3)),
          legend.key.width = unit(2, "cm"),
          aspect.ratio = 1, 
          legend.position = "bottom",
          legend.box = "vertical", 
          legend.margin = margin()) +
    guides(colour = guide_legend(ncol = 2, byrow = FALSE,
                                 override.aes = list(
                                   shape = shape_fill[valid_sel_shape],
                                   fill = valid_colours))) +
    geom_point(size = 6, 
               aes_string(fill = "method", colour = "method", shape = "method"), 
               shape = rep(shape_border[valid_sel_shape], 4), 
               stroke = 2, alpha = 1) +
    geom_point(size = 6, 
               aes_string(fill = "method", colour = "method", shape = "method"), 
               shape = rep(shape_fill[valid_sel_shape], 4), 
               stroke = 1, alpha = 0.25)
}

# 保存图形
library(grid)
library(ggpubr)

if(length(gg_fdr) > 0 && !is.null(gg_fdr[[1]])){
  
  legend <- ggpubr::get_legend(
    gg_fdr[[1]] +
      theme(legend.key.height = unit(2.25, "line"))
  )
  
  for(i in 1:5){
    if(!is.null(gg_fdr[[i]])){
      gg_fdr[[i]] = gg_fdr[[i]] + 
        scale_x_sqrt(breaks = c(0.00, 0.01, 0.05, 0.1, 0.2, 0.5, 0.75, 1), 
                     limits = c(0, 1))
    }
  }
  
  print(ggpubr::as_ggplot(legend))
  
  library(egg)
  
  AA = egg::ggarrange(
    plots = list(
      gg_fdr[[1]] + xlab("") + labs(title = "DE") + 
        theme(legend.position = "none", 
              plot.title = element_text(hjust = 0.5, face = "bold", size=35)),
      gg_fdr[[2]] + xlab("") + ylab("") + labs(title = "DP") + 
        theme(legend.position = "none", 
              plot.title = element_text(hjust = 0.5, face = "bold", size=35)),
      gg_fdr[[3]] + labs(title = "DM") + xlab("") + 
        theme(legend.position = "none", 
              plot.title = element_text(hjust = 0.5, face = "bold", size=35)),
      gg_fdr[[4]] + ylab("") + labs(title = "DB") + 
        theme(legend.position = "none", 
              plot.title = element_text(hjust = 0.5, face = "bold", size=35)),
      gg_fdr[[5]] + labs(title = "DV") + 
        theme(legend.position = "none", 
              plot.title = element_text(hjust = 0.5, face = "bold", size=35))
    ),
    bottom = legend,
    ncol = 2, nrow = 3
  )
  
  ggsave(
    filename = "FDR-by-type-batch-paired.pdf",
    plot = AA,
    device = "pdf",
    path = "./plot_result",
    width = 15,
    height = 30,
    units = "in",
    dpi = 300
  )
  
  cat("\n图形已保存到 ./plot_result/FDR-by-type-batch-paired.pdf\n")
}

cat("\n分析完成\n")
