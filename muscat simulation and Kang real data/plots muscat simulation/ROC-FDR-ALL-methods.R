rm(list = ls())

library(ggplot2)

get_script_dir <- function() {
  cmd_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- "--file="
  script_path <- sub(file_arg, "", cmd_args[startsWith(cmd_args, file_arg)])
  if (length(script_path) > 0) {
    return(dirname(normalizePath(script_path)))
  }
  if (length(sys.frames()) > 0 && !is.null(sys.frames()[[1]]$ofile)) {
    return(dirname(normalizePath(sys.frames()[[1]]$ofile)))
  }
  getwd()
}

script_dir <- get_script_dir()
project_dir <- normalizePath(file.path(script_dir, ".."), mustWork = TRUE)
snakemake_dir <- file.path(project_dir, "SNAKEMAKES", "muscat-simulations")
results_dir <- file.path(snakemake_dir, "results")
plot1_result_dir <- file.path(script_dir, "plot1_result")
if (!dir.exists(plot1_result_dir)) dir.create(plot1_result_dir, recursive = TRUE)
output_csv_dir <- file.path(plot1_result_dir, "data")
if (!dir.exists(output_csv_dir)) dir.create(output_csv_dir, recursive = TRUE)

pairing = "paired" 
local = 1 # locally, globally adjusted p-values, 3 overall with filtered
min_sim_mean = 0.2
n_cells = 200
n_rep = 5

# 加载结果文件列表
res_names = list.files(results_dir, full.names=TRUE)

# 验证文件存在
cat("找到", length(res_names), "个结果文件\n")

# 加载方法配置
source(file.path(script_dir, "all_methods.R"))

methods = all_methods_plot
methods_names = methods_names_plot
colours = all_colours_plot

# 修改distinct方法名（加3）
distinct_idx <- grep(",distinct\\.", methods)
if (length(distinct_idx) > 0) {
  methods[distinct_idx] <- paste0(methods[distinct_idx], "3")
}

# 确保颜色数量正确
cat("方法数量:", length(methods), "\n")
cat("颜色数量:", length(colours), "\n")

# points, borders:
shape_border = c(0, 1, 2, 5, 6, 3, 4, 8)
# points, fill:
shape_fill = c(15, 16, 17, 23, 25, 3, 4, 8)

normalizations = c("basics", "cpm", "linnorm", "logcounts", "vst", ".counts", "-dream2", "-nbinom")
sel_shape = c()
for(i in 1:length(methods)){
  sel_shape[i] = which(sapply(normalizations, function(norm){
    grepl(norm, methods[i], fixed = TRUE)
  }))[1]  # 添加[1]防止多个匹配
}

# 初始化列表
gg_roc = gg_fdr = list()

# 过滤n_cells相关文件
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
      sel_type = grep(paste0(types[i], n_cells, ",", rep), res_names[sel_method], ignore.case = TRUE)
      
      if(length(sel_type) == 0){
        # 文件不存在，跳过
        next
      }
      
      if(length(sel_type) > 1){
        # 找到多个文件，使用第一个
        warning(paste("找到多个文件:", types[i], "rep", rep, methods[j]))
        sel_type = sel_type[1]
      }
      
      # 读取文件
      x_obj <- readRDS(res_names[sel_method][sel_type])
      x <- x_obj$tbl
      if(!is.data.frame(x) || !"is_de" %in% colnames(x)) {
        warning(paste("结果文件缺少数据框或is_de列:", res_names[sel_method][sel_type]))
        next
      }
      
      x = x[order(x$is_de, decreasing = TRUE),]
      
      # DB条件特殊处理
      if(i == grep("db", types)){
        x$sim_mean.A = x$sim_mean.A/5
        x$sim_mean.B = x$sim_mean.B/5
      }
      
      # DV条件特殊处理
      if(i == grep("dv", types)){
        x$sim_mean.A = x$A/5
        
        if(j %in% grep("limma", methods)){
          x$sim_mean.B = x$B.x/5
        } else {
          x$sim_mean.B = x$B/5
        }
      }
      
      valid_reps = valid_reps + 1
      RES[[j]][[valid_reps]] = data.frame(
        combo_id = paste(rep, x$cluster_id, x$gene, sep = "__"),
        gene = x$gene,
        cluster_id = x$cluster_id,
        replicate = rep,
        p_val = x$p_val, 
        p_adj.loc = x$p_adj.loc,
        p_adj.glb = x$p_adj.glb,
        sim_mean.A = x$sim_mean.A,
        sim_mean.B = x$sim_mean.B,
        is_de = x$is_de
      )
    }
    
    # 合并重复数据
    if(length(RES[[j]]) > 0){
      res[[j]] = do.call(rbind, RES[[j]])
      cat("  方法", methods[j], "有", length(RES[[j]]), "个重复\n")
    } else {
      res[[j]] = NULL
      cat("  方法", methods[j], "无有效数据\n")
    }
  }
  
  # 过滤NULL元素
  valid_methods = !sapply(res, is.null)
  res = res[valid_methods]
  valid_method_names = methods_names[valid_methods]
  
  if(length(res) == 0){
    cat("条件", types[i], "无有效数据，跳过\n")
    next
  }
  
  common_ids <- Reduce(intersect, lapply(res, function(df) df$combo_id))
  if(length(common_ids) == 0){
    cat("条件", types[i], "缺少共享的基因-簇组合，跳过\n")
    next
  }
  res <- lapply(res, function(df){
    df <- df[df$combo_id %in% common_ids, , drop = FALSE]
    df[match(common_ids, df$combo_id), , drop = FALSE]
  })
  
  # 提取p值
  p_val = sapply(res, function(x){
    E = (x$sim_mean.A + x$sim_mean.B)/2
    sel_genes = E > min_sim_mean
    x$p_val[sel_genes]
  })
  p_val = data.frame(p_val)
  colnames(p_val) = valid_method_names
  
  # 提取调整后的p值
  if(local == 1){
    p_adj = sapply(res, function(x){
      E = (x$sim_mean.A + x$sim_mean.B)/2
      sel_genes = E > min_sim_mean
      x$p_adj.loc[sel_genes]
    })
  }
  if(local == 2){
    p_adj = sapply(res, function(x){
      E = (x$sim_mean.A + x$sim_mean.B)/2
      sel_genes = E > min_sim_mean
      x$p_adj.glb[sel_genes]
    })
  }
  if(local == 3){
    p_adj = apply(p_val, 2, p.adjust, method = "BH")
  }
  
  p_adj = data.frame(p_adj)
  colnames(p_adj) = valid_method_names
  
  # 获取真实标签
  E = (res[[1]]$sim_mean.A + res[[1]]$sim_mean.B)/2
  sel_genes = E > min_sim_mean
  
  # 处理NA值
  p_val[is.na(p_val)] = 1
  p_adj[is.na(p_adj)] = 1
  
  RES_keep[[i]] = data.frame(truth = res[[1]]$is_de[sel_genes], p_val)
  
  # iCOBRA分析
  library(iCOBRA)
  
  # 只使用有效的颜色，确保数量匹配
  valid_colours = colours[valid_methods]
  # 添加白色（如果需要）
  valid_colours_with_white = c(valid_colours, "white")
  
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
  
  # 只使用有效的形状
  valid_sel_shape = sel_shape[valid_methods]
  
  gg_fdr[[i]] = plot_fdrtprcurve(cobraplot, plottype = c("points"),
                                 pointsize = 0, linewidth = 2) +
    scale_x_sqrt(breaks = c(0.00, 0.01, 0.05, 0.1, 0.2, 0.5, 0.75, 1), 
                 limits = c(0, 0.2)) +
    theme(strip.background = element_blank(),
          strip.text = element_blank(),
          axis.text.x = element_text(angle = 45, hjust=0.5, size = rel(2.3)),
          axis.text.y = element_text(size=rel(2.3)),
          axis.title.y = element_text(size=rel(2.3)),
          axis.title.x = element_text(size=rel(2.3)),
          legend.title = element_text(size=rel(1.6)),
          legend.text = element_text(size=rel(1.4)),
          legend.key.width = unit(1.2, "cm"),
          aspect.ratio = 1, 
          legend.position = "bottom",
          legend.box = "vertical", 
          legend.margin = margin()) +
    guides(colour = guide_legend(ncol = 2, byrow = FALSE,
                                 override.aes = list(
                                   shape = shape_fill[valid_sel_shape],
                                   fill = valid_colours))) +  # 不要加white
    geom_point(size = 6, 
               aes_string(fill = "method", colour = "method", shape = "method"), 
               shape = rep(shape_border[valid_sel_shape], 4), 
               stroke = 2, alpha = 1) +
    geom_point(size = 6, 
               aes_string(fill = "method", colour = "method", shape = "method"), 
               shape = rep(shape_fill[valid_sel_shape], 4), 
               stroke = 1, alpha = 0.25)
}

# 创建图例和组合图形
library(grid)
library(ggpubr)

if(length(gg_fdr) > 0 && !is.null(gg_fdr[[1]])){
  
  # 调试信息
  cat("\n准备创建图例...\n")
  cat("方法数量:", length(methods_names), "\n")
  cat("颜色数量:", length(colours), "\n")
  cat("形状数量:", length(sel_shape), "\n")
  MM−dream2 MM−nbinom MM−vst
  # 创建图例，确保使用正确数量的元素
  n_methods = length(methods_names)
  colours_for_legend = colours[1:min(n_methods, length(colours))]
  shapes_for_legend = shape_fill[sel_shape[1:min(n_methods, length(sel_shape))]]
  
  legend <- tryCatch({
    ggpubr::get_legend(
      gg_fdr[[1]] +
        guides(colour = guide_legend(ncol = 2, byrow = FALSE,
                                     override.aes = list(
                                       shape = shapes_for_legend,
                                       fill = colours_for_legend,
                                       size = 4))) +
        theme(legend.key.height = unit(1.6, "line"),
              legend.key.width = unit(1.0, "line"))
    )
  }, error = function(e) {
    cat("创建图例时出错，使用简化版本\n")
    ggpubr::get_legend(
      gg_fdr[[1]] +
        guides(colour = guide_legend(ncol = 2, byrow = FALSE)) +
        theme(legend.key.height = unit(1.6, "line"))
    )
  })
  
  # 调整x轴范围
  for(i in 1:5){
    if(!is.null(gg_fdr[[i]])){
      gg_fdr[[i]] = gg_fdr[[i]] + 
        scale_x_sqrt(breaks = c(0.00, 0.01, 0.05, 0.1, 0.2, 0.5, 0.75, 1), 
                     limits = c(0, 1))
    }
  }
  
  # 显示图例
  print(ggpubr::as_ggplot(legend))
  
  # 组合图形
  library(egg)
  
  cat("\n组合图形...\n")
  
  AA = tryCatch({
    egg::ggarrange(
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
  }, error = function(e) {
    cat("组合图形时出错:", e$message, "\n")
    cat("尝试不带图例的版本...\n")
    egg::ggarrange(
      plots = list(
        gg_fdr[[1]] + xlab("") + labs(title = "DE") + 
          theme(legend.position = "bottom", 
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
      ncol = 2, nrow = 3
    )
  })
  
  # 保存图形
  cat("\n保存图形...\n")
  
  tryCatch({
    ggsave(
      filename = paste0("FDR-by-type-", pairing, "-noperm.pdf"),
      plot = AA,
      device = "pdf",
      path = plot1_result_dir,
      width = 15,
      height = 30,
      units = "in",
      dpi = 300,
      limitsize = TRUE
    )
    cat("\n图形已保存到 ", file.path(plot1_result_dir, paste0("FDR-by-type-", pairing, "-noperm.pdf")), "\n", sep = "")
  }, error = function(e) {
    cat("保存PDF时出错:", e$message, "\n")
    cat("尝试保存为PNG...\n")
    ggsave(
      filename = paste0("FDR-by-type-", pairing, "-noperm.png"),
      plot = AA,
      device = "png",
      path = plot1_result_dir,
      width = 15,
      height = 30,
      units = "in",
      dpi = 150
    )
    cat("\n图形已保存为PNG格式 (",
        file.path(plot1_result_dir, paste0("FDR-by-type-", pairing, "-noperm.png")),
        ")\n", sep = "")
  })
  
} else {
  cat("错误：无法生成图形，请检查数据\n")
}

cat("\n分析完成\n")
