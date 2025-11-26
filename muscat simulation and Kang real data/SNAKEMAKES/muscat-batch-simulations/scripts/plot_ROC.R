library(tidyverse)
library(pROC)
library(gridExtra)

# 【本地路径】设置输出路径
output_pdf <- "/Users/linkun/Single-Cell_Projects/distinct_manuscript-main/muscat simulation and Kang real data/SNAKEMAKES/muscat-batch-simulations/plot_result/ROC_curves_all_methods_BATCH.pdf"

# 【本地路径】读取方法ID映射
meth_info <- read.csv("/Users/linkun/Single-Cell_Projects/distinct_manuscript-main/muscat simulation and Kang real data/SNAKEMAKES/muscat-batch-simulations/meta/meth_ids.csv", stringsAsFactors = FALSE)

# 创建输出目录
output_dir <- dirname(output_pdf)
if(!dir.exists(output_dir)){
  dir.create(output_dir, recursive = TRUE)
}

cat("总方法数:", nrow(meth_info), "\n")

# 【本地路径】结果文件夹
results_dir <- "/Users/linkun/Single-Cell_Projects/distinct_manuscript-main/muscat simulation and Kang real data/SNAKEMAKES/muscat-batch-simulations/results"

# 定义差异类型
diff_types <- c("db", "de", "dm", "dp", "dv")

# 存储所有子图
plot_list <- list()

# 对每种差异类型生成ROC曲线
for (diff_type in diff_types) {
  
  cat(sprintf("\n===== 处理差异类型: %s =====\n", diff_type))
  auc_data <- data.frame()
  
  # 遍历所有方法
  for (i in 1:nrow(meth_info)) {
    method_id <- meth_info$id[i]
    method_name <- method_id
    
    valid_reps <- 0
    
    # 读取5次循环的数据
    for (rep in 1:5) {
      file_path <- sprintf("%s/kang,%s200,%d,%s,1,gx,cx,kx,sx.rds", 
                           results_dir, diff_type, rep, method_id)
      
      if (file.exists(file_path)) {
        data <- tryCatch({
          readRDS(file_path)
        }, error = function(e) {
          return(NULL)
        })
        
        if(!is.null(data)){
          tbl <- data$tbl
          
          # 提取p_adj.loc和is_de
          if ("p_adj.loc" %in% names(tbl) && "is_de" %in% names(tbl)) {
            # 去除NA值
            valid_idx <- !is.na(tbl$p_adj.loc) & !is.na(tbl$is_de)
            
            if (sum(valid_idx) > 10) {
              # 计算ROC和AUC
              roc_obj <- tryCatch({
                roc(tbl$is_de[valid_idx], 
                    1 - tbl$p_adj.loc[valid_idx], 
                    quiet = TRUE)
              }, error = function(e) NULL)
              
              if(!is.null(roc_obj)){
                auc_val <- auc(roc_obj)
                
                auc_data <- rbind(auc_data, data.frame(
                  method = method_name,
                  rep = rep,
                  auc = as.numeric(auc_val),
                  sensitivity = I(list(roc_obj$sensitivities)),
                  specificity = I(list(roc_obj$specificities))
                ))
                
                valid_reps <- valid_reps + 1
              }
            }
          }
        }
      }
    }
    
    if(valid_reps > 0){
      cat(sprintf("  %s: %d个有效重复\n", method_id, valid_reps))
    }
  }
  
  # 筛选每个基础方法中AUC最高的归一化
  if (nrow(auc_data) > 0) {
    cat(sprintf("\n=== %s - 共找到方法数: %d ===\n", diff_type, length(unique(auc_data$method))))
    
    # 1. 计算每个method的平均AUC
    method_auc_summary <- auc_data %>%
      group_by(method) %>%
      summarise(mean_auc = mean(auc), .groups = 'drop')
    
    # 2. 提取基础方法名
    method_auc_summary <- method_auc_summary %>%
      mutate(
        base_method = sapply(strsplit(method, "\\."), function(parts) {
          if (length(parts) >= 3) {
            # edgeR.mean.basics -> edgeR.mean
            paste(parts[1:2], collapse = ".")
          } else if (length(parts) == 2) {
            # distinct.cpm1 -> distinct
            parts[1]
          } else {
            # MM-nbinom -> MM-nbinom
            parts[1]
          }
        })
      )
    
    family_from_method <- function(method_id) {
      method_lower <- tolower(method_id)
      case_when(
        grepl('^mm', method_lower) ~ 'Mixed model',
        grepl('^edger', method_lower) ~ 'edgeR',
        grepl('^limma', method_lower) ~ 'limma',
        grepl('^distinct', method_lower) ~ 'distinct',
        grepl('^permscdd', method_lower) ~ 'PERMscDD',
        grepl('^scdd', method_lower) ~ 'scDD',
        grepl('^orm', method_lower) ~ 'ORM',
        grepl('^seurat', method_lower) ~ 'Seurat',
        TRUE ~ method_id
      )
    }

    method_auc_summary <- method_auc_summary %>%
      mutate(family = family_from_method(method)) %>%
      group_by(family) %>%
      slice_max(mean_auc, n = 1, with_ties = FALSE) %>%
      ungroup()
    
    cat(sprintf("筛选后方法数: %d\n", nrow(method_auc_summary)))
    print(method_auc_summary %>% select(base_method, method, mean_auc) %>% arrange(base_method))
    
    # 4. 筛选出要画图的method
    selected_methods <- method_auc_summary$method
    method_labels_tbl <- method_auc_summary %>%
      mutate(
        family = family_from_method(method),
        method_label = sprintf("%s (%s, AUC=%.3f)", family, method, mean_auc)
      ) %>%
      select(method, method_label)
    auc_data_filtered <- auc_data %>% filter(method %in% selected_methods)
    
    # 计算每个方法的平均ROC曲线
    plot_data <- data.frame()
    
    for (method in unique(auc_data_filtered$method)) {
      method_data <- auc_data_filtered %>% filter(method == !!method)
      mean_auc <- mean(method_data$auc)
      
      # 对所有重复的TPR进行平均
      all_fpr <- seq(0, 1, length.out = 100)
      tpr_matrix <- matrix(NA, nrow = length(all_fpr), ncol = nrow(method_data))
      
      for (j in 1:nrow(method_data)) {
        fpr <- 1 - method_data$specificity[[j]]
        tpr <- method_data$sensitivity[[j]]
        tpr_matrix[, j] <- approx(fpr, tpr, xout = all_fpr, rule = 2)$y
      }
      
      mean_tpr <- rowMeans(tpr_matrix, na.rm = TRUE)
      
      plot_data <- rbind(plot_data, data.frame(
        fpr = all_fpr,
        tpr = mean_tpr,
        method = method,
        auc = mean_auc
      ))
    }
    
    plot_data <- plot_data %>%
      left_join(method_labels_tbl, by = "method") %>%
      mutate(method_label = factor(method_label, levels = method_labels_tbl$method_label))

    method_levels <- levels(plot_data$method_label)
    n_methods <- length(method_levels)
    colour_values <- if (n_methods <= 12) {
      RColorBrewer::brewer.pal(max(3, n_methods), "Set3")
    } else {
      colorRampPalette(RColorBrewer::brewer.pal(12, "Set3"))(n_methods)
    }
    colour_map <- setNames(colour_values, method_levels)
    shape_values <- setNames(rep(c(16, 17, 15, 18, 3, 7, 8, 0, 1, 2), length.out = n_methods), method_levels)
    linetype_values <- setNames(rep(c("solid", "dashed", "dotted", "dotdash", "longdash", "twodash"), length.out = n_methods), method_levels)

    p <- ggplot(plot_data, aes(x = fpr, y = tpr, color = method_label, linetype = method_label)) +
      geom_line(linewidth = 1) +
      geom_point(aes(shape = method_label), size = 2.4, stroke = 0.6) +
      geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray50") +
      labs(title = paste0("ROC - ", toupper(diff_type), "200 (Batch)"),
           x = "False Positive Rate",
           y = "True Positive Rate",
           color = "Method",
           shape = "Method",
           linetype = "Method") +
      theme_bw() +
      theme(legend.position = "right",
            legend.text = element_text(size = 12),
            legend.title = element_text(size = 13),
            legend.key.size = unit(0.8, "cm"),
            plot.title = element_text(hjust = 0.5, face = "bold", size = 14)) +
      scale_color_manual(values = colour_map) +
      scale_shape_manual(values = shape_values) +
      scale_linetype_manual(values = linetype_values) +
      guides(color = guide_legend(ncol = 1, override.aes = list(size = 1.2)))
    
    plot_list[[diff_type]] <- p
  } else {
    cat(sprintf("警告: %s 没有有效数据\n", diff_type))
  }
}

# 保存所有子图到一个PDF
if(length(plot_list) > 0){
  pdf(output_pdf, width = 24, height = 15)
  grid.arrange(grobs = plot_list, ncol = 3, nrow = 2)
  dev.off()
  
  cat("\n====================\n")
  cat("ROC curves saved to:", output_pdf, "\n")
  cat("====================\n")
} else {
  cat("\n错误：没有生成任何图形\n")
}
