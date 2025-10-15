library(tidyverse)
library(pROC)
library(gridExtra)

# 设置输出路径
output_pdf <- "/project2/kellystr_1320/Kun/distinct_manuscript-main/muscat simulation and Kang real data/plots muscat simulation/plot_result/ROC_curves_all_methods1.pdf"

# 读取方法ID映射
meth_info <- read.csv("/project2/kellystr_1320/Kun/distinct_manuscript-main/muscat simulation and Kang real data/SNAKEMAKES/muscat-simulations/meta/meth_ids.csv", stringsAsFactors = FALSE)
# 排除permscdd方法
meth_info <- meth_info %>% filter(type != "permscdd")

# 定义差异类型
diff_types <- c("db", "de", "dm", "dp", "dv")

# 存储所有子图
plot_list <- list()

# 对每种差异类型生成ROC曲线
for (diff_type in diff_types) {
  
  auc_data <- data.frame()
  
  # 遍历所有方法（每个方法ID对应一种特定的归一化）
  for (i in 1:nrow(meth_info)) {
    method_id <- meth_info$id[i]
    method_name <- method_id
    
    # 读取5次循环的数据
    for (rep in 1:5) {
      file_path <- sprintf("/project2/kellystr_1320/Kun/distinct_manuscript-main/muscat simulation and Kang real data/SNAKEMAKES/muscat-simulations/results/kang,%s200,%d,%s,1,gx,cx,kx,sx.rds", 
                           diff_type, rep, method_id)
      
      if (file.exists(file_path)) {
        data <- readRDS(file_path)
        tbl <- data$tbl
        
        # 提取p_adj.loc和is_de
        if ("p_adj.loc" %in% names(tbl) && "is_de" %in% names(tbl)) {
          # 去除NA值
          valid_idx <- !is.na(tbl$p_adj.loc) & !is.na(tbl$is_de)
          
          if (sum(valid_idx) > 0) {
            # 计算ROC和AUC
            roc_obj <- roc(tbl$is_de[valid_idx], 
                           1 - tbl$p_adj.loc[valid_idx], 
                           quiet = TRUE)
            auc_val <- auc(roc_obj)
            
            # 存储AUC值和ROC曲线数据
            auc_data <- rbind(auc_data, data.frame(
              method = method_name,
              rep = rep,
              auc = as.numeric(auc_val),
              sensitivity = I(list(roc_obj$sensitivities)),
              specificity = I(list(roc_obj$specificities))
            ))
          }
        }
      }
    }
  }
  
  # 筛选每个基础方法中AUC最高的归一化
  if (nrow(auc_data) > 0) {
    # 调试：打印所有读取到的方法
    cat(sprintf("\n=== %s - Total methods found: %d ===\n", diff_type, length(unique(auc_data$method))))
    
    # 1. 计算每个method的平均AUC
    method_auc_summary <- auc_data %>%
      group_by(method) %>%
      summarise(mean_auc = mean(auc), .groups = 'drop')
    
    # 2. 提取基础方法名
    method_auc_summary <- method_auc_summary %>%
      mutate(
        base_method = sapply(strsplit(method, "\\."), function(parts) {
          if (length(parts) >= 3) {
            # 有3个或以上部分：提取前两段
            # edgeR.mean.basics -> edgeR.mean
            paste(parts[1:2], collapse = ".")
          } else if (length(parts) == 2) {
            # 有2个部分：提取第一段
            # distinct.cpm3 -> distinct
            parts[1]
          } else {
            # 没有"."：保持原样
            # MM-nbinom -> MM-nbinom
            parts[1]
          }
        })
      )
    
    # 3. 每个base_method只保留AUC最高的
    method_auc_summary <- method_auc_summary %>%
      group_by(base_method) %>%
      slice_max(mean_auc, n = 1, with_ties = FALSE) %>%
      ungroup()
    
    # 调试：打印筛选后的方法
    cat(sprintf("Selected methods: %d\n", nrow(method_auc_summary)))
    print(method_auc_summary %>% select(base_method, method, mean_auc) %>% arrange(base_method))
    
    # 4. 筛选出要画图的method
    selected_methods <- method_auc_summary$method
    auc_data_filtered <- auc_data %>% filter(method %in% selected_methods)
    
    # 计算每个方法的平均ROC曲线
    plot_data <- data.frame()
    
    for (method in unique(auc_data_filtered$method)) {
      method_data <- auc_data_filtered %>% filter(method == !!method)
      mean_auc <- mean(method_data$auc)
      
      # 对所有重复的TPR进行平均（在相同的FPR点上）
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
    
    # 添加AUC到图例标签
    plot_data <- plot_data %>%
      mutate(method_label = sprintf("%s (AUC=%.3f)", method, auc))
    
    # 绘制ROC曲线
    p <- ggplot(plot_data, aes(x = fpr, y = tpr, color = method_label)) +
      geom_line(linewidth = 0.7) +
      geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray50") +
      labs(title = paste0("ROC Curves - ", toupper(diff_type), "200"),
           x = "False Positive Rate",
           y = "True Positive Rate",
           color = "Method") +
      theme_bw() +
      theme(legend.position = "right",
            legend.text = element_text(size = 6),
            legend.title = element_text(size = 8),
            legend.key.size = unit(0.4, "cm"),
            plot.title = element_text(hjust = 0.5, face = "bold", size = 12)) +
      guides(color = guide_legend(ncol = 1))
    
    plot_list[[diff_type]] <- p
  }
}

# 保存所有子图到一个PDF
pdf(output_pdf, width = 24, height = 15)
grid.arrange(grobs = plot_list, ncol = 3, nrow = 2)
dev.off()

cat("\nROC curves saved to:", output_pdf, "\n")