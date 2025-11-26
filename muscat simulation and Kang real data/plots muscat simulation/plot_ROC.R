library(tidyverse)
library(pROC)
library(gridExtra)
library(cowplot)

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
meta_dir <- file.path(snakemake_dir, "meta")
results_dir <- file.path(snakemake_dir, "results")
plot_result_dir <- file.path(script_dir, "plot_result")
if (!dir.exists(plot_result_dir)) dir.create(plot_result_dir, recursive = TRUE)

# 设置输出路径
output_pdf <- file.path(plot_result_dir, "ROC_curves_all_methods1.pdf")
output_csv_dir <- file.path(plot_result_dir, "data")
if (!dir.exists(output_csv_dir)) dir.create(output_csv_dir, recursive = TRUE)

# 读取方法ID映射
meth_info <- read.csv(file.path(meta_dir, "meth_ids.csv"), stringsAsFactors = FALSE)

# 定义差异类型（控制面板布局顺序）
diff_types <- c("de", "dp", "db", "dm", "dv")

# 存储所有子图
plot_list <- list()
legend_grob <- NULL

# 对每种差异类型生成ROC曲线
for (diff_type in diff_types) {
  
  auc_data <- data.frame()
  
  roc_rep_out <- data.frame()

  # 遍历所有方法（每个方法ID对应一种特定的归一化）
  for (i in 1:nrow(meth_info)) {
    method_id <- meth_info$id[i]
    method_name <- method_id
    
    # 读取5次循环的数据
    for (rep in 1:5) {
      file_path <- file.path(results_dir, sprintf("kang,%s200,%d,%s,1,gx,cx,kx,sx.rds", 
                           diff_type, rep, method_id))
      
      if (file.exists(file_path)) {
        data <- readRDS(file_path)
        tbl <- data$tbl
        
        # 提取p_adj.loc和is_de
        if ("p_adj.loc" %in% names(tbl) && "is_de" %in% names(tbl)) {
          # 去除NA值
          valid_idx <- !is.na(tbl$p_adj.loc) & !is.na(tbl$is_de)
          
          if (sum(valid_idx) > 0) {
            response_vec <- as.logical(tbl$is_de[valid_idx])
            if (length(unique(response_vec)) < 2) {
              next
            }
            response_factor <- factor(response_vec, levels = c(FALSE, TRUE))
            # 计算ROC和AUC
            roc_obj <- pROC::roc(response = response_factor, 
                                 predictor = 1 - tbl$p_adj.loc[valid_idx], 
                                 quiet = TRUE)
            auc_val <- pROC::auc(roc_obj)
            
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
    
    # 3. 按方法家族选择AUC最高的代表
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
    
    # 调试：打印筛选后的方法
    cat(sprintf("Selected methods: %d\n", nrow(method_auc_summary)))
    print(method_auc_summary %>% select(base_method, method, mean_auc) %>% arrange(base_method))
    
    # 4. 筛选出要画图的method
    selected_methods <- method_auc_summary$method
    method_labels_tbl <- method_auc_summary %>%
      mutate(
        family = family_from_method(method),
        method_label = sprintf("%s (%s)", family, method)
      ) %>%
      select(method, method_label)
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
        interp_tpr <- approx(fpr, tpr, xout = all_fpr, rule = 2)$y
        tpr_matrix[, j] <- interp_tpr
        roc_rep_out <- rbind(
          roc_rep_out,
          data.frame(
            diff_type = diff_type,
            method = method,
            rep = method_data$rep[j],
            fpr = all_fpr,
            tpr = interp_tpr
          )
        )
      }

      mean_tpr <- rowMeans(tpr_matrix, na.rm = TRUE)
      
      plot_data <- rbind(plot_data, data.frame(
        fpr = all_fpr,
        tpr = mean_tpr,
        method = method,
        auc = mean_auc
      ))
    }
    
    # 添加图例标签（去掉AUC）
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
    orm_idx <- grep("^ORM \\(", method_levels)
    if(length(orm_idx) > 0) colour_map[orm_idx] <- "#D73027"

    # Draw non-ORM methods first, then overlay ORM with a thicker solid line
    plot_data_orm <- dplyr::filter(plot_data, grepl("^ORM \\(", method_label))
    plot_data_other <- dplyr::filter(plot_data, !grepl("^ORM \\(", method_label))

    base_plot <- ggplot(plot_data_other, aes(x = fpr, y = tpr, color = method_label)) +
      geom_line(linewidth = 1.2, show.legend = TRUE) +
      # overlay ORM on top for better visibility and include it in legend
      geom_line(data = plot_data_orm, aes(x = fpr, y = tpr, color = method_label), linewidth = 1.6, show.legend = TRUE) +
      geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray50") +
      labs(title = paste0("ROC Curves - ", toupper(diff_type)),
           x = "False Positive Rate",
           y = "True Positive Rate",
           color = "Method") +
      theme_bw() +
      theme(
        legend.text = element_text(size = 12),
        legend.title = element_text(size = 14),
        legend.key.size = unit(0.8, "cm"),
        plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
        axis.text = element_text(size = 10),
        axis.title = element_text(size = 12)
      ) +
      scale_color_manual(values = colour_map) +
      guides(color = guide_legend(ncol = 1, override.aes = list(size = 2.2)))

    if (is.null(legend_grob)) {
      legend_grob <- cowplot::get_legend(
        base_plot + theme(legend.position = "right", legend.justification = "center")
      )
    }

    # 绘制ROC曲线
    p <- base_plot + theme(legend.position = "none")
    
    plot_list[[diff_type]] <- p

    if (nrow(auc_data) > 0) {
      readr::write_csv(
        auc_data %>%
          dplyr::transmute(diff_type = diff_type, method, rep, auc = round(auc, 6)),
        file.path(output_csv_dir, sprintf("ROC_auc_per_replicate_%s.csv", diff_type))
      )
      readr::write_csv(
        method_auc_summary %>%
          dplyr::transmute(diff_type = diff_type, base_method, selected_method = method, mean_auc = round(mean_auc, 6)),
        file.path(output_csv_dir, sprintf("ROC_selected_methods_%s.csv", diff_type))
      )
      readr::write_csv(
        plot_data %>%
          dplyr::transmute(diff_type = diff_type, method, fpr = round(fpr, 6), tpr = round(tpr, 6), auc = round(auc, 6)),
        file.path(output_csv_dir, sprintf("ROC_curve_mean_%s.csv", diff_type))
      )
      if (nrow(roc_rep_out) > 0) {
        readr::write_csv(
          roc_rep_out %>%
            dplyr::mutate(fpr = round(fpr, 6), tpr = round(tpr, 6)),
          file.path(output_csv_dir, sprintf("ROC_curve_per_replicate_%s.csv", diff_type))
        )
      }
    }
  }
}

# 按照 diff_types 顺序排列图
plot_list <- plot_list[diff_types]
if (length(plot_list) %% 2 == 1) {
  plot_list <- c(plot_list, list(ggplot() + theme_void()))
}
combined_plots <- cowplot::plot_grid(plotlist = plot_list, ncol = 2, align = "hv")
if (is.null(legend_grob)) {
  final_plot <- combined_plots
} else {
  final_plot <- cowplot::plot_grid(
    combined_plots,
    legend_grob,
    rel_widths = c(1, 0.28)
  )
}

ggsave(output_pdf, final_plot, width = 20, height = 18, units = "in")

cat("\nROC curves saved to:", output_pdf, "\n")
