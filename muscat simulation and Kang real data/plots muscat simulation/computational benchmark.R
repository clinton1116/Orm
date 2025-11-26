library(ggplot2)
library(readr)
library(stringr)
library(scales)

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
plot_result_dir <- file.path(script_dir, "plot_result")
if (!dir.exists(plot_result_dir)) dir.create(plot_result_dir, recursive = TRUE)
output_csv_dir <- file.path(plot_result_dir, "data")
if (!dir.exists(output_csv_dir)) dir.create(output_csv_dir, recursive = TRUE)

# 加载方法配置
source(file.path(script_dir, "all_methods.R"))

# 关键修改：去掉前面的逗号
methods <- gsub("^,", "", all_methods_plot)
methods_names <- methods_names_plot
all_colours_use <- all_colours_plot

# distinct改成distinct3
distinct_idx <- grep("^distinct\\.", methods)
if (length(distinct_idx) > 0) {
  methods[distinct_idx] <- paste0(methods[distinct_idx], "3")
}

cat("First 5 methods:\n")
print(methods[1:5])

# 列出所有结果文件
res_names <- list.files(results_dir, full.names = TRUE)
n_cells <- 200
res_names <- res_names[grep(n_cells, res_names)]

cat("\nFound", length(res_names), "files with 200 cells\n")

# 定义类型
n_rep <- 5
type_names <- c("de", "dp", "dm", "db", "dv")

# 初始化时间矩阵与重复计数
TIMES <- matrix(NA_real_, nrow = length(methods), ncol = length(type_names))
REP_COUNTS <- matrix(0L, nrow = length(methods), ncol = length(type_names))
rownames(TIMES) <- methods_names
colnames(TIMES) <- type_names

# 读取时间
for (i in seq_along(type_names)) {
  type <- type_names[i]
  cat("\nProcessing type:", type, "\n")
  
  for (j in seq_along(methods)) {
    method <- methods[j]
    
    pattern <- paste0(type, n_cells, ",\\d+,", method, ",")
    sel_files <- grep(pattern, res_names, value = TRUE)
    
    if (length(sel_files) == 0) {
      TIMES[j, i] <- NA_real_
      REP_COUNTS[j, i] <- 0L
      next
    }
    
    times <- c()
    for (f in sel_files) {
      tryCatch({
        data <- readRDS(f)
        rt_sum <- sum(as.numeric(data$rt), na.rm = TRUE)
        times <- c(times, rt_sum)
      }, error = function(e) {
        cat(sprintf("    Failed to read: %s\n", basename(f)))
      })
    }
    
    if (length(times) > 0) {
      TIMES[j, i] <- mean(times)
      REP_COUNTS[j, i] <- length(times)
      cat(sprintf("  %-30s: %d reps, avg %.1f sec\n", 
                  methods_names[j], length(times), TIMES[j, i]))
    } else {
      TIMES[j, i] <- NA_real_
      REP_COUNTS[j, i] <- 0L
    }
  }
}

# 转换为分钟
TIMES_minutes <- TIMES / 60

# 计算平均时间并汇总
runtime_summary <- data.frame(
  method = methods_names,
  TIMES_minutes,
  average = rowMeans(TIMES_minutes, na.rm = TRUE),
  check.names = FALSE
)

runtime_summary <- runtime_summary[order(runtime_summary$average, decreasing = TRUE), ]
rownames(runtime_summary) <- runtime_summary$method

cat("\n=== Runtime Statistics (minutes) ===\n")
numeric_cols <- setdiff(names(runtime_summary), "method")
runtime_print <- runtime_summary
runtime_print[numeric_cols] <- lapply(runtime_print[numeric_cols], function(x) round(x, 2))
print(runtime_print)

runtime_ranked <- runtime_summary[!is.na(runtime_summary$average), ]
slowest_entry <- runtime_ranked[1, c("method", "average")]
fastest_entry <- runtime_ranked[nrow(runtime_ranked), c("method", "average")]
runtime_caption <- stringr::str_wrap(
  sprintf(
    "Mean runtime over five muscat replicates per pattern (see Runtime_summary_minutes.csv). Fastest: %s (%.2f min); Slowest: %s (%.1f min).",
    fastest_entry$method, fastest_entry$average,
    slowest_entry$method, slowest_entry$average
  ),
  width = 90
)

# 准备画图
gg_data <- runtime_summary[!is.na(runtime_summary$average), c("method", "average")]
colnames(gg_data) <- c("method", "minutes")
gg_data$method <- factor(gg_data$method, levels = gg_data$method)

match_idx <- match(gg_data$method, methods_names)
gg_data$cols <- all_colours_use[match_idx]

p <- ggplot(gg_data, aes(x = method, y = minutes, fill = method)) +
  geom_bar(stat = "identity") +
  theme_bw() + 
  xlab("") +
  ylab("Average Runtime (minutes)") +
  scale_y_log10(breaks = breaks_log(n = 10), labels = label_number(accuracy = 0.01)) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    axis.text.y = element_text(size = 11),
    axis.title = element_text(size = 13, face = "bold"),
    panel.grid.minor = element_blank(), 
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(linewidth = 0.2, color = "grey", linetype = 2),
    legend.position = "none",
    plot.caption = element_text(size = 9, hjust = 0.5, margin = margin(t = 8)),
    plot.caption.position = "plot",
    plot.margin = margin(t = 8, r = 16, b = 40, l = 16)
  ) +
  scale_fill_manual(values = gg_data$cols) +
  labs(caption = runtime_caption)

print(p)

ggsave(
  filename = "Mean-time-minutes.pdf",
  plot = p,
  device = "pdf",
  path = plot_result_dir,
  width = 10,
  height = 6.5,
  units = "in",
  dpi = 300
)

# 导出CSV数据
readr::write_csv(runtime_summary, file.path(output_csv_dir, "Runtime_summary_minutes.csv"))

runtime_long <- data.frame(
  method = rep(rownames(TIMES_minutes), each = length(type_names)),
  pattern = rep(type_names, times = nrow(TIMES_minutes)),
  avg_minutes = as.vector(TIMES_minutes),
  replicate_count = as.vector(REP_COUNTS)
)
readr::write_csv(runtime_long, file.path(output_csv_dir, "Runtime_by_pattern_minutes.csv"))

cat("\nPlot saved!\n")
