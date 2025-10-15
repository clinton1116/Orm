setwd("/project2/kellystr_1320/Kun/distinct_manuscript-main/muscat simulation and Kang real data/SNAKEMAKES/muscat-simulations")

library(ggplot2)

# 加载方法配置
source("/project2/kellystr_1320/Kun/distinct_manuscript-main/muscat simulation and Kang real data/plots muscat simulation/all_methods.R")

# 关键修改：去掉前面的逗号
methods = gsub("^,", "", all_methods_plot)
methods_names = methods_names_plot
all_colours_use = all_colours_plot

# distinct改成distinct3
methods[1:5] = paste0(methods[1:5], "3")

cat("First 5 methods:\n")
print(methods[1:5])

# 列出所有结果文件
res_names = list.files("results", full.names = TRUE)
n_cells = 200
res_names = res_names[grep(n_cells, res_names)]

cat("\nFound", length(res_names), "files with 200 cells\n")

# 定义类型
n_rep = 5
type_names = c("de", "dp", "dm", "db", "dv")

# 初始化时间矩阵
TIMES = matrix(0, nrow = length(methods), ncol = length(type_names))
rownames(TIMES) = methods_names
colnames(TIMES) = type_names

# 读取时间
for(i in seq_along(type_names)){
  type = type_names[i]
  cat("\nProcessing type:", type, "\n")
  
  for(j in seq_along(methods)){
    method = methods[j]
    
    # 精确匹配：类型+方法名
    pattern = paste0(type, n_cells, ",\\d+,", method, ",")
    sel_files = grep(pattern, res_names, value = TRUE)
    
    if(length(sel_files) == 0){
      TIMES[j, i] = NA
      next
    }
    
    # 读取所有重复的时间
    times = c()
    for(f in sel_files){
      tryCatch({
        data = readRDS(f)
        rt_sum = sum(as.numeric(data$rt), na.rm = TRUE)
        times = c(times, rt_sum)
      }, error = function(e){
        cat(sprintf("    Failed to read: %s\n", basename(f)))
      })
    }
    
    # 计算平均时间
    if(length(times) > 0){
      TIMES[j, i] = mean(times)
      cat(sprintf("  %-30s: %d reps, avg %.1f sec\n", 
                  methods_names[j], length(times), TIMES[j, i]))
    } else {
      TIMES[j, i] = NA
    }
  }
}

# 转换为分钟
TIMES_minutes = TIMES / 60

# 计算平均时间
TIMES_avg = data.frame(
  TIMES_minutes,
  average = rowMeans(TIMES_minutes, na.rm = TRUE)
)

# 排序
TIMES_avg = TIMES_avg[order(TIMES_avg$average, decreasing = TRUE), ]

cat("\n=== Runtime Statistics (minutes) ===\n")
print(round(TIMES_avg, 2))

# 准备画图
gg_data = data.frame(
  method = rownames(TIMES_avg),
  minutes = TIMES_avg$average
)

gg_data = gg_data[!is.na(gg_data$minutes), ]  # 去掉NA
gg_data$method = factor(gg_data$method, levels = gg_data$method)

# 匹配颜色
match_idx = match(gg_data$method, methods_names)
gg_data$cols = all_colours_use[match_idx]

# 画图 - 所有标签用英文
p = ggplot(gg_data, aes(x = method, y = minutes, fill = method)) +
  geom_bar(stat = "identity") +
  theme_bw() + 
  xlab("") +
  ylab("Average Runtime (minutes)") +  # 英文
  scale_y_sqrt(breaks = c(0.5, 1, 2, 5, 10, 20, 50, 100, 200)) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    axis.text.y = element_text(size = 11),
    axis.title = element_text(size = 13, face = "bold"),
    panel.grid.minor = element_blank(), 
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(linewidth = 0.2, color = "grey", linetype = 2),
    aspect.ratio = 1,
    legend.position = "none"
  ) +
  scale_fill_manual(values = gg_data$cols)

print(p)

# 保存
ggsave(
  filename = "Mean-time-minutes.pdf",
  plot = p,
  device = "pdf",
  path = "/project2/kellystr_1320/Kun/distinct_manuscript-main/muscat simulation and Kang real data/plots muscat simulation/plot_result",
  width = 10,
  height = 10,
  units = "in",
  dpi = 300
)

cat("\nPlot saved!\n")