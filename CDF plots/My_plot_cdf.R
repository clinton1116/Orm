MY_plot_cdf = function (x, name_assays_expression = "logcounts", name_cluster = "cluster_id", 
                        name_sample = "sample_id", name_group = "group_id", cluster, 
                        gene, group_level = FALSE, pad = TRUE, size = 0.75) 
{
  stopifnot((is(x, "SummarizedExperiment") | is(x, "SingleCellExperiment")), 
            is.character(name_assays_expression), length(name_assays_expression) == 
              1L, is.character(name_cluster), length(name_cluster) == 
              1L, is.character(name_sample), length(name_sample) == 
              1L, is.character(name_group), length(name_group) == 
              1L, is.character(cluster), length(cluster) == 1L, 
            is.character(gene), length(gene) == 1L, is.logical(group_level), 
            length(group_level) == 1L)
  sel = which(names(assays(x)) == name_assays_expression)
  if (length(sel) == 0) {
    message("'name_assays_expression' not found in names(assays(x))")
    return(NULL)
  }
  if (length(sel) > 1) {
    message("'name_assays_expression' found multiple times in names(assays(x))")
    return(NULL)
  }
  counts = assays(x)[[sel]]
  sel = which(names(colData(x)) == name_cluster)
  if (length(sel) == 0) {
    message("'name_cluster' not found in names(colData(x))")
    return(NULL)
  }
  if (length(sel) > 1) {
    message("'name_cluster' found multiple times in names(colData(x))")
    return(NULL)
  }
  cluster_ids = colData(x)[[sel]]
  if (!group_level) {
    sel = which(names(colData(x)) == name_sample)
    if (length(sel) == 0) {
      message("'name_sample' not found in names(colData(x))")
      return(NULL)
    }
    if (length(sel) > 1) {
      message("'name_sample' found multiple times in names(colData(x))")
      return(NULL)
    }
    sample_ids = factor(colData(x)[[sel]])
  }
  sel = which(names(colData(x)) == name_group)
  if (length(sel) == 0) {
    message("'name_group' not found in names(colData(x))")
    return(NULL)
  }
  if (length(sel) > 1) {
    message("'name_group' found multiple times in names(colData(x))")
    return(NULL)
  }
  group_ids = factor(colData(x)[[sel]])
  sel_gene = rownames(x) == gene
  sel_gene[is.na(sel_gene)] = FALSE
  if (all(!sel_gene)) {
    message("'gene' not found in `rownames(x)`")
    return(NULL)
  }
  sel_cluster = cluster_ids == cluster
  sel_cluster[is.na(sel_cluster)] = FALSE
  if (all(!sel_cluster)) {
    message("'cluster' not found in `colData(x)[[name_cluster]]`")
    return(NULL)
  }
  
  DF = data.frame(x = counts[sel_gene, sel_cluster], 
                  group = group_ids[sel_cluster])

  # 使用经验分布函数绘制 CDF，避免额外平滑假设
  ggplot(DF, aes(x = x, colour = group)) +
    stat_ecdf(size = size) +
    geom_hline(yintercept = c(0, 0.5, 1),
               linetype = c("dashed", "dotted", "dashed"),
               colour = c("grey60", "grey75", "grey60"),
               linewidth = 0.4) +
    scale_color_manual(values = c("#1b9e77", "#d95f02")) +
    theme_minimal(base_size = 10) +
    theme(
      panel.grid.minor = element_blank(),
      legend.position = "top",
      legend.title = element_text(face = "bold", size = 9),
      plot.title = element_text(face = "bold", hjust = 0.5)
    ) +
    labs(title = paste(cluster, "-", gene),
         x = name_assays_expression,
         y = "Empirical CDF")
}
