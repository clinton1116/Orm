rm(list = ls())

library(ggplot2)
library(dplyr)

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
pairing = "paired" 
local = 1 # locally, globally adjusted p-values, 3 overall with filtered
min_sim_mean = 0.2
n_cells = 200
n_rep = 5

get_average_expression <- function(tbl) {
  if (is.null(tbl)) {
    return(numeric(0))
  }
  if (all(c("sim_mean.A", "sim_mean.B") %in% names(tbl))) {
    return((tbl$sim_mean.A + tbl$sim_mean.B) / 2)
  }
  if (all(c("A", "B") %in% names(tbl))) {
    return((tbl$A + tbl$B) / 2)
  }
  if (all(c("mean.A", "mean.B") %in% names(tbl))) {
    return((tbl$mean.A + tbl$mean.B) / 2)
  }
  n_rows <- if (!is.null(nrow(tbl))) nrow(tbl) else length(tbl)
  if (is.null(n_rows) || n_rows == 0) {
    return(numeric(0))
  }
  rep(min_sim_mean + 1, n_rows)
}

# NEW RESULTS:
res_names = list.files(results_dir, full.names = TRUE, pattern = "\\.rds$")
file.exists(res_names)

source(file.path(script_dir, "all_methods.R"))
methods = all_methods

# all_methods = sort(all_methods)
match = match( methods,  all_methods )

colours = c(all_colours[match])

gg_roc = gg_fdr = list()

# filter results for n_cells:
res_names = res_names[ grep(n_cells, res_names) ]

types = paste0("nill",n_cells, ",", 1:n_rep)

res = list()
for(i in seq_along(types)){
  
  sel_type = grep(types[i], res_names)
  
  RES = list()
  for(j in seq_along(methods)){
    sel_method = grep(methods[j], res_names[sel_type])
    if(length(sel_method) == 0){
      # is method not found:
      RES[[j]] = NULL
    }else{
      r_obj <- readRDS(res_names[sel_type][sel_method])
      tbl_raw <- r_obj$tbl
      tbl <- tbl_raw
      if (is.list(tbl_raw)) {
        candidate <- NULL
        if ("tbl" %in% names(tbl_raw)) {
          candidate <- tbl_raw[["tbl"]]
          if (is.list(candidate) && identical(candidate, tbl_raw) && length(tbl_raw) >= 2) {
            candidate <- tbl_raw[[which(names(tbl_raw) == "tbl")[1]]]
            if (is.list(candidate) && identical(candidate, tbl_raw) && length(tbl_raw) >= 2) {
              candidate <- tbl_raw[[2]]
            }
          }
        }
        if (is.null(candidate) || (is.list(candidate) && identical(candidate, tbl_raw))) {
          idx_df <- which(vapply(tbl_raw, inherits, logical(1), what = "data.frame"))
          if (length(idx_df) > 0) {
            candidate <- tbl_raw[[idx_df[1]]]
          }
        }
        if (inherits(candidate, "data.frame")) {
          tbl <- candidate
        }
      }
      if (!inherits(tbl, "data.frame")) {
        RES[[j]] = NULL
        next
      }
      expr_mean <- get_average_expression(tbl)
      sel_genes <- expr_mean > min_sim_mean
      sel_genes[is.na(sel_genes)] <- FALSE
      if (!any(sel_genes)) {
        RES[[j]] = NULL
      } else {
        x <- tbl[sel_genes, , drop = FALSE]
        RES[[j]] = data.frame( p_val = x$p_val, 
                               p_adj.loc = x$p_adj.loc,
                               p_adj.glb = x$p_adj.glb,
                               method = methods_names[j],
                               pairing = pairing,
                               replicate = i)
      }
    }
  }
  
  res[[i]] = do.call(rbind, RES)
}
RES = do.call(rbind, res)
head(RES); tail(RES)

readr::write_csv(
  RES %>% dplyr::select(method, replicate, p_val, p_adj.loc, p_adj.glb),
  file.path(output_csv_dir, "Null_pvalues_long.csv")
)

dens_out <- RES %>%
  dplyr::group_by(method, replicate) %>%
  dplyr::group_modify(~{
    vals <- .x$p_val
    vals <- vals[!is.na(vals)]
    if (length(vals) < 2) {
      return(tibble::tibble(x = numeric(0), density = numeric(0)))
    }
    dens <- density(vals, from = 0, to = 1, n = 512, adjust = 0.5)
    tibble::tibble(x = dens$x, density = dens$y)
  }) %>%
  dplyr::ungroup()

readr::write_csv(
  dens_out,
  file.path(output_csv_dir, "Null_density_points.csv")
)

.prettify <- function(theme = NULL, ...) {
  if (is.null(theme)) theme <- "classic"
  base <- paste0("theme_", theme)
  base <- getFromNamespace(base, "ggplot2")
  base(base_size = 8) + theme(
    aspect.ratio = 1,
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(linewidth = 0.2, color = "lightgrey"),
    plot.title = element_text(face = "bold", hjust = 0),
    axis.text = element_text(color = "black"),
    legend.key.size = unit(2, "mm"),
    strip.background = element_rect(fill = NA),
    plot.margin = unit(rep(1, 4), "mm"),
    panel.spacing = unit(0, "mm"),
    legend.margin = margin(0,0,1,0,"mm"),
    ...)}

RES$replicate = factor(RES$replicate)

plot_data_df <- RES %>% dplyr::filter(!is.na(p_val))

p <- ggplot(data = plot_data_df, aes(x = p_val, y = after_stat(ndensity), 
                            col = method, fill = method, lty = replicate)) +
  facet_wrap(~ method, ncol = 4) + 
  geom_density(adjust = 0.5, linewidth = 0.3, alpha = 0.15) + 
  guides(
    colour = "none",
    fill = "none",
    lty = guide_legend(ncol = 1, title = "replicate",
                       override.aes = list(color = "black", fill = NA))
  ) +
  scale_x_continuous("p-value", breaks = seq(0, 1, 0.2), expand = c(0, 0.05)) +
  scale_y_continuous("density", breaks = c(0, 1), expand = c(0, 0.1)) +
  .prettify("bw") + 
  theme(aspect.ratio = 0.5,
        #legend.box.just = "left",
        panel.grid = element_blank(),
        panel.spacing = unit(1, "mm"),
        panel.border = element_rect(color = "grey"),
                                      strip.text = element_text(size = 3),
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = rel(1.5)),
        axis.text.y=element_text(size=rel(1.5)),
        axis.title.y = element_text(size=rel(1.5)),
        axis.title.x = element_text(size=rel(1.5)),
        axis.title.x.top = element_text(size=rel(1.5)),
        legend.title=element_text(size=rel(1.5)),
        legend.text=element_text(size=rel(1.5)),
        legend.key.width=unit(0.4, "cm"),
        legend.position = c(1.10, 0.5),
        legend.justification = c("left", "center"),
                                      strip.text.x = element_text(size = rel(1.2)),
        legend.margin=margin(),
        plot.margin = margin(t = 2, r = 18, b = 2, l = 2, unit = "mm")) +
  coord_cartesian(clip = "off") +
  scale_colour_manual(values = colours) +
  scale_fill_manual(values = colours)
p

ggsave(filename = paste0("Muscat-null.pdf"),
       plot = last_plot(),
       device = "pdf",
       path = plot_result_dir,
       width = 7.0,
       height = 7.0,
       units = "in",
       dpi = 300,
       limitsize = TRUE)
