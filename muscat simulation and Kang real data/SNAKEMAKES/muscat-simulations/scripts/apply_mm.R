suppressMessages({
  library(muscat)
  library(SingleCellExperiment)
})

apply_mm <- function(sce, pars, ds_only = TRUE) {
  pars <- pars[names(pars) != "id"]
  # 删除所有n_threads相关代码
  
  t <- system.time({
    pars[sapply(pars, `==`, "")] <- NULL
    
    # add patient id as covariate:
    sce$patient_id = as.numeric(factor(substring(sce$sample_id, 1, 7)))
    pars$covs = "patient_id"
    # 不再设置n_threads
    
    res <- tryCatch(
      do.call(mmDS, c(list(sce, verbose = FALSE), pars)),
      error = function(e) e)
    if (!inherits(res, "error"))
      res <- dplyr::bind_rows(res)
  })[[3]]
  list(rt = t, tbl = res)
}