.libPaths('/home1/linkun/R/x86_64-pc-linux-gnu-library/4.4')

suppressMessages({
  library(muscat)
  library(SingleCellExperiment)
  library(distinct)
})

apply_distinct <- function(sce, pars, ds_only = TRUE) {
  t <- system.time({
    a <- pars$assay # assay (counts, cpm, logcounts or vstresiduals)
    cores = as.numeric(pars$cores)

    if (!ds_only) 
      assay(sce, a) <- switch(a, 
                              counts = counts(sce),
                              cpm = calculateCPM(counts(sce)),
                              logcounts = normalizeCounts(computeLibraryFactors(sce)),
                              vstresiduals = vst(counts(sce), show_progress = FALSE)$y,
                             basics = {
                                # 添加 basics 规范化的计算
                                library(BASiCS)
                                # 这里需要根据BASiCS的实际用法添加代码
                                # 或者如果basics已经在数据中，直接使用：
                                assay(sce, "basics")
                              })
        # 如果assay不存在，尝试从已有的assay中获取
    if (ds_only && !a %in% assayNames(sce)) {
      if (a == "basics") {
        # 如果basics不存在，使用logcounts作为替代
        warning("basics assay not found, using logcounts instead")
        a <- "logcounts"
      }
    }
    # create the design of the study:
    samples = metadata(sce)$experiment_info$sample_id
    patient_id = sapply(metadata(sce)$experiment_info$sample_id,
                       function(x){ strsplit(x, ".", fixed = TRUE)[[1]][[1]]})
    group = metadata(sce)$experiment_info$group_id
    design = model.matrix(~group + patient_id)
    rownames(design) = samples

    # 添加更健壮的错误处理和后备方案
    res <- tryCatch({
      distinct_test(sce, 
                    name_assays_expression = a,
                    n_cores = cores,
                    design = design,
                    column_to_test = 2,
                    min_non_zero_cells = 1)
    }, error = function(e) {
      # 如果并行失败，尝试单核运行
      message("Parallel execution failed, trying with single core...")
      tryCatch({
        distinct_test(sce, 
                      name_assays_expression = a,
                      n_cores = 1,  # 使用单核
                      design = design,
                      column_to_test = 2,
                      min_non_zero_cells = 1)
      }, error = function(e2) e2)
    })
    
    if (!inherits(res, "error")) {
      res$gene = as.character(res$gene)
      res$cluster_id = as.character(res$cluster_id)
    }
  })[[3]]
  list(rt = t, tbl = res)
}
