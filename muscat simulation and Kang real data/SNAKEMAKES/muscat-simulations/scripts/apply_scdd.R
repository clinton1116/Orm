.libPaths('/home1/linkun/R/x86_64-pc-linux-gnu-library/4.4')
suppressMessages({
    library(dplyr)
    library(scater)
    library(scDD)
    library(sctransform)
    library(SingleCellExperiment)
})

apply_scdd <- function(sce, pars, ds_only = TRUE) {
    t <- system.time({
        if (ds_only) {
            # 检查 assay 是否存在
            if (pars$assay == "basics" && !"basics" %in% assayNames(sce)) {
                # 如果 basics 不存在，使用 logcounts 代替
                normcounts(sce) <- 2^logcounts(sce) - 1
                warning("basics assay not found, using logcounts as fallback")
            } else {
                normcounts(sce) <- switch(pars$assay,
                    basics = assay(sce, "basics"),
                    linnorm = assay(sce, "linnorm"),
                    cpm = assay(sce, "cpm"),
                    logcounts = 2^logcounts(sce)-1,
                    vstresiduals = exp(assay(sce, "vstresiduals")))
            }
        } else {
            # 非 ds_only 模式，需要计算 normalization
            normcounts(sce) <- switch(pars$assay, 
                logcounts = normcounts(logNormCounts(computeLibraryFactors(sce), log = FALSE)),
                vstresiduals = exp(vst(counts(sce), show_progress = FALSE)$y))
        }
        
        # 运行 scDD
        res <- tryCatch(run_scdd(sce), error = function(e) {
            # 打印错误信息但返回错误对象以保持与原代码兼容
            print(paste("Error in scDD:", e$message))
            e
        })
    })[[3]]
    list(rt = t, tbl = res)
}

run_scdd <- function(sce) {
    kids <- levels(sce$cluster_id)
    cells_by_k <- split(colnames(sce), sce$cluster_id)
    
    # 转换稀疏矩阵为普通矩阵
    if (is(normcounts(sce), "dgCMatrix"))
        normcounts(sce) <- as.matrix(normcounts(sce))
    
    suppressMessages(
        res <- lapply(kids, function(k) {
            # 运行 scDD（不使用 categorize）
            scdd_obj <- scDD(sce[, cells_by_k[[k]]], 
                min.nonzero = 1, 
                condition = "group_id",
                categorize = FALSE,  # 注意：scdd 使用 FALSE，permscdd 使用 TRUE
                testZeroes = FALSE,
                param = BiocParallel::MulticoreParam(workers = 3))
            
            # 提取结果
            scdd_res <- results(scdd_obj)
            
            # 返回数据框
            data.frame(
                gene = rownames(sce), 
                cluster_id = k,
                p_val = scdd_res$nonzero.pvalue, 
                p_adj.loc = scdd_res$nonzero.pvalue.adj,
                row.names = NULL, 
                stringsAsFactors = FALSE)
        }) 
    )
    
    # 合并所有cluster的结果
    df <- bind_rows(res)
    # 计算全局调整的p值
    df$p_adj.glb <- p.adjust(df$p_val)
    return(df)
}