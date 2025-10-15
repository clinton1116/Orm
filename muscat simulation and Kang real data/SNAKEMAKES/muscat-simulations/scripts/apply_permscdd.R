.libPaths('/home1/linkun/R/x86_64-pc-linux-gnu-library/4.4')
suppressMessages({
    library(dplyr)
    library(scater)
    library(scDD)
    library(sctransform)
    library(SingleCellExperiment)
})

apply_permscdd <- function(sce, pars, ds_only = TRUE) {
    t <- system.time({
        if (ds_only) {
            # 检查 assay 是否存在
            if (pars$assay == "basics" && !"basics" %in% assayNames(sce)) {
                # 如果 basics 不存在，创建它或用替代方案
                normcounts(sce) <- 2^logcounts(sce) - 1  # 使用 logcounts 代替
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
            # 如果不是 ds_only，需要计算 normalization
            normcounts(sce) <- switch(pars$assay, 
                logcounts = normcounts(logNormCounts(computeLibraryFactors(sce), log = FALSE)),
                vstresiduals = exp(vst(counts(sce), show_progress = FALSE)$y))
        }
        
        # 只在200细胞条件下运行
        cond = ncol(sce) == 18 * 200
        if(cond){
            res <- tryCatch(run_permscdd(sce), error = function(e) {
                # 返回错误信息作为数据框，而不是错误对象
                print(paste("Error in permscdd:", e$message))
                NULL
            })
        } else {
            genes = rownames(sce)
            n_genes = length(genes)
            clust = levels(sce$cluster_id)
            n_clust = length(clust)
            N = n_genes * n_clust
            res = data.frame(gene = rep(genes, n_clust),
                           cluster_id = rep(clust, each = n_genes),
                           p_val = rep(NA, N), 
                           p_adj.loc = rep(NA, N), 
                           p_adj.glb = rep(NA, N))
        }
    })[[3]]
    list(rt = t, tbl = res)
}

run_permscdd <- function(sce) {
    kids <- levels(sce$cluster_id)
    cells_by_k <- split(colnames(sce), sce$cluster_id)
    
    # 转换稀疏矩阵为普通矩阵
    if (is(normcounts(sce), "dgCMatrix"))
        normcounts(sce) <- as.matrix(normcounts(sce))
    
    suppressMessages(
        res <- lapply(kids, function(k) {
            # 运行scDD
            scdd_obj <- scDD(sce[, cells_by_k[[k]]], 
                           permutations = 100,
                           min.nonzero = 1,
                           condition = "group_id",
                           categorize = TRUE,  # 保持TRUE
                           testZeroes = FALSE,
                           param = BiocParallel::MulticoreParam(workers = 3))
            
            # 提取results
            scdd_res <- results(scdd_obj)
            
            # 返回数据框格式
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