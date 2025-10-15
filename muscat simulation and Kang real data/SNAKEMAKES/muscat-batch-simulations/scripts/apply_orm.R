suppressMessages({
    library(muscat)
    library(SingleCellExperiment)
    library(rms)
    library(dplyr)
    library(BiocParallel)
})

# ormPval函数保持不变
ormPval <- function(x){
    if (length(x$fail) && x$fail) {
        return(NA)
    }
    intercepts <- x$non.slopes < 10
    ns <- x$non.slopes
    cik <- attr(x$coef, 'intercepts')
    if(length(cik) && intercepts) {
        warning('intercepts=TRUE not implemented for fit.mult.impute objects')
        intercepts <- FALSE
    }
    vv <- diag(vcov(x, intercepts=if(intercepts) 'all' else 'none'))
    if(!intercepts) {
        nints <- if(!length(cik)) ns else {
            if(length(cik) == 1 && cik ==0) 0 else length(cik)
        }
        ints.to.delete <- if(ns == 0 || nints == 0) integer(0) else 1:nints
        vv <- c(rep(NA, nints), vv)
    }
    cof <- x$coef
    if(!intercepts) {
        j   <- - ints.to.delete
        cof <- cof[j]
        vv  <- vv[j]
    }
    obj <- list(coef=cof, se=sqrt(vv), aux=NULL, auxname='Penalty Scale')
    beta <- obj$coef
    se <- obj$se
    Z <- beta/se
    P <- 1 - pchisq(Z^2, 1)
    return(P)
}

apply_orm <- function(sce, pars, ds_only = TRUE) {
    t <- system.time({
        a <- pars$assay
        cores <- ifelse(is.null(pars$cores), 1, as.numeric(pars$cores))
        
        if (!a %in% assayNames(sce)) {
            stop(paste("Assay", a, "not found in SCE object"))
        }
        
        # 创建设计矩阵 - 加入batch
        samples <- metadata(sce)$experiment_info$sample_id
        patient_id <- sapply(samples, function(x){ 
            strsplit(x, ".", fixed = TRUE)[[1]][[1]]
        })
        group <- metadata(sce)$experiment_info$group_id
        batch <- factor(metadata(sce)$experiment_info$batch_id)  # 新增
        design <- model.matrix(~group + patient_id + batch)  # 加入batch
        rownames(design) <- samples
        
        # 运行ORM分析
        res <- run_orm_analysis(sce, a, cores, design)
    })[[3]]
    
    list(rt = t, tbl = res)
}

run_orm_analysis <- function(sce, assay_name, cores, design) {
    kids <- levels(sce$cluster_id)
    
    # 设置并行
    BPPARAM <- if(cores > 1) {
        MulticoreParam(workers = cores, progressbar = FALSE)
    } else {
        SerialParam()
    }
    
    # 对每个cluster运行
    res_list <- lapply(kids, function(k) {
        cells_k <- sce$cluster_id == k
        
        if(sum(cells_k) == 0) return(NULL)
        
        expr_data <- assay(sce, assay_name)[, cells_k, drop = FALSE]
        groups_k <- factor(sce$group_id[cells_k])
        batch_k <- factor(sce$batch_id[cells_k])  # 新增：提取batch信息
        
        if(length(levels(groups_k)) != 2) return(NULL)
        
        # 在这里设置datadist - 包含batch
        dd <<- datadist(data.frame(group = groups_k, batch = batch_k))
        options(datadist = 'dd')
        
        # 对每个基因运行ORM（并行）
        gene_results <- bplapply(rownames(expr_data), function(gene_name) {
            gene_expr <- as.numeric(expr_data[gene_name, ])
            
            # 检查过滤条件
            levels_g <- levels(groups_k)
            n_g1 <- sum(gene_expr[groups_k == levels_g[1]] != 0)
            n_g2 <- sum(gene_expr[groups_k == levels_g[2]] != 0)
            filtered <- (n_g1 < 1) | (n_g2 < 1)
            
            if(filtered) {
                return(data.frame(
                    gene = gene_name,
                    cluster_id = k,
                    p_val = NA,
                    p_adj.loc = NA,
                    p_adj.glb = NA,
                    stringsAsFactors = FALSE
                ))
            }
            
            # 运行ORM - 模型中加入batch
            p_val <- tryCatch({
                dat <- data.frame(expr = gene_expr, 
                                 group = groups_k, 
                                 batch = batch_k)  # 新增batch
                # 再次确保datadist在当前环境中
                dd <<- datadist(dat)
                options(datadist = 'dd')
                
                # 模型公式加入batch作为协变量
                fit <- orm(expr ~ group + batch, data = dat, x = TRUE, y = TRUE)
                p <- ormPval(fit)
                if(is.null(p) || length(p) == 0) NA else p[length(p)]
            }, error = function(e) NA)
            
            # 只返回基本信息
            data.frame(
                gene = gene_name,
                cluster_id = k,
                p_val = if(is.na(p_val)) NA else p_val,
                p_adj.loc = NA,
                p_adj.glb = NA,
                stringsAsFactors = FALSE
            )
        }, BPPARAM = BPPARAM)
        
        bind_rows(gene_results)
    })
    
    # 合并所有clusters
    df <- bind_rows(res_list[!sapply(res_list, is.null)])
    
    # 确保字符类型
    df$gene <- as.character(df$gene)
    df$cluster_id <- as.character(df$cluster_id)
    
    # 局部p值校正（按cluster）
    df <- df %>%
        group_by(cluster_id) %>%
        mutate(p_adj.loc = case_when(
            is.na(p_val) ~ NA_real_,
            TRUE ~ p.adjust(p_val, method = "BH")
        )) %>%
        ungroup()
    
    # 全局p值校正
    valid_idx <- !is.na(df$p_val)
    if(sum(valid_idx) > 0) {
        df$p_adj.glb <- NA_real_
        df$p_adj.glb[valid_idx] <- p.adjust(df$p_val[valid_idx], method = "BH")
    } else {
        df$p_adj.glb <- NA_real_
    }
    
    df
}