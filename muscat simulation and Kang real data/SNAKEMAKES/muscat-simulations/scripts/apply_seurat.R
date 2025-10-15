.libPaths('/home1/linkun/R/x86_64-pc-linux-gnu-library/4.4')

suppressMessages({
    library(SingleCellExperiment)
    library(Seurat)
    library(dplyr)
})

apply_seurat <- function(sce, pars, ds_only = TRUE) {
    t <- system.time({
        a <- pars$assay
        
        if (!ds_only) {
            if (a == "cpm") {
                library(scater)
                assay(sce, a) <- calculateCPM(counts(sce))
            } else if (a == "logcounts") {
                library(scater)
                sce <- computeLibraryFactors(sce)
                sce <- logNormCounts(sce)
            }
        }
        
        res <- tryCatch(
            run_seurat(sce, a), 
            error = function(e) e
        )
    })[[3]]
    
    list(rt = t, tbl = res)
}

run_seurat <- function(sce, assay_name) {
    kids <- levels(sce$cluster_id)
    min_cells <- 1
    
    res <- lapply(kids, function(k) {
        run_seurat_cluster(sce, k, assay_name, min_cells)
    })
    
    df <- bind_rows(res)
    
    if (nrow(df) > 0 && sum(!is.na(df$p_val)) > 0) {
        df$p_adj.glb <- p.adjust(df$p_val, method = "BH")
    } else {
        df$p_adj.glb <- NA
    }
    
    return(df)
}

run_seurat_cluster <- function(sce, k, assay_name, min_cells = 1) {
    cells_k <- which(sce$cluster_id == k)
    sce_k <- sce[, cells_k]
    
    cat("Processing cluster:", k, "\n")
    cat("Number of cells:", ncol(sce_k), "\n")
    cat("Number of genes:", nrow(sce_k), "\n")
    
    group_table <- table(sce_k$group_id)
    cat("Cells per group:", paste(names(group_table), "=", group_table), "\n")
    
    # CPM处理
    if (assay_name == "cpm") {
        cpm_vals <- assay(sce_k, "cpm")
        cat("CPM range:", range(cpm_vals), "\n")
        assay(sce_k, "log_cpm") <- log1p(cpm_vals)
        data_assay <- "log_cpm"
    } else {
        data_assay <- assay_name
    }
    
    # 筛选基因
    expr_data <- assay(sce_k, ifelse(assay_name == "cpm", "counts", assay_name))
    non_zero_cells <- rowSums(expr_data > 0)
    valid_genes <- non_zero_cells >= min_cells
    valid_gene_names <- rownames(sce_k)[valid_genes]
    
    cat("Valid genes:", length(valid_gene_names), "\n")
    
    if (length(valid_gene_names) == 0 || ncol(sce_k) < 3) {
        return(data.frame(
            gene = character(0),
            cluster_id = character(0),
            p_val = numeric(0),
            p_adj.loc = numeric(0),
            logFC = numeric(0),
            stringsAsFactors = FALSE
        ))
    }
    
    sce_k <- sce_k[valid_genes, ]
    
    tryCatch({
        # 创建Seurat对象
        seu <- CreateSeuratObject(
            counts = counts(sce_k),
            meta.data = as.data.frame(colData(sce_k))
        )
        
        cat("Seurat object created, genes:", nrow(seu), "cells:", ncol(seu), "\n")
        
        # Seurat v5使用LayerData而不是@data
        # 先normalize counts
        seu <- NormalizeData(seu, verbose = FALSE)
        
        # 然后替换normalized data为我们的CPM数据
        if (assay_name == "cpm") {
            seu[["RNA"]]$data <- as.matrix(assay(sce_k, data_assay))
        }
        
        # 设置细胞身份
        Idents(seu) <- seu@meta.data$group_id
        grps <- levels(Idents(seu))
        
        cat("Groups:", paste(grps, collapse = ", "), "\n")
        
        if (length(grps) != 2) {
            return(data.frame(
                gene = valid_gene_names,
                cluster_id = k,
                p_val = NA,
                p_adj.loc = NA,
                logFC = NA,
                stringsAsFactors = FALSE
            ))
        }
        
        # 运行FindMarkers
        cat("Running FindMarkers...\n")
        markers <- FindMarkers(
            object = seu,
            ident.1 = grps[1],
            ident.2 = grps[2],
            test.use = "wilcox",
            min.pct = 0,
            logfc.threshold = 0,
            min.cells.group = 0,
            min.cells.feature = 0,
            return.thresh = 1,
            only.pos = FALSE
        )
        
        cat("FindMarkers completed, found", nrow(markers), "results\n")
        
        data.frame(
            gene = rownames(markers),
            cluster_id = k,
            p_val = markers$p_val,
            p_adj.loc = markers$p_val_adj,
            logFC = markers$avg_log2FC,
            row.names = NULL,
            stringsAsFactors = FALSE
        )
        
    }, error = function(e) {
        cat("ERROR in FindMarkers:", e$message, "\n")
        cat("Traceback:\n")
        print(traceback())
        
        data.frame(
            gene = valid_gene_names,
            cluster_id = k,
            p_val = NA,
            p_adj.loc = NA,
            logFC = NA,
            stringsAsFactors = FALSE
        )
    })
}
