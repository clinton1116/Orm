ormPval <- function(x){
  if (length(x$fail) && x$fail) {
    return(cat("Model Did Not Converge.  No summary provided."))
  }
  intercepts <- x$non.slopes < 10
  ns <- x$non.slopes
  ## coefficient intercepts kept: (fit.mult.impute)
  cik <- attr(x$coef, 'intercepts')  # esp. for fit.mult.impute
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
  obj <- list(coef=cof, se=sqrt(vv),
              aux=NULL,
              auxname='Penalty Scale')
  
  beta <- obj$coef
  se <- obj$se
  Z <- beta/se
  P <- 1 - pchisq(Z^2, 1)
  
  return(P)
}
# calculate_P_value -------------------------------------------------------
a=readRDS('sce0_kang.rds')
unique(a$stim)
a$group <- ifelse(a$stim == "ctrl", 0, 1)
x <- a$group
cpm=a@assays@data$cpm
library(data.table)
library(rms)
cpm_dt <- cpm
process_row <- function(i) {
  y <- as.numeric(cpm_dt[i, ])
  if (length(unique(y)) == 1) {
    return('NA')
  } else {
    mod <- rms::orm(y ~ x)
    p1 <- if (class(ormPval(mod)) == 'numeric') ormPval(mod)['x'] else NA
    return(p1)
  }
}
P_value_list <- lapply(1:nrow(cpm_dt), process_row)
P_value_df <- do.call(rbind, P_value_list)
colnames(P_value_df) <- "P_value_x"
rownames(P_value_df)=rownames(cpm)
saveRDS(P_value_df, file = "P_value_df.rds")
