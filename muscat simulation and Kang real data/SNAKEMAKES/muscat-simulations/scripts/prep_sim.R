


.libPaths('/home1/linkun/R/x86_64-pc-linux-gnu-library/4.4')#bPaths('/home1/linkun/R/x86_64-pc-linux-gnu-library/4.4')



suppressMessages(library(muscat))
source(file.path("scripts", "utils.R"))
getwd()
#print(args)
#print(names(args))
#print(args$input_sce)
# load reference SCE
args <- R.utils::commandArgs(
    trailingOnly = TRUE, 
    asValues = TRUE)
ref <- readRDS(args$input_sce)

# prep. SCE for simulation w/ 'muscat::simData'
sce <- prepSim(ref, verbose = FALSE,
    # keep genes w/ count > 1 in >= 10 cells
    min_count = 1, min_cells = 10,   
    # keep cells w/ >= 100 detected genes & cluster w/ > 100 cells
    min_genes = 100, min_size = 100) 

# write SCE to .rds
saveRDS(sce, args$output_sce)
