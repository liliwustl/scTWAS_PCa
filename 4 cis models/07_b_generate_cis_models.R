library(data.table)
library(stringr)
library(dplyr)
library(parallel)

races <- c('AFB', 'ASH', 'EUB')

for (race in races) {
    dirs <- list.dirs(race)[-1]
    for (dir in dirs) {
        cell_type <- last(str_split(dir, '/')[[1]])
        files <- Sys.glob(paste0(dir, '/*.bim'))
        
        # Parallelized processing for each file within the directory
        mclapply(files, function(file) {
            # Create output directory if it doesn't exist
            if (!dir.exists(paste0('WEIGHTS/', race, '_', cell_type))) {
                dir.create(paste0('WEIGHTS/',race, '_', cell_type),recursive = TRUE )
            }
            
            # File and directory manipulation
            Gene_ID <- gsub('.bim$', '', last(str_split(file, '/')[[1]]))
            bfile <- gsub('.bim$', '', file)
            tmp <- paste0(race, '_', cell_type, '_', Gene_ID)
            out <- paste0('WEIGHTS/', race, '_', cell_type, '/', Gene_ID)
            pheno <- paste0('../03_cell_type_phenotype/', race, '/', cell_type, '/', Gene_ID, '_rankTransform.txt')
            covar <- paste0('../02_covariate/', race, '_', cell_type, '_NS.cov.txt')  

            # Command construction
            cmd <- paste0('Rscript FUSION.compute_weights_modified.R --bfile ', bfile, 
                          ' --tmp ', tmp, ' --out ', out, 
                          ' --models top1,blup,lasso,enet ', 
                          ' --pheno ', pheno, ' --covar ', covar, 
                          ' --PATH_gcta /data/sliu/pipeline/fusion_twas/gcta_nr_robust ',
                          ' --PATH_gemma /data/sliu/pipeline/fusion_twas/gemma-0.98.1-linux-static ',
                          ' --PATH_plink /data/sliu/software/plink --hsq_p 1')
            
            # Execute command
            system(cmd)
            cmd <- paste0('rm ', race, '_', cell_type, '_', Gene_ID, '*')
            system(cmd)

        }, mc.cores = 100)  # Adjust the number of cores as needed
    }
}
