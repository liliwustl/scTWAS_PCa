library(data.table)
library(dplyr)
library(stringr)
library(parallel)  # For parallel processing

# Read the pseudobulk data
pseudobulk_expression <- fread('/data/sliu/project/single_cell/Afr_Eur_Eas_blood_single_cell/processed/pseudobulk_expression_by_celltype_condition.tsv.gz')
pseudobulk_expression <- filter(pseudobulk_expression, state == 'NS')
pseudobulk_expression <- unique(select(pseudobulk_expression, `Gene ID`, Symbol))

# Read gene position data
gene_pos <- fread('/data/sliu/project/single_cell/05_cell_type_eQTL/Gene_chr_start_end.txt')
gene_pos <- select(gene_pos, ensembl_gene_id, chromosome_name, start_position, end_position)

dirs <- list.dirs('WEIGHTS')[-1]

for (dir in dirs) {
    # Extract race and cell type using `basename()` and `str_split_fixed()`
    dir_name <- basename(dir)
    race <- str_split_fixed(dir_name, '_', 2)[1]
    cell_type <- str_split_fixed(dir_name, '_', 2)[2]
    
    # Define the output file name
    output_file <- paste0(race, '_', cell_type, '.pos')
    
    # Check if the output file already exists
    if (file.exists(output_file)) {
        message(paste("Output file already exists:", output_file))
        next  # Skip this directory if the output file exists
    }
    
    # List the RDat files
    files <- Sys.glob(paste0(dir, '/*.RDat'))

    # Skip if no .RDat files found
    if (length(files) == 0) {
        next
    }

    pos <- data.frame(matrix(ncol = 7, nrow = length(files)))
    colnames(pos) <- c("PANEL", "WGT", "ID", "CHR", "P0", "P1", "N")
    
    pos$PANEL <- paste0('EVOIMMUNOPOP_', race, '_', cell_type)
    pos$WGT <- files
    
    # Extract 'Gene ID' from file names
    pos$`Gene ID` <- sapply(files, function(x) gsub('.wgt.RDat$', '', basename(x)))
    
    # Join data with `pseudobulk_expression` and `gene_pos`
    pos <- left_join(pos, pseudobulk_expression, by = 'Gene ID')
    pos <- left_join(pos, gene_pos, by = c('Gene ID' = 'ensembl_gene_id'))
    
    pos$CHR <- pos$chromosome_name
    pos$P0 <- pos$start_position
    pos$P1 <- pos$end_position
    pos$ID <- pos$Symbol
    
    # Read the fam file to get sample size
    fam_file <- fread(paste0(race, '/', cell_type, '.fam'))
    pos$N <- nrow(fam_file)
    
    # Use `mclapply()` for parallel file processing
    pos$Filter <- unlist(mclapply(1:length(files), function(i) {
        tryCatch({
            load(files[i])  # Load the current file safely
            sum(cv.performance['rsq', ] >= 0.01, na.rm = TRUE) >= 1
        }, error = function(e) FALSE)  # Return FALSE if there is an error
    }, mc.cores = detectCores() - 1))  # Use all available cores minus one
    
    # Filter and write the output if the file does not already exist
    pos <- filter(pos, Filter == TRUE)
    pos <- select(pos, PANEL, WGT, ID, CHR, P0, P1, N)
    fwrite(pos, output_file, sep = '\t')
}
