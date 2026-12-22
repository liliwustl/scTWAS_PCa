# 
library(data.table)
library(dplyr)
library(stringr)
library(parallel)
races <- c('AFB', 'ASH', 'EUB')

for (race in races){
    if (!dir.exists(race)){
        dir.create(race)
    }
}

# ambiguous snps
for (race in races){
    df <- fread(paste0('../01_genotype_imputation/', race, '_imputation_filter/', race, '_All_chromosomes.pvar'))
    ambiguous_snps <- df[(REF == "A" & ALT == "T") | (REF == "T" & ALT == "A") |
                           (REF == "C" & ALT == "G") | (REF == "G" & ALT == "C")]  
    fwrite(select(ambiguous_snps, ID), paste0('ambiguous_snps_', race, '.txt'), sep = '\t', col.names = FALSE)

}

# cis genotype
files <- Sys.glob('../02_covariate/*cov.txt')

# Define a function to process each file
filter_geno <- function(file) {
    race <- (last(str_split(file, '/')[[1]]) %>% str_split(., '_'))[[1]][1]
    cell_type <- (last(str_split(file, '/')[[1]]) %>% str_split(., '_'))[[1]][2]
    
    # Create directory if it doesn't exist
    if (!dir.exists(paste0(race, '/', cell_type))) {
        dir.create(paste0(race, '/', cell_type), recursive = TRUE)
    }
    if (race == 'AFB'){
        race_id <- 'AFR'
    }else if (race == 'EUB') {
       race_id <- 'EUR'
    }else if (race == 'ASH') {
       race_id <- 'EAS'
    }
    # Construct the command to run
    cmd <- paste0('plink2 --pfile ../01_genotype_imputation/', 
                  race, '_imputation_filter/', 
                  race, '_All_chromosomes --keep ', 
                  file, ' --extract /mnt/Data1/sliu7/data/sliu/database/LD-reference/', race_id, '_chr/1000G.', race_id, '.ALLSNP.QC.SNP.txt ',
                  ' --exclude ambiguous_snps_',
                  race, '.txt --maf 0.05 --hwe 1e-5 --geno 0.05 --make-bed --out ', 
                  race, '/', cell_type)
    
    # Run the command
    system(cmd)
}

# Use mclapply to run in parallel
# Detect number of cores available
num_cores <- 2
mclapply(files, filter_geno, mc.cores = num_cores)


# Read the annotation data
annotation <- fread('../05_cell_type_eQTL/Gene_chr_start_end.txt')
range <- 1000000


# Define a function to run the GWAS command for a given annotation row
extract_cis_geno <- function(i, file) {
    race <- (last(str_split(file, '/')[[1]]) %>% str_split(., '_'))[[1]][1]
    cell_type <- (last(str_split(file, '/')[[1]]) %>% str_split(., '_'))[[1]][2]
    
    # Extract chromosome, start, and end positions with the range
    chr <- annotation[i, ]$chromosome_name
    start <- annotation[i, ]$start_position - range
    if (start < 0) start <- 0
    end <- annotation[i, ]$end_position + range
    
    # Construct the PLINK2 command
    cmd <- paste0(
        'plink2 --bfile ', race, '/', cell_type, 
        ' --chr ', chr, 
        ' --from-bp ', start, 
        ' --to-bp ', end, 
        ' --make-bed ', 
        ' --out ', race, '/', cell_type, '/', annotation[i, ]$ensembl_gene_id
    )
    
    # Run the command
    system(cmd)
}

# Use mclapply to run commands for each file and annotation row in parallel

for (file in files) {
    mclapply(1:nrow(annotation), function(i) extract_cis_geno(i, file), mc.cores = num_cores)
}
