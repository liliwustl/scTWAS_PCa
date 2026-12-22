library(data.table)
library(dplyr)
library(tidyr)
library(RNOmni)  # for rankNorm

# Function to create donor x gene matrix
create_expression_matrix <- function(data) {
  data <- data %>%
    select(`Donor ID`, `Gene ID`, logCPM) %>%
    filter(grepl("^ENSG", `Gene ID`))
  
  wide_data <- pivot_wider(
    data, names_from = `Gene ID`, values_from = logCPM, values_fill = NA
  )
  
  donor_ids <- wide_data$`Donor ID`
  mat <- as.matrix(sapply(wide_data[, -1], as.numeric))
  rownames(mat) <- donor_ids
  return(mat)
}

# Populations and sample files
populations <- list(
  AFB = "../01_genotype_imputation/AFB_imputation_filter/AFB_All_chromosomes.psam",
  EUB = "../01_genotype_imputation/EUB_imputation_filter/EUB_All_chromosomes.psam",
  ASH = "../01_genotype_imputation/ASH_imputation_filter/ASH_All_chromosomes.psam"
)


# Load pseudobulk expression data
df <- fread('../Afr_Eur_Eas_blood_single_cell/processed/pseudobulk_expression_by_celltype_NS_condition.tsv')

# Process each population
for (pop in names(populations)) {
  
  # Load sample IDs
  pop_sample <- fread(populations[[pop]])
  sample_ids <- gsub('^popCell_', '', pop_sample$IID)
  
  # Subset pseudobulk expression for this population
  pop_scRNA <- df[df$`Donor ID` %in% sample_ids, ]
  
  # Split by cell type
  celltype_list <- split(pop_scRNA, pop_scRNA$celltype)
  
  for (cell_type in names(celltype_list)) {
    
    message("Processing population ", pop, ", cell type ", cell_type)
    
    # Create expression matrix
    expr_mat <- create_expression_matrix(celltype_list[[cell_type]])

    # Align with covariates
    covar_file <- file.path("../02_covariate", paste0(pop, "_", cell_type, "_NS.cov.txt"))
    covar <- fread(covar_file)
    covar <- covar[covar$IID %in% rownames(expr_mat), ]
    expr_mat <- expr_mat[rownames(expr_mat) %in% covar$IID, ]
    covar <- covar[match(rownames(expr_mat), covar$IID), ]
    
    # Regress out covariates and apply RNOmni rank-normalization
    rn_matrix <- apply(expr_mat, 2, function(gene_expr) {
      # Combine gene expression with covariates (exclude FID/IID)
      dat <- data.frame(y = gene_expr, covar[, -c(1,2), drop = FALSE])
      fit <- lm(y ~ ., data = dat)
      RNOmni::RankNorm(residuals(fit))
    })
    rownames(rn_matrix) <- rownames(expr_mat)

    tmp <- pop_sample[,c(2)]
    rn_dt <- as.data.table(rn_matrix, keep.rownames = "IID")
    rn_dt[, IID := as.character(IID)]
    tmp[, IID := as.character(IID)]
    merged_dt <- left_join(tmp, rn_dt, by = "IID")
    ID <- merged_dt$IID
   
    merged_dt <- as.data.frame(merged_dt[,-1])
    row.names(merged_dt) <-ID


    # Create output folder
    dir_path <- file.path("./invrank_residuals_pheno", pop, cell_type)
    if (!dir.exists(dir_path)) dir.create(dir_path, recursive = TRUE)
    
    # Save each gene using a normal for loop (no parallel)
    for (i in seq_len(ncol(merged_dt))) {
      gene_name <- colnames(merged_dt)[i]
      tmp_matrix <- data.frame(FID = 'popCell', IID = rownames(merged_dt), Value = merged_dt[, i])
      colnames(tmp_matrix)[3] <- gene_name
      fwrite(tmp_matrix, file = file.path(dir_path, paste0(gene_name, '.pheno')), sep = '\t',na = "NA", quote = F)
    }
    
  }
}
