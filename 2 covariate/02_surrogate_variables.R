library(data.table)
library(sva)
library(dplyr)
ncell_threshold=1

covariate1 <- fread('../Afr_Eur_Eas_blood_single_cell/processed/sample_metadata.tsv')
covariate1 <- filter(covariate1, Condition == 'NS' & in_final_dataset == 'TRUE')
covariate1 <- covariate1[order(covariate1$`Donor ID`),]
covariate1 <- select(covariate1, `Donor ID`, POP, Age, GenderF, Mortality, ncells )
covariate1[is.na(ncells), ncells := 0] # fill NA with 0

covariate1 <- covariate1 %>%
  group_by(`Donor ID`, POP, Age, GenderF, Mortality) %>%
  summarize(ncells = sum(ncells), .groups = "drop")

cell_composition <- fread('cell_composition_by_cell_type.txt')
cell_composition[, Condition := NULL]
cell_composition[, MONO.CD14.INFECTED := NULL]

###################### need to be updated
AFB <- fread('../01_genotype_imputation/AFB_imputation_filter/AFB_All_chromosomes.psam')
ASH <- fread('../01_genotype_imputation/ASH_imputation_filter/ASH_All_chromosomes.psam')
EUB <- fread('../01_genotype_imputation/EUB_imputation_filter/EUB_All_chromosomes.psam')
###################### 



# AFB
AFB_cov <- filter(covariate1, covariate1$`Donor ID` %in% AFB$IID)
AFB_cov <- left_join(AFB_cov, cell_composition, by = 'Donor ID')
AFB_cov <- as.data.table(AFB_cov)
if (length(unique(AFB_cov$GenderF)) == 1 ){
AFB_cov[, GenderF := NULL]
}
AFB_cov[, POP := NULL]


# ASH 
ASH_cov <- filter(covariate1, covariate1$`Donor ID` %in% ASH$IID)
ASH_cov <- left_join(ASH_cov, cell_composition, by = 'Donor ID')
ASH_cov <- as.data.table(ASH_cov)
if (length(unique(ASH_cov$GenderF)) == 1 ){
ASH_cov[, GenderF := NULL]
}
ASH_cov[, POP := NULL]


# EUB
EUB_cov <- filter(covariate1, covariate1$`Donor ID` %in% EUB$IID)
EUB_cov <- left_join(EUB_cov, cell_composition, by = 'Donor ID')
EUB_cov <- as.data.table(EUB_cov)
if (length(unique(EUB_cov$GenderF)) == 1 ){
EUB_cov[, GenderF := NULL]
}
EUB_cov[, POP := NULL]




EXPRESSION_FILE = '../Afr_Eur_Eas_blood_single_cell/processed/pseudobulk_expression_by_celltype_condition.tsv.gz'

Expression=fread(file=EXPRESSION_FILE)
SVA <- -1 # determinaed automatically the number of Surrogate variables to include
# computing SVs and covariates

Expression <- filter(Expression, state == 'NS') # only select NS 
Expression <- filter(Expression, startsWith(`Gene ID`, "ENSG")) # select only ENSG genes
dim(Expression)
#[1] 54214584        6
groups=Expression[,.N,keyby=.(celltype,state)]
for (i in 1:groups[,.N]){
  ERROR=FALSE
  myCELLTYPE=groups[i,celltype]
  mySTATE=groups[i,state]
  Expression_select = Expression[celltype==myCELLTYPE & state==mySTATE,]


  if(SVA!=0){
  	# prepare TPM matrix for SV computations
  	TPM_DT=dcast(Expression_select, `Gene ID`~`Donor ID`,value.var="logCPM")
    id.vars=c('Gene ID')
  	TPM_Mat_all=as.matrix(TPM_DT[,!..id.vars])
  	rownames(TPM_Mat_all)=TPM_DT[,`Gene ID`]
    races <- c('ASH', 'AFB', 'EUB')
    for (race in races){
      donor_ids <- as.character(get(paste0(race, "_cov"))$`Donor ID`)
      TPM_Mat <- TPM_Mat_all[, colnames(TPM_Mat_all) %in% donor_ids] # select samples for each ancestry

      add.noise=function(Matrix,epsilon=1e-7){
          nr=nrow(Matrix)
          nc=ncol(Matrix)
          Matrix = Matrix + matrix(rnorm(nc*nr,0,epsilon),nr,nc)
          Matrix
      }
      TPM_Mat = add.noise(TPM_Mat,1e-7) # add some noise to avoid numerical issues
      
      #compute SVs
      if(SVA == -1){
        print(sprintf("Computing SVs for %s %s %s:", race, myCELLTYPE, mySTATE))
        tmp <- get(paste0(race, '_cov')) 
        Cov_mat <- NA
        if (race == 'ASH'){
           covariates_id <- c('Donor ID', 'Age', 'GenderF', 'Mortality', 'ncells', myCELLTYPE)
           Cov_matrix <- tmp[, ..covariates_id]
           Cov_matrix$GenderF <- as.factor(Cov_matrix$GenderF)
           setnames(Cov_matrix, old = colnames(Cov_matrix)[ncol(Cov_matrix)], new = 'cellProps')
           # select samples with expression
           # Extract valid donor IDs that are present in TPM_Mat column names
           valid_donor_ids <- Cov_matrix$`Donor ID`[Cov_matrix$`Donor ID` %in% colnames(TPM_Mat)]
           # Filter Cov_matrix to only include valid donor IDs
           filtered_Cov_matrix <- Cov_matrix[Cov_matrix$`Donor ID` %in% valid_donor_ids, ]
           # Reorder filtered_Cov_matrix to match the order of donor IDs in colnames(TPM_Mat)
           filtered_Cov_matrix <- filtered_Cov_matrix[match(colnames(TPM_Mat), filtered_Cov_matrix$`Donor ID`), ]
           # Optionally, remove rows that did not match (if any)
           filtered_Cov_matrix <- filtered_Cov_matrix[!is.na(filtered_Cov_matrix$`Donor ID`), ]

           Cov_mat=model.matrix(~+ncells+GenderF+Age+Mortality + ncells+ cellProps,filtered_Cov_matrix)
        }else{
          covariates_id <- c('Donor ID', 'Age', 'Mortality', 'ncells', myCELLTYPE)
          Cov_matrix <- tmp[, ..covariates_id]
          setnames(Cov_matrix, old = colnames(Cov_matrix)[ncol(Cov_matrix)], new = 'cellProps')
          # select samples with expression
          # Extract valid donor IDs that are present in TPM_Mat column names
          valid_donor_ids <- Cov_matrix$`Donor ID`[Cov_matrix$`Donor ID` %in% colnames(TPM_Mat)]
          # Filter Cov_matrix to only include valid donor IDs
          filtered_Cov_matrix <- Cov_matrix[Cov_matrix$`Donor ID` %in% valid_donor_ids, ]
          # Reorder filtered_Cov_matrix to match the order of donor IDs in colnames(TPM_Mat)
          filtered_Cov_matrix <- filtered_Cov_matrix[match(colnames(TPM_Mat), filtered_Cov_matrix$`Donor ID`), ]
          # Optionally, remove rows that did not match (if any)
          filtered_Cov_matrix <- filtered_Cov_matrix[!is.na(filtered_Cov_matrix$`Donor ID`), ]


          Cov_mat=model.matrix(~+ncells+Age+Mortality + ncells+ cellProps,filtered_Cov_matrix)

        }
        set.seed(999)
        SVs=try(sva(TPM_Mat,mod=as.matrix(Cov_mat),method="two-step", numSVmethod = "be")) 
        SV_mat=SVs$sv
        Cov_mat=cbind(Cov_mat,SV_mat)
        current_names <- colnames(Cov_mat)

        # Find indices of empty column names
        empty_indices <- which(current_names == "")

        # Create new names for the empty columns
        new_names <- paste0("sv", seq_along(empty_indices))

        # Assign new names to the empty columns
        colnames(Cov_mat)[empty_indices] <- new_names
   
        Covariates=data.table(FID='popCell', IID=colnames(TPM_Mat),Cov_mat[,-1])
        print(dim(Covariates))
        fwrite(Covariates,file=sprintf('%s_%s_%s.cov.txt',race, myCELLTYPE,mySTATE),sep='\t')
      
      }
    
    
    }
    
  }

 

 }