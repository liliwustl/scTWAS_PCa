# Load required library
library(data.table)

# Step 1: Load the metadata from the specified path
metadata <- fread("../Afr_Eur_Eas_blood_single_cell/processed/cell_metadata.tsv")

# calculate cell type frequencies (%) by donor and condition
Cell_count=metadata[,.N,by=.(celltype,Condition,`Donor ID`)]
Cell_count[,Ntot:=sum(N),by=.(celltype,Condition)]
Cell_count[,Pct_total:=N/sum(N),by=.(`Donor ID`,Condition)]
Cell_count=dcast(Cell_count,`Donor ID`+Condition~ celltype,value.var='Pct_total',fill=0)
Cell_count <- Cell_count[Cell_count$Condition == "NS",]
fwrite(Cell_count,file='cell_composition_by_cell_type.txt',sep='\t')



