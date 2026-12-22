# scTWAS_PCa
1 imputation
01_genotype_imputation

2 covariate
Rscript 01_cell_composition.R
Rscript 02_surrogate_variables.R

3 cell type phenotype
Rscript 03_cell_type_2.R
Rscript regression_out_11072025.R

4 cis models
Rscript 07_a_extract_cis_genotype.R
Rscript 07_b_generate_cis_models.R
Rscript 07_c_generate_pos_file.R
Rscript 07_d_estimate_hsq_only.R

5a association for PCa
Rscript 08_association_PCa.R
Rscript 08_b_FDR_PCa.R (filter only R2 >= 0.01)

6a finemap for PCa
Rscript 00_split_focus_gwas_by_chr.R
Rscript 02_run_focus_finemap_population_celltype.R
Rscript 03_merge_scTWAS_FOCUS_results.R
Rscript 04_extract_all_novel_PIP_gt_0.8.R

