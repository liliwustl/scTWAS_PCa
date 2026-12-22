library(data.table)
library(stringr)
library(dplyr)
library(ggvenn)
library(ggplot2)

# 1️⃣ Gather and merge all results
files <- Sys.glob('PCa/PCa_*_1.dat')
res_all <- data.frame()

for (file in files) {
    all_files <- Sys.glob(paste0(gsub('_1.dat$', '', file), '*'))
    res <- rbindlist(lapply(all_files, fread), fill = TRUE)
    res <- res[!is.na(res$TWAS.P), ]

    race <- str_split(file, '_')[[1]][2]
    cell_type <- str_split(file, '_')[[1]][3]
    res$race <- race
    res$cell_type <- cell_type

    res_all <- rbind(res_all, res)
    cat(paste0("Merged ", race, " ", cell_type, " with ", nrow(res), " rows.\n"))
}

cat("✅ Total merged rows: ", nrow(res_all), "\n")

# 2️⃣ Compute global FDR and Bonferroni correction across all tests
res_all$FDR_global <- p.adjust(res_all$TWAS.P, method = "fdr")
res_all$bonf_global <- p.adjust(res_all$TWAS.P, method = "bonferroni")

# 3️⃣ Save globally corrected results
fwrite(res_all, "PCa_all_results_with_global_FDR_Bonf.txt", sep = "\t")

# 4️⃣ Subset for significant results
res_FDR <- res_all %>% filter(FDR_global < 0.05)
res_bonf <- res_all %>% filter(bonf_global < 0.05)

fwrite(res_FDR, "PCa_FDR_sig_global.txt", sep = "\t")
fwrite(res_bonf, "PCa_bonf_sig_global.txt", sep = "\t")

cat("✅ Significant results saved (FDR < 0.05 and Bonf < 0.05).\n")

# 5️⃣ Generate Venn diagrams by race (Bonferroni)
AFR <- unique(res_bonf %>% filter(race == "AFB") %>% pull(ID))
EAS <- unique(res_bonf %>% filter(race == "ASH") %>% pull(ID))
EUR <- unique(res_bonf %>% filter(race == "EUB") %>% pull(ID))

x <- list(
  "AFR" = AFR,
  "EAS" = EAS,
  "EUR" = EUR
)

p_bonf <- ggvenn(
  x,
  fill_color = c("#34A853","#FBBC05","#4285F4"),
  stroke_size = 0.4, stroke_color = 'white', 
  set_name_size = 4, text_size = 3.5, digits = 2, fill_alpha = 0.7,
  show_percentage = FALSE
)
ggsave("PCa_venn_plot_bonf_global.pdf", p_bonf, width = 3, height = 3)

# 6️⃣ Generate Venn diagrams by race (FDR)
AFR <- unique(res_FDR %>% filter(race == "AFB") %>% pull(ID))
EAS <- unique(res_FDR %>% filter(race == "ASH") %>% pull(ID))
EUR <- unique(res_FDR %>% filter(race == "EUB") %>% pull(ID))

x <- list(
  "AFR" = AFR,
  "EAS" = EAS,
  "EUR" = EUR
)

p_fdr <- ggvenn(
  x,
  fill_color = c("#34A853","#FBBC05","#4285F4"),
  stroke_size = 0.4, stroke_color = 'white', 
  set_name_size = 4, text_size = 3.5, digits = 2, fill_alpha = 0.7,
  show_percentage = FALSE
)
ggsave("PCa_venn_plot_FDR_global.pdf", p_fdr, width = 3, height = 3)

cat("✅ Global FDR and Bonferroni corrections + Venn plots completed.\n")
