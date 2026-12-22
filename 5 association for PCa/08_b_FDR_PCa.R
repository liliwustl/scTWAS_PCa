library(data.table)
library(stringr)

files <- Sys.glob('PCa/PCa_*_1.dat')
res_FDR <- data.frame()
res_bonf <- data.frame()
for (file in files){
    all_files <- Sys.glob(paste0(gsub('_1.dat$', '', file), '*'))
    res <- data.frame()
    for (tmp in all_files){
        df <- fread(tmp)
        res <- rbind(res, df)
    }
    res <- res[!is.na(res$TWAS.P)]
    res$FDR <- p.adjust(res$TWAS.P, method = 'fdr')
    res$bonf <- p.adjust(res$TWAS.P, method = 'bonferroni')
    res <- res[order(res$FDR),] 
    race <- str_split(file, '_')[[1]][2]
    cell_type <- str_split(file, '_')[[1]][3]
    res$race <- race
    res$cell_type <- cell_type
    res_FDR <- rbind(res_FDR, res[res$FDR < 0.05,])
    res_bonf <- rbind(res_bonf, res[res$bonf < 0.05,])
    print (paste0(race, ' ', cell_type, ' has ', sum(res$FDR < 0.05), ' with FDR < 0.05 for PCa and ' , sum(res$bonf < 0.05), ' with bonf < 0.05 for PCa.'))
   
}
fwrite(res_FDR, 'PCa_FDR_sig.txt', sep = '\t')
fwrite(res_bonf, 'PCa_bonf_sig.txt', sep = '\t')




library(ggvenn)
library(ggplot2)
library(data.table)
library(dplyr)
AFR <- unique(res_bonf[res_bonf$bonf < 0.05 & res_bonf$race == 'AFB',]$ID)
EAS <- unique(res_bonf[res_bonf$bonf < 0.05 & res_bonf$race == 'ASH',]$ID)
EUR <- unique(res_bonf[res_bonf$bonf < 0.05 & res_bonf$race == 'EUB',]$ID)

x <- list(
  'AFR' = AFR,
  'EAS' = EAS,
  'EUR' = EUR
)
# pdf(file="Figure3b.pdf", width = 4, height = 4)
p2 <- ggvenn(
  x, 
  fill_color = c("#34A853","#FBBC05","#4285F4"),
  stroke_size = 0.4, stroke_color = 'white', set_name_size = 4, text_size = 3.5, digits = 2, fill_alpha = 0.7,
  show_percentage = F,
)
ggsave('PCa_venn_plot_bonf.pdf', p2, width = 3, height = 3)


library(ggvenn)
library(ggplot2)
library(data.table)
library(dplyr)
AFR <- unique(res_FDR[res_FDR$FDR < 0.05 & res_FDR$race == 'AFB',]$ID)
EAS <- unique(res_FDR[res_FDR$FDR < 0.05 & res_FDR$race == 'ASH',]$ID)
EUR <- unique(res_FDR[res_FDR$FDR < 0.05 & res_FDR$race == 'EUB',]$ID)

x <- list(
  'AFR' = AFR,
  'EAS' = EAS,
  'EUR' = EUR
)
# pdf(file="Figure3b.pdf", width = 4, height = 4)
p2 <- ggvenn(
  x, 
  fill_color = c("#34A853","#FBBC05","#4285F4"),
  stroke_size = 0.4, stroke_color = 'white', set_name_size = 4, text_size = 3.5, digits = 2, fill_alpha = 0.7,
  show_percentage = F,
)
ggsave('PCa_venn_plot_FDR.pdf', p2, width = 3, height = 3)
