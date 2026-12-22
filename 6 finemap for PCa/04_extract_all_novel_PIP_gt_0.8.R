#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
})

# ============================================================
# 1. Input and output files
# ============================================================

project_dir <- "/mnt/Data1/sliu7/data/sliu/project/single_cell"

reported_dir <- file.path(
  project_dir,
  "10_focus_finemap_popoulation_celltype",
  "00_TWAS_reported_gene_list"
)

input_file <- file.path(
  project_dir,
  "03_merge_scTWAS_FOCUS",
  "PCa_high_confidence_scTWAS_FOCUS_direction_concordant_PIP_gt_0.8.tsv"
)

output_dir <- file.path(
  project_dir,
  "03_merge_scTWAS_FOCUS",
  "reported_vs_novel_analysis"
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# ------------------------------------------------------------
# NOVEL results
# ------------------------------------------------------------

output_novel_file <- file.path(
  output_dir,
  "PCa_all_novel_vs_all_reported_TWAS_scTWAS_FOCUS_PIP_gt_0.8.tsv"
)

output_novel_gene_file <- file.path(
  output_dir,
  "PCa_all_novel_vs_all_reported_TWAS_scTWAS_FOCUS_PIP_gt_0.8_unique_genes.txt"
)

output_novel_summary_file <- file.path(
  output_dir,
  "PCa_all_novel_vs_all_reported_TWAS_scTWAS_FOCUS_PIP_gt_0.8_summary.tsv"
)

# ------------------------------------------------------------
# ALL results
# Includes both previously reported and novel genes
# ------------------------------------------------------------

output_all_file <- file.path(
  output_dir,
  "PCa_all_vs_all_reported_TWAS_scTWAS_FOCUS_PIP_gt_0.8.tsv"
)

output_all_gene_file <- file.path(
  output_dir,
  "PCa_all_vs_all_reported_TWAS_scTWAS_FOCUS_PIP_gt_0.8_unique_genes.txt"
)

output_all_summary_file <- file.path(
  output_dir,
  "PCa_all_vs_all_reported_TWAS_scTWAS_FOCUS_PIP_gt_0.8_summary.tsv"
)

# ------------------------------------------------------------
# Summary of previously reported TWAS gene lists
# ------------------------------------------------------------

output_reported_summary_file <- file.path(
  output_dir,
  "PCa_reported_TWAS_gene_lists_summary.tsv"
)

# ============================================================
# 2. Helper functions
# ============================================================

normalize_gene <- function(x) {

  x <- toupper(
    trimws(
      as.character(x)
    )
  )

  x[
    is.na(x) |
      x == "" |
      x == "NA" |
      x == "NAN" |
      x == "NULL" |
      x == "NULL.MODEL"
  ] <- NA_character_

  x
}


read_gene_list <- function(path) {

  if (!file.exists(path)) {
    stop("File does not exist: ", path)
  }

  dat <- fread(
    path,
    header = TRUE,
    sep = "auto",
    showProgress = FALSE
  )

  candidate_columns <- c(
    "GENE",
    "Gene",
    "gene",
    "ID",
    "GENE_SYMBOL"
  )

  gene_column <- candidate_columns[
    candidate_columns %in% names(dat)
  ][1L]

  if (
    length(gene_column) == 0L ||
      is.na(gene_column)
  ) {

    if (ncol(dat) == 1L) {

      gene_column <- names(dat)[1L]

    } else {

      stop(
        "Cannot identify gene column in: ",
        path,
        "\nAvailable columns: ",
        paste(
          names(dat),
          collapse = ", "
        )
      )
    }
  }

  genes <- normalize_gene(
    dat[[gene_column]]
  )

  sort(
    unique(
      genes[
        !is.na(genes)
      ]
    )
  )
}


find_column <- function(
  dat,
  candidates,
  label
) {

  found <- candidates[
    candidates %in% names(dat)
  ]

  if (length(found) == 0L) {

    stop(
      "Cannot identify ",
      label,
      " column.\nAvailable columns:\n",
      paste(
        names(dat),
        collapse = ", "
      )
    )
  }

  found[1L]
}


standardize_population <- function(x) {

  x <- as.character(x)

  x[
    x %in% c(
      "AFR",
      "African"
    )
  ] <- "AFB"

  x[
    x %in% c(
      "ASN",
      "EAS",
      "Asian",
      "East Asian"
    )
  ] <- "ASH"

  x[
    x %in% c(
      "EUR",
      "European"
    )
  ] <- "EUB"

  x
}


safe_min <- function(x) {

  if (length(x) == 0L || all(is.na(x))) {
    return(NA_real_)
  }

  min(
    x,
    na.rm = TRUE
  )
}


safe_max <- function(x) {

  if (length(x) == 0L || all(is.na(x))) {
    return(NA_real_)
  }

  max(
    x,
    na.rm = TRUE
  )
}


# ============================================================
# 3. Read all previously reported TWAS gene lists
# ============================================================

if (!dir.exists(reported_dir)) {

  stop(
    "Reported gene-list directory does not exist: ",
    reported_dir
  )
}

reported_files <- list.files(
  reported_dir,
  pattern = "\\.txt$",
  full.names = TRUE
)

if (length(reported_files) == 0L) {

  stop(
    "No .txt files found in: ",
    reported_dir
  )
}

reported_files <- sort(
  reported_files
)

cat("\n")
cat("============================================\n")
cat("Previously reported TWAS gene lists\n")
cat("============================================\n")

cat(
  "Number of .txt files found:",
  length(reported_files),
  "\n\n"
)

print(
  basename(
    reported_files
  )
)

# ------------------------------------------------------------
# Read every reported-gene list
# ------------------------------------------------------------

reported_gene_list <- lapply(
  reported_files,
  read_gene_list
)

names(reported_gene_list) <- basename(
  reported_files
)

# ------------------------------------------------------------
# Gene count for each individual study
# ------------------------------------------------------------

cat("\nGene counts by reported TWAS study:\n")

for (nm in names(reported_gene_list)) {

  cat(
    nm,
    ":",
    length(
      reported_gene_list[[nm]]
    ),
    "\n"
  )
}

# ------------------------------------------------------------
# Union across all reported TWAS studies
# ------------------------------------------------------------

reported_genes <- sort(
  unique(
    unlist(
      reported_gene_list,
      use.names = FALSE
    )
  )
)

cat(
  "\nUnique union of all reported TWAS genes:",
  length(reported_genes),
  "\n"
)

# ------------------------------------------------------------
# Save reported-list summary
# ------------------------------------------------------------

reported_summary <- data.table(
  FILE = basename(
    reported_files
  ),
  N_UNIQUE_GENES = vapply(
    reported_gene_list,
    length,
    integer(1)
  )
)

reported_summary <- rbind(
  reported_summary,
  data.table(
    FILE = "UNION_ALL_REPORTED_TWAS",
    N_UNIQUE_GENES = length(
      reported_genes
    )
  )
)

fwrite(
  reported_summary,
  file = output_reported_summary_file,
  sep = "\t",
  quote = FALSE
)

# ============================================================
# 4. Read high-confidence scTWAS–FOCUS results
# ============================================================

if (!file.exists(input_file)) {

  stop(
    "Input file does not exist: ",
    input_file
  )
}

dat <- fread(
  input_file,
  sep = "\t",
  header = TRUE,
  na.strings = c(
    "NA",
    "NaN",
    ""
  ),
  showProgress = TRUE
)

cat("\n")
cat("============================================\n")
cat("High-confidence scTWAS–FOCUS input\n")
cat("============================================\n")

cat(
  "Input rows:",
  nrow(dat),
  "\n"
)

cat(
  "Input columns:\n",
  paste(
    names(dat),
    collapse = ", "
  ),
  "\n"
)

# ============================================================
# 5. Identify relevant columns
# ============================================================

gene_column <- find_column(
  dat,
  c(
    "GENE_SYMBOL",
    "ID",
    "FOCUS_GENE_SYMBOL",
    "GENE",
    "mol_name"
  ),
  "gene"
)

chr_column <- find_column(
  dat,
  c(
    "CHR",
    "chrom",
    "CHROM",
    "FOCUS_CHR"
  ),
  "chromosome"
)

twas_z_column <- find_column(
  dat,
  c(
    "TWAS.Z",
    "TWAS_Z",
    "SCTWAS_Z"
  ),
  "scTWAS Z-score"
)

twas_p_column <- find_column(
  dat,
  c(
    "TWAS.P",
    "TWAS_P",
    "SCTWAS_P"
  ),
  "scTWAS P-value"
)

race_column <- find_column(
  dat,
  c(
    "race",
    "POP_KEY",
    "population",
    "POPULATION"
  ),
  "population"
)

cell_type_column <- find_column(
  dat,
  c(
    "cell_type",
    "CELLTYPE_KEY",
    "celltype",
    "CELL_TYPE"
  ),
  "cell type"
)

bonf_column <- find_column(
  dat,
  c(
    "bonf_global",
    "BONF_GLOBAL"
  ),
  "global Bonferroni result"
)

pip_column <- find_column(
  dat,
  c(
    "FOCUS_PIP",
    "pips_pop1",
    "PIP",
    "pip"
  ),
  "FOCUS PIP"
)

cat("\nDetected columns:\n")

cat(
  "Gene column:",
  gene_column,
  "\n"
)

cat(
  "Chromosome column:",
  chr_column,
  "\n"
)

cat(
  "TWAS Z column:",
  twas_z_column,
  "\n"
)

cat(
  "TWAS P column:",
  twas_p_column,
  "\n"
)

cat(
  "Population column:",
  race_column,
  "\n"
)

cat(
  "Cell-type column:",
  cell_type_column,
  "\n"
)

cat(
  "Bonferroni column:",
  bonf_column,
  "\n"
)

cat(
  "PIP column:",
  pip_column,
  "\n"
)

# ============================================================
# 6. Standardize gene and PIP fields
# ============================================================

dat[
  ,
  GENE_NORMALIZED := normalize_gene(
    get(gene_column)
  )
]

dat[
  ,
  PIP_NUMERIC := suppressWarnings(
    as.numeric(
      get(pip_column)
    )
  )
]

# ============================================================
# 7. Flag previously reported versus novel genes
# ============================================================

dat[
  ,
  PREVIOUSLY_REPORTED :=
    !is.na(GENE_NORMALIZED) &
    GENE_NORMALIZED %in% reported_genes
]

dat[
  ,
  GENE_STATUS := fifelse(
    PREVIOUSLY_REPORTED,
    "Previously_reported",
    "Novel"
  )
]

cat("\n")
cat("============================================\n")
cat("Previously reported vs novel classification\n")
cat("============================================\n")

cat(
  "Rows involving previously reported genes:",
  sum(
    dat$PREVIOUSLY_REPORTED,
    na.rm = TRUE
  ),
  "\n"
)

cat(
  "Unique previously reported genes in current results:",
  uniqueN(
    dat[
      PREVIOUSLY_REPORTED == TRUE,
      GENE_NORMALIZED
    ]
  ),
  "\n"
)

cat(
  "Unique novel genes in current results:",
  uniqueN(
    dat[
      PREVIOUSLY_REPORTED == FALSE &
        !is.na(GENE_NORMALIZED),
      GENE_NORMALIZED
    ]
  ),
  "\n"
)

# ============================================================
# 8. ALL PIP > 0.8 results
#
# Includes:
#   - previously reported genes
#   - novel genes
# ============================================================

all_results <- dat[
  !is.na(GENE_NORMALIZED) &
    !is.na(PIP_NUMERIC) &
    PIP_NUMERIC > 0.8
]

cat("\n")
cat("============================================\n")
cat("ALL PIP > 0.8 results\n")
cat("============================================\n")

cat(
  "All result rows:",
  nrow(all_results),
  "\n"
)

cat(
  "All unique genes:",
  uniqueN(
    all_results$GENE_NORMALIZED
  ),
  "\n"
)

cat(
  "Previously reported unique genes:",
  uniqueN(
    all_results[
      PREVIOUSLY_REPORTED == TRUE,
      GENE_NORMALIZED
    ]
  ),
  "\n"
)

cat(
  "Novel unique genes:",
  uniqueN(
    all_results[
      PREVIOUSLY_REPORTED == FALSE,
      GENE_NORMALIZED
    ]
  ),
  "\n"
)

# ============================================================
# 9. Format ALL results
# ============================================================

all_results_final <- all_results[
  ,
  .(
    GENE = GENE_NORMALIZED,

    CHR = get(
      chr_column
    ),

    TWAS.Z = suppressWarnings(
      as.numeric(
        get(
          twas_z_column
        )
      )
    ),

    TWAS.P = suppressWarnings(
      as.numeric(
        get(
          twas_p_column
        )
      )
    ),

    race = standardize_population(
      get(
        race_column
      )
    ),

    cell_type = as.character(
      get(
        cell_type_column
      )
    ),

    bonf_global = get(
      bonf_column
    ),

    PIP = PIP_NUMERIC,

    PREVIOUSLY_REPORTED =
      PREVIOUSLY_REPORTED,

    GENE_STATUS =
      GENE_STATUS
  )
]

# ============================================================
# 10. Remove exact duplicate ALL rows only
#
# Population/cell-type-specific associations are preserved.
# ============================================================

all_results_final <- unique(
  all_results_final
)

setorder(
  all_results_final,
  race,
  CHR,
  GENE,
  -PIP,
  TWAS.P,
  cell_type
)

# ============================================================
# 11. Write complete ALL result table
# ============================================================

fwrite(
  all_results_final,
  file = output_all_file,
  sep = "\t",
  quote = FALSE,
  na = "NA"
)

# ============================================================
# 12. Unique ALL gene list
# ============================================================

unique_all_genes <- sort(
  unique(
    all_results_final$GENE
  )
)

fwrite(
  data.table(
    GENE = unique_all_genes
  ),
  file = output_all_gene_file,
  sep = "\t",
  quote = FALSE
)

# ============================================================
# 13. Population summary for ALL results
# ============================================================

all_population_summary <- all_results_final[
  ,
  .(
    N_ROWS = .N,

    N_UNIQUE_GENES = uniqueN(
      GENE
    ),

    N_PREVIOUSLY_REPORTED_GENES = uniqueN(
      GENE[
        PREVIOUSLY_REPORTED == TRUE
      ]
    ),

    N_NOVEL_GENES = uniqueN(
      GENE[
        PREVIOUSLY_REPORTED == FALSE
      ]
    ),

    N_CELL_TYPES = uniqueN(
      cell_type
    ),

    MIN_TWAS_P = safe_min(
      TWAS.P
    ),

    MAX_PIP = safe_max(
      PIP
    )
  ),
  by = race
]

# ============================================================
# 14. Add overall ALL-population summary
# ============================================================

all_overall_summary <- all_results_final[
  ,
  .(
    race = "ALL",

    N_ROWS = .N,

    N_UNIQUE_GENES = uniqueN(
      GENE
    ),

    N_PREVIOUSLY_REPORTED_GENES = uniqueN(
      GENE[
        PREVIOUSLY_REPORTED == TRUE
      ]
    ),

    N_NOVEL_GENES = uniqueN(
      GENE[
        PREVIOUSLY_REPORTED == FALSE
      ]
    ),

    # population + cell type combination
    N_CELL_TYPES = uniqueN(
      paste(
        race,
        cell_type,
        sep = "__"
      )
    ),

    MIN_TWAS_P = safe_min(
      TWAS.P
    ),

    MAX_PIP = safe_max(
      PIP
    )
  )
]

all_population_summary <- rbind(
  all_population_summary,
  all_overall_summary,
  fill = TRUE
)

all_population_summary[
  ,
  race_order := match(
    race,
    c(
      "AFB",
      "ASH",
      "EUB",
      "ALL"
    )
  )
]

setorder(
  all_population_summary,
  race_order
)

all_population_summary[
  ,
  race_order := NULL
]

fwrite(
  all_population_summary,
  file = output_all_summary_file,
  sep = "\t",
  quote = FALSE,
  na = "NA"
)

# ============================================================
# 15. Select NOVEL PIP > 0.8 results
#
# Exclude genes appearing in ANY reported TWAS list.
# ============================================================

novel_results <- dat[
  !is.na(GENE_NORMALIZED) &
    !GENE_NORMALIZED %in% reported_genes &
    !is.na(PIP_NUMERIC) &
    PIP_NUMERIC > 0.8
]

cat("\n")
cat("============================================\n")
cat("NOVEL PIP > 0.8 results\n")
cat("============================================\n")

cat(
  "Novel rows after exclusion of all reported TWAS genes:",
  nrow(novel_results),
  "\n"
)

cat(
  "Unique novel genes:",
  uniqueN(
    novel_results$GENE_NORMALIZED
  ),
  "\n"
)

# ============================================================
# 16. Format NOVEL results
# ============================================================

novel_results_final <- novel_results[
  ,
  .(
    GENE = GENE_NORMALIZED,

    CHR = get(
      chr_column
    ),

    TWAS.Z = suppressWarnings(
      as.numeric(
        get(
          twas_z_column
        )
      )
    ),

    TWAS.P = suppressWarnings(
      as.numeric(
        get(
          twas_p_column
        )
      )
    ),

    race = standardize_population(
      get(
        race_column
      )
    ),

    cell_type = as.character(
      get(
        cell_type_column
      )
    ),

    bonf_global = get(
      bonf_column
    ),

    PIP = PIP_NUMERIC
  )
]

# ============================================================
# 17. Remove exact duplicate NOVEL rows only
#
# Preserve separate population/cell-type associations.
# ============================================================

novel_results_final <- unique(
  novel_results_final
)

setorder(
  novel_results_final,
  race,
  CHR,
  GENE,
  -PIP,
  TWAS.P,
  cell_type
)

# ============================================================
# 18. Write complete NOVEL result table
# ============================================================

fwrite(
  novel_results_final,
  file = output_novel_file,
  sep = "\t",
  quote = FALSE,
  na = "NA"
)

# ============================================================
# 19. Unique NOVEL gene list
# ============================================================

unique_novel_genes <- sort(
  unique(
    novel_results_final$GENE
  )
)

fwrite(
  data.table(
    GENE = unique_novel_genes
  ),
  file = output_novel_gene_file,
  sep = "\t",
  quote = FALSE
)

# ============================================================
# 20. Population summary for NOVEL results
# ============================================================

novel_population_summary <- novel_results_final[
  ,
  .(
    N_ROWS = .N,

    N_UNIQUE_GENES = uniqueN(
      GENE
    ),

    N_CELL_TYPES = uniqueN(
      cell_type
    ),

    MIN_TWAS_P = safe_min(
      TWAS.P
    ),

    MAX_PIP = safe_max(
      PIP
    )
  ),
  by = race
]

# ============================================================
# 21. Add overall ALL-population row to NOVEL summary
# ============================================================

novel_overall_summary <- novel_results_final[
  ,
  .(
    race = "ALL",

    N_ROWS = .N,

    N_UNIQUE_GENES = uniqueN(
      GENE
    ),

    N_CELL_TYPES = uniqueN(
      paste(
        race,
        cell_type,
        sep = "__"
      )
    ),

    MIN_TWAS_P = safe_min(
      TWAS.P
    ),

    MAX_PIP = safe_max(
      PIP
    )
  )
]

novel_population_summary <- rbind(
  novel_population_summary,
  novel_overall_summary,
  fill = TRUE
)

novel_population_summary[
  ,
  race_order := match(
    race,
    c(
      "AFB",
      "ASH",
      "EUB",
      "ALL"
    )
  )
]

setorder(
  novel_population_summary,
  race_order
)

novel_population_summary[
  ,
  race_order := NULL
]

fwrite(
  novel_population_summary,
  file = output_novel_summary_file,
  sep = "\t",
  quote = FALSE,
  na = "NA"
)

# ============================================================
# 22. Final checks
# ============================================================

cat("\n")
cat("============================================\n")
cat("Analysis completed\n")
cat("============================================\n")

cat(
  "\nNumber of reported TWAS files used:",
  length(reported_files),
  "\n"
)

cat(
  "Unique union of reported TWAS genes:",
  length(reported_genes),
  "\n"
)

# ------------------------------------------------------------
# ALL results
# ------------------------------------------------------------

cat("\n")
cat("--------------------------------------------\n")
cat("ALL PIP > 0.8 results\n")
cat("--------------------------------------------\n")

cat(
  "All result rows:",
  nrow(all_results_final),
  "\n"
)

cat(
  "All unique genes:",
  length(unique_all_genes),
  "\n"
)

cat(
  "Previously reported unique genes:",
  uniqueN(
    all_results_final[
      PREVIOUSLY_REPORTED == TRUE,
      GENE
    ]
  ),
  "\n"
)

cat(
  "Novel unique genes:",
  uniqueN(
    all_results_final[
      PREVIOUSLY_REPORTED == FALSE,
      GENE
    ]
  ),
  "\n"
)

cat("\nALL population summary:\n")

print(
  all_population_summary
)

# ------------------------------------------------------------
# NOVEL results
# ------------------------------------------------------------

cat("\n")
cat("--------------------------------------------\n")
cat("NOVEL PIP > 0.8 results\n")
cat("--------------------------------------------\n")

cat(
  "Novel result rows:",
  nrow(novel_results_final),
  "\n"
)

cat(
  "Unique novel genes:",
  length(unique_novel_genes),
  "\n"
)

cat("\nNOVEL population summary:\n")

print(
  novel_population_summary
)

# ------------------------------------------------------------
# Reported gene-list summary
# ------------------------------------------------------------

cat("\n")
cat("--------------------------------------------\n")
cat("Previously reported TWAS lists\n")
cat("--------------------------------------------\n")

print(
  reported_summary
)

# ============================================================
# 23. Output files
# ============================================================

cat("\n")
cat("============================================\n")
cat("OUTPUT FILES\n")
cat("============================================\n")

cat("\n[ALL genes]\n")

cat(
  "Complete results:\n",
  output_all_file,
  "\n\n"
)

cat(
  "Unique genes:\n",
  output_all_gene_file,
  "\n\n"
)

cat(
  "Population summary:\n",
  output_all_summary_file,
  "\n"
)

cat("\n[NOVEL genes]\n")

cat(
  "Complete results:\n",
  output_novel_file,
  "\n\n"
)

cat(
  "Unique genes:\n",
  output_novel_gene_file,
  "\n\n"
)

cat(
  "Population summary:\n",
  output_novel_summary_file,
  "\n"
)

cat("\n[Previously reported TWAS lists]\n")

cat(
  "Reported-list summary:\n",
  output_reported_summary_file,
  "\n"
)

cat("\nDone.\n")