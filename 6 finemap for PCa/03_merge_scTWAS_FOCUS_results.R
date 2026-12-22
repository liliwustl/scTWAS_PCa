#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(data.table)
})

# ============================================================
# 0. Paths and settings
# ============================================================

PROJECT_DIR <- "/mnt/Data1/sliu7/data/sliu/project/single_cell"

SCTWAS_FILE <- file.path(
  PROJECT_DIR,
  "08_association",
  "PCa_bonf_sig_global.txt"
)

FOCUS_DIR <- file.path(
  PROJECT_DIR,
  "10_focus_finemap_popoulation_celltype",
  "02_finemap_PCa"
)

OUT_DIR <- file.path(
  PROJECT_DIR,
  "03_merge_scTWAS_FOCUS"
)

dir.create(
  OUT_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

# High-confidence FOCUS PIP threshold
PIP_THRESHOLD <- 0.80

# ============================================================
# 1. Helper functions
# ============================================================

file_nonempty <- function(path) {

  file.exists(path) &&
    !is.na(file.info(path)$size) &&
    file.info(path)$size > 0
}

normalize_ensembl <- function(x) {

  x <- as.character(x)

  # ENSG00000123456.12 -> ENSG00000123456
  sub("\\.[0-9]+$", "", x)
}

normalize_gene_symbol <- function(x) {

  x <- as.character(x)
  x <- trimws(x)
  x[x == ""] <- NA_character_

  toupper(x)
}

normalize_chr <- function(x) {

  x <- as.character(x)
  sub("^chr", "", x, ignore.case = TRUE)
}

safe_first <- function(x) {

  x <- x[!is.na(x)]

  if (length(x) == 0L) {
    return(NA)
  }

  x[1L]
}

safe_max <- function(x) {

  x <- suppressWarnings(as.numeric(x))
  x <- x[is.finite(x)]

  if (length(x) == 0L) {
    return(NA_real_)
  }

  max(x)
}

safe_min <- function(x) {

  x <- suppressWarnings(as.numeric(x))
  x <- x[is.finite(x)]

  if (length(x) == 0L) {
    return(NA_real_)
  }

  min(x)
}

# ============================================================
# 2. Read significant scTWAS results
# ============================================================

if (!file_nonempty(SCTWAS_FILE)) {
  stop(
    "scTWAS file does not exist or is empty:\n",
    SCTWAS_FILE
  )
}

message("Reading scTWAS results: ", SCTWAS_FILE)

sctwas <- fread(
  SCTWAS_FILE,
  sep = "\t",
  header = TRUE,
  na.strings = c("NA", "NaN", ""),
  showProgress = TRUE
)

required_sctwas_columns <- c(
  "FILE",
  "ID",
  "CHR",
  "TWAS.Z",
  "TWAS.P",
  "race",
  "cell_type"
)

missing_sctwas_columns <- setdiff(
  required_sctwas_columns,
  names(sctwas)
)

if (length(missing_sctwas_columns) > 0L) {
  stop(
    "Missing required scTWAS columns:\n",
    paste(
      missing_sctwas_columns,
      collapse = ", "
    )
  )
}

# Extract Ensembl gene ID from FUSION weight path
#
# Example:
# ../07_generate_cis_models/WEIGHTS/AFB_B.M.K/
# ENSG00000254166.wgt.RDat
sctwas[
  ,
  ENSG_ID := basename(FILE)
]

sctwas[
  ,
  ENSG_ID := sub(
    "\\.wgt\\.RDat$",
    "",
    ENSG_ID
  )
]

sctwas[
  ,
  ENSG_ID := normalize_ensembl(ENSG_ID)
]

sctwas[
  ,
  GENE_SYMBOL := normalize_gene_symbol(ID)
]

sctwas[
  ,
  POP_KEY := trimws(as.character(race))
]

sctwas[
  ,
  CELLTYPE_KEY := trimws(as.character(cell_type))
]

sctwas[
  ,
  CHR_KEY := normalize_chr(CHR)
]

sctwas[
  ,
  TWAS.Z := suppressWarnings(as.numeric(TWAS.Z))
]

sctwas[
  ,
  TWAS.P := suppressWarnings(as.numeric(TWAS.P))
]

sctwas[
  ,
  SCTWAS_ROW_ID := .I
]

message(
  "Significant scTWAS rows: ",
  nrow(sctwas)
)

# ============================================================
# 3. Find FOCUS result files
# ============================================================

focus_files <- list.files(
  FOCUS_DIR,
  pattern = "\\.focus\\.tsv$",
  recursive = TRUE,
  full.names = TRUE
)

focus_files <- focus_files[
  vapply(
    focus_files,
    file_nonempty,
    logical(1)
  )
]

if (length(focus_files) == 0L) {
  stop(
    "No nonempty .focus.tsv files were found under:\n",
    FOCUS_DIR
  )
}

message(
  "FOCUS result files found: ",
  length(focus_files)
)

# ============================================================
# 4. Read one FOCUS result file
# ============================================================

read_one_focus_file <- function(file) {

  normalized_focus_dir <- normalizePath(
    FOCUS_DIR,
    winslash = "/",
    mustWork = FALSE
  )

  normalized_file <- normalizePath(
    file,
    winslash = "/",
    mustWork = FALSE
  )

  prefix <- paste0(
    normalized_focus_dir,
    "/"
  )

  relative_path <- if (
    startsWith(
      normalized_file,
      prefix
    )
  ) {

    substring(
      normalized_file,
      nchar(prefix) + 1L
    )

  } else {

    basename(normalized_file)
  }

  path_parts <- strsplit(
    relative_path,
    "/",
    fixed = TRUE
  )[[1]]

  # Expected relative path:
  # AFB/B.N.L/PCa_AFB_B.N.L_chr13.focus.tsv
  if (length(path_parts) < 3L) {
    warning(
      "Unexpected FOCUS path structure: ",
      file
    )
    return(NULL)
  }

  population <- path_parts[1L]
  cell_type <- path_parts[2L]
  filename <- basename(file)

  chromosome <- sub(
    ".*_chr([0-9]+)\\.focus\\.tsv$",
    "\\1",
    filename
  )

  if (!grepl(
    "_chr[0-9]+\\.focus\\.tsv$",
    filename
  )) {

    chromosome <- NA_character_
  }

  focus <- tryCatch(
    fread(
      file,
      sep = "\t",
      header = TRUE,
      na.strings = c("NA", "NaN", ""),
      showProgress = FALSE
    ),
    error = function(e) {

      warning(
        "Failed to read ",
        file,
        ": ",
        conditionMessage(e)
      )

      NULL
    }
  )

  if (
    is.null(focus) ||
    nrow(focus) == 0L
  ) {

    return(NULL)
  }

  required_focus_columns <- c(
    "block",
    "ens_gene_id",
    "mol_name",
    "chrom",
    "twas_z_pop1",
    "pips_pop1",
    "in_cred_set_pop1"
  )

  missing_focus_columns <- setdiff(
    required_focus_columns,
    names(focus)
  )

  if (length(missing_focus_columns) > 0L) {

    warning(
      "Skipping FOCUS file with missing columns: ",
      file,
      "\nMissing: ",
      paste(
        missing_focus_columns,
        collapse = ", "
      )
    )

    return(NULL)
  }

  focus[
    ,
    POP_KEY := population
  ]

  focus[
    ,
    CELLTYPE_KEY := cell_type
  ]

  focus[
    ,
    CHR_KEY := normalize_chr(chromosome)
  ]

  focus[
    ,
    FOCUS_ENSG_ID := normalize_ensembl(
      ens_gene_id
    )
  ]

  focus[
    ,
    FOCUS_GENE_SYMBOL := normalize_gene_symbol(
      mol_name
    )
  ]

  focus[
    ,
    FOCUS_TWAS_Z := suppressWarnings(
      as.numeric(twas_z_pop1)
    )
  ]

  focus[
    ,
    FOCUS_PIP := suppressWarnings(
      as.numeric(pips_pop1)
    )
  ]

  focus[
    ,
    FOCUS_IN_CREDIBLE_SET :=
      suppressWarnings(
        as.integer(in_cred_set_pop1)
      ) == 1L
  ]

  focus[
    ,
    FOCUS_BLOCK := as.character(block)
  ]

  focus[
    ,
    FOCUS_FILE := file
  ]

  # Optional columns
  focus[
    ,
    FOCUS_LD_REGION :=
      if ("ldregion_pop1" %in% names(focus)) {
        as.character(ldregion_pop1)
      } else {
        NA_character_
      }
  ]

  focus[
    ,
    FOCUS_TISSUE :=
      if ("tissue" %in% names(focus)) {
        as.character(tissue)
      } else {
        NA_character_
      }
  ]

  focus[
    ,
    FOCUS_REF_NAME :=
      if ("ref_name" %in% names(focus)) {
        as.character(ref_name)
      } else {
        NA_character_
      }
  ]

  focus[
    ,
    FOCUS_MODEL :=
      if ("inference_pop1" %in% names(focus)) {
        as.character(inference_pop1)
      } else {
        NA_character_
      }
  ]

  focus[
    ,
    FOCUS_CV_R2 :=
      if ("cv.R2_pop1" %in% names(focus)) {
        suppressWarnings(
          as.numeric(cv.R2_pop1)
        )
      } else {
        NA_real_
      }
  ]

  focus[
    ,
    FOCUS_CV_P :=
      if ("cv.R2.pval_pop1" %in% names(focus)) {
        suppressWarnings(
          as.numeric(cv.R2.pval_pop1)
        )
      } else {
        NA_real_
      }
  ]

  focus[
    ,
    FOCUS_BLOCK_GENES :=
      if ("block_genes" %in% names(focus)) {
        suppressWarnings(
          as.integer(block_genes)
        )
      } else {
        NA_integer_
      }
  ]

  focus[
    ,
    FOCUS_TX_START :=
      if ("tx_start" %in% names(focus)) {
        suppressWarnings(
          as.integer(tx_start)
        )
      } else {
        NA_integer_
      }
  ]

  focus[
    ,
    FOCUS_TX_STOP :=
      if ("tx_stop" %in% names(focus)) {
        suppressWarnings(
          as.integer(tx_stop)
        )
      } else {
        NA_integer_
      }
  ]

  focus[
    ,
    FOCUS_GENE_TYPE :=
      if ("type" %in% names(focus)) {
        as.character(type)
      } else {
        NA_character_
      }
  ]

  # Synthetic null model
  focus[
    ,
    IS_NULL_MODEL :=
      FOCUS_ENSG_ID == "NULL.MODEL" |
      FOCUS_GENE_SYMBOL == "NULL"
  ]

  # Gene PIP rank within each population × cell type × block
  focus[
    IS_NULL_MODEL == FALSE,
    FOCUS_PIP_RANK := frank(
      -FOCUS_PIP,
      ties.method = "min",
      na.last = "keep"
    ),
    by = .(
      POP_KEY,
      CELLTYPE_KEY,
      FOCUS_BLOCK
    )
  ]

  focus[
    IS_NULL_MODEL == TRUE,
    FOCUS_PIP_RANK := NA_integer_
  ]

  focus
}

# ============================================================
# 5. Read and combine FOCUS files
# ============================================================

focus_list <- lapply(
  focus_files,
  read_one_focus_file
)

focus_list <- Filter(
  Negate(is.null),
  focus_list
)

if (length(focus_list) == 0L) {
  stop(
    "FOCUS files were found, but none contained the expected ",
    "FOCUS v0.803 columns."
  )
}

focus_all <- rbindlist(
  focus_list,
  use.names = TRUE,
  fill = TRUE
)

message(
  "Combined FOCUS rows including NULL.MODEL: ",
  nrow(focus_all)
)

all_focus_file <- file.path(
  OUT_DIR,
  "all_FOCUS_results_including_NULL_MODEL.tsv.gz"
)

fwrite(
  focus_all,
  file = all_focus_file,
  sep = "\t",
  quote = FALSE,
  na = "NA",
  compress = "gzip"
)

# ============================================================
# 6. FOCUS block-level diagnostic summary
# ============================================================

focus_block_summary <- focus_all[
  ,
  .(
    n_rows = .N,

    n_actual_genes = sum(
      !IS_NULL_MODEL,
      na.rm = TRUE
    ),

    null_model_PIP = {
      x <- FOCUS_PIP[
        IS_NULL_MODEL %in% TRUE
      ]

      if (length(x) == 0L) {
        NA_real_
      } else {
        x[1L]
      }
    },

    max_gene_PIP = safe_max(
      FOCUS_PIP[
        IS_NULL_MODEL == FALSE
      ]
    ),

    top_gene = {
      x <- .SD[
        IS_NULL_MODEL == FALSE &
          !is.na(FOCUS_PIP)
      ]

      if (nrow(x) == 0L) {
        NA_character_
      } else {
        x$FOCUS_GENE_SYMBOL[
          which.max(x$FOCUS_PIP)
        ]
      }
    },

    n_genes_in_credible_set = sum(
      IS_NULL_MODEL == FALSE &
        FOCUS_IN_CREDIBLE_SET %in% TRUE,
      na.rm = TRUE
    ),

    total_PIP_including_null = sum(
      FOCUS_PIP,
      na.rm = TRUE
    )
  ),
  by = .(
    POP_KEY,
    CELLTYPE_KEY,
    CHR_KEY,
    FOCUS_BLOCK,
    FOCUS_LD_REGION,
    FOCUS_FILE
  )
]

focus_block_summary_file <- file.path(
  OUT_DIR,
  "FOCUS_block_level_summary.tsv"
)

fwrite(
  focus_block_summary,
  file = focus_block_summary_file,
  sep = "\t",
  quote = FALSE,
  na = "NA"
)

# ============================================================
# 7. Remove NULL.MODEL before matching
# ============================================================

focus_genes <- focus_all[
  IS_NULL_MODEL == FALSE
]

focus_match <- unique(
  focus_genes[
    ,
    .(
      POP_KEY,
      CELLTYPE_KEY,
      CHR_KEY,
      FOCUS_ENSG_ID,
      FOCUS_GENE_SYMBOL,
      FOCUS_BLOCK,
      FOCUS_LD_REGION,
      FOCUS_TWAS_Z,
      FOCUS_PIP,
      FOCUS_PIP_RANK,
      FOCUS_IN_CREDIBLE_SET,
      FOCUS_TISSUE,
      FOCUS_REF_NAME,
      FOCUS_MODEL,
      FOCUS_CV_R2,
      FOCUS_CV_P,
      FOCUS_BLOCK_GENES,
      FOCUS_TX_START,
      FOCUS_TX_STOP,
      FOCUS_GENE_TYPE,
      FOCUS_FILE
    )
  ]
)

message(
  "Actual FOCUS gene rows: ",
  nrow(focus_match)
)

# ============================================================
# 8. Primary merge using Ensembl gene ID
# ============================================================

focus_by_ensembl <- focus_match[
  !is.na(FOCUS_ENSG_ID) &
    grepl(
      "^ENSG[0-9]+$",
      FOCUS_ENSG_ID
    )
]

merged_ensembl <- merge(
  sctwas,
  focus_by_ensembl,
  by.x = c(
    "POP_KEY",
    "CELLTYPE_KEY",
    "CHR_KEY",
    "ENSG_ID"
  ),
  by.y = c(
    "POP_KEY",
    "CELLTYPE_KEY",
    "CHR_KEY",
    "FOCUS_ENSG_ID"
  ),
  all.x = TRUE,
  allow.cartesian = TRUE,
  sort = FALSE
)

merged_ensembl[
  !is.na(FOCUS_PIP),
  MATCH_METHOD := "ENSEMBL_ID"
]

matched_sctwas_ids <- unique(
  merged_ensembl[
    !is.na(FOCUS_PIP),
    SCTWAS_ROW_ID
  ]
)

unmatched_sctwas <- sctwas[
  !SCTWAS_ROW_ID %in% matched_sctwas_ids
]

# ============================================================
# 9. Secondary merge using gene symbol
# ============================================================

focus_by_symbol <- focus_match[
  !is.na(FOCUS_GENE_SYMBOL) &
    nzchar(FOCUS_GENE_SYMBOL)
]

merged_symbol <- merge(
  unmatched_sctwas,
  focus_by_symbol,
  by.x = c(
    "POP_KEY",
    "CELLTYPE_KEY",
    "CHR_KEY",
    "GENE_SYMBOL"
  ),
  by.y = c(
    "POP_KEY",
    "CELLTYPE_KEY",
    "CHR_KEY",
    "FOCUS_GENE_SYMBOL"
  ),
  all.x = TRUE,
  allow.cartesian = TRUE,
  sort = FALSE
)

merged_symbol[
  !is.na(FOCUS_PIP),
  MATCH_METHOD := "GENE_SYMBOL"
]

# ============================================================
# 10. Combine Ensembl and symbol matches
# ============================================================

merged_all <- rbindlist(
  list(
    merged_ensembl,
    merged_symbol
  ),
  use.names = TRUE,
  fill = TRUE
)

# If one scTWAS row has a valid FOCUS match,
# remove the duplicated unmatched representation
merged_all[
  ,
  HAS_FOCUS_MATCH := any(
    !is.na(FOCUS_PIP)
  ),
  by = SCTWAS_ROW_ID
]

merged_all <- merged_all[
  !(
    HAS_FOCUS_MATCH == TRUE &
      is.na(FOCUS_PIP)
  )
]

# Reconstruct FOCUS gene symbol for Ensembl-ID matches
#
# During merge by Ensembl ID, the FOCUS symbol remains available
# as FOCUS_GENE_SYMBOL. During symbol matching, the joining symbol
# may be stored under GENE_SYMBOL.
if (!"FOCUS_GENE_SYMBOL" %in% names(merged_all)) {
  merged_all[
    ,
    FOCUS_GENE_SYMBOL := NA_character_
  ]
}

# ============================================================
# 11. Calculate concordance and integrated categories
# ============================================================

merged_all[
  ,
  TWAS_Z_DIRECTION_CONCORDANT := fifelse(
    !is.na(TWAS.Z) &
      !is.na(FOCUS_TWAS_Z) &
      TWAS.Z != 0 &
      FOCUS_TWAS_Z != 0,
    sign(TWAS.Z) == sign(FOCUS_TWAS_Z),
    NA
  )
]

merged_all[
  ,
  TWAS_Z_DIFFERENCE :=
    FOCUS_TWAS_Z - TWAS.Z
]

merged_all[
  ,
  ABS_TWAS_Z_DIFFERENCE :=
    abs(
      FOCUS_TWAS_Z - TWAS.Z
    )
]

merged_all[
  ,
  HIGH_CONFIDENCE :=
    !is.na(FOCUS_PIP) &
    FOCUS_PIP > PIP_THRESHOLD
]

merged_all[
  ,
  FOCUS_CREDIBLE_CANDIDATE :=
    FOCUS_IN_CREDIBLE_SET %in% TRUE
]

merged_all[
  ,
  INTEGRATED_CATEGORY := fifelse(
    is.na(FOCUS_PIP),
    "Bonferroni-significant scTWAS without FOCUS match",

    fifelse(
      TWAS_Z_DIRECTION_CONCORDANT == FALSE,
      "Matched but TWAS Z direction discordant",

      fifelse(
        is.na(TWAS_Z_DIRECTION_CONCORDANT),
        "Matched but TWAS Z concordance unavailable",

        fifelse(
          HIGH_CONFIDENCE,
          paste0(
            "Direction-concordant scTWAS + ",
            "FOCUS PIP > ",
            PIP_THRESHOLD
          ),

          fifelse(
            FOCUS_CREDIBLE_CANDIDATE,
            paste0(
              "Direction-concordant scTWAS + ",
              "FOCUS credible set"
            ),

            paste0(
              "Direction-concordant scTWAS + ",
              "FOCUS evaluated"
            )
          )
        )
      )
    )
  )
]

# ============================================================
# 12. Save complete unfiltered merge for audit/QC
# ============================================================

setorder(
  merged_all,
  POP_KEY,
  CELLTYPE_KEY,
  CHR_KEY,
  SCTWAS_ROW_ID,
  -FOCUS_PIP,
  na.last = TRUE
)

full_unfiltered_file <- file.path(
  OUT_DIR,
  "PCa_scTWAS_FOCUS_merged_all_unfiltered.tsv.gz"
)

fwrite(
  merged_all,
  file = full_unfiltered_file,
  sep = "\t",
  quote = FALSE,
  na = "NA",
  compress = "gzip"
)

# ============================================================
# 13. Retain only matched and direction-concordant results
# ============================================================

merged_concordant <- merged_all[
  !is.na(FOCUS_PIP) &
    !is.na(FOCUS_TWAS_Z) &
    !is.na(TWAS.Z) &
    TWAS_Z_DIRECTION_CONCORDANT == TRUE
]

setorder(
  merged_concordant,
  POP_KEY,
  CELLTYPE_KEY,
  CHR_KEY,
  -HIGH_CONFIDENCE,
  -FOCUS_IN_CREDIBLE_SET,
  -FOCUS_PIP,
  TWAS.P
)

message(
  "Matched and direction-concordant rows retained: ",
  nrow(merged_concordant)
)

concordant_output <- file.path(
  OUT_DIR,
  "PCa_scTWAS_FOCUS_matched_direction_concordant.tsv.gz"
)

fwrite(
  merged_concordant,
  file = concordant_output,
  sep = "\t",
  quote = FALSE,
  na = "NA",
  compress = "gzip"
)

# ============================================================
# 14. QC: unmatched, discordant, or unavailable concordance
# ============================================================

qc_results <- merged_all[
  is.na(FOCUS_PIP) |
    is.na(FOCUS_TWAS_Z) |
    is.na(TWAS.Z) |
    is.na(TWAS_Z_DIRECTION_CONCORDANT) |
    TWAS_Z_DIRECTION_CONCORDANT == FALSE
]

setorder(
  qc_results,
  POP_KEY,
  CELLTYPE_KEY,
  CHR_KEY,
  SCTWAS_ROW_ID,
  -FOCUS_PIP,
  na.last = TRUE
)

qc_file <- file.path(
  OUT_DIR,
  paste0(
    "PCa_scTWAS_FOCUS_unmatched_",
    "discordant_or_missing_Z_QC.tsv.gz"
  )
)

fwrite(
  qc_results,
  file = qc_file,
  sep = "\t",
  quote = FALSE,
  na = "NA",
  compress = "gzip"
)

# ============================================================
# 15. Best concordant FOCUS match per scTWAS row
# ============================================================

best_concordant <- copy(
  merged_concordant
)

setorder(
  best_concordant,
  SCTWAS_ROW_ID,
  -FOCUS_PIP,
  -FOCUS_IN_CREDIBLE_SET,
  na.last = TRUE
)

best_concordant <- best_concordant[
  ,
  .SD[1L],
  by = SCTWAS_ROW_ID
]

best_concordant_file <- file.path(
  OUT_DIR,
  "PCa_scTWAS_FOCUS_best_concordant_match_per_TWAS_gene.tsv"
)

fwrite(
  best_concordant,
  file = best_concordant_file,
  sep = "\t",
  quote = FALSE,
  na = "NA"
)

# ============================================================
# 16. Direction-concordant high-confidence results
# ============================================================

high_confidence <- merged_concordant[
  FOCUS_PIP > PIP_THRESHOLD
]

setorder(
  high_confidence,
  -FOCUS_PIP,
  TWAS.P
)

high_confidence_file <- file.path(
  OUT_DIR,
  paste0(
    "PCa_high_confidence_scTWAS_FOCUS_",
    "direction_concordant_PIP_gt_0.8.tsv"
  )
)

fwrite(
  high_confidence,
  file = high_confidence_file,
  sep = "\t",
  quote = FALSE,
  na = "NA"
)

# ============================================================
# 17. Direction-concordant credible-set candidates
# ============================================================

credible_candidates <- merged_concordant[
  FOCUS_IN_CREDIBLE_SET == TRUE
]

setorder(
  credible_candidates,
  POP_KEY,
  CELLTYPE_KEY,
  CHR_KEY,
  FOCUS_BLOCK,
  -FOCUS_PIP
)

credible_file <- file.path(
  OUT_DIR,
  paste0(
    "PCa_scTWAS_FOCUS_direction_concordant_",
    "credible_set_candidates.tsv"
  )
)

fwrite(
  credible_candidates,
  file = credible_file,
  sep = "\t",
  quote = FALSE,
  na = "NA"
)

# ============================================================
# 18. Direction-concordant results with PIP > 0
# ============================================================

positive_pip <- merged_concordant[
  FOCUS_PIP > 0
]

positive_pip_file <- file.path(
  OUT_DIR,
  paste0(
    "PCa_scTWAS_FOCUS_direction_concordant_",
    "PIP_gt_0.tsv.gz"
  )
)

fwrite(
  positive_pip,
  file = positive_pip_file,
  sep = "\t",
  quote = FALSE,
  na = "NA",
  compress = "gzip"
)

# ============================================================
# 19. Gene-level summary using concordant results only
# ============================================================

gene_summary <- merged_concordant[
  ,
  .(
    gene_symbol = safe_first(GENE_SYMBOL),
    ensembl_id = safe_first(ENSG_ID),

    n_concordant_records = .N,

    n_populations = uniqueN(
      POP_KEY
    ),

    n_cell_types = uniqueN(
      CELLTYPE_KEY
    ),

    n_FOCUS_blocks = uniqueN(
      FOCUS_BLOCK
    ),

    max_FOCUS_PIP = safe_max(
      FOCUS_PIP
    ),

    n_PIP_gt_0_8 = sum(
      FOCUS_PIP > PIP_THRESHOLD,
      na.rm = TRUE
    ),

    n_credible_set_records = sum(
      FOCUS_IN_CREDIBLE_SET %in% TRUE,
      na.rm = TRUE
    ),

    min_scTWAS_P = safe_min(
      TWAS.P
    ),

    max_abs_scTWAS_Z = safe_max(
      abs(TWAS.Z)
    ),

    max_abs_FOCUS_TWAS_Z = safe_max(
      abs(FOCUS_TWAS_Z)
    ),

    populations = paste(
      sort(
        unique(POP_KEY)
      ),
      collapse = ";"
    ),

    cell_types = paste(
      sort(
        unique(CELLTYPE_KEY)
      ),
      collapse = ";"
    )
  ),
  by = .(
    GENE_SYMBOL,
    ENSG_ID
  )
]

setorder(
  gene_summary,
  -n_PIP_gt_0_8,
  -n_credible_set_records,
  -max_FOCUS_PIP,
  min_scTWAS_P
)

gene_summary_file <- file.path(
  OUT_DIR,
  paste0(
    "PCa_scTWAS_FOCUS_direction_concordant_",
    "gene_level_summary.tsv"
  )
)

fwrite(
  gene_summary,
  file = gene_summary_file,
  sep = "\t",
  quote = FALSE,
  na = "NA"
)

# ============================================================
# 20. Summary statistics
# ============================================================

n_sctwas_with_any_focus_match <- uniqueN(
  merged_all[
    !is.na(FOCUS_PIP),
    SCTWAS_ROW_ID
  ]
)

n_sctwas_concordant <- uniqueN(
  merged_concordant[
    ,
    SCTWAS_ROW_ID
  ]
)

n_sctwas_discordant <- uniqueN(
  merged_all[
    TWAS_Z_DIRECTION_CONCORDANT == FALSE,
    SCTWAS_ROW_ID
  ]
)

n_sctwas_missing_concordance <- uniqueN(
  merged_all[
    !is.na(FOCUS_PIP) &
      is.na(TWAS_Z_DIRECTION_CONCORDANT),
    SCTWAS_ROW_ID
  ]
)

n_sctwas_without_focus <- uniqueN(
  merged_all[
    is.na(FOCUS_PIP),
    SCTWAS_ROW_ID
  ]
)

summary_table <- data.table(
  metric = c(
    "Bonferroni-significant scTWAS rows",
    "FOCUS files successfully read",
    "FOCUS rows including NULL.MODEL",
    "Actual FOCUS gene rows",
    "Unique scTWAS rows with any FOCUS match",
    "Unique scTWAS rows direction concordant",
    "Unique scTWAS rows direction discordant",
    "Unique matched scTWAS rows with unavailable concordance",
    "Unique scTWAS rows without FOCUS match",
    "Concordant FOCUS records",
    "Concordant records with PIP > 0.80",
    "Concordant credible-set records"
  ),

  value = c(
    nrow(sctwas),
    length(focus_list),
    nrow(focus_all),
    nrow(focus_match),
    n_sctwas_with_any_focus_match,
    n_sctwas_concordant,
    n_sctwas_discordant,
    n_sctwas_missing_concordance,
    n_sctwas_without_focus,
    nrow(merged_concordant),
    nrow(high_confidence),
    nrow(credible_candidates)
  )
)

summary_file <- file.path(
  OUT_DIR,
  "PCa_scTWAS_FOCUS_merge_summary.tsv"
)

fwrite(
  summary_table,
  file = summary_file,
  sep = "\t",
  quote = FALSE,
  na = "NA"
)

print(summary_table)

# ============================================================
# 21. Final messages
# ============================================================

message("============================================================")
message("scTWAS–FOCUS integration completed.")
message("")
message("Main direction-concordant result:")
message(concordant_output)
message("")
message("Best concordant FOCUS match per scTWAS row:")
message(best_concordant_file)
message("")
message("Direction-concordant PIP > 0.80:")
message(high_confidence_file)
message("")
message("Direction-concordant credible-set candidates:")
message(credible_file)
message("")
message("Direction-concordant gene-level summary:")
message(gene_summary_file)
message("")
message("Unmatched/discordant/missing-Z QC:")
message(qc_file)
message("")
message("Complete unfiltered merge:")
message(full_unfiltered_file)
message("")
message("FOCUS block-level summary:")
message(focus_block_summary_file)
message("")
message("Summary:")
message(summary_file)
message("============================================================")