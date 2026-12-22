#!/usr/bin/env Rscript

# ============================================================
# estimate_hsq_only.R
#
# Purpose:
#   Re-estimate cis-heritability ONLY for all
#   population x cell type x gene models.
#
# Does NOT:
#   - train prediction models
#   - perform cross-validation
#   - generate .wgt.RDat
#
# Reproduces the heritability part of:
#   FUSION.compute_weights_modified.R
#
# For each gene:
#
#   1. Match genotype + phenotype + covariate donors
#   2. Generate temporary PLINK genotype
#   3. Generate GRM
#   4. Run GCTA REML
#   5. Extract:
#        V(G)/Vp
#        SE
#        LRT P-value
#
# Output:
#   WEIGHTS/<POP>_<CELLTYPE>/<GENE>.hsq
#
# Plus combined summary tables.
#
# ============================================================


# ============================================================
# 0. Libraries
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(parallel)
})


# ============================================================
# 1. Settings
# ============================================================

races <- c(
  "AFB",
  "ASH",
  "EUB"
)


# Parallel GCTA jobs
#
# GCTA REML can be memory/I/O intensive.
# 100 simultaneous jobs may be excessive.
N_CORES <- 50L


# Skip existing valid .hsq files
SKIP_EXISTING <- TRUE


# ============================================================
# 2. Software
# ============================================================

PLINK <-
  "/mnt/Data1/sliu7/mnt/lvm_vol_2/sliu/pipeline/TWAS_fusion/bin/plink"

GCTA <-
  "/mnt/Data1/sliu7/mnt/lvm_vol_2/sliu/pipeline/TWAS_fusion/bin/gcta_nr_robust"


# ============================================================
# 3. Paths
#
# Run this script from the same directory where you previously
# ran your weight-generation code.
#
# Expected:
#
# AFB/<celltype>/*.bed/bim/fam
# ASH/<celltype>/*
# EUB/<celltype>/*
#
# ../03_cell_type_phenotype/
# ../02_covariate/
#
# WEIGHTS/
# ============================================================

weight_root <- "WEIGHTS"

tmp_root <- "HSQ_TMP"

summary_root <- "HSQ_SUMMARY"


dir.create(
  weight_root,
  recursive = TRUE,
  showWarnings = FALSE
)


dir.create(
  tmp_root,
  recursive = TRUE,
  showWarnings = FALSE
)


dir.create(
  summary_root,
  recursive = TRUE,
  showWarnings = FALSE
)


# ============================================================
# 4. Check software
# ============================================================

if (!file.exists(PLINK)) {

  stop(
    "PLINK not found:\n",
    PLINK
  )
}


if (!file.exists(GCTA)) {

  stop(
    "GCTA not found:\n",
    GCTA
  )
}


# ============================================================
# 5. Safe command runner
# ============================================================

run_cmd <- function(
  command,
  args,
  stdout = NULL,
  stderr = NULL
) {

  status <- system2(
    command = command,
    args = args,
    stdout = stdout,
    stderr = stderr
  )

  as.integer(status)
}


# ============================================================
# 6. Read IDs from FAM
# ============================================================

read_fam_ids <- function(fam_file) {

  x <- fread(
    fam_file,
    header = FALSE,
    select = 1:2
  )

  setnames(
    x,
    c(
      "FID",
      "IID"
    )
  )

  x[
    ,
    `:=`(
      FID = as.character(FID),
      IID = as.character(IID)
    )
  ]

  unique(
    x,
    by = c(
      "FID",
      "IID"
    )
  )
}


# ============================================================
# 7. Read phenotype IDs
#
# Phenotype files have:
#
# FID IID phenotype
#
# no header in your FUSION workflow
# ============================================================

read_pheno <- function(pheno_file) {

  x <- fread(
    pheno_file,
    header = FALSE
  )

  if (ncol(x) < 3L) {

    stop(
      "Phenotype file has fewer than 3 columns: ",
      pheno_file
    )
  }

  x <- x[
    ,
    1:3
  ]

  setnames(
    x,
    c(
      "FID",
      "IID",
      "PHENO"
    )
  )

  x[
    ,
    `:=`(
      FID = as.character(FID),
      IID = as.character(IID),
      PHENO = as.numeric(PHENO)
    )
  ]

  x[
    is.finite(PHENO)
  ]
}


# ============================================================
# 8. Read covariate IDs
#
# Your modified FUSION script uses:
#
# read.table(opt$covar, head = TRUE)
#
# so these files are assumed to have a header.
# ============================================================

read_covar_ids <- function(covar_file) {

  x <- fread(
    covar_file,
    header = TRUE,
    select = 1:2
  )

  setnames(
    x,
    1:2,
    c(
      "FID",
      "IID"
    )
  )

  x[
    ,
    `:=`(
      FID = as.character(FID),
      IID = as.character(IID)
    )
  ]

  unique(
    x,
    by = c(
      "FID",
      "IID"
    )
  )
}


# ============================================================
# 9. Extract hsq results from GCTA .hsq
# ============================================================

extract_hsq <- function(hsq_file) {

  if (
    !file.exists(hsq_file) ||
    file.info(hsq_file)$size == 0
  ) {

    return(
      list(
        HSQ = NA_real_,
        HSQ_SE = NA_real_,
        HSQ_P = NA_real_
      )
    )
  }


  hsq <- tryCatch(

    fread(
      hsq_file,
      header = FALSE,
      fill = TRUE
    ),

    error = function(e) NULL

  )


  if (is.null(hsq)) {

    return(
      list(
        HSQ = NA_real_,
        HSQ_SE = NA_real_,
        HSQ_P = NA_real_
      )
    )
  }


  # ----------------------------------------------------------
  # V(G)/Vp
  #
  # Typical GCTA row:
  #
  # V(G)/Vp    estimate    SE
  # ----------------------------------------------------------

  h2_row <- hsq[
    V1 == "V(G)/Vp"
  ]


  if (nrow(h2_row) > 0L) {

    h2 <-
      suppressWarnings(
        as.numeric(
          h2_row$V2[1]
        )
      )

    h2_se <-
      suppressWarnings(
        as.numeric(
          h2_row$V3[1]
        )
      )

  } else {

    h2 <- NA_real_
    h2_se <- NA_real_

  }


  # ----------------------------------------------------------
  # LRT P
  # ----------------------------------------------------------

  p_row <- hsq[
    V1 == "Pval"
  ]


  if (nrow(p_row) > 0L) {

    h2_p <-
      suppressWarnings(
        as.numeric(
          p_row$V2[1]
        )
      )

  } else {

    h2_p <- NA_real_

  }


  list(
    HSQ = h2,
    HSQ_SE = h2_se,
    HSQ_P = h2_p
  )
}


# ============================================================
# 10. Process one gene
# ============================================================

estimate_one_gene_hsq <- function(
  race,
  cell_type,
  bim_file
) {


  # ==========================================================
  # Gene / genotype prefix
  # ==========================================================

  gene_id <- sub(
    "\\.bim$",
    "",
    basename(
      bim_file
    )
  )


  bfile <- sub(
    "\\.bim$",
    "",
    bim_file
  )


  fam_file <- paste0(
    bfile,
    ".fam"
  )


  bed_file <- paste0(
    bfile,
    ".bed"
  )


  # ==========================================================
  # Input phenotype/covariate
  # ==========================================================

  pheno_file <- file.path(
    "..",
    "03_cell_type_phenotype",
    race,
    cell_type,
    paste0(
      gene_id,
      "_rankTransform.txt"
    )
  )


  covar_file <- file.path(
    "..",
    "02_covariate",
    paste0(
      race,
      "_",
      cell_type,
      "_NS.cov.txt"
    )
  )


  # ==========================================================
  # Output
  # ==========================================================

  out_dir <- file.path(
    weight_root,
    paste0(
      race,
      "_",
      cell_type
    )
  )


  dir.create(
    out_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )


  out_hsq <- file.path(
    out_dir,
    paste0(
      gene_id,
      ".hsq"
    )
  )


  # ==========================================================
  # Restart
  # ==========================================================

  if (
    SKIP_EXISTING &&
    file.exists(out_hsq) &&
    file.info(out_hsq)$size > 0
  ) {

    old <- tryCatch(
      fread(
        out_hsq
      ),
      error = function(e) NULL
    )


    if (
      !is.null(old) &&
      nrow(old) >= 1L &&
      all(
        c(
          "HSQ",
          "HSQ_P"
        ) %in%
          names(old)
      )
    ) {

      return(
        data.table(

          POP =
            race,

          CELLTYPE =
            cell_type,

          GENE =
            gene_id,

          N =
            if (
              "N" %in% names(old)
            ) {
              old$N[1]
            } else {
              NA_integer_
            },

          N_SNP =
            if (
              "N_SNP" %in% names(old)
            ) {
              old$N_SNP[1]
            } else {
              NA_integer_
            },

          HSQ =
            old$HSQ[1],

          HSQ_SE =
            if (
              "HSQ_SE" %in% names(old)
            ) {
              old$HSQ_SE[1]
            } else {
              NA_real_
            },

          HSQ_P =
            old$HSQ_P[1],

          STATUS =
            "EXISTING",

          HSQ_FILE =
            out_hsq

        )
      )
    }

  }


  # ==========================================================
  # Check input files
  # ==========================================================

  required <- c(
    bed_file,
    bim_file,
    fam_file,
    pheno_file,
    covar_file
  )


  missing <- required[
    !file.exists(
      required
    )
  ]


  if (length(missing) > 0L) {

    return(
      data.table(

        POP =
          race,

        CELLTYPE =
          cell_type,

        GENE =
          gene_id,

        N =
          NA_integer_,

        N_SNP =
          NA_integer_,

        HSQ =
          NA_real_,

        HSQ_SE =
          NA_real_,

        HSQ_P =
          NA_real_,

        STATUS =
          paste0(
            "MISSING_INPUT:",
            basename(
              missing[1]
            )
          ),

        HSQ_FILE =
          out_hsq

      )
    )

  }


  # ==========================================================
  # Unique temporary directory
  # ==========================================================

  tmp_dir <- file.path(
    tmp_root,
    race,
    cell_type,
    gene_id
  )


  dir.create(
    tmp_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )


  tmp_prefix <- file.path(
    tmp_dir,
    paste0(
      race,
      "_",
      cell_type,
      "_",
      gene_id
    )
  )


  log_file <- paste0(
    tmp_prefix,
    ".log"
  )


  # ==========================================================
  # Match genotype / phenotype / covariate IDs
  # ==========================================================

  fam_ids <- tryCatch(
    read_fam_ids(
      fam_file
    ),
    error = function(e) NULL
  )


  pheno <- tryCatch(
    read_pheno(
      pheno_file
    ),
    error = function(e) NULL
  )


  covar_ids <- tryCatch(
    read_covar_ids(
      covar_file
    ),
    error = function(e) NULL
  )


  if (
    is.null(fam_ids) ||
    is.null(pheno) ||
    is.null(covar_ids)
  ) {

    unlink(
      tmp_dir,
      recursive = TRUE,
      force = TRUE
    )


    return(
      data.table(

        POP = race,
        CELLTYPE = cell_type,
        GENE = gene_id,

        N = NA_integer_,
        N_SNP = NA_integer_,

        HSQ = NA_real_,
        HSQ_SE = NA_real_,
        HSQ_P = NA_real_,

        STATUS =
          "READ_INPUT_FAILED",

        HSQ_FILE =
          out_hsq

      )
    )

  }


  keep <- merge(
    fam_ids,
    pheno[
      ,
      .(
        FID,
        IID
      )
    ],
    by = c(
      "FID",
      "IID"
    )
  )


  keep <- merge(
    keep,
    covar_ids,
    by = c(
      "FID",
      "IID"
    )
  )


  keep <- unique(
    keep,
    by = c(
      "FID",
      "IID"
    )
  )


  N <- nrow(
    keep
  )


  if (N < 10L) {

    unlink(
      tmp_dir,
      recursive = TRUE,
      force = TRUE
    )


    return(
      data.table(

        POP = race,
        CELLTYPE = cell_type,
        GENE = gene_id,

        N = N,
        N_SNP = NA_integer_,

        HSQ = NA_real_,
        HSQ_SE = NA_real_,
        HSQ_P = NA_real_,

        STATUS =
          "TOO_FEW_SAMPLES",

        HSQ_FILE =
          out_hsq

      )
    )

  }


  # ==========================================================
  # Save matched keep file
  # ==========================================================

  keep_file <- paste0(
    tmp_prefix,
    ".keep"
  )


  fwrite(
    keep,
    keep_file,
    sep = "\t",
    col.names = FALSE,
    quote = FALSE
  )


  # ==========================================================
  # Create temporary matched PLINK data
  #
  # This corresponds to the recode/intersection step in
  # FUSION.compute_weights_modified.R.
  # ==========================================================

  geno_prefix <- paste0(
    tmp_prefix,
    ".geno"
  )


  plink_status <- run_cmd(

    PLINK,

    c(
      "--allow-no-sex",
      "--bfile",
      bfile,
      "--keep",
      keep_file,
      "--make-bed",
      "--out",
      geno_prefix
    ),

    stdout =
      log_file,

    stderr =
      log_file

  )


  if (
    plink_status != 0L ||
    !file.exists(
      paste0(
        geno_prefix,
        ".bed"
      )
    )
  ) {

    unlink(
      tmp_dir,
      recursive = TRUE,
      force = TRUE
    )


    return(
      data.table(

        POP = race,
        CELLTYPE = cell_type,
        GENE = gene_id,

        N = N,
        N_SNP = NA_integer_,

        HSQ = NA_real_,
        HSQ_SE = NA_real_,
        HSQ_P = NA_real_,

        STATUS =
          "PLINK_SUBSET_FAILED",

        HSQ_FILE =
          out_hsq

      )
    )

  }


  # ==========================================================
  # SNP count
  # ==========================================================

  tmp_bim <- fread(
    paste0(
      geno_prefix,
      ".bim"
    ),
    header = FALSE
  )


  N_SNP <- nrow(
    tmp_bim
  )


  if (N_SNP < 2L) {

    unlink(
      tmp_dir,
      recursive = TRUE,
      force = TRUE
    )


    return(
      data.table(

        POP = race,
        CELLTYPE = cell_type,
        GENE = gene_id,

        N = N,
        N_SNP = N_SNP,

        HSQ = NA_real_,
        HSQ_SE = NA_real_,
        HSQ_P = NA_real_,

        STATUS =
          "TOO_FEW_SNPS",

        HSQ_FILE =
          out_hsq

      )
    )

  }


  # ==========================================================
  # Generate GRM
  #
  # Same as modified FUSION:
  #
  # PLINK --make-grm-bin
  # ==========================================================

  grm_prefix <- paste0(
    tmp_prefix,
    ".grm"
  )


  grm_status <- run_cmd(

    PLINK,

    c(
      "--allow-no-sex",
      "--bfile",
      geno_prefix,
      "--make-grm-bin",
      "--out",
      grm_prefix
    ),

    stdout =
      log_file,

    stderr =
      log_file

  )


  if (
    grm_status != 0L ||
    !file.exists(
      paste0(
        grm_prefix,
        ".grm.bin"
      )
    )
  ) {

    unlink(
      tmp_dir,
      recursive = TRUE,
      force = TRUE
    )


    return(
      data.table(

        POP = race,
        CELLTYPE = cell_type,
        GENE = gene_id,

        N = N,
        N_SNP = N_SNP,

        HSQ = NA_real_,
        HSQ_SE = NA_real_,
        HSQ_P = NA_real_,

        STATUS =
          "GRM_FAILED",

        HSQ_FILE =
          out_hsq

      )
    )

  }


  # ==========================================================
  # GCTA REML
  #
  # IMPORTANT:
  #
  # This matches your modified FUSION code:
  #
  # --pheno original phenotype
  # --qcovar original covariate file
  # --reml
  # --reml-no-constrain
  # --reml-lrt 1
  #
  # ==========================================================

  gcta_prefix <- paste0(
    tmp_prefix,
    ".gcta"
  )


  gcta_status <- run_cmd(

    GCTA,

    c(
      "--grm",
      grm_prefix,

      "--pheno",
      pheno_file,

      "--qcovar",
      covar_file,

      "--out",
      gcta_prefix,

      "--reml",

      "--reml-no-constrain",

      "--reml-lrt",
      "1"
    ),

    stdout =
      log_file,

    stderr =
      log_file

  )


  raw_hsq_file <- paste0(
    gcta_prefix,
    ".hsq"
  )


  # ==========================================================
  # GCTA failed / did not converge
  # ==========================================================

  if (
    gcta_status != 0L ||
    !file.exists(
      raw_hsq_file
    )
  ) {

    result <- data.table(

      POP =
        race,

      CELLTYPE =
        cell_type,

      GENE =
        gene_id,

      N =
        N,

      N_SNP =
        N_SNP,

      HSQ =
        NA_real_,

      HSQ_SE =
        NA_real_,

      HSQ_P =
        NA_real_,

      STATUS =
        "GCTA_REML_FAILED",

      HSQ_FILE =
        out_hsq

    )


    fwrite(
      result,
      out_hsq,
      sep = "\t",
      quote = FALSE,
      na = "NA"
    )


    unlink(
      tmp_dir,
      recursive = TRUE,
      force = TRUE
    )


    return(
      result
    )

  }


  # ==========================================================
  # Extract h2
  # ==========================================================

  h <- extract_hsq(
    raw_hsq_file
  )


  status <- if (
    is.finite(
      h$HSQ
    ) &&
    is.finite(
      h$HSQ_P
    )
  ) {

    "SUCCESS"

  } else {

    "HSQ_PARSE_FAILED"

  }


  # ==========================================================
  # Final per-gene hsq file
  # ==========================================================

  result <- data.table(

    POP =
      race,

    CELLTYPE =
      cell_type,

    GENE =
      gene_id,

    N =
      N,

    N_SNP =
      N_SNP,

    HSQ =
      h$HSQ,

    HSQ_SE =
      h$HSQ_SE,

    HSQ_P =
      h$HSQ_P,

    STATUS =
      status,

    HSQ_FILE =
      out_hsq

  )


  fwrite(
    result,
    out_hsq,
    sep = "\t",
    quote = FALSE,
    na = "NA"
  )


  # ==========================================================
  # Remove temporary GCTA / PLINK files
  # ==========================================================

  unlink(
    tmp_dir,
    recursive = TRUE,
    force = TRUE
  )


  result

}


# ============================================================
# 11. Build task list
# ============================================================

tasks <- list()


for (race in races) {


  if (!dir.exists(race)) {

    warning(
      "Population directory does not exist: ",
      race
    )

    next

  }


  dirs <- list.dirs(
    race,
    recursive = FALSE,
    full.names = TRUE
  )


  for (dir_i in dirs) {


    cell_type <- basename(
      dir_i
    )


    files <- list.files(
      dir_i,
      pattern = "\\.bim$",
      full.names = TRUE
    )


    cat(
      race,
      " | ",
      cell_type,
      " | ",
      length(files),
      " genes\n",
      sep = ""
    )


    if (length(files) == 0L) {

      next

    }


    for (file_i in files) {

      tasks[[
        length(tasks) + 1L
      ]] <- list(

        race =
          race,

        cell_type =
          cell_type,

        bim_file =
          file_i

      )

    }

  }

}


cat(
  "\nTotal hsq tasks: ",
  length(tasks),
  "\n",
  sep = ""
)


if (length(tasks) == 0L) {

  stop(
    "No BIM files found."
  )

}


# ============================================================
# 12. Run in parallel
# ============================================================

cat("\n")
cat(
  "============================================================\n"
)
cat(
  "START HERITABILITY ESTIMATION\n"
)
cat(
  "============================================================\n"
)


results <- mclapply(

  tasks,

  function(task) {

    estimate_one_gene_hsq(

      race =
        task$race,

      cell_type =
        task$cell_type,

      bim_file =
        task$bim_file

    )

  },

  mc.cores =
    min(
      N_CORES,
      length(tasks)
    ),

  # Dynamic scheduling is better because GCTA runtimes vary
  mc.preschedule =
    FALSE

)


# ============================================================
# 13. Merge summary
# ============================================================

results <- Filter(
  Negate(
    is.null
  ),
  results
)


all_hsq <- rbindlist(
  results,
  fill = TRUE
)


setorder(
  all_hsq,
  POP,
  CELLTYPE,
  GENE
)


# ============================================================
# 14. Save all results
# ============================================================

fwrite(
  all_hsq,
  file.path(
    summary_root,
    "ALL_gene_cis_hsq.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  na = "NA"
)


# ============================================================
# 15. Significance columns
# ============================================================

all_hsq[
  ,
  HSQ_P_NOMINAL_SIG :=
    is.finite(
      HSQ_P
    ) &
    HSQ_P < 0.05
]


# Often used by standard FUSION:
all_hsq[
  ,
  HSQ_P_LT_0_01 :=
    is.finite(
      HSQ_P
    ) &
    HSQ_P < 0.01
]


# ============================================================
# 16. Summary by population x cell type
# ============================================================

summary_celltype <- all_hsq[
  ,
  .(

    N_GENES =
      .N,

    N_SUCCESS =
      sum(
        STATUS %in%
          c(
            "SUCCESS",
            "EXISTING"
          )
      ),

    N_FAILED =
      sum(
        !STATUS %in%
          c(
            "SUCCESS",
            "EXISTING"
          )
      ),

    N_HSQ_GT0 =
      sum(
        HSQ > 0,
        na.rm = TRUE
      ),

    N_HSQ_P_LT_0_05 =
      sum(
        HSQ_P < 0.05,
        na.rm = TRUE
      ),

    N_HSQ_P_LT_0_01 =
      sum(
        HSQ_P < 0.01,
        na.rm = TRUE
      ),

    MEDIAN_HSQ =
      median(
        HSQ[
          is.finite(
            HSQ
          )
        ],
        na.rm = TRUE
      )

  ),
  by = .(
    POP,
    CELLTYPE
  )
]


setorder(
  summary_celltype,
  POP,
  CELLTYPE
)


fwrite(
  summary_celltype,
  file.path(
    summary_root,
    "hsq_summary_by_population_celltype.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  na = "NA"
)


# ============================================================
# 17. Summary by population
# ============================================================

summary_pop <- all_hsq[
  ,
  .(

    N_GENES =
      .N,

    N_SUCCESS =
      sum(
        STATUS %in%
          c(
            "SUCCESS",
            "EXISTING"
          )
      ),

    N_HSQ_GT0 =
      sum(
        HSQ > 0,
        na.rm = TRUE
      ),

    N_HSQ_P_LT_0_05 =
      sum(
        HSQ_P < 0.05,
        na.rm = TRUE
      ),

    N_HSQ_P_LT_0_01 =
      sum(
        HSQ_P < 0.01,
        na.rm = TRUE
      )

  ),
  by = POP
]


setorder(
  summary_pop,
  POP
)


fwrite(
  summary_pop,
  file.path(
    summary_root,
    "hsq_summary_by_population.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  na = "NA"
)


# ============================================================
# 18. Print summary
# ============================================================

cat("\n")
cat(
  "============================================================\n"
)
cat(
  "HERITABILITY ESTIMATION COMPLETE\n"
)
cat(
  "============================================================\n"
)


print(
  summary_pop
)


cat(
  "\nAll hsq results:\n",
  file.path(
    summary_root,
    "ALL_gene_cis_hsq.tsv"
  ),
  "\n",
  sep = ""
)