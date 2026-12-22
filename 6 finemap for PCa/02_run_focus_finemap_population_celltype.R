#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(parallel)
})

# ============================================================
# 0. Paths and settings
# ============================================================

PROJECT_DIR <- "/mnt/Data1/sliu7/data/sliu/project/single_cell"

# Existing population × cell-type FOCUS databases
OUT_DIR <- file.path(
  PROJECT_DIR,
  "10_focus_finemap_popoulation_celltype"
)

# Original whole-genome FOCUS-formatted GWAS files
ORIGINAL_GWAS_DIR <- file.path(
  PROJECT_DIR,
  "10_focus_finemap",
  "00_gwas"
)

# Chromosome-specific GWAS files will be stored here
CHR_GWAS_DIR <- file.path(
  OUT_DIR,
  "00_gwas_by_chr"
)

DB_DIR <- file.path(
  OUT_DIR,
  "01_focus_db"
)

RESULT_DIR <- file.path(
  OUT_DIR,
  "02_finemap_PCa"
)

LOG_DIR <- file.path(
  OUT_DIR,
  "00_logs_finemap_PCa"
)

JOB_DIR <- file.path(
  OUT_DIR,
  "00_job_lists"
)

# Step 1 database-import job file
IMPORT_JOB_FILE <- file.path(
  JOB_DIR,
  "focus_import_jobs.tsv"
)

# Number of simultaneous FOCUS processes
N_CORES <- 100L

# Set TRUE to overwrite existing chromosome-specific GWAS files
OVERWRITE_CHR_GWAS <- FALSE

# Set TRUE to rerun jobs already marked SUCCESS
RERUN_SUCCESSFUL_JOBS <- FALSE

dir.create(
  CHR_GWAS_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  RESULT_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  LOG_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  JOB_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

# ============================================================
# 1. Identify FOCUS executable
# ============================================================

focus_path <- Sys.which("focus")

if (!nzchar(focus_path)) {
  stop("FOCUS was not found in PATH.")
}

message("FOCUS executable: ", focus_path)

# ============================================================
# 2. Population-specific inputs
# ============================================================

population_inputs <- list(

  AFB = list(
    original_gwas = file.path(
      ORIGINAL_GWAS_DIR,
      "PCa_AFB.focus.tsv.gz"
    ),
    chr_gwas_dir = file.path(
      CHR_GWAS_DIR,
      "AFB"
    ),
    chr_gwas_prefix = "PCa_AFB",
    ld = "/mnt/Data1/sliu7/database/1kg.v3/AFR",
    location = "37:AFR"
  ),

  ASH = list(
    original_gwas = file.path(
      ORIGINAL_GWAS_DIR,
      "PCa_ASH.focus.tsv.gz"
    ),
    chr_gwas_dir = file.path(
      CHR_GWAS_DIR,
      "ASH"
    ),
    chr_gwas_prefix = "PCa_ASH",
    ld = "/mnt/Data1/sliu7/database/1kg.v3/EAS",
    location = "37:EAS"
  ),

  EUB = list(
    original_gwas = file.path(
      ORIGINAL_GWAS_DIR,
      "PCa_EUB.focus.tsv.gz"
    ),
    chr_gwas_dir = file.path(
      CHR_GWAS_DIR,
      "EUB"
    ),
    chr_gwas_prefix = "PCa_EUB",
    ld = "/mnt/Data1/sliu7/database/1kg.v3/EUR",
    location = "37:EUR"
  )
)

required_gwas_columns <- c(
  "SNP",
  "CHR",
  "BP",
  "A1",
  "A2",
  "Z",
  "P",
  "N"
)

# ============================================================
# 3. Helper functions
# ============================================================

get_chr_gwas_file <- function(population, chromosome) {

  input <- population_inputs[[population]]

  file.path(
    input$chr_gwas_dir,
    sprintf(
      "%s.chr%d.focus.tsv.gz",
      input$chr_gwas_prefix,
      chromosome
    )
  )
}

read_status <- function(status_file) {

  if (!file.exists(status_file)) {
    return(NA_character_)
  }

  status_lines <- readLines(
    status_file,
    warn = FALSE
  )

  if (length(status_lines) == 0L) {
    return(NA_character_)
  }

  trimws(status_lines[1])
}

file_is_nonempty <- function(path) {

  if (!file.exists(path)) {
    return(FALSE)
  }

  size <- file.info(path)$size

  !is.na(size) && size > 0
}

# ============================================================
# 4. Validate original GWAS and LD reference files
# ============================================================

for (population in names(population_inputs)) {

  input <- population_inputs[[population]]

  if (!file_is_nonempty(input$original_gwas)) {
    stop(
      "Original GWAS file does not exist or is empty for ",
      population,
      ":\n",
      input$original_gwas
    )
  }

  ld_files <- paste0(
    input$ld,
    c(".bed", ".bim", ".fam")
  )

  missing_ld <- ld_files[
    !vapply(
      ld_files,
      file_is_nonempty,
      logical(1)
    )
  ]

  if (length(missing_ld) > 0L) {
    stop(
      "Missing or empty LD reference files for ",
      population,
      ":\n",
      paste(
        missing_ld,
        collapse = "\n"
      )
    )
  }

  dir.create(
    input$chr_gwas_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )
}

# ============================================================
# 5. Split each GWAS file by chromosome
# ============================================================

split_summary_list <- list()

for (population in names(population_inputs)) {

  input <- population_inputs[[population]]

  expected_chr_files <- vapply(
    1:22,
    function(chromosome) {
      get_chr_gwas_file(
        population,
        chromosome
      )
    },
    character(1)
  )

  all_chr_files_exist <- all(
    vapply(
      expected_chr_files,
      file_is_nonempty,
      logical(1)
    )
  )

  if (
    all_chr_files_exist &&
    !OVERWRITE_CHR_GWAS
  ) {

    message(
      population,
      ": all chromosome-specific GWAS files already exist; skipping split."
    )

    for (chromosome in 1:22) {

      split_summary_list[[length(split_summary_list) + 1L]] <-
        data.frame(
          population = population,
          chromosome = chromosome,
          variants = NA_integer_,
          output_file = get_chr_gwas_file(
            population,
            chromosome
          ),
          split_status = "EXISTING",
          stringsAsFactors = FALSE
        )
    }

    next
  }

  message(
    "Reading whole-genome GWAS for ",
    population,
    ": ",
    input$original_gwas
  )

  gwas <- read.delim(
    gzfile(input$original_gwas),
    header = TRUE,
    sep = "\t",
    quote = "",
    comment.char = "",
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  missing_columns <- setdiff(
    required_gwas_columns,
    colnames(gwas)
  )

  if (length(missing_columns) > 0L) {
    stop(
      "Missing required columns in ",
      input$original_gwas,
      ":\n",
      paste(
        missing_columns,
        collapse = ", "
      )
    )
  }

  gwas <- gwas[
    ,
    required_gwas_columns,
    drop = FALSE
  ]

  gwas$CHR <- as.character(
    gwas$CHR
  )

  gwas$CHR <- sub(
    "^chr",
    "",
    gwas$CHR,
    ignore.case = TRUE
  )

  gwas$BP <- suppressWarnings(
    as.numeric(gwas$BP)
  )

  invalid_bp <- is.na(gwas$BP)

  if (any(invalid_bp)) {
    warning(
      population,
      ": removing ",
      sum(invalid_bp),
      " records with missing or invalid BP values."
    )

    gwas <- gwas[
      !invalid_bp,
      ,
      drop = FALSE
    ]
  }

  autosomal <- gwas$CHR %in% as.character(1:22)

  if (any(!autosomal)) {
    warning(
      population,
      ": excluding ",
      sum(!autosomal),
      " non-autosomal records."
    )
  }

  gwas <- gwas[
    autosomal,
    ,
    drop = FALSE
  ]

  input_autosomal_n <- nrow(gwas)
  output_total_n <- 0L

  for (chromosome in 1:22) {

    chr_data <- gwas[
      gwas$CHR == as.character(chromosome),
      required_gwas_columns,
      drop = FALSE
    ]

    chr_data <- chr_data[
      order(
        chr_data$BP,
        chr_data$SNP
      ),
      ,
      drop = FALSE
    ]

    output_file <- get_chr_gwas_file(
      population,
      chromosome
    )

    temporary_file <- paste0(
      output_file,
      ".tmp"
    )

    if (file.exists(temporary_file)) {
      unlink(temporary_file)
    }

    output_connection <- gzfile(
      temporary_file,
      open = "wt",
      compression = 6
    )

    write.table(
      chr_data,
      file = output_connection,
      sep = "\t",
      quote = FALSE,
      row.names = FALSE,
      col.names = TRUE,
      na = "NA"
    )

    close(output_connection)

    if (!file_is_nonempty(temporary_file)) {
      stop(
        "Failed to create chromosome-specific GWAS file:\n",
        temporary_file
      )
    }

    if (file.exists(output_file)) {
      unlink(output_file)
    }

    renamed <- file.rename(
      temporary_file,
      output_file
    )

    if (!renamed) {
      stop(
        "Could not rename temporary GWAS file:\n",
        temporary_file,
        "\nto:\n",
        output_file
      )
    }

    output_total_n <- output_total_n + nrow(chr_data)

    split_summary_list[[length(split_summary_list) + 1L]] <-
      data.frame(
        population = population,
        chromosome = chromosome,
        variants = nrow(chr_data),
        output_file = output_file,
        split_status = "CREATED",
        stringsAsFactors = FALSE
      )

    message(
      population,
      " chr",
      chromosome,
      ": ",
      format(
        nrow(chr_data),
        big.mark = ","
      ),
      " variants"
    )
  }

  if (output_total_n != input_autosomal_n) {
    stop(
      "Variant-count mismatch for ",
      population,
      ". Input autosomal records: ",
      input_autosomal_n,
      "; output records: ",
      output_total_n
    )
  }

  message(
    population,
    ": chromosome splitting completed for ",
    format(
      output_total_n,
      big.mark = ","
    ),
    " autosomal variants."
  )

  rm(gwas)
  gc()
}

split_summary <- do.call(
  rbind,
  split_summary_list
)

split_summary_file <- file.path(
  CHR_GWAS_DIR,
  "GWAS_chromosome_split_summary.tsv"
)

write.table(
  split_summary,
  file = split_summary_file,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

message(
  "Chromosome split summary: ",
  split_summary_file
)

# ============================================================
# 6. Validate chromosome-specific GWAS files
# ============================================================

for (population in names(population_inputs)) {

  chromosome_files <- vapply(
    1:22,
    function(chromosome) {
      get_chr_gwas_file(
        population,
        chromosome
      )
    },
    character(1)
  )

  missing_chr_files <- chromosome_files[
    !vapply(
      chromosome_files,
      file_is_nonempty,
      logical(1)
    )
  ]

  if (length(missing_chr_files) > 0L) {
    stop(
      "Missing or empty chromosome-specific GWAS files for ",
      population,
      ":\n",
      paste(
        missing_chr_files,
        collapse = "\n"
      )
    )
  }
}

# ============================================================
# 7. Read original-to-safe cell-type mapping from Step 1
# ============================================================

if (!file.exists(IMPORT_JOB_FILE)) {
  stop(
    "Step 1 import job file was not found:\n",
    IMPORT_JOB_FILE,
    "\nThis file is required to recover original cell-type names."
  )
}

import_jobs <- read.delim(
  IMPORT_JOB_FILE,
  sep = "|",
  header = FALSE,
  quote = "",
  comment.char = "",
  fill = TRUE,
  stringsAsFactors = FALSE
)

if (ncol(import_jobs) < 6L) {
  stop(
    "Unexpected format in Step 1 import job file:\n",
    IMPORT_JOB_FILE,
    "\nExpected six pipe-delimited columns."
  )
}

colnames(import_jobs)[1:6] <- c(
  "population",
  "original_cell_type",
  "safe_cell_type",
  "pos_file",
  "db_prefix",
  "import_log"
)

import_jobs <- import_jobs[
  ,
  1:6,
  drop = FALSE
]

import_jobs$db <- paste0(
  import_jobs$db_prefix,
  ".db"
)

mapping <- unique(
  import_jobs[
    ,
    c(
      "population",
      "original_cell_type",
      "safe_cell_type",
      "db"
    )
  ]
)

mapping <- mapping[
  mapping$population %in% names(population_inputs),
  ,
  drop = FALSE
]

if (nrow(mapping) == 0L) {
  stop(
    "No valid population × cell-type mappings were found in:\n",
    IMPORT_JOB_FILE
  )
}

missing_databases <- mapping[
  !vapply(
    mapping$db,
    file_is_nonempty,
    logical(1)
  ),
  ,
  drop = FALSE
]

if (nrow(missing_databases) > 0L) {

  missing_db_file <- file.path(
    JOB_DIR,
    "missing_focus_databases.tsv"
  )

  write.table(
    missing_databases,
    file = missing_db_file,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  warning(
    nrow(missing_databases),
    " mapped databases do not exist or are empty and will be excluded. ",
    "See: ",
    missing_db_file
  )
}

mapping <- mapping[
  vapply(
    mapping$db,
    file_is_nonempty,
    logical(1)
  ),
  ,
  drop = FALSE
]

if (nrow(mapping) == 0L) {
  stop("None of the mapped FOCUS databases exist.")
}

mapping <- mapping[
  order(
    mapping$population,
    mapping$original_cell_type
  ),
  ,
  drop = FALSE
]

# ============================================================
# 8. Validate mapping uniqueness
# ============================================================

original_key <- paste(
  mapping$population,
  mapping$original_cell_type,
  sep = "|"
)

safe_key <- paste(
  mapping$population,
  mapping$safe_cell_type,
  sep = "|"
)

if (anyDuplicated(original_key)) {

  duplicated_rows <- mapping[
    duplicated(original_key) |
      duplicated(
        original_key,
        fromLast = TRUE
      ),
    ,
    drop = FALSE
  ]

  duplicated_file <- file.path(
    JOB_DIR,
    "duplicated_original_celltype_mappings.tsv"
  )

  write.table(
    duplicated_rows,
    file = duplicated_file,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  stop(
    "Duplicated population × original-cell-type mappings detected. ",
    "See: ",
    duplicated_file
  )
}

if (anyDuplicated(safe_key)) {

  duplicated_rows <- mapping[
    duplicated(safe_key) |
      duplicated(
        safe_key,
        fromLast = TRUE
      ),
    ,
    drop = FALSE
  ]

  duplicated_file <- file.path(
    JOB_DIR,
    "duplicated_safe_celltype_mappings.tsv"
  )

  write.table(
    duplicated_rows,
    file = duplicated_file,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  stop(
    "Multiple original cell types map to the same safe database name. ",
    "See: ",
    duplicated_file
  )
}

message(
  "Existing population × cell-type databases identified: ",
  nrow(mapping)
)

print(
  table(mapping$population)
)

database_manifest_file <- file.path(
  JOB_DIR,
  "focus_database_original_name_manifest.tsv"
)

write.table(
  mapping,
  file = database_manifest_file,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

message(
  "Database manifest: ",
  database_manifest_file
)

# ============================================================
# 9. Generate population × cell type × chromosome jobs
# ============================================================

job_list <- vector(
  mode = "list",
  length = nrow(mapping) * 22L
)

job_index <- 1L

for (i in seq_len(nrow(mapping))) {

  population <- mapping$population[i]
  original_cell_type <- mapping$original_cell_type[i]
  safe_cell_type <- mapping$safe_cell_type[i]
  db_file <- mapping$db[i]

  population_input <- population_inputs[[population]]

  cell_result_dir <- file.path(
    RESULT_DIR,
    population,
    original_cell_type
  )

  cell_log_dir <- file.path(
    LOG_DIR,
    population,
    original_cell_type
  )

  dir.create(
    cell_result_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  dir.create(
    cell_log_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  for (chromosome in 1:22) {

    chromosome_gwas <- get_chr_gwas_file(
      population,
      chromosome
    )

    output_prefix <- file.path(
      cell_result_dir,
      sprintf(
        "PCa_%s_%s_chr%d",
        population,
        original_cell_type,
        chromosome
      )
    )

    log_file <- file.path(
      cell_log_dir,
      sprintf(
        "PCa_%s_%s_chr%d.log",
        population,
        original_cell_type,
        chromosome
      )
    )

    status_file <- file.path(
      cell_log_dir,
      sprintf(
        "PCa_%s_%s_chr%d.status",
        population,
        original_cell_type,
        chromosome
      )
    )

    job_list[[job_index]] <- list(
      job_id = job_index,
      population = population,
      original_cell_type = original_cell_type,
      safe_cell_type = safe_cell_type,
      chromosome = chromosome,
      gwas = chromosome_gwas,
      ld = population_input$ld,
      location = population_input$location,
      db = db_file,
      output_prefix = output_prefix,
      log_file = log_file,
      status_file = status_file
    )

    job_index <- job_index + 1L
  }
}

message(
  "Total FOCUS jobs: ",
  length(job_list)
)

message(
  "Parallel workers: ",
  N_CORES
)

# ============================================================
# 10. Save complete job manifest
# ============================================================

job_manifest <- do.call(
  rbind,
  lapply(
    job_list,
    function(job) {

      data.frame(
        job_id = job$job_id,
        population = job$population,
        original_cell_type = job$original_cell_type,
        safe_cell_type = job$safe_cell_type,
        chromosome = job$chromosome,
        gwas = job$gwas,
        ld = job$ld,
        db = job$db,
        location = job$location,
        output_prefix = job$output_prefix,
        log_file = job$log_file,
        status_file = job$status_file,
        stringsAsFactors = FALSE
      )
    }
  )
)

job_manifest_file <- file.path(
  JOB_DIR,
  "focus_finemap_PCa_jobs_by_chr_gwas.tsv"
)

write.table(
  job_manifest,
  file = job_manifest_file,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

message(
  "Job manifest: ",
  job_manifest_file
)

# ============================================================
# 11. Run one FOCUS fine-mapping job
# ============================================================

run_focus_job <- function(job) {

  start_time <- Sys.time()

  previous_status <- read_status(
    job$status_file
  )

  if (
    !RERUN_SUCCESSFUL_JOBS &&
    !is.na(previous_status) &&
    identical(previous_status, "SUCCESS")
  ) {

    return(
      data.frame(
        job_id = job$job_id,
        population = job$population,
        original_cell_type = job$original_cell_type,
        safe_cell_type = job$safe_cell_type,
        chromosome = job$chromosome,
        status = "SKIPPED",
        exit_status = 0L,
        elapsed_seconds = 0,
        gwas = job$gwas,
        db = job$db,
        log_file = job$log_file,
        stringsAsFactors = FALSE
      )
    )
  }

  if (file.exists(job$status_file)) {
    unlink(job$status_file)
  }

  log_connection <- file(
    job$log_file,
    open = "wt"
  )

  on.exit(
    close(log_connection),
    add = TRUE
  )

  writeLines(
    c(
      "============================================================",
      paste("Job ID:", job$job_id),
      paste("Population:", job$population),
      paste("Original cell type:", job$original_cell_type),
      paste("Database-safe cell type:", job$safe_cell_type),
      paste("Chromosome:", job$chromosome),
      paste("Chromosome-specific GWAS:", job$gwas),
      paste("LD reference:", job$ld),
      paste("FOCUS database:", job$db),
      paste("Location:", job$location),
      paste("Output prefix:", job$output_prefix),
      paste("Started:", start_time),
      "============================================================"
    ),
    con = log_connection
  )

  flush(log_connection)

  arguments <- c(
    "finemap",
    job$gwas,
    job$ld,
    job$db,
    "--chr",
    as.character(job$chromosome),
    "--locations",
    job$location,
    "--out",
    job$output_prefix
  )

  exit_status <- tryCatch(
    {
      system2(
        command = focus_path,
        args = arguments,
        stdout = log_connection,
        stderr = log_connection
      )
    },
    error = function(e) {

      writeLines(
        paste(
          "R system2 error:",
          conditionMessage(e)
        ),
        con = log_connection
      )

      1L
    }
  )

  exit_status <- as.integer(
    exit_status
  )

  end_time <- Sys.time()

  elapsed_seconds <- as.numeric(
    difftime(
      end_time,
      start_time,
      units = "secs"
    )
  )

  if (identical(exit_status, 0L)) {

    writeLines(
      "SUCCESS",
      con = job$status_file
    )

    status <- "SUCCESS"

  } else {

    writeLines(
      "FAILED",
      con = job$status_file
    )

    status <- "FAILED"
  }

  writeLines(
    c(
      "============================================================",
      paste("Status:", status),
      paste("Exit status:", exit_status),
      paste("Finished:", end_time),
      paste(
        "Elapsed seconds:",
        round(
          elapsed_seconds,
          2
        )
      ),
      "============================================================"
    ),
    con = log_connection
  )

  flush(log_connection)

  data.frame(
    job_id = job$job_id,
    population = job$population,
    original_cell_type = job$original_cell_type,
    safe_cell_type = job$safe_cell_type,
    chromosome = job$chromosome,
    status = status,
    exit_status = exit_status,
    elapsed_seconds = elapsed_seconds,
    gwas = job$gwas,
    db = job$db,
    log_file = job$log_file,
    stringsAsFactors = FALSE
  )
}

# ============================================================
# 12. Run all jobs in parallel
# ============================================================

message("Starting parallel FOCUS fine-mapping...")

results <- mclapply(
  X = job_list,
  FUN = run_focus_job,
  mc.cores = N_CORES,
  mc.preschedule = FALSE,
  mc.cleanup = TRUE
)

results_table <- do.call(
  rbind,
  results
)

results_table <- results_table[
  order(
    results_table$population,
    results_table$original_cell_type,
    results_table$chromosome
  ),
  ,
  drop = FALSE
]

summary_file <- file.path(
  JOB_DIR,
  "focus_finemap_PCa_run_summary_by_chr_gwas.tsv"
)

write.table(
  results_table,
  file = summary_file,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# ============================================================
# 13. Final validation
# ============================================================

status_counts <- table(
  results_table$status
)

message("============================================================")
message("FOCUS fine-mapping summary")
message("Expected jobs: ", nrow(results_table))

for (status_name in names(status_counts)) {

  message(
    status_name,
    ": ",
    status_counts[[status_name]]
  )
}

message(
  "Run summary: ",
  summary_file
)

message("============================================================")

failed_results <- results_table[
  results_table$status == "FAILED",
  ,
  drop = FALSE
]

if (nrow(failed_results) > 0L) {

  failed_file <- file.path(
    JOB_DIR,
    "focus_finemap_PCa_failed_jobs_by_chr_gwas.tsv"
  )

  write.table(
    failed_results,
    file = failed_file,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  message(
    "Failed-job list: ",
    failed_file
  )

  stop(
    nrow(failed_results),
    " FOCUS jobs failed. Check the corresponding log files."
  )
}

message(
  "All population × cell-type × chromosome FOCUS analyses ",
  "finished successfully."
)