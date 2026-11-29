
#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(optparse))

# ============================================================
# SAHMI Step 1: Kraken2 classification
# Supports:
#   1. Paired-end / single-end reads
#   2. Kraken2 memory-mapping
#   3. Configurable threads
#   4. Automatic Kraken report conversion to MPA format
# ============================================================


# -----------------------------
# 1. Command-line arguments
# -----------------------------

option_list <- list(

  make_option("--sample",
              type = "character",
              help = "Sample name"),

  make_option("--fq1",
              type = "character",
              help = "Path to FASTQ R1"),

  make_option("--fq2",
              type = "character",
              default = NULL,
              help = "Path to FASTQ R2"),

  make_option("--out_path",
              type = "character",
              help = "Output directory"),

  make_option("--ncbi_blast_path",
              type = "character",
              default = NULL,
              help = "Optional path to NCBI BLAST"),

  make_option("--Kraken2Uniq_path",
              type = "character",
              help = "Path to Kraken2 executable"),

  make_option("--kraken_database_path",
              type = "character",
              help = "Path to Kraken2 database"),

  make_option("--kreport2mpa_path",
              type = "character",
              help = "Path to kreport2mpa.py"),

  make_option("--paired",
              type = "character",
              default = "T",
              help = "Paired-end (T) or single-end (F)"),

  make_option("--threads",
              type = "integer",
              default = 24,
              help = "Number of Kraken2 threads [default: 24]"),

  make_option("--memory-mapping",
              action = "store_true",
              default = FALSE,
              help = "Use Kraken2 memory-mapping mode")

)

opt <- parse_args(OptionParser(option_list = option_list))


# -----------------------------
# 2. Validate arguments
# -----------------------------

required_args <- c(
  "sample",
  "fq1",
  "out_path",
  "Kraken2Uniq_path",
  "kraken_database_path",
  "kreport2mpa_path"
)

for (x in required_args) {
  if (is.null(opt[[x]]) || !nzchar(opt[[x]])) {
    stop("Missing required argument: --", x)
  }
}

paired_text <- toupper(opt$paired)

if (!paired_text %in% c("T", "TRUE", "F", "FALSE")) {
  stop("--paired must be T or F")
}

opt$paired <- paired_text %in% c("T", "TRUE")

if (opt$paired && is.null(opt$fq2)) {
  stop("Paired-end mode requires --fq2")
}

if (opt$threads < 1) {
  stop("--threads must be >= 1")
}

if (!file.exists(opt$fq1)) {
  stop("R1 FASTQ does not exist: ", opt$fq1)
}

if (opt$paired && !file.exists(opt$fq2)) {
  stop("R2 FASTQ does not exist: ", opt$fq2)
}

if (!file.exists(opt$Kraken2Uniq_path)) {
  stop("Kraken2 executable not found: ", opt$Kraken2Uniq_path)
}

if (!file.exists(file.path(opt$kraken_database_path, "taxo.k2d"))) {
  stop("Kraken2 database is invalid: taxo.k2d not found")
}

if (!file.exists(opt$kreport2mpa_path)) {
  stop("kreport2mpa.py not found: ", opt$kreport2mpa_path)
}


# -----------------------------
# 3. Prepare output directory
# -----------------------------

dir.create(
  opt$out_path,
  recursive = TRUE,
  showWarnings = FALSE
)

out_dir <- normalizePath(
  opt$out_path,
  mustWork = TRUE
)

prefix <- file.path(out_dir, opt$sample)

kraken_output <- paste0(prefix, ".kraken.output.txt")
kraken_report <- paste0(prefix, ".kraken.report.txt")
std_report <- paste0(prefix, ".kraken.report.std.txt")
mpa_report <- paste0(prefix, ".kraken.report.mpa.txt")


# -----------------------------
# 4. Construct Kraken2 arguments
# -----------------------------

kraken_args <- c(
  "--db", opt$kraken_database_path,
  "--threads", as.character(opt$threads),
  "--use-names",
  "--report-minimizer-data",
  "--output", kraken_output,
  "--report", kraken_report
)

# Paired-end classification
if (opt$paired) {

  classified_out <- paste0(prefix, "_#.fq")

  kraken_args <- c(
    kraken_args,
    "--paired",
    "--classified-out", classified_out,
    opt$fq1,
    opt$fq2
  )

} else {

  classified_out <- paste0(prefix, ".fq")

  kraken_args <- c(
    kraken_args,
    "--classified-out", classified_out,
    opt$fq1
  )

}


# Enable memory-mapping if requested
if (isTRUE(opt[["memory-mapping"]])) {

  kraken_args <- append(
    kraken_args,
    "--memory-mapping",
    after = 4
  )

}


# -----------------------------
# 5. Run Kraken2
# -----------------------------

cat("\n====================================\n")
cat("SAHMI Step 1: Kraken2 classification\n")
cat("====================================\n")

cat("Sample: ", opt$sample, "\n", sep = "")
cat("Paired-end: ", opt$paired, "\n", sep = "")
cat("Threads: ", opt$threads, "\n", sep = "")
cat("Memory-mapping: ", opt[["memory-mapping"]], "\n", sep = "")
cat("Database: ", opt$kraken_database_path, "\n", sep = "")
cat("Output: ", out_dir, "\n\n", sep = "")

status <- system2(
  command = opt$Kraken2Uniq_path,
  args = kraken_args
)

if (!identical(status, 0L)) {
  stop(
    "Kraken2 failed with exit status: ",
    status
  )
}

if (!file.exists(kraken_output) ||
    !file.exists(kraken_report)) {
  stop("Kraken2 output or report file was not generated")
}

cat("\nKraken2 classification completed.\n")


# -----------------------------
# 6. Generate standard report
# -----------------------------

cat("\nGenerating standard Kraken report...\n")

cut_status <- system2(
  command = "cut",
  args = c(
    "-f1-3,6-8",
    kraken_report
  ),
  stdout = std_report
)

if (!identical(cut_status, 0L)) {
  stop("Failed to generate standard Kraken report")
}


# -----------------------------
# 7. Convert report to MPA
# -----------------------------

cat("\nGenerating MPA report...\n")

python <- Sys.which("python3")

if (python == "") {
  python <- Sys.which("python")
}

if (python == "") {
  stop("Python interpreter not found")
}

mpa_args <- c(
  opt$kreport2mpa_path,
  "-r", std_report,
  "-o", mpa_report,
  "--intermediate-ranks"
)

mpa_status <- system2(
  command = python,
  args = mpa_args
)

if (!identical(mpa_status, 0L)) {
  stop("Failed to generate MPA report")
}

if (!file.exists(mpa_report) ||
    file.info(mpa_report)$size == 0) {
  stop("MPA report is empty or missing")
}


# -----------------------------
# 8. Final summary
# -----------------------------

cat("\n====================================\n")
cat("SAHMI Step 1 completed successfully\n")
cat("====================================\n")

cat("Kraken output: ", kraken_output, "\n", sep = "")
cat("Kraken report: ", kraken_report, "\n", sep = "")
cat("Standard report: ", std_report, "\n", sep = "")
cat("MPA report: ", mpa_report, "\n", sep = "")

if (opt$paired) {
  cat("Classified R1: ", paste0(prefix, "_1.fq"), "\n", sep = "")
  cat("Classified R2: ", paste0(prefix, "_2.fq"), "\n", sep = "")
} else {
  cat("Classified reads: ", paste0(prefix, ".fq"), "\n", sep = "")
}

cat("\nAll steps finished.\n")
