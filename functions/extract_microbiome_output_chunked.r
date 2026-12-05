
#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(optparse)
  library(stringr)
})

#############################################
# Step 0. Define command-line parameters
#############################################

option_list <- list(
  make_option("--sample_name",
              action = "store",
              help = "Sample name"),

  make_option("--output_file",
              action = "store",
              help = "Path to Kraken2 output file"),

  make_option("--kraken_report",
              action = "store",
              help = "Path to Kraken2 report"),

  make_option("--mpa_report",
              action = "store",
              help = "Path to Kraken2 MPA report"),

  make_option("--out_path",
              action = "store",
              help = "Output directory"),

  make_option("--keep_original",
              action = "store",
              default = TRUE,
              type = "logical",
              help = "Keep original Kraken2 output file"),

  make_option("--chunk_size",
              action = "store",
              default = 100000,
              type = "integer",
              help = "Number of Kraken2 output lines per chunk"),
			  
  make_option("--target_taxon",
              action = "store",
              default = "all",
              type = "character",
              help = "Target taxon, e.g. g__Brucella; default: all")
)

opt <- parse_args(OptionParser(option_list = option_list))


#############################################
# Step 1. Check input parameters
#############################################

required <- c(
  "sample_name",
  "output_file",
  "kraken_report",
  "mpa_report",
  "out_path"
)

for (x in required) {
  if (is.null(opt[[x]]) || !nzchar(opt[[x]])) {
    stop("Missing parameter: --", x)
  }
}

input_files <- c(
  opt$output_file,
  opt$kraken_report,
  opt$mpa_report
)

for (f in input_files) {
  if (!file.exists(f)) {
    stop("File not found: ", f)
  }
}

if (opt$chunk_size < 1) {
  stop("--chunk_size must be positive")
}

if (!dir.exists(opt$out_path)) {
  dir.create(opt$out_path, recursive = TRUE)
}

out_path <- paste0(
  sub("/+$", "", opt$out_path),
  "/"
)

outfile <- paste0(
  out_path,
  opt$sample_name,
  ".microbiome.output.txt"
)


#############################################
# Step 2. Read Kraken2 report and MPA report
#############################################

message("Reading Kraken2 report...")

kr <- read.delim(
  opt$kraken_report,
  header = FALSE,
  sep = "\t",
  quote = "",
  comment.char = "",
  stringsAsFactors = FALSE
)

if (ncol(kr) < 8 || nrow(kr) < 2) {
  stop("Invalid Kraken2 report.")
}

# Remove the first two rows, following original SAHMI code
kr <- kr[-c(1:2), , drop = FALSE]


message("Reading MPA report...")

mpa <- read.delim(
  opt$mpa_report,
  header = FALSE,
  sep = "\t",
  quote = "",
  comment.char = "",
  stringsAsFactors = FALSE
)

if (ncol(mpa) < 2) {
  stop("Invalid MPA report.")
}


#############################################
# Step 3. Extract microbial TaxIDs
#############################################

message("Extracting target TaxIDs...")

# Default: all bacteria, fungi and viruses
microbial_idx <- str_which(
  mpa$V1,
  "k__Bacteria|k__Fungi|k__Viruses"
)

if (tolower(opt$target_taxon) == "all") {

  selected_idx <- microbial_idx

} else {

  target <- opt$target_taxon

  # Match the target taxonomic node and all its descendants
  pattern <- paste0(
    "(^|\\|)",
    target,
    "($|\\|)"
  )

  selected_idx <- which(
    grepl(pattern, mpa$V1)
  )

  # Retain only microbial taxa
  selected_idx <- intersect(
    selected_idx,
    microbial_idx
  )

  if (length(selected_idx) == 0) {
    stop(
      "Target taxon not found in MPA report: ",
      target
    )
  }
}

# Obtain TaxIDs using the original SAHMI mapping
taxid <- as.character(kr$V7[selected_idx])

taxid <- unique(
  taxid[!is.na(taxid) & nzchar(taxid)]
)

if (length(taxid) == 0) {
  stop("No valid TaxIDs obtained.")
}

message("Target taxon: ", opt$target_taxon)
message("Selected TaxIDs: ", length(taxid))


#############################################
# Step 5. Read Kraken2 output in chunks
#############################################

message("Starting chunk-based TaxID extraction...")

con_in <- file(opt$output_file, open = "r")
con_out <- file(outfile, open = "a")

total_lines <- 0
matched_lines <- 0
chunk_number <- 0

tryCatch({

  repeat {

    # Read a chunk of Kraken2 output
    lines <- readLines(
      con_in,
      n = opt$chunk_size,
      warn = FALSE
    )

    # Stop when reaching the end of the file
    if (length(lines) == 0) {
      break
    }

    chunk_number <- chunk_number + 1
    total_lines <- total_lines + length(lines)

    # Extract the third column (taxonomic assignment)
    taxon <- sub(
      "^[^\t]*\t[^\t]*\t",
      "",
      lines
    )

    # Extract TaxID from "(taxid XXXXX)"
    taxid_found <- sub(
      ".*\\(taxid ([0-9]+)\\).*",
      "\\1",
      taxon
    )

    # Identify records belonging to target TaxIDs
    keep <- taxid_found %in% taxid

    # Write matching records
    if (any(keep)) {

      writeLines(
        lines[keep],
        con_out
      )

      matched_lines <- matched_lines + sum(keep)
    }

    # Progress report
    if (chunk_number %% 10 == 0) {

      message(
        "Processed lines: ",
        format(total_lines, big.mark = ","),
        " | Matched lines: ",
        format(matched_lines, big.mark = ",")
      )
    }
  }

}, finally = {

  close(con_in)
  close(con_out)

})


#############################################
# Step 6. Report results
#############################################

message("--------------------------------")
message("Extraction completed.")
message("Total lines processed: ",
        format(total_lines, big.mark = ","))
message("Matched lines: ",
        format(matched_lines, big.mark = ","))
message("Output file: ", outfile)
message("--------------------------------")


#############################################
# Step 7. Optionally remove original file
#############################################

if (isFALSE(opt$keep_original)) {

  message("Removing original Kraken2 output...")

  if (!file.remove(opt$output_file)) {
    warning("Could not remove original Kraken2 output.")
  }
}

message("Done!")
