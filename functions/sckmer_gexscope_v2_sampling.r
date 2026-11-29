#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(optparse)
  library(ShortRead)
  library(data.table)
  library(stringr)
})

option_list <- list(
  make_option("--sample_name", type="character"),
  make_option("--fa1", type="character"),
  make_option("--fa2", type="character"),
  make_option("--microbiome_output_file", type="character"),
  make_option("--kraken_report", type="character"),
  make_option("--mpa_report", type="character"),
  make_option("--out_path", type="character"),
  make_option("--ranks", type="character", default="G,S"),
  make_option("--host", type="integer", default=9606),
  make_option("--min_frac", type="double", default=0.5),
  make_option("--kmer_len", type="integer", default=35),
  make_option("--nsample", type="integer", default=1000),
  make_option("--seed", type="integer", default=12345)
)

opt <- parse_args(OptionParser(option_list=option_list))
required <- c("sample_name", "fa1", "fa2", "microbiome_output_file",
              "kraken_report", "mpa_report", "out_path")
for (x in required) {
  if (is.null(opt[[x]]) || !nzchar(opt[[x]])) {
    stop("Missing option: --", x)
  }
}
for (x in c(opt$fa1, opt$fa2, opt$microbiome_output_file,
            opt$kraken_report, opt$mpa_report)) {
  if (!file.exists(x)) stop("File not found: ", x)
}
if (!dir.exists(opt$out_path)) dir.create(opt$out_path, recursive=TRUE)
out_path <- paste0(sub("/+$", "", opt$out_path), "/")
if (is.na(opt$min_frac) || opt$min_frac < 0 || opt$min_frac > 1) {
  stop("--min_frac must be in [0,1]")
}
if (is.na(opt$kmer_len) || opt$kmer_len < 1) {
  stop("--kmer_len must be a positive integer")
}

# GEXSCOPE V2 R1 coordinates (1-based):
# BC1=1-9, linker1=10-25, BC2=26-34, linker2=35-50,
# BC3=51-59, spacer=60, UMI=61-72.
get_barcode <- function(s) {
  paste0(substr(s, 1, 9), "_", substr(s, 26, 34), "_", substr(s, 51, 59))
}
get_umi <- function(s) substr(s, 61, 72)
normalise_id <- function(x) {
  x <- sub("\\s.*$", "", x)
  sub("/[12]$", "", x)
}

message("Reading paired FASTA files.")
f1 <- readFasta(opt$fa1)
f2 <- readFasta(opt$fa2)
s1_all <- as.character(sread(f1))
s2_all <- as.character(sread(f2))
h1 <- as.character(ShortRead::id(f1))
h2 <- as.character(ShortRead::id(f2))
id1 <- normalise_id(h1)
id2 <- normalise_id(h2)

# Match R1/R2 by read ID and preserve R1 order.
j2 <- match(id1, id2)
keep <- which(!is.na(j2))
if (!length(keep)) stop("No paired R1/R2 IDs matched after normalising read IDs.")
if (anyDuplicated(id1)) warning("Duplicate normalised R1 IDs detected; match() uses the first R2 occurrence.")
if (anyDuplicated(id2)) warning("Duplicate normalised R2 IDs detected.")
s1 <- s1_all[keep]
s2 <- s2_all[j2[keep]]
read_id <- id1[keep]
barcode <- get_barcode(s1)
umi <- get_umi(s1)  # extracted for GEXSCOPE V2 compatibility; not used in the original SAHMI summary

if (any(nchar(s1) < 72)) {
  warning(sum(nchar(s1) < 72), " R1 sequences are shorter than 72 nt; their extracted Barcode/UMI may be incomplete.")
}

message("Reading Kraken2 report.")
kr <- read.delim(opt$kraken_report, header=FALSE, sep="\t",
                 quote="", comment.char="", fill=TRUE,
                 stringsAsFactors=FALSE)
if (ncol(kr) < 8) stop("Expected an 8-column Kraken2 report.")
# As in the original sckmer.r, remove the unclassified and root rows.
if (nrow(kr) >= 2) kr <- kr[-c(1, 2), , drop=FALSE]
kr[[7]] <- as.character(kr[[7]])
kr[[8]] <- str_replace_all(trimws(as.character(kr[[8]])), "[^[:alnum:]]", "_")

message("Reading MPA report and mapping lineage names to TaxIDs.")
mpa <- read.delim(opt$mpa_report, header=FALSE, sep="\t",
                  quote="", comment.char="", fill=TRUE,
                  stringsAsFactors=FALSE)
if (ncol(mpa) < 1) stop("MPA report has no taxonomy column.")
mpa$taxid_path <- NA_character_
if (nrow(mpa) >= 2) {
  for (z in 2:nrow(mpa)) {
    nm <- unlist(strsplit(as.character(mpa[z, 1]), "\\|"))
    nm <- str_remove(nm, ".*__")
    nm <- str_replace_all(nm, "[^[:alnum:]]", "_")
    ids <- kr[[7]][match(nm, kr[[8]])]
    ids <- ids[!is.na(ids) & nzchar(ids)]
    if (length(ids)) {
      mpa$taxid_path[z] <- paste0("*", paste(ids, collapse="*"), "*")
    }
  }
}

message("Reading Step 4 microbiome output.")
mo <- read.delim(opt$microbiome_output_file, header=FALSE, sep="\t",
                 quote="", comment.char="", fill=TRUE,
                 stringsAsFactors=FALSE)
if (ncol(mo) < 5) stop("Step 4 output must contain at least 5 tab-delimited columns.")
mo_id <- normalise_id(as.character(mo[[2]]))
taxon <- as.character(mo[[3]])
mo_taxid <- ifelse(grepl("\\(taxid[[:space:]]+[0-9]+\\)", taxon),
                   sub(".*\\(taxid[[:space:]]+([0-9]+)\\).*", "\\1", taxon), NA_character_)
assignment <- as.character(mo[[5]])

ranks <- trimws(strsplit(opt$ranks, ",", fixed=TRUE)[[1]])
valid_taxa <- unique(kr[[7]][as.character(kr[[6]]) %in% ranks])
valid_taxa <- setdiff(valid_taxa, as.character(opt$host))
tx <- unique(mo_taxid[mo_taxid %in% valid_taxa])
tx <- tx[!is.na(tx) & nzchar(tx)]
if (!length(tx)) {
  stop("No TaxIDs in the Step 4 output match the requested Kraken report ranks: ", opt$ranks)
}

# Reproduce the original sckmer.r distinction:
# lin      = target TaxID and its descendants; used to select Step 4 records.
# full.lin = complete lineage (ancestors + target + descendants); used when
#            recovering k-mer regions from the Kraken run-length assignments.
lineages <- setNames(vector("list", length(tx)), tx)
full_lineages <- setNames(vector("list", length(tx)), tx)
for (tax in tx) {
  path_hits <- mpa$taxid_path[!is.na(mpa$taxid_path) &
                               grepl(paste0("\\*", tax, "\\*"), mpa$taxid_path)]
  if (!length(path_hits)) {
    warning("TaxID ", tax, " was not found in the mapped MPA lineages; it will be skipped.")
    lineages[[tax]] <- character(0)
    full_lineages[[tax]] <- character(0)
    next
  }

  # full.lin: all TaxIDs in every MPA path containing the target TaxID.
  full_ids <- unlist(strsplit(path_hits, "\\*"), use.names=FALSE)
  full_ids <- unique(full_ids[grepl("^[0-9]+$", full_ids)])
  full_lineages[[tax]] <- full_ids

  # lin: retain only the part of each path beginning at the target TaxID.
  descendant_paths <- str_extract(path_hits, paste0("\\*", tax, "\\*.*"))
  descendant_ids <- unlist(strsplit(descendant_paths, "\\*"), use.names=FALSE)
  descendant_ids <- unique(descendant_ids[grepl("^[0-9]+$", descendant_ids)])
  lineages[[tax]] <- descendant_ids
}

# Link Step 4 records to the paired FASTA reads.
seq_idx <- match(mo_id, read_id)
ok <- !is.na(seq_idx)
mo <- mo[ok, , drop=FALSE]
mo_id <- mo_id[ok]
mo_taxid <- mo_taxid[ok]
assignment <- assignment[ok]
seq_idx <- seq_idx[ok]
if (!nrow(mo)) stop("No Step 4 read IDs matched the FASTA read IDs.")

# Recover k-mers using the same rules as the original sckmer.r.
process_mate <- function(txt, sequence, full_lin, lin, host, min_frac,
                         klen, bc, target_taxid) {
  if (is.na(txt) || !nzchar(trimws(txt))) return(NULL)
  tokens <- unlist(strsplit(trimws(txt), "[[:space:]]+"))
  split_tokens <- strsplit(tokens, ":", fixed=TRUE)
  valid <- lengths(split_tokens) == 2
  split_tokens <- split_tokens[valid]
  if (!length(split_tokens)) return(NULL)

  tid <- vapply(split_tokens, `[`, character(1), 1)
  nk <- suppressWarnings(as.numeric(vapply(split_tokens, `[`, character(1), 2)))
  valid <- !is.na(nk) & nk > 0
  tid <- tid[valid]
  nk <- nk[valid]
  if (!length(nk) || sum(nk) <= 0) return(NULL)

  # Original SAHMI rule: exclude the whole mate if any run is host-assigned.
  if (any(tid == as.character(host))) return(NULL)

  # Original SAHMI rule: retain TaxID 0 and IDs in full.lin for k-mer recovery.
  use <- tid %in% c("0", full_lin)
  if (!any(use)) return(NULL)
  fkmer_sum <- sum(nk[use]) / sum(nk)
  if (fkmer_sum < min_frac) return(NULL)

  # Reconstruct the original run start positions and extract k-mers.
  nt_start <- cumsum(nk) - nk + 1
  kvals <- character(0)
  for (q in which(use)) {
    run_positions <- nt_start[q] + seq_len(as.integer(nk[q])) - 1
    run_ends <- run_positions + klen - 1
    inside <- run_positions >= 1 & run_ends <= nchar(sequence)
    if (any(inside)) {
      kvals <- c(kvals, substring(sequence, run_positions[inside], run_ends[inside]))
    }
  }
  if (!length(kvals)) return(NULL)

  # 'lin' is retained here to mirror the original n calculation. The original
  # script did not use n in its final kmer/uniq aggregation.
  nt_end <- cumsum(nk) + klen - 1
  nt_len <- nt_end - nt_start + 1
  n_target <- sum(nt_len[tid %in% lin])

  data.table(barcode=bc, taxid=as.character(target_taxid), k=kvals, n=n_target)
}

# Random-sampling version: sample at most --nsample Step 4 records per TaxID.
if (is.na(opt$nsample) || opt$nsample < 1) {
  stop("--nsample must be a positive integer")
}
set.seed(opt$seed)
results <- list()
ri <- 0L
for (tax in tx) {
  message("Processing TaxID ", tax)
  lin <- lineages[[tax]]
  full_lin <- full_lineages[[tax]]
  if (!length(lin) || !length(full_lin)) next

  # As in the original script, select records using lin (target + descendants).
  rows <- which(mo_taxid %in% lin)
  if (!length(rows)) next
  if (length(rows) > opt$nsample) rows <- sample(rows, opt$nsample)

  per_tax <- list()
  pi <- 0L
  for (q in rows) {
    mates <- unlist(strsplit(assignment[q], "\\|:\\|"))
    if (length(mates) < 2) mates <- c(mates, "")
    ix <- seq_idx[q]
    for (m in 1:2) {
      seq_mate <- if (m == 1) s1[ix] else s2[ix]
      z <- process_mate(mates[m], seq_mate, full_lin, lin,
                        opt$host, opt$min_frac, opt$kmer_len,
                        barcode[ix], tax)
      if (!is.null(z)) {
        pi <- pi + 1L
        per_tax[[pi]] <- z
      }
    }
  }
  if (!length(per_tax)) next
  results[[length(results) + 1L]] <- rbindlist(per_tax, use.names=TRUE, fill=TRUE)
}

if (length(results)) {
  ans <- rbindlist(results, use.names=TRUE, fill=TRUE)
  # Match original output: aggregate k-mer count and distinct k-mer sequences
  # for each cell barcode and target TaxID. The n field is not used downstream.
  ans <- ans[, .(kmer=.N, uniq=uniqueN(k)), by=.(barcode, taxid)]
  setorder(ans, taxid, barcode)
} else {
  ans <- data.table(barcode=character(), taxid=character(), kmer=integer(), uniq=integer())
}

outfile <- paste0(out_path, opt$sample_name, ".sckmer.txt")
fwrite(ans, outfile, sep="\t", quote=FALSE)
message("Done: ", outfile, "; output rows: ", nrow(ans))
