#!/usr/bin/env Rscript
#
# FASTQ Selective Download Script (R version)
# Downloads FASTQ files based on organism and tissue selection
#

# Load required packages
if (!require("data.table", quietly = TRUE)) {
  stop("Package 'data.table' is required. Install it with: install.packages('data.table')")
}

if (!require("optparse", quietly = TRUE)) {
  stop("Package 'optparse' is required. Install it with: install.packages('optparse')")
}

library(data.table)
library(optparse)

# Parse command line arguments
option_list <- list(
  make_option(c("-i", "--input"), type = "character", default = NULL,
              help = "Input TSV file containing sample metadata", metavar = "FILE"),
  make_option(c("-s", "--species"), type = "character", default = NULL,
              help = "Organism to download: human, mouse, rat, or macaque", metavar = "SPECIES"),
  make_option(c("-t", "--tissue"), type = "character", default = NULL,
              help = "Tissue to download: brain, heart, liver, or testis", metavar = "TISSUE"),
  make_option(c("-o", "--output"), type = "character", default = "RNAseq",
              help = "Output base directory [default: %default]", metavar = "DIR"),
  make_option(c("-d", "--dry-run"), action = "store_true", default = FALSE,
              help = "Show what would be downloaded without actually downloading")
)

opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser)

# Validate required arguments
if (is.null(opt$input)) {
  print_help(opt_parser)
  stop("Input file (-i/--input) is required", call. = FALSE)
}

if (is.null(opt$species)) {
  print_help(opt_parser)
  stop("Species (-s/--species) is required", call. = FALSE)
}

if (is.null(opt$tissue)) {
  print_help(opt_parser)
  stop("Tissue (-t/--tissue) is required", call. = FALSE)
}

# Validate choices
valid_organisms <- c("human", "mouse", "rat", "macaque")
valid_tissues <- c("brain", "heart", "liver", "testis")

if (!tolower(opt$species) %in% valid_organisms) {
  stop(sprintf("Invalid organism '%s'. Must be one of: %s", 
               opt$species, paste(valid_organisms, collapse = ", ")), call. = FALSE)
}

if (!tolower(opt$tissue) %in% valid_tissues) {
  stop(sprintf("Invalid tissue '%s'. Must be one of: %s", 
               opt$tissue, paste(valid_tissues, collapse = ", ")), call. = FALSE)
}

# Function to create directory structure
create_directory_structure <- function(base_dir, species, tissue) {
  species_dir <- gsub(" ", "_", species)
  
  full_path <- file.path(base_dir, species_dir, tissue)
  dir.create(full_path, recursive = TRUE, showWarnings = FALSE)
  
  return(full_path)
}

# Function to download FASTQ file
download_fastq <- function(url, output_dir, dry_run = FALSE) {
  # Ensure URL has protocol
  if (!grepl("^(ftp|http)://", url)) {
    url <- paste0("ftp://", url)
  }
  
  filename <- basename(url)
  output_path <- file.path(output_dir, filename)
  
  # Skip if file already exists
  if (file.exists(output_path)) {
    cat(sprintf("  ✓ Already exists: %s\n", filename))
    return(TRUE)
  }
  
  if (dry_run) {
    cat(sprintf("  [DRY RUN] Would download: %s\n", filename))
    return(TRUE)
  }
  
  cat(sprintf("  Downloading: %s\n", filename))
  
  # Try to download using download.file
  tryCatch({
    download.file(url, destfile = output_path, method = "wget", quiet = FALSE)
    cat(sprintf("  ✓ Downloaded: %s\n", filename))
    return(TRUE)
  }, error = function(e) {
    cat(sprintf("  ✗ Failed to download %s: %s\n", filename, e$message))
    return(FALSE)
  })
}

# Main execution
cat(sprintf("Reading sample metadata from: %s\n", opt$input))

# Read the sample metadata file
tryCatch({
  dt <- fread(opt$input, sep = "\t", header = TRUE, stringsAsFactors = FALSE)
  
  # Strip whitespace from column names
  setnames(dt, trimws(names(dt)))
  
  # Strip whitespace from character columns
  char_cols <- names(dt)[sapply(dt, is.character)]
  dt[, (char_cols) := lapply(.SD, trimws), .SDcols = char_cols]
  
}, error = function(e) {
  stop(sprintf("Error reading input file: %s", e$message), call. = FALSE)
})

# Check if required columns exist
required_cols <- c("Organism", "Standardized_Tissue", "Fastq_Ftp", "Sample_Name")
missing_cols <- setdiff(required_cols, names(dt))
if (length(missing_cols) > 0) {
  stop(sprintf("Missing required columns: %s", paste(missing_cols, collapse = ", ")), 
       call. = FALSE)
}

# Filter by organism and tissue (case-insensitive)
filtered_dt <- dt[tolower(Organism) == tolower(opt$species) & 
                    tolower(Standardized_Tissue) == tolower(opt$tissue)]

if (nrow(filtered_dt) == 0) {
  cat(sprintf("\nNo samples found for organism '%s' and tissue '%s'\n", 
              opt$species, opt$tissue))
  cat("\nAvailable combinations:\n")
  combinations <- dt[, .N, by = .(Organism, Standardized_Tissue)]
  print(combinations)
  quit(status = 1)
}

cat(sprintf("\nFound %d samples for %s - %s\n", 
            nrow(filtered_dt), opt$species, opt$tissue))

# Create directory structure
output_dir <- create_directory_structure(opt$output, opt$species, opt$tissue)
cat(sprintf("Output directory: %s\n", output_dir))

if (opt$`dry-run`) {
  cat("\n[DRY RUN MODE - No files will be downloaded]\n\n")
}

# Download FASTQ files
cat("\nDownloading FASTQ files...\n")
total <- 0
success <- 0

for (i in 1:nrow(filtered_dt)) {
  row <- filtered_dt[i, ]
  total <- total + 1
  
  cat(sprintf("\n[%d/%d] Sample: %s\n", i, nrow(filtered_dt), row$Sample_Name))
  
  # Handle multiple FASTQ files (paired-end data)
  fastq_urls <- unlist(strsplit(row$Fastq_Ftp, ";"))
  
  for (url in fastq_urls) {
    url <- trimws(url)
    if (download_fastq(url, output_dir, opt$`dry-run`)) {
      success <- success + 1
    }
  }
}

# Summary
cat("\n")
cat(paste(rep("=", 60), collapse = ""), "\n")
cat("Download Summary:\n")
cat(sprintf("  Organism: %s\n", opt$species))
cat(sprintf("  Tissue: %s\n", opt$tissue))
cat(sprintf("  Samples processed: %d\n", nrow(filtered_dt)))
cat(sprintf("  Files downloaded: %d/%d\n", success, total))
cat(sprintf("  Output directory: %s\n", output_dir))
if (opt$`dry-run`) {
  cat("  (DRY RUN - no files were actually downloaded)\n")
}
cat(paste(rep("=", 60), collapse = ""), "\n")