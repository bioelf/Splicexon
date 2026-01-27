#!/bin/bash
#SBATCH --job-name=STAR_index
#SBATCH --mem=120G
#SBATCH --cpus-per-task=16
#SBATCH --time=24:00:00
#SBATCH --output=LogFiles/STAR_indexing_Logs/STAR_index_%j.out
#SBATCH --error=LogFiles/STAR_indexing_Logs/STAR_index_%j.err

#================================================================================
# STAR Genome Indexing Script v1
# 
# Generates STAR genome index for RNA-seq alignment
#================================================================================

#================================================================================
# Helper functions for logging
#================================================================================
log_info() {
    echo "[INFO] $(date '+%Y-%m-%d %H:%M:%S') - $1"
}

log_error() {
    echo "[ERROR] $(date '+%Y-%m-%d %H:%M:%S') - $1" >&2
}

#================================================================================
# Usage function to display help
#================================================================================
usage() {
    cat <<EOF
Usage: $0 [OPTIONS]

This script runs STAR in genomeGenerate mode to create a genome index.
It is designed to be robust, with parameter validation and error checking.
It can be submitted directly to SLURM or run on the command line.

OPTIONS:
  -g, --genome-dir         Path to the output directory for the STAR index.
                           (Default: reference_genomes/human/STAR_index)
  -f, --fasta-file         Path to the genome FASTA file.
                           (Default: reference_genomes/human/GRCh38.primary_assembly.genome.fa)
  -a, --gtf-file           Path to the gene annotation GTF file (can be gzipped).
                           (Default: reference_genomes/human/gencode.v49.primary_assembly.annotation.gtf)
  -s, --sjdb-overhang      Splice junction database overhang length. See STAR manual for details.
                           (Default: 100)
  -t, --threads            Number of threads to use. This will override the SLURM --cpus-per-task setting.
                           (Default: 16)
  -h, --help               Display this help message and exit.
EOF
}

#================================================================================
# Set default parameters
#================================================================================
GENOME_DIR="reference_genomes/human/STAR_index"
FASTA_FILE="reference_genomes/human/GRCh38.primary_assembly.genome.fa"
GTF_FILE="reference_genomes/human/gencode.v49.primary_assembly.annotation.gtf"
SJDB_OVERHANG=100
THREADS=16

#================================================================================
# Parse command-line arguments
#================================================================================
while [[ "$#" -gt 0 ]]; do
    case $1 in
        -g|--genome-dir) GENOME_DIR="$2"; shift ;;
        -f|--fasta-file) FASTA_FILE="$2"; shift ;;
        -a|--gtf-file) GTF_FILE="$2"; shift ;;
        -s|--sjdb-overhang) SJDB_OVERHANG="$2"; shift ;;
        -t|--threads) THREADS="$2"; shift ;;
        -h|--help) usage; exit 0 ;;
        *) log_error "Unknown parameter passed: $1"; usage; exit 1 ;;
    esac
    shift
done

#================================================================================
# Main script logic starts here
#================================================================================
log_info "=========================================="
log_info "STAR Genome Indexing Script v1"
log_info "=========================================="

# If running under SLURM, use the allocated CPUs unless overridden by the -t flag
if [[ -n "$SLURM_CPUS_PER_TASK" && "$THREADS" -eq 16 ]]; then
    log_info "Using SLURM allocated CPUs: $SLURM_CPUS_PER_TASK"
    THREADS=$SLURM_CPUS_PER_TASK
fi

# --- Parameter Validation ---
log_info "Validating parameters..."
if [[ -z "$GENOME_DIR" || -z "$FASTA_FILE" || -z "$GTF_FILE" ]]; then
    log_error "Missing one or more required parameters: --genome-dir, --fasta-file, --gtf-file"
    usage
    exit 1
fi

# Check if STAR executable is available
if ! command -v STAR &> /dev/null; then
    log_error "STAR command not found. Please ensure STAR is in your PATH or that you've loaded the appropriate module."
    log_error "Try: module load STAR"
    exit 1
fi

# Check for existence of input files
if [[ ! -f "$FASTA_FILE" ]]; then
    log_error "Genome FASTA file not found at: $FASTA_FILE"
    exit 1
fi

if [[ ! -f "$GTF_FILE" ]]; then
    log_error "Annotation GTF file not found at: $GTF_FILE"
    exit 1
fi

log_info "Validation successful."
log_info "Parameters in use:"
log_info "  - Genome Directory: $GENOME_DIR"
log_info "  - FASTA File:       $FASTA_FILE"
log_info "  - GTF File:         $GTF_FILE"
log_info "  - sjdbOverhang:     $SJDB_OVERHANG"
log_info "  - Threads:          $THREADS"
echo ""

# --- Directory Creation ---
log_info "Creating output directory (if it doesn't exist): $GENOME_DIR"
mkdir -p "$GENOME_DIR"
if [ $? -ne 0 ]; then
    log_error "Failed to create output directory: $GENOME_DIR. Please check permissions."
    exit 1
fi

mkdir -p "LogFiles/STAR_indexing_Logs"

# --- Check if index already exists to prevent accidental overwrite ---
if [ -f "${GENOME_DIR}/SA" ]; then
    log_info "=========================================="
    log_info "STAR index file 'SA' already exists in the output directory."
    log_info "Index appears to be complete. Skipping generation."
    log_info "To regenerate the index, please remove the directory contents first:"
    log_info "  rm -rf ${GENOME_DIR}/*"
    log_info "=========================================="
    exit 0
fi

# --- Execute STAR command ---
log_info "=========================================="
log_info "Starting STAR genome generation..."
log_info "This may take 1-4 hours and requires significant memory (typically 30-40 GB)"
log_info "=========================================="
echo ""

STAR --runMode genomeGenerate \
     --genomeDir "$GENOME_DIR" \
     --genomeFastaFiles "$FASTA_FILE" \
     --sjdbGTFfile "$GTF_FILE" \
     --sjdbOverhang "$SJDB_OVERHANG" \
     --runThreadN "$THREADS"

# --- Check Exit Status of STAR ---
STAR_EXIT_CODE=$?
echo ""
log_info "=========================================="
if [ ${STAR_EXIT_CODE} -eq 0 ]; then
    log_info "STAR genome indexing completed successfully."
    log_info "Index created at: $GENOME_DIR"
    log_info ""
    log_info "Index files created:"
    ls -lh "$GENOME_DIR" | grep -v "^total" | awk '{print "  - " $9 " (" $5 ")"}'
else
    log_error "STAR genome indexing failed with exit code ${STAR_EXIT_CODE}."
    log_error "Please check the log file for details."
    exit 1
fi
log_info "=========================================="