#!/bin/bash
#SBATCH --job-name=STAR_2pass
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --error=LogFiles/STAR_2Pass_Logs/star_%A_%a.err
#SBATCH --output=LogFiles/STAR_2Pass_Logs/star_%A_%a.out

#================================================================================
# STAR 2-Pass Alignment Script v1
#
# Performs STAR 2-pass alignment for single or paired-end RNA-seq data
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
Usage: $0 -1 READ1_FASTQ [OPTIONS]

This script performs a 2-pass STAR alignment for a single sample.
It handles both single-end and paired-end data.

REQUIRED:
  -1, --read1              Path to the Read 1 FASTQ file (gzipped).
                           For single-end data, this is the only read file.

OPTIONS:
  -2, --read2              Path to the Read 2 FASTQ file (gzipped).
                           If provided, runs in paired-end mode.
  -o, --output-dir         Parent directory for STAR output.
                           (Default: STAR_output)
  -g, --genome-dir         Path to the pre-built STAR genome index directory.
                           (Default: reference_genomes/human/STAR_index)
  -n, --sample-name        Name of the sample. If not provided, it will be
                           derived from the Read 1 filename.
  -t, --threads            Number of threads to use for alignment.
                           Overrides SLURM settings.
                           (Default: 16)
  --force                  Force overwrite of existing results for this sample.
                           (Default: false)
  --cleanup                Remove the first-pass directory upon successful
                           completion to save space.
                           (Default: false)
  -h, --help               Display this help message and exit.
EOF
}

#================================================================================
# Set default parameters
#================================================================================
READ1=""
READ2=""
OUTPUT_DIR="STAR_output"
GENOME_DIR="reference_genomes/human/STAR_index"
SAMPLE_NAME=""
THREADS=16
FORCE_OVERWRITE="false"
CLEANUP="false"

#================================================================================
# Parse command-line arguments
#================================================================================
while [[ "$#" -gt 0 ]]; do
    case $1 in
        -1|--read1) READ1="$2"; shift ;;
        -2|--read2) READ2="$2"; shift ;;
        -o|--output-dir) OUTPUT_DIR="$2"; shift ;;
        -g|--genome-dir) GENOME_DIR="$2"; shift ;;
        -n|--sample-name) SAMPLE_NAME="$2"; shift ;;
        -t|--threads) THREADS="$2"; shift ;;
        --force) FORCE_OVERWRITE="true" ;;
        --cleanup) CLEANUP="true" ;;
        -h|--help) usage; exit 0 ;;
        *) log_error "Unknown parameter passed: $1"; usage; exit 1 ;;
    esac
    shift
done

#================================================================================
# Main script logic
#================================================================================
log_info "=========================================="
log_info "STAR 2-Pass Alignment Script v1"
log_info "=========================================="

# If running under SLURM, use the allocated CPUs unless overridden by the -t flag
if [[ -n "$SLURM_CPUS_PER_TASK" && "$THREADS" -eq 16 ]]; then
    log_info "Using SLURM allocated CPUs: $SLURM_CPUS_PER_TASK"
    THREADS=$SLURM_CPUS_PER_TASK
fi

# --- Parameter Validation ---
log_info "Validating parameters..."
if [[ -z "$READ1" ]]; then
    log_error "Read 1 FASTQ file must be provided with -1 or --read1."
    usage
    exit 1
fi
if [[ ! -f "$READ1" ]]; then
    log_error "Read 1 FASTQ file not found at: $READ1"
    exit 1
fi
if [[ -n "$READ2" && ! -f "$READ2" ]]; then
    log_error "Read 2 FASTQ file was specified but not found at: $READ2"
    exit 1
fi
if [[ ! -d "$GENOME_DIR" || ! -f "${GENOME_DIR}/SA" ]]; then
    log_error "STAR genome index directory is invalid or incomplete: ${GENOME_DIR}"
    log_error "Please run STAR_genome_indexing_v1.sh first."
    exit 1
fi
if ! command -v STAR &> /dev/null; then
    log_error "STAR command not found. Please load the module or ensure it's in your PATH."
    log_error "Try: module load STAR"
    exit 1
fi

# Derive sample name if not provided
if [[ -z "$SAMPLE_NAME" ]]; then
    # Try multiple patterns
    SAMPLE_NAME=$(basename "$READ1" | sed -E 's/_R1\.fastq\.gz$//')
    if [[ "$SAMPLE_NAME" == "$(basename "$READ1")" ]]; then
        SAMPLE_NAME=$(basename "$READ1" | sed -E 's/_1\.fastq\.gz$//')
    fi
    if [[ "$SAMPLE_NAME" == "$(basename "$READ1")" ]]; then
        SAMPLE_NAME=$(basename "$READ1" | sed -E 's/\.fastq\.gz$//')
    fi
    log_info "Sample name not provided, derived as: ${SAMPLE_NAME}"
fi

# Define pass directories
FIRST_PASS_DIR="${OUTPUT_DIR}/first_pass"
SECOND_PASS_DIR="${OUTPUT_DIR}/second_pass"

# --- Check for existing output ---
FINAL_BAM="${SECOND_PASS_DIR}/${SAMPLE_NAME}_Aligned.sortedByCoord.out.bam"
if [[ -f "$FINAL_BAM" && "$FORCE_OVERWRITE" == "false" ]]; then
    log_info "=========================================="
    log_info "Final BAM file already exists for sample ${SAMPLE_NAME}."
    log_info "Path: ${FINAL_BAM}"
    log_info "Use --force to overwrite. Exiting gracefully."
    log_info "=========================================="
    exit 0
fi

log_info "Validation successful."
log_info ""
log_info "Parameters in use:"
log_info "  - Sample Name:     ${SAMPLE_NAME}"
log_info "  - Read 1:          ${READ1}"
if [[ -n "$READ2" ]]; then
    log_info "  - Read 2:          ${READ2}"
    log_info "  - Sequencing:      Paired-end"
else
    log_info "  - Sequencing:      Single-end"
fi
log_info "  - Output Dir:      ${OUTPUT_DIR}"
log_info "  - Genome Index:    ${GENOME_DIR}"
log_info "  - Threads:         ${THREADS}"
log_info "  - Force Overwrite: ${FORCE_OVERWRITE}"
log_info "  - Cleanup:         ${CLEANUP}"
echo ""

# --- Directory Creation ---
log_info "Creating output directories..."
mkdir -p "LogFiles/STAR_2Pass_Logs"
mkdir -p "${FIRST_PASS_DIR}"
mkdir -p "${SECOND_PASS_DIR}"

# --- Build common STAR arguments ---
STAR_COMMON_ARGS=(
    --genomeDir "${GENOME_DIR}"
    --readFilesCommand zcat
    --runThreadN "${THREADS}"
    --outFileNamePrefix
)
READ_FILES_ARGS=("$READ1")
if [[ -n "$READ2" ]]; then
    READ_FILES_ARGS+=("$READ2")
fi

# --- 1st Pass Alignment ---
log_info "=========================================="
log_info "PASS 1: Initial Alignment"
log_info "=========================================="
log_info "Starting 1st pass alignment for ${SAMPLE_NAME}..."
log_info "This pass identifies novel splice junctions."
echo ""

STAR "${STAR_COMMON_ARGS[@]}" "${FIRST_PASS_DIR}/${SAMPLE_NAME}_" \
     --readFilesIn "${READ_FILES_ARGS[@]}" \
     --outSAMtype None

if [ $? -ne 0 ]; then
    log_error "STAR 1st pass alignment failed for ${SAMPLE_NAME}."
    exit 1
fi

SJ_OUT_FILE="${FIRST_PASS_DIR}/${SAMPLE_NAME}_SJ.out.tab"
if [[ ! -s "$SJ_OUT_FILE" ]]; then
    log_error "Splice junction file from 1st pass is missing or empty: ${SJ_OUT_FILE}"
    exit 1
fi

# Count detected junctions
NUM_JUNCTIONS=$(wc -l < "$SJ_OUT_FILE")
log_info "1st pass complete. Detected ${NUM_JUNCTIONS} splice junctions."
echo ""

# --- 2nd Pass Alignment ---
log_info "=========================================="
log_info "PASS 2: Final Alignment with Novel Junctions"
log_info "=========================================="
log_info "Starting 2nd pass alignment for ${SAMPLE_NAME}..."
log_info "This pass uses detected junctions for improved alignment."
echo ""

STAR "${STAR_COMMON_ARGS[@]}" "${SECOND_PASS_DIR}/${SAMPLE_NAME}_" \
     --readFilesIn "${READ_FILES_ARGS[@]}" \
     --sjdbFileChrStartEnd "$SJ_OUT_FILE" \
     --outSAMtype BAM SortedByCoordinate \
     --outBAMsortingThreadN 4 \
     --limitBAMsortRAM 60000000000

if [ $? -ne 0 ]; then
    log_error "STAR 2nd pass alignment failed for ${SAMPLE_NAME}."
    exit 1
fi

if [[ ! -s "$FINAL_BAM" ]]; then
    log_error "Final BAM file from 2nd pass is missing or empty: ${FINAL_BAM}"
    exit 1
fi

# Get alignment statistics
FINAL_LOG="${SECOND_PASS_DIR}/${SAMPLE_NAME}_Log.final.out"
if [[ -f "$FINAL_LOG" ]]; then
    UNIQUE_MAPPED=$(grep "Uniquely mapped reads %" "$FINAL_LOG" | awk '{print $NF}')
    TOTAL_READS=$(grep "Number of input reads" "$FINAL_LOG" | awk '{print $NF}')
    log_info "Alignment statistics:"
    log_info "  - Total reads:        ${TOTAL_READS}"
    log_info "  - Uniquely mapped:    ${UNIQUE_MAPPED}"
fi

log_info "2nd pass alignment successful."
echo ""

# --- Cleanup ---
if [[ "$CLEANUP" == "true" ]]; then
    log_info "Cleaning up first pass files..."
    FIRST_PASS_SIZE=$(du -sh "${FIRST_PASS_DIR}/${SAMPLE_NAME}_"* 2>/dev/null | awk '{sum+=$1} END {print sum}')
    rm -rf "${FIRST_PASS_DIR}/${SAMPLE_NAME}_"*
    log_info "Removed first pass files (saved ~${FIRST_PASS_SIZE} space)."
fi

log_info "=========================================="
log_info "Alignment Complete for ${SAMPLE_NAME}"
log_info "=========================================="
log_info "Final output BAM: ${FINAL_BAM}"
log_info "Log file:         ${FINAL_LOG}"
log_info "=========================================="