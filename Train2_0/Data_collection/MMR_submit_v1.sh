#!/bin/bash
#SBATCH --job-name=MMR_correction
#SBATCH --output=LogFiles/MMR_Logs/MMR_%j.out
#SBATCH --error=LogFiles/MMR_Logs/MMR_%j.err
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G

#================================================================================
# MMR (Mismatched Read Corrector) Script v1
#
# Corrects mismatches in RNA-seq alignments using MMR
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
Usage: $0 -i INPUT_BAM [OPTIONS]

This script runs MMR (Mismatched Read Corrector) on a single BAM file.
It is designed to be called for each sample after STAR alignment.

REQUIRED:
  -i, --input-bam          Path to the input BAM file (coordinate-sorted).

OPTIONS:
  -o, --output-dir         Directory for MMR output.
                           (Default: MMR_output)
  -a, --annotation         Path to the annotation GTF file.
                           (Default: reference_genomes/human/gencode.v49.primary_assembly.annotation.gtf)
  -t, --threads            Number of threads to use. Overrides SLURM settings.
                           (Default: 8)
  --stranded               Set this flag if the library is strand-specific.
  --paired                 Set this flag for paired-end data.
  --max-frag-size          Maximum fragment size for paired-end data.
                           (Default: 1000000)
  --force                  Force overwrite of existing results.
                           (Default: false)
  --no-coord-sort          Do not create a final coordinate-sorted and indexed BAM.
                           The primary output will be queryname-sorted.
  -h, --help               Display this help message and exit.

MMR Specific Tuning:
  --window-size            Window size for variance optimisation. (Default: 20)
  --iterations             Number of iterations for variance optimisation. (Default: 5)
EOF
}

#================================================================================
# Set default parameters
#================================================================================
INPUT_BAM=""
OUTPUT_DIR="MMR_output"
ANNOTATION_GTF="reference_genomes/human/gencode.v49.primary_assembly.annotation.gtf"
THREADS=8
IS_STRANDED="false"
IS_PAIRED="false"
MAX_FRAGMENT_SIZE=1000000
FORCE_OVERWRITE="false"
SORT_FINAL_BAM="true"
WINDOW_SIZE=20
ITERATIONS=5
FILTER_DIST=1
MAX_LIST_LENGTH=1000

#================================================================================
# Parse command-line arguments
#================================================================================
while [[ "$#" -gt 0 ]]; do
    case $1 in
        -i|--input-bam) INPUT_BAM="$2"; shift ;;
        -o|--output-dir) OUTPUT_DIR="$2"; shift ;;
        -a|--annotation) ANNOTATION_GTF="$2"; shift ;;
        -t|--threads) THREADS="$2"; shift ;;
        --stranded) IS_STRANDED="true" ;;
        --paired) IS_PAIRED="true" ;;
        --max-frag-size) MAX_FRAGMENT_SIZE="$2"; shift ;;
        --force) FORCE_OVERWRITE="true" ;;
        --no-coord-sort) SORT_FINAL_BAM="false" ;;
        --window-size) WINDOW_SIZE="$2"; shift ;;
        --iterations) ITERATIONS="$2"; shift ;;
        -h|--help) usage; exit 0 ;;
        *) log_error "Unknown parameter passed: $1"; usage; exit 1 ;;
    esac
    shift
done

#================================================================================
# Main script logic
#================================================================================
log_info "=========================================="
log_info "MMR Correction Script v1"
log_info "=========================================="

# If running under SLURM, use allocated CPUs unless overridden
if [[ -n "$SLURM_CPUS_PER_TASK" && "$THREADS" -eq 8 ]]; then
    log_info "Using SLURM allocated CPUs: $SLURM_CPUS_PER_TASK"
    THREADS=$SLURM_CPUS_PER_TASK
fi

# --- Parameter Validation ---
log_info "Validating parameters..."
if [[ -z "$INPUT_BAM" ]]; then
    log_error "Input BAM file must be provided with -i or --input-bam."
    usage
    exit 1
fi
if [[ ! -f "$INPUT_BAM" ]]; then
    log_error "Input BAM file not found at: $INPUT_BAM"
    exit 1
fi
if [[ ! -f "$ANNOTATION_GTF" ]]; then
    log_error "Annotation GTF file not found: ${ANNOTATION_GTF}"
    exit 1
fi
if ! command -v mmr &> /dev/null; then
    log_error "MMR command not found. Please ensure it is in your PATH."
    log_error "Try: module load mmr"
    exit 1
fi
if ! command -v samtools &> /dev/null; then
    log_error "samtools command not found. Please ensure it is in your PATH."
    log_error "Try: module load samtools"
    exit 1
fi

# Derive sample name - handle multiple naming patterns
SAMPLE_NAME=$(basename "$INPUT_BAM" _Aligned.sortedByCoord.out.bam)
if [[ "$SAMPLE_NAME" == "$(basename "$INPUT_BAM")" ]]; then
    SAMPLE_NAME=$(basename "$INPUT_BAM" .bam)
fi
log_info "Processing sample: ${SAMPLE_NAME}"

# Define output files
FINAL_SORTED_BAM="${OUTPUT_DIR}/${SAMPLE_NAME}_corrected_sorted.bam"

# --- Check for existing output ---
if [[ -f "$FINAL_SORTED_BAM" && "$FORCE_OVERWRITE" == "false" && "$SORT_FINAL_BAM" == "true" ]]; then
    log_info "=========================================="
    log_info "Final coordinate-sorted BAM already exists: ${FINAL_SORTED_BAM}"
    log_info "Use --force to overwrite. Exiting gracefully."
    log_info "=========================================="
    exit 0
fi

log_info "Validation successful."
log_info ""
log_info "Parameters in use:"
log_info "  - Input BAM:       ${INPUT_BAM}"
log_info "  - Output Dir:      ${OUTPUT_DIR}"
log_info "  - Annotation:      ${ANNOTATION_GTF}"
log_info "  - Threads:         ${THREADS}"
log_info "  - Stranded:        ${IS_STRANDED}"
log_info "  - Paired-end:      ${IS_PAIRED}"
log_info "  - Window Size:     ${WINDOW_SIZE}"
log_info "  - Iterations:      ${ITERATIONS}"
echo ""

# --- Directory Creation ---
mkdir -p "LogFiles/MMR_Logs"
mkdir -p "${OUTPUT_DIR}"

# --- Prepare name-sorted BAM for MMR ---
log_info "=========================================="
log_info "Preparing Input BAM"
log_info "=========================================="
SORT_ORDER=$(samtools view -H "$INPUT_BAM" | grep '@HD' | grep -oP 'SO:\K\w+' || echo "unknown")
log_info "Current BAM sort order: ${SORT_ORDER}"

TEMP_BAM=""
NEEDS_CLEANUP="false"

if [[ "$SORT_ORDER" != "queryname" ]]; then
    log_info "Input BAM is not queryname-sorted. Sorting now..."
    TEMP_BAM="${OUTPUT_DIR}/${SAMPLE_NAME}_temp_queryname.bam"
    NEEDS_CLEANUP="true"
    
    samtools sort -n -@ "${THREADS}" -o "${TEMP_BAM}" "${INPUT_BAM}"
    if [ $? -ne 0 ]; then
        log_error "Failed to sort BAM by queryname."
        exit 1
    fi
    log_info "Queryname sorting complete: ${TEMP_BAM}"
else
    log_info "Input BAM is already queryname-sorted."
    TEMP_BAM="${INPUT_BAM}"
fi
echo ""

# --- Run MMR ---
log_info "=========================================="
log_info "Running MMR Correction"
log_info "=========================================="
QUERYNAME_CORRECTED_BAM="${OUTPUT_DIR}/${SAMPLE_NAME}_corrected.bam"
MMR_LOG="${OUTPUT_DIR}/${SAMPLE_NAME}_mmr.log"

MMR_CMD=(
    mmr -o "${QUERYNAME_CORRECTED_BAM}"
    -t "${THREADS}"
    -a "${ANNOTATION_GTF}"
    -w "${WINDOW_SIZE}"
    -I "${ITERATIONS}"
    -F "${FILTER_DIST}"
    -L "${MAX_LIST_LENGTH}"
    -v
)

if [[ "$IS_STRANDED" == "true" ]]; then
    MMR_CMD+=("-S")
fi
if [[ "$IS_PAIRED" == "true" ]]; then
    MMR_CMD+=("-p" "-i" "${MAX_FRAGMENT_SIZE}")
fi
MMR_CMD+=("${TEMP_BAM}")

log_info "Executing MMR with the following options:"
log_info "  Command: ${MMR_CMD[*]}"
echo ""

eval "${MMR_CMD[*]}" 2>&1 | tee "${MMR_LOG}"

if [ ${PIPESTATUS[0]} -ne 0 ]; then
    log_error "MMR failed for ${SAMPLE_NAME}. Check log: ${MMR_LOG}"
    if [[ "$NEEDS_CLEANUP" == "true" ]]; then rm -f "${TEMP_BAM}"; fi
    exit 1
fi

log_info "MMR correction successful."

# Parse MMR statistics from log if available
if [[ -f "${MMR_LOG}" ]]; then
    CORRECTED_READS=$(grep -i "corrected" "${MMR_LOG}" | tail -1 || echo "N/A")
    if [[ "$CORRECTED_READS" != "N/A" ]]; then
        log_info "Correction statistics: ${CORRECTED_READS}"
    fi
fi
echo ""

# Clean up temporary name-sorted BAM if it was created
if [[ "$NEEDS_CLEANUP" == "true" ]]; then
    log_info "Cleaning up temporary queryname-sorted BAM."
    rm -f "${TEMP_BAM}"
fi

# --- Sort Final BAM by Coordinate (Optional) ---
if [[ "$SORT_FINAL_BAM" == "true" ]]; then
    log_info "=========================================="
    log_info "Sorting and Indexing Final BAM"
    log_info "=========================================="
    log_info "Sorting corrected BAM by coordinate..."
    samtools sort -@ "${THREADS}" -o "${FINAL_SORTED_BAM}" "${QUERYNAME_CORRECTED_BAM}"
    if [ $? -ne 0 ]; then
        log_error "Failed to sort corrected BAM by coordinate."
        exit 1
    fi

    log_info "Indexing coordinate-sorted BAM..."
    samtools index -@ "${THREADS}" "${FINAL_SORTED_BAM}"
    if [ $? -ne 0 ]; then
        log_error "Failed to index final BAM."
        exit 1
    fi

    log_info "Removing intermediate queryname-sorted corrected BAM."
    rm -f "${QUERYNAME_CORRECTED_BAM}"
    
    # Get file sizes
    FINAL_SIZE=$(du -sh "${FINAL_SORTED_BAM}" | awk '{print $1}')
    log_info "Final output: ${FINAL_SORTED_BAM} (${FINAL_SIZE})"
else
    log_info "Skipping final coordinate sort as requested."
    FINAL_SIZE=$(du -sh "${QUERYNAME_CORRECTED_BAM}" | awk '{print $1}')
    log_info "Final output: ${QUERYNAME_CORRECTED_BAM} (${FINAL_SIZE})"
fi

log_info "=========================================="
log_info "MMR Correction Complete for ${SAMPLE_NAME}"
log_info "=========================================="