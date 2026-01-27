#!/bin/bash

#================================================================================
# SpliSER Pipeline Submission Script v2 (Fixed)
#
# This script automates the submission of the 3-stage SpliSER pipeline to a 
# SLURM cluster. It finds all '*_corrected_sorted.bam' files in the input 
# directory and creates a chain of dependent jobs to process them.
#
# v2 Changes:
# - Returns the final job ID for proper dependency chaining
# - Writes job ID to a file for the wrapper script to read
#
# Fixed version changes:
# - Corrected log file paths to use OUTPUT_DIR
# - All logs now go to ${OUTPUT_DIR}/LogFiles/SpliSER_Logs/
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
Usage: $0 -i INPUT_DIR -o OUTPUT_DIR -a ANNOTATION_GTF [OPTIONS]

This script automates the submission of the 3-stage SpliSER pipeline to a SLURM cluster.
It finds all '*_corrected_sorted.bam' files in the input directory and creates
a chain of dependent jobs to process them.

REQUIRED:
  -i, --input-dir          Directory containing MMR-corrected BAM files.
  -o, --output-dir         Directory for all SpliSER output and temporary scripts.
  -a, --annotation         Path to the annotation GTF file.

OPTIONS:
  --stranded               Set this flag if the library is strand-specific.
  --strand-type            Strand type ('rf' or 'fr'). Required if --stranded is used. (Default: rf)
  --force                  Set SpliSER to force overwrite existing results. (Default: false)
  --job-id-file            File to write the final job ID (for dependency chaining). (Optional)
  -h, --help               Display this help message and exit.

STAGE 1 RESOURCES (preCombineIntrons):
  --stage1-time            Time limit for Stage 1. (Default: 08:00:00)
  --stage1-cpus            CPUs for Stage 1. (Default: 8)
  --stage1-mem             Memory for Stage 1. (Default: 32G)

STAGE 2 RESOURCES (process array job):
  --stage2-time            Time limit for Stage 2. (Default: 72:00:00)
  --stage2-cpus            CPUs for Stage 2. (Default: 32)
  --stage2-mem             Memory for Stage 2. (Default: 64G)

STAGE 3 RESOURCES (combine):
  --stage3-time            Time limit for Stage 3. (Default: 02:00:00)
  --stage3-cpus            CPUs for Stage 3. (Default: 4)
  --stage3-mem             Memory for Stage 3. (Default: 32G)
EOF
}

#================================================================================
# Set default parameters
#================================================================================
# Core paths
INPUT_DIR=""
OUTPUT_DIR=""
ANNOTATION_GTF=""
JOB_ID_FILE=""

# SpliSER options
IS_STRANDED="false"
STRAND_TYPE="rf"
FORCE_OVERWRITE="false"
ANNOTATION_TYPE="gene"

# Stage 1 Resources
STAGE1_TIME="08:00:00"
STAGE1_CPUS=8
STAGE1_MEM="32G"

# Stage 2 Resources
STAGE2_TIME="72:00:00"
STAGE2_CPUS=32
STAGE2_MEM="64G"

# Stage 3 Resources
STAGE3_TIME="02:00:00"
STAGE3_CPUS=4
STAGE3_MEM="32G"

#================================================================================
# Parse command-line arguments
#================================================================================
while [[ "$#" -gt 0 ]]; do
    case $1 in
        -i|--input-dir) INPUT_DIR="$2"; shift ;;
        -o|--output-dir) OUTPUT_DIR="$2"; shift ;;
        -a|--annotation) ANNOTATION_GTF="$2"; shift ;;
        --stranded) IS_STRANDED="true" ;;
        --strand-type) STRAND_TYPE="$2"; shift ;;
        --force) FORCE_OVERWRITE="true" ;;
        --job-id-file) JOB_ID_FILE="$2"; shift ;;
        --stage1-time) STAGE1_TIME="$2"; shift ;;
        --stage1-cpus) STAGE1_CPUS="$2"; shift ;;
        --stage1-mem) STAGE1_MEM="$2"; shift ;;
        --stage2-time) STAGE2_TIME="$2"; shift ;;
        --stage2-cpus) STAGE2_CPUS="$2"; shift ;;
        --stage2-mem) STAGE2_MEM="$2"; shift ;;
        --stage3-time) STAGE3_TIME="$2"; shift ;;
        --stage3-cpus) STAGE3_CPUS="$2"; shift ;;
        --stage3-mem) STAGE3_MEM="$2"; shift ;;
        -h|--help) usage; exit 0 ;;
        *) log_error "Unknown parameter passed: $1"; usage; exit 1 ;;
    esac
    shift
done

#================================================================================
# Main script logic
#================================================================================
log_info "=========================================="
log_info "SpliSER Pipeline Submission Script v2 (Fixed)"
log_info "=========================================="

# --- Parameter Validation ---
log_info "Validating parameters..."
if [[ -z "$INPUT_DIR" || -z "$OUTPUT_DIR" || -z "$ANNOTATION_GTF" ]]; then
    log_error "Missing one or more required parameters: --input-dir, --output-dir, --annotation"
    usage
    exit 1
fi
if ! command -v sbatch &> /dev/null; then
    log_error "SLURM 'sbatch' command not found. This script requires a SLURM environment."
    exit 1
fi
if ! command -v spliser &> /dev/null; then
    log_error "SpliSER command not found. Please ensure it is in your PATH."
    log_error "Try: module load spliser"
    exit 1
fi
if [[ ! -d "$INPUT_DIR" ]]; then
    log_error "Input directory not found: ${INPUT_DIR}"
    exit 1
fi
if [[ ! -f "$ANNOTATION_GTF" ]]; then
    log_error "Annotation GTF file not found: ${ANNOTATION_GTF}"
    exit 1
fi

# Validate strand type
if [[ "$IS_STRANDED" == "true" && "$STRAND_TYPE" != "rf" && "$STRAND_TYPE" != "fr" ]]; then
    log_error "Invalid strand type: ${STRAND_TYPE}. Must be 'rf' or 'fr'."
    exit 1
fi

# Find input BAM files
shopt -s nullglob
INPUT_BAMS=(${INPUT_DIR}/*_corrected_sorted.bam)
shopt -u nullglob
NUM_SAMPLES=${#INPUT_BAMS[@]}

if [ ${NUM_SAMPLES} -eq 0 ]; then
    log_error "No input BAM files matching '*_corrected_sorted.bam' found in '${INPUT_DIR}'"
    exit 1
fi

log_info "Validation successful."
log_info "Found ${NUM_SAMPLES} samples to process."
log_info "Library type: $([ "$IS_STRANDED" == "true" ] && echo "stranded (${STRAND_TYPE})" || echo "unstranded")"
echo ""

# --- Setup Directories and File Paths ---
mkdir -p "${OUTPUT_DIR}"
LOG_DIR="${OUTPUT_DIR}/LogFiles/SpliSER_Logs"
mkdir -p "${LOG_DIR}"

# Define derived paths
INTRON_FILE_PREFIX="${OUTPUT_DIR}/combined_introns"
COMBINED_INTRONS_FILE="${INTRON_FILE_PREFIX}.introns.tsv"
SAMPLES_FILE="${OUTPUT_DIR}/samples_for_combine.tsv"
FINAL_RESULTS_PREFIX="${OUTPUT_DIR}/final_splicing_events"

# Build SpliSER strandedness arguments
SPLISER_STRAND_ARGS=""
if [[ ${IS_STRANDED} == "true" ]]; then
    SPLISER_STRAND_ARGS="--isStranded -s ${STRAND_TYPE}"
fi

# --- Generate Stage 1 Script: preCombineIntrons ---
log_info "Generating Stage 1 script (preCombineIntrons)..."
STAGE1_SCRIPT="${OUTPUT_DIR}/stage1_preCombineIntrons.sh"
BAM_LIST_STR=$(printf '%s,' "${INPUT_BAMS[@]}")
BAM_LIST_STR=${BAM_LIST_STR%,}

cat > "${STAGE1_SCRIPT}" << EOF
#!/bin/bash
#SBATCH --job-name=SpliSER_Stage1
#SBATCH --time=${STAGE1_TIME}
#SBATCH --cpus-per-task=${STAGE1_CPUS}
#SBATCH --mem=${STAGE1_MEM}
#SBATCH --output=${LOG_DIR}/Stage1_%j.out
#SBATCH --error=${LOG_DIR}/Stage1_%j.err

echo "=========================================="
echo "STAGE 1: SpliSER preCombineIntrons"
echo "Job ID: \${SLURM_JOB_ID}"
echo "Start time: \$(date)"
echo "=========================================="
echo ""
echo "Combining introns from ${NUM_SAMPLES} BAM files..."
echo ""

spliser preCombineIntrons -L "${BAM_LIST_STR}" -o "${INTRON_FILE_PREFIX}" -A "${ANNOTATION_GTF}" ${SPLISER_STRAND_ARGS}

if [ \$? -ne 0 ]; then 
    echo ""
    echo "[ERROR] Stage 1 failed."
    exit 1
fi

echo ""
echo "Stage 1 complete."
if [[ -f "${COMBINED_INTRONS_FILE}" ]]; then
    NUM_INTRONS=\$(wc -l < "${COMBINED_INTRONS_FILE}")
    echo "Combined introns file: ${COMBINED_INTRONS_FILE}"
    echo "Total introns identified: \${NUM_INTRONS}"
fi
echo "End time: \$(date)"
echo "=========================================="
EOF

# --- Generate Stage 2 Script: process (Array) ---
log_info "Generating Stage 2 script (process array)..."
STAGE2_SCRIPT="${OUTPUT_DIR}/stage2_process.sh"

cat > "${STAGE2_SCRIPT}" << EOF
#!/bin/bash
#SBATCH --job-name=SpliSER_Stage2
#SBATCH --time=${STAGE2_TIME}
#SBATCH --cpus-per-task=${STAGE2_CPUS}
#SBATCH --mem=${STAGE2_MEM}
#SBATCH --array=1-${NUM_SAMPLES}
#SBATCH --output=${LOG_DIR}/Stage2_%A_%a.out
#SBATCH --error=${LOG_DIR}/Stage2_%A_%a.err

INPUT_BAMS=(${INPUT_DIR}/*_corrected_sorted.bam)
INPUT_BAM=\${INPUT_BAMS[\$SLURM_ARRAY_TASK_ID-1]}
SAMPLE_NAME=\$(basename \${INPUT_BAM} _corrected_sorted.bam)
SAMPLE_OUT_PREFIX="${OUTPUT_DIR}/\${SAMPLE_NAME}"

echo "=========================================="
echo "STAGE 2: SpliSER process"
echo "Job ID: \${SLURM_JOB_ID}"
echo "Task: \${SLURM_ARRAY_TASK_ID} of ${NUM_SAMPLES}"
echo "Sample: \${SAMPLE_NAME}"
echo "Start time: \$(date)"
echo "=========================================="
echo ""

PERCENT=\$(((\${SLURM_ARRAY_TASK_ID} * 100) / ${NUM_SAMPLES}))
echo "Overall progress: \${PERCENT}%"
echo ""

spliser process -B "\${INPUT_BAM}" -o "\${SAMPLE_OUT_PREFIX}" -A "${ANNOTATION_GTF}" -t "${ANNOTATION_TYPE}" -I "${COMBINED_INTRONS_FILE}" ${SPLISER_STRAND_ARGS}

if [ \$? -ne 0 ]; then 
    echo ""
    echo "[ERROR] Stage 2 failed for \${SAMPLE_NAME}."
    exit 1
fi

echo ""
if [[ -f "\${SAMPLE_OUT_PREFIX}.SpliSER.tsv" ]]; then
    NUM_EVENTS=\$(wc -l < "\${SAMPLE_OUT_PREFIX}.SpliSER.tsv")
    echo "Splicing events detected: \${NUM_EVENTS}"
fi
echo "End time: \$(date)"
echo "=========================================="
EOF

# --- Generate Stage 3 Script: combine ---
log_info "Generating Stage 3 script (combine)..."
STAGE3_SCRIPT="${OUTPUT_DIR}/stage3_combine.sh"

cat > "${STAGE3_SCRIPT}" << EOF
#!/bin/bash
#SBATCH --job-name=SpliSER_Stage3
#SBATCH --time=${STAGE3_TIME}
#SBATCH --cpus-per-task=${STAGE3_CPUS}
#SBATCH --mem=${STAGE3_MEM}
#SBATCH --output=${LOG_DIR}/Stage3_%j.out
#SBATCH --error=${LOG_DIR}/Stage3_%j.err

echo "=========================================="
echo "STAGE 3: SpliSER combine"
echo "Job ID: \${SLURM_JOB_ID}"
echo "Start time: \$(date)"
echo "=========================================="
echo ""
echo "Generating samples file for final combination..."

> "${SAMPLES_FILE}"
FOUND_COUNT=0
for bam_path in ${INPUT_DIR}/*_corrected_sorted.bam; do
    sample_name=\$(basename "\${bam_path}" _corrected_sorted.bam)
    processed_tsv="${OUTPUT_DIR}/\${sample_name}.SpliSER.tsv"
    if [[ -f "\${processed_tsv}" ]]; then
        printf "%s\\t%s\\t%s\\n" "\${sample_name}" "\${processed_tsv}" "\${bam_path}" >> "${SAMPLES_FILE}"
        ((FOUND_COUNT++))
    else
        echo "[WARNING] Expected output not found for \${sample_name}: \${processed_tsv}"
    fi
done

echo "Found \${FOUND_COUNT} of ${NUM_SAMPLES} processed samples."
echo ""

if [[ ! -s "${SAMPLES_FILE}" ]]; then
    echo "[ERROR] No processed .SpliSER.tsv files were found. Stage 2 may have failed for all samples."
    exit 1
fi

if [[ \${FOUND_COUNT} -lt ${NUM_SAMPLES} ]]; then
    echo "[WARNING] Only \${FOUND_COUNT} of ${NUM_SAMPLES} samples were successfully processed."
    echo "[WARNING] Proceeding with available samples, but some data may be missing."
    echo ""
fi

echo "Combining splicing events from all samples..."
echo ""

spliser combine -S "${SAMPLES_FILE}" -o "${FINAL_RESULTS_PREFIX}" ${SPLISER_STRAND_ARGS}

if [ \$? -ne 0 ]; then 
    echo ""
    echo "[ERROR] Stage 3 failed."
    exit 1
fi

echo ""
if [[ -f "${FINAL_RESULTS_PREFIX}.combined.tsv" ]]; then
    NUM_FINAL_EVENTS=\$(wc -l < "${FINAL_RESULTS_PREFIX}.combined.tsv")
    FINAL_SIZE=\$(du -sh "${FINAL_RESULTS_PREFIX}.combined.tsv" | awk '{print \$1}')
    echo "Final combined results: ${FINAL_RESULTS_PREFIX}.combined.tsv"
    echo "Total splicing events: \${NUM_FINAL_EVENTS}"
    echo "File size: \${FINAL_SIZE}"
fi

rm -f "${SAMPLES_FILE}"
echo ""
echo "End time: \$(date)"
echo "=========================================="
echo "SpliSER Pipeline Complete!"
echo "=========================================="
EOF

# --- Submit Jobs with Dependencies ---
log_info "=========================================="
log_info "Submitting SLURM Job Chain"
log_info "=========================================="

# Submit Stage 1
STAGE1_JOB_ID=$(sbatch --parsable "${STAGE1_SCRIPT}")
if [ $? -ne 0 ]; then log_error "Failed to submit Stage 1 job."; exit 1; fi
log_info "Stage 1 (preCombineIntrons) submitted."
log_info "  Job ID: ${STAGE1_JOB_ID}"

# Submit Stage 2 (depends on Stage 1)
STAGE2_JOB_ID=$(sbatch --parsable --dependency=afterok:${STAGE1_JOB_ID} "${STAGE2_SCRIPT}")
if [ $? -ne 0 ]; then log_error "Failed to submit Stage 2 job."; exit 1; fi
log_info "Stage 2 (process array) submitted."
log_info "  Job ID: ${STAGE2_JOB_ID}"
log_info "  Array tasks: 1-${NUM_SAMPLES}"

# Submit Stage 3 (depends on Stage 2)
STAGE3_JOB_ID=$(sbatch --parsable --dependency=afterok:${STAGE2_JOB_ID} "${STAGE3_SCRIPT}")
if [ $? -ne 0 ]; then log_error "Failed to submit Stage 3 job."; exit 1; fi
log_info "Stage 3 (combine) submitted."
log_info "  Job ID: ${STAGE3_JOB_ID}"

# Write the final job ID to file if requested (for wrapper dependency chaining)
if [[ -n "$JOB_ID_FILE" ]]; then
    echo "${STAGE3_JOB_ID}" > "${JOB_ID_FILE}"
    log_info "Final job ID written to: ${JOB_ID_FILE}"
fi

echo ""
log_info "=========================================="
log_info "Pipeline Submission Complete!"
log_info "=========================================="
log_info "Monitoring Commands:"
log_info "  - Check all jobs:    squeue -u \$USER"
log_info "  - Check final job:   squeue --job ${STAGE3_JOB_ID}"
log_info "  - Cancel all jobs:   scancel ${STAGE1_JOB_ID} ${STAGE2_JOB_ID} ${STAGE3_JOB_ID}"
log_info ""
log_info "Output Files:"
log_info "  - Stage 1 output:    ${COMBINED_INTRONS_FILE}"
log_info "  - Stage 2 outputs:   ${OUTPUT_DIR}/<sample>.SpliSER.tsv"
log_info "  - Final results:     ${FINAL_RESULTS_PREFIX}.combined.tsv"
log_info ""
log_info "Log Files:"
log_info "  - All logs:          ${LOG_DIR}/"
log_info "=========================================="

# Return the final job ID for use by calling scripts
echo "${STAGE3_JOB_ID}"
