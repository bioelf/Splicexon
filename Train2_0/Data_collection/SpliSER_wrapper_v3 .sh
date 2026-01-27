#!/bin/bash

#================================================================================
# Full RNA-Seq Splicing Analysis Pipeline Wrapper v3 (Fixed)
#
# This script orchestrates the entire 4-step analysis workflow for a specific
# species and tissue combination.
#
#   1. STAR Genome Indexing (skipped if index already exists)
#   2. STAR 2-Pass Alignment (per sample)
#   3. MMR Correction (per sample)
#   4. SpliSER Analysis (all samples for the run)
#
# It automatically handles directory structures, reads metadata from the sample
# file, and submits a chain of dependent SLURM jobs.
#================================================================================

# --- Helper functions ---
log_info() {
    echo "[INFO] $(date '+%Y-%m-%d %H:%M:%S') - $1"
}

log_error() {
    echo "[ERROR] $(date '+%Y-%m-%d %H:%M:%S') - $1" >&2
}

cleanup_on_error() {
    log_error "Pipeline submission failed. Cleaning up temporary scripts..."
    rm -f "${ALIGN_WRAPPER_SCRIPT}" "${MMR_WRAPPER_SCRIPT}" "${CLEANUP_SCRIPT}" "${SPLISER_SUBMITTER_SCRIPT}"
    exit 1
}

# --- Determine script directory (works with both qsub and sbatch) ---
get_script_dir() {
    local source="${BASH_SOURCE[0]}"
    while [ -h "$source" ]; do
        local dir="$(cd -P "$(dirname "$source")" && pwd)"
        source="$(readlink "$source")"
        [[ $source != /* ]] && source="$dir/$source"
    done
    cd -P "$(dirname "$source")" && pwd
}

SCRIPT_DIR=$(get_script_dir)

if [[ ! -f "${SCRIPT_DIR}/STAR_genome_indexing_v1.sh" ]]; then
    if [[ -n "$PBS_O_WORKDIR" && -f "${PBS_O_WORKDIR}/Scripts/STAR_genome_indexing_v1.sh" ]]; then
        SCRIPT_DIR="${PBS_O_WORKDIR}/Scripts"
    elif [[ -n "$SLURM_SUBMIT_DIR" && -f "${SLURM_SUBMIT_DIR}/Scripts/STAR_genome_indexing_v1.sh" ]]; then
        SCRIPT_DIR="${SLURM_SUBMIT_DIR}/Scripts"
    elif [[ -f "Scripts/STAR_genome_indexing_v1.sh" ]]; then
        SCRIPT_DIR="$(pwd)/Scripts"
    elif [[ -f "./STAR_genome_indexing_v1.sh" ]]; then
        SCRIPT_DIR="$(pwd)"
    else
        log_error "Cannot locate script directory."
        exit 1
    fi
fi

# --- Usage function ---
usage() {
    cat <<EOF
Usage: $0 -r RNA_SEQ_PARENT_DIR -m METADATA_FILE -f FASTA -g GTF -o OUTPUT_PARENT_DIR --species <species> --tissue <tissue> [OPTIONS]

REQUIRED:
  -r, --rna-seq-parent-dir Path to the parent RNA-seq directory
  -m, --metadata           Path to the metadata TSV file
  -f, --fasta              Path to the genome FASTA file
  -g, --gtf                Path to the genome annotation GTF file
  -o, --output-parent-dir  Path to the main parent output directory
  --species                The organism to process (human, mouse, rat, or macaque)
  --tissue                 The tissue to process (brain, heart, liver, or testis)

OPTIONS:
  --overwrite              Force pipeline to run even if final output exists
  --cleanup                Remove intermediate STAR and MMR directories after completion
  -h, --help               Display this help message
EOF
}

# --- Parse Arguments ---
RNA_SEQ_PARENT_DIR=""
METADATA_FILE=""
FASTA_FILE=""
GTF_FILE=""
OUTPUT_PARENT_DIR=""
SPECIES=""
TISSUE=""
OVERWRITE="false"
CLEANUP="false"

while [[ "$#" -gt 0 ]]; do
    case $1 in
        -r|--rna-seq-parent-dir) RNA_SEQ_PARENT_DIR="$2"; shift ;;
        -m|--metadata) METADATA_FILE="$2"; shift ;;
        -f|--fasta) FASTA_FILE="$2"; shift ;;
        -g|--gtf) GTF_FILE="$2"; shift ;;
        -o|--output-parent-dir) OUTPUT_PARENT_DIR="$2"; shift ;;
        --species) SPECIES="$2"; shift ;;
        --tissue) TISSUE="$2"; shift ;;
        --overwrite) OVERWRITE="true" ;;
        --cleanup) CLEANUP="true" ;;
        -h|--help) usage; exit 0 ;;
        *) log_error "Unknown parameter: $1"; usage; exit 1 ;;
    esac
    shift
done

#================================================================================
# Main script logic
#================================================================================
log_info "=========================================="
log_info "Full Splicing Pipeline Submission v3 (Fixed)"
log_info "=========================================="

# --- Parameter Validation ---
log_info "Validating parameters and setting up paths..."
if [[ -z "$RNA_SEQ_PARENT_DIR" || -z "$METADATA_FILE" || -z "$FASTA_FILE" || -z "$GTF_FILE" || -z "$OUTPUT_PARENT_DIR" || -z "$SPECIES" || -z "$TISSUE" ]]; then
    log_error "Missing required parameters."
    usage
    exit 1
fi

VALID_SPECIES=("human" "mouse" "rat" "macaque")
VALID_TISSUES=("brain" "heart" "liver" "testis")

if [[ ! " ${VALID_SPECIES[@]} " =~ " ${SPECIES} " ]]; then
    log_error "Invalid species: ${SPECIES}"
    exit 1
fi

if [[ ! " ${VALID_TISSUES[@]} " =~ " ${TISSUE} " ]]; then
    log_error "Invalid tissue: ${TISSUE}"
    exit 1
fi

RNA_SEQ_DIR="${RNA_SEQ_PARENT_DIR}/${SPECIES}/${TISSUE}"
if [[ ! -d "$RNA_SEQ_DIR" ]]; then
    log_error "RNA-seq directory not found: ${RNA_SEQ_DIR}"
    exit 1
fi

if [[ ! -f "$METADATA_FILE" || ! -f "$FASTA_FILE" || ! -f "$GTF_FILE" ]]; then
    log_error "Required file not found"
    exit 1
fi

for script in "STAR_genome_indexing_v1.sh" "STAR_2Pass_submit_v1.sh" "MMR_submit_v1.sh" "SpliSER_submit_v2.sh"; do
    if [[ ! -f "${SCRIPT_DIR}/${script}" ]]; then
        log_error "Required script not found: ${SCRIPT_DIR}/${script}"
        exit 1
    fi
done

log_info "Script directory: ${SCRIPT_DIR}"

OUTPUT_DIR="${OUTPUT_PARENT_DIR}/${SPECIES}/${TISSUE}"
log_info "Output will be written to: ${OUTPUT_DIR}"

# Convert to absolute paths
RNA_SEQ_DIR=$(cd "$RNA_SEQ_DIR" && pwd)
METADATA_FILE=$(cd "$(dirname "$METADATA_FILE")" && pwd)/$(basename "$METADATA_FILE")
FASTA_FILE=$(cd "$(dirname "$FASTA_FILE")" && pwd)/$(basename "$FASTA_FILE")
GTF_FILE=$(cd "$(dirname "$GTF_FILE")" && pwd)/$(basename "$GTF_FILE")
OUTPUT_PARENT_DIR=$(mkdir -p "$OUTPUT_PARENT_DIR" && cd "$OUTPUT_PARENT_DIR" && pwd)
OUTPUT_DIR="${OUTPUT_PARENT_DIR}/${SPECIES}/${TISSUE}"

# Define output subdirectories
LOG_DIR="${OUTPUT_DIR}/LogFiles"
STAR_INDEX_DIR="$(dirname "${FASTA_FILE}")/STAR_index"
STAR_ALIGN_DIR="${OUTPUT_DIR}/STAR_output"
MMR_DIR="${OUTPUT_DIR}/MMR_output"
SPLISER_DIR="${OUTPUT_DIR}/SpliSER_output"
FINAL_SPLISER_FILE="${SPLISER_DIR}/final_splicing_events.combined.tsv"

# Create all output directories
mkdir -p "${OUTPUT_DIR}" "${LOG_DIR}" "${STAR_ALIGN_DIR}" "${MMR_DIR}" "${SPLISER_DIR}"

log_info "Key directories:"
log_info "  - RNA-seq data:     ${RNA_SEQ_DIR}"
log_info "  - STAR index:       ${STAR_INDEX_DIR}"
log_info "  - Output:           ${OUTPUT_DIR}"
log_info "  - Scripts:          ${SCRIPT_DIR}"
echo ""

# --- Overwrite Check ---
if [[ -f "$FINAL_SPLISER_FILE" && "$OVERWRITE" == "false" ]]; then
    log_info "Final SpliSER output already exists. Use --overwrite to re-run. Exiting."
    exit 0
fi

# --- Parse Metadata File ---
log_info "=========================================="
log_info "Parsing Metadata File"
log_info "=========================================="

SAMPLE_METADATA="${OUTPUT_DIR}/.sample_metadata.tsv"
head -1 "$METADATA_FILE" > "$SAMPLE_METADATA"

awk -F'\t' -v org="${SPECIES}" -v tis="${TISSUE}" '
    NR==1 {
        for(i=1; i<=NF; i++) {
            gsub(/^[ \t]+|[ \t]+$/, "", $i)
            if($i == "Run_Accession") run_col=i
            if($i == "Organism") org_col=i
            if($i == "Standardized_Tissue") tis_col=i
            if($i == "LIBRARY_LAYOUT") layout_col=i
            if($i == "LIBRARY_STRAND") strand_col=i
            if($i == "Fastq_Ftp") ftp_col=i
        }
        next
    }
    {
        gsub(/^[ \t]+|[ \t]+$/, "", $org_col)
        gsub(/^[ \t]+|[ \t]+$/, "", $tis_col)
        if(tolower($org_col) == tolower(org) && tolower($tis_col) == tolower(tis)) {
            print $0
        }
    }
' "$METADATA_FILE" >> "$SAMPLE_METADATA"

NUM_METADATA_SAMPLES=$(tail -n +2 "$SAMPLE_METADATA" | wc -l)

if [ "$NUM_METADATA_SAMPLES" -eq 0 ]; then
    log_error "No samples found in metadata for ${SPECIES}/${TISSUE}"
    exit 1
fi

log_info "Found ${NUM_METADATA_SAMPLES} samples in metadata for ${SPECIES}/${TISSUE}"

# Detect column positions
HEADER=$(head -1 "$SAMPLE_METADATA")
RUN_COL=$(echo "$HEADER" | awk -F'\t' '{for(i=1;i<=NF;i++) if($i=="Run_Accession") print i}')
LAYOUT_COL=$(echo "$HEADER" | awk -F'\t' '{for(i=1;i<=NF;i++) if($i=="LIBRARY_LAYOUT") print i}')
STRAND_COL=$(echo "$HEADER" | awk -F'\t' '{for(i=1;i<=NF;i++) if($i=="LIBRARY_STRAND") print i}')
FTP_COL=$(echo "$HEADER" | awk -F'\t' '{for(i=1;i<=NF;i++) if($i=="Fastq_Ftp") print i}')

if [[ -z "$RUN_COL" || -z "$LAYOUT_COL" || -z "$STRAND_COL" || -z "$FTP_COL" ]]; then
    log_error "Could not find all required columns in metadata file."
    exit 1
fi

# Build arrays of sample information
declare -a SAMPLE_NAMES
declare -a SAMPLE_LAYOUTS
declare -a SAMPLE_STRANDS
declare -a SAMPLE_FILES_R1
declare -a SAMPLE_FILES_R2

# Parse metadata and match with actual files
while IFS=$'\t' read -r line; do
    [[ "$line" =~ ^Run_Accession ]] && continue
    
    RUN_ACC=$(echo "$line" | awk -F'\t' -v col="$RUN_COL" '{print $col}' | tr -d ' ')
    LAYOUT=$(echo "$line" | awk -F'\t' -v col="$LAYOUT_COL" '{print $col}' | tr -d ' ')
    STRAND=$(echo "$line" | awk -F'\t' -v col="$STRAND_COL" '{print $col}' | tr -d ' ')
    FTP_PATH=$(echo "$line" | awk -F'\t' -v col="$FTP_COL" '{print $col}' | tr -d ' ')
    
    [[ -z "$RUN_ACC" ]] && continue
    
    # Determine if paired-end
    IS_PAIRED=false
    if [[ "$FTP_PATH" == *";"* ]] || [[ "$LAYOUT" == "PAIRED" ]]; then
        IS_PAIRED=true
    fi
    
    # Set file paths based on layout
    if [[ "$IS_PAIRED" == true ]]; then
        FILE_R1="${RNA_SEQ_DIR}/${RUN_ACC}_1.fastq.gz"
        FILE_R2="${RNA_SEQ_DIR}/${RUN_ACC}_2.fastq.gz"
    else
        FILE_R1="${RNA_SEQ_DIR}/${RUN_ACC}.fastq.gz"
        FILE_R2=""
    fi
    
    # Check if file(s) exist
    if [[ "$IS_PAIRED" == true ]]; then
        if [[ -f "$FILE_R1" && -f "$FILE_R2" ]]; then
            SAMPLE_NAMES+=("$RUN_ACC")
            SAMPLE_LAYOUTS+=("$LAYOUT")
            SAMPLE_STRANDS+=("$STRAND")
            SAMPLE_FILES_R1+=("$FILE_R1")
            SAMPLE_FILES_R2+=("$FILE_R2")
        else
            [[ ! -f "$FILE_R1" ]] && log_error "Warning: Read 1 not found for ${RUN_ACC}: ${FILE_R1}"
            [[ ! -f "$FILE_R2" ]] && log_error "Warning: Read 2 not found for ${RUN_ACC}: ${FILE_R2}"
        fi
    else
        if [[ -f "$FILE_R1" ]]; then
            SAMPLE_NAMES+=("$RUN_ACC")
            SAMPLE_LAYOUTS+=("$LAYOUT")
            SAMPLE_STRANDS+=("$STRAND")
            SAMPLE_FILES_R1+=("$FILE_R1")
            SAMPLE_FILES_R2+=("$FILE_R2")
        else
            log_error "Warning: File not found for ${RUN_ACC}: ${FILE_R1}"
        fi
    fi
done < "$SAMPLE_METADATA"

NUM_SAMPLES=${#SAMPLE_NAMES[@]}

if [ "$NUM_SAMPLES" -eq 0 ]; then
    log_error "No FASTQ files found matching metadata samples"
    exit 1
fi

if [ "$NUM_SAMPLES" -ne "$NUM_METADATA_SAMPLES" ]; then
    log_error "Warning: Found ${NUM_SAMPLES} files but metadata has ${NUM_METADATA_SAMPLES} samples"
fi

# Determine library characteristics
NUM_PAIRED=0
NUM_SINGLE=0
NUM_STRANDED=0
NUM_UNSTRANDED=0
NUM_FIRST_STRAND=0
NUM_SECOND_STRAND=0

for i in "${!SAMPLE_NAMES[@]}"; do
    if [[ "${SAMPLE_LAYOUTS[$i]}" == "PAIRED" ]]; then
        ((NUM_PAIRED++))
    else
        ((NUM_SINGLE++))
    fi
    
    STRAND_NORMALIZED=$(echo "${SAMPLE_STRANDS[$i]}" | tr -d '[:space:]' | tr '[:upper:]' '[:lower:]')
    
    if [[ "$STRAND_NORMALIZED" == "-" || "$STRAND_NORMALIZED" == "unstranded" || "$STRAND_NORMALIZED" == "notapplicable" ]]; then
        ((NUM_UNSTRANDED++))
    else
        ((NUM_STRANDED++))
        if [[ "$STRAND_NORMALIZED" == "firststrand" ]]; then
            ((NUM_FIRST_STRAND++))
        elif [[ "$STRAND_NORMALIZED" == "secondstrand" ]]; then
            ((NUM_SECOND_STRAND++))
        fi
    fi
done

log_info "=========================================="
log_info "Pipeline Configuration"
log_info "=========================================="
log_info "Species:         ${SPECIES}"
log_info "Tissue:          ${TISSUE}"
log_info "Samples found:   ${NUM_SAMPLES}"
log_info "  - Paired-end:  ${NUM_PAIRED}"
log_info "  - Single-end:  ${NUM_SINGLE}"
log_info "  - Stranded:    ${NUM_STRANDED}"
log_info "    - First strand:  ${NUM_FIRST_STRAND}"
log_info "    - Second strand: ${NUM_SECOND_STRAND}"
log_info "  - Unstranded:  ${NUM_UNSTRANDED}"
log_info "Input directory: ${RNA_SEQ_DIR}"
log_info "Output directory: ${OUTPUT_DIR}"
echo ""

trap cleanup_on_error ERR

# --- Step 1: STAR Indexing ---
log_info "=========================================="
log_info "STEP 1: STAR Genome Indexing"
log_info "=========================================="
INDEX_DEPENDENCY=""
if [ -f "${STAR_INDEX_DIR}/SA" ]; then
    log_info "STAR index found. Skipping indexing."
else
    log_info "Submitting indexing job..."
    INDEX_JOB_ID=$(sbatch --parsable \
        --output="${LOG_DIR}/star_index_%j.out" \
        --error="${LOG_DIR}/star_index_%j.err" \
        "${SCRIPT_DIR}/STAR_genome_indexing_v1.sh" \
        --genome-dir "${STAR_INDEX_DIR}" \
        --fasta-file "${FASTA_FILE}" \
        --gtf-file "${GTF_FILE}")
    if [ $? -ne 0 ]; then 
        log_error "Failed to submit STAR indexing job."
        exit 1
    fi
    log_info "Indexing job submitted with ID: ${INDEX_JOB_ID}"
    INDEX_DEPENDENCY="--dependency=afterok:${INDEX_JOB_ID}"
fi
echo ""

# --- Step 2: STAR Alignment ---
log_info "=========================================="
log_info "STEP 2: STAR 2-Pass Alignment"
log_info "=========================================="
ALIGN_WRAPPER_SCRIPT="${OUTPUT_DIR}/.align_wrapper.sh"

cat > "${ALIGN_WRAPPER_SCRIPT}" <<'WRAPPER_EOF'
#!/bin/bash
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
WRAPPER_EOF

cat >> "${ALIGN_WRAPPER_SCRIPT}" <<EOF
#SBATCH --output=${LOG_DIR}/star_align_%A_%a.out
#SBATCH --error=${LOG_DIR}/star_align_%A_%a.err

SAMPLE_NAMES=($(printf '"%s" ' "${SAMPLE_NAMES[@]}"))
SAMPLE_LAYOUTS=($(printf '"%s" ' "${SAMPLE_LAYOUTS[@]}"))
SAMPLE_FILES_R1=($(printf '"%s" ' "${SAMPLE_FILES_R1[@]}"))
SAMPLE_FILES_R2=($(printf '"%s" ' "${SAMPLE_FILES_R2[@]}"))

IDX=\$((SLURM_ARRAY_TASK_ID - 1))

if [[ \$IDX -ge ${NUM_SAMPLES} ]]; then
    echo "[ERROR] Array index out of bounds"
    exit 1
fi

SAMPLE_NAME=\${SAMPLE_NAMES[\$IDX]}
LAYOUT=\${SAMPLE_LAYOUTS[\$IDX]}
FILE_R1=\${SAMPLE_FILES_R1[\$IDX]}
FILE_R2=\${SAMPLE_FILES_R2[\$IDX]}

echo "=========================================="
echo "Sample \${SLURM_ARRAY_TASK_ID}/${NUM_SAMPLES}: \${SAMPLE_NAME}"
echo "Layout: \${LAYOUT}"
echo "=========================================="

if [[ "\${LAYOUT}" == "PAIRED" ]]; then
    bash "${SCRIPT_DIR}/STAR_2Pass_submit_v1.sh" \\
        --read1 "\${FILE_R1}" \\
        --read2 "\${FILE_R2}" \\
        --genome-dir "${STAR_INDEX_DIR}" \\
        --output-dir "${STAR_ALIGN_DIR}"
else
    bash "${SCRIPT_DIR}/STAR_2Pass_submit_v1.sh" \\
        --read1 "\${FILE_R1}" \\
        --genome-dir "${STAR_INDEX_DIR}" \\
        --output-dir "${STAR_ALIGN_DIR}"
fi
EOF

ALIGN_JOB_ID=$(sbatch --parsable ${INDEX_DEPENDENCY} --array=1-${NUM_SAMPLES} "${ALIGN_WRAPPER_SCRIPT}")
if [ $? -ne 0 ]; then
    log_error "Failed to submit alignment job."
    cleanup_on_error
fi
log_info "Alignment job submitted: ${ALIGN_JOB_ID}"
echo ""

# --- Step 3: MMR Correction ---
log_info "=========================================="
log_info "STEP 3: MMR Correction"
log_info "=========================================="
MMR_WRAPPER_SCRIPT="${OUTPUT_DIR}/.mmr_wrapper.sh"

cat > "${MMR_WRAPPER_SCRIPT}" <<'WRAPPER_EOF'
#!/bin/bash
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
WRAPPER_EOF

cat >> "${MMR_WRAPPER_SCRIPT}" <<EOF
#SBATCH --output=${LOG_DIR}/mmr_%A_%a.out
#SBATCH --error=${LOG_DIR}/mmr_%A_%a.err

SAMPLE_NAMES=($(printf '"%s" ' "${SAMPLE_NAMES[@]}"))
SAMPLE_LAYOUTS=($(printf '"%s" ' "${SAMPLE_LAYOUTS[@]}"))
SAMPLE_STRANDS=($(printf '"%s" ' "${SAMPLE_STRANDS[@]}"))

IDX=\$((SLURM_ARRAY_TASK_ID - 1))

if [[ \$IDX -ge ${NUM_SAMPLES} ]]; then
    echo "[ERROR] Array index out of bounds"
    exit 1
fi

SAMPLE_NAME=\${SAMPLE_NAMES[\$IDX]}
LAYOUT=\${SAMPLE_LAYOUTS[\$IDX]}
STRAND=\${SAMPLE_STRANDS[\$IDX]}

INPUT_BAM="${STAR_ALIGN_DIR}/second_pass/\${SAMPLE_NAME}_Aligned.sortedByCoord.out.bam"

echo "=========================================="
echo "Sample \${SLURM_ARRAY_TASK_ID}/${NUM_SAMPLES}: \${SAMPLE_NAME}"
echo "=========================================="

MMR_OPTIONS=""
[[ "\${LAYOUT}" == "PAIRED" ]] && MMR_OPTIONS="\${MMR_OPTIONS} --paired"
[[ "\${STRAND}" != "-" && "\${STRAND,,}" != "unstranded" ]] && MMR_OPTIONS="\${MMR_OPTIONS} --stranded"

bash "${SCRIPT_DIR}/MMR_submit_v1.sh" \\
    --input-bam "\${INPUT_BAM}" \\
    --output-dir "${MMR_DIR}" \\
    --annotation "${GTF_FILE}" \\
    \${MMR_OPTIONS}
EOF

MMR_JOB_ID=$(sbatch --parsable --dependency=afterok:${ALIGN_JOB_ID} --array=1-${NUM_SAMPLES} "${MMR_WRAPPER_SCRIPT}")
if [ $? -ne 0 ]; then
    log_error "Failed to submit MMR job."
    cleanup_on_error
fi
log_info "MMR job submitted: ${MMR_JOB_ID}"
echo ""

# --- Step 4: SpliSER ---
log_info "=========================================="
log_info "STEP 4: SpliSER Analysis"
log_info "=========================================="

SPLISER_OPTIONS=""
if [ "$NUM_STRANDED" -gt "$NUM_UNSTRANDED" ]; then
    SPLISER_OPTIONS="--stranded"
    if [ "$NUM_FIRST_STRAND" -gt "$NUM_SECOND_STRAND" ]; then
        SPLISER_OPTIONS="${SPLISER_OPTIONS} --strand-type rf"
        log_info "SpliSER: Stranded (rf/first strand)"
    else
        SPLISER_OPTIONS="${SPLISER_OPTIONS} --strand-type fr"
        log_info "SpliSER: Stranded (fr/second strand)"
    fi
else
    log_info "SpliSER: Unstranded"
fi

if [[ "$CLEANUP" == "true" ]]; then
    CLEANUP_SCRIPT="${OUTPUT_DIR}/.cleanup.sh"
    cat > "${CLEANUP_SCRIPT}" <<EOF
#!/bin/bash
#SBATCH --job-name=Cleanup
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --output=${LOG_DIR}/cleanup_%j.out
#SBATCH --error=${LOG_DIR}/cleanup_%j.err

if [[ -f "${FINAL_SPLISER_FILE}" ]]; then
    echo "Cleaning up intermediate files..."
    [[ -d "${STAR_ALIGN_DIR}" ]] && rm -rf "${STAR_ALIGN_DIR}"
    [[ -d "${MMR_DIR}" ]] && rm -rf "${MMR_DIR}"
    rm -f "${ALIGN_WRAPPER_SCRIPT}" "${MMR_WRAPPER_SCRIPT}" "${CLEANUP_SCRIPT}" "${SAMPLE_METADATA}" "${SPLISER_SUBMITTER_SCRIPT}"
    echo "Cleanup complete."
else
    echo "[WARNING] Final output not found. Skipping cleanup."
    exit 1
fi
EOF
fi

SPLISER_SUBMITTER_SCRIPT="${OUTPUT_DIR}/.spliser_submitter.sh"
SPLISER_JOB_ID_FILE="${OUTPUT_DIR}/.spliser_final_job_id"
LAST_JOB_ID_FILE="${OUTPUT_DIR}/.last_job_id"

cat > "${SPLISER_SUBMITTER_SCRIPT}" <<EOF
#!/bin/bash
#SBATCH --job-name=SpliSER_Submit
#SBATCH --time=00:10:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --output=${LOG_DIR}/spliser_submitter_%j.out
#SBATCH --error=${LOG_DIR}/spliser_submitter_%j.err

bash "${SCRIPT_DIR}/SpliSER_submit_v2.sh" \\
    --input-dir "${MMR_DIR}" \\
    --output-dir "${SPLISER_DIR}" \\
    --annotation "${GTF_FILE}" \\
    --job-id-file "${SPLISER_JOB_ID_FILE}" \\
    ${SPLISER_OPTIONS}

if [ \$? -ne 0 ]; then
    echo "[ERROR] SpliSER submission failed."
    exit 1
fi

SPLISER_FINAL_JOB_ID=\$(cat "${SPLISER_JOB_ID_FILE}")
rm -f "${SPLISER_JOB_ID_FILE}"
echo "SpliSER submitted: \${SPLISER_FINAL_JOB_ID}"
echo "\${SPLISER_FINAL_JOB_ID}" > "${LAST_JOB_ID_FILE}"

if [[ "$CLEANUP" == "true" ]]; then
    CLEANUP_JOB_ID=\$(sbatch --parsable --dependency=afterok:\${SPLISER_FINAL_JOB_ID} "${CLEANUP_SCRIPT}")
    echo "Cleanup job: \${CLEANUP_JOB_ID}"
    echo "\${CLEANUP_JOB_ID}" > "${LAST_JOB_ID_FILE}"
else
    echo "Final job: \${SPLISER_FINAL_JOB_ID}"
fi
EOF

SPLISER_SUBMITTER_JOB_ID=$(sbatch --parsable --dependency=afterok:${MMR_JOB_ID} "${SPLISER_SUBMITTER_SCRIPT}")

if [ $? -ne 0 ]; then
    log_error "Failed to submit SpliSER submitter."
    cleanup_on_error
fi
log_info "SpliSER Submitter: ${SPLISER_SUBMITTER_JOB_ID}"
echo ""

trap - ERR

# --- Final Summary ---
log_info "=========================================="
log_info "Pipeline Submission Complete!"
log_info "=========================================="
log_info "Configuration:"
log_info "  Species: ${SPECIES}, Tissue: ${TISSUE}"
log_info "  Samples: ${NUM_SAMPLES} (PE:${NUM_PAIRED}, SE:${NUM_SINGLE})"
log_info ""
log_info "Job Chain:"
[[ -n "$INDEX_JOB_ID" ]] && log_info "  1. Index: ${INDEX_JOB_ID}"
log_info "  2. Align: ${ALIGN_JOB_ID} (array:1-${NUM_SAMPLES})"
log_info "  3. MMR:   ${MMR_JOB_ID} (array:1-${NUM_SAMPLES})"
log_info "  4. SpliSER: ${SPLISER_SUBMITTER_JOB_ID}"
log_info ""
log_info "Monitor: tail -f ${LOG_DIR}/spliser_submitter_${SPLISER_SUBMITTER_JOB_ID}.out"
log_info "Cancel:  scancel ${ALIGN_JOB_ID} ${MMR_JOB_ID} ${SPLISER_SUBMITTER_JOB_ID}"
log_info ""
log_info "Output: ${FINAL_SPLISER_FILE}"
log_info "=========================================="
