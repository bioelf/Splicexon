#!/bin/bash

#=======================================================================
# Slurm Directives
#=======================================================================
#SBATCH --job-name=merge_splice_sites_large_mem
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=128G                # <<< INCREASED from 32G to 128G
#SBATCH --time=04:00:00
#SBATCH --output=merge_sites_large_mem-%j.out
#SBATCH --error=merge_sites_large_mem-%j.err
#=======================================================================

# --- Script Start ---
set -e
set -u

# --- 1. Input Validation & Setup ---
if [ "$#" -lt 2 ]; then
    echo "Error: At least two arguments are required."
    echo "Usage: sbatch $0 <input1.tsv> [input2.tsv ...] <output.tsv>"
    echo "       The last argument is always the output file."
    exit 1
fi

# --- POSIX-COMPLIANT ARGUMENT PARSING ---
for last; do true; done
OUTPUT_FILE="$last"

INPUT_FILES=""
while [ "$#" -gt 1 ]; do
    INPUT_FILES="$INPUT_FILES $1"
    shift
done

echo "Job started on $(hostname)"
echo "Input files: $INPUT_FILES"
echo "Output file: ${OUTPUT_FILE}"
echo "---"

#=======================================================================
# Main Single-Pass AWK Merge Script
#=======================================================================
echo "--- Starting Merge Process with Pangolin Logic ---"

# This awk command is identical to before, but now it has 128G of RAM
cat $INPUT_FILES | awk -F'\t' '
    BEGIN {
        OFS = "\t"
        JOIN_CHAR = "," # Char to join list/dict items for later processing
        SUBSEP = "\034" # Array subscript separator
    }

    # Skip header lines
    ($1 == "Sample") { next }

    # Main processing block for every data line
    {
        site_id = $2 ":" $3
        sample_id = $1
        
        sse = $6
        alpha = $7
        beta1 = $8
        beta2 = $9
        total_reads = alpha + beta1 + beta2

        # --- 1. Store all per-sample data ---
        store_sse[site_id, sample_id] = sse
        store_alpha[site_id, sample_id] = alpha
        store_beta1[site_id, sample_id] = beta1
        store_beta2[site_id, sample_id] = beta2

        # --- 2. Store static data (assumes it is identical for a given site)
        static_region[site_id] = $2
        static_site[site_id] = $3
        static_strand[site_id] = $4
        static_gene[site_id] = $5
        static_flag[site_id] = $10 # MultiGeneFlag

        # --- 3. Track unique samples for this site_id ---
        if (! ( (site_id, sample_id) in samples_seen) ) {
            samples_seen[site_id, sample_id] = 1
            # Store the sample_id in a list for this site
            sample_list[site_id] = sample_list[site_id] sample_id JOIN_CHAR
        }

        # --- 4. Track filters ---
        # Filter 1: >= 1 alpha read
        if (alpha >= 1) {
            filter1_hits[site_id]++
        }
        # Filter 2 (Proxy): >= 5 total reads
        if (total_reads >= 5) {
            filter2_hits[site_id]++
        }
        
        # --- 5. Aggregate Lists/Dicts as strings for later processing ---
        # 'Others' list ($11)
        gsub(/[\[\]]/, "", $11);
        if ($11 != "") merged_others_str[site_id] = merged_others_str[site_id] JOIN_CHAR $11
        
        # 'Competitors' list ($13)
        gsub(/[\[\]]/, "", $13);
        if ($13 != "") merged_comp_str[site_id] = merged_comp_str[site_id] JOIN_CHAR $13
        
        # 'Partners' dict ($12)
        gsub(/[{}]/, "", $12);
        if ($12 != "") merged_partners_str[site_id] = merged_partners_str[site_id] JOIN_CHAR $12
    }

    # END block: Runs *after* all files are processed
    END {
        # Print the new header
        print "Region\tSite\tStrand\tGene\tSSE\talpha_count\tbeta1_count\tbeta2_count\tMultiGeneFlag\tOthers\tPartners\tCompetitors"

        # Now, iterate over every unique site we found
        for (site_id in static_region) {
            
            # --- A. Apply Pangolin Filters ---
            if (filter1_hits[site_id] < 2) { continue } # Must have >= 1 alpha in >= 2 samples
            if (filter2_hits[site_id] < 2) { continue } # Must have >= 5 reads in >= 2 samples

            # --- B. Initialize Merged Values ---
            sum_alpha = 0
            sum_beta1 = 0
            sum_beta2 = 0
            weighted_sse_sum = 0
            total_read_sum = 0
            
            # Get the list of samples that had this site
            split(sample_list[site_id], samples, JOIN_CHAR)

            # --- C. Loop over samples for this site to calculate merged values ---
            for (i in samples) {
                sample_id = samples[i]
                if (sample_id == "") continue

                # Get stored values
                s = store_sse[site_id, sample_id]
                a = store_alpha[site_id, sample_id]
                b1 = store_beta1[site_id, sample_id]
                b2 = store_beta2[site_id, sample_id]

                # Sum counts for final output
                sum_alpha += a
                sum_beta1 += b1
                sum_beta2 += b2
                
                # Calculate for weighted average SSE
                total_reads_s = a + b1 + b2
                weighted_sse_sum += (s * total_reads_s)
                total_read_sum += total_reads_s
            }
            
            # --- D. Finalize Merged SSE ---
            merged_sse_str = "0.000"
            if (total_read_sum > 0) {
                merged_sse = weighted_sse_sum / total_read_sum
                merged_sse_str = sprintf("%.3f", merged_sse)
            }

            # --- E. Rebuild Merged Lists/Dicts (from saved strings) ---
            
            # 'Others'
            split("", unique_items); delete unique_items # POSIX-safe clear array
            n = split(merged_others_str[site_id], temp_arr, /[, ]+/)
            for (i=1; i<=n; i++) if (temp_arr[i] != "") unique_items[temp_arr[i]] = 1
            others_out = ""; for (item in unique_items) others_out = (others_out == "") ? item : others_out ", " item
            others_out = (others_out == "") ? "[]" : "[" others_out "]"

            # 'Competitors'
            split("", unique_items); delete unique_items
            n = split(merged_comp_str[site_id], temp_arr, /[, ]+/)
            for (i=1; i<=n; i++) if (temp_arr[i] != "") unique_items[temp_arr[i]] = 1
            comp_out = ""; for (item in unique_items) comp_out = (comp_out == "") ? item : comp_out ", " item
            comp_out = (comp_out == "") ? "[]" : "[" comp_out "]"

            # 'Partners' (Summed)
            split("", summed_partners); delete summed_partners
            n = split(merged_partners_str[site_id], temp_arr, /[, ]+/)
            for (i=1; i<=n; i++) {
                if (temp_arr[i] != "") {
                    split(temp_arr[i], kv, /:/)
                    if (kv[1] != "") summed_partners[kv[1]] += kv[2]
                }
            }
            partners_out = ""; for (key in summed_partners) partners_out = (partners_out == "") ? key ": " summed_partners[key] : partners_out ", " key ": " summed_partners[key]
            partners_out = (partners_out == "") ? "{}" : "{" partners_out "}"


            # --- F. Print Merged Line ---
            print static_region[site_id], static_site[site_id], static_strand[site_id], static_gene[site_id], \
                  merged_sse_str, sum_alpha, sum_beta1, sum_beta2, \
                  static_flag[site_id], others_out, partners_out, comp_out
        }
    }
' > "${OUTPUT_FILE}"

echo "--- Merge Process Complete ---"
echo "Job finished successfully. Merged results saved to ${OUTPUT_FILE}."
# --- Script End ---
