import argparse
import sys
import csv

# ==============================================================================
# CONFIGURATION
# ==============================================================================

# Threshold for Low Read Coverage (-2 filter)
MIN_READ_COVERAGE = 10 

# ==============================================================================
# CLASSES & FUNCTIONS
# ==============================================================================

def parse_tissue_file(filepath, tissue_index, gene_db, genes_per_tissue):
    """
    Parses a single SpliSER result file.
    Updates gene_db with site data and genes_per_tissue with gene presence.
    """
    print(f"Processing tissue index {tissue_index} from {filepath}...", file=sys.stderr)
    
    try:
        with open(filepath, 'r') as f:
            # Handle files with or without headers. 
            # SpliSER output usually has a header. We assume standard columns.
            reader = csv.DictReader(f, delimiter='\t')
            
            for row in reader:
                gene_id = row['Gene']
                
                # Skip invalid genes
                if gene_id == 'NA' or not gene_id:
                    continue

                # Mark gene as present in this tissue (for -3 calculation)
                genes_per_tissue[tissue_index].add(gene_id)

                # Extract basic info
                try:
                    site = int(row['Site'])
                    region = row['Region'] # chromosome
                    strand = row['Strand']
                    
                    # Read counts
                    alpha = int(row['alpha_count'])
                    beta1 = int(row['beta1_count'])
                    beta2 = int(row['beta2_count'])
                    total_reads = alpha + beta1 + beta2
                    
                    # SSE Value
                    raw_sse = row['SSE']
                    
                except (ValueError, KeyError):
                    continue # Skip malformed lines

                # --- APPLY FILTERS (-2, -1) ---
                if total_reads < MIN_READ_COVERAGE:
                    final_value = "-2"
                elif not raw_sse or raw_sse.lower() == "na":
                    final_value = "-1"
                else:
                    final_value = raw_sse

                # Initialize Gene entry if not exists
                if gene_id not in gene_db:
                    gene_db[gene_id] = {
                        'region': region,
                        'strand': strand,
                        'sites': {} 
                    }
                
                # Initialize Site entry if not exists
                if site not in gene_db[gene_id]['sites']:
                    # Create a dict to hold values for specific tissues
                    gene_db[gene_id]['sites'][site] = {}

                # Store the value
                gene_db[gene_id]['sites'][site][tissue_index] = final_value

    except FileNotFoundError:
        print(f"Error: File not found: {filepath}", file=sys.stderr)
        sys.exit(1)

def natural_sort_key(key):
    """ Sorts chromosomes naturally (chr1, chr2... chr10) """
    import re
    convert = lambda text: int(text) if text.isdigit() else text.lower()
    alphanum_key = lambda key: [convert(c) for c in re.split('([0-9]+)', key)]
    return alphanum_key(key)

# ==============================================================================
# MAIN LOGIC
# ==============================================================================

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Merge SpliSER files into final format.")
    
    # Arguments for specific tissues
    parser.add_argument("--heart", required=True, help="Path to Heart file")
    parser.add_argument("--liver", required=True, help="Path to Liver file")
    parser.add_argument("--brain", required=True, help="Path to Brain file")
    parser.add_argument("--testis", required=True, help="Path to Testis file")
    parser.add_argument("--output", required=True, help="Path to Output file")

    args = parser.parse_args()

    # Define Order: Heart(0), Liver(1), Brain(2), Testis(3)
    tissues_map = [
        (args.heart),
        (args.liver),
        (args.brain),
        (args.testis)
    ]
    NUM_TISSUES = len(tissues_map)
    
    # Track which genes exist in which tissue (to apply -3 filter)
    # List of Sets: [{genes in heart}, {genes in liver}, ...]
    genes_per_tissue = [set() for _ in range(NUM_TISSUES)]

    # Master Data Structure
    genes_db = {}

    # 1. Parse all files
    for i, path in enumerate(tissues_map):
        parse_tissue_file(path, i, genes_db, genes_per_tissue)

    # 2. Sort Genes (Region -> GeneID)
    print("Sorting data...", file=sys.stderr)
    sorted_gene_ids = sorted(
        genes_db.keys(), 
        key=lambda g: (natural_sort_key(genes_db[g]['region']), g)
    )

    # 3. Write Output
    print(f"Writing to {args.output}...", file=sys.stderr)
    
    with open(args.output, 'w') as out:
        # No header is written, matching the provided example style.
        
        for gene_id in sorted_gene_ids:
            gdata = genes_db[gene_id]
            
            # Sort sites numerically
            sorted_sites = sorted(gdata['sites'].keys())
            
            data_strings = []
            
            for site in sorted_sites:
                site_values = []
                
                # Iterate through tissues in strictly defined order (Heart, Liver, Brain, Testis)
                for i in range(NUM_TISSUES):
                    
                    # Check if we have a value recorded (includes -2, -1, SSE)
                    if i in gdata['sites'][site]:
                        val = gdata['sites'][site][i]
                    
                    # Check if Gene was completely missing in this tissue (-3)
                    elif gene_id not in genes_per_tissue[i]:
                        val = "-3"
                    
                    # Gene exists, but Site missing -> Blank (,,)
                    else:
                        val = ""
                    
                    site_values.append(val)
                
                # Join values: "val,val,val,val"
                val_str = ",".join(site_values)
                data_strings.append(f"{site}:{val_str}")
            
            # Join all sites: "site1:vals;site2:vals"
            final_data_column = ";".join(data_strings)
            
            # Construct row with blank columns for paralog_marker, start, end
            # gene_id, (blank), chromosome, strand, (blank), (blank), data
            row_items = [
                gene_id,
                "",                 # paralog_marker
                gdata['region'],    # chromosome
                gdata['strand'],
                "",                 # gene_start
                "",                 # gene_end
                final_data_column
            ]
            
            out.write("\t".join(row_items) + "\n")

    print("Done.", file=sys.stderr)