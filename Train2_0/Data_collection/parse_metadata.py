import pandas as pd
import os
import glob

def process_metadata_files(directory: str):
    """
    Processes metadata files in batches within a specified directory.

    For each batch, this script checks if 'LIBRARY_LAYOUT' and 'LIBRARY_STRAND'
    already exist in the '*_Metadata_Parsed.txt' file. If they do, it skips the
    batch. Otherwise, it merges the columns from the corresponding
    '*_Metadata.txt' file.

    Args:
        directory (str): The path to the folder containing the files.
    """
    if not os.path.isdir(directory):
        print(f"❌ Error: Directory not found at '{directory}'")
        return

    # Use glob to find all primary metadata files, which define our batches
    metadata_files = glob.glob(os.path.join(directory, '*_Metadata.txt'))

    if not metadata_files:
        print(f"🤷 No '*_Metadata.txt' files found in the directory: {directory}")
        return

    print(f"Found {len(metadata_files)} batches to process...")

    for meta_filepath in metadata_files:
        prefix = os.path.basename(meta_filepath).replace('_Metadata.txt', '')
        parsed_filepath = os.path.join(directory, f"{prefix}_Metadata_Parsed.txt")

        print(f"\n--- Processing Batch: {prefix} ---")

        if not os.path.exists(parsed_filepath):
            print(f"🟡 Skipping: Corresponding parsed file not found at '{parsed_filepath}'")
            continue

        try:
            df_meta = pd.read_csv(meta_filepath, sep='\t')
            df_parsed = pd.read_csv(parsed_filepath, sep='\t')
            
            # --- New Validation Step ---
            # Check if target columns already exist in the parsed file (case-insensitive)
            parsed_cols_lower = [col.lower() for col in df_parsed.columns]
            required_cols = ['library_layout', 'library_strand']

            if all(req_col in parsed_cols_lower for req_col in required_cols):
                print(f"🟡 Skipping: Target columns ('LIBRARY_LAYOUT', 'LIBRARY_STRAND') already exist in {os.path.basename(parsed_filepath)}.")
                continue

            # --- Original Validation Step ---
            # Check if source columns exist in the metadata file
            meta_cols_lower = [col.lower() for col in df_meta.columns]
            if not all(req_col in meta_cols_lower for req_col in required_cols):
                print(f"🟡 Skipping: Missing one or both source columns ('LIBRARY_LAYOUT', 'LIBRARY_STRAND') in {os.path.basename(meta_filepath)}.")
                continue

            # --- Transformation Step ---
            # Rename 'Source Name' to 'Sample_Name' if it exists
            if 'Source Name' in df_meta.columns:
                df_meta.rename(columns={'Source Name': 'Sample_Name'}, inplace=True)
            elif 'Sample_Name' not in df_meta.columns:
                print(f"❌ Error: Cannot find merge key ('Source Name' or 'Sample_Name') in {os.path.basename(meta_filepath)}.")
                continue

            # Identify the exact casing of the required columns for selection
            layout_col = [col for col in df_meta.columns if col.lower() == 'library_layout'][0]
            strand_col = [col for col in df_meta.columns if col.lower() == 'library_strand'][0]
            
            df_to_merge = df_meta[['Sample_Name', layout_col, strand_col]]

            # --- Merging Step ---
            if 'Sample_Name' not in df_parsed.columns:
                print(f"❌ Error: Merge key 'Sample_Name' not found in {os.path.basename(parsed_filepath)}.")
                continue
            
            # Perform a left merge to keep all original rows from the parsed file
            merged_df = pd.merge(df_parsed, df_to_merge, on='Sample_Name', how='left')

            # Save the result, overwriting the original parsed file
            merged_df.to_csv(parsed_filepath, sep='\t', index=False)
            print(f"✅ Success: Merged layout and strand info into {os.path.basename(parsed_filepath)}")

        except Exception as e:
            print(f"❌ An error occurred while processing {prefix}: {e}")

# --- How to Run ---
if __name__ == '__main__':
    # ❗️ IMPORTANT: Change this to the path of your folder
    target_folder = '...your_working_directory' 
    
    process_metadata_files(target_folder)