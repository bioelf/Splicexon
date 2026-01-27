import pandas as pd
import numpy as np
import os

# Ensure the sample directory exists
sample_dir = 'SamplePrep'
os.makedirs(sample_dir, exist_ok=True)

# Read in the sample preparation data
print("\nReading in sample preparation data...")

# Read in the old datasets first
human_6814 = pd.read_table('SamplePrep/E-MTAB-6814_Human.txt')
human_6814['Accession'] = 'E-MTAB-6814'
human_6814_metadata_parsed = pd.read_table('SamplePrep/E-MTAB-6814_Human_Metadata_Parsed.txt')
human_6814 = human_6814.merge(human_6814_metadata_parsed, on='Sample_Name', how='left')
human_6814_metadata = pd.read_table('SamplePrep/E-MTAB-6814_Human_Metadata.txt')

mouse_6798 = pd.read_table('SamplePrep/E-MTAB-6798_Mouse.txt')
mouse_6798['Accession'] = 'E-MTAB-6798'
mouse_6798_metadata_parsed = pd.read_table('SamplePrep/E-MTAB-6798_Mouse_Metadata_Parsed.txt')
mouse_6798 = mouse_6798.merge(mouse_6798_metadata_parsed, on='Sample_Name', how='left')
mouse_6798_metadata = pd.read_table('SamplePrep/E-MTAB-6798_Mouse_Metadata.txt')

rat_6811 = pd.read_table('SamplePrep/E-MTAB-6811_Rat.txt')
rat_6811['Accession'] = 'E-MTAB-6811'
rat_6811_metadata_parsed = pd.read_table('SamplePrep/E-MTAB-6811_Rat_Metadata_Parsed.txt')
rat_6811 = rat_6811.merge(rat_6811_metadata_parsed, on='Sample_Name', how='left')
rat_6811_metadata = pd.read_table('SamplePrep/E-MTAB-6811_Rat_Metadata.txt')

macuaque_6813 = pd.read_table('SamplePrep/E-MTAB-6813_Macaque.txt')
macuaque_6813['Accession'] = 'E-MTAB-6813'
macuaque_6813_metadata_parsed = pd.read_table('SamplePrep/E-MTAB-6813_Macaque_Metadata_Parsed.txt')
macuaque_6813 = macuaque_6813.merge(macuaque_6813_metadata_parsed, on='Sample_Name', how='left')
macaque_6813_metadata = pd.read_table('SamplePrep/E-MTAB-6813_Macaque_Metadata.txt')

old_samples = pd.concat([human_6814, mouse_6798, rat_6811, macuaque_6813], ignore_index=True)
old_samples['Source'] = 'Pangolin_Data'

# Read a new txt file for Pangolin metadata
pangolin_samples = pd.read_table('SamplePrep/Pangolin_Samples.txt')
# From the old_samples, mark those that are in pangolin_samples
old_samples['In_Pangolin'] = old_samples['Sample_Name'].isin(pangolin_samples['Sample_Name'])
# Change "Source" column to "Pangolin_Data_Used" for those that are in pangolin_samples and "Pangolin_Data_Not_Used" for those that are not
old_samples.loc[old_samples['In_Pangolin'], 'Source'] = 'Pangolin_Data_Used'
old_samples.loc[~old_samples['In_Pangolin'], 'Source'] = 'Pangolin_Data_Not_Used'
old_samples.drop(columns=['In_Pangolin'], inplace=True)

# Now read in the new datasets
all_7247 = pd.read_table('SamplePrep/E-MTAB-7247_All.txt')
all_7247['Accession'] = 'E-MTAB-7247'
all_7247_metadata = pd.read_table('SamplePrep/E-MTAB-7247_All_Metadata_Parsed.txt')
all_7247 = all_7247.merge(all_7247_metadata, on='Sample_Name', how='left')
all_7247_metadata = pd.read_table('SamplePrep/E-MTAB-7247_All_Metadata.txt')

human_9045 = pd.read_table('SamplePrep/E-MTAB-9045_Human.txt')
human_9045['Accession'] = 'E-MTAB-9045'
human_9045_metadata = pd.read_table('SamplePrep/E-MTAB-9045_Human_Metadata_Parsed.txt')
human_9045 = human_9045.merge(human_9045_metadata, on='Sample_Name', how='left')
human_9045_metadata = pd.read_table('SamplePrep/E-MTAB-9045_Human_Metadata.txt')

rat_9546 = pd.read_table('SamplePrep/E-MTAB-9546_Rat.txt')
rat_9546['Accession'] = 'E-MTAB-9546'
rat_9546_metadata = pd.read_table('SamplePrep/E-MTAB-9546_Rat_Metadata_Parsed.txt')
rat_9546 = rat_9546.merge(rat_9546_metadata, on='Sample_Name', how='left')
rat_9546_metadata = pd.read_table('SamplePrep/E-MTAB-9546_Rat_Metadata.txt')

human_10634 = pd.read_table('SamplePrep/E-MTAB-10634_Human.txt')
human_10634['Accession'] = 'E-MTAB-10634'
human_10634_metadata = pd.read_table('SamplePrep/E-MTAB-10634_Human_Metadata_Parsed.txt')
human_10634 = human_10634.merge(human_10634_metadata, on='Sample_Name', how='left')
human_10634_metadata = pd.read_table('SamplePrep/E-MTAB-10634_Human_Metadata.txt')

human_10720 = pd.read_table('SamplePrep/E-MTAB-10720_Human.txt')
human_10720['Accession'] = 'E-MTAB-10720'
human_10720_metadata = pd.read_table('SamplePrep/E-MTAB-10720_Human_Metadata_Parsed.txt')
human_10720 = human_10720.merge(human_10720_metadata, on='Sample_Name', how='left')
human_10720_metadata = pd.read_table('SamplePrep/E-MTAB-10720_Human_Metadata.txt')

rat_10752 = pd.read_table('SamplePrep/E-MTAB-10752_Rat.txt')
rat_10752['Accession'] = 'E-MTAB-10752'
rat_10752_metadata = pd.read_table('SamplePrep/E-MTAB-10752_Rat_Metadata_Parsed.txt')
rat_10752 = rat_10752.merge(rat_10752_metadata, on='Sample_Name', how='left')
rat_10752_metadata = pd.read_table('SamplePrep/E-MTAB-10752_Rat_Metadata.txt')

mouse_11124 = pd.read_table('SamplePrep/E-MTAB-11124_Mouse.txt')
mouse_11124['Accession'] = 'E-MTAB-11124'
mouse_11124_metadata = pd.read_table('SamplePrep/E-MTAB-11124_Mouse_Metadata_Parsed.txt')
mouse_11124 = mouse_11124.merge(mouse_11124_metadata, on='Sample_Name', how='left')
mouse_11124_metadata = pd.read_table('SamplePrep/E-MTAB-11124_Mouse_Metadata.txt')

mouse_11635 = pd.read_table('SamplePrep/E-MTAB-11635_Mouse.txt')
mouse_11635['Accession'] = 'E-MTAB-11635'
mouse_11635_metadata = pd.read_table('SamplePrep/E-MTAB-11635_Mouse_Metadata_Parsed.txt')
mouse_11635 = mouse_11635.merge(mouse_11635_metadata, on='Sample_Name', how='left')
mouse_11635_metadata = pd.read_table('SamplePrep/E-MTAB-11635_Mouse_Metadata.txt')

human_12492 = pd.read_table('SamplePrep/E-MTAB-12492_Human.txt')
human_12492['Accession'] = 'E-MTAB-12492'
human_12492_metadata = pd.read_table('SamplePrep/E-MTAB-12492_Human_Metadata_Parsed.txt')
human_12492 = human_12492.merge(human_12492_metadata, on='Sample_Name', how='left')
human_12492_metadata = pd.read_table('SamplePrep/E-MTAB-12492_Human_Metadata.txt')

rat_12701 = pd.read_table('SamplePrep/E-MTAB-12701_Rat.txt')
rat_12701['Accession'] = 'E-MTAB-12701'
rat_12701_metadata = pd.read_table('SamplePrep/E-MTAB-12701_Rat_Metadata_Parsed.txt')
rat_12701 = rat_12701.merge(rat_12701_metadata, on='Sample_Name', how='left')
rat_12701_metadata = pd.read_table('SamplePrep/E-MTAB-12701_Rat_Metadata.txt')

human_12807 = pd.read_table('SamplePrep/E-MTAB-12807_Human.txt')
human_12807['Accession'] = 'E-MTAB-12807'
human_12807_metadata = pd.read_table('SamplePrep/E-MTAB-12807_Human_Metadata_Parsed.txt')
human_12807 = human_12807.merge(human_12807_metadata, on='Sample_Name', how='left')
human_12807_metadata = pd.read_table('SamplePrep/E-MTAB-12807_Human_Metadata.txt')

mouse_12979 = pd.read_table('SamplePrep/E-MTAB-12979_Mouse.txt')
mouse_12979['Accession'] = 'E-MTAB-12979'
mouse_12979_metadata = pd.read_table('SamplePrep/E-MTAB-12979_Mouse_Metadata_Parsed.txt')
mouse_12979 = mouse_12979.merge(mouse_12979_metadata, on='Sample_Name', how='left')
mouse_12979_metadata = pd.read_table('SamplePrep/E-MTAB-12979_Mouse_Metadata.txt')

human_13092 = pd.read_table('SamplePrep/E-MTAB-13092_Human.txt')
human_13092['Accession'] = 'E-MTAB-13092'
human_13092_metadata = pd.read_table('SamplePrep/E-MTAB-13092_Human_Metadata_Parsed.txt')
human_13092 = human_13092.merge(human_13092_metadata, on='Sample_Name', how='left')
human_13092_metadata = pd.read_table('SamplePrep/E-MTAB-13092_Human_Metadata.txt')

mouse_13481 = pd.read_table('SamplePrep/E-MTAB-13481_Mouse.txt')
mouse_13481['Accession'] = 'E-MTAB-13481'
mouse_13481_metadata = pd.read_table('SamplePrep/E-MTAB-13481_Mouse_Metadata_Parsed.txt')
mouse_13481 = mouse_13481.merge(mouse_13481_metadata, on='Sample_Name', how='left')
mouse_13481_metadata = pd.read_table('SamplePrep/E-MTAB-13481_Mouse_Metadata.txt')

rat_13503 = pd.read_table('SamplePrep/E-MTAB-13503_Rat.txt')
rat_13503['Accession'] = 'E-MTAB-13503'
rat_13503_metadata = pd.read_table('SamplePrep/E-MTAB-13503_Rat_Metadata_Parsed.txt')
rat_13503 = rat_13503.merge(rat_13503_metadata, on='Sample_Name', how='left')
rat_13503_metadata = pd.read_table('SamplePrep/E-MTAB-13503_Rat_Metadata.txt')

human_13662 = pd.read_table('SamplePrep/E-MTAB-13662_Human.txt')
human_13662['Accession'] = 'E-MTAB-13662'
human_13662_metadata = pd.read_table('SamplePrep/E-MTAB-13662_Human_Metadata_Parsed.txt')
human_13662 = human_13662.merge(human_13662_metadata, on='Sample_Name', how='left')
human_13662_metadata = pd.read_table('SamplePrep/E-MTAB-13662_Human_Metadata.txt')

human_13673 = pd.read_table('SamplePrep/E-MTAB-13673_Human.txt')
human_13673['Accession'] = 'E-MTAB-13673'
human_13673_metadata = pd.read_table('SamplePrep/E-MTAB-13673_Human_Metadata_Parsed.txt')
human_13673 = human_13673.merge(human_13673_metadata, on='Sample_Name', how='left')
human_13673_metadata = pd.read_table('SamplePrep/E-MTAB-13673_Human_Metadata.txt')

mouse_13804 = pd.read_table('SamplePrep/E-MTAB-13804_Mouse.txt')
mouse_13804['Accession'] = 'E-MTAB-13804'
mouse_13804_metadata = pd.read_table('SamplePrep/E-MTAB-13804_Mouse_Metadata_Parsed.txt')
mouse_13804 = mouse_13804.merge(mouse_13804_metadata, on='Sample_Name', how='left')
mouse_13804_metadata = pd.read_table('SamplePrep/E-MTAB-13804_Mouse_Metadata.txt')

mouse_14659 = pd.read_table('SamplePrep/E-MTAB-14659_Mouse.txt')
mouse_14659['Accession'] = 'E-MTAB-14659'
mouse_14659_metadata = pd.read_table('SamplePrep/E-MTAB-14659_Mouse_Metadata_Parsed.txt')
mouse_14659 = mouse_14659.merge(mouse_14659_metadata, on='Sample_Name', how='left')
mouse_14659_metadata = pd.read_table('SamplePrep/E-MTAB-14659_Mouse_Metadata.txt')

rat_15094 = pd.read_table('SamplePrep/E-MTAB-15094_Rat.txt')
rat_15094['Accession'] = 'E-MTAB-15094'
rat_15094_metadata = pd.read_table('SamplePrep/E-MTAB-15094_Rat_Metadata_Parsed.txt')
rat_15094 = rat_15094.merge(rat_15094_metadata, on='Sample_Name', how='left')
rat_15094_metadata = pd.read_table('SamplePrep/E-MTAB-15094_Rat_Metadata.txt')

all_69241 = pd.read_table('SamplePrep/E-GEOD-69241_All.txt')
all_69241['Accession'] = 'E-GEOD-69241'
all_69241_metadata = pd.read_table('SamplePrep/E-GEOD-69241_All_Metadata_Parsed.txt')
all_69241 = all_69241.merge(all_69241_metadata, on='Sample_Name', how='left')
all_69241_metadata = pd.read_table('SamplePrep/E-GEOD-69241_All_Metadata.txt')

print("Data read successfully.")

# Remove duplicate samples based on 'Sample Name'
print("\nRemoving any duplicate samples and merging the data...")
all_samples = pd.concat([all_7247, human_9045, rat_9546, human_10634, human_10720, rat_10752, 
                         mouse_11124, mouse_11635, human_12492, rat_12701, human_12807, mouse_12979, 
                         human_13092, mouse_13481, rat_13503, human_13662, human_13673, mouse_13804, 
                         mouse_14659, rat_15094, all_69241], ignore_index=True)

all_samples['Source'] = 'New_Data'
all_samples = pd.concat([all_samples, old_samples], ignore_index=True)

# Convert columns to lowercase for consistency
all_samples['Organism_Part'] = all_samples['Organism_Part'].str.lower()
all_samples['Organism'] = all_samples['Organism'].str.lower()
all_samples['Sex'] = all_samples['Sex'].str.lower()

# Create a new column for standardized tissue names "brain, cerebellum, fetal brain cortex, forebrain, heart, heart left ventricle, hindbrain, hippocampus, kidney, liver, ovary, prefrontal cortex, testis"
tissue_mapping = {
    'brain': 'brain',
    'cerebellum': 'brain',
    'fetal brain cortex': 'brain',
    'forebrain': 'brain',
    'hindbrain': 'brain',
    'hippocampus': 'brain',
    'prefrontal cortex': 'brain',
    'heart': 'heart',
    'heart left ventricle': 'heart',
    'kidney': 'kidney',
    'liver': 'liver',
    'ovary': 'ovary',
    'testis': 'testis'
}
all_samples['Standardized_Tissue'] = all_samples['Organism_Part'].map(tissue_mapping)

all_samples.drop_duplicates(subset=['Fastq_Ftp'], inplace=True)
print(f"Samples after removing duplicates: {all_samples.shape[0]}")

# Here is how data looks like
print('\n')
print(all_samples.head())

# Filter out samples based on 'Tissue' and "Organism" information
print("\nFiltering samples based on tissue and organism information...")
samples_to_keep = 'brain|liver|heart|testis'
organisms_to_keep = 'human|mouse|rat|macaque'
all_samples = all_samples[all_samples['Standardized_Tissue'].str.contains(samples_to_keep, case=False, na=False)]
all_samples = all_samples[all_samples['Organism'].str.contains(organisms_to_keep, case=False, na=False)]
print(f"Samples after filtering by tissue and organism: {all_samples.shape[0]}")

print('\nHere is how many samples we have for each tissue per organism:')
print(all_samples.groupby(['Organism', 'Standardized_Tissue']).size().unstack(fill_value=0))

print('\nWriting the cleaned data to a new file...')
all_samples.to_csv(os.path.join(sample_dir, 'Merged_Samples.txt'), sep='\t', index=False)
print("Data written successfully.")