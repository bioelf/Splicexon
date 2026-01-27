import pandas as pd
from collections import defaultdict

# Read the data
data = """Run_Accession	Tax_ID	Scientific_Name	Fastq_Ftp	Sample_Name	Study_Accession	Organism	Sex	Organism_Part	Age	Time_Unit	Source	Standardized_Tissue
[... data truncated for brevity ...]"""

# Load data (assuming you have the file)
df = pd.read_csv('...your_working_directory/Merged_Samples.txt', sep='\t')

# Define the target organisms and tissues
organisms = ['human', 'mouse', 'rat', 'macaque']
tissues = ['brain', 'heart', 'liver', 'testis']
target_per_tissue = 24

# Priority order for Source
priority_order = ['Pangolin_Data_Used', 'New_Data', 'Pangolin_Data_Not_Used']

def select_samples(df, organism, tissue, n=24):
    """Select balanced samples for a given organism and tissue."""
    samples = []
    
    # Filter by organism and tissue
    subset = df[(df['Organism'] == organism) & (df['Standardized_Tissue'] == tissue)].copy()
    
    if len(subset) == 0:
        return pd.DataFrame()
    
    # Sort by priority
    subset['Priority'] = subset['Source'].map({
        'Pangolin_Data_Used': 1,
        'New_Data': 2,
        'Pangolin_Data_Not_Used': 3
    })
    subset = subset.sort_values('Priority')
    
    # Try to balance by sex and age
    selected = pd.DataFrame()
    
    for priority in [1, 2, 3]:
        if len(selected) >= n:
            break
            
        priority_subset = subset[subset['Priority'] == priority].copy()
        
        if len(priority_subset) == 0:
            continue
        
        # Calculate age in days for sorting
        priority_subset['Age_Days'] = priority_subset.apply(
            lambda row: convert_to_days(row['Age'], row['Time_Unit']), axis=1
        )
        
        # Sort by sex and age to get diverse samples
        priority_subset = priority_subset.sort_values(['Sex', 'Age_Days'])
        
        # Select samples in a balanced way
        remaining = n - len(selected)
        if len(priority_subset) <= remaining:
            selected = pd.concat([selected, priority_subset])
        else:
            # Stratified sampling by sex if possible
            males = priority_subset[priority_subset['Sex'] == 'male']
            females = priority_subset[priority_subset['Sex'] == 'female']
            mixed = priority_subset[priority_subset['Sex'] == 'mixed']
            
            male_needed = remaining // 2
            female_needed = remaining - male_needed
            
            selected_males = males.head(min(male_needed, len(males)))
            selected_females = females.head(min(female_needed, len(females)))
            selected_mixed = mixed.head(remaining - len(selected_males) - len(selected_females))
            
            selected = pd.concat([selected, selected_males, selected_females, selected_mixed])
    
    return selected.head(n)

def convert_to_days(age, unit):
    """Convert age to days for comparison."""
    try:
        age_val = float(age)
    except:
        return 0
    
    conversions = {
        'day': 1,
        'week': 7,
        'month': 30,
        'year': 365
    }
    
    return age_val * conversions.get(unit, 1)

# Select samples for all combinations
results = []
summary = []

for organism in organisms:
    organism_samples = 0
    for tissue in tissues:
        selected = select_samples(df, organism, tissue, target_per_tissue)
        
        if len(selected) > 0:
            results.append(selected)
            organism_samples += len(selected)
            
            # Create summary
            source_counts = selected['Source'].value_counts().to_dict()
            sex_counts = selected['Sex'].value_counts().to_dict()
            
            summary.append({
                'Organism': organism,
                'Tissue': tissue,
                'Total_Selected': len(selected),
                'Pangolin_Used': source_counts.get('Pangolin_Data_Used', 0),
                'New_Data': source_counts.get('New_Data', 0),
                'Pangolin_Not_Used': source_counts.get('Pangolin_Data_Not_Used', 0),
                'Male': sex_counts.get('male', 0),
                'Female': sex_counts.get('female', 0),
                'Mixed': sex_counts.get('mixed', 0)
            })
    
    print(f"\n{organism.upper()}: {organism_samples} total samples")

# Combine all results
final_selection = pd.concat(results, ignore_index=True)

# Create summary dataframe
summary_df = pd.DataFrame(summary)

# Save results
final_selection.to_csv('...your_working_directory/Selected_Samples.txt', sep='\t', index=False)
summary_df.to_csv('...your_working_directory/Selection_Summary.txt', sep='\t', index=False)

print("\n=== SELECTION SUMMARY ===")
print(summary_df.to_string(index=False))
print(f"\n=== TOTAL SELECTED: {len(final_selection)} samples ===")

# Show breakdown by organism
print("\n=== BREAKDOWN BY ORGANISM ===")
organism_summary = final_selection.groupby('Organism').size()
print(organism_summary)