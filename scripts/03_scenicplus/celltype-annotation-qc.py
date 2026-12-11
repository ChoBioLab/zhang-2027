import pickle
import pandas as pd
import numpy as np

# Load the cisTopic object
projdir = '/mnt/data1/jzhang/projects/perianal-cd/analysis/scenicplus/'
outdir = projdir + 'results/'

# Load the cistopic object
with open(outdir + 'cistopic_obj.pkl', 'rb') as f:
    cistopic_obj = pickle.load(f)

# Get the cell data
cell_data = cistopic_obj.cell_data

# Define the metrics to analyze
metrics = ['nCount_RNA', 'nCount_ATAC', 'nFeature_RNA', 'nFeature_ATAC', 
           'percent.mt', 'percent.rb', 'percent.hb', 'TSS.enrichment']

# Check which metrics are available in the data
available_metrics = [metric for metric in metrics if metric in cell_data.columns]
missing_metrics = [metric for metric in metrics if metric not in cell_data.columns]

print("Available metrics:", available_metrics)
if missing_metrics:
    print("Missing metrics:", missing_metrics)

# Calculate metrics for each cell type
if 'seurat_annotation' in cell_data.columns:
    # Get cell counts for each cell type
    cell_counts = cell_data['seurat_annotation'].value_counts().sort_index()
    
    # Calculate mean and std for each metric by cell type
    celltype_means = cell_data.groupby('seurat_annotation')[available_metrics].mean()
    celltype_stds = cell_data.groupby('seurat_annotation')[available_metrics].std()
    
    # Create comprehensive summary dataframe
    summary_data = []
    
    for cell_type in celltype_means.index:
        row_data = {'cell_type': cell_type, 'cell_count': cell_counts[cell_type]}
        
        # Add mean values
        for metric in available_metrics:
            row_data[f'{metric}_mean'] = round(celltype_means.loc[cell_type, metric], 2)
            row_data[f'{metric}_std'] = round(celltype_stds.loc[cell_type, metric], 2)
        
        summary_data.append(row_data)
    
    # Convert to DataFrame
    summary_df = pd.DataFrame(summary_data)
    
    # Reorder columns to have cell_type, cell_count first, then metrics
    metric_cols = []
    for metric in available_metrics:
        metric_cols.extend([f'{metric}_mean', f'{metric}_std'])
    
    column_order = ['cell_type', 'cell_count'] + metric_cols
    summary_df = summary_df[column_order]
    
    # Sort by cell count (descending)
    summary_df = summary_df.sort_values('cell_count', ascending=False)
    
    # Display results
    print("\n" + "="*120)
    print("CELL TYPE METRICS SUMMARY WITH CELL COUNTS")
    print("="*120)
    print(summary_df.to_string(index=False))
    
    # Save comprehensive results to CSV
    summary_df.to_csv(outdir + 'celltype_metrics_comprehensive.csv', index=False)
    print(f"\nComprehensive results saved to: {outdir}celltype_metrics_comprehensive.csv")
    
    # Create a simpler version with just means and counts
    simple_summary = summary_df[['cell_type', 'cell_count'] + [col for col in summary_df.columns if col.endswith('_mean')]]
    # Rename columns to remove '_mean' suffix
    simple_summary.columns = ['cell_type', 'cell_count'] + [col.replace('_mean', '') for col in simple_summary.columns if col.endswith('_mean')]
    
    print("\n" + "="*100)
    print("SIMPLIFIED SUMMARY (MEANS ONLY WITH CELL COUNTS)")
    print("="*100)
    print(simple_summary.to_string(index=False))
    
    # Save simplified results
    simple_summary.to_csv(outdir + 'celltype_metrics_simple.csv', index=False)
    print(f"\nSimplified results saved to: {outdir}celltype_metrics_simple.csv")
    
    # Print summary statistics
    print("\n" + "="*80)
    print("SUMMARY STATISTICS")
    print("="*80)
    print(f"Total number of cells: {len(cell_data):,}")
    print(f"Number of cell types: {len(cell_counts)}")
    print(f"Largest cell type: {cell_counts.index[0]} ({cell_counts.iloc[0]:,} cells)")
    print(f"Smallest cell type: {cell_counts.index[-1]} ({cell_counts.iloc[-1]:,} cells)")
    
    # Create a separate cell counts only file
    cell_counts_df = pd.DataFrame({
        'cell_type': cell_counts.index,
        'cell_count': cell_counts.values,
        'percentage': round(100 * cell_counts.values / len(cell_data), 2)
    }).sort_values('cell_count', ascending=False)
    
    cell_counts_df.to_csv(outdir + 'celltype_counts.csv', index=False)
    print(f"\nCell counts saved to: {outdir}celltype_counts.csv")
    
else:
    print("Error: 'seurat_annotation' column not found in cell_data")
    print("Available columns:", cell_data.columns.tolist())
