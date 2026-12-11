#!/usr/bin/env python3

import pandas as pd
import subprocess
import os
import sys
from pathlib import Path
import argparse
import logging
from concurrent.futures import ProcessPoolExecutor, as_completed
import time

# Setup logging
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(levelname)s - %(message)s',
    handlers=[
        logging.FileHandler('cellbender_batch.log'),
        logging.StreamHandler()
    ]
)
logger = logging.getLogger(__name__)

def check_input_files(sample_dir):
    """
    Check if required input files exist for Cell Ranger ARC output
    """
    raw_h5 = os.path.join(sample_dir, "raw_feature_bc_matrix.h5")
    filtered_h5 = os.path.join(sample_dir, "filtered_feature_bc_matrix.h5")
    
    if os.path.exists(raw_h5):
        return raw_h5, "h5"
    elif os.path.exists(filtered_h5):
        logger.warning(f"Only filtered matrix found for {sample_dir}, using filtered data")
        return filtered_h5, "h5"
    else:
        # Check for MTX format
        raw_mtx_dir = os.path.join(sample_dir, "raw_feature_bc_matrix")
        filtered_mtx_dir = os.path.join(sample_dir, "filtered_feature_bc_matrix")
        
        if os.path.exists(raw_mtx_dir):
            return raw_mtx_dir, "mtx"
        elif os.path.exists(filtered_mtx_dir):
            logger.warning(f"Only filtered matrix found for {sample_dir}, using filtered data")
            return filtered_mtx_dir, "mtx"
        else:
            return None, None

def estimate_cell_parameters(input_file, file_type):
    """
    Estimate parameters from the data
    """
    try:
        import scanpy as sc
        import numpy as np
        
        # Read data based on type
        if file_type == "h5":
            adata = sc.read_10x_h5(input_file, gex_only=True)  # Only GEX for CellBender
        else:  # mtx
            adata = sc.read_10x_mtx(input_file, var_names='gene_symbols', cache=True)
        
        adata.var_names_unique()
        
        # Basic filtering to estimate real cells
        sc.pp.filter_cells(adata, min_genes=200)
        sc.pp.filter_genes(adata, min_cells=3)
        
        n_cells = adata.n_obs
        n_genes = adata.n_vars
        median_counts = np.median(adata.obs['total_counts'] if 'total_counts' in adata.obs.columns 
                                 else np.array(adata.X.sum(axis=1)).flatten())
        
        # Parameter recommendations
        expected_cells = min(n_cells, 50000)  # Cap for memory
        total_droplets = max(expected_cells * 2, 50000)
        
        return {
            'expected_cells': expected_cells,
            'total_droplets_included': total_droplets,
            'estimated_cells': n_cells,
            'n_genes': n_genes,
            'median_counts': median_counts
        }
        
    except Exception as e:
        logger.warning(f"Could not estimate parameters: {e}")
        return {
            'expected_cells': 10000,
            'total_droplets_included': 50000,
            'estimated_cells': 'unknown',
            'n_genes': 'unknown',
            'median_counts': 'unknown'
        }

def run_cellbender_sample(sample_info, output_base_dir, cellbender_params):
    """
    Run CellBender on a single sample
    """
    sample_name = sample_info['name']
    sample_dir = sample_info['dir']
    
    logger.info(f"Processing sample: {sample_name}")
    
    # Check input files
    input_file, file_type = check_input_files(sample_dir)
    if input_file is None:
        logger.error(f"No valid input files found for {sample_name} in {sample_dir}")
        return {'sample': sample_name, 'status': 'failed', 'error': 'No input files'}
    
    logger.info(f"Using input: {input_file} (type: {file_type})")
    
    # Estimate parameters
    if cellbender_params.get('auto_estimate', True):
        logger.info(f"Estimating parameters for {sample_name}")
        params = estimate_cell_parameters(input_file, file_type)
        logger.info(f"Estimated params for {sample_name}: {params}")
    else:
        params = {}
    
    # Create sample output directory
    sample_output_dir = os.path.join(output_base_dir, sample_name)
    os.makedirs(sample_output_dir, exist_ok=True)
    
    # Merge parameters
    final_params = {**cellbender_params, **params}
    
    # Build CellBender command
    output_file = os.path.join(sample_output_dir, f"{sample_name}_cellbender.h5")
    
    cmd = [
        'cellbender', 'remove-background',
        '--input', input_file,
        '--output', output_file,
        '--expected-cells', str(final_params.get('expected_cells', 10000)),
        '--total-droplets-included', str(final_params.get('total_droplets_included', 50000)),
        '--fpr', '0.05', '--fpr', '0.1',
        '--epochs', str(final_params.get('epochs', 150)),
        '--z-dim', str(final_params.get('z_dim', 100)),
        '--z-layers', str(final_params.get('z_layers', 500)),
        '--empty-drop-training-fraction', str(final_params.get('empty_drop_training_fraction', 0.2)),
        '--ignore-features', str(final_params.get('ignore_features', 100)),
        '--low-count-threshold', str(final_params.get('low_count_threshold', 15)),
        '--learning-rate', str(final_params.get('learning_rate', 1e-4))
    ]
    
    if final_params.get('cuda', True):
        cmd.append('--cuda')
    
    # Log command
    logger.info(f"Running CellBender for {sample_name}")
    logger.info(f"Command: {' '.join(cmd)}")
    
    # Run CellBender
    start_time = time.time()
    try:
        result = subprocess.run(
            cmd, 
            check=True, 
            capture_output=True, 
            text=True,
            timeout=83200  # 12 hour timeout
        )
        
        duration = time.time() - start_time
        logger.info(f"✓ CellBender completed for {sample_name} in {duration:.1f}s")
        
        return {
            'sample': sample_name,
            'status': 'success',
            'duration': duration,
            'output_dir': sample_output_dir,
            'parameters': final_params
        }
        
    except subprocess.TimeoutExpired:
        logger.error(f"✗ CellBender timed out for {sample_name}")
        return {'sample': sample_name, 'status': 'timeout', 'error': 'Timeout after 2 hours'}
        
    except subprocess.CalledProcessError as e:
        logger.error(f"✗ CellBender failed for {sample_name}: {e}")
        logger.error(f"STDERR: {e.stderr}")
        
        # Try without CUDA
        if '--cuda' in cmd:
            logger.info(f"Retrying {sample_name} without CUDA...")
            cmd_no_cuda = [arg for arg in cmd if arg != '--cuda']
            try:
                result = subprocess.run(cmd_no_cuda, check=True, capture_output=True, text=True, timeout=83200)
                duration = time.time() - start_time
                logger.info(f"✓ CellBender completed for {sample_name} without CUDA in {duration:.1f}s")
                return {
                    'sample': sample_name,
                    'status': 'success_no_cuda',
                    'duration': duration,
                    'output_dir': sample_output_dir,
                    'parameters': final_params
                }
            except Exception as e2:
                logger.error(f"✗ CellBender failed again for {sample_name}: {e2}")
                return {'sample': sample_name, 'status': 'failed', 'error': str(e2)}
        
        return {'sample': sample_name, 'status': 'failed', 'error': str(e)}

def main():
    parser = argparse.ArgumentParser(description='Run CellBender on multiple Cell Ranger ARC samples')
    parser.add_argument('--csv', '-c', required=True, help='CSV file with sample information')
    parser.add_argument('--output', '-o', default='cellbender_batch_output', help='Output base directory')
    parser.add_argument('--parallel', '-p', type=int, default=1, help='Number of parallel processes')
    parser.add_argument('--epochs', type=int, default=150, help='Number of epochs')
    parser.add_argument('--no-cuda', action='store_true', help='Disable CUDA')
    parser.add_argument('--no-auto-estimate', action='store_true', help='Disable parameter auto-estimation')
    parser.add_argument('--expected-cells', type=int, help='Fixed expected cells (overrides auto-estimation)')
    parser.add_argument('--total-droplets', type=int, help='Fixed total droplets (overrides auto-estimation)')
    parser.add_argument('--dry-run', action='store_true', help='Show what would be done without running')
    
    args = parser.parse_args()
    
    # Read sample information
    logger.info(f"Reading sample information from {args.csv}")
    try:
        samples_df = pd.read_csv(args.csv)
        logger.info(f"Found {len(samples_df)} samples")
    except Exception as e:
        logger.error(f"Error reading CSV file: {e}")
        sys.exit(1)
    
    # Validate required columns
    required_cols = ['name', 'dir']
    missing_cols = [col for col in required_cols if col not in samples_df.columns]
    if missing_cols:
        logger.error(f"Missing required columns: {missing_cols}")
        sys.exit(1)
    
    # Setup CellBender parameters
    cellbender_params = {
        'epochs': args.epochs,
        'cuda': not args.no_cuda,
        'auto_estimate': not args.no_auto_estimate,
        'z_dim': 100,
        'z_layers': 500,
        'empty_drop_training_fraction': 0.2,
        'ignore_features': 100,
        'low_count_threshold': 15,
        'learning_rate': 1e-4
    }
    
    if args.expected_cells:
        cellbender_params['expected_cells'] = args.expected_cells
    if args.total_droplets:
        cellbender_params['total_droplets_included'] = args.total_droplets
    
    # Create output directory
    os.makedirs(args.output, exist_ok=True)
    
    # Convert DataFrame to list of dicts
    samples = samples_df.to_dict('records')
    
    if args.dry_run:
        logger.info("DRY RUN - showing what would be processed:")
        for sample in samples:
            input_file, file_type = check_input_files(sample['dir'])
            logger.info(f"Sample: {sample['name']}, Input: {input_file}, Type: {file_type}")
        return
    
    # Process samples
    logger.info(f"Starting CellBender processing with {args.parallel} parallel processes")
    results = []
    
    if args.parallel == 1:
        # Sequential processing
        for sample in samples:
            result = run_cellbender_sample(sample, args.output, cellbender_params)
            results.append(result)
    else:
        # Parallel processing
        with ProcessPoolExecutor(max_workers=args.parallel) as executor:
            future_to_sample = {
                executor.submit(run_cellbender_sample, sample, args.output, cellbender_params): sample
                for sample in samples
            }
            
            for future in as_completed(future_to_sample):
                result = future.result()
                results.append(result)
    
    # Save results summary
    results_df = pd.DataFrame(results)
    results_file = os.path.join(args.output, 'cellbender_results_summary.csv')
    results_df.to_csv(results_file, index=False)
    
    # Print summary
    logger.info("=== PROCESSING SUMMARY ===")
    status_counts = results_df['status'].value_counts()
    for status, count in status_counts.items():
        logger.info(f"{status}: {count} samples")
    
    successful = results_df[results_df['status'].isin(['success', 'success_no_cuda'])]
    if len(successful) > 0:
        avg_duration = successful['duration'].mean()
        logger.info(f"Average processing time: {avg_duration:.1f} seconds")
    
    logger.info(f"Results summary saved to: {results_file}")
    logger.info("Processing complete!")

if __name__ == "__main__":
    main()
