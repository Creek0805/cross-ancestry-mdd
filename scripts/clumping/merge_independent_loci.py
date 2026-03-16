#!/usr/bin/env python3
"""
Merge independent loci from EAS and EUR clumped results.

Strategy:
1. Merge two clumped files
2. Sort by P-value (ascending)
3. Greedy deduplication: go through SNPs from top to bottom
   - Define each as an independent Lead SNP
   - Remove other SNPs on the same chromosome within 1 Mb
4. Define 1 Mb windows for remaining SNPs (START = BP - 1000000, END = BP + 1000000)
"""

import pandas as pd
import argparse
import sys


def read_clumped_file(filename):
    """Read a PLINK clumped file."""
    # Read the file, handling whitespace-separated columns
    df = pd.read_csv(filename, delim_whitespace=True)
    return df


def merge_and_sort(eas_file, eur_file):
    """Merge EAS and EUR files and sort by P-value."""
    # Read both files
    eas_df = read_clumped_file(eas_file)
    eur_df = read_clumped_file(eur_file)
    
    # Add source column to track origin
    eas_df['SOURCE'] = 'EAS'
    eur_df['SOURCE'] = 'EUR'
    
    # Merge
    merged_df = pd.concat([eas_df, eur_df], ignore_index=True)
    
    # Sort by P-value (ascending)
    merged_df = merged_df.sort_values('P', ascending=True).reset_index(drop=True)
    
    return merged_df


def greedy_deduplication(df, distance_threshold=1000000):
    """
    Apply greedy algorithm to identify independent lead SNPs.
    
    Parameters:
    -----------
    df : pandas.DataFrame
        Merged and sorted dataframe
    distance_threshold : int
        Distance threshold in base pairs (default: 1 Mb = 1000000)
    
    Returns:
    --------
    pandas.DataFrame
        DataFrame with independent lead SNPs
    """
    independent_snps = []
    remaining_indices = set(df.index)
    
    for idx in df.index:
        # Skip if already removed
        if idx not in remaining_indices:
            continue
        
        # This SNP is an independent lead SNP
        current_snp = df.loc[idx]
        independent_snps.append(idx)
        
        # Remove this SNP from remaining
        remaining_indices.discard(idx)
        
        # Find and remove SNPs on same chromosome within 1 Mb
        current_chr = current_snp['CHR']
        current_bp = current_snp['BP']
        
        # Get indices to remove
        indices_to_remove = []
        for other_idx in remaining_indices:
            other_snp = df.loc[other_idx]
            
            # Check if same chromosome
            if other_snp['CHR'] == current_chr:
                # Check if within 1 Mb distance
                distance = abs(other_snp['BP'] - current_bp)
                if distance < distance_threshold:
                    indices_to_remove.append(other_idx)
        
        # Remove nearby SNPs
        for remove_idx in indices_to_remove:
            remaining_indices.discard(remove_idx)
    
    # Return dataframe with only independent SNPs
    result_df = df.loc[independent_snps].copy()
    
    return result_df


def define_windows(df, window_size=1000000):
    """
    Define genomic windows for each independent SNP.
    
    Parameters:
    -----------
    df : pandas.DataFrame
        DataFrame with independent SNPs
    window_size : int
        Window size in base pairs (default: 1 Mb = 1000000)
    
    Returns:
    --------
    pandas.DataFrame
        DataFrame with START and END columns added
    """
    df = df.copy()
    
    # Define windows
    df['START'] = df['BP'] - window_size
    df['END'] = df['BP'] + window_size
    
    # Ensure START is not negative
    df['START'] = df['START'].clip(lower=0)
    
    return df


def main():
    parser = argparse.ArgumentParser(
        description='Merge independent loci from EAS and EUR clumped results'
    )
    parser.add_argument(
        '--eas',
        required=True,
        help='Path to EAS clumped file'
    )
    parser.add_argument(
        '--eur',
        required=True,
        help='Path to EUR clumped file'
    )
    parser.add_argument(
        '--output',
        required=True,
        help='Path to output file'
    )
    parser.add_argument(
        '--distance',
        type=int,
        default=1000000,
        help='Distance threshold in bp (default: 1000000 = 1 Mb)'
    )
    parser.add_argument(
        '--window',
        type=int,
        default=1000000,
        help='Window size in bp (default: 1000000 = 1 Mb)'
    )
    
    args = parser.parse_args()
    
    print(f"Reading EAS file: {args.eas}")
    print(f"Reading EUR file: {args.eur}")
    
    # Merge and sort
    merged_df = merge_and_sort(args.eas, args.eur)
    print(f"Total SNPs after merging: {len(merged_df)}")
    
    # Apply greedy deduplication
    print(f"Applying greedy deduplication (distance threshold: {args.distance} bp)...")
    independent_df = greedy_deduplication(merged_df, distance_threshold=args.distance)
    print(f"Independent lead SNPs identified: {len(independent_df)}")
    
    # Define windows
    print(f"Defining genomic windows (window size: {args.window} bp)...")
    result_df = define_windows(independent_df, window_size=args.window)
    
    # Save results
    print(f"Saving results to: {args.output}")
    result_df.to_csv(args.output, sep='\t', index=False)
    
    # Print summary statistics
    print("\n=== Summary ===")
    print(f"Total independent loci: {len(result_df)}")
    print(f"From EAS: {len(result_df[result_df['SOURCE'] == 'EAS'])}")
    print(f"From EUR: {len(result_df[result_df['SOURCE'] == 'EUR'])}")
    print(f"\nChromosome distribution:")
    print(result_df['CHR'].value_counts().sort_index())
    
    print("\nDone!")


if __name__ == '__main__':
    main()
