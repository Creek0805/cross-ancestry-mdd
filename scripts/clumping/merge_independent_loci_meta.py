import pandas as pd
import logging
from pathlib import Path
from datetime import datetime
import subprocess
import tempfile
from multiprocessing import Pool, Manager
from functools import partial


def setup_logging(output_dir):
    """
    Configure dual-channel logging: console (INFO) and file (DEBUG with timestamps).
    """
    log_file = output_dir / f"merge_loci_{datetime.now().strftime('%Y%m%d_%H%M%S')}.log"
    
    logger = logging.getLogger()
    logger.setLevel(logging.DEBUG)
    
    if logger.hasHandlers():
        logger.handlers.clear()
    
    console_handler = logging.StreamHandler()
    console_handler.setLevel(logging.INFO)
    console_formatter = logging.Formatter('[%(levelname)s] %(message)s')
    console_handler.setFormatter(console_formatter)
    
    file_handler = logging.FileHandler(log_file, mode='w', encoding='utf-8')
    file_handler.setLevel(logging.DEBUG)
    file_formatter = logging.Formatter('[%(asctime)s] - %(levelname)s - %(message)s', 
                                       datefmt='%Y-%m-%d %H:%M:%S')
    file_handler.setFormatter(file_formatter)
    
    logger.addHandler(console_handler)
    logger.addHandler(file_handler)
    
    return logger


def parse_plink_clumped(clumped_file):
    """
    Parse PLINK .clumped file to extract lead SNPs.
    
    Args:
        clumped_file: Path to .clumped file
        
    Returns:
        DataFrame with columns: SNP, CHR, BP, P
    """
    if not clumped_file.exists():
        return pd.DataFrame(columns=['SNP', 'CHR', 'BP', 'P'])
    
    with open(clumped_file, 'r') as f:
        lines = f.readlines()
    
    lead_snps = []
    for line in lines:
        line = line.strip()
        if not line or line.startswith('CHR'):
            continue
        
        parts = line.split()
        if len(parts) < 4:
            continue
        
        chr_val = parts[0]
        snp = parts[2]
        bp = int(parts[3])
        p_val = float(parts[4])
        
        lead_snps.append({
            'SNP': snp,
            'CHR': chr_val,
            'BP': bp,
            'P': p_val
        })
    
    return pd.DataFrame(lead_snps)


def load_meta_results(meta_file, analysis_type):
    """
    Load META analysis results to extract effect size, p-values, and other statistics.
    
    Args:
        meta_file: Path to META result file
        analysis_type: 'METAL' or 'MRMEGA'
        
    Returns:
        DataFrame with SNP, P_value, BETA columns (and heterogeneity columns for MRMEGA)
    """
    if analysis_type == 'METAL':
        df = pd.read_csv(meta_file, sep='\t')
        df = df.dropna(subset=['MarkerName'])
        df['SNP'] = df['MarkerName']
        df['P_value'] = df['P-value']
        df['BETA'] = df['Effect']
        return df[['SNP', 'P_value', 'BETA']]
    
    elif analysis_type == 'MRMEGA':
        df = pd.read_csv(meta_file, sep='\t')
        df = df.dropna(subset=['MarkerName', 'Chromosome', 'Position'])
        df['SNP'] = df['MarkerName']
        df['P_value'] = df['P-value_association']
        df['BETA'] = df['beta_0']
        df['P_ancestry_het'] = df['P-value_ancestry_het']
        df['P_residual_het'] = df['P-value_residual_het']
        return df[['SNP', 'P_value', 'BETA', 'P_ancestry_het', 'P_residual_het']]
    
    return pd.DataFrame()


def build_meta_index(meta_data_dict):
    """
    Build hash index for fast SNP lookup in meta results.
    
    Args:
        meta_data_dict: Dict of analysis_name: meta_results_DataFrame
        
    Returns:
        Dict of analysis_name: dict(SNP: row_dict)
    """
    meta_index = {}
    
    for analysis_name, meta_df in meta_data_dict.items():
        meta_index[analysis_name] = meta_df.set_index('SNP').to_dict('index')
    
    return meta_index


def initialize_windows(lead_snps_df, window_size=250000):
    """
    Initialize genomic windows for each lead SNP.
    
    Args:
        lead_snps_df: DataFrame with CHR, BP columns
        window_size: Window size in bp (default 250kb on each side)
        
    Returns:
        DataFrame with added Window_Start and Window_End columns
    """
    df = lead_snps_df.copy()
    df['Window_Start'] = df['BP'] - window_size
    df['Window_End'] = df['BP'] + window_size
    df['Window_Start'] = df['Window_Start'].clip(lower=0)
    return df


def greedy_merge_loci(lead_snps_df, logger):
    """
    Perform greedy overlapping merge to define independent genomic loci.
    
    Merging strategy:
    1. Sort SNPs by chromosome and position
    2. For each chromosome, iterate through SNPs
    3. If current SNP window overlaps with current locus, merge them
    4. Update locus boundaries to cover all merged SNPs
    5. If no overlap, start a new locus
    
    Args:
        lead_snps_df: DataFrame with CHR, BP, Window_Start, Window_End columns
        logger: Logger instance
        
    Returns:
        DataFrame with added Locus_ID, Locus_Start, Locus_End columns
    """
    df_sorted = lead_snps_df.sort_values(['CHR', 'BP']).reset_index(drop=True)
    
    locus_id = 1
    locus_ids = []
    locus_starts = []
    locus_ends = []
    
    current_locus_start = None
    current_locus_end = None
    current_chr = None
    
    for i in range(len(df_sorted)):
        snp_chr = df_sorted.loc[i, 'CHR']
        snp_start = df_sorted.loc[i, 'Window_Start']
        snp_end = df_sorted.loc[i, 'Window_End']
        
        if i == 0:
            current_chr = snp_chr
            current_locus_start = snp_start
            current_locus_end = snp_end
            locus_ids.append(f'LN{locus_id:03d}')
            locus_starts.append(current_locus_start)
            locus_ends.append(current_locus_end)
            continue
        
        if snp_chr != current_chr:
            locus_id += 1
            current_chr = snp_chr
            current_locus_start = snp_start
            current_locus_end = snp_end
            locus_ids.append(f'LN{locus_id:03d}')
            locus_starts.append(current_locus_start)
            locus_ends.append(current_locus_end)
        else:
            if snp_start <= current_locus_end:
                current_locus_end = max(current_locus_end, snp_end)
                locus_ids.append(f'LN{locus_id:03d}')
                locus_starts.append(current_locus_start)
                locus_ends.append(current_locus_end)
            else:
                locus_id += 1
                current_locus_start = snp_start
                current_locus_end = snp_end
                locus_ids.append(f'LN{locus_id:03d}')
                locus_starts.append(current_locus_start)
                locus_ends.append(current_locus_end)
    
    df_sorted['Locus_ID'] = locus_ids
    df_sorted['Locus_Start'] = locus_starts
    df_sorted['Locus_End'] = locus_ends
    
    return df_sorted


def select_index_snp(locus_snps_df, meta_index):
    """
    Select the index SNP for a locus using pre-built index.
    
    Selection priority:
    1. If CROSS analysis SNPs present, select the one with smallest CROSS P-value from META results
    2. Otherwise, select the SNP with smallest P-value from META results across all analyses
    
    Args:
        locus_snps_df: DataFrame containing all SNPs in a locus
        meta_index: Dict of analysis_name: dict(SNP: stats_dict)
        
    Returns:
        Series representing the index SNP
    """
    cross_snps = locus_snps_df[locus_snps_df['Analysis'] == 'CROSS']
    
    if len(cross_snps) > 0:
        if 'CROSS' in meta_index:
            min_p = float('inf')
            best_snp = None
            
            for _, snp_row in cross_snps.iterrows():
                snp_name = snp_row['SNP']
                if snp_name in meta_index['CROSS']:
                    p_val = meta_index['CROSS'][snp_name]['P_value']
                    if p_val < min_p:
                        min_p = p_val
                        best_snp = snp_row
            
            if best_snp is not None:
                return best_snp
        
        index_snp = cross_snps.loc[cross_snps['P'].idxmin()]
    else:
        min_p_value = float('inf')
        best_snp = None
        
        for _, snp_row in locus_snps_df.iterrows():
            analysis = snp_row['Analysis']
            snp_name = snp_row['SNP']
            
            if analysis in meta_index and snp_name in meta_index[analysis]:
                p_val = meta_index[analysis][snp_name]['P_value']
                if p_val < min_p_value:
                    min_p_value = p_val
                    best_snp = snp_row
        
        if best_snp is not None:
            index_snp = best_snp
        else:
            index_snp = locus_snps_df.loc[locus_snps_df['P'].idxmin()]
    
    return index_snp


def get_lead_snps_by_analysis(locus_snps_df, analysis_name, meta_index_analysis):
    """
    Extract lead SNPs and their P-values for a specific analysis within a locus using index.
    
    Args:
        locus_snps_df: DataFrame containing all SNPs in a locus
        analysis_name: Name of the analysis (EUR, CROSS, MRMEGA)
        meta_index_analysis: Dict of SNP: stats_dict for this analysis
        
    Returns:
        Tuple of (SNP_string, P_string) where multiple values are separated by semicolons
    """
    analysis_snps = locus_snps_df[locus_snps_df['Analysis'] == analysis_name]
    
    if len(analysis_snps) == 0:
        return 'NA', 'NA'
    
    snp_p_pairs = []
    
    for _, snp_row in analysis_snps.iterrows():
        snp_name = snp_row['SNP']
        
        if snp_name in meta_index_analysis:
            p_value = meta_index_analysis[snp_name]['P_value']
            snp_p_pairs.append((snp_name, p_value))
        else:
            snp_p_pairs.append((snp_name, snp_row['P']))
    
    snp_p_pairs_sorted = sorted(snp_p_pairs, key=lambda x: x[1])
    
    snp_list = [pair[0] for pair in snp_p_pairs_sorted]
    p_list = [pair[1] for pair in snp_p_pairs_sorted]