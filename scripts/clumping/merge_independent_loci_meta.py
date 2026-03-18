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
    
    snp_string = ';'.join(snp_list)
    p_string = ';'.join([f'{p:.3e}' for p in p_list])
    
    return snp_string, p_string


def batch_calculate_ld(index_snps, ref_panel_prefix, plink_bin, r2_threshold=0.9, window_kb=500, logger=None):
    """
    Batch calculate LD for multiple index SNPs using PLINK.
    
    Args:
        index_snps: List of index SNP rsIDs
        ref_panel_prefix: Path prefix to reference panel
        plink_bin: Path to PLINK executable
        r2_threshold: Minimum r2 threshold
        window_kb: LD calculation window in kb
        logger: Logger instance
        
    Returns:
        DataFrame with columns: SNP_A, SNP_B, R2 (or None if failed)
    """
    if len(index_snps) == 0:
        return None
    
    with tempfile.TemporaryDirectory() as tmpdir:
        tmpdir_path = Path(tmpdir)
        
        snp_list_file = tmpdir_path / 'index_snps.txt'
        with open(snp_list_file, 'w') as f:
            for snp in index_snps:
                f.write(f'{snp}\n')
        
        output_prefix = tmpdir_path / 'ld_batch'
        
        cmd = [
            plink_bin,
            '--bfile', str(ref_panel_prefix),
            '--r2',
            '--ld-snp-list', str(snp_list_file),
            '--ld-window-kb', str(window_kb),
            '--ld-window', '99999',
            '--ld-window-r2', str(r2_threshold),
            '--out', str(output_prefix)
        ]
        
        try:
            if logger:
                logger.info(f"Running batch LD calculation for {len(index_snps)} index SNPs")
            
            result = subprocess.run(cmd, capture_output=True, text=True, timeout=1800)
            
            if result.returncode != 0:
                if logger:
                    logger.warning(f"Batch PLINK LD calculation failed: {result.stderr}")
                return None
            
            ld_file = output_prefix.with_suffix('.ld')
            
            if not ld_file.exists():
                if logger:
                    logger.warning("No LD file generated from batch calculation")
                return None
            
            ld_df = pd.read_csv(ld_file, sep=r'\s+')
            
            if logger:
                logger.info(f"Successfully calculated LD, found {len(ld_df)} pairs above r2 threshold")
            
            return ld_df
            
        except subprocess.TimeoutExpired:
            if logger:
                logger.warning("Batch PLINK LD calculation timeout")
            return None
        except Exception as e:
            if logger:
                logger.warning(f"Error in batch LD calculation: {str(e)}")
            return None


def build_ld_index(ld_df):
    """
    Build hash index for LD results to accelerate proxy search.
    
    Args:
        ld_df: DataFrame with SNP_A, SNP_B, R2 columns
        
    Returns:
        Dict of SNP_A: list of (SNP_B, R2) tuples
    """
    if ld_df is None or len(ld_df) == 0:
        return {}
    
    ld_index = {}
    
    for _, row in ld_df.iterrows():
        snp_a = row['SNP_A']
        snp_b = row['SNP_B']
        r2 = row['R2']
        
        if snp_a not in ld_index:
            ld_index[snp_a] = []
        
        ld_index[snp_a].append((snp_b, r2))
    
    return ld_index


def find_proxy_from_ld_index(index_snp_name, ld_index, meta_index_mrmega):
    """
    Find proxy SNP from pre-built LD index for MRMEGA.
    
    Args:
        index_snp_name: rsID of index SNP
        ld_index: Dict of SNP_A: list of (SNP_B, R2) tuples
        meta_index_mrmega: Dict of SNP: stats_dict for MRMEGA
        
    Returns:
        Dict with proxy_snp, proxy_r2, proxy_p, proxy_beta, proxy_p_ancestry_het, proxy_p_residual_het (or None)
    """
    if index_snp_name not in ld_index:
        return None
    
    ld_pairs = ld_index[index_snp_name]
    
    ld_pairs_filtered = [(snp_b, r2) for snp_b, r2 in ld_pairs if snp_b != index_snp_name]
    
    if len(ld_pairs_filtered) == 0:
        return None
    
    min_p_value = float('inf')
    best_proxy = None
    
    for snp_b, r2 in ld_pairs_filtered:
        if snp_b in meta_index_mrmega:
            snp_stats = meta_index_mrmega[snp_b]
            p_value = snp_stats['P_value']
            
            if p_value < min_p_value:
                min_p_value = p_value
                best_proxy = {
                    'proxy_snp': snp_b,
                    'proxy_r2': r2,
                    'proxy_p': p_value,
                    'proxy_beta': snp_stats['BETA'],
                    'proxy_p_ancestry_het': snp_stats['P_ancestry_het'],
                    'proxy_p_residual_het': snp_stats['P_residual_het']
                }
    
    return best_proxy


def process_single_locus(args):
    """
    Process a single locus to extract all statistics.
    Worker function for parallel processing.
    
    Args:
        args: Tuple of (locus_id, locus_snps_df, meta_index, ld_index)
        
    Returns:
        Dict containing locus information
    """
    locus_id, locus_snps_df, meta_index, ld_index = args
    
    chr_val = locus_snps_df['CHR'].iloc[0]
    locus_start = locus_snps_df['Locus_Start'].iloc[0]
    locus_end = locus_snps_df['Locus_End'].iloc[0]
    
    contributing_analyses = locus_snps_df['Analysis'].unique().tolist()
    contributing_analyses_str = ','.join(sorted(contributing_analyses))
    
    index_snp = select_index_snp(locus_snps_df, meta_index)
    index_snp_name = index_snp['SNP']
    index_snp_bp = index_snp['BP']
    index_snp_source = index_snp['Analysis']
    
    locus_info = {
        'Locus_ID': locus_id,
        'CHR': chr_val,
        'Start_BP': int(locus_start),
        'End_BP': int(locus_end),
        'Index_SNP': index_snp_name,
        'Index_BP': int(index_snp_bp),
        'N_LeadSNPs': len(locus_snps_df),
        'Contributing_Analyses': contributing_analyses_str
    }
    
    for analysis_name in ['EUR', 'CROSS', 'MRMEGA']:
        if analysis_name in meta_index:
            lead_snps_str, lead_p_str = get_lead_snps_by_analysis(
                locus_snps_df, analysis_name, meta_index[analysis_name]
            )
        else:
            lead_snps_str, lead_p_str = 'NA', 'NA'
        
        locus_info[f'{analysis_name}_LeadSNPs'] = lead_snps_str
        locus_info[f'{analysis_name}_LeadSNPs_P'] = lead_p_str
        
        if analysis_name in ['EUR', 'CROSS']:
            if analysis_name in meta_index and index_snp_name in meta_index[analysis_name]:
                snp_stats = meta_index[analysis_name][index_snp_name]
                locus_info[f'{analysis_name}_P'] = snp_stats['P_value']
                locus_info[f'{analysis_name}_BETA'] = snp_stats['BETA']
            else:
                locus_info[f'{analysis_name}_P'] = 'NA'
                locus_info[f'{analysis_name}_BETA'] = 'NA'
        
        elif analysis_name == 'MRMEGA':
            if 'MRMEGA' in meta_index:
                if index_snp_name in meta_index['MRMEGA']:
                    snp_stats = meta_index['MRMEGA'][index_snp_name]
                    locus_info['MRMEGA_P'] = snp_stats['P_value']
                    locus_info['MRMEGA_BETA'] = snp_stats['BETA']
                    locus_info['MRMEGA_P_ancestry_het'] = snp_stats['P_ancestry_het']
                    locus_info['MRMEGA_P_residual_het'] = snp_stats['P_residual_het']
                    locus_info['MRMEGA_Proxy_SNP'] = 'NA'
                    locus_info['MRMEGA_Proxy_R2'] = 'NA'
                    locus_info['MRMEGA_Proxy_P'] = 'NA'
                else:
                    locus_info['MRMEGA_P'] = 'NA'
                    locus_info['MRMEGA_BETA'] = 'NA'
                    locus_info['MRMEGA_P_ancestry_het'] = 'NA'
                    locus_info['MRMEGA_P_residual_het'] = 'NA'
                    
                    proxy_result = find_proxy_from_ld_index(
                        index_snp_name=index_snp_name,
                        ld_index=ld_index,
                        meta_index_mrmega=meta_index['MRMEGA']
                    )
                    
                    if proxy_result:
                        locus_info['MRMEGA_Proxy_SNP'] = proxy_result['proxy_snp']
                        locus_info['MRMEGA_Proxy_R2'] = proxy_result['proxy_r2']
                        locus_info['MRMEGA_Proxy_P'] = proxy_result['proxy_p']
                    else:
                        locus_info['MRMEGA_Proxy_SNP'] = 'NA'
                        locus_info['MRMEGA_Proxy_R2'] = 'NA'
                        locus_info['MRMEGA_Proxy_P'] = 'NA'
            else:
                locus_info['MRMEGA_P'] = 'NA'
                locus_info['MRMEGA_BETA'] = 'NA'
                locus_info['MRMEGA_P_ancestry_het'] = 'NA'
                locus_info['MRMEGA_P_residual_het'] = 'NA'
                locus_info['MRMEGA_Proxy_SNP'] = 'NA'
                locus_info['MRMEGA_Proxy_R2'] = 'NA'
                locus_info['MRMEGA_Proxy_P'] = 'NA'
    
    return locus_info


def integrate_loci(clumped_files, meta_files, output_file, ref_panel_prefix, plink_bin, logger, n_cores=56):
    """
    Integrate lead SNPs from multiple analyses into independent loci using greedy merge.
    Parallel processing version.
    
    Args:
        clumped_files: Dict of analysis_name: clumped_file_path
        meta_files: Dict of analysis_name: meta_result_file_path
        output_file: Path to output file
        ref_panel_prefix: Path prefix to 1000G reference panel
        plink_bin: Path to PLINK executable
        logger: Logger instance
        n_cores: Number of CPU cores to use
    """
    logger.info("Step 1: Loading lead SNPs from clumping results")
    
    all_lead_snps = []
    
    for analysis_name, clumped_file in clumped_files.items():
        logger.info(f"Loading {analysis_name} clumped results from {clumped_file}")
        lead_df = parse_plink_clumped(clumped_file)
        
        if len(lead_df) == 0:
            logger.warning(f"No lead SNPs found in {analysis_name}")
            continue
        
        lead_df['Analysis'] = analysis_name
        all_lead_snps.append(lead_df)
        logger.info(f"Found {len(lead_df)} lead SNPs in {analysis_name}")
    
    if len(all_lead_snps) == 0:
        logger.error("No lead SNPs found in any analysis")
        return
    
    combined_leads = pd.concat(all_lead_snps, ignore_index=True)
    logger.info(f"Total {len(combined_leads)} lead SNPs across all analyses")
    
    logger.info("Step 2: Initializing genomic windows (±250kb) for each lead SNP")
    combined_leads['CHR'] = combined_leads['CHR'].astype(str)
    combined_leads['BP'] = combined_leads['BP'].astype(int)
    
    combined_leads = initialize_windows(combined_leads, window_size=250000)
    logger.info(f"Initialized windows for {len(combined_leads)} SNPs")
    
    logger.info("Step 3: Performing greedy overlapping merge to define independent loci")
    merged_loci = greedy_merge_loci(combined_leads, logger)
    n_loci = merged_loci['Locus_ID'].nunique()
    logger.info(f"Merged into {n_loci} independent loci")
    
    logger.info("Step 4: Loading META analysis results and building hash indices")
    meta_data = {}
    for analysis_name, meta_file in meta_files.items():
        logger.info(f"Loading {analysis_name} META results from {meta_file}")
        if analysis_name in ['EUR', 'CROSS']:
            meta_data[analysis_name] = load_meta_results(meta_file, 'METAL')
        elif analysis_name == 'MRMEGA':
            meta_data[analysis_name] = load_meta_results(meta_file, 'MRMEGA')
        logger.info(f"Loaded {len(meta_data[analysis_name])} variants from {analysis_name}")
    
    logger.info("Building hash indices for fast SNP lookup")
    meta_index = build_meta_index(meta_data)
    logger.info("Hash indices built successfully")
    
    logger.info("Step 5: Identifying all unique index SNPs across loci")
    
    all_index_snps = set()
    for locus_id in sorted(merged_loci['Locus_ID'].unique()):
        locus_snps = merged_loci[merged_loci['Locus_ID'] == locus_id]
        index_snp = select_index_snp(locus_snps, meta_index)
        all_index_snps.add(index_snp['SNP'])
    
    logger.info(f"Total {len(all_index_snps)} unique index SNPs identified")
    
    logger.info("Step 6: Checking which index SNPs are missing in MRMEGA")
    
    missing_mrmega_snps = set()
    if 'MRMEGA' in meta_index:
        mrmega_snp_set = set(meta_index['MRMEGA'].keys())
        missing_mrmega_snps = all_index_snps - mrmega_snp_set
        
        logger.info(f"Found {len(missing_mrmega_snps)} index SNPs missing in MRMEGA")
        logger.info(f"MRMEGA has {len(all_index_snps) - len(missing_mrmega_snps)} index SNPs present")
    else:
        logger.warning("MRMEGA data not available, skipping LD calculation")
    
    logger.info("Step 7: Batch calculating LD for all missing MRMEGA index SNPs")
    
    ld_results = None
    ld_index = {}
    
    if len(missing_mrmega_snps) > 0:
        logger.info(f"Missing MRMEGA index SNPs: {sorted(missing_mrmega_snps)}")
        ld_results = batch_calculate_ld(
            index_snps=list(missing_mrmega_snps),
            ref_panel_prefix=ref_panel_prefix,
            plink_bin=plink_bin,
            r2_threshold=0.9,
            window_kb=500,
            logger=logger
        )
        
        if ld_results is not None:
            logger.info(f"LD calculation successful, found {len(ld_results)} LD pairs")
            logger.info("Building LD hash index for fast proxy lookup")
            ld_index = build_ld_index(ld_results)
            logger.info(f"LD index built for {len(ld_index)} index SNPs")
        else:
            logger.warning("LD calculation failed or returned no results")
    else:
        logger.info("No missing MRMEGA index SNPs, skipping LD calculation")
    
    logger.info(f"Step 8: Parallel processing {n_loci} loci using {n_cores} CPU cores")
    
    locus_args = []
    for locus_id in sorted(merged_loci['Locus_ID'].unique()):
        locus_snps = merged_loci[merged_loci['Locus_ID'] == locus_id]
        locus_args.append((locus_id, locus_snps, meta_index, ld_index))
    
    with Pool(processes=n_cores) as pool:
        locus_summary = pool.map(process_single_locus, locus_args)
    
    logger.info(f"Parallel processing completed, processed {len(locus_summary)} loci")
    
    summary_df = pd.DataFrame(locus_summary)
    
    column_order = [
        'Locus_ID', 'CHR', 'Start_BP', 'End_BP', 'Index_SNP', 'Index_BP', 
        'N_LeadSNPs', 'Contributing_Analyses',
        'EUR_LeadSNPs', 'EUR_LeadSNPs_P', 'EUR_P', 'EUR_BETA',
        'CROSS_LeadSNPs', 'CROSS_LeadSNPs_P', 'CROSS_P', 'CROSS_BETA',
        'MRMEGA_LeadSNPs', 'MRMEGA_LeadSNPs_P', 'MRMEGA_P', 'MRMEGA_BETA', 
        'MRMEGA_P_ancestry_het', 'MRMEGA_P_residual_het',
        'MRMEGA_Proxy_SNP', 'MRMEGA_Proxy_R2', 'MRMEGA_Proxy_P'
    ]
    summary_df = summary_df[column_order]
    
    logger.info(f"Writing locus summary to {output_file}")
    summary_df.to_csv(output_file, sep='\t', index=False)
    logger.info(f"Successfully wrote {len(summary_df)} loci to output file")
    
    logger.info("Computing final statistics")
    
    eur_found = (summary_df['EUR_P'] != 'NA').sum()
    eur_missing = (summary_df['EUR_P'] == 'NA').sum()
    cross_found = (summary_df['CROSS_P'] != 'NA').sum()
    cross_missing = (summary_df['CROSS_P'] == 'NA').sum()
    mrmega_found = (summary_df['MRMEGA_P'] != 'NA').sum()
    mrmega_missing = (summary_df['MRMEGA_P'] == 'NA').sum()
    proxy_used = (summary_df['MRMEGA_Proxy_SNP'] != 'NA').sum()
    proxy_failed = mrmega_missing - proxy_used
    
    logger.info("Statistics look-up diagnostics:")
    logger.info(f"  EUR: {eur_found} direct, {eur_missing} missing")
    logger.info(f"  CROSS: {cross_found} direct, {cross_missing} missing")
    logger.info(f"  MRMEGA: {mrmega_found} direct, {mrmega_missing} missing (Index SNP not in MRMEGA)")
    logger.info(f"  MRMEGA proxy: {proxy_used} successfully found, {proxy_failed} failed")
    
    logger.info("Locus integration completed")
    logger.info(f"Summary: {len(combined_leads)} lead SNPs merged into {n_loci} independent loci")


def main():
    """
    Main function to integrate independent loci from META analyses using greedy merge strategy.
    Optimized for high-performance servers with parallel processing.
    """
    result_dir = Path('result')
    clumping_dir = result_dir / 'clumping'
    output_dir = result_dir / 'clumping'
    output_dir.mkdir(parents=True, exist_ok=True)
    
    logger = setup_logging(output_dir)
    
    logger.info("Starting independent loci integration pipeline with parallel processing")
    logger.info("Hardware: 64-Core 128GB RAM server")
    
    clumped_files = {
        'EUR': clumping_dir / 'EUR_MDD_clumped.clumped',
        'CROSS': clumping_dir / 'CROSS_ANCESTRY_MDD_clumped.clumped',
        'MRMEGA': clumping_dir / 'mrmega_clumped.clumped'
    }
    
    meta_files = {
        'EUR': result_dir / 'metal' / 'EUR_MDD_meta_1.tbl',
        'CROSS': result_dir / 'metal' / 'CROSS_ANCESTRY_MDD_meta_1.tbl',
        'MRMEGA': result_dir / 'mrmega' / 'mrmega_cleaned.result'
    }
    
    output_file = output_dir / 'independent_loci_summary.tsv'
    
    ref_panel_prefix = Path('ref_data/1000G_Phase3/1000G_EUR_Phase3_deduped')
    plink_bin = 'plink'
    
    n_cores = 56
    
    integrate_loci(clumped_files, meta_files, output_file, ref_panel_prefix, plink_bin, logger, n_cores=n_cores)
    
    logger.info("Pipeline completed successfully")


if __name__ == '__main__':
    main()
