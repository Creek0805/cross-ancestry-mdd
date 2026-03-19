import pandas as pd
import logging
from pathlib import Path
from datetime import datetime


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


def parse_clumped_annotated(clumped_file, analysis_label, logger):
    """
    Parse annotated clumped file from run_trans_ancestry_clumping.py output.
    
    Args:
        clumped_file: Path to {label}_clumped_annotated.txt file
        analysis_label: Analysis label (e.g., 'METAL_CROSS', 'MRMEGA_CROSS')
        logger: Logger instance
        
    Returns:
        DataFrame with columns: rsid, SNP (BIM ID), CHR, BP, P, Analysis
    """
    if not clumped_file.exists():
        return pd.DataFrame(columns=['rsid', 'SNP', 'CHR', 'BP', 'P', 'Analysis'])
    
    df = pd.read_csv(clumped_file, sep='\t', dtype=str)
    
    if df.empty:
        return pd.DataFrame(columns=['rsid', 'SNP', 'CHR', 'BP', 'P', 'Analysis'])
    
    required_cols = ['rsid', 'SNP', 'CHR', 'BP', 'P']
    for col in required_cols:
        if col not in df.columns:
            raise ValueError(f"Required column '{col}' not found in {clumped_file}")
    
    n_raw = len(df)
    
    logger.debug(f"[{analysis_label}] Sample of first 5 rows before filtering:")
    logger.debug(f"\n{df[required_cols].head().to_string()}")
    
    logger.debug(f"[{analysis_label}] NaN counts per column:")
    for col in required_cols:
        n_na = df[col].isna().sum()
        logger.debug(f"  {col}: {n_na}/{n_raw} NaN values")
    
    df = df.dropna(subset=['rsid', 'CHR', 'BP'])
    
    n_dropped = n_raw - len(df)
    if n_dropped > 0:
        logger.warning(f"[{analysis_label}] Dropped {n_dropped} rows with missing rsid/CHR/BP")
    
    if df.empty:
        logger.warning(f"[{analysis_label}] No valid rows after filtering missing coordinates")
        return pd.DataFrame(columns=['rsid', 'SNP', 'CHR', 'BP', 'P', 'Analysis'])
    
    df['Analysis'] = analysis_label
    df['BP'] = df['BP'].astype(int)
    df['P'] = df['P'].astype(float)
    
    return df[['rsid', 'SNP', 'CHR', 'BP', 'P', 'Analysis']]


def parse_plink_clumped(clumped_file, analysis_label, meta_coord_dict, logger):
    """
    Parse original PLINK .clumped file (rsID format in SNP column).
    
    Args:
        clumped_file: Path to .clumped file
        analysis_label: Analysis label (e.g., 'METAL_EUR')
        meta_coord_dict: Dict mapping rsid to (chr, pos) from meta file
        logger: Logger instance
        
    Returns:
        DataFrame with columns: rsid, SNP (same as rsid), CHR, BP, P, Analysis
    """
    if not clumped_file.exists():
        return pd.DataFrame(columns=['rsid', 'SNP', 'CHR', 'BP', 'P', 'Analysis'])
    
    df = pd.read_csv(clumped_file, sep=r'\s+', dtype=str)
    
    if df.empty:
        return pd.DataFrame(columns=['rsid', 'SNP', 'CHR', 'BP', 'P', 'Analysis'])
    
    required_cols = ['CHR', 'SNP', 'BP', 'P']
    for col in required_cols:
        if col not in df.columns:
            raise ValueError(f"Required column '{col}' not found in {clumped_file}")
    
    df['rsid'] = df['SNP']
    df['Analysis'] = analysis_label
    df['BP'] = df['BP'].astype(int)
    df['P'] = df['P'].astype(float)
    
    chr_list = []
    bp_list = []
    n_unmatched = 0
    
    for rsid in df['rsid']:
        if rsid in meta_coord_dict:
            chr_val, pos_val = meta_coord_dict[rsid]
            chr_list.append(str(chr_val))
            bp_list.append(int(pos_val))
        else:
            chr_list.append(None)
            bp_list.append(None)
            n_unmatched += 1
    
    df['CHR'] = chr_list
    df['BP'] = bp_list
    
    n_before = len(df)
    df = df.dropna(subset=['CHR', 'BP'])
    n_after = len(df)
    
    if n_unmatched > 0:
        logger.warning(
            f"[{analysis_label}] {n_unmatched} SNPs could not be mapped to coordinates, "
            f"{n_before - n_after} rows dropped"
        )
    
    return df[['rsid', 'SNP', 'CHR', 'BP', 'P', 'Analysis']]


def load_meta_results(meta_file, analysis_type):
    """
    Load META analysis results to extract effect size, p-values, and other statistics.
    Uses chunked reading for large files to optimize memory usage.
    
    Args:
        meta_file: Path to META result file
        analysis_type: 'METAL' or 'MRMEGA'
        
    Returns:
        DataFrame with rsid, P_value, BETA columns (and heterogeneity columns for MRMEGA)
    """
    chunksize = 100000
    
    if analysis_type == 'METAL':
        chunks = []
        for chunk in pd.read_csv(meta_file, sep='\t', chunksize=chunksize, low_memory=False):
            chunk = chunk.dropna(subset=['MarkerName'])
            chunk['rsid'] = chunk['MarkerName']
            chunk['P_value'] = chunk['P-value']
            chunk['BETA'] = chunk['Effect']
            chunks.append(chunk[['rsid', 'P_value', 'BETA']])
        
        if chunks:
            return pd.concat(chunks, ignore_index=True)
        return pd.DataFrame(columns=['rsid', 'P_value', 'BETA'])
    
    elif analysis_type == 'MRMEGA':
        chunks = []
        for chunk in pd.read_csv(meta_file, sep='\t', chunksize=chunksize, low_memory=False):
            chunk = chunk.dropna(subset=['MarkerName', 'Chromosome', 'Position'])
            chunk['rsid'] = chunk['MarkerName']
            chunk['P_value'] = chunk['P-value_association']
            chunk['BETA'] = chunk['beta_0']
            chunk['P_ancestry_het'] = chunk['P-value_ancestry_het']
            chunk['P_residual_het'] = chunk['P-value_residual_het']
            chunks.append(chunk[['rsid', 'P_value', 'BETA', 'P_ancestry_het', 'P_residual_het']])
        
        if chunks:
            return pd.concat(chunks, ignore_index=True)
        return pd.DataFrame(columns=['rsid', 'P_value', 'BETA', 'P_ancestry_het', 'P_residual_het'])
    
    return pd.DataFrame()


def build_meta_coord_dict(meta_file, logger):
    """
    Build coordinate mapping from METAL meta file for rsID-based clumped files.
    Vectorized implementation using usecols for efficient reading.
    
    Args:
        meta_file: Path to METAL result file
        logger: Logger instance
        
    Returns:
        Dict mapping rsid to (chr, pos)
    """
    try:
        df = pd.read_csv(
            meta_file, 
            sep='\t', 
            usecols=['MarkerName', 'Chromosome', 'Position'],
            dtype=str,
            low_memory=False
        )
    except Exception as e:
        logger.error(f"Failed to parse meta file: {e}")
        return {}
    
    df = df.dropna(subset=['MarkerName', 'Chromosome', 'Position'])
    n_raw = len(df)
    
    df['rsid'] = df['MarkerName'].str.strip()
    
    def normalize_chr(val):
        val = str(val).strip()
        try:
            return str(int(float(val)))
        except (ValueError, TypeError):
            return val
    
    df['chr_norm'] = df['Chromosome'].apply(normalize_chr)
    
    try:
        df['pos_norm'] = df['Position'].astype(float).astype(int)
        n_parsed = len(df)
        n_failed = n_raw - n_parsed
    except Exception:
        df['pos_norm'] = pd.to_numeric(df['Position'], errors='coerce')
        df = df.dropna(subset=['pos_norm'])
        df['pos_norm'] = df['pos_norm'].astype(int)
        n_parsed = len(df)
        n_failed = n_raw - n_parsed
    
    coord_dict = dict(zip(df['rsid'], zip(df['chr_norm'], df['pos_norm'])))
    
    logger.info(f"Coordinate mapping: {n_parsed} successfully parsed, {n_failed} failed")
    
    return coord_dict


def build_meta_index(meta_data_dict):
    """
    Build hash index for fast rsid lookup in meta results.
    
    Args:
        meta_data_dict: Dict of analysis_name: meta_results_DataFrame
        
    Returns:
        Dict of analysis_name: dict(rsid: row_dict)
    """
    meta_index = {}
    
    for analysis_name, meta_df in meta_data_dict.items():
        meta_index[analysis_name] = meta_df.set_index('rsid').to_dict('index')
    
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
    Optimized implementation with chromosome integer conversion and vectorized boundary calculation.
    
    Merging strategy:
    1. Convert CHR to integer (X->23, Y->24) for proper sorting
    2. Sort SNPs by chromosome and position
    3. Assign Locus_ID based on window overlap
    4. Calculate final locus boundaries via groupby aggregation
    
    Args:
        lead_snps_df: DataFrame with CHR, BP, Window_Start, Window_End columns
        logger: Logger instance
        
    Returns:
        DataFrame with added Locus_ID, Locus_Start, Locus_End columns
    """
    df = lead_snps_df.copy()
    
    def chr_to_int(chr_val):
        """Convert chromosome string to integer for proper sorting."""
        chr_str = str(chr_val).upper().strip()
        if chr_str == 'X':
            return 23
        elif chr_str == 'Y':
            return 24
        elif chr_str == 'MT' or chr_str == 'M':
            return 25
        else:
            try:
                return int(chr_str)
            except ValueError:
                return 99
    
    df['CHR_int'] = df['CHR'].apply(chr_to_int)
    df_sorted = df.sort_values(['CHR_int', 'BP']).reset_index(drop=True)
    
    locus_id = 1
    locus_ids = []
    
    current_locus_end = None
    current_chr = None
    
    for i in range(len(df_sorted)):
        snp_chr = df_sorted.loc[i, 'CHR_int']
        snp_start = df_sorted.loc[i, 'Window_Start']
        snp_end = df_sorted.loc[i, 'Window_End']
        
        if i == 0:
            current_chr = snp_chr
            current_locus_end = snp_end
            locus_ids.append(f'LN{locus_id:03d}')
            continue
        
        if snp_chr != current_chr:
            locus_id += 1
            current_chr = snp_chr
            current_locus_end = snp_end
            locus_ids.append(f'LN{locus_id:03d}')
        else:
            if snp_start <= current_locus_end:
                current_locus_end = max(current_locus_end, snp_end)
                locus_ids.append(f'LN{locus_id:03d}')
            else:
                locus_id += 1
                current_locus_end = snp_end
                locus_ids.append(f'LN{locus_id:03d}')
    
    df_sorted['Locus_ID'] = locus_ids
    
    locus_boundaries = df_sorted.groupby('Locus_ID').agg({
        'Window_Start': 'min',
        'Window_End': 'max'
    }).rename(columns={'Window_Start': 'Locus_Start', 'Window_End': 'Locus_End'})
    
    df_sorted = df_sorted.merge(locus_boundaries, on='Locus_ID', how='left')
    
    df_sorted = df_sorted.drop(columns=['CHR_int'])
    
    return df_sorted


def select_index_snp(locus_snps_df, meta_index):
    """
    Select the index SNP for a locus using pre-built index.
    Vectorized implementation using pandas .map() operations.
    
    Selection priority:
    1. If CROSS analysis SNPs present, select the one with smallest CROSS P-value from META results
    2. Otherwise, select the SNP with smallest P-value from META results across all analyses
    
    Args:
        locus_snps_df: DataFrame containing all SNPs in a locus
        meta_index: Dict of analysis_name: dict(rsid: stats_dict)
        
    Returns:
        Series representing the index SNP
    """
    cross_snps = locus_snps_df[locus_snps_df['Analysis'].str.contains('CROSS')]
    
    if len(cross_snps) > 0:
        cross_analyses = ['METAL_CROSS', 'MRMEGA_CROSS']
        
        best_p = float('inf')
        best_idx = None
        
        for analysis in cross_analyses:
            if analysis not in meta_index:
                continue
            
            analysis_cross_snps = cross_snps[cross_snps['Analysis'] == analysis].copy()
            
            if len(analysis_cross_snps) == 0:
                continue
            
            analysis_cross_snps['meta_P'] = analysis_cross_snps['rsid'].map(
                lambda rsid: meta_index[analysis].get(rsid, {}).get('P_value', float('inf'))
            )
            
            min_idx = analysis_cross_snps['meta_P'].idxmin()
            min_p = analysis_cross_snps.loc[min_idx, 'meta_P']
            
            if min_p < best_p:
                best_p = min_p
                best_idx = min_idx
        
        if best_idx is not None:
            return locus_snps_df.loc[best_idx]
        
        index_snp = cross_snps.loc[cross_snps['P'].idxmin()]
    else:
        locus_snps_copy = locus_snps_df.copy()
        
        locus_snps_copy['meta_P'] = float('inf')
        
        for analysis in meta_index.keys():
            analysis_mask = locus_snps_copy['Analysis'] == analysis
            
            if analysis_mask.sum() > 0:
                locus_snps_copy.loc[analysis_mask, 'meta_P'] = locus_snps_copy.loc[analysis_mask, 'rsid'].map(
                    lambda rsid: meta_index[analysis].get(rsid, {}).get('P_value', float('inf'))
                )
        
        valid_meta_p = locus_snps_copy['meta_P'] < float('inf')
        
        if valid_meta_p.any():
            index_snp = locus_snps_copy.loc[locus_snps_copy['meta_P'].idxmin()]
        else:
            index_snp = locus_snps_copy.loc[locus_snps_copy['P'].idxmin()]
    
    return index_snp


def get_lead_snps_by_analysis(locus_snps_df, analysis_name, meta_index_analysis):
    """
    Extract lead SNPs and their P-values for a specific analysis within a locus using index.
    Vectorized implementation using pandas .map() operations.
    
    Args:
        locus_snps_df: DataFrame containing all SNPs in a locus
        analysis_name: Name of the analysis (METAL_CROSS, MRMEGA_CROSS, etc.)
        meta_index_analysis: Dict of rsid: stats_dict for this analysis
        
    Returns:
        Tuple of (rsid_string, P_string) where multiple values are separated by semicolons
    """
    analysis_snps = locus_snps_df[locus_snps_df['Analysis'] == analysis_name].copy()
    
    if len(analysis_snps) == 0:
        return 'NA', 'NA'
    
    analysis_snps['meta_P'] = analysis_snps['rsid'].map(
        lambda rsid: meta_index_analysis.get(rsid, {}).get('P_value', None)
    )
    
    analysis_snps['P_for_sort'] = analysis_snps['meta_P'].fillna(analysis_snps['P'])
    
    analysis_snps = analysis_snps.sort_values('P_for_sort')
    
    rsid_str = ';'.join(analysis_snps['rsid'].astype(str))
    p_str = ';'.join(analysis_snps['P_for_sort'].apply(lambda x: f"{x:.2e}"))
    
    return rsid_str, p_str


def annotate_locus_with_meta_stats(locus_snps_df, meta_index):
    """
    Annotate a locus with comprehensive meta-analysis statistics.
    
    Args:
        locus_snps_df: DataFrame containing all SNPs in a locus
        meta_index: Dict of analysis_name: dict(rsid: stats_dict)
        
    Returns:
        Dict containing locus-level summary statistics
    """
    index_snp = select_index_snp(locus_snps_df, meta_index)
    
    locus_info = {
        'Locus_ID': index_snp['Locus_ID'],
        'CHR': index_snp['CHR'],
        'Locus_Start': int(index_snp['Locus_Start']),
        'Locus_End': int(index_snp['Locus_End']),
        'Index_SNP_rsid': index_snp['rsid'],
        'Index_SNP_BIM_ID': index_snp['SNP'],
        'Index_SNP_BP': int(index_snp['BP']),
        'Index_SNP_Analysis': index_snp['Analysis'],
        'Index_SNP_P': float(index_snp['P']),
    }
    
    for analysis_name in meta_index.keys():
        rsid_str, p_str = get_lead_snps_by_analysis(
            locus_snps_df, analysis_name, meta_index[analysis_name]
        )
        
        locus_info[f'{analysis_name}_Lead_SNPs'] = rsid_str
        locus_info[f'{analysis_name}_Lead_P'] = p_str
        
        index_rsid = index_snp['rsid']
        if index_rsid in meta_index[analysis_name]:
            stats = meta_index[analysis_name][index_rsid]
            locus_info[f'{analysis_name}_Index_BETA'] = stats.get('BETA', 'NA')
            locus_info[f'{analysis_name}_Index_P'] = stats.get('P_value', 'NA')
            
            if 'P_ancestry_het' in stats:
                locus_info[f'{analysis_name}_Index_P_ancestry_het'] = stats['P_ancestry_het']
            if 'P_residual_het' in stats:
                locus_info[f'{analysis_name}_Index_P_residual_het'] = stats['P_residual_het']
        else:
            locus_info[f'{analysis_name}_Index_BETA'] = 'NA'
            locus_info[f'{analysis_name}_Index_P'] = 'NA'
    
    return locus_info


def main():
    """
    Main workflow for merging independent loci across meta-analyses.
    Optimized for 148 loci with vectorized operations and serial processing.
    
    Pipeline:
    1. Load clumped results from multiple formats (annotated and original PLINK)
    2. Load original meta-analysis results for annotation (chunked reading)
    3. Initialize genomic windows for each lead SNP
    4. Perform greedy merging to define independent loci (with CHR integer sorting)
    5. Annotate each locus with comprehensive statistics (serial loop for small dataset)
    6. Export final locus table
    """
    output_dir = Path("result/clumping")
    output_dir.mkdir(parents=True, exist_ok=True)
    
    logger = setup_logging(output_dir)
    logger.info("=" * 70)
    logger.info("Independent loci merging pipeline started")
    logger.info("Optimized for vectorized operations and serial processing")
    logger.info("=" * 70)
    
    clumped_configs = [
        {
            'label': 'METAL_CROSS',
            'file': output_dir / "METAL_CROSS_clumped_annotated.txt",
            'format': 'annotated',
        },
        {
            'label': 'MRMEGA_CROSS',
            'file': output_dir / "MRMEGA_CROSS_clumped_annotated.txt",
            'format': 'annotated',
        },
        {
            'label': 'METAL_EUR',
            'file': output_dir / "METAL_EUR.clumped",
            'format': 'plink',
            'meta_file': Path("result/metal/EUR_MDD_metal.tbl"),
        },
    ]
    
    meta_files = {
        'METAL_CROSS': Path("result/metal/CROSS_ANCESTRY_MDD_metal.tbl"),
        'MRMEGA_CROSS': Path("result/mrmega/mrmega_cleaned.result"),
        'METAL_EUR': Path("result/metal/EUR_MDD_metal.tbl"),
    }
    
    logger.info("Loading clumped results from multiple formats")
    all_lead_snps = []
    
    for config in clumped_configs:
        analysis_label = config['label']
        clumped_file = config['file']
        file_format = config['format']
        
        logger.info(f"Processing {analysis_label}: {clumped_file}")
        
        if not clumped_file.exists():
            logger.warning(f"{analysis_label} clumped file not found: {clumped_file}")
            continue
        
        if file_format == 'annotated':
            df = parse_clumped_annotated(clumped_file, analysis_label, logger)
        elif file_format == 'plink':
            meta_file = config.get('meta_file')
            if not meta_file or not meta_file.exists():
                logger.error(f"{analysis_label} requires meta file for coordinate mapping: {meta_file}")
                continue
            
            logger.info(f"Building coordinate mapping from {meta_file} (vectorized reading)")
            meta_coord_dict = build_meta_coord_dict(meta_file, logger)
            logger.info(f"Coordinate mapping built: {len(meta_coord_dict)} rsIDs")
            
            df = parse_plink_clumped(clumped_file, analysis_label, meta_coord_dict, logger)
        else:
            logger.error(f"Unknown format '{file_format}' for {analysis_label}")
            continue
        
        logger.info(f"{analysis_label}: loaded {len(df)} lead SNPs")
        
        if len(df) > 0:
            all_lead_snps.append(df)
    
    if not all_lead_snps:
        logger.error("No clumped results loaded. Exiting.")
        return
    
    combined_snps = pd.concat(all_lead_snps, ignore_index=True)
    logger.info(f"Total lead SNPs across all analyses: {len(combined_snps)}")
    
    logger.info("Loading original meta-analysis results for annotation (chunked reading)")
    meta_data = {}
    
    for analysis_label, meta_file in meta_files.items():
        if not meta_file.exists():
            logger.warning(f"{analysis_label} meta file not found: {meta_file}")
            continue
        
        analysis_type = 'METAL' if 'METAL' in analysis_label else 'MRMEGA'
        logger.info(f"Loading {analysis_label} meta results in chunks...")
        meta_df = load_meta_results(meta_file, analysis_type)
        logger.info(f"{analysis_label}: loaded {len(meta_df)} meta results")
        meta_data[analysis_label] = meta_df
    
    logger.info("Building meta-analysis index for fast lookup")
    meta_index = build_meta_index(meta_data)
    
    logger.info("Initializing genomic windows (250kb each side)")
    windowed_snps = initialize_windows(combined_snps, window_size=250000)
    logger.info(f"Windows initialized for {len(windowed_snps)} SNPs")
    
    logger.info("Performing greedy merging to define independent loci (with CHR integer sorting)")
    merged_snps = greedy_merge_loci(windowed_snps, logger)
    
    n_loci = merged_snps['Locus_ID'].nunique()
    logger.info(f"Independent loci identified: {n_loci}")
    
    logger.info(f"Annotating {n_loci} loci with meta-analysis statistics (serial processing)")
    
    locus_annotations = []
    
    for locus_id in merged_snps['Locus_ID'].unique():
        locus_snps = merged_snps[merged_snps['Locus_ID'] == locus_id]
        locus_info = annotate_locus_with_meta_stats(locus_snps, meta_index)
        locus_annotations.append(locus_info)
    
    locus_table = pd.DataFrame(locus_annotations)
    logger.info(f"Locus table constructed: {len(locus_table)} loci")
    
    output_file = output_dir / "independent_loci_merged.txt"
    locus_table.to_csv(output_file, sep='\t', index=False)
    logger.info(f"Final locus table saved: {output_file}")
    
    logger.info("=" * 70)
    logger.info(f"Pipeline completed: {n_loci} independent loci identified")
    logger.info("=" * 70)


if __name__ == "__main__":
    main()
