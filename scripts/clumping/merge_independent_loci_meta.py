import pandas as pd
import logging
from pathlib import Path
from datetime import datetime
from multiprocessing import Pool
from functools import partial


N_CORES = 56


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
    Uses chunked reading for memory efficiency.
    
    Args:
        meta_file: Path to METAL result file
        logger: Logger instance
        
    Returns:
        Dict mapping rsid to (chr, pos)
    """
    coord_dict = {}
    n_parsed = 0
    n_failed = 0
    chunksize = 100000
    
    try:
        for chunk in pd.read_csv(meta_file, sep='\t', dtype=str, chunksize=chunksize, low_memory=False):
            chunk = chunk.dropna(subset=['MarkerName', 'Chromosome', 'Position'])
            
            for _, row in chunk.iterrows():
                rsid = str(row['MarkerName']).strip()
                chr_val = str(row['Chromosome']).strip()
                try:
                    chr_val = str(int(float(chr_val)))
                except (ValueError, TypeError):
                    pass
                
                try:
                    pos_val = int(float(row['Position']))
                    coord_dict[rsid] = (chr_val, pos_val)
                    n_parsed += 1
                except (ValueError, TypeError):
                    n_failed += 1
                    continue
    
    except pd.errors.ParserError as e:
        logger.error(f"Failed to parse meta file: {e}")
        return {}
    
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
        meta_index: Dict of analysis_name: dict(rsid: stats_dict)
        
    Returns:
        Series representing the index SNP
    """
    cross_snps = locus_snps_df[locus_snps_df['Analysis'].str.contains('CROSS')]
    
    if len(cross_snps) > 0:
        cross_analyses = ['METAL_CROSS', 'MRMEGA_CROSS']
        
        min_p = float('inf')
        best_snp = None
        
        for analysis in cross_analyses:
            if analysis in meta_index:
                analysis_cross_snps = cross_snps[cross_snps['Analysis'] == analysis]
                
                for _, snp_row in analysis_cross_snps.iterrows():
                    rsid = snp_row['rsid']
                    if rsid in meta_index[analysis]:
                        p_val = meta_index[analysis][rsid]['P_value']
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
            rsid = snp_row['rsid']
            
            if analysis in meta_index and rsid in meta_index[analysis]:
                p_val = meta_index[analysis][rsid]['P_value']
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
        analysis_name: Name of the analysis (METAL_CROSS, MRMEGA_CROSS, etc.)
        meta_index_analysis: Dict of rsid: stats_dict for this analysis
        
    Returns:
        Tuple of (rsid_string, P_string) where multiple values are separated by semicolons
    """
    analysis_snps = locus_snps_df[locus_snps_df['Analysis'] == analysis_name]
    
    if len(analysis_snps) == 0:
        return 'NA', 'NA'
    
    snp_p_pairs = []
    
    for _, snp_row in analysis_snps.iterrows():
        rsid = snp_row['rsid']
        
        if rsid in meta_index_analysis:
            p_value = meta_index_analysis[rsid]['P_value']
            snp_p_pairs.append((rsid, p_value))
        else:
            snp_p_pairs.append((rsid, snp_row['P']))
    
    snp_p_pairs_sorted = sorted(snp_p_pairs, key=lambda x: x[1])
    
    rsid_list = [pair[0] for pair in snp_p_pairs_sorted]
    p_list = [pair[1] for pair in snp_p_pairs_sorted]
    
    rsid_str = ';'.join(rsid_list)
    p_str = ';'.join([f"{p:.2e}" for p in p_list])
    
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


def annotate_locus_worker(args):
    """
    Worker function for parallel locus annotation.
    
    Args:
        args: Tuple of (locus_id, merged_snps_subset, meta_index)
        
    Returns:
        Dict containing locus annotation
    """
    locus_id, locus_snps_df, meta_index = args
    return annotate_locus_with_meta_stats(locus_snps_df, meta_index)


def main():
    """
    Main workflow for merging independent loci across meta-analyses.
    Optimized for 64-core 128GB RAM server with parallel processing and chunked I/O.
    
    Pipeline:
    1. Load clumped results from multiple formats (annotated and original PLINK)
    2. Load original meta-analysis results for annotation (chunked reading)
    3. Initialize genomic windows for each lead SNP
    4. Perform greedy merging to define independent loci
    5. Annotate each locus with comprehensive statistics (parallel processing)
    6. Export final locus table
    """
    output_dir = Path("result/clumping")
    output_dir.mkdir(parents=True, exist_ok=True)
    
    logger = setup_logging(output_dir)
    logger.info("=" * 70)
    logger.info("Independent loci merging pipeline started")
    logger.info(f"Server resources: 64 cores, 128GB RAM")
    logger.info(f"Using {N_CORES} cores for parallel processing")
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
            
            logger.info(f"Building coordinate mapping from {meta_file} (chunked reading)")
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
    
    logger.info("Performing greedy merging to define independent loci")
    merged_snps = greedy_merge_loci(windowed_snps, logger)
    
    n_loci = merged_snps['Locus_ID'].nunique()
    logger.info(f"Independent loci identified: {n_loci}")
    
    logger.info(f"Annotating {n_loci} loci with meta-analysis statistics in parallel")
    
    # Prepare data for parallel processing
    locus_ids = merged_snps['Locus_ID'].unique()
    worker_args = []
    
    for locus_id in locus_ids:
        locus_snps = merged_snps[merged_snps['Locus_ID'] == locus_id]
        worker_args.append((locus_id, locus_snps, meta_index))
    
    # Parallel annotation
    with Pool(processes=N_CORES) as pool:
        locus_annotations = pool.map(annotate_locus_worker, worker_args)
    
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
