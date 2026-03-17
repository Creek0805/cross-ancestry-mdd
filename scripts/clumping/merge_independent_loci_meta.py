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
    Load META analysis results to extract effect direction and p-values.
    
    Args:
        meta_file: Path to META result file
        analysis_type: 'METAL' or 'MRMEGA'
        
    Returns:
        DataFrame with SNP, CHR, BP, P, Effect columns
    """
    if analysis_type == 'METAL':
        df = pd.read_csv(meta_file, sep='\t')
        df = df.dropna(subset=['MarkerName'])
        df = df[df['MarkerName'].str.contains(':', na=False)]
        df['CHR'] = df['MarkerName'].str.split(':').str[0].astype(str)
        df['BP'] = df['MarkerName'].str.split(':').str[1].astype(int)
        df['SNP'] = df['MarkerName']
        df['P_value'] = df['P-value']
        df['Effect_direction'] = df['Effect'].apply(lambda x: '+' if x > 0 else '-')
        return df[['SNP', 'CHR', 'BP', 'P_value', 'Effect_direction']]
    
    elif analysis_type == 'MRMEGA':
        df = pd.read_csv(meta_file, sep='\t')
        df = df.dropna(subset=['MarkerName', 'Chromosome', 'Position'])
        df['CHR'] = df['Chromosome'].astype(str)
        df['BP'] = df['Position'].astype(int)
        df['SNP'] = df['MarkerName']
        df['P_value'] = df['P-value_association']
        df['Effect_direction'] = df['beta_0'].apply(lambda x: '+' if x > 0 else '-')
        return df[['SNP', 'CHR', 'BP', 'P_value', 'Effect_direction']]
    
    return pd.DataFrame()


def merge_nearby_loci(lead_snps_df, distance_threshold=1000000):
    """
    Merge lead SNPs within distance_threshold into same locus.
    
    Args:
        lead_snps_df: DataFrame with CHR, BP, and analysis source columns
        distance_threshold: Distance in bp to merge loci (default 1Mb)
        
    Returns:
        DataFrame with added Locus_ID column
    """
    df_sorted = lead_snps_df.sort_values(['CHR', 'BP']).reset_index(drop=True)
    
    locus_id = 1
    locus_ids = []
    
    for i in range(len(df_sorted)):
        if i == 0:
            locus_ids.append(f'LN{locus_id:03d}')
            continue
        
        current_chr = df_sorted.loc[i, 'CHR']
        current_bp = df_sorted.loc[i, 'BP']
        prev_chr = df_sorted.loc[i-1, 'CHR']
        prev_bp = df_sorted.loc[i-1, 'BP']
        
        if current_chr == prev_chr and (current_bp - prev_bp) < distance_threshold:
            locus_ids.append(f'LN{locus_id:03d}')
        else:
            locus_id += 1
            locus_ids.append(f'LN{locus_id:03d}')
    
    df_sorted['Locus_ID'] = locus_ids
    return df_sorted


def get_region_min_pvalue(meta_df, chr_val, start_bp, end_bp):
    """
    Get minimum p-value and effect direction in a genomic region.
    
    Args:
        meta_df: DataFrame with CHR, BP, P_value, Effect_direction columns
        chr_val: Chromosome value
        start_bp: Start position
        end_bp: End position
        
    Returns:
        Tuple of (min_p_value, effect_direction) or (None, None)
    """
    region_df = meta_df[
        (meta_df['CHR'] == str(chr_val)) &
        (meta_df['BP'] >= start_bp) &
        (meta_df['BP'] <= end_bp)
    ]
    
    if len(region_df) == 0:
        return None, None
    
    min_row = region_df.loc[region_df['P_value'].idxmin()]
    return min_row['P_value'], min_row['Effect_direction']


def integrate_loci(clumped_files, meta_files, output_file, logger):
    """
    Integrate lead SNPs from multiple analyses into independent loci.
    
    Args:
        clumped_files: Dict of analysis_name: clumped_file_path
        meta_files: Dict of analysis_name: meta_result_file_path
        output_file: Path to output file
        logger: Logger instance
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
    
    logger.info("Step 2: Merging lead SNPs within 1Mb into same locus")
    combined_leads['CHR'] = combined_leads['CHR'].astype(str)
    combined_leads['BP'] = combined_leads['BP'].astype(int)
    
    merged_loci = merge_nearby_loci(combined_leads, distance_threshold=1000000)
    n_loci = merged_loci['Locus_ID'].nunique()
    logger.info(f"Merged into {n_loci} independent loci")
    
    logger.info("Step 3: Loading META analysis results for region-based annotation")
    meta_data = {}
    for analysis_name, meta_file in meta_files.items():
        logger.info(f"Loading {analysis_name} META results from {meta_file}")
        if analysis_name in ['EUR', 'CROSS']:
            meta_data[analysis_name] = load_meta_results(meta_file, 'METAL')
        elif analysis_name == 'MRMEGA':
            meta_data[analysis_name] = load_meta_results(meta_file, 'MRMEGA')
        logger.info(f"Loaded {len(meta_data[analysis_name])} variants from {analysis_name}")
    
    logger.info("Step 4: Generating locus summary table")
    locus_summary = []
    
    for locus_id in sorted(merged_loci['Locus_ID'].unique()):
        locus_snps = merged_loci[merged_loci['Locus_ID'] == locus_id]
        
        chr_val = locus_snps['CHR'].iloc[0]
        min_bp = locus_snps['BP'].min()
        max_bp = locus_snps['BP'].max()
        
        contributing_analyses = locus_snps['Analysis'].unique().tolist()
        contributing_analyses_str = ','.join(sorted(contributing_analyses))
        
        region_start = max(0, min_bp - 500000)
        region_end = max_bp + 500000
        
        locus_info = {
            'Locus_ID': locus_id,
            'CHR': chr_val,
            'Start_BP': min_bp,
            'End_BP': max_bp,
            'N_LeadSNPs': len(locus_snps),
            'Contributing_Analyses': contributing_analyses_str
        }
        
        for analysis_name in ['EUR', 'CROSS', 'MRMEGA']:
            if analysis_name in contributing_analyses:
                locus_analysis_snps = locus_snps[locus_snps['Analysis'] == analysis_name]
                min_p = locus_analysis_snps['P'].min()
                
                best_snp = locus_analysis_snps.loc[locus_analysis_snps['P'].idxmin()]
                snp_name = best_snp['SNP']
                
                if analysis_name in meta_data:
                    snp_meta = meta_data[analysis_name][meta_data[analysis_name]['SNP'] == snp_name]
                    if len(snp_meta) > 0:
                        effect_dir = snp_meta['Effect_direction'].iloc[0]
                    else:
                        effect_dir = 'NA'
                else:
                    effect_dir = 'NA'
                
                locus_info[f'{analysis_name}_P'] = min_p
                locus_info[f'{analysis_name}_Effect'] = effect_dir
            else:
                locus_info[f'{analysis_name}_P'] = 'NA'
                locus_info[f'{analysis_name}_Effect'] = 'NA'
        
        locus_summary.append(locus_info)
    
    summary_df = pd.DataFrame(locus_summary)
    
    logger.info(f"Writing locus summary to {output_file}")
    summary_df.to_csv(output_file, sep='\t', index=False)
    logger.info(f"Successfully wrote {len(summary_df)} loci to output file")
    
    logger.info("Locus integration completed")
    logger.info(f"Summary: {len(combined_leads)} lead SNPs merged into {n_loci} independent loci")


def main():
    """
    Main function to integrate independent loci from META analyses.
    """
    result_dir = Path('result')
    clumping_dir = result_dir / 'clumping'
    output_dir = result_dir / 'clumping'
    output_dir.mkdir(parents=True, exist_ok=True)
    
    logger = setup_logging(output_dir)
    
    logger.info("Starting independent loci integration pipeline")
    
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
    
    integrate_loci(clumped_files, meta_files, output_file, logger)
    
    logger.info("Pipeline completed successfully")


if __name__ == '__main__':
    main()
