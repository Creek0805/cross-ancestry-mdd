import pandas as pd
import matplotlib.pyplot as plt
from matplotlib_venn import venn3
import logging
from pathlib import Path
from datetime import datetime


def setup_logging(output_dir):
    """
    Configure dual-channel logging: console (INFO) and file (DEBUG with timestamps).
    """
    log_file = output_dir / f"plot_venn_{datetime.now().strftime('%Y%m%d_%H%M%S')}.log"
    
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


def plot_venn_diagram(summary_file, output_file, logger):
    """
    Generate Venn diagram showing loci distribution across analyses.
    
    Args:
        summary_file: Path to independent_loci_summary.tsv
        output_file: Path to output plot file
        logger: Logger instance
    """
    logger.info(f"Loading loci summary from {summary_file}")
    df = pd.read_csv(summary_file, sep='\t')
    logger.info(f"Loaded {len(df)} loci")
    
    logger.info("Extracting loci sets for each analysis")
    
    eur_loci = set()
    cross_loci = set()
    mrmega_loci = set()
    
    for idx, row in df.iterrows():
        locus_id = row['Locus_ID']
        contributing = row['Contributing_Analyses'].split(',')
        
        if 'EUR' in contributing:
            eur_loci.add(locus_id)
        if 'CROSS' in contributing:
            cross_loci.add(locus_id)
        if 'MRMEGA' in contributing:
            mrmega_loci.add(locus_id)
    
    logger.info(f"EUR loci: {len(eur_loci)}")
    logger.info(f"CROSS loci: {len(cross_loci)}")
    logger.info(f"MRMEGA loci: {len(mrmega_loci)}")
    
    logger.info("Calculating overlaps")
    eur_only = len(eur_loci - cross_loci - mrmega_loci)
    cross_only = len(cross_loci - eur_loci - mrmega_loci)
    mrmega_only = len(mrmega_loci - eur_loci - cross_loci)
    eur_cross = len((eur_loci & cross_loci) - mrmega_loci)
    eur_mrmega = len((eur_loci & mrmega_loci) - cross_loci)
    cross_mrmega = len((cross_loci & mrmega_loci) - eur_loci)
    all_three = len(eur_loci & cross_loci & mrmega_loci)
    
    logger.info(f"EUR only: {eur_only}")
    logger.info(f"CROSS only: {cross_only}")
    logger.info(f"MRMEGA only: {mrmega_only}")
    logger.info(f"EUR & CROSS: {eur_cross}")
    logger.info(f"EUR & MRMEGA: {eur_mrmega}")
    logger.info(f"CROSS & MRMEGA: {cross_mrmega}")
    logger.info(f"All three: {all_three}")
    
    logger.info("Generating Venn diagram")
    
    fig, ax = plt.subplots(figsize=(10, 8))
    
    venn = venn3(
        subsets=(eur_only, cross_only, eur_cross, mrmega_only, eur_mrmega, cross_mrmega, all_three),
        set_labels=('EUR', 'CROSS', 'MRMEGA'),
        ax=ax
    )
    
    for text in venn.set_labels:
        if text:
            text.set_fontsize(14)
            text.set_fontweight('bold')
    
    for text in venn.subset_labels:
        if text:
            text.set_fontsize(12)
    
    plt.title('Distribution of 148 Independent Loci Across META Analyses', fontsize=16, fontweight='bold')
    
    plt.tight_layout()
    
    logger.info(f"Saving plot to {output_file}")
    plt.savefig(output_file, dpi=300, bbox_inches='tight')
    plt.close()
    
    logger.info("Venn diagram generated successfully")


def main():
    """
    Main function to generate Venn diagram for loci distribution.
    """
    result_dir = Path('result')
    clumping_dir = result_dir / 'clumping'
    
    logger = setup_logging(clumping_dir)
    
    logger.info("Starting Venn diagram generation pipeline")
    
    summary_file = clumping_dir / 'independent_loci_summary.tsv'
    output_file = clumping_dir / 'loci_venn_diagram.png'
    
    if not summary_file.exists():
        logger.error(f"Summary file not found: {summary_file}")
        logger.error("Please run merge_independent_loci_meta.py first")
        return
    
    plot_venn_diagram(summary_file, output_file, logger)
    
    logger.info("Pipeline completed successfully")
    logger.info(f"Venn diagram saved to: {output_file}")


if __name__ == '__main__':
    main()
