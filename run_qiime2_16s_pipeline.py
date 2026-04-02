#!/usr/bin/env python3
"""
QIIME2 16S rRNA α/β Diversity Analysis Pipeline
================================================

A complete pipeline for 16S rRNA amplicon analysis including:
- Quality control and denoising (DADA2)
- Taxonomy classification
- α diversity analysis (Shannon, Observed OTUs, Faith's PD, etc.)
- β diversity analysis (Bray-Curtis, UniFrac distances)
- PCoA visualization
- Statistical tests (ANOSIM, PERMANOVA)
- Rarefaction curves
- Taxonomy bar plots

Requirements:
    - QIIME2 (2024.2 or later)
    - Conda/Mamba environment

Usage:
    # Create conda environment
    conda env create -n qiime2 -c qiime2 qiime2
    
    # Activate environment
    conda activate qiime2
    
    # Run pipeline
    python run_qiime2_16s_pipeline.py \
        --input-dir data/paired-end-seqs \
        --metadata data/metadata.tsv \
        --output-dir results/ \
        --trunc-len-f 200 --trunc-len-r 200 \
        --p-sampling-depth 1000

Author: GavinClaw
Date: 2026-04-02
"""

import os
import sys
import subprocess
import argparse
from pathlib import Path
from datetime import datetime

# Try to import QIIME2 modules, exit gracefully if not available
try:
    from qiime2 import Artifact
    from qiime2.plugins.dada2.actions import paired_denoise_qzv
    from qiime2.plugins.taxa.actions import classify_sklearn
    from qiime2.plugins.diversity.actions import alpha, beta, beta_phylogenetic
    from qiime2.plugins.diversity.actions import alpha_group_significance
    from qiime2.plugins.diversity.actions import beta_group_significance
    from qiime2.plugins.diversity.actions import pcoa
    from qiime2.plugins.diversity.actions import emperor_plot
    from qiime2.plugins.diversity_lib.actions import alpha_diversity
    HAS_QIIME2 = True
except ImportError:
    HAS_QIIME2 = False
    print("⚠️  QIIME2 not found. This script must be run inside a QIIME2 conda environment.")
    print("   Install: conda env create -n qiime2 -c qiime2 qiime2")
    print("   Or: micromamba create -n qiime2 -c qiime2 qiime2")


def run_command(cmd, log_file=None, check=True):
    """Run a shell command with logging."""
    print(f"\n{'='*60}")
    print(f"CMD: {cmd}")
    print('='*60)
    
    if log_file:
        with open(log_file, 'a') as f:
            f.write(f"\n{'='*60}\n")
            f.write(f"CMD: {cmd}\n")
            f.write(f"{'='*60}\n")
    
    result = subprocess.run(
        cmd, shell=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True
    )
    
    if log_file:
        with open(log_file, 'a') as f:
            f.write(result.stdout)
            if result.stderr:
                f.write(result.stderr)
    
    print(result.stdout)
    
    if check and result.returncode != 0:
        print(f"❌ Command failed with return code {result.returncode}")
        sys.exit(1)
    
    return result


def parse_args():
    """Parse command line arguments."""
    parser = argparse.ArgumentParser(
        description='QIIME2 16S rRNA α/β Diversity Pipeline',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Run with paired-end data
  python run_qiime2_16s_pipeline.py \\
      --input-dir data/paired-end-seqs \\
      --metadata data/metadata.tsv \\
      --output-dir results \\
      --trunc-len-f 200 --trunc-len-r 200 \\
      --p-sampling-depth 1000

  # Run with single-end data  
  python run_qiime2_16s_pipeline.py \\
      --input-dir data/single-end-seqs \\
      --metadata data/metadata.tsv \\
      --output-dir results \\
      --p-trunc-len 200 \\
      --p-sampling-depth 1000 \\
      --single-end

  # Use alternative taxonomy classifier
  python run_qiime2_16s_pipeline.py \\
      --input-dir data/paired-end-seqs \\
      --metadata data/metadata.tsv \\
      --output-dir results \\
      --trunc-len-f 200 --trunc-len-r 200 \\
      --p-sampling-depth 1000 \\
      --taxonomy-classifier qiime2/silva-138-99-nb-classifier.qza
        """
    )
    
    # Input/Output
    parser.add_argument('--input-dir', '-i', required=True,
                        help='Directory containing demultiplexed fastq files')
    parser.add_argument('--metadata', '-m', required=True,
                        help='QIIME2-compatible metadata file (TSV)')
    parser.add_argument('--output-dir', '-o', default='results',
                        help='Output directory (default: results)')
    parser.add_argument('--single-end', action='store_true',
                        help='Single-end sequencing (default: paired-end)')
    
    # DADA2 parameters
    parser.add_argument('--trunc-len-f', type=int, default=200,
                        help='Truncation length for forward reads (paired-end)')
    parser.add_argument('--trunc-len-r', type=int, default=200,
                        help='Truncation length for reverse reads (paired-end)')
    parser.add_argument('--p-trunc-len', type=int, default=200,
                        help='Truncation length for single-end reads')
    parser.add_argument('--p-trim-left-f', type=int, default=0,
                        help='Trim left bases from forward reads')
    parser.add_argument('--p-trim-left-r', type=int, default=0,
                        help='Trim left bases from reverse reads')
    parser.add_argument('--p-max-ee-f', type=float, default=2.0,
                        help='Max expected errors for forward reads')
    parser.add_argument('--p-max-ee-r', type=float, default=2.0,
                        help='Max expected errors for reverse reads')
    parser.add_argument('--p-min-len', type=int, default=50,
                        help='Min sequence length after truncation')
    parser.add_argument('--p-max-len', type=int, default=None,
                        help='Max sequence length (DADA2 dereplicateCombined)')
    
    # Diversity parameters
    parser.add_argument('--p-sampling-depth', type=int, default=1000,
                        help='Rarefaction/sampling depth for diversity analysis')
    parser.add_argument('--p-metrics', nargs='+', 
                        default=['shannon', 'observed_features', 'faith_pd', 'chao1', 'evenness'],
                        help='α diversity metrics to calculate')
    parser.add_argument('--p-biom-metrics', nargs='+',
                        default=['bray_curtis', 'jaccard', 'unweighted_unifrac', 'weighted_unifrac'],
                        help='β diversity metrics to calculate')
    
    # Taxonomy
    parser.add_argument('--taxonomy-classifier',
                        default='qiime2/silva-138-99-nb-classifier.qza',
                        help='Taxonomy classifier QIIME2 artifact')
    parser.add_argument('--taxonomy-levels', nargs='+', type=int, default=[1, 2, 3, 4, 5, 6, 7],
                        help='Taxonomic levels to display in bar plots')
    
    # Statistical
    parser.add_argument('--p-permutations', type=int, default=999,
                        help='Number of permutations for PERMANOVA/ANOSIM')
    parser.add_argument('--p-pairwise', action='store_true',
                        help='Perform pairwise comparisons')
    
    # Other
    parser.add_argument('--threads', type=int, default=4,
                        help='Number of threads (default: 4)')
    parser.add_argument('--verbose', '-v', action='store_true',
                        help='Verbose output')
    parser.add_argument('--skip-dada2', action='store_true',
                        help='Skip DADA2 denoising (use existing table)')
    parser.add_argument('--skip-taxonomy', action='store_true',
                        help='Skip taxonomy classification')
    parser.add_argument('--skip-diversity', action='store_true',
                        help='Skip diversity analysis')
    
    return parser.parse_args()


def check_requirements():
    """Check if required software is installed."""
    errors = []
    
    # Check QIIME2
    result = subprocess.run('which qiime', shell=True, capture_output=True)
    if result.returncode != 0:
        errors.append("QIIME2 not found in PATH. Install: conda install -c qiime2 qiime2")
    
    # Check for common classifiers
    classifiers = [
        'qiime2/silva-138-99-nb-classifier.qza',
        'qiime2/gg-13-8-99-nb-classifier.qza'
    ]
    
    return errors


def download_example_data(output_dir):
    """
    Download the QIIME2 Moving Pictures tutorial data.
    
    This is a classic 16S rRNA dataset used for learning QIIME2.
    It contains paired-end Illumina MiSeq data from two body sites
    (gut and tongue) across 4 subjects.
    """
    print("\n" + "="*60)
    print("📥 Downloading example data (QIIME2 Moving Pictures)")
    print("="*60)
    
    data_dir = Path(output_dir)
    data_dir.mkdir(parents=True, exist_ok=True)
    
    # Download URLs for Moving Pictures data
    urls = {
        'emp_paired_end_seqs.qza': 
            'https://data.qiime2.org/2024.2/tutorials/moving-pictures/emp-paired-end-seqs.qza',
        'sample_metadata.tsv':
            'https://data.qiime2.org/2024.2/tutorials/moving-pictures/sample-metadata.tsv',
        'rep_seqs.qza':
            'https://data.qiime2.org/2024.2/tutorials/moving-pictures/rep-seqs.qza',
        'table_qza':
            'https://data.qiime2.org/2024.2/tutorials/moving-pictures/table.qza',
        'rooted_tree.qza':
            'https://data.qiime2.org/2024.2/tutorials/moving-pictures/rooted-tree.qza',
        'unrooted_tree.qza':
            'https://data.qiime2.org/2024.2/tutorials/moving-pictures/unrooted-tree.qza',
        'taxonomy.qza':
            'https://data.qiime2.org/2024.2/tutorials/moving-pictures/taxonomy.qza',
        'ref_seqs.qza':
            'https://data.qiime2.org/2024.2/tutorials/moving-pictures/ref-seqs.qza',
    }
    
    for filename, url in urls.items():
        filepath = data_dir / filename
        if filepath.exists():
            print(f"  ✓ {filename} already exists, skipping")
            continue
        
        print(f"  ⬇️  Downloading {filename}...")
        result = subprocess.run(
            f"curl -sL '{url}' -o '{filepath}'",
            shell=True, capture_output=True, text=True
        )
        if result.returncode != 0:
            print(f"  ❌ Failed to download {filename}")
            print(f"     URL: {url}")
        else:
            print(f"  ✓ {filename} downloaded")
    
    print(f"\n📁 Example data saved to: {data_dir}")
    return data_dir


def main():
    """Main pipeline function."""
    print("\n" + "="*60)
    print("🔬 QIIME2 16S rRNA α/β Diversity Analysis Pipeline")
    print("="*60)
    print(f"Started at: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    print()
    
    args = parse_args()
    
    # Check if QIIME2 is available
    if not HAS_QIIME2:
        print("\n❌ QIIME2 Python module not available.")
        print("   Please run this script inside a QIIME2 conda environment:")
        print("   $ conda activate qiime2")
        print("   $ python run_qiime2_16s_pipeline.py ...")
        sys.exit(1)
    
    # Create output directory
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    
    # Create subdirectories
    (output_dir / 'dada2').mkdir(exist_ok=True)
    (output_dir / 'taxonomy').mkdir(exist_ok=True)
    (output_dir / 'diversity').mkdir(exist_ok=True)
    (output_dir / 'visualization').mkdir(exist_ok=True)
    
    log_file = output_dir / 'pipeline_log.txt'
    
    print(f"\n📁 Output directory: {output_dir}")
    print(f"📝 Log file: {log_file}")
    
    # =========================================================================
    # STEP 1: Data Import (if using paired-end demultiplexed sequences)
    # =========================================================================
    print("\n" + "="*60)
    print("STEP 1: Importing sequences to QIIME2 format")
    print("="*60)
    
    demux_path = output_dir / 'dada2' / 'demux.qza'
    if demux_path.exists() and not args.skip_dada2:
        print(f"✓ Found existing demux.qza, skipping import")
    else:
        if args.single_end:
            cmd = f"""
            qiime tools import \
                --type 'SampleData[SequencesWithQuality]' \
                --input-path {args.input_dir} \
                --output-path {demux_path} \
                --input-format SingleLanePerSamplePairedEndFastqDirFormat
            """
        else:
            cmd = f"""
            qiime tools import \
                --type 'SampleData[PairedEndSequencesWithQuality]' \
                --input-path {args.input_dir} \
                --output-path {demux_path} \
                --input-format PairedEndFastqManifestPhred33V2
            """
        run_command(cmd, log_file)
    
    # =========================================================================
    # STEP 2: DADA2 Denoising
    # =========================================================================
    print("\n" + "="*60)
    print("STEP 2: DADA2 Denoising (paired-end)")
    print("="*60)
    
    table_path = output_dir / 'dada2' / 'table.qza'
    rep_seqs_path = output_dir / 'dada2' / 'rep_seqs.qza'
    stats_path = output_dir / 'dada2' / 'dada2_stats.qza'
    
    if table_path.exists() and rep_seqs_path.exists() and not args.skip_dada2:
        print("✓ Found existing DADA2 results, skipping")
    else:
        cmd = f"""
        qiime dada2 denoise-paired \
            --i-demultiplexed-seqs {demux_path} \
            --p-trunc-len-f {args.trunc_len_f} \
            --p-trunc-len-r {args.trunc_len_r} \
            --p-trim-left-f {args.p_trim_left_f} \
            --p-trim-left-r {args.p_trim_left_r} \
            --p-max-ee-f {args.p_max_ee_f} \
            --p-max-ee-r {args.p_max_ee_r} \
            --p-min-len {args.p_min_len} \
            --o-table {table_path} \
            --o-representative-sequences {rep_seqs_path} \
            --o-denoising-stats {stats_path} \
            --p-n-threads {args.threads} \
            --verbose
        """
        run_command(cmd, log_file)
        
        # Export DADA2 stats visualization
        cmd = f"""
        qiime metadata tabulate \
            --m-input-file {stats_path} \
            --o-visualization {output_dir / 'dada2' / 'dada2_stats.qzv'}
        """
        run_command(cmd, log_file)
    
    # Feature table summary
    cmd = f"""
    qiime feature-table summarize \
        --i-table {table_path} \
        --m-sample-metadata-file {args.metadata} \
        --o-visualization {output_dir / 'dada2' / 'table_summary.qzv}
    """
    run_command(cmd, log_file)
    
    # Feature table to relative abundance
    cmd = f"""
    qiime feature-table relative-abundance \
        --i-table {table_path} \
        --o-relative-abundance-table {output_dir / 'dada2' / 'table_relative.qza'}
    """
    run_command(cmd, log_file)
    
    # =========================================================================
    # STEP 3: Taxonomy Classification
    # =========================================================================
    print("\n" + "="*60)
    print("STEP 3: Taxonomy Classification (Sklearn)")
    print("="*60)
    
    taxonomy_path = output_dir / 'taxonomy' / 'taxonomy.qza'
    taxonomy_viz_path = output_dir / 'taxonomy' / 'taxonomy.qzv'
    
    if taxonomy_path.exists() and not args.skip_taxonomy:
        print("✓ Found existing taxonomy, skipping")
    else:
        # Check if classifier exists
        classifier_path = Path(args.taxonomy_classifier)
        if not classifier_path.exists():
            print(f"⚠️  Classifier not found at {classifier_path}")
            print("   Downloading SILVA 138 classifier...")
            
            classifier_url = "https://data.qiime2.org/2024.2/common/silva-138-99-nb-classifier.qza"
            classifier_path = output_dir / 'silva-138-99-nb-classifier.qza'
            
            cmd = f"curl -sL '{classifier_url}' -o '{classifier_path}'"
            subprocess.run(cmd, shell=True)
        
        cmd = f"""
        qiime feature-classifier classify-sklearn \
            --i-classifier {classifier_path} \
            --i-reads {rep_seqs_path} \
            --o-classification {taxonomy_path} \
            --p-n-jobs {args.threads} \
            --verbose
        """
        run_command(cmd, log_file)
        
        # Taxonomy visualization
        cmd = f"""
        qiime metadata tabulate \
            --m-input-file {taxonomy_path} \
            --o-visualization {taxonomy_viz_path}
        """
        run_command(cmd, log_file)
    
    # =========================================================================
    # STEP 4: Phylogenetic Tree (for UniFrac)
    # =========================================================================
    print("\n" + "="*60)
    print("STEP 4: Building Phylogenetic Tree")
    print("="*60)
    
    rooted_tree_path = output_dir / 'tree' / 'rooted_tree.qza'
    (output_dir / 'tree').mkdir(exist_ok=True)
    
    if rooted_tree_path.exists():
        print("✓ Found existing tree, skipping")
    else:
        # Align sequences with MAFFT
        aligned_seqs_path = output_dir / 'tree' / 'aligned_rep_seqs.qza'
        cmd = f"""
        qiime alignment mafft \
            --i-sequences {rep_seqs_path} \
            --o-alignment {aligned_seqs_path} \
            --p-n-threads {args.threads} \
            --verbose
        """
        run_command(cmd, log_file)
        
        # Mask hypervariable regions
        masked_aligned_path = output_dir / 'tree' / 'masked_aligned.qza'
        cmd = f"""
        qiime alignment mask \
            --i-alignment {aligned_seqs_path} \
            --o-masked-alignment {masked_aligned_path}
        """
        run_command(cmd, log_file)
        
        # Build tree with FastTree
        unrooted_tree_path = output_dir / 'tree' / 'unrooted_tree.qza'
        cmd = f"""
        qiime phylogeny fasttree \
            --i-alignment {masked_aligned_path} \
            --o-tree {unrooted_tree_path} \
            --p-n-threads {args.threads} \
            --verbose
        """
        run_command(cmd, log_file)
        
        # Root the tree
        cmd = f"""
        qiime phylogeny midpoint-root \
            --i-tree {unrooted_tree_path} \
            --o-rooted-tree {rooted_tree_path}
        """
        run_command(cmd, log_file)
    
    # =========================================================================
    # STEP 5: Diversity Analysis (α and β)
    # =========================================================================
    print("\n" + "="*60)
    print("STEP 5: Diversity Analysis (α/β)")
    print("="*60)
    
    # α Diversity (core-metrics-phylogenetic is a convenient wrapper)
    # But we also calculate individual metrics for more flexibility
    
    alpha_metrics = ' '.join(args.p_metrics)
    beta_metrics = ' '.join(args.p_biom_metrics)
    
    # Core metrics phylogenetic (calculates many metrics at once)
    cmd = f"""
    qiime diversity core-metrics-phylogenetic \
        --i-table {table_path} \
        --i-phylogeny {rooted_tree_path} \
        --m-sample-metadata-file {args.metadata} \
        --p-sampling-depth {args.p_sampling_depth} \
        --p-n-jobs-or-threads {args.threads} \
        --output-dir {output_dir / 'diversity' / 'core_metrics'}
    """
    run_command(cmd, log_file)
    
    # Rename outputs for clarity
    core_dir = output_dir / 'diversity' / 'core_metrics'
    
    # α Diversity metrics individual calculation
    print("\n--- Calculating individual α diversity metrics ---")
    
    # Shannon diversity
    cmd = f"""
    qiime diversity alpha \
        --i-table {table_path} \
        --p-metric shannon \
        --o-alpha-diversity {output_dir / 'diversity' / 'alpha_shannon.qza'}
    """
    run_command(cmd, log_file)
    
    # Observed features (ASVs)
    cmd = f"""
    qiime diversity alpha \
        --i-table {table_path} \
        --p-metric observed_features \
        --o-alpha-diversity {output_dir / 'diversity' / 'alpha_observed_features.qza'}
    """
    run_command(cmd, log_file)
    
    # Faith's Phylogenetic Diversity
    cmd = f"""
    qiime diversity alpha-phylogenetic \
        --i-table {table_path} \
        --i-phylogeny {rooted_tree_path} \
        --p-metric faith_pd \
        --o-alpha-diversity {output_dir / 'diversity' / 'alpha_faith_pd.qza'}
    """
    run_command(cmd, log_file)
    
    # α Diversity group significance
    alpha_group_significance_dir = output_dir / 'diversity' / 'alpha_group_significance'
    alpha_group_significance_dir.mkdir(exist_ok=True)
    
    for metric_file in output_dir.glob('diversity/alpha_*.qza'):
        metric_name = metric_file.stem.replace('alpha_', '')
        print(f"  → {metric_name}")
        
        cmd = f"""
        qiime diversity alpha-group-significance \
            --i-alpha-diversity {metric_file} \
            --m-metadata-file {args.metadata} \
            --o-visualization {alpha_group_significance_dir / f'{metric_name}_significance.qzv'}
        """
        run_command(cmd, log_file)
    
    # β Diversity metrics
    print("\n--- Calculating β diversity metrics ---")
    
    # Bray-Curtis
    cmd = f"""
    qiime diversity beta \
        --i-table {table_path} \
        --p-metric braycurtis \
        --o-distance-matrix {output_dir / 'diversity' / 'beta_bray_curtis.qza'}
    """
    run_command(cmd, log_file)
    
    # Jaccard
    cmd = f"""
    qiime diversity beta \
        --i-table {table_path} \
        --p-metric jaccard \
        --o-distance-matrix {output_dir / 'diversity' / 'beta_jaccard.qza'}
    """
    run_command(cmd, log_file)
    
    # Unweighted UniFrac (requires tree)
    cmd = f"""
    qiime diversity beta-phylogenetic \
        --i-table {table_path} \
        --i-phylogeny {rooted_tree_path} \
        --p-metric unweighted_unifrac \
        --o-distance-matrix {output_dir / 'diversity' / 'beta_unweighted_unifrac.qza'}
    """
    run_command(cmd, log_file)
    
    # Weighted UniFrac
    cmd = f"""
    qiime diversity beta-phylogenetic \
        --i-table {table_path} \
        --i-phylogeny {rooted_tree_path} \
        --p-metric weighted_unifrac \
        --o-distance-matrix {output_dir / 'diversity' / 'beta_weighted_unifrac.qza'}
    """
    run_command(cmd, log_file)
    
    # β Diversity group significance
    beta_group_significance_dir = output_dir / 'diversity' / 'beta_group_significance'
    beta_group_significance_dir.mkdir(exist_ok=True)
    
    for dist_file in output_dir.glob('diversity/beta_*.qza'):
        metric_name = dist_file.stem.replace('beta_', '')
        print(f"  → {metric_name}")
        
        # PCoA
        pcoa_path = output_dir / 'diversity' / 'pcoa' / f'{metric_name}_pcoa.qza'
        (output_dir / 'diversity' / 'pcoa').mkdir(exist_ok=True)
        
        cmd = f"""
        qiime diversity pcoa \
            --i-distance-matrix {dist_file} \
            --o-pcoa {pcoa_path}
        """
        run_command(cmd, log_file)
        
        # Emperor PCoA plot
        emperor_path = output_dir / 'diversity' / 'pcoa' / f'{metric_name}_emperor.qzv'
        cmd = f"""
        qiime emperor plot \
            --i-pcoa {pcoa_path} \
            --m-metadata-file {args.metadata} \
            --o-visualization {emperor_path}
        """
        run_command(cmd, log_file)
        
        # PERMANOVA (if grouping column exists in metadata)
        # This is a placeholder - actual grouping column depends on metadata
        permanova_path = beta_group_significance_dir / f'{metric_name}_permanova.qzv'
        cmd = f"""
        qiime diversity beta-group-significance \
            --i-distance-matrix {dist_file} \
            --m-metadata-file {args.metadata} \
            --p-method permanova \
            --p-permutations {args.p_permutations} \
            --o-visualization {permanova_path}
        """
        run_command(cmd, log_file)
    
    # =========================================================================
    # STEP 6: Taxonomy Bar Plot
    # =========================================================================
    print("\n" + "="*60)
    print("STEP 6: Taxonomy Visualization")
    print("="*60)
    
    cmd = f"""
    qiime taxa barplot \
        --i-table {table_path} \
        --i-taxonomy {taxonomy_path} \
        --m-metadata-file {args.metadata} \
        --o-visualization {output_dir / 'visualization' / 'taxa_barplot.qzv'}
    """
    run_command(cmd, log_file)
    
    # Taxonomic aggregation at each level
    for level in args.taxonomy_levels:
        level_dir = output_dir / 'taxonomy' / f'level_{level}'
        level_dir.mkdir(exist_ok=True)
        
        cmd = f"""
        qiime taxa collapse \
            --i-table {table_path} \
            --i-taxonomy {taxonomy_path} \
            --p-level {level} \
            --o-collapsed-table {level_dir / f'table_level_{level}.qza'}
        """
        run_command(cmd, log_file)
        
        cmd = f"""
        qiime taxa barplot \
            --i-table {level_dir / f'table_level_{level}.qza'} \
            --i-taxonomy {taxonomy_path} \
            --m-metadata-file {args.metadata} \
            --o-visualization {level_dir / f'taxa_barplot_level_{level}.qzv'}
        """
        run_command(cmd, log_file)
    
    # =========================================================================
    # STEP 7: Rarefaction Curve
    # =========================================================================
    print("\n" + "="*60)
    print("STEP 7: Rarefaction Curves")
    print("="*60)
    
    cmd = f"""
    qiime diversity alpha-rarefaction \
        --i-table {table_path} \
        --i-phylogeny {rooted_tree_path} \
        --m-metadata-file {args.metadata} \
        --p-max-depth {args.p_sampling_depth} \
        --p-steps 20 \
        --o-visualization {output_dir / 'diversity' / 'alpha_rarefaction.qzv'}
    """
    run_command(cmd, log_file)
    
    # =========================================================================
    # STEP 8: Export results to tabular format
    # =========================================================================
    print("\n" + "="*60)
    print("STEP 8: Exporting results to tabular format")
    print("="*60)
    
    # Export feature table as biom
    cmd = f"""
    qiime tools export \
        --input-path {table_path} \
        --output-path {output_dir / 'export' / 'feature_table'}
    """
    run_command(cmd, log_file)
    
    # Export tree as newick
    cmd = f"""
    qiime tools export \
        --input-path {rooted_tree_path} \
        --output-path {output_dir / 'export' / 'tree'}
    """
    run_command(cmd, log_file)
    
    # Export taxonomy as TSV
    cmd = f"""
    qiime tools export \
        --input-path {taxonomy_path} \
        --output-path {output_dir / 'export' / 'taxonomy'}
    """
    run_command(cmd, log_file)
    
    # Convert biom to TSV
    biom_file = output_dir / 'export' / 'feature_table' / 'feature-table.biom'
    if biom_file.exists():
        cmd = f"""
        biom convert \
            -i {biom_file} \
            -o {output_dir / 'export' / 'feature_table' / 'feature-table.tsv'} \
            --to-tsv
        """
        run_command(cmd, log_file)
    
    # =========================================================================
    # Summary
    # =========================================================================
    print("\n" + "="*60)
    print("✅ Pipeline completed successfully!")
    print("="*60)
    print(f"\n📁 Output directory: {output_dir}")
    print("\n📊 Key output files:")
    print(f"   • DADA2 stats: {output_dir / 'dada2' / 'dada2_stats.qzv'}")
    print(f"   • Feature table: {table_path}")
    print(f"   • Taxonomy: {taxonomy_path}")
    print(f"   • Rooted tree: {rooted_tree_path}")
    print(f"   • α diversity results: {output_dir / 'diversity' / 'alpha_'}")
    print(f"   • β diversity results: {output_dir / 'diversity' / 'beta_'}")
    print(f"   • PCoA plots: {output_dir / 'diversity' / 'pcoa'}")
    print(f"   • Taxonomy barplot: {output_dir / 'visualization' / 'taxa_barplot.qzv'}")
    print(f"   • Rarefaction curve: {output_dir / 'diversity' / 'alpha_rarefaction.qzv'}")
    
    print("\n🖥️  View visualizations with QIIME2 View:")
    print("   https://view.qiime2.org/")
    print("   Or: qiime tools view <file.qzv>")
    
    print(f"\n⏱️  Completed at: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")


if __name__ == '__main__':
    main()
