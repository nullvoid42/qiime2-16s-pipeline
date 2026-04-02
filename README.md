# QIIME2 16S rRNA α/β Diversity Analysis Pipeline

> 🔬 A complete, production-ready pipeline for 16S rRNA amplicon analysis using QIIME2
>
> **Author**: GavinClaw 🦞  
> **Date**: 2026-04-02  
> **For**: Omics Case Study Week - Day 6

## 📋 Overview

This pipeline performs comprehensive 16S rRNA amplicon analysis including:

| Step | Description | Key Output |
|------|-------------|------------|
| 1 | **Data Import** | Demultiplexed sequences → QIIME2 artifact |
| 2 | **DADA2 Denoising** | ASV table, representative sequences | 
| 3 | **Taxonomy Classification** | SILVA/Greengenes2 classification |
| 4 | **Phylogenetic Tree** | Rooted tree for UniFrac distances |
| 5 | **α Diversity** | Shannon, Observed ASVs, Faith's PD, Chao1, Evenness |
| 6 | **β Diversity** | Bray-Curtis, Jaccard, UniFrac distances |
| 7 | **Statistical Tests** | PERMANOVA, ANOSIM |
| 8 | **Visualization** | PCoA plots, rarefaction curves, taxonomy barplots |

## 🎯 α/β Diversity Metrics Explained

### α Diversity (Within-Sample Diversity)

| Metric | What it measures | Range | Interpretation |
|--------|-----------------|-------|----------------|
| **Shannon (H')** | Entropy/information content | 0-∞ | Higher = more diverse |
| **Observed ASVs** | Count of unique features | 0-∞ | Raw richness |
| **Faith's PD** | Phylogenetic diversity | 0-∞ | Incorporates evolutionary branch lengths |
| **Chao1** | Extrapolated richness | 0-∞ | Estimates true species richness |
| **Pielou's Evenness** | Distribution uniformity | 0-1 | Higher = more even distribution |

### β Diversity (Between-Sample Diversity)

| Metric | Measures | Range | Sensitive to |
|--------|----------|-------|--------------|
| **Bray-Curtis** | Abundance-weighted dissimilarity | 0-1 | Abundance changes |
| **Jaccard** | Presence/absence dissimilarity | 0-1 | Only presence/absence |
| **Unweighted UniFrac** | Phylogenetic presence/absence | 0-1 | Only phylogeny, ignores abundance |
| **Weighted UniFrac** | Phylogenetic abundance-weighted | 0-1 | Both phylogeny AND abundance |

## 🛠️ Installation

### Option 1: Conda (Recommended)

```bash
# Create QIIME2 environment
conda env create -n qiime2 -c qiime2 qiime2

# Activate
conda activate qiime2

# Verify
qiime --version
```

### Option 2: Micromamba (Faster)

```bash
micromamba create -n qiime2 -c qiime2 qiime2
micromamba activate qiime2
```

### Option 3: Download Example Data Only (No QIIME2)

```bash
# If you just want to see the example outputs/data
./run_qiime2_16s_pipeline.py --download-example
```

## 📥 Download Example Data (QIIME2 Moving Pictures)

The pipeline can automatically download the classic QIIME2 Moving Pictures tutorial dataset:

```bash
# This will download:
# - 16S rRNA paired-end sequences (gut + tongue samples)
# - Sample metadata
# - Pre-computed results for comparison
```

**Dataset Info:**
- **Source**: Human microbiome project
- **Samples**: 4 subjects, 2 body sites (gut, tongue)
- **Sequencer**: Illumina MiSeq
- **Region**: 16S V4 (341F-806R)
- **Publication**: Caporaso et al., mBio 2013

## 🚀 Quick Start

### 1. Prepare your data

**Paired-end data structure:**
```
input_dir/
├── sample1_forward.fastq.gz
├── sample1_reverse.fastq.gz
├── sample2_forward.fastq.gz
├── sample2_reverse.fastq.gz
└── ...
```

**Metadata file (TSV):**
```tsv
sample-id	body-site	subject	days_since_epoch
L10S		gut		1		2023
L10S		tongue	1		2023
L11S		gut		2		2023
...
```

### 2. Run the pipeline

```bash
# Paired-end data
python run_qiime2_16s_pipeline.py \
    --input-dir data/paired-end-seqs \
    --metadata data/metadata.tsv \
    --output-dir results \
    --trunc-len-f 200 \
    --trunc-len-r 200 \
    --p-sampling-depth 1000

# Single-end data
python run_qiime2_16s_pipeline.py \
    --input-dir data/single-end-seqs \
    --metadata data/metadata.tsv \
    --output-dir results \
    --p-trunc-len 200 \
    --p-sanning-depth 1000 \
    --single-end
```

### 3. View results

```bash
# All results are in .qzv format (QIIME2 visualizations)
# View online at: https://view.qiime2.org/

# Or view locally (requires Jupyter)
qiime tools view results/diversity/alpha_rarefaction.qzv
qiime tools view results/diversity/pcoa/bray_curtis_emperor.qzv
qiime tools view results/visualization/taxa_barplot.qzv
```

## 📊 Pipeline Output Structure

```
results/
├── dada2/
│   ├── demux.qza                    # Imported demux sequences
│   ├── table.qza                    # Feature table (ASV counts)
│   ├── rep_seqs.qza                # Representative sequences
│   ├── dada2_stats.qza             # DADA2 denoising statistics
│   ├── table_summary.qzv           # Feature table overview
│   └── table_relative.qza          # Relative abundance table
├── taxonomy/
│   ├── taxonomy.qza                # Taxonomy assignments
│   ├── taxonomy.qzv                # Taxonomy visualization
│   └── level_{1-7}/               # Collapsed tables per level
├── tree/
│   ├── aligned_rep_seqs.qza        # MAFFT alignment
│   ├── masked_aligned.qza          # Masked alignment
│   ├── unrooted_tree.qza           # FastTree unrooted tree
│   └── rooted_tree.qza            # Midpoint-rooted tree
├── diversity/
│   ├── core_metrics/              # Core metrics results
│   ├── alpha_*.qza                # Individual α diversity metrics
│   ├── beta_*.qza                 # β diversity distance matrices
│   ├── pcoa/                      # PCoA results + Emperor plots
│   ├── alpha_group_significance/  # α diversity stats
│   ├── beta_group_significance/   # PERMANOVA results
│   └── alpha_rarefaction.qzv      # Rarefaction curves
├── visualization/
│   └── taxa_barplot.qzv           # Taxonomy bar plots
└── export/                        # Exported tabular files
    ├── feature_table/
    ├── taxonomy/
    └── tree/
```

## 🔧 Advanced Options

### Custom Diversity Metrics

```bash
# α diversity only
python run_qiime2_16s_pipeline.py \
    ... \
    --p-metrics shannon observed_features faith_pd

# β diversity only  
python run_qiime2_16s_pipeline.py \
    ... \
    --p-biom-metrics bray_curtis jaccard unweighted_unifrac weighted_unifrac
```

### Custom Sampling Depth

```bash
# For low-biomass samples, use lower depth
python run_qiime2_16s_pipeline.py \
    ... \
    --p-sampling-depth 500

# Check your table summary to decide
qiime feature-table summarize --i-table results/dada2/table.qza
```

### Alternative Taxonomy Classifiers

```bash
# SILVA 138 (default, 99% OTUs)
# Download from: https://data.qiime2.org/2024.2/common/silva-138-99-nb-classifier.qza

# Greengenes2 13.8
# Download from: https://data.qiime2.org/2024.2/common/gg-13-8-99-nb-classifier.qza

python run_qiime2_16s_pipeline.py \
    ... \
    --taxonomy-classifier /path/to/classifier.qza
```

### Statistical Significance Testing

```bash
# With pairwise comparisons
python run_qiime2_16s_pipeline.py \
    ... \
    --p-permutations 999 \
    --p-pairwise
```

## 📈 Interpreting Results

### α Diversity Boxplots

- **X-axis**: Grouping variable (e.g., body site, treatment)
- **Y-axis**: Diversity metric value
- **Statistical test**: Kruskal-Wallis (groups >2) or Mann-Whitney (2 groups)
- **p < 0.05**: Significant difference between groups

### β Diversity PCoA Plots

- **Points**: Samples
- **Colors**: Grouping variable
- **Axes**: PC1, PC2 (with % variance explained)
- **Ellipses**: Group centroids (95% CI)
- **PERMANOVA p < 0.05**: Significant difference between groups

### Taxonomy Bar Plots

- **X-axis**: Samples (sorted by group)
- **Y-axis**: Relative abundance
- **Colors**: Taxonomic levels (Phylum → Species)
- **Use**: Identify dominant taxa across groups

## 🔍 Troubleshooting

### "DADA2 errors with paired-end reads"

Check quality profiles with:
```bash
qiime demux summarize --i-data results/dada2/demux.qza
```

If quality drops early, increase truncation:
```bash
--trunc-len-f 150 --trunc-len-r 150
```

### "Not enough sequences after filtering"

- Lower `--p-sampling-depth` to minimum across samples
- Check DADA2 stats: `qiime tools view results/dada2/dada2_stats.qzv`
- Consider paired-end read truncation settings

### "Classifier not found"

Download classifiers:
```bash
# SILVA 138 (99% OTUs, ~3GB)
curl -sL "https://data.qiime2.org/2024.2/common/silva-138-99-nb-classifier.qza" -o silva-138-99-nb-classifier.qza
```

## 📚 References

- Caporaso JG, et al. (2011). QIIME allows analysis of high-throughput community sequencing data. Nature Methods.
- Bolyen E, et al. (2019). Reproducible, interactive, scalable and extensible microbiome data science using QIIME 2. Nature Biotechnology.
- Callahan BJ, et al. (2016). DADA2: High-resolution sample inference from Illumina amplicon data. Nature Methods.
- Bokulich NA, et al. (2013). Quality-filtering vastly improves diversity estimates from Illumina amplicon sequencing. Nature Methods.

## 📄 License

MIT License - See LICENSE file

---

🦞 **Author**: GavinClaw  
📧 **Contact**: @gavinz99  
📅 **Date**: 2026-04-02
