#!/bin/bash
# =============================================================================
# QIIME2 16S rRNA Pipeline Launcher
# =============================================================================
# Usage:
#   ./run_pipeline.sh --input-dir data/seqs --metadata data/metadata.tsv
# =============================================================================

set -e

# Default values
INPUT_DIR=""
METADATA=""
OUTPUT_DIR="results"
TRUNC_LEN_F=200
TRUNC_LEN_R=200
SAMPLING_DEPTH=1000
THREADS=4

# Parse arguments
while [[ $# -gt 0 ]]; do
    case $1 in
        -i|--input-dir)
            INPUT_DIR="$2"
            shift 2
            ;;
        -m|--metadata)
            METADATA="$2"
            shift 2
            ;;
        -o|--output-dir)
            OUTPUT_DIR="$2"
            shift 2
            ;;
        --trunc-len-f)
            TRUNC_LEN_F="$2"
            shift 2
            ;;
        --trunc-len-r)
            TRUNC_LEN_R="$2"
            shift 2
            ;;
        --sampling-depth)
            SAMPLING_DEPTH="$2"
            shift 2
            ;;
        -t|--threads)
            THREADS="$2"
            shift 2
            ;;
        -h|--help)
            echo "Usage: $0 --input-dir <dir> --metadata <file> [options]"
            echo ""
            echo "Options:"
            echo "  -i, --input-dir <dir>      Input directory with fastq files (required)"
            echo "  -m, --metadata <file>     Metadata TSV file (required)"
            echo "  -o, --output-dir <dir>    Output directory (default: results)"
            echo "  --trunc-len-f <int>        Truncation length forward (default: 200)"
            echo "  --trunc-len-r <int>        Truncation length reverse (default: 200)"
            echo "  --sampling-depth <int>    Rarefaction depth (default: 1000)"
            echo "  -t, --threads <int>       Number of threads (default: 4)"
            echo "  -h, --help                Show this help message"
            exit 0
            ;;
        *)
            echo "Unknown option: $1"
            exit 1
            ;;
    esac
done

# Check required arguments
if [ -z "$INPUT_DIR" ] || [ -z "$METADATA" ]; then
    echo "Error: --input-dir and --metadata are required"
    echo "Run '$0 --help' for usage"
    exit 1
fi

# Check if conda environment is active
if [ -z "$CONDA_DEFAULT_ENV" ]; then
    echo "⚠️  Warning: QIIME2 conda environment not detected."
    echo "   Please run: conda activate qiime2"
    echo "   Or: micromamba activate qiime2"
    echo ""
fi

echo "============================================"
echo "🔬 QIIME2 16S rRNA Pipeline"
echo "============================================"
echo "Input:   $INPUT_DIR"
echo "Metadata: $METADATA"
echo "Output:  $OUTPUT_DIR"
echo "Threads: $THREADS"
echo ""

# Run the pipeline
python run_qiime2_16s_pipeline.py \
    --input-dir "$INPUT_DIR" \
    --metadata "$METADATA" \
    --output-dir "$OUTPUT_DIR" \
    --trunc-len-f "$TRUNC_LEN_F" \
    --trimit-len-r "$TRUNC_LEN_R" \
    --p-sampling-depth "$SAMPLING_DEPTH" \
    --threads "$THREADS"

echo ""
echo "============================================"
echo "✅ Pipeline complete!"
echo "============================================"
echo "Results saved to: $OUTPUT_DIR"
echo ""
echo "View visualizations at: https://view.qiime2.org/"
