#!/bin/bash
#SBATCH --job-name=cpg_gsea_plots
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=logs/cpg_gsea_plots_%j.out
#SBATCH --error=logs/cpg_gsea_plots_%j.err

set -euo pipefail

PROJECT_DIR="${PROJECT_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}"
ROOT_DIR="results/rnaseq_cpg_deseq2"
OUT_DIR="${ROOT_DIR}/plots_publication"

cd "$PROJECT_DIR"
mkdir -p logs "$OUT_DIR"

module purge
module load R/4.4.3

Rscript --vanilla R/04_make_gsea_module_publication_plots.R \
  --root "$ROOT_DIR" \
  --outdir "$OUT_DIR"
