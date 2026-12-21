#!/usr/bin/env bash
#SBATCH --job-name=cpg_deseq2_cpg
#SBATCH --cpus-per-task=8
#SBATCH --partition=norm
#SBATCH --mem=96G
#SBATCH --time=24:00:00
#SBATCH --gres=lscratch:100
#SBATCH --output=logs/cpg_deseq2_cpg_%j.out
#SBATCH --error=logs/cpg_deseq2_cpg_%j.err

set -euo pipefail

module purge
module load R/4.4.3

export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK}
export MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK}
export OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK}

# Optional: point R to a custom package library, e.g.
# export R_LIBS_USER=/path/to/R/library

if [ -d "/lscratch/${SLURM_JOB_ID}" ]; then export TMPDIR="/lscratch/${SLURM_JOB_ID}"; fi

PROJECT_DIR="${PROJECT_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}"
cd "$PROJECT_DIR"
mkdir -p logs results/rnaseq_cpg_deseq2

Rscript --vanilla R/02_run_deseq2_cpg_analysis.R \
  --project_dir "$PROJECT_DIR" \
  --prep_dir results/rnaseq_cpg_deseq2/00_prepared \
  --outdir results/rnaseq_cpg_deseq2 \
  --sample_col GENEID \
  --min_count 10 \
  --min_samples 3 \
  --min_group_n 3 \
  --run_gsea TRUE \
  --make_plots TRUE \
  --seed 2026

Rscript --vanilla R/03_collect_key_results.R \
  --project_dir "$PROJECT_DIR" \
  --result_dir results/rnaseq_cpg_deseq2 \
  --outdir results/rnaseq_cpg_deseq2/final_summary
