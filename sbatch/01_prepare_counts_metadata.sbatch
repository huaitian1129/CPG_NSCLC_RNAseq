#!/usr/bin/env bash
#SBATCH --job-name=cpg_prepare_rnaseq
#SBATCH --cpus-per-task=4
#SBATCH --partition=norm
#SBATCH --mem=32G
#SBATCH --time=08:00:00
#SBATCH --gres=lscratch:50
#SBATCH --output=logs/cpg_prepare_rnaseq_%j.out
#SBATCH --error=logs/cpg_prepare_rnaseq_%j.err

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
mkdir -p logs results/rnaseq_cpg_deseq2 inputs/rnaseq

Rscript --vanilla R/00_build_inputs.R \
  --expr_xlsx "${EXPR_XLSX:-MASTER_RNA_SEQ.xlsx}" \
  --meta_xlsx "${META_XLSX:-UMD_Lung_NexGenList.xlsx}" \
  --outdir inputs/rnaseq

Rscript --vanilla R/01_prepare_counts_metadata.R \
  --project_dir "$PROJECT_DIR" \
  --expr auto \
  --meta auto \
  --outdir results/rnaseq_cpg_deseq2 \
  --sample_col GENEID \
  --tissue_col 'T/NT' \
  --cpg_col NCP \
  --smoking_col 'SMOKING (0= NSK, 1 = FORMER 2 = CURRENT)' \
  --stage_col Stage \
  --project_col 'Project ID' \
  --gene_id_col gene_id \
  --gene_symbol_col auto \
  --round_method round \
  --write_integer_tsv TRUE
