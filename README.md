# CPG_NSCLC_RNAseq

Tumor RNA-seq analysis code for the manuscript on urinary 27-nor-5β-cholestane-3α,7α,12α,24R,25S-pentol glucuronide (CPG) in non-small cell lung cancer (submitted to *Biomarker Research*).

The scripts relate tumor gene expression to urinary CPG with DESeq2 and run gene-set enrichment (fgsea) on xenobiotic-metabolism, AhR/CYP, Nrf2 oxidative-stress, inflammatory and MSigDB Hallmark gene sets. They produce the data behind Supplementary Figures S3–S5.

## Data

- RNA-seq expected counts (RSEM): NCBI GEO [GSE344573](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE344573)
- Urinary CPG and clinical data: available from the corresponding author on reasonable request, subject to NCI/NIH data-sharing policies.

No data are included in this repository.

## Pipeline

| Step | Script | Purpose |
|---|---|---|
| 0 | `R/00_build_inputs.R` | Collapse RSEM expected counts to gene symbols (mean of duplicated symbols); subset RNA-seq sample metadata; write `inputs/rnaseq/*.rds` |
| 1 | `R/01_prepare_counts_metadata.R` | Match counts to metadata, round counts, define tissue type, smoking group and tumor CPG groups (median split among tumors) and z-scored CPG |
| 2 | `R/02_run_deseq2_cpg_analysis.R` | Filter genes (≥10 counts in ≥3 samples); DESeq2 for high vs low CPG tumors (`~ smoking_group + CPG_group`) and continuous CPG (`~ smoking_group + CPG_z`), using the first full-rank design from a candidate list; fgsea (minSize 5, maxSize 500, seed 2026) on the Wald statistic against curated and Hallmark gene sets; module scores (mean z-scored expression) |
| 3 | `R/03_collect_key_results.R` | Collect DESeq2/GSEA/module-score results into `final_summary/` |
| 4 | `R/04_make_gsea_module_publication_plots.R` | GSEA dot plots (Figures S3, S4) and AhR/CYP module score vs CPG (Figure S5) |
| – | `R/99_check_install_packages.R` | Install missing R packages |

Curated gene sets are defined in `R/02_run_deseq2_cpg_analysis.R` (`AHR_CYP_XENOBIOTIC_CORE`, `CYP1A1_CYP1B1_AHR_AXIS`, `XENOBIOTIC_PHASE_I_II`, `NRF2_OXIDATIVE_STRESS`, `TOBACCO_SMOKE_METABOLISM`, `INFLAMMATION_NFKB_CYTOKINE`, `DNA_DAMAGE_STRESS`, `EPITHELIAL_STRESS_KERATIN`). The genes used in each set are written to `results/rnaseq_cpg_deseq2/GSEA/pathway_gene_sets_used.tsv`.

## Usage

Run from the repository root with the expression and metadata spreadsheets available:

```bash
Rscript --vanilla R/00_build_inputs.R \
  --expr_xlsx MASTER_RNA_SEQ.xlsx --meta_xlsx UMD_Lung_NexGenList.xlsx --outdir inputs/rnaseq

Rscript --vanilla R/01_prepare_counts_metadata.R --project_dir . \
  --outdir results/rnaseq_cpg_deseq2 --sample_col GENEID --tissue_col 'T/NT' \
  --smoking_col 'SMOKING (0= NSK, 1 = FORMER 2 = CURRENT)' --stage_col Stage --project_col 'Project ID'

Rscript --vanilla R/02_run_deseq2_cpg_analysis.R --project_dir . \
  --prep_dir results/rnaseq_cpg_deseq2/00_prepared --outdir results/rnaseq_cpg_deseq2 --seed 2026

Rscript --vanilla R/03_collect_key_results.R --project_dir . \
  --result_dir results/rnaseq_cpg_deseq2 --outdir results/rnaseq_cpg_deseq2/final_summary

Rscript --vanilla R/04_make_gsea_module_publication_plots.R \
  --root results/rnaseq_cpg_deseq2 --outdir results/rnaseq_cpg_deseq2/plots_publication
```

On a Slurm cluster (written for NIH Biowulf), submit from the repository root:

```bash
mkdir -p logs
sbatch sbatch/01_prepare_counts_metadata.sbatch     # steps 0-1
sbatch sbatch/02_run_deseq2_cpg_analysis.sbatch     # steps 2-3
sbatch sbatch/04_make_gsea_module_publication_plots.sbatch
```

Key outputs:

- `results/rnaseq_cpg_deseq2/GSEA/tumors_highCPG_vs_lowCPG.GSEA_fgsea.tsv` (Figure S3)
- `results/rnaseq_cpg_deseq2/GSEA/tumors_continuous_CPG.GSEA_fgsea.tsv` (Figure S4)
- `results/rnaseq_cpg_deseq2/final_summary/`
- `results/rnaseq_cpg_deseq2/plots_publication/`

The metadata preparation script prefers the `CPG` heading and also accepts the
legacy `NCP` heading. Use `--cpg_col` to specify another heading.
When rerunning the updated pipeline, use a fresh results directory so summaries
and plots do not pick up both old and renamed analysis files.

## Software

R 4.4.3; DESeq2 1.46.0; fgsea 1.32.4; msigdbr 10.0.1; data.table 1.17.0; ggplot2 3.5.1; readxl 1.4.5.

## License

MIT, see `LICENSE`.
