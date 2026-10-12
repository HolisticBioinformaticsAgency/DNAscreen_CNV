# Changelog

## v1.1-genomebiology

Code as described in the manuscript. The repository is reorganised by the manuscript's Methods subsections
instead of thesis aims. Analyses that appear only in the thesis are removed here but remain available in
`v1.0-thesis`.

### Changed
- **New layout.** `Aim_1_scripts/`, `Aim_2_scripts/` and `Aim_3_scripts/` are replaced by `vscnv_calling/`,
  `outlier_detection/`, `simulations/`, `acgh_validation/`, `caller_benchmarking/`, `cnv_framework/`,
  `long_read_processing/` and `breakpoint_resolution/`. Files were moved with `git mv`, so their history is
  kept.
- **Pipeline renamed.** `Aim_2_scripts/Optimized_CNV_Detection_Pipeline/` is now `cnv_framework/`, with the
  same pipeline code and parameters.
- **Scripts relocated.** The CNVbenchmarkeR2 analysis scripts used for Fig 2 moved from
  `CNVbenchmarkeR2/Rscripts/` to `caller_benchmarking/analysis/`.
- **Duplicates removed.** `optimized_framework_calls.R`, `plot_rr_with_vaf.R` and
  `per_run_decon_clearcnv_venn.R` were kept only under `cnv_framework/scripts/`. The empty copy of
  `per_run_decon_clearcnv_venn.R` there was replaced by the full script.

### Privacy
- **Participant tables removed.** Four CNVbenchmarkeR2 truth-set tables that listed participant sample IDs with their CNV results were removed: `examples/final_validated_run31.tsv`, `final_validated_run_val_samples.tsv`, `validated_results_val_samples_ICR_format.tsv` and `validated_results_run31_ICR_format.tsv`.
- **Notebook outputs cleared.** Outputs were cleared from `summarise_CNVs.ipynb` and `collating_sim_CNV_clinvar.ipynb`.
- **IDs redacted.** Participant IDs in code comments and filters are replaced with `DNSxxxxxx`.
- **Paths replaced.** User- and cluster-specific absolute paths are replaced with `/path/to/...` placeholders.

### Removed (still in `v1.0-thesis`)
- Single-exon CNV simulations (`exon_sims/singleexon_sims/`, `collating_sim_CNV_singlereg.ipynb`,
  `master_processing_singleexon_sims.R`). The manuscript reports ClinVar simulations only.
- Long-read structural-variant caller comparison: Sniffles2, cuteSV, SVIM and DeBreak runs, the
  `compare_*_cnv.py` scripts, `master_table.py`, `SV_tool_recall_with_acgh.R`,
  `script_for_offset_plotting.R` and `breakpoint_uncertainty.R`. Also `check_supporting_reads.sh`.
- CoNVaDING wrapper (`tools/convading/`). CoNVaDING was not benchmarked because its Perl-based
  implementation and legacy dependencies caused unresolved conflicts within the HPC environment.
- Exploratory or superseded scripts:
  - `Rscripts/` variants (`*_hgsa.R`, `*_run31.R`, `*_perrun.R`, `*_val_run.R`, `*_archived.R`, violin,
    accuracy and read-ratio plots)
  - `runBenchmark_{orig,modified}.R`, `datasets_run31.yaml`
  - ClinVar `deprecated_scripts/` and `*_old.sh`
  - `per_exon_RD_distribution.R`
  - The PacBio `Snakefile_SLmapped` / `run_snakemake_SLmapped.sh` variant

### Added
- `CHANGELOG.md`, `CITATION.cff` and `breakpoint_resolution/README.md`.

## v1.0-thesis

Code as cited in the PhD thesis *Detection of Germline Copy Number Variation in a Small Targeted-Sequencing
Panel: Application for Population Genomic Screening* (Zhu Jun Law, Monash University, 2026). It is organised
by thesis aim (`Aim_1_scripts/`–`Aim_3_scripts/`).
