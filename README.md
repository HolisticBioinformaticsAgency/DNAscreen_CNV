# DNAscreen_CNV

[DNA Screen](https://www.nature.com/articles/s44360-025-00020-x) was a population genomic screening study [1]. It sequenced 10,263 participants with a nine-gene targeted short-read panel covering Hereditary Breast and Ovarian Cancer (*BRCA1*, *BRCA2*, *PALB2*), Lynch syndrome (*MLH1*, *MSH2*, *MSH6*) and Familial Hypercholesterolaemia (*LDLR*, *APOB*, *PCSK9*). This repository holds the code used to detect germline CNVs in the 9,012 BAMs from participants who consented to extended research use, and to resolve their breakpoints with targeted long-read sequencing.

> **Releases.** `v1.1-genomebiology` is the version described in the manuscript and is laid out below. `v1.0-thesis` is the earlier version cited in the PhD thesis (Law, Monash University, 2026), organised by thesis aim (`Aim_1_scripts/`–`Aim_3_scripts/`). See [CHANGELOG.md](CHANGELOG.md) for the differences.

## Repository layout

Folders follow the order of the manuscript's Methods.

| Folder | Methods subsection | Figures / tables |
|---|---|---|
| [`vscnv_calling/`](vscnv_calling/) | Read-depth-based CNV calling with VS-CNV | Fig 1 |
| [`outlier_detection/`](outlier_detection/) | Outlier BAM detection | — |
| [`simulations/`](simulations/) | Simulation-based threshold determination | — |
| [`acgh_validation/`](acgh_validation/) | Selection of candidates and orthogonal validation by aCGH | Fig 1, Table S1 |
| [`caller_benchmarking/`](caller_benchmarking/) | Benchmarking of germline CNV callers | Fig 2 |
| [`cnv_framework/`](cnv_framework/) | An optimised per-run, multi-caller detection framework | Fig 3 |
| [`long_read_processing/`](long_read_processing/) | Targeted long-read sequencing | — |
| [`breakpoint_resolution/`](breakpoint_resolution/) | Manual breakpoint resolution | Fig 4, Fig 5, Table 1, Fig S1, Fig S2 |
| [`figures/`](figures/) | — | Fig 1–4 |

---

### `vscnv_calling/`

VS-CNV (VarSeq v2.6.0) was run per sequencing run on all 9,012 BAMs at "Very High Sensitivity". Calling was done in the VarSeq GUI, so the scripts here process its exports.

| Script | Step |
|---|---|
| [`summarise_CNVs.ipynb`](vscnv_calling/summarise_CNVs.ipynb) | Collate VS-CNV CNV- and BAM-level exports into a per-BAM, per-CNV table |
| [`master_processing_real_data.R`](vscnv_calling/master_processing_real_data.R) | Raw p < 0.05 filter, Benjamini–Hochberg adjustment, metric distributions |
| [`z_score_rr_scatter_plot.R`](vscnv_calling/z_score_rr_scatter_plot.R) | Z-score vs read-ratio scatter plot of retained calls |
| [`summary_of_cnv_calls.R`](vscnv_calling/summary_of_cnv_calls.R), [`functions_for_processing_sim_real_calls.R`](vscnv_calling/functions_for_processing_sim_real_calls.R) | Call summaries; helpers shared with `simulations/` |

### `outlier_detection/`

| Script | Step |
|---|---|
| [`correlation_matrix.R`](outlier_detection/correlation_matrix.R) | RPKM-normalised exon read depth → pairwise Pearson correlation within each run → MDS of 1 − *r* |
| [`automated_outlier_detection.R`](outlier_detection/automated_outlier_detection.R) | DBSCAN (minPts = 5, run-specific ε from the 5th-nearest-neighbour distance elbow); flagged BAMs are excluded downstream |
| [`summary_of_samples.R`](outlier_detection/summary_of_samples.R) | Distribution of CNV calls per BAM |

### `simulations/`

| Folder / script | Step |
|---|---|
| [`run_selection/`](simulations/run_selection/) | Exon read depths via ExomeDepth `getBamCounts` (`iterate_RD_all_runs.R`); PCA of normalised read depth (`PCA_RD_BAMS_diff_runs_gradient.R`); K-means (Hartigan–Wong) on per-run mean PC1/PC2, then two runs nearest each centroid (`mean_pca_find_distinct_runs.R`) |
| [`clinvar_spike_in/`](simulations/clinvar_spike_in/) | Spike-in of 621 ClinVar P/LP CNVs at CN = 1 or CN = 3 by read up/down-sampling with samtools/bedtools. Entry points are `simulation_multiregion_master_clinvar.sh` and `simulation_multiregion_missed_master_clinvar.sh` (re-simulation of missed events in a different BAM) |
| [`analysis/collating_sim_CNV_clinvar.ipynb`](simulations/analysis/collating_sim_CNV_clinvar.ipynb) | Match VS-CNV calls on simulated BAMs to the simulated regions (≥ 1 bp overlap); compute recall |
| [`analysis/master_processing_clinvar_sims.R`](simulations/analysis/master_processing_clinvar_sims.R), [`clinvar_cnvs_exon_percentage_overlap_analysis.R`](simulations/analysis/clinvar_cnvs_exon_percentage_overlap_analysis.R) | Recall summaries; exonic overlap of missed vs recalled CNVs |
| [`analysis/clinvar_naive_cnvs_volcano_plots.R`](simulations/analysis/clinvar_naive_cnvs_volcano_plots.R) | Min/max z-score and read ratio of recalled simulated CNVs, applied as filtering thresholds to the real VS-CNV calls |

The ClinVar input BEDs (`clinvar_plp_cn1.bed`, `clinvar_plp_cn3.bed`) are not included.

### `acgh_validation/`

| Script | Step |
|---|---|
| [`compare_metrics_with_acgh_confirmation.R`](acgh_validation/compare_metrics_with_acgh_confirmation.R) | Selection of calls sent for aCGH; z-score vs read-ratio scatter of aCGH-confirmed, unsupported and inconclusive calls with threshold annotations; AUROC of each metric (Fig 1) |

Array design, hybridisation and interpretation in Agilent CytoGenomics v5.4 were done outside this repository.

### `caller_benchmarking/`

[`CNVbenchmarkeR2/`](caller_benchmarking/CNVbenchmarkeR2/) is a modified copy of [CNVbenchmarkeR2](https://github.com/jpuntomarcos/CNVbenchmarkeR2) (Munté et al. [2]). Wrappers and default parameters for the eleven benchmarked callers are in [`tools/`](caller_benchmarking/CNVbenchmarkeR2/tools/): ClearCNV, GATK-gCNV (`germlineCNVcaller`), Atlas-CNV, Cobalt, ClinCNV, CNVkit, VisCap, DECoN, panelcn.MOPS, ExomeDepth and CODEX2. Run it with `runBenchmark.sh` / `runBenchmark.R`, configured through `datasets.yaml` and `tools.yaml`.

> **Note on CoNVaDING.** CoNVaDING is part of the upstream CNVbenchmarkeR2 framework but was dropped from this benchmark. Its Perl-based implementation and legacy dependencies caused unresolved conflicts within the high-performance computing (HPC) environment. Its wrapper has been removed; `convading: false` stays in `tools.yaml` because `runBenchmark.R` reads that key.

| Script in [`analysis/`](caller_benchmarking/analysis/) | Step |
|---|---|
| [`generate_all_sample_validated_results.R`](caller_benchmarking/analysis/generate_all_sample_validated_results.R) | Build the aCGH truth-set file used as CNVbenchmarkeR2's validated results (`examples/final_validated_run_val_samples.tsv`). The file itself contains participant IDs and results, so it is not distributed |
| [`assign_acgh_concordance_and_check_nonvs_cnv.R`](caller_benchmarking/analysis/assign_acgh_concordance_and_check_nonvs_cnv.R) | Classify each caller's calls as true/false positive (≥ 50% of called exons overlapping an aCGH-confirmed CNV by ≥ 20% of exon length) |
| [`overlap_calls_from_tools_and_vscnv.R`](caller_benchmarking/analysis/overlap_calls_from_tools_and_vscnv.R) | Harmonise output tables from all callers (including per-run and validation-set VS-CNV calls), annotate genes, and overlap with aCGH-confirmed CNVs |
| [`check_cnvcalls_from_failed_samples.R`](caller_benchmarking/analysis/check_cnvcalls_from_failed_samples.R) | Flag per-run DECoN and ClearCNV calls made in samples that failed sequencing QC |
| [`jitter_plot.R`](caller_benchmarking/analysis/jitter_plot.R) | Z-scaled confidence metrics per caller; recall and precision with 95% Wilson CIs (Fig 2) |
| [`util_functions_for_tool_cnvcalls.R`](caller_benchmarking/analysis/util_functions_for_tool_cnvcalls.R) | Shared helpers |

### `cnv_framework/`

A Nextflow DSL2 pipeline ([`main.nf`](cnv_framework/main.nf), [`nextflow.config`](cnv_framework/nextflow.config)) that runs the framework on each sequencing run:

1. Outlier BAM removal (ExomeDepth counts → RPKM correlation → MDS → DBSCAN)
2. Per-run CNV calling with DECoN and ClearCNV, using default parameters ([`decon/decon_params_nf.yaml`](cnv_framework/decon/decon_params_nf.yaml), [`clearCNV/clearCNV_params_nf.yaml`](cnv_framework/clearCNV/clearCNV_params_nf.yaml))
3. Preliminary filter: DECoN Bayes factor ≥ 10; mean read depth ≥ 100 for single-exon calls
4. Caller concordance: calls sharing ≥ 50% of exons are high confidence; the rest go to step 5
5. Read-depth, read-ratio and VAF decision tree for single-caller calls (Fig 3)

All thresholds are parameters in `nextflow.config`. Usage, samplesheet format and outputs are in the [pipeline README](cnv_framework/README.md). [`scripts/`](cnv_framework/scripts/) holds the stand-alone analyses behind the framework design: the DECoN/ClearCNV Venn diagram (`per_run_decon_clearcnv_venn.R`), true- vs false-positive read depth, read ratio and VAF (`optimized_framework_calls.R`), and per-call read-ratio/VAF plots (`plot_rr_with_vaf.R`).

### `long_read_processing/`

| Folder | Step |
|---|---|
| [`ont/round1/`](long_read_processing/ont/round1/), [`ont/round2/`](long_read_processing/ont/round2/) | ONT POD5 → Dorado v1.2.0 basecalling, demultiplexing (custom barcodes, both ends) and GRCh38 alignment; read-group tagging; deduplication and read filtering (Q ≥ 10, MAPQ ≥ 20; `dedup_clean_from_coordsorted.sh`); QC (`multiqc.sh`, `per_barcode_hsmetrics.sh`, `summary_hsmetrics.R`). Two sequencing rounds; `round2/sync_remaining_pod5.sh` fetches the second batch of POD5s. |
| [`pacbio/`](long_read_processing/pacbio/) | PacBio HiFiTargetEnrichment Snakemake workflow (lima → pbmarkdups → pbmm2), then FASTQ conversion and realignment to GRCh38 with minimap2 (`minimap2_align.sh`) so that deletion-spanning alignments are not missed. QC: `multiqc.sh`, `hsmetrics.sh`, `percentage_covered.sh`. See its [README](long_read_processing/pacbio/README.MD). |

### `breakpoint_resolution/`

Breakpoints were resolved by manually inspecting split reads in IGV. The procedure and the scripts for the junction figures and long-read checks are described in [`breakpoint_resolution/README.md`](breakpoint_resolution/README.md).

### `figures/`

Python scripts that draw Figures 1–4 of the manuscript: `figure1.py <VS-CNV call table> <out stem> <Table S1 csv>`, `figure2.py <caller call table> <aCGH truth table> <out stem>`, `figure3.py <out stem>`, `figure4.py <out stem>`.

---

## Main software

| Tool | Version | Used in |
|---|---|---|
| VarSeq / VS-CNV | 2.6.0 | `vscnv_calling/`, benchmarking |
| R | 4.2.3 | most analyses |
| Python | 3.9.23 | `vscnv_calling/`, `simulations/` |
| samtools / bedtools | 1.19.3 / 2.31.1 | simulations, long-read filtering |
| ExomeDepth | 1.1.17 | read counts, benchmarking |
| dbscan (R) | 1.2 | outlier detection |
| CNVbenchmarkeR2 | modified copy | benchmarking |
| ClearCNV / GATK-gCNV / Atlas-CNV / Cobalt / ClinCNV / CNVkit / VisCap / DECoN / panelcn.MOPS / CODEX2 | 0.306 / 4.6.1.0 / v0 / 0.7.3 / 1.18.3 / 0.9.9 / 0.8 / 2.0.1 / 1.26.0 / 1.3.0 | benchmarking |
| Nextflow | 24.04.3 (DSL2) | `cnv_framework/` |
| Dorado | 1.2.0 | ONT processing |
| lima / pbmarkdups / pbmm2 / minimap2 | 2.7.1 / 1.2.0 / 1.17.0 / 2.28 | PacBio processing |
| MultiQC / Picard | 1.23 / 2.19.0 | long-read QC |
| IGV | 2.19.8 | breakpoint resolution |

Most scripts were written for SLURM on the Monash M3 HPC cluster and contain hard-coded or placeholder (`/path/to/...`) paths that need editing before use elsewhere. Participant data, including sample IDs and truth-set tables, are not included; see the manuscript's *Availability of data and materials* statement. Participant identifiers in code comments have been redacted (`DNSxxxxxx`).

## References

1. Lacaze P, Tiller J, Brotchie A, Nguyen-Dumont T, Steen J, Belluoccio D, *et al.* Feasibility and outcomes of the DNA Screen nationwide adult genomic screening pilot. *Nature Health* 2026;1(1):90–98. https://doi.org/10.1038/s44360-025-00020-x
2. Munté E, Roca C, Del Valle J, Feliubadaló L, Pineda M, Gel B, *et al.* Detection of germline CNVs from gene panel data: benchmarking the state of the art. *Briefings in Bioinformatics* 2025;26(1):bbae645. https://doi.org/10.1093/bib/bbae645

## Citation

If you use this code, please cite the manuscript and the archived release (see [CITATION.cff](CITATION.cff)).

## License

See [LICENSE](LICENSE). The bundled CNVbenchmarkeR2 and PacBio HiFiTargetEnrichment workflows keep their original licenses.
