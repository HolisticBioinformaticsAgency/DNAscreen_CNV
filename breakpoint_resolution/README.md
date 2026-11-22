# Manual breakpoint resolution

Breakpoints were resolved by hand in IGV. This folder records the procedure from the manuscript's Methods
(*Manual breakpoint resolution*), which produced Table 1, and holds the scripts for the junction figures and
the long-read checks.

Inputs: the filtered ONT BAMs from [`../long_read_processing/`](../long_read_processing/).

1. Load the BAMs into Integrative Genomics Viewer (v2.19.8). Turn on **Link supplementary alignments** and sort
   reads by **start location** so that split reads line up at each candidate junction.
2. **Deletions:** look first for deletion-spanning alignments, i.e. reads with a `D` operation in the CIGAR
   string across the event. Where present, these are direct evidence of the deletion and its approximate
   breakpoints.
3. **Precise junction:** compare the soft-clipped sequence at each alignment boundary with the local
   reference at both predicted breakpoint loci.
4. **Microhomology:** where the two breakpoints share sequence, the aligner's soft-clip position is
   arbitrary within the microhomology. Use the reciprocal single-base mismatch patterns in the split reads to
   place the true biological junction.
5. **Duplications:** split reads joining the 3′ end of the duplicated segment to its 5′ end, in the same
   orientation, show that the duplication is tandem (for example, the *BRCA1* exon 12 duplication in Fig. 5).
6. Record the junction sequence and GRCh38 coordinates supported by the split reads, and check that technical
   replicate libraries agree (Table 1).

## Scripts

Replace `/path/to/ont` with the location of the deduplicated ONT BAMs before use.

| Script | Output |
|---|---|
| [`plot_cnv_junction.py`](plot_cnv_junction.py) | Junction figure and supporting-read counts for one CNV (Fig. 5; Additional file 1: Fig. S1). Run with `--help` for options. |
| [`scan_rejected.py`](scan_rejected.py) | Split-read scan of every ONT library at the eight calls not retained by the framework (Fig. 4). Usage: `scan_rejected.py <dir containing plot_cnv_junction.py>` |
| [`carrier_genotypes.py`](carrier_genotypes.py) | Genotype comparison between the two *BRCA1* exon 12 duplication carriers and between replicate libraries. Usage: `carrier_genotypes.py <MANE GFF3.gz>` |
| [`apob_logr_baf.py`](apob_logr_baf.py), [`plot_apob.py`](plot_apob.py) | Log2 depth ratio and BAF for the *APOB* whole-gene duplication (Additional file 1: Fig. S2). Usage: `apob_logr_baf.py <MANE GFF3.gz> <out.json>`, then `plot_apob.py <out.json> <MANE GFF3.gz> <out stem>` |
