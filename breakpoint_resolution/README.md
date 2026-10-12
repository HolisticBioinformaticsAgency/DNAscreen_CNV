# Manual breakpoint resolution

Breakpoints were resolved by hand in IGV, so this folder has no scripts. It records the procedure from the
manuscript's Methods (*Manual breakpoint resolution*), which produced Fig 4 and Table 1.

Inputs: the filtered ONT and PacBio BAMs from [`../long_read_processing/`](../long_read_processing/).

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
   orientation, show that the duplication is tandem (for example, the *BRCA1* exon 12 duplication in Fig 4).
6. Record the junction sequence and GRCh38 coordinates supported by the split reads, and check that ONT and
   PacBio agree (Table 1).
