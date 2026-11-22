# For each call not retained, count reads in every ONT library whose split alignments skip over (deletion)
# or jump back across (duplication) the called exons; also deletions of >= 300 bp kept inside one alignment.
import glob, sys, collections, pysam
sys.path.insert(0, sys.argv[1]); from plot_cnv_junction import alignments_of
calls = [("PCSK9 exons 3-12 del", "del", "chr1", 55046523, 55064852),
         ("BRCA2 exon 2 del", "del", "chr13", 32316422, 32316527),
         ("BRCA1 exon 21 del", "del", "chr17", 43049121, 43049194),
         ("PCSK9 exons 4-12 dup", "dup", "chr1", 55052278, 55064852),
         ("MSH2 exon 11 del", "del", "chr2", 47470965, 47471062),
         ("MLH1 exon 1 dup", "dup", "chr3", 36993518, 36993663)]
bams = sorted(glob.glob("/path/to/ont/*/bams_dedup_cleaned/barcode*_dedup.bam"))
for name, t, c, s, e in calls:
    per = {}
    for bam in bams:
        b = pysam.AlignmentFile(bam); joins = collections.Counter(); seen = set()
        for r in b.fetch(c, max(0, s - 20000), e + 20000):
            if r.is_secondary or r.is_supplementary or r.query_name in seen: continue
            seen.add(r.query_name)
            pos = r.reference_start + 1
            for op, L in r.cigartuples:
                if op == 2 and L >= 300 and pos <= e and pos + L - 1 >= s: joins[(round(pos - 1, -2), round(pos + L, -2))] += 1
                if op in (0, 2, 3, 7, 8): pos += L
            al = sorted([a for a in alignments_of(r) if a[0] == c], key=lambda a: a[4])
            for A, B in zip(al, al[1:]):
                if A[3] != B[3]: continue
                if (t == "del" and A[2] < s and B[1] > e and B[1] - A[2] > 300) or \
                   (t == "dup" and A[2] > e - 50 and B[1] < s + 50 and A[2] - B[1] > 300):
                    joins[(round(A[2], -2), round(B[1], -2))] += 1
        per[bam.split("/")[-1].split("_")[0]] = max(joins.values(), default=0)
    top = sorted(per.items(), key=lambda kv: -kv[1])[:3]
    print(f"{name:22} largest group of reads sharing one join, by library: {top}")
