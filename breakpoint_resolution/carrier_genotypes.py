# Genotype agreement between ONT libraries over the panel genes: the two BRCA1 exon 12 carriers, and replicate libraries of one person.
import glob, gzip, sys, itertools
import numpy as np, pysam
GENES = ["BRCA1", "BRCA2", "PALB2", "MLH1", "MSH2", "MSH6", "APOB", "LDLR", "PCSK9"]
span = {}
with gzip.open(sys.argv[1], "rt") as f:
    for l in f:
        c = l.split("\t")
        if len(c) > 8 and c[2] == "gene":
            g = c[8].split("Name=")[1].split(";")[0] if "Name=" in c[8] else ""
            if g in GENES: span[g] = (c[0], int(c[3]), int(c[4]))
REFSEQ2CHR = {"NC_000017.11": "chr17", "NC_000013.11": "chr13", "NC_000016.10": "chr16", "NC_000003.12": "chr3",
              "NC_000002.12": "chr2", "NC_000019.10": "chr19", "NC_000001.11": "chr1"}
bams = {b.split("barcode")[-1][:4]: b for b in
        sorted(glob.glob("/path/to/ont/*/bams_dedup_cleaned/barcode*_dedup.bam"))}
libs = ["1008", "1101", "1102", "1003", "1100"]   # 1008+1101 = carrier 1, 1102 = carrier 2, 1003+1100 = one other person
geno = {k: {} for k in libs}
for g, (rs, a, b) in span.items():
    chrom = REFSEQ2CHR.get(rs, rs)
    cov = {}
    for k in libs:
        with pysam.AlignmentFile(bams[k]) as f:
            cov[k] = np.array(f.count_coverage(chrom, a - 1, b, quality_threshold=20))
    for i in range(b - a + 1):
        tot = {k: cov[k][:, i].sum() for k in libs}
        if min(tot.values()) < 30: continue
        allc = sum(cov[k][:, i] for k in libs)
        o = np.argsort(allc)[::-1]
        if allc[o[1]] / allc.sum() < 0.05: continue      # nobody carries a second allele
        gt = {}
        for k in libs:
            f2 = cov[k][o[1], i] / tot[k]
            gt[k] = 0 if f2 < 0.15 else 1 if 0.3 <= f2 <= 0.7 else 2 if f2 > 0.85 else None
        if None in gt.values(): continue
        for k in libs: geno[k][(chrom, a + i)] = gt[k]
def compare(x, y):
    sites = [p for p in geno[x] if geno[x][p] or geno[y][p]]
    diff = sum(geno[x][p] != geno[y][p] for p in sites)
    return len(sites), diff
for x, y, lab in [("1008", "1101", "carrier 1, two libraries"), ("1003", "1100", "another person, two libraries"),
                  ("1008", "1102", "carrier 1 vs carrier 2"), ("1101", "1102", "carrier 1 (2nd library) vs carrier 2")]:
    n, dsc = compare(x, y)
    print(f"{lab:38} variant sites {n:4d}  genotypes differ {dsc:4d}  ({100 * dsc / n:.1f}%)")
