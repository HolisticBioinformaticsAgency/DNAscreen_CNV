# APOB whole-gene duplication (ONT barcode 1115): log2 depth ratio against the other round-2 libraries, and BAFs.
import glob, gzip, sys, json
import numpy as np, pysam
genes = {}
with gzip.open(sys.argv[1], "rt") as f:
    for l in f:
        c = l.split("\t")
        if len(c) > 8 and c[2] == "gene" and "Name=" in c[8]:
            g = c[8].split("Name=")[1].split(";")[0]
            if g in ("APOB", "BRCA1", "BRCA2", "PALB2", "MLH1", "MSH2", "LDLR", "PCSK9"): genes[g] = (c[0], int(c[3]), int(c[4]))
CHR = {"NC_000017.11": "chr17", "NC_000013.11": "chr13", "NC_000016.10": "chr16", "NC_000003.12": "chr3",
       "NC_000002.12": "chr2", "NC_000019.10": "chr19", "NC_000001.11": "chr1"}
bams = {b.split("barcode")[-1][:4]: b for b in
        sorted(glob.glob("/path/to/ont/dorado_demultiplex_round2_full_ont/bams_dedup_cleaned/barcode*_dedup.bam"))}
lib = "1115"

def depth(path, chrom, a, b, q=0):
    with pysam.AlignmentFile(path) as f:
        return np.array(f.count_coverage(chrom, a - 1, b, quality_threshold=q))
# library size from the other panel genes (APOB excluded)
scale = {}
for k, p in bams.items():
    v = []
    for g, (rs, a, b) in genes.items():
        if g == "APOB": continue
        v.append(depth(p, CHR.get(rs, rs), a, b).sum(axis=0)[::25])
    scale[k] = np.concatenate(v)
ref_scale = np.median(np.vstack([scale[k] for k in bams]), axis=0)
on = ref_scale >= 20
size = {k: np.median(scale[k][on] / ref_scale[on]) for k in bams}

rs, a, b = genes["APOB"]; chrom = CHR.get(rs, rs)
w0, w1 = a - 20000, b + 20000
cov = {k: depth(p, chrom, w0, w1, q=20) for k, p in bams.items()}
tot = {k: cov[k].sum(axis=0) / size[k] for k in bams}
others = [k for k in bams if k != lib]
ref = np.median(np.vstack([tot[k] for k in others]), axis=0)
pos = np.arange(w0, w1 + 1)
ok = ref >= 20
edges = np.arange(w0, w1 + 1, 500)
bx, by = [], []
for s, e in zip(edges, edges[1:]):
    m = (pos >= s) & (pos < e) & ok
    if m.sum() >= 100:
        bx.append((s + e) / 2); by.append(float(np.log2(np.median(tot[lib][m] / ref[m]))))

# heterozygous SNVs in the carrier (every library near 0, 0.5 or 1, so not a systematic error)
raw = {k: cov[k] for k in bams}
c = raw[lib]; t = c.sum(axis=0)
snv = []
for i in np.where(t >= 30)[0]:
    o = np.argsort(c[:, i])[::-1]
    f2 = c[o[1], i] / t[i]
    if not 0.15 <= f2 <= 0.85: continue
    clean = True
    for k in others:
        tk = raw[k][:, i].sum()
        if tk < 20: continue
        fk = raw[k][o[1], i] / tk
        if 0.1 < fk < 0.25 or 0.75 < fk < 0.9: clean = False; break
    if clean: snv.append((int(pos[i]), float(f2), int(t[i])))
print("bins", len(bx), "median log2 in APOB", np.median([y for x, y in zip(bx, by) if a <= x <= b]),
      "outside", np.median([y for x, y in zip(bx, by) if not a <= x <= b]) if any(not a <= x <= b for x in bx) else None)
print("het SNVs", len(snv), [round(f, 2) for _, f, _ in snv])
json.dump(dict(chrom=chrom, gene=(a, b), w=(w0, w1), bx=bx, by=by, snv=snv), open(sys.argv[2], "w"))
