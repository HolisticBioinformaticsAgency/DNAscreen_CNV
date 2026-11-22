#!/usr/bin/env python3
"""Draw a long-read junction figure for a tandem duplication or a deletion from a BAM, and count the supporting reads."""
import argparse
import csv
import gzip
import random
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np
import pysam

MM = 1 / 25.4
C_SEG = "#0072B2"      # duplicated segment / copy 1 / read piece before the junction
C_SEG2 = "#56B4E9"     # copy 2 / read piece after the junction
C_DEL = "#D55E00"      # deleted segment
C_MH = "#E69F00"       # microhomology
C_REP = "#CC79A7"      # repeat elements
C_EX = "#8C8C8C"
C_EX_IN = "#1B1B1B"


# ---------------------------------------------------------------- inputs
def open_text(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def read_exons(gff, transcript):
    """Exons of one transcript from a RefSeq/MANE GFF3. Returns (strand, [(num, start, end, chrom)])."""
    exons, strand = [], None
    pat = re.compile(r"ID=exon-" + re.escape(transcript) + r"-(\d+)")
    with open_text(gff) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "exon" or transcript not in f[8]:
                continue
            m = pat.search(f[8])
            exons.append((int(m.group(1)) if m else None, int(f[3]), int(f[4]), f[0]))
            strand = f[6]
    if not exons:
        sys.exit(f"No exons for {transcript} in {gff}")
    if any(e[0] is None for e in exons):  # number exons in transcript order
        exons.sort(key=lambda e: e[1], reverse=(strand == "-"))
        exons = [(i + 1, s, e, c) for i, (_, s, e, c) in enumerate(exons)]
    return strand, exons


def read_repeats(path, chrom, lo, hi, family):
    """Repeat elements overlapping [lo, hi]. Accepts UCSC rmsk.txt(.gz) or BED (chrom start end name)."""
    out = []
    with open_text(path) as fh:
        for line in fh:
            if line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) >= 13 and f[5].startswith("chr") and f[6].isdigit():   # UCSC rmsk
                c, s, e, name, fam = f[5], int(f[6]) + 1, int(f[7]), f[10], f[12]
            elif len(f) >= 3 and f[1].isdigit():                              # BED
                c, s, e = f[0], int(f[1]) + 1, int(f[2])
                name = f[3] if len(f) > 3 else ""
                fam = name
            else:
                continue
            if c != chrom or e < lo or s > hi:
                continue
            if family and family.lower() not in (fam + " " + name).lower():
                continue
            out.append((s, e, name))
    return out


# ---------------------------------------------------------------- reads
CIG = re.compile(r"(\d+)([MIDNSHP=X])")


def leading_clip(ops):
    lead = 0
    for n, op in ops:
        if op in "SH":
            lead += n
        else:
            break
    return lead


def alignments_of(read):
    """All alignments of a read: primary + SA entries, as (chrom, start1, end1, strand, leadclip)."""
    alns = [(read.reference_name, read.reference_start + 1, read.reference_end,
             "-" if read.is_reverse else "+", leading_clip([(n, "MIDNSHP=X"[o]) for o, n in read.cigartuples]))]
    if read.has_tag("SA"):
        for sa in read.get_tag("SA").rstrip(";").split(";"):
            rname, pos, strand, cigar = sa.split(",")[:4]
            ops = [(int(n), op) for n, op in CIG.findall(cigar)]
            reflen = sum(n for n, op in ops if op in "MDN=X")
            alns.append((rname, int(pos), int(pos) + reflen - 1, strand, leading_clip(ops)))
    return alns


def classify_reads(bam_path, chrom, E, S, mh, tol, min_mapq, gap=None):
    """Reads joining position E (end of the piece before the junction) to S (start of the piece after it).

    Duplication: E = segment end, S = segment start. Deletion: E = base before the deletion, S = base after it,
    and gap = (first, last) deleted base so that a deletion kept inside one alignment (CIGAR D) also counts.
    Returns (supporting [(name, a_start, b_end, a_end, b_start)], n_total reads covering E).
    """
    bam = pysam.AlignmentFile(bam_path)
    support, total, seen = [], 0, set()
    for lo, hi in [(max(1, E - tol), E + mh + tol), (max(1, S - tol), S + mh + tol)]:
        for r in bam.fetch(chrom, lo - 1, hi):
            if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_qcfail:
                continue
            if r.mapping_quality < min_mapq or r.query_name in seen:
                continue
            seen.add(r.query_name)
            alns = alignments_of(r)
            if any(c == chrom and s <= E <= e for c, s, e, _, _ in alns):
                total += 1
            hit = None
            if gap:   # one alignment with the deletion as a long D in its CIGAR
                pos = r.reference_start + 1
                for op, n in r.cigartuples:
                    if op in (2, 3) and n >= 0.5 * (gap[1] - gap[0] + 1) and pos <= gap[1] and pos + n - 1 >= gap[0]:
                        hit = (r.query_name, r.reference_start + 1, r.reference_end, pos - 1, pos + n)
                        break
                    if op in (0, 2, 3, 7, 8):
                        pos += n
            ends = [a for a in alns if a[0] == chrom and E - tol <= a[2] <= E + mh + tol]
            starts = [a for a in alns if a[0] == chrom and S - tol <= a[1] <= S + mh + tol]
            for A in ends:
                for B in starts:
                    if not hit and A is not B and A[3] == B[3] and A[4] < B[4]:
                        hit = (r.query_name, A[1], B[2], A[2], B[1])
            if hit:
                support.append(hit)
    # a supporting read whose primary lies on the other side may not span E in its own
    # alignments list as counted above; count it in the denominator too
    return support, max(total, len(support))


def coverage(bam_path, chrom, lo, hi, min_mapq, bin_bp):
    """Mean depth of primary reads in bins across [lo, hi]."""
    bam = pysam.AlignmentFile(bam_path)
    keep = lambda r: not (r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_qcfail) \
        and r.mapping_quality >= min_mapq
    depth = np.sum(bam.count_coverage(chrom, lo - 1, hi, quality_threshold=0, read_callback=keep), axis=0)
    n = len(depth) // bin_bp
    return lo + bin_bp * (np.arange(n) + 0.5), depth[:n * bin_bp].reshape(n, bin_bp).mean(axis=1)


def junction_sequences(fasta, chrom, E, S, mh, left=4, right=6):
    """Reference around E+1 and around S, and the junction that joins them (E and S as in classify_reads)."""
    fa = pysam.FastaFile(fasta)
    ref_e = fa.fetch(chrom, E - left, E + mh + right).lower()       # 1-based E-left+1 .. E+mh+right
    ref_s = fa.fetch(chrom, S - left - 1, S - 1 + mh + right).lower()
    if mh and ref_e[left:left + mh] != ref_s[left:left + mh]:
        print(f"WARNING: microhomology differs at the two breakpoints ({ref_e[left:left + mh]} vs "
              f"{ref_s[left:left + mh]}); check --start/--end/--mh-len", file=sys.stderr)
    return ref_e, ref_e[:left + mh] + ref_s[left + mh:], ref_s, (E - left + 1, S - left)


# ---------------------------------------------------------------- drawing
def draw(args, strand, exons, repeats, support, n_total, seqs, cov):
    S, E, mh, is_del = args.start, args.end, args.mh_len, args.type == "del"
    plt.rcParams.update({"font.size": 7, "axes.titlesize": 7, "axes.labelsize": 7,
                         "xtick.labelsize": 7, "ytick.labelsize": 7, "pdf.fonttype": 42,
                         "ps.fonttype": 42, "axes.spines.top": False, "axes.spines.right": False})
    fig = plt.figure(figsize=(170 * MM, 112 * MM))
    gi = r"$\it{" + args.gene + "}$"

    # a: locus to scale
    axa = fig.add_axes([0.06, 0.765, 0.90, 0.165])
    lo, hi = S - args.locus_pad, E + args.locus_pad
    axa.plot([lo, hi], [0, 0], color="#555555", lw=0.8)
    labels = []
    for num, s, e, _ in exons:
        if e < lo or s > hi:
            continue
        inside = s <= E and e >= S
        s2, e2 = max(s, lo), min(e, hi)
        axa.add_patch(Rectangle((s2, -0.35), e2 - s2 + 1, 0.7, fc=C_EX_IN if inside else C_EX, ec="none"))
        if not inside:
            labels.append(((s2 + e2) / 2, f"exon {num}", None))
    ins = sorted((x[0], x[1], x[2]) for x in exons if x[1] <= E and x[2] >= S)
    part = lambda x: "" if x[1] >= S and x[2] <= E else " (part)"
    if len(ins) == 1:
        labels.append(((ins[0][1] + ins[0][2]) / 2, f"exon {ins[0][0]}{part(ins[0])}", "bold"))
    elif ins:
        g0, g1 = max(min(x[1] for x in ins), lo), min(max(x[2] for x in ins), hi)
        axa.plot([g0, g0, g1, g1], [0.38, 0.5, 0.5, 0.38], color="#1B1B1B", lw=0.6)
        labels.append(((g0 + g1) / 2, f"exons {ins[0][0]}–{ins[-1][0]}", "bold"))
    placed = [x for x, _, wgt in labels if wgt]
    for x, txt, wgt in sorted(labels, key=lambda t: t[2] is None):
        if wgt or all(abs(x - p) > 0.07 * (hi - lo) for p in placed):
            axa.text(x, 0.62 if (wgt and len(ins) > 1) else 0.5, txt, ha="center", va="bottom", fontsize=7, fontweight=wgt)
            placed.append(x)
    col = C_DEL if is_del else C_SEG
    axa.add_patch(Rectangle((S, -1.3), E - S + 1, 0.35, fc=col, ec="none"))
    axa.text((S + E) / 2, -1.45, f"{'deleted' if is_del else 'duplicated'} segment, {E - S + 1:,} bp "
             f"({args.chrom}:{S:,}–{E:,})", ha="center", va="top", fontsize=7, color=col)
    if mh:
        for p in (S, E + 1):
            axa.add_patch(Rectangle((p, -0.95), mh, 0.35, fc=C_MH, ec=C_MH, lw=1.2))
    for s, e, name in repeats:   # own row under the segment label
        axa.add_patch(Rectangle((max(s, lo), -2.55), min(e, hi) - max(s, lo) + 1, 0.3, fc=C_REP, ec="none"))
    if repeats:
        pass
    span = hi - lo
    a0, a1 = (lo + 0.23 * span, lo + 0.03 * span) if strand == "-" else (lo + 0.03 * span, lo + 0.23 * span)
    axa.annotate("", xy=(a1, 1.7), xytext=(a0, 1.7), arrowprops=dict(arrowstyle="-|>", lw=0.7, color="#333333"))
    axa.text(lo + 0.24 * span, 1.7, f"{gi} ({args.transcript}), "
             f"{'reverse' if strand == '-' else 'forward'} strand", fontsize=7, va="center")
    axa.set_xlim(lo, hi); axa.set_ylim(-2.75 if repeats else -2.4, 2.2); axa.set_yticks([])
    axa.spines["left"].set_visible(False)
    ticks = np.linspace(lo, hi, 5)
    axa.set_xticks(ticks); axa.set_xticklabels([f"{t / 1e6:.3f}" for t in ticks])
    axa.set_xlabel(f"GRCh38 {args.chrom} position (Mb), forward strand, 5′ to 3′")

    # b: alleles (schematic)
    axb = fig.add_axes([0.06, 0.475, 0.90, 0.18]); axb.axis("off")
    axb.set_xlim(0, 100); axb.set_ylim(-0.6, 3.2)
    inner = sorted([x for x in exons if x[1] <= E and x[2] >= S], key=lambda x: x[1])
    left_ex = max([x for x in exons if x[2] < S], key=lambda x: x[2], default=None)
    right_ex = min([x for x in exons if x[1] > E], key=lambda x: x[1], default=None)
    seg = []
    if len(inner) > 3:   # many exons: each drawn narrow, one label over the group
        nums = sorted(x[0] for x in inner)
        seg = [("line", 2, ""), ("gs", 0, f"exons {nums[0]}–{nums[-1]}")]
        for k in range(len(inner)):
            seg += [("in", 0.8, "")] + ([("line", 0.4, "")] if k < len(inner) - 1 else [])
        seg += [("ge", 0, ""), ("line", 2, "")]
    else:
        for x in inner:
            seg += [("line", 3, ""), ("in", 4, f"exon {x[0]}{part(x)}"), ("line", 3, "")]
    if not inner:
        seg = [("line", 8, "")]

    def allele(y, copies, label):
        axb.text(0, y, label, fontsize=7, va="center", fontweight="bold")
        x, mh_x = 17, []
        items = ([("ex", 4, f"exon {left_ex[0]}")] if left_ex else []) + [("line", 4, "")]
        for k in range(copies):
            items += [("mh", 1.5, "")] + seg
        items += [("mh", 1.5, ""), ("line", 4, "")] + ([("ex", 4, f"exon {right_ex[0]}")] if right_ex else [])
        for kind, w, t in items:
            if kind == "gs":
                g0, glab = x, t
                continue
            if kind == "ge":
                axb.text((g0 + x) / 2, y + 0.4, glab, fontsize=7, ha="center", va="bottom")
                continue
            if kind == "line":
                axb.plot([x, x + w], [y, y], color="#555555", lw=0.8)
            elif kind == "mh":
                mh_x.append(x)
                if mh:
                    axb.add_patch(Rectangle((x, y - 0.28), w, 0.56, fc=C_MH, ec="none"))
                else:
                    axb.plot([x, x + w], [y, y], color="#555555", lw=0.8)
            else:
                axb.add_patch(Rectangle((x, y - 0.28), w, 0.56, fc=C_EX_IN if kind == "in" else C_EX, ec="none"))
                if t:
                    axb.text(x + w / 2, y + 0.4, t, fontsize=7, ha="center", va="bottom")
            x += w
        return mh_x

    allele(2.3, 1, "Reference")
    mh_x = allele(0.4, 0 if is_del else 2, "Deletion" if is_del else "Duplication")
    if not is_del:
        for (a, b), c, lab in zip([(mh_x[0], mh_x[1]), (mh_x[1], mh_x[2])], [C_SEG, C_SEG2], ["copy 1", "copy 2"]):
            axb.add_patch(Rectangle((a, 0.4 - 0.62), b - a, 0.12, fc=c, ec="none"))
            axb.text((a + b) / 2, -0.33, lab, fontsize=7, ha="center", va="top", color=c)
    jx = mh_x[0 if is_del else 1] + 0.75
    axb.annotate("junction", xy=(jx, 0.75), xytext=(jx, 1.55), fontsize=7, ha="center",
                 arrowprops=dict(arrowstyle="-|>", lw=0.6))

    # c: junction reads
    rng = random.Random(args.seed)
    shown = support if len(support) <= args.max_reads else rng.sample(support, args.max_reads)
    col = C_DEL if is_del else C_SEG
    axcov = fig.add_axes([0.06, 0.31, 0.42, 0.07])
    x, d = cov
    axcov.fill_between(x, d, step="mid", color="#BBBBBB", lw=0)
    axcov.axvspan(S, E, color=col, alpha=0.12, lw=0)
    axcov.set_xlim(lo, hi); axcov.set_xticks([])
    axcov.text(lo, d.max() * 1.05, " read depth", fontsize=7, va="bottom", color="#555555")
    axcov.set_ylim(0, max(d.max(), 1) * 1.3)
    axc = fig.add_axes([0.06, 0.10, 0.42, 0.18])
    shown = sorted(shown, key=lambda t: t[1])
    for i, (_, a_start, b_end, a_end, b_start) in enumerate(shown):
        # first alignment ends at the junction, second starts after it; for a duplication the
        # second lies back at the segment start, so the two point inwards across the segment
        axc.plot([a_end, b_start], [i, i], color="#BBBBBB", lw=0.5)
        axc.plot([max(a_start, lo), a_end], [i, i], color=C_SEG, lw=1.4, solid_capstyle="butt")
        axc.plot([b_start, min(b_end, hi)], [i, i], color=C_SEG2, lw=1.4, solid_capstyle="butt")
    axc.axvspan(S, E, color=col, alpha=0.12, lw=0)
    axc.set_xlim(lo, hi)
    ticks = np.linspace(lo, hi, 3)
    axc.set_xticks(ticks); axc.set_xticklabels([f"{t / 1e6:.3f}" for t in ticks])
    axc.set_xlabel(f"{args.chrom} position (Mb)")
    axc.set_ylim(-1, max(len(shown), 1) + 1); axc.set_yticks([])
    axc.spines["left"].set_visible(False)


    # d: base-level junction
    ref_e, junction, ref_s, (p_e, p_s) = seqs
    axd = fig.add_axes([0.61, 0.06, 0.38, 0.31]); axd.axis("off")
    n = len(junction); left = 4
    cols = list(range(n)) if mh <= 16 else list(range(left + 6)) + [None] + list(range(left + mh - 6, n))
    axd.set_xlim(0, len(cols) + 2); axd.set_ylim(-0.6, 4.0)
    names = ("deletion start", "deletion end") if is_del else ("segment end", "segment start")
    rows = [(f"Reference at\n{names[0]}", ref_e, f"{p_e:,}"), ("Junction" + (args.junction_mark or ""), junction, ""),
            (f"Reference at\n{names[1]}", ref_s, f"{p_s:,}")]
    for r, (lab, seq, coord) in enumerate(rows):
        yy = 3.0 - r * 1.35
        axd.text(-0.3, yy, lab, fontsize=7, ha="right", va="center")
        for k, i in enumerate(cols):
            if i is None:
                axd.add_patch(Rectangle((k + 0.5, yy - 0.4), 1, 0.8, fc=C_MH, ec="#DDDDDD", lw=0.3))
                axd.text(k + 1, yy, "…", fontsize=7, ha="center", va="center")
                continue
            ch, in_mh = seq[i], left <= i < left + mh
            side = C_SEG if i < left + mh else C_SEG2   # junction: dark from the first reference, light from the second
            hl = r == 1 and not in_mh
            frame = (r == 0 and i < left) or (r == 2 and i >= left + mh)
            axd.add_patch(Rectangle((k + 0.5, yy - 0.4), 1, 0.8, fc=side if hl else (C_MH if in_mh else "white"),
                                    ec="#DDDDDD", lw=0.3))
            axd.text(k + 1, yy, ch.upper() if in_mh else ch, fontsize=7, ha="center", va="center",
                     family="monospace", color="white" if hl else "#1B1B1B")
            if frame:
                axd.add_patch(Rectangle((k + 0.5, yy - 0.4), 1, 0.8, fc="none", ec=side, lw=1.0))
        if coord:   # tick on the first base, which the coordinate refers to
            axd.plot([1, 1], [yy + 0.42, yy + 0.62], color="#777777", lw=0.6)
            axd.text(1.25, yy + 0.5, coord, fontsize=7, color="#777777", va="bottom")

    for ax, l, dx, dy in [(axa, "a", -0.05, 1.05), (axb, "b", -0.05, 1.0), (axc, "c", -0.11, 1.08), (axd, "d", -0.02, 1.08)]:
        if l == "c":
            ax, dy = axcov, 1.1
        ax.text(dx, dy, l, transform=ax.transAxes, fontsize=9, fontweight="bold", ha="right", va="bottom")
    H = 122
    fig.set_size_inches(170 * MM, H * MM)
    for ax in fig.axes:
        p = ax.get_position()
        ax.set_position([p.x0, (p.y0 * 112 + (H - 112)) / H, p.width, p.height * 112 / H])
    axk = fig.add_axes([0.06, 0.005, 0.92, 0.06]); axk.axis("off"); axk.set_xlim(0, 100); axk.set_ylim(-0.4, 1)
    row1 = []
    if mh:
        row1.append(("box", C_MH, f"{mh} bp microhomology"))
    if repeats:
        row1.append(("box", C_REP, args.repeat_family or "repeat"))
    row1 += [("box", C_DEL if is_del else C_SEG, "deleted segment" if is_del else "duplicated segment"),
             ("box", "#BBBBBB", "read depth")]
    row1.append(("frame", C_SEG, "base shared with reference"))
    row2 = [("line", C_SEG, "split-read alignment before the junction"),
            ("line", C_SEG2, "split-read alignment after the junction")]
    rend = fig.canvas.get_renderer()
    to_units = 100 / axk.get_window_extent(rend).width
    for y, items in ((0.6, row1), (0.0, row2)):
        x = 0
        for kind, c, lab in items:
            if kind == "box":
                axk.add_patch(Rectangle((x, y - 0.18), 1.6, 0.36, fc=c, ec="none"))
            elif kind == "line":
                axk.plot([x, x + 1.8], [y, y], color=c, lw=2)
            else:
                axk.add_patch(Rectangle((x, y - 0.2), 1.6, 0.4, fc="white", ec=c, lw=1.0))
            t = axk.text(x + 2.4, y, lab, fontsize=7, va="center")
            x += 2.4 + t.get_window_extent(rend).width * to_units + 3
    fig.savefig(args.out + ".pdf")
    fig.savefig(args.out + ".png", dpi=300)
    return 100 * len(support) / n_total if n_total else 0


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--type", choices=["dup", "del"], required=True, help="tandem duplication or deletion")
    p.add_argument("--bam", required=True, help="indexed long-read BAM (ONT)")
    p.add_argument("--ref", required=True, help="indexed GRCh38 FASTA used for the alignments")
    p.add_argument("--gff", required=True, help="MANE/RefSeq GFF3 (.gz allowed)")
    p.add_argument("--transcript", required=True, help="e.g. NM_007294.4")
    p.add_argument("--gene", required=True, help="gene symbol for labels, e.g. BRCA1")
    p.add_argument("--chrom", required=True)
    p.add_argument("--start", type=int, required=True,
                   help="first base of the duplicated or deleted segment (1-based); with microhomology, "
                        "the segment starts with the left copy and ends just before the right copy")
    p.add_argument("--end", type=int, required=True, help="last base of the duplicated or deleted segment (1-based)")
    p.add_argument("--mh-len", type=int, default=0, help="microhomology length at the junction (bp)")
    p.add_argument("--tol", type=int, default=500, help="bp tolerance on alignment ends (default 500; in Alu-flanked junctions the aligner places split points up to ~400 bp from the breakpoint)")
    p.add_argument("--min-mapq", type=int, default=20)
    p.add_argument("--rmsk", help="optional UCSC rmsk.txt(.gz) or BED of repeats")
    p.add_argument("--repeat-family", default="Alu", help="repeat family to draw (default Alu; '' for all)")
    p.add_argument("--locus-pad", type=int, default=5000, help="bp shown either side of the segment in panel a")
    p.add_argument("--max-reads", type=int, default=40, help="reads drawn in panel c (all are counted)")
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--junction-mark", default="", help="mark after 'Junction' in panel d, explained in the legend (e.g. '*')")
    p.add_argument("--write-reads", action="store_true", help="also write supporting read names (TSV)")
    p.add_argument("--out", required=True, help="output prefix")
    args = p.parse_args()

    S, E, mh = args.start, args.end, args.mh_len
    # the junction joins position je (end of the piece before it) to js (start of the piece after it)
    je, js, gap = (S - 1, E + 1, (S, E)) if args.type == "del" else (E, S, None)
    strand, exons = read_exons(args.gff, args.transcript)
    lo, hi = S - args.locus_pad, E + args.locus_pad
    repeats = read_repeats(args.rmsk, args.chrom, lo, hi, args.repeat_family) if args.rmsk else []
    support, n_total = classify_reads(args.bam, args.chrom, je, js, mh, args.tol, args.min_mapq, gap)
    seqs = junction_sequences(args.ref, args.chrom, je, js, mh)
    cov = coverage(args.bam, args.chrom, lo, hi, args.min_mapq, max(50, (hi - lo) // 200))
    pct = draw(args, strand, exons, repeats, support, n_total, seqs, cov)

    with open(args.out + "_counts.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["field", "value"])
        for k, v in [("type", args.type), ("chrom", args.chrom), ("segment_start", S), ("segment_end", E),
                     ("segment_length_bp", E - S + 1), ("microhomology_bp", mh), ("supporting_reads", len(support)),
                     ("reads_covering_junction_side", n_total), ("percent_supporting", f"{pct:.1f}"),
                     ("support_definition", "same-strand alignments: one ending within tol of the base before the junction "
                      "(+microhomology), one starting within tol of the base after it, in that order along the read"
                      + ("; or one alignment carrying a deletion of at least half the segment" if gap else "")),
                     ("denominator_definition", "primary reads (MAPQ >= min_mapq, not duplicate/QC-fail) with an "
                      f"alignment covering position {je}"),
                     ("median_split_end_alignment_end", int(np.median([r[3] for r in support])) if support else "NA"),
                     ("median_split_start_alignment_start", int(np.median([r[4] for r in support])) if support else "NA"),
                     ("reads_drawn_in_panel_c", min(len(support), args.max_reads)), ("tol_bp", args.tol), ("min_mapq", args.min_mapq),
                     ("junction_sequence", seqs[1]), ("pysam", pysam.__version__)]:
            w.writerow([k, v])
    if args.write_reads:
        with open(args.out + "_reads.tsv", "w") as fh:
            fh.write("read\tfirst_alignment_start\tsecond_alignment_end\tfirst_alignment_end\tsecond_alignment_start\n")
            for r in support:
                fh.write("\t".join(map(str, r)) + "\n")
    print(f"{len(support)} of {n_total} reads ({pct:.1f}%) support the junction; "
          f"wrote {args.out}.pdf/.png and {args.out}_counts.tsv")


if __name__ == "__main__":
    main()
