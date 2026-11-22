# APOB whole-gene duplication: log2 depth ratio (top) and BAF (bottom), CNVkit style.
import sys, json, gzip
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

MM = 1 / 25.4
d = json.load(open(sys.argv[1]))
ex = []
with gzip.open(sys.argv[2], "rt") as f:
    for l in f:
        c = l.split("\t")
        if len(c) > 8 and c[2] == "exon" and "gene=APOB;" in c[8] and "MANE" in c[8]:
            ex.append((int(c[3]), int(c[4])))
mb = lambda v: np.asarray(v) / 1e6
a, b = d["gene"]
plt.rcParams.update({"font.size": 7, "pdf.fonttype": 42, "axes.spines.top": False, "axes.spines.right": False})
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(170 * MM, 110 * MM), sharex=True,
                               gridspec_kw=dict(height_ratios=[1, 1], hspace=0.12))
fig.subplots_adjust(left=0.09, right=0.98, top=0.96, bottom=0.2)
for ax in (ax1, ax2):
    ax.axvspan(mb(a), mb(b), color="#EEEEEE", lw=0, zorder=0)
ax1.axhline(0, color="#1B1B1B", lw=0.6)
ax1.axhline(np.log2(1.5), color="#D55E00", ls=(0, (4, 2)), lw=1)
ax1.plot(mb(d["bx"]), d["by"], "o", ms=2.6, color="#0072B2", zorder=3)
ax1.set_ylim(-1, 1.2); ax1.set_ylabel("log$_2$ depth ratio")
for s, e in ex:
    ax1.add_patch(Rectangle((mb(s), -0.95), mb(e - s), 0.12, color="#4D4D4D", lw=0, zorder=2))
for v in (1 / 3, 2 / 3):
    ax2.axhline(v, color="#D55E00", ls=(0, (4, 2)), lw=1)
ax2.axhline(0.5, color="#1B1B1B", lw=0.6)
ax2.plot(mb([p for p, _, _ in d["snv"]]), [f for _, f, _ in d["snv"]], "o", ms=2.6, color="#009E73", zorder=3)
ax2.set_ylim(0, 1); ax2.set_ylabel("BAF")
ax2.set_xlabel(f"$\\it{{APOB}}$, {d['chrom']} position (Mb)"); ax2.set_xlim(mb(min(d["bx"]) - 1500), mb(max(d["bx"]) + 1500))   # captured region only
ax2.ticklabel_format(axis="x", useOffset=False)
for ax, L in ((ax1, "a"), (ax2, "b")):
    ax.text(-0.075, 1.0, L, transform=ax.transAxes, fontsize=9, fontweight="bold", va="top")
from matplotlib.lines import Line2D
h = [Line2D([], [], marker="o", ls="none", ms=3, color="#0072B2"), Line2D([], [], marker="o", ls="none", ms=3, color="#009E73"),
     Line2D([], [], color="#D55E00", ls=(0, (4, 2)), lw=1), Line2D([], [], color="#1B1B1B", lw=0.6),
     Rectangle((0, 0), 1, 1, color="#EEEEEE"), Rectangle((0, 0), 1, 1, color="#4D4D4D")]
lab = ["depth relative to the other ONT libraries (500 bp bins)", "heterozygous SNV", "expected for a duplication (3 copies)",
       "expected for 2 copies", "APOB", "exon"]
fig.legend(h, lab, loc="lower center", ncol=3, frameon=False, bbox_to_anchor=(0.5, 0.0))
fig.savefig(sys.argv[3] + ".pdf"); fig.savefig(sys.argv[3] + ".png", dpi=300)
