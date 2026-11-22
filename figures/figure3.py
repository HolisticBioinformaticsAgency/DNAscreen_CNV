# Figure 3: flowchart of the CNV framework with counts at each step.
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle

MM = 1 / 25.4
W, H = 170, 66
TP_C, FP_C, OUT_C = "#0072B2", "#D55E00", "#8C8C8C"
CLEAR, DECON, GROUP = "#E8DDF0", "#CFE3F5", "#EEF6F7"
plt.rcParams.update({"font.size": 7, "pdf.fonttype": 42})
fig = plt.figure(figsize=(W * MM, H * MM))
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis("off")

def box(x, y, w, h, text, fc, ec="#606060", lw=0.6, r=1.2, **kw):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={r}", fc=fc, ec=ec, lw=lw))
    if text:
        ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", linespacing=1.25, **kw)

def counts(x, yc, tp=None, fp=None, out=None, across=False):
    # true positive / false positive / outside the truth set, stacked (or side by side in the matrix);
    # zero counts left blank
    for v, c, dy in ((tp, TP_C, 2.6), (fp, FP_C, 0), (out, OUT_C, -2.6)):
        if v is not None:
            ax.text(x, yc if across else yc + dy, str(v), color=c, ha="left", va="center", fontweight="bold")
            x += 2.6 if across else 0

def arrow(x0, y0, x1, y1, color="#505050"):
    ax.annotate("", (x1, y1), (x0, y0), arrowprops=dict(arrowstyle="-|>", color=color, lw=0.7, shrinkA=0, shrinkB=0))

def label(x, y, t):
    ax.text(x, y, t, ha="center", va="bottom", fontweight="bold")

yc = 35
# BAM files from one run (stacked pages)
for k in (2, 1, 0):
    ax.add_patch(Rectangle((1 + k, yc - 8 + k), 15, 16, fc="white", ec="#606060", lw=0.6))
ax.text(8.5, yc, "BAM files\nfrom a\nsequencing\nrun", ha="center", va="center", linespacing=1.25)
arrow(18.5, yc, 21, yc)
box(21, yc - 7, 17.5, 14, "Identification\nand removal\nof outliers", GROUP)
arrow(38, yc, 41, yc)

# CNV calling
box(41, 14, 20, 43, None, GROUP, ec="#9FC9CF")
label(51, 58, "Identify CNVs")
box(42.5, 40, 12.6, 9, "ClearCNV", CLEAR); counts(55.7, 44.5, 7, None, 6)
box(42.5, 21, 12.6, 9, "DECoN", DECON); counts(55.7, 25.5, 10, 43, 124)
arrow(61, yc, 64, yc)

# Preliminary filtering
box(64, 14, 30, 43, None, GROUP, ec="#9FC9CF")
label(79, 58, "Preliminary filtering")
box(65.5, 39, 23, 11, "ClearCNV\nread depth ≥ 100\n(single-exon calls)", CLEAR); counts(89.3, 44.5, 7, None, 6)
box(65.5, 18, 23, 15, "DECoN\nread depth ≥ 100\n(single-exon calls)\nBayes factor ≥ 10", DECON); counts(89.3, 25.5, 10, 1, 3)
arrow(94, yc, 97, yc)

# prioritisation matrix
mx, cw, rh, top = 97.5, 12.5, 6, 47
label(mx + cw, top + 0.8, "Prioritisation matrix")
for j, (name, fc) in enumerate((("ClearCNV", CLEAR), ("DECoN", DECON))):
    ax.add_patch(Rectangle((mx + j * cw, top - 5), cw, 5, fc=fc, ec="#404040", lw=0.6))
    ax.text(mx + j * cw + cw / 2, top - 2.5, name, ha="center", va="center")
rows = [((1, 1), (7, None, 1)), ((1, 0), (None, None, 5)), ((0, 1), (3, 1, 2))]
for i, (calls, n) in enumerate(rows):
    y0 = top - 5 - (i + 1) * rh
    for j, made in enumerate(calls):
        ax.add_patch(Rectangle((mx + j * cw, y0), cw, rh, fc=(CLEAR, DECON)[j], ec="#404040", lw=0.6))
        ax.text(mx + j * cw + cw / 2, y0 + rh / 2, "✓" if made else "✗", ha="center", va="center", fontsize=9,
                color="#1B7837" if made else "#B2182B")
    counts(mx + 2 * cw + 0.8, y0 + rh / 2, *n, across=True)
row1_y = top - 5 - rh / 2
ax.add_patch(Rectangle((mx, top - 5 - rh), 2 * cw, rh, fill=False, ec="#1B7837", lw=1.2))
ax.add_patch(Rectangle((mx, top - 5 - 3 * rh), 2 * cw, 2 * rh, fill=False, ec="#E69F00", lw=1.2))

# right-hand column: high confidence, review, rejected
rx, rw = 137.5, 25.5
box(rx, 48, rw, 12, "Classification\nand independent\nvalidation", CLEAR); counts(rx + rw + 1, 54, 10, None, 2)
box(rx, 22, rw, 11, "Assessment of\nread ratio and BAF", "#FFF1C9"); counts(rx + rw + 1, 27.5, 3, 1, 7)
box(rx, 2.5, rw, 9, "Calls rejected", "#F7D7D2"); counts(rx + rw + 1, 7, None, 1, 6)
xr = mx + 2 * cw + 9
ax.plot([xr, 134.5, 134.5], [row1_y, row1_y, 54], color="#1B7837", lw=0.8)
arrow(134.5, 54, rx, 54, color="#1B7837")
ymid = top - 5 - 2 * rh
ax.plot([xr, 134.5, 134.5], [ymid, ymid, 27.5], color="#E69F00", lw=0.8)
arrow(134.5, 27.5, rx, 27.5, color="#E69F00")
arrow(rx + rw / 2, 33, rx + rw / 2, 48)
ax.text(rx + rw / 2 - 1, 40.5, "Passed", ha="right", va="center"); counts(rx + rw / 2 + 1, 40.5, 3, None, 1)
arrow(rx + rw / 2, 22, rx + rw / 2, 11.5)
ax.text(rx + rw / 2 - 1, 16.75, "Did not pass", ha="right", va="center")

# key
kx = 2
for t, c in (("true positive in truth set", TP_C), ("false positive in truth set", FP_C), ("call outside truth set", OUT_C)):
    ax.text(kx, 4, "n", color=c, fontweight="bold", va="center"); ax.text(kx + 2.2, 4, t, va="center")
    kx += 36
fig.savefig(sys.argv[1] + ".pdf"); fig.savefig(sys.argv[1] + ".png", dpi=300)
