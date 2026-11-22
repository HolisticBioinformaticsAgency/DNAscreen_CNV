# Figure 4: short-read, aCGH and long-read evidence for the calls retained and rejected by the framework.
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

MM = 1 / 25.4
# CNV | DECoN | ClearCNV | aCGH | ONT junction reads | SV callers detect | junction placed | long reads
retained = [
    ("BRCA1 exon 23 deletion", "called", "not called", "confirmed", "118", "yes", "offset", "CNV"),
    ("BRCA1 exon 3 deletion", "called", "called", "confirmed", "120", "yes", "offset", "CNV"),
    ("BRCA1 exon 12 duplication (carrier 1)", "called", "called", "confirmed", "193", "yes", "offset", "CNV"),
    ("BRCA1 exon 12 duplication (carrier 2)", "BF < 10", "called", "not tested", "103", "yes", "offset", "CNV"),
    ("BRCA2 exons 5–7 deletion", "called", "called", "confirmed", "115", "yes", "at breakpoint", "CNV"),
    ("PALB2 exons 11–12 duplication", "called", "called", "confirmed", "380", "yes", "offset", "CNV"),
    ("PALB2 exon 11 duplication", "called", "called", "not tested", "14", "yes", "offset", "CNV"),
    ("MLH1 exons 16–19 duplication", "called", "called", "confirmed", "107", "yes", "at breakpoint", "CNV"),
    ("LDLR exons 2–18 duplication", "called", "not called", "confirmed", "136", "yes", "at breakpoint", "CNV"),
    ("PCSK9 exon 1 deletion", "called", "called", "confirmed", "82", "yes", "at breakpoint", "CNV"),
    ("APOB exons 15–29 deletion", "called", "called", "confirmed", "191", "yes", "at breakpoint", "CNV"),
    ("APOB whole-gene duplication", "called", "not called", "confirmed", "BAF only", "no", "–", "CNV"),
]
rejected = [
    ("PCSK9 exons 3–12 deletion", "called", "not called", "inconclusive", "none", "no", "–", "no CNV"),
    ("BRCA2 exon 2 deletion", "not called", "called", "not tested", "none", "no", "–", "no CNV"),
    ("BRCA1 exon 21 deletion", "not called", "called", "not tested", "none", "no", "–", "no CNV"),
    ("PCSK9 exons 4–12 duplication", "not called", "called", "not tested", "none", "no", "–", "no CNV"),
    ("MSH2 exon 11 deletion", "not called", "called", "not tested", "none", "no", "–", "no CNV"),
    ("MLH1 exon 1 duplication", "BF < 10", "not called", "inconclusive", "none", "no", "–", "no CNV"),
    ("BRCA2 exon 2 deletion", "BF < 10", "not called", "not tested", "none", "no", "–", "no CNV"),
    ("BRCA2 exon 2 deletion", "BF < 10", "not called", "not tested", "none", "no", "–", "no CNV"),
]
controls = [("Control and 7 samples without a call", "–", "–", "–", "none", "no", "–", "no CNV")]

groups = [("Short-read callers", 52, 77), ("Long-read sequencing (ONT)", 98, 143)]
head = ["", "DECoN", "ClearCNV", "aCGH", "Number of\nsupporting reads", "SV callers", "CNV\nconfirmed"]
xs = [0, 58, 71, 89, 112, 132, 157]   # column centres for symbols, left edges for text (mm)
SYMBOL_COLS = {1, 2, 3, 4, 5, 6}
GENES = ("BRCA1", "BRCA2", "PALB2", "MLH1", "LDLR", "PCSK9", "APOB", "MSH2")
YES = {"called", "yes", "at breakpoint", "CNV"}
NO = {"not called", "no", "offset", "no CNV"}
GREY = "#9A9A9A"

plt.rcParams.update({"font.size": 7, "pdf.fonttype": 42})
n = len(retained) + len(rejected) + len(controls) + 3
H = 30 + 4.6 * n
fig = plt.figure(figsize=(170 * MM, H * MM))
ax = fig.add_axes([0, 0, 1, 1]); ax.axis("off"); ax.set_xlim(0, 170); ax.set_ylim(H, 0)

for lab, x0, x1 in groups:
    ax.text((x0 + x1) / 2, 2.5, lab, fontweight="bold", ha="center", va="top")
    ax.plot([x0, x1], [6.2, 6.2], color="#1B1B1B", lw=0.5)
for k, (x, h) in enumerate(zip(xs, head)):
    ax.text(x, 7.5, h, fontweight="bold", va="top", ha="center" if k in SYMBOL_COLS else "left")
y = 16

def cell(k, x, v, y):
    if v == "misplaced":
        ax.plot(x, y + 2, "o", ms=4.2, fillstyle="left", mfc="#1B1B1B", mfcalt="white", mec="#1B1B1B", mew=0.7)
    elif v == "BF < 10":
        ax.plot(x, y + 2, "o", ms=4.2, mfc=GREY, mec="#1B1B1B", mew=0.7)
    elif k in SYMBOL_COLS and (v in YES or v in NO):
        ax.plot(x, y + 2, "o", ms=4.2, mfc="#1B1B1B" if v in YES else "white", mec="#1B1B1B", mew=0.7)
    else:
        ax.text(x, y + 2, v, va="center", ha="center" if k in SYMBOL_COLS else "left")

def section(title, rows, shade, y):
    # SV callers reported the CNV but at breakpoints offset from the junction
    rows = [r[:5] + ("misplaced" if r[6] == "offset" else r[5],) + r[7:] for r in rows]
    ax.add_patch(Rectangle((0, y - 0.4), 170, 4.6 * (len(rows) + 1), fc=shade, ec="none"))
    ax.text(1, y + 2, title, fontweight="bold", va="center")
    y += 4.6
    for row in rows:
        for k, (x, v) in enumerate(zip(xs, row)):
            if k == 0:
                g = v.split()[0]
                label = (r"$\it{" + g + "}$" + v[len(g):]) if g in GENES else v
                ax.text(x + 1, y + 2, label, va="center")
            else:
                cell(k, x, v, y)
        y += 4.6
    return y + 1

y = section("Retained as high confidence (n = 12)", retained, "#EAF2FA", y)
y = section("Not retained by the framework (n = 8)", rejected, "#FBEFE8", y)
y = section("Without a CNV call", controls, "#F2F2F2", y)
ax.plot([146, 146], [7, y - 1], color="#1B1B1B", lw=0.5)
# key below the table
yk = y + 4
ax.plot(2, yk, "o", ms=4.2, mfc="#1B1B1B", mec="#1B1B1B", mew=0.7); ax.text(4.5, yk, "yes", va="center")
ax.plot(14, yk, "o", ms=4.2, mfc="white", mec="#1B1B1B", mew=0.7); ax.text(16.5, yk, "no", va="center")
ax.plot(24, yk, "o", ms=4.2, mfc=GREY, mec="#1B1B1B", mew=0.7); ax.text(26.5, yk, "called below Bayes Factor filter (BF < 10)", va="center")
ax.plot(2, yk + 4.2, "o", ms=4.2, fillstyle="left", mfc="#1B1B1B", mfcalt="white", mec="#1B1B1B", mew=0.7)
ax.text(4.5, yk + 4.2, "CNV reported, breakpoints offset from the junction (resolved manually)", va="center")
ax.text(98, yk + 4.2, "–  not applicable", va="center")
fig.savefig(sys.argv[1] + ".pdf"); fig.savefig(sys.argv[1] + ".png", dpi=300)
