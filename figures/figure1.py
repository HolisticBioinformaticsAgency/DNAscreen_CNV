# Figure 1: VS-CNV z-score against read ratio for the 89 calls tested by aCGH.
# usage: figure1.py <VS-CNV call table> <output stem> <Table S1 csv>
import csv, sys, collections
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

MM = 1 / 25.4
rows = list(csv.reader(open(sys.argv[1], encoding="utf-8-sig")))
h, d = rows[0], rows[1:]
col = lambda r, n: r[h.index(n)]
key = lambda r: (col(r, "sample_id_trimmed"), col(r, "VS_Call_chr").replace("chr", "") + ":" + col(r, "VS_Call_start") + "-" + col(r, "VS_Call_end"))
M = {}
for r in d:
    if col(r, "outlier_sample") == "NO": M.setdefault(key(r), r)

# calls, aCGH results and selection group from Table S1; z-score and read ratio from the VS-CNV call table.
# three tested calls fall outside the 599 retained calls (selected under earlier simulation limits) and are excluded,
# keyed by gene, CNV type and z-score rank
EXCL = {("APOB", "Duplication", "30"), ("LDLR", "Duplication", "379"), ("MLH1", "Duplication", "449")}
S1 = [r for r in csv.DictReader(open(sys.argv[3], encoding="utf-8-sig"))
      if (r["Gene"], r["CNV Type"], r["Z-score rank (within CNV type)"]) not in EXCL]
assert len(S1) == 89
A = {"YES": "conf", "NO": "ns", "Inconclusive": "inc"}
lab = {(r["Sample ID"], r["VS-CNV Coordinates (GRCh38)"]): (A[r["aCGH Support"]], r["Selection group"]) for r in S1}
calls = [M[k] for k in lab]
print(collections.Counter(lab.values()))

STY = {"conf": dict(mfc="#0072B2", mec="#0072B2"), "ns": dict(mfc="#D55E00", mec="#D55E00"),
       "inc": dict(mfc="white", mec="#8C8C8C")}
MK = {"Top 100": "o", "Random": "^"}
plt.rcParams.update({"font.size": 7, "pdf.fonttype": 42, "axes.spines.top": False, "axes.spines.right": False})
fig, axes = plt.subplots(1, 2, figsize=(170 * MM, 80 * MM))
fig.subplots_adjust(left=0.08, right=0.98, top=0.95, bottom=0.30, wspace=0.25)
panels = [("Het Deletion", 0.86, -2.3, -7.0), ("Duplicate", 1.18, 2.76, 5.6)]
for ax, letter, (typ, rr_lim, z_lim, z_cut) in zip(axes, "ab", panels):
    sub = [r for r in calls if col(r, "Type.of.CNV") == typ]
    for k in ("ns", "inc", "conf"):   # confirmed drawn last, on top
        for g, m in MK.items():
            pts = [(float(col(r, "Avg.Read.Ratio.of.CNV")), float(col(r, "Avg.Z.Score.of.CNV")))
                   for r in sub if lab[key(r)] == (k, g)]
            ax.plot([p[0] for p in pts], [p[1] for p in pts], m, ms=4, mew=0.8, ls="none", alpha=0.9, **STY[k])
    ax.axvline(rr_lim, color="#009E73", ls="-", lw=1.2, zorder=0)
    ax.axhline(z_lim, color="#009E73", ls="-", lw=1.2, zorder=0)
    ax.axhline(z_cut, color="#6A3D9A", ls=(0, (5, 2.5)), lw=1.4, zorder=0)
    if typ == "Duplicate":
        ax.set_xlim(left=1.10)
    ax.set_xlabel("VS-CNV read ratio"); ax.set_ylabel("VS-CNV z-score")
    ax.text(-0.13, 1.02, letter, transform=ax.transAxes, fontsize=9, fontweight="bold")
    print(typ, len(sub))

dot = lambda m, **kw: Line2D([], [], marker=m, ls="none", ms=4, mew=0.8, **kw)
handles = [dot("o", **STY["conf"]), dot("o", **STY["ns"]), dot("o", **STY["inc"]),
           dot("o", mfc="none", mec="black"), dot("^", mfc="none", mec="black"),
           Line2D([], [], color="#009E73", ls="-", lw=1.2),
           Line2D([], [], color="#6A3D9A", ls=(0, (5, 2.5)), lw=1.4)]
labels = ["confirmed by aCGH", "not supported by aCGH", "inconclusive", "top 100 by z-score", "selected at random",
          "limit from simulated CNVs", "cut-off set after aCGH results were known"]
fig.legend(handles[:5], labels[:5], loc="lower center", ncol=5, frameon=False, columnspacing=1.2, handletextpad=0.3,
           bbox_to_anchor=(0.5, 0.07))
fig.legend(handles[5:], labels[5:], loc="lower center", ncol=2, frameon=False, bbox_to_anchor=(0.5, 0.0))
fig.savefig(sys.argv[2] + ".pdf"); fig.savefig(sys.argv[2] + ".png", dpi=300)
