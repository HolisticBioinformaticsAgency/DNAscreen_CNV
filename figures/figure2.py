# Figure 2: benchmark of 12 callers on the truth set, from the caller benchmark table (logic of caller_benchmarking/analysis/jitter_plot.R).
import csv, sys, math, random
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

MM = 1 / 25.4
# confirmed CNV regions (manual curation of the calls confirmed by aCGH), as in jitter_plot.R
rows = list(csv.reader(open(sys.argv[2], encoding="utf-8-sig")))
h, d = rows[0], rows[1:]
ix = h.index
truth = [(r[0], r[ix("Man. cur. Chr")].replace("chr", ""), int(r[ix("Manual curation Start")]), int(r[ix("Manual curation Stop")]))
         for r in d if r[ix("Verified_20250730")].strip() == "YES" and r[ix("Manual curation Start")].strip()]
assert len(truth) == 10

# same filters as jitter_plot.R: drop ATM, the per-run VS-CNV calls, inconclusive and outside-truth-set ("tbc") calls
calls = [x for x in csv.DictReader(open(sys.argv[1]))
         if x["Gene"] != "ATM" and x["Tool"] != "VS-CNV_perrun" and x["acgh_status"] in ("concordant", "discordant")]
NAME = {"VS-CNV_val": "VS-CNV", "atlasCNV": "Atlas-CNV", "clearCNV": "ClearCNV", "clinCNV": "ClinCNV", "cnvkit": "CNVkit",
        "cobalt": "Cobalt", "codex2": "CODEX2", "decon": "DECoN", "exomedepth": "ExomeDepth", "gatk": "GATK-gCNV",
        "VisCap": "VisCap", "panelcn": "panelcn.MOPS"}

def wilson(k, n, z=1.959964):
    p = k / n; c = (p + z * z / (2 * n)) / (1 + z * z / n)
    m = z / (1 + z * z / n) * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return p, max(0, c - m), min(1, c + m)

perf = {}
for tool, name in NAME.items():
    xs = [x for x in calls if x["Tool"] == tool]
    # TP = confirmed CNVs hit by a concordant call (several fragments can hit one CNV); FP = discordant calls
    tp = {k for x in xs if x["acgh_status"] == "concordant" for k, (s, ch, a, b) in enumerate(truth)
          if s == x["Sample"] and ch == x["Chromosome"].replace("chr", "") and int(x["Start"]) <= b and int(x["End"]) >= a}
    fp = sum(x["acgh_status"] == "discordant" for x in xs)
    perf[name] = dict(tp=len(tp), fp=fp, rec=wilson(len(tp), 10), prec=wilson(len(tp), len(tp) + fp),
                      z=[(float(x["zscore"]), x["acgh_status"]) for x in xs])
    print(f"{name:13s} TP {len(tp):2d} FP {fp:3d}  recall {perf[name]['rec'][0]:.0%} {perf[name]['rec'][1]:.0%}-{perf[name]['rec'][2]:.0%}"
          f"  precision {perf[name]['prec'][0]:.1%} {perf[name]['prec'][1]:.0%}-{perf[name]['prec'][2]:.0%}")

order = sorted(perf, key=lambda n: -perf[n]["prec"][0])   # top row = highest precision
y = {n: len(order) - 1 - i for i, n in enumerate(order)}
CHOSEN = ("DECoN", "ClearCNV")
TP_C, FP_C = "#0072B2", "#D55E00"

plt.rcParams.update({"font.size": 7, "pdf.fonttype": 42, "axes.spines.top": False, "axes.spines.right": False})
fig, axes = plt.subplots(1, 3, figsize=(170 * MM, 92 * MM), sharey=True, gridspec_kw=dict(width_ratios=[2.3, 1, 1.25]))
fig.subplots_adjust(left=0.125, right=0.985, top=0.95, bottom=0.17, wspace=0.12)
for ax in axes:
    for n in CHOSEN:
        ax.axhspan(y[n] - 0.45, y[n] + 0.45, color="#EBEBEB", zorder=0, lw=0)

ax = axes[0]
random.seed(123)
for n in order:
    if n == "panelcn.MOPS":   # reports no confidence metric (z set to 0)
        ax.text(0, y[n], "no confidence metric", ha="left", va="center", color="#6E6E6E", fontsize=6)
        continue
    for st, colr in (("discordant", FP_C), ("concordant", TP_C)):   # true positives drawn on top
        zs = [z for z, s in perf[n]["z"] if s == st]
        ax.scatter(zs, [y[n] + random.uniform(-0.25, 0.25) for _ in zs], s=5, color=colr, alpha=0.6, lw=0)
# TP and FP counts in a column at the right of panel a
for n in order:
    ax.text(12.6, y[n], str(perf[n]["tp"]), ha="right", va="center", color=TP_C)
    ax.text(14.6, y[n], str(perf[n]["fp"]), ha="right", va="center", color=FP_C)
ax.text(12.6, len(order) - 0.45, "TP", ha="right", va="center", color=TP_C, fontweight="bold")
ax.text(14.6, len(order) - 0.45, "FP", ha="right", va="center", color=FP_C, fontweight="bold")
ax.set_xlim(-2.6, 14.9); ax.set_xticks([-2, 0, 2, 4, 6, 8, 10])
ax.set_xlabel("Confidence metric (z-score within caller)")
ax.set_yticks([y[n] for n in order], order)
for lab in ax.get_yticklabels():
    if lab.get_text() in CHOSEN:
        lab.set_fontweight("bold")
ax.tick_params(axis="y", length=0)
ax.scatter([], [], s=12, color=TP_C, label="true positive"); ax.scatter([], [], s=12, color=FP_C, label="false positive")
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=2, frameon=False, handletextpad=0.2)

for ax, key, lab in ((axes[1], "rec", "Recall (%)"), (axes[2], "prec", "Precision (%)")):
    for n in order:
        p, lo, hi = perf[n][key]
        k = "#1A1A1A" if n in CHOSEN else "#8C8C8C"
        ax.plot([100 * lo, 100 * hi], [y[n]] * 2, color=k, lw=1)
        ax.plot(100 * p, y[n], "o", ms=3.5, color=k)
        if key == "prec":
            ax.text(118, y[n], f"{perf[n]['tp']}/{perf[n]['tp'] + perf[n]['fp']}", ha="right", va="center", color=k)
    ax.set_xlim(0, 120 if key == "prec" else 104); ax.set_xticks([0, 25, 50, 75, 100]); ax.set_xlabel(lab)
    ax.tick_params(axis="y", length=0)
axes[0].set_ylim(-0.6, len(order) - 0.05)
for ax, letter in zip(axes, "abc"):
    ax.text(-0.04 if letter != "a" else -0.255, 1.0, letter, transform=ax.transAxes, fontsize=9, fontweight="bold", va="bottom")
fig.savefig(sys.argv[3] + ".pdf"); fig.savefig(sys.argv[3] + ".png", dpi=300)
