#!/usr/bin/env python3
"""Aggregate per-BAM mosdepth + flagstat outputs into sample-, run- and cohort-level
summary statistics for the consented DNAscreen BAMs (3427651_Covered targets, hg38).

Depth = mosdepth, duplicates / secondary / QC-fail / unmapped excluded, MAPQ >= 20.
"""
import glob, os, re
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
RES = os.path.join(HERE, "results")
os.makedirs(RES, exist_ok=True)
THR = [20, 50, 100, 200, 500]
REP_RUNS = [6, 13, 14, 18, 29, 33]   # cluster-representative runs used for simulations (Sec. 3.3.3)


def flagstat(path):
    d = {}
    for line in open(path):
        qc, _, name = line.rstrip("\n").split("\t")
        d[name] = qc
    return d


rows, target_means = [], {}
for fs in sorted(glob.glob(f"{OUT}/run*/*.flagstat.tsv")):
    run = fs.split("/")[-2]
    s = os.path.basename(fs).replace(".flagstat.tsv", "")
    pre = fs.replace(".flagstat.tsv", "")
    f = flagstat(fs)
    if "primary" not in f or not os.path.exists(f"{pre}.thresholds.bed.gz"):
        print(f"WARNING: incomplete output, skipped: {run}/{s}")
        continue
    reg =pd.read_csv(f"{pre}.regions.bed.gz", sep="\t", header=None,
                      names=["chrom", "start", "end", "name", "mean"])
    th = pd.read_csv(f"{pre}.thresholds.bed.gz", sep="\t")
    L = (reg.end - reg.start).values
    m = reg["mean"].values
    mean_depth = np.sum(m * L) / L.sum()          # base-weighted mean over all target bases
    primary = int(f["primary"])
    dups = int(f["primary duplicates"])
    r = dict(run=run, run_num=int(run[3:]), sample=s,
             total_reads=int(f["total (QC-passed reads + QC-failed reads)"]),
             primary_reads=primary,
             pct_mapped=float(f["primary mapped %"].rstrip("%")) if "primary mapped %" in f else np.nan,
             pct_duplicates=100 * dups / primary if primary else np.nan,
             mean_target_depth=mean_depth,
             median_target_depth=float(np.median(m)),
             min_target_depth=float(m.min()),
             cv_target_depth=float(np.std(m) / np.mean(m)) if np.mean(m) > 0 else np.nan)
    r["pct_targets_ge_0.2x_mean"] = 100 * float(np.mean(m >= 0.2 * mean_depth))
    for t in THR:
        r[f"pct_target_bases_ge_{t}x"] = 100 * th[f"{t}X"].sum() / L.sum()
    rows.append(r)
    target_means[s] = pd.Series(m, index=reg["name"] + "|" + reg["chrom"] + ":" + reg["start"].astype(str))

df = pd.DataFrame(rows)
df.sort_values(["run_num", "sample"]).to_csv(f"{RES}/per_sample_bam_summary.tsv", sep="\t", index=False, float_format="%.4g")

# Per-target depth matrix (targets x samples), normalised per sample (= depth profile input to CNV callers)
tm = pd.DataFrame(target_means)
tm.to_csv(f"{RES}/per_target_mean_depth_matrix.tsv.gz", sep="\t", float_format="%.2f")

metrics = ["total_reads", "pct_duplicates", "mean_target_depth", "median_target_depth",
           "cv_target_depth", "pct_targets_ge_0.2x_mean"] + [f"pct_target_bases_ge_{t}x" for t in THR]


def describe(x):
    q = x.quantile([0, .01, .05, .25, .5, .75, .95, .99, 1]).values
    return pd.Series(dict(n=x.size, mean=x.mean(), sd=x.std(), min=q[0], p1=q[1], p5=q[2], q1=q[3],
                          median=q[4], q3=q[5], p95=q[6], p99=q[7], max=q[8]))


cohort = pd.DataFrame({k: describe(df[k]) for k in metrics}).T
cohort.to_csv(f"{RES}/cohort_summary.tsv", sep="\t", float_format="%.4g")

per_run = df.groupby(["run_num", "run"]).agg(
    n_bams=("sample", "size"),
    median_reads=("total_reads", "median"),
    median_pct_dup=("pct_duplicates", "median"),
    mean_depth_median=("mean_target_depth", "median"),
    mean_depth_q1=("mean_target_depth", lambda x: x.quantile(.25)),
    mean_depth_q3=("mean_target_depth", lambda x: x.quantile(.75)),
    mean_depth_min=("mean_target_depth", "min"),
    mean_depth_max=("mean_target_depth", "max"),
    median_pct_ge_100x=("pct_target_bases_ge_100x", "median"),
    median_cv_target=("cv_target_depth", "median"),
).reset_index().drop(columns="run_num")
per_run["sim_representative_run"] = per_run.run.isin([f"run{r}" for r in REP_RUNS])
per_run.to_csv(f"{RES}/per_run_summary.tsv", sep="\t", index=False, float_format="%.4g")

# ---- Figures ----
fig, ax = plt.subplots(1, 2, figsize=(12, 4.2), gridspec_kw=dict(width_ratios=[1, 2.3]))
md = df["mean_target_depth"]
ax[0].hist(md, bins=80, color="#4C72B0")
for q, ls in [(.5, "-"), (.05, ":"), (.95, ":")]:
    ax[0].axvline(md.quantile(q), color="k", ls=ls, lw=1)
ax[0].set_xlabel("Mean target depth (dedup, MAPQ≥20)")
ax[0].set_ylabel("BAMs")
ax[0].set_title(f"n = {len(df)} BAMs; median {md.median():.0f}× (5–95%: {md.quantile(.05):.0f}–{md.quantile(.95):.0f}×)", fontsize=9)
order = sorted(df.run_num.unique())
bp = ax[1].boxplot([df.loc[df.run_num == r, "mean_target_depth"] for r in order], tick_labels=order,
                   showfliers=True, flierprops=dict(markersize=2), patch_artist=True)
for box, r in zip(bp["boxes"], order):
    box.set_facecolor("#DD8452" if r in REP_RUNS else "#D0D8E8")
ax[1].set_xlabel("Sequencing run (orange = simulation representative runs, Sec. 3.3.3)")
ax[1].set_ylabel("Mean target depth")
fig.tight_layout()
fig.savefig(f"{RES}/mean_depth_distribution.pdf"); fig.savefig(f"{RES}/mean_depth_distribution.png", dpi=200)

fig, ax = plt.subplots(1, 3, figsize=(13, 3.8))
ax[0].hist(df["total_reads"] / 1e6, bins=80, color="#55A868"); ax[0].set_xlabel("Total reads (M)")
ax[1].hist(df["pct_duplicates"], bins=80, color="#C44E52"); ax[1].set_xlabel("% duplicate reads")
ax[2].hist(df["pct_target_bases_ge_100x"], bins=80, color="#8172B2"); ax[2].set_xlabel("% target bases ≥100×")
for a in ax: a.set_ylabel("BAMs")
fig.tight_layout()
fig.savefig(f"{RES}/other_qc_distributions.pdf"); fig.savefig(f"{RES}/other_qc_distributions.png", dpi=200)

# Normalised per-target depth profile: each sample's target means / its own mean (what read-depth CNV callers compare)
norm = tm / tm.mean(axis=0)
qs = norm.quantile([.05, .25, .5, .75, .95], axis=1).T
fig, ax = plt.subplots(figsize=(13, 3.8))
x = np.arange(len(qs))
ax.fill_between(x, qs[.05], qs[.95], color="#4C72B0", alpha=.2, label="5–95%")
ax.fill_between(x, qs[.25], qs[.75], color="#4C72B0", alpha=.45, label="IQR")
ax.plot(x, qs[.5], color="k", lw=.8, label="median")
ax.set_xlabel(f"Capture target (n = {len(qs)}, genomic order)"); ax.set_ylabel("Target depth / sample mean")
ax.legend(fontsize=8); fig.tight_layout()
fig.savefig(f"{RES}/normalised_target_depth_profile.pdf"); fig.savefig(f"{RES}/normalised_target_depth_profile.png", dpi=200)

print(cohort.to_string(float_format=lambda v: f"{v:.4g}"))
print()
print(per_run.to_string(index=False, float_format=lambda v: f"{v:.4g}"))
