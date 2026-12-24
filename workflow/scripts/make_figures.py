#!/usr/bin/env python3
"""README figures, made only from the small tables in results/ (no cluster access needed).

  fig1_hg002_strata.png   HG002: where the truth is not covered, and where differences fall,
                          per genomic stratum and assembly mode (official Q100 annotation)
  fig2_qv.png             HG002: Merqury QV (reference-free) vs QV measured against the truth
  fig3_ksa001_chrX.png    KSA001: coverage of the paternal X along the chromosome, trio vs Hi-C
  fig4_phasing.png        phasing differences per het site (trio, Hi-C; HG002 vs KSA001) and
                          yak hamming error of the references vs our trio assemblies

Usage: python workflow/scripts/make_figures.py [results_dir] [out_dir]
"""
import glob
import math
import os
import sys

import matplotlib
import matplotlib.ticker

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

RES = sys.argv[1] if len(sys.argv) > 1 else "results"
OUT = sys.argv[2] if len(sys.argv) > 2 else os.path.join(RES, "figures")
os.makedirs(OUT, exist_ok=True)

MODES = ["trio", "hic", "hifi_only"]
MODE_LABEL = {"trio": "Trio", "hic": "Hi-C", "hifi_only": "HiFi-only"}
COLOR = {"trio": "#0072B2", "hic": "#009E73", "hifi_only": "#E69F00"}  # Okabe-Ito
TRIO_COLOR = {"HG002": "#555555", "KSA001": "#CC79A7"}
HAP_MARK = {"paternal": "o", "maternal": "s"}

plt.rcParams.update({
    "font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
    "axes.titlesize": 11, "axes.titleweight": "bold", "axes.titlelocation": "left",
    "legend.frameon": False, "savefig.dpi": 200, "savefig.bbox": "tight",
})


def split_label(df):
    # 'HG002:trio_vs_paternal' -> trio, paternal
    t = df["label"].str.extract(r"^(?P<trio>[^:]+):(?P<mode>.+)_vs_(?P<ref>paternal|maternal)$")
    return pd.concat([df, t], axis=1)


def qv(per_mb):
    return -10 * math.log10(per_mb / 1e6)


def grouped(ax, cats, values, ylabel, log=False, fmt=None):
    """values[(mode, cat)] -> {ref: value}; bar = mean of the two haplotypes, markers = each."""
    w = 0.26
    for i, m in enumerate(MODES):
        for j, c in enumerate(cats):
            v = values[(m, c)]
            x = j + (i - 1) * w
            ax.bar(x, sum(v.values()) / len(v), w * 0.92, color=COLOR[m],
                   label=MODE_LABEL[m] if j == 0 else None)
            for ref, y in v.items():
                ax.plot(x, y, HAP_MARK[ref], ms=3.5, mfc="white", mec="black", mew=0.7, zorder=3)
    ax.set_xticks(range(len(cats)))
    ax.set_xticklabels(cats)
    ax.set_ylabel(ylabel)
    if log:
        ax.set_yscale("log")
    if fmt:
        ax.yaxis.set_major_formatter(fmt)


# ---------------------------------------------------------------- figure 1
s = split_label(pd.read_csv(f"{RES}/strata/HG002/strata_summary.tsv", sep="\t"))
cats = ["satellite", "segdup", "str", "rest"]
cat_label = {"satellite": "Satellites", "segdup": "Segmental\nduplications", "str": "Homopolymers\n(≥10 bp)",
             "rest": "Rest of\ngenome"}
gap, dif = {}, {}
for m in MODES:
    for c in cats:
        sub = s[(s["mode"] == m) & (s["category"] == c)]
        gap[(m, cat_label[c])] = dict(zip(sub["ref"], 100 * sub["gap_frac"]))
        dif[(m, cat_label[c])] = dict(zip(sub["ref"], sub["diffs_per_mb"]))
labels = [cat_label[c] for c in cats]
fig, axes = plt.subplots(1, 2, figsize=(10, 3.6))
grouped(axes[0], labels, gap, "Truth not covered (%)")
axes[0].set_title("a  Missing sequence")
grouped(axes[1], labels, dif, "Differences per Mb (log scale)", log=True,
        fmt=matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
axes[1].set_title("b  Differences from the truth")
for ax in axes:
    ax.tick_params(axis="x", labelsize=9)
h, l = axes[0].get_legend_handles_labels()
h += [plt.Line2D([], [], ls="", marker=HAP_MARK[r], mfc="white", mec="black") for r in HAP_MARK]
l += ["paternal truth", "maternal truth"]
fig.legend(h, l, loc="upper center", ncol=5, bbox_to_anchor=(0.5, 1.07))
fig.text(0.5, -0.04, "HG002 against the Q100 v1.1 genome; the truth's own low-confidence regions excluded. "
         "Bars: mean of both haplotypes.", ha="center", fontsize=8, color="#444444")
fig.savefig(f"{OUT}/fig1_hg002_strata.png")
plt.close(fig)

# ---------------------------------------------------------------- figure 2
mq = {}
for m in MODES:
    q = pd.read_csv(f"{RES}/eval/HG002/merqury_{m}/{m}.qv", sep="\t", header=None)
    mq[m] = float(q.loc[q[0] == "Both", 3].iloc[0])
truth = {}
for m in MODES:
    sub = s[(s["mode"] == m) & (s["category"] == "all_but_issues")]
    truth[m] = {r: qv(v) for r, v in zip(sub["ref"], sub["diffs_per_mb"])}
fig, ax = plt.subplots(figsize=(5.2, 3.6))
for i, m in enumerate(MODES):
    ax.bar(i - 0.2, mq[m], 0.36, color=COLOR[m], alpha=0.35, edgecolor=COLOR[m])
    t = truth[m]
    ax.bar(i + 0.2, sum(t.values()) / 2, 0.36, color=COLOR[m])
    for ref, y in t.items():
        ax.plot(i + 0.2, y, HAP_MARK[ref], ms=3.5, mfc="white", mec="black", mew=0.7, zorder=3)
    ax.text(i - 0.2, mq[m] / 2, f"{mq[m]:.0f}", ha="center", va="center", fontsize=9, fontweight="bold")
    ax.text(i + 0.2, sum(t.values()) / 4, f"{sum(t.values()) / 2:.0f}", ha="center", va="center",
            fontsize=9, fontweight="bold", color="white")
ax.set_xticks(range(len(MODES)))
ax.set_xticklabels([MODE_LABEL[m] for m in MODES])
ax.set_ylabel("QV (higher = fewer errors)")
ax.set_ylim(0, 80)
ax.legend([plt.Rectangle((0, 0), 1, 1, fc="#bbbbbb", alpha=0.5, ec="#888888"),
           plt.Rectangle((0, 0), 1, 1, fc="#666666")],
          ["Merqury (k-mers, no reference)", "Against the HG002 truth"], loc="lower right", fontsize=8)
ax.set_title("Merqury cannot see phasing errors")
fig.text(0.5, -0.05, "HG002. Truth-based QV over all sequence except the truth's low-confidence regions.",
         ha="center", fontsize=8, color="#444444")
fig.savefig(f"{OUT}/fig2_qv.png")
plt.close(fig)

# ---------------------------------------------------------------- figure 3
fig, ax = plt.subplots(figsize=(9, 2.8))
for m in ["trio", "hic"]:
    w = pd.read_csv(f"{RES}/strata_derived/KSA001/{m}.paternal.windows_1mb.tsv", sep="\t")
    w = w[w["chrom"].astype(str) == "X"]
    frac = 100 * w["covered_bp"] / (w["end"] - w["start"])
    ax.step(w["start"] / 1e6, frac, where="post", color=COLOR[m], lw=1.2,
            label=f"{MODE_LABEL[m]} ({100 * w['covered_bp'].sum() / (w['end'] - w['start']).sum():.1f}% covered)")
ax.set_xlabel("Position on the paternal X of the KSA001 reference (Mb)")
ax.set_ylabel("Covered (%)")
ax.set_ylim(-3, 103)
ax.legend(loc="lower left", fontsize=8)
ax.set_title("Trio mode loses about half of the father's X in a daughter")
fig.text(0.5, -0.14, "1 Mb windows. Trio: hap1 (paternal by construction). Hi-C: the haplotype that matches the "
         "paternal X.", ha="center", fontsize=8, color="#444444")
fig.savefig(f"{OUT}/fig3_ksa001_chrX.png")
plt.close(fig)

# ---------------------------------------------------------------- figure 4
rows = []
for f in glob.glob(f"{RES}/phase_runs/*.summary.tsv"):
    trio, ref = os.path.basename(f).split(".")[:2]
    d = pd.read_csv(f, sep="\t")
    for _, r in d.iterrows():
        rows.append((trio, ref, r["mode"], 1000 * r["differences"] / r["sites_scored"]))
pr = pd.DataFrame(rows, columns=["trio", "ref", "mode", "per_1000"])


def yak_h(path):
    for line in open(path):
        if line.startswith("H\t"):
            return 100 * float(line.split("\t")[3])
    return float("nan")


fig, axes = plt.subplots(1, 2, figsize=(10, 3.6), gridspec_kw={"width_ratios": [1, 1]})
ax = axes[0]
for i, m in enumerate(["trio", "hic"]):
    for k, t in enumerate(["HG002", "KSA001"]):
        sub = pr[(pr["trio"] == t) & (pr["mode"] == m)]
        x = i + (k - 0.5) * 0.38
        ax.bar(x, sub["per_1000"].mean(), 0.34, color=TRIO_COLOR[t], label=t if i == 0 else None)
        for _, r in sub.iterrows():
            ax.plot(x, r["per_1000"], HAP_MARK[r["ref"]], ms=3.5, mfc="white", mec="black", mew=0.7, zorder=3)
ax.set_xticks([0, 1])
ax.set_xticklabels(["Trio", "Hi-C"])
ax.set_ylabel("Other parent's base, per 1,000 het SNVs")
ax.set_title("a  Phasing differences against the reference")
ax.legend(fontsize=8, loc="upper left")

ax = axes[1]
for k, t in enumerate(["HG002", "KSA001"]):
    for i, (src, lab) in enumerate([("reference", "Reference"), ("trio", "Our trio assembly")]):
        vals = []
        for ref, hap in [("paternal", "hap1"), ("maternal", "hap2")]:
            p = (f"{RES}/eval/{t}/reference.{ref}.trioeval.txt" if src == "reference"
                 else f"{RES}/eval/{t}/trio.{hap}.trioeval.txt")
            vals.append((ref, yak_h(p)))
        x = k + (i - 0.5) * 0.38
        ax.bar(x, sum(v for _, v in vals) / 2, 0.34, color=TRIO_COLOR[t], alpha=1 if i == 0 else 0.45,
               label=lab if k == 0 else None)
        for ref, v in vals:
            ax.plot(x, v, HAP_MARK[ref], ms=3.5, mfc="white", mec="black", mew=0.7, zorder=3)
ax.set_xticks([0, 1])
ax.set_xticklabels(["HG002", "KSA001"])
ax.set_ylabel("yak hamming error (%)")
ax.set_title("b  Parental k-mer score: reference vs assembly")
ax.legend(fontsize=8, loc="upper left")
fig.text(0.5, -0.05, "a: het SNVs outside satellites and the truth's low-confidence regions, in sequence the "
         "assembly covers. b: the near-perfect HG002 reference scores like our assembly, so yak mostly "
         "reflects the parents' data.", ha="center", fontsize=8, color="#444444", wrap=True)
fig.savefig(f"{OUT}/fig4_phasing.png")
plt.close(fig)
print("figures written to", OUT)
