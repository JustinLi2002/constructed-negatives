#!/usr/bin/env python3
"""Two figures: later labels by baseline region, and coverage profiles by sampling rule.

Every plotted value is read from an existing result file:
  GO follow-up       identification_go/work/g02_gpi_results.tsv
  VEP time split     identification_vep/work/s07_main.tsv, s07_derived.tsv
  VEP comparisons    identification_vep/work/s04_results.tsv, s05_vus_target.tsv, s08_results.tsv
  Coverage profiles  paper2_biology_followup/final_profiles/coverage_profiles.tsv
Outputs (this folder): fig_later_labels.{png,pdf}, fig_rule_profiles.{png,pdf}, plotted_values.tsv

    python -I make_new_figures.py

Colours encode what eligibility depends on (validated as a set, all pairs, light mode):
prior annotation #2a78d6, network degree #EE6677, allele frequency #228833, review level #AA3377.
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedFormatter, FixedLocator, NullLocator

HERE = os.path.dirname(os.path.abspath(__file__))
DL = os.path.dirname(HERE)
GO = os.path.join(DL, "identification_go", "work")
VEP = os.path.join(DL, "identification_vep", "work")
PROF = os.path.join(DL, "paper2_biology_followup", "final_profiles", "coverage_profiles.tsv")

plt.rcParams.update({"font.size": 8, "axes.linewidth": 0.6,
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "figure.dpi": 200, "savefig.bbox": "tight", "pdf.fonttype": 42})
ANNOT, DEGREE, FREQ, REVIEW = "#2a78d6", "#EE6677", "#228833", "#AA3377"
INK, MUTED = "0.15", "0.45"
VALUES = []


def keep(fig, panel, series, x, y, lo=np.nan, hi=np.nan, n=np.nan):
    VALUES.append(dict(figure=fig, panel=panel, series=series, x=x, y=y, lo=lo, hi=hi, n=n))


def expit(z):
    return 1 / (1 + np.exp(-z))


def logit(p):
    return np.log(p / (1 - p))


# ======================= Figure: where later labels fall =======================
go = pd.read_csv(os.path.join(GO, "g02_gpi_results.tsv"), sep="\t")
go = go[(go.termset == "primary_3_300") & (go.base == "primary") & (go.ns == "all")].set_index("rule")
GO_PTS = {}
for rule in ("SB", "SIB", "SB-exp", "D3", "D10"):
    r = go.loc[rule]
    W = r.den_U / (r.den_O + r.den_U)
    s = r.num_U / (r.num_O + r.num_U)
    assert np.isclose(W, r.W) and np.isclose(s, r.share_of_gains_in_U)
    GO_PTS[rule] = (W, s, int(r.num_U), int(r.num_O + r.num_U))

m = pd.read_csv(os.path.join(VEP, "s07_main.tsv"), sep="\t")
m = m[m.analysis == "primary"].set_index("region")
der = pd.read_csv(os.path.join(VEP, "s07_derived.tsv"), sep="\t")
sU = der[(der.analysis == "primary") & (der.quantity == "s_U")].iloc[0]
nO, nU = int(m.loc["O", "n"]), int(m.loc["U", "n"])
xO, xU = int(m.loc["O", "BLB_1plus"]), int(m.loc["U", "BLB_1plus"])
W_vep, s_vep = nU / (nO + nU), xU / (xO + xU)
assert np.isclose(s_vep, sU.estimate)

fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 3.5), gridspec_kw={"width_ratios": [1.2, 1]})
fig.subplots_adjust(wspace=0.62)
BOX = dict(fc="white", ec="none", pad=0.4, alpha=0.9)

# ---- a: W against the share of later labels in U, logit axes ----
TOP = 0.99999
a.set_xscale("logit")
a.set_yscale("logit")
ticks = [0.1, 0.5, 0.9, 0.99, 0.999, 0.9999]
labels = ["10%", "50%", "90%", "99%", "99.9%", "99.99%"]
for axis in (a.xaxis, a.yaxis):
    axis.set_major_locator(FixedLocator(ticks))
    axis.set_major_formatter(FixedFormatter(labels))
    axis.set_minor_locator(NullLocator())
a.tick_params(labelsize=6.8)
a.set_xlim(0.08, TOP)
a.set_ylim(0.02, TOP)
z = np.linspace(logit(0.08), logit(TOP), 300)
REF = [(1.0, "-", 0.8, "proportion later labelled, U = O"), (0.3, (0, (3, 2)), 0.7, "U = 0.3 × O"),
       (0.1, (0, (1, 1.5)), 0.7, "U = 0.1 × O")]
for ratio, ls, lw, text in REF:
    a.plot(expit(z), expit(z + np.log(ratio)), color="0.68", lw=lw, ls=ls, zorder=1)
DEPTH = Line2D([], [], marker="o", ls="none", ms=3.6, mfc="white", mec="0.5", mew=0.8,
               label="GO depth rule: ≥k experimental terms")
a.legend(handles=[DEPTH] + [Line2D([], [], color="0.6", lw=lw, ls=ls, label=text) for _, ls, lw, text in REF],
         frameon=False, fontsize=6.2, loc="upper left", handlelength=2.4, borderaxespad=0.2)
for rule, lab in (("SB-exp", "≥1"), ("D3", "≥3"), ("D10", "≥10")):
    W, s, num, tot = GO_PTS[rule]
    a.plot(W, s, "o", ms=3.6, mfc="white", mec="0.5", mew=0.8, zorder=3)
    a.annotate(lab, (W, s), xytext=(-4.5, 0.5), textcoords="offset points", fontsize=6.1, color=MUTED,
               ha="right", va="center", bbox=BOX)
    keep("later_labels", "a", f"GO {rule}", W, s, n=tot)
LEADER = dict(arrowstyle="-", color="0.55", lw=0.5, shrinkA=0, shrinkB=3)
for rule, mk, text, off, ha, va, arrow in (
        ("SB", "o", "GO same-branch: {num:,} of {tot:,} in U", (21, 0), "left", "center", LEADER),
        ("SIB", "s", "GO sibling\n{num:,} of {tot:,} in U", (7, -2), "left", "top", None)):
    W, s, num, tot = GO_PTS[rule]
    a.plot(W, s, mk, ms=5.2, color=ANNOT, mec="white", mew=0.6, zorder=4)
    a.annotate(text.format(num=num, tot=tot), (W, s), xytext=off, textcoords="offset points",
               fontsize=6.6, color=INK, ha=ha, va=va, bbox=BOX, zorder=5, arrowprops=arrow)
    keep("later_labels", "a", f"GO {rule}", W, s, n=tot)
lo = sU.boot_lo
a.annotate("", xy=(W_vep, TOP), xytext=(W_vep, lo),
           arrowprops=dict(arrowstyle="-|>", color=FREQ, lw=0.9, mutation_scale=6, shrinkA=0, shrinkB=0), zorder=3)
a.plot([W_vep], [lo], marker="_", ms=6, mew=0.9, color=FREQ, zorder=3)
a.plot(W_vep, s_vep, "D", ms=4.8, color=FREQ, mec="white", mew=0.6, zorder=5)
a.annotate(f"VEP R1, time split\n{xU:,} of {xO + xU:,} in U", (W_vep, s_vep), xytext=(-7, -10),
           textcoords="offset points", fontsize=6.6, color=INK, ha="right", va="top", bbox=BOX, zorder=5)
keep("later_labels", "a", "VEP R1 time split", W_vep, s_vep, lo, sU.boot_hi, xO + xU)
a.set_xlabel("Share of baseline candidates excluded")
a.set_ylabel("Share of later labels in U")
a.set_title("a   where later labels fall", loc="left", fontsize=8.5)

# ---- b: VEP comparisons by negative set ----
s04 = pd.read_csv(os.path.join(VEP, "s04_results.tsv"), sep="\t")
s05 = pd.read_csv(os.path.join(VEP, "s05_vus_target.tsv"), sep="\t")
s08 = pd.read_csv(os.path.join(VEP, "s08_results.tsv"), sep="\t")
PAIRS = [("pg_BayesDel (addAF)", "pg_BayesDel (noAF)", "BayesDel\naddAF vs noAF"),
         ("am", "ESM1b_comb", "AlphaMissense\nvs ESM1b"), ("am", "revel", "AlphaMissense\nvs REVEL")]
EST = [("R1-eligible benign controls", "s", "0.2", "white"),
       ("all benign controls", "o", "0.2", "0.2"),
       ("controls weighted to VUS frequencies", "^", "0.2", "white"),
       ("VUS later classified benign (time split)", "D", FREQ, FREQ)]
yt, ytl = [], []
for g, (A, B_, name) in enumerate(PAIRS):
    base = (len(PAIRS) - 1 - g) * 1.45
    yt.append(base)
    ytl.append(name)
    r4 = s04[(s04.A == A) & (s04.B == B_) & (s04.rule == "R1")].iloc[0]
    r5 = s05[(s05.A == A) & (s05.B == B_) & (s05.row == "D_vus")].iloc[0]
    r8 = s08[(s08.A == A) & (s08.B == B_) & (s08.row == "newly_benign_all")].iloc[0]
    est = [(r4.D_O, r4.D_O_lo, r4.D_O_hi), (r4.D_target, r4.D_target_lo, r4.D_target_hi),
           (r5.delta, r5.lo, r5.hi),
           (r8.delta, r8.lo, r8.hi) if str(r8.analysed) == "True" else None]
    for i, (e, (lab, mk, col, fc)) in enumerate(zip(est, EST)):
        y = base + 0.39 - i * 0.26
        if e is None:
            b.text(0.0012, y, f"{int(r8.n_neg)} scored by both; not compared", fontsize=6.2, color=MUTED,
                   va="center", ha="left", style="italic")
            keep("later_labels", "b", f"{name.replace(chr(10), ' ')} | {lab}", np.nan, y, n=int(r8.n_neg))
            continue
        d, l, h = e
        b.errorbar(d, y, xerr=[[d - l], [h - d]], fmt=mk, ms=4.2, color=col, mfc=fc, mec=col, mew=0.9,
                   elinewidth=0.9, capsize=0, zorder=3)
        if i == 3:
            b.text(max(h + 0.0015, 0.0012), y, f"{int(r8.n_neg):,} scored by both", fontsize=6.2,
                   color=MUTED, va="center", ha="left", style="italic")
        keep("later_labels", "b", f"{name.replace(chr(10), ' ')} | {lab}", d, y, l, h,
             int(r8.n_neg) if i == 3 else np.nan)
b.axvline(0, color="0.45", lw=0.7, ls=":", zorder=1)
b.set_yticks(yt)
b.set_yticklabels(ytl, fontsize=7)
b.tick_params(axis="y", length=0)
b.spines["left"].set_visible(False)
b.set_ylim(-0.75, (len(PAIRS) - 1) * 1.45 + 0.7)
b.set_xlim(-0.03, 0.046)
b.set_xlabel("AUROC difference, model A − model B")
b.set_title("b   variant predictors by negative set", loc="left", fontsize=8.5)
handles = [Line2D([], [], marker=mk, color=col, mfc=fc, mec=col, mew=0.9, ms=4.2, ls="none", label=lab)
           for lab, mk, col, fc in EST]
b.legend(handles=handles, frameon=False, fontsize=6.5, loc="upper left", bbox_to_anchor=(-0.42, -0.2),
         ncol=2, handletextpad=0.3, columnspacing=1.0)
fig.savefig(os.path.join(HERE, "fig_later_labels.png"), dpi=300)
fig.savefig(os.path.join(HERE, "fig_later_labels.pdf"))
plt.close(fig)

# ======================= Figure: which part each rule excludes =======================
c = pd.read_csv(PROF, sep="\t")
LIT = ["1-9", "10-49", "50-199", ">=200"]
LEN = ["<300", "300-699", ">=700"]
LIT_LAB = ["1–9", "10–49", "50–199", "≥200"]
LEN_LAB = ["<300", "300–699", "≥700"]


def profile(task, rule, feature, groups, scope, pair=False):
    d = c[(c.task == task) & (c.rule == rule) & (c.feature == feature) & (c.scope == scope)]
    d = d[d.group_b == d.group_a] if pair else d[d.group_b.isna()]
    d = d.set_index("group_a").reindex(groups)
    assert d.total.notna().all(), (task, rule, feature)
    return (100 * d.U / d.total).to_numpy(), d.total.to_numpy()


PTM_TASKS = ["phosphorylation_st", "phosphorylation_y", "ubiquitination_k", "sumoylation_k",
             "acetylation_k", "methylation_k", "methylation_r", "glycosylation_n"]
COLS = [("GO", "protein–term pairs"), ("PTM", "candidate negative sites"), ("Interactions", "non-edges or proteins"),
        ("VEP", "benign missense variants")]
# (column, task, rule, scope, pair-level, colour, linestyle, marker, legend label)
LINES = [(0, "GO", "SB", "all", False, ANNOT, "-", "o", "same-branch"),
         (0, "GO", "SIB", "all", False, ANNOT, "--", "s", "sibling"),
         (1, "PTM", "phosphorylation_st", "reconstruction", False, ANNOT, "-", "o", "phospho S/T"),
         (2, "PPI", "degree_product", "STRING700", True, DEGREE, "-", "o", "prefilter, pairs"),
         (2, "PPI", "released_negative_presence", "UPNA", False, DEGREE, "--", "s", "released, proteins"),
         (3, "VEP", "R1", "benign_controls", False, FREQ, "-", "o", "R1"),
         (3, "VEP", "R2", "benign_controls", False, REVIEW, "-.", "^", "R2"),
         (3, "VEP", "R3", "benign_controls", False, ANNOT, "--", "s", "R3")]
fig, axes = plt.subplots(2, 4, figsize=(7.2, 4.6), sharey=True)
fig.subplots_adjust(wspace=0.12, hspace=0.62)
for row, (feature, groups, glab, xlab) in enumerate((("literature", LIT, LIT_LAB, "linked publications"),
                                                      ("length", LEN, LEN_LAB, "residues"))):
    x = np.arange(len(groups))
    for col in range(4):
        ax = axes[row, col]
        if col == 1:
            for t in PTM_TASKS[1:]:
                y, _ = profile("PTM", t, feature, groups, "reconstruction")
                ax.plot(x, y, color=ANNOT, lw=0.7, alpha=0.35, zorder=2,
                        label="other 7 tasks" if t == PTM_TASKS[1] else None)
                keep("rule_profiles", feature, f"PTM {t}", list(groups), list(np.round(y, 3)))
        for cidx, task, rule, scope, pair, colr, ls, mk, lab in LINES:
            if cidx != col:
                continue
            y, n = profile(task, rule, feature, groups, scope, pair)
            ax.plot(x, y, color=colr, ls=ls, lw=1.3, marker=mk, ms=3.8, mfc=colr if ls == "-" else "white",
                    mec=colr, mew=0.9, zorder=3, label=lab)
            keep("rule_profiles", feature, f"{task} {rule}", list(groups), list(np.round(y, 3)), n=list(n))
        ax.set_xticks(x)
        ax.set_xticklabels(glab, fontsize=6.6)
        ax.set_xlim(-0.35, len(groups) - 0.65)
        ax.set_ylim(-3, 103)
        ax.set_yticks([0, 25, 50, 75, 100])
        ax.grid(axis="y", color="0.9", lw=0.5, zorder=0)
        ax.set_xlabel(xlab, fontsize=7, color="0.3")
        if row == 0:
            ax.set_title(f"{COLS[col][0]}\n", fontsize=8, loc="center", pad=2)
            ax.text(0.5, 1.02, COLS[col][1], transform=ax.transAxes, fontsize=6.6, color=MUTED, ha="center",
                    va="bottom")
            leg_loc = {0: "center right", 1: "lower left", 2: "lower right", 3: "lower left"}[col]
            ax.legend(frameon=False, fontsize=6.2, loc=leg_loc, handlelength=2.2, borderaxespad=0.2)
        if col == 0:
            ax.set_ylabel("Excluded share (%)")
axes[0, 0].text(-0.42, 1.24, "a   by linked publications per gene", transform=axes[0, 0].transAxes,
                fontsize=8.5, ha="left", va="bottom")
axes[1, 0].text(-0.42, 1.08, "b   by protein length", transform=axes[1, 0].transAxes, fontsize=8.5,
                ha="left", va="bottom")
key = [Line2D([], [], color=cl, lw=1.6, label=lab) for cl, lab in
       ((ANNOT, "prior annotation"), (DEGREE, "network degree"), (FREQ, "allele frequency"),
        (REVIEW, "review level"))]
fig.legend(handles=key, title="Eligibility depends on", title_fontsize=6.8, fontsize=6.6, frameon=False,
           ncol=4, loc="lower center", bbox_to_anchor=(0.5, -0.06))
fig.savefig(os.path.join(HERE, "fig_rule_profiles.png"), dpi=300)
fig.savefig(os.path.join(HERE, "fig_rule_profiles.pdf"))
plt.close(fig)

pd.DataFrame(VALUES).to_csv(os.path.join(HERE, "plotted_values.tsv"), sep="\t", index=False)
print("wrote fig_later_labels and fig_rule_profiles (png, pdf) and plotted_values.tsv")
