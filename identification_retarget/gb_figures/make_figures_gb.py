#!/usr/bin/env python3
"""Versions of the main figures for a 170 mm page width (a copy of make_figures.py).

Figures 1, 2 and 3 of the manuscript are figure1(), figure2() and figure4() of
the paper's make_figures.py, drawn from the same archived results. Changes from that script,
made so that key labels stay legible at a full page width of 170 mm:
  - Figures 1 and 2: legends at 8.5 pt (were 7.2 pt). Figure 1 legends hang below the axis labels
    (upper left at -0.31) instead of resting at -0.50. The panel c legends are pinned inside the
    figure's right edge and left out of tight_layout (gb_edge_legend), so their larger entries
    extend to the left instead of past the edge; the saved bounding box still holds them, and
    the full length of every axis label (gb_bbox_artists);
  - Figures 1 and 2: the panel c titles wrapped onto two lines, as figure5() already does for its
    panel b title, so that they do not run past the right edge either;
  - Figures 1 and 2: saved with a 0.02 in margin instead of 0.1 in. With the two changes above,
    the figures need less reduction to reach 170 mm, which enlarges all of their text;
  - Figure 1a: the threshold label T at 8.5 pt (was 7.5 pt); "no negatives drawn" keeps 7.2 pt,
    close to the largest size that fits inside the shaded band left of the threshold line;
  - Figure 2a: "maximum gap = 1" at 8.5 pt (was 7.2 pt), on two lines hanging from the top of the
    panel so that it stays clear of the curve and the title, on a white ground so the dotted
    W = 0.5 line it crosses (as before) does not run through its letters;
  - Figure 1c: the percentages above the bars at 8.5 pt and in a darker blue;
  - Figure 2a and 2c: logarithmic axes labelled 0.01, 0.1, 1, 10, 100 instead of powers of ten;
  - every figure written as PDF with TrueType fonts embedded (Figure_1.pdf, ...).
figure4() (Figure 3) is unchanged apart from its output file.

    FIGURE_OUT=<output folder> SCOPE_RESULT_DIR=<folder with the results_* files> \\
        python make_figures_gb.py [1] [2] [3]      (default: 1 2)
"""
import csv
import os
import sys
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np

OUT = os.environ.get("FIGURE_OUT", os.path.dirname(os.path.abspath(__file__)))
RESULT_DIR = os.environ.get("SCOPE_RESULT_DIR", ".")
os.makedirs(OUT, exist_ok=True)
plt.rcParams.update({"font.size": 8, "axes.linewidth": 0.6,
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "figure.dpi": 200, "savefig.bbox": "tight",
                     "pdf.fonttype": 42})

TASKS = ["Phospho S/T", "Phospho Y", "Ubiquitination K", "Sumoylation K",
         "Acetylation K", "Methylation K/R", "Methylation R", "N-Glyc N"]

# Numeric inputs are read from the condition-checked reanalysis outputs.
TASK_KEYS = dict(zip(TASKS, ["phosphorylation_st", "phosphorylation_y",
    "ubiquitination_k", "sumoylation_k", "acetylation_k", "methylation_k",
    "methylation_r", "glycosylation_n"]))
with open(os.path.join(RESULT_DIR, "results_scope_review_summary.tsv"), encoding="utf-8") as fh:
    REVIEW = {r["task"]: r for r in csv.DictReader(fh, delimiter="\t")}
def value(task, column):
    return float(REVIEW[TASK_KEYS[task]][column])
W_DEPLOY = {t: value(t, "W_reference") for t in TASKS}
DELTA_O_BENCH = {t: value(t, "delta_bench_legacy") for t in TASKS}
SCOPE = {t: (int(value(t, "d_min_A")), value(t, "A_pct")) for t in TASKS}
SCOPE_SCENARIO = {t: value(t, "B_scenario_pct") for t in TASKS}
# Protein bootstrap intervals for the split means (bootstrap_effects.py) and the
# within-O depth-tier scale h (calibrate_cstar.py, three tiers).
with open(os.path.join(RESULT_DIR, "results_bootstrap_means.tsv"), encoding="utf-8") as fh:
    BOOT = {r["task"]: r for r in csv.DictReader(fh, delimiter="\t")}
with open(os.path.join(RESULT_DIR, "results_calibration_summary.tsv"), encoding="utf-8") as fh:
    CALIB = {r["task"]: r for r in csv.DictReader(fh, delimiter="\t")}
def boot(task, column):
    return float(BOOT[TASK_KEYS[task]][column])
def calib(task, column):
    return float(CALIB[TASK_KEYS[task]][column])
with open(os.path.join(RESULT_DIR, "results_calibration_bootstrap.tsv"), encoding="utf-8") as fh:
    CALIB_BOOT = {r["task"]: r for r in csv.DictReader(fh, delimiter="\t")}
# results_shift_check.txt, r2 = 0.90, STRING physical >= 700
# (W, unobserved-mass term, within-region shift term)
SHIFT = [(0.4789, -0.0262, +0.0018), (0.7880, -0.1451, +0.0001),
         (0.9178, -0.2991, -0.0044)]
# Baseline-only metric diagnostic, with the same merged depth definition.
PRC_RESID = {}
with open(os.path.join(RESULT_DIR, "results_metric_review.txt"), encoding="utf-8") as fh:
    for line in fh:
        fields = line.split()
        if fields and fields[0] in TASK_KEYS.values():
            task = next(t for t, key in TASK_KEYS.items() if key == fields[0])
            PRC_RESID[task] = (float(fields[2]), float(fields[3]))
if set(PRC_RESID) != set(TASKS):
    raise ValueError("Metric output does not cover all eight tasks")
# results_threshold_tradeoff.txt, alpha = 0, mean over tasks
TRADE_T = [0, 1, 2, 3, 5, 10, 20]
TRADE_W = [0.000, 0.504, 0.613, 0.679, 0.757, 0.845, 0.916]
TRADE_FN = [0.2117, 0.1733, 0.1542, 0.1394, 0.1159, 0.0784, 0.0346]

NETS = [("string_phys_900", "STRING ≥900"), ("string_phys_700", "STRING ≥700"),
        ("biogrid_human", "BioGRID"), ("hippie_063", "HIPPIE")]
CB = ["#4477AA", "#EE6677", "#228833", "#CCBB44", "#66CCEE", "#AA3377"]
GB_LABEL = 8.5             # legends and key in-panel labels, Figures 1 and 2
GB_LEGEND_TOP = -0.31      # Figure 1 legends hang from here (axes fraction), clear of the axis labels
GB_PCT_COLOR = "#2B5079"   # Figure 1c percentages: CB[0] darkened
GB_INDENT = "    \u2005"   # 4 spaces + a four-per-em space = the advance of "c   " in DejaVu Sans,
                           # so a wrapped panel c title continues under its first word
GB_PAD = 0.02              # white margin (inches) around Figures 1 and 2 when saved; default 0.1


def plain_log_labels(axis):
    """Label a logarithmic axis 0.01, 0.1, 1, 10, ... rather than with powers of ten."""
    axis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: "%g" % v))
    axis.set_minor_formatter(matplotlib.ticker.NullFormatter())


def gb_edge_legend(fig, ax, y, **kw):
    """Legend under the rightmost panel, its right edge just inside the figure's right edge.

    x is in figure fraction and y in axes fraction. The legend is left out of tight_layout, which
    would otherwise reserve room for it as if it moved with the panel, so its larger entries extend
    to the left instead of past the edge of the figure.
    """
    leg = ax.legend(loc="upper right", bbox_to_anchor=(1.0, y),
                    bbox_transform=matplotlib.transforms.blended_transform_factory(
                        fig.transFigure, ax.transAxes), **kw)
    leg.set_in_layout(False)
    return leg


def gb_bbox_artists(fig):
    """Artists the saved figure must hold in full: the default ones, the legends left out of
    tight_layout (which the default bounding box also leaves out) and the axis labels, whose
    length the default bounding box ignores."""
    extra = fig.get_default_bbox_extra_artists()
    for ax in fig.axes:
        leg = ax.get_legend()
        if leg is not None and not leg.get_in_layout():
            extra.append(leg)
        extra += [ax.xaxis.label, ax.yaxis.label]
    return extra


def read_tsv(path):
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def find(*cands):
    for c in cands:
        if os.path.exists(c):
            return c
    return None


# ---------------------------------------------------------------- figure 1
def figure1():
    """The mechanism: a propensity that reaches zero, and what follows.

    Panel a is the only invented panel in these figures; b and c are measured.
    """
    fig, ax = plt.subplots(1, 3, figsize=(7.2, 3.1))

    d = np.linspace(0, 25, 400)
    T = 10
    viol = np.where(d >= T, 0.85, 0.0)
    shift = 0.9 * np.exp(-0.12 * (25 - d)) + 0.02
    ax[0].plot(d, shift, lw=1.4, color=CB[0], label="positive probability")
    ax[0].plot(d, viol, lw=1.6, color=CB[1], label="zero below threshold")
    ax[0].axvline(T, color="0.5", lw=0.8, ls=":")
    ax[0].fill_between(d, 0, 1.0, where=(d < T), color=CB[1], alpha=0.07)
    ax[0].text(T + 0.5, 0.06, "$T$", fontsize=GB_LABEL, color="0.35")
    ax[0].annotate("no\nnegatives\ndrawn", xy=(4.8, 0.30),
                   fontsize=7.2, color=CB[1], ha="center")
    ax[0].set_ylim(-0.03, 1.05)
    ax[0].set_xlabel("annotation depth")
    ax[0].set_ylabel("negative-sampling probability")
    ax[0].set_title("a   sampling support", loc="left",
                    fontsize=8.5)
    ax[0].legend(frameon=False, fontsize=GB_LABEL, loc="upper left",
                 bbox_to_anchor=(0.0, GB_LEGEND_TOP), ncol=1, handlelength=1.2)

    y = np.arange(len(TASKS))
    ax[1].barh(y, [W_DEPLOY[t] for t in TASKS], height=0.60,
               color=CB[1], label="reference proteome")
    ax[1].axvline(0.5, color="0.4", lw=0.9, ls="--")
    ax[1].set_yticks(y)
    ax[1].set_yticklabels(TASKS, fontsize=7.2)
    ax[1].invert_yaxis()
    ax[1].set_xlim(0, 1.05)
    ax[1].set_xlabel("excluded weight $W$")
    ax[1].set_title("b   excluded negative mass", loc="left", fontsize=8.5)
    ax[1].legend(frameon=False, fontsize=GB_LABEL, loc="upper left",
                 bbox_to_anchor=(0.0, GB_LEGEND_TOP), ncol=2, handlelength=1.2,
                 columnspacing=1.0)

    W = [r[0] for r in SHIFT]
    unobs = [abs(r[1]) for r in SHIFT]
    shiftt = [abs(r[2]) for r in SHIFT]
    x = np.arange(len(W))
    ax[2].bar(x, unobs, width=0.5, color=CB[1],
              label="excluded-region term")
    ax[2].bar(x, shiftt, width=0.5, bottom=unobs, color=CB[0],
              label="within-O shift")
    for i, (u, sh) in enumerate(zip(unobs, shiftt)):
        ax[2].text(i, u + sh + 0.012, "%.1f%%" % (100 * sh / (u + sh)),
                   ha="center", fontsize=GB_LABEL, color=GB_PCT_COLOR)
    ax[2].set_xticks(x)
    ax[2].set_xticklabels(["%.2f" % w for w in W])
    ax[2].set_ylim(0, 0.36)
    ax[2].set_xlabel("excluded weight $W$")
    ax[2].set_ylabel("|AUROC difference term|")
    ax[2].set_title("c   two contributions\n" + GB_INDENT + "to the difference", loc="left",
                    fontsize=8.5)
    # the blue segment is invisible at this scale, which is the point; the
    # percentages label it
    gb_edge_legend(fig, ax[2], GB_LEGEND_TOP, frameon=False, fontsize=GB_LABEL, ncol=1,
                   handlelength=1.2)

    fig.tight_layout()
    fig.savefig(f"{OUT}/Figure_1.pdf", pad_inches=GB_PAD,
                bbox_extra_artists=gb_bbox_artists(fig))
    plt.close(fig)
    print("Figure_1.pdf")


# ---------------------------------------------------------------- figure 2
def figure2():
    """Distinct scales: reference support, empirical effects, conditional scope."""
    fig, ax = plt.subplots(1, 3, figsize=(7.2, 3.5), gridspec_kw={"width_ratios":[1,1.35,1]})
    w=np.linspace(.01,.985,400)
    ax[0].plot(w,w/(1-w),color=".25",lw=1.2)
    ax[0].axhline(1,color=CB[1],lw=.8,ls="--")
    ax[0].axvline(.5,color=CB[1],lw=.8,ls=":")
    for t in TASKS:
        W=W_DEPLOY[t]
        ax[0].plot(W,W/(1-W),"o",ms=3.5,color=CB[0])
    ax[0].scatter([W_DEPLOY[t] for t in TASKS],
                  [DELTA_O_BENCH[t] for t in TASKS],s=11,marker="s",color=CB[2],
                  label="published channel gap")
    ax[0].set_yscale("log")
    plain_log_labels(ax[0].yaxis)
    ax[0].set_xlabel("reference weight $W$")
    ax[0].set_ylabel("gap threshold $W/(1-W)$")
    ax[0].set_title("a   unrestricted bound",loc="left",fontsize=8.5)
    ax[0].annotate("maximum\ngap = 1",xy=(.03,1),xycoords=("data","axes fraction"),va="top",
                   color=CB[1],fontsize=GB_LABEL,bbox=dict(facecolor="white",edgecolor="none",pad=1))
    ax[0].legend(frameon=False,fontsize=GB_LABEL,loc="upper left",bbox_to_anchor=(-.15,-.27))

    y=np.arange(len(TASKS))
    do=np.array([value(t,"delta_O") for t in TASKS])
    dr=np.array([value(t,"delta_R") for t in TASKS])
    lo=np.array([boot(t,"delta_R_lo") for t in TASKS])
    hi=np.array([boot(t,"delta_R_hi") for t in TASKS])
    olo=np.array([boot(t,"delta_O_lo") for t in TASKS])
    ohi=np.array([boot(t,"delta_O_hi") for t in TASKS])
    for i in y:ax[1].plot([do[i],dr[i]],[i,i],color=".7",lw=.8)
    ax[1].errorbar(do,y,xerr=[do-olo,ohi-do],fmt="s",ms=3.5,color=CB[0],
                   lw=.8,capsize=2,label=r"eligible region $O_R$")
    ax[1].errorbar(dr,y,xerr=[dr-lo,hi-dr],fmt="o",ms=3.5,color=CB[1],
                   lw=.8,capsize=2,label="all reconstructed negatives")
    ax[1].axvline(0,color=".4",ls=":",lw=.8)
    ax[1].set_yticks(y);ax[1].set_yticklabels(TASKS,fontsize=7.2)
    ax[1].invert_yaxis();ax[1].set_xlabel("augmentation AUROC effect")
    ax[1].set_title("b   measured on reconstruction R",loc="left",fontsize=8.5)
    ax[1].legend(frameon=False,fontsize=GB_LABEL,loc="upper left",bbox_to_anchor=(-.15,-.27))

    c=np.array([value(t,"c") for t in TASKS])
    clo=np.array([boot(t,"c_lo") for t in TASKS]); chi=np.array([boot(t,"c_hi") for t in TASKS])
    cs=np.array([calib(t,"c_star") for t in TASKS])
    slo=np.array([boot(t,"c_star_lo") for t in TASKS]); shi=np.array([boot(t,"c_star_hi") for t in TASKS])
    h=np.array([calib(t,"h") for t in TASKS])
    hlo=np.array([float(CALIB_BOOT[TASK_KEYS[t]]["h_3_lo"]) for t in TASKS])
    hhi=np.array([float(CALIB_BOOT[TASK_KEYS[t]]["h_3_hi"]) for t in TASKS])
    ax[2].errorbar(h,y,xerr=[h-hlo,hhi-h],fmt="|",ms=7,mew=1.2,color=".55",lw=.8,capsize=0,
                   label=r"within-$O$ tier spread $h$")
    ax[2].errorbar(cs,y-.12,xerr=[cs-slo,shi-cs],fmt="D",ms=3.2,mfc="white",color=CB[3],
                   lw=.8,capsize=2,label=r"break-even $c_R^{*}$")
    ax[2].errorbar(c,y+.12,xerr=[c-clo,chi-c],fmt="o",ms=3.5,color=CB[1],
                   lw=.8,capsize=2,label=r"measured $c_R$")
    ax[2].set_xscale("log");ax[2].set_xlim(.004,.6)
    plain_log_labels(ax[2].xaxis)
    ax[2].set_yticks(y);ax[2].set_yticklabels([]);ax[2].invert_yaxis()
    ax[2].set_xlabel("regional difference (AUROC)")
    ax[2].set_title("c   difference\n"+GB_INDENT+"versus break-even",loc="left",fontsize=8.5)
    gb_edge_legend(fig,ax[2],-.27,frameon=False,fontsize=GB_LABEL)
    fig.tight_layout(w_pad=1.0)
    fig.savefig(f"{OUT}/Figure_2.pdf", pad_inches=GB_PAD,
                bbox_extra_artists=gb_bbox_artists(fig))
    plt.close(fig)
    print("Figure_2.pdf")


# ---------------------------------------------------------------- figure 3
def figure3():
    """Where shape restrictions help, and the resolution collapse."""
    path = find("sweep_T_20seed.tsv")
    if not path:
        print("fig3 skipped: sweep_T_20seed.tsv missing")
        return
    rows = read_tsv(path)
    by = defaultdict(list)
    for r in rows:
        by[int(r["threshold"])].append(r)
    Ts = sorted(by)

    def share(T, key):
        v = [float(r[key]) for r in by[T] if r[key] not in ("", "nan")]
        return float(np.mean(v)) if v else np.nan

    fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.6))
    # both are upper bounds, so they are comparable; the two-sided cond
    # interval is a different object and is not what the text quotes
    for key, lab, col in (("naive_valid", "endpoint, direction assumed", CB[1]),
                          ("lin_upper", "direction read from data", CB[0])):
        ax[0].plot(Ts, [100 * share(T, key) for T in Ts], "o-", ms=3.5, lw=1.2,
                   color=col, label=lab)
    ax[0].set_xlabel("donor threshold $T$")
    ax[0].set_ylabel("% of replicates the bound holds")
    ax[0].set_ylim(-4, 104)
    ax[0].set_title("a   validity", loc="left", fontsize=8.5)
    ax[0].legend(frameon=False, fontsize=7.2, loc="upper left", bbox_to_anchor=(-0.05, -0.30))

    ax[1].plot(Ts, [share(T, "w_unobs") for T in Ts], "o-", ms=3.5, lw=1.2,
               color="0.25")
    ax[1].axhline(0.5, color=CB[1], lw=0.8, ls=":")
    ax[1].set_xlabel("donor threshold $T$")
    ax[1].set_ylabel("excluded weight $W$")
    ax[1].set_title("b   mass lost", loc="left", fontsize=8.5)

    nobs = [share(T, "n_obs") for T in Ts]
    ax[2].bar([str(T) for T in Ts], nobs, color=CB[0], width=0.6)
    ax[2].axhline(2, color=CB[1], lw=0.8, ls="--")
    ax[2].axhline(3, color=CB[3], lw=0.8, ls=":")
    ax[2].text(4.45, 2.15, "slope needs 2", color=CB[1], fontsize=7.2, ha="right")
    ax[2].text(4.45, 3.15, "curvature needs 3", color=CB[3], fontsize=7.2, ha="right")
    ax[2].set_xlabel("donor threshold $T$")
    ax[2].set_ylabel("strata the benchmark supplies")
    ax[2].set_title("c   resolution", loc="left", fontsize=8.5)

    fig.tight_layout()
    fig.savefig(f"{OUT}/fig3_restrictions.png")
    plt.close(fig)
    print("fig3_restrictions.png")


# ---------------------------------------------------------------- figure 4
ZERO_ROW = 1e-7   # where Fig. 3 draws values that are exactly zero


def figure4():
    """The rule, not the domain: propensity by degree, and the moving cut."""
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.8))
    for i, (net, lab) in enumerate(NETS):
        for tag, style, a in (("cl3", "--", 0), ("cl3full", "-", 1)):
            p = find(f"clusterC/results_uniform/{tag}_{net}_by_degree.tsv",
                     f"cluster2/results/{tag}_{net}_by_degree.tsv",
                     f"{net.replace('string_phys_', 'string')}"
                     f"{'_full' if tag == 'cl3full' else ''}_by_degree.tsv")
            if not p:
                continue
            rows = read_tsv(p)
            x = np.arange(len(rows))
            y = [float(r["propensity"]) for r in rows]
            y = np.array(y)
            nz = y > 0                      # exact zeros: degree above the prefilter cutoff
            ax[a].plot(x[nz], y[nz], style, marker="o", ms=2.5,
                       lw=1.1, color=CB[i], label=lab if a == 1 else None)
            if (~nz).any():
                ax[a].plot(x[~nz] + (i - 1.5) * 0.13, np.full((~nz).sum(), ZERO_ROW), "o", ms=3.2, mfc="white",
                           mew=0.9, color=CB[i], zorder=3 + i)
            if a == 1:
                ax[a].set_xticks(x)
                ax[a].set_xticklabels([r["stratum"] for r in rows],
                                      rotation=45, fontsize=7.2)
            else:
                ax[a].set_xticks(x)
                ax[a].set_xticklabels([r["stratum"] for r in rows],
                                      rotation=45, fontsize=7.2)
    for a, ttl in ((0, "a   Contrastive-L3 alone"),
                   (1, "b   with the configuration-model prefilter")):
        ax[a].set_yscale("log")
        ax[a].set_ylim(ZERO_ROW / 2.5, 2)
        ax[a].set_yticks([ZERO_ROW] + [10.0 ** k for k in range(-6, 1)])
        ax[a].set_yticklabels(["0"] + ["$10^{%d}$" % k for k in range(-6, 1)])
        ax[a].yaxis.set_minor_locator(matplotlib.ticker.NullLocator())
        # break marks on the y axis between the zero row and the log scale
        for yy in (ZERO_ROW * 2.0, ZERO_ROW * 2.6):
            ax[a].plot([-0.012, 0.012], [yy, yy], transform=ax[a].get_yaxis_transform(),
                       color="k", lw=0.7, clip_on=False)
        ax[a].set_xlabel("protein degree")
        ax[a].set_title(ttl, loc="left", fontsize=8.5)
    ax[0].set_ylabel("mean share of eligible partners")
    ax[1].plot([], [], "o", ms=3.2, mfc="white", mew=0.9, color="0.35", label="exactly zero")
    ax[1].legend(frameon=False, fontsize=7.2, loc="upper right")
    fig.tight_layout()
    fig.savefig(f"{OUT}/Figure_3.pdf")
    plt.close(fig)
    print("Figure_3.pdf")


# ---------------------------------------------------------------- figure 5
def figure5():
    """The consequence plane, and what the threshold was buying."""
    fig = plt.figure(figsize=(7.2, 2.7))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.5, 1, 1])
    axp = fig.add_subplot(gs[0, 0])

    for i, (net, lab) in enumerate(NETS):
        xs, ys = [], []
        for frac in ("1.0", "0.5", "0.2", "0.064"):
            p = find(f"clusterC/results_uniform/ppi_{net}_f{frac}.tsv")
            if not p:
                continue
            for r in read_tsv(p):
                if abs(float(r["r2"]) - 0.90) < 1e-9:
                    xs.append(float(r["w_unobs"]))
                    ys.append(float(r["delta_deploy"]) - float(r["delta_bench"]))
        if xs:
            o = np.argsort(xs)
            axp.plot(np.array(xs)[o], np.array(ys)[o], "o-", ms=3.5, lw=1.2,
                     color=CB[i], label=lab)
    axp.axhline(0, color="0.6", lw=0.6)
    axp.set_xlabel("excluded weight $W$")
    axp.set_ylabel("target $-$ benchmark")
    axp.set_title("a   the benchmark's error", loc="left", fontsize=8.5)
    axp.legend(frameon=False, fontsize=7.2, loc="lower left")

    axc = fig.add_subplot(gs[0, 1])
    y = np.arange(len(TASKS))
    axc.barh(y, [PRC_RESID[t][0] / PRC_RESID[t][1] * 100 for t in TASKS],
             color=CB[1], height=0.6)
    axc.set_yticks(y)
    axc.set_yticklabels(TASKS, fontsize=7.2)
    axc.invert_yaxis()
    axc.set_xlabel("AUPRC residual, % of value")
    axc.set_title("b   decomposition fails\n     for AUPRC", loc="left",
                  fontsize=8.5)

    axt = fig.add_subplot(gs[0, 2])
    axt.plot(TRADE_T, TRADE_W, "o-", ms=3.5, lw=1.2, color=CB[1],
             label="$W$ (cost)")
    axt.plot(TRADE_T, TRADE_FN, "s-", ms=3.5, lw=1.2, color=CB[0],
             label="false-negative rate")
    axt.axhline(0.5, color="0.6", lw=0.8, ls=":")
    axt.axvline(1, color="0.4", lw=0.8, ls="--")
    axt.text(4, 0.535, "mean $W$ at $T=1$\nexceeds 0.5", fontsize=7.2)
    axt.set_xlabel("donor threshold $T$")
    axt.set_title("c   what the threshold buys", loc="left", fontsize=8.5)
    axt.legend(frameon=False, fontsize=7.2, loc="upper left", bbox_to_anchor=(-0.05, -0.30))

    fig.tight_layout()
    fig.savefig(f"{OUT}/fig5_consequence.png")
    plt.close(fig)
    print("fig5_consequence.png")


def depth_profile(task_key):
    """Per-depth unsampled-region effects, recovered exactly from the archived scan.

    results_scope_review_perrun.tsv holds, for each minimum depth d, the count
    n_U(d) and mean effect of unsampled negatives with depth >= d. Differencing
    consecutive totals gives the mean effect of the negatives at depth d alone.
    """
    out = []
    with open(os.path.join(RESULT_DIR, "results_scope_review_perrun.tsv"), encoding="utf-8") as fh:
        rows = [r for r in csv.DictReader(fh, delimiter="\t")
                if r["task"] == task_key and r["score"] == "y_pred"]
    for split in sorted({r["split"] for r in rows}):
        q = sorted((r for r in rows if r["split"] == split), key=lambda r: int(r["d_min"]))
        n = [float(r["n_U"]) for r in q]
        tot = [float(r["n_U"]) * (float(r["delta_U"]) if r["delta_U"] not in ("", "nan") else 0.0) for r in q]
        for d in range(len(q)):
            nd = n[d] - (n[d + 1] if d + 1 < len(q) else 0)
            if nd > 0:
                out.append((int(split), d, (tot[d] - (tot[d + 1] if d + 1 < len(q) else 0)) / nd, nd))
    return out


def figure6():
    """Extended Data: effects by annotation depth on both sides of the threshold."""
    with open(os.path.join(RESULT_DIR, "results_calibration_tiers.tsv"), encoding="utf-8") as fh:
        tiers = [r for r in csv.DictReader(fh, delimiter="\t") if r["score"] == "y_pred" and r["k"] == "3"]
    fig, axes = plt.subplots(2, 4, figsize=(7.2, 4.2), sharex=True)
    for ax, t in zip(axes.ravel(), TASKS):
        key = TASK_KEYS[t]
        prof = depth_profile(key)
        depths = sorted({d for _, d, _, _ in prof})
        mean = [np.average([e for _, dd, e, _ in prof if dd == d], weights=[n for _, dd, _, n in prof if dd == d])
                for d in depths]
        for s, d, e, _ in prof:
            ax.plot(d, e, ".", ms=2.5, color=CB[1], alpha=.35)
        ax.plot(depths, mean, "o-", ms=2.8, lw=.9, color=CB[1], label="depths excluded by the donor rule (R)")
        for r in tiers:
            if r["task"] == key:
                lo, hi = int(r["depth_min"]), int(r["depth_max"])
                ax.plot([lo, hi], [float(r["effect"])] * 2, color=CB[0], lw=1.1, alpha=.7)
        ax.plot([], [], color=CB[0], lw=1.1, label="eligible depth tiers")
        ax.axvline(10, color=".4", ls="--", lw=.7)
        ax.axhline(0, color=".6", ls=":", lw=.7)
        ax.set_xscale("log")
        ax.set_title(t, fontsize=7.5)
        ax.tick_params(labelsize=7.2)
    for ax in axes[1]:
        ax.set_xlabel("annotation depth", fontsize=7.5)
    for ax in axes[:, 0]:
        ax.set_ylabel("augmentation effect", fontsize=7.5)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.tight_layout()
    fig.legend(handles, labels, frameon=False, fontsize=7.2, loc="upper center",
               bbox_to_anchor=(0.5, 0.0), ncol=2)
    fig.savefig(f"{OUT}/fig6_depth_profile.png")
    plt.close(fig)
    print("fig6_depth_profile.png")


if __name__ == "__main__":
    drawn = {"1": figure1, "2": figure2, "3": figure4}
    for key in sys.argv[1:] or ["1", "2"]:
        drawn[key]()
    print("\nwritten to %s/" % OUT)
